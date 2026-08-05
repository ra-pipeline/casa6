//# ComponentRelaxationMatrixCleaner.cc: terminal Högbom component relaxation
#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>

#include <algorithm>
#include <cmath>
#include <limits>

using namespace casacore;

namespace casa {

ComponentRelaxationMatrixCleaner::ComponentRelaxationMatrixCleaner()
  : itsTrustRegionPixels(-1.0f),
    itsMaxActiveComponents(256),
    itsMaxOptimizerIterations(25),
    itsPositiveFlux(true),
    itsLastAccepted(false),
    itsLastInitialObjective(0.0),
    itsLastFinalObjective(0.0)
{}

std::vector<Float> ComponentRelaxationMatrixCleaner::getActiveSetAspen()
{
  // SDAlgorithmAAspClean appends the zero scale after this call.
  return {};
}

Int ComponentRelaxationMatrixCleaner::aspclean(
    Matrix<Float>& model, Bool doPlotProgress)
{
  Matrix<Float> modelAtStart(model.copy());
  const Int result = runHogbomMinorCycle(model, doPlotProgress);
  if (relaxMinorCycleComponents(model, modelAtStart))
    refreshPeakResidual();
  return result;
}

void ComponentRelaxationMatrixCleaner::setRelaxationControl(
    Float trustRegionPixels, Int maxActiveComponents,
    Int maxOptimizerIterations, Bool positiveFlux)
{
  itsTrustRegionPixels = trustRegionPixels;
  itsMaxActiveComponents = std::max(1, maxActiveComponents);
  itsMaxOptimizerIterations = std::max(1, maxOptimizerIterations);
  itsPositiveFlux = positiveFlux;
}

void ComponentRelaxationMatrixCleaner::objective(
    const alglib::real_1d_array& x, double& value, void* ptr)
{
  ObjectiveContext& context = *static_cast<ObjectiveContext*>(ptr);
  value = context.cleaner->evaluate(x, context);
}

void ComponentRelaxationMatrixCleaner::renderComponents(
    const alglib::real_1d_array& x, Matrix<Float>& image) const
{
  image = 0.0f;
  const Int nx = image.shape()(0);
  const Int ny = image.shape()(1);
  for (alglib::ae_int_t k = 0; k < x.length(); k += 3) {
    const Double flux = x[k];
    const Double px = std::min<Double>(nx - 1, std::max<Double>(0, x[k + 1]));
    const Double py = std::min<Double>(ny - 1, std::max<Double>(0, x[k + 2]));
    const Int x0 = static_cast<Int>(std::floor(px));
    const Int y0 = static_cast<Int>(std::floor(py));
    const Int x1 = std::min(nx - 1, x0 + 1);
    const Int y1 = std::min(ny - 1, y0 + 1);
    const Double dx = px - x0;
    const Double dy = py - y0;
    image(x0, y0) += Float(flux * (1.0 - dx) * (1.0 - dy));
    image(x1, y0) += Float(flux * dx * (1.0 - dy));
    image(x0, y1) += Float(flux * (1.0 - dx) * dy);
    image(x1, y1) += Float(flux * dx * dy);
  }
}

double ComponentRelaxationMatrixCleaner::evaluate(
    const alglib::real_1d_array& x, ObjectiveContext& context)
{
  renderComponents(x, context.trialModel);
  context.trialResidual = *context.baseResidual - convolveWithPsf(context.trialModel);
  Double value = 0.0;
  for (auto it = context.trialResidual.begin(); it != context.trialResidual.end(); ++it)
    value += Double(*it) * Double(*it);
  return value;
}

bool ComponentRelaxationMatrixCleaner::relaxMinorCycleComponents(
    Matrix<Float>& model, const Matrix<Float>& modelAtStart)
{
  LogIO os(LogOrigin("ComponentRelaxationMatrixCleaner",
                     "relaxMinorCycleComponents", WHERE));
  itsLastAccepted = false;

  Matrix<Float> added = model - modelAtStart;
  std::vector<Component> components;
  for (Int y = 0; y < added.shape()(1); ++y) {
    for (Int x = 0; x < added.shape()(0); ++x) {
      const Float flux = added(x, y);
      if (flux != 0.0f && (!itsPositiveFlux || flux > 0.0f))
        components.push_back({flux, Double(x), Double(y)});
    }
  }
  if (components.empty())
    return false;

  std::sort(components.begin(), components.end(),
      [](const Component& a, const Component& b) {
        return std::abs(a.flux) > std::abs(b.flux);
      });
  if (Int(components.size()) > itsMaxActiveComponents)
    components.resize(itsMaxActiveComponents);

  alglib::real_1d_array initial, lower, upper;
  const alglib::ae_int_t n = alglib::ae_int_t(3 * components.size());
  initial.setlength(n);
  lower.setlength(n);
  upper.setlength(n);
  const Double trust = itsTrustRegionPixels > 0.0f
      ? itsTrustRegionPixels : std::max<Double>(0.5, 0.5 * getterPsfWidth());
  const Int nx = model.shape()(0);
  const Int ny = model.shape()(1);

  Matrix<Float> selected(model.shape(), 0.0f);
  for (size_t i = 0; i < components.size(); ++i) {
    const alglib::ae_int_t j = alglib::ae_int_t(3 * i);
    initial[j] = components[i].flux;
    initial[j + 1] = components[i].x;
    initial[j + 2] = components[i].y;
    lower[j] = itsPositiveFlux ? 0.0 : -std::numeric_limits<double>::max();
    upper[j] = std::numeric_limits<double>::max();
    lower[j + 1] = std::max(0.0, components[i].x - trust);
    upper[j + 1] = std::min(Double(nx - 1), components[i].x + trust);
    lower[j + 2] = std::max(0.0, components[i].y - trust);
    upper[j + 2] = std::min(Double(ny - 1), components[i].y + trust);
    selected(Int(components[i].x), Int(components[i].y)) += Float(components[i].flux);
  }

  Matrix<Float> baseResidual = residualMatrix() + convolveWithPsf(selected);
  ObjectiveContext context{this, &baseResidual, model.shape(),
      Matrix<Float>(model.shape(), 0.0f), Matrix<Float>(model.shape(), 0.0f)};
  itsLastInitialObjective = evaluate(initial, context);

  alglib::minbleicstate state;
  alglib::minbleicreport report;
  alglib::minbleiccreatef(initial, 1.0e-4, state);
  alglib::minbleicsetbc(state, lower, upper);
  alglib::minbleicsetcond(state, 1.0e-6, 1.0e-8, 1.0e-5,
                         itsMaxOptimizerIterations);
  alglib::minbleicoptimize(state, objective, nullptr, &context);
  alglib::real_1d_array result;
  alglib::minbleicresults(state, result, report);
  itsLastFinalObjective = evaluate(result, context);

  if (!std::isfinite(itsLastFinalObjective) ||
      !(itsLastFinalObjective < itsLastInitialObjective)) {
    os << LogIO::NORMAL3 << "Rejected terminal component relaxation: "
       << itsLastInitialObjective << " -> " << itsLastFinalObjective
       << LogIO::POST;
    return false;
  }

  Matrix<Float> relaxed(model.shape(), 0.0f);
  renderComponents(result, relaxed);
  model -= selected;
  model += relaxed;
  residualMatrix() = baseResidual - convolveWithPsf(relaxed);
  itsLastAccepted = true;
  os << LogIO::NORMAL << "Accepted terminal relaxation of "
     << components.size() << " Högbom components: "
     << itsLastInitialObjective << " -> " << itsLastFinalObjective
     << LogIO::POST;
  return true;
}

} // namespace casa
