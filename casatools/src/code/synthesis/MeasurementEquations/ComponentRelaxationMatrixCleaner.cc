//# ComponentRelaxationMatrixCleaner.cc: terminal Högbom component relaxation
#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>
#include <synthesis/MeasurementEquations/PointComponentOptimizer.h>

#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>

#include <algorithm>
#include <cmath>
#include <limits>

using namespace casacore;

namespace casa {

ComponentRelaxationMatrixCleaner::ComponentRelaxationMatrixCleaner()
  : itsConstraintRadiusBeams(0.5f), itsMaxActiveComponents(100),
    itsMinimumImprovement(0.001f), itsAdaptiveRelaxationStart(false),
    itsRelaxationActivated(true), itsRapidProgressRmsRatio(0.25f),
    itsStalledProgressRmsRatio(0.78f), itsRmsNormalizationIterations(100)
{}

std::vector<Float> ComponentRelaxationMatrixCleaner::getActiveSetAspen()
{
  return {};
}

Int ComponentRelaxationMatrixCleaner::aspclean(
    Matrix<Float>& model, Bool doPlotProgress)
{
  LogIO os(LogOrigin("ComponentRelaxationMatrixCleaner", "aspclean", WHERE));
  Matrix<Float> modelAtStart(model.copy());
  Double preHogbomResidualNorm = 0.0;
  for (auto value = residualMatrix().begin();
       value != residualMatrix().end(); ++value)
    preHogbomResidualNorm += Double(*value) * Double(*value);
  const Int result = runHogbomMinorCycle(model, doPlotProgress);

  if (itsAdaptiveRelaxationStart && !itsRelaxationActivated) {
    Double postHogbomResidualNorm = 0.0;
    for (auto value = residualMatrix().begin();
         value != residualMatrix().end(); ++value)
      postHogbomResidualNorm += Double(*value) * Double(*value);
    const Double epsilon = std::numeric_limits<Double>::epsilon();
    const Double observedRmsRatio = std::sqrt(postHogbomResidualNorm
        / std::max(preHogbomResidualNorm, epsilon));
    const Int iterations = std::max(1, numberIterations());
    const Double normalizedRmsRatio = std::pow(observedRmsRatio,
        Double(itsRmsNormalizationIterations) / Double(iterations));
    itsRelaxationActivated =
        normalizedRmsRatio <= itsRapidProgressRmsRatio
        || normalizedRmsRatio >= itsStalledProgressRmsRatio;
    os << LogIO::NORMAL << "RELAX_RMS_START observed_rms_ratio="
       << observedRmsRatio << " iterations=" << iterations
       << " normalization_iterations=" << itsRmsNormalizationIterations
       << " normalized_rms_ratio=" << normalizedRmsRatio
       << " rapid_progress_ratio=" << itsRapidProgressRmsRatio
       << " stalled_progress_ratio=" << itsStalledProgressRmsRatio
       << " activated=" << itsRelaxationActivated << LogIO::POST;
    if (!itsRelaxationActivated) return result;
  }
  if (relaxMinorCycleComponents(model, modelAtStart)) refreshPeakResidual();
  return result;
}

void ComponentRelaxationMatrixCleaner::setRelaxationControl(
    Float constraintRadiusBeams, Int maxActiveComponents,
    Float minimumImprovement)
{
  itsConstraintRadiusBeams = std::max(0.0f, constraintRadiusBeams);
  itsMaxActiveComponents = std::max(1, maxActiveComponents);
  itsMinimumImprovement = std::max(0.0f, minimumImprovement);
}

Matrix<Float> ComponentRelaxationMatrixCleaner::relaxationPointResponse(
    const IPosition& shape)
{
  // runHogbomMinorCycle() has already constructed the point-scale PSF. Reuse
  // it instead of convolving the PSF with another centred delta.
  if (itsPsfConvScales.nelements() > 0
      && itsPsfConvScales[0].shape() == shape
      && itsPsfConvScales[0].nelements() != 0)
    return itsPsfConvScales[0].copy();

  // Focused callers may invoke relaxation before initializing the point scale.
  Matrix<Float> centeredPoint(shape, 0.0f);
  centeredPoint(shape(0) / 2, shape(1) / 2) = 1.0f;
  return convolveWithPsf(centeredPoint);
}

bool ComponentRelaxationMatrixCleaner::relaxMinorCycleComponents(
    Matrix<Float>& model, const Matrix<Float>& modelAtStart)
{
  LogIO os(LogOrigin("ComponentRelaxationMatrixCleaner",
                     "relaxMinorCycleComponents", WHERE));
  Matrix<Float> added = model - modelAtStart;
  std::vector<PointComponentOptimizer::Component> components;
  for (Int y = 0; y < added.shape()(1); ++y)
    for (Int x = 0; x < added.shape()(0); ++x)
      if (added(x, y) > 0.0f)
        components.push_back({added(x, y), Double(x), Double(y)});
  if (components.empty()) return false;

  std::sort(components.begin(), components.end(),
      [](const PointComponentOptimizer::Component& a,
         const PointComponentOptimizer::Component& b) {
        return std::abs(a.flux) > std::abs(b.flux);
      });
  if (Int(components.size()) > itsMaxActiveComponents)
    components.resize(itsMaxActiveComponents);

  const Double trust = itsConstraintRadiusBeams
      * std::max<Double>(1.0, getterPsfWidth());
  const Matrix<Float> pointResponse = relaxationPointResponse(model.shape());
  PointComponentOptimizer optimizer;
  const auto result = optimizer.optimize(residualMatrix(), components, trust,
      itsMinimumImprovement,
      [this](const Matrix<Float>& image) { return convolveWithPsf(image); },
      10000, &pointResponse);

  os << LogIO::NORMAL << "RELAX_RMS_TRIAL initial_residual_norm="
     << result.initialResidualNorm
     << " trial_residual_norm=" << result.finalResidualNorm
     << " rms_ratio=" << std::sqrt(result.finalResidualNorm
          / std::max(result.initialResidualNorm,
                     std::numeric_limits<Double>::epsilon()))
     << " data_improvement=" << result.dataImprovement
     << " accepted=" << result.accepted << LogIO::POST;
  if (!result.accepted) {
    os << LogIO::NORMAL << "Rejected terminal component relaxation: "
       << result.initialObjective << " -> " << result.finalObjective
       << "; data improvement " << result.dataImprovement
       << " is below minimum " << itsMinimumImprovement << LogIO::POST;
    return false;
  }

  model -= result.selectedModel;
  model += result.fittedModel;
  residualMatrix() = result.residual;
  Double movementSquared = 0.0;
  Double maximumMovement = 0.0;
  Int movedComponents = 0;
  for (size_t i = 0; i < components.size(); ++i) {
    const Double dx = result.components[i].x - components[i].x;
    const Double dy = result.components[i].y - components[i].y;
    const Double movement = std::sqrt(dx * dx + dy * dy);
    movementSquared += movement * movement;
    maximumMovement = std::max(maximumMovement, movement);
    if (movement > 1.0e-6) ++movedComponents;
  }
  os << LogIO::NORMAL << "Accepted terminal relaxation of "
     << components.size() << " Högbom components: "
     << result.initialObjective << " -> " << result.finalObjective
     << " (l2 objective); data improvement " << result.dataImprovement
     << ", moved components " << movedComponents
     << ", RMS movement " << std::sqrt(movementSquared
          / std::max<size_t>(size_t(1), components.size())) << " pixels"
     << ", maximum movement " << maximumMovement << " pixels in "
     << result.iterations << " optimizer iterations and "
     << result.evaluations << " objective/gradient evaluations"
     << LogIO::POST;
  return true;
}

} // namespace casa
