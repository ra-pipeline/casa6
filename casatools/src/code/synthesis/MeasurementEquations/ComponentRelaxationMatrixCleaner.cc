//# ComponentRelaxationMatrixCleaner.cc: terminal Högbom component relaxation
#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/scimath/Mathematics/FFTServer.h>

#include <algorithm>
#include <cmath>
#include <limits>

using namespace casacore;

namespace casa {

ComponentRelaxationMatrixCleaner::ComponentRelaxationMatrixCleaner()
  : itsConstraintRadiusBeams(0.5f),
    itsMaxActiveComponents(100),
    itsMinimumImprovement(0.001f),
    itsAdaptiveRelaxationStart(false),
    itsRelaxationActivated(true),
    itsRapidProgressRmsRatio(0.25f),
    itsStalledProgressRmsRatio(0.78f),
    itsRmsNormalizationIterations(100)
{}

std::vector<Float> ComponentRelaxationMatrixCleaner::getActiveSetAspen()
{
  // SDAlgorithmAAspClean appends the zero scale after this call.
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
    const Double normalizedRmsRatio = std::pow(
        observedRmsRatio,
        Double(itsRmsNormalizationIterations) / Double(iterations));
    // Start immediately for a strongly compressible component set, or wait
    // until the configured reference number of Högbom iterations removes no
    // more than the configured fraction of RMS. The first branch recovers
    // early relaxation for sparse scenes; the second protects extended
    // emission while ordinary CLEAN is still making useful progress.
    // Normalizing to the configured reference iteration count makes both
    // decisions independent of cycleniter.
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
    if (!itsRelaxationActivated) {
      return result;
    }
  }
  if (relaxMinorCycleComponents(model, modelAtStart))
    refreshPeakResidual();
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

void ComponentRelaxationMatrixCleaner::objectiveGradient(
    const alglib::real_1d_array& x, double& value,
    alglib::real_1d_array& gradient, void* ptr)
{
  const ObjectiveContext& context = *static_cast<ObjectiveContext*>(ptr);
  value = evaluate(x, context, &gradient);
}

Matrix<Float> ComponentRelaxationMatrixCleaner::correlate(
    const Matrix<Float>& left, const Matrix<Float>& right)
{
  AlwaysAssert(left.shape() == right.shape(), AipsError);
  FFTServer<Float, Complex> correlationFft(left.shape());
  Matrix<Complex> leftTransform;
  Matrix<Complex> rightTransform;
  correlationFft.fft0(leftTransform, left);
  correlationFft.fft0(rightTransform, right);
  Matrix<Complex> product = leftTransform * conj(rightTransform);
  Matrix<Float> result(left.shape());
  correlationFft.fft0(result, product, false);
  return result;
}

Bool ComponentRelaxationMatrixCleaner::preferDirectConvolution(
    uInt64 imagePixels, uInt64 occupiedPixels)
{
  if (occupiedPixels == 0)
    return true;
  // A direct shifted-point-response sum costs O(N_image N_taps), whereas the
  // cached-PSF FFT path costs O(N_image log N_image).  CASA FFTServer
  // benchmarks put their crossover at about 20 occupied taps through 256^2
  // and about 10 taps for larger images.  Keep the boundary conservative so
  // small timing variations select FFT near a tie.  Count rendered pixels
  // rather than source components: a bilinear component can occupy four.
  const uInt64 maximumDirectTaps = imagePixels <= 256u * 256u ? 20u : 10u;
  return occupiedPixels <= maximumDirectTaps;
}

Matrix<Float> ComponentRelaxationMatrixCleaner::relaxationPointResponse(
    const IPosition& shape)
{
  // runHogbomMinorCycle() has already constructed the point-scale PSF.  It is
  // exactly the response required here and avoids an otherwise redundant
  // convolution of the PSF with a centred delta.
  if (itsPsfConvScales.nelements() > 0
      && itsPsfConvScales[0].shape() == shape
      && itsPsfConvScales[0].nelements() != 0)
    return itsPsfConvScales[0].copy();

  // Retain support for focused users of relaxMinorCycleComponents() that did
  // not first initialize MatrixCleaner's point scale.
  Matrix<Float> centeredPoint(shape, 0.0f);
  centeredPoint(shape(0) / 2, shape(1) / 2) = 1.0f;
  return convolveWithPsf(centeredPoint);
}

Matrix<Float> ComponentRelaxationMatrixCleaner::convolveComponentsDirect(
    const Matrix<Float>& components, const Matrix<Float>& pointResponse)
{
  AlwaysAssert(components.shape() == pointResponse.shape(), AipsError);
  const Int nx = components.shape()(0);
  const Int ny = components.shape()(1);
  const Int centerX = nx / 2;
  const Int centerY = ny / 2;
  Matrix<Float> result(components.shape(), 0.0f);

  // This is circular convolution, matching convolveWithPsf() and its FFT
  // boundary convention exactly.  The source image is sparse, while the
  // point response is generally dense.
  for (Int componentY = 0; componentY < ny; ++componentY) {
    for (Int componentX = 0; componentX < nx; ++componentX) {
      const Float amplitude = components(componentX, componentY);
      if (amplitude == 0.0f)
        continue;
      const Int shiftX = componentX - centerX;
      const Int shiftY = componentY - centerY;
      for (Int responseY = 0; responseY < ny; ++responseY) {
        Int outputY = responseY + shiftY;
        if (outputY < 0)
          outputY += ny;
        else if (outputY >= ny)
          outputY -= ny;
        for (Int responseX = 0; responseX < nx; ++responseX) {
          Int outputX = responseX + shiftX;
          if (outputX < 0)
            outputX += nx;
          else if (outputX >= nx)
            outputX -= nx;
          result(outputX, outputY) +=
              amplitude * pointResponse(responseX, responseY);
        }
      }
    }
  }
  return result;
}

Matrix<Float> ComponentRelaxationMatrixCleaner::convolveComponents(
    const Matrix<Float>& components, const Matrix<Float>& pointResponse)
{
  uInt64 occupiedPixels = 0;
  for (auto value = components.begin(); value != components.end(); ++value) {
    if (*value != 0.0f)
      ++occupiedPixels;
  }
  if (preferDirectConvolution(components.nelements(), occupiedPixels))
    return convolveComponentsDirect(components, pointResponse);
  return convolveWithPsf(components);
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
    const alglib::real_1d_array& x, const ObjectiveContext& context,
    alglib::real_1d_array* gradient)
{
  // A sub-pixel point is represented by four bilinear image-grid taps.  Both
  // objective uses only shifted samples of precomputed correlations; no
  // image convolution or FFT is performed in an optimizer callback.
  struct Tap {
    Int component;
    Int x;
    Int y;
    Double amplitude;
    Double weight;
    Double dWeightDx;
    Double dWeightDy;
  };

  const Int componentCount = Int(x.length() / 3);
  std::vector<Tap> taps;
  taps.reserve(4 * componentCount);
  for (Int component = 0; component < componentCount; ++component) {
    const Int j = 3 * component;
    const Double flux = x[j];
    const Double px = std::min<Double>(
        context.nx - 1, std::max<Double>(0.0, x[j + 1]));
    const Double py = std::min<Double>(
        context.ny - 1, std::max<Double>(0.0, x[j + 2]));
    const Int x0 = Int(std::floor(px));
    const Int y0 = Int(std::floor(py));
    const Int x1 = std::min(context.nx - 1, x0 + 1);
    const Int y1 = std::min(context.ny - 1, y0 + 1);
    const Double dx = px - x0;
    const Double dy = py - y0;
    const Double weights[4] = {
        (1.0 - dx) * (1.0 - dy), dx * (1.0 - dy),
        (1.0 - dx) * dy, dx * dy};
    const Double derivativesX[4] = {
        -(1.0 - dy), 1.0 - dy, -dy, dy};
    const Double derivativesY[4] = {
        -(1.0 - dx), -dx, 1.0 - dx, dx};
    const Int tapX[4] = {x0, x1, x0, x1};
    const Int tapY[4] = {y0, y0, y1, y1};
    for (Int tap = 0; tap < 4; ++tap) {
      taps.push_back({component, tapX[tap], tapY[tap],
          flux * weights[tap], weights[tap],
          derivativesX[tap], derivativesY[tap]});
    }
  }

  const Int centerX = context.nx / 2;
  const Int centerY = context.ny / 2;
  auto wrap = [](Int value, Int size) {
    value %= size;
    return value < 0 ? value + size : value;
  };

  Double value = context.baseResidualNorm;
  std::vector<Double> amplitudeGradient(taps.size(), 0.0);
  for (size_t a = 0; a < taps.size(); ++a) {
    const Int lagX = wrap(taps[a].x - centerX, context.nx);
    const Int lagY = wrap(taps[a].y - centerY, context.ny);
    const Double cross = context.residualPsfCorrelation(lagX, lagY);
    value -= 2.0 * taps[a].amplitude * cross;
    amplitudeGradient[a] = -2.0 * cross;
  }
  for (size_t a = 0; a < taps.size(); ++a) {
    for (size_t b = 0; b < taps.size(); ++b) {
      const Int correlationX = wrap(taps[b].x - taps[a].x, context.nx);
      const Int correlationY = wrap(taps[b].y - taps[a].y, context.ny);
      const Double gram = context.psfAutocorrelation(
          correlationX, correlationY);
      value += taps[a].amplitude * taps[b].amplitude * gram;
      amplitudeGradient[a] += 2.0 * taps[b].amplitude * gram;
    }
  }

  if (gradient != nullptr) {
    AlwaysAssert(gradient->length() == x.length(), AipsError);
    for (alglib::ae_int_t j = 0; j < x.length(); ++j)
      (*gradient)[j] = 0.0;
    for (size_t tap = 0; tap < taps.size(); ++tap) {
      const Int j = 3 * taps[tap].component;
      const Double flux = x[j];
      (*gradient)[j] += taps[tap].weight * amplitudeGradient[tap];
      (*gradient)[j + 1] += flux * taps[tap].dWeightDx
          * amplitudeGradient[tap];
      (*gradient)[j + 2] += flux * taps[tap].dWeightDy
          * amplitudeGradient[tap];
    }
  }
  return value;
}

bool ComponentRelaxationMatrixCleaner::relaxMinorCycleComponents(
    Matrix<Float>& model, const Matrix<Float>& modelAtStart)
{
  LogIO os(LogOrigin("ComponentRelaxationMatrixCleaner",
                     "relaxMinorCycleComponents", WHERE));
  Double initialResidualNorm = 0.0;
  for (auto it = residualMatrix().begin(); it != residualMatrix().end(); ++it)
    initialResidualNorm += Double(*it) * Double(*it);

  Matrix<Float> added = model - modelAtStart;
  std::vector<Component> components;
  for (Int y = 0; y < added.shape()(1); ++y) {
    for (Int x = 0; x < added.shape()(0); ++x) {
      const Float flux = added(x, y);
      if (flux > 0.0f)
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
  const Double trust = itsConstraintRadiusBeams
      * std::max<Double>(1.0, getterPsfWidth());
  const Int nx = model.shape()(0);
  const Int ny = model.shape()(1);

  Matrix<Float> selected(model.shape(), 0.0f);
  for (size_t i = 0; i < components.size(); ++i) {
    const alglib::ae_int_t j = alglib::ae_int_t(3 * i);
    initial[j] = components[i].flux;
    initial[j + 1] = components[i].x;
    initial[j + 2] = components[i].y;
    lower[j] = 0.0;
    upper[j] = std::numeric_limits<double>::max();
    lower[j + 1] = std::max(0.0, components[i].x - trust);
    upper[j + 1] = std::min(Double(nx - 1), components[i].x + trust);
    lower[j + 2] = std::max(0.0, components[i].y - trust);
    upper[j + 2] = std::min(Double(ny - 1), components[i].y + trust);
    selected(Int(components[i].x), Int(components[i].y)) += Float(components[i].flux);
  }

  const Matrix<Float> pointResponse = relaxationPointResponse(model.shape());
  Matrix<Float> baseResidual =
      residualMatrix() + convolveComponents(selected, pointResponse);
  // These are the only FFT-based preparations needed by the optimizer.  The
  // final accepted residual uses either the same FFT convention or its exact
  // direct circular-convolution equivalent, whichever is expected to be
  // faster for the rendered number of component taps.
  Double baseResidualNorm = 0.0;
  for (auto it = baseResidual.begin(); it != baseResidual.end(); ++it)
    baseResidualNorm += Double(*it) * Double(*it);
  ObjectiveContext context{correlate(baseResidual, pointResponse),
      correlate(pointResponse, pointResponse), baseResidualNorm, nx, ny};
  const Double initialObjective = evaluate(initial, context);

  // Use a single uninterrupted MINBLEIC solve.  Recreating optimizer state
  // between short blocks was an experimental escape strategy that degraded
  // convergence in the final benchmark set.
  alglib::minbleicstate state;
  alglib::minbleicreport report;
  alglib::minbleiccreate(initial, state);
  alglib::minbleicsetbc(state, lower, upper);
  alglib::minbleicsetcond(
      state, 1.0e-6, 1.0e-8, 1.0e-5, 10000);
  alglib::minbleicoptimize(state, objectiveGradient, nullptr, &context);
  alglib::real_1d_array result;
  alglib::minbleicresults(state, result, report);
  const Int optimizerIterations = Int(report.iterationscount);
  const Int optimizerEvaluations = Int(report.nfev);
  const Double finalObjective = evaluate(result, context);
  if (!std::isfinite(finalObjective) ||
      !(finalObjective < initialObjective)) {
    os << LogIO::NORMAL3 << "Rejected terminal component relaxation: "
       << initialObjective << " -> " << finalObjective
       << LogIO::POST;
    return false;
  }

  const Double epsilon = std::numeric_limits<Double>::epsilon();
  Matrix<Float> relaxed(model.shape(), 0.0f);
  renderComponents(result, relaxed);
  Matrix<Float> candidateResidual =
      baseResidual - convolveComponents(relaxed, pointResponse);
  Double finalResidualNorm = 0.0;
  for (auto it = candidateResidual.begin(); it != candidateResidual.end(); ++it)
    finalResidualNorm += Double(*it) * Double(*it);
  const Double dataImprovement =
      (initialResidualNorm - finalResidualNorm)
      / std::max(initialResidualNorm, epsilon);

  os << LogIO::NORMAL << "RELAX_RMS_TRIAL initial_residual_norm="
     << initialResidualNorm
     << " trial_residual_norm=" << finalResidualNorm
     << " rms_ratio=" << std::sqrt(finalResidualNorm
          / std::max(initialResidualNorm, epsilon))
     << " data_improvement=" << dataImprovement
     << " accepted=" << (dataImprovement >= itsMinimumImprovement)
     << LogIO::POST;

  if (!(dataImprovement >= itsMinimumImprovement)) {
    os << LogIO::NORMAL << "Rejected terminal component relaxation: data "
       << "improvement " << dataImprovement << " is below minimum "
       << itsMinimumImprovement << LogIO::POST;
    return false;
  }

  model -= selected;
  model += relaxed;
  residualMatrix() = candidateResidual;
  Double movementSquared = 0.0;
  Double maximumMovement = 0.0;
  Int movedComponents = 0;
  for (size_t component = 0; component < components.size(); ++component) {
    const alglib::ae_int_t j = alglib::ae_int_t(3 * component);
    const Double dx = result[j + 1] - initial[j + 1];
    const Double dy = result[j + 2] - initial[j + 2];
    const Double movement = std::sqrt(dx * dx + dy * dy);
    movementSquared += movement * movement;
    maximumMovement = std::max(maximumMovement, movement);
    if (movement > 1.0e-6)
      ++movedComponents;
  }
  os << LogIO::NORMAL << "Accepted terminal relaxation of "
     << components.size() << " Högbom components: "
     << initialObjective << " -> " << finalObjective
     << " (l2 objective); data improvement " << dataImprovement
     << ", moved components " << movedComponents
     << ", RMS movement " << std::sqrt(movementSquared
          / std::max<size_t>(size_t(1), components.size())) << " pixels"
     << ", maximum movement " << maximumMovement << " pixels"
     << " in " << optimizerIterations << " optimizer iterations and "
     << optimizerEvaluations << " objective/gradient evaluations"
     << LogIO::POST;
  return true;
}

} // namespace casa
