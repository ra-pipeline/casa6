//# ComponentRelaxationMatrixCleaner.cc: terminal Högbom component relaxation
#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/scimath/Mathematics/FFTServer.h>

#include <algorithm>
#include <cstdint>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>

using namespace casacore;

namespace casa {

ComponentRelaxationMatrixCleaner::ComponentRelaxationMatrixCleaner()
  : itsConstraintRadiusBeams(0.5f),
    itsMaxActiveComponents(100),
    itsMaxOptimizerIterations(10000),
    itsPositiveFlux(true),
    itsOptimizerBlockIterations(5),
    itsRandomWalkSteps(0),
    itsRandomWalkRadiusPixels(-1.0f),
    itsRandomWalkCooling(0.7f),
    itsMovedComponentFraction(0.25f),
    itsRandomSeed(14844),
    itsPeakObjective(false),
    itsFixedFlux(false),
    itsAmplitudeRegularization(0.1f),
    itsPositionRegularization(0.1f),
    itsMinimumImprovement(0.001f),
    itsMaximumPeakRatio(0.0f),
    itsMaximumRoughnessRatio(0.0f),
    itsBacktrackSteps(4),
    itsBacktrackFactor(0.5f),
    itsAdaptiveRelaxationStart(false),
    itsRelaxationActivated(true),
    itsRapidProgressRmsRatio(0.25f),
    itsStalledProgressRmsRatio(0.78f),
    itsRmsNormalizationIterations(100),
    itsLastAccepted(false),
    itsLastInitialObjective(0.0),
    itsLastFinalObjective(0.0),
    itsLastInitialResidualNorm(0.0),
    itsLastFinalResidualNorm(0.0),
    itsLastOptimizerIterations(0),
    itsLastOptimizerEvaluations(0),
    itsLastAcceptedStepFraction(0.0)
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
      itsLastAccepted = false;
      itsLastInitialObjective = postHogbomResidualNorm;
      itsLastFinalObjective = postHogbomResidualNorm;
      itsLastInitialResidualNorm = postHogbomResidualNorm;
      itsLastFinalResidualNorm = postHogbomResidualNorm;
      itsLastOptimizerIterations = 0;
      itsLastOptimizerEvaluations = 0;
      itsLastAcceptedStepFraction = 0.0;
      return result;
    }
  }
  if (relaxMinorCycleComponents(model, modelAtStart))
    refreshPeakResidual();
  return result;
}

void ComponentRelaxationMatrixCleaner::setRelaxationControl(
    Float constraintRadiusBeams, Int maxActiveComponents,
    Int maxOptimizerIterations, Bool positiveFlux,
    Int optimizerBlockIterations, Int randomWalkSteps,
    Float randomWalkRadiusPixels, Float randomWalkCooling,
    Float movedComponentFraction, Int randomSeed, const String& objective,
    Bool fixedFlux, Float amplitudeRegularization,
    Float positionRegularization, Float minimumImprovement,
    Float maximumPeakRatio, Float maximumRoughnessRatio,
    Int backtrackSteps, Float backtrackFactor)
{
  itsConstraintRadiusBeams = std::max(0.0f, constraintRadiusBeams);
  itsMaxActiveComponents = std::max(1, maxActiveComponents);
  itsMaxOptimizerIterations = std::max(1, maxOptimizerIterations);
  itsPositiveFlux = positiveFlux;
  itsOptimizerBlockIterations = std::max(1, optimizerBlockIterations);
  itsRandomWalkSteps = std::max(0, randomWalkSteps);
  itsRandomWalkRadiusPixels = randomWalkRadiusPixels;
  itsRandomWalkCooling = std::min(1.0f, std::max(0.0f, randomWalkCooling));
  itsMovedComponentFraction = std::min(
      1.0f, std::max(0.0f, movedComponentFraction));
  itsRandomSeed = randomSeed;
  itsPeakObjective = objective == "peak";
  itsFixedFlux = fixedFlux;
  itsAmplitudeRegularization = std::max(0.0f, amplitudeRegularization);
  itsPositionRegularization = std::max(0.0f, positionRegularization);
  itsMinimumImprovement = std::max(0.0f, minimumImprovement);
  itsMaximumPeakRatio = std::max(0.0f, maximumPeakRatio);
  itsMaximumRoughnessRatio = std::max(0.0f, maximumRoughnessRatio);
  itsBacktrackSteps = std::max(0, backtrackSteps);
  itsBacktrackFactor = backtrackFactor > 0.0f && backtrackFactor < 1.0f
      ? backtrackFactor : 0.5f;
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

Double ComponentRelaxationMatrixCleaner::peakAbsolute(
    const Matrix<Float>& residual)
{
  Double peak = 0.0;
  for (auto it = residual.begin(); it != residual.end(); ++it)
    peak = std::max(peak, std::abs(Double(*it)));
  return peak;
}

Double ComponentRelaxationMatrixCleaner::normalizedRoughness(
    const Matrix<Float>& residual)
{
  Double norm = 0.0;
  Double gradientEnergy = 0.0;
  const Int nx = residual.shape()(0);
  const Int ny = residual.shape()(1);
  for (Int y = 0; y < ny; ++y) {
    for (Int x = 0; x < nx; ++x) {
      const Double value = residual(x, y);
      norm += value * value;
      if (x + 1 < nx) {
        const Double difference = residual(x + 1, y) - value;
        gradientEnergy += difference * difference;
      }
      if (y + 1 < ny) {
        const Double difference = residual(x, y + 1) - value;
        gradientEnergy += difference * difference;
      }
    }
  }
  return norm > 0.0 ? gradientEnergy / norm : 0.0;
}

double ComponentRelaxationMatrixCleaner::evaluate(
    const alglib::real_1d_array& x, const ObjectiveContext& context,
    alglib::real_1d_array* gradient)
{
  // A sub-pixel point is represented by four bilinear image-grid taps.  Both
  // objectives use only shifted samples of a precomputed point response; no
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

  auto addRegularization = [&](Double value) {
    if (context.regularizationScale <= 0.0)
      return value;
    for (Int component = 0; component < componentCount; ++component) {
      const Int j = 3 * component;
      const Double amplitudeDelta =
          x[j] - context.initialParameters[size_t(j)];
      const Double xDelta =
          x[j + 1] - context.initialParameters[size_t(j + 1)];
      const Double yDelta =
          x[j + 2] - context.initialParameters[size_t(j + 2)];
      const Double amplitudeScale = context.regularizationScale
          * context.amplitudeRegularization / context.amplitudeDenominator;
      const Double positionScale = context.regularizationScale
          * context.positionRegularization / context.positionDenominator;
      value += amplitudeScale * amplitudeDelta * amplitudeDelta
          + positionScale * (xDelta * xDelta + yDelta * yDelta);
      if (gradient != nullptr) {
        (*gradient)[j] += 2.0 * amplitudeScale * amplitudeDelta;
        (*gradient)[j + 1] += 2.0 * positionScale * xDelta;
        (*gradient)[j + 2] += 2.0 * positionScale * yDelta;
      }
    }
    return value;
  };

  const Int centerX = context.nx / 2;
  const Int centerY = context.ny / 2;
  auto wrap = [](Int value, Int size) {
    value %= size;
    return value < 0 ? value + size : value;
  };

  if (context.peakObjective) {
    Double peakResidual = 0.0;
    Double peakMagnitude = -1.0;
    Int peakX = 0;
    Int peakY = 0;
    for (Int y = 0; y < context.ny; ++y) {
      for (Int xPixel = 0; xPixel < context.nx; ++xPixel) {
        Double trialResidual = context.baseResidual(xPixel, y);
        for (const Tap& tap : taps) {
          const Int responseX = wrap(
              xPixel - (tap.x - centerX), context.nx);
          const Int responseY = wrap(
              y - (tap.y - centerY), context.ny);
          trialResidual -= tap.amplitude
              * context.pointResponse(responseX, responseY);
        }
        const Double magnitude = std::abs(trialResidual);
        if (magnitude > peakMagnitude) {
          peakMagnitude = magnitude;
          peakResidual = trialResidual;
          peakX = xPixel;
          peakY = y;
        }
      }
    }

    if (gradient != nullptr) {
      AlwaysAssert(gradient->length() == x.length(), AipsError);
      for (alglib::ae_int_t j = 0; j < x.length(); ++j)
        (*gradient)[j] = 0.0;
      const Double residualSign = peakResidual < 0.0 ? -1.0 : 1.0;
      for (const Tap& tap : taps) {
        const Int responseX = wrap(
            peakX - (tap.x - centerX), context.nx);
        const Int responseY = wrap(
            peakY - (tap.y - centerY), context.ny);
        const Double amplitudeGradient = -residualSign
            * context.pointResponse(responseX, responseY);
        const Int j = 3 * tap.component;
        const Double flux = x[j];
        (*gradient)[j] += tap.weight * amplitudeGradient;
        (*gradient)[j + 1] += flux * tap.dWeightDx * amplitudeGradient;
        (*gradient)[j + 2] += flux * tap.dWeightDy * amplitudeGradient;
      }
    }
    return addRegularization(peakMagnitude);
  }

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
  return addRegularization(value);
}

bool ComponentRelaxationMatrixCleaner::relaxMinorCycleComponents(
    Matrix<Float>& model, const Matrix<Float>& modelAtStart)
{
  LogIO os(LogOrigin("ComponentRelaxationMatrixCleaner",
                     "relaxMinorCycleComponents", WHERE));
  itsLastAccepted = false;
  itsLastAcceptedStepFraction = 0.0;
  itsLastOptimizerIterations = 0;
  itsLastOptimizerEvaluations = 0;
  itsLastInitialResidualNorm = 0.0;
  for (auto it = residualMatrix().begin(); it != residualMatrix().end(); ++it)
    itsLastInitialResidualNorm += Double(*it) * Double(*it);
  itsLastFinalResidualNorm = itsLastInitialResidualNorm;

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
    lower[j] = itsFixedFlux
        ? initial[j]
        : (itsPositiveFlux ? 0.0 : -std::numeric_limits<double>::max());
    upper[j] = itsFixedFlux
        ? initial[j] : std::numeric_limits<double>::max();
    lower[j + 1] = std::max(0.0, components[i].x - trust);
    upper[j + 1] = std::min(Double(nx - 1), components[i].x + trust);
    lower[j + 2] = std::max(0.0, components[i].y - trust);
    upper[j + 2] = std::min(Double(ny - 1), components[i].y + trust);
    selected(Int(components[i].x), Int(components[i].y)) += Float(components[i].flux);
  }

  Matrix<Float> baseResidual = residualMatrix() + convolveWithPsf(selected);
  Matrix<Float> centeredPoint(model.shape(), 0.0f);
  centeredPoint(nx / 2, ny / 2) = 1.0f;
  // These are the only FFT-based preparations needed by the optimizer.  The
  // final accepted residual is still formed with convolveWithPsf() below so it
  // remains identical to the normal CASA residual convention.
  const Matrix<Float> pointResponse = convolveWithPsf(centeredPoint);
  Double baseResidualNorm = 0.0;
  for (auto it = baseResidual.begin(); it != baseResidual.end(); ++it)
    baseResidualNorm += Double(*it) * Double(*it);
  ObjectiveContext context{correlate(baseResidual, pointResponse),
      correlate(pointResponse, pointResponse), baseResidual, pointResponse,
      baseResidualNorm, nx, ny, itsPeakObjective, {}, 1.0, 1.0, 0.0,
      itsAmplitudeRegularization, itsPositionRegularization};
  context.initialParameters.resize(size_t(n));
  Double initialAmplitudeEnergy = 0.0;
  for (alglib::ae_int_t j = 0; j < n; ++j)
    context.initialParameters[size_t(j)] = initial[j];
  for (size_t component = 0; component < components.size(); ++component) {
    const Double flux = initial[alglib::ae_int_t(3 * component)];
    initialAmplitudeEnergy += flux * flux;
  }
  context.amplitudeDenominator = std::max(
      initialAmplitudeEnergy, std::numeric_limits<Double>::epsilon());
  context.positionDenominator = std::max(
      Double(components.size()) * trust * trust,
      std::numeric_limits<Double>::epsilon());
  itsLastInitialObjective = evaluate(initial, context);
  context.regularizationScale = std::max(
      std::abs(itsLastInitialObjective),
      std::numeric_limits<Double>::epsilon());
  itsLastInitialObjective = evaluate(initial, context);

  // Alternate short runs of ALGLIB's constrained gradient optimizer with
  // reproducible, bounded position walks.  A walk is allowed to increase the
  // objective temporarily so it can leave the current basin, while `result`
  // always retains the best state seen anywhere in the search.
  const Double initialWalkRadius = itsRandomWalkRadiusPixels >= 0.0f
      ? itsRandomWalkRadiusPixels
      : std::min<Double>(1.0, std::max<Double>(0.05, 0.1 * getterPsfWidth()));

  std::uint32_t randomSeed = std::uint32_t(itsRandomSeed);
  for (const Component& component : components) {
    randomSeed = randomSeed * 1664525u
        + std::uint32_t(Int(component.x)) * 1013904223u
        + std::uint32_t(Int(component.y));
  }
  std::mt19937 randomGenerator(randomSeed);
  std::uniform_real_distribution<Double> unitInterval(0.0, 1.0);
  std::vector<size_t> componentOrder(components.size());
  std::iota(componentOrder.begin(), componentOrder.end(), size_t(0));
  const size_t movedComponentCount = size_t(std::ceil(
      itsMovedComponentFraction * components.size()));

  alglib::real_1d_array current = initial;
  alglib::real_1d_array result = initial;
  Double bestObjective = itsLastInitialObjective;
  Double walkRadius = initialWalkRadius;
  Int remainingIterations = itsMaxOptimizerIterations;
  while (remainingIterations > 0) {
    // With walks disabled, use one uninterrupted MINBLEIC solve.  Besides
    // avoiding all walk work, this preserves the optimizer's history instead
    // of recreating its state after every nominal block.
    const Int blockIterations = itsRandomWalkSteps == 0
        ? remainingIterations
        : std::min(itsOptimizerBlockIterations, remainingIterations);
    alglib::minbleicstate state;
    alglib::minbleicreport report;
    alglib::minbleiccreate(current, state);
    alglib::minbleicsetbc(state, lower, upper);
    alglib::minbleicsetcond(
        state, 1.0e-6, 1.0e-8, 1.0e-5, blockIterations);
    alglib::minbleicoptimize(state, objectiveGradient, nullptr, &context);
    alglib::real_1d_array locallyRelaxed;
    alglib::minbleicresults(state, locallyRelaxed, report);
    itsLastOptimizerIterations += Int(report.iterationscount);
    itsLastOptimizerEvaluations += Int(report.nfev);
    current = locallyRelaxed;

    const Double localObjective = evaluate(current, context);
    if (localObjective < bestObjective) {
      result = current;
      bestObjective = localObjective;
    }

    remainingIterations -= blockIterations;
    if (remainingIterations <= 0)
      break;

    if (itsRandomWalkSteps == 0 || movedComponentCount == 0
        || walkRadius == 0.0)
      continue;
    const Double stepRadius = walkRadius
        / std::sqrt(Double(itsRandomWalkSteps));
    for (Int walk = 0; walk < itsRandomWalkSteps; ++walk) {
      std::shuffle(componentOrder.begin(), componentOrder.end(), randomGenerator);
      for (size_t order = 0; order < movedComponentCount; ++order) {
        const size_t component = componentOrder[order];
        const alglib::ae_int_t j = alglib::ae_int_t(3 * component);
        const Double angle = 2.0 * std::acos(-1.0)
            * unitInterval(randomGenerator);
        const Double radius = stepRadius
            * std::sqrt(unitInterval(randomGenerator));
        current[j + 1] = std::min(upper[j + 1], std::max(lower[j + 1],
            current[j + 1] + radius * std::cos(angle)));
        current[j + 2] = std::min(upper[j + 2], std::max(lower[j + 2],
            current[j + 2] + radius * std::sin(angle)));
      }
    }
    walkRadius *= itsRandomWalkCooling;
  }

  itsLastFinalObjective = evaluate(result, context);
  if (!std::isfinite(itsLastFinalObjective) ||
      !(itsLastFinalObjective < itsLastInitialObjective)) {
    os << LogIO::NORMAL3 << "Rejected terminal component relaxation: "
       << itsLastInitialObjective << " -> " << itsLastFinalObjective
       << LogIO::POST;
    return false;
  }

  const Double initialPeak = peakAbsolute(residualMatrix());
  const Double initialRoughness = normalizedRoughness(residualMatrix());
  const Double initialDataObjective = itsPeakObjective
      ? initialPeak : itsLastInitialResidualNorm;
  const Double epsilon = std::numeric_limits<Double>::epsilon();
  Matrix<Float> relaxed(model.shape(), 0.0f);
  Matrix<Float> candidateResidual(model.shape(), 0.0f);
  Double acceptedDataImprovement = 0.0;
  Double acceptedPeakRatio = 0.0;
  Double acceptedRoughnessRatio = 0.0;
  Bool accepted = false;
  Double stepFraction = 1.0;
  for (Int attempt = 0; attempt <= itsBacktrackSteps; ++attempt) {
    alglib::real_1d_array trial = initial;
    for (alglib::ae_int_t j = 0; j < n; ++j)
      trial[j] = initial[j] + stepFraction * (result[j] - initial[j]);

    const Double trialObjective = evaluate(trial, context);
    Matrix<Float> trialRelaxed(model.shape(), 0.0f);
    renderComponents(trial, trialRelaxed);
    Matrix<Float> trialResidual =
        baseResidual - convolveWithPsf(trialRelaxed);
    Double trialResidualNorm = 0.0;
    for (auto it = trialResidual.begin(); it != trialResidual.end(); ++it)
      trialResidualNorm += Double(*it) * Double(*it);
    const Double trialPeak = peakAbsolute(trialResidual);
    const Double trialRoughness = normalizedRoughness(trialResidual);
    const Double trialDataObjective = itsPeakObjective
        ? trialPeak : trialResidualNorm;
    const Double objectiveImprovement =
        (itsLastInitialObjective - trialObjective)
        / std::max(std::abs(itsLastInitialObjective), epsilon);
    const Double dataImprovement =
        (initialDataObjective - trialDataObjective)
        / std::max(std::abs(initialDataObjective), epsilon);
    const Double peakRatio = trialPeak / std::max(initialPeak, epsilon);
    const Double roughnessRatio =
        trialRoughness / std::max(initialRoughness, epsilon);
    const Bool objectiveFailed = !std::isfinite(trialObjective)
        || !(trialObjective < itsLastInitialObjective);
    const Bool improvementFailed =
        !(dataImprovement >= itsMinimumImprovement);
    const Bool peakFailed = itsMaximumPeakRatio > 0.0f
        && trialPeak > Double(itsMaximumPeakRatio) * initialPeak;
    const Bool roughnessFailed = itsMaximumRoughnessRatio > 0.0f
        && trialRoughness
            > Double(itsMaximumRoughnessRatio) * initialRoughness;

    os << LogIO::NORMAL << "RELAX_RMS_TRIAL step_fraction=" << stepFraction
       << " initial_residual_norm=" << itsLastInitialResidualNorm
       << " trial_residual_norm=" << trialResidualNorm
       << " rms_ratio=" << std::sqrt(trialResidualNorm
            / std::max(itsLastInitialResidualNorm, epsilon))
       << " objective_ratio=" << trialObjective
            / std::max(std::abs(itsLastInitialObjective), epsilon)
       << " data_improvement=" << dataImprovement
       << " objective_failed=" << objectiveFailed
       << " improvement_failed=" << improvementFailed
       << " peak_failed=" << peakFailed
       << " roughness_failed=" << roughnessFailed
       << " accepted=" << (!objectiveFailed && !improvementFailed
            && !peakFailed && !roughnessFailed)
       << LogIO::POST;

    if (!objectiveFailed && !improvementFailed
        && !peakFailed && !roughnessFailed) {
      result = trial;
      relaxed = trialRelaxed;
      candidateResidual = trialResidual;
      itsLastFinalObjective = trialObjective;
      itsLastFinalResidualNorm = trialResidualNorm;
      itsLastAcceptedStepFraction = stepFraction;
      acceptedDataImprovement = dataImprovement;
      acceptedPeakRatio = peakRatio;
      acceptedRoughnessRatio = roughnessRatio;
      accepted = true;
      break;
    }

    os << LogIO::NORMAL << "Rejected component-relaxation step fraction "
       << stepFraction << " (backtracking attempt " << attempt + 1
       << " of " << itsBacktrackSteps + 1 << "): objective improvement "
       << objectiveImprovement << ", data improvement " << dataImprovement
       << " (minimum " << itsMinimumImprovement << "), peak ratio "
       << peakRatio << " (maximum " << itsMaximumPeakRatio
       << "), roughness ratio " << roughnessRatio << " (maximum "
       << itsMaximumRoughnessRatio << ")" << LogIO::POST;
    stepFraction *= Double(itsBacktrackFactor);
  }

  if (!accepted) {
    os << LogIO::NORMAL << "Rejected terminal component relaxation after "
       << itsBacktrackSteps + 1 << " candidate step fractions"
       << LogIO::POST;
    itsLastFinalResidualNorm = itsLastInitialResidualNorm;
    return false;
  }

  model -= selected;
  model += relaxed;
  residualMatrix() = candidateResidual;
  itsLastAccepted = true;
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
     << itsLastInitialObjective << " -> " << itsLastFinalObjective
     << " (" << (itsPeakObjective ? "peak" : "l2") << " objective)"
     << "; accepted step fraction " << itsLastAcceptedStepFraction
     << ", data improvement " << acceptedDataImprovement
     << ", peak ratio " << acceptedPeakRatio
     << ", roughness ratio " << acceptedRoughnessRatio
     << ", moved components " << movedComponents
     << ", RMS movement " << std::sqrt(movementSquared
          / std::max<size_t>(size_t(1), components.size())) << " pixels"
     << ", maximum movement " << maximumMovement << " pixels"
     << " in " << itsLastOptimizerIterations << " optimizer iterations and "
     << itsLastOptimizerEvaluations << " objective/gradient evaluations"
     << LogIO::POST;
  return true;
}

} // namespace casa
