//# PointComponentOptimizer.cc: shared sub-pixel point-component optimization
#include <synthesis/MeasurementEquations/PointComponentOptimizer.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/scimath/Mathematics/FFTServer.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

using namespace casacore;

namespace casa {

Double PointComponentOptimizer::squaredNorm(const Matrix<Float>& image)
{
  Double value = 0.0;
  for (auto it = image.begin(); it != image.end(); ++it)
    value += Double(*it) * Double(*it);
  return value;
}

Bool PointComponentOptimizer::preferDirectConvolution(
    uInt64 imagePixels, uInt64 occupiedPixels)
{
  if (occupiedPixels == 0) return true;
  // CASA FFTServer benchmarks put the crossover at about 20 occupied taps
  // through 256^2 and about 10 taps for larger images. Keep the boundary
  // conservative so small timing variations select FFT near a tie.
  const uInt64 maximumDirectTaps = imagePixels <= 256u * 256u ? 20u : 10u;
  return occupiedPixels <= maximumDirectTaps;
}

Matrix<Float> PointComponentOptimizer::convolveComponentsDirect(
    const Matrix<Float>& components, const Matrix<Float>& pointResponse)
{
  AlwaysAssert(components.shape() == pointResponse.shape(), AipsError);
  const Int nx = components.shape()(0);
  const Int ny = components.shape()(1);
  const Int centerX = nx / 2;
  const Int centerY = ny / 2;
  Matrix<Float> result(components.shape(), 0.0f);

  // Circular convolution preserves the boundary convention of the FFT path.
  for (Int componentY = 0; componentY < ny; ++componentY) {
    for (Int componentX = 0; componentX < nx; ++componentX) {
      const Float amplitude = components(componentX, componentY);
      if (amplitude == 0.0f) continue;
      const Int shiftX = componentX - centerX;
      const Int shiftY = componentY - centerY;
      for (Int responseY = 0; responseY < ny; ++responseY) {
        Int outputY = responseY + shiftY;
        if (outputY < 0) outputY += ny;
        else if (outputY >= ny) outputY -= ny;
        for (Int responseX = 0; responseX < nx; ++responseX) {
          Int outputX = responseX + shiftX;
          if (outputX < 0) outputX += nx;
          else if (outputX >= nx) outputX -= nx;
          result(outputX, outputY) +=
              amplitude * pointResponse(responseX, responseY);
        }
      }
    }
  }
  return result;
}

Matrix<Float> PointComponentOptimizer::convolveComponents(
    const Matrix<Float>& components, const Matrix<Float>& pointResponse,
    const Convolver& convolve)
{
  uInt64 occupiedPixels = 0;
  for (auto value = components.begin(); value != components.end(); ++value)
    if (*value != 0.0f) ++occupiedPixels;
  if (preferDirectConvolution(components.nelements(), occupiedPixels))
    return convolveComponentsDirect(components, pointResponse);
  return convolve(components);
}

void PointComponentOptimizer::render(
    const std::vector<Component>& components, Matrix<Float>& image)
{
  image = 0.0f;
  const Int nx = image.shape()(0);
  const Int ny = image.shape()(1);
  for (const auto& component : components) {
    const Double px = std::min<Double>(nx - 1,
        std::max<Double>(0.0, component.x));
    const Double py = std::min<Double>(ny - 1,
        std::max<Double>(0.0, component.y));
    const Int x0 = Int(std::floor(px));
    const Int y0 = Int(std::floor(py));
    const Int x1 = std::min(nx - 1, x0 + 1);
    const Int y1 = std::min(ny - 1, y0 + 1);
    const Double dx = px - x0;
    const Double dy = py - y0;
    image(x0, y0) += Float(component.flux * (1.0 - dx) * (1.0 - dy));
    image(x1, y0) += Float(component.flux * dx * (1.0 - dy));
    image(x0, y1) += Float(component.flux * (1.0 - dx) * dy);
    image(x1, y1) += Float(component.flux * dx * dy);
  }
}

void PointComponentOptimizer::objectiveGradient(
    const alglib::real_1d_array& x, double& value,
    alglib::real_1d_array& gradient, void* ptr)
{
  const ObjectiveContext& context = *static_cast<ObjectiveContext*>(ptr);
  value = evaluate(x, context, &gradient);
}

double PointComponentOptimizer::evaluate(
    const alglib::real_1d_array& x, const ObjectiveContext& context,
    alglib::real_1d_array* gradient)
{
  const Int componentCount = Int(x.length() / 3);
  context.taps.clear();
  context.taps.reserve(4 * componentCount);
  for (Int component = 0; component < componentCount; ++component) {
    const Int j = 3 * component;
    const Double flux = x[j];
    const Double px = std::min<Double>(context.nx - 1,
        std::max<Double>(0.0, x[j + 1]));
    const Double py = std::min<Double>(context.ny - 1,
        std::max<Double>(0.0, x[j + 2]));
    const Int x0 = Int(std::floor(px));
    const Int y0 = Int(std::floor(py));
    const Int x1 = std::min(context.nx - 1, x0 + 1);
    const Int y1 = std::min(context.ny - 1, y0 + 1);
    const Double dx = px - x0;
    const Double dy = py - y0;
    const Double weights[4] = {(1.0 - dx) * (1.0 - dy),
        dx * (1.0 - dy), (1.0 - dx) * dy, dx * dy};
    const Double derivativesX[4] = {-(1.0 - dy), 1.0 - dy, -dy, dy};
    const Double derivativesY[4] = {-(1.0 - dx), -dx, 1.0 - dx, dx};
    const Int tapX[4] = {x0, x1, x0, x1};
    const Int tapY[4] = {y0, y0, y1, y1};
    for (Int tap = 0; tap < 4; ++tap)
      context.taps.push_back({component, tapX[tap], tapY[tap],
          flux * weights[tap], weights[tap], derivativesX[tap],
          derivativesY[tap]});
  }
  const auto& taps = context.taps;

  const Int centerX = context.nx / 2;
  const Int centerY = context.ny / 2;
  auto wrap = [](Int value, Int size) {
    value %= size;
    return value < 0 ? value + size : value;
  };

  const size_t tapCount = taps.size();
  const Bool cacheShapeIsValid = context.cachedTapX.size() == tapCount;
  std::vector<unsigned char> changed(tapCount, !cacheShapeIsValid);
  if (!cacheShapeIsValid) {
    context.cachedTapX.resize(tapCount);
    context.cachedTapY.resize(tapCount);
    context.cachedResidualCorrelation.resize(tapCount);
    context.cachedGramUpper.assign(tapCount * tapCount, 0.0);
  }
  for (size_t tap = 0; tap < tapCount; ++tap) {
    if (cacheShapeIsValid
        && (context.cachedTapX[tap] != taps[tap].x
            || context.cachedTapY[tap] != taps[tap].y))
      changed[tap] = true;
    if (changed[tap]) {
      context.cachedTapX[tap] = taps[tap].x;
      context.cachedTapY[tap] = taps[tap].y;
      const Int lagX = wrap(taps[tap].x - centerX, context.nx);
      const Int lagY = wrap(taps[tap].y - centerY, context.ny);
      context.cachedResidualCorrelation[tap] =
          context.residualPsfCorrelation(lagX, lagY);
    }
  }
  for (size_t a = 0; a < tapCount; ++a) {
    for (size_t b = a; b < tapCount; ++b) {
      if (changed[a] || changed[b]) {
        const Int forwardX = wrap(taps[b].x - taps[a].x, context.nx);
        const Int forwardY = wrap(taps[b].y - taps[a].y, context.ny);
        Double gram = context.psfAutocorrelation(forwardX, forwardY);
        if (a != b) {
          // A real PSF autocorrelation is symmetric. Average both stored
          // directions so the cached symmetric matrix also absorbs any
          // floating-point asymmetry introduced by the FFT.
          const Int reverseX = wrap(taps[a].x - taps[b].x, context.nx);
          const Int reverseY = wrap(taps[a].y - taps[b].y, context.ny);
          gram = 0.5 * (gram
              + context.psfAutocorrelation(reverseX, reverseY));
        }
        context.cachedGramUpper[a * tapCount + b] = gram;
      }
    }
  }

  context.tapAmplitudes.resize(tapCount);
  context.gramTimesAmplitude.assign(tapCount, 0.0);
  for (size_t a = 0; a < tapCount; ++a)
    context.tapAmplitudes[a] = taps[a].amplitude;

  // Multiply by the cached symmetric Gram matrix while visiting each
  // off-diagonal pair only once. This replaces two directional correlation
  // lookups and two products in the former full double loop.
  for (size_t a = 0; a < tapCount; ++a) {
    const Double diagonal = context.cachedGramUpper[a * tapCount + a];
    context.gramTimesAmplitude[a] +=
        diagonal * context.tapAmplitudes[a];
    for (size_t b = a + 1; b < tapCount; ++b) {
      const Double gram = context.cachedGramUpper[a * tapCount + b];
      context.gramTimesAmplitude[a] += gram * context.tapAmplitudes[b];
      context.gramTimesAmplitude[b] += gram * context.tapAmplitudes[a];
    }
  }

  Double value = context.baseResidualNorm;
  if (gradient != nullptr) context.amplitudeGradient.resize(tapCount);
  for (size_t a = 0; a < tapCount; ++a) {
    value -= 2.0 * context.tapAmplitudes[a]
        * context.cachedResidualCorrelation[a];
    value += context.tapAmplitudes[a] * context.gramTimesAmplitude[a];
    if (gradient != nullptr)
      context.amplitudeGradient[a] =
          -2.0 * context.cachedResidualCorrelation[a]
          + 2.0 * context.gramTimesAmplitude[a];
  }

  if (gradient != nullptr) {
    AlwaysAssert(gradient->length() == x.length(), AipsError);
    for (alglib::ae_int_t j = 0; j < x.length(); ++j)
      (*gradient)[j] = 0.0;
    for (size_t tap = 0; tap < taps.size(); ++tap) {
      const Int j = 3 * taps[tap].component;
      const Double flux = x[j];
      (*gradient)[j] +=
          taps[tap].weight * context.amplitudeGradient[tap];
      (*gradient)[j + 1] += flux * taps[tap].dWeightDx
          * context.amplitudeGradient[tap];
      (*gradient)[j + 2] += flux * taps[tap].dWeightDy
          * context.amplitudeGradient[tap];
    }
  }
  return value;
}

PointComponentOptimizer::Result PointComponentOptimizer::optimize(
    const Matrix<Float>& currentResidual,
    const std::vector<Component>& components,
    Double constraintRadiusPixels, Double minimumImprovement,
    const Convolver& convolve, Int maximumIterations,
    const Matrix<Float>* suppliedPointResponse,
    const Matrix<Float>* suppliedBaseResidual) const
{
  Result output;
  output.components = components;
  output.selectedModel.resize(currentResidual.shape());
  output.fittedModel.resize(currentResidual.shape());
  output.residual = currentResidual.copy();
  if (components.empty()) return output;

  render(components, output.selectedModel);
  const Int nx = currentResidual.shape()(0);
  const Int ny = currentResidual.shape()(1);
  Matrix<Float> computedPointResponse;
  if (suppliedPointResponse == nullptr) {
    Matrix<Float> centeredPoint(currentResidual.shape(), 0.0f);
    centeredPoint(nx / 2, ny / 2) = 1.0f;
    computedPointResponse = convolve(centeredPoint);
    suppliedPointResponse = &computedPointResponse;
  }
  AlwaysAssert(suppliedPointResponse->shape() == currentResidual.shape(),
      AipsError);
  const Matrix<Float>& pointResponse = *suppliedPointResponse;
  if (suppliedBaseResidual != nullptr)
    AlwaysAssert(suppliedBaseResidual->shape() == currentResidual.shape(),
        AipsError);
  const Matrix<Float> baseResidual = suppliedBaseResidual != nullptr
      ? suppliedBaseResidual->copy()
      : currentResidual
          + convolveComponents(output.selectedModel, pointResponse, convolve);

  // Both correlations use the same point response. Transform it once rather
  // than three times through two independent correlation calculations.
  FFTServer<Float, Complex> correlationFft(currentResidual.shape());
  Matrix<Complex> baseTransform, responseTransform;
  correlationFft.fft0(baseTransform, baseResidual);
  correlationFft.fft0(responseTransform, pointResponse);
  Matrix<Complex> residualProduct =
      baseTransform * conj(responseTransform);
  Matrix<Float> residualPsfCorrelation(currentResidual.shape());
  correlationFft.fft0(residualPsfCorrelation, residualProduct, false);
  Matrix<Complex> responseProduct =
      responseTransform * conj(responseTransform);
  Matrix<Float> psfAutocorrelation(currentResidual.shape());
  correlationFft.fft0(psfAutocorrelation, responseProduct, false);
  ObjectiveContext context{std::move(residualPsfCorrelation),
      std::move(psfAutocorrelation), squaredNorm(baseResidual), nx, ny};

  alglib::real_1d_array initial, lower, upper, scale;
  const alglib::ae_int_t n = alglib::ae_int_t(3 * components.size());
  initial.setlength(n);
  lower.setlength(n);
  upper.setlength(n);
  scale.setlength(n);
  Double maximumInitialFlux = 0.0;
  for (const auto& component : components)
    maximumInitialFlux = std::max(maximumInitialFlux,
        std::abs(component.flux));
  const Double fluxScaleFloor = std::max(
      maximumInitialFlux * 1.0e-3,
      std::sqrt(std::numeric_limits<Double>::epsilon()));
  const Double positionScale = constraintRadiusPixels > 0.0
      ? constraintRadiusPixels : 1.0;
  for (size_t i = 0; i < components.size(); ++i) {
    const alglib::ae_int_t j = alglib::ae_int_t(3 * i);
    initial[j] = components[i].flux;
    initial[j + 1] = components[i].x;
    initial[j + 2] = components[i].y;
    scale[j] = std::max(std::abs(components[i].flux), fluxScaleFloor);
    scale[j + 1] = positionScale;
    scale[j + 2] = positionScale;
    // Preserve the CLEAN component's sign.  Continuum relaxation supplies
    // positive components, while spectral-line Högbom tables may represent
    // either emission or absorption.
    if (components[i].flux >= 0.0) {
      lower[j] = 0.0;
      upper[j] = std::numeric_limits<double>::max();
    } else {
      lower[j] = -std::numeric_limits<double>::max();
      upper[j] = 0.0;
    }
    lower[j + 1] = std::max(0.0, components[i].x - constraintRadiusPixels);
    upper[j + 1] = std::min(Double(nx - 1),
        components[i].x + constraintRadiusPixels);
    lower[j + 2] = std::max(0.0, components[i].y - constraintRadiusPixels);
    upper[j + 2] = std::min(Double(ny - 1),
        components[i].y + constraintRadiusPixels);
  }

  output.initialObjective = evaluate(initial, context);
  alglib::minbleicstate state;
  alglib::minbleicreport report;
  alglib::minbleiccreate(initial, state);
  alglib::minbleicsetbc(state, lower, upper);
  alglib::minbleicsetscale(state, scale);
  alglib::minbleicsetprecscale(state);
  alglib::minbleicsetcond(state, 1.0e-6, 1.0e-8, 1.0e-5,
      std::max<Int>(1, maximumIterations));
  alglib::minbleicoptimize(state, objectiveGradient, nullptr, &context);
  alglib::real_1d_array result;
  alglib::minbleicresults(state, result, report);
  output.iterations = Int(report.iterationscount);
  output.evaluations = Int(report.nfev);
  output.finalObjective = evaluate(result, context);
  if (!std::isfinite(output.finalObjective)
      || !(output.finalObjective < output.initialObjective))
    return output;

  for (size_t i = 0; i < output.components.size(); ++i) {
    const alglib::ae_int_t j = alglib::ae_int_t(3 * i);
    output.components[i] = {result[j], result[j + 1], result[j + 2]};
  }
  render(output.components, output.fittedModel);
  output.residual = baseResidual
      - convolveComponents(output.fittedModel, pointResponse, convolve);
  output.initialResidualNorm = squaredNorm(currentResidual);
  output.finalResidualNorm = squaredNorm(output.residual);
  const Double epsilon = std::numeric_limits<Double>::epsilon();
  output.dataImprovement =
      (output.initialResidualNorm - output.finalResidualNorm)
      / std::max(output.initialResidualNorm, epsilon);
  output.accepted = output.dataImprovement >= minimumImprovement;
  return output;
}

} // namespace casa
