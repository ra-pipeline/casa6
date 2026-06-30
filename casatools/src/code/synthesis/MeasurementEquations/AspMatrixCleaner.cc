//# AspMatrixCleaner.cc: Minor Cycle for Asp deconvolution — STL-only port.
//#
//# Casacore-free rewrite, swapped into the tree (development copy kept under
//# asp-migration/port/). Pairs with AspMatrixCleaner.h. Logging (LogIO) is dropped; the
//# numerics are faithful to the original. All images are row-major (ny,nx)
//# asp::Array2D; the (x,y)->(y,x) index transpose vs casacore is applied
//# throughout. FFT/array/Gaussian ops use the validated AspFFT/AspArray/AspScales.
//#
//# STATUS: fully ported, swapped into the tree, building under -std=c++23, and
//# exercised end-to-end (test_onefield_asp). Every method is implemented,
//# including the algorithmic hearts maxDirtyConvInitScales() and
//# getActiveSetAspen() (the latter wraps the ALGLIB L-BFGS objective in
//# objfunc_alglib.h). No stubs remain.

#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>
#include <synthesis/MeasurementEquations/objfunc_alglib.h>  // ALGLIB objective (vendored)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numeric>
#include <stdexcept>

namespace casa { //# NAMESPACE CASA - BEGIN

using asp::Array2D;
using asp::Box;
using asp::Pos2;
using CFloat = std::complex<float>;

namespace {
// Clamp an (inclusive) box to [0,nx-1]x[0,ny-1], mirroring LCBox::verify for the
// centered boxes used by aspclean (blc/trc derived from an interior peak).
inline Box verifyBox(long bx, long by, long tx, long ty,
                     std::size_t nx, std::size_t ny) {
  if (bx < 0) bx = 0;
  if (by < 0) by = 0;
  if (tx > long(nx) - 1) tx = long(nx) - 1;
  if (ty > long(ny) - 1) ty = long(ny) - 1;
  if (tx < bx) tx = bx;
  if (ty < by) ty = by;
  return Box{std::size_t(bx), std::size_t(by), std::size_t(tx), std::size_t(ty)};
}
}  // namespace

//# =========================================================================
//# ctor / dtor
//# =========================================================================
AspMatrixCleaner::AspMatrixCleaner() {
  // env override for the normalization method (default 1), as in the original.
  if (const char* e = std::getenv("ASP_NORM")) {
    const int v = std::atoi(e);
    if (v != 0 || e[0] == '0') itsNormMethod = v;
  }
}

AspMatrixCleaner::~AspMatrixCleaner() {
  destroyAspScales();
  destroyInitMasks();
  destroyInitScales();
}

//# =========================================================================
//# control
//# =========================================================================
bool AspMatrixCleaner::setaspcontrol(int niter, float gain,
                                     double aThreshold, double fThreshold) {
  itsMaxNiter = niter;
  itsGain = gain;
  itsThreshold = aThreshold;       // Jy
  itsFracThreshold = fThreshold;   // fraction of peak (driver passes 0)
  return true;
}

float AspMatrixCleaner::threshold() const {
  // No speedup path is ever enabled for Asp.
  return std::max(float(itsFracThreshold * itsMaximumResidual),
                  float(itsThreshold));
}

int AspMatrixCleaner::index(int scale, int otherscale) {
  if (otherscale > scale) return scale + itsNscales * (otherscale + 1);
  return otherscale + itsNscales * (scale + 1);
}

//# =========================================================================
//# absorbed MatrixCleaner peak finders
//# =========================================================================
bool AspMatrixCleaner::findMaxAbs(const FArray& a, float& maxAbs, Pos2& posMax) {
  float minVal, maxVal;
  Pos2 pmin, pmax;
  asp::minMax(minVal, maxVal, pmin, pmax, a);
  maxAbs = maxVal;
  posMax = pmax;
  if (std::abs(minVal) > std::abs(maxVal)) {
    maxAbs = minVal;
    posMax = pmin;
  }
  return true;
}

bool AspMatrixCleaner::findMaxAbsMask(const FArray& a, const FArray& mask,
                                      float& maxAbs, Pos2& posMax) {
  float minVal, maxVal;
  Pos2 pmin, pmax;
  asp::minMaxMasked(minVal, maxVal, pmin, pmax, a, mask);
  maxAbs = maxVal;
  posMax = pmax;
  if (std::abs(minVal) > std::abs(maxVal)) {
    maxAbs = minVal;
    posMax = pmin;
  }
  return true;
}

bool AspMatrixCleaner::findPSFMaxAbs(const FArray& a, float& maxAbs,
                                     Pos2& posMax, int supportSize) {
  const long nx = long(a.nx()), ny = long(a.ny());
  posMax = {0, 0};
  maxAbs = 0.0f;
  float maxVal = 0.0f;
  const long blc0 = (nx > supportSize) ? nx / 2 - supportSize / 2 : 0;
  const long blc1 = (ny > supportSize) ? ny / 2 - supportSize / 2 : 0;
  const long trc0 = (nx > supportSize) ? nx / 2 + supportSize / 2 : nx - 1;
  const long trc1 = (ny > supportSize) ? ny / 2 + supportSize / 2 : ny - 1;
  for (long j = blc1; j < trc1; ++j)
    for (long i = blc0; i < trc0; ++i) {
      const float v = std::abs(a(std::size_t(j), std::size_t(i)));
      if (v > maxVal) {
        maxVal = v;
        posMax = {std::size_t(i), std::size_t(j)};
      }
    }
  maxAbs = maxVal;
  return true;
}

bool AspMatrixCleaner::validatePsf(const FArray& psf) {
  float maxPsf = 0.0f;
  itsPositionPeakPsf = {0, 0};
  const int support = [&] {
    const float psfBeam = 4.0f, nBeams = 20.0f, maxScaleSize = 0.0f;
    int ps = int(std::sqrt(psfBeam * psfBeam + maxScaleSize * maxScaleSize) * nBeams);
    if (ps < int(psfBeam * nBeams)) ps = int(psfBeam * nBeams);
    if (ps > int(psf.nx()) || ps > int(psf.ny()))
      ps = int(std::min(psf.nx(), psf.ny()));
    if (ps % 2 != 0) ps -= 1;
    return ps;
  }();
  findPSFMaxAbs(psf, maxPsf, itsPositionPeakPsf, support);
  return true;
}

//# =========================================================================
//# psf / dirty / mask setup (absorbed)
//# =========================================================================
void AspMatrixCleaner::setPsf(const FArray& psf) {
  validatePsf(psf);
  psfNx = psf.nx();
  psfNy = psf.ny();
  itsXfr = std::make_shared<CArray>(psfNy, asp::r2cColumns(psfNx));
  asp::forwardR2C(psf.data(), itsXfr->data(), psfNx, psfNy);
}

void AspMatrixCleaner::setDirty(const FArray& dirty) {
  itsDirty = std::make_shared<FArray>(dirty);
}

void AspMatrixCleaner::setOrigDirty(const FArray& dirty) {
  itsOrigDirty = std::make_shared<FArray>(dirty);
}

//# =========================================================================
//# scale machinery
//# =========================================================================
void AspMatrixCleaner::makeInitScaleImage(FArray& iscale, float scaleSize) {
  asp::makeInitScaleImage(iscale, scaleSize);
}

void AspMatrixCleaner::makeScaleImage(FArray& iscale, float scaleSize, float amp,
                                      Pos2 center) {
  asp::makeScaleImage(iscale, scaleSize, amp, center.x, center.y);
}

void AspMatrixCleaner::setInitScales() {
  // If the user does not provide the largest scale, use the default power-of-2 set.
  if (itsUserLargestScale < 0) {
    itsInitScaleSizes = {0.0f, itsPsfWidth, 2.0f * itsPsfWidth,
                         4.0f * itsPsfWidth, 8.0f * itsPsfWidth};
    return;
  }
  const long nx = long(psfNx), ny = long(psfNy);
  if (itsUserLargestScale > std::min(nx / 10, ny / 10))
    itsUserLargestScale = float(std::ceil(std::min(nx / 10.0, ny / 10.0)));

  const int numscale = int(std::floor(itsUserLargestScale / itsPsfWidth));
  if (numscale == 0) {
    itsNInitScales = 1;
    itsInitScaleSizes = {0.0f};
  } else {
    itsInitScaleSizes = {0.0f};
    int scale = 1;
    while (((itsPsfWidth * std::pow(2, scale - 1)) < itsUserLargestScale) &&
           (scale < 5)) {
      itsInitScaleSizes.push_back(itsPsfWidth * std::pow(2, scale - 1));
      scale++;
    }
    if (scale <= 4) itsInitScaleSizes.push_back(itsUserLargestScale);
    itsNInitScales = int(itsInitScaleSizes.size());
  }
}

void AspMatrixCleaner::setInitScaleXfrs(float width) {
  if (!itsInitScales.empty()) destroyAspScales();

  if (itsSwitchedToHogbom) {
    itsNInitScales = 1;
    itsInitScaleSizes = {0.0f};
  } else {
    itsNInitScales = 5;
    itsInitScaleSizes.assign(itsNInitScales, 0.0f);
    setInitScales();
  }

  itsInitScales.resize(itsNInitScales);
  itsInitScaleXfrs.resize(itsNInitScales);
  const std::size_t cx = asp::r2cColumns(psfNx);
  for (int scale = 0; scale < itsNInitScales; ++scale) {
    itsInitScales[scale] = FArray(psfNy, psfNx);
    makeInitScaleImage(itsInitScales[scale], itsInitScaleSizes[scale]);
    itsInitScaleXfrs[scale] = CArray(psfNy, cx);
    asp::forwardR2C(itsInitScales[scale].data(), itsInitScaleXfrs[scale].data(),
                    psfNx, psfNy);
  }
}

void AspMatrixCleaner::setInitScalePsfs() {
  itsPsfConvInitScales.resize((itsNInitScales + 1) * (itsNInitScales + 1));
  itsNscales = itsNInitScales;
  const std::size_t cx = asp::r2cColumns(psfNx);
  const std::size_t ncplx = cx * psfNy;
  CArray cWork(psfNy, cx);

  for (int scale = 0; scale < itsNInitScales; ++scale) {
    // PSF * scale * scale  (diagonal: inverse + flip)
    itsPsfConvInitScales[scale] = FArray(psfNy, psfNx);
    asp::multiply(itsXfr->data(), itsInitScaleXfrs[scale].data(), cWork.data(), ncplx);
    asp::multiplyInPlace(cWork.data(), itsInitScaleXfrs[scale].data(), ncplx);
    asp::inverseC2R(cWork.data(), itsPsfConvInitScales[scale].data(), psfNx, psfNy);
    asp::flipUnflip2D(itsPsfConvInitScales[scale].data(), psfNx, psfNy);

    for (int otherscale = scale; otherscale < itsNInitScales; ++otherscale) {
      // PSF * scale * otherscale  (off-diagonal: inverse, NO flip)
      const int idx = index(scale, otherscale);
      itsPsfConvInitScales[idx] = FArray(psfNy, psfNx);
      asp::multiply(itsXfr->data(), itsInitScaleXfrs[scale].data(), cWork.data(), ncplx);
      asp::multiplyInPlace(cWork.data(), itsInitScaleXfrs[otherscale].data(), ncplx);
      asp::inverseC2R(cWork.data(), itsPsfConvInitScales[idx].data(), psfNx, psfNy);
    }
  }
}

bool AspMatrixCleaner::setInitScaleMasks(const FArray& arrmask, float maskThreshold) {
  destroyMasks();

  itsMask = std::make_shared<FArray>(arrmask);
  itsMaskThreshold = maskThreshold;
  {
    float mn, mx; Pos2 a, b;
    asp::minMax(mn, mx, a, b, *itsMask);
    noClean_p = (mx < itsMaskThreshold);
  }
  if (noClean_p) return false;
  if (itsInitScaleSizes.empty())
    throw std::runtime_error("Initial scales not set before masks");

  const std::size_t nx = itsMask->nx(), ny = itsMask->ny();
  const std::size_t cx = asp::r2cColumns(nx), ncplx = cx * ny;
  CArray maskFT(ny, cx);
  asp::forwardR2C(itsMask->data(), maskFT.data(), nx, ny);

  itsInitScaleMasks.resize(itsNInitScales);
  CArray cWork(ny, cx);
  for (int scale = 0; scale < itsNInitScales; ++scale) {
    itsInitScaleMasks[scale] = FArray(ny, nx);
    asp::multiply(maskFT.data(), itsInitScaleXfrs[scale].data(), cWork.data(), ncplx);
    asp::inverseC2R(cWork.data(), itsInitScaleMasks[scale].data(), nx, ny);
    asp::flipUnflip2D(itsInitScaleMasks[scale].data(), nx, ny);
    if (itsMaskThreshold > 0)
      for (std::size_t k = 0; k < nx * ny; ++k) {
        float& v = itsInitScaleMasks[scale].data()[k];
        v = (v > itsMaskThreshold) ? 1.0f : 0.0f;
      }
  }

  // Zero the borders of each scale mask according to its scale size.
  for (int scale = 0; scale < itsNInitScales; ++scale) {
    const long border = long(itsInitScaleSizes[scale] * 1.5);
    FArray& m = itsInitScaleMasks[scale];
    asp::regionFill(m, verifyBox(0, 0, long(nx) - 1, border, nx, ny), 0.0f);            // bottom
    asp::regionFill(m, verifyBox(0, long(ny) - border - 1, long(nx) - 1, long(ny) - 1, nx, ny), 0.0f);  // top
    asp::regionFill(m, verifyBox(0, border, border, long(ny) - border - 1, nx, ny), 0.0f);              // left
    asp::regionFill(m, verifyBox(long(nx) - border - 1, border, long(nx) - 1, long(ny) - border - 1, nx, ny), 0.0f); // right
  }

  itsDirtyBox = Box{0, 0, nx - 1, ny - 1};
  return true;
}

//# =========================================================================
//# scale definition / hogbom switch / flux bins
//# =========================================================================
void AspMatrixCleaner::defineAspScales(std::vector<float>& scaleSizes) {
  std::sort(scaleSizes.begin(), scaleSizes.end());
  itsNscales = int(scaleSizes.size());
  itsScaleSizes = scaleSizes;  // own copy
  if (itsUseZhang)
    for (int i = 0; i < itsNscales; ++i)
      if (itsScaleSizes[i] >= itsPsfWidth)
        itsScaleSizes[i] = std::sqrt(itsScaleSizes[i] * itsScaleSizes[i] -
                                     itsPsfWidth * itsPsfWidth);
  itsScalesValid = true;
}

void AspMatrixCleaner::switchedToHogbom(bool runlong) {
  itsSwitchedToHogbom = true;
  if (itsFusedThreshold < 0) itsSwitchedToHogbom = false;
  itsNthHogbom += 1;
  itsNumIterNoGoodAspen.clear();
  itsNumHogbomIter = runlong ? 510 : 51;
}

void AspMatrixCleaner::getFluxByBins(const std::vector<float>& scaleSizes,
                                     const std::vector<float>& optimum, int binSize,
                                     std::vector<float>& sumFluxByBins,
                                     std::vector<float>& rangeFluxByBins) {
  const double maxScaleSize = *std::max_element(scaleSizes.begin(), scaleSizes.end());
  const double minScaleSize = *std::min_element(scaleSizes.begin(), scaleSizes.end());
  const double deltaScale = (maxScaleSize - minScaleSize) / binSize;
  for (int j = 0; j < binSize + 1; ++j) {
    rangeFluxByBins[j] = float(minScaleSize + j * deltaScale);
    if (j == binSize) rangeFluxByBins[j] = float(maxScaleSize);
  }
  for (int i = 0; i < int(scaleSizes.size()); ++i)
    for (int j = 0; j < binSize + 1; ++j)
      if (scaleSizes[i] < rangeFluxByBins[j + 1] && scaleSizes[i] >= rangeFluxByBins[j])
        sumFluxByBins[j] += optimum[i];
}

//# =========================================================================
//# destroyers
//# =========================================================================
bool AspMatrixCleaner::destroyScales() {
  // Asp does not populate the base MatrixCleaner scale stacks; nothing to do.
  return true;
}
bool AspMatrixCleaner::destroyMasks() {
  itsMask.reset();
  return true;
}
bool AspMatrixCleaner::destroyAspScales() {
  destroyInitScales();
  destroyScales();
  itsDirtyConvInitScales.clear();
  return true;
}
bool AspMatrixCleaner::destroyInitScales() {
  itsInitScales.clear();
  itsInitScaleXfrs.clear();
  itsPsfConvInitScales.clear();
  return true;
}
bool AspMatrixCleaner::destroyInitMasks() {
  itsInitScaleMasks.clear();
  return true;
}

//# =========================================================================
//# maxDirtyConvInitScales : pick the strongest masked peak among the dirty
//# images smoothed by each init scale (itsDirtyConvInitScales, precomputed in
//# getActiveSetAspen). blcDirty/trcDirty span the whole image, so the original's
//# vecWork copy equals itsDirtyConvInitScales[scale] exactly.
//# =========================================================================
void AspMatrixCleaner::maxDirtyConvInitScales(float& strengthOptimum,
                                              int& optimumScale,
                                              Pos2& positionOptimum) {
  std::vector<float> maxima(itsNInitScales, 0.0f);
  std::vector<Pos2> posMaximum(itsNInitScales);

  for (int scale = 0; scale < itsNInitScales; ++scale) {
    findMaxAbsMask(itsDirtyConvInitScales[scale], itsInitScaleMasks[scale],
                   maxima[scale], posMaximum[scale]);
    if (itsNormMethod == 2 && scale > 0)
      maxima[scale] /= float(std::sqrt(2 * M_PI * itsInitScaleSizes[scale]));
  }

  for (int scale = 0; scale < itsNInitScales; ++scale)
    if (std::abs(maxima[scale]) > std::abs(strengthOptimum)) {
      optimumScale = scale;
      strengthOptimum = maxima[scale];
      positionOptimum = posMaximum[scale];
    }

  if (optimumScale > 0) {
    const float normalization =
        float(std::sqrt(2 * M_PI / (std::pow(1.0 / itsPsfWidth, 2) +
                                    std::pow(1.0 / itsInitScaleSizes[optimumScale], 2))));
    if (itsNormMethod == 2)
      strengthOptimum *= float(std::sqrt(2 * M_PI * itsInitScaleSizes[optimumScale]));
    strengthOptimum /= normalization;
  }
}

//# =========================================================================
//# getActiveSetAspen : FFT-smooth dirty by each init scale, find the strongest
//# masked peak, and (for a nonzero optimum scale) refine (amp, scale) with the
//# ALGLIB L-BFGS optimizer driven by objfunc_alglib.
//# =========================================================================
std::vector<float> AspMatrixCleaner::getActiveSetAspen() {
  if (itsInitScaleXfrs.empty())
    throw std::runtime_error("Initial scales for Asp are not defined");

  if (!itsSwitchedToHogbom &&
      std::accumulate(itsNumIterNoGoodAspen.begin(), itsNumIterNoGoodAspen.end(), 0) >= 5)
    switchedToHogbom();

  itsNInitScales = itsSwitchedToHogbom ? 1 : int(itsInitScaleSizes.size());

  const std::size_t nx = itsDirty->nx(), ny = itsDirty->ny();
  const std::size_t cx = asp::r2cColumns(nx), ncplx = cx * ny;

  // Dirty * initial scales (smoothed residuals)
  CArray dirtyFT(ny, cx);
  asp::forwardR2C(itsDirty->data(), dirtyFT.data(), nx, ny);
  itsDirtyConvInitScales.clear();
  itsDirtyConvInitScales.resize(itsNInitScales);
  CArray cWork(ny, cx);
  for (int scale = 0; scale < itsNInitScales; ++scale) {
    itsDirtyConvInitScales[scale] = FArray(ny, nx);
    asp::multiply(dirtyFT.data(), itsInitScaleXfrs[scale].data(), cWork.data(), ncplx);
    asp::inverseC2R(cWork.data(), itsDirtyConvInitScales[scale].data(), nx, ny);
    asp::flipUnflip2D(itsDirtyConvInitScales[scale].data(), nx, ny);
  }

  float strengthOptimum = 0.0f;
  int optimumScale = 0;
  Pos2 positionOptimum{0, 0};
  itsGoodAspActiveSet.clear();
  itsGoodAspAmplitude.clear();
  itsGoodAspCenter.clear();

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);

  itsStrengthOptimum = strengthOptimum;
  itsPositionOptimum = positionOptimum;
  itsOptimumScale = optimumScale;
  itsOptimumScaleSize = itsInitScaleSizes[optimumScale];

  // scale 0 gives the peak residual directly — no L-BFGS needed.
  if (itsOptimumScale == 0) return {};

  std::vector<float> tempx{strengthOptimum, itsInitScaleSizes[optimumScale]};
  std::vector<Pos2> activeSetCenter{positionOptimum};

  const unsigned int length = (unsigned)tempx.size();
  alglib::real_1d_array x;  x.setlength(length);
  alglib::real_1d_array s;  s.setlength(length);
  for (unsigned int i = 0; i < length; i += 2) {
    x[i] = tempx[i];      x[i + 1] = tempx[i + 1];
    s[i] = tempx[i];      s[i + 1] = tempx[i + 1];
  }

  ParamAlglibObj optParam(*itsDirty, *itsXfr, activeSetCenter);
  const double epsg = 1e-3, epsf = 1e-3, epsx = 1e-3;
  const alglib::ae_int_t maxits = 5;
  alglib::minlbfgsstate state;
  alglib::minlbfgscreate(1, x, state);
  alglib::minlbfgssetcond(state, epsg, epsf, epsx, maxits);
  alglib::minlbfgssetscale(state, s);
  alglib::minlbfgsreport rep;
  alglib::minlbfgsoptimize(state, objfunc_alglib, nullptr, (void*)&optParam);
  alglib::minlbfgsresults(state, x, rep);

  double amp = x[0], scale = x[1];
  if (std::fabs(scale) < 0.4) {
    scale = 0;
    amp = (*itsDirty)(itsPositionOptimum.y, itsPositionOptimum.x);  // avoid divergence
  } else {
    scale = std::fabs(scale);
  }

  itsGoodAspAmplitude.push_back(float(amp));
  itsGoodAspActiveSet.push_back(float(scale));
  itsStrengthOptimum = float(amp);
  itsOptimumScaleSize = float(scale);
  itsGoodAspCenter = activeSetCenter;

  return itsGoodAspActiveSet;
}

//# =========================================================================
//# aspclean : the minor-cycle driver (fully ported)
//# =========================================================================
int AspMatrixCleaner::aspclean(FArray& model) {
  if (model.nx() != itsDirty->nx() || model.ny() != itsDirty->ny())
    throw std::runtime_error("aspclean: model/dirty shape mismatch");
  if (!itsScalesValid)
    throw std::runtime_error("aspclean: scales not valid");

  const std::size_t nx = model.nx(), ny = model.ny();
  const std::size_t cx = asp::r2cColumns(nx);
  const std::size_t ncplx = cx * ny;

  float totalFlux = 0.0f;
  int converged = 0;
  int stopPointModeCounter = 0;
  float tmpMaximumResidual = 0.0f;
  float minMaximumResidual = 1000.0f;
  float initRMSResidual = 1000.0f;

  std::vector<float> tempScaleSizes;
  itsIteration = itsStartingIter;

  FArray itsScale0(psfNy, psfNx), itsScale(psfNy, psfNx);
  CArray itsScaleXfr0(psfNy, cx), itsScaleXfr(psfNy, cx);

  // Centered support box half-size (per axis), matching the original.
  const long supx = std::max(long(itsInitScaleSizes[itsNInitScales - 1] + 0.5f), long(nx));
  const long supy = std::max(long(itsInitScaleSizes[itsNInitScales - 1] + 0.5f), long(ny));

  // initial peak residual (masked)
  {
    float mn, mx; Pos2 pmn, pmx;
    asp::minMaxMasked(mn, mx, pmn, pmx, *itsDirty, itsInitScaleMasks[0]);
    itsPeakResidual = std::max(std::fabs(mx), std::fabs(mn));
  }

  std::vector<float> vecItsStrengthOptimum, vecItsOptimumScaleSize;

  // initial rms over the dirty box (note: original uses (trc-blc), not +1)
  const long bx = long(itsDirtyBox.x0), by = long(itsDirtyBox.y0);
  const long tx = long(itsDirtyBox.x1), ty = long(itsDirtyBox.y1);
  const int num = int((tx - bx) * (ty - by));
  auto computeRMS = [&]() {
    float rms = 0.0f;
    for (long j = by; j <= ty; ++j)
      for (long i = bx; i <= tx; ++i)
        rms += std::pow((*itsDirty)(std::size_t(j), std::size_t(i)), 2);
    return num != 0 ? rms / num : rms;
  };
  initRMSResidual = computeRMS();

  for (int ii = itsStartingIter; ii < itsMaxNiter; ++ii) {
    itsIteration++;
    const float rms = computeRMS();

    // make single optimized scale image
    if (itsSwitchedToHogbom) {
      makeScaleImage(itsScale0, 0.0f, itsStrengthOptimum, itsPositionOptimum);
      asp::forwardR2C(itsScale0.data(), itsScaleXfr0.data(), psfNx, psfNy);
      itsScale = itsScale0;
      itsScaleXfr = itsScaleXfr0;
      vecItsStrengthOptimum.push_back(itsStrengthOptimum);
      vecItsOptimumScaleSize.push_back(0);
    } else {
      makeScaleImage(itsScale, itsOptimumScaleSize, itsStrengthOptimum, itsPositionOptimum);
      asp::forwardR2C(itsScale.data(), itsScaleXfr.data(), psfNx, psfNy);
      vecItsStrengthOptimum.push_back(itsStrengthOptimum);
      vecItsOptimumScaleSize.push_back(itsOptimumScaleSize);
    }

    // hogbom trigger (only Norm Method 1)
    if (itsNormMethod == 1) {
      if (!itsSwitchedToHogbom &&
          (std::abs(itsPeakResidual) < itsFusedThreshold ||
           ((std::abs(itsStrengthOptimum) < (5e-4 * itsFusedThreshold)) &&
            (itsNumNoChange >= 2)))) {
        bool runlong = (initRMSResidual > rms && initRMSResidual / rms < 1.5);
        switchedToHogbom(runlong);
        if (itsNumNoChange >= 2) itsNumNoChange = 0;
      }
      if (!itsSwitchedToHogbom && itsNumNoChange >= 2) {
        itsNumNoChange = 0;
        bool runlong = (initRMSResidual > rms && initRMSResidual / rms < 1.5);
        switchedToHogbom(runlong);
      }
    }

    if (!itsSwitchedToHogbom) {
      if (itsNumIterNoGoodAspen.size() >= 10) itsNumIterNoGoodAspen.pop_front();
      itsNumIterNoGoodAspen.push_back(itsOptimumScaleSize == 0 ? 1 : 0);
    }

    totalFlux += (itsStrengthOptimum * itsGain);
    itsTotalFlux = totalFlux;

    if (ii == itsStartingIter) {
      itsMaximumResidual = std::abs(itsPeakResidual);
      tmpMaximumResidual = itsMaximumResidual;
    }
    if (std::abs(minMaximumResidual) > std::abs(itsPeakResidual))
      minMaximumResidual = std::abs(itsPeakResidual);

    // ---- stopping tests ----
    // 0. below cycle threshold
    if (std::abs(itsPeakResidual) < threshold()) {
      converged = 1;
      itsSwitchedToHogbom = false;
      break;
    }
    // 1. optimum strength below threshold
    if (std::abs(itsStrengthOptimum) < (1e-6 * itsFusedThreshold)) {
      converged = 1;
      itsSwitchedToHogbom = false;
      break;
    }
    // 2. negative on largest scale
    if ((itsNscales > 1) && itsStopAtLargeScaleNegative &&
        itsOptimumScale == (itsNInitScales - 1) && itsStrengthOptimum < 0.0f) {
      converged = -2;
      break;
    }
    // 3. stop point mode
    if (itsStopPointMode > 0) {
      stopPointModeCounter = (itsOptimumScale == 0) ? stopPointModeCounter + 1 : 0;
      if (stopPointModeCounter >= itsStopPointMode) {
        itsDidStopPointMode = true;
        converged = -1;
        break;
      }
    }
    // 5. diverging
    if ((std::abs(itsStrengthOptimum) - std::abs(tmpMaximumResidual)) > (std::abs(tmpMaximumResidual) / 2.0f) ||
        (std::abs(itsPeakResidual) - std::abs(tmpMaximumResidual)) > (std::abs(tmpMaximumResidual) / 2.0f) ||
        (std::abs(itsPeakResidual) - std::abs(minMaximumResidual)) > (std::abs(minMaximumResidual) / 2.0f)) {
      converged = -3;
      itsSwitchedToHogbom = false;
      break;
    }

    // ---- update model + residual over the centered (clamped) box ----
    const long ox = long(itsPositionOptimum.x), oy = long(itsPositionOptimum.y);
    const Box box = verifyBox(ox - supx / 2, oy - supy / 2,
                              ox + supx / 2 - 1, oy + supy / 2 - 1, nx, ny);

    const float scaleFactor = itsGain * itsStrengthOptimum;
    asp::regionAxpy(model, box, scaleFactor, itsScale, box);

    // residual: PSF * scale (inverse + flip), then dirtySub -= scaleFactor*psfSub
    CArray cWork(ny, cx);
    asp::multiply(itsXfr->data(), itsScaleXfr.data(), cWork.data(), ncplx);
    FArray itsPsfConvScale(psfNy, psfNx);
    asp::inverseC2R(cWork.data(), itsPsfConvScale.data(), psfNx, psfNy);
    asp::flipUnflip2D(itsPsfConvScale.data(), psfNx, psfNy);
    asp::regionAxpy(*itsDirty, box, -scaleFactor, itsPsfConvScale, box);

    // update peak residual (masked)
    itsPrevPeakResidual = itsPeakResidual;
    {
      float mn, mx; Pos2 pmn, pmx;
      asp::minMaxMasked(mn, mx, pmn, pmx, *itsDirty, itsInitScaleMasks[0]);
      itsPeakResidual = std::max(std::fabs(mx), std::fabs(mn));
    }
    if (!itsSwitchedToHogbom &&
        (std::fabs(itsPeakResidual - itsPrevPeakResidual) < 1e-4))
      itsNumNoChange += 1;

    if (itsSwitchedToHogbom) {
      if (itsNumHogbomIter == 0) {
        itsSwitchedToHogbom = false;
        if (!(initRMSResidual > rms && initRMSResidual / rms < 1.5)) {
          converged = 1;
          break;
        }
      } else {
        itsNumHogbomIter -= 1;
      }
    }

    tempScaleSizes = getActiveSetAspen();
    tempScaleSizes.push_back(0.0f);
    defineAspScales(tempScaleSizes);
  }

  // flux histogram (kept for parity; result is informational)
  if (!vecItsOptimumScaleSize.empty()) {
    std::vector<float> sumFluxByBins(itsBinSizeForSumFlux, 0.0f);
    std::vector<float> rangeFluxByBins(itsBinSizeForSumFlux + 1, 0.0f);
    getFluxByBins(vecItsOptimumScaleSize, vecItsStrengthOptimum,
                  itsBinSizeForSumFlux, sumFluxByBins, rangeFluxByBins);
  }

  return converged;
}

} //# NAMESPACE CASA - END
