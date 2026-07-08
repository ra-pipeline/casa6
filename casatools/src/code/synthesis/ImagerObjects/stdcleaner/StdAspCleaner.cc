//# StdAspCleaner.cc: casacore-free adaptive-scale (Asp) CLEAN engine
//# Copyright (C) 2026
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU Library General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
//# License for more details.
//#
//# Correspondence concerning CASA should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#
//# Faithful port of the active-path casacore AspMatrixCleaner setup +
//# getActiveSetAspen (norm method 1) on the STL primitives + ALGLIB LBFGS.

#include <synthesis/ImagerObjects/stdcleaner/StdAspCleaner.h>

#include <synthesis/ImagerObjects/stdcleaner/StdAspObjFunc.h>
#include <synthesis/ImagerObjects/stdcleaner/StdFFT.h>
#include <synthesis/ImagerObjects/stdcleaner/StdImageMath.h>
#include <synthesis/ImagerObjects/stdcleaner/StdPsfFit.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace casa {
namespace stdcleaner {

namespace {
using cfloat = std::complex<float>;
inline int clampi(int v, int lo, int hi) { return std::max(lo, std::min(v, hi)); }
void verifyBox(std::array<int, 2>& blc, std::array<int, 2>& trc,
               const std::array<int, 2>& shape) {
  for (int i = 0; i < 2; ++i) {
    blc[i] = clampi(blc[i], 0, shape[i] - 1);
    trc[i] = clampi(trc[i], 0, shape[i] - 1);
    if (trc[i] < blc[i]) trc[i] = blc[i];
  }
}
int findBeamPatch(float maxScaleSize, int nx, int ny, float psfBeam, float nBeams) {
  int psupport = static_cast<int>(
      std::sqrt(psfBeam * psfBeam + maxScaleSize * maxScaleSize) * nBeams);
  if (psupport < psfBeam * nBeams) psupport = static_cast<int>(psfBeam * nBeams);
  if (psupport > nx || psupport > ny) psupport = std::min(nx, ny);
  if (psupport % 2 != 0) psupport -= 1;
  return psupport;
}
}  // namespace

void StdAspCleaner::makeInitScale(float* out, float scaleSize) const {
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  for (std::size_t k = 0; k < nimg; ++k) out[k] = 0.0f;
  const double refi = nx_ / 2, refj = ny_ / 2;
  if (scaleSize == 0.0f) {
    out[static_cast<std::size_t>(static_cast<int>(refj)) * nx_ + static_cast<int>(refi)] = 1.0f;
    return;
  }
  const double s2 = static_cast<double>(scaleSize) * scaleSize;
  const double norm = 1.0 / (std::sqrt(2 * M_PI) * scaleSize);
  for (int j = 0; j < ny_; ++j)
    for (int i = 0; i < nx_; ++i) {
      const double r2 = std::pow(i - refi, 2) + std::pow(j - refj, 2);
      out[static_cast<std::size_t>(j) * nx_ + i] =
          static_cast<float>(norm * std::exp(-r2 * 0.5 / s2));
    }
}

void StdAspCleaner::setPsf(const float* psf, int nx, int ny, float psfWidth) {
  nx_ = nx;
  ny_ = ny;
  ncx_ = rfftWidth(nx);
  psfWidth_ = psfWidth;
  const std::size_t nimg = static_cast<std::size_t>(nx) * ny;
  const std::size_t nspec = static_cast<std::size_t>(ny) * ncx_;
  psf_.assign(psf, psf + nimg);
  psfFT_.assign(nspec, cfloat(0.0f, 0.0f));
  forwardR2C(psf, psfFT_.data(), nx, ny);

  const int supp = findBeamPatch(0.0f, nx, ny, 4.0f, 20.0f);
  const int blc0 = (nx > supp) ? nx / 2 - supp / 2 : 0;
  const int blc1 = (ny > supp) ? ny / 2 - supp / 2 : 0;
  const int trc0 = (nx > supp) ? nx / 2 + supp / 2 : nx - 1;
  const int trc1 = (ny > supp) ? ny / 2 + supp / 2 : ny - 1;
  float maxVal = 0.0f;
  psfPeakX_ = 0;
  psfPeakY_ = 0;
  for (int j = blc1; j < trc1; ++j)
    for (int i = blc0; i < trc0; ++i) {
      const float a = std::abs(psf[static_cast<std::size_t>(j) * nx + i]);
      if (a > maxVal) { maxVal = a; psfPeakX_ = i; psfPeakY_ = j; }
    }
}

float StdAspCleaner::setPsf(const float* psf, int nx, int ny) {
  const float width = fitPsfGaussianWidth(psf, nx, ny);
  setPsf(psf, nx, ny, width);
  return width;
}

void StdAspCleaner::setInitScaleXfrs() {
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  if (switchedToHogbom_) {
    nInitScales_ = 1;
    initScaleSizes_ = {0.0f};
  } else {
    nInitScales_ = 5;
    initScaleSizes_ = {0.0f, psfWidth_, 2.0f * psfWidth_, 4.0f * psfWidth_, 8.0f * psfWidth_};
  }
  initScaleXfrs_.assign(nInitScales_, std::vector<cfloat>(nspec));
  std::vector<float> img(nimg);
  for (int s = 0; s < nInitScales_; ++s) {
    makeInitScale(img.data(), initScaleSizes_[static_cast<std::size_t>(s)]);
    forwardR2C(img.data(), initScaleXfrs_[static_cast<std::size_t>(s)].data(), nx_, ny_);
  }
}

void StdAspCleaner::setInitScaleMasks(const float* mask, float maskThreshold) {
  hasMask_ = true;
  maskThreshold_ = maskThreshold;
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;

  std::vector<cfloat> maskFT(nspec), work(nspec);
  forwardR2C(mask, maskFT.data(), nx_, ny_);
  initScaleMasks_.assign(nInitScales_, std::vector<float>(nimg));
  for (int s = 0; s < nInitScales_; ++s) {
    std::vector<float>& m = initScaleMasks_[static_cast<std::size_t>(s)];
    for (std::size_t k = 0; k < nspec; ++k)
      work[k] = maskFT[k] * initScaleXfrs_[static_cast<std::size_t>(s)][k];
    backwardC2R(work.data(), m.data(), nx_, ny_);
    flipQuadrants(m.data(), nx_, ny_);
    if (maskThreshold_ > 0.0f)
      for (std::size_t k = 0; k < nimg; ++k) m[k] = (m[k] > maskThreshold_) ? 1.0f : 0.0f;
  }

  // Scale-dependent border (all init scales).
  for (int s = 0; s < nInitScales_; ++s) {
    std::vector<float>& m = initScaleMasks_[static_cast<std::size_t>(s)];
    const int border = static_cast<int>(initScaleSizes_[static_cast<std::size_t>(s)] * 1.5f);
    auto zeroRegion = [&](int bx, int by, int tx, int ty) {
      bx = clampi(bx, 0, nx_ - 1); by = clampi(by, 0, ny_ - 1);
      tx = clampi(tx, 0, nx_ - 1); ty = clampi(ty, 0, ny_ - 1);
      for (int j = by; j <= ty; ++j)
        for (int i = bx; i <= tx; ++i) m[static_cast<std::size_t>(j) * nx_ + i] = 0.0f;
    };
    zeroRegion(0, 0, nx_ - 1, border);
    zeroRegion(0, ny_ - border - 1, nx_ - 1, ny_ - 1);
    zeroRegion(0, border, border, ny_ - border - 1);
    zeroRegion(nx_ - border - 1, border, nx_ - 1, ny_ - border - 1);
  }

  // Mask bounding box.
  int xbeg = nx_ - 1, ybeg = ny_ - 1, xend = 0, yend = 0;
  for (int iy = 0; iy < ny_; ++iy)
    for (int ix = 0; ix < nx_; ++ix)
      if (mask[static_cast<std::size_t>(iy) * nx_ + ix] > 0.000001f) {
        xbeg = std::min(xbeg, ix); ybeg = std::min(ybeg, iy);
        xend = std::max(xend, ix); yend = std::max(yend, iy);
      }
  blcDirty_ = {xbeg, ybeg};
  trcDirty_ = {xend, yend};
}

void StdAspCleaner::setDirty(const float* dirty, int nx, int ny) {
  nx_ = nx;
  ny_ = ny;
  ncx_ = rfftWidth(nx);
  dirty_.assign(dirty, dirty + static_cast<std::size_t>(nx) * ny);
}

void StdAspCleaner::maxDirtyConvInitScales(float& strengthOptimum, int& optimumScale,
                                           std::array<int, 2>& positionOptimum) {
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  std::vector<float> maxima(nInitScales_, 0.0f);
  std::vector<std::array<int, 2>> posMax(nInitScales_, {0, 0});
  std::vector<float> vecWork(nimg, 0.0f);

  for (int s = 0; s < nInitScales_; ++s) {
    std::fill(vecWork.begin(), vecWork.end(), 0.0f);
    const std::vector<float>& dcs = dirtyConvInitScales_[static_cast<std::size_t>(s)];
    for (int iy = blcDirty_[1]; iy <= trcDirty_[1]; ++iy)
      for (int ix = blcDirty_[0]; ix <= trcDirty_[0]; ++ix) {
        const std::size_t k = static_cast<std::size_t>(iy) * nx_ + ix;
        vecWork[k] = dcs[k];
      }
    const PeakResult pr =
        hasMask_ ? findMaxAbsMask(vecWork.data(),
                                  initScaleMasks_[static_cast<std::size_t>(s)].data(), nx_, ny_)
                 : findMaxAbs(vecWork.data(), nx_, ny_);
    maxima[static_cast<std::size_t>(s)] = pr.value;
    posMax[static_cast<std::size_t>(s)] = {pr.ix, pr.iy};
  }

  for (int s = 0; s < nInitScales_; ++s)
    if (std::abs(maxima[static_cast<std::size_t>(s)]) > std::abs(strengthOptimum)) {
      optimumScale = s;
      strengthOptimum = maxima[static_cast<std::size_t>(s)];
      positionOptimum = posMax[static_cast<std::size_t>(s)];
    }

  if (optimumScale > 0) {
    const float normalization = std::sqrt(
        2 * M_PI / (std::pow(1.0f / psfWidth_, 2) +
                    std::pow(1.0f / initScaleSizes_[static_cast<std::size_t>(optimumScale)], 2)));
    strengthOptimum /= normalization;
  }
}

std::vector<float> StdAspCleaner::getActiveSetAspen() {
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;

  if (!switchedToHogbom_ &&
      std::accumulate(numIterNoGoodAspen_.begin(), numIterNoGoodAspen_.end(), 0) >= 5)
    switchedToHogbom(false);
  nInitScales_ = switchedToHogbom_ ? 1 : static_cast<int>(initScaleSizes_.size());

  // dirty * init scales
  std::vector<cfloat> dirtyFT(nspec), work(nspec);
  forwardR2C(dirty_.data(), dirtyFT.data(), nx_, ny_);
  dirtyConvInitScales_.assign(nInitScales_, std::vector<float>(nimg));
  for (int s = 0; s < nInitScales_; ++s) {
    for (std::size_t k = 0; k < nspec; ++k)
      work[k] = dirtyFT[k] * initScaleXfrs_[static_cast<std::size_t>(s)][k];
    backwardC2R(work.data(), dirtyConvInitScales_[static_cast<std::size_t>(s)].data(), nx_, ny_);
    flipQuadrants(dirtyConvInitScales_[static_cast<std::size_t>(s)].data(), nx_, ny_);
  }

  goodAspActiveSet_.clear();
  goodAspAmplitude_.clear();
  goodAspCenter_.clear();

  float strengthOptimum = 0.0f;
  int optimumScale = 0;
  std::array<int, 2> positionOptimum{0, 0};
  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);

  strengthOptimum_ = strengthOptimum;
  positionOptimum_ = positionOptimum;
  optimumScale_ = optimumScale;
  optimumScaleSize_ = initScaleSizes_[static_cast<std::size_t>(optimumScale)];

  if (optimumScale == 0) return {};

  // LBFGS refine of (amplitude, scale) for the new Aspen, using the ALGLIB
  // optimizer + the ported StdAspObjFunc objective.
  alglib::real_1d_array x, s;
  x.setlength(2);
  s.setlength(2);
  x[0] = strengthOptimum;
  x[1] = initScaleSizes_[static_cast<std::size_t>(optimumScale)];
  s[0] = x[0];
  s[1] = x[1];

  std::vector<std::array<int, 2>> centers = {positionOptimum};
  StdParamAspObj optParam(dirty_.data(), psf_.data(), nx_, ny_, centers);

  const double epsg = 1e-3, epsf = 1e-3, epsx = 1e-3;
  const alglib::ae_int_t maxits = 5;
  alglib::minlbfgsstate state;
  alglib::minlbfgscreate(1, x, state);
  alglib::minlbfgssetcond(state, epsg, epsf, epsx, maxits);
  alglib::minlbfgssetscale(state, s);
  alglib::minlbfgsreport rep;
  alglib::minlbfgsoptimize(state, objfuncAspStd, nullptr, static_cast<void*>(&optParam));
  alglib::minlbfgsresults(state, x, rep);

  double amp = x[0];
  double scale = x[1];
  if (std::fabs(scale) < 0.4) {
    scale = 0;
    amp = dirty_[static_cast<std::size_t>(positionOptimum[1]) * nx_ + positionOptimum[0]];
  } else {
    scale = std::fabs(scale);
  }

  goodAspAmplitude_.push_back(static_cast<float>(amp));
  goodAspActiveSet_.push_back(static_cast<float>(scale));
  goodAspCenter_ = centers;
  strengthOptimum_ = static_cast<float>(amp);
  optimumScaleSize_ = static_cast<float>(scale);

  return goodAspActiveSet_;
}

void StdAspCleaner::makeScaleImage(float* out, float scaleSize, int cx, int cy) const {
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  for (std::size_t k = 0; k < nimg; ++k) out[k] = 0.0f;
  if (scaleSize == 0.0f) {
    out[static_cast<std::size_t>(cy) * nx_ + cx] = 1.0f;
    return;
  }
  const double s2 = static_cast<double>(scaleSize) * scaleSize;
  const double norm = 1.0 / (std::sqrt(2 * M_PI) * scaleSize);
  for (int j = 0; j < ny_; ++j)
    for (int i = 0; i < nx_; ++i) {
      const double r2 = std::pow(i - cx, 2) + std::pow(j - cy, 2);
      out[static_cast<std::size_t>(j) * nx_ + i] =
          static_cast<float>(norm * std::exp(-r2 * 0.5 / s2));
    }
}

void StdAspCleaner::switchedToHogbom(bool runlong) {
  switchedToHogbom_ = true;
  if (fusedThreshold_ < 0) switchedToHogbom_ = false;  // user opt-out
  numIterNoGoodAspen_.clear();
  numHogbomIter_ = runlong ? 510 : 51;
}

void StdAspCleaner::setControl(float gain, int niter, float threshold,
                               float fusedThreshold, int startingIter) {
  gain_ = gain;
  maxNiter_ = niter;
  threshold_ = threshold;
  fusedThreshold_ = fusedThreshold;
  startingIter_ = startingIter;
}

float StdAspCleaner::peakResidualMasked() const {
  const PeakResult pr =
      findMaxAbsMask(dirty_.data(), initScaleMasks_[0].data(), nx_, ny_);
  return std::abs(pr.value);
}

int StdAspCleaner::aspclean(float* model) {
  const int nx = nx_, ny = ny_;
  const std::array<int, 2> shape{nx, ny};
  const std::size_t nimg = static_cast<std::size_t>(nx) * ny;
  const std::size_t nspec = static_cast<std::size_t>(ny) * ncx_;

  const int maxInit = static_cast<int>(initScaleSizes_.back() + 0.5f);
  const std::array<int, 2> support{std::max(maxInit, nx), std::max(maxInit, ny)};

  peakResidual_ = peakResidualMasked();

  float totalFlux = 0.0f, tmpMax = 0.0f, minMax = 1000.0f;
  int converged = 0;
  const int num = (trcDirty_[0] - blcDirty_[0]) * (trcDirty_[1] - blcDirty_[1]);
  auto boxRms = [&]() {
    float r = 0.0f;
    for (int j = blcDirty_[1]; j <= trcDirty_[1]; ++j)
      for (int i = blcDirty_[0]; i <= trcDirty_[0]; ++i) {
        const float v = dirty_[static_cast<std::size_t>(j) * nx + i];
        r += v * v;
      }
    return (num != 0) ? r / num : r;
  };
  const float initRMS = boxRms();

  std::vector<float> itsScale(nimg), psfConvScale(nimg);
  std::vector<cfloat> scaleXfr(nspec), work(nspec);

  iteration_ = startingIter_;
  for (int ii = startingIter_; ii < maxNiter_; ++ii) {
    iteration_++;
    const float rms = boxRms();

    if (switchedToHogbom_)
      makeScaleImage(itsScale.data(), 0.0f, positionOptimum_[0], positionOptimum_[1]);
    else
      makeScaleImage(itsScale.data(), optimumScaleSize_, positionOptimum_[0], positionOptimum_[1]);
    forwardR2C(itsScale.data(), scaleXfr.data(), nx, ny);

    // Switch-to-hogbom heuristics (norm method 1).
    if (!switchedToHogbom_ &&
        (std::abs(peakResidual_) < fusedThreshold_ ||
         (std::abs(strengthOptimum_) < 5e-4f * fusedThreshold_ && numNoChange_ >= 2))) {
      const bool runlong = (initRMS > rms && initRMS / rms < 1.5f);
      switchedToHogbom(runlong);
      if (numNoChange_ >= 2) numNoChange_ = 0;
    }
    if (!switchedToHogbom_ && numNoChange_ >= 2) {
      numNoChange_ = 0;
      const bool runlong = (initRMS > rms && initRMS / rms < 1.5f);
      switchedToHogbom(runlong);
    }

    if (!switchedToHogbom_) {
      if (numIterNoGoodAspen_.size() >= 10) numIterNoGoodAspen_.erase(numIterNoGoodAspen_.begin());
      numIterNoGoodAspen_.push_back(optimumScaleSize_ == 0.0f ? 1 : 0);
    }

    totalFlux += strengthOptimum_ * gain_;
    totalFlux_ = totalFlux;
    if (ii == startingIter_) tmpMax = std::abs(peakResidual_);
    if (std::abs(minMax) > std::abs(peakResidual_)) minMax = std::abs(peakResidual_);

    if (std::abs(peakResidual_) < threshold()) { converged = 1; switchedToHogbom_ = false; break; }
    if (std::abs(strengthOptimum_) < 1e-6f * fusedThreshold_) { converged = 1; switchedToHogbom_ = false; break; }
    if ((std::abs(strengthOptimum_) - std::abs(tmpMax)) > std::abs(tmpMax) / 2.0f ||
        (std::abs(peakResidual_) - std::abs(tmpMax)) > std::abs(tmpMax) / 2.0f ||
        (std::abs(peakResidual_) - std::abs(minMax)) > std::abs(minMax) / 2.0f) {
      converged = -3; switchedToHogbom_ = false; break;
    }

    // Subtract the found component (box centred on positionOptimum; itsScale and
    // its PSF convolution are already centred there, so no PSF-box offset).
    std::array<int, 2> blc{positionOptimum_[0] - support[0] / 2, positionOptimum_[1] - support[1] / 2};
    std::array<int, 2> trc{positionOptimum_[0] + support[0] / 2 - 1, positionOptimum_[1] + support[1] / 2 - 1};
    verifyBox(blc, trc, shape);
    const float scaleFactor = gain_ * strengthOptimum_;
    for (int j = blc[1]; j <= trc[1]; ++j)
      for (int i = blc[0]; i <= trc[0]; ++i)
        model[static_cast<std::size_t>(j) * nx + i] += scaleFactor * itsScale[static_cast<std::size_t>(j) * nx + i];

    for (std::size_t m = 0; m < nspec; ++m) work[m] = psfFT_[m] * scaleXfr[m];
    backwardC2R(work.data(), psfConvScale.data(), nx, ny);
    flipQuadrants(psfConvScale.data(), nx, ny);
    for (int j = blc[1]; j <= trc[1]; ++j)
      for (int i = blc[0]; i <= trc[0]; ++i)
        dirty_[static_cast<std::size_t>(j) * nx + i] -= scaleFactor * psfConvScale[static_cast<std::size_t>(j) * nx + i];

    prevPeakResidual_ = peakResidual_;
    peakResidual_ = peakResidualMasked();
    if (!switchedToHogbom_ && std::abs(peakResidual_ - prevPeakResidual_) < 1e-4f) numNoChange_++;

    if (switchedToHogbom_) {
      if (numHogbomIter_ == 0) {
        switchedToHogbom_ = false;
        if (!(initRMS > rms && initRMS / rms < 1.5f)) { converged = 1; break; }
      } else {
        numHogbomIter_ -= 1;
      }
    }

    // Recompute the active set (sets strengthOptimum_/optimumScaleSize_/
    // positionOptimum_ for the next iteration).
    getActiveSetAspen();
  }
  return converged;
}

}  // namespace stdcleaner
}  // namespace casa
