//# StdMatrixCleaner.cc: casacore-free multi-scale CLEAN engine (STL + PocketFFT)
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
//# Faithful port of casacore MatrixCleaner setscales()/clean() built on the
//# verified STL primitives.  Row-major (ny, nx) throughout.

#include <synthesis/ImagerObjects/stdcleaner/StdMatrixCleaner.h>

#include <synthesis/ImagerObjects/stdcleaner/StdFFT.h>
#include <synthesis/ImagerObjects/stdcleaner/StdImageMath.h>
#include <synthesis/ImagerObjects/stdcleaner/StdScales.h>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace casa {
namespace stdcleaner {

namespace {
using cfloat = std::complex<float>;

// casacore MatrixCleaner::findBeamPatch.
int findBeamPatch(float maxScaleSize, int nx, int ny, float psfBeam, float nBeams) {
  int psupport = static_cast<int>(
      std::sqrt(psfBeam * psfBeam + maxScaleSize * maxScaleSize) * nBeams);
  if (psupport < psfBeam * nBeams) psupport = static_cast<int>(psfBeam * nBeams);
  if (psupport > nx || psupport > ny) psupport = std::min(nx, ny);
  if (psupport % 2 != 0) psupport -= 1;
  return psupport;
}

inline int clampi(int v, int lo, int hi) { return std::max(lo, std::min(v, hi)); }

// casacore LCBox::verify equivalent: clamp blc/trc into [0, shape-1].
void verifyBox(std::array<int, 2>& blc, std::array<int, 2>& trc,
               const std::array<int, 2>& shape) {
  for (int i = 0; i < 2; ++i) {
    blc[i] = clampi(blc[i], 0, shape[i] - 1);
    trc[i] = clampi(trc[i], 0, shape[i] - 1);
    if (trc[i] < blc[i]) trc[i] = blc[i];
  }
}

// casacore MatrixCleaner::makeBoxesSameSize.
void makeBoxesSameSize(std::array<int, 2>& blc1, std::array<int, 2>& trc1,
                       std::array<int, 2>& blc2, std::array<int, 2>& trc2) {
  for (int i = 0; i < 2; ++i) {
    const int shape1 = trc1[i] - blc1[i];
    const int shape2 = trc2[i] - blc2[i];
    if (shape1 == shape2) continue;
    const int minLength = std::min(shape1, shape2);
    const int inc1 = shape1 - minLength;
    const int inc2 = shape2 - minLength;
    blc1[i] += inc1 / 2;
    trc1[i] -= inc1 / 2 + (inc1 % 2 != 0 ? 1 : 0);
    blc2[i] += inc2 / 2;
    trc2[i] -= inc2 / 2 + (inc2 % 2 != 0 ? 1 : 0);
  }
}
}  // namespace

void StdMatrixCleaner::setPsf(const float* psf, int nx, int ny) {
  nx_ = nx;
  ny_ = ny;
  ncx_ = rfftWidth(nx);
  psfXfr_.assign(static_cast<std::size_t>(ny_) * ncx_, cfloat(0.0f, 0.0f));
  forwardR2C(psf, psfXfr_.data(), nx_, ny_);

  // itsPositionPeakPsf via findPSFMaxAbs over a central support region.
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
      if (a > maxVal) {
        maxVal = a;
        psfPeakX_ = i;
        psfPeakY_ = j;
      }
    }
}

void StdMatrixCleaner::defineScales(const std::vector<float>& scaleSizes) {
  scaleSizes_ = scaleSizes;
  std::sort(scaleSizes_.begin(), scaleSizes_.end());
}

void StdMatrixCleaner::setDirty(const float* dirty, int nx, int ny) {
  nx_ = nx;
  ny_ = ny;
  ncx_ = rfftWidth(nx);
  dirty_.assign(dirty, dirty + static_cast<std::size_t>(nx) * ny);
}

void StdMatrixCleaner::setMask(const float* mask, int nx, int ny,
                               float maskThreshold) {
  hasMask_ = true;
  maskThreshold_ = maskThreshold;
  mask_.assign(mask, mask + static_cast<std::size_t>(nx) * ny);
}

void StdMatrixCleaner::setControl(int niter, float gain, float threshold,
                                  float smallScaleBias, int startingIter) {
  maxNiter_ = niter;
  gain_ = gain;
  threshold_ = threshold;
  smallScaleBias_ = smallScaleBias;
  startingIter_ = startingIter;
}

int StdMatrixCleaner::crossIndex(int scale, int otherscale) const {
  const int ns = nscales();
  if (otherscale > scale)
    return scale + ns * (otherscale + 1);
  else
    return otherscale + ns * (scale + 1);
}

float StdMatrixCleaner::thresholdValue() const { return threshold_; }

void StdMatrixCleaner::computeScaleConvolutions() {
  const int ns = nscales();
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;

  std::vector<cfloat> dirtyFT(nspec);
  forwardR2C(dirty_.data(), dirtyFT.data(), nx_, ny_);

  scaleXfrs_.assign(ns, std::vector<cfloat>(nspec));
  scales_.assign(ns, std::vector<float>(nimg));
  for (int s = 0; s < ns; ++s) {
    makeScale(scales_[static_cast<std::size_t>(s)].data(), nx_, ny_,
              scaleSizes_[static_cast<std::size_t>(s)]);
    forwardR2C(scales_[static_cast<std::size_t>(s)].data(),
               scaleXfrs_[static_cast<std::size_t>(s)].data(), nx_, ny_);
  }

  psfConvScales_.assign(static_cast<std::size_t>((ns + 1) * (ns + 1)),
                        std::vector<float>());
  dirtyConvScales_.assign(ns, std::vector<float>(nimg));

  std::vector<cfloat> work(nspec);
  for (int s = 0; s < ns; ++s) {
    const std::vector<cfloat>& xs = scaleXfrs_[static_cast<std::size_t>(s)];

    std::vector<float>& pcs = psfConvScales_[static_cast<std::size_t>(s)];
    pcs.assign(nimg, 0.0f);
    for (std::size_t k = 0; k < nspec; ++k) work[k] = psfXfr_[k] * xs[k];
    backwardC2R(work.data(), pcs.data(), nx_, ny_);
    flipQuadrants(pcs.data(), nx_, ny_);

    std::vector<float>& dcs = dirtyConvScales_[static_cast<std::size_t>(s)];
    for (std::size_t k = 0; k < nspec; ++k) work[k] = dirtyFT[k] * xs[k];
    backwardC2R(work.data(), dcs.data(), nx_, ny_);
    flipQuadrants(dcs.data(), nx_, ny_);

    for (int o = s; o < ns; ++o) {
      const std::vector<cfloat>& xo = scaleXfrs_[static_cast<std::size_t>(o)];
      std::vector<float>& cross =
          psfConvScales_[static_cast<std::size_t>(crossIndex(s, o))];
      cross.assign(nimg, 0.0f);
      for (std::size_t k = 0; k < nspec; ++k)
        work[k] = psfXfr_[k] * std::conj(xs[k]) * xo[k];
      backwardC2R(work.data(), cross.data(), nx_, ny_);
    }
  }

  if (hasMask_) makeScaleMasks();
}

void StdMatrixCleaner::makeScaleMasks() {
  const int ns = nscales();
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;

  std::vector<cfloat> maskFT(nspec);
  forwardR2C(mask_.data(), maskFT.data(), nx_, ny_);

  scaleMasks_.assign(ns, std::vector<float>(nimg));
  std::vector<cfloat> work(nspec);
  for (int s = 0; s < ns; ++s) {
    std::vector<float>& sm = scaleMasks_[static_cast<std::size_t>(s)];
    for (std::size_t k = 0; k < nspec; ++k)
      work[k] = maskFT[k] * scaleXfrs_[static_cast<std::size_t>(s)][k];
    backwardC2R(work.data(), sm.data(), nx_, ny_);
    flipQuadrants(sm.data(), nx_, ny_);
    if (maskThreshold_ > 0.0f)
      for (std::size_t k = 0; k < nimg; ++k) sm[k] = (sm[k] > maskThreshold_) ? 1.0f : 0.0f;

    // Zero a border of width 1.5*scaleSize (casacore edge handling).
    const int border = static_cast<int>(scaleSizes_[static_cast<std::size_t>(s)] * 1.5f);
    auto zeroRegion = [&](int bx, int by, int tx, int ty) {
      bx = clampi(bx, 0, nx_ - 1); by = clampi(by, 0, ny_ - 1);
      tx = clampi(tx, 0, nx_ - 1); ty = clampi(ty, 0, ny_ - 1);
      for (int j = by; j <= ty; ++j)
        for (int i = bx; i <= tx; ++i) sm[static_cast<std::size_t>(j) * nx_ + i] = 0.0f;
    };
    zeroRegion(0, 0, nx_ - 1, border);                       // bottom
    zeroRegion(0, ny_ - border - 1, nx_ - 1, ny_ - 1);       // top
    zeroRegion(0, border, border, ny_ - border - 1);         // left
    zeroRegion(nx_ - border - 1, border, nx_ - 1, ny_ - border - 1);  // right
  }
}

int StdMatrixCleaner::clean(float* model) {
  const int ns = nscales();
  const int nx = nx_, ny = ny_;
  const std::array<int, 2> shape{nx, ny};
  const std::size_t nimg = static_cast<std::size_t>(nx) * ny;

  // Scale bias.
  std::vector<float> scaleBias(ns, 1.0f);
  if (ns > 1)
    for (int s = 0; s < ns; ++s)
      scaleBias[s] = 1 - smallScaleBias_ * scaleSizes_[s] /
                             scaleSizes_[static_cast<std::size_t>(ns - 1)];

  // Peak of each PSF-convolved scale.
  std::vector<float> maxPsfConvScales(ns);
  for (int s = 0; s < ns; ++s) {
    maxPsfConvScales[s] = findMaxAbs(psfConvScale(s).data(), nx, ny).value;
    if (maxPsfConvScales[s] < 0.0f) return -1;
  }

  // Clean box.
  std::array<int, 2> blcDirty{0, 0};
  std::array<int, 2> trcDirty{nx - 1, ny - 1};
  if (hasMask_) {
    int xbeg = nx - 1, ybeg = ny - 1, xend = 0, yend = 0;
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        if (mask_[static_cast<std::size_t>(iy) * nx + ix] > 0.000001f) {
          xbeg = std::min(xbeg, ix); ybeg = std::min(ybeg, iy);
          xend = std::max(xend, ix); yend = std::max(yend, iy);
        }
    if (!ignoreCenterBox_) {
      if ((xend - xbeg) > nx / 2) xbeg = nx / 4 - 1;
      if ((yend - ybeg) > ny / 2) ybeg = ny / 4 - 1;
      xend = std::min(xend, xbeg + nx / 2 - 1);
      yend = std::min(yend, ybeg + ny / 2 - 1);
    }
    blcDirty = {xbeg, ybeg};
    trcDirty = {xend, yend};
  } else if (!ignoreCenterBox_) {
    blcDirty = {nx / 4, ny / 4};
    trcDirty = {nx / 4 + nx / 2 - 1, ny / 4 + ny / 2 - 1};
  }

  std::vector<std::vector<float>> vecWork(ns, std::vector<float>(nimg, 0.0f));
  std::vector<float> maxima(ns);
  std::vector<std::array<int, 2>> posMaximum(ns);

  float totalFlux = 0.0f;
  float tmpMaximumResidual = 0.0f;
  int converged = 0;
  int optimumScale = 0;
  std::array<int, 2> positionOptimum{0, 0};

  iteration_ = startingIter_;
  for (int ii = startingIter_; ii < maxNiter_; ++ii) {
    iteration_++;
    strengthOptimum_ = 0.0f;
    optimumScale = 0;

    for (int s = 0; s < ns; ++s) {
      std::vector<float>& vw = vecWork[static_cast<std::size_t>(s)];
      const std::vector<float>& dcs = dirtyConvScale(s);
      for (int iy = blcDirty[1]; iy <= trcDirty[1]; ++iy)
        for (int ix = blcDirty[0]; ix <= trcDirty[0]; ++ix) {
          const std::size_t k = static_cast<std::size_t>(iy) * nx + ix;
          vw[k] = dcs[k];
        }
      PeakResult pr = hasMask_ ? findMaxAbsMask(vw.data(),
                                                scaleMasks_[static_cast<std::size_t>(s)].data(),
                                                nx, ny)
                               : findMaxAbs(vw.data(), nx, ny);
      maxima[s] = pr.value;
      posMaximum[s] = {pr.ix, pr.iy};
      maxima[s] /= maxPsfConvScales[s];
      maxima[s] *= scaleBias[s];
      maxima[s] *= dcs[static_cast<std::size_t>(pr.iy) * nx + pr.ix];
    }

    for (int s = 0; s < ns; ++s)
      if (std::abs(maxima[s]) > std::abs(strengthOptimum_)) {
        optimumScale = s;
        strengthOptimum_ = maxima[s];
        positionOptimum = posMaximum[s];
      }

    if (std::abs(strengthOptimum_) != 0.0f) {
      strengthOptimum_ /= scaleBias[optimumScale];
      strengthOptimum_ /= dirtyConvScale(optimumScale)[
          static_cast<std::size_t>(positionOptimum[1]) * nx + positionOptimum[0]];
    }

    totalFlux += strengthOptimum_ * gain_;
    totalFlux_ = totalFlux;

    if (ii == startingIter_) {
      maximumResidual_ = std::abs(strengthOptimum_);
      tmpMaximumResidual = maximumResidual_;
    }

    // 1. threshold
    if (std::abs(strengthOptimum_) < thresholdValue()) {
      converged = 1;
      break;
    }
    // 4/5. divergence
    if ((std::abs(strengthOptimum_) - std::abs(tmpMaximumResidual)) >
        (std::abs(tmpMaximumResidual) / 2.0f)) {
      converged = -2;
      break;
    }

    const float scaleFactor = gain_ * strengthOptimum_;

    // Subtraction/model boxes centred on positionOptimum, support == image.
    int suppx = std::max(static_cast<int>(scaleSizes_[static_cast<std::size_t>(ns - 1)] + 0.5f), nx);
    int suppy = std::max(static_cast<int>(scaleSizes_[static_cast<std::size_t>(ns - 1)] + 0.5f), ny);
    std::array<int, 2> blc{positionOptimum[0] - suppx / 2, positionOptimum[1] - suppy / 2};
    std::array<int, 2> trc{positionOptimum[0] + suppx / 2 - 1, positionOptimum[1] + suppy / 2 - 1};
    verifyBox(blc, trc, shape);
    std::array<int, 2> blcPsf{blc[0] + psfPeakX_ - positionOptimum[0],
                              blc[1] + psfPeakY_ - positionOptimum[1]};
    std::array<int, 2> trcPsf{trc[0] + psfPeakX_ - positionOptimum[0],
                              trc[1] + psfPeakY_ - positionOptimum[1]};
    verifyBox(blcPsf, trcPsf, shape);
    makeBoxesSameSize(blc, trc, blcPsf, trcPsf);

    // model += scaleFactor * scale[optimumScale]
    const std::vector<float>& scaleImg = scales_[static_cast<std::size_t>(optimumScale)];
    const int bw = trc[0] - blc[0];
    const int bh = trc[1] - blc[1];
    for (int dy = 0; dy <= bh; ++dy)
      for (int dx = 0; dx <= bw; ++dx) {
        const std::size_t km = static_cast<std::size_t>(blc[1] + dy) * nx + (blc[0] + dx);
        const std::size_t kp = static_cast<std::size_t>(blcPsf[1] + dy) * nx + (blcPsf[0] + dx);
        model[km] += scaleFactor * scaleImg[kp];
      }

    // dirtyConvScales[scale] -= scaleFactor * psfConvScales[index(scale,opt)]
    for (int s = 0; s < ns; ++s) {
      std::vector<float>& dcs = dirtyConvScales_[static_cast<std::size_t>(s)];
      const std::vector<float>& psfSub = psfConvScales(s, optimumScale);
      for (int dy = 0; dy <= bh; ++dy)
        for (int dx = 0; dx <= bw; ++dx) {
          const std::size_t kd = static_cast<std::size_t>(blc[1] + dy) * nx + (blc[0] + dx);
          const std::size_t kp = static_cast<std::size_t>(blcPsf[1] + dy) * nx + (blcPsf[0] + dx);
          dcs[kd] -= scaleFactor * psfSub[kp];
        }
    }

    blcDirty = blc;
    trcDirty = trc;
  }

  return converged;
}

}  // namespace stdcleaner
}  // namespace casa
