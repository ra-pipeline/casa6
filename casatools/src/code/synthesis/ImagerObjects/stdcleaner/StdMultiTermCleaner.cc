//# StdMultiTermCleaner.cc: casacore-free multi-term (MTMFS) CLEAN engine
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
//# Faithful port of casacore MultiTermMatrixCleaner (setup + mtclean) on the
//# verified STL primitives.  Row-major (ny, nx).

#include <synthesis/ImagerObjects/stdcleaner/StdMultiTermCleaner.h>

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

int findBeamPatch(float maxScaleSize, int nx, int ny, float psfBeam, float nBeams) {
  int psupport = static_cast<int>(
      std::sqrt(psfBeam * psfBeam + maxScaleSize * maxScaleSize) * nBeams);
  if (psupport < psfBeam * nBeams) psupport = static_cast<int>(psfBeam * nBeams);
  if (psupport > nx || psupport > ny) psupport = std::min(nx, ny);
  if (psupport % 2 != 0) psupport -= 1;
  return psupport;
}

inline int clampi(int v, int lo, int hi) { return std::max(lo, std::min(v, hi)); }

void verifyBox(std::array<int, 2>& blc, std::array<int, 2>& trc,
               const std::array<int, 2>& shape) {
  for (int i = 0; i < 2; ++i) {
    blc[i] = clampi(blc[i], 0, shape[i] - 1);
    trc[i] = clampi(trc[i], 0, shape[i] - 1);
    if (trc[i] < blc[i]) trc[i] = blc[i];
  }
}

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

bool invertSPD(const std::vector<double>& A, int n, std::vector<double>& Ainv) {
  std::vector<double> L(static_cast<std::size_t>(n) * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j <= i; ++j) {
      double sum = A[static_cast<std::size_t>(i) * n + j];
      for (int k = 0; k < j; ++k)
        sum -= L[static_cast<std::size_t>(i) * n + k] * L[static_cast<std::size_t>(j) * n + k];
      if (i == j) {
        if (sum <= 0.0) return false;
        L[static_cast<std::size_t>(i) * n + i] = std::sqrt(sum);
      } else {
        L[static_cast<std::size_t>(i) * n + j] = sum / L[static_cast<std::size_t>(j) * n + j];
      }
    }
  Ainv.assign(static_cast<std::size_t>(n) * n, 0.0);
  std::vector<double> y(n), x(n);
  for (int col = 0; col < n; ++col) {
    for (int i = 0; i < n; ++i) {
      double s = (i == col) ? 1.0 : 0.0;
      for (int k = 0; k < i; ++k) s -= L[static_cast<std::size_t>(i) * n + k] * y[k];
      y[i] = s / L[static_cast<std::size_t>(i) * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
      double s = y[i];
      for (int k = i + 1; k < n; ++k) s -= L[static_cast<std::size_t>(k) * n + i] * x[k];
      x[i] = s / L[static_cast<std::size_t>(i) * n + i];
    }
    for (int i = 0; i < n; ++i) Ainv[static_cast<std::size_t>(i) * n + col] = x[i];
  }
  return true;
}

// Extract a sup x sup patch of `full` (nx wide) centred at (cx, cy).
void extractPatch(const std::vector<float>& full, int nx, int cx, int cy, int sup,
                  std::vector<float>& out) {
  out.assign(static_cast<std::size_t>(sup) * sup, 0.0f);
  for (int j = 0; j < sup; ++j)
    for (int i = 0; i < sup; ++i)
      out[static_cast<std::size_t>(j) * sup + i] =
          full[static_cast<std::size_t>(cy - sup / 2 + j) * nx + (cx - sup / 2 + i)];
}
}  // namespace

void StdMultiTermCleaner::setNTaylorTerms(int nterms) {
  ntaylor_ = nterms;
  psfNTaylor_ = 2 * nterms - 1;
}
void StdMultiTermCleaner::setScales(const std::vector<float>& scales) {
  scaleSizes_ = scales;
}
void StdMultiTermCleaner::setDims(int nx, int ny) {
  nx_ = nx;
  ny_ = ny;
  ncx_ = rfftWidth(nx);
}
void StdMultiTermCleaner::setMask(const float* mask, float maskThreshold) {
  hasMask_ = true;
  maskThreshold_ = maskThreshold;
  mask_.assign(mask, mask + static_cast<std::size_t>(nx_) * ny_);
}

void StdMultiTermCleaner::setPsf(int order, const float* psf) {
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  if (static_cast<int>(psfFT_.size()) < psfNTaylor_)
    psfFT_.assign(psfNTaylor_, std::vector<cfloat>());
  psfFT_[static_cast<std::size_t>(order)].assign(nspec, cfloat(0.0f, 0.0f));
  forwardR2C(psf, psfFT_[static_cast<std::size_t>(order)].data(), nx_, ny_);

  if (order == 0) {
    const int supp = findBeamPatch(0.0f, nx_, ny_, 4.0f, 20.0f);
    const int blc0 = (nx_ > supp) ? nx_ / 2 - supp / 2 : 0;
    const int blc1 = (ny_ > supp) ? ny_ / 2 - supp / 2 : 0;
    const int trc0 = (nx_ > supp) ? nx_ / 2 + supp / 2 : nx_ - 1;
    const int trc1 = (ny_ > supp) ? ny_ / 2 + supp / 2 : ny_ - 1;
    float maxVal = 0.0f;
    psfPeakX_ = 0;
    psfPeakY_ = 0;
    for (int j = blc1; j < trc1; ++j)
      for (int i = blc0; i < trc0; ++i) {
        const float a = std::abs(psf[static_cast<std::size_t>(j) * nx_ + i]);
        if (a > maxVal) { maxVal = a; psfPeakX_ = i; psfPeakY_ = j; }
      }
  }
}

void StdMultiTermCleaner::setResidual(int order, const float* dirty) {
  if (static_cast<int>(vecDirty_.size()) < ntaylor_) vecDirty_.assign(ntaylor_, {});
  vecDirty_[static_cast<std::size_t>(order)].assign(
      dirty, dirty + static_cast<std::size_t>(nx_) * ny_);
}
void StdMultiTermCleaner::setModel(int order, const float* model) {
  if (static_cast<int>(vecModel_.size()) < ntaylor_) {
    vecModel_.assign(ntaylor_, {});
    vecInitialModel_.assign(ntaylor_, {});
  }
  vecModel_[static_cast<std::size_t>(order)].assign(
      model, model + static_cast<std::size_t>(nx_) * ny_);
  vecInitialModel_[static_cast<std::size_t>(order)] = vecModel_[static_cast<std::size_t>(order)];
}

void StdMultiTermCleaner::setupScaleFunctions() {
  const int ns = nscales();
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;

  psfSupport_ = findBeamPatch(scaleSizes_[static_cast<std::size_t>(ns - 1)], nx_, ny_, 4.0f, 20.0f);

  scaleBias_.assign(ns, 1.0f);
  if (ns > 1)
    for (int s = 0; s < ns; ++s)
      scaleBias_[s] = 1 - smallScaleBias_ * scaleSizes_[s] /
                              scaleSizes_[static_cast<std::size_t>(ns - 1)];

  scaleFT_.assign(ns, std::vector<cfloat>(nspec));
  vecScales_.assign(ns, std::vector<float>());
  std::vector<float> scaleImg(nimg);
  for (int s = 0; s < ns; ++s) {
    makeScale(scaleImg.data(), nx_, ny_, scaleSizes_[static_cast<std::size_t>(s)]);
    forwardR2C(scaleImg.data(), scaleFT_[static_cast<std::size_t>(s)].data(), nx_, ny_);
    extractPatch(scaleImg, nx_, nx_ / 2, ny_ / 2, psfSupport_, vecScales_[static_cast<std::size_t>(s)]);
  }
}

int StdMultiTermCleaner::crossIndex4(int t1, int t2, int s1, int s2) const {
  const int ns = nscales();
  const int S1 = std::max(s1, s2), S2 = std::min(s1, s2);
  const int T1 = std::max(t1, t2), T2 = std::min(t1, t2);
  const int totscale = ns * (ns + 1) / 2;
  return ((T1 * (T1 + 1) / 2) + T2) * totscale + ((S1 * (S1 + 1) / 2) + S2);
}

int StdMultiTermCleaner::computeHessian() {
  const int ns = nscales();
  const int nt = ntaylor_;
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  const int sup = psfSupport_;
  const std::size_t peakLocal = static_cast<std::size_t>(sup / 2) * sup + (sup / 2);

  const int ntotal4d = (ns * (ns + 1) / 2) * (nt * (nt + 1) / 2);
  cubeA_.assign(static_cast<std::size_t>(ntotal4d), std::vector<float>());
  matA_.assign(ns, std::vector<double>(static_cast<std::size_t>(nt) * nt, 0.0));
  invMatA_.assign(ns, std::vector<double>(static_cast<std::size_t>(nt) * nt, 0.0));

  std::vector<cfloat> work(nspec);
  std::vector<float> full(nimg);
  for (int t1 = 0; t1 < nt; ++t1)
    for (int t2 = 0; t2 <= t1; ++t2)
      for (int s1 = 0; s1 < ns; ++s1)
        for (int s2 = 0; s2 <= s1; ++s2) {
          const std::vector<cfloat>& pf = psfFT_[static_cast<std::size_t>(t1 + t2)];
          const std::vector<cfloat>& x1 = scaleFT_[static_cast<std::size_t>(s1)];
          const std::vector<cfloat>& x2 = scaleFT_[static_cast<std::size_t>(s2)];
          for (std::size_t k = 0; k < nspec; ++k) work[k] = pf[k] * x1[k] * x2[k];
          backwardC2R(work.data(), full.data(), nx_, ny_);  // no flip
          extractPatch(full, nx_, psfPeakX_, psfPeakY_, sup,
                       cubeA_[static_cast<std::size_t>(crossIndex4(t1, t2, s1, s2))]);
        }

  for (int scale = 0; scale < ns; ++scale) {
    for (int t1 = 0; t1 < nt; ++t1)
      for (int t2 = 0; t2 < nt; ++t2)
        matA_[static_cast<std::size_t>(scale)][static_cast<std::size_t>(t1) * nt + t2] =
            static_cast<double>(
                cubeA_[static_cast<std::size_t>(crossIndex4(t1, t2, scale, scale))][peakLocal]);
    if (!invertSPD(matA_[static_cast<std::size_t>(scale)], nt,
                   invMatA_[static_cast<std::size_t>(scale)]))
      return -2;
  }
  return 0;
}

void StdMultiTermCleaner::setupUserMask() {
  const int ns = nscales();
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  vecScaleMasks_.assign(ns, std::vector<float>(nimg, 1.0f));

  if (hasMask_) {
    std::vector<cfloat> maskFT(nspec), work(nspec);
    forwardR2C(mask_.data(), maskFT.data(), nx_, ny_);
    for (int s = 0; s < ns; ++s) {
      std::vector<float>& sm = vecScaleMasks_[static_cast<std::size_t>(s)];
      for (std::size_t k = 0; k < nspec; ++k)
        work[k] = maskFT[k] * scaleFT_[static_cast<std::size_t>(s)][k];
      backwardC2R(work.data(), sm.data(), nx_, ny_);
      flipQuadrants(sm.data(), nx_, ny_);
      if (maskThreshold_ > 0.0f)
        for (std::size_t k = 0; k < nimg; ++k) sm[k] = (sm[k] > 0.1f) ? 1.0f : 0.0f;
    }
  }

  // Scale-dependent border (scale >= 1 only).
  for (int s = 1; s < ns; ++s) {
    std::vector<float>& sm = vecScaleMasks_[static_cast<std::size_t>(s)];
    const int border = static_cast<int>(scaleSizes_[static_cast<std::size_t>(s)] * 1.5f);
    auto zeroRegion = [&](int bx, int by, int tx, int ty) {
      bx = clampi(bx, 0, nx_ - 1); by = clampi(by, 0, ny_ - 1);
      tx = clampi(tx, 0, nx_ - 1); ty = clampi(ty, 0, ny_ - 1);
      for (int j = by; j <= ty; ++j)
        for (int i = bx; i <= tx; ++i) sm[static_cast<std::size_t>(j) * nx_ + i] = 0.0f;
    };
    zeroRegion(0, 0, nx_ - 1, border);
    zeroRegion(0, ny_ - border - 1, nx_ - 1, ny_ - 1);
    zeroRegion(0, border, border, ny_ - border - 1);
    zeroRegion(nx_ - border - 1, border, nx_ - 1, ny_ - border - 1);
  }
}

void StdMultiTermCleaner::computeRHS() {
  const int ns = nscales();
  const int nt = ntaylor_;
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  matR_.assign(static_cast<std::size_t>(nt) * ns, std::vector<float>(nimg, 0.0f));
  matCoeffs_.assign(static_cast<std::size_t>(nt) * ns, std::vector<float>(nimg, 0.0f));
  vecWork_.assign(ns, std::vector<float>(nimg, 0.0f));

  std::vector<cfloat> dirtyFT(nspec), work(nspec);
  for (int t = 0; t < nt; ++t) {
    forwardR2C(vecDirty_[static_cast<std::size_t>(t)].data(), dirtyFT.data(), nx_, ny_);
    for (int s = 0; s < ns; ++s) {
      for (std::size_t k = 0; k < nspec; ++k)
        work[k] = dirtyFT[k] * scaleFT_[static_cast<std::size_t>(s)][k];
      std::vector<float>& r = matR_[static_cast<std::size_t>(ind2(t, s))];
      backwardC2R(work.data(), r.data(), nx_, ny_);
      flipQuadrants(r.data(), nx_, ny_);
    }
  }
}

void StdMultiTermCleaner::solveMatrixEqn(int scale, const std::array<int, 2>& blc,
                                         const std::array<int, 2>& trc) {
  const int nt = ntaylor_;
  for (int t1 = 0; t1 < nt; ++t1) {
    std::vector<float>& coeffs = matCoeffs_[static_cast<std::size_t>(ind2(t1, scale))];
    for (int iy = blc[1]; iy <= trc[1]; ++iy)
      for (int ix = blc[0]; ix <= trc[0]; ++ix)
        coeffs[static_cast<std::size_t>(iy) * nx_ + ix] = 0.0f;
    for (int t2 = 0; t2 < nt; ++t2) {
      const float inv = static_cast<float>(
          invMatA_[static_cast<std::size_t>(scale)][static_cast<std::size_t>(t1) * nt + t2]);
      const std::vector<float>& rhs = matR_[static_cast<std::size_t>(ind2(t2, scale))];
      for (int iy = blc[1]; iy <= trc[1]; ++iy)
        for (int ix = blc[0]; ix <= trc[0]; ++ix) {
          const std::size_t k = static_cast<std::size_t>(iy) * nx_ + ix;
          coeffs[k] += inv * rhs[k];
        }
    }
  }
}

void StdMultiTermCleaner::chooseComponent(int scale, const std::array<int, 2>& blc,
                                          const std::array<int, 2>& trc) {
  const int nt = ntaylor_;
  std::vector<float>& work = vecWork_[static_cast<std::size_t>(scale)];
  for (int iy = blc[1]; iy <= trc[1]; ++iy)
    for (int ix = blc[0]; ix <= trc[0]; ++ix)
      work[static_cast<std::size_t>(iy) * nx_ + ix] = 0.0f;
  for (int t1 = 0; t1 < nt; ++t1) {
    const std::vector<float>& coeffs = matCoeffs_[static_cast<std::size_t>(ind2(t1, scale))];
    const std::vector<float>& resid = matR_[static_cast<std::size_t>(ind2(t1, scale))];
    for (int iy = blc[1]; iy <= trc[1]; ++iy)
      for (int ix = blc[0]; ix <= trc[0]; ++ix) {
        const std::size_t k = static_cast<std::size_t>(iy) * nx_ + ix;
        work[k] += coeffs[k] * resid[k];
      }
  }
  const PeakResult pr =
      findMaxAbsMask(work.data(), vecScaleMasks_[static_cast<std::size_t>(scale)].data(), nx_, ny_);
  maxScaleVal_[static_cast<std::size_t>(scale)] = pr.value;
  maxScalePos_[static_cast<std::size_t>(scale)] = {pr.ix, pr.iy};
}

void StdMultiTermCleaner::buildImagePatches() {
  const std::array<int, 2> shape{nx_, ny_};
  const std::array<int, 2> psfShape{psfSupport_, psfSupport_};
  const std::array<int, 2> psfpeakLocal{psfSupport_ / 2, psfSupport_ / 2};
  blc_ = {globalMaxPos_[0] - psfSupport_ / 2, globalMaxPos_[1] - psfSupport_ / 2};
  trc_ = {globalMaxPos_[0] + psfSupport_ / 2 - 1, globalMaxPos_[1] + psfSupport_ / 2 - 1};
  verifyBox(blc_, trc_, shape);
  blcPsf_ = {blc_[0] + psfpeakLocal[0] - globalMaxPos_[0],
             blc_[1] + psfpeakLocal[1] - globalMaxPos_[1]};
  trcPsf_ = {trc_[0] + psfpeakLocal[0] - globalMaxPos_[0],
             trc_[1] + psfpeakLocal[1] - globalMaxPos_[1]};
  verifyBox(blcPsf_, trcPsf_, psfShape);
  makeBoxesSameSize(blc_, trc_, blcPsf_, trcPsf_);
}

void StdMultiTermCleaner::updateModelAndRHS(float loopgain) {
  const int ns = nscales();
  const int nt = ntaylor_;
  const int sup = psfSupport_;
  const std::size_t gpk = static_cast<std::size_t>(globalMaxPos_[1]) * nx_ + globalMaxPos_[0];
  const std::vector<float>& scaleSub = vecScales_[static_cast<std::size_t>(maxScaleIndex_)];
  const int bw = trc_[0] - blc_[0];
  const int bh = trc_[1] - blc_[1];

  // Update model images.
  for (int t = 0; t < nt; ++t) {
    const float coeff = matCoeffs_[static_cast<std::size_t>(ind2(t, maxScaleIndex_))][gpk];
    std::vector<float>& mdl = vecModel_[static_cast<std::size_t>(t)];
    for (int dy = 0; dy <= bh; ++dy)
      for (int dx = 0; dx <= bw; ++dx) {
        const std::size_t km = static_cast<std::size_t>(blc_[1] + dy) * nx_ + (blc_[0] + dx);
        const std::size_t kp = static_cast<std::size_t>(blcPsf_[1] + dy) * sup + (blcPsf_[0] + dx);
        mdl[km] += scaleSub[kp] * loopgain * coeff;
      }
  }

  std::vector<float> coeffs(nt);
  for (int t = 0; t < nt; ++t)
    coeffs[t] = matCoeffs_[static_cast<std::size_t>(ind2(t, maxScaleIndex_))][gpk];

  // Update convolved residuals (RHS) for every scale.
  for (int scale = 0; scale < ns; ++scale)
    for (int t1 = 0; t1 < nt; ++t1) {
      std::vector<float>& resid = matR_[static_cast<std::size_t>(ind2(t1, scale))];
      for (int t2 = 0; t2 < nt; ++t2) {
        const std::vector<float>& smooth =
            cubeA_[static_cast<std::size_t>(crossIndex4(t1, t2, scale, maxScaleIndex_))];
        const float g = loopgain * coeffs[t2];
        for (int dy = 0; dy <= bh; ++dy)
          for (int dx = 0; dx <= bw; ++dx) {
            const std::size_t kr = static_cast<std::size_t>(blc_[1] + dy) * nx_ + (blc_[0] + dx);
            const std::size_t kp = static_cast<std::size_t>(blcPsf_[1] + dy) * sup + (blcPsf_[0] + dx);
            resid[kr] -= smooth[kp] * g;
          }
      }
    }
}

int StdMultiTermCleaner::checkConvergence(float& fluxlimit, float& loopgain) {
  const PeakResult pr = findMaxAbsMask(matR_[static_cast<std::size_t>(ind2(0, 0))].data(),
                                       vecScaleMasks_[0].data(), nx_, ny_);
  const float norma = static_cast<float>(1.0 / matA_[0][0]);
  const float rmaxval = std::abs(pr.value * norma);

  int convergedflag = 0;
  if (std::abs(rmaxval) < std::max(userthreshold_, fluxlimit)) convergedflag = 1;

  if (itercount_ > 1 && inputgain_ <= 0.0f) {
    loopgain = (globalMaxVal_ < prevMax_) ? loopgain * 1.5f : loopgain / 1.5f;
    loopgain = std::min(1.0f - stopfraction_, loopgain);
    loopgain = std::min(0.6f, loopgain);
    if (loopgain < 0.01f) convergedflag = -1;
    if (std::abs((minMax_ - globalMaxVal_) / minMax_) > 2.0f) convergedflag = -1;
  }
  prevMax_ = globalMaxVal_;
  minMax_ = std::min(minMax_, std::abs(globalMaxVal_));

  if (convergedflag == 0 && fluxlimit == -1.0f) fluxlimit = rmaxval * stopfraction_;
  return convergedflag;
}

int StdMultiTermCleaner::mtclean(int maxniter, float stopfraction, float inputgain,
                                 float userthreshold) {
  maxniter_ = maxniter;
  stopfraction_ = stopfraction;
  inputgain_ = inputgain;
  userthreshold_ = userthreshold;
  const int ns = nscales();

  maxScaleVal_.assign(ns, 0.0f);
  maxScalePos_.assign(ns, {0, 0});

  float loopgain = (inputgain > 0.0f) ? inputgain : 0.5f;
  float fluxlimit = -1.0f;
  itercount_ = 0;
  int iterdone = 0;

  if (matA_.empty())
    if (computeHessian() == -2) return -2;
  setupUserMask();
  computeRHS();

  int convergedflag = checkConvergence(fluxlimit, loopgain);
  if (convergedflag == 1) return 0;

  for (itercount_ = 0; itercount_ < maxniter_; ++itercount_) {
    globalMaxVal_ = -1e10f;
    if (itercount_ == 0) {
      blc_ = {0, 0};
      trc_ = {nx_ - 1, ny_ - 1};
    }
    for (int scale = 0; scale < ns; ++scale) {
      solveMatrixEqn(scale, blc_, trc_);
      chooseComponent(scale, blc_, trc_);
    }
    for (int scale = 0; scale < ns; ++scale)
      if (maxScaleVal_[static_cast<std::size_t>(scale)] * scaleBias_[static_cast<std::size_t>(scale)] >
          globalMaxVal_) {
        globalMaxVal_ = maxScaleVal_[static_cast<std::size_t>(scale)] *
                        scaleBias_[static_cast<std::size_t>(scale)];
        globalMaxPos_ = maxScalePos_[static_cast<std::size_t>(scale)];
        maxScaleIndex_ = scale;
      }
    buildImagePatches();
    updateModelAndRHS(loopgain);
    totalIters_++;
    iterdone++;
    convergedflag = checkConvergence(fluxlimit, loopgain);
    if (convergedflag) break;
  }

  // Update the image-domain residuals to account for the new model components.
  const int nt = ntaylor_;
  const std::size_t nspec = static_cast<std::size_t>(ny_) * ncx_;
  const std::size_t nimg = static_cast<std::size_t>(nx_) * ny_;
  std::vector<float> newModel(nimg), smoothMod(nimg);
  std::vector<cfloat> modelFT(nspec), work(nspec);
  for (int t1 = 0; t1 < nt; ++t1)
    for (int t2 = 0; t2 < nt; ++t2) {
      for (std::size_t k = 0; k < nimg; ++k)
        newModel[k] = vecModel_[static_cast<std::size_t>(t2)][k] -
                      vecInitialModel_[static_cast<std::size_t>(t2)][k];
      forwardR2C(newModel.data(), modelFT.data(), nx_, ny_);
      const std::vector<cfloat>& pf = psfFT_[static_cast<std::size_t>(t1 + t2)];
      for (std::size_t k = 0; k < nspec; ++k) work[k] = pf[k] * modelFT[k];
      backwardC2R(work.data(), smoothMod.data(), nx_, ny_);
      flipQuadrants(smoothMod.data(), nx_, ny_);
      std::vector<float>& d = vecDirty_[static_cast<std::size_t>(t1)];
      for (std::size_t k = 0; k < nimg; ++k) d[k] -= smoothMod[k];
    }

  return iterdone;
}

}  // namespace stdcleaner
}  // namespace casa
