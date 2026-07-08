//# StdMultiTermCleaner.h: casacore-free multi-term (MTMFS) CLEAN engine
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
//# ---------------------------------------------------------------------------
//# casacore-free port of the multi-term (MTMFS) CLEAN engine casacore
//# synthesis::MultiTermMatrixCleaner, built on the verified STL primitives.
//# Row-major (ny, nx).  Covers the setup (per-scale Taylor Hessian +
//# convolution patches) and the mtclean() multi-term minor-cycle loop.

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDMULTITERMCLEANER_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDMULTITERMCLEANER_H

#include <array>
#include <complex>
#include <vector>

namespace casa {
namespace stdcleaner {

class StdMultiTermCleaner {
 public:
  StdMultiTermCleaner() = default;

  // nterms Taylor terms; the PSF has psfNTaylor = 2*nterms-1 spectral terms.
  void setNTaylorTerms(int nterms);
  void setScales(const std::vector<float>& scales);
  void setDims(int nx, int ny);
  void setSmallScaleBias(float b) { smallScaleBias_ = b; }

  // Store the FFT of PSF Taylor term `order` (0..psfNTaylor-1); order 0 also
  // records the PSF peak position.  Row-major (ny, nx).
  void setPsf(int order, const float* psf);

  // Residual (dirty) / model image for Taylor term `order`.  Row-major (ny, nx).
  void setResidual(int order, const float* dirty);
  void setModel(int order, const float* model);
  // Optional clean mask (row-major (ny, nx)).
  void setMask(const float* mask, float maskThreshold = 0.1f);

  // Scale images' transforms, per-scale bias, PSF support and scale patches.
  void setupScaleFunctions();

  // Per-scale ntaylor x ntaylor Hessian + inverse, and the (t1,t2,s1,s2)
  // convolution patches.  Returns 0, or -2 if any scale Hessian is singular.
  int computeHessian();

  // Multi-term minor cycle (mirrors MultiTermMatrixCleaner::mtclean).  Returns
  // the number of iterations done, or -2 on non-invertible Hessian.
  int mtclean(int maxniter, float stopfraction, float inputgain, float userthreshold);

  int ntaylor() const { return ntaylor_; }
  int nscales() const { return static_cast<int>(scaleSizes_.size()); }

  const std::vector<double>& invHessian(int scale) const {
    return invMatA_[static_cast<std::size_t>(scale)];
  }
  const std::vector<double>& hessian(int scale) const {
    return matA_[static_cast<std::size_t>(scale)];
  }
  // Model / residual images for Taylor term `order` (row-major (ny, nx)).
  const std::vector<float>& model(int order) const {
    return vecModel_[static_cast<std::size_t>(order)];
  }
  const std::vector<float>& residual(int order) const {
    return vecDirty_[static_cast<std::size_t>(order)];
  }

 private:
  int crossIndex4(int t1, int t2, int s1, int s2) const;  // IND4
  int ind2(int taylor, int scale) const { return taylor * nscales() + scale; }
  void setupUserMask();
  void computeRHS();
  void buildImagePatches();
  void solveMatrixEqn(int scale, const std::array<int, 2>& blc,
                      const std::array<int, 2>& trc);
  void chooseComponent(int scale, const std::array<int, 2>& blc,
                       const std::array<int, 2>& trc);
  void updateModelAndRHS(float loopgain);
  int checkConvergence(float& fluxlimit, float& loopgain);

  int nx_ = 0, ny_ = 0, ncx_ = 0;
  int ntaylor_ = 0, psfNTaylor_ = 0;
  int psfPeakX_ = 0, psfPeakY_ = 0;
  int psfSupport_ = 0;  // patch side length
  float smallScaleBias_ = 0.0f;

  std::vector<float> scaleSizes_;
  std::vector<float> scaleBias_;
  std::vector<std::vector<std::complex<float>>> psfFT_;     // psfNTaylor
  std::vector<std::vector<std::complex<float>>> scaleFT_;   // nscales
  std::vector<std::vector<float>> vecScales_;               // psfSupport^2 scale patches

  std::vector<std::vector<double>> matA_;     // per scale, ntaylor x ntaylor
  std::vector<std::vector<double>> invMatA_;  // per scale, ntaylor x ntaylor
  std::vector<std::vector<float>> cubeA_;      // psfSupport^2 patches, IND4

  std::vector<std::vector<float>> matR_;       // RHS, per (taylor,scale), full
  std::vector<std::vector<float>> matCoeffs_;  // coeffs, per (taylor,scale), full
  std::vector<std::vector<float>> vecModel_;
  std::vector<std::vector<float>> vecInitialModel_;
  std::vector<std::vector<float>> vecDirty_;
  std::vector<std::vector<float>> vecScaleMasks_;  // per scale, full
  std::vector<std::vector<float>> vecWork_;        // per scale scratch, full

  bool hasMask_ = false;
  std::vector<float> mask_;
  float maskThreshold_ = 0.1f;

  // minor-cycle state
  float globalMaxVal_ = 0.0f;
  std::array<int, 2> globalMaxPos_{0, 0};
  int maxScaleIndex_ = 0;
  std::array<int, 2> blc_{0, 0}, trc_{0, 0}, blcPsf_{0, 0}, trcPsf_{0, 0};
  std::vector<float> maxScaleVal_;
  std::vector<std::array<int, 2>> maxScalePos_;
  float prevMax_ = 1e10f, minMax_ = 1e10f;
  int totalIters_ = 0, itercount_ = 0;
  float stopfraction_ = 0.0f, inputgain_ = 0.0f, userthreshold_ = 0.0f;
  int maxniter_ = 0;
};

}  // namespace stdcleaner
}  // namespace casa

#endif
