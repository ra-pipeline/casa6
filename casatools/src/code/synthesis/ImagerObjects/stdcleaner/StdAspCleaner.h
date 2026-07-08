//# StdAspCleaner.h: casacore-free adaptive-scale (Asp) CLEAN engine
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
//# casacore-free port of the adaptive-scale (Asp) CLEAN engine casacore
//# synthesis::AspMatrixCleaner, built on the verified STL primitives (StdFFT,
//# StdImageMath) and the vendored ALGLIB LBFGS optimizer + the ported objective
//# StdAspObjFunc.  Row-major (ny, nx).
//#
//# This increment implements the init-scale setup (setInitScaleXfrs /
//# setInitScaleMasks), maxDirtyConvInitScales and getActiveSetAspen (the LBFGS
//# adaptive-scale selection).  The full aspclean() loop is a later increment.

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDASPCLEANER_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDASPCLEANER_H

#include <array>
#include <complex>
#include <vector>

namespace casa {
namespace stdcleaner {

class StdAspCleaner {
 public:
  StdAspCleaner() = default;

  // itsXfr = fft0(psf); records the PSF peak; psfWidth is the Gaussian PSF width
  // in pixels (computed by the casacore adaptor and passed in — a boundary input).
  void setPsf(const float* psf, int nx, int ny, float psfWidth);

  // Self-sufficient overload: computes the Gaussian PSF width from the raw PSF
  // pixels with the casacore-free fit (StdPsfFit) instead of taking it as an
  // input, so the engine needs no coordinate system / casacore.  Returns the
  // fitted width in pixels.
  float setPsf(const float* psf, int nx, int ny);

  // Default init scales {0, w, 2w, 4w, 8w} and their transforms (Gaussian blobs).
  void setInitScaleXfrs();

  // Clean mask -> per-init-scale masks (mask * scale, thresholded, bordered) and
  // the mask bounding box (blcDirty/trcDirty).
  void setInitScaleMasks(const float* mask, float maskThreshold = 0.99f);

  void setDirty(const float* dirty, int nx, int ny);

  // Control parameters (subset of setaspcontrol): gain, max iterations, stopping
  // threshold, the Asp "fused" threshold and the starting iteration.
  void setControl(float gain, int niter, float threshold, float fusedThreshold,
                  int startingIter = 0);

  // Asp minor cycle (mirrors AspMatrixCleaner::aspclean).  model and the internal
  // dirty (residual) are updated in place.  getActiveSetAspen() must have been
  // called once first (as the adaptor does) to seed the optimum.  Returns the
  // casacore convergence code.
  int aspclean(float* model);

  const std::vector<float>& residual() const { return dirty_; }
  float peakResidual() const { return peakResidual_; }
  int iterationDone() const { return iteration_; }

  // Peak among the dirty*init-scale images -> optimum scale / strength / position
  // (mirrors AspMatrixCleaner::maxDirtyConvInitScales, norm method 1).
  void maxDirtyConvInitScales(float& strengthOptimum, int& optimumScale,
                              std::array<int, 2>& positionOptimum);

  // Adaptive-scale selection: build dirty*init-scale, find the optimum, and (if it
  // is an extended scale) refine its (amp, width) with LBFGS.  Returns the fitted
  // active-set scale sizes (mirrors AspMatrixCleaner::getActiveSetAspen).
  std::vector<float> getActiveSetAspen();

  // results
  float strengthOptimum() const { return strengthOptimum_; }
  float optimumScaleSize() const { return optimumScaleSize_; }
  int optimumScale() const { return optimumScale_; }
  const std::array<int, 2>& positionOptimum() const { return positionOptimum_; }

 private:
  void makeInitScale(float* out, float scaleSize) const;
  // Gaussian scale image of size scaleSize centred at (cx, cy) (makeScaleImage).
  void makeScaleImage(float* out, float scaleSize, int cx, int cy) const;
  void switchedToHogbom(bool runlong);
  float threshold() const { return threshold_; }
  float peakResidualMasked() const;  // max|dirty * initScaleMasks[0]|

  int nx_ = 0, ny_ = 0, ncx_ = 0;
  int psfPeakX_ = 0, psfPeakY_ = 0;
  float psfWidth_ = 0.0f;
  int nInitScales_ = 0;
  int normMethod_ = 1;
  bool switchedToHogbom_ = false;

  std::vector<float> psf_;
  std::vector<std::complex<float>> psfFT_;   // itsXfr
  std::vector<float> initScaleSizes_;
  std::vector<std::vector<std::complex<float>>> initScaleXfrs_;
  std::vector<std::vector<float>> initScaleMasks_;

  bool hasMask_ = false;
  float maskThreshold_ = 0.99f;
  std::array<int, 2> blcDirty_{0, 0}, trcDirty_{0, 0};

  std::vector<float> dirty_;
  std::vector<std::vector<float>> dirtyConvInitScales_;

  // results
  float strengthOptimum_ = 0.0f;
  int optimumScale_ = 0;
  std::array<int, 2> positionOptimum_{0, 0};
  float optimumScaleSize_ = 0.0f;
  std::vector<float> goodAspAmplitude_;
  std::vector<float> goodAspActiveSet_;
  std::vector<std::array<int, 2>> goodAspCenter_;

  // control
  float gain_ = 0.1f;
  int maxNiter_ = 0;
  float threshold_ = 0.0f;
  float fusedThreshold_ = 0.0f;
  int startingIter_ = 0;

  // minor-cycle state (mirrors AspMatrixCleaner)
  float peakResidual_ = 0.0f;
  float prevPeakResidual_ = 0.0f;
  float totalFlux_ = 0.0f;
  int iteration_ = 0;
  unsigned int numNoChange_ = 0;
  unsigned int numHogbomIter_ = 0;
  std::vector<int> numIterNoGoodAspen_;  // last <=10 iters (deque-like)
};

}  // namespace stdcleaner
}  // namespace casa

#endif
