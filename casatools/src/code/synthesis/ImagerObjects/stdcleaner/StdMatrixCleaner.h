//# StdMatrixCleaner.h: casacore-free multi-scale CLEAN engine (STL + PocketFFT)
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
//# casacore-free port of the multi-scale CLEAN engine casacore
//# synthesis::MatrixCleaner, built on the verified STL primitives StdFFT
//# (PocketFFT), StdScales and StdImageMath.  Images are row-major (ny, nx).
//#
//# Implements the setup phase (setPsf / defineScales / setDirty /
//# computeScaleConvolutions, mirroring MatrixCleaner::setscales) and the
//# multi-scale minor-cycle clean() loop (mirroring MatrixCleaner::clean).

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDMATRIXCLEANER_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDMATRIXCLEANER_H

#include <array>
#include <complex>
#include <vector>

namespace casa {
namespace stdcleaner {

class StdMatrixCleaner {
 public:
  StdMatrixCleaner() = default;

  // itsXfr = fft0(psf); also records the PSF peak position.  Row-major (ny, nx).
  void setPsf(const float* psf, int nx, int ny);

  // Store and sort (ascending) the scale sizes, as MatrixCleaner::defineScales.
  void defineScales(const std::vector<float>& scaleSizes);

  // Store the dirty image (row-major (ny, nx)).
  void setDirty(const float* dirty, int nx, int ny);

  // Body of MatrixCleaner::setscales(): scale images + transforms, PSF*scale,
  // dirty*scale and PSF*scale*otherscale convolutions.  Requires setPsf(),
  // defineScales() and setDirty() first.  Also builds scale masks if a mask is set.
  void computeScaleConvolutions();

  // Optional clean mask (row-major (ny, nx)).  maskThreshold > 0 clips the
  // scale masks to 0/1; <= 0 treats mask values as weights.
  void setMask(const float* mask, int nx, int ny, float maskThreshold = 0.9f);

  // Control parameters (subset of MatrixCleaner::setcontrol + accessors).
  void setControl(int niter, float gain, float threshold,
                  float smallScaleBias = 0.0f, int startingIter = 0);
  void setIgnoreCenterBox(bool b) { ignoreCenterBox_ = b; }

  // Multi-scale minor cycle (mirrors MatrixCleaner::clean).  model is updated in
  // place (row-major (ny, nx)); the internal dirty*scale residuals are updated
  // too.  Returns the casacore convergence code (1 converged, 0 not, <0 stopped).
  int clean(float* model);

  // ---- results / accessors ----
  int nx() const { return nx_; }
  int ny() const { return ny_; }
  int nscales() const { return static_cast<int>(scaleSizes_.size()); }
  int iterationDone() const { return iteration_; }
  float strengthOptimum() const { return strengthOptimum_; }
  float totalFlux() const { return totalFlux_; }
  const std::vector<float>& scaleSizes() const { return scaleSizes_; }

  const std::vector<float>& psfConvScale(int scale) const {
    return psfConvScales_[static_cast<std::size_t>(scale)];
  }
  const std::vector<float>& psfConvScales(int scale, int otherscale) const {
    return psfConvScales_[static_cast<std::size_t>(crossIndex(scale, otherscale))];
  }
  const std::vector<float>& dirtyConvScale(int scale) const {
    return dirtyConvScales_[static_cast<std::size_t>(scale)];
  }
  const std::vector<float>& scaleMask(int scale) const {
    return scaleMasks_[static_cast<std::size_t>(scale)];
  }

 private:
  int crossIndex(int scale, int otherscale) const;
  void makeScaleMasks();
  float thresholdValue() const;

  int nx_ = 0;
  int ny_ = 0;
  int ncx_ = 0;  // nx/2 + 1
  int psfPeakX_ = 0;
  int psfPeakY_ = 0;

  std::vector<float> scaleSizes_;
  std::vector<float> dirty_;
  std::vector<std::complex<float>> psfXfr_;                  // itsXfr

  std::vector<std::vector<std::complex<float>>> scaleXfrs_;  // per scale
  std::vector<std::vector<float>> scales_;                   // real scale images
  std::vector<std::vector<float>> psfConvScales_;            // (nscales+1)^2
  std::vector<std::vector<float>> dirtyConvScales_;          // per scale

  // mask
  bool hasMask_ = false;
  std::vector<float> mask_;
  float maskThreshold_ = 0.9f;
  std::vector<std::vector<float>> scaleMasks_;               // per scale

  // control
  float gain_ = 0.1f;
  int maxNiter_ = 0;
  float threshold_ = 0.0f;
  float smallScaleBias_ = 0.0f;
  int startingIter_ = 0;
  bool ignoreCenterBox_ = false;

  // results
  float strengthOptimum_ = 0.0f;
  float totalFlux_ = 0.0f;
  float maximumResidual_ = 0.0f;
  int iteration_ = 0;
};

}  // namespace stdcleaner
}  // namespace casa

#endif
