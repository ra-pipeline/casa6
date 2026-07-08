//# StdPsfFit.h: casacore-free 2-D Gaussian fit of a PSF main lobe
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
//# Casacore-free reproduction of the PSF Gaussian-width fit that the Asp CLEAN
//# needs to seed its initial scale sizes.  In CASA the width comes from
//# AspMatrixCleaner::getPsfGaussianWidth(), which fits a 2-D Gaussian to the
//# PSF main lobe via casacore StokesImageUtil::FitGaussianPSF (Gaussian2D model
//# + NonLinearFitLM + Interpolate2D::CUBIC resampling) and returns the average
//# FWHM of the fitted beam in pixels.  This module reproduces that algorithm
//# from raw pixels only (no casacore, no coordinate system): peak location,
//# the main-lobe point selection (FindNpoints), bicubic resampling, and a
//# Levenberg-Marquardt fit of the same Gaussian2D functional form.
//#
//# The whole angular-unit machinery of the casacore version cancels for square
//# pixels: getPsfGaussianWidth divides each fitted FWHM axis (arcsec) by the
//# matching pixel increment (arcsec), so the result is simply the fitted FWHM
//# expressed in pixels.  We therefore fit directly in pixel coordinates.
//#
//# Row-major storage (ny rows of nx), img[y * nx + x], matching the rest of
//# the stdcleaner kernels.

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDPSFFIT_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDPSFFIT_H

namespace casa {
namespace stdcleaner {

// Result of the 2-D Gaussian fit, in pixel units.
struct PsfGaussianFit {
  double majorPix = 0.0;  // major-axis FWHM in pixels
  double minorPix = 0.0;  // minor-axis FWHM in pixels
  double paDeg = 0.0;     // position angle in degrees (casacore convention)
  bool converged = false; // whether the LM fit converged
};

// Fit a 2-D Gaussian to the PSF main lobe (casacore-free reproduction of
// StokesImageUtil::FitGaussianPSF).  psfcutoff is the relative amplitude below
// which pixels are excluded from the fit (casacore default 0.35).
PsfGaussianFit fitPsfGaussian(const float* psf, int nx, int ny,
                              float psfcutoff = 0.35f);

// Casacore-free reproduction of AspMatrixCleaner::getPsfGaussianWidth():
// ceil((majorFWHM + minorFWHM) / 2) in pixels, using the fit above.
float fitPsfGaussianWidth(const float* psf, int nx, int ny,
                          float psfcutoff = 0.35f);

}  // namespace stdcleaner
}  // namespace casa

#endif
