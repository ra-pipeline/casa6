//# tStdPsfWidth.cc: equivalence test for the casacore-free PSF width fit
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
//# ---------------------------------------------------------------------------
//# Verifies casa::stdcleaner::fitPsfGaussianWidth() reproduces casacore
//# AspMatrixCleaner::getPsfGaussianWidth() (the integer pixel width used to
//# seed the Asp init scales), and that the fitted continuous major/minor FWHM
//# match casacore StokesImageUtil::FitGaussianPSF() to within the LM tolerance.
//# The casacore reference uses an exact 1 arcsec/pixel coordinate system so its
//# arcsec beam values equal pixel FWHM directly.

#include <synthesis/ImagerObjects/stdcleaner/StdPsfFit.h>

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/Projection.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/lattices/Lattices/TiledShape.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/scimath/Mathematics/GaussianBeam.h>

#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

// Build a (possibly elliptical, rotated) Gaussian PSF, peak 1.0 at centre.
std::vector<float> makePsf(int nx, int ny, double sigMaj, double sigMin,
                           double thetaDeg) {
  std::vector<float> psf(static_cast<std::size_t>(nx) * ny);
  const double cx = nx / 2, cy = ny / 2;
  const double th = thetaDeg * M_PI / 180.0;
  const double ct = std::cos(th), st = std::sin(th);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double dx = ix - cx, dy = iy - cy;
      const double u = dx * ct + dy * st;
      const double v = -dx * st + dy * ct;
      psf[static_cast<std::size_t>(iy) * nx + ix] = static_cast<float>(
          std::exp(-0.5 * (u * u / (sigMaj * sigMaj) + v * v / (sigMin * sigMin))));
    }
  return psf;
}

// Wrap the raw PSF into a 4D casacore image with an exact 1 arcsec/pixel
// coordinate system (as getPsfGaussianWidth expects).
TempImage<Float> toImage(const std::vector<float>& psf, int nx, int ny) {
  CoordinateSystem cs;
  Matrix<Double> xform(2, 2);
  xform = 0.0;
  xform(0, 0) = 1.0;
  xform(1, 1) = 1.0;
  const Double asec = 4.8481368e-6;  // 1 arcsec in radians
  DirectionCoordinate dirc(MDirection::J2000, Projection(Projection::SIN), 0.0, 0.0,
                           -asec, asec, xform, nx / 2.0, ny / 2.0);
  cs.addCoordinate(dirc);
  Vector<Int> whichStokes(1);
  whichStokes(0) = Stokes::I;
  cs.addCoordinate(StokesCoordinate(whichStokes));
  CoordinateUtil::addFreqAxis(cs);
  TempImage<Float> img(TiledShape(IPosition(4, nx, ny, 1, 1)), cs);
  Array<Float> a(IPosition(4, nx, ny, 1, 1));
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      a(IPosition(4, ix, iy, 0, 0)) = psf[static_cast<std::size_t>(iy) * nx + ix];
  img.put(a);
  return img;
}

bool runCase(const char* name, int nx, int ny, double sigMaj, double sigMin,
             double thetaDeg) {
  std::vector<float> psf = makePsf(nx, ny, sigMaj, sigMin, thetaDeg);

  // --- casacore reference: integer width + continuous beam ---
  TempImage<Float> img = toImage(psf, nx, ny);
  casa::AspMatrixCleaner ac;
  const float wRef = ac.getPsfGaussianWidth(img);

  GaussianBeam beam;
  casa::StokesImageUtil::FitGaussianPSF(img, beam);
  const double majRefPix = beam.getMajor("arcsec");  // 1"/pix -> arcsec == pixels
  const double minRefPix = beam.getMinor("arcsec");

  // --- casacore-free fit ---
  const float wMine = casa::stdcleaner::fitPsfGaussianWidth(psf.data(), nx, ny);
  const casa::stdcleaner::PsfGaussianFit fit =
      casa::stdcleaner::fitPsfGaussian(psf.data(), nx, ny);

  const bool wOk = (wMine == wRef);
  const double majRel = std::fabs(fit.majorPix - majRefPix) / std::max(1e-6, majRefPix);
  const double minRel = std::fabs(fit.minorPix - minRefPix) / std::max(1e-6, minRefPix);
  const bool contOk = (majRel < 0.05) && (minRel < 0.05);
  const bool ok = wOk && contOk;

  std::printf(
      "[%-12s %dx%d sig=%.2f/%.2f pa=%.0f] w %.0f/%.0f%s  major %.3f/%.3f (%.2e) "
      "minor %.3f/%.3f (%.2e) -> %s\n",
      name, nx, ny, sigMaj, sigMin, thetaDeg, wMine, wRef, wOk ? "" : " MISMATCH",
      fit.majorPix, majRefPix, majRel, fit.minorPix, minRefPix, minRel,
      ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  // Circular PSFs of varying width (sigma -> FWHM = 2.3548*sigma).
  ok &= runCase("circ-128-8", 128, 128, 8.0, 8.0, 0.0);
  ok &= runCase("circ-128-6", 128, 128, 6.0, 6.0, 0.0);
  ok &= runCase("circ-128-5", 128, 128, 5.0, 5.0, 0.0);
  ok &= runCase("circ-128-4", 128, 128, 4.0, 4.0, 0.0);
  ok &= runCase("circ-128-10", 128, 128, 10.0, 10.0, 0.0);
  ok &= runCase("circ-96-6", 96, 96, 6.0, 6.0, 0.0);
  ok &= runCase("circ-256-12", 256, 256, 12.0, 12.0, 0.0);
  // Narrow, near-Nyquist PSF (resampling matters most here).
  ok &= runCase("circ-128-2.5", 128, 128, 2.5, 2.5, 0.0);
  // Elliptical / rotated PSFs.
  ok &= runCase("ell-128", 128, 128, 9.0, 5.0, 30.0);
  ok &= runCase("ell-160", 160, 160, 11.0, 6.0, 60.0);
  ok &= runCase("ell-128-90", 128, 128, 8.0, 4.0, 90.0);

  if (!ok) {
    std::printf("tStdPsfWidth: FAILED\n");
    return 1;
  }
  std::printf("tStdPsfWidth: fitPsfGaussianWidth matches casacore\n");
  return 0;
}
