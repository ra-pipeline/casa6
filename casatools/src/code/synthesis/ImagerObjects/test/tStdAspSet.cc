//# tStdAspSet.cc: equivalence test for the STL-only Asp getActiveSetAspen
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
//# Verifies casa::stdcleaner::StdAspCleaner::getActiveSetAspen() reproduces
//# casacore AspMatrixCleaner::getActiveSetAspen() (the LBFGS adaptive-scale
//# selection): the fitted active-set scale sizes and strength are compared.
//# The casacore engine's PSF width is read back and fed to the STL engine so
//# both use identical init scales.

#include <synthesis/ImagerObjects/stdcleaner/StdAspCleaner.h>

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

#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

bool runCase(const char* name, int nx, int ny, float blobScale, unsigned long seed) {
  std::vector<float> psf(static_cast<std::size_t>(nx) * ny);
  std::vector<float> dirty(static_cast<std::size_t>(nx) * ny);
  std::vector<float> mask(static_cast<std::size_t>(nx) * ny, 0.0f);
  const int cx = nx / 2, cy = ny / 2;
  const float psfSig = static_cast<float>(nx) / 16.0f;
  unsigned long s = seed;
  auto rng = [&s]() {
    s = s * 6364136223846793005UL + 1442695040888963407UL;
    return (static_cast<float>((s >> 33) & 0x7fffff) / 4194304.0f) - 1.0f;
  };
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const std::size_t k = static_cast<std::size_t>(iy) * nx + ix;
      const float dx = float(ix - cx), dy = float(iy - cy);
      psf[k] = std::exp(-(dx * dx + dy * dy) / (2.0f * psfSig * psfSig));
      // Dominant extended Gaussian blob (so an extended init scale is chosen).
      dirty[k] = std::exp(-(dx * dx + dy * dy) / (2.0f * blobScale * blobScale)) +
                 0.01f * rng();
      if (ix > nx / 4 && ix < 3 * nx / 4 && iy > ny / 4 && iy < 3 * ny / 4)
        mask[k] = 1.0f;
    }

  // --- casacore reference ---
  Matrix<Float> mpsf(nx, ny), mdirty(nx, ny), mmask(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      mpsf(ix, iy) = psf[static_cast<std::size_t>(iy) * nx + ix];
      mdirty(ix, iy) = dirty[static_cast<std::size_t>(iy) * nx + ix];
      mmask(ix, iy) = mask[static_cast<std::size_t>(iy) * nx + ix];
    }
  casa::AspMatrixCleaner ac;
  ac.setPsf(mpsf);
  // Build a coordinate system with an exact 1 arcsec/pixel increment so
  // getPsfGaussianWidth() returns a sensible pixel width (~FWHM of the PSF).
  CoordinateSystem cs;
  {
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
  }
  TempImage<Float> psfImg(TiledShape(IPosition(4, nx, ny, 1, 1)), cs);
  Array<Float> psf4d(IPosition(4, nx, ny, 1, 1));
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      psf4d(IPosition(4, ix, iy, 0, 0)) = psf[static_cast<std::size_t>(iy) * nx + ix];
  psfImg.put(psf4d);
  const float w = ac.getPsfGaussianWidth(psfImg);
  ac.setInitScaleXfrs(w);
  ac.setInitScalePsfs();
  ac.setInitScaleMasks(Array<Float>(mmask), 0.99f);
  ac.setDirty(mdirty);
  const std::vector<Float> scalesRef = ac.getActiveSetAspen();
  const float strengthRef = ac.strengthOptimum();

  // --- StdAspCleaner ---
  casa::stdcleaner::StdAspCleaner sc;
  sc.setPsf(psf.data(), nx, ny, w);
  sc.setInitScaleXfrs();
  sc.setInitScaleMasks(mask.data(), 0.99f);
  sc.setDirty(dirty.data(), nx, ny);
  const std::vector<float> scalesMine = sc.getActiveSetAspen();
  const float strengthMine = sc.strengthOptimum();

  bool ok = (scalesRef.size() == scalesMine.size());
  double maxScaleRel = 0.0;
  if (ok)
    for (std::size_t i = 0; i < scalesRef.size(); ++i) {
      const double d = std::fabs(scalesMine[i] - scalesRef[i]);
      const double r = (std::fabs(scalesRef[i]) > 1e-6) ? d / std::fabs(scalesRef[i]) : d;
      maxScaleRel = std::max(maxScaleRel, r);
    }
  const double strRel = (std::fabs(strengthRef) > 1e-6)
                            ? std::fabs(strengthMine - strengthRef) / std::fabs(strengthRef)
                            : std::fabs(strengthMine - strengthRef);
  ok = ok && (maxScaleRel < 2e-2) && (strRel < 2e-2);
  std::printf("[%s %dx%d blob=%.1f w=%.1f] nScales %zu/%zu scaleRel=%.3e "
              "strength %.5g/%.5g (rel %.3e) -> %s\n",
              name, nx, ny, blobScale, w, scalesMine.size(), scalesRef.size(),
              maxScaleRel, strengthMine, strengthRef, strRel, ok ? "OK" : "FAIL");
  if (!scalesRef.empty())
    std::printf("    scaleRef[0]=%.5g scaleMine[0]=%.5g\n", (double)scalesRef[0],
                (double)scalesMine[0]);
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("blob-128", 128, 128, 10.0f, 1);
  ok &= runCase("blob-96", 96, 96, 8.0f, 7);
  if (!ok) {
    std::printf("tStdAspSet: FAILED\n");
    return 1;
  }
  std::printf("tStdAspSet: getActiveSetAspen matches casacore\n");
  return 0;
}
