//# tStdMatrixCleaner.cc: equivalence test for the STL-only multi-scale setup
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
//# Verifies the setup phase of casa::stdcleaner::StdMatrixCleaner (scale, PSF*
//# scale and dirty*scale convolutions) reproduces casacore MatrixCleaner's
//# internal itsPsfConvScales/itsDirtyConvScales (reached via a test subclass).

#include <synthesis/ImagerObjects/stdcleaner/StdMatrixCleaner.h>

#include <synthesis/MeasurementEquations/MatrixCleaner.h>

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

class ExposeCleaner : public casa::MatrixCleaner {
 public:
  using casa::MatrixCleaner::itsDirtyConvScales;
  using casa::MatrixCleaner::itsPsfConvScales;
  using casa::MatrixCleaner::itsScales;
};

double compare(const Matrix<Float>& ref, const std::vector<float>& mine, int nx,
               int ny, double& maxRef) {
  double maxDiff = 0.0;
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double r = ref(ix, iy);
      const double m = mine[static_cast<std::size_t>(iy) * nx + ix];
      maxDiff = std::max(maxDiff, std::fabs(m - r));
      maxRef = std::max(maxRef, std::fabs(r));
    }
  return maxDiff;
}

bool runCase(const char* name, int nx, int ny, const std::vector<float>& scales,
             unsigned long seed) {
  // Centred Gaussian PSF (peak 1 at centre) and a noisy dirty image with a point.
  std::vector<float> psf(static_cast<std::size_t>(nx) * ny);
  std::vector<float> dirty(static_cast<std::size_t>(nx) * ny);
  const int cx = nx / 2, cy = ny / 2;
  const float sig = static_cast<float>(nx) / 8.0f;
  unsigned long s = seed;
  auto rng = [&s]() {
    s = s * 6364136223846793005UL + 1442695040888963407UL;
    return (static_cast<float>((s >> 33) & 0x7fffff) / 4194304.0f) - 1.0f;
  };
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const std::size_t k = static_cast<std::size_t>(iy) * nx + ix;
      const float dx = float(ix - cx), dy = float(iy - cy);
      psf[k] = std::exp(-(dx * dx + dy * dy) / (2.0f * sig * sig));
      dirty[k] = 0.3f * rng();
    }
  dirty[static_cast<std::size_t>(cy) * nx + cx] += 1.0f;

  // --- casacore reference ---
  Matrix<Float> mpsf(nx, ny), mdirty(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      mpsf(ix, iy) = psf[static_cast<std::size_t>(iy) * nx + ix];
      mdirty(ix, iy) = dirty[static_cast<std::size_t>(iy) * nx + ix];
    }
  Vector<Float> vscales(scales.size());
  for (std::size_t i = 0; i < scales.size(); ++i) vscales(i) = scales[i];

  ExposeCleaner ec;
  ec.setPsf(mpsf);
  ec.setDirty(mdirty);
  // Work around a casacore quirk: the all-in-one setscales(Vector) writes
  // itsScales[scale] but (unlike the makePsfScales path) never resizes the
  // itsScales Block.  Pre-size it; destroyScales() early-returns on a fresh
  // cleaner (itsScalesValid==false), so this survives into setscales().
  ec.itsScales.resize(scales.size());
  ec.setscales(vscales);

  // --- StdMatrixCleaner ---
  casa::stdcleaner::StdMatrixCleaner sc;
  sc.setPsf(psf.data(), nx, ny);
  sc.setDirty(dirty.data(), nx, ny);
  sc.defineScales(scales);
  sc.computeScaleConvolutions();

  double maxDiff = 0.0, maxRef = 0.0;
  for (int scl = 0; scl < sc.nscales(); ++scl) {
    maxDiff = std::max(maxDiff, compare(ec.itsPsfConvScales[scl],
                                        sc.psfConvScale(scl), nx, ny, maxRef));
    maxDiff = std::max(maxDiff, compare(ec.itsDirtyConvScales[scl],
                                        sc.dirtyConvScale(scl), nx, ny, maxRef));
  }
  const double rel = (maxRef > 0.0) ? maxDiff / maxRef : maxDiff;
  const bool ok = rel < 1e-4;
  std::printf("[%s %dx%d ns=%d] maxDiff=%.3e maxRef=%.3e rel=%.3e -> %s\n", name, nx,
              ny, sc.nscales(), maxDiff, maxRef, rel, ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("sq", 64, 64, {0.0f, 5.0f, 10.0f}, 1);
  ok &= runCase("rect", 96, 64, {0.0f, 6.0f, 12.0f, 24.0f}, 7);
  ok &= runCase("one", 64, 64, {0.0f}, 13);
  if (!ok) {
    std::printf("tStdMatrixCleaner: FAILED\n");
    return 1;
  }
  std::printf("tStdMatrixCleaner: setup phase matches casacore\n");
  return 0;
}
