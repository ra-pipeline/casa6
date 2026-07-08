//# tStdScales.cc: equivalence test for the STL-only scale-image primitives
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
//# Verifies casa::stdcleaner::makeScale() reproduces casacore
//# MatrixCleaner::makeScale() (reached through a test subclass) for a range of
//# scale sizes and image shapes.  A casacore column-major (nx,ny) Matrix and a
//# row-major (ny,nx) buffer share the same linear storage, so values compare
//# element for element.

#include <synthesis/ImagerObjects/stdcleaner/StdScales.h>

#include <synthesis/MeasurementEquations/MatrixCleaner.h>

#include <casacore/casa/Arrays/Matrix.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

// Expose the protected makeScale() of MatrixCleaner for direct comparison.
class ExposeCleaner : public casa::MatrixCleaner {
 public:
  using casa::MatrixCleaner::makeScale;
};

bool runCase(int nx, int ny, float scaleSize) {
  ExposeCleaner ec;
  Matrix<Float> ref(nx, ny);
  ec.makeScale(ref, scaleSize);

  std::vector<float> mine(static_cast<std::size_t>(nx) * ny);
  casa::stdcleaner::makeScale(mine.data(), nx, ny, scaleSize);

  double maxDiff = 0.0, maxRef = 0.0;
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double r = ref(ix, iy);
      const double m = mine[static_cast<std::size_t>(iy) * nx + ix];
      maxDiff = std::max(maxDiff, std::fabs(m - r));
      maxRef = std::max(maxRef, std::fabs(r));
    }
  const double rel = (maxRef > 0.0) ? maxDiff / maxRef : maxDiff;
  const bool ok = maxDiff <= 1e-6 * std::max(1.0, maxRef);
  std::printf("[%dx%d scale=%.2f] maxDiff=%.3e maxRef=%.3e rel=%.3e -> %s\n", nx, ny,
              scaleSize, maxDiff, maxRef, rel, ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase(64, 64, 0.0f);    // delta
  ok &= runCase(64, 64, 5.0f);
  ok &= runCase(64, 64, 10.5f);
  ok &= runCase(100, 100, 20.0f);
  ok &= runCase(80, 48, 7.0f);
  ok &= runCase(128, 128, 40.0f);
  ok &= runCase(48, 48, 3.0f);
  if (!ok) {
    std::printf("tStdScales: FAILED\n");
    return 1;
  }
  std::printf("tStdScales: all cases passed\n");
  return 0;
}
