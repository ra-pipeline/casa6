//# tStdPeak.cc: equivalence test for the STL-only peak-search primitives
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
//# Verifies casa::stdcleaner::findMaxAbs()/findMaxAbsMask() reproduce casacore
//# MatrixCleaner::findMaxAbs()/findMaxAbsMask() (value and position, including
//# tie-breaking) via a test subclass.

#include <synthesis/ImagerObjects/stdcleaner/StdImageMath.h>

#include <synthesis/MeasurementEquations/MatrixCleaner.h>

#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Arrays/Matrix.h>

#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

class ExposeCleaner : public casa::MatrixCleaner {
 public:
  using casa::MatrixCleaner::findMaxAbs;
  using casa::MatrixCleaner::findMaxAbsMask;
};

struct Lcg {
  unsigned long s;
  explicit Lcg(unsigned long seed) : s(seed) {}
  float next() {
    s = s * 6364136223846793005UL + 1442695040888963407UL;
    return (static_cast<float>((s >> 33) & 0x7fffff) / 4194304.0f) - 1.0f;
  }
};

bool runCase(const char* name, int nx, int ny, unsigned long seed, bool withMask) {
  Lcg rng(seed);
  Matrix<Float> a(nx, ny), m(nx, ny);
  std::vector<float> ab(static_cast<std::size_t>(nx) * ny);
  std::vector<float> mb(static_cast<std::size_t>(nx) * ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const float v = rng.next();
      a(ix, iy) = v;
      ab[static_cast<std::size_t>(iy) * nx + ix] = v;
      const float w = withMask ? ((rng.next() > 0.0f) ? 1.0f : 0.0f) : 1.0f;
      m(ix, iy) = w;
      mb[static_cast<std::size_t>(iy) * nx + ix] = w;
    }
  // Seed a couple of exact-magnitude ties to exercise tie-breaking.
  a(1, 0) = 0.99f; a(2, 0) = -0.99f;
  ab[1] = 0.99f; ab[2] = -0.99f;

  ExposeCleaner ec;
  Float refVal = 0.0f;
  IPosition refPos;
  casa::stdcleaner::PeakResult got;
  if (withMask) {
    ec.findMaxAbsMask(a, m, refVal, refPos);
    got = casa::stdcleaner::findMaxAbsMask(ab.data(), mb.data(), nx, ny);
  } else {
    ec.findMaxAbs(a, refVal, refPos);
    got = casa::stdcleaner::findMaxAbs(ab.data(), nx, ny);
  }

  const bool ok = (got.value == refVal) && (got.ix == refPos(0)) &&
                  (got.iy == refPos(1));
  std::printf("[%s] val: %.6g/%.6g pos: (%d,%d)/(%d,%d) -> %s\n", name, got.value,
              (double)refVal, got.ix, got.iy, (int)refPos(0), (int)refPos(1),
              ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("abs-64", 64, 64, 1, false);
  ok &= runCase("abs-rect", 80, 48, 7, false);
  ok &= runCase("mask-64", 64, 64, 13, true);
  ok &= runCase("mask-rect", 48, 80, 21, true);
  ok &= runCase("abs-16", 16, 16, 99, false);
  if (!ok) {
    std::printf("tStdPeak: FAILED\n");
    return 1;
  }
  std::printf("tStdPeak: all cases passed\n");
  return 0;
}
