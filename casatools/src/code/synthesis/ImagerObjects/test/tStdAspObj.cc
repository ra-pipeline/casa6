//# tStdAspObj.cc: equivalence test for the STL-only Asp objective function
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
//# Verifies casa::stdcleaner::objfuncAspStd reproduces casacore objfunc_alglib
//# (func value and gradient) for the Asp LBFGS objective, on identical inputs.

#include <synthesis/ImagerObjects/stdcleaner/StdAspObjFunc.h>

#include <synthesis/MeasurementEquations/objfunc_alglib.h>

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/FFTServer.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

bool runCase(const char* name, int nx, int ny, double amp, double scale,
             unsigned long seed) {
  std::vector<float> dirty(static_cast<std::size_t>(nx) * ny);
  std::vector<float> psf(static_cast<std::size_t>(nx) * ny);
  const int cx = nx / 2, cy = ny / 2;
  const float sig = static_cast<float>(nx) / 12.0f;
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

  alglib::real_1d_array x;
  x.setlength(2);
  x[0] = amp;
  x[1] = scale;

  // --- casacore reference ---
  Matrix<Float> mdirty(nx, ny), mpsf(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      mdirty(ix, iy) = dirty[static_cast<std::size_t>(iy) * nx + ix];
      mpsf(ix, iy) = psf[static_cast<std::size_t>(iy) * nx + ix];
    }
  FFTServer<Float, Complex> fft(IPosition(2, nx, ny));
  Matrix<Complex> psfFT;
  { Matrix<Float> tmp(mpsf); fft.fft0(psfFT, tmp); }
  std::vector<IPosition> centers = {IPosition(2, cx, cy)};
  casa::ParamAlglibObj param(mdirty, psfFT, centers, fft);
  double funcRef = 0.0;
  alglib::real_1d_array gradRef;
  gradRef.setlength(2);
  casa::objfunc_alglib(x, funcRef, gradRef, &param);

  // --- StdParamAspObj ---
  std::vector<std::array<int, 2>> centStd = {{cx, cy}};
  casa::stdcleaner::StdParamAspObj pobj(dirty.data(), psf.data(), nx, ny, centStd);
  double funcMine = 0.0;
  alglib::real_1d_array gradMine;
  gradMine.setlength(2);
  casa::stdcleaner::objfuncAspStd(x, funcMine, gradMine, &pobj);

  auto rel = [](double a, double b) {
    const double d = std::fabs(a - b);
    return (std::fabs(b) > 1e-12) ? d / std::fabs(b) : d;
  };
  const double rf = rel(funcMine, funcRef);
  const double rg0 = rel(gradMine[0], gradRef[0]);
  const double rg1 = rel(gradMine[1], gradRef[1]);
  const bool ok = rf < 1e-3 && rg0 < 1e-3 && rg1 < 1e-3;
  std::printf("[%s %dx%d amp=%.2f sc=%.2f] func %.6g/%.6g (rel %.2e) grad0 rel %.2e "
              "grad1 rel %.2e -> %s\n",
              name, nx, ny, amp, scale, funcMine, funcRef, rf, rg0, rg1,
              ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("a", 64, 64, 1.0, 5.0, 1);
  ok &= runCase("b", 64, 64, 0.8, 8.0, 7);
  ok &= runCase("c", 96, 96, 1.2, 4.0, 13);
  ok &= runCase("d", 80, 80, 1.0, 12.0, 21);
  if (!ok) {
    std::printf("tStdAspObj: FAILED\n");
    return 1;
  }
  std::printf("tStdAspObj: objective function matches casacore\n");
  return 0;
}
