//# tStdMTHessian.cc: equivalence test for the STL-only MTMFS Hessian setup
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
//# Verifies casa::stdcleaner::StdMultiTermCleaner::computeHessian() reproduces
//# casacore MultiTermMatrixCleaner's inverse Taylor Hessian (getinvhessian,
//# i.e. invMatA_p[0]).

#include <synthesis/ImagerObjects/stdcleaner/StdMultiTermCleaner.h>

#include <synthesis/MeasurementEquations/MultiTermMatrixCleaner.h>

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

// PSF Taylor term `order`: a centred Gaussian with an order-dependent peak
// amplitude.  The amplitudes are chosen so the (Hankel) Taylor Hessian
// A(t1,t2) = amp_{t1+t2} * (scale response) is positive definite.
std::vector<float> makePsf(int order, int nx, int ny) {
  static const float amp[5] = {1.0f, 0.4f, 0.5f, 0.3f, 0.45f};
  std::vector<float> p(static_cast<std::size_t>(nx) * ny);
  const int cx = nx / 2, cy = ny / 2;
  const float sig = static_cast<float>(nx) / 12.0f;
  const float a = amp[order % 5];
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const float dx = float(ix - cx), dy = float(iy - cy);
      p[static_cast<std::size_t>(iy) * nx + ix] =
          a * std::exp(-(dx * dx + dy * dy) / (2.0f * sig * sig));
    }
  return p;
}

bool runCase(const char* name, int nx, int ny, int nterms,
             const std::vector<float>& scales) {
  const int psfNT = 2 * nterms - 1;
  std::vector<std::vector<float>> psfs;
  for (int o = 0; o < psfNT; ++o) psfs.push_back(makePsf(o, nx, ny));

  // --- casacore reference ---
  casa::MultiTermMatrixCleaner mtc;
  mtc.setntaylorterms(nterms);
  Vector<Float> vscales(scales.size());
  for (std::size_t i = 0; i < scales.size(); ++i) vscales(i) = scales[i];
  mtc.setscales(vscales);
  mtc.initialise(nx, ny);
  for (int o = 0; o < psfNT; ++o) {
    Matrix<Float> p(nx, ny);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        p(ix, iy) = psfs[static_cast<std::size_t>(o)][static_cast<std::size_t>(iy) * nx + ix];
    mtc.setpsf(o, p);
  }
  const int hret = mtc.computeHessianPeak();
  Matrix<Double> invH;
  mtc.getinvhessian(invH);

  // --- StdMultiTermCleaner ---
  casa::stdcleaner::StdMultiTermCleaner sc;
  sc.setNTaylorTerms(nterms);
  sc.setScales(scales);
  sc.setDims(nx, ny);
  sc.setupScaleFunctions();
  for (int o = 0; o < psfNT; ++o) sc.setPsf(o, psfs[static_cast<std::size_t>(o)].data());
  const int myret = sc.computeHessian();
  const std::vector<double>& myInv = sc.invHessian(0);

  double maxDiff = 0.0, maxRef = 0.0;
  for (int t1 = 0; t1 < nterms; ++t1)
    for (int t2 = 0; t2 < nterms; ++t2) {
      const double r = invH(t1, t2);
      const double m = myInv[static_cast<std::size_t>(t1) * nterms + t2];
      maxDiff = std::max(maxDiff, std::fabs(m - r));
      maxRef = std::max(maxRef, std::fabs(r));
    }
  const double rel = (maxRef > 0.0) ? maxDiff / maxRef : maxDiff;
  const bool ok = (hret == 0) && (myret == 0) && (rel < 1e-3);
  std::printf("[%s %dx%d nt=%d ns=%zu] hret=%d/%d maxDiff=%.3e maxRef=%.3e rel=%.3e -> %s\n",
              name, nx, ny, nterms, scales.size(), myret, hret, maxDiff, maxRef, rel,
              ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("nt2", 64, 64, 2, {0.0f, 6.0f});
  ok &= runCase("nt2b", 96, 96, 2, {0.0f, 8.0f, 16.0f});
  ok &= runCase("nt3", 64, 64, 3, {0.0f, 6.0f});
  if (!ok) {
    std::printf("tStdMTHessian: FAILED\n");
    return 1;
  }
  std::printf("tStdMTHessian: inverse Hessian matches casacore\n");
  return 0;
}
