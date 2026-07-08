//# tStdMTClean.cc: equivalence test for the STL-only MTMFS mtclean() loop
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
//# Verifies casa::stdcleaner::StdMultiTermCleaner::mtclean() reproduces casacore
//# MultiTermMatrixCleaner::mtclean() on a point-dominated multi-frequency
//# problem: the output model images (all Taylor terms) are compared.

#include <synthesis/ImagerObjects/stdcleaner/StdMultiTermCleaner.h>

#include <synthesis/MeasurementEquations/MultiTermMatrixCleaner.h>

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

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

// Per-Taylor-term residual (dirty) image: a scaled point + blob + faint noise.
std::vector<float> makeDirty(int taylor, int nx, int ny, unsigned long seed) {
  static const float amp[3] = {1.0f, 0.3f, 0.15f};
  std::vector<float> d(static_cast<std::size_t>(nx) * ny);
  const int cx = nx / 2, cy = ny / 2;
  const float blobSig = static_cast<float>(nx) / 6.0f;
  unsigned long s = seed + static_cast<unsigned long>(taylor) * 101;
  auto rng = [&s]() {
    s = s * 6364136223846793005UL + 1442695040888963407UL;
    return (static_cast<float>((s >> 33) & 0x7fffff) / 4194304.0f) - 1.0f;
  };
  const float a = amp[taylor % 3];
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const float dx = float(ix - cx), dy = float(iy - cy);
      d[static_cast<std::size_t>(iy) * nx + ix] =
          a * (0.5f * std::exp(-(dx * dx + dy * dy) / (2.0f * blobSig * blobSig))) +
          0.01f * rng();
    }
  d[static_cast<std::size_t>(cy) * nx + cx] += a * 1.0f;
  return d;
}

bool runCase(const char* name, int nx, int ny, int nterms,
             const std::vector<float>& scales, int niter, float gain) {
  const int psfNT = 2 * nterms - 1;

  // --- casacore reference ---
  casa::MultiTermMatrixCleaner mtc;
  mtc.setntaylorterms(nterms);
  Vector<Float> vscales(scales.size());
  for (std::size_t i = 0; i < scales.size(); ++i) vscales(i) = scales[i];
  mtc.setscales(vscales);
  mtc.initialise(nx, ny);
  for (int o = 0; o < psfNT; ++o) {
    std::vector<float> pv = makePsf(o, nx, ny);
    Matrix<Float> p(nx, ny);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        p(ix, iy) = pv[static_cast<std::size_t>(iy) * nx + ix];
    mtc.setpsf(o, p);
  }
  std::vector<Matrix<Float>> resids(nterms), models(nterms);
  for (int t = 0; t < nterms; ++t) {
    std::vector<float> dv = makeDirty(t, nx, ny, 5);
    resids[t] = Matrix<Float>(nx, ny);
    models[t] = Matrix<Float>(nx, ny);
    models[t] = 0.0f;
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        resids[t](ix, iy) = dv[static_cast<std::size_t>(iy) * nx + ix];
    mtc.setresidual(t, resids[t]);
    mtc.setmodel(t, models[t]);
  }
  const int refIters = mtc.mtclean(niter, 0.1f, gain, 1e-5f);

  // --- StdMultiTermCleaner ---
  casa::stdcleaner::StdMultiTermCleaner sc;
  sc.setNTaylorTerms(nterms);
  sc.setScales(scales);
  sc.setDims(nx, ny);
  sc.setupScaleFunctions();
  for (int o = 0; o < psfNT; ++o) {
    std::vector<float> pv = makePsf(o, nx, ny);
    sc.setPsf(o, pv.data());
  }
  std::vector<std::vector<float>> dv(nterms);
  std::vector<float> zero(static_cast<std::size_t>(nx) * ny, 0.0f);
  for (int t = 0; t < nterms; ++t) {
    dv[t] = makeDirty(t, nx, ny, 5);
    sc.setResidual(t, dv[t].data());
    sc.setModel(t, zero.data());
  }
  const int myIters = sc.mtclean(niter, 0.1f, gain, 1e-5f);

  double maxDiff = 0.0, maxRef = 0.0;
  for (int t = 0; t < nterms; ++t) {
    Matrix<Float> mout;
    mtc.getmodel(t, mout);
    const std::vector<float>& mine = sc.model(t);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix) {
        const double r = mout(ix, iy);
        const double m = mine[static_cast<std::size_t>(iy) * nx + ix];
        maxDiff = std::max(maxDiff, std::fabs(m - r));
        maxRef = std::max(maxRef, std::fabs(r));
      }
  }
  const double rel = (maxRef > 0.0) ? maxDiff / maxRef : maxDiff;
  const bool ok = (rel < 3e-3);
  std::printf("[%s %dx%d nt=%d ns=%zu] iters=%d/%d maxModelDiff=%.3e maxRef=%.3e "
              "rel=%.3e -> %s\n",
              name, nx, ny, nterms, scales.size(), myIters, refIters, maxDiff, maxRef,
              rel, ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("nt2", 64, 64, 2, {0.0f, 6.0f}, 15, 0.1f);
  ok &= runCase("nt2b", 96, 96, 2, {0.0f, 8.0f}, 12, 0.15f);
  if (!ok) {
    std::printf("tStdMTClean: FAILED\n");
    return 1;
  }
  std::printf("tStdMTClean: mtclean() matches casacore\n");
  return 0;
}
