//# tStdMSClean.cc: equivalence test for the STL-only multi-scale clean() loop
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
//# Verifies casa::stdcleaner::StdMatrixCleaner::clean() reproduces casacore
//# MatrixCleaner::clean() (the multiscale minor cycle) on a point-dominated
//# problem: the output model images are compared.  FFT differences (PocketFFT
//# vs FFTW, ~1e-7) mean this targets close agreement, not bit-exactness.

#include <synthesis/ImagerObjects/stdcleaner/StdMatrixCleaner.h>

#include <synthesis/MeasurementEquations/MatrixCleaner.h>

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Quanta/Quantum.h>

#include <cmath>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

class ExposeCleaner : public casa::MatrixCleaner {
 public:
  using casa::MatrixCleaner::itsScales;
};

bool runCase(const char* name, int nx, int ny, const std::vector<float>& scales,
             int niter, float gain, float thresh, unsigned long seed,
             bool withMask = false) {
  std::vector<float> psf(static_cast<std::size_t>(nx) * ny);
  std::vector<float> dirty(static_cast<std::size_t>(nx) * ny);
  std::vector<float> mask(static_cast<std::size_t>(nx) * ny, 0.0f);
  const int cx = nx / 2, cy = ny / 2;
  const float psfSig = static_cast<float>(nx) / 16.0f;
  const float blobSig = static_cast<float>(nx) / 6.0f;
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
      // Dominant point + a smooth blob + faint noise (well-conditioned peaks).
      dirty[k] = 0.5f * std::exp(-(dx * dx + dy * dy) / (2.0f * blobSig * blobSig)) +
                 0.02f * rng();
    }
  dirty[static_cast<std::size_t>(cy) * nx + cx] += 1.0f;
  // Central clean mask.
  for (int iy = ny / 4; iy < 3 * ny / 4; ++iy)
    for (int ix = nx / 4; ix < 3 * nx / 4; ++ix)
      mask[static_cast<std::size_t>(iy) * nx + ix] = 1.0f;

  // --- casacore reference ---
  Matrix<Float> mpsf(nx, ny), mdirty(nx, ny), mmodel(nx, ny), mmask(nx, ny);
  mmodel = 0.0f;
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      mpsf(ix, iy) = psf[static_cast<std::size_t>(iy) * nx + ix];
      mdirty(ix, iy) = dirty[static_cast<std::size_t>(iy) * nx + ix];
      mmask(ix, iy) = mask[static_cast<std::size_t>(iy) * nx + ix];
    }
  Vector<Float> vscales(scales.size());
  for (std::size_t i = 0; i < scales.size(); ++i) vscales(i) = scales[i];

  ExposeCleaner ec;
  ec.setPsf(mpsf);
  ec.setDirty(mdirty);
  if (withMask) ec.setMask(mmask, 0.9f);
  ec.itsScales.resize(scales.size());
  ec.setscales(vscales);
  ec.setcontrol(casacore::CleanEnums::MULTISCALE, niter, gain, Quantity(thresh, "Jy"));
  ec.ignoreCenterBox(true);
  const int refConv = ec.clean(mmodel);

  // --- StdMatrixCleaner ---
  casa::stdcleaner::StdMatrixCleaner sc;
  sc.setPsf(psf.data(), nx, ny);
  sc.setDirty(dirty.data(), nx, ny);
  if (withMask) sc.setMask(mask.data(), nx, ny, 0.9f);
  sc.defineScales(scales);
  sc.computeScaleConvolutions();
  sc.setControl(niter, gain, thresh);
  sc.setIgnoreCenterBox(true);
  std::vector<float> model(static_cast<std::size_t>(nx) * ny, 0.0f);
  const int conv = sc.clean(model.data());

  double maxDiff = 0.0, maxRef = 0.0;
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double r = mmodel(ix, iy);
      const double m = model[static_cast<std::size_t>(iy) * nx + ix];
      maxDiff = std::max(maxDiff, std::fabs(m - r));
      maxRef = std::max(maxRef, std::fabs(r));
    }
  const double rel = (maxRef > 0.0) ? maxDiff / maxRef : maxDiff;
  const bool ok = rel < 2e-3;
  std::printf("[%s %dx%d ns=%zu niter=%d] conv=%d/%d iter=%d maxModelDiff=%.3e "
              "maxRef=%.3e rel=%.3e -> %s\n",
              name, nx, ny, scales.size(), niter, conv, refConv, sc.iterationDone(),
              maxDiff, maxRef, rel, ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("p1", 64, 64, {0.0f, 4.0f, 8.0f}, 15, 0.1f, 1e-4f, 1);
  ok &= runCase("p2", 64, 64, {0.0f}, 20, 0.1f, 1e-4f, 7);
  ok &= runCase("p3", 96, 96, {0.0f, 6.0f}, 12, 0.15f, 1e-4f, 13);
  ok &= runCase("m1", 64, 64, {0.0f, 4.0f, 8.0f}, 15, 0.1f, 1e-4f, 3, true);
  ok &= runCase("m2", 96, 96, {0.0f, 6.0f}, 12, 0.15f, 1e-4f, 29, true);
  if (!ok) {
    std::printf("tStdMSClean: FAILED\n");
    return 1;
  }
  std::printf("tStdMSClean: clean() matches casacore\n");
  return 0;
}
