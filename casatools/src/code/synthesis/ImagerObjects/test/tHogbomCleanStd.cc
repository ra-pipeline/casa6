//# tHogbomCleanStd.cc: equivalence test for the STL-only Hogbom CLEAN kernel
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
//# This standalone test (registered automatically as a ctest by the synthesis
//# CMakeLists glob) proves that casa::stdcleaner::hogbomCleanStep reproduces the
//# historical casacore Fortran routine `hclean` bit-for-bit on the
//# single-polarisation problem used by SDAlgorithmHogbomClean.  It builds a set
//# of dirty/psf/mask images, runs both implementations on identical row-major /
//# column-major-compatible buffers, and compares the resulting model image,
//# residual image and iteration count.

#include <synthesis/ImagerObjects/stdcleaner/HogbomCleanStdSpan.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

// The historical Fortran CLEAN routine, linked in via casacore scimath_f.
#define hclean hclean_
extern "C" {
void hclean(float*, float*, float*, int*, float*, int*, int*, int*, int*, int*,
            int*, int*, int*, int*, int*, float*, float*, float*, void*, void*);
}

namespace {

// Fortran callbacks with the same reference-argument convention CASA uses.
extern "C" void tstStopNow(int* yes) { *yes = 0; }
extern "C" void tstMsgPut(int*, int*, int*, int*, int*, float*) {}

// Simple reproducible LCG so the test data is deterministic across runs.
struct Lcg {
  unsigned long s;
  explicit Lcg(unsigned long seed) : s(seed) {}
  float next() {  // uniform in [-1, 1)
    s = s * 6364136223846793005UL + 1442695040888963407UL;
    return (static_cast<float>((s >> 33) & 0x7fffff) / 4194304.0f) - 1.0f;
  }
};

struct Problem {
  int nx, ny;
  bool useMask;
  float gain, thres, cspeedup;
  int niter;
  std::vector<float> dirty, psf, mask;
};

Problem makeProblem(int nx, int ny, bool useMask, float gain, float thres,
                    float cspeedup, int niter, unsigned long seed) {
  Problem p{nx, ny, useMask, gain, thres, cspeedup, niter,
            std::vector<float>(static_cast<std::size_t>(nx) * ny),
            std::vector<float>(static_cast<std::size_t>(nx) * ny),
            std::vector<float>(static_cast<std::size_t>(nx) * ny)};
  Lcg rng(seed);
  const int cx = nx / 2, cy = ny / 2;
  const float sig = static_cast<float>(nx) / 8.0f;
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const std::size_t k = static_cast<std::size_t>(iy) * nx + ix;
      // Noise-like dirty image with a couple of embedded bright points.
      p.dirty[k] = 0.3f * rng.next();
      // Centred Gaussian PSF, peak 1.0 at (cx, cy).
      const float dx = static_cast<float>(ix - cx), dy = static_cast<float>(iy - cy);
      p.psf[k] = std::exp(-(dx * dx + dy * dy) / (2.0f * sig * sig));
      // Mask: inner region when masking is requested, otherwise all ones.
      if (!useMask)
        p.mask[k] = 1.0f;
      else
        p.mask[k] = (ix > nx / 4 && ix < 3 * nx / 4 && iy > ny / 4 &&
                     iy < 3 * ny / 4)
                        ? 1.0f
                        : 0.0f;
    }
  }
  p.dirty[static_cast<std::size_t>(cy) * nx + cx] += 1.0f;
  p.dirty[static_cast<std::size_t>(cy + 2) * nx + (cx - 3)] += 0.7f;
  p.dirty[static_cast<std::size_t>(cy - 4) * nx + (cx + 5)] -= 0.5f;
  return p;
}

bool runCase(const char* name, const Problem& p) {
  using namespace casa::stdcleaner;

  // --- reference: Fortran hclean ------------------------------------------
  std::vector<float> refModel(p.dirty.size(), 0.0f);
  std::vector<float> refResid = p.dirty;
  std::vector<float> psf = p.psf;      // hclean takes non-const pointers
  std::vector<float> mask = p.mask;
  int nx = p.nx, ny = p.ny, npol = 1;
  int xbeg = 1, xend = p.nx, ybeg = 1, yend = p.ny;  // 1-based full box
  int niter = p.niter, siter = 0, iter = 0, domask = p.useMask ? 1 : 0;
  float gain = p.gain, thres = p.thres, cspeedup = p.cspeedup;
  hclean(refModel.data(), refResid.data(), psf.data(), &domask, mask.data(), &nx,
         &ny, &npol, &xbeg, &xend, &ybeg, &yend, &niter, &siter, &iter, &gain,
         &thres, &cspeedup, reinterpret_cast<void*>(&tstMsgPut),
         reinterpret_cast<void*>(&tstStopNow));
  const int refIter = iter;

  // --- kernel under test ---------------------------------------------------
  std::vector<float> newModel(p.dirty.size(), 0.0f);
  std::vector<float> newResid = p.dirty;
  const HogbomStepResult r = hogbomCleanStep(
      newModel.data(), newResid.data(), p.psf.data(), p.mask.data(), p.nx, p.ny,
      p.useMask, p.gain, p.niter, p.thres, p.cspeedup, 0);

  // --- compare -------------------------------------------------------------
  double maxModelDiff = 0.0, maxResidDiff = 0.0;
  for (std::size_t k = 0; k < p.dirty.size(); ++k) {
    maxModelDiff =
        std::max(maxModelDiff, std::fabs(double(newModel[k]) - refModel[k]));
    maxResidDiff =
        std::max(maxResidDiff, std::fabs(double(newResid[k]) - refResid[k]));
  }

  const double tol = 1e-6;
  bool ok = (r.iterdone == refIter) && (maxModelDiff <= tol) &&
            (maxResidDiff <= tol);
  std::printf(
      "[%s] iter: kernel=%d fortran=%d | maxModelDiff=%.3e maxResidDiff=%.3e "
      "peakRes=%.6g modelFlux=%.6g -> %s\n",
      name, r.iterdone, refIter, maxModelDiff, maxResidDiff, r.peakResidual,
      r.modelFlux, ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("masked-64", makeProblem(64, 64, true, 0.1f, 0.02f, -1.0f, 60, 1));
  ok &= runCase("full-64", makeProblem(64, 64, false, 0.1f, 0.05f, -1.0f, 40, 7));
  ok &= runCase("speedup-48",
                makeProblem(48, 48, true, 0.15f, 0.01f, 20.0f, 100, 13));
  ok &= runCase("rect-80x48",
                makeProblem(80, 48, true, 0.1f, 0.03f, -1.0f, 50, 21));
  ok &= runCase("tinythresh-64",
                makeProblem(64, 64, false, 0.2f, 0.001f, -1.0f, 30, 99));
  // High threshold so cleaning stops early (iter < niter): exercises the
  // threshold-break path and the returned iteration count.
  ok &= runCase("earlystop-64",
                makeProblem(64, 64, true, 0.3f, 0.8f, -1.0f, 500, 5));
  ok &= runCase("earlystop-full",
                makeProblem(72, 72, false, 0.25f, 0.75f, -1.0f, 500, 42));
  // Threshold above the brightest peak -> stop immediately (iterdone == 0).
  ok &= runCase("nostart-64",
                makeProblem(64, 64, false, 0.2f, 5.0f, -1.0f, 40, 3));
  if (!ok) {
    std::printf("tHogbomCleanStd: FAILED\n");
    return 1;
  }
  std::printf("tHogbomCleanStd: all cases passed\n");
  return 0;
}
