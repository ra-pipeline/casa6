//# HogbomCleanStd.cc: casacore-free Hogbom CLEAN minor-cycle kernel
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
//# Correspondence concerning CASA should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#
//# ---------------------------------------------------------------------------
//# STL-only (C++23) re-implementation of the historical casacore Fortran CLEAN
//# routine scimath_f/hclean.f, plus the residual-peak and model-flux reductions
//# that SDAlgorithmHogbomClean previously performed with casacore ArrayMath.
//#
//# All n-dimensional array access goes through std::mdspan with a row-major
//# (std::layout_right) layout, as required by the task: image coordinate
//# (ix, iy) maps to mdspan index [iy, ix] of a view with extents (ny, nx).

#include <synthesis/ImagerObjects/stdcleaner/HogbomCleanStdSpan.h>
#include <synthesis/ImagerObjects/stdcleaner/StdImageMath.h>

#include <array>
#include <cmath>
#include <cstddef>

namespace casa {
namespace stdcleaner {

namespace {

// Element accessor that uses the C++23 multidimensional subscript when it is
// available and otherwise the std::array subscript overload, so this file also
// compiles cleanly if the requested standard ever falls back below C++23.
template <class View>
constexpr typename View::reference el(View v, std::size_t iy, std::size_t ix) {
#if defined(__cpp_multidimensional_subscript)
  return v[iy, ix];
#else
  using I = typename View::index_type;
  return v[std::array<I, 2>{static_cast<I>(iy), static_cast<I>(ix)}];
#endif
}

}  // namespace

HogbomStepResult hogbomCleanStep(Image2D model, Image2D residual, CImage2D psf,
                                 CImage2D mask, bool useMask, float loopGain,
                                 int cycleNiter, float cycleThreshold,
                                 float cycleSpeedup, int startIter,
                                 const HogbomMsgCallback& msg) {
  const int nx = static_cast<int>(residual.extent(1));
  const int ny = static_cast<int>(residual.extent(0));

  const int siter = startIter;
  const int niter = cycleNiter;
  // Fixed single-polarisation case (npol == 1), matching SDAlgorithmHogbomClean.
  const int npol = 1;
  const int pol = 1;  // 1-based, for the progress callback only

  int px = 0;  // 0-based peak coordinates
  int py = 0;
  float peakValue = 0.0f;
  int iter = siter;

  // --- Minor-cycle loop, a faithful port of hclean.f -----------------------
  for (iter = siter; iter <= niter; ++iter) {
    // Find the masked peak (by absolute value) over the full plane.
    float maxAbs = 0.0f;
    px = 0;
    py = 0;
    for (int iy = 0; iy < ny; ++iy) {
      for (int ix = 0; ix < nx; ++ix) {
        if (!useMask || el(mask, iy, ix) > 0.5f) {
          const float val = std::abs(el(residual, iy, ix));
          if (val > maxAbs) {
            px = ix;
            py = iy;
            maxAbs = val;
          }
        }
      }
    }
    peakValue = el(residual, py, px);  // signed value at the peak

    const float cthres =
        (cycleSpeedup > 0.0f)
            ? cycleThreshold *
                  std::pow(2.0f, static_cast<float>(iter - siter) / cycleSpeedup)
            : cycleThreshold;
    if (std::abs(peakValue) < cthres) break;

    // Periodic progress reporting, matching the historical cadence.
    const int cyc = std::max(1, (niter - siter) / 10);
    if (msg && (iter == siter || (iter % cyc) == 1))
      msg(npol, pol, iter, px + 1, py + 1, peakValue);

    // Subtract the shifted, scaled PSF from the residual; add the component to
    // the model.  The PSF is centred at (nx/2, ny/2).
    const int x1 = std::max(0, px - nx / 2);
    const int y1 = std::max(0, py - ny / 2);
    const int x2 = std::min(nx - 1, px + nx / 2 - 1);
    const int y2 = std::min(ny - 1, py + ny / 2 - 1);
    const float pv = loopGain * peakValue;
    el(model, py, px) += pv;
    for (int iy = y1; iy <= y2; ++iy) {
      const int py0 = ny / 2 + iy - py;
      for (int ix = x1; ix <= x2; ++ix) {
        el(residual, iy, ix) -= pv * el(psf, py0, nx / 2 + ix - px);
      }
    }
  }

  // Final per-plane report (negative iteration flags the last message).
  if (msg && iter > siter) msg(npol, pol, -iter, px + 1, py + 1, peakValue);

  int iterdone = iter;
  if (iterdone > niter) iterdone = niter;

  const std::size_t npix = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
  HogbomStepResult result;
  result.iterdone = iterdone;
  result.peakResidual = peakAbsMasked(residual.data_handle(), mask.data_handle(), npix);
  result.modelFlux = sumArray(model.data_handle(), npix);
  return result;
}

// Raw-pointer entry point (declared in the casacore-free, mdspan-free
// HogbomCleanStd.h).  It builds row-major std::mdspan views over the caller's
// buffers and forwards to the std::mdspan core above.
HogbomStepResult hogbomCleanStep(float* model, float* residual, const float* psf,
                                 const float* mask, int nx, int ny, bool useMask,
                                 float loopGain, int cycleNiter,
                                 float cycleThreshold, float cycleSpeedup,
                                 int startIter, const HogbomMsgCallback& msg) {
  const std::size_t sny = static_cast<std::size_t>(ny);
  const std::size_t snx = static_cast<std::size_t>(nx);
  Image2D modelView(model, sny, snx);
  Image2D residualView(residual, sny, snx);
  CImage2D psfView(psf, sny, snx);
  CImage2D maskView(mask, sny, snx);
  return hogbomCleanStep(modelView, residualView, psfView, maskView, useMask,
                         loopGain, cycleNiter, cycleThreshold, cycleSpeedup,
                         startIter, msg);
}

}  // namespace stdcleaner
}  // namespace casa
