//# HogbomCleanStd.h: casacore-free Hogbom CLEAN minor-cycle kernel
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
//# This header is deliberately free of any casacore dependency.  It exposes the
//# public entry point of the STL-only Hogbom CLEAN minor cycle so that it can be
//# called both from the (casacore-based) SDAlgorithmHogbomClean adaptor and,
//# in the future, from pybind11 bindings.  It only uses the C++ standard
//# library and is compiled as C++23 (see HogbomCleanStd.cc / CMakeLists.txt).
//#
//# The n-dimensional array handling internally uses std::mdspan with a
//# row-major (std::layout_right) layout; the public raw-pointer entry point
//# below documents that same row-major convention so no mdspan type needs to
//# leak into the (C++17) adaptor translation unit.

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_HOGBOMCLEANSTD_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_HOGBOMCLEANSTD_H

#include <cstddef>
#include <functional>

namespace casa {
namespace stdcleaner {

// Result of a single Hogbom minor-cycle invocation.
struct HogbomStepResult {
  int   iterdone     = 0;    // number of iterations reported to the caller
  float peakResidual = 0.0f; // max( |residual .* mask| ) over the whole image
  float modelFlux    = 0.0f; // sum( model ) over the whole image
};

// Optional progress callback, mirroring the historical Fortran "msgput"
// reporting used by CASA.  Arguments: (npol, pol, iter, px, py, peakValue),
// where px/py are 1-based peak coordinates and a negative iter marks the final
// report for a plane.  Kept as a std::function so the casacore-based adaptor can
// route the messages through LogIO without this kernel depending on casacore.
using HogbomMsgCallback =
    std::function<void(int npol, int pol, int iter, int px, int py, float peak)>;

// Run one Hogbom CLEAN minor cycle on a single 2-D plane.
//
// This is a faithful, STL-only re-implementation of the historical casacore
// Fortran routine `hclean` (scimath_f/hclean.f) for the single-polarisation
// case actually used by SDAlgorithmHogbomClean.
//
// Buffers are row-major with logical shape (ny, nx): the element at image
// coordinate (ix, iy) lives at index iy*nx + ix.  This matches, bit for bit,
// the memory of a casacore column-major Matrix of shape (nx, ny), so the
// adaptor can hand over the raw storage with no transpose or copy.
//
//   model      [in/out] clean-component image, updated in place
//   residual   [in/out] residual image, updated in place
//   psf        [in]     point spread function, centred at (nx/2, ny/2)
//   mask       [in]     clean mask (values > 0.5 are cleaned when useMask)
//   nx, ny               image dimensions (nx = fastest varying)
//   useMask              if false, the whole image is cleaned
//   loopGain             CLEAN loop gain
//   cycleNiter           maximum number of iterations for this minor cycle
//   cycleThreshold       flux threshold at which cleaning stops
//   cycleSpeedup         if > 0, threshold grows as thr * 2^((iter-siter)/cspeedup)
//   startIter            starting iteration number (siter)
//   msg                  optional progress callback
HogbomStepResult hogbomCleanStep(float* model, float* residual,
                                 const float* psf, const float* mask,
                                 int nx, int ny, bool useMask,
                                 float loopGain, int cycleNiter,
                                 float cycleThreshold,
                                 float cycleSpeedup = -1.0f, int startIter = 0,
                                 const HogbomMsgCallback& msg = HogbomMsgCallback());

}  // namespace stdcleaner
}  // namespace casa

#endif
