//# HogbomCleanStdSpan.h: std::mdspan front-end for the STL-only Hogbom kernel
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
//# This header exposes the std::mdspan-typed core of the STL-only Hogbom CLEAN
//# kernel.  It requires C++23 and pulls in <mdspan> (or the vendored reference
//# implementation on toolchains whose libstdc++ does not yet ship it).  Only
//# C++23 translation units (the kernel implementation, the C++ unit test, and
//# future pybind11 bindings) should include it; the casacore adaptor uses the
//# raw-pointer entry point in HogbomCleanStd.h instead.

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_HOGBOMCLEANSTDSPAN_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_HOGBOMCLEANSTDSPAN_H

#include <cstddef>

// Prefer the standard <mdspan> when the toolchain provides it; otherwise fall
// back to the std::mdspan reference implementation vendored alongside this file
// (it installs its symbols into namespace std by default).
#if defined(__has_include)
#  if __has_include(<mdspan>) && defined(__cpp_lib_mdspan)
#    include <mdspan>
#  else
#    include <synthesis/ImagerObjects/stdcleaner/thirdparty/mdspan.hpp>
#  endif
#else
#  include <synthesis/ImagerObjects/stdcleaner/thirdparty/mdspan.hpp>
#endif

#include <synthesis/ImagerObjects/stdcleaner/HogbomCleanStd.h>

namespace casa {
namespace stdcleaner {

// Row-major (std::layout_right) 2-D image views of logical shape (ny, nx):
// element [iy, ix] corresponds to image coordinate (ix, iy).
using Image2D  = std::mdspan<float, std::dextents<std::size_t, 2>>;
using CImage2D = std::mdspan<const float, std::dextents<std::size_t, 2>>;

// std::mdspan-typed core of the Hogbom minor cycle.  All four views must share
// the same (ny, nx) extents.  See HogbomCleanStd.h for the parameter semantics.
HogbomStepResult hogbomCleanStep(Image2D model, Image2D residual, CImage2D psf,
                                 CImage2D mask, bool useMask, float loopGain,
                                 int cycleNiter, float cycleThreshold,
                                 float cycleSpeedup = -1.0f, int startIter = 0,
                                 const HogbomMsgCallback& msg = HogbomMsgCallback());

}  // namespace stdcleaner
}  // namespace casa

#endif
