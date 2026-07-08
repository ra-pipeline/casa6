//# StdImageMath.h: casacore-free reductions shared by the STL-only deconvolvers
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
//# Small casacore-free image reductions used by the STL-only deconvolver
//# kernels and adaptors, replacing the casacore ArrayMath sum()/max(abs())
//# helpers.  These operate on the flat, contiguous image storage (the order is
//# irrelevant for a whole-image sum or peak), so no mdspan layout is needed;
//# the header stays free of both casacore and <mdspan> and can be included from
//# C++17 translation units.

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDIMAGEMATH_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDIMAGEMATH_H

#include <cstddef>

namespace casa {
namespace stdcleaner {

// Sum of all n elements of a.  Equivalent to casacore sum(Array).
float sumArray(const float* a, std::size_t n);

// max over i of |a[i] * mask[i]|.  Equivalent to the casacore expression
// max(abs(residual * mask)) and to findMaxAbsMask()'s magnitude, since
// max_i |x_i| == max(|min_i x_i|, |max_i x_i|).
float peakAbsMasked(const float* a, const float* mask, std::size_t n);

// The signed value and (ix, iy) position of the largest-magnitude element,
// matching casacore MatrixCleaner::findMaxAbs()/findMaxAbsMask().  a and mask
// are row-major (ny, nx); ties resolve to the first element in storage order
// (matching casacore minMax()/minMaxMasked()).
struct PeakResult {
  float value = 0.0f;  // signed value at the extremum
  int ix = 0;
  int iy = 0;
};

// Extremum (by magnitude) of a.
PeakResult findMaxAbs(const float* a, int nx, int ny);

// Extremum (by magnitude) of the weighted array a*mask (value is that of a*mask).
PeakResult findMaxAbsMask(const float* a, const float* mask, int nx, int ny);

}  // namespace stdcleaner
}  // namespace casa

#endif
