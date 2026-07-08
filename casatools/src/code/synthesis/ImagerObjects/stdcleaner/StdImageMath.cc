//# StdImageMath.cc: casacore-free reductions shared by the STL-only deconvolvers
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

#include <synthesis/ImagerObjects/stdcleaner/StdImageMath.h>

#include <cmath>
#include <vector>

namespace casa {
namespace stdcleaner {

float sumArray(const float* a, std::size_t n) {
  // Match casacore sum(Array<Float>) which accumulates in the array's storage
  // order using a Float accumulator.
  float total = 0.0f;
  for (std::size_t i = 0; i < n; ++i) total += a[i];
  return total;
}

float peakAbsMasked(const float* a, const float* mask, std::size_t n) {
  float peak = 0.0f;
  for (std::size_t i = 0; i < n; ++i) {
    const float w = std::abs(a[i] * mask[i]);
    if (w > peak) peak = w;
  }
  return peak;
}

namespace {
// Shared min/max scan matching casacore minMax(): seed from element 0, strict
// updates so ties keep the first element in storage order (row-major (ny,nx),
// which is the same element order as a casacore column-major (nx,ny) Matrix).
PeakResult extremumByMagnitude(const float* w, int nx, int ny) {
  const std::size_t n = static_cast<std::size_t>(nx) * ny;
  float minv = w[0], maxv = w[0];
  std::size_t minp = 0, maxp = 0;
  for (std::size_t k = 1; k < n; ++k) {
    if (w[k] < minv) { minv = w[k]; minp = k; }
    if (w[k] > maxv) { maxv = w[k]; maxp = k; }
  }
  PeakResult r;
  if (std::abs(minv) > std::abs(maxv)) {
    r.value = minv;
    r.ix = static_cast<int>(minp % nx);
    r.iy = static_cast<int>(minp / nx);
  } else {
    r.value = maxv;
    r.ix = static_cast<int>(maxp % nx);
    r.iy = static_cast<int>(maxp / nx);
  }
  return r;
}
}  // namespace

PeakResult findMaxAbs(const float* a, int nx, int ny) {
  return extremumByMagnitude(a, nx, ny);
}

PeakResult findMaxAbsMask(const float* a, const float* mask, int nx, int ny) {
  const std::size_t n = static_cast<std::size_t>(nx) * ny;
  std::vector<float> w(n);
  for (std::size_t k = 0; k < n; ++k) w[k] = a[k] * mask[k];
  return extremumByMagnitude(w.data(), nx, ny);
}

}  // namespace stdcleaner
}  // namespace casa
