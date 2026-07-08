//# StdScales.cc: casacore-free multi-scale CLEAN scale-image primitives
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
//# Faithful port of casacore MatrixCleaner::spheroidal()/makeScale().  The
//# floating-point promotions (Double reference coordinates, Float image values)
//# mirror the casacore original so the results match to float precision.

#include <synthesis/ImagerObjects/stdcleaner/StdScales.h>
#include <synthesis/ImagerObjects/stdcleaner/HogbomCleanStdSpan.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace casa {
namespace stdcleaner {

namespace {

using Image2D = casa::stdcleaner::Image2D;  // row-major (ny, nx)

inline float& el(Image2D m, int j, int i) {
#if defined(__cpp_multidimensional_subscript)
  return m[static_cast<std::size_t>(j), static_cast<std::size_t>(i)];
#else
  return m[std::array<std::size_t, 2>{static_cast<std::size_t>(j),
                                      static_cast<std::size_t>(i)}];
#endif
}

inline double square(double x) { return x * x; }

}  // namespace

float spheroidal(float nu) {
  if (nu <= 0.0f) {
    return 1.0f;
  } else if (nu >= 1.0f) {
    return 0.0f;
  } else {
    // Coefficients as [row][part] with part 0 for nu in [0,0.75), 1 otherwise.
    static const float p[5][2] = {{8.203343e-2f, 4.028559e-3f},
                                  {-3.644705e-1f, -3.697768e-2f},
                                  {6.278660e-1f, 1.021332e-1f},
                                  {-5.335581e-1f, -1.201436e-1f},
                                  {2.312756e-1f, 6.412774e-2f}};
    static const float q[3][2] = {{1.0000000e0f, 1.0000000e0f},
                                  {8.212018e-1f, 9.599102e-1f},
                                  {2.078043e-1f, 2.918724e-1f}};
    int part = 0;
    float nuend = 0.0f;
    if (nu >= 0.0f && nu < 0.75f) {
      part = 0;
      nuend = 0.75f;
    } else if (nu >= 0.75f && nu <= 1.00f) {
      part = 1;
      nuend = 1.0f;
    }

    float top = p[0][part];
    float delnusq = static_cast<float>(std::pow(static_cast<double>(nu), 2.0) -
                                       std::pow(static_cast<double>(nuend), 2.0));
    for (int k = 1; k < 5; ++k)
      top += p[k][part] * std::pow(delnusq, static_cast<float>(k));
    float bot = q[0][part];
    for (int k = 1; k < 3; ++k)
      bot += q[k][part] * std::pow(delnusq, static_cast<float>(k));

    return (bot != 0.0f) ? (top / bot) : 0.0f;
  }
}

void makeScale(float* scale, int nx, int ny, float scaleSize) {
  Image2D iscale(scale, static_cast<std::size_t>(ny), static_cast<std::size_t>(nx));
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) el(iscale, j, i) = 0.0f;

  const double refi = nx / 2;  // integer division, as in casacore
  const double refj = ny / 2;

  if (scaleSize == 0.0f) {
    el(iscale, static_cast<int>(refj), static_cast<int>(refi)) = 1.0f;
    return;
  }

  const int mini = std::max(0, static_cast<int>(refi - scaleSize));
  const int maxi = std::min(nx - 1, static_cast<int>(refi + scaleSize));
  const int minj = std::max(0, static_cast<int>(refj - scaleSize));
  const int maxj = std::min(ny - 1, static_cast<int>(refj + scaleSize));

  float volume = 0.0f;
  for (int j = minj; j <= maxj; ++j) {
    const float ypart = static_cast<float>(square((refj - double(j)) / scaleSize));
    for (int i = mini; i <= maxi; ++i) {
      const float rad2 =
          static_cast<float>(ypart + square((refi - double(i)) / scaleSize));
      if (rad2 < 1.0f) {
        const float rad = (rad2 <= 0.0f) ? 0.0f : std::sqrt(rad2);
        const float v = static_cast<float>((1.0 - rad2) * spheroidal(rad));
        el(iscale, j, i) = v;
        volume += v;
      } else {
        el(iscale, j, i) = 0.0f;
      }
    }
  }
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) el(iscale, j, i) /= volume;
}

}  // namespace stdcleaner
}  // namespace casa
