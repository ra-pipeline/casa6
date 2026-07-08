//# StdFFT.cc: casacore-free 2-D real/complex FFT primitives over PocketFFT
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

#include <synthesis/ImagerObjects/stdcleaner/StdFFT.h>

// Header-only PocketFFT, single-threaded (deterministic, no pthread dependency).
#define POCKETFFT_NO_MULTITHREADING
#include <synthesis/ImagerObjects/stdcleaner/thirdparty/pocketfft_hdronly.h>

#include <vector>

namespace casa {
namespace stdcleaner {

namespace {
using pocketfft::shape_t;
using pocketfft::stride_t;

inline stride_t realStrides(int nx) {
  return stride_t{static_cast<std::ptrdiff_t>(nx) *
                      static_cast<std::ptrdiff_t>(sizeof(float)),
                  static_cast<std::ptrdiff_t>(sizeof(float))};
}
inline stride_t specStrides(int ncx) {
  return stride_t{static_cast<std::ptrdiff_t>(ncx) *
                      static_cast<std::ptrdiff_t>(sizeof(std::complex<float>)),
                  static_cast<std::ptrdiff_t>(sizeof(std::complex<float>))};
}
}  // namespace

void forwardR2C(const float* real, std::complex<float>* spec, int nx, int ny) {
  const std::size_t sny = static_cast<std::size_t>(ny);
  const std::size_t snx = static_cast<std::size_t>(nx);
  const std::size_t sncx = static_cast<std::size_t>(rfftWidth(nx));
  const stride_t sr = realStrides(nx);
  const stride_t sc = specStrides(rfftWidth(nx));

  // Real->complex along the fast (nx) axis, then complex->complex along the
  // slow (ny) axis.  Forward direction, no scaling (fft0 convention).
  pocketfft::r2c(shape_t{sny, snx}, sr, sc, /*axis=*/1, /*forward=*/true, real,
                 spec, 1.0f);
  pocketfft::c2c(shape_t{sny, sncx}, sc, sc, shape_t{0}, /*forward=*/true, spec,
                 spec, 1.0f);
}

void backwardC2R(const std::complex<float>* spec, float* real, int nx, int ny) {
  const std::size_t sny = static_cast<std::size_t>(ny);
  const std::size_t snx = static_cast<std::size_t>(nx);
  const std::size_t sncx = static_cast<std::size_t>(rfftWidth(nx));
  const stride_t sr = realStrides(nx);
  const stride_t sc = specStrides(rfftWidth(nx));

  // Work on a copy so the caller's spectrum (often a cached scale/PSF FFT) is
  // preserved.  Backward direction; total 1/N scaling applied on the c2r step.
  std::vector<std::complex<float>> tmp(spec, spec + sny * sncx);
  pocketfft::c2c(shape_t{sny, sncx}, sc, sc, shape_t{0}, /*forward=*/false,
                 tmp.data(), tmp.data(), 1.0f);
  pocketfft::c2r(shape_t{sny, snx}, sc, sr, /*axis=*/1, /*forward=*/false,
                 tmp.data(), real,
                 1.0f / static_cast<float>(static_cast<std::size_t>(nx) * ny));
}

void flipQuadrants(float* real, int nx, int ny) {
  // fftshift: move [0,0] to the centre [ny/2, nx/2] (casacore flip, toZero=false).
  const int hx = nx / 2;
  const int hy = ny / 2;
  std::vector<float> tmp(static_cast<std::size_t>(nx) * ny);
  for (int iy = 0; iy < ny; ++iy) {
    const int sy = (iy + hy) % ny;
    for (int ix = 0; ix < nx; ++ix) {
      const int sx = (ix + hx) % nx;
      tmp[static_cast<std::size_t>(sy) * nx + sx] =
          real[static_cast<std::size_t>(iy) * nx + ix];
    }
  }
  for (std::size_t i = 0; i < tmp.size(); ++i) real[i] = tmp[i];
}

}  // namespace stdcleaner
}  // namespace casa
