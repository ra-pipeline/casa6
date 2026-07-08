//# StdFFT.h: casacore-free 2-D real/complex FFT primitives over PocketFFT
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
//# casacore-free replacement for the FFT operations the CASA deconvolution
//# cleaners perform through casacore::FFTServer<Float,Complex>.  It is a thin
//# wrapper over the vendored, header-only PocketFFT (BSD-3), chosen so the
//# eventual asp/mtmfs algorithm kernels have no casacore dependency and can be
//# bound with pybind11.
//#
//# Conventions reproduce casacore FFTServer's `fft0` (origin at [0,0]):
//#   * forward (real -> complex): exponent sign negative, NO output scaling;
//#   * backward (complex -> real): exponent sign positive, scaled by 1/(nx*ny).
//# Images are row-major of logical shape (ny, nx) (i.e. element (ix,iy) at
//# index iy*nx + ix), matching the rest of the STL-only deconvolver code; the
//# half-complex spectrum is row-major (ny, nx/2 + 1).

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDFFT_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDFFT_H

#include <complex>
#include <cstddef>

namespace casa {
namespace stdcleaner {

// Number of complex columns in the half-complex spectrum of an nx-wide image.
inline int rfftWidth(int nx) { return nx / 2 + 1; }

// Forward real->complex transform (fft0 convention: origin at [0,0], no scaling).
//   real : input,  row-major (ny, nx)
//   spec : output, row-major (ny, nx/2 + 1)
void forwardR2C(const float* real, std::complex<float>* spec, int nx, int ny);

// Backward complex->real transform (fft0 convention: origin at [0,0], scaled by
// 1/(nx*ny), so forwardR2C followed by backwardC2R is the identity).
//   spec : input,  row-major (ny, nx/2 + 1)
//   real : output, row-major (ny, nx)
void backwardC2R(const std::complex<float>* spec, float* real, int nx, int ny);

// In-place quadrant swap (fftshift) of a real (ny, nx) image, reproducing
// casacore FFTServer::flip used to centre a convolution result.
void flipQuadrants(float* real, int nx, int ny);

}  // namespace stdcleaner
}  // namespace casa

#endif
