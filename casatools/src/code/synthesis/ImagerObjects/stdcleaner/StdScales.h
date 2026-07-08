//# StdScales.h: casacore-free multi-scale CLEAN scale-image primitives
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
//# Faithful, casacore-free re-implementation of the multi-scale CLEAN scale
//# primitives casacore synthesis::MatrixCleaner::spheroidal() and makeScale()
//# (the Cornwell tapered-parabola scale images).  These are pure, deterministic
//# functions (no FFT); they are the first building block of the STL-only asp/
//# mtmfs engine ports.  makeScale() writes a row-major (ny, nx) image.

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDSCALES_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDSCALES_H

namespace casa {
namespace stdcleaner {

// Prolate-spheroidal taper used to shape a scale image (port of
// MatrixCleaner::spheroidal).
float spheroidal(float nu);

// Build the Cornwell multi-scale kernel of the given scale size (in pixels) into
// a row-major (ny, nx) image (port of MatrixCleaner::makeScale).  scaleSize == 0
// yields a delta at the image centre (nx/2, ny/2); otherwise a normalised
// tapered parabola of radius scaleSize centred there.
void makeScale(float* scale, int nx, int ny, float scaleSize);

}  // namespace stdcleaner
}  // namespace casa

#endif
