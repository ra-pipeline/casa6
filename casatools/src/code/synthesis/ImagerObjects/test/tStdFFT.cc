//# tStdFFT.cc: equivalence test for the PocketFFT-based StdFFT primitives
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
//# Verifies that casa::stdcleaner's PocketFFT-based FFT primitives reproduce the
//# centred convolution that the CASA cleaners build out of casacore
//# FFTServer<Float,Complex>::fft0 + flip.  A casacore column-major Matrix
//# (nx,ny) and a row-major (ny,nx) StdFFT buffer share the same linear storage,
//# so the real-space results are compared element for element.

#include <synthesis/ImagerObjects/stdcleaner/StdFFT.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/FFTServer.h>

#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

using namespace casacore;

namespace {

struct Lcg {
  unsigned long s;
  explicit Lcg(unsigned long seed) : s(seed) {}
  float next() {
    s = s * 6364136223846793005UL + 1442695040888963407UL;
    return (static_cast<float>((s >> 33) & 0x7fffff) / 4194304.0f) - 1.0f;
  }
};

// Centred cyclic convolution of a and b via casa::stdcleaner (PocketFFT).
std::vector<float> convStd(const std::vector<float>& a, const std::vector<float>& b,
                           int nx, int ny) {
  const int ncx = casa::stdcleaner::rfftWidth(nx);
  std::vector<std::complex<float>> sa(static_cast<std::size_t>(ny) * ncx);
  std::vector<std::complex<float>> sb(static_cast<std::size_t>(ny) * ncx);
  casa::stdcleaner::forwardR2C(a.data(), sa.data(), nx, ny);
  casa::stdcleaner::forwardR2C(b.data(), sb.data(), nx, ny);
  for (std::size_t i = 0; i < sa.size(); ++i) sa[i] *= sb[i];
  std::vector<float> out(static_cast<std::size_t>(nx) * ny);
  casa::stdcleaner::backwardC2R(sa.data(), out.data(), nx, ny);
  casa::stdcleaner::flipQuadrants(out.data(), nx, ny);
  return out;
}

// Same centred convolution via casacore FFTServer fft0 + flip (the cleaner idiom).
std::vector<float> convCasa(const std::vector<float>& a, const std::vector<float>& b,
                            int nx, int ny) {
  Matrix<Float> ma(nx, ny), mb(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      ma(ix, iy) = a[static_cast<std::size_t>(iy) * nx + ix];
      mb(ix, iy) = b[static_cast<std::size_t>(iy) * nx + ix];
    }
  FFTServer<Float, Complex> fft(IPosition(2, nx, ny));
  Matrix<Complex> ca, cb;
  fft.fft0(ca, ma, True);  // constInput -> ma preserved
  fft.fft0(cb, mb, True);
  Matrix<Complex> cc(ca * cb);
  Matrix<Float> rc(nx, ny);
  fft.fft0(rc, cc, True);          // backward, scaled 1/N
  fft.flip(rc, false, false);      // centre the result
  std::vector<float> out(static_cast<std::size_t>(nx) * ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      out[static_cast<std::size_t>(iy) * nx + ix] = rc(ix, iy);
  return out;
}

bool runCase(const char* name, int nx, int ny, unsigned long seed) {
  Lcg rng(seed);
  std::vector<float> a(static_cast<std::size_t>(nx) * ny);
  std::vector<float> b(static_cast<std::size_t>(nx) * ny);
  for (auto& v : a) v = rng.next();
  // A compact, centred kernel (a few non-zero taps) so the convolution is
  // well conditioned and representative of a scale/PSF response.
  const int cx = nx / 2, cy = ny / 2;
  b[static_cast<std::size_t>(cy) * nx + cx] = 1.0f;
  b[static_cast<std::size_t>(cy) * nx + (cx + 1)] = 0.5f;
  b[static_cast<std::size_t>(cy + 1) * nx + cx] = 0.5f;
  b[static_cast<std::size_t>(cy - 1) * nx + (cx - 1)] = 0.25f;

  const std::vector<float> rStd = convStd(a, b, nx, ny);
  const std::vector<float> rCasa = convCasa(a, b, nx, ny);

  double maxDiff = 0.0, maxRef = 0.0;
  for (std::size_t i = 0; i < rStd.size(); ++i) {
    maxDiff = std::max(maxDiff, std::fabs(double(rStd[i]) - rCasa[i]));
    maxRef = std::max(maxRef, std::fabs(double(rCasa[i])));
  }
  const double rel = (maxRef > 0.0) ? maxDiff / maxRef : maxDiff;
  const bool ok = rel < 1e-3;
  std::printf("[%s %dx%d] maxDiff=%.3e maxRef=%.3e rel=%.3e -> %s\n", name, nx, ny,
              maxDiff, maxRef, rel, ok ? "OK" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= runCase("sq", 64, 64, 1);
  ok &= runCase("rect", 80, 48, 7);
  ok &= runCase("small", 16, 16, 13);
  ok &= runCase("wide", 128, 32, 21);
  if (!ok) {
    std::printf("tStdFFT: FAILED\n");
    return 1;
  }
  std::printf("tStdFFT: all cases passed\n");
  return 0;
}
