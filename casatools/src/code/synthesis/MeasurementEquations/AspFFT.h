//# AspFFT.h: STL-only 2D FFT helpers for the Adaptive Scale Pixel cleaner
//# Replaces the casacore::FFTServer<Float,Complex> fft0/flip entry points used
//# by AspMatrixCleaner with header-only pocketfft calls. No casacore dependency.
//#
//# ROW-MAJOR CONVENTION (see asp-migration/blueprints/map-fft-semantics.md and
//# Agent-Workflow-Strip-Casacore-Implementation.md, line 24 "row-major"):
//#   A real image of physical size nx (x, fast) by ny (y, slow) is stored as a
//#   C++ row-major (std::mdspan layout_right) array with extents (ny, nx):
//#       element(y, x)  lives at  y*nx + x          (x contiguous)
//#   This is byte-identical to casacore's column-major Matrix<Float>[nx,ny]
//#   (element(x,y) at x + y*nx), so these transforms reproduce FFTServer
//#   bit-for-bit (up to float round-off) while the logical layout is row-major.
//#
//#   The forward (r2c) Hermitian-half output is reduced along the contiguous x
//#   axis and stored row-major with extents (ny, nx/2+1):
//#       element(y, kx)  lives at  y*(nx/2+1) + kx
//#
//# FFTServer mapping (all single precision, strictly 2D):
//#   forwardR2C  <-> fft0(Matrix<Complex>&, Matrix<Float>&)            (FORWARD, fct 1)
//#   inverseC2R  <-> fft0(Matrix<Float>&, Matrix<Complex>&, false)     (INVERSE, fct 1/(nx*ny))
//#   flipUnflip2D<-> flip(Matrix<Float>&, false, false)               (2D fftshift, "unflip")

#ifndef SYNTHESIS_MEASUREMENTEQUATIONS_ASPFFT_H
#define SYNTHESIS_MEASUREMENTEQUATIONS_ASPFFT_H

#include <synthesis/MeasurementEquations/vendor/pocketfft_hdronly.h>

#include <complex>
#include <cstddef>
#include <vector>

namespace casa { //# NAMESPACE CASA - BEGIN
namespace asp {

using CFloat = std::complex<float>;

// Number of complex columns produced by the real->complex transform of an
// nx-long contiguous axis (the Hermitian half length).
inline std::size_t r2cColumns(std::size_t nx) { return nx / 2 + 1; }

//# ---------------------------------------------------------------------------
//# forwardR2C : real (ny,nx) -> half-complex (ny, nx/2+1), UNNORMALIZED.
//#   Mirrors FFTServer::fft0(Matrix<Complex>&, Matrix<Float>&): no scaling,
//#   origin kept at element [0,0]. `out` must hold (nx/2+1)*ny complex values.
//# ---------------------------------------------------------------------------
inline void forwardR2C(const float* in, CFloat* out,
                       std::size_t nx, std::size_t ny)
{
  const std::size_t cx = r2cColumns(nx);
  const pocketfft::shape_t  shape { ny, nx };
  const pocketfft::stride_t sin   { static_cast<std::ptrdiff_t>(nx * sizeof(float)),
                                    static_cast<std::ptrdiff_t>(sizeof(float)) };
  const pocketfft::stride_t sout  { static_cast<std::ptrdiff_t>(cx * sizeof(CFloat)),
                                    static_cast<std::ptrdiff_t>(sizeof(CFloat)) };
  pocketfft::r2c(shape, sin, sout, pocketfft::shape_t{0, 1},
                 pocketfft::FORWARD, in, out, 1.0f);
}

//# ---------------------------------------------------------------------------
//# inverseC2R : half-complex (ny, nx/2+1) -> real (ny,nx), scaled by 1/(nx*ny).
//#   Mirrors FFTServer::fft0(Matrix<Float>&, Matrix<Complex>&, false): the 1/N
//#   normalization (N = nx*ny, the REAL element count) is applied here only.
//#   nx must be passed explicitly (c2r output length is otherwise ambiguous).
//#   `out` must hold nx*ny real values.
//# ---------------------------------------------------------------------------
inline void inverseC2R(const CFloat* in, float* out,
                       std::size_t nx, std::size_t ny)
{
  const std::size_t cx = r2cColumns(nx);
  const pocketfft::shape_t  shape { ny, nx };
  const pocketfft::stride_t sin   { static_cast<std::ptrdiff_t>(cx * sizeof(CFloat)),
                                    static_cast<std::ptrdiff_t>(sizeof(CFloat)) };
  const pocketfft::stride_t sout  { static_cast<std::ptrdiff_t>(nx * sizeof(float)),
                                    static_cast<std::ptrdiff_t>(sizeof(float)) };
  pocketfft::c2r(shape, sin, sout, pocketfft::shape_t{0, 1},
                 pocketfft::BACKWARD, in, out, 1.0f / static_cast<float>(nx * ny));
}

//# ---------------------------------------------------------------------------
//# Internal: in-place cyclic right-rotation by floor(L/2) of every line along
//# one axis. This is exactly the FFTServer "unflip" (flip(...,false,false))
//# per-axis operation: the element at index 0 moves to index floor(L/2).
//#   new[i] = old[(i + ceil(L/2)) % L]   (== rotate-right by floor(L/2))
//# For even L this is a symmetric half-swap; for ODD L it is the precise
//# inverse of the toZero flip (do NOT approximate as a symmetric swap).
//# ---------------------------------------------------------------------------
inline void rotateRightAxis(float* data, std::size_t nLines, std::size_t L,
                            std::size_t stride, std::size_t lineStep)
{
  const std::size_t shift = L / 2;            // floor(L/2)
  if (shift == 0 || L < 2) return;
  const std::size_t back = L - shift;         // ceil(L/2)
  std::vector<float> tmp(L);
  for (std::size_t ln = 0; ln < nLines; ++ln) {
    float* base = data + ln * lineStep;
    for (std::size_t i = 0; i < L; ++i)
      tmp[i] = base[((i + back) % L) * stride];
    for (std::size_t i = 0; i < L; ++i)
      base[i * stride] = tmp[i];
  }
}

//# ---------------------------------------------------------------------------
//# flipUnflip2D : in-place 2D fftshift ("unflip") of a real (ny,nx) image.
//#   Mirrors FFTServer::flip(Matrix<Float>&, false, false). Shifts BOTH axes:
//#   the contiguous x axis (length nx) then the strided y axis (length ny).
//# ---------------------------------------------------------------------------
inline void flipUnflip2D(float* data, std::size_t nx, std::size_t ny)
{
  // axis x: ny contiguous lines of length nx (stride 1, next line nx away)
  rotateRightAxis(data, ny, nx, /*stride=*/1, /*lineStep=*/nx);
  // axis y: nx lines of length ny (stride nx, next line 1 away)
  rotateRightAxis(data, nx, ny, /*stride=*/nx, /*lineStep=*/1);
}

//# ---------------------------------------------------------------------------
//# Element-wise complex helpers over the half-complex (ny, nx/2+1) buffers.
//# These replace casacore Matrix<Complex> operator*/conj used to build the
//# pointwise transfer-function products in the convolution recipe.
//# ---------------------------------------------------------------------------
inline void multiplyInPlace(CFloat* a, const CFloat* b, std::size_t n)
{
  for (std::size_t i = 0; i < n; ++i) a[i] *= b[i];
}

inline void multiply(const CFloat* a, const CFloat* b, CFloat* out, std::size_t n)
{
  for (std::size_t i = 0; i < n; ++i) out[i] = a[i] * b[i];
}

} //# namespace asp
} //# NAMESPACE CASA - END

#endif
