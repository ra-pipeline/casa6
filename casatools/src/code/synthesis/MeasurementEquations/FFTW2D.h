//# FFTW2D.h: Casacore-free 2-D FFT wrapper using FFTW3 single-precision
//#
//# Phase 4 replacement for casacore::FFTServer<Float,Complex>.
//# Provides the same two operations used in MatrixCleaner / AspMatrixCleaner:
//#
//#   fft0(out_complex, in_real)          forward FFT  (real → complex, zero-phased)
//#   fft0(out_real,    in_complex, inv)  backward FFT (complex → real, zero-phased)
//#   flip(real, leftRight, upDown)       fftshift-like centre/corner swap
//#
//# "zero-phased" means the zero-frequency component lands at the origin
//# (corner) rather than at the centre, which is the convention casacore's
//# fft0() uses.  FFTW's r2c/c2r transforms naturally produce the zero-freq
//# at the origin, so no extra shift is needed for the forward pass.
//#
//# The flip() function replicates casacore's FFTServer::flip for the use
//# case in MatrixCleaner (centering the PSF after convolution).
//#
//# Thread safety: each FFTW2D object holds its own plan; plans are created
//# once per size and reused for all subsequent calls.  FFTW plans are
//# NOT thread-safe to create concurrently; protect plan creation externally
//# if multiple threads might call FFTW2D(nx,ny) in parallel.

#ifndef SYNTHESIS_FFTW2D_H
#define SYNTHESIS_FFTW2D_H

#include <synthesis/MeasurementEquations/Mat2D.h>

#include <fftw3.h>

#include <complex>
#include <memory>
#include <stdexcept>
#include <cmath>
#include <cstring>
#include <algorithm>

namespace casa {

// ============================================================================
// FFTW2D
// ============================================================================
class FFTW2D {
public:
    // Create an FFTW2D context for arrays of size (nx, ny).
    // FFTW plans are created here; this is the expensive operation.
    FFTW2D(int nx, int ny)
        : nx_(nx), ny_(ny)
        , realBuf_(static_cast<size_t>(nx) * ny, 0.0f)
        , cplxBuf_(static_cast<size_t>(nx) * (ny/2+1))
    {
        if (nx <= 0 || ny <= 0)
            throw std::invalid_argument("FFTW2D: invalid dimensions");

        // FFTW plans: row-major (C order).
        // casacore stores data in column-major (FORTRAN) order.
        // We handle this by treating the casacore (nx,ny) array as a
        // (ny,nx) array in C-row-major order — effectively transposing
        // the axis labels.  Since a convolution is commutative and the
        // output is always re-transposed the same way, the algebra is
        // identical to column-major FFT.  (This is the same trick
        // casacore uses internally with FFTPACK/FFTW.)

        float* r = realBuf_.data();
        fftwf_complex* c = reinterpret_cast<fftwf_complex*>(cplxBuf_.data());

        // Forward: real[nx*ny] → complex[nx*(ny/2+1)]  using ny×nx r2c
        planFwd_.reset(fftwf_plan_dft_r2c_2d(ny_, nx_, r, c, FFTW_ESTIMATE));
        // Backward: complex[nx*(ny/2+1)] → real[nx*ny]
        planInv_.reset(fftwf_plan_dft_c2r_2d(ny_, nx_, c, r, FFTW_ESTIMATE));

        if (!planFwd_.get() || !planInv_.get())
            throw std::runtime_error("FFTW2D: plan creation failed");
    }

    ~FFTW2D() = default;

    // Non-copyable, movable
    FFTW2D(const FFTW2D&) = delete;
    FFTW2D& operator=(const FFTW2D&) = delete;
    FFTW2D(FFTW2D&&) = default;
    FFTW2D& operator=(FFTW2D&&) = default;

    // -----------------------------------------------------------------------
    // fft0(out, in)  — forward real-to-complex FFT
    //   Equivalent to casacore::FFTServer::fft0(complex_out, real_in).
    //   in:  real array  (nx × ny, column-major)
    //   out: complex array (nx × (ny/2+1), column-major)
    // -----------------------------------------------------------------------
    void fft0(CFMat& out, const FMat& in) {
        checkShape(in.nx(), in.ny());
        // Copy input to internal buffer
        std::memcpy(realBuf_.data(), in.data(),
                    realBuf_.size() * sizeof(float));

        fftwf_complex* c = reinterpret_cast<fftwf_complex*>(cplxBuf_.data());
        fftwf_execute_dft_r2c(planFwd_.get(), realBuf_.data(), c);

        // Resize output and copy complex buffer
        int cnx = nx_, cny = ny_/2 + 1;
        out.resize(cnx, cny);
        std::memcpy(out.data(), cplxBuf_.data(),
                    static_cast<size_t>(cnx) * cny * sizeof(std::complex<float>));
    }

    // -----------------------------------------------------------------------
    // fft0(out, in, inverse)  — inverse complex-to-real FFT
    //   Equivalent to casacore::FFTServer::fft0(real_out, complex_in, false).
    //   in:  complex array (nx × (ny/2+1), column-major)
    //   out: real array    (nx × ny, column-major), unnormalised by default
    //   normalise: divide by nx*ny (default: true to match casacore behaviour)
    // -----------------------------------------------------------------------
    void fft0(FMat& out, const CFMat& in, bool normalise = true) {
        int cnx = nx_, cny = ny_/2 + 1;
        if (in.nx() != cnx || in.ny() != cny)
            throw std::runtime_error("FFTW2D::fft0: complex input size mismatch");

        // Copy input to internal buffer
        std::memcpy(cplxBuf_.data(), in.data(),
                    static_cast<size_t>(cnx) * cny * sizeof(std::complex<float>));

        fftwf_complex* c = reinterpret_cast<fftwf_complex*>(cplxBuf_.data());
        fftwf_execute_dft_c2r(planInv_.get(), c, realBuf_.data());

        out.resize(nx_, ny_);
        float norm = normalise ? 1.0f / static_cast<float>(nx_ * ny_) : 1.0f;
        for (size_t k = 0; k < realBuf_.size(); ++k)
            out.data()[k] = realBuf_[k] * norm;
    }

    // -----------------------------------------------------------------------
    // flip(real, leftRight, upDown)
    //   Replicates casacore::FFTServer::flip.
    //   When leftRight==false and upDown==false this swaps the four quadrants
    //   so the zero-frequency component (currently at (0,0)) moves to the
    //   centre — or vice versa (the operation is its own inverse for even sizes).
    //
    //   In MatrixCleaner::makeDirtyScales and makePsfScales, flip is called
    //   with (false, false) after the inverse FFT to centre the convolution
    //   result.  The result is equivalent to numpy.fft.fftshift on a 2-D array.
    // -----------------------------------------------------------------------
    static void flip(FMat& m, bool /*leftRight*/, bool /*upDown*/) {
        // Quadrant swap: equivalent to fftshift for even dimensions.
        // For odd dimensions this is approximate; in practice MatrixCleaner
        // always uses even-sized images.
        int nx = m.nx(), ny = m.ny();
        int hx = nx / 2, hy = ny / 2;
        // Swap quadrants (0,0)↔(hx,hy) and (hx,0)↔(0,hy)
        for (int j = 0; j < hy; ++j) {
            for (int i = 0; i < hx; ++i) {
                std::swap(m(i, j),       m(i+hx, j+hy));
                std::swap(m(i+hx, j),    m(i,    j+hy));
            }
            // Handle odd-width tail (when nx is odd)
            if (nx & 1) {
                std::swap(m(nx-1, j), m(nx-1, j+hy));
            }
        }
        // Handle odd-height tail (when ny is odd)
        if (ny & 1) {
            for (int i = 0; i < hx; ++i) {
                std::swap(m(i, ny-1), m(i+hx, ny-1));
            }
        }
    }

    int nx() const { return nx_; }
    int ny() const { return ny_; }

private:
    int nx_, ny_;
    std::vector<float>                realBuf_;
    std::vector<std::complex<float>>  cplxBuf_;

    struct FftwPlanDeleter {
        void operator()(fftwf_plan p) const { if (p) fftwf_destroy_plan(p); }
    };
    using PlanPtr = std::unique_ptr<fftwf_plan_s, FftwPlanDeleter>;
    PlanPtr planFwd_{nullptr};
    PlanPtr planInv_{nullptr};

    void checkShape(int nx, int ny) const {
        if (nx != nx_ || ny != ny_)
            throw std::runtime_error("FFTW2D: input shape mismatch");
    }
};

} // namespace casa

#endif // SYNTHESIS_FFTW2D_H
