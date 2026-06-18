//# Mat2D.h: Lightweight 2-D array wrapper (casacore-free)
//#
//# Phase 4 replacement for casacore::Matrix<T> in MatrixCleaner / AspMatrixCleaner.
//#
//# Layout: column-major (FORTRAN order, matching casacore::Matrix) so that
//# element (i,j) is at data[i + j*nx].  This preserves compatibility with
//# FFTW2D which expects column-major when used in FORTRAN-order mode, and
//# matches the existing algorithm logic ported from casacore.
//#
//# Conversion helpers from/to casacore::Array<float> are provided in the
//# implementation files so that the boundary with the remaining casacore
//# code (e.g. SIImageStore) can still function during the transition.

#ifndef SYNTHESIS_MAT2D_H
#define SYNTHESIS_MAT2D_H

#include <vector>
#include <array>
#include <complex>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <cstddef>
#include <cassert>
#include <cstring>

namespace casa {

// ============================================================================
// Mat2D<T>
//   A 2-D contiguous array stored in column-major order (FORTRAN / casacore
//   convention): element (i,j) is at data[i + j*nx].
// ============================================================================
template<typename T>
class Mat2D {
public:
    // -------------------------------------------------------------------
    // Construction
    // -------------------------------------------------------------------
    Mat2D() : nx_(0), ny_(0) {}

    Mat2D(int nx, int ny, T fill = T{})
        : nx_(nx), ny_(ny), data_(static_cast<size_t>(nx) * ny, fill) {}

    // Copy from a flat column-major buffer
    Mat2D(int nx, int ny, const T* src)
        : nx_(nx), ny_(ny), data_(src, src + static_cast<size_t>(nx)*ny) {}

    // -------------------------------------------------------------------
    // Dimensions
    // -------------------------------------------------------------------
    int nx() const { return nx_; }
    int ny() const { return ny_; }
    size_t size() const { return data_.size(); }
    bool empty() const { return data_.empty(); }
    std::array<int,2> shape() const { return {nx_, ny_}; }

    void resize(int nx, int ny, T fill = T{}) {
        nx_ = nx; ny_ = ny;
        data_.assign(static_cast<size_t>(nx) * ny, fill);
    }
    void fill(T val) { std::fill(data_.begin(), data_.end(), val); }

    // -------------------------------------------------------------------
    // Element access (column-major: (i,j) → data[i + j*nx])
    // -------------------------------------------------------------------
    T&       operator()(int i, int j)       { return data_[i + j*nx_]; }
    const T& operator()(int i, int j) const { return data_[i + j*nx_]; }

    // Raw access for FFTW (pointer to first element)
    T*       data()       { return data_.data(); }
    const T* data() const { return data_.data(); }

    // -------------------------------------------------------------------
    // STL iterators
    // -------------------------------------------------------------------
    using iterator       = typename std::vector<T>::iterator;
    using const_iterator = typename std::vector<T>::const_iterator;
    iterator       begin()       { return data_.begin(); }
    iterator       end()         { return data_.end(); }
    const_iterator begin() const { return data_.begin(); }
    const_iterator end()   const { return data_.end(); }

    // -------------------------------------------------------------------
    // Arithmetic helpers
    // -------------------------------------------------------------------
    Mat2D& operator+=(const Mat2D& o) {
        assert(nx_==o.nx_ && ny_==o.ny_);
        for (size_t k=0; k<data_.size(); ++k) data_[k] += o.data_[k];
        return *this;
    }
    Mat2D& operator-=(const Mat2D& o) {
        assert(nx_==o.nx_ && ny_==o.ny_);
        for (size_t k=0; k<data_.size(); ++k) data_[k] -= o.data_[k];
        return *this;
    }
    Mat2D& operator*=(T s) {
        for (auto& v : data_) v *= s;
        return *this;
    }

    // reference() semantics (like casacore::Matrix::reference):
    // makes this an alias of another Mat2D, sharing the same storage.
    // Implemented as a copy since std::vector does not support shared storage.
    // For the purposes of the deconvolver logic this is sufficient: the caller
    // writes through the "reference" and expects the source to be updated,
    // which works as long as we copy-assign back at the call sites where
    // casacore relied on reference semantics.
    //
    // Note: this is NOT true shared storage; callers that relied on
    // casacore reference semantics must use the returned object and
    // explicitly copy back if needed.  All such sites are annotated.
    Mat2D reference(const Mat2D& other) {
        *this = other;  // copies data
        return *this;
    }

    // assign() — deep copy (like casacore::Array::assign)
    Mat2D& assign(const Mat2D& other) {
        nx_ = other.nx_; ny_ = other.ny_;
        data_ = other.data_;
        return *this;
    }

private:
    int nx_, ny_;
    std::vector<T> data_;
};

// ============================================================================
// Common type aliases
// ============================================================================
using FMat  = Mat2D<float>;                    // replaces Matrix<Float>
using CFMat = Mat2D<std::complex<float>>;       // replaces Matrix<Complex>

// Block<Matrix<Float>> → std::vector<FMat>
using FMatBlock  = std::vector<FMat>;
using CFMatBlock = std::vector<CFMat>;

// ============================================================================
// Standalone math helpers (replaces casacore ArrayMath free functions)
// ============================================================================

/// Sum all elements
inline float sum(const FMat& m) {
    return std::accumulate(m.begin(), m.end(), 0.0f);
}

/// Maximum absolute value and its position (column-major index)
inline void maxAbs(const FMat& m, float& maxVal, std::array<int,2>& pos) {
    maxVal = 0.0f;
    pos = {0, 0};
    for (int j = 0; j < m.ny(); ++j)
        for (int i = 0; i < m.nx(); ++i) {
            float v = std::abs(m(i,j));
            if (v > maxVal) { maxVal = v; pos = {i,j}; }
        }
}

/// Maximum absolute value with mask (mask > threshold selects pixels)
inline void maxAbsMask(const FMat& m, const FMat& mask, float maskThr,
                        float& maxVal, std::array<int,2>& pos) {
    maxVal = 0.0f;
    pos = {0, 0};
    for (int j = 0; j < m.ny(); ++j)
        for (int i = 0; i < m.nx(); ++i) {
            if (mask(i,j) <= maskThr) continue;
            float v = std::abs(m(i,j));
            if (v > maxVal) { maxVal = v; pos = {i,j}; }
        }
}

/// Element-wise complex multiply: result[k] = a[k] * b[k]
inline CFMat complexMultiply(const CFMat& a, const CFMat& b) {
    // NOTE: a plain assert() is compiled out under NDEBUG (RelWithDebInfo), which
    // would let a size mismatch read b out of bounds and segfault. Check at runtime.
    if (a.nx()!=b.nx() || a.ny()!=b.ny())
        throw std::runtime_error("complexMultiply: operand shape mismatch");
    CFMat result(a.nx(), a.ny());
    for (size_t k=0; k<a.size(); ++k) result.data()[k] = a.data()[k] * b.data()[k];
    return result;
}

/// Extract a sub-region [blc, trc] (inclusive) from m.
inline FMat submat(const FMat& m, const std::array<int,2>& blc,
                   const std::array<int,2>& trc)
{
    int w = trc[0] - blc[0] + 1;
    int h = trc[1] - blc[1] + 1;
    FMat sub(w, h);
    for (int j = 0; j < h; ++j)
        for (int i = 0; i < w; ++i)
            sub(i, j) = m(blc[0] + i, blc[1] + j);
    return sub;
}

/// dst[blc..trc] += scale * src (src is w×h matching the sub-region size).
inline void addScaledSubmat(FMat& dst, const std::array<int,2>& blc,
                             const std::array<int,2>& trc,
                             float scale, const FMat& src)
{
    int w = trc[0] - blc[0] + 1;
    int h = trc[1] - blc[1] + 1;
    for (int j = 0; j < h; ++j)
        for (int i = 0; i < w; ++i)
            dst(blc[0] + i, blc[1] + j) += scale * src(i, j);
}

/// dst[blc..trc] -= scale * src
inline void subScaledSubmat(FMat& dst, const std::array<int,2>& blc,
                             const std::array<int,2>& trc,
                             float scale, const FMat& src)
{
    addScaledSubmat(dst, blc, trc, -scale, src);
}

/// Element-wise array division helper: a / scalar for each element.
inline std::array<int,2> divArray(const std::array<int,2>& a, int d)
{
    return {a[0] / d, a[1] / d};
}

/// a - b element-wise for std::array<int,2>.
inline std::array<int,2> subArray(const std::array<int,2>& a,
                                   const std::array<int,2>& b)
{
    return {a[0] - b[0], a[1] - b[1]};
}

/// a + b element-wise for std::array<int,2>.
inline std::array<int,2> addArray(const std::array<int,2>& a,
                                   const std::array<int,2>& b)
{
    return {a[0] + b[0], a[1] + b[1]};
}

/// shape - 1 element-wise (casacore IPosition::operator- equivalent).
inline std::array<int,2> shapeMinusOne(const std::array<int,2>& shape)
{
    return {shape[0] - 1, shape[1] - 1};
}

/// Fill dst[blc..trc] (inclusive) with val.
template<typename T>
inline void fillSubmat(Mat2D<T>& dst, const std::array<int,2>& blc,
                       const std::array<int,2>& trc, T val)
{
    for (int j = blc[1]; j <= trc[1]; ++j)
        for (int i = blc[0]; i <= trc[0]; ++i)
            dst(i, j) = val;
}

} // namespace casa

#endif // SYNTHESIS_MAT2D_H
