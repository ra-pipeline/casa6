//# AspArray.h: STL-only row-major 2D array layer for the Adaptive Scale Pixel
//# cleaner. Replaces the casacore::Matrix<Float>/<Complex> math that
//# AspMatrixCleaner uses (element access, reductions, masked extrema, and
//# aliasing sub-region arithmetic). No casacore dependency.
//#
//# ROW-MAJOR CONVENTION (see AspFFT.h / map-fft-semantics.md): a 2D image of
//# physical size nx (x, fast) by ny (y, slow) is stored row-major (std::mdspan
//# layout_right) with extents (ny, nx): element(y,x) at y*nx + x. This is
//# byte-identical to casacore's column-major Matrix[nx,ny], and because both
//# iterate x-fastest, flat traversal order (hence minMax tie-breaking and
//# position decoding) matches casacore exactly.
//#
//# Positions are reported as Pos2{x,y} to match casacore IPosition(2,x,y)
//# (element 0 = x, element 1 = y) used throughout AspMatrixCleaner.

#ifndef SYNTHESIS_MEASUREMENTEQUATIONS_ASPARRAY_H
#define SYNTHESIS_MEASUREMENTEQUATIONS_ASPARRAY_H

#include <synthesis/MeasurementEquations/vendor/mdspan.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace casa { //# NAMESPACE CASA - BEGIN
namespace asp {

namespace stdex = MDSPAN_IMPL_STANDARD_NAMESPACE;

template <typename T>
using View2D = stdex::mdspan<T, stdex::dextents<std::size_t, 2>, stdex::layout_right>;

// Physical position / inclusive sub-region box in (x,y) coordinates.
struct Pos2 { std::size_t x = 0, y = 0; };
struct Box  { std::size_t x0 = 0, y0 = 0, x1 = 0, y1 = 0; };  // inclusive corners

//# ---------------------------------------------------------------------------
//# Owning row-major (ny,nx) array.
//# ---------------------------------------------------------------------------
template <typename T>
class Array2D {
public:
  Array2D() = default;
  Array2D(std::size_t ny, std::size_t nx, T val = T{})
      : ny_(ny), nx_(nx), data_(ny * nx, val) {}

  void resize(std::size_t ny, std::size_t nx, T val = T{}) {
    ny_ = ny; nx_ = nx; data_.assign(ny * nx, val);
  }
  void setZero() { std::fill(data_.begin(), data_.end(), T{}); }

  std::size_t ny() const { return ny_; }
  std::size_t nx() const { return nx_; }
  std::size_t size() const { return data_.size(); }
  bool empty() const { return data_.empty(); }

  T*       data()       { return data_.data(); }
  const T* data() const { return data_.data(); }

  // element access in (y,x) row-major order
  T&       operator()(std::size_t y, std::size_t x)       { return data_[y * nx_ + x]; }
  const T& operator()(std::size_t y, std::size_t x) const { return data_[y * nx_ + x]; }

  View2D<T>       view()       { return View2D<T>(data_.data(), ny_, nx_); }
  View2D<const T> view() const { return View2D<const T>(data_.data(), ny_, nx_); }

private:
  std::size_t ny_ = 0, nx_ = 0;
  std::vector<T> data_;
};

//# ---------------------------------------------------------------------------
//# Whole-array reductions (replace casacore sum()/max()/min()/abs-max).
//# ---------------------------------------------------------------------------
template <typename T>
T sum(const Array2D<T>& a) {
  T acc = T{};
  for (std::size_t i = 0; i < a.size(); ++i) acc += a.data()[i];
  return acc;
}

// casacore minMax(minVal,maxVal,minPos,maxPos,array): full-array extrema + loc.
template <typename T>
void minMax(T& minVal, T& maxVal, Pos2& minPos, Pos2& maxPos, const Array2D<T>& a) {
  const std::size_t nx = a.nx();
  const T* p = a.data();
  std::size_t kmin = 0, kmax = 0;
  T vmin = p[0], vmax = p[0];
  for (std::size_t k = 1; k < a.size(); ++k) {
    if (p[k] < vmin) { vmin = p[k]; kmin = k; }
    if (p[k] > vmax) { vmax = p[k]; kmax = k; }
  }
  minVal = vmin; maxVal = vmax;
  minPos = {kmin % nx, kmin / nx};
  maxPos = {kmax % nx, kmax / nx};
}

// casacore minMaxMasked(minVal,maxVal,minPos,maxPos,array,weight): the extrema
// of the element-wise product array*weight, with their positions.
template <typename T>
void minMaxMasked(T& minVal, T& maxVal, Pos2& minPos, Pos2& maxPos,
                  const Array2D<T>& array, const Array2D<T>& weight) {
  const std::size_t nx = array.nx();
  const T* a = array.data();
  const T* w = weight.data();
  std::size_t kmin = 0, kmax = 0;
  T vmin = a[0] * w[0], vmax = vmin;
  for (std::size_t k = 1; k < array.size(); ++k) {
    const T v = a[k] * w[k];
    if (v < vmin) { vmin = v; kmin = k; }
    if (v > vmax) { vmax = v; kmax = k; }
  }
  minVal = vmin; maxVal = vmax;
  minPos = {kmin % nx, kmin / nx};
  maxPos = {kmax % nx, kmax / nx};
}

//# ---------------------------------------------------------------------------
//# Aliasing sub-region arithmetic (replace Matrix sub = m(blc,trc); sub += ...).
//# Boxes are inclusive in (x,y), matching casacore blc/trc + LCBox::verify.
//# dstBox and srcBox must have identical extents.
//# ---------------------------------------------------------------------------

// dst[dstBox] += scale * src[srcBox]
template <typename T>
void regionAxpy(Array2D<T>& dst, const Box& dstBox, T scale,
                const Array2D<T>& src, const Box& srcBox) {
  const std::size_t w = dstBox.x1 - dstBox.x0;
  const std::size_t h = dstBox.y1 - dstBox.y0;
  for (std::size_t dy = 0; dy <= h; ++dy)
    for (std::size_t dx = 0; dx <= w; ++dx)
      dst(dstBox.y0 + dy, dstBox.x0 + dx) +=
          scale * src(srcBox.y0 + dy, srcBox.x0 + dx);
}

// dst[box] = value
template <typename T>
void regionFill(Array2D<T>& dst, const Box& box, T value) {
  for (std::size_t y = box.y0; y <= box.y1; ++y)
    for (std::size_t x = box.x0; x <= box.x1; ++x)
      dst(y, x) = value;
}

} //# namespace asp
} //# NAMESPACE CASA - END

#endif
