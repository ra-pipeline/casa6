#ifndef STDCASA_CASASTL_CASA_MATRIX_H
#define STDCASA_CASASTL_CASA_MATRIX_H

#include <vector>

#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl {

template <typename T>
class Matrix {
 public:
  Matrix() = default;
  Matrix(uInt nrow, uInt ncol) : nrows_(nrow), ncols_(ncol), data_(nrow * ncol) {}
  Matrix(uInt nrow, uInt ncol, const T& val)
      : nrows_(nrow), ncols_(ncol), data_(nrow * ncol, val) {}

  uInt nrow() const { return nrows_; }
  uInt ncol() const { return ncols_; }
  uInt nelements() const { return static_cast<uInt>(data_.size()); }

  T& operator()(uInt row, uInt col) { return data_.at(row * ncols_ + col); }
  const T& operator()(uInt row, uInt col) const { return data_.at(row * ncols_ + col); }

 private:
  uInt nrows_ = 0;
  uInt ncols_ = 0;
  std::vector<T> data_;
};

}  // namespace stl
}  // namespace casa

#endif
