#ifndef STDCASA_CASASTL_CASA_ARRAY_H
#define STDCASA_CASASTL_CASA_ARRAY_H

#include <algorithm>
#include <stdexcept>
#include <vector>

#include <stdcasa/CasaSTL/CasaIPosition.h>
#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl_native {

template <typename T>
class Array {
 public:
  Array() = default;

  explicit Array(const IPosition& shape) { resize(shape); }

  Array(const IPosition& shape, const T& fill) {
    resize(shape);
    std::fill(data_.begin(), data_.end(), fill);
  }

  void resize(const IPosition& shape, bool copy = false) {
    const std::size_t n = numElements(shape);
    if (copy && !data_.empty() && shape_.sameRank(shape) && shape_.nelements() == 2 &&
        shape.nelements() == 2) {
      std::vector<T> old = std::move(data_);
      const uInt oldN0 = static_cast<uInt>(shape_[0]);
      const uInt oldN1 = static_cast<uInt>(shape_[1]);
      shape_ = shape;
      data_.assign(n, T{});
      const uInt n0 = std::min(oldN0, static_cast<uInt>(shape_[0]));
      const uInt n1 = std::min(oldN1, static_cast<uInt>(shape_[1]));
      for (uInt i0 = 0; i0 < n0; ++i0) {
        for (uInt i1 = 0; i1 < n1; ++i1) {
          (*this)(i0, i1) = old[i0 * oldN1 + i1];
        }
      }
    } else if (copy && !data_.empty() && shape_.sameRank(shape)) {
      std::vector<T> old = std::move(data_);
      const IPosition oldShape = shape_;
      shape_ = shape;
      data_.assign(n, T{});
      const std::size_t oldCount = numElements(oldShape);
      const std::size_t preserve = std::min(oldCount, n);
      for (std::size_t i = 0; i < preserve; ++i) {
        data_[i] = old[i];
      }
    } else {
      shape_ = shape;
      data_.assign(n, T{});
    }
  }

  const IPosition& shape() const { return shape_; }

  T& operator()(const IPosition& idx) {
    return data_.at(linearIndex(idx));
  }

  const T& operator()(const IPosition& idx) const {
    return data_.at(linearIndex(idx));
  }

  T& operator()(uInt i0, uInt i1) {
    IPosition idx(2);
    idx[0] = static_cast<Int>(i0);
    idx[1] = static_cast<Int>(i1);
    return operator()(idx);
  }

  const T& operator()(uInt i0, uInt i1) const {
    IPosition idx(2);
    idx[0] = static_cast<Int>(i0);
    idx[1] = static_cast<Int>(i1);
    return operator()(idx);
  }

 private:
  static std::size_t numElements(const IPosition& shape) {
    if (shape.nelements() == 0) return 0;
    std::size_t n = 1;
    for (uInt i = 0; i < shape.nelements(); ++i) {
      if (shape[i] < 0) throw std::runtime_error("invalid array shape");
      n *= static_cast<std::size_t>(shape[i]);
    }
    return n;
  }

  std::size_t linearIndex(const IPosition& idx) const {
    if (idx.nelements() != shape_.nelements()) {
      throw std::runtime_error("array index rank mismatch");
    }
    std::size_t off = 0;
    std::size_t stride = 1;
    for (int dim = static_cast<int>(shape_.nelements()) - 1; dim >= 0; --dim) {
      const uInt d = static_cast<uInt>(dim);
      if (idx[d] < 0 || static_cast<uInt>(idx[d]) >= static_cast<uInt>(shape_[d])) {
        throw std::runtime_error("array index out of bounds");
      }
      off += static_cast<std::size_t>(idx[d]) * stride;
      stride *= static_cast<std::size_t>(shape_[d]);
    }
    return off;
  }

  IPosition shape_;
  std::vector<T> data_;
};

}  // namespace stl_native
}  // namespace casa

#endif
