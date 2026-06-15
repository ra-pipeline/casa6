#ifndef STDCASA_CASASTL_CASA_VECTOR_H
#define STDCASA_CASASTL_CASA_VECTOR_H

#include <vector>

#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl {

template <typename T>
class Vector {
 public:
  Vector() = default;
  explicit Vector(uInt n) : data_(n) {}
  Vector(uInt n, const T& val) : data_(n, val) {}
  explicit Vector(std::initializer_list<T> vals) : data_(vals) {}

  uInt nelements() const { return static_cast<uInt>(data_.size()); }
  bool empty() const { return data_.empty(); }
  void resize(uInt n) { data_.resize(n); }
  void resize(uInt n, const T& val) { data_.resize(n, val); }

  T& operator[](uInt i) { return data_[i]; }
  const T& operator[](uInt i) const { return data_[i]; }

  typename std::vector<T>::iterator begin() { return data_.begin(); }
  typename std::vector<T>::iterator end() { return data_.end(); }
  typename std::vector<T>::const_iterator begin() const { return data_.begin(); }
  typename std::vector<T>::const_iterator end() const { return data_.end(); }

  std::vector<T>& asStdVector() { return data_; }
  const std::vector<T>& asStdVector() const { return data_; }

 private:
  std::vector<T> data_;
};

}  // namespace stl
}  // namespace casa

#endif
