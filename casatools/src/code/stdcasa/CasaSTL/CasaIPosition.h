#ifndef STDCASA_CASASTL_CASA_IPOSITION_H
#define STDCASA_CASASTL_CASA_IPOSITION_H

#include <cstddef>
#include <vector>

#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl_native {

class IPosition {
 public:
  IPosition() = default;
  explicit IPosition(uInt n) : data_(n, 0) {}
  IPosition(uInt n, Int val) : data_(n, val) {}
  IPosition(Int rank, Int idx0, Int idx1 = 0) {
    if (rank == 2) {
      data_ = {idx0, idx1};
    } else if (rank == 1) {
      data_ = {idx0};
    } else {
      data_.assign(static_cast<std::size_t>(rank), 0);
      if (!data_.empty()) data_[0] = idx0;
      if (data_.size() > 1) data_[1] = idx1;
    }
  }
  IPosition(std::initializer_list<Int> vals) : data_(vals) {}

  uInt nelements() const { return static_cast<uInt>(data_.size()); }
  uInt size() const { return nelements(); }

  Int& operator()(uInt i) { return data_.at(i); }
  Int operator()(uInt i) const { return data_.at(i); }

  Int& operator[](uInt i) { return data_.at(i); }
  Int operator[](uInt i) const { return data_.at(i); }

  bool sameRank(const IPosition& other) const {
    return nelements() == other.nelements();
  }

  const std::vector<Int>& asVector() const { return data_; }

 private:
  std::vector<Int> data_;
};

inline bool operator==(const IPosition& a, const IPosition& b) {
  return a.asVector() == b.asVector();
}

inline bool operator!=(const IPosition& a, const IPosition& b) {
  return !(a == b);
}

}  // namespace stl_native
}  // namespace casa

#endif
