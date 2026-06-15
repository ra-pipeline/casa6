#ifndef STDCASA_CASASTL_CASA_BLOCK_H
#define STDCASA_CASASTL_CASA_BLOCK_H

#include <vector>

#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl {

template <typename T>
class Block : public std::vector<T> {
 public:
  Block() = default;
  explicit Block(uInt n) : std::vector<T>(n) {}
  Block(uInt n, const T& val) : std::vector<T>(n, val) {}

  uInt nelements() const { return static_cast<uInt>(this->size()); }
};

}  // namespace stl
}  // namespace casa

#endif
