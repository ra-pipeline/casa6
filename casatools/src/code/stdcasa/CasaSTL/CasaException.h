#ifndef STDCASA_CASASTL_CASA_EXCEPTION_H
#define STDCASA_CASASTL_CASA_EXCEPTION_H

#include <stdexcept>
#include <string>

namespace casa {
namespace stl_native {

class AipsError : public std::runtime_error {
 public:
  explicit AipsError(const std::string& msg) : std::runtime_error(msg) {}
  std::string getMesg() const { return what(); }
};

}  // namespace stl
}  // namespace casa

#endif
