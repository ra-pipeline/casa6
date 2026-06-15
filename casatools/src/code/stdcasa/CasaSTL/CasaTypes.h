#ifndef STDCASA_CASASTL_CASA_TYPES_H
#define STDCASA_CASASTL_CASA_TYPES_H

#include <cstdint>
#include <string>

namespace casa {
namespace stl_native {

using Bool = bool;
using Int = int;
using uInt = unsigned int;
using Float = float;
using Double = double;
using String = std::string;

constexpr Bool False = false;
constexpr Bool True = true;

}  // namespace stl_native
}  // namespace casa

#endif
