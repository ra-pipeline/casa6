#ifndef STDCASA_CASASTL_CASA_LOG_H
#define STDCASA_CASASTL_CASA_LOG_H

#include <iostream>
#include <sstream>
#include <string>

#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl_native {

class SourceLocation {
 public:
  static String canonicalize(const char* file, int line) {
    std::ostringstream oss;
    oss << file << ":" << line;
    return oss.str();
  }
};

class LogOrigin {
 public:
  LogOrigin(const String& className, const String& functionName, const String& where)
      : className_(className), functionName_(functionName), where_(where) {}

  const String& className() const { return className_; }
  const String& functionName() const { return functionName_; }
  const String& where() const { return where_; }

 private:
  String className_;
  String functionName_;
  String where_;
};

class LogIO {
 public:
  enum Priority { NORMAL = 0, WARN = 1, DEBUG1 = 2, DEBUG2 = 3, POST = 4 };

  explicit LogIO(const LogOrigin& origin) : origin_(origin) {}

  LogIO& operator<<(Priority pri) {
    if (pri == POST) post();
    return *this;
  }
  LogIO& operator<<(const String& msg) {
    buffer_ += msg;
    return *this;
  }
  LogIO& operator<<(const char* msg) {
    buffer_ += msg;
    return *this;
  }
  LogIO& operator<<(Float value) {
    buffer_ += std::to_string(value);
    return *this;
  }
  LogIO& operator<<(Int value) {
    buffer_ += std::to_string(value);
    return *this;
  }

  void post() {
    if (!buffer_.empty()) {
      std::cerr << origin_.className() << "::" << origin_.functionName()
                << " [" << origin_.where() << "] " << buffer_ << std::endl;
      buffer_.clear();
    }
  }

 private:
  LogOrigin origin_;
  String buffer_;
};

#define CASA_STL_NATIVE_WHERE casa::stl_native::SourceLocation::canonicalize(__FILE__, __LINE__)

}  // namespace stl_native
}  // namespace casa

#endif
