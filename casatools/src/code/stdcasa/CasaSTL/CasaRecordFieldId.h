#ifndef STDCASA_CASASTL_CASA_RECORD_FIELD_ID_H
#define STDCASA_CASASTL_CASA_RECORD_FIELD_ID_H

#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl_native {

class RecordFieldId {
 public:
  explicit RecordFieldId(const String& name) : name_(name), byName_(true) {}
  explicit RecordFieldId(const char* name) : name_(name), byName_(true) {}
  explicit RecordFieldId(Int number) : number_(number), byName_(false) {}

  bool isName() const { return byName_; }
  const String& name() const { return name_; }
  Int number() const { return number_; }

 private:
  String name_;
  Int number_ = 0;
  bool byName_ = true;
};

}  // namespace stl_native
}  // namespace casa

#endif
