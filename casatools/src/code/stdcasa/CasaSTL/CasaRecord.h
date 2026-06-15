#ifndef STDCASA_CASASTL_CASA_RECORD_H
#define STDCASA_CASASTL_CASA_RECORD_H

#include <map>
#include <type_traits>
#include <variant>
#include <vector>

#include <stdcasa/CasaSTL/CasaArray.h>
#include <stdcasa/CasaSTL/CasaException.h>
#include <stdcasa/CasaSTL/CasaRecordFieldId.h>
#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casa {
namespace stl_native {

using RecordValue = std::variant<
    Bool, Int, uInt, Float, Double, String,
    Array<Int>, Array<uInt>, Array<Float>, Array<Double>>;

class Record {
 public:
  bool isDefined(const String& fieldName) const {
    return fields_.find(fieldName) != fields_.end();
  }

  void define(const RecordFieldId& id, Bool value) { setField(id, value); }
  void define(const RecordFieldId& id, Int value) { setField(id, value); }
  void define(const RecordFieldId& id, uInt value) { setField(id, value); }
  void define(const RecordFieldId& id, Float value) { setField(id, value); }
  void define(const RecordFieldId& id, Double value) { setField(id, value); }
  void define(const RecordFieldId& id, const String& value) { setField(id, value); }
  void define(const RecordFieldId& id, const Array<Double>& value) { setField(id, value); }
  void get(const RecordFieldId& id, Bool& value) const { getField(id, value); }
  void get(const RecordFieldId& id, Int& value) const { getField(id, value); }
  void get(const RecordFieldId& id, uInt& value) const { getField(id, value); }
  void get(const RecordFieldId& id, Float& value) const { getField(id, value); }
  void get(const RecordFieldId& id, Double& value) const { getField(id, value); }
  void get(const RecordFieldId& id, String& value) const { getField(id, value); }
  void get(const RecordFieldId& id, Array<Double>& value) const { getField(id, value); }
  void get(const String& fieldName, Bool& value) const { get(RecordFieldId(fieldName), value); }
  void get(const String& fieldName, Int& value) const { get(RecordFieldId(fieldName), value); }
  void get(const String& fieldName, uInt& value) const { get(RecordFieldId(fieldName), value); }
  void get(const String& fieldName, Float& value) const { get(RecordFieldId(fieldName), value); }
  void get(const String& fieldName, Double& value) const { get(RecordFieldId(fieldName), value); }
  void get(const String& fieldName, String& value) const { get(RecordFieldId(fieldName), value); }

  void define(const String& fieldName, Bool value) { define(RecordFieldId(fieldName), value); }
  void define(const String& fieldName, Int value) { define(RecordFieldId(fieldName), value); }
  void define(const String& fieldName, uInt value) { define(RecordFieldId(fieldName), value); }
  void define(const String& fieldName, Float value) { define(RecordFieldId(fieldName), value); }
  void define(const String& fieldName, Double value) { define(RecordFieldId(fieldName), value); }
  void define(const String& fieldName, const String& value) { define(RecordFieldId(fieldName), value); }
  void define(const String& fieldName, const Array<Double>& value) { define(RecordFieldId(fieldName), value); }

  const std::map<String, RecordValue>& fields() const { return fields_; }
  std::map<String, RecordValue>& fields() { return fields_; }

 private:
  String resolveName(const RecordFieldId& id) const {
    if (!id.isName()) {
      throw AipsError("numeric RecordFieldId lookup not supported in CasaSTL Record");
    }
    return id.name();
  }

  template <typename T>
  void setField(const RecordFieldId& id, const T& value) {
    fields_[resolveName(id)] = value;
  }

  template <typename T>
  void getField(const RecordFieldId& id, T& value) const {
    const String name = resolveName(id);
    auto it = fields_.find(name);
    if (it == fields_.end()) {
      throw AipsError("field '" + name + "' is not defined");
    }
    const RecordValue& stored = it->second;
    if (std::holds_alternative<T>(stored)) {
      value = std::get<T>(stored);
      return;
    }
    // casacore::Record stores many numeric fields as Double; accept promotion.
    if constexpr (std::is_same_v<T, Float>) {
      if (std::holds_alternative<Double>(stored)) {
        value = static_cast<Float>(std::get<Double>(stored));
        return;
      }
      if (std::holds_alternative<Int>(stored)) {
        value = static_cast<Float>(std::get<Int>(stored));
        return;
      }
      if (std::holds_alternative<uInt>(stored)) {
        value = static_cast<Float>(std::get<uInt>(stored));
        return;
      }
    } else if constexpr (std::is_same_v<T, Double>) {
      if (std::holds_alternative<Float>(stored)) {
        value = static_cast<Double>(std::get<Float>(stored));
        return;
      }
      if (std::holds_alternative<Int>(stored)) {
        value = static_cast<Double>(std::get<Int>(stored));
        return;
      }
      if (std::holds_alternative<uInt>(stored)) {
        value = static_cast<Double>(std::get<uInt>(stored));
        return;
      }
    } else if constexpr (std::is_same_v<T, Int>) {
      if (std::holds_alternative<uInt>(stored)) {
        value = static_cast<Int>(std::get<uInt>(stored));
        return;
      }
      if (std::holds_alternative<Float>(stored)) {
        value = static_cast<Int>(std::get<Float>(stored));
        return;
      }
      if (std::holds_alternative<Double>(stored)) {
        value = static_cast<Int>(std::get<Double>(stored));
        return;
      }
    } else if constexpr (std::is_same_v<T, uInt>) {
      if (std::holds_alternative<Int>(stored)) {
        value = static_cast<uInt>(std::get<Int>(stored));
        return;
      }
      if (std::holds_alternative<Float>(stored)) {
        value = static_cast<uInt>(std::get<Float>(stored));
        return;
      }
      if (std::holds_alternative<Double>(stored)) {
        value = static_cast<uInt>(std::get<Double>(stored));
        return;
      }
    } else if constexpr (std::is_same_v<T, Bool>) {
      if (std::holds_alternative<Int>(stored)) {
        value = static_cast<Bool>(std::get<Int>(stored) != 0);
        return;
      }
      if (std::holds_alternative<uInt>(stored)) {
        value = static_cast<Bool>(std::get<uInt>(stored) != 0);
        return;
      }
    }
    throw AipsError("field '" + name + "' has incompatible type");
  }

  std::map<String, RecordValue> fields_;
};

}  // namespace stl_native
}  // namespace casa

#endif
