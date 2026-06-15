#include <stdcasa/CasaSTL/CasaRecordBridge.h>

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Utilities/DataType.h>

namespace casa {
namespace stl_native {

Array<Double> arrayFromCasacore(const casacore::Array<casacore::Double>& src) {
  const casacore::IPosition& cshape = src.shape();
  IPosition shape(cshape.nelements());
  for (casacore::uInt i = 0; i < cshape.nelements(); ++i) {
    shape[i] = cshape[i];
  }
  Array<Double> dst(shape);
  for (uInt i0 = 0; i0 < static_cast<uInt>(shape[0]); ++i0) {
    for (uInt i1 = 0; i1 < static_cast<uInt>(shape[1]); ++i1) {
      dst(i0, i1) = src(casacore::IPosition(2, static_cast<casacore::Int>(i0),
                                             static_cast<casacore::Int>(i1)));
    }
  }
  return dst;
}

casacore::Array<casacore::Double> arrayToCasacore(const Array<Double>& src) {
  const IPosition& shape = src.shape();
  casacore::IPosition cshape(shape.nelements());
  for (uInt i = 0; i < shape.nelements(); ++i) {
    cshape[i] = shape[i];
  }
  casacore::Array<casacore::Double> dst(cshape);
  for (uInt i0 = 0; i0 < static_cast<uInt>(shape[0]); ++i0) {
    for (uInt i1 = 0; i1 < static_cast<uInt>(shape[1]); ++i1) {
      dst(casacore::IPosition(2, static_cast<casacore::Int>(i0),
                              static_cast<casacore::Int>(i1))) = src(i0, i1);
    }
  }
  return dst;
}

Record recordFromCasacore(const casacore::Record& src) {
  Record dst;
  for (casacore::uInt i = 0; i < src.nfields(); ++i) {
    const casacore::String name = src.name(i);
    const casacore::DataType dtype = src.dataType(i);
    switch (dtype) {
      case casacore::TpBool: {
        casacore::Bool v;
        src.get(i, v);
        dst.define(String(name.c_str()), static_cast<Bool>(v));
        break;
      }
      case casacore::TpInt: {
        casacore::Int v;
        src.get(i, v);
        dst.define(String(name.c_str()), static_cast<Int>(v));
        break;
      }
      case casacore::TpUInt: {
        casacore::uInt v;
        src.get(i, v);
        dst.define(String(name.c_str()), static_cast<uInt>(v));
        break;
      }
      case casacore::TpFloat: {
        casacore::Float v;
        src.get(i, v);
        dst.define(String(name.c_str()), static_cast<Float>(v));
        break;
      }
      case casacore::TpDouble: {
        casacore::Double v;
        src.get(i, v);
        dst.define(String(name.c_str()), static_cast<Double>(v));
        break;
      }
      case casacore::TpString: {
        casacore::String v;
        src.get(i, v);
        dst.define(String(name.c_str()), String(v.c_str()));
        break;
      }
      case casacore::TpArrayDouble: {
        casacore::Array<casacore::Double> v;
        src.get(i, v);
        dst.define(String(name.c_str()), arrayFromCasacore(v));
        break;
      }
      case casacore::TpArrayBool:
        break;
      default:
        break;
    }
  }
  return dst;
}

casacore::Record recordToCasacore(const Record& src) {
  casacore::Record dst;
  for (const auto& entry : src.fields()) {
    const String& name = entry.first;
    const RecordValue& value = entry.second;
    if (std::holds_alternative<Bool>(value)) {
      dst.define(name, casacore::Bool(std::get<Bool>(value)));
    } else if (std::holds_alternative<Int>(value)) {
      dst.define(name, casacore::Int(std::get<Int>(value)));
    } else if (std::holds_alternative<uInt>(value)) {
      dst.define(name, casacore::uInt(std::get<uInt>(value)));
    } else if (std::holds_alternative<Float>(value)) {
      dst.define(name, casacore::Float(std::get<Float>(value)));
    } else if (std::holds_alternative<Double>(value)) {
      dst.define(name, casacore::Double(std::get<Double>(value)));
    } else if (std::holds_alternative<String>(value)) {
      dst.define(name, casacore::String(std::get<String>(value).c_str()));
    } else if (std::holds_alternative<Array<Double>>(value)) {
      dst.define(name, arrayToCasacore(std::get<Array<Double>>(value)));
    }
  }
  return dst;
}

}  // namespace stl_native
}  // namespace casa
