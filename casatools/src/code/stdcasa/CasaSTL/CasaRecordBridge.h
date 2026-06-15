#ifndef STDCASA_CASASTL_CASA_RECORD_BRIDGE_H
#define STDCASA_CASASTL_CASA_RECORD_BRIDGE_H

#include <casacore/casa/Containers/Record.h>

#include <stdcasa/CasaSTL/CasaArray.h>
#include <stdcasa/CasaSTL/CasaRecord.h>

namespace casa {
namespace stl_native {

Array<Double> arrayFromCasacore(const casacore::Array<casacore::Double>& src);
casacore::Array<casacore::Double> arrayToCasacore(const Array<Double>& src);

Record recordFromCasacore(const casacore::Record& src);
casacore::Record recordToCasacore(const Record& src);

}  // namespace stl_native
}  // namespace casa

#endif
