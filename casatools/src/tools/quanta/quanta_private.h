// Private part to quanta_cmpt.h


casacore::Quantity casaQuantityFromVar(const ::casac::variant& theVar);
casacore::QuantumHolder quantumHolderFromVar(const ::casac::variant& theVar);
template<class T> casac::record* recordFromQuantity(const casacore::Quantum<T>& q);

bool qcompare(const ::casac::variant& v, const casacore::Quantity a);

// casacore::List known units static casacore::Record mapit(const casacore::String &tp);
static casacore::Record mapit(const std::string &tp);

// Make time format from casacore::String array
static int makeFormT(const casacore::Vector<std::string> &in);

// Make angle format from casacore::String array
static int makeFormA(const casacore::Vector<std::string> &in);

// Add a unit name entry to table
static void mapInsert(casacore::Record &out,
		      const std::string &type,
		      const std::map<std::string, casacore::UnitName> &mp);

// dopcv - doppler value conversion
casacore::Quantity
dopcv(const casacore::Quantity val, const casacore::Quantity arg);

// frqcv - freq converter
casacore::Quantity
frqcv(const casacore::Quantity val, const casacore::Quantity arg);

// tfreq - table freq formatter
casacore::Vector<std::string>
tfreq(const casacore::Quantum<casacore::Vector<double> > &val,
      const casacore::Vector<int> &arg,
      const std::string &form, const bool form2);

//// Some useless classes???
// unitv - unit(vector)
casacore::Quantum<casacore::Array<double> >
unitv(const casacore::Array<double> v, const std::string &unitname);

// quant
casacore::Array<casacore::QuantumHolder>
quant(const casacore::Array<casacore::QuantumHolder> a);

// Data
std::unique_ptr<casacore::LogIO> itsLog;
