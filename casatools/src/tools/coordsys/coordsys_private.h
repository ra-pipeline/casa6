/* Private parts for coordsys */

public :

void setcoordsys(casacore::CoordinateSystem &acsys);

private:

mutable std::unique_ptr<casacore::LogIO>  _log;
std::unique_ptr<casacore::CoordinateSystem> _csys;
std::string _imageName;

// private constructor to make components on the fly
coordsys(const casacore::CoordinateSystem * inCS);

// Inter convert absolute and relative world or pixel coordinates
casacore::Record absRelRecord (casacore::LogIO& os,
			   const casacore::RecordInterface& recIn,
			   bool isWorld, bool absToRel);

// Add default coordinates to CS
void addCoordinate (casacore::CoordinateSystem& cSys, bool direction,
		    bool spectral,
		    const casacore::Vector<std::string>& stokes,
		    int linear, bool tabular);

// Copy the world axes of in to out
void copyWorldAxes (casacore::Vector<double>& out,
		    const casacore::Vector<double>& in, int c) const;

// Convert record of measures to world coordinate vector
casacore::Vector<double>
measuresToWorldVector (const casacore::RecordInterface& rec) const;

// Convert world coordinate to measures and stick in record
casacore::Record worldVectorToMeasures(const casacore::Vector<double>& world,
				   int c, bool abs) const;

// Find coordinate of desired type
int findCoordinate (casacore::Coordinate::Type type, bool warn) const;

// Convert a record holding some mixture of numeric, measures, quantity, string
// to a vector of doubles
void recordToWorldVector (casacore::Vector<double>& world,
			  std::string& type,
			  int c, const casacore::RecordInterface& rec) const;

// Convert a vector of world to a record holding some mixture
// of numeric, measures, quantity, string
casacore::Record worldVectorToRecord (const casacore::Vector<double>& world,
				  int c, const std::string& format,
				  bool isAbsolute,
				  bool showAsAbsolute);

// Convert casacore::Quantum to record
casacore::Record quantumToRecord (casacore::LogIO& os,
			      const casacore::Quantum<double>& value) const;

// Set casacore::DirectionCoordinate reference code
void setDirectionCode (const std::string& code, bool adjust);

// Set casacore::SpectralCoordinate reference code
void setSpectralCode (const std::string& code, bool adjust);

// Convert world casacore::String to world vector double.  World vector must be length
// cSys.nWorldAxes()
casacore::Vector<double>
stringToWorldVector (casacore::LogIO& os, const casacore::Vector<std::string>& world,
		     const casacore::Vector<std::string>& worldAxisUnits) const;

// Convert user coordinate type string to enum
casacore::Coordinate::Type stringToType(const std::string& typeIn) const;

// absolute pixel to absolute world
casacore::Record toWorldRecord (const casacore::Vector<double>& pixel, const std::string& format);

// Add missing values or tim excessive
void trim (casacore::Vector<double>& in,
	   const casacore::Vector<double>& replace) const;

// Convert a vector of quantum doubles in a record to a vector of
// double applying specified units
casacore::Vector<double>
quantumVectorRecordToVectorDouble (const casacore::RecordInterface& recQ,
				   const casacore::Vector<std::string>& units) const;

casacore::Vector<double>
quantumRecordToVectorDouble (const casacore::RecordInterface& recQ,
			     const casacore::Vector<std::string>& units) const;

bool checkAbsRel(casac::variant& value, bool shouldBeAbs);

casacore::Record * coordinateValueToRecord(const casac::variant& value,
				       bool isWorld, bool isAbs,
				       bool first);

int isValueWorld(casac::variant& value, int shouldBeWorld,
		 bool verbose=true);

std::vector<double> toPixel(const ::casac::variant& value);

void _setup(const std::string& method);
