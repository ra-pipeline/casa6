#include <cstdint>
#include <string>
/***
 * Framework independent implementation file for coordsys...
 *
 * Implement the coordsys component here.
 * 
 * // coordsys_cmpt.cc: defines coordsys class which implements
 * // functionality of the coordinate system component
 *
 * @author
 * @version 
 ***/

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogFilter.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/casa/Quanta/QuantumHolder.h>
#include <casacore/casa/Utilities/Regex.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/LinearCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/coordinates/Coordinates/TabularCoordinate.h>
#include <coordsys_cmpt.h>
#include <casacore/measures/Measures/MCFrequency.h>
#include <casacore/measures/Measures/MCDirection.h>

#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MeasTable.h>
#include <casacore/measures/Measures/MeasureHolder.h>

#include <casacore/casa/namespace.h>

using namespace std;

using namespace casacore;
using namespace casa;

namespace casac {

coordsys::coordsys() : _log(new LogIO()), _csys(),
	_imageName("unknown") {
  try {
	  _setup(__func__);

  } catch (const AipsError& x) {
    *_log << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
  }
}

// private constructor for on fly components
  coordsys::coordsys(const CoordinateSystem *inCS) : _log(new LogIO()),
		_csys(std::unique_ptr<casacore::CoordinateSystem>(new CoordinateSystem(*inCS))), _imageName("unknown")
{}

coordsys::~coordsys() {}

void coordsys::_setup(const std::string& method) {
	if (! _csys.get()) {
		_csys = std::unique_ptr<casacore::CoordinateSystem>(new CoordinateSystem());
		Vector<std::string> empty(0);
	    addCoordinate(*_csys, false, false, empty, 0, false);

	    // Give it a meaningful ObsInfo
	    ObsInfo obsInfo;
	    obsInfo.setTelescope(std::string("ALMA"));
	    obsInfo.setObserver(std::string("Karl Jansky"));

	    // It must be easier than this...  USe 0.0001
	    // so that roundoff does not tick the 0 to 24
	    Time time;
	    time.now();
	    MVTime time2(time);
	    MVEpoch time4(time2);
	    MEpoch date(time4);
	    obsInfo.setObsDate(date);
	    //
	    _csys->setObsInfo(obsInfo);
	}
	if (! _log.get()) {
		_log = std::unique_ptr<casacore::LogIO>(new LogIO());
	}
	*_log << LogOrigin("coordsys", method);
	if (_imageName.empty()) {
		_imageName = "unknown";
	}
}

bool unset(const ::std::vector<bool> &par) {
  return par.size() == 1 && ! par[0];
}

bool unset(const ::std::vector<int> &par) {
  return par.size() == 1 && par[0]==-1;
}

bool unset(const ::casac::record &theRec) {
  bool rstat(true);
  for(::casac::rec_map::const_iterator rec_it = theRec.begin();
      rec_it != theRec.end(); rec_it++){
    rstat = false;
    break;
  }
  return rstat;
}

bool unset(const ::casac::variant &theVar) {
  bool rstat(false);
  if ( (theVar.type() == ::casac::variant::BOOLVEC)
       && (theVar.size() == 0) ) rstat = true;
  return rstat;
}

bool qcompare(const casacore::Quantity& v, const casacore::Quantity a) {
  return ( (v.getFullUnit().getValue()) == (a.getFullUnit().getValue()) );
}

bool checkfreq(const casacore::Quantity x) {
  return (qcompare(x, casacore::Quantity(1.0,"s")) ||
	  qcompare(x, casacore::Quantity(1.0,"Hz")) ||
	  qcompare(x, casacore::Quantity(1.0,"deg/s")) ||
	  qcompare(x, casacore::Quantity(1.0,"m")) ||
	  qcompare(x, casacore::Quantity(1.0,"m-1")) ||
	  qcompare(x, casacore::Quantity(1.0,"(eV)")) ||
	  qcompare(x, casacore::Quantity(1.0,"kg.m"))
	  );
}
  
::casac::coordsys * 
coordsys::newcoordsys(const bool direction, const bool spectral,
		      const std::vector<std::string>& stokes,
		      const long linear, const bool tabular)
{
  ::casac::coordsys *newCS = 0;

  try {
    _csys = std::unique_ptr<casacore::CoordinateSystem>(new CoordinateSystem());
    _setup(__func__);
    Vector<std::string> Stokes;
    if (stokes.size()==1) { // just a string
      int n = sepCommaEmptyToVectorStrings(Stokes, stokes[0]);
      if ( (n==1) && (Stokes[0] == "" || Stokes[0] == " ") ) {
	Stokes.resize(0);
      }
    } else {
      Stokes = toVectorString(stokes);
    }
      
    //    Vector<String> Stokes = toVectorString(stokes);
    //    if (Stokes.size() == 1 && ((Stokes[0] == "") || (Stokes[0]==" "))) {
    //      Stokes.resize(0);
    //    }
    addCoordinate(*_csys, direction, spectral, Stokes, linear, tabular);

    // Give it a meaningful ObsInfo
    ObsInfo obsInfo;
    obsInfo.setTelescope(std::string("EVLA"));
    obsInfo.setObserver(std::string("Karl Jansky"));

    // It must be easier than this...  USe 0.0001
    // so that roundoff does not tick the 0 to 24
    Time time;
    time.now();
    MVTime time2(time);
    MVEpoch time4(time2);
    MEpoch date(time4);
    obsInfo.setObsDate(date);
    //
    _csys->setObsInfo(obsInfo);

    newCS = new ::casac::coordsys(_csys.get( ));
  } catch (const AipsError& x) {
    *_log << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
  }
  if(!newCS)
	  throw AipsError("Unable to create new coordsys");
  return newCS;
}

// Add a new default coordinate.  Only Tabular implemented presently.
bool
coordsys::addcoordinate(const bool direction, const bool spectral,
			const std::vector<std::string>& stokes,
			const long linear, const bool tabular)
{
	_setup(__func__);
    Vector<std::string> Stokes;
    if (stokes.size()==1) { // just a string
      int n = sepCommaEmptyToVectorStrings(Stokes, stokes[0]);
      if ( (n==1) && (Stokes[0] == "" || Stokes[0] == " ") ) {
	Stokes.resize(0);
      }
    } else {
      Stokes = toVectorString(stokes);
    }
    addCoordinate(*_csys, direction, spectral, Stokes, linear, tabular);
    return true;
}


std::string
coordsys::parentname()
{
  return _imageName;
}

bool
coordsys::setparentname(const std::string& imagename)
{
  _imageName = imagename;
  return true;
}

std::vector<long>
coordsys::axesmap(const bool toWorld)
{
	_setup(__func__);
  std::vector<long> rstat;
  try {
    Vector<long> map;
    if (toWorld) {
      map.resize(_csys->nPixelAxes());
      for (unsigned int i=0; i<_csys->nPixelAxes(); i++) {
	map(i) = _csys->pixelAxisToWorldAxis(i);
	//if (map(i) >= 0) map(i)  += 1;    // 1-rel
      }
    } else {
      map.resize(_csys->nWorldAxes());
      for (unsigned int i=0; i<_csys->nWorldAxes(); i++) {
	map(i) = _csys->worldAxisToPixelAxis(i);
	//if (map(i) >= 0) map(i)  += 1;    // 1-rel
      }
    }
    map.tovector(rstat);
  } catch (AipsError x) {
    *_log << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
  }
  return rstat;
}

std::vector<std::string>
coordsys::axiscoordinatetypes(const bool world)
{
  std::vector<std::string> rstat;
  try{
	  _setup(__func__);

    int coord;
    int axisInCoord;
    Vector<std::string> types;
    //
    if (world) {
      const unsigned int nAxes = _csys->nWorldAxes();
      types.resize(nAxes);
      for (unsigned int i=0; i<nAxes; i++) {
	_csys->findWorldAxis(coord, axisInCoord, i);
	if (coord>=0) {
	  types(i) = _csys->showType (coord);
	} else {
	  // This should never happen because we found the coordinate from
	  // a valid world axis
	  *_log << "World axis " << i
		  << " has been removed from the CoordinateSystem"
		  << LogIO::POST;
	}
      }
    } else {
      const unsigned int nAxes = _csys->nPixelAxes();
      types.resize(nAxes);
      for (unsigned int i=0; i<nAxes; i++) {
	_csys->findPixelAxis (coord, axisInCoord, i);
	if (coord>=0) {
	  types(i) = _csys->showType (coord);
	} else {
	  // This should never happen because we found the coordinate from
	  // a valid pixel axis
	  *_log << "Pixel axis " << i
		  << " has been removed from the CoordinateSystem"
		  << LogIO::POST;
	}
      }
    }
    //
    rstat = fromVectorString(types);

  } catch (AipsError x) {
    *_log << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
  }
  return rstat;
}

std::string
coordsys::conversiontype(const std::string& cordtype)
{
  return getconversiontype(cordtype);
}

std::vector<double>
coordsys::convert(const std::vector<double>& coordin,
		  const std::vector<bool>& absin,
		  const std::string& dopplerIn,
		  const std::vector<std::string>& unitsin,
		  const std::vector<bool>& absout,
		  const std::string& dopplerOut,
		  const std::vector<std::string>& unitsout,
		  const std::vector<long>& in_shape)
{
  std::vector<double> rstat;
  _setup(__func__);
  int n = naxes();

  Vector<double> coordIn(coordin);
  Vector<bool> absIn(absin);
  if (absIn.size()==1 && absIn[0]==true) {
    absIn.resize(n);
    for (int i = 0; i < n; i++) absIn[i]=true;
  }
  Vector<std::string> unitsIn = toVectorString(unitsin);
  if (unitsIn.size()==1 && unitsIn[0]=="Native") {
    unitsIn.resize(n);
    unitsIn = _csys->worldAxisUnits();
  }
  Vector<bool> absOut(absout);
  if (absOut.size()==1 && absOut[0]==true) {
    absOut.resize(n);
    for (int i = 0; i < n; i++) absOut[i]=true;
  }
  Vector<std::string> unitsOut = toVectorString(unitsout);
  if (unitsOut.size()==1 && unitsOut[0]=="Native") {
    unitsOut.resize(n);
    unitsOut = _csys->worldAxisUnits();
  }
  Vector<std::int64_t> shape(in_shape.begin(),in_shape.end());
  if (shape.size()==1 && shape[0]==-1) {
    shape.resize(0);
  }

  //
  casacore::MDoppler::Types dopIn, dopOut;
  if (!casacore::MDoppler::getType(dopIn, dopplerIn)) {
    *_log << "Illegal doppler" << LogIO::EXCEPTION;
  }
  if (!casacore::MDoppler::getType(dopOut, dopplerOut)) {
    *_log << "Illegal doppler" << LogIO::EXCEPTION;
  }
  //
  if (shape.nelements() == _csys->nPixelAxes()) {
    IPosition p(shape);
    _csys->setWorldMixRanges(p);
  }
  //
  Vector<double> coordOut;
  if (!_csys->convert(coordOut, coordIn, absIn, unitsIn,
			    dopIn, absOut, unitsOut, dopOut,
			    0.0, 0.0)) {
    *_log << _csys->errorMessage() << LogIO::EXCEPTION;
  }
  coordOut.tovector(rstat);
  return rstat;
}

record* coordsys::convertdirection(const std::string& frame) {
	try {
		_setup(__func__);
		if (! _csys->hasDirectionCoordinate()) {
			throw AipsError("The coordinate system does not have a direction coordinate.");
		}
		std::string myframe(frame);
		casacore::ToUpperCaseInPlace(myframe);
		casacore::MDirection::Types tp;

		if (! casacore::MDirection::getType(tp, myframe)) {
			throw AipsError("Unknown frame specifier " + frame);
		}
		const DirectionCoordinate& dc = _csys->directionCoordinate();
		casacore::Quantity angle;
		DirectionCoordinate converted = dc.convert(angle, tp);
		int dcNumber = _csys->directionCoordinateNumber();
		_csys->replaceCoordinate(converted, dcNumber);
		return fromRecord(QuantumHolder(angle).toRecord());

	}
	catch (const AipsError& x) {
		*_log << "Error occurred: " << x.getMesg() << LogIO::SEVERE;
		RETHROW(x);
	}

}

::casac::variant*
coordsys::convertmany(const ::casac::variant& coordin,
		      const std::vector<bool>& absin,
		      const std::string& dopplerIn,
		      const std::vector<std::string>& unitsin,
		      const std::vector<bool>& absout,
		      const std::string& dopplerOut,
		      const std::vector<std::string>& unitsout,
		      const std::vector<long>& in_shape)
{
  ::casac::variant *rstat = 0;
  _setup(__func__);
  int n = naxes();
  // form Array<Double> coordIn
  Vector<std::int64_t> coord_shape(coordin.arrayshape());
  std::vector<double> coord_vec = coordin.toDoubleVec();
  Array<double> coordIn;
  coordIn.resize(IPosition(coord_shape));
  int i = 0;
  for (Array<double>::iterator iter = coordIn.begin();
       iter != coordIn.end(); iter++) {
    *iter = coord_vec[i++];
  }

  Vector<bool> absIn(absin);
  if (absIn.size()==1 && absIn[0]==true) {
    absIn.resize(n);
    for (int i = 0; i < n; i++) absIn[i]=true;
  }

  Vector<std::string> unitsIn = toVectorString(unitsin);
  if (unitsIn.size()==1 && unitsIn[0]=="Native") {
    unitsIn.resize(n);
    unitsIn = _csys->worldAxisUnits();
  }

  Vector<bool> absOut(absout);
  if (absOut.size()==1 && absOut[0]==true) {
    absOut.resize(n);
    for (int i = 0; i < n; i++) absOut[i]=true;
  }

  Vector<std::string> unitsOut = toVectorString(unitsout);
  if (unitsOut.size()==1 && unitsOut[0]=="Native") {
    unitsOut.resize(n);
    unitsOut = _csys->worldAxisUnits();
  }

  Vector<std::int64_t> shape(in_shape);
  if (shape.size()==1 && shape[0]==-1) {
    shape.resize(0);
  }

  //
  casacore::MDoppler::Types dopIn, dopOut;
  if (!casacore::MDoppler::getType(dopIn, dopplerIn)) {
    *_log << "Illegal doppler" << LogIO::EXCEPTION;
  }
  if (!casacore::MDoppler::getType(dopOut, dopplerOut)) {
    *_log << "Illegal doppler" << LogIO::EXCEPTION;
  }
  //
  if (shape.nelements() == _csys->nPixelAxes()) {
    IPosition p(shape);
    _csys->setWorldMixRanges(p);
  }
  //
  AlwaysAssert(coordIn.shape().nelements()==2, AipsError);
  Matrix<double> coordsOut;
  Matrix<double> coordsIn(coordIn);
  if (!_csys->convert(coordsOut, coordsIn, absIn, unitsIn,
			    dopIn, absOut, unitsOut, dopOut, 0.0, 0.0)) {
    *_log << _csys->errorMessage() << LogIO::EXCEPTION;
  }
  Array<double> coordOut(coordsOut.copy());

  // put Array<Double> coordsOut into ::casac::variant
  std::vector<ssize_t> out_shape(coordsOut.shape().begin(),coordsOut.shape().end());
  std::vector<double> rtnVec;
  coordsOut.tovector(rtnVec);
  rstat = new ::casac::variant(rtnVec, out_shape);

  return rstat;
}

std::vector<std::string>
coordsys::coordinatetype(const long which)
{
  std::vector<std::string> rstat;
  _setup(__func__);

  const int n = _csys->nCoordinates();

  if (n==0) {
    *_log << "This CoordinateSystem is empty" << LogIO::EXCEPTION;
  }
  //
  Vector<std::string> types;
  int which2 = which;
  if (which2<0) {
    types.resize(n);
    for (int i=0; i<n; i++) types(i) = _csys->showType(i);
  } else {
    if (which2 < 0 || which2+1 > n) {
      std::ostringstream oss;
      oss << "There are only " << n << " coordinates available";
      *_log << oss.str() << LogIO::EXCEPTION;
    }
    types.resize(1);
    types(0) = _csys->showType(which2);
  }
  rstat = fromVectorString(types);
  return rstat;
}

::casac::coordsys *
coordsys::copy()
{
  ::casac::coordsys *rstat = 0;
  _setup(__func__);
  Record rec;
  if (!_csys->save(rec,"CoordinateSystem")) {
    *_log << "Could not convert to record because "
            << _csys->errorMessage() << LogIO::EXCEPTION;
  }
  rec.define(RecordFieldId("parentName"), _imageName);

  CoordinateSystem *pCS = CoordinateSystem::restore(rec,"CoordinateSystem");
  if (!pCS) {
    *_log << "Failed to create a CoordinateSystem" << LogIO::EXCEPTION;
  }
  if (rec.isDefined("parentName")) {
    _imageName = rec.asString("parentName");
  }

  rstat = new ::casac::coordsys(pCS);
  if(!rstat)
	  throw AipsError("Unable to create new coordsys");
  return rstat;
}

bool
coordsys::done()
{
	_csys.reset( );
	_log.reset( );
	_imageName = "";
	return true;
}

::casac::record *
coordsys::epoch()
{
  ::casac::record *rstat = 0;
  _setup(__func__);
  const ObsInfo& obsInfo = _csys->obsInfo();
  MEpoch epoch = obsInfo.obsDate();

  std::string error;
  Record outRec;
  if (!MeasureHolder(epoch).toRecord(error,outRec)) {
    *_log << LogIO::SEVERE << error << LogIO::POST;
  } else {
    rstat = fromRecord(outRec);
  }
  return rstat;
}

long coordsys::findaxisbyname(const std::string& name, bool allowfriendlynames) {
	try {
		_setup(__func__);
		Vector<std::string> names(1, name);
		return _csys->getWorldAxesOrder(names, false, allowfriendlynames)[0];
	}
	catch (const AipsError& x) {
		*_log << LogIO::SEVERE << "Error: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

record* coordsys::findaxis(
	bool isWorld, long axis
) {
	try {
		_setup(__func__);
		ThrowIf(
			axis < 0,
			"Value of axis cannot be negative"
		);
		int coordinate, axisInCoordinate;
		if (isWorld) {
			_csys->findWorldAxis(coordinate, axisInCoordinate, axis);
		}
		else {
			_csys->findPixelAxis(coordinate, axisInCoordinate, axis);
		}

		std::unique_ptr<record> out(new record());
		(*out)["coordinate"] = (long) coordinate;
		(*out)["axisincoordinate"] = (long) axisInCoordinate;
		return out.release();
	}
	catch (const AipsError& x) {
		*_log << LogIO::SEVERE << "Error: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

record* coordsys::findcoordinate(
	const std::string& coordType, long which
) {
	try {
		_setup(__func__);
		const Coordinate::Type type = stringToType(coordType);
		Record rec;
		if (which < 0) {
			which = 0;
		}
		int count = -1;
		int after = -1;
		while (true) {
			int c = _csys->findCoordinate(type, after);
			if(c < 0) {
				rec.define("world", Vector<int>(0));
				rec.define("pixel", Vector<int>(0));
				rec.define("return", false);
				return fromRecord(rec);
			}
			count++;
			if (count == which) {
				rec.define("world", _csys->worldAxes(c));
				rec.define("pixel", _csys->pixelAxes(c));
				rec.define("return", true);
				return fromRecord(rec);
			}
			after = c;
		}
	}
	catch (const AipsError& x) {
		*_log << LogIO::SEVERE << "Error: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

std::vector<double>
coordsys::frequencytofrequency(const std::vector<double>& value,
			       const std::string& frqUnit,
			       const ::casac::variant& q_velocity)
{
  std::vector<double> rstat;
  _setup(__func__);
  Vector<double> frequency(value);
  std::string freqUnit(frqUnit);
  if (freqUnit=="") {
    int ic = _csys->findCoordinate(Coordinate::SPECTRAL, -1);
    if (ic >= 0) {
      freqUnit = (_csys->spectralCoordinate(ic)).worldAxisUnits()[0];
    }
  }
  Quantum<double> velocity = casaQuantity(q_velocity);

  casacore::MDoppler dop (velocity, casacore::MDoppler::RADIO); // Doppler type does not make a difference here
  Quantum<Vector<double> > tmp(frequency, Unit(freqUnit));
  (dop.shiftFrequency(tmp).getValue()).tovector(rstat);

  return rstat;
}

std::vector<double>
coordsys::frequencytovelocity(const std::vector<double>& value,
			      const std::string& frqUnit,
			      const std::string& doppler,
			      const std::string& velUnit)
{
  std::vector<double> rstat;

  	  _setup(__func__);
  Vector<double> frequency(value);
  std::string freqUnit(frqUnit);
  if (freqUnit=="") {
    int ic = _csys->findCoordinate(Coordinate::SPECTRAL, -1);
    if (ic >= 0) {
      freqUnit = (_csys->spectralCoordinate(ic)).worldAxisUnits()[0];
    }
  }

  //
  int after = -1;
  int c = _csys->findCoordinate(Coordinate::SPECTRAL, after);
  if (c < 0) {
    *_log << "There is no spectral coordinate in this CoordinateSystem"
	    << LogIO::EXCEPTION;
  }

  // Get SpectralCoordinate
  const SpectralCoordinate& sc0 = _csys->spectralCoordinate(c);
  SpectralCoordinate sc(sc0);
  Vector<std::string> units(sc.worldAxisUnits().copy());
  units(0) = freqUnit;
  if (!sc.setWorldAxisUnits(units)) {
    *_log << "Failed to set frequency units of " << freqUnit << " because "
	    << sc.errorMessage() << LogIO::EXCEPTION;
  }

  // Convert velocity type to enum
  casacore::MDoppler::Types dopplerType;
  if (!casacore::MDoppler::getType(dopplerType, doppler)) {
    *_log << LogIO::WARN << "Illegal velocity doppler, using RADIO"
	    << LogIO::POST;
    dopplerType = casacore::MDoppler::RADIO;
  }

  // Convert to velocity
  sc.setVelocity (velUnit, dopplerType);
  Vector<double> velocity;
  if (!sc.frequencyToVelocity (velocity, frequency)) {
    *_log << LogIO::SEVERE
	  << "Conversion to velocity failed: " << sc.errorMessage() << endl
	  << "Restfrequency is: " << sc.restFrequency() << " Hz" 
	  << LogIO::POST;
  }
  velocity.tovector(rstat);
  return rstat;
}

bool
coordsys::fromrecord(const ::casac::record& csys_record)
{
  try {
	  _setup(__func__);
    //    for(::casac::rec_map::const_iterator rec_it = csys_record.begin();
    //	rec_it != csys_record.end(); rec_it++){
    //      std::cerr << (*rec_it).first <<  " " << std::endl;
    //    }
    std::unique_ptr<Record> csysRecord(toRecord(csys_record));
    CoordinateSystem* pCS = CoordinateSystem::restore(*csysRecord, "");
    ThrowIf(
    	! pCS,
    	"Failed to create a CoordinateSystem from this record"
    );
    _csys = std::unique_ptr<casacore::CoordinateSystem>(pCS);
    if (csysRecord->isDefined("parentName")) {
      _imageName = csysRecord->asString("parentName");
    }
    return true;
  } catch (const AipsError& x) {
    *_log << LogIO::SEVERE << "exceptions reported: " << x.getMesg()
	    << LogIO::POST;
    RETHROW(x);
  }
}

::casac::record*
coordsys::increment(const std::string& format, const std::string& coordtype)
{
  ::casac::record* rstat = 0;

  try {
	  _setup(__func__);
    std::string type(coordtype);
    Vector<double> incr;
    int c = -1;
    if (type.empty()) {
      incr = _csys->increment();
    } else {
      Coordinate::Type cType = stringToType(type);
      int after = -1;
      c = _csys->findCoordinate(cType, after);
      if (c<0) {
	*_log << LogIO::SEVERE << "A coordinate of type " << coordtype
		<< " does not exist"	    << LogIO::EXCEPTION;
      }
      incr = (_csys->coordinate(c)).increment();
    }
    //
    bool isAbsolute = false;
    bool showAsAbsolute = false;
    Record rec = worldVectorToRecord (incr, c, format, isAbsolute,
				      showAsAbsolute);
    rec.define("pw_type", "world");
    rec.define("ar_type", "absolute");
    //
    rstat = fromRecord(rec);
  } catch (AipsError x) {
    *_log << LogOrigin("coordsys", "increment");
    *_log << LogIO::SEVERE << "exceptions reported: "
	    << x.getMesg() << LogIO::POST;
  }
  return rstat;
}

::casac::variant*
coordsys::lineartransform(const std::string& cordtype)
{
  ::casac::variant *rstat = 0;
  _setup(__func__);
  std::string type(cordtype);
  Array<double> ltarray;
  //
  if (type.empty()) {
    *_log << "You must specify the coordinate type" << LogIO::EXCEPTION;
  }
  //
  Coordinate::Type cType = stringToType(type);
  int after = -1;
  int c = _csys->findCoordinate(cType, after);
  ltarray = _csys->coordinate(c).linearTransform();

  std::vector<ssize_t> v_shape(ltarray.shape().begin(),ltarray.shape().end());
  std::vector<double> v_ltarray;
  ltarray.tovector(v_ltarray);
  rstat = new ::casac::variant(v_ltarray, v_shape);
  return rstat;
}

std::vector<std::string>
coordsys::names(const std::string& coordtype)
{
  std::vector<std::string> rstat;

  _setup(__func__);
  Vector<std::string> out = _csys->worldAxisNames();
  if (coordtype=="") {
    rstat = fromVectorString(out);
  } else {
    const Coordinate::Type type = stringToType(coordtype);
    int c = _csys->findCoordinate(type, -1);
    if (c < 0) {
      *_log << LogIO::WARN << "A coordinate of type "
	      << type << " does not exists" << LogIO::POST;
    } else {
      Vector<int> worldAxes = _csys->worldAxes(c);
      rstat.resize(1);
      rstat[0] = out[worldAxes[0]];
    }
  }
  return rstat;
}

long
coordsys::naxes(const bool world)
{

	_setup(__func__);
  if (world) {
    return _csys->nWorldAxes();
  } else {
    return _csys->nPixelAxes();
  }
}

long
coordsys::ncoordinates()
{
  int rstat(0);
  _setup(__func__);
  rstat = _csys->nCoordinates();
  return rstat;
}

std::string
coordsys::observer()
{
  _setup(__func__);
  return _csys->obsInfo().observer();
}

::casac::record*
coordsys::projection(const std::string& cordtype)
{
  ::casac::record *rstat = 0;
  _setup(__func__);
  std::string name(cordtype);

  // Exception if type not found
  int c = findCoordinate (Coordinate::DIRECTION, true);
  //
  Record rec;
  const DirectionCoordinate& dc = _csys->directionCoordinate(c);
  const Projection proj = dc.projection();
  //
  if (name.empty()) {
    // Return actual projection
    rec.define("type", proj.name());
    rec.define("parameters", proj.parameters());
  } else {
    // Return number of parameters needed for given projection
    std::string name2 = upcase(name);
    std::string name3(name2.substr(0, 3));
    //
    // Return all types
    if (name3==std::string("ALL")) {
      const int nProj = Projection::N_PROJ;
      Vector<std::string> types(nProj);
      for (int i=0; i<nProj; i++) {
	Projection::Type type = static_cast<Projection::Type>(i);
	types(i) = Projection::name(type);
      }
      rec.define("types", types);
      //rec.define("all", true);
    } else {
      Projection::Type type = Projection::type(name3);
      // Throws exception for unknown type
      const int nP = Projection::nParameters(type);
      rec.define("nparameters", nP);
    }
  }
  //
  rstat = fromRecord(rec);
  return rstat;
}

std::vector<std::string>
coordsys::referencecode(const std::string& cordtype, const bool list)
{
  std::vector<std::string> rstat;
  _setup(__func__);
  std::string coordinateType(cordtype);

  if ((coordinateType != "") && (list==true)) {
    casacore::ToUpperCaseInPlace(coordinateType);
    if (casacore::RegexMatches(coordinateType, Regex("DI"), -2)) {
      int nall, nex;
      const unsigned int *typ;
      const std::string *tall = casacore::MDirection::allMyTypes(nall, nex, typ);
      //      Vector<String> tcod(nall-nex);
      //      Vector<String> text(nex);
      rstat.resize(nall);
      for (int i=0; i<nall; i++) {
	rstat[i]=tall[i];
	//if (i<nall-nex) tcod(i) = tall[i];
	//else text(i-nall+nex) = tall[i];
      };
      //return fromVectorString(tcod);
      return rstat;
    } else if (casacore::RegexMatches(coordinateType, Regex("SP"), -2)) {
      int nall, nex;
      const unsigned int *typ;
      const std::string *tall = MFrequency::allMyTypes(nall, nex, typ);
      //      Vector<String> tcod(nall-nex);
      //      Vector<String> text(nex);
      rstat.resize(nall);
      for (int i=0; i<nall; i++) {
	rstat[i]=tall[i];
	//if (i<nall-nex) tcod(i) = tall[i];
	//else text(i-nall+nex) = tall[i];
      }
      //return fromVectorString(tcod);
      return rstat;
    } else {
      cerr << "Match failed" << endl;
      return rstat;
    }
  }

  const unsigned int nCoords = _csys->nCoordinates();
  Vector<std::string> codes;
  int iStart, iEnd;
  if (coordinateType.empty()) {
    iStart = 0;
    iEnd  = nCoords-1;
  } else {
    const Coordinate::Type type = stringToType(coordinateType);
    // Exception if type not found
    if (type==Coordinate::DIRECTION) {
      iStart = findCoordinate (Coordinate::DIRECTION, true);
    } else if (type==Coordinate::SPECTRAL) {
      iStart = findCoordinate (Coordinate::SPECTRAL, true);
    } else {
      iStart = -1;
    }
    iEnd = iStart;
  }
  //
  if (iStart==-1) {
    codes.resize(1);
    codes(0) = std::string("");
  } else {
    codes.resize(iEnd-iStart+1);
    for (int i=iStart,j=0; i<iEnd+1; i++,j++) {
      Coordinate::Type type = _csys->type(i);
      if (type==Coordinate::DIRECTION) {
	const DirectionCoordinate& dc = _csys->directionCoordinate(i);
	casacore::MDirection::Types dt = dc.directionType();
	codes(j) = casacore::MDirection::showType (dt);
      } else if (type==Coordinate::SPECTRAL) {
	const SpectralCoordinate& sc = _csys->spectralCoordinate(i);
	MFrequency::Types ft = sc.frequencySystem();
	codes(j) = MFrequency::showType (ft);
      } else {
	codes(j) = std::string("");
      }
    }
  }
  rstat = fromVectorString(codes);

  return rstat;
}

::casac::record*
coordsys::referencepixel(const std::string& cordtype)
{
  ::casac::record* rstat = 0;

  try {
	  _setup(__func__);
    Vector<double> crpix = _csys->referencePixel();
    Vector<double> numeric;
    if (cordtype == "") {
      numeric = crpix;
    } else {
      const Coordinate::Type type = stringToType(std::string(cordtype));
      int c = _csys->findCoordinate(type, -1);
      if (c<0) {
        *_log << LogIO::WARN
                << "A coordinate of type " << cordtype << " does not exist"
                << LogIO::POST;
        return rstat;
      } else {
        Vector<int> pixelAxes = _csys->pixelAxes(c);
        numeric.resize(pixelAxes.nelements());
        for (unsigned int i=0; i<pixelAxes.nelements(); i++)
          numeric[i] = crpix(pixelAxes[i]);
      }
    }
    Record rec;
    rec.define("numeric",numeric);
    rec.define("pw_type","pixel");
    rec.define("ar_type","absolute");
    rstat = fromRecord(rec);

  } catch (const AipsError& x) {
     *_log << LogIO::SEVERE << "exceptions reported: " << x.getMesg() << LogIO::POST;
  }
  return rstat;
}

::casac::record*
coordsys::referencevalue(const std::string& format,
			 const std::string& type)
{
  ::casac::record* rstat = 0;

  _setup(__func__);
  //
  Vector<double> refVal;
  int c = -1;
  if (type.empty()) {
    refVal = _csys->referenceValue();
  } else {
    Coordinate::Type cType = stringToType(type);
    int after = -1;
    c = _csys->findCoordinate(cType, after);
    refVal = _csys->coordinate(c).referenceValue();
  }
  //
  bool isAbsolute = true;
  bool showAsAbsolute = true;
  Record rec =
    worldVectorToRecord (refVal, c, format, isAbsolute, showAsAbsolute);
  //
  rec.define("pw_type", "world");
  rec.define("ar_type", "absolute");
  rstat = fromRecord(rec);
  return rstat;
}

bool
coordsys::reorder(const std::vector<long>& order)
{
  bool rstat(false);

  _setup(__func__);
  //
  // This is pretty dody - if the axes have been reordered this
  // is all rubbish
  //
  Vector<int> order2(order);
  //
  const unsigned int nCoord = _csys->nCoordinates();
  if (order2.nelements() != nCoord) {
    *_log << "order vector must be of length " << nCoord << LogIO::EXCEPTION;
  }
  //
  CoordinateSystem cSys;
  cSys.setObsInfo(_csys->obsInfo());
  for (unsigned int i=0; i<nCoord; i++) {
    cSys.addCoordinate(_csys->coordinate(order2(i)));
  }
  *_csys = cSys;
  rstat = true;
  return rstat;
}

bool
coordsys::replace(const ::casac::record& csys, const long in,
		  const long out)
{
  bool rstat(false);
  _setup(__func__);

  std::unique_ptr<Record> tmp(toRecord(csys));

  //
  CoordinateSystem* pCS = CoordinateSystem::restore(*tmp, "");
  if (!pCS) {
    *_log << "The supplied CoordinateSYstem is illegal" << LogIO::EXCEPTION;
  }
  //
  int inIdx = in;
  if (inIdx<int(0) || inIdx>int(pCS->nCoordinates()-1)) {
    *_log << "Illegal index " << in << " for input coordinate" << LogIO::EXCEPTION;
  }
  int outIdx = out;
  if (outIdx<int(0) || outIdx>int(_csys->nCoordinates()-1)) {
    *_log << "Illegal index " << out << " for output coordinate" << LogIO::EXCEPTION;
  }

  // We could implement this case by building a new CS from scratch, but any
  // axis reordering would be lost (unlikely to be common)
  if (pCS->coordinate(inIdx).nWorldAxes() !=
      _csys->coordinate(outIdx).nWorldAxes()) {
    *_log << "Coordinates must have the same number of axes"
	    << LogIO::EXCEPTION;
  }
  //
  const Coordinate& newCoord = pCS->coordinate (inIdx);
  bool ok = _csys->replaceCoordinate (newCoord, outIdx);
  if (!ok) {
    *_log << LogIO::WARN << "Replacement incurred warning" << LogIO::POST;
    ok = true;
  }
  rstat = ok;
  delete pCS;
  pCS = 0;

  return rstat;
}

::casac::record *
coordsys::restfrequency()
{
  ::casac::record * rstat=0;

  _setup(__func__);
  // Exception if type not found
  int c = findCoordinate (Coordinate::SPECTRAL, true);
  //
  const SpectralCoordinate& sc = _csys->spectralCoordinate(c);
  //
  const Vector<double> rfs = sc.restFrequencies();
  double rf = sc.restFrequency();
  Vector<double> rfs2(rfs.nelements());
  rfs2(0) = rf;
  unsigned int j = 1;
  for (unsigned int i=0; i<rfs.nelements(); i++) {
    if (!::near(rfs(i), rf)) {
      rfs2(j) = rfs(i);
      j++;
    }
  }
  //
  Quantum<Vector<double> > q(rfs2, sc.worldAxisUnits()(0));
  std::string error;
  casacore::Record R;
  if (QuantumHolder(q).toRecord(error, R)) {
    rstat = fromRecord(R);
  } else {
    *_log << LogIO::SEVERE << "Could not convert quantity to record."
	    << error << LogIO::POST;
  }
  return rstat;
}

bool
coordsys::setconversiontype(const std::string& direction,
			    const std::string& spectral)
{
	_setup(__func__);
  //
  std::string errorMsg;
  if (!direction.empty()) {
    if (!CoordinateUtil::setDirectionConversion (errorMsg,
						 *_csys, direction)) {
      *_log
	<< "Failed to set the new DirectionCoordinate reference frame because "
	<< errorMsg << LogIO::EXCEPTION;
    }
  }
  //
  if (!spectral.empty()) {
    if (!_csys->setSpectralConversion (errorMsg,
						spectral)) {
      *_log
	<< "Failed to set the new SpectralCoordinate reference frame because "
	<< errorMsg << LogIO::EXCEPTION;
    }
  }
  //
  return true;
}

std::string
coordsys::getconversiontype(const std::string& type,const bool showconversion)
{

	_setup(__func__);
  // 
  Coordinate::Type cType = stringToType(type);
  if (cType==Coordinate::DIRECTION) {
    int after = -1;
    int c = _csys->findCoordinate(Coordinate::DIRECTION, after);
    if (c >= 0) {
      const DirectionCoordinate& dCoord = _csys->directionCoordinate(c);
      casacore::MDirection::Types type=dCoord.directionType(showconversion);
	//dCoord.getReferenceConversion(type);
      return casacore::MDirection::showType(type);
    }
  } else if (cType==Coordinate::SPECTRAL) {
    int after = -1;
    int c = _csys->findCoordinate(Coordinate::SPECTRAL, after);
    if (c >= 0) {
      const SpectralCoordinate& sCoord = _csys->spectralCoordinate(c);
      MFrequency::Types type=sCoord.frequencySystem(showconversion);
      //MEpoch epoch;
      //casacore::MDirection direction;
      //casacore::MPosition position;
      //sCoord.getReferenceConversion(type, epoch, position, direction);
      return MFrequency::showType(type);
    }
  }
  //
  return std::string("");
}

bool
coordsys::setdirection(const std::string& in_ref,
		       const std::string& in_projName,
		       const std::vector<double>& projpar,
		       const std::vector<double>& refpix,
		       const ::casac::variant& iv_refval,
		       const ::casac::variant& iv_incr,
		       const ::casac::variant& iv_xform,
		       const ::casac::variant& iv_poles)
{
  bool rstat(false);

  _setup(__func__);
  //
  // Bail out if coordinate not found
  int ic = findCoordinate (Coordinate::DIRECTION, true);
  if (ic < 0) {
    *_log << LogIO::WARN << "Cannot generate default values"
	    << LogIO::POST;
    return false;
  }

  const DirectionCoordinate oldDC = _csys->directionCoordinate(ic);
  const Vector<std::string>& oldUnits = oldDC.worldAxisUnits();

  std::string ref(in_ref);
  if (ref=="") {
    casacore::MDirection::Types dt = oldDC.directionType();
    ref = casacore::MDirection::showType (dt);
  }

  std::string projName(in_projName);
  if (projName=="") {
    const Projection proj = oldDC.projection();
    projName = proj.name();
  }

  Vector<double> projPar(projpar);
  if (projPar.size()==1 && projPar[0]==-1) {
    const Projection proj = oldDC.projection();
    Vector<double> tmp = proj.parameters();
    projPar.resize(tmp.size());
    for (unsigned int i=0; i< tmp.size(); i++) {
      projPar[i] = tmp[i];
    }
  }

  Vector<double> refPix(refpix);
  if (refPix.size()==1 && refPix[0]==-1) {
    Vector<int> pixelAxes = _csys->pixelAxes(ic);
    refPix.resize(pixelAxes.size());
    for (unsigned int i=0; i<pixelAxes.size(); i++) {
      refPix[i] = pixelAxes[i];
    }
  }

  ::casac::variant *pv_refval = 0;
  if (unset(iv_refval)) {
    ::casac::record r_refval = *referencevalue("q","direction");
    pv_refval = new ::casac::variant(r_refval);
  } else {
    pv_refval = new ::casac::variant(iv_refval);
  }
  bool isWorld(true);  bool isAbs(true);  bool first(true);
  Record *refvalRec = coordinateValueToRecord(*pv_refval, isWorld, isAbs, first);
  delete pv_refval;

  ::casac::variant *pv_incr = 0;
  if (unset(iv_incr)) {
    ::casac::record r_incr = *increment("q","direction");
    pv_incr = new ::casac::variant(r_incr);
  } else {
    pv_incr = new ::casac::variant(iv_incr);
  }
  Record *incrRec = coordinateValueToRecord(*pv_incr, isWorld, isAbs, first);
  delete pv_incr;

  Vector<casacore::Quantity> poleQ(2);
  if (unset(iv_poles)) {
    // Seems to allow the right increment with 180 and 0
    poleQ(0)=casacore::Quantity(180.0, "deg");
    poleQ(1)=casacore::Quantity(0.0,"deg");
    
  } else {
    if(!toCasaVectorQuantity(iv_poles, poleQ) || (poleQ.nelements() !=2)){
      throw(AipsError("pole parameter is not understood"));
      
    }
    
  }
  //Record *polesRec = coordinateValueToRecord(*pv_poles, isWorld, isAbs, first);

  Matrix<double> xform(2,2);
  if (unset(iv_xform)) {
    xform(0,0) = 1.0; xform(0,1) = 0.0;
    xform(1,0) = 0.0; xform(1,1) = 1.0;
  } else {
    if (iv_xform.type() == ::casac::variant::DOUBLEVEC) {
      Vector<std::int64_t> shape(iv_xform.arrayshape());
      std::vector<double> xformVec = iv_xform.getDoubleVec();
      xform.resize(IPosition(shape));
      int i = 0;
      for (Array<double>::iterator iter = xform.begin();
	   iter!=xform.end(); iter++) {
	*iter = xformVec[i++];
      }
    } else {
      *_log << LogIO::WARN << "xform paramater invalid"
	      << LogIO::POST;
      return false;
    }
  }

  // Reference Code
  std::string ref2 = ref;
  casacore::ToUpperCaseInPlace(ref2);
  casacore::MDirection::Types refType;
  if (!casacore::MDirection::getType(refType, ref2)) {
    *_log << "Invalid direction code '" << ref
       << "' given. Allowed are : " << endl;
    for (unsigned int i=0; i<casacore::MDirection::N_Types; i++)
      *_log << "  " << casacore::MDirection::showType(i) << endl;
    *_log << LogIO::EXCEPTION;
  }

  // Projection
  Projection proj(Projection::type(projName), projPar);

  // Reference Value.  Value comes back from recordToWorld in native
  // units of itsCSys for this Coordinate.
  std::string dummyType;
  Vector<double> refval;
  //  Record *refvalRec = toRecord(r_refval);
  recordToWorldVector(refval, dummyType, ic, *refvalRec);
  trim(refval, oldDC.referenceValue());

  // Increment
  std::string dummyType2;
  Vector<double> incr;
  //  Record *incrRec = toRecord(r_incr);
  recordToWorldVector(incr, dummyType2, ic, *incrRec);
  trim(incr, oldDC.increment());

  // Poles
  /* String dummyType3;
  Vector<Double> poles;
  //  Record *polesRec = toRecord(r_poles);
  recordToWorldVector(poles, dummyType3, ic, *polesRec);
  Vector<Double> xx(2);
  xx = 999.0;
  trim(poles, xx);
  */

  //

  Matrix<double> xform2(xform);
  DirectionCoordinate newDC(refType, proj,
			    Quantum<double>(refval[0], oldUnits[0]),
			    Quantum<double>(refval[1], oldUnits[1]),
			    Quantum<double>(incr[0], oldUnits[0]),
			    Quantum<double>(incr[1], oldUnits[1]),
			    //xform2, refPix[0]-1.0, refPix[1]-1.0,
			    xform2, refPix[0], refPix[1],
			    poleQ(0), poleQ(1));
			    // Quantum<Double>(poles[0], oldUnits[0]),
			    //Quantum<Double>(poles[1], oldUnits[1]));
  //
  _csys->replaceCoordinate(newDC, ic);
  delete refvalRec;
  delete incrRec;
  //delete polesRec;
  rstat = true;
  return rstat;
}

bool
coordsys::setepoch(const ::casac::record& value)
{
  bool rstat(false);

  _setup(__func__);
  std::string error;
  MeasureHolder in;
  std::unique_ptr<Record> inrec(toRecord(value));
  if (!in.fromRecord(error, *inrec)) {
    error += std::string("Non-measure type value in measure conversion\n");
    *_log << LogIO::SEVERE << error << LogIO::POST;
    return rstat;
  }
  if (!in.isMeasure()) {
    *_log << LogIO::SEVERE << "value is not a measure" << LogIO::POST;
    return rstat;
  }
  if (in.isMEpoch()) {
    MEpoch epoch(in.asMEpoch());
    //
    ObsInfo obsInfo = _csys->obsInfo();
    obsInfo.setObsDate(epoch);
    _csys->setObsInfo(obsInfo);
    rstat = true;
  } else {
    *_log << LogIO::SEVERE
	    << "Record value does not contain an Epoch measure."
	    << LogIO::POST;
  }
  return rstat;
}


void coordsys::setcoordsys(casacore::CoordinateSystem &acsys) {*_csys = acsys;}

bool
coordsys::setincrement(const ::casac::variant& value,
		       const std::string& coordinateType)
{
  bool rstat(false);
  _setup(__func__);
  /*
 // Kumar's version
 casacore::Vector<casacore::Quantity> values;
 toCasaVectorQuantity(value, values);
 String dummyType;
 Int c;
 Vector<Double> world;
 Record *rec = 0;
 //Keeping the record compatibility with the output of increment..
 // Can go away when increment return quantas/measures or vector  of them
 Bool inputIsRec=false;
 if(value.type()== ::casac::variant::RECORD){
   inputIsRec=true;
   ::casac::variant localVar(value); //value  is const
   rec=toRecord(localVar.asRecord());
 }
 else{
////This is the only extra piece of code needed
   Vector<String> wunits = _csys->worldAxisUnits();
   world.resize(values.nelements());
   for (uInt k=0; k < world.nelements(); ++k){
     world[k]=values[k].getValue(wunits[k]);
   }
 }
 //
 if (coordinateType.empty()) {
   //Record compatibility====
   if(inputIsRec){
     c = -1;
     recordToWorldVector(world, dummyType, c, *rec);
   }
   //============
   trim(world, _csys->increment());
   if (!_csys->setIncrement(world)) {
     *_log << _csys->errorMessage() << LogIO::EXCEPTION;
   } else {
     rstat = true;
   }
 } else {
   const Coordinate::Type type = stringToType (coordinateType);
   Int c = findCoordinate (type, true);
   //Record compatibility
   if(inputIsRec){
     recordToWorldVector(world, dummyType, c, *rec);
   }
   //=============
   trim(world, _csys->coordinate(c).referenceValue());
   //
   Vector<Double> incAll(_csys->increment().copy());
   copyWorldAxes(incAll, world, c);
   //
   if (!_csys->setIncrement(incAll)) {
     *_log << _csys->errorMessage() << LogIO::EXCEPTION;
   } else {
     rstat = true;
   }
 }
 if(inputIsRec)
   delete rec;
 return rstat;
  End of Kumar's version */

  //
  Record *rec = 0;

  // Check that value is in world coordinates
  bool isWorld;
  bool shouldBeWorld(true);
  bool verbose(false);
  ::casac::variant tmpv(value);
  // isWorld := its.isValueWorld (value, shouldBeWorld=T, verbose=F);
  int rtn = isValueWorld(tmpv, shouldBeWorld, verbose);
  // if (is_fail(isWorld)) fail;
  if (rtn == -1) {
    *_log << LogIO::SEVERE
	    << "Should be world value in coordsys.isValueWorld" << LogIO::POST;
    return rstat;
  } else {
    isWorld = (bool)rtn;
  }

  // Check that value is in absolute coordinates
  bool shouldBeAbs(true);
  // if (is_fail(its.checkAbsRel (value=value, shouldBeAbs=T))) fail;
  bool rtn2 = checkAbsRel(tmpv, shouldBeAbs);
  if (!rtn2) {
    *_log << LogIO::SEVERE
	    << "Should be abs value in coordsys.checkAbsRel" << LogIO::POST;
    return rstat;
  }

  // Convert value to a Record
  bool isAbs(true);
  bool first(true);
  // its.setincrementRec.value :=
  //   its.coordinateValueToRecord (value=value, isWorld=isWorld,
  //                                isAbs=T, first=T);
  rec = coordinateValueToRecord(value, isWorld, isAbs, first);
  // if (is_fail(its.setincrementRec.value)) fail;
  if (!rec) {
    *_log << LogIO::SEVERE
	    << "Conversion of value to Record failed in coordinateValueToRecord"
	    << LogIO::POST;
    return rstat;
  }

  // return defaultservers.run(its.agent, its.setincrementRec, F);
  std::string dummyType;
  int c;
  Vector<double> world;
  //
  if (coordinateType.empty()) {
    c = -1;
    recordToWorldVector(world, dummyType, c, *rec);
    trim(world, _csys->increment());
    if (!_csys->setIncrement(world)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    } else {
      rstat = true;
    }
  } else {
    const Coordinate::Type type = stringToType (coordinateType);
    int c = findCoordinate (type, true);
    recordToWorldVector(world, dummyType, c, *rec);
    trim(world, _csys->coordinate(c).referenceValue());
    //
    Vector<double> incAll(_csys->increment().copy());
    copyWorldAxes(incAll, world, c);
    //
    if (!_csys->setIncrement(incAll)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    } else {
      rstat = true;
    }
  }
  delete rec;
  return rstat;


}

bool
coordsys::setlineartransform(const std::string& coordinateType,
			     const ::casac::variant& v_value)
{

	_setup(__func__);
  //
  if (coordinateType.empty()) {
    *_log << "You must specify the coordinate type" << LogIO::EXCEPTION;
  }

  Vector<std::int64_t> shape(v_value.arrayshape());
  if (shape.size() == 0) {
    *_log << "The value array is empty" << LogIO::EXCEPTION;
  }

  // Get the data into a CASA array of double values.
  Array<double> value;
  value.resize(IPosition(shape));

  if ( v_value.type() == ::casac::variant::DOUBLEVEC ) {
      
      std::vector<double> valueVector;
      valueVector = v_value.getDoubleVec();
      int i = 0;
      for (Array<double>::iterator iter = value.begin();
	   iter!=value.end(); iter++) {
	  *iter = valueVector[i++];
      }
  } else if ( v_value.type() == ::casac::variant::INTVEC ) {
      std::vector<long> valueVector;
      valueVector = v_value.getIntVec();
      int i = 0;
      for (Array<double>::iterator iter = value.begin();
	   iter!=value.end(); iter++) {
	  *iter = (double)valueVector[i++];
      }
  } else
      *_log << "The value array is not a double or integer array" << LogIO::EXCEPTION;

  //
  const Coordinate::Type type = stringToType (coordinateType);
  int c = findCoordinate (type, true);
  if (type==Coordinate::LINEAR) {
    LinearCoordinate lc = _csys->linearCoordinate(c);
    lc.setLinearTransform(value);
    _csys->replaceCoordinate(lc, c);
  } else if (type==Coordinate::DIRECTION) {
    DirectionCoordinate lc = _csys->directionCoordinate(c);
    lc.setLinearTransform(value);
    _csys->replaceCoordinate(lc, c);
  } else if (type==Coordinate::SPECTRAL) {
    SpectralCoordinate lc = _csys->spectralCoordinate(c);
    lc.setLinearTransform(value);
    _csys->replaceCoordinate(lc, c);
  } else if (type==Coordinate::STOKES) {
    StokesCoordinate lc = _csys->stokesCoordinate(c);
    lc.setLinearTransform(value);
    _csys->replaceCoordinate(lc, c);
  } else if (type==Coordinate::TABULAR) {
    TabularCoordinate lc = _csys->tabularCoordinate(c);
    lc.setLinearTransform(value);
    _csys->replaceCoordinate(lc, c);
  } else {
    *_log << "Coordinate type not yet handled " << LogIO::EXCEPTION;
    }

  return true;
}

bool
coordsys::setnames(const std::vector<std::string>& value,
		   const std::string& coordinateType)
{
  bool rstat(false);

  _setup(__func__);
  Vector<std::string> vnames = toVectorString(value);
  Vector<std::string> names;
  if (vnames.size()==1) {
    sepCommaEmptyToVectorStrings(names, vnames[0]);
  } else {
    names = vnames;
  }

  //
  if (coordinateType.empty()) {
    if (!_csys->setWorldAxisNames(names)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    }
  } else {
    const Coordinate::Type type = stringToType (coordinateType);
    int c = findCoordinate (type, true);
    Vector<int> worldAxes = _csys->worldAxes(c);
    if (names.nelements() != worldAxes.nelements()) {
      *_log << "Supplied axis names vector must be of length "
	      << worldAxes.nelements() << LogIO::EXCEPTION;
    }
    //
    Vector<std::string> namesAll(_csys->worldAxisNames().copy());
    for (unsigned int i=0; i<worldAxes.nelements(); i++) {
      namesAll(worldAxes(i)) = names(i);
    }
    //
    if (!_csys->setWorldAxisNames(namesAll)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    }
  }
  rstat = true;

  return rstat;
}

bool
coordsys::setobserver(const std::string& observer)
{
	_setup(__func__);
	ObsInfo obsInfo = _csys->obsInfo();
  obsInfo.setObserver(observer);
  _csys->setObsInfo(obsInfo);
  return true;
}

bool
coordsys::setprojection(const std::string& name,
			const std::vector<double>& in_parameters)
{

	_setup(__func__);
  Vector<double> parameters;
  if ( !(in_parameters.size()==1 && in_parameters[0]==-1) ) {
    parameters = Vector<double>(in_parameters);
  }

  // Exception if type not found
  int ic = findCoordinate (Coordinate::DIRECTION, true);
  //
  DirectionCoordinate
    dirCoordFrom(_csys->directionCoordinate(ic));             // Copy
  Vector<std::string> unitsFrom = dirCoordFrom.worldAxisUnits().copy();

  // Set radian units so we can copy constructor parameters over
  Vector<std::string> radUnits(2);
  radUnits = std::string("rad");
  if (!dirCoordFrom.setWorldAxisUnits(radUnits)) {
    *_log << "Failed to set radian units for DirectionCoordinate"
	    << LogIO::EXCEPTION;
  }

  // Create output DirectionCoordinate
  Projection::Type type = Projection::type(name);
  Projection projTo(type, parameters);
  //
  Vector<double> refValFrom = dirCoordFrom.referenceValue();
  Vector<double> refPixFrom = dirCoordFrom.referencePixel();
  Vector<double> incrFrom = dirCoordFrom.increment();
  DirectionCoordinate dirCoordTo (dirCoordFrom.directionType(), projTo,
				  refValFrom(0), refValFrom(1),
				  incrFrom(0), incrFrom(1),
				  dirCoordFrom.linearTransform(),
				  refPixFrom(0), refPixFrom(1));

  // Set original units
  if (!dirCoordTo.setWorldAxisUnits(unitsFrom)) {
    *_log << dirCoordTo.errorMessage() << LogIO::EXCEPTION;
  }

  // Replace in Coordinate System
  _csys->replaceCoordinate(dirCoordTo, ic);
  return true;
}

bool
coordsys::setreferencecode(const std::string& code,
			   const std::string& coordinateType,
			   const bool adjust)
{
  bool rstat(false);

  _setup(__func__);
  const Coordinate::Type type = stringToType (coordinateType);
  //
  if (type==Coordinate::DIRECTION) {
    setDirectionCode(code, adjust);
    rstat = true;
  } else if (type==Coordinate::SPECTRAL) {
    setSpectralCode(code, adjust);
    rstat = true;
  } else {
    *_log << "Coordinate type must be 'Direction' or 'Spectral'"
	    << LogIO::EXCEPTION;
  }
  return rstat;
}

bool
coordsys::setreferencelocation(const std::vector<long>& pixel,
			       const ::casac::variant& world,
			       const std::vector<bool>& imask)
{

  bool rstat(false);

  _setup(__func__);
  //Checks  
  std::vector<double> dpixel;
  if (unset(pixel)) {
    Vector<double> rp = _csys->referencePixel();
    rp.tovector(dpixel);
  } else {
    int n = pixel.size();
    dpixel.resize(n);
    for (int i=0; i < n; i++) dpixel[i] =  pixel[i];
  }
  unsigned int nPixelAxes = naxes(false);
  if (dpixel.size() != nPixelAxes) {
    *_log << LogIO::WARN << "Parameter pixel must be of length "
	    << nPixelAxes << LogIO::POST;
    return rstat;
  }
  std::vector<bool> mask(imask);
  if (unset(mask)) {
    mask.resize(nPixelAxes);
    for (unsigned int i=0; i < nPixelAxes; i++) mask[i]=true;
  }
  if (mask.size() != pixel.size()) {
    *_log << LogIO::WARN << "shape and mask must be the same length"
	    << LogIO::POST;
    return false;
  }
    
  // Convert world to numeric world format, adding/trimming
  // missing/extra axes in the process
  std::vector<double> p = toPixel(world);
  if (p.size() != pixel.size()) {
    *_log << LogIO::WARN << "pixel and world must be the same length"
	    << LogIO::POST;
    return false;
  }
  ::casac::record *w = toworld(p, "n");
  if (!w) {
    *_log << LogIO::WARN << "failed to create numeric world record"
	    << LogIO::POST;
    return false;
  }

  // Eliminate Stokes and masked values
  std::vector<long> p2w = axesmap(true);
  std::vector<double> rp;
  (_csys->referencePixel()).tovector(rp);
  if (rp.size() != nPixelAxes) {
    *_log << LogIO::WARN << "Failed to get referencePixel"
	    << LogIO::POST;
    return false;
  }
  ::casac::record* rv = referencevalue("n");
  if (!rv) {
    *_log << LogIO::WARN << "failed to get referencevalue"
	    << LogIO::POST;
    return false;
  }
  std::vector<std::string> types = axiscoordinatetypes(false);
  if (types.size()==0) {
    *_log << LogIO::WARN << "failed to get axiscoordinatetypes"
	    << LogIO::POST;
    return false;
  }
  std::vector<double> dp(dpixel);
  for (unsigned int i=0 ; i < nPixelAxes; i++) {
    if (mask[i] && types[i]=="Stokes") {
      *_log << LogIO::WARN
	      << "Cannot change Stokes reference pixel, setting mask to F"
	      << LogIO::POST;
      mask[i]=false;
    }
    if (!mask[i]) {
      dp[i] = rp[i];
      w[p2w[i]] = rv[p2w[i]];
    }
  }

  // Set new values
  if (!setreferencepixel(dp, "")) {
    *_log << LogIO::WARN << "failed to set referencepixel"
	    << LogIO::POST;
    return false;
  }
  if (!setreferencevalue(w, "")) {
    *_log << LogIO::WARN << "failed to set referencevalue"
	    << LogIO::POST;
    return false;
  }
  rstat = true;
  return rstat;
}

bool
coordsys::setreferencepixel(const std::vector<double>& refpix,
			    const std::string& coordinateType)
{
  bool rstat(false);

  _setup(__func__);
  //
  Vector<double> refPix2(refpix);
  //   refPix2 = refPix - 1.0;                     // 0-rel
  //
  if (coordinateType.empty()) {
    trim(refPix2, _csys->referencePixel());
    if (!_csys->setReferencePixel(refPix2)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    } else {
      rstat = true;
    }
  } else {
    const Coordinate::Type type = stringToType (coordinateType);
    int c = findCoordinate (type, true);
    trim(refPix2, _csys->coordinate(c).referencePixel());
    //
    Vector<int> pixelAxes = _csys->pixelAxes(c);
    Vector<double> refPixAll = _csys->referencePixel();
    for (unsigned int i=0; i<pixelAxes.nelements(); i++) {
      refPixAll(pixelAxes(i)) = refPix2(i);
    }
    //
    if (!_csys->setReferencePixel(refPixAll)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    } else {
      rstat = true;
    }
  }
  return rstat;
}

bool
coordsys::setreferencevalue(const ::casac::variant& value,
			    const std::string& coordinateType)
{
  bool rstat(false);

  _setup(__func__);
  bool isWorld;
  bool shouldBeWorld(true);
  bool verbose(false);
  ::casac::variant tmpv(value);
  int rtn = isValueWorld(tmpv, shouldBeWorld, verbose);
  if (rtn == -1) {
    *_log << LogIO::SEVERE
            << "Should be world value in coordsys.isValueWorld" << LogIO::POST;
    return rstat;
  } else {
    isWorld = (bool)rtn;
  }

  bool shouldBeAbs(true);
  bool rtn2 = checkAbsRel(tmpv, shouldBeAbs);
  if (!rtn2) {
    *_log << LogIO::SEVERE
            << "Should be abs value in coordsys.checkAbsRel" << LogIO::POST;
    return rstat;
  }

  bool isAbs(true);
  bool first(true);
  Record *rec = coordinateValueToRecord(value, isWorld, isAbs, first);
  if (!rec) {
    *_log << LogIO::SEVERE
            << "Conversion of value to Record failed in coordinateValueToRecord"            << LogIO::POST;
    return rstat;
  }

  std::string dummyType;
  int c;
  //
  Vector<double> world;
  if (coordinateType.empty()) {
    c = -1;
    recordToWorldVector(world, dummyType, c, *rec);
    trim(world, _csys->referenceValue());
    if (!_csys->setReferenceValue(world)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    } else {
      rstat = true;
    }
  } else {
    const Coordinate::Type type = stringToType (coordinateType);
    c = findCoordinate (type, true);
    recordToWorldVector(world, dummyType, c, *rec);
    trim(world, _csys->coordinate(c).referenceValue());
    //
    Vector<double> refValAll(_csys->referenceValue().copy());
    copyWorldAxes(refValAll, world, c);
    //
    if (!_csys->setReferenceValue(refValAll)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    } else {
      rstat = true;
    }
  }
  return rstat;
}

bool
coordsys::setrestfrequency(const ::casac::variant& vfvalue, const long which,
			   const bool append)
{
  bool rstat(false);

  _setup(__func__);
  int c = findCoordinate (Coordinate::SPECTRAL, true);
  if (c < 0) return false;  // Avoid exception if type not found
  SpectralCoordinate sc = _csys->spectralCoordinate(c);

  QuantumHolder qh;
  Quantum<Vector<double> > restFrequency;
  Vector<casacore::Quantity> fvalue;
  if (vfvalue.type() == ::casac::variant::STRING ||
      vfvalue.type() == ::casac::variant::STRINGVEC) {
    if (!toCasaVectorQuantity(vfvalue, fvalue)) {
      *_log << LogIO::WARN << "Bad input parameter" << LogIO::POST;
      return false;
    }
    int len = fvalue.size();
    Vector<double> tmp(len);
    Unit u(fvalue[0].getUnit());
    for (int i = 0; i < len; i++) {
      tmp[i] = fvalue[i].getValue(u);
    }
    Quantum<Vector<double> > tmpqv(tmp,u);
    restFrequency=tmpqv;
  } else if (vfvalue.type() == ::casac::variant::RECORD) {
    //NOW the record has to be compatible with QuantumHolder::toRecord
    ::casac::variant localvar(vfvalue); //cause its const
    std::unique_ptr<Record> ptrRec(toRecord(localvar.asRecord()));
    std::string error;
    if(!qh.fromRecord(error, *ptrRec)){
      *_log << LogIO::WARN << "Error " << error
	      << " in converting quantity "<< LogIO::POST;
      return false;
    }
    if (qh.isScalar() && qh.isQuantity()) {
      casacore::Quantity q=qh.asQuantity();
      Vector<double> tmp(1);
      tmp[0]=q.getValue();
      Quantum<Vector<double> > tmpqv(tmp,q.getUnit());
      restFrequency = tmpqv;
    } else  if (qh.isVector() && qh.isQuantumVectorDouble()) {
      restFrequency = qh.asQuantumVectorDouble();
    } else {
      *_log << LogIO::WARN
	      << "Cannot convert QuantumHolder to Quantum<Vector<Double> > "
	      << LogIO::POST;
      return false;
    }
  } else if (vfvalue.type() == ::casac::variant::DOUBLE) {
    Vector<double> rf(1);
    rf[0]=vfvalue.toDouble();
    restFrequency = Quantum<Vector<double> >(rf,sc.worldAxisUnits()(0));
  } else if (vfvalue.type() == ::casac::variant::DOUBLEVEC) {
    Vector<double> rf(vfvalue.toDoubleVec());
    restFrequency = Quantum<Vector<double> >(rf,sc.worldAxisUnits()(0));
  } else {
    *_log << LogIO::WARN << "Bad input parameter" << LogIO::POST;
    return false;
  }

  //
  casacore::Quantity
    theUnit = casacore::Quantity(1.0, restFrequency.getFullUnit().getName());
  if (!checkfreq(theUnit)) {
    *_log << "Value is not a valid frequency" <<LogIO::EXCEPTION;
  }
  Vector<double> rf = restFrequency.getValue(Unit(sc.worldAxisUnits()(0)));
  //
  if (which >= 0) {
    sc.setRestFrequencies(rf, which, append);
  } else {
    *_log << "Illegal index '" << which
	    << "' into restfrequency vector" << LogIO::EXCEPTION;
  }
  //
  _csys->replaceCoordinate(sc, c);
  rstat = true;

  return rstat;
}

bool
qvdFromVar(std::string &error, Quantum<Vector<double> > &rtn,
	   const ::casac::variant &vfvalue)
{
  QuantumHolder qh;
  Vector<casacore::Quantity> fvalue;
  if (vfvalue.type() == ::casac::variant::BOOLVEC) { //unset
    Vector<double> tmp;
    tmp.resize(0);
    Unit u("");
    Quantum<Vector<double> > tmpqv(tmp,u);
    rtn = tmpqv;
  } else if (vfvalue.type() == ::casac::variant::STRING ||
	     vfvalue.type() == ::casac::variant::STRINGVEC) {
    if (!toCasaVectorQuantity(vfvalue, fvalue)) {
      error = "Bad input parameter";
      return false;
    }
    int len = fvalue.size();
    Vector<double> tmp(len);
    Unit u(fvalue[0].getUnit());
    for (int i = 0; i < len; i++) {
      tmp[i] = fvalue[i].getValue(u);
    }
    Quantum<Vector<double> > tmpqv(tmp,u);
    rtn=tmpqv;
  } else if (vfvalue.type() == ::casac::variant::RECORD) {
    ::casac::variant localvar(vfvalue);
    std::unique_ptr<Record> ptrRec(toRecord(localvar.asRecord()));
    if(!qh.fromRecord(error, *ptrRec)){
      return false;
    }
    if (qh.isScalar() && qh.isQuantity()) {
      casacore::Quantity q=qh.asQuantity();
      Vector<double> tmp(1);
      tmp[0]=q.getValue();
      Quantum<Vector<double> > tmpqv(tmp,q.getUnit());
      rtn = tmpqv;
    } else  if (qh.isVector() && qh.isQuantumVectorDouble()) {
      rtn = qh.asQuantumVectorDouble();
    } else {
      error = "Cannot convert QuantumHolder to Quantum<Vector<Double> > ";
      return false;
    }
  } else {
    error = "Unrecognized input parameter";
    return false;
  }
  return true;
}

bool
coordsys::setspectral(const std::string& ref, const ::casac::variant& restfreq,
		      const ::casac::variant& v_frequencies,
		      const std::string& doppler,
		      const ::casac::variant& v_velocities)
{
  bool rstat(false);
  _setup(__func__);

  bool dofreq(false);
  bool dovel(false);
  Quantum<double> restFrequency = casacore::Quantity(-1.0,"GHz");
  if (!unset(restfreq)) {
    restFrequency = casaQuantity(restfreq);
  }
  //
  std::string error;
  Quantum<Vector<double> > frequencies;
  if (!qvdFromVar(error, frequencies, v_frequencies)) {
    *_log << LogIO::WARN << "Error in frequencies parameter.  "
	    << error << LogIO::POST;
  } else {
    if (frequencies.getValue().size() > 0) dofreq = true;
  }
  Quantum<Vector<double> > velocities;
  if (!qvdFromVar(error, velocities, v_velocities)) {
    *_log << LogIO::WARN << "Error in velocities parameter.  "
	    << error << LogIO::POST;
  } else {
    if (velocities.getValue().size() > 0) dovel = true;
  }

  //
  if (dofreq && dovel) {
    *_log << LogIO::SEVERE
	    << "You cannot give both frequencies and velocities"
	    << LogIO::POST;
    return rstat;
  }
  if (!(ref.size()==0) && !(doppler.size()==0)
      && !(restFrequency.getValue()==-1)
      && !dofreq && !dovel) {
    *_log << LogIO::WARN << "Nothing to do" << LogIO::POST;
    return true;
  }

  // Exception if coordinate not found
  int ic = findCoordinate (Coordinate::SPECTRAL, true);
  SpectralCoordinate oldSpecCoord(_csys->spectralCoordinate(ic));
  const Vector<std::string>& names = oldSpecCoord.worldAxisNames();

  // Frequency system
  if (!ref.empty()) {
    MFrequency::Types freqType;
    std::string code = ref;
    casacore::ToUpperCaseInPlace(code);
    if (!MFrequency::getType(freqType, code)) {
      *_log << "Invalid frequency reference '" << code
	      << "'" << LogIO::EXCEPTION;
    }
    oldSpecCoord.setFrequencySystem(freqType);
  }

  // Rest frequency
  if (restFrequency.getValue() > 0) {
    Quantum<double> t(restFrequency);
    t.convert(Unit(oldSpecCoord.worldAxisUnits()(0)));
    oldSpecCoord.setRestFrequency(t.getValue(), false);
  }

  // Frequencies
  bool doneFreq = false;
  if (dofreq) {
    if (frequencies.getFullUnit() == Unit(std::string("Hz"))) {
      /*
       *_log << LogIO::NORMAL << "Creating tabular SpectralCoordinate";
       *_log << " with " << frequencies.getValue().nelements() << " frequency elements" << LogIO::POST;
       */
      SpectralCoordinate sc(oldSpecCoord.frequencySystem(),
			    frequencies.getValue(Unit(std::string("Hz"))),
			    oldSpecCoord.restFrequency());
      sc.setWorldAxisNames(names);
      //
      _csys->replaceCoordinate(sc, ic);
      doneFreq = true;
    } else {
      *_log << "Illegal unit for frequencies" << LogIO::EXCEPTION;
    }
  }

  // Velocities
  bool doneVel = false;
  if (dovel) {
    if (velocities.getFullUnit() == Unit(std::string("km/s"))) {
      if (doneFreq) {
	*_log << "You cannot specify frequencies and velocities"
		<< LogIO::EXCEPTION;
      }
      //
      casacore::MDoppler::Types dopplerType;
      if (doppler.empty()) {
	*_log << "You must specify the doppler type" << LogIO::EXCEPTION;
      }
      if (!casacore::MDoppler::getType(dopplerType, doppler)) {
	*_log << "Invalid doppler '" << doppler << "'" << LogIO::EXCEPTION;
      }
      //
      /*
       *_log << LogIO::NORMAL << "Creating tabular SpectralCoordinate";
       *_log << " with " << velocities.getValue().nelements() << " velocity elements" << LogIO::POST;
       */
      SpectralCoordinate sc(oldSpecCoord.frequencySystem(),
			    dopplerType,
			    velocities.getValue(),
			    velocities.getFullUnit().getName(),
			    oldSpecCoord.restFrequency());
      sc.setWorldAxisNames(names);
      //
      _csys->replaceCoordinate(sc, ic);
      doneVel = true;
    } else {
      *_log << "Illegal unit for velocities" << LogIO::EXCEPTION;
    }
  }
  //
  if (!doneFreq && !doneVel) {
    _csys->replaceCoordinate(oldSpecCoord, ic);
  }
  rstat = true;

  return rstat;
}

bool
coordsys::setstokes(const std::vector<std::string>& in_stokes)
{
  bool rstat(false);
  _setup(__func__);
  Vector<std::string> vstokes = toVectorString(in_stokes);
  Vector<std::string> stokes;
  if (vstokes.size()==1) {
    sepCommaEmptyToVectorStrings(stokes, vstokes[0]);
  } else {
    stokes = vstokes;
  }

  // Exception if type not found
  int c = findCoordinate (Coordinate::STOKES, true);

  //
  if (stokes.nelements()>0) {
    Vector<int> which(stokes.nelements());
    for (unsigned int i=0; i<stokes.nelements(); i++) {
      std::string tmp = upcase(stokes(i));
      which(i) = Stokes::type(tmp);
    }
    //
    const StokesCoordinate& sc = _csys->stokesCoordinate(c);
    StokesCoordinate sc2(sc);
    sc2.setStokes(which);
    _csys->replaceCoordinate(sc2, c);
    rstat = true;
  } else {
    *_log << "You did not specify any new Stokes values" << LogIO::EXCEPTION;
  }
  return rstat;
}

bool
coordsys::settabular(const std::vector<double>& in_pixel, const std::vector<double>& in_world, const long which)
{

  bool rstat(false);

  _setup(__func__);
  Vector<double> pixel(in_pixel);
  Vector<double> world(in_world);
  if (in_pixel.size()==1 && in_pixel[0]==-1) {
    pixel.resize(0);
  }
  if (in_world.size()==1 && in_world[0]==-1) {
    world.resize(0);
  }

  if (pixel.size()==0 && world.size()==0) {
    *_log << LogIO::WARN << "Nothing to do" << LogIO::POST;
    return false;
  }

  // Exception if coordinate not found
  int idx = which;
  if (idx < 0) {
    *_log << "The specified TabularCoordinate number must be >= 0"
	    << LogIO::EXCEPTION;
  }
  //
  int ic = -1;
  for (int i=0,j=0; i<int(_csys->nCoordinates()); i++) {
    if (_csys->type(i)==Coordinate::TABULAR) {
      if (j==idx) {
	ic = i;
	break;
      } else {
	j++;
      }
    }
  }
  if (ic==-1) {
    *_log << "Specified TabularCoordinate could not be found"
	    << LogIO::EXCEPTION;
  }
  //
  TabularCoordinate oldTabularCoord(_csys->tabularCoordinate(ic));
  const std::string  name = oldTabularCoord.worldAxisNames()(0);
  const std::string  unit = oldTabularCoord.worldAxisUnits()(0);
  //
  Vector<double> oldPixel = oldTabularCoord.pixelValues();
  Vector<double> oldWorld = oldTabularCoord.worldValues();
  //
  unsigned int nPixel = pixel.nelements();
  unsigned int nWorld = world.nelements();
  //
  if (nPixel==0 && nWorld==0) {
    *_log << "You must give at least one of the pixel or world vectors"
	    << LogIO::EXCEPTION;
  }
  if (nPixel!=0 && nWorld!=0 && nPixel!=nWorld) {
    *_log << "Pixel and world vectors must be the same length"
	    << LogIO::EXCEPTION;
  }
  //
  Vector<double> p = oldPixel.copy();
  if (nPixel > 0) {
    p.resize(0);
    p = pixel; // - 1.0;
  } else {
    *_log << "Old pixel vector length = " << oldPixel.nelements()
	    << LogIO::POST;   }
  nPixel = p.nelements();
  //
  Vector<double> w = oldWorld.copy();
  if (nWorld > 0) {
    w.resize(0);
    w = world;
  } else {
    *_log << "Old world vector length = " << oldWorld.nelements()
	    << LogIO::POST;   }
  nWorld = w.nelements();
  //
  if (nPixel != nWorld) {
    *_log << "Pixel and world vectors must be the same length"
	    << LogIO::EXCEPTION;
  }
  //
  TabularCoordinate tc(p, w, unit, name);
  _csys->replaceCoordinate(tc, ic);
  rstat = true;

  return rstat;
}

bool
coordsys::settelescope(const std::string& telescope)
{
  bool rstat(false);

  _setup(__func__);
  ObsInfo obsInfo = _csys->obsInfo();

  obsInfo.setTelescope(telescope);

  casacore::MPosition pos;
  if (!MeasTable::Observatory(pos, telescope)) {
    *_log << LogIO::WARN
	    << "This telescope and its position is not known to the casapy system." << endl
	    << "You can request that it be added by contacting the NRAO helpdesk" << endl
	    << "or you can make a modified copy of data/geodetic/Observatories and make an entry in .casarc of the format: " << endl  
	    << "measures.observatory.directory: <absolute path to the directory containing table Observatories>" 
	    << LogIO::POST;
  }
  else{
    rstat = true;
    obsInfo.setTelescopePosition(pos);
  }

  _csys->setObsInfo(obsInfo);

  return rstat;
}

bool
coordsys::setunits(const std::vector<std::string>& value,
		   const std::string& coordinateType, const bool overwrite,
		   const long which)
{
  bool rstat(false);
  _setup(__func__);
  Vector<std::string> vunits = toVectorString(value);
  Vector<std::string> units;
  if (vunits.size()==1) {
    sepCommaEmptyToVectorStrings(units, vunits[0]);
  } else {
    units = vunits;
  }

  //
  if (coordinateType.empty()) {
    if (!_csys->setWorldAxisUnits(units)) {
      *_log << _csys->errorMessage() << LogIO::EXCEPTION;
    }
    rstat = true;
  } else {
    const Coordinate::Type type = stringToType (coordinateType);
    int c = which;
    if (c < 0) {
      c = findCoordinate (type, false);
    }
    //
    Vector<int> worldAxes = _csys->worldAxes(c);
    if (units.nelements() != worldAxes.nelements()) {
      *_log << "Supplied axis units vector must be of length "
	      << worldAxes.nelements() << LogIO::EXCEPTION;
    }
    //
    if (overwrite && type==Coordinate::LINEAR) {
      const LinearCoordinate& lc = _csys->linearCoordinate(c);
      LinearCoordinate lc2(lc);
      if (!lc2.overwriteWorldAxisUnits(units)) {
	*_log << lc2.errorMessage() << LogIO::EXCEPTION;
      }
      _csys->replaceCoordinate(lc2, static_cast<unsigned int>(c));
    } else if (overwrite && type==Coordinate::TABULAR) {
      const TabularCoordinate& tc = _csys->tabularCoordinate(c);
      TabularCoordinate tc2(tc);
      if (!tc2.overwriteWorldAxisUnits(units)) {
	*_log << tc2.errorMessage() << LogIO::EXCEPTION;
      }
      _csys->replaceCoordinate(tc2, static_cast<unsigned int>(c));
    } else {
      Vector<std::string> unitsAll(_csys->worldAxisUnits().copy());
      for (unsigned int i=0; i<worldAxes.nelements(); i++) {
	unitsAll(worldAxes(i)) = units(i);
      }
      //
      if (!_csys->setWorldAxisUnits(unitsAll)) {
	*_log << _csys->errorMessage() << LogIO::EXCEPTION;
      }
    }
    rstat = true;
  }

  return rstat;
}

std::vector<std::string>
coordsys::stokes()
{
  std::vector<std::string> rstat;
  _setup(__func__);

  // Exception if type not found
  int c = findCoordinate (Coordinate::STOKES, true);
  //
  StokesCoordinate sc = _csys->stokesCoordinate(c);
  Vector<int> stokes = sc.stokes();
  //
  Vector<std::string> t(stokes.nelements());
  for (unsigned int i=0; i<t.nelements(); i++) {
    t(i) = Stokes::name(Stokes::StokesTypes(stokes(i)));
  }
  //
  rstat = fromVectorString(t);
  return rstat;
}

std::vector<std::string>
coordsys::summary(const std::string& dopplerType, const bool list)
{
  std::vector<std::string> rstat;
  _setup(__func__);

  casacore::MDoppler::Types velType;
  if (!casacore::MDoppler::getType(velType, dopplerType)) {
    *_log << LogIO::WARN << "Illegal doppler type, using RADIO"
	    << LogIO::POST;
    velType = casacore::MDoppler::RADIO;
  }
  //
  IPosition latticeShape, tileShape;
  Vector<std::string> messages;
  if (!list) {
    // Only write to  local sink so we can fish the messages out
    LogFilter filter;
    LogSink sink(filter, false);
    LogIO osl(sink);
    //
    messages = _csys->list(osl, velType, latticeShape, tileShape, true);
  } else {
    messages =
      _csys->list(*_log, velType, latticeShape, tileShape, false);
  }
  if (messages.size() == 0) {
    rstat.resize(1);
    rstat[0]="T";
  } else {
    rstat = fromVectorString(messages);
  }
  return rstat;
}

std::string
coordsys::telescope()
{
  std::string rstat;
  _setup(__func__);

  const ObsInfo& obsInfo = _csys->obsInfo();
  rstat = obsInfo.telescope();

  return rstat;
}

::casac::record*
coordsys::toabs(const ::casac::variant& value, const long isworld)
{
  ::casac::record *rstat = 0;
  _setup(__func__);

  int shouldBeWorld(isworld);
  bool verbose(true);
  bool isWorld;
  ::casac::variant tmpv(value);
  int rtn = isValueWorld(tmpv, shouldBeWorld, verbose);
  if (rtn == -1) {
    *_log << LogIO::SEVERE
	    << "Should be world value in coordsys.isValueWorld" << LogIO::POST;
    return rstat;
  } else {
    isWorld = (bool)rtn;
  }

  // Check that value is in absolute coordinates
  bool shouldBeAbs(false);
  bool rtn2 = checkAbsRel(tmpv, shouldBeAbs);
  if (!rtn2) {
    *_log << LogIO::SEVERE
	    << "Should be rel value in coordsys.checkAbsRel" << LogIO::POST;
    return rstat;
  }
  // Convert value to a Record
  bool isAbs(false);
  bool first(false);
  Record *rec = coordinateValueToRecord(value, isWorld, isAbs, first);
  if (!rec) {
    *_log << LogIO::SEVERE
	    << "Conversion of value to Record failed in coordinateValueToRecord"
	    << LogIO::POST;
    return rstat;
  }

  bool absToRel = false;
  //  Record *rec = toRecord(value);
  
  Record rectmp = absRelRecord(*_log, *rec, isWorld, absToRel);
  delete rec;
  if (isWorld) {
    rectmp.define("pw_type", "world");
  } else {
    rectmp.define("pw_type", "pixel");
  }
  rectmp.define("ar_type", "absolute");

  rstat = fromRecord(rectmp);
  //
  return rstat;
}

::casac::record*
coordsys::toabsmany(const ::casac::variant& value, const long isworld)
{

  ::casac::record *rstat=0;
  _setup(__func__);

  int shouldBeWorld(isworld);
  bool verbose(true);
  bool isWorld;
  ::casac::variant tmpv(value);

  int rtn = isValueWorld(tmpv, shouldBeWorld, verbose);
  if (rtn == -1) {
    *_log << LogIO::SEVERE
	    << "Should be world value in coordsys.isValueWorld" << LogIO::POST;
    return rstat;
  } else {
    isWorld = (bool)rtn;
  }

  // Check that value is in absolute coordinates
  bool shouldBeAbs(false);
  bool rtn2 = checkAbsRel(tmpv, shouldBeAbs);
  if (!rtn2) {
    *_log << LogIO::SEVERE
	    << "Should be rel value in coordsys.checkAbsRel" << LogIO::POST;
    return rstat;
  }

  Array<double> valueIn;

  if (value.type() == ::casac::variant::DOUBLEVEC) {
    Vector<std::int64_t> value_shape(value.arrayshape());
    std::vector<double> value_vec = value.getDoubleVec();
    valueIn.resize(IPosition(value_shape));
    int i = 0;
    for (Array<double>::iterator iter = valueIn.begin();
	 iter != valueIn.end(); iter++) {
      *iter = value_vec[i++];
    }
  } else if (value.type() == ::casac::variant::RECORD) {
    ::casac::variant localvar(value);
    std::unique_ptr<Record> tmp(toRecord(localvar.asRecord()));
    if (tmp->isDefined("numeric")) {
      valueIn = tmp->asArrayDouble("numeric");
    } else {
      *_log << LogIO::SEVERE << "unsupported record type for value"
	      << LogIO::EXCEPTION;
      return rstat;
    }
  } else {
    *_log << LogIO::SEVERE << "unsupported data type for value"
	    << LogIO::EXCEPTION;
  }

  AlwaysAssert(valueIn.shape().nelements()==2, AipsError);
  Matrix<double> values(valueIn);
  double offset = 0.0;
  if (isWorld) {
    _csys->makeWorldAbsoluteMany(values);
  } else {
    _csys->makePixelAbsoluteMany(values);
    //offset = 1.0;                       // Make 1-rel
  }
  Array<double> valueOut(values.copy() + offset);

  /*
  // put Array<Double> valueOut into ::casac::variant
  std::vector<int> shape;
  std::vector<double> rtnVec;
  valueOut.shape().asVector().tovector(shape);
  valueOut.tovector(rtnVec);
  rstat = new ::casac::variant(rtnVec, shape);
     if (its.toAbsManyRec.isworld) {
           rv::pw_type := 'world';
        } else {
           rv::pw_type := 'pixel';
        }
        rv::ar_type := 'absolute';
#
        return rv;  */

  Record tmpRec;
  tmpRec.define("numeric", valueOut);
  if (isWorld) {
    tmpRec.define("pw_type", "world");
  } else {
    tmpRec.define("pw_type", "pixel");
  }
  tmpRec.define("ar_type","absolute");
  rstat = fromRecord(tmpRec);

  return rstat;
}

::casac::record *
coordsys::topixel(const ::casac::variant& value)
{
  ::casac::record *rtnrec = 0;
  std::vector<double> rstat;
  _setup(__func__);

  //
  bool shouldBeWorld(true);
  bool verbose(false);
  bool isWorld;
  ::casac::variant tmpv(value);
  int rtn = isValueWorld(tmpv, shouldBeWorld, verbose);
  if (rtn == -1) {
    *_log << LogIO::SEVERE
	    << "Should be world value in coordsys.isValueWorld" << LogIO::POST;
    return rtnrec;
  } else {
    isWorld = (bool)rtn;
  }

  // Check that value is in absolute coordinates
  bool shouldBeAbs(true);
  bool rtn2 = checkAbsRel(tmpv, shouldBeAbs);
  if (!rtn2) {
    *_log << LogIO::SEVERE
	    << "Should be abs value in coordsys.checkAbsRel" << LogIO::POST;
    return rtnrec;
  }

  // Convert value to a Record
  bool isAbs(true);
  bool first(true);
  Record *rec = coordinateValueToRecord(value, isWorld, isAbs, first);
  if (!rec) {
    *_log << LogIO::SEVERE
	    << "Conversion of value to Record failed in coordinateValueToRecord"
	    << LogIO::POST;
    return rtnrec;
  }

  std::string dummyType;
  int c = -1;
  Vector<double> world;
  recordToWorldVector(world, dummyType, c, *rec);
  trim(world, _csys->referenceValue());
  //
  Vector<double> pixel;
  if (!_csys->toPixel (pixel, world)) {
    *_log << _csys->errorMessage() << LogIO::EXCEPTION;
  }
  //
  delete rec;

  Record tmpRec;
  tmpRec.define("numeric",pixel);
  tmpRec.define("pw_type","pixel");
  tmpRec.define("ar_type","absolute");

  rtnrec = fromRecord(tmpRec);
  return rtnrec;
}

std::vector<double>
coordsys::toPixel(const ::casac::variant& value)
{
  std::vector<double> rstat;
  _setup(__func__);

  //
  bool shouldBeWorld(true);
  bool verbose(false);
  bool isWorld;
  ::casac::variant tmpv(value);
  int rtn = isValueWorld(tmpv, shouldBeWorld, verbose);
  if (rtn == -1) {
    *_log << LogIO::SEVERE
            << "Should be world value in coordsys.isValueWorld" << LogIO::POST;
    return rstat;
  } else {
    isWorld = (bool)rtn;
  }

  // Check that value is in absolute coordinates
  bool shouldBeAbs(true);
  bool rtn2 = checkAbsRel(tmpv, shouldBeAbs);
  if (!rtn2) {
    *_log << LogIO::SEVERE
            << "Should be abs value in coordsys.checkAbsRel" << LogIO::POST;
    return rstat;
  }

  // Convert value to a Record
  bool isAbs(true);
  bool first(true);
  Record *rec = coordinateValueToRecord(value, isWorld, isAbs, first);
  if (!rec) {
    *_log << LogIO::SEVERE
            << "Conversion of value to Record failed in coordinateValueToRecord"            << LogIO::POST;
    return rstat;
  }

  std::string dummyType;
  int c = -1;
  Vector<double> world;
  recordToWorldVector(world, dummyType, c, *rec);
  trim(world, _csys->referenceValue());
  //

  Vector<double> pixel;
  if (!_csys->toPixel (pixel, world)) {
    *_log << _csys->errorMessage() << LogIO::EXCEPTION;
  }
  //
  delete rec;

  pixel.tovector(rstat);
  /*    rv::pw_type := 'pixel';
        rv::ar_type := 'absolute';
        return rv; */

  return rstat;
}

::casac::record*
coordsys::topixelmany(const ::casac::variant& value)
{
  ::casac::record *rstat = 0;
  _setup(__func__);

  //
  Vector<std::int64_t> value_shape(value.arrayshape());
  std::vector<double> value_vec = value.getDoubleVec();
  Array<double> world;
  world.resize(IPosition(value_shape));
  int i = 0;
  for (Array<double>::iterator iter = world.begin();
       iter != world.end(); iter++) {
    *iter = value_vec[i++];
  }

  //
  AlwaysAssert(world.shape().nelements()==2, AipsError);
  Matrix<double> pixels;
  Matrix<double> worlds(world);
  Vector<bool> failures;
  if (!_csys->toPixelMany(pixels, worlds, failures)) {
    *_log << _csys->errorMessage() << LogIO::EXCEPTION;
  }
  Array<double> pixel(pixels.copy());

  //
  /*
  std::vector<int> shape;
  std::vector<double> rtnVec;
  pixel.shape().asVector().tovector(shape);
  pixel.tovector(rtnVec);
  rstat = new ::casac::variant(rtnVec, shape);
  */
  Record tmpRec;
  tmpRec.define("numeric", pixel);
  tmpRec.define("pw_type", "pixel");
  tmpRec.define("ar_type", "absolute");
  rstat = fromRecord(tmpRec);

  return rstat;
}

::casac::record*
coordsys::torecord()
{
  ::casac::record *rstat = nullptr;

  try {
	  _setup(__func__);

    Record rec;
    if (!_csys->save(rec,"CoordinateSystem")) {
      *_log << "Could not convert to record because "
	      << _csys->errorMessage() << LogIO::EXCEPTION;
    }

    rec.define(RecordFieldId("parentName"), _imageName);

    // Put it in a ::casac::record
    rstat = fromRecord(rec.asRecord("CoordinateSystem"));
  } catch (AipsError x) {
    *_log << LogIO::SEVERE << "Exception Reported: "
    	    << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;
}

::casac::record*
coordsys::subimage(const ::casac::variant& neworigin, const std::vector<long>& newshape)
{
  ::casac::record *rstat = new ::casac::record();

  try {
	  _setup(__func__);

    Record rec;
    int nPixAxes=_csys->nPixelAxes();
    Vector<float>incr(nPixAxes, 1);
    Vector<int> shp(newshape);
    Vector<float>orig;
    if((neworigin.type() == ::casac::variant::DOUBLEVEC) || 
       (neworigin.type() == ::casac::variant::INTVEC)){
      Vector<double> tmpVec(neworigin.toDoubleVec());
      orig.resize(tmpVec.nelements());
      convertArray(orig, tmpVec);
    }
    else{
      throw(AipsError("Parameter neworigin is not a vector of pixel positions"));
    }
    CoordinateSystem subcs=_csys->subImage(orig, incr, shp);

    if (!subcs.save(rec,"CoordinateSystem")) {
      *_log << "Could not convert to record because "
	      << subcs.errorMessage() << LogIO::EXCEPTION;
    }

    //rec.define(RecordFieldId("parentName"), _imageName);

    // Put it in a ::casac::record
    rstat = fromRecord(rec.asRecord("CoordinateSystem"));
  } catch (AipsError x) {
    *_log << LogIO::SEVERE << "Exception Reported: "
    	    << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;
}
::casac::record*
coordsys::torel(const ::casac::variant& value, const long isworld)
{
  ::casac::record *rstat = 0;
  _setup(__func__);

  int shouldBeWorld(isworld);
  bool verbose(true);
  bool isWorld;
  ::casac::variant tmpv(value);
  int rtn = isValueWorld(tmpv, shouldBeWorld, verbose);
  if (rtn == -1) {
    *_log << LogIO::SEVERE
	    << "Should be world value in coordsys.isValueWorld"
	    << LogIO::EXCEPTION;
    return rstat;
  } else {
    isWorld = (bool)rtn;
  }

  // Check that value is in absolute coordinates
  bool shouldBeAbs(true);
  bool rtn2 = checkAbsRel(tmpv, shouldBeAbs);
  if (!rtn2) {
    *_log << LogIO::SEVERE
	    << "Should be abs value in coordsys.torel" << LogIO::EXCEPTION;
    return rstat;
  }
  // Convert value to a Record
  bool isAbs(true);
  bool first(false);
  Record *rec = coordinateValueToRecord(value, isWorld, isAbs, first);
  if (!rec) {
    *_log << LogIO::SEVERE
	    << "Conversion of value to Record failed in coordinateValueToRecord"
	    << LogIO::EXCEPTION;
    return rstat;
  }

  //
  bool absToRel = true;
  Record tmpRec = absRelRecord(*_log, *rec, isWorld, absToRel);
  delete rec;
  //
  if (isWorld) {
    tmpRec.define("pw_type","world");
  } else {
    tmpRec.define("pw_type","pixel");
  }
  tmpRec.define("ar_type","relative");

  rstat = fromRecord(tmpRec);
  return rstat;
}

::casac::record *
coordsys::torelmany(const ::casac::variant& value, const long isWorld)
{
  ::casac::record *rstat = 0;
  _setup(__func__);

  // form Array<Double> valueIn
  Vector<std::int64_t> value_shape(value.arrayshape());
  std::vector<double> value_vec = value.getDoubleVec();
  Array<double> valueIn;
  valueIn.resize(IPosition(value_shape));
  int i = 0;
  for (Array<double>::iterator iter = valueIn.begin();
       iter != valueIn.end(); iter++) {
    *iter = value_vec[i++];
  }

  AlwaysAssert(valueIn.shape().nelements()==2, AipsError);
  double offset = 0.0;
  //if (!isWorld) offset = -1.0;            // Make 0-rel
  Matrix<double> values(valueIn + offset);
  if (isWorld) {
    _csys->makeWorldRelativeMany(values);
  } else {
    _csys->makePixelRelativeMany(values);
  }
  Array<double> valueOut(values.copy());

  /*
  // put Array<Double> valueOut into ::casac::variant
  std::vector<int> shape;
  std::vector<double> rtnVec;
  valueOut.shape().asVector().tovector(shape);
  valueOut.tovector(rtnVec);
  rstat = new ::casac::variant(rtnVec, shape);
  */

  Record tmpRec;
  tmpRec.define("numeric", valueOut);
  if (isWorld) {
    tmpRec.define("pw_type", "world");
  } else {
    tmpRec.define("pw_type", "pixel");
  }
  tmpRec.define("ar_type","relative");
  rstat = fromRecord(tmpRec);

  return rstat;
}

::casac::record*
coordsys::toworld(const ::casac::variant& value, const std::string& format)
{
  ::casac::record *rstat = 0;
  _setup(__func__);

  Vector<double> pixel;
  if (unset(value)) {
    Vector<double> refpix = _csys->referencePixel();
    pixel.resize(refpix.size());
    for (unsigned int i=0; i < refpix.size(); i++) pixel[i]=refpix[i];
  } else if (value.type() == ::casac::variant::DOUBLEVEC) {
    pixel = Vector<double>(value.getDoubleVec());
  } else if (value.type() == ::casac::variant::INTVEC) {
    Vector<int> ipixel(value.getIntVec());
    int n = ipixel.size();
    pixel.resize(n);
    for (int i=0 ; i < n; i++) pixel[i]=ipixel[i];
  } else if (value.type() == ::casac::variant::RECORD) {
    ::casac::variant localvar(value);
    std::unique_ptr<Record> tmp(toRecord(localvar.asRecord()));
    if (tmp->isDefined("numeric")) {
      pixel = tmp->asArrayDouble("numeric");
    } else {
      *_log << LogIO::SEVERE << "unsupported record type for pixel"
	      << LogIO::EXCEPTION;
      return rstat;
    }
  } else {
    *_log << LogIO::SEVERE << "unsupported data type for pixel"
	    << LogIO::EXCEPTION;
    return rstat;
  }

  Record rec = toWorldRecord (pixel, format);
  rec.define("pw_type","world");
  rec.define("ar_type","absolute");

  rstat = fromRecord(rec);

  /*    rv2 := its.recordToCoordinateValue(rv);
	rv2::pw_type := 'world';
        rv2::ar_type := 'absolute';*/
  return rstat;
}

record* coordsys::toworldmany(const variant& value) {
	try {
		  _setup(__func__);

		Vector<std::int64_t> value_shape(value.arrayshape());
	    if(value.type() != variant::DOUBLEVEC) {
	        *_log
	  	      << "You must provide a vector of doubles."
	  	      << LogIO::EXCEPTION;
	    }

		std::vector<double> value_vec = value.getDoubleVec();

		Array<double> pixel;
		pixel.resize(IPosition(value_shape));
		int i = 0;

		for (
			Array<double>::iterator iter = pixel.begin();
			iter != pixel.end(); iter++
		) {
			*iter = value_vec[i++];
		}

		AlwaysAssert(pixel.shape().nelements()==2, AipsError);
		Matrix<double> worlds;

		Matrix<double> pixels(pixel);
		Vector<bool> failures;
		if (!_csys->toWorldMany(worlds, pixels, failures)) {
			*_log << _csys->errorMessage() << LogIO::EXCEPTION;
		}
		Array<double> world(worlds.copy());

		// put Array<Double> world into ::casac::variant

		Record tmpRec;
		tmpRec.define("numeric", world);
		tmpRec.define("pw_type", "world");
		tmpRec.define("ar_type","absolute");
		return fromRecord(tmpRec);
	}
	catch (AipsError x) {
		*_log << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool coordsys::transpose(const vector<long>& order) {
	try {
		  _setup(__func__);

		_csys->transpose(
			Vector<int>(order),
			Vector<int>(order)
		);
		return true;
	}
    catch (const AipsError& x) {
        *_log << LogIO::SEVERE << "Exception Reported: " << x.getMesg()
                << LogIO::POST;
        RETHROW(x);
    }
}

std::string
coordsys::type()
{
  static const std::string rstat = "coordsys";
  return rstat;
}

std::vector<std::string> coordsys::units(
	const std::string& cordtype
) {
	try {
		std::vector<std::string> rstat;
		  _setup(__func__);

		Vector<std::string> units = _csys->worldAxisUnits();
		if (cordtype=="") {
			return fromVectorString(units);
		}
		else {
			std::unique_ptr<record> rec(
				findcoordinate (cordtype, 0)
			);
			std::vector<long> pixelaxes = rec->find("pixel")->second.toIntVec();
			std::vector<long> worldaxes = rec->find("world")->second.toIntVec();
			int n = pixelaxes.size();
			vector<std::string> rstat(0);
			for (int i = 0; i < n; i++) {
				rstat.push_back(units[pixelaxes[i]]);
			}
			return rstat;
		}
	}
	catch (const AipsError& x) {
		*_log << LogIO::SEVERE << "Exception Reported: " << x.getMesg()
	    	<< LogIO::POST;
		RETHROW(x);
	}
}

std::vector<double>
coordsys::velocitytofrequency(const std::vector<double>& value,
			      const std::string& frequnit,
			      const std::string& dopplerType,
			      const std::string& velUnit)
{
  std::vector<double> rstat;
  _setup(__func__);

  Vector<double> velocity(value);
  std::string freqUnit(frequnit);
  if (freqUnit=="") freqUnit=units("spectral")[0];

  //
  int after = -1;
  int c = _csys->findCoordinate(Coordinate::SPECTRAL, after);
  if (c < 0) {
    *_log << "There is no spectral coordinate in this CoordinateSystem"
	    << LogIO::EXCEPTION;
   }

  // Get SpectralCoordinate
  const SpectralCoordinate& sc0 = _csys->spectralCoordinate(c);
  SpectralCoordinate sc(sc0);
  Vector<std::string> units(sc.worldAxisUnits().copy());
  units(0) = freqUnit;
  if (!sc.setWorldAxisUnits(units)) {
    *_log << "Failed to set frequency units of " << freqUnit
	    << " because " << sc.errorMessage() << LogIO::EXCEPTION;
  }

  // Convert velocity type to enum
  casacore::MDoppler::Types velType;
  if (!casacore::MDoppler::getType(velType, dopplerType)) {
    *_log << LogIO::WARN << "Illegal velocity type, using RADIO"
	    << LogIO::POST;
    velType = casacore::MDoppler::RADIO;
  }

  *_log << LogOrigin("coordsys", __func__);

  // Convert to fequency
  sc.setVelocity (velUnit, velType);
  Vector<double> frequency;
  if (!sc.velocityToFrequency(frequency, velocity)) {
    *_log << LogIO::SEVERE
	  << "Conversion to frequency failed: "
	  << sc.errorMessage() << endl
	  << "Restfrequency is: " << sc.restFrequency() << " Hz"
	  << LogIO::POST;
  }
  frequency.tovector(rstat);
  return rstat;
}

void 
coordsys::addCoordinate (CoordinateSystem& cSys, bool direction, bool spectral,
			 const Vector<std::string>& stokes, int linear,
			 bool tabular)
{
  if (direction) CoordinateUtil::addDirAxes(cSys);
  //
  if (stokes.nelements()>0) {
    Vector<int> which(stokes.nelements());
    for (unsigned int i=0; i<stokes.nelements(); i++) {
      std::string tmp = upcase(stokes(i));
      which(i) = Stokes::type(tmp);
    }
    StokesCoordinate sc(which);
    cSys.addCoordinate(sc);
  }
  //
  if (spectral) CoordinateUtil::addFreqAxis(cSys);
  //
  if (linear > 0) {
    Vector<std::string> names(linear);
    Vector<std::string> units(linear);
    Vector<double> refVal(linear);
    Vector<double> refPix(linear);
    Vector<double> incr(linear);
    for (int i=0; i<linear; i++) {
      std::ostringstream oss;
      oss << i; //+1;
      names(i) = "LinAxis" + oss.str();
      units(i) = "km";
      refVal(i) = 0.0;
      refPix(i) = 0.0;
      incr(i) = 1.0;
    }
    //
    Matrix<double> pc(linear,linear);
    pc.set(0.0);
    pc.diagonal() = 1.0;
    LinearCoordinate lc(names, units, refVal, incr, pc, refPix);
    cSys.addCoordinate(lc);
  }
  //
  if (tabular) {
    double refVal = 0.0;
    double refPix = 0.0;
    double inc = 1.0;
    std::string unit("km");
    std::string name("TabAxis1");
    TabularCoordinate tc(refVal, inc, refPix, unit, name);
    cSys.addCoordinate(tc);
  }
}

Coordinate::Type coordsys::stringToType(const std::string& typeIn) const
  //
  // Convert the users string to a Coordinate type.
  // We don't allow Tabular coordinates as the user
  // does not interact with them directly.
  //
{
	  *_log << LogOrigin("coordsys", __func__);

  std::string ct= upcase(typeIn);
  std::string ct1(ct.substr(0, 1));
  std::string ct2(ct.substr(0, 2));
  //
  if (ct1==std::string("L")) return Coordinate::LINEAR;
  if (ct1==std::string("D")) return Coordinate::DIRECTION;
  if (ct1==std::string("T")) return Coordinate::TABULAR;
  //
  if (ct2==std::string("ST")) return Coordinate::STOKES;
  if (ct2==std::string("SP")) return Coordinate::SPECTRAL;
  *_log << LogIO::SEVERE << "Unknown coordinate string" << LogIO::POST;
  Coordinate::Type t(Coordinate::LINEAR);
  return t;
}

Record coordsys::worldVectorToRecord (const Vector<double>& world,
                                      int c, const std::string& format,
                                      bool isAbsolute, bool showAsAbsolute)
  //
  // World vector must be in the native units of cSys
  // c = -1 means world must be length cSys.nWorldAxes
  // c > 0 means world must be length cSys.coordinate(c).nWorldAxes()
  // format from 'n,q,s,m'
  //
{
	  _setup(__func__);

  std::string ct= upcase(format);
  Vector<std::string> units;
  if (c < 0) {
    units = _csys->worldAxisUnits();
  } else {
    units = _csys->coordinate(c).worldAxisUnits();
  }
  //  AlwaysAssert(world.nelements()==units.nelements(),AipsError);//
  Record rec;
  if (casacore::StringContains(ct, std::string("N"))) {
    rec.define("numeric", world);
  }
  //
  if (casacore::StringContains(ct, std::string("Q"))) {
    std::string error;
    Record recQ1, recQ2;
    //
    for (unsigned int i=0; i<world.nelements(); i++) {
      Quantum<double> worldQ(world(i), Unit(units(i)));
      recQ1 = quantumToRecord (*_log, worldQ);
      recQ2.defineRecord(i, recQ1);
    }
    rec.defineRecord("quantity", recQ2);
  }
  //
  if (casacore::StringContains(ct, std::string("S"))) {
    Vector<int> worldAxes;
    if (c <0) {
      worldAxes.resize(world.nelements());
      indgen(worldAxes);
    } else {
      worldAxes = _csys->worldAxes(c);
    }
    //
    Coordinate::formatType fType = Coordinate::SCIENTIFIC;
    int prec = 8;
    std::string u;
    int coord, axisInCoord;
    Vector<std::string> fs(world.nelements());
    for (unsigned int i=0; i<world.nelements(); i++) {
      _csys->findWorldAxis(coord, axisInCoord, i);
      if (_csys->type(coord)==Coordinate::DIRECTION ||
	  _csys->type(coord)==Coordinate::STOKES) {
	fType = Coordinate::DEFAULT;
      } else {
	fType = Coordinate::SCIENTIFIC;
      }
      //
      u = "";
      fs(i) = _csys->format (u, fType, world(i), worldAxes(i),
				   isAbsolute, showAsAbsolute, prec);
      if ((u != std::string("")) && (u != std::string(" "))) {
	fs(i) += std::string(" ") + u;
      }
    }

    rec.define("string", fs);
  }
  //
  if (casacore::StringContains(ct, std::string("M"))) {
    Record recM = worldVectorToMeasures(world, c, isAbsolute);      rec.defineRecord("measure", recM);
  }
  //
  return rec;
}

Record 
coordsys::quantumToRecord (LogIO& os, const Quantum<double>& value) const
{
  Record rec;
  QuantumHolder h(value);
  std::string error;
  if (!h.toRecord(error, rec)) os << error << LogIO::EXCEPTION;   
  return rec;
}

Record coordsys::worldVectorToMeasures(const Vector<double>& world,
                                       int c, bool abs) const
{
	  *_log << LogOrigin("coordsys", __func__);

  //
  unsigned int directionCount, spectralCount, linearCount, stokesCount, tabularCount;
  directionCount = spectralCount = linearCount = stokesCount = tabularCount
    = 0;

  // Loop over desired Coordinates
  Record rec;
  std::string error;
  unsigned int s,  e;
  if (c < 0) {
    //AlwaysAssert(world.nelements()==_csys->nWorldAxes(), AipsError);
    s = 0;
    e = _csys->nCoordinates();
  } else {
    //AlwaysAssert(world.nelements()==_csys->coordinate(c).nWorldAxes(), AipsError);
    s = c;
    e = c+1;
  }
  //
  for (unsigned int i=s; i<e; i++) {
    // Find the world axes in the CoordinateSystem that this
    // coordinate belongs to
    const Vector<int>& worldAxes = _csys->worldAxes(i);
    const unsigned int nWorldAxes = worldAxes.nelements();
    Vector<double> world2(nWorldAxes);
    const Coordinate& coord = _csys->coordinate(i);
    Vector<std::string> units = coord.worldAxisUnits();
    bool none = true;

    // Fill in missing world axes if all coordinates specified
    if (c < 0) {
      for (unsigned int j=0; j<nWorldAxes; j++) {
	if (worldAxes(j)<0) {
	  world2(j) = coord.referenceValue()(j);
	} else {
	  world2(j) = world(worldAxes(j));
	  none = false;
	}
      }
    } else {
      world2 = world;
      none = false;
    }
    //
    if (_csys->type(i) == Coordinate::LINEAR ||
	_csys->type(i) == Coordinate::TABULAR) {
      if (!none) {
	Record linRec1, linRec2;
	for (unsigned int k=0; k<world2.nelements(); k++) {
	  Quantum<double> value(world2(k), units(k));
	  linRec1 = quantumToRecord (*_log, value);
	  linRec2.defineRecord(k, linRec1);
	}
	//
	if (_csys->type(i) == Coordinate::LINEAR) {
	  rec.defineRecord("linear", linRec2);
	} else if (_csys->type(i) == Coordinate::TABULAR) {
	  rec.defineRecord("tabular", linRec2);
	}
      }
      //
      if (_csys->type(i) == Coordinate::LINEAR) linearCount++;       if (_csys->type(i) == Coordinate::TABULAR) tabularCount++;
    } else if (_csys->type(i) == Coordinate::DIRECTION) {
      if (!abs) {
	*_log << "It is not possible to have a relative casacore::MDirection measure" << LogIO::EXCEPTION;
      }
      //AlwaysAssert(worldAxes.nelements()==2,AipsError);
      //
      if (!none) {
	// Make an casacore::MDirection and stick in record
	Quantum<double> t1(world2(0), units(0));
	Quantum<double> t2(world2(1), units(1));
	casacore::MDirection direction(t1, t2, _csys->directionCoordinate(i).directionType());
	//
	MeasureHolder h(direction);
	Record dirRec;
	if (!h.toRecord(error, dirRec)) {
	  *_log << error << LogIO::EXCEPTION;
	} else {
	  rec.defineRecord("direction", dirRec);
	}
      }
      directionCount++;
    } else if (_csys->type(i) == Coordinate::SPECTRAL) {
      if (!abs) {
	*_log << "It is not possible to have a relative MFrequency measure" << LogIO::EXCEPTION;
      }
      //AlwaysAssert(worldAxes.nelements()==1,AipsError);
      //
      if (!none) {
	// Make an MFrequency and stick in record
	Record specRec, specRec1;
	Quantum<double> t1(world2(0), units(0));
	const SpectralCoordinate& sc0 = _csys->spectralCoordinate(i);
	MFrequency frequency(t1, sc0.frequencySystem());
	//
	MeasureHolder h(frequency);
	if (!h.toRecord(error, specRec1)) {
	  *_log << error << LogIO::EXCEPTION;
	} else {
	  specRec.defineRecord("frequency", specRec1);
	}
	//
	SpectralCoordinate sc(sc0);
	// Do velocity conversions and stick in MDOppler
	// Radio
	sc.setVelocity (std::string("km/s"), casacore::MDoppler::RADIO);
	Quantum<double> velocity;
	if (!sc.frequencyToVelocity(velocity, frequency)) {
	  *_log << sc.errorMessage() << LogIO::EXCEPTION;
	} else {
	  casacore::MDoppler v(velocity, casacore::MDoppler::RADIO);
	  MeasureHolder h(v);
	  if (!h.toRecord(error, specRec1)) {
	    *_log << error << LogIO::EXCEPTION;
	  } else {
	    specRec.defineRecord("radiovelocity", specRec1);
	  }
	}

	// Optical
	sc.setVelocity (std::string("km/s"), casacore::MDoppler::OPTICAL);
	if (!sc.frequencyToVelocity(velocity, frequency)) {
	  *_log << sc.errorMessage() << LogIO::EXCEPTION;
	} else {
	  casacore::MDoppler v(velocity, casacore::MDoppler::OPTICAL);
	  MeasureHolder h(v);
	  if (!h.toRecord(error, specRec1)) {
	    *_log << error << LogIO::EXCEPTION;
	  } else {
	    specRec.defineRecord("opticalvelocity", specRec1);
	  }
	}

	// beta (relativistic/true)
	sc.setVelocity (std::string("km/s"), casacore::MDoppler::BETA);
	if (!sc.frequencyToVelocity(velocity, frequency)) {
	  *_log << sc.errorMessage() << LogIO::EXCEPTION;
	} else {
	  casacore::MDoppler v(velocity, casacore::MDoppler::BETA);
	  MeasureHolder h(v);
	  if (!h.toRecord(error, specRec1)) {
	    *_log << error << LogIO::EXCEPTION;
	  } else {
	    specRec.defineRecord("betavelocity", specRec1);              }
	}

	// Fill spectral record
	rec.defineRecord("spectral", specRec);
      }
      spectralCount++;
    } else if (_csys->type(i) == Coordinate::STOKES) {
      if (!abs) {
	*_log << "It makes no sense to have a relative Stokes measure" << LogIO::EXCEPTION;
      }
      //AlwaysAssert(worldAxes.nelements()==1,AipsError);
      //
      if (!none) {
	const StokesCoordinate& coord0 = _csys->stokesCoordinate(i);
	StokesCoordinate coord(coord0);             // non-const
	std::string u;
	std::string s = coord.format(u, Coordinate::DEFAULT, world2(0),
				0, true, true, -1);
	rec.define("stokes", s);
      }
      stokesCount++;
    } else {
      *_log << "Cannot handle Coordinates of type " << _csys->showType(i) << LogIO::EXCEPTION;
    }
  }
  //
  if (directionCount > 1) {
    *_log << LogIO::WARN << "There was more than one DirectionCoordinate in the " << LogIO::POST;
    *_log << LogIO::WARN << "CoordinateSystem.  Only the last one is returned" << LogIO::POST;
  }
  if (spectralCount > 1) {
    *_log << LogIO::WARN << "There was more than one SpectralCoordinate in the " << LogIO::POST;
    *_log << LogIO::WARN << "CoordinateSystem.  Only the last one is returned" << LogIO::POST;
  }
  if (stokesCount > 1) {
    *_log << LogIO::WARN << "There was more than one StokesCoordinate in the " << LogIO::POST;
    *_log << LogIO::WARN << "CoordinateSystem.  Only the last one is returned" << LogIO::POST;
  }
  if (linearCount > 1) {
    *_log << LogIO::WARN << "There was more than one LinearCoordinate in the " << LogIO::POST;
    *_log << LogIO::WARN << "CoordinateSystem.  Only the last one is returned" << LogIO::POST;
  }
  if (tabularCount > 1) {
    *_log << LogIO::WARN << "There was more than one TabularCoordinate in the " << LogIO::POST;
    *_log << LogIO::WARN << "CoordinateSystem.  Only the last one is returned" << LogIO::POST;
  }
  //
  return rec;
}

int coordsys::findCoordinate (Coordinate::Type type, bool warn)
const
{
	  *_log << LogOrigin("coordsys", __func__);

  int afterCoord = -1;
  int c = _csys->findCoordinate(type, afterCoord);
  if (c<0) {
    *_log << "No coordinate of type " << Coordinate::typeToString(type)
	    << " in this CoordinateSystem" << LogIO::EXCEPTION;
  }
  //
  afterCoord = c;
  int c2 = _csys->findCoordinate(type, afterCoord);
  if (warn && c2 >= 0) {
    *_log << LogIO::WARN
       << "This CoordinateSystem has more than one coordinate of type "
       << Coordinate::typeToString(type) << LogIO::POST;
  }
  return c;
}

void coordsys::recordToWorldVector (Vector<double>& out, std::string& type,
                                    int c, const RecordInterface& rec) const
  //
  // The Record may hold any combination of "numeric", "quantity",
  // "measure" and "string".  They are all representations of the same
  // thing.  So we only need convert from one type to world double in
  // native units 
  //
{

	  *_log << LogOrigin("coordsys", __func__);

  bool done = false;
  if (rec.isDefined("numeric")) {
    out.resize(0);
    out = rec.asArrayDouble("numeric");     // Assumed native units
    type += "n";
    done = true;
  }
  //
  Vector<std::string> units;
  if (c < 0) {
    units = _csys->worldAxisUnits();
  } else {
    units = _csys->coordinate(c).worldAxisUnits();
  }
  //
  if (rec.isDefined("quantity")) {
    if (!done) {
      const RecordInterface& recQ = rec.asRecord("quantity");
      out.resize(0);
      out = quantumVectorRecordToVectorDouble (recQ, units);
      done = true;
    }
    type += "q";
  }
  //
  if (rec.isDefined("measure")) {
    if (!done) {
      const RecordInterface& recM = rec.asRecord("measure");
      Vector<double> tmp = measuresToWorldVector (recM);
      if (c < 0) {
	out.resize(0);
	out = tmp;
      } else {
	Vector<int> worldAxes = _csys->worldAxes(c);
	out.resize(worldAxes.nelements());
	for (unsigned int i=0; i<worldAxes.nelements(); i++) {
	  out(i) = tmp(worldAxes(i));
	}
      }
      done = true;
    }
    type += "m";
  }
  //
  if (rec.isDefined("string")) {
    if (!done) {
      Vector<std::string> world = rec.asArrayString("string");
      out.resize(0);
      out = stringToWorldVector (*_log, world, units);
      done = true;
    }
    type += "s";
  }
  //
  if (rec.isDefined("quantum")) {
    if (!done) {
      const RecordInterface& recQ = rec.asRecord("quantum");
      out.resize(0);
      out = quantumRecordToVectorDouble (recQ, units);
      done = true;
    }
    type += "q";
  }
  //
  if (rec.isDefined("qstring")) {
    if (!done) {
      std::string world = rec.asString("qstring");
      out.resize(1);
      QuantumHolder qh;
      std::string error;
      if (!qh.fromString(error, world)) {
	*_log << LogIO::SEVERE << "Error " << error
		<< " converting string quantity" << LogIO::POST;
      }
      casacore::Quantity q = qh.asQuantity();
      out[0]=q.getValue(Unit(units(0))); // always gives the correct unit?
      done = true;
    }
    type += "s";
  }

  //
  if (!done) {
    std::ostringstream os;
    os << rec;
    *_log << "Unrecognized format for world coordinate " << endl
	    << "Rec=[" << os.str() << "]" << LogIO::EXCEPTION;
  }
}

Vector<double> 
coordsys::quantumVectorRecordToVectorDouble (const RecordInterface& recQ,
					     const Vector<std::string>& units) const
  //
  // Convert vector to world double in native units
  //
{
	 *_log << LogOrigin("coordsys", __func__);
	Record recQ2;
  QuantumHolder h;
  std::string error;
  Quantum<double> q;
  const unsigned int n = recQ.nfields();
  Vector<double> worldIn(n);
  if (n != units.size()) {
    *_log << "Number of axes must equal number of fields in record!"
	    << LogIO::EXCEPTION;
  }
  //
  for (unsigned int i=0; i<n; i++) {
    recQ2 = recQ.asRecord(i);
    if (!h.fromRecord(error, recQ2)) {
      *_log << error << LogIO::EXCEPTION;
    }
    q = h.asQuantumDouble();
    worldIn(i) = q.getValue(Unit(units(i)));
  }
  return worldIn;
}

Vector<double> 
coordsys::quantumRecordToVectorDouble (const RecordInterface& recQ,
				       const Vector<std::string>& units) const
  // Convert quantum to world double in native units
{
  // Vector<Double> worldIn(1);
  //  casacore::Quantity q(recQ.asDouble("value"), recQ.asString("unit"));
  //  worldIn[0]=q.getValue(Unit(units(0)));
  //  return worldIn;
  Vector<double> worldIn;
  QuantumHolder qh;
  std::string error;
  if (!qh.fromRecord(error, recQ)) {
    *_log << LogIO::WARN
	    << "Failed to get quantity from input record because of "
	    << error << LogIO::POST;
    return worldIn;
  }
  if (qh.isQuantity()) {
    worldIn.resize(1);
    casacore::Quantity q(qh.asQuantity());
    //worldIn[0]=q.getValue(q.getUnit());
    worldIn[0]=q.getValue(Unit(units(0)));
    return worldIn;
  } else {
    if (qh.isQuantumVectorDouble()) {
      Quantum<Vector<double> > q(qh.asQuantumVectorDouble());
      unsigned int n = q.getValue().size();
      worldIn.resize(n);
      //for (uInt i=0; i < n; i++) worldIn[i]=(q.getValue(q.getUnit()))[i];
      for (unsigned int i=0; i < n; i++) worldIn[i]=(q.getValue(Unit(units(i))))[i];
      return worldIn;
    } else {
      *_log << LogIO::WARN
	      << "Unexpected record input to quantumRecordToVectorDouble()"
	      << LogIO::POST;
    }
  }
  return worldIn;
}


Vector<double> 
coordsys::measuresToWorldVector (const RecordInterface& rec) const
  //
  // Units are converted to those of the CoordinateSystem
  // The record may contain one or more measures
  // Missing values are given the referenceValue
  //
{
	  *_log << LogOrigin("coordsys", __func__);

  // The record will have fields from 'direction', 'spectral',
  // 'stokes', 'linear', 'tabular'
  int ic, afterCoord;
  Vector<double> world(_csys->referenceValue().copy());
  std::string error;
  //
  if (rec.isDefined("direction")) {
    afterCoord = -1;
    ic = _csys->findCoordinate(Coordinate::DIRECTION, afterCoord);
    if (ic >=0) {
      Vector<int> worldAxes = _csys->worldAxes(ic);
      const RecordInterface& rec2 = rec.asRecord("direction");
      MeasureHolder h;
      if (!h.fromRecord(error, rec2)) {
	*_log << error << LogIO::EXCEPTION;
      }
      //
      casacore::MDirection d = h.asMDirection();
      const DirectionCoordinate dc = _csys->directionCoordinate (ic);
      Vector<std::string> units = dc.worldAxisUnits();
      const MVDirection mvd = d.getValue();
      Quantum<double> lon = mvd.getLong(Unit(units(0)));
      Quantum<double> lat = mvd.getLat(Unit(units(1)));
      // Fill output
      world(worldAxes(0)) = lon.getValue();
      world(worldAxes(1)) = lat.getValue();
    } else {
      *_log << LogIO::WARN
	      << "There is no direction coordinate in this Coordinate System"
	      << endl;
      *_log << LogIO::WARN
	      << "However, the world record you are converting contains "
	      << endl;
      *_log << LogIO::WARN << "a direction field.  " << LogIO::POST;
    }
  }
  //
  if (rec.isDefined("spectral")) {
    afterCoord = -1;
    ic = _csys->findCoordinate(Coordinate::SPECTRAL, afterCoord);
    if (ic >=0) {
      Vector<int> worldAxes = _csys->worldAxes(ic);
      const RecordInterface& rec2 = rec.asRecord("spectral");
      if (rec2.isDefined("frequency")) {
	const RecordInterface& rec3 = rec2.asRecord("frequency");
	MeasureHolder h;
	if (!h.fromRecord(error, rec3)) {
	  *_log << error << LogIO::EXCEPTION;
	}
	//
	MFrequency f = h.asMFrequency();
	const SpectralCoordinate sc = _csys->spectralCoordinate (ic);
	Vector<std::string> units = sc.worldAxisUnits();
	world(worldAxes(0)) = f.get(units(0)).getValue();
      } else {
	*_log << "This spectral record does not contain a frequency field"
		<< LogIO::EXCEPTION;
      }
    } else {
      *_log << LogIO::WARN
	      << "There is no spectral coordinate in this Coordinate System"
	      << endl;
      *_log << LogIO::WARN
	      << "However, the world record you are converting contains "
	      << endl;
      *_log << LogIO::WARN << "a spectral field.  " << LogIO::POST;
    }
  }
  //
  if (rec.isDefined("stokes")) {
    afterCoord = -1;
    ic = _csys->findCoordinate(Coordinate::STOKES, afterCoord);
    if (ic >=0) {
      Vector<int> worldAxes = _csys->worldAxes(ic);
      Stokes::StokesTypes type = Stokes::type(rec.asString("stokes"));
      const StokesCoordinate sc = _csys->stokesCoordinate (ic);
      //
      int pix;
      Vector<double> p(1), w(1);
      if (!sc.toPixel (pix, type)) {
	*_log << sc.errorMessage() << LogIO::EXCEPTION;
      } else {
	p(0) = pix;
	if (!sc.toWorld (w, p)) {
	  *_log << sc.errorMessage() << LogIO::EXCEPTION;
	}
      }
      //
      world(worldAxes(0)) = w(0);
    } else {
      *_log << LogIO::WARN
	      << "There is no stokes coordinate in this CoordinateSystem"
	      << endl;
      *_log << LogIO::WARN
	      << "However, the world record you are converting contains "
	      << endl;
      *_log << LogIO::WARN << "a stokes field.  " << LogIO::POST;
    }
  }
  //
  if (rec.isDefined("linear")) {
    afterCoord = -1;
    ic = _csys->findCoordinate(Coordinate::LINEAR, afterCoord);
    if (ic >=0) {
      Vector<int> worldAxes = _csys->worldAxes(ic);
      const LinearCoordinate lc = _csys->linearCoordinate (ic);
      Vector<double> w =
	quantumVectorRecordToVectorDouble (rec.asRecord("linear"),
					   lc.worldAxisUnits());
      //
      for (unsigned int i=0; i<w.nelements(); i++) {
	world(worldAxes(i)) = w(i);
      }
    } else {
      *_log << LogIO::WARN
	      << "There is no linear coordinate in this CoordinateSystem"
	      << endl;
      *_log << LogIO::WARN
	      << "However, the world record you are converting contains "
	      << endl;
      *_log << LogIO::WARN << "a linear field.  " << LogIO::POST;
    }
  }
  //
  if (rec.isDefined("tabular")) {
    afterCoord = -1;
    ic = _csys->findCoordinate(Coordinate::TABULAR, afterCoord);
    if (ic >=0) {
      Vector<int> worldAxes = _csys->worldAxes(ic);
      QuantumHolder h;
      std::string error;
      if (!h.fromRecord(error, rec.asRecord("tabular"))) {
	*_log << error << LogIO::EXCEPTION;
      }
      //
      const TabularCoordinate tc = _csys->tabularCoordinate (ic);
      std::string units = tc.worldAxisUnits()(0);
      Quantum<double> q = h.asQuantumDouble();
      //
      world(worldAxes(0)) = q.getValue(Unit(units));
    } else {
      *_log << LogIO::WARN
	      << "There is no tabular coordinate in this Coordinate System"
	      << endl;
      *_log << LogIO::WARN
	      << "However, the world record you are converting contains "
	      << endl;
      *_log << LogIO::WARN << "a tabular field.  " << LogIO::POST;
    }
  }
  //
  //
  return world;
}

Vector<double> 
coordsys::stringToWorldVector (LogIO& os, const Vector<std::string>& world,
			       const Vector<std::string>& units) const{

  Vector<double> world2 = _csys->referenceValue();
  int coordinate, axisInCoordinate;
  const unsigned int nIn = world.nelements();
  for (unsigned int i=0; i<nIn; i++) {
    _csys->findWorldAxis(coordinate, axisInCoordinate, i);
    Coordinate::Type type = _csys->type(coordinate);
    //
    if (type==Coordinate::DIRECTION) {
      Quantum<double> val;
      if (!MVAngle::read(val, world(i))) {
	os << "Failed to convert string formatted world direction "
	   << world << " to double"  << LogIO::EXCEPTION;
      }
      world2(i) = val.getValue(Unit(units(i)));
    } else if (type==Coordinate::STOKES) {
      Stokes::StokesTypes type2 = Stokes::type(world(i));
      world2(i) = StokesCoordinate::toWorld(type2);
    } else {
      Quantum<double> val;
      if (!Quantum<double>::read(val, world(i))) {
	os << "Failed to convert string formatted world "
	   << world << " to double"  << LogIO::EXCEPTION;
      }
      world2(i) = val.getValue(Unit(units(i)));
    }
  }
  //
  return world2;
}

void coordsys::copyWorldAxes (Vector<double>& out,
			      const Vector<double>& in, int c) const
{
  Vector<int> worldAxes = _csys->worldAxes(c);
  for (unsigned int i=0; i<worldAxes.nelements(); i++) {
    out(worldAxes(i)) = in(i);
  }
}

void coordsys::trim (Vector<double>& inout,
                     const Vector<double>& replace) const
{
  const int nIn = inout.nelements();
  const int nOut = replace.nelements();
  Vector<double> out(nOut);
  for (int i=0; i<nOut; i++) {
    if (i > nIn-1) {
      out(i) = replace(i);
    } else {
      out(i) = inout(i);
    }
  }
  inout.resize(nOut);
  inout = out;
}

void coordsys::setDirectionCode(
    const std::string& code, bool adjust
) {
    _setup(__func__);
    // Exception if type not found
    auto ic = findCoordinate (Coordinate::DIRECTION, true);
    // Convert type
    std::string code2 = code;
    casacore::MDirection::Types typeTo;
    casacore::ToUpperCaseInPlace(code2);
    if (!casacore::MDirection::getType(typeTo, code2)) {
        *_log << "Invalid direction code '" << code
            << "' given. Allowed are : " << endl;
        for (unsigned int i=0; i<casacore::MDirection::N_Types; i++) {
            *_log << "  " << casacore::MDirection::showType(i) << endl;
        }
	    *_log << LogIO::EXCEPTION;
    }
    // Bug out if nothing to do
    auto dirCoordFrom(_csys->directionCoordinate(ic));  // Copy
    if (dirCoordFrom.directionType() == typeTo) return;
    auto unitsFrom = dirCoordFrom.worldAxisUnits();
    auto radUnits = Vector<std::string>(2, "rad");
    ThrowIf (
        ! dirCoordFrom.setWorldAxisUnits(radUnits),
        "Failed to set radian units for DirectionCoordinate"
    );
    // Create output DirectionCoordinate
    auto refValFrom = dirCoordFrom.referenceValue();
    auto refPixFrom = dirCoordFrom.referencePixel();
    auto incrFrom = dirCoordFrom.increment();
    DirectionCoordinate dirCoordTo(
        typeTo, dirCoordFrom.projection(), refValFrom(0), refValFrom(1),
        incrFrom(0), incrFrom(1), dirCoordFrom.linearTransform(),
        refPixFrom(0), refPixFrom(1)
    );
    if (adjust) {
        casacore::MDirection::Convert machine;
        const auto& obsInfo = _csys->obsInfo();
        auto madeMachine = CoordinateUtil::makeDirectionMachine(
            *_log, machine, dirCoordTo,
            dirCoordFrom, obsInfo, obsInfo
	    );
        if (madeMachine) {
            MVDirection mvdTo, mvdFrom;
            if (dirCoordFrom.toWorld (mvdFrom, refPixFrom)) {
                mvdTo = machine(mvdFrom).getValue();
                Vector<double> referenceValueTo(2);
                referenceValueTo(0) = mvdTo.getLong();
                referenceValueTo(1) = mvdTo.getLat();
                ThrowIf(
                    ! dirCoordTo.setReferenceValue(referenceValueTo),
                    dirCoordTo.errorMessage()
	          );
	        }
            ThrowIf(
                ! dirCoordTo.setWorldAxisUnits(unitsFrom),
                dirCoordTo.errorMessage()
	        );
	    }
	}
    _csys->replaceCoordinate(dirCoordTo, ic);
}

void coordsys::setSpectralCode (const std::string& code, bool adjust)
{
  // Exception if type not found
  int ic = findCoordinate (Coordinate::SPECTRAL, true);
  // Convert type String to enum
  *_log << LogOrigin("coordsys", "setSpectralCode");
  MFrequency::Types typeTo;
  std::string code2 = code;
  casacore::ToUpperCaseInPlace(code2);
  if (!MFrequency::getType(typeTo, code2)) {
    *_log << "Invalid frequency code '" << code
	    << "' given. Allowed are : " << endl;
    for (unsigned int i=0; i<MFrequency::N_Types; i++)
      *_log << "  " << MFrequency::showType(i) << endl;
    *_log << LogIO::EXCEPTION;
  }

  // Get Spectral Coordinate
  SpectralCoordinate specCoordTo(_csys->spectralCoordinate(ic));  // Copy

  // Bug out if nothing to do
  if (specCoordTo.frequencySystem() == typeTo) return;

  // Set new value
  specCoordTo.setFrequencySystem(typeTo);

  // Now adjust reference value if adjust is required
  if (adjust) {
    // Generate to/from Coordinate and CoordinateSystem and set new type
    const CoordinateSystem& cSysFrom = *_csys;
    const SpectralCoordinate specCoordFrom(cSysFrom.spectralCoordinate(ic));
    //
    CoordinateSystem cSysTo(cSysFrom);
    cSysTo.replaceCoordinate(specCoordTo, ic);
    //
    MFrequency::Convert machine;
    CoordinateUtil::makeFrequencyMachine(*_log, machine, ic, ic,
					 cSysTo, cSysFrom);
    //
    if (!machine.isNOP()) {
      MVFrequency mvfTo, mvfFrom;
      Vector<double> refPixFrom = specCoordFrom.referencePixel();
      bool ok = specCoordFrom.toWorld (mvfFrom, refPixFrom(0));
      if (ok) {
	mvfTo = machine(mvfFrom).getValue();
	Vector<double> refValTo = specCoordTo.referenceValue();
	refValTo(0) = mvfTo.getValue();
	//
	Vector<std::string> unitsTo(1);
	unitsTo = std::string("Hz");
	if (!specCoordTo.setWorldAxisUnits(unitsTo)) {
	  *_log << specCoordTo.errorMessage() << LogIO::EXCEPTION;
	}
	if (!specCoordTo.setReferenceValue(refValTo)) {
	  *_log << specCoordTo.errorMessage() << LogIO::EXCEPTION;
	}
	if (!specCoordTo.setWorldAxisUnits(specCoordFrom.worldAxisUnits()))
	  {
	    *_log << specCoordTo.errorMessage() << LogIO::EXCEPTION;
	  }
      }
    }
  }

  // Replace coordinate in CoordinateSystem
  _csys->replaceCoordinate(specCoordTo, ic);
}

Record coordsys::toWorldRecord (const Vector<double>& pixel,
                                const std::string& format)
{
	  _setup(__func__);
  //
  Vector<double> pixel2 = pixel.copy();
  //  if (pixel2.nelements()>0) pixel2 -= 1.0;        // 0-rel
  trim(pixel2, _csys->referencePixel());

  // Convert to world
  Vector<double> world;
  Record rec;
  if (_csys->toWorld (world, pixel2)) {
    bool isAbsolute = true;
    bool showAsAbsolute = true;
    int c = -1;
    rec = worldVectorToRecord (world, c, format, isAbsolute, showAsAbsolute);
  } else {
    *_log << _csys->errorMessage() << LogIO::EXCEPTION;
  }
  return rec;
}

Record coordsys::absRelRecord (LogIO& os, const RecordInterface& recIn,
			       bool isWorld, bool absToRel)
{
  Record recIn2;
  Vector<double> value, value2;
  if (isWorld) {
    std::string format;
    int c = -1;
    recordToWorldVector (value, format, c, recIn);
    bool isAbsolute = false;
    if (absToRel) {
      trim(value, _csys->referenceValue());
      _csys->makeWorldRelative (value);
      isAbsolute = false;
    } else {
      Vector<double> zero(_csys->nWorldAxes(),0.0);
      trim(value, zero);
      _csys->makeWorldAbsolute (value);
      isAbsolute = true;
    }
    //
    bool showAsAbsolute = isAbsolute;
    recIn2 = worldVectorToRecord (value, c, format,
				  isAbsolute, showAsAbsolute);
  } else {
    if (recIn.isDefined("numeric")) {
      value = recIn.asArrayDouble("numeric");
    } else {
      os << "Input does not appear to be a pixel coordinate" << LogIO::EXCEPTION;
    }
    if (absToRel) {
      //value -= 1.0;                      // make 0-rel
      trim(value, _csys->referencePixel());
      _csys->makePixelRelative (value);
    } else {
      Vector<double> zero(_csys->nPixelAxes(),0.0);
      trim(value, zero);
      _csys->makePixelAbsolute (value);
      //value += 1.0;                      // make 1-rel
    }
    recIn2.define("numeric", value);
  }
  //
  return recIn2;
}

int
coordsys::isValueWorld(casac::variant& value, int shouldBeWorld,
		       bool verbose)
{
  // value         - the value, may have attribute 'pw_type' to tell us
  //                 whether its world or pixel.  If not, we might be
  //                 able to work it out from the type
  // shouldBeWorld - the value is expected to be a world value. if unset (-1)
  //                 it means we rely on the attribute
  // return values 1:True, 0:False, -1:Fail
  {
	  _setup(__func__);

    int fail = -1;

    if (value.type() == ::casac::variant::BOOLVEC) { // value is unset
      if (shouldBeWorld == -1) { // shouldBeWorld is unset
	*_log << LogIO::SEVERE
		<< "Cannot discern whether value is pixel or world"
		<< LogIO::POST;
	return fail;
      } else {
	return shouldBeWorld;
      }
    }

    std::unique_ptr<Record> rec(nullptr);
    if(value.type() == ::casac::variant::RECORD) {
      rec.reset(toRecord(value.asRecord()));
    }

    //
    if (shouldBeWorld == -1) { // shouldBeWorld is unset
      if (rec && rec->isDefined("pw_type")) {
	if (rec->asString("pw_type") == "world") {
	  return 1;
	} else {
	  return 0;
	}
      } else {
	if (value.type() == ::casac::variant::STRING ||
	    value.type() == ::casac::variant::RECORD) {
	  return 1;
	} else {
	  *_log << LogIO::SEVERE
		  << "Cannot discern whether value is pixel or world"
		  << LogIO::POST;
	  return fail;
	}
      }
    } else {
      bool sbw = shouldBeWorld;
      if (rec && rec->isDefined("pw_type")) {
	if (sbw && (rec->asString("pw_type")!="world")) {
	  if (verbose) {
	    *_log << LogIO::WARN
		    << "Value appears to be pixel but world over-ride will be honoured"
		    << LogIO::POST;
	  }
	} else if (!sbw  && (rec->asString("pw_type")!="pixel")) {
	  if (value.type() == ::casac::variant::STRING ||
	      value.type() == ::casac::variant::RECORD) {
	    *_log << LogIO::SEVERE
		<< "Value must be of numeric type to be a pixel coordinate"
		<< LogIO::POST;
	    return fail;
	  } else {
	    *_log << LogIO::WARN
		    << "Value appears to be world but pixel over-ride will be honoured."
		    << LogIO::POST;
	  }
	}
      } else {
	if (!sbw) {
	  if (value.type() == ::casac::variant::STRING) {
	    // We may be able to convert a string to numeric (as needed for pixel)
	    if (verbose) {
	      *_log << LogIO::WARN
		      << "Value appears to be world but pixel over-ride will be honoured"
		      << LogIO::POST;
	    }
	  } else if (value.type() == ::casac::variant::RECORD) {
	    // We can't convert these to numeric
	    *_log << LogIO::SEVERE
		    << "Value is a world coordinate (quantity/record), but pixel (numeric) expected"
		    << LogIO::POST;
	    return fail;
	  }
	}
      }
      return sbw;
    }
  }
}

bool
coordsys::checkAbsRel(casac::variant& value, bool shouldBeAbs)
{
	  _setup(__func__);

  if (value.type() == ::casac::variant::RECORD) {
    //    ::casac::record crec = value.asRecord();
    std::unique_ptr<Record> rec(toRecord(value.asRecord()));
    if(rec->isDefined("ar_type")) {
      std::string s;
      int fn = rec->fieldNumber("ar_type");
      if (rec->dataType(fn) == TpString) {
	rec->get(fn, s);
      }
      if (shouldBeAbs && !s.empty()) {
	if (s == "relative") {
	  *_log << LogIO::SEVERE
		  << "The value is relative, not absolute', origin='coordsys.checkAbsRel"
		  << LogIO::EXCEPTION;
	  return false;
	}
      } else {
	if (s == "absolute") {
	  *_log << LogIO::SEVERE
		  << "The value is absolute, not relative', origin='coordsys.checkAbsRel"
		  << LogIO::EXCEPTION;
	  return false;
	}
      }
    }
  }
  return true;
}

Record *
coordsys::coordinateValueToRecord(const ::casac::variant& value, bool isWorld,
				  bool isAbs, bool first)
  //
  // This function looks at the type of value and fills a record
  // holding 'numeric', 'string', 'quantity', 'measure' with that
  // value.  The value may itself be a record holding any/all of these
  // fields (they must all be representations of the same world
  // coordinate)
  //
  // You can choose to return just the first value found (first=T) or
  // all of them in the case that value is a record
  //
  // isWorld says the value has been checked to be a world value, or
  // user over-ride specifies that it is world and can be converted to
  // world
  //
  // isAbs says the value is expected to be absolute, else relative.
  //
  // If value is unset, the reference pixel/value is used.  Otherwise,
  // missing axes are padded in the C++.
  //
{
	  _setup(__func__);

  Record *rec = new Record();

  if (value.type() == ::casac::variant::BOOLVEC) { // value is unset
    if (isWorld) {
      if (isAbs) {
	Vector<double> refVal;
	refVal = _csys->referenceValue();
	int c = -1;
	std::string format("n");
	bool isAbsolute = true;
	bool showAsAbsolute = true;
	*rec = worldVectorToRecord (refVal, c, format, isAbsolute, showAsAbsolute);
	rec->define("pw_type", "world");
	rec->define("ar_type", "absolute");
      } else {
	int naxes = _csys->nWorldAxes();
	Array<float> arr(IPosition(naxes),0.0F);
	rec->define(RecordFieldId("numeric"), arr);
      }
    } else {
      if (isAbs) {
	Vector<double> crpix = _csys->referencePixel();
	rec->define(RecordFieldId("numeric"), crpix);
	rec->define("pw_type","pixel");
	rec->define("ar_type","absolute");
      } else {
	int naxes = _csys->nPixelAxes();
	Array<float> arr(IPosition(naxes),0.0F);
	rec->define(RecordFieldId("numeric"), arr);
      }
    }
    return rec;
  }
  ::casac::variant tmpv(value);
  if (value.type() == ::casac::variant::DOUBLE) {
    rec->define(RecordFieldId("numeric"), tmpv.asDouble());
    return rec;
  }
  if (value.type() == ::casac::variant::DOUBLEVEC) {
    Vector<double> d(tmpv.asDoubleVec());
    rec->define(RecordFieldId("numeric"), d);
    return rec;
  }
  if (value.type() == ::casac::variant::INTVEC) {
    Vector<double> d(tmpv.asDoubleVec());
    rec->define(RecordFieldId("numeric"), d);
    return rec;
  }
  if (value.type() == ::casac::variant::STRING) {
    if (isWorld) {
      // Don't split e.g. '1 km 20 m' into a vector.
      std::string s = tmpv.asString();
      int maxn=50;
      std::string *sa = new std::string[maxn];
      std::string sep = " ";
      int n = split(s, sa, maxn, sep);
      if (n==1) {
	rec->define("qstring", s); // quantum string such as '4kHz'
      } else {
	Vector<std::string> sarr(n);
	for (int i=0; i < n; i++) sarr[i]=sa[i];
	RecordDesc rd;
	rd.addField("string", TpArrayString, IPosition(1,n));
	delete rec;
	rec = new Record(rd);
	rec->define("string", sarr);
      }
       delete [] sa;
    } else {
      // Convert to numeric e.g. "1 20" -> [1,20]
      //tovector(value, 'double');  NEEDS WORK HERE!!!
      //rec->define(RecordFieldId("numeric"),value);
    }
    return rec;
  }
  if (value.type() == ::casac::variant::STRINGVEC) {
    Vector<std::string> sarr = toVectorString(value.toStringVec());
    int n = sarr.size();
    RecordDesc rd;
    rd.addField("string", TpArrayString, IPosition(1,n));
    delete rec;
    rec = new Record(rd);
    rec->define("string", sarr);
    return rec;
  }
  // variant doesn't support quantity yet
  //if (value.type() == ::casac::variant::QUANTITY) {
  //  if (!isWorld) {
  //    *_log << LogIO::SEVERE
  //            << "Pixel coordinate must be numeric" << LogIO::POST;
  //   return rec;
  //  }
  //  rec->define(RecordFieldId("quantity"),
  //    defaultcoordsyssupport.valuetovectorquantum(value, singlevector=T));
  //  if (is_fail(rec.quantity)) fail;
  //  return rec;
  //}
  if (value.type() == ::casac::variant::RECORD) {
    // Catch r := cs.toworld (value, 'nqms') style where r is a record
    // with fields including 'measure'
    bool none = true;
    delete rec;
    rec = toRecord(tmpv.asRecord());
    if (rec->isDefined("numeric")) {
      if (first) return rec;
      none = false;
    }
    if (rec->isDefined("measure")) {
      if (first) return rec;
      if (!isWorld) {
	*_log << LogIO::SEVERE
		<< "Pixel coordinate must be numeric not a measure"
		<< LogIO::POST;
	delete rec;
	rec = 0;
	return rec;
      }
      none = false;
    }
    if (rec->isDefined("quantity")) {
      if (first) return rec;
      if (!isWorld) {
	*_log << LogIO::SEVERE
		<< "Pixel coordinate must be numeric not a quantity"
		<< LogIO::POST;
	delete rec;
	rec = 0;
	return rec;
      }
      none = false;
    }
    if (rec->isDefined("string")) {
      if (first) return rec;
      if (!isWorld) {
	//           rec.numeric := dms.tovector(value.string, 'double');
	// NEEDS WORK HERE
      }
      none = false;
    }

    // Assumes the record is a measure...
    if (none) {
      if (!isWorld) {
	*_log << LogIO::WARN
		<< "Pixel coordinate must be numeric not a measure"
		<< LogIO::POST;
	delete rec;
	rec = 0;
	return rec;
      }
      RecordDesc rd;
      rd.addField("measure", TpRecord);
      delete rec;
      rec = new Record(rd);
      std::unique_ptr<Record> tmpRec(toRecord(tmpv.asRecord()));
      rec->defineRecord("measure", *tmpRec);
    }
    return rec;

    /*
    // Assumes the record is a quantity
    Record tmpR = *toRecord(tmpv.asRecord());
    if (none) {
      if (!isWorld) {
	*_log << LogIO::SEVERE
		<< "Pixel coordinate must be numeric" << LogIO::POST;
	delete rec;
	rec = 0;
	return rec;
      }
      RecordDesc rd;
      rd.addField("quantum", TpRecord);
      rec = new Record(rd);
      rec->defineRecord("quantum", *toRecord(tmpv.asRecord()));
    }
    return rec;
    */
  }
  return rec;
}

} // casac namespace
