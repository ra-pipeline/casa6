#include <string>

/***
 * Framework independent implementation file for vpmanager...
 *
 * Implement the vpmanager component here.
 * 
 * // TODO: WRITE YOUR DESCRIPTION HERE! 
 *
 * @author
 * @version 
 ***/

#include <iostream>
#include <vpmanager_cmpt.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/OS/Path.h>
#include <casacore/casa/OS/Directory.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/casa/Quanta.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/casa/Quanta/MVFrequency.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <synthesis/MeasurementEquations/VPManager.h>
#include <synthesis/MeasurementEquations/AntennaResponses.h>
#include <casacore/casa/Utilities/Regex.h>

using namespace std;
using namespace casacore;
using namespace casa;

using namespace casacore;
namespace casac {

vpmanager::vpmanager()
{

  VPManager::Instance();
  itsLog = new LogIO();

}

vpmanager::~vpmanager()
{
  if(itsLog) delete itsLog;
  itsLog=0;
}

bool
vpmanager::saveastable(const std::string& tablename)
{
  bool rstat=false;
  try{
    rstat=VPManager::Instance()->saveastable(std::string(tablename));
  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;
}

bool
vpmanager::loadfromtable(const std::string& tablename)
{
  bool rstat=false;
  try{
    rstat=VPManager::Instance()->loadfromtable(std::string(tablename));

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;
}

bool
vpmanager::summarizevps(const bool verbose)
{
  bool rstat=false;

  try {
    rstat = VPManager::Instance()->summarizevps(verbose);
  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;
}


//TODO!
// list
// vpmanager::list_known_telescopes()
// {
//   return me.   // Use pbmath instead.
// }

::casac::record*
vpmanager::setcannedpb(const std::string& telescope, const std::string& othertelescope, const bool dopb, const std::string& commonpb, const bool dosquint, const ::casac::variant& paincrement, const bool usesymmetricbeam)
{
  ::casac::record* r=0;
  try{
    casacore::Quantity pai;
    if(toCasaString(paincrement)==std::string(""))
      pai=casacore::Quantity(720,"deg");
    else
      pai=casaQuantity(paincrement);

    casacore::Record rec;
    VPManager::Instance()->setcannedpb(std::string(telescope), std::string(othertelescope), dopb, std::string(commonpb),
			dosquint, pai, usesymmetricbeam, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

::casac::record*
vpmanager::setpbairy(const std::string& telescope, const std::string& othertelescope, const bool dopb, const ::casac::variant& dishdiam, const ::casac::variant& blockagediam, const  ::casac::variant& maxrad, const ::casac::variant& reffreq, const ::casac::variant& squintdir, const ::casac::variant& squintreffreq, const bool dosquint, const ::casac::variant& paincrement, const bool usesymmetricbeam)
{

  ::casac::record* r=0;
  try{
    casacore::Quantity rf;
    if(toCasaString(reffreq)==std::string(""))
      rf=casacore::Quantity(1.0,"GHz");
    else
      rf=casaQuantity(reffreq);
    casacore::Quantity srf;
    if(toCasaString(squintreffreq)==std::string(""))
      srf=casacore::Quantity(1.0,"GHz");
    else
      srf=casaQuantity(squintreffreq);
    casacore::Quantity pai;
    if(toCasaString(paincrement)==std::string(""))
      pai=casacore::Quantity(720,"deg");
    else
      pai=casaQuantity(paincrement);
    casacore::MDirection sdir;
    if(toCasaString(squintdir)==std::string(""))
      sdir=casacore::MDirection(casacore::Quantity(0,"deg"),casacore::Quantity(0,"deg")) ;
    else
      casaMDirection(squintdir, sdir);
    casacore::Quantity dd;
    if(toCasaString(dishdiam)==std::string(""))
      dd=casacore::Quantity(25.0,"m");
    else
      dd=casaQuantity(dishdiam);
    casacore::Quantity bd;
    if(toCasaString(blockagediam)==std::string(""))
      bd=casacore::Quantity(2.5,"m");
    else
      bd=casaQuantity(blockagediam);
    casacore::Quantity mr;
    if(toCasaString(maxrad)==std::string(""))
      mr=casacore::Quantity(0.8,"deg");
    else
      mr=casaQuantity(maxrad);
    casacore::Record rec;
    VPManager::Instance()->setpbairy(std::string(telescope), std::string(othertelescope), dopb, dd, bd,
		      mr, rf, sdir, srf, dosquint, pai, usesymmetricbeam, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

::casac::record*
vpmanager::setpbcospoly(const std::string& telescope, const std::string& othertelescope, const bool dopb, const std::vector<double>& coeff, const std::vector<double>& scale, const ::casac::variant& maxrad, const ::casac::variant& reffreq, const std::string& isthispb, const ::casac::variant& squintdir, const ::casac::variant& squintreffreq, const bool dosquint, const ::casac::variant& paincrement, const bool usesymmetricbeam)
{
  ::casac::record* r=0;
  try{
    casacore::Quantity mr;
    if(toCasaString(maxrad)==std::string(""))
      mr=casacore::Quantity(0.8,"deg");
    else
      mr=casaQuantity(maxrad);
    casacore::Quantity rf;
    if(toCasaString(reffreq)==std::string(""))
      rf=casacore::Quantity(1.0,"GHz");
    else
      rf=casaQuantity(reffreq);
    casacore::MDirection sdir;
    if(toCasaString(squintdir)==std::string(""))
      sdir=casacore::MDirection(casacore::Quantity(0,"deg"),casacore::Quantity(0,"deg")) ;
    else
      casaMDirection(squintdir, sdir);
    casacore::Quantity srf;
    if(toCasaString(squintreffreq)==std::string(""))
      srf=casacore::Quantity(1.0,"GHz");
    else
      srf=casaQuantity(squintreffreq);
    casacore::Quantity pai;
    if(toCasaString(paincrement)==std::string(""))
      pai=casacore::Quantity(720,"deg");
    else
      pai=casaQuantity(paincrement);
    casacore::Record rec;
    casacore::Vector<double> const coeffV(coeff);
    casacore::Vector<double> const scaleV(scale);
    VPManager::Instance()->setpbcospoly(std::string(telescope), std::string(othertelescope), dopb,
			 coeffV, scaleV, mr, rf, isthispb, sdir, srf,
			 dosquint, pai, usesymmetricbeam, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

::casac::record*
vpmanager::setpbgauss(const std::string& telescope, const std::string& othertelescope, const bool dopb, const ::casac::variant& halfwidth, const ::casac::variant& maxrad, const ::casac::variant& reffreq, const std::string& isthispb, const ::casac::variant& squintdir, const ::casac::variant& squintreffreq, const bool dosquint, const ::casac::variant& paincrement, const bool usesymmetricbeam)
{

  ::casac::record* r=0;

  try{
    casacore::Quantity rf;
    if(toCasaString(reffreq)==std::string(""))
      rf=casacore::Quantity(1.0,"GHz");
    else
      rf=casaQuantity(reffreq);
    casacore::Quantity srf;
    if(toCasaString(squintreffreq)==std::string(""))
      srf=casacore::Quantity(1.0,"GHz");
    else
      srf=casaQuantity(squintreffreq);
    casacore::Quantity pai;
    if(toCasaString(paincrement)==std::string(""))
      pai=casacore::Quantity(720,"deg");
    else
      pai=casaQuantity(paincrement);
    casacore::MDirection sdir;
    if(toCasaString(squintdir)==std::string(""))
      sdir=casacore::MDirection(casacore::Quantity(0,"deg"),casacore::Quantity(0,"deg")) ;
    else
      casaMDirection(squintdir, sdir);
    casacore::Quantity hw;
    if(toCasaString(halfwidth)==std::string(""))
      hw=casacore::Quantity(0.5,"deg");
    else
      hw=casaQuantity(halfwidth);
    casacore::Quantity mr;
    if(toCasaString(maxrad)==std::string(""))
      mr=casacore::Quantity(0.8,"deg");
    else
      mr=casaQuantity(maxrad);
    casacore::Record rec;
    VPManager::Instance()->setpbgauss(std::string(telescope), std::string(othertelescope), dopb, hw,
		      mr, rf, std::string(isthispb), sdir, srf, dosquint, pai,
		      usesymmetricbeam, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

::casac::record*
vpmanager::setpbinvpoly(const std::string& telescope, const std::string& othertelescope, const bool dopb, const std::vector<double>& coeff, const ::casac::variant& maxrad, const ::casac::variant& reffreq, const std::string& isthispb, const ::casac::variant& squintdir, const ::casac::variant& squintreffreq, const bool dosquint, const ::casac::variant& paincrement, const bool usesymmetricbeam)
{
  ::casac::record* r=0;
  try{
    casacore::Quantity mr;
    if(toCasaString(maxrad)==std::string(""))
      mr=casacore::Quantity(0.8,"deg");
    else
      mr=casaQuantity(maxrad);
    casacore::Quantity rf;
    if(toCasaString(reffreq)==std::string(""))
      rf=casacore::Quantity(1.0,"GHz");
    else
      rf=casaQuantity(reffreq);
    casacore::MDirection sdir;
    if(toCasaString(squintdir)==std::string(""))
      sdir=casacore::MDirection(casacore::Quantity(0,"deg"),casacore::Quantity(0,"deg")) ;
    else
      casaMDirection(squintdir, sdir);
    casacore::Quantity srf;
    if(toCasaString(squintreffreq)==std::string(""))
      srf=casacore::Quantity(1.0,"GHz");
    else
      srf=casaQuantity(squintreffreq);
    casacore::Quantity pai;
    if(toCasaString(paincrement)==std::string(""))
      pai=casacore::Quantity(720,"deg");
    else
      pai=casaQuantity(paincrement);
    casacore::Record rec;
    Vector<double> const coeffV(coeff);
    VPManager::Instance()->setpbinvpoly(std::string(telescope), std::string(othertelescope), dopb,
			 coeffV, mr, rf, isthispb, sdir, srf,
			 dosquint, pai, usesymmetricbeam, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

::casac::record*
vpmanager::setpbnumeric(const std::string& telescope, const std::string& othertelescope, const bool dopb, const std::vector<double>& vect, const ::casac::variant& maxrad, const ::casac::variant& reffreq, const std::string& isthispb, const ::casac::variant& squintdir, const ::casac::variant& squintreffreq, const bool dosquint, const ::casac::variant& paincrement, const bool usesymmetricbeam)
{
  ::casac::record* r=0;
  try{
    casacore::Quantity mr;
    if(toCasaString(maxrad)==std::string(""))
      mr=casacore::Quantity(0.8,"deg");
    else
      mr=casaQuantity(maxrad);
    casacore::Quantity rf;
    if(toCasaString(reffreq)==std::string(""))
      rf=casacore::Quantity(1.0,"GHz");
    else
      rf=casaQuantity(reffreq);
    casacore::MDirection sdir;
    if(toCasaString(squintdir)==std::string(""))
      sdir=casacore::MDirection(casacore::Quantity(0,"deg"),casacore::Quantity(0,"deg")) ;
    else
      casaMDirection(squintdir, sdir);
    casacore::Quantity srf;
    if(toCasaString(squintreffreq)==std::string(""))
      srf=casacore::Quantity(1.0,"GHz");
    else
      srf=casaQuantity(squintreffreq);
    casacore::Quantity pai;
    if(toCasaString(paincrement)==std::string(""))
      pai=casacore::Quantity(720,"deg");
    else
      pai=casaQuantity(paincrement);
    casacore::Record rec;
    Vector<double> const vectV(vect);
    VPManager::Instance()->setpbnumeric(std::string(telescope), std::string(othertelescope), dopb,
			 vectV, mr, rf, isthispb, sdir, srf,
			 dosquint, pai, usesymmetricbeam, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

::casac::record*
vpmanager::setpbimage(const std::string& telescope, const std::string& othertelescope, const bool dopb, const std::string& realimage, const std::string& imagimage, const std::string& compleximage, const std::vector<std::string>& antnames)
{

  ::casac::record* r=0;
  try{
    casacore::Record rec;
    Vector <std::string> anames(toVectorString(antnames));
    ////CAS-5666 go round
    if(anames.nelements()==1 && anames[0]==std::string(""))
      anames[0]=std::string("*");
    VPManager::Instance()->setpbimage(std::string(telescope), std::string(othertelescope), dopb,
				      std::string(realimage), std::string(imagimage), std::string(compleximage), anames, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

::casac::record*
vpmanager::setpbpoly(const std::string& telescope, const std::string& othertelescope, const bool dopb, const std::vector<double>& coeff, const ::casac::variant& maxrad, const ::casac::variant& reffreq, const std::string& isthispb, const ::casac::variant& squintdir, const ::casac::variant& squintreffreq, const bool dosquint, const ::casac::variant& paincrement, const bool usesymmetricbeam)
{
  ::casac::record* r=0;
  try{
    casacore::Quantity mr;
    if(toCasaString(maxrad)==std::string(""))
      mr=casacore::Quantity(0.8,"deg");
    else
      mr=casaQuantity(maxrad);
    casacore::Quantity rf;
    if(toCasaString(reffreq)==std::string(""))
      rf=casacore::Quantity(1.0,"GHz");
    else
      rf=casaQuantity(reffreq);
    casacore::MDirection sdir;
    if(toCasaString(squintdir)==std::string(""))
      sdir=casacore::MDirection(casacore::Quantity(0,"deg"),casacore::Quantity(0,"deg")) ;
    else
      casaMDirection(squintdir, sdir);
    casacore::Quantity srf;
    if(toCasaString(squintreffreq)==std::string(""))
      srf=casacore::Quantity(1.0,"GHz");
    else
      srf=casaQuantity(squintreffreq);
    casacore::Quantity pai;
    if(toCasaString(paincrement)==std::string(""))
      pai=casacore::Quantity(720,"deg");
    else
      pai=casaQuantity(paincrement);
    casacore::Record rec;
    Vector<double> const coeffV(coeff);
    VPManager::Instance()->setpbpoly(std::string(telescope), std::string(othertelescope), dopb,
		      coeffV, mr, rf, isthispb, sdir, srf,
		      dosquint, pai, usesymmetricbeam, rec);
    r=fromRecord(rec);

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return r;
}

bool
vpmanager::setpbantresptable(const std::string& telescope, 
			     const std::string& othertelescope, 
			     const bool dopb, 
			     const std::string& antresppath)
{
  *itsLog << LogOrigin("vp", "setantresptable");

  bool rval = VPManager::Instance()->setpbantresptable(telescope, othertelescope, dopb, antresppath);

  return rval;

}


bool vpmanager::reset(){

  *itsLog << LogOrigin("vp", "reset");

  VPManager::Instance()->reset();

  return true;
}

bool vpmanager::setuserdefault(const long vplistnum,
			       const std::string& telescope,
			       const std::string& anttype)
{

  *itsLog << LogOrigin("vp", "setuserdefault");

  bool rval = VPManager::Instance()->setuserdefault(vplistnum, telescope, anttype);

  return rval;

}

long vpmanager::getuserdefault(const std::string& telescope,
			      const std::string& anttype)
{

  int rval = -2;

  *itsLog << LogOrigin("vp", "getuserdefault");

  if(!VPManager::Instance()->getuserdefault(rval, telescope, anttype)){
    *itsLog << LogIO::WARN << "No default response for telescope \""
	    << telescope << "\", antenna type \"" << anttype << "\"" 
	    << LogIO::POST;
    rval = -2;
  }

  return rval;

}


std::vector<std::string> vpmanager::getanttypes(const std::string& telescope,
						const casac::variant& obstime, 
						const casac::variant& freq, 
						const casac::variant& obsdirection)
{
  std::vector<std::string> rval(0);
  Vector<std::string> antTypes;

  *itsLog << LogOrigin("vp", "getanttypes");

  try{    
	  casacore::MEpoch mObsTime;
	  casacore::MFrequency mFreq;
	  casacore::MDirection mObsDir;
    
    if(!casaMEpoch(obstime, mObsTime)){
      *itsLog << LogIO::SEVERE << "Could not interprete obstime parameter "
	      << toCasaString(obstime) << LogIO::POST;
      return rval;
    }
    if(!casaMFrequency(freq, mFreq)){
      *itsLog << LogIO::SEVERE << "Could not interprete freq parameter "
	      << toCasaString(freq) << LogIO::POST;
      return rval;
    }
    if(!casaMDirection(obsdirection, mObsDir)){
      if(toCasaString(obsdirection).empty()){
	casaMDirection("AZEL 0deg 0deg", mObsDir);
      }
      else{
	*itsLog << LogIO::SEVERE << "Could not interprete obsdirection parameter "
		<< toCasaString(obsdirection) << LogIO::POST;
	return rval;
      }
    }

    if(!VPManager::Instance()->getanttypes(antTypes, telescope, mObsTime, mFreq, mObsDir)){
      *itsLog << LogIO::SEVERE << "Error determining antenna types for telescope "
	      << telescope << LogIO::POST;
      return rval;
    }      

  } catch(AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  
  for(unsigned int i=0; i<antTypes.size(); i++){
    rval.push_back(antTypes(i));
  }

  return rval;
  
}
  

long vpmanager::numvps(const std::string& telescope,
		      const casac::variant& obstime, 
		      const casac::variant& freq, 
		      const casac::variant& obsdirection){

  int rval(-1);

  *itsLog << LogOrigin("vp", "numvps");

  try{

	  casacore::MEpoch mObsTime;
	  casacore::MFrequency mFreq;
	  casacore::MDirection mObsDir;
    
    if(!casaMEpoch(obstime, mObsTime)){
      *itsLog << LogIO::SEVERE << "Could not interprete obstime parameter "
	      << toCasaString(obstime) << LogIO::POST;
      return rval;
    }
    if(!casaMFrequency(freq, mFreq)){
      *itsLog << LogIO::SEVERE << "Could not interprete freq parameter "
	      << toCasaString(freq) << LogIO::POST;
      return rval;
    }
    if(!casaMDirection(obsdirection, mObsDir)){
      if(toCasaString(obsdirection).empty()){
	casaMDirection("AZEL 0deg 0deg", mObsDir);
      }
      else{
	*itsLog << LogIO::SEVERE << "Could not interprete obsdirection parameter "
		<< toCasaString(obsdirection) << LogIO::POST;
	return rval;
      }
    }

    rval = VPManager::Instance()->numvps(telescope, mObsTime, mFreq, mObsDir);

  } catch(AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }

  return rval;

}


::casac::record* 
vpmanager::getvp(const std::string& telescope,
		 const std::string& antennatype, 
		 const casac::variant& obstime, 
		 const casac::variant& freq, 
		 const casac::variant& obsdirection){

  ::casac::record* r=0;

  *itsLog << LogOrigin("vp", "getvp");

  try{
    casacore::MEpoch mObsTime;
    casacore::MFrequency mFreq;
    casacore::MDirection mObsDir;
    Record rec;
    
    int nRefs = 0;

    if(casaMEpoch(obstime, mObsTime)){
      nRefs +=1;
    }
    else{
      if(toCasaString(obstime).empty()){
	casaMEpoch("2000/01/01T00:00:00", mObsTime);
      }
      else{
	*itsLog << LogIO::SEVERE << "Could not interprete obstime parameter "
		<< toCasaString(obstime) << LogIO::POST;
	return r;
      }
    }
    if(casaMFrequency(freq, mFreq)){
      nRefs +=1;
    }
    else{
      if(toCasaString(freq).empty()){
	casaMFrequency("TOPO 0Hz", mFreq);
      }
      else{
	*itsLog << LogIO::SEVERE << "Could not interprete freq parameter "
		<< toCasaString(freq) << LogIO::POST;
	return r;
      }
    }

    if(!casaMDirection(obsdirection, mObsDir)){
      if(toCasaString(obsdirection).empty()){
	casaMDirection("AZEL 0deg 90deg", mObsDir);
      }
      else{
	*itsLog << LogIO::SEVERE << "Could not interprete obsdirection parameter "
		<< toCasaString(obsdirection) << LogIO::POST;
	return r;
      }
    }

    if(nRefs==0){
      if(VPManager::Instance()->getvp(rec,telescope, antennatype)){
	r = fromRecord(rec);
      }
    }
    else{
      if(VPManager::Instance()->getvp(rec,telescope, mObsTime, mFreq, antennatype, mObsDir)){
	r = fromRecord(rec);
      }
    }

  } catch(AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }

  return r;

}

::casac::record* 
vpmanager::getvps(const std::string& telescope,
		  const std::vector<std::string>& antennas, 
		  const casac::variant& obstimestart, 
		  const casac::variant& obstimeend, 
		  const casac::variant& minfreq, 
		  const casac::variant& maxfreq, 
		  const casac::variant& obsdirection){

  ::casac::record* r=0;

  *itsLog << LogOrigin("vp", "getvp");

  try{
    casacore::Vector<casacore::MEpoch> mObsTimeV;
    casacore::Vector<casacore::MFrequency> mFreqV;
    casacore::MDirection mObsDir;
    Record rec;
    
    int nRefs = 0;


    if(antennas.size()==0 || (antennas[0]=="" && antennas.size()==1)){
      *itsLog << LogIO::SEVERE << "Antenna name list is empty." << LogIO::POST;
      return r;
    }

    std::vector<casac::variant> obst;
    obst.push_back(obstimestart);
    obst.push_back(obstimeend);
    mObsTimeV.resize(2);

    for(unsigned int i=0; i<2; i++){
      if(casaMEpoch(obst[i], mObsTimeV[i])){
	nRefs +=1;
      }
      else{
	if(toCasaString(obst[i]).empty()){
	  casaMEpoch("2000/01/01T00:00:00", mObsTimeV[i]);
	}
	else{
	  *itsLog << LogIO::SEVERE << "Could not interprete obstime parameter "
		  << toCasaString(obst[i]) << LogIO::POST;
	  return r;
	}
      }
    }

    std::vector<casac::variant> obsf;
    obsf.push_back(minfreq);
    obsf.push_back(maxfreq);
    mFreqV.resize(2);

    for(unsigned int i=0; i<2; i++){
      if(casaMFrequency(obsf[i], mFreqV[i])){
	nRefs +=1;
      }
      else{
	if(toCasaString(obsf[i]).empty()){
	  casaMFrequency("TOPO 0Hz", mFreqV[i]);
	}
	else{
	  *itsLog << LogIO::SEVERE << "Could not interprete freq parameter "
		  << toCasaString(obsf[i]) << LogIO::POST;
	  return r;
	}
      }
    }

    if(!casaMDirection(obsdirection, mObsDir)){
      if(toCasaString(obsdirection).empty()){
	casaMDirection("AZEL 0deg 90deg", mObsDir);
      }
      else{
	*itsLog << LogIO::SEVERE << "Could not interprete obsdirection parameter "
		<< toCasaString(obsdirection) << LogIO::POST;
	return r;
      }
    }


    if(nRefs==0){
	*itsLog << LogIO::SEVERE << "None of the necessary input parameters was provided."
	        << LogIO::POST;
	return r;
    }
    else{
      casacore::Vector<Record> out_rec_list;
      casacore::Vector<casacore::Vector<unsigned int> > beam_index;

      Vector<std::string> const antennasV(antennas);
      if(VPManager::Instance()->getvps(out_rec_list, beam_index,
				       telescope, mObsTimeV, mFreqV, antennasV, mObsDir)){
	if(beam_index.size()>0){
          // translate index into matrix
	  Matrix<unsigned int> beamIndex(beam_index.size(), beam_index[0].size(), -1);
	  for(unsigned int i=0; i<beam_index.size(); i++){
	    for(unsigned int j=0; j<beam_index[i].size(); j++){
	      beamIndex(i,j) = beam_index[i][j];
	    }
	  }
	  rec.define("beamindex", beamIndex); 

	  // store the records in the output record
	  for(unsigned int i=0; i<out_rec_list.size(); i++){
	    std::string bnum = casacore::ValueToString(i);
	    casacore::TrimInPlace(bnum);
	    rec.defineRecord(std::string("uniquebeam_")+bnum, out_rec_list[i]);
	  }

	  r = fromRecord(rec);
	}
	else{
	  *itsLog << LogIO::SEVERE << "No appropriate beams found." << LogIO::POST;
	}
      }
    }

  } catch(AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }

  return r;

}


bool 
vpmanager::createantresp(const std::string& imdir, 
			 const std::string& starttime, 
			 const std::vector<std::string>& bandnames, 
			 const std::vector<std::string>& bandminfreq, 
			 const std::vector<std::string>& bandmaxfreq)
{
  bool rstat(false);

  *itsLog << LogOrigin("vp", "createantresp");


  try{

//     cout << " imdir " << imdir << " starttime " << starttime << endl;
//     for(uInt i=0; i<bandnames.size(); i++){
//       cout << i << " bandnames " << bandnames[i] << " bandminfreq " << bandminfreq[i] << " bandmaxfreq " << bandmaxfreq[i] << endl;
//     }

    std::string imDir = toCasaString(imdir);
    Path imPath(imDir);
    std::string absPathName = imPath.absoluteName();
    Path absImPath(absPathName);
    if(!absImPath.isValid()){
      *itsLog << LogIO::SEVERE << "Invalid path: \"" << imDir  << "\"." << LogIO::POST;
      return rstat;
    }
      
    std::string startTime = toCasaString(starttime);
    casacore::MEpoch theStartTime;
    Quantum<double> qt;
    if (MVTime::read(qt,startTime)) {
      MVEpoch mv(qt);
      theStartTime = casacore::MEpoch(mv, casacore::MEpoch::UTC);
    } else {
      *itsLog << LogIO::SEVERE << "Invalid time format: " 
	      << startTime << LogIO::POST;
      return rstat;
    }

    unsigned int nBands = bandnames.size();

    if((nBands != bandminfreq.size()) || (nBands != bandmaxfreq.size())){
      *itsLog << LogIO::SEVERE << "bandnames, bandminfreq, and bandmaxfreq need to have the same number of elements." 
	      << LogIO::POST;
      return rstat;
    }
      
    Vector<MVFrequency> bandMinFreqV(nBands), bandMaxFreqV(nBands);

    for(unsigned int i=0; i<nBands; i++){
      Quantum<double> freqmin, freqmax;
      if(!Quantum<double>::read(freqmin, toCasaString(bandminfreq[i]))){
	*itsLog << LogIO::SEVERE << "Invalid quantity in bandminfreq " << i << ": " << bandminfreq[i] 
		<< LogIO::POST;
	return rstat;
      }
      if(!Quantum<double>::read(freqmax, toCasaString(bandmaxfreq[i]))){
	*itsLog << LogIO::SEVERE << "Invalid quantity in bandmaxfreq " << i << ": " << bandmaxfreq[i] 
		<< LogIO::POST;
	return rstat;
      }

      try{
	MVFrequency fMin(freqmin);
	bandMinFreqV(i) = fMin;
      }
      catch(AipsError x) {
	*itsLog << LogIO::SEVERE << "Error interpreting bandminfreq " << i << " as frequency: " << bandminfreq[i] << endl << x.getMesg() << LogIO::POST;
	return rstat;
      }
      try{
	MVFrequency fMax(freqmax);
	bandMaxFreqV(i) = fMax;
      }
      catch(AipsError x) {
	*itsLog << LogIO::SEVERE << "Error interpreting bandmaxfreq " << i << " as frequency: " << bandmaxfreq[i] << endl << x.getMesg() << LogIO::POST;
	return rstat;
      }
    }

    // all input parameters checked, now find all the images
    Directory imDirD(imDir);
    Vector<std::string> imNamesV = imDirD.find(Regex("([^_]+_){2}([^_]*_){2}([^_]+_){10}[^_]*_[^_]+"), true, false); // follow symlinks, non-recursive
    
    unsigned int nIm = imNamesV.size();

    *itsLog << LogIO::NORMAL << "Found " << nIm << " response images in directory " << absPathName << LogIO::POST;

    {
      std::string imPattern = "*.im";
      Vector<std::string> imNamesV2 = imDirD.find(Regex(Regex::fromPattern(imPattern)), true, false);

      if(nIm==0){
	if(imNamesV2.nelements()==0){
	  *itsLog << LogIO::SEVERE << "No images found in directory " << imDir << LogIO::POST;
	}
	else{ // no images found with the correctly formatted name
	  *itsLog << LogIO::SEVERE << "No images with correctly formatted file name found in directory " << imDir << LogIO::POST;
	  *itsLog << LogIO::SEVERE << "Expected image file name format is:" << endl
		  << " obsname_beamnum_anttype_rectype_azmin_aznom_azmax_elmin_elnom_elmax_freqmin_freqnom_freqmax_frequnit_comment_functype.im" 
		  << LogIO::POST;
	}
	return rstat;
      }
      else if(imNamesV2.nelements()!=nIm){
	*itsLog << LogIO::WARN << "Not all the images found in directory " << imDir 
		<< endl << " have correctly formatted filenames. Continuing anyway ..." << LogIO::POST;
      }
    }

    // sort images by name

    GenSort<std::string>::sort(imNamesV);

    // disect the image file names

    Vector<std::string> obsnameV(nIm);
    Vector<unsigned int> beamnumV(nIm);
    Vector<std::string> anttypeV(nIm);
    Vector<std::string> rectypeV(nIm);
    Vector<double> azminV(nIm),aznomV(nIm),azmaxV(nIm),elminV(nIm),elnomV(nIm),elmaxV(nIm),
      freqminV(nIm),freqnomV(nIm),freqmaxV(nIm);
    Vector<std::string> frequnitV(nIm);
    Vector<std::string> functypeV(nIm);

    for(unsigned int i=0; i<nIm; i++){
      
      std::string::size_type pos = 0;
      std::string::size_type pos2;
      
      pos = imNamesV(i).find("_", pos);
      obsnameV(i) = imNamesV(i).substr(0, pos); // use pos as length in this case

      casacore::MPosition Xpos;
      if (obsnameV(i).length() == 0 || 
	  !MeasTable::Observatory(Xpos,obsnameV(i))) {
	// unknown observatory
	*itsLog << LogIO::SEVERE << "Unknown observatory: \"" << obsnameV(i) << "\"." << LogIO::POST;
	return rstat;
      }

      pos2 = imNamesV(i).find("_", ++pos); // start one after the "_"
      beamnumV(i) = atoi(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      anttypeV(i) = imNamesV(i).substr(pos, pos2-pos);

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      rectypeV(i) = imNamesV(i).substr(pos, pos2-pos);

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      azminV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      aznomV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      azmaxV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      elminV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      elnomV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      elmaxV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      freqminV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      freqnomV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      freqmaxV(i) = atof(imNamesV(i).substr(pos, pos2-pos).c_str());

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); 
      frequnitV(i) = imNamesV(i).substr(pos, pos2-pos);

      pos = pos2;
      pos2 = imNamesV(i).find("_", ++pos); // skip the comment 
      pos = pos2;
      pos2 = imNamesV(i).find(".", ++pos); 
      functypeV(i) = imNamesV(i).substr(pos, pos2-pos);

//       cout << obsnameV(i) << ", " << beamnumV(i) << ", " << anttypeV(i) << ", "  << rectypeV(i) 
// 	   << ", AZ " << azminV(i) << ", " << aznomV(i) << ", " << azmaxV(i) 
// 	   << ", EL " << elminV(i) << ", " << elnomV(i) << ", " << elmaxV(i) 
// 	   << ", freq " << freqminV(i) << ", " << freqnomV(i) << ", " << freqmaxV(i) << ", " 
// 	   << frequnitV(i) << ", " << functypeV(i) << endl;
     
    }

    AntennaResponses aR(""); // empty table in memory
    unsigned int iRow = 0;
    int currBeamId = 0;

    for(unsigned int iIm=0; iIm<nIm; iIm++){

      std::string currObsName = obsnameV(iIm);
      unsigned int currBeamnum = beamnumV(iIm);
      std::string currAntType = anttypeV(iIm);
      std::string currRecType = rectypeV(iIm);
      double currAzMin = azminV(iIm);
      double currAzNom = aznomV(iIm);
      double currAzMax = azmaxV(iIm);
      double currElMin = elminV(iIm);
      double currElNom = elnomV(iIm);
      double currElMax = elmaxV(iIm);

      if(iIm>0 && currObsName==obsnameV(iIm)){ // beam id should be unique for a given obsname
	currBeamId++;
      }
      else{
	currBeamId = 0;
      }

      // accumulate vectors

      vector<std::string> bNameAV;
      vector<MVFrequency> minFreqAV;
      vector<MVFrequency> nomFreqAV;
      vector<MVFrequency> maxFreqAV;
      vector<AntennaResponses::FuncTypes> fTypAV;
      vector<std::string> funcNameAV;
      vector<unsigned int> funcChannelAV;
      
      unsigned int ii=iIm;
      while(ii<nIm &&
	    currObsName == obsnameV(ii) &&
	    currBeamnum == beamnumV(ii) &&
	    currAntType == anttypeV(ii) &&
	    currRecType == rectypeV(ii) &&
	    currAzMin == azminV(ii) &&
	    currAzNom == aznomV(ii) &&
	    currAzMax == azmaxV(ii) &&
	    currElMin == elminV(ii) &&
	    currElNom == elnomV(ii) &&
	    currElMax == elmaxV(ii)){
	
	// determine band name
	MVFrequency currFreqMin(Quantum<double>(freqminV(ii), Unit(frequnitV(ii))));
	MVFrequency currFreqNom(Quantum<double>(freqnomV(ii), Unit(frequnitV(ii))));
	MVFrequency currFreqMax(Quantum<double>(freqmaxV(ii), Unit(frequnitV(ii))));

	int iFound = -1;
	for(unsigned int i=0; i<nBands; i++){
	  if(bandMinFreqV(i).get().getBaseValue() <= currFreqMin.get().getBaseValue() &&
	     currFreqMin.get().getBaseValue() <= bandMaxFreqV(i).get().getBaseValue() &&
	     bandMinFreqV(i).get().getBaseValue() <= currFreqNom.get().getBaseValue() &&
	     currFreqNom.get().getBaseValue() <= bandMaxFreqV(i).get().getBaseValue() &&
	     bandMinFreqV(i).get().getBaseValue() <= currFreqMax.get().getBaseValue() &&
	     currFreqMax.get().getBaseValue() <= bandMaxFreqV(i).get().getBaseValue()){
	    // found the band
	    iFound = i;
	    break;
	  }
	}
	if(iFound == -1){
	  *itsLog << LogIO::SEVERE << "Image " << imNamesV(ii) 
		  << " has band definition inconsistent with the available bands." << LogIO::POST;
	  return rstat;
	}
	std::string currBandName = bandnames[iFound];

	bNameAV.push_back(currBandName);
	minFreqAV.push_back(currFreqMin);
	nomFreqAV.push_back(currFreqNom);
	maxFreqAV.push_back(currFreqMax);
	fTypAV.push_back(AntennaResponses::FuncType(functypeV(ii)));
	if(AntennaResponses::FuncType(functypeV(ii))==AntennaResponses::INVALID){
	  *itsLog << LogIO::WARN << "Function type " << functypeV(ii) << " of image " << imNamesV(ii) 
		  << " is not recognised. Continuing anyway ..." << LogIO::POST;
	}			 
	funcNameAV.push_back(imNamesV(ii));
	funcChannelAV.push_back(0); // multi-channel images not yet supported

	ii++;
      } // end while

      iIm = ii-1; // update global image counter

      // sort accumulated vectors by nominal frequency
      Vector<unsigned int> sortIndex;
      unsigned int nSubBands = bNameAV.size();
      Vector<std::string> sortedBName(nSubBands);
      Vector<MVFrequency> sortedMinFreq(nSubBands);
      Vector<MVFrequency> sortedMaxFreq(nSubBands); 
      Vector<AntennaResponses::FuncTypes> sortedFTyp(nSubBands);
      Vector<std::string> sortedFuncName(nSubBands);
      Vector<unsigned int> sortedFuncChannel(nSubBands);

      Vector<MVAngle> rotAngOffset(nSubBands,MVAngle(0.));

      Vector<MVFrequency> sortedNomFreq(nomFreqAV); // convert this std::vector to a Vector at the same time

      GenSortIndirect<MVFrequency>::sort(sortIndex, sortedNomFreq);

      for(unsigned int i=0; i<nSubBands; i++){
	sortedBName(i) = bNameAV[sortIndex(i)];
	sortedMinFreq(i) = minFreqAV[sortIndex(i)];
	sortedMaxFreq(i) = maxFreqAV[sortIndex(i)]; 
	sortedFTyp(i) = fTypAV[sortIndex(i)];
	sortedFuncName(i) = funcNameAV[sortIndex(i)]; 
	sortedFuncChannel(i) = funcChannelAV[sortIndex(i)];
	sortedNomFreq(i) = nomFreqAV[sortIndex(i)];
      }

      // fill table
      if(!aR.putRow(iRow, currObsName, currBeamId,
		    sortedBName, sortedMinFreq, sortedMaxFreq, 
		    sortedFTyp, sortedFuncName, 
		    sortedFuncChannel, sortedNomFreq,
		    rotAngOffset, // all zero, no sorting necessary
		    currAntType, theStartTime,
		    casacore::MDirection(casacore::Quantity(currAzNom, "deg"),
			       casacore::Quantity(currElNom, "deg"),
			       casacore::MDirection::AZEL),
		    casacore::MDirection(casacore::Quantity(currAzMin, "deg"),
			       casacore::Quantity(currElMin, "deg"),
			       casacore::MDirection::AZEL),
		    casacore::MDirection(casacore::Quantity(currAzMax, "deg"),
			       casacore::Quantity(currElMax, "deg"),
			       casacore::MDirection::AZEL),
		    currRecType,
		    currBeamnum
		    )
	 ){
	*itsLog << LogIO::SEVERE << "Error entering row " << iRow << " into antenna responses table." 
		<< LogIO::POST;
	return rstat;
      } // end if

      iRow++;

    } // end for

    // write table to disk

    aR.create(absPathName+"/AntennaResponses");

    *itsLog << LogIO::NORMAL << "Created antenna responses table " << absPathName+"/AntennaResponses" 
	    << endl << " with " << iRow << " rows." << LogIO::POST;
    
    rstat = true;

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;
}

std::string 
vpmanager::getrespimagename(const std::string& telescope, 
			    const std::string& starttime, 
			    const std::string& frequency, 
			    const std::string& functype, 
			    const std::string& anttype, 
			    const std::string& azimuth,
			    const std::string& elevation, 
			    const std::string& rectype,
			    const long beamnumber)
{
  std::string rval("");

  *itsLog << LogOrigin("vp", "getrespimagename");
    
  try{

    std::string obsName(telescope);
    std::string antRespPath;
    if (!MeasTable::AntennaResponsesPath(antRespPath, obsName)) {
      // unknown observatory
      *itsLog << LogIO::SEVERE << "No antenna responses path set for observatory: \"" << obsName 
	      << "\" in the AntennaResponses column of the Observatories table." << LogIO::POST;
      return rval;
    }

    AntennaResponses aR(antRespPath);

    std::string functionImageName;
    unsigned int funcChannel;
    MFrequency nomFreq;
    AntennaResponses::FuncTypes fType;
    MVAngle rotAngOffset;

    std::string startTime = toCasaString(starttime);
    casacore::MEpoch theStartTime;
    Quantum<double> qt;
    if (MVTime::read(qt,startTime)) {
      MVEpoch mv(qt);
      theStartTime = casacore::MEpoch(mv, casacore::MEpoch::UTC);
    } else {
      *itsLog << LogIO::SEVERE << "Invalid time format: " 
	      << startTime << LogIO::POST;
      return rval;
    }

    Quantum<double> freqQ;
    if(!Quantum<double>::read(freqQ, toCasaString(frequency))){
      *itsLog << LogIO::SEVERE << "Invalid quantity in parameter frequency " << frequency 
	      << LogIO::POST;
      return rval;
    }
    MFrequency freqM(freqQ, MFrequency::TOPO);
    AntennaResponses::FuncTypes requFType = AntennaResponses::FuncType(toCasaString(functype));
    std::string antennaType = std::string(anttype);
    Quantum<double> az, el;
    if(!Quantum<double>::read(az, toCasaString(azimuth))){
      *itsLog << LogIO::SEVERE << "Invalid quantity in parameter azimuth " << azimuth 
	      << LogIO::POST;
      return rval;
    }
    if(!Quantum<double>::read(el, toCasaString(elevation))){
      *itsLog << LogIO::SEVERE << "Invalid quantity in parameter elevation " << elevation 
	      << LogIO::POST;
      return rval;
    }

    casacore::MDirection center = casacore::MDirection(az, el, casacore::MDirection::AZEL);
    std::string receiverType = toCasaString(rectype);

    if(!aR.getImageName(functionImageName, 
			funcChannel, 
			nomFreq, 
			fType,
			rotAngOffset,
			obsName,
			theStartTime,
			freqM,
			requFType,
			antennaType,
			center,
			receiverType,
			beamnumber)){
      *itsLog << LogIO::SEVERE << "Could not find appropriate response image." << LogIO::POST;
      return rval;
    }
      
    *itsLog << LogIO::NORMAL << "Found image " << functionImageName << endl
	    << " of type " << (int)fType << ". Nominal frequency is " << nomFreq.getValue() 
	    << " Hz. Use channel " << funcChannel << "." << LogIO::POST;
    rval = functionImageName;

  } catch  (AipsError x) {
    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rval;
}


} // casac namespace

