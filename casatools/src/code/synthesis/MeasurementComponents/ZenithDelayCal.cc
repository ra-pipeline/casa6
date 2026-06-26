//# ZenithDelayCal.cc: Implementation of Standard VisCal types
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003,2011,2026
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU Library General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
//# License for more details.
//#
//# You should have received a copy of the GNU Library General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#

#include <synthesis/MeasurementComponents/ZenithDelayCal.h>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN


// **********************************************************
//  ZenithDelayJones
//

ZenithDelayJones::ZenithDelayJones(VisSet& vs) :
  VisCal(vs), 
  VisMueller(vs),
  TJones(vs),
  za_(),
  clockdelay0_(),
  clockdelay1_(),
  zenithdelay_()
{
  if (prtlev()>2) cout << "ZenithDelayJones::ZenithDelayJones(vs)" << endl;
}

ZenithDelayJones::ZenithDelayJones(String msname,Int MSnAnt,Int MSnSpw) :
  VisCal(msname,MSnAnt,MSnSpw), 
  VisMueller(msname,MSnAnt,MSnSpw),
  TJones(msname,MSnAnt,MSnSpw),
  za_(),
  clockdelay0_(),
  clockdelay1_(),
  zenithdelay_()
{
  if (prtlev()>2) cout << "ZenithDelayJones::ZenithDelayJones(msname,MSnAnt,MSnSpw)" << endl;
}

ZenithDelayJones::ZenithDelayJones(const MSMetaInfoForCal& msmc) :
  VisCal(msmc), 
  VisMueller(msmc),
  TJones(msmc),
  za_(),
  clockdelay0_(),
  clockdelay1_(),
  zenithdelay_()
{
  if (prtlev()>2) cout << "ZenithDelayJones::ZenithDelayJones(msmc)" << endl;
}

ZenithDelayJones::~ZenithDelayJones() {
  if (prtlev()>2) cout << "ZenithDelayJones::~ZenithDelayJones()" << endl;
}

void ZenithDelayJones::setApply(const Record& applypar) {

  // ***HANDLE spwmap?  Probably handled by generic?
  logSink() << " (" << this->typeName() 
	    << ": Overriding with spwmap=[0] since " << this->typeName() 
	    << " is not spw-dependent)"
	    << LogIO::POST;
  spwMap().assign(Vector<Int>(1,0));

  // ENFORCE interp='nearest'
  // Likely not explicitly needed as the caltable should only contain
  // a single time stamp and channel. 
  tInterpType()="nearest";
  fInterpType()="nearest";

  // Prepare zenith angle storage
  za().resize(nAnt());
  za().set(0.0);

  // Load caltable generically
  SolvableVisCal::setApply(applypar);

  // Airmass model.
  airmassModel_=getAirmassModel();

  // Reference time.
  refTime_=getRefTime_();

  // Enforce calWt() = false for delays
  calWt()=false;

}

String ZenithDelayJones::applyinfo() {

  // *****SPECIALIZE?
  
  ostringstream o;
  o << typeName();
  o << ": clockdelays=" << clockdelay0_ << "," << clockdelay1_;
  o << ": zenithdelays=" << zenithdelay_;
  return String(o);
}

// ZenithDelayJones needs zenith angle (old VB version)
void ZenithDelayJones::syncMeta(const VisBuffer& vb) {

  // *****PROBABLY OK 
  
  // Call parent (sets currTime(), currFreq())
  TJones::syncMeta(vb);

  // Current time's zenith angle...
  za().resize(nAnt());
  Vector<MDirection> antazel(vb.azel(currTime()));
  Double* a=za().data();
  for (Int iant=0;iant<nAnt();++iant,++a) {
    (*a)=M_PI_2 - antazel(iant).getAngle().getValue()(1);
  }

}

// ZenithDelayJones needs zenith angle  (VB2 version) 
void ZenithDelayJones::syncMeta2(const vi::VisBuffer2& vb) {

  // *****PROBABLY OK
  
  // Call parent (sets currTime(),currFreq())
  TJones::syncMeta2(vb);

  // At this point, the following meta-info accessors are properly set
  // currSpw()  (Int)     current spw
  // currTime() (Double)  value of the current time in the current spw
  // currFreq() [nChan]   channel frequencies in current spw (implicitly at currTime())

  // Current time's zenith angle...
  za().resize(nAnt());
  Vector<MDirection> antazel(vb.azel(currTime()));
  Double* a=za().data();
  for (Int iant=0;iant<nAnt();++iant,++a) 
    (*a)=M_PI_2 - antazel(iant).getAngle().getValue()(1);

}

casacore::Double ZenithDelayJones::getRefTime_() {
  // Extract the value for the reference time from the caltable
  //
  const TableRecord& tr(ct_->keywordSet());
  return tr.asDouble("RefTime");
}

void ZenithDelayJones::calcPar() {

  if (prtlev()>6) cout << "      ZenithDelayJones::calcPar()" << endl;

  // *****PROBABLY SPECIALIZE TO EVALUATE POLYNOMIALS FOR THE CURRENT TIME?

  // Generic comprehension of current parameters (DON'T REMOVE)
  if (ci_ || cpp_)
    SolvableVisCal::calcPar(); 
  else
    throw(AipsError("Error in ZenithDelayJones::calcPar()"));

  // At this point
  // currRPar() [nPar,1,nAnt] CONTAINS COEFFS FROM CALTABLE
  
  // CALCULATE current (at currTime()) clockdelay_, zenithdelay_ from coeffs
 
  //  (COULD MOVE THIS CALCULATION DOWN TO calcAllJones, I SUPPOSE, AND JUST RELY ON
  //   THIS FUNCTION TO ENSURE currRPar() IS (TRIVIALLY) SYNC'D;  THEN, clockdelay_ and
  //   zenithdelay_ COULD BE LOCAL VARIABLES IN calcAllJones)
  
  // Prepare storage.
  clockdelay0_.resize(nAnt());
  clockdelay1_.resize(nAnt());
  zenithdelay_.resize(nAnt());
  clockdelay0_.set(0.0);
  clockdelay1_.set(0.0);
  zenithdelay_.set(0.0);

  // Airmass model.
  //airmassModel_=getAirmassModel();

  //casacore::Double refTime_=getRefTime_();
  // This time stamp relative to the reference time.
  Double dt=currTime()-refTime_;
  Double dt2=dt*dt;

  Double* cd0=clockdelay0_.data();
  Double* cd1=clockdelay1_.data();
  Double* zd=zenithdelay_.data();
  Double* a=za().data();

  for (Int iant=0;iant<nAnt();++iant,++cd0,++cd1,++zd,++a) {
    // Parameters have units of ns, ns/s, ns/s^2
    // Zenith delay.
    (*zd)=currRPar()(0,0,iant) + currRPar()(1,0,iant)*dt + currRPar()(2,0,iant)*dt2;
    (*zd)*=airmassModel_(*a);
    // Clock delay for pol 0.
    (*cd0)=currRPar()(3,0,iant) + currRPar()(4,0,iant)*dt + currRPar()(5,0,iant)*dt2;
    // Clock delay for pol 1.
    (*cd1)=currRPar()(6,0,iant) + currRPar()(7,0,iant)*dt + currRPar()(8,0,iant)*dt2;
  }
  
  // Pars now valid, matrices not yet
  validateP();
  invalidateJ();  // Force new calculation of za-dep matrix elements

}

void ZenithDelayJones::calcAllJones() {

  if (prtlev()>6) cout << "       ZenithDelayJones::calcAllJones()" << endl;

  // *****CALCULATE PHASE(currTime(),currFreq())
  //      AND THEN COMPLEX MATRIX ELEMENT(S) FROM ZA AND DELAY INFO

  // currRPar()  [nPar,nChan=1,nAnt]  (==FPARAM column in caltable)
  // currParOK()    "

  // currJElem()  [nPol,nChan!=1,nAnt]
  // cuurJElemOK()    "

  // Nominally no non-trivial cal
  currJElem()=Complex(1.0);

  Double phase(0.0);
  for (Int iant=0; iant<nAnt(); iant++) {
    for (Int ich=0; ich<nChanMat(); ich++) {
      // Pol 0.
      // currFreq is in GHz, and the delays are in ns.
      phase=2.0*M_PI*(zenithdelay_(iant)+clockdelay0_(iant))*currFreq()(ich);
      currJElem()(0,ich,iant)=Complex(cos(phase),sin(phase));
      currJElemOK()(0,ich,iant)=true;
      // Pol 1.
      phase=2.0*M_PI*(zenithdelay_(iant)+clockdelay1_(iant))*currFreq()(ich);
      currJElem()(1,ich,iant)=Complex(cos(phase),sin(phase));
      currJElemOK()(1,ich,iant)=true;
      
      // If both zenith and clock delays are zero, 
      // it is likely there is no solution for the antenna.
      if ( zenithdelay_(iant) != 0 || clockdelay0_(iant) != 0 ) {
        currJElemOK()(0,ich,iant)=true;
      } else {
        currJElemOK()(0,ich,iant)=false;
      }
      if ( zenithdelay_(iant) != 0 || clockdelay1_(iant) != 0 ) {
        currJElemOK()(1,ich,iant)=true;
      } else {
        currJElemOK()(1,ich,iant)=false;
      }
    }
  }

}

std::function<casacore::Double(casacore::Double)> ZenithDelayJones::getAirmassModel() {
  // Extract the value for the airmass model from the caltable keyword "AMassMod"
  // and return a lambda with the airmass model.
  casacore::String ammod;
  const TableRecord& tr(ct_->keywordSet());
  if (tr.isDefined("AMassMod")) {
    ammod=tr.asString("AMassMod");
    logSink() << this->typeName() << " : "
	      << "Using " << ammod << " airmass model."
              << LogIO::POST;
  }
  else {
    ammod="secant";
    logSink() << this->typeName() << " : "
              << "Using " << ammod << " airmass model."
              << LogIO::WARN << LogIO::POST;
  }

  if (ammod == "secant") {
     return [](const casacore::Double& za) {
	     return 1.0/cos(za);
     };
  }
  else if (ammod == "secant cubed") {
     return [](const casacore::Double& za) {
	     return pow(1.0/cos(za), 3);
     };
  }
//  else {
//    logSink() << this->typeName() << " : "
//              << "Unknown " << ammod << "airmass model."
//	            << "Valid values are 'secant' and 'secant cubed'."
//	            <<
//              << LogIO::WARN << LogIO::POST;
//  }
	
}

} //# NAMESPACE CASA - END
