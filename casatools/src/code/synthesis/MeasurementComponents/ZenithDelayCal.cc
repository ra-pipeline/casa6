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
  clockdelay_(),
  zenithdelay_()
{
  if (prtlev()>2) cout << "ZenithDelayJones::ZenithDelayJones(vs)" << endl;
}

ZenithDelayJones::ZenithDelayJones(String msname,Int MSnAnt,Int MSnSpw) :
  VisCal(msname,MSnAnt,MSnSpw), 
  VisMueller(msname,MSnAnt,MSnSpw),
  TJones(msname,MSnAnt,MSnSpw),
  za_(),
  clockdelay_(),
  zenithdelay_()
{
  if (prtlev()>2) cout << "ZenithDelayJones::ZenithDelayJones(msname,MSnAnt,MSnSpw)" << endl;
}

ZenithDelayJones::ZenithDelayJones(const MSMetaInfoForCal& msmc) :
  VisCal(msmc), 
  VisMueller(msmc),
  TJones(msmc),
  za_(),
  clockdelay_(),
  zenithdelay_()
{
  if (prtlev()>2) cout << "ZenithDelayJones::ZenithDelayJones(msmc)" << endl;
}

ZenithDelayJones::~ZenithDelayJones() {
  if (prtlev()>2) cout << "ZenithDelayJones::~ZenithDelayJones()" << endl;
}

void ZenithDelayJones::setApply(const Record& applypar) {

  // ***HANDLE spwmap? 

  // Prepare zenith angle storage
  za().resize(nAnt());
  za().set(0.0);

  String table("");
  if (applypar.isDefined("table"))
    table=applypar.asString("table");

  //  *****THE FOLLOWING ASSUMES nPar() IS CORRECT?
  //  *****PROBABLY ADD SPECIALIZATION TO LOAD LOCAL COPY OF COEFFICIENTS
  //       TO SUPPORT POLYNOMIAL EVALUATION IN calcPar()....
  //  *****MAYBE ALSO READ CALTABLE KEYWORD FOR TOTAL nPar()?

  // Load caltable generically 
  SolvableVisCal::setApply(applypar);

  
}

String ZenithDelayJones::applyinfo() {

  // *****SPECIALIZE?
  
  ostringstream o;
  o << typeName();
  o << ": clockdelays=" << clockdelay_;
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
  for (Int iant=0;iant<nAnt();++iant,++a) 
    (*a)=M_PI_2 - antazel(iant).getAngle().getValue()(1);

}

// ZenithDelayJones needs zenith angle  (VB2 version) 
void ZenithDelayJones::syncMeta2(const vi::VisBuffer2& vb) {

  // *****PROBABLY OK
  
  // Call parent (sets currTime(),currFreq())
  TJones::syncMeta2(vb);

  // Current time's zenith angle...
  za().resize(nAnt());
  Vector<MDirection> antazel(vb.azel(currTime()));
  Double* a=za().data();
  for (Int iant=0;iant<nAnt();++iant,++a) 
    (*a)=M_PI_2 - antazel(iant).getAngle().getValue()(1);

}


void ZenithDelayJones::calcPar() {

  if (prtlev()>6) cout << "      ZenithDelayJones::calcPar()" << endl;

  // *****PROBABLY SPECIALIZE TO EVALUATE POLYNOMIALS FOR THE CURRENT TIME

  // Generic comprehension of current parameters
  if (ci_ || cpp_)
    SolvableVisCal::calcPar();
  else
    throw(AipsError("Error in ZenithDelayJones::calcPar()"));

  // Pars now valid, matrices not yet
  validateP();
  invalidateJ();  // Force new calculation of za-dep matrix elements

}


void ZenithDelayJones::calcAllJones() {

  if (prtlev()>6) cout << "       ZenithDelayJones::calcAllJones()" << endl;

  // *****CALCULATE PHASE(currTime(),currFreq())
  //      AND THEN COMPLEX MATRIX ELEMENT(S) FROM ZA AND DELAY INFO
  
  // Nominally no non-trivial cal
  currJElem()=Complex(1.0);
  currJElemOK()=currParOK();

  // BE CAREFUL WITH POINTER ITERATION HERE...
  Complex* J=currJElem().data();
  Float*  op=currRPar().data();
  Bool*   opok=currParOK().data();
  Double* a=za().data();
  for (Int iant=0; iant<nAnt(); ++iant,++J,++op,++opok,++a) {
    if ((*opok) && (*a)<M_PI_2)
      // *****REVISE TO PROPER CALCULATION (THIS IS FROM TOpac)
      (*J) = Complex(sqrt(exp(-1.0 * Double(*op)/cos(*a))));
  }

}

} //# NAMESPACE CASA - END
