//# ZenithDelayCal.h: Declaration of standard (Solvable)VisCal types
//# Copyright (C) 1996,1997,2000,2001,2002,2003,2011,2026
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#

#ifndef SYNTHESIS_ZENITHDELAYCAL_H
#define SYNTHESIS_ZENITHDELAYCAL_H

#include <casacore/casa/aips.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <synthesis/MeasurementComponents/VisCal.h>
#include <synthesis/MeasurementComponents/SolvableVisCal.h>
#include <synthesis/MeasurementComponents/StandardVisCal.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// Forward declarations
//class VisEquation;


// **********************************************************
//  ZenithDelayJones
//

class ZenithDelayJones : public TJones {
public:

  // Constructor
  ZenithDelayJones(VisSet& vs);
  ZenithDelayJones(casacore::String msname,casacore::Int MSnAnt,casacore::Int MSnSpw);
  ZenithDelayJones(const MSMetaInfoForCal& msmc);

  virtual ~ZenithDelayJones();

  // Return the type enum
  virtual Type type() { return VisCal::T; };

  // Return type name as string
  virtual casacore::String typeName()     { return "ZenithDelayJones"; };
  virtual casacore::String longTypeName() { return "ZenithDelayJones (DELZN corrections)";};
  

  // Type of Jones matrix according to nPar()
  //  *****IF CLOCKS PER POLN, THEN CHANGE THIS TO Jones::Diagonal
  Jones::JonesType jonesType() { return Jones::Scalar; };

  // We have casacore::Float parameters
  virtual VisCalEnum::VCParType parType() { return VisCalEnum::REAL; };

  // Local specialization of setApply to extract opacity
  void setApply(const casacore::Record& applypar);

  // Report apply-related info
  casacore::String applyinfo();

protected:

  // ZenithDelayJones has ??? casacore::Float par per ant
  //  *****'6' --> UP TO 2ND ORDER FOR POL-INDEP CLOCK AND ZENITH TROP DELAY
  //       IF POL-DEP CLOCK, CHANGE TO 9.
  virtual casacore::Int nPar() { return 6; };   // poln indep clock + zenith trop

  // Jones matrix elements are NOT trivial
  virtual casacore::Bool trivialJonesElem() { return false; };

  // Access to z.a. data
  casacore::Vector<casacore::Double>& za() { return za_; };

  // Detect zenith angle for this vb
  virtual void syncMeta(const VisBuffer& vb);       // (legacy)
  virtual void syncMeta2(const vi::VisBuffer2& vb);

  // Calculate parameters (in this case, the z.a., plus evaluate polynomials)
  virtual void calcPar();

  // Calculate the ZenithDelayJones matrix for all ants
  virtual void calcAllJones();

private:

  // avoid compiler warnings
  using TJones::setApply;  

  // zenith angle per antenna
  casacore::Vector<casacore::Double> za_;   // [nAnt]

  // delay info
  //  *****THESE ARE EVAL'D POLY VALUES
  casacore::Vector<casacore::Double> clockdelay_, zenithdelay_; // [nAnt]

  
};
 

} //# NAMESPACE CASA - END

#endif

