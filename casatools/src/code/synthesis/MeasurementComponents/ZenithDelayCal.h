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
  ZenithDelayJones(VisSet& vs); // Legacy
  ZenithDelayJones(casacore::String msname,casacore::Int MSnAnt,casacore::Int MSnSpw); // For testing, rarely used
  ZenithDelayJones(const MSMetaInfoForCal& msmc);

  virtual ~ZenithDelayJones();

  // Return the type enum
  // This sets the location of the Jones matrix in the measurement equation.
  // It does not need to be the same as the parent class type.
  virtual Type type() { return VisCal::T; };

  // Return type name as string
  virtual casacore::String typeName()     { return "ZenithDelayJones"; };
  virtual casacore::String longTypeName() { return "ZenithDelayJones (DELZN corrections)";};
  

  // Type of Jones matrix according to nPar()
  // If the clock is polarization dependent, then change this to Jones::Diagonal,
  // otherwise, Jones::Scalar.
  Jones::JonesType jonesType() { return Jones::Diagonal; };

  // Freq dependence (delays)
  virtual casacore::Bool freqDepPar() { return false; }; // Parameters are independent of frequency.
  virtual casacore::Bool freqDepMat() { return true; }; // Jones matrix is not.

  // We have casacore::Float parameters
  virtual VisCalEnum::VCParType parType() { return VisCalEnum::REAL; };

  // Local specialization of setApply to extract opacity
  void setApply(const casacore::Record& applypar);
  //void setApply();

  // Report apply-related info
  casacore::String applyinfo();

protected:

  // ZenithDelayJones has ??? casacore::Float par per ant
  //  *****'6' --> UP TO 2ND ORDER FOR POL-INDEP CLOCK AND ZENITH TROP DELAY
  //       IF POL-DEP CLOCK, CHANGE TO 9.
  //virtual casacore::Int nPar() { return 6; };   // poln indep clock + zenith trop
  virtual casacore::Int nPar() { return 9; }; // poln dep clock + zenith trop

  // Jones matrix elements are NOT trivial.
  // Trivial means that the elements in the caltable are the Jones matrix elements.
  // Non trivial means a calculation is needed to compute the matrix elements.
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
  casacore::Vector<casacore::Double> clockdelay0_, clockdelay1_, zenithdelay_; // [nAnt]

  // Airmass model
  std::function<casacore::Double(casacore::Double)> getAirmassModel();
  std::function<casacore::Double(casacore::Double)> airmassModel_;

  // Reference time from caltable
  casacore::Double getRefTime_();
  casacore::Double refTime_;

};
 

} //# NAMESPACE CASA - END

#endif
