//# CTMainRecord.h: Calibration table record access and creation
//# Copyright (C) 1996,1997,1998,2001,2011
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
//# $Id: 

#ifndef CALIBRATION_CTMAINRECORD_H
#define CALIBRATION_CTMAINRECORD_H

#include <casacore/casa/aips.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/casa/Containers/Record.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary> 
// CTMainRecord: Calibration table record access and creation
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="casacore::Record">casacore::Record</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration main table" and "record".
// </etymology>
//
// <synopsis>
// The CTMainRecord classes allow access to, and creation of, records
// in the main calibration table. Specializations for baseline-based,
// time-variable and solvable VisJones calibration table record types
// are provided through inheritance.
// </etymology>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate access to calibration table records.
// </motivation>
//
// <todo asof="98/01/01">
// (i) Deal with non-standard columns.
// </todo>

class CTMainRecord
{
 public:
   // Default null constructor, and destructor
   CTMainRecord();
   ~CTMainRecord() {};

   // Construct from an existing record
   CTMainRecord (const casacore::Record& inpRec);

   // Return as record
   const casacore::Record& record();

   // Field accessors
   // a) define
   void defineTime (const double& time);
   void defineTime (const casacore::MEpoch& time);
   void defineFieldId (const int& fieldId);
   void defineSpwId (const int& spwId);
   void defineAntenna1 (const int& antenna1);
   void defineAntenna2 (const int& antenna2);
   void defineInterval (const double& interval);
   void defineScanNo (const int& scanNo);
   void defineObsId (const int& obsId);
   void defineCParam (const casacore::Array<casacore::Complex>& param);
   void defineFParam (const casacore::Array<float>& param);
   void defineParamerr (const casacore::Array<float>& paramerr);
   void defineFlag (const casacore::Array<bool>& flag);
   void defineSnr (const casacore::Array<float>& snr);
   void defineWeight (const casacore::Array<float>& weight);

   // b) get
   void getTime (double& time);
   void getFieldId (int& fieldId);
   void getSpwId (int& spwId);
   void getAntenna1 (int& antenna1);
   void getAntenna2 (int& antenna2);
   void getInterval (double& interval);
   void getScanNo (int& scanNo);
   void getParam (casacore::Array<casacore::Complex>& param);
   void getParamerr (casacore::Array<float>& paramerr);
   void getFlag (casacore::Array<bool>& flag);
   void getSnr (casacore::Array<float>& snr);
   void getWeight (casacore::Array<float>& weight);

 protected:
   // Add to itsRecord
   void addRec (const casacore::Record& newRec);

 private:
   casacore::Record itsRecord;

 };


} //# NAMESPACE CASA - END

#endif
   
  


