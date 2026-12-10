//# CalMainRecord.h: Calibration table record access and creation
//# Copyright (C) 1996,1997,1998,2001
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

#ifndef CALIBRATION_CALMAINRECORD_H
#define CALIBRATION_CALMAINRECORD_H

#include <casacore/casa/aips.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/casa/Containers/Record.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary> 
// CalMainRecord: Calibration table record access and creation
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
// The CalMainRecord classes allow access to, and creation of, records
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

class CalMainRecord
{
 public:
   // Default null constructor, and destructor
   CalMainRecord();
   ~CalMainRecord() {};

   // Construct from an existing record
   CalMainRecord (const casacore::Record& inpRec);

   // Return as record
   const casacore::Record& record();

   // Field accessors
   // a) define
   void defineTime (const double& time);
   void defineTime (const casacore::MEpoch& time);
   void defineTimeEP (const double& timeEP);
   void defineInterval (const double& interval);
   void defineAntenna1 (const int& antenna1);
   void defineFeed1 (const int& feed1);
   void defineFieldId (const int& fieldId);
   void defineArrayId (const int& arrayId);
   void defineObsId (const int& obsId);
   void defineScanNo (const int& scanNo);
   void defineProcessorId (const int& processorId);
   void defineStateId (const int& stateId);
   void definePhaseId (const int& phaseId);
   void definePulsarBin (const int& pulsarBin);
   void definePulsarGateId (const int& pulsarGateId);
   void defineFreqGrp (const int& freqGrp);
   void defineFreqGrpName (const casacore::String& freqGrpName);
   void defineFieldName (const casacore::String& fieldName);
   void defineFieldCode (const casacore::String& fieldCode);
   void defineSourceName (const casacore::String& sourceName);
   void defineSourceCode (const casacore::String& sourceCode);
   void defineCalGrp (const int& calGrp);
   void defineGain (const casacore::Array<casacore::Complex>& gain);
   void defineRefAnt (const casacore::Array<int>& refAnt);
   void defineRefFeed (const casacore::Array<int>& refFeed);
   void defineRefReceptor (const casacore::Array<int>& refReceptor);
   void defineRefFreq (const casacore::Array<double>& refFreq);
   void defineMeasFreqRef (const int& measFreqRef);
   void defineRefDir (const casacore::Array<double>& refDir);
   void defineMeasDirRef (const int& measDirRef);
   void defineCalDescId (const int& calDescId);
   void defineCalHistoryId (const int& calHistoryId);

   // b) get
   void getTime (double& time);
   void getTimeEP (double& timeEP);
   void getInterval (double& interval);
   void getAntenna1 (int& antenna1);
   void getFeed1 (int& feed1);
   void getFieldId (int& fieldId);
   void getArrayId (int& arrayId);
   void getObsId (int& obsId);
   void getScanNo (int& scanNo);
   void getProcessorId (int& processorId);
   void getStateId (int& stateId);
   void getPhaseId (int& phaseId);
   void getPulsarBin (int& pulsarBin);
   void getPulsarGateId (int& pulsarGateId);
   void getFreqGrp (int& freqGrp);
   void getFreqGrpName (casacore::String& freqGrpName);
   void getFieldName (casacore::String& fieldName);
   void getFieldCode (casacore::String& fieldCode);
   void getSourceName (casacore::String& sourceName);
   void getSourceCode (casacore::String& sourceCode);
   void getCalGrp (int& calGrp);
   void getGain (casacore::Array<casacore::Complex>& gain);
   void getRefAnt (casacore::Array<int>& refAnt);
   void getRefFeed (casacore::Array<int>& refFeed);
   void getRefReceptor (casacore::Array<int>& refReceptor);
   void getRefFreq (casacore::Array<double>& refFreq);
   void getMeasFreqRef (int& measFreqRef);
   void getRefDir (casacore::Array<double>& refDir);
   void getMeasDirRef (int& measDirRef);
   void getCalDescId (int& calDescId);
   void getCalHistoryId (int& calHistoryId);

 protected:
   // Add to itsRecord
   void addRec (const casacore::Record& newRec);

   // Field accessors for fit parameters.
   // Used in separate parts of the inheritance tree.
   // a) define
   void dTotalSolnOk (const bool& totalSolnOk);
   void dTotalFit (const float& totalFit);
   void dTotalFitWgt (const float& totalFitWgt);
   void dSolnOk (const casacore::Array <bool>& solnOk);
   void dFit (const casacore::Array <float>& fit);
   void dFitWgt (const casacore::Array <float>& fitWgt);
   void dFlag (const casacore::Array <bool>& flag);
   void dSnr (const casacore::Array <float>& snr);

   // b) get
   void gTotalSolnOk (bool& totalSolnOk);
   void gTotalFit (float& totalFit);
   void gTotalFitWgt (float& totalFitWgt);
   void gSolnOk (casacore::Array <bool>& solnOk);
   void gFit (casacore::Array <float>& fit);
   void gFitWgt (casacore::Array <float>& fitWgt);
   void gFlag (casacore::Array <bool>& flag);
   void gSnr (casacore::Array <float>& snr);

 private:
   casacore::Record itsRecord;

 };


} //# NAMESPACE CASA - END

#endif
   
  



