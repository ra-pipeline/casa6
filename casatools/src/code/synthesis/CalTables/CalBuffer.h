//# CalBuffer.h: Calibration table buffer
//# Copyright (C) 1996,1997,1998,2001,2003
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
//# $Id$

#ifndef CALIBRATION_CALBUFFER_H
#define CALIBRATION_CALBUFFER_H

#include <synthesis/CalTables/CalIterBase.h>
#include <synthesis/CalTables/CalTable.h>
#include <synthesis/CalTables/CalMainColumns.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary> 
// CalBuffer: Calibration table buffer
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
//   <li> <linkto class="CalIterBase">CalIterBase</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration table" and "buffer"
// </etymology>
//
// <synopsis>
// The CalBuffer class holds a buffer, optinally connected to a 
// calibration table iterator (as derived from CalIterBase). 
// Specializations for baseline-based, time-variable and solvable 
// VisJones calibration table formats are provided through 
// inheritance.
// </synopsis>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate calibration table data buffers.
// </motivation>
//
// <todo asof="01/08/01">
// (i) Deal with non-standard columns.
// </todo>

class CalBuffer 
{
 public:
  // Default constructor. No connection to an underlying
  // calibration table iterator in this case.
  CalBuffer();

  // Construct from a calibration table iterator. The calibration
  // buffer will remain synchronized with the iterator.
  CalBuffer (CalIterBase& calIter);

  // Default destructor
  virtual ~CalBuffer();

  // Invalidate the current calibration buffer. This signals
  // that a re-read is required as the iterator has advanced.
  virtual void invalidate();

  // Write the current buffer at the end of a specified cal table (NYI)
  virtual void append (CalTable& /*calTable*/) {};

  // casacore::Data field accessors
  casacore::Vector<double>& time();
  //  casacore::Vector<casacore::MEpoch>& timeMeas();
  casacore::Vector<double>& timeEP();
  casacore::Vector<double>& interval();
  casacore::Vector<int>& antenna1();
  casacore::Vector<int>& feed1();
  casacore::Vector<int>& fieldId();
  casacore::Vector<int>& arrayId();
  casacore::Vector<int>& obsId();
  casacore::Vector<int>& scanNo();
  casacore::Vector<int>& processorId();
  casacore::Vector<int>& stateId();
  casacore::Vector<int>& phaseId();
  casacore::Vector<int>& pulsarBin();
  casacore::Vector<int>& pulsarGateId();
  casacore::Vector<int>& freqGrp();
  casacore::Vector<casacore::String>& freqGrpName();
  casacore::Vector<casacore::String>& fieldName();
  casacore::Vector<casacore::String>& fieldCode();
  casacore::Vector<casacore::String>& sourceName();
  casacore::Vector<casacore::String>& sourceCode();
  casacore::Vector<int>& calGrp();
  casacore::Array<casacore::Complex>& gain();
  casacore::Array<int>& refAnt();
  casacore::Array<int>& refFeed();
  casacore::Array<int>& refReceptor();
  casacore::Array<double>& refFreq();
  casacore::Vector<int>& measFreqRef();
  casacore::Array<double>& refDir();
  casacore::Vector<int>& measDirRef();
  casacore::Vector<int>& calDescId();
  casacore::Vector<int>& calHistoryId(); 

 protected:

 private:
  // true if connected to underlying iterator
  bool connectedToIter_p;

  // Ptr to cal main columns accessor
  CalMainColumns* calMainCol_p;

  // Buffer fields
  casacore::Vector<double> time_p;
  casacore::Vector<casacore::MEpoch> timeMeas_p;
  casacore::Vector<double> timeEP_p;
  casacore::Vector<double> interval_p;
  casacore::Vector<int> antenna1_p;
  casacore::Vector<int> feed1_p;
  casacore::Vector<int> fieldId_p;
  casacore::Vector<int> arrayId_p;
  casacore::Vector<int> obsId_p;
  casacore::Vector<int> scanNo_p;
  casacore::Vector<int> processorId_p;
  casacore::Vector<int> stateId_p;
  casacore::Vector<int> phaseId_p;
  casacore::Vector<int> pulsarBin_p;
  casacore::Vector<int> pulsarGateId_p;
  casacore::Vector<int> freqGrp_p;
  casacore::Vector<casacore::String> freqGrpName_p;
  casacore::Vector<casacore::String> fieldName_p;
  casacore::Vector<casacore::String> fieldCode_p;
  casacore::Vector<casacore::String> sourceName_p;
  casacore::Vector<casacore::String> sourceCode_p;
  casacore::Vector<int> calGrp_p;
  casacore::Array<casacore::Complex> gain_p;
  casacore::Array<int> refAnt_p;
  casacore::Array<int> refFeed_p;
  casacore::Array<int> refReceptor_p;
  casacore::Array<double> refFreq_p;
  casacore::Vector<int> measFreqRef_p;
  casacore::Array<double> refDir_p;
  casacore::Vector<int> measDirRef_p;
  casacore::Vector<int> calDescId_p;
  casacore::Vector<int> calHistoryId_p;

  // Buffer field status flags
  bool timeOK_p;
  bool timeMeasOK_p;
  bool timeEPOK_p;
  bool intervalOK_p;
  bool antenna1OK_p;
  bool feed1OK_p;
  bool fieldIdOK_p;
  bool arrayIdOK_p;
  bool obsIdOK_p;
  bool scanNoOK_p;
  bool processorIdOK_p;
  bool stateIdOK_p;
  bool phaseIdOK_p;
  bool pulsarBinOK_p;
  bool pulsarGateIdOK_p;
  bool freqGrpOK_p;
  bool freqGrpNameOK_p;
  bool fieldNameOK_p;
  bool fieldCodeOK_p;
  bool sourceNameOK_p;
  bool sourceCodeOK_p;
  bool calGrpOK_p;
  bool gainOK_p;
  bool refAntOK_p;
  bool refFeedOK_p;
  bool refReceptorOK_p;
  bool refFreqOK_p;
  bool measFreqRefOK_p;
  bool refDirOK_p;
  bool measDirRefOK_p;
  bool calDescIdOK_p;
  bool calHistoryIdOK_p;
};


} //# NAMESPACE CASA - END

#endif
   
  



