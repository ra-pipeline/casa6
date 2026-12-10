//# CalMainColumns.h: Calibration table cal_main column access
//# Copyright (C) 1996,1997,1998,2001,2002,2003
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

#ifndef CALIBRATION_ROCALMAINCOLUMNS2_H
#define CALIBRATION_ROCALMAINCOLUMNS2_H

#include <casacore/casa/aips.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/measures/Measures/MFrequency.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/measures/TableMeasures/TableMeasColumn.h>
#include <casacore/measures/TableMeasures/ScalarMeasColumn.h>
#include <casacore/measures/TableMeasures/ArrayMeasColumn.h>
#include <casacore/measures/TableMeasures/ScalarQuantColumn.h>
#include <synthesis/CalTables/CalTable2.h>
#include <msvis/MSVis/MSCalEnums.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  template<class T>
  class ROCalMainColumns2
  {
  public:
    // Construct from a calibration table
    ROCalMainColumns2 (const CalTable2& calTable);
    
    // Default destructor
    virtual ~ROCalMainColumns2() {};
    
    // Read-only column accessors
    const casacore::ScalarColumn<double>& time() const {return time_p;};
    const casacore::ROScalarMeasColumn<casacore::MEpoch>& timeMeas() const {return timeMeas_p;};
    const casacore::ScalarColumn<double>& timeEP() const {return timeEP_p;};
    const casacore::ROScalarQuantColumn<double>& timeEPQuant() const
    {return timeEPQuant_p;};
    const casacore::ScalarColumn<double>& interval() const {return interval_p;};
    const casacore::ROScalarQuantColumn<double>& intervalQuant() const
    {return intervalQuant_p;};
    const casacore::ScalarColumn<int>& antenna1() const {return antenna1_p;};
    const casacore::ScalarColumn<int>& feed1() const {return feed1_p;};
    const casacore::ScalarColumn<int>& fieldId() const {return fieldId_p;};
    const casacore::ScalarColumn<int>& arrayId() const {return arrayId_p;};
    const casacore::ScalarColumn<int>& obsId() const {return obsId_p;};
    const casacore::ScalarColumn<int>& scanNo() const {return scanNo_p;};
    const casacore::ScalarColumn<int>& processorId() const {return processorId_p;};
    const casacore::ScalarColumn<int>& stateId() const {return stateId_p;};
    const casacore::ScalarColumn<int>& phaseId() const {return phaseId_p;};
    const casacore::ScalarColumn<int>& pulsarBin() const {return pulsarBin_p;};
    const casacore::ScalarColumn<int>& pulsarGateId() const {return pulsarGateId_p;};
    const casacore::ScalarColumn<int>& freqGrp() const {return freqGrp_p;};
    const casacore::ScalarColumn<casacore::String>& freqGrpName() const {return freqGrpName_p;};
    const casacore::ScalarColumn<casacore::String>& fieldName() const {return fieldName_p;};
    const casacore::ScalarColumn<casacore::String>& fieldCode() const {return fieldCode_p;};
    const casacore::ScalarColumn<casacore::String>& sourceName() const {return sourceName_p;};
    const casacore::ScalarColumn<casacore::String>& sourceCode() const {return sourceCode_p;};
    const casacore::ScalarColumn<int>& calGrp() const {return calGrp_p;};
    //const casacore::ArrayColumn<casacore::Complex>& gain() const {return gain_p;};
    const casacore::ArrayColumn<T>& gain() const {return gain_p;};
    const casacore::ArrayColumn<float>& solvePar() const {return solvePar_p;};
    const casacore::ArrayColumn<int>& refAnt() const {return refAnt_p;};
    const casacore::ArrayColumn<int>& refFeed() const {return refFeed_p;};
    const casacore::ArrayColumn<int>& refReceptor() const {return refReceptor_p;};
    const casacore::ArrayColumn<double>& refFreq() const {return refFreq_p;};
    const casacore::ROArrayMeasColumn<casacore::MFrequency>& refFreqMeas() const
    {return refFreqMeas_p;};
    const casacore::ScalarColumn<int>& measFreqRef() const {return measFreqRef_p;};
    const casacore::ArrayColumn<double>& refDir() const {return refDir_p;};
    const casacore::ROArrayMeasColumn<casacore::MDirection>& refDirMeas() const
    {return refDirMeas_p;};
    const casacore::ScalarColumn<int>& measDirRef() const {return measDirRef_p;};
    const casacore::ScalarColumn<int>& calDescId() const {return calDescId_p;};
    const casacore::ScalarColumn<int>& calHistoryId() const {return calHistoryId_p;};
    
  protected:
    // Prohibit public use of the null constructor, which
    // does not produce a usable object.
    ROCalMainColumns2() {};
    
    // Return a CalTable as a casacore::Table reference. Utilizes friendship
    // relationship with class CalTable.
    const casacore::Table& asTable(const CalTable2& calTable) 
    {return calTable.calMainAsTable();}
    
    // Attach a table column accessor
    void attach (const CalTable2& calTable, casacore::TableColumn& tabCol, 
		 MSCalEnums::colDef colEnum, const bool& optional = false);
    void attach (const CalTable2& calTable, 
		 casacore::ROArrayMeasColumn<casacore::MEpoch>& tabCol,
		 MSCalEnums::colDef colEnum, const bool& optional = false);
    void attach (const CalTable2& calTable, 
		 casacore::ROArrayMeasColumn<casacore::MFrequency>& tabCol,
		 MSCalEnums::colDef colEnum, const bool& optional = false);
    void attach (const CalTable2& calTable, 
		 casacore::ROArrayMeasColumn<casacore::MDirection>& tabCol,
		 MSCalEnums::colDef colEnum, const bool& optional = false);
    void attach (const CalTable2& calTable, casacore::ROScalarMeasColumn<casacore::MEpoch>& tabCol,
		 MSCalEnums::colDef colEnum, const bool& optional = false);
    void attach (const CalTable2& calTable, casacore::ROScalarQuantColumn<double>& tabCol,
		 MSCalEnums::colDef colEnum, const bool& optional = false);
    
  private:
    // Prohibit copy constructor and assignment operator 
    ROCalMainColumns2 (const ROCalMainColumns2&);
    ROCalMainColumns2& operator= (const ROCalMainColumns2&);
    
    // Private column accessors
    casacore::ScalarColumn<double> time_p;
    casacore::ROScalarMeasColumn<casacore::MEpoch> timeMeas_p;
    casacore::ScalarColumn<double> timeEP_p;
    casacore::ROScalarQuantColumn<double> timeEPQuant_p;
    casacore::ScalarColumn<double> interval_p;
    casacore::ROScalarQuantColumn<double> intervalQuant_p;
    casacore::ScalarColumn<int> antenna1_p;
    casacore::ScalarColumn<int> feed1_p;
    casacore::ScalarColumn<int> fieldId_p;
    casacore::ScalarColumn<int> arrayId_p;
    casacore::ScalarColumn<int> obsId_p;
    casacore::ScalarColumn<int> scanNo_p;
    casacore::ScalarColumn<int> processorId_p;
    casacore::ScalarColumn<int> stateId_p;
    casacore::ScalarColumn<int> phaseId_p;
    casacore::ScalarColumn<int> pulsarBin_p;
    casacore::ScalarColumn<int> pulsarGateId_p;
    casacore::ScalarColumn<int> freqGrp_p;
    casacore::ScalarColumn<casacore::String> freqGrpName_p;
    casacore::ScalarColumn<casacore::String> fieldName_p;
    casacore::ScalarColumn<casacore::String> fieldCode_p;
    casacore::ScalarColumn<casacore::String> sourceName_p;
    casacore::ScalarColumn<casacore::String> sourceCode_p;
    casacore::ScalarColumn<int> calGrp_p;
    //casacore::ArrayColumn<casacore::Complex> gain_p;
    casacore::ArrayColumn<T> gain_p;
    casacore::ArrayColumn<float> solvePar_p;
    casacore::ArrayColumn<int> refAnt_p;
    casacore::ArrayColumn<int> refFeed_p;
    casacore::ArrayColumn<int> refReceptor_p;
    casacore::ArrayColumn<double> refFreq_p;
    casacore::ROArrayMeasColumn<casacore::MFrequency> refFreqMeas_p;
    casacore::ScalarColumn<int> measFreqRef_p;
    casacore::ArrayColumn<double> refDir_p;
    casacore::ROArrayMeasColumn<casacore::MDirection> refDirMeas_p;
    casacore::ScalarColumn<int> measDirRef_p;
    casacore::ScalarColumn<int> calDescId_p;
    casacore::ScalarColumn<int> calHistoryId_p;
  };
  
}


#ifndef AIPS_NO_TEMPLATE_SRC
#include <synthesis/CalTables/ROCalMainColumns2.tcc>
#endif

#endif
