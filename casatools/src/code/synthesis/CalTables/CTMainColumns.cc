//# CTMainColumns.cc: Implementation of CTMainColumns.h
//# Copyright (C) 2011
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
//# $Id$
//----------------------------------------------------------------------------

#include <string>
#include <synthesis/CalTables/CTMainColumns.h>
#include <synthesis/CalTables/RIorAParray.h>
#include <casacore/casa/Arrays/ArrayMath.h>


using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

//----------------------------------------------------------------------------

CTMainColumns::CTMainColumns(NewCalTable& calTable) 
{
// Construct from a new calibration table
// Input:
// Input:
//    calTable         const NewCalTable&           Calibration table
// Output to private data:
//    time_p           ScalarColumn<Double>&        Time
//    timeMeas_p       ScalarMeasColumn<MEpoch>&    Time as a Measure
//    timeEP_p         ScalarColumn<Double>&        Extended precision time
//    timeEPQuant_p    ScalarQuantColumn<Double>&   EP time as Quantum
//    interval_p       ScalarColumn<Double>&        Time interval
//    intervalQuant_p  ScalarQuantColumn<Double>&   Time interval as Quantum
//    antenna1_p       ScalarColumn<Int>&           Antenna 1
//    antenna2_p       ScalarColumn<Int>&           Antenna 2
//    fieldId_p        ScalarColumn<Int>&           Field id.
//    spwId_p          ScalarColumn<Int>&           Spectral window id.
//    scanNo_p         ScalarColumn<Int>&           Scan no.
//    obsId_p          ScalarColumn<Int>&           Obs Id
//    param_p          ArrayColumn<Complex>&        Cal solution params.
//    paramerr_p       ArrayColumn<Float>&          Cal solution error
//    flag_p           ArrayColumn<Bool>&           Ref. dir. as Measure
//    snr_p            ArrayColumn<Float>&          Solution SNR
//    weight_p         ArrayColumn<Float>&          Solution weight
//
  // Attach all the column accessors (including required and
  // optional columns)
  attach (calTable, time_p, NCT::TIME);
  attach (calTable, timeQuant_p, NCT::TIME);
  attach (calTable, timeMeas_p, NCT::TIME);
  attach (calTable, timeEP_p, NCT::TIME_EXTRA_PREC, true);
  attach (calTable, timeEPQuant_p, NCT::TIME_EXTRA_PREC, true);
  attach (calTable, interval_p, NCT::INTERVAL);
  attach (calTable, intervalQuant_p, NCT::INTERVAL);
  attach (calTable, fieldId_p, NCT::FIELD_ID);
  attach (calTable, spwId_p, NCT::SPECTRAL_WINDOW_ID);
  attach (calTable, antenna1_p, NCT::ANTENNA1);
  attach (calTable, antenna2_p, NCT::ANTENNA2);
  attach (calTable, scanNo_p, NCT::SCAN_NUMBER);
  attach (calTable, obsId_p, NCT::OBSERVATION_ID,true); // optional for now

  // {C,F}PARAM columns are optional, exactly one should
  //   be present
  attach (calTable, cparam_p, NCT::CPARAM, true);
  attach (calTable, fparam_p, NCT::FPARAM, true);

  attach (calTable, paramerr_p, NCT::PARAMERR);
  attach (calTable, flag_p, NCT::FLAG);
  attach (calTable, snr_p, NCT::SNR);
  attach (calTable, weight_p, NCT::WEIGHT);
  //cerr<<"CTMainColumns instantiated"<<endl;
  //cerr<<"CTMainColumns ctor: caltable name="<<calTable.tableName()<<endl;
};

//----------------------------------------------------------------------------

// Some additional methods to extract into Array<Float> generically
//   what can be: "","AP",...TBD
Array<float> ROCTMainColumns::fparamArray(std::string what,const Vector<unsigned int>& rows) {
  // Delegate to in-place method
  Array<float> f;
  fparamArray(f,what,rows);
  return f;
}
void ROCTMainColumns::fparamArray(Array<float>& arr,std::string what,const Vector<unsigned int>& rows) {
  bool byrow=(rows.nelements()>0);
  if (what=="") {
    // Get out Float values however possible
    if (!fparam().isNull()) {
      if (byrow)
	fparam().getColumnCells(RefRows(rows),arr);
      else
	fparam().getColumn(arr);
    }
    else if (!cparam().isNull()) {
      // Get amp/phase (tracked) by default
      if (byrow) {
	RIorAPArray ap(cparam().getColumnCells(RefRows(rows)));
	arr=ap.f(true);  // Tracks phase
      }
      else {
	RIorAPArray ap(cparam().getColumn());
	arr=ap.f(true);  // Tracks phase
      }
    }
    else
      throw(AipsError("Someting wrong with the caltable!"));

    return;
  }
  if (what=="AP") {
    // Convert to Amp/Ph, with Ph tracked
    if (byrow) {
      RIorAPArray ap(cparam().getColumnCells(RefRows(rows)));
      arr=ap.f(true);  // Tracks phase
    }
    else {
      RIorAPArray ap(cparam().getColumn());
      arr=ap.f(true);  // Tracks phase
    }
    return;
  }
}

Array<float> ROCTMainColumns::phase() {
  Array<float> ph;
  this->phase(ph);
  return ph;
}

void ROCTMainColumns::phase(Array<float>& ph) {
  if (!cparam().isNull()) 
    ph.assign(casacore::phase(cparam().getColumn()));
  else
    throw(AipsError("ROCTMainColumns cannot extract phase without CPARAM column."));
}

Array<float> ROCTMainColumns::cycles() {
  Array<float> c;
  this->cycles(c);
  return c;
}

void ROCTMainColumns::cycles(Array<float>& cy) {
  
  // Extract the phase, which may have cycle clips on 3rd axis
  Cube<float> ph;
  this->phase(ph);   // NB: This does NOT unwind cycles!  We detect them below
  IPosition nph(ph.shape());

  // ... and flags
  Cube<bool> fl;
  this->flag().getColumn(fl);

  // Reshape cy to match phase
  cy.resize(nph);
  cy.set(0.0);  // assume all on zeroth cycle to start

  // Don't bother to count cycles if less than 2 phases in the time-series!
  //  (Effectively, we assume zeroth cycle (in cy) for the single phase.)
  //  (In practice, spw phases may not be in the first cycle, so results
  //   in this case may not be optimal.  This is not avoidable.)
  if (nph(2)<2) return;

  // There is at least 2 phases in the time-series; we must detect cycles!

  Cube<float> cyC(cy);

  // Reference to phase slices for differencing
  int ndph(nph[2]-1);   // one fewer
  Cube<float> ph1(ph(Slice(),Slice(),Slice(1,ndph))); // reference 1:n
  Cube<float> ph0(ph(Slice(),Slice(),Slice(0,ndph))); // reference 0:n-1

  // Zero first phase on time axis when flagged
  //   This ensures cycle-detection algebra below (when some samples are flagged)
  //   will be correct, by
  //   making the 1st phase difference equal to the 2nd phase
  //   value (not some ~arbitrary difference), thereby not
  //   spuriously triggering a detected cycle, and permitting
  //   proper forward propagation of flags through the difference list
  if (ntrue(fl)>0)
    ph0.xyPlane(0)(fl.xyPlane(0))=0.0;
    
  // Form the running phase diff
  Cube<float> dph(IPosition(3,nph[0],nph[1],ndph),0.0);
  dph=ph1-ph0;
  

  float TWOPI(float(2*M_PI));
  Vector<int> ii(ndph); indgen(ii);   // A vector of indices which we will mask below
  for (int ich=0; ich<nph[1]; ++ich) {
    for (int ipol=0; ipol<nph[0]; ++ipol) {

      // Flags, this ipol, ich
      Vector<bool> flV(fl(Slice(ipol),Slice(ich),Slice(1,ndph)));    // omit first on time axis
      int nfl=ntrue(flV);
      if (nfl==ndph)   // Nothing UNflagged, so skip this ich,ipol entirely
	continue;

      // Reference current ipol,ich Vectors
      Vector<float> cyV(cyC(Slice(ipol),Slice(ich),Slice(1,ndph)));  // omit first on time axis
      Vector<float> dphV(dph(Slice(ipol),Slice(ich),Slice()));

      // If any samples flagged, (effectively) "smooth" over them in dphV,
      //   to ensure apparent cycles still detected
      // Explanation:  For each dphV that has flagged ph1 value, add this
      //  dphV to the next dphV to cancel the flagged phase value's contribution
      //  there, then zero this dphV (so it doesn't signal a cycle) i.e.,
      //  for a phase time series (capitalized values bad and flagged=x):
      // 
      //  phase  diff   revised-diff
      //  -----  ----   ----------------------------
      //  a           (no prior value to form difference)
      //  b      b-a (ok)
      //  C x    C-b                          --> 0      
      //  D x    D-C  --> (D-C)+(C-b) = (D-b) --> 0
      //  e      e-D  --> (e-D)+(D-b) = (e-b) (ok)
      //  f      f-e (ok)
      //
      //  The dphV for phase value e is now (e-b) (values C and D effectively
      //   skipped) which is correct if phase connectivity is not lost
      //   during the flagged period (which is out of our control). 
	    
      if (nfl>0) {
	Vector<int> flindices(ii(flV).getCompressedArray());  // flagged indices
	int ndiff(dphV.nelements()-1);
	for (int ifl=0; ifl<nfl; ++ifl) {
	  int iifl(flindices(ifl));
	  // This ph1 (and dph) is flagged, add its diff to the next one
	  //   then zero it
	  if (iifl<ndiff) { // (avoid propagating beyond last one)
	    dphV(iifl+1)+=dphV(iifl);
	    dphV(iifl)=0.0;
	  }
	}
      }
      
      // Where does phase INCREASE by a cycle (-180 -> +180)?
      LogicalVector posslips(dphV > float(M_PI));
      Vector<int> posindices(ii(posslips).getCompressedArray());
      int nposslips=posindices.nelements();

      if (nposslips>0) {
	for (int islip=0;islip<nposslips;++islip) {
	  int ii(posindices(islip));
	  Vector<float> cyVsub(cyV(Slice(ii,ndph-ii)));     // here to end
	  cyVsub-=TWOPI;       // must SUBTRACT 2pi for continuity
	}
      }

      // Where does phase DECREASE by a cycle (+180 -> -180)?
      MaskedArray<int> negslips(ii,LogicalVector(dphV < float(-M_PI)));
      Vector<int> negindices(negslips.getCompressedArray());
      int nnegslips=negindices.nelements();
      if (nnegslips>0) {
	for (int islip=0;islip<nnegslips;++islip) {
	  int ii(negindices(islip));
	  Vector<float> cyVadd(cyV(Slice(ii,ndph-ii)));   // here to end
	  cyVadd+=TWOPI;       // must ADD 2pi for continuity
	}
      }

    } // ipol
  } // ich

  //  cout << " cy=" << Matrix<Float>(cy.nonDegenerate())(Slice(0),Slice()) << endl;

}


//----------------------------------------------------------------------------

void CTMainColumns::attach (NewCalTable& calTable, 
				 TableColumn& tabCol, 
				 CTEnums::colDef colEnum, 
				 const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         CalTable&                  Calibration table
//    tabCol           TableColumn&               Table column accessor
//    colEnum          CTEnums::colDef   Column enum
//    optional         const Bool&                true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void CTMainColumns::attach (NewCalTable& calTable, 
				 ArrayMeasColumn<MEpoch>& tabCol, 
				 CTEnums::colDef colEnum, 
				 const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         NewCalTable&                  Calibration table
//    tabCol           ArrayMeasColumn<MEpoch>&      Table measures column 
//                                                   accessor
//    colEnum          CTEnums::colDef      Column enum
//    optional         const Bool&                   true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void CTMainColumns::attach (NewCalTable& calTable, 
				 ArrayMeasColumn<MFrequency>& tabCol, 
				 CTEnums::colDef colEnum, 
				 const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         CalTable&                     Calibration table
//    tabCol           ArrayMeasColumn<MFrequency>&  Table measures column 
//                                                   accessor
//    colEnum          CTEnums::colDef            Column enum
//    optional         const Bool&                   true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void CTMainColumns::attach (NewCalTable& calTable, 
				 ArrayMeasColumn<MDirection>& tabCol, 
				 CTEnums::colDef colEnum, 
				 const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         NewCalTable&                  Calibration table
//    tabCol           ArrayMeasColumn<MDirection>&  Table measures column 
//                                                   accessor
//    colEnum          CTEnums::colDef            Column enum
//    optional         const Bool&                   true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void CTMainColumns::attach (NewCalTable& calTable, 
				 ScalarMeasColumn<MEpoch>& tabCol, 
				 CTEnums::colDef colEnum, 
				 const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         CalTable&                   Calibration table
//    tabCol           ScalarMeasColumn<MEpoch>&   Table measures column 
//                                                 accessor
//    colEnum          CTEnums::colDef          Column enum
//    optional         const Bool&                 true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void CTMainColumns::attach (NewCalTable& calTable, 
				 ScalarQuantColumn<double>& tabCol, 
				 CTEnums::colDef colEnum, 
				 const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable    CalTable&                    Calibration table
//    tabCol      ScalarQuantColumn<Double>&   Table measures column accessor
//    colEnum     CTEnums::colDef           Column enum
//    optional    const Bool&                  true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

//----------------------------------------------------------------------------

ROCTMainColumns::ROCTMainColumns(const NewCalTable& calTable) 
{
// Construct from a calibration table
// Input:
//    calTable         const NewCalTable&                Calibration table
// Output to private data:
//    time_p           ScalarColumn<Double>&        Time
//    timeMeas_p       ROScalarMeasColumn<MEpoch>&    Time as a Measure
//    timeEP_p         ScalarColumn<Double>&        Extended precision time
//    timeEPQuant_p    ROScalarQuantColumn<Double>&   EP time as Quantum
//    interval_p       ScalarColumn<Double>&        Time interval
//    intervalQuant_p  ROScalarQuantColumn<Double>&   Time interval as Quantum
//    antenna1_p       ScalarColumn<Int>&           Antenna 1
//    antenna2_p       ScalarColumn<Int>&           Antenna 2
//    fieldId_p        ScalarColumn<Int>&           Field id.
//    spwId_p          ScalarColumn<Int>&           Spectral Window id.
//    scanNo_p         ScalarColumn<Int>&           Scan no.
//    obsId_p          ScalarColumn<Int>&           Obs Id
//    param_p          ArrayColumn<Complex>&          Solution params
//    paramerr_p       ArrayColumn<Float>&          Solution param error
//    flag_p           ArrayColumn<Bool>&           flag
//    snr_p            ArrayColumn<Float>&          Solution SNR
//    weight_p         ArrayColumn<Float>&          Solution weight
//
  // Attach all the column accessors (including required and
  // optional columns)
  attach (calTable, time_p, NCT::TIME);
  attach (calTable, timeQuant_p, NCT::TIME);
  attach (calTable, timeMeas_p, NCT::TIME);
  attach (calTable, timeEP_p, NCT::TIME_EXTRA_PREC, true);
  attach (calTable, timeEPQuant_p, NCT::TIME_EXTRA_PREC, true);
  attach (calTable, interval_p, NCT::INTERVAL);
  attach (calTable, intervalQuant_p, NCT::INTERVAL);
  attach (calTable, antenna1_p, NCT::ANTENNA1);
  attach (calTable, antenna2_p, NCT::ANTENNA2);
  attach (calTable, fieldId_p, NCT::FIELD_ID);
  attach (calTable, spwId_p, NCT::SPECTRAL_WINDOW_ID);
  attach (calTable, scanNo_p, NCT::SCAN_NUMBER);
  attach (calTable, obsId_p, NCT::OBSERVATION_ID,true);

  // {C,F}PARAM columns are optional, exactly one should
  //   be present
  attach (calTable, cparam_p, NCT::CPARAM, true);
  attach (calTable, fparam_p, NCT::FPARAM, true);

  attach (calTable, paramerr_p, NCT::PARAMERR);
  attach (calTable, flag_p, NCT::FLAG);
  attach (calTable, snr_p, NCT::SNR);
  attach (calTable, weight_p, NCT::WEIGHT);
};

//----------------------------------------------------------------------------

void ROCTMainColumns::attach (const NewCalTable& calTable, 
				   TableColumn& tabCol, 
				   CTEnums::colDef colEnum, 
				   const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         const NewCalTable&         Calibration table
//    tabCol           TableColumn&             Table column accessor
//    colEnum          CTEnums::colDef   Column enum
//    optional         const Bool&                true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void ROCTMainColumns::attach (const NewCalTable& calTable, 
				   ROArrayMeasColumn<MFrequency>& tabCol, 
				   CTEnums::colDef colEnum, 
				   const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         const NewCalTable&               Calibration table
//    tabCol           ROArrayMeasColumn<MFrequency>&   Table measures 
//                                                      column accessor
//    colEnum          CTEnums::colDef         Column enum
//    optional         const Bool&                      true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void ROCTMainColumns::attach (const NewCalTable& calTable, 
				   ROArrayMeasColumn<MEpoch>& tabCol, 
				   CTEnums::colDef colEnum, 
				   const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         const NewCalTable&               Calibration table
//    tabCol           ROArrayMeasColumn<MEpoch>&       Table measures 
//                                                      column accessor
//    colEnum          CTEnums::colDef         Column enum
//    optional         const Bool&                      true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void ROCTMainColumns::attach (const NewCalTable& calTable, 
				   ROArrayMeasColumn<MDirection>& tabCol, 
				   CTEnums::colDef colEnum, 
				   const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         const NewCalTable&               Calibration table
//    tabCol           ROArrayMeasColumn<MDirection>&   Table measures 
//                                                      column accessor
//    colEnum          CTEnums::colDef         Column enum
//    optional         const Bool&                      true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void ROCTMainColumns::attach (const NewCalTable& calTable, 
				   ROScalarMeasColumn<MEpoch>& tabCol, 
				   CTEnums::colDef colEnum, 
				   const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable         const NewCalTable&           Calibration table
//    tabCol           ROScalarMeasColumn<MEpoch>&  Table measures column 
//                                                  accessor
//    colEnum          CTEnums::colDef     Column enum
//    optional         const Bool&                  true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

//----------------------------------------------------------------------------

void ROCTMainColumns::attach (const NewCalTable& calTable, 
			      ROScalarQuantColumn<double>& tabCol, 
			      CTEnums::colDef colEnum, 
			      const bool& optional)
{
// Attach a column accessor to the calibration table
// Input:
//    calTable    const NewCalTable&             Calibration table
//    tabCol      ROScalarQuantColumn<Double>&   Scalar quantum column accessor
//    colEnum     CTEnums::colDef       Column enum
//    optional    const Bool&                    true if optional column
// Output to private data:
//
  // Convert to column name
  std::string colName = NCT::fieldName (colEnum);

  // Check if an optional column
  if (optional) {
    if (calTable.tableDesc().isColumn(colName)) {
      tabCol.attach (calTable, colName);
    };
  } else {
    tabCol.attach (calTable, colName);
  };
};

} //# NAMESPACE CASA - END

