//# Partition.h: this defines Partition which creates an casacore::MS that is a subset of
//# an casacore::MS without any changes to the subtables.
//# 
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
//#
//# $Id$
#include <string>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/ms/MeasurementSets/MSMainColumns.h>
#include <casacore/ms/MeasurementSets/MSMainEnums.h>
//#include <msvis/MSVis/VisIterator.h>
#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
//#include <casa/Utilities/std::shared_ptr.h>
#include <msvis/MSVis/SubMS.h>

#ifndef MSVIS_PARTITION_H
namespace casacore{

template<class T> class ArrayColumn;
}

namespace casa { //# NAMESPACE CASA - BEGIN

#define MSVIS_PARTITION_H

// <summary>
// Partition makes a subset of an existing casacore::MS without remapping any indices
// or resizing any subtables (unlike SubMS).
// </summary>

// <visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> MeasurementSet
//   <li> SubMS
// </prerequisite>
//
// <etymology>
// Partition an MS.
// </etymology>
//
// <synopsis>
// The order of operations (as in ms::partition()) is:
//      ctor
//      setmsselect
//      selectTime
//      makePartition
// </synopsis>

//casacore::Bool isAllColumns(const casacore::Vector<casacore::MS::PredefinedColumns>& colNames);

class Partition
{
public:
  Partition(std::string& theMS, casacore::Table::TableOption option = casacore::Table::Old);
  
  // construct from an MS
  Partition(casacore::MeasurementSet& ms);

  virtual ~Partition();
  
  // Change or Set the casacore::MS this casacore::MSSelector refers to.
  void setMS(casacore::MeasurementSet& ms);

  // Select spw and channels for each spw.
  // It returns true on success and false on failure.
  bool selectSpw(const std::string& spwstr);

  //select casacore::Time and time averaging or regridding
  //void selectTime();

  //select stuff using msselection syntax ...time is left out
  // call it separately with timebin
  bool setmsselect(const std::string& spw="", const std::string& field="",
		   const std::string& baseline="", const std::string& scan="",
                   const std::string& uvrange="", const std::string& taql="",
		   const std::string& subarray="", const std::string& intent="",
                   const std::string& obs="");

  // Select source or field
  bool selectSource(const casacore::Vector<int>& fieldid);
  
  // Select Antennas to split out  
  void selectAntenna(casacore::Vector<int>& antennaids, casacore::Vector<std::string>& antennaSel)
  {
    antennaSel_p = SubMS::pickAntennas(antennaId_p, antennaSelStr_p,
				       antennaids, antennaSel);
  } 

  // Select array IDs to use.
  void selectArray(const std::string& subarray);

  //select time parameters
  void selectTime(double timeBin=-1.0, std::string timerng="");

  //void selectSource(casacore::Vector<casacore::String> sourceid);

  //Method to set if a phase Center rotation is needed
  //void setPhaseCenter(casacore::Int fieldid, casacore::MDirection& newPhaseCenter);

  //Method to make the partition.
  //
  //TileShape of size 1 can have 2 values [0], and [1] ...these are used in to
  //determine the tileshape by using MSTileLayout. Otherwise it has to be a
  //vector size 3 e.g [4, 15, 351] => a tile shape of 4 stokes, 15 channels 351
  //rows.
  //
  // combine sets combine_p.  (Columns to ignore while time averaging.)
  //
  bool makePartition(std::string& outname, std::string& whichDataCol,
		     const casacore::Vector<int>& tileShape=casacore::Vector<int>(1, 0),
		     const std::string& combine="");

  //Method to make a scratch partition and even in memory if posssible
  //Useful if temporary subselection/averaging is necessary
  // It'll be in memory if the basic output ms is less than half of 
  // memory reported by casacore::HostInfo unless forced to by user...
  virtual casacore::MeasurementSet* makeScratchPartition(const casacore::Vector<casacore::MS::PredefinedColumns>& whichDataCols, 
  				   const bool forceInMemory=false);
  // In this form whichDataCol gets passed to parseColumnNames().
  virtual casacore::MeasurementSet* makeScratchPartition(const std::string& whichDataCol,
  				   const bool forceInMemory=false);

  // This sets up a default new ms
  // Declared static as it can be called directly outside of Partition.
  // Therefore it is not dependent on any member variable.
  static casacore::MeasurementSet* setupMS(const std::string& msname, const casacore::MeasurementSet& inms,
				 const int nchan, const int npol, const std::string& telescop,
                                 const casacore::Vector<casacore::MS::PredefinedColumns>& colNamesTok,
  				 const int obstype=0);

  // Same as above except allowing manual tileshapes
  static casacore::MeasurementSet* setupMS(const std::string& msname, const casacore::MeasurementSet& inms,
				 const int nchan, const int npol,
                                 const casacore::Vector<casacore::MS::PredefinedColumns>& colNamesTok,
  				 const casacore::Vector<int>& tileShape=casacore::Vector<int>(1,0));
  
  void verifyColumns(const casacore::MeasurementSet& ms, const casacore::Vector<casacore::MS::PredefinedColumns>& colNames);
private:
  //method that returns the selected ms (?! - but it's Boolean - RR)
  bool makeSelection();

  // (Sub)table fillers.
  bool fillAllTables(const casacore::Vector<casacore::MS::PredefinedColumns>& colNames);
  bool fillMainTable(const casacore::Vector<casacore::MS::PredefinedColumns>& colNames);

  //  casacore::Bool writeDiffSpwShape(const casacore::Vector<casacore::MS::PredefinedColumns>& colNames);
  bool fillAccessoryMainCols();

  // *** Private member functions ***
  bool getDataColumn(casacore::ArrayColumn<casacore::Complex>& data,
                     const casacore::MS::PredefinedColumns colName);
  bool getDataColumn(casacore::ArrayColumn<float>& data,
                     const casacore::MS::PredefinedColumns colName);
  bool putDataColumn(casacore::MSColumns& msc, casacore::ArrayColumn<casacore::Complex>& data,
                     const casacore::MS::PredefinedColumns datacol,
                     const bool writeToDataCol=false);
  bool putDataColumn(casacore::MSColumns& msc, casacore::ArrayColumn<float>& data,
                     const casacore::MS::PredefinedColumns datacol,
                     const bool writeToDataCol=false);

  // This method uses VisIter for efficient copy mode data transfer
  bool copyDataFlagsWtSp(const casacore::Vector<casacore::MS::PredefinedColumns>& colNames,
                         const bool writeToDataCol);

  // Used in a couple of places to estimate how much memory to grab.
  double n_bytes() {return mssel_p.nrow() * maxnchan_p * maxncorr_p *
                           sizeof(casacore::Complex);}

  // Read the input, time average it to timeBin_p, and write the output.
  bool doTimeAver(const casacore::Vector<casacore::MS::PredefinedColumns>& dataColNames);

  // Fills mapper[ntok] with a map from dataColumn indices to ArrayColumns in
  // the output.  mapper must have ntok slots!
  static void getDataColMap(casacore::MSMainColumns* msc, casacore::ArrayColumn<casacore::Complex>* mapper,
			    unsigned int ntok,
			    const casacore::Vector<casacore::MS::PredefinedColumns>& colEnums);

  // *** Member variables ***

  // Initialized* by ctors.  (Maintain order both here and in ctors.)
  //  * not necessarily to anything useful.
  casacore::MeasurementSet ms_p, mssel_p;
  casacore::MSMainColumns * msc_p;		// columns of msOut_p
  casacore::MSColumns * mscIn_p;
  bool   antennaSel_p;		// Selecting by antenna?
  double timeBin_p;
  std::string scanString_p,          // Selects scans by #number#.  Historically named.
         intentString_p,        // Selects scans by string.  scanString_p was taken.
         obsString_p,           // casacore::String for observationID selection.
         uvrangeString_p, taqlString_p;
  std::string timeRange_p, arrayExpr_p, corrString_p;
  std::string combine_p;          // Should time averaging not split bins by
                             // scan #, observation, and/or state ID?
                             // Must be lowercase at all times.
  int maxnchan_p,    // The maximum # of channels and correlations for each
      maxncorr_p;    // selected DDID.  (casacore::Int because NUM_CHAN and NUM_CORR
                     // are casacore::Int instead of uInt.)

  // Uninitialized by ctors.
  casacore::MeasurementSet msOut_p;
  casacore::Vector<int> spw_p;      // Selected spw numbers
  casacore::Vector<int> fieldid_p;
  casacore::Vector<std::string> antennaSelStr_p;
  casacore::Vector<int> antennaId_p;
  casacore::Vector<int> arrayId_p;
  casacore::Matrix<double> selTimeRanges_p;
};

} //# NAMESPACE CASA - END

#endif

