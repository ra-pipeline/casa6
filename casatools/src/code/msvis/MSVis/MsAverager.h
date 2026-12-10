//# MsAverager.h: Measurement Sets (Visiablity Averager)
//# Copyright (C) 2003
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
//#
//# -------------------------------------------------------------------------

#if !defined MSAVERAGER_H
#define MSAVERAGER_H


#include <casacore/casa/aips.h>

#include <casacore/tables/Tables/SetupNewTab.h>
//#include <tables/Tables/Table.h>
#include <casacore/tables/Tables/MemoryTable.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/DataMan/StManAipsIO.h>

#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>

#include <list>

#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/VisSet.h>
//#include <msvis/MSVis/SubMS.h>
#include <msvis/MSVis/SelectAverageSpw.h>



///////////////////////////////////////////////////////////////////////////////
//# Start of documentation.    
//
// <summary>
// A class to average a visibilty data set in time and/or channel
// </summary>
//
// <use visibility=export>
//
// <reviewed reviewer="Me" date="2007/12/25" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> VisBuffer
//   <li> MeasurementSet
// </prerequisite>
//
// <etymology>
// From "visibility", "time", "channel", "polarization" and "averaging".
// </etymology>
//
// <synopsis>
// This class averages VisBuffers in time, channel.
// </synopsis>
//
// <example>
//   casacore::MS ms("ngc5921.ms" casacore::Table::Update);
//   MsAverager msa(ms);
//   //chanlist is matrix of int its rows [spwid, start, end, step] 
//   msa.setAverager(chanlist, 90, 32, "data", "SCALAR");
//   if (msa.ok()) { 
//      casacore::MS avems;
//      msa.getMS(avems);   
//   }
//   
// </example>
//
// <motivation>
// Provide time/channel averaging capabilities for plotxy. 
// </motivation>
//
// <thrown>
//    <li>
//    <li>
// </thrown>
//
// <todo asof="2007/12/25">
//   <li> everything, and
//   <li> everything else
// </todo>

//# End of documentation.    
///////////////////////////////////////////////////////////////////////////////

namespace casa {


class MsAverager
{

public:
   enum OutputMode {
     TableMS = 1,   
     ListBuffer
   };

   MsAverager(casacore::MS*, OutputMode = MsAverager::TableMS);
   ~MsAverager();

   void reset(casacore::MS*, OutputMode = MsAverager::TableMS);
   void getMS(casacore::MS& ms);
   void getXY(casacore::Vector<double>& x, casacore::Vector<double>& y, 
              casacore::Vector<int>& f, int pol);
   void getMap(casacore::Matrix<int>& rowMap, casacore::Matrix<int>& chanMap);
    
   //average engine and its status 
   void setAverager(
              const casacore::Matrix<int>& chanList,
              const casacore::Matrix<int>& baselines,
              double aveTime, int aveChan,
              const casacore::String& column = "DATA",
              const casacore::String& aveMode = "VECTOR",
              const bool& aveFlag = false,
              const bool& aveScan = false,
              const bool& aveBline = false,
              const bool& aveArray = false,
              const bool& aveVelo = false,
              const casacore::String& restfreq = "",
              const casacore::String& frame = "",
              const casacore::String& doppler = "");
   bool ok() {return aveOK;}
   int outputFormat() {return outputMode;}

   void showColumnNames();
   bool isDataColumn(const casacore::String& colNmae);
   bool hasColumn(const casacore::String& colName);
   static int baselineRow(const int& nAnt, const int& a, const int& b); 
   int baselineRow(const int& a = -1, const int& b = -1); 

   void putAveBuffer(double bufTime, int bufField, int bufScan,
                     int bufArray, VisBuffer& p, int nTime);
   void initAveBuffer(double bufTime, VisBuffer& p, int nAnt, int nChan);
   void putAveTable(double bufTime, int bufField, int bufScan,
                    int bufArray, int bufSpw, VisBuffer& p, int nTime, 
                    double timeShift);
   void showVisRow(casacore::Cube<casacore::Complex>& vc, int row);
   void showMsRow(casacore::MSMainColumns* msc, int row);
   void showAveMap(casacore::Matrix<int>& rmap, casacore::Matrix<int>& cmap);

   const static casacore::String DataColumn[4];
   int npol() {return nAvePol;}
   int nchan() {return nAveChan;}
   int nAnt() {return nAntenna;}

private:
   //to be averaged
   void cleanup();
   casacore::MS* pMS;
   VisSet* vs;
   casacore::String msName;
   //casacore::MSDerivedValues *msdv;

   //averaged, store as MS
   casacore::MS aMS;
   int msRow;
   casacore::MSMainColumns *msc;
   //casacore::MSColumns *msc;
   
   //averaged, store as VBs 
   VisBuffer* pAveBuff;
   std::list<VisBuffer*> aveList;

   //averaging inputs, ideally, calculate only needed column
   casacore::String column;

   //selected channels for each piece for spw expression
   //each row contains [spwid, start, end, stride]
   //may contains multiple rows of same spwid
   casacore::Matrix<int> chanList;

   casacore::Vector<SAS> spw;

   //map between averaged and original 
   casacore::Matrix<int> aveChanMap;
   //casacore::Matrix<casacore::Double> aveTimeMap;
   casacore::Matrix<int> aveRowMap;

   //averaging requirements
   casacore::String aveMode;
   double aveTime;
   int aveChan;
   bool aveFlag;
   bool crossScans;
   bool crossBlines;
   bool crossArrays;
   bool crossSpws;
   bool aveVel;
   bool sorryVel;
   casacore::Matrix<int> baselines;

   //size of the averaged
   int nAveChan;
   int nAveTime;
   int nAveRow;
   int nAvePol;
   int nAntenna;

   casacore::String restfreq;
   casacore::String frame;
   casacore::String doppler;

   bool aveOK;

   //utility
   static const casacore::String clname;
   //SLog *log;

   int outputMode;

  
};


} 
#endif


