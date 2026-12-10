//# ATCAFiller.h: Definition for ATCA filler 
//# Copyright (C) 2004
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
//# $Id: ATCAFiller.h,v 1.6 2004/12/13 04:44:35 mwiering Exp $

#ifndef ATNF_ATCAFILLER_H
#define ATNF_ATCAFILLER_H

//# Includes
#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/tables/DataMan/TiledDataStManAccessor.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>

#include <casacore/casa/namespace.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class ATCAFiller {
public:

  // Construct the ATCAFiller
  ATCAFiller();

  ~ATCAFiller();

  // return the ATCA required tabledesc, this is the standard MeasurementSet
  // plus ATCA specific additions.
  static casacore::TableDesc atcaTableDesc(bool compress);

  // make the ATCA specific MeasurementSet
  static casacore::MeasurementSet makeTable(const casacore::String& tableName, bool compress,
    bool cabb);

  // make the subtables with ATCA specific additions
  static void makeSubTables(casacore::MS& ms, casacore::Table::TableOption option, bool cabb);

  // Open the measurement set and one or more RPFits files.
  // Opacity correction is not yet implemented - could go
  // in gencal or here, if gencal scheme doesn't improve
  bool open(const casacore::String& msName, const casacore::Vector<casacore::String>& rpfitsFiles,
	          const casacore::Vector<casacore::String> & options, int opcor=2);

 // Fill the measurement set
  bool fill();
 
  // Select a number of fields by name.
  ATCAFiller & fields(const casacore::Vector<casacore::String> & fieldList);

  // Select a range of frequencies, lowFreq=0 => everything below higFreq,
  //  highFreq=0 => everything above lowFreq.
  ATCAFiller & freqRange(double lowFreq, double highFreq=0);
 
  // Select frequencies within windowWidth of specified ones.
  // (This selects on center-frequencies only, not channelfrequencies)
  ATCAFiller & frequencies(casacore::Vector<double> freqs, double windowWidth=1e6);

  // Select a range of scans to read. first=0 or 1 => start at first one,
  //   last=0 => read to end of file.
  ATCAFiller & scanRange(int firstScan, int lastScan=0);

  // Select range of channels, with optional increment.
  // We may want multiple channel ranges -> use matrix(3,n) for selection?
  ATCAFiller & chanRange(int firstChan, int lastChan, int ChanInc=1);

  // casacore::Time range selection.
  ATCAFiller & timeRange(double firstTime, double lastTime=0);

  // Select the Freq (which one of the simult. freqs), 0=> no selection.
  // 
  ATCAFiller & freqSel(const casacore::Vector<int>& spws); 

  // Select on bandwidth of IF 1.
  ATCAFiller & bandwidth1(int bandwidth1);

  // Select on number of channels of IF 1
  ATCAFiller & numChan1(int numchan1);

  // Set shadowing limit
  ATCAFiller & shadow(float diam);

  // Deselect antennas.
  ATCAFiller & deselectAntenna(casacore::Vector<int> antennas);

  // casacore::Smooth xy-phases with running median and 
  // flag data with discrepant xy-phase.
  ATCAFiller & xyPhaseSmooth(int window=9, double tolerance=10.0);

  // casacore::Smooth Tsys values with running median and recalibrate the data.
  ATCAFiller & tsysSmooth(int window=9);
  
  // Set percentage of channels to flag at band edges
  ATCAFiller & edge(float edge);

  // Calculate zenith opacities using the ASAP/Miriad model given surface weather conditions and
  // observatory height. Units are: fGHz [GHz], tempK [Kelvin], humi [%], press [hPa], height [m]
  casacore::Vector<double> opacities(
    casacore::Vector<double> fGHz, float tempK,float humi,
    float press,float height);

private:
  //# disallow all these
  ATCAFiller(const ATCAFiller &);
  ATCAFiller & operator=(const ATCAFiller &);

  //for constructors
  void init();

  // When storing header items skip irrelevant items for the last (empty) scan,
  // it is just there to capture caobs commands and comments
  void storeHeader(bool last=false);
  void storeATCAHeader(bool last=false);
  void storeSysCal();

  // fill a single input file
  bool fill1(const casacore::String & rpfitsname);

  // casacore::List the file on cout
  void list();

   // Flag data if samplerstats are bad.
  bool samplerFlag(int row, double posNegTolerance=3.0, 
                   double zeroTolerance=0.5);
  
  int birdChan(double refFreq, int refChan, double chanSpac);
  void reweight();
  void storeData();
  int checkSpW(int ifNumber,bool log=true);
  void checkField();
  void checkObservation();
  // Fill the feed table (with dummy values)
  void fillFeedTable();
  void fillObservationTable();
  void fillMeasureReferences();
  bool selected(int ifNum);
  void listScan(double & mjd, int scan, double ut);
  bool checkCABB(const casacore::String & rpfitsname);
  void rfiFlag(casacore::Matrix<bool> & flags);
  

  casacore::String atcaPosToStation(casacore::Vector<double>& xyz);
  void flush();
  void unlock();

  void shadow(int row, bool last=false);

  // Constants
  // MaxNPol needs to agree with if_cstok in RPFITS.h
  enum{MaxNChan=16385, MaxNPol=4};
  // Data
  casacore::MeasurementSet atms_p;
  casacore::MSColumns *msc_p;

  // Filenames
  casacore::Vector<casacore::String> rpfitsFiles_p;
  int opcor_p;
  casacore::String currentFile_p;

  // The following should be constant throughout the rpfits file
  int nAnt_p; 

  // Number of scans seen; #SpWs, #fields stored sofar
  int nScan_p, nSpW_p, nField_p;
  // #scanheaders stored, index into casacore::MS SpW and Field Tables for current data
  int scanNo_p, spWId_p, fieldId_p, prev_fieldId_p, obsId_p;

  // Bools
  bool gotAN_p; //have we got an antenna casacore::Table yet?
  bool appendMode_p;
  bool storedHeader_p;
  bool skipScan_p;
  bool skipData_p;
  bool firstHeader_p;
  bool listHeader_p;
  unsigned int fileSize_p;
  bool eof_p;
  bool birdie_p;   // flag birdie channels
  bool reweight_p; // gibbs reweighting
  bool noxycorr_p; // do not apply xy phase correction
  bool noac_p;    // Don't load the autocorrelation data
  int obsType_p; // the type of observation: 0= standard, 1= fastmosaic
  bool hires_p; // transform binned data into high time res data
  bool init_p; // Are we initialized yet?
  bool cabb_p; // Are we reading CABB data?

  // rpfits data
  float vis[2*MaxNPol*MaxNChan];
  float weight[MaxNPol*MaxNChan];
  int baseline, flg, bin, if_no, sourceno; //index into rpfits casacore::Table(not casacore::MS) 
  float ut, u, v, w;

  // storage manager accessor
  casacore::TiledDataStManAccessor dataAccessor_p,sigmaAccessor_p,flagAccessor_p,
    flagCatAccessor_p;
  casacore::TiledDataStManAccessor modelDataAccessor_p,corrDataAccessor_p,imWtAccessor_p;

  // Column objects to access Tables

  // colXXX objects are ATCA specific columns in the casacore::MeasurementSet 
  casacore::ScalarColumn<int> colSysCalIdAnt1, colSysCalIdAnt2;
  casacore::ScalarColumn<float> colXYAmplitude,colTrackErrMax,colTrackErrRMS,
      colWeatherSeeMonPhase,colWeatherSeeMonRMS,colWeatherRainGauge;
  casacore::ScalarColumn<int> colSamplerBits;
  casacore::ArrayColumn<float> colSamplerStatsNeg, colSamplerStatsZero,
      colSamplerStatsPos;
  casacore::ArrayColumn<float> colGTP, colSDO, colCalJy;
  casacore::ScalarColumn<bool> colWeatherSeeMonFlag;
  // ATCA_SCAN_INFO columns & table
  casacore::ScalarColumn<int> colScanInfoAntId, colScanInfoScanId, colScanInfoSpWId,
       colScanInfoCacal;
  casacore::ArrayColumn<int> colScanInfoFine, colScanInfoCoarse, colScanInfommAtt;
  casacore::ArrayColumn<float> colScanInfoSubreflector;
  casacore::ScalarColumn<casacore::String> colScanInfoCorrConfig, colScanInfoScanType,
      colScanInfoCoordType,colScanInfoPointInfo;
  casacore::ScalarColumn<bool> colScanInfoLineMode;
  casacore::Table msScanInfo_p;
  casacore::Matrix<float> pointingCorr_p;
  bool newPointingCorr_p;

  // reference date
  double mjd0_p;

  // variables to keep the state of the sysCal search & binning state
  casacore::Vector<int> sysCalId_p;
  float lastUT_p;
  int lastSpWId_p;
  bool gotSysCalId_p;
  float lastWeatherUT_p;
  int errCount_p;

  // Selection parameters
  casacore::Vector<casacore::String> fieldSelection_p;
  double lowFreq_p, highFreq_p;
  casacore::Vector<double> freqs_p;
  double windowWidth_p;
  int firstScan_p, lastScan_p;
  int firstChan_p, lastChan_p;
  double firstTime_p, lastTime_p;
  casacore::Vector<int> spws_p;
  int bandWidth1_p, numChan1_p;
  casacore::Vector<int> baselines_p, antennas_p;

  // Track sources
  casacore::String sources_p;
  int nsources_p;
  
  // Polarization order
  casacore::Matrix<int> corrIndex_p;

  // Check for shadowing
  float shadow_p;
  float edge_p;
  casacore::Block<int> rowCache_p;
  int nRowCache_p;
  double prevTime_p;
  
  // Flagging
  bool autoFlag_p,flagScanType_p;
  enum {COUNT=0, FLAG, ONLINE, SCANTYPE, SYSCAL, SHADOW, NFLAG};
  casacore::Vector<int> flagCount_p;

  // Logger
  casacore::LogIO os_p;
      
};

} //# NAMESPACE CASA - END


#endif
