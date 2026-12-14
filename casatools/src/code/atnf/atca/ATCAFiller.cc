#include <string>
#include <sstream>
//# ATCAFiller.cc: ATCA filler - reads rpfits, creates MeasurementSet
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


#include <atnf/atca/ATCAFiller.h>
#include <atnf/atca/ATAtmosphere.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/casa/OS/DirectoryIterator.h>
#include <casacore/casa/OS/RegularFile.h>
#include <casacore/tables/Tables.h>
#include <atnf/rpfits/RPFITS.h>
#include <casacore/ms/MeasurementSets/MSTileLayout.h>

using namespace casacore;
namespace casa {
namespace {
std::string withoutTrailingSpaces(std::string value) {
  casacore::RTrimInPlace(value, ' ');
  return value;
}

std::string afterLastDot(const std::string& value) {
  // Keep the original regex search and its empty/no-match behavior.
  const Regex suffix(".*\\.");
  int matchLength = 0;
  const auto position = suffix.search(value.c_str(), value.size(), matchLength);
  return position == std::string::npos ? std::string() : value.substr(position + matchLength);
}
} // namespace


int myround(double x) { return int(floor(x+0.5));}

ATCAFiller::ATCAFiller():
appendMode_p(false),
storedHeader_p(false),
skipScan_p(false),
skipData_p(false),
firstHeader_p(false),
listHeader_p(false),
fileSize_p(0),
birdie_p(false),
reweight_p(false),
noxycorr_p(false),
obsType_p(0),
hires_p(false),
init_p(false),
lastUT_p(0),
bandWidth1_p(0),
numChan1_p(0),
shadow_p(0),
autoFlag_p(true),
flagScanType_p(false),
flagCount_p(NFLAG,0)
{}

ATCAFiller::~ATCAFiller() 
{}

bool ATCAFiller::open(const std::string& msName, const Vector<std::string>& rpfitsFiles,
                      const Vector<std::string>& options, int opcor)

{
  int opt;

  LogOrigin orig("ATCAFiller", "open()", WHERE);
  os_p = LogIO(orig);  
  rpfitsFiles_p = Directory::shellExpand(rpfitsFiles, false);
  GenSort<std::string>::sort(rpfitsFiles_p);
  if (rpfitsFiles_p.nelements() > 0) {
     os_p << LogIO::NORMAL << "Expanded file names are : " << endl;
     for (unsigned int i=0; i<rpfitsFiles_p.nelements(); i++) {
       if (rpfitsFiles_p(i).empty()) {
          os_p << "Input file number " << i+1 << " is empty" << LogIO::EXCEPTION;
       }
       os_p << rpfitsFiles_p(i) << endl;
     }
  } else {
     os_p << "Input file names vector is empty" << LogIO::EXCEPTION;
  }
  Vector<std::string> opts;
  if (options.nelements()==1) {
    opts=stringToVector(options(0),std::regex(" |,"));
  } else {
    opts=options;
  }
  opcor_p=opcor;
  
  bool compress=false;
  // cerr<<"options="<<opts<<endl;
  for (opt=0; opt<int(opts.nelements()); opt++) {
    if (downcase(opts(opt)) == "birdie") {
      birdie_p = true;
    }
    if (downcase(opts(opt)) == "reweight") {
      reweight_p = true;
    }
    if (downcase(opts(opt)) == "noxycorr") {
      noxycorr_p = true;
    }
    if (downcase(opts(opt)) == "compress") {
      compress = true;
    }
    if (downcase(opts(opt)) == "fastmosaic") {
      obsType_p=1;
    }
    if (downcase(opts(opt)) == "noautoflag") {
      autoFlag_p=false;
    }
    if (downcase(opts(opt)) == "hires") {
      hires_p=true;
    }
    if (downcase(opts(opt)) == "noac") {
      noac_p = true;
    }
  }
  // Check if this is CABB data or old ATCA data by checking the 
  // INSTRUMENT keyword (ATCA, ATCABB)
  cabb_p = checkCABB(rpfitsFiles_p(0));
  reweight_p = reweight_p && !cabb_p;
  atms_p = makeTable(msName,compress,cabb_p);
  msc_p = new MSColumns(atms_p);
  msScanInfo_p = atms_p.keywordSet().asTable("ATCA_SCAN_INFO");

  std::string comp;
  if (compress) comp="Comp";
  dataAccessor_p = TiledDataStManAccessor(atms_p,"TiledData"+comp);
  sigmaAccessor_p = TiledDataStManAccessor(atms_p,"TiledSigma");
  flagAccessor_p = TiledDataStManAccessor(atms_p,"TiledFlag");
  flagCatAccessor_p = TiledDataStManAccessor(atms_p,"TiledFlagCategory");

  prev_fieldId_p = -1;
  lastWeatherUT_p=0;
  errCount_p=0;
  init();
  init_p=true;
  return true;
}


TableDesc ATCAFiller::atcaTableDesc(bool compress)
{
  TableDesc td = MS::requiredTableDesc();
  // add the data column
  MS::addColumnToDesc(td,MS::DATA,2);
  // and its unit
  td.rwColumnDesc(MS::columnName(MS::DATA)).rwKeywordSet().define("UNIT","Jy");
  if (compress) {
    std::string col = MS::columnName(MS::DATA);
    td.addColumn(ArrayColumnDesc<int>(col+"_COMPRESSED",
          "observed data compressed",2));
    td.addColumn(ScalarColumnDesc<float>(col+"_SCALE"));
    td.addColumn(ScalarColumnDesc<float>(col+"_OFFSET"));
  }
      
  // add ATCA specific columns here..
  MS::addColumnToDesc(td,MS::PULSAR_BIN);

  td.addColumn(ScalarColumnDesc<int>("ATCA_SYSCAL_ID_ANT1",
                                     "Index into SysCal table for Antenna1"));
  td.addColumn(ScalarColumnDesc<int>("ATCA_SYSCAL_ID_ANT2",
                                     "Index into SysCal table for Antenna2"));
  // the tiled column indices
  td.addColumn(ScalarColumnDesc<int>("DATA_HYPERCUBE_ID",
                                     "Index for Data Tiling"));
  td.addColumn(ScalarColumnDesc<int>("SIGMA_HYPERCUBE_ID",
                                     "Index for Sigma Tiling"));
  td.addColumn(ScalarColumnDesc<int>("FLAG_HYPERCUBE_ID",
                                     "Index for Flag Tiling"));
  td.addColumn(ScalarColumnDesc<int>("FLAG_CATEGORY_HYPERCUBE_ID",
                                     "Index for Flag Category Tiling"));

  return td;
}

MeasurementSet ATCAFiller::makeTable(const std::string& tableName, bool compress,
    bool cabb)
{
  // make the MeasurementSet Table
  TableDesc atDesc = atcaTableDesc(compress);

  std::string colData = MS::columnName(MS::DATA);
  std::string comp1,comp2;
  if (compress) { comp1="Comp"; comp2="_COMPRESSED";}
  
  // define tiled hypercube for the data 
  Vector<std::string> coordColNames(0); //# don't use coord columns
  atDesc.defineHypercolumn("TiledData"+comp1,3,
                           stringToVector(colData+comp2),
                           coordColNames,
                           stringToVector("DATA_HYPERCUBE_ID"));
  atDesc.defineHypercolumn("TiledSigma",2,
                           stringToVector(MS::columnName(MS::SIGMA)),
                           coordColNames,
                           stringToVector("SIGMA_HYPERCUBE_ID"));
  atDesc.defineHypercolumn("TiledFlag",3,
                           stringToVector(MS::columnName(MS::FLAG)),
                           coordColNames,
                           stringToVector("FLAG_HYPERCUBE_ID"));
  atDesc.defineHypercolumn("TiledFlagCategory",4,
                           stringToVector(MS::columnName(MS::FLAG_CATEGORY)),
                           coordColNames,
                           stringToVector("FLAG_CATEGORY_HYPERCUBE_ID"));
  
  SetupNewTable newtab(tableName, atDesc, Table::New);  
  
  // Set the default Storage Manager to be the incremental one
  IncrementalStMan incrStMan ("IncrementalData");
  newtab.bindAll(incrStMan, true);
  // Make an exception for fast varying data
  StandardStMan stStMan ("StandardData");
  newtab.bindColumn(MS::columnName(MS::UVW),stStMan);
  newtab.bindColumn(MS::columnName(MS::ANTENNA2),stStMan);
  newtab.bindColumn("ATCA_SYSCAL_ID_ANT2",stStMan);
  if (compress) {
    newtab.bindColumn(colData+"_SCALE",stStMan);
    newtab.bindColumn(colData+"_OFFSET",stStMan);
  }
  
    
  TiledDataStMan tiledStMan1("TiledData"+comp1);
  // Bind the DATA & FLAG column to the tiled stman
  newtab.bindColumn(MS::columnName(MS::DATA)+comp2,tiledStMan1);
  newtab.bindColumn("DATA_HYPERCUBE_ID",tiledStMan1);
  if (compress) {;
    CompressComplex ccData(colData,colData+"_COMPRESSED",
      colData+"_SCALE",colData+"_OFFSET", true);
    newtab.bindColumn(MS::columnName(MS::DATA),ccData);
  }
  
  TiledDataStMan tiledStMan2("TiledSigma");
  // Bind the SIGMA column to its own tiled stman
  newtab.bindColumn(MS::columnName(MS::SIGMA),tiledStMan2);
  newtab.bindColumn("SIGMA_HYPERCUBE_ID",tiledStMan2);

  TiledDataStMan tiledStMan3("TiledFlag");
  // Bind the FLAG column to its own tiled stman
  newtab.bindColumn(MS::columnName(MS::FLAG),tiledStMan3);
  newtab.bindColumn("FLAG_HYPERCUBE_ID",tiledStMan3);

  TiledDataStMan tiledStMan3c("TiledFlagCategory");
  // Bind the FLAG_CATEGORY column to its own tiled stman
  newtab.bindColumn(MS::columnName(MS::FLAG_CATEGORY),tiledStMan3c);
  newtab.bindColumn("FLAG_CATEGORY_HYPERCUBE_ID",tiledStMan3c);


  // create the table (with 0 rows)
  MeasurementSet ms(newtab, 0);
  // create the subtables
  makeSubTables(ms, Table::New, cabb);
  
  return ms;
}

void ATCAFiller::makeSubTables(MS& ms, Table::TableOption option, bool cabb)
{
  // This routine is modeled after MS::makeDummySubtables
  // we make new tables with 0 rows
  int nrow=0;

  // Set up the subtables for the ATCA MS

  // Antenna
  TableDesc antTD=MSAntenna::requiredTableDesc();
  MSAntenna::addColumnToDesc(antTD, MSAntenna::PHASED_ARRAY_ID);
  MSAntenna::addColumnToDesc(antTD, MSAntenna::ORBIT_ID);
  SetupNewTable antennaSetup(ms.antennaTableName(),antTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::ANTENNA), 
                                Table(antennaSetup,nrow));

  // Data descr
  TableDesc datadescTD=MSDataDescription::requiredTableDesc();
  SetupNewTable datadescSetup(ms.dataDescriptionTableName(),datadescTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::DATA_DESCRIPTION), 
                                Table(datadescSetup,nrow));

  // Feed
  TableDesc feedTD=MSFeed::requiredTableDesc();
  MSFeed::addColumnToDesc(feedTD, MSFeed::PHASED_FEED_ID);
  SetupNewTable feedSetup(ms.feedTableName(),feedTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::FEED), 
                                Table(feedSetup,nrow));

  // Field
  TableDesc fieldTD=MSField::requiredTableDesc();
  SetupNewTable fieldSetup(ms.fieldTableName(),fieldTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::FIELD), 
                                Table(fieldSetup,nrow));

  // Flag_cmd
  TableDesc flagcmdTD=MSFlagCmd::requiredTableDesc();
  SetupNewTable flagcmdSetup(ms.flagCmdTableName(),flagcmdTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::FLAG_CMD), 
                                Table(flagcmdSetup,nrow));


  // Observation
  TableDesc obsTD=MSObservation::requiredTableDesc();
  SetupNewTable observationSetup(ms.observationTableName(),obsTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::OBSERVATION), 
                                Table(observationSetup,nrow));

  // History
  TableDesc historyTD=MSHistory::requiredTableDesc();
  SetupNewTable historySetup(ms.historyTableName(),historyTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::HISTORY), 
                                Table(historySetup,nrow));

  // Pointing
  TableDesc pointingTD=MSPointing::requiredTableDesc();
  MSPointing::addColumnToDesc(pointingTD, MSPointing::POINTING_OFFSET);
  SetupNewTable pointingSetup(ms.pointingTableName(),pointingTD,option);
  // Pointing table can be large, set some sensible defaults for storageMgrs
  IncrementalStMan ismPointing ("ISMPointing");
  StandardStMan ssmPointing("SSMPointing",32768);
  pointingSetup.bindAll(ismPointing,true);
  pointingSetup.bindColumn(MSPointing::columnName(MSPointing::ANTENNA_ID),
                           ssmPointing);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::POINTING), 
                                Table(pointingSetup,nrow));

  // Polarization
  TableDesc polTD=MSPolarization::requiredTableDesc();
  SetupNewTable polSetup(ms.polarizationTableName(),polTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::POLARIZATION), 
                                Table(polSetup,nrow));

  // Processor
  TableDesc processorTD=MSProcessor::requiredTableDesc();
  SetupNewTable processorSetup(ms.processorTableName(),processorTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::PROCESSOR), 
                                Table(processorSetup,nrow));

  // Source
  TableDesc sourceTD=MSSource::requiredTableDesc();
  MSSource::addColumnToDesc(sourceTD, MSSource::SYSVEL);
  MSSource::addColumnToDesc(sourceTD, MSSource::NUM_LINES);
  MSSource::addColumnToDesc(sourceTD, MSSource::TRANSITION);
  MSSource::addColumnToDesc(sourceTD, MSSource::REST_FREQUENCY);
  
  SetupNewTable sourceSetup(ms.sourceTableName(),sourceTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::SOURCE),
                                Table(sourceSetup,nrow));
  

  // SpectralWindow
  TableDesc spwTD=MSSpectralWindow::requiredTableDesc();
  if (!cabb) spwTD.addColumn(ScalarColumnDesc<int>("ATCA_SAMPLER_BITS",
                                        "Number of bits used for sampling"));
  SetupNewTable spectralWindowSetup(ms.spectralWindowTableName(),spwTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::SPECTRAL_WINDOW),  
                                Table(spectralWindowSetup,nrow));

  // State
  TableDesc stateTD=MSState::requiredTableDesc();
  SetupNewTable stateSetup(ms.stateTableName(),stateTD,option);
  ms.rwKeywordSet().defineTable(MS::keywordName(MS::STATE),
                                Table(stateSetup,nrow));

  // SysCal
  TableDesc sysCalTD=MSSysCal::requiredTableDesc();
  Vector<std::string> cols(4);
  if (!cabb) {
    sysCalTD.addColumn(ArrayColumnDesc<float>
                       ("ATCA_SAMP_STATS_NEG",
                        "Sampler statistics, negative level",
                        IPosition(1,2),ColumnDesc::Direct));
    sysCalTD.addColumn(ArrayColumnDesc<float>
                       ("ATCA_SAMP_STATS_ZERO",
                        "Sampler statistics, zero level",
                        IPosition(1,2),ColumnDesc::Direct));
    sysCalTD.addColumn(ArrayColumnDesc<float>
                       ("ATCA_SAMP_STATS_POS",
                        "Sampler statistics, positive level",
                        IPosition(1,2),ColumnDesc::Direct));
    cols(1)="ATCA_SAMP_STATS_NEG";
    cols(2)="ATCA_SAMP_STATS_ZERO";
    cols(3)="ATCA_SAMP_STATS_POS";
  } else {
    sysCalTD.addColumn(ArrayColumnDesc<float>
                       ("ATCA_GTP",
                        "Noise Cal On+Off Autocorrelation",
                        IPosition(1,2),ColumnDesc::Direct));
    sysCalTD.addColumn(ArrayColumnDesc<float>
                       ("ATCA_SDO",
                        "Noise Cal On-Off Autocorrelation",
                        IPosition(1,2),ColumnDesc::Direct));
    sysCalTD.addColumn(ArrayColumnDesc<float>
                       ("ATCA_CALJY",
                        "Calibration factor",
                        IPosition(1,2),ColumnDesc::Direct));
  
    cols(1)="ATCA_GTP";
    cols(2)="ATCA_SDO";
    cols(3)="ATCA_CALJY";
  }
  sysCalTD.addColumn(ScalarColumnDesc<float>
                     ("ATCA_XY_AMPLITUDE",
                      "Noise source cross correlation amplitude"));
  sysCalTD.addColumn(ScalarColumnDesc<float>
                     ("ATCA_TRACK_ERR_MAX",
                      "Max tracking error over non blanked cycle"));
  TableQuantumDesc tqd1(sysCalTD,"ATCA_TRACK_ERR_MAX",Unit("arcsec"));
  tqd1.write(sysCalTD);
  sysCalTD.addColumn(ScalarColumnDesc<float>
                     ("ATCA_TRACK_ERR_RMS",
                      "RMS tracking error over non blanked cycle"));
  TableQuantumDesc tqd2(sysCalTD,"ATCA_TRACK_ERR_RMS",Unit("arcsec"));
  tqd2.write(sysCalTD);
 
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::TSYS,
                               IPosition(1, 2), ColumnDesc::Direct);
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::TCAL,
                               IPosition(1, 2), ColumnDesc::Direct);
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::TRX,
                               IPosition(1, 2),ColumnDesc::Direct);
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::TSYS_FLAG);
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::PHASE_DIFF);
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::PHASE_DIFF_FLAG);
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::TCAL_FLAG);
  MSSysCal::addColumnToDesc(sysCalTD, MSSysCal::TRX_FLAG);
  cols(0) = MSSysCal::columnName(MSSysCal::TSYS);
  sysCalTD.defineHypercolumn("TiledSysCal",2,cols);
  SetupNewTable sysCalSetup(ms.sysCalTableName(),sysCalTD,option);
  IncrementalStMan incStMan;
  sysCalSetup.bindAll(incStMan);
  TiledColumnStMan tiledStManSysCal("TiledSysCal",IPosition(2,2,1024));
  
  for (unsigned int i=0; i<cols.nelements(); i++) {
    sysCalSetup.bindColumn(cols(i),tiledStManSysCal);
  }
  ms.rwKeywordSet().defineTable(ms.keywordName(MS::SYSCAL), 
                                Table(sysCalSetup,nrow));

  // Weather
  TableDesc weatherTD=MSWeather::requiredTableDesc();
  MSWeather::addColumnToDesc(weatherTD,MSWeather::PRESSURE);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::REL_HUMIDITY);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::TEMPERATURE);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::WIND_DIRECTION);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::WIND_SPEED);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::PRESSURE_FLAG);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::REL_HUMIDITY_FLAG);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::TEMPERATURE_FLAG);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::WIND_DIRECTION_FLAG);
  MSWeather::addColumnToDesc(weatherTD,MSWeather::WIND_SPEED_FLAG);
  weatherTD.addColumn(ScalarColumnDesc<float>
                     ("ATCA_RAIN_GAUGE",
                      "Rain since 10am local time"));
  TableQuantumDesc tqds0(weatherTD,"ATCA_RAIN_GAUGE",Unit("mm"));
  tqds0.write(weatherTD);
  weatherTD.addColumn(ScalarColumnDesc<float>
                     ("ATCA_SEEMON_PHASE",
                      "Seeing monitor raw phase at 22GHz"));
  TableQuantumDesc tqds1(weatherTD,"ATCA_SEEMON_PHASE",Unit("rad"));
  tqds1.write(weatherTD);
  weatherTD.addColumn(ScalarColumnDesc<float>
                     ("ATCA_SEEMON_RMS",
                      "Seeing monitor RMS phase"));
  TableQuantumDesc tqds2(weatherTD,"ATCA_SEEMON_RMS",Unit("mm"));
  tqds2.write(weatherTD);
  weatherTD.addColumn(ScalarColumnDesc<bool>
                     ("ATCA_SEEMON_FLAG",
                      "Seeing monitor flag"));
  SetupNewTable weatherSetup(ms.weatherTableName(),weatherTD,option);
  ms.rwKeywordSet().defineTable(ms.keywordName(MS::WEATHER), 
                                Table(weatherSetup,nrow));

  // ATCA_SCAN_INFO
  TableDesc atsiTD;
  atsiTD.addColumn(ScalarColumnDesc<int>("ANTENNA_ID",
                                         "Antenna Id"));
  atsiTD.addColumn(ScalarColumnDesc<int>("SCAN_ID",
                                         "Scan number from main table"));
  atsiTD.addColumn(ScalarColumnDesc<int>("SPECTRAL_WINDOW_ID",
                                         "Spectral window Id"));
  atsiTD.addColumn(ArrayColumnDesc<int>("FINE_ATTENUATOR",
                                        "Fine Attenuator setting A,B",
                                         IPosition(1,2),ColumnDesc::Direct));
  atsiTD.addColumn(ArrayColumnDesc<int>("COARSE_ATTENUATOR",
                                        "COARSE Attenuator setting A,B",
                                         IPosition(1,2),ColumnDesc::Direct));
  atsiTD.addColumn(ArrayColumnDesc<int>("MM_ATTENUATOR",
                                        "mm Attenuator setting A,B",
                                         IPosition(1,2),ColumnDesc::Direct));
  atsiTD.addColumn(ArrayColumnDesc<float>("SUBREFLECTOR",
                                  "Subreflector position(center,edge/tilt)",
                                         IPosition(1,2),ColumnDesc::Direct));
  TableQuantumDesc tqd3(atsiTD,"SUBREFLECTOR",Unit("m"));
  tqd3.write(atsiTD);
  atsiTD.addColumn(ScalarColumnDesc<std::string>("CORR_CONFIG",
                                            "Correlator configuration"));
  atsiTD.addColumn(ScalarColumnDesc<std::string>("SCAN_TYPE",
                                            "Scan type"));
  atsiTD.addColumn(ScalarColumnDesc<std::string>("COORD_TYPE",
                                            "CAOBS Coordinate type"));
  atsiTD.addColumn(ScalarColumnDesc<std::string>("POINTING_INFO",
                                            "Pointing info - details of last point scan"));
  atsiTD.addColumn(ScalarColumnDesc<bool>("LINE_MODE",
                                         "Line Mode: true=spectrum, false=mfs"));
  atsiTD.addColumn(ScalarColumnDesc<int>("CACAL_CNT",
                                         "Online calibration counter"));
  
  SetupNewTable scanInfoSetup(ms.tableName()+"/ATCA_SCAN_INFO",atsiTD,option);
  IncrementalStMan incSIStMan("ISMScanInfo");
  StandardStMan stdSIStMan("SSMScanInfo",32768);
  scanInfoSetup.bindAll(incSIStMan);
  scanInfoSetup.bindColumn("ANTENNA_ID",stdSIStMan);
  ms.rwKeywordSet().defineTable("ATCA_SCAN_INFO",  
                                Table(scanInfoSetup,nrow));

  // update the references to the subtable keywords
  ms.initRefs();
}


void ATCAFiller::init()
{
  //Initialize selection
  scanRange(0, 0);
  freqRange(0.0,1.e30);
  Vector<std::string> fieldNames(0);
  fields(fieldNames);
  
  // extra ID columns in main table
  colSysCalIdAnt1.attach(atms_p,"ATCA_SYSCAL_ID_ANT1");
  colSysCalIdAnt2.attach(atms_p,"ATCA_SYSCAL_ID_ANT2");

  // extra spectralWindow table columns
  if (!cabb_p) colSamplerBits.attach(atms_p.spectralWindow(),"ATCA_SAMPLER_BITS");

  // extra syscal table columns
  if (cabb_p) {
    colGTP.attach(atms_p.sysCal(),"ATCA_GTP");
    colSDO.attach(atms_p.sysCal(),"ATCA_SDO");
    colCalJy.attach(atms_p.sysCal(),"ATCA_CALJY");
  } else {
    colSamplerStatsNeg.attach(atms_p.sysCal(),"ATCA_SAMP_STATS_NEG");
    colSamplerStatsZero.attach(atms_p.sysCal(),"ATCA_SAMP_STATS_ZERO");
    colSamplerStatsPos.attach(atms_p.sysCal(),"ATCA_SAMP_STATS_POS");
  }
  // cParAngle.attach(sysCalTable,"ParalAngle");
  colXYAmplitude.attach(atms_p.sysCal(),"ATCA_XY_AMPLITUDE");
  colTrackErrMax.attach(atms_p.sysCal(),"ATCA_TRACK_ERR_MAX");
  colTrackErrRMS.attach(atms_p.sysCal(),"ATCA_TRACK_ERR_RMS");
  
  // ScanInfo table columns
  Table sit(atms_p.keywordSet().asTable("ATCA_SCAN_INFO"));
  colScanInfoAntId.attach(sit,"ANTENNA_ID");
  colScanInfoScanId.attach(sit,"SCAN_ID");
  colScanInfoSpWId.attach(sit,"SPECTRAL_WINDOW_ID");
  colScanInfoCacal.attach(sit,"CACAL_CNT");
  colScanInfoFine.attach(sit,"FINE_ATTENUATOR");
  colScanInfoCoarse.attach(sit,"COARSE_ATTENUATOR");
  colScanInfommAtt.attach(sit,"MM_ATTENUATOR");
  colScanInfoSubreflector.attach(sit,"SUBREFLECTOR");
  colScanInfoCorrConfig.attach(sit,"CORR_CONFIG");
  colScanInfoScanType.attach(sit,"SCAN_TYPE");
  colScanInfoCoordType.attach(sit,"COORD_TYPE");
  colScanInfoPointInfo.attach(sit,"POINTING_INFO");
  colScanInfoLineMode.attach(sit,"LINE_MODE");

  // Extra weather table columns
  colWeatherRainGauge.attach(atms_p.weather(),"ATCA_RAIN_GAUGE");
  colWeatherSeeMonPhase.attach(atms_p.weather(),"ATCA_SEEMON_PHASE");
  colWeatherSeeMonRMS.attach(atms_p.weather(),"ATCA_SEEMON_RMS");
  colWeatherSeeMonFlag.attach(atms_p.weather(),"ATCA_SEEMON_FLAG");
 
  nScan_p=nSpW_p=nField_p=scanNo_p=0;
  gotAN_p=false;
}

// list the current scan and return the current day in mjd
void ATCAFiller::listScan(double & mjd, int scan, double ut)
{
  // Convert observation date to mjd 
    int day,month,year;
    sscanf(names_.datobs,"%4d-%2d-%2d",&year,&month,&day);
    MVTime mjd_date(year,month,(double)day);
    mjd=mjd_date.second();
    mjd_date=MVTime((mjd_date.second()+ut)/C::day);
    os_p << LogIO::NORMAL << "Scan #   : "<< scan << endl;
    os_p << LogIO::NORMAL << "Object   : "<< std::string(names_.object,16) << endl;
    os_p << LogIO::NORMAL << "Date     : "<< mjd_date.string(MVTime::YMD) 
         << LogIO::POST;
}


bool ATCAFiller::fill() {
  if (!init_p) return false;
  if (!appendMode_p) {
    firstHeader_p = true;
    skipScan_p=false;
    skipData_p=false;

    nScan_p=1; // we've seen the 1st header
    scanNo_p=-1; // make zero based for storage in MS

    int fileno;
    int offset=0;

    for (fileno=0; fileno<int(rpfitsFiles_p.nelements())-offset; fileno++) {
      listHeader_p = true;
      currentFile_p = rpfitsFiles_p(fileno);
      fill1(currentFile_p);
    }

    os_p << LogIO::DEBUGGING << "FillFeed" << LogIO::POST;
    fillFeedTable();

    fillObservationTable();

    fillMeasureReferences();
    os_p << LogIO::DEBUGGING << "#spectral windows " << nSpW_p << LogIO::POST;


  } else { // appendMode
    if (!eof_p) { 
      fill1(currentFile_p);
    } else {

      RegularFile rFile(currentFile_p);
      unsigned int newSize = rFile.size();
      os_p << LogIO::NORMAL << "new file size " << newSize << LogIO::POST;
      
      if ( newSize != fileSize_p) {
              fill1(currentFile_p);
      } else {
              
        int jstat=1; // close file
        rpfitsin_(&jstat, vis, weight, &baseline, &ut, &u, &v, &w, 
                  &flg, &bin, &if_no, &sourceno);  
        
        os_p << LogIO::NORMAL << "Look for next file ..." << LogIO::POST;
        
        Vector<std::string> elts=stringToVector(currentFile_p,std::regex("/"));
        std::string rpfitsDir_p = "";
        if (elts.nelements()>1) {
          int m = elts.nelements() - 1;
          for (int n=0; n < m; n++) {
            rpfitsDir_p = rpfitsDir_p + elts(n) + "/";
          }
        }
        os_p << LogIO::DEBUGGING << "RPFITSDIR : " << rpfitsDir_p << LogIO::POST;

        Directory dir(rpfitsDir_p);
        Regex regexp(".*\\.[cxv]+[0-9]+");
        
        DirectoryIterator dirIter(dir, regexp);
        
        std::string entry;
        bool found = false;
        while (!dirIter.pastEnd()) {
          entry = rpfitsDir_p+dirIter.name();
          os_p << LogIO::DEBUGGING << " file: "<< entry << LogIO::POST;
          if (found) break;
          if (entry == currentFile_p) found = true;
          dirIter++;
        }
        
        os_p << LogIO::NORMAL << " new file: "<< entry << LogIO::POST;
        
        if (entry == currentFile_p) {
          os_p << LogIO::NORMAL << " No new file..."<< LogIO::POST;
        } else {
          std::string oldstr = currentFile_p.substr(std::min<std::string::size_type>(1, currentFile_p.size()), currentFile_p.length());
          os_p << LogIO::DEBUGGING << " oldstr... "<< oldstr << LogIO::POST;
          std::string newstr = entry.substr(std::min<std::string::size_type>(1, entry.size()), entry.length());
          os_p << LogIO::DEBUGGING << " newstr... "<< newstr << LogIO::POST;
          
          if (afterLastDot(oldstr) != afterLastDot(newstr)) {
            os_p << LogIO::NORMAL << " Project changed..."<< LogIO::POST;
          } else {
            currentFile_p = entry;
            listHeader_p = true;
            fill1(currentFile_p);
          }
        }
      }
    }
  }
  // flag the last integration for shadowing
  if (shadow_p>0) shadow(0,true);

  // flush the table and unlock it
  // NOTE: this still keeps a reference to the table which causes problems
  // when the ms do calls close (it wants to write to the table)
  flush();
  unlock();

  return true;
}

bool ATCAFiller::checkCABB(const std::string& rpfitsFile)
{ 
  int jstat;  


  std::string file = rpfitsFile;
  os_p << LogIO::NORMAL <<"Checking header of file "<<file<< LogIO::POST;
  strcpy(names_.file,file.c_str());
  jstat=-2; // open rpfits file and read first header
  param_.ncard=-1; // collect cards into card array
  rpfitsin_(&jstat, vis, weight, &baseline, &ut, &u, &v, &w, &flg, &bin,
            &if_no, &sourceno);  
  if (jstat==-1) {
    os_p << LogIO::SEVERE << " Error opening RPFits file: "<<file
         << LogIO::POST;
    return false;
  }
  // read INSTRUMENT keyword
  std::string instrument = withoutTrailingSpaces(std::string(names_.instrument,16));
  // close the file
  jstat=1;
  rpfitsin_(&jstat, vis, weight, &baseline, &ut, &u, &v, &w, &flg, &bin,
            &if_no, &sourceno); 
  if (instrument=="ATCABB") {
    os_p<< LogIO::NORMAL<<"CABB data detected"<<LogIO::POST;
    return true;
  }
  else return false;  
}

bool ATCAFiller::fill1(const std::string& rpfitsFile)
{ 
  int jstat;  


  std::string file = rpfitsFile;
  if (listHeader_p == true) {
    os_p << LogIO::NORMAL <<"Reading file "<<file<< LogIO::POST;
    strcpy(names_.file,file.c_str());
    jstat=-2; // open rpfits file and read first header
    param_.ncard=-1; // collect cards into card array
    rpfitsin_(&jstat, vis, weight, &baseline, &ut, &u, &v, &w, &flg, &bin,
              &if_no, &sourceno);  
    if (jstat==-1) {
      os_p << LogIO::SEVERE << " Error opening RPFits file: "<<file
           << LogIO::POST;
      return false;
    }
  }
  // Otherwise we enter fill1 for the second time with the same file name

  // prepare to read data blocks, rpfitsin will tell us if
  // there is a header to be read instead
  jstat=0; 
  
  double lastUT=0,lastUT2=0;
  int lastScanNo=-1,lastIF=-1;
  flagCount_p=0;
  while (jstat==0) {
    rpfitsin_(&jstat, vis, weight, &baseline, &ut, &u, &v, &w, &flg, &bin,
                    &if_no, &sourceno);

    switch(jstat) {
    case -1: // read failed
      os_p << LogIO::WARN << 
        "rpfitsin: read failed, retrying"<< LogIO::POST;
      jstat=0;
      break;
    case 0: // found data: store header (incl Tables) and data
      if (listHeader_p) { listScan(mjd0_p,nScan_p,ut); listHeader_p=false;}

      // do we want this scan?
      if (skipScan_p ||  nScan_p<firstScan_p || 
          (lastScan_p>0 && nScan_p>lastScan_p)) {
          //if (!skipScan_p) cerr<<"ss1=T"<<endl;
        skipScan_p=true;
      } else {
        // if_no and sourceno are not (always) set properly
        //   for syscal records
        if (baseline==-1) {if_no=1; sourceno=1;} 

        // check if if_no valid
        if (!if_.if_found|| if_no>if_.n_if) {
          //if (!skipScan_p)cerr<<"ss2=T"<<endl; 
          skipScan_p=true; 
          // assume not wanted or ^  garbled data
        } else {
          // check if we want this field
          if (lastUT!=ut) {
            std::string field=withoutTrailingSpaces(std::string(names_.object,16));
            if (fieldSelection_p.nelements()>0 && fieldSelection_p(0).length()>0 &&
                !(anyEQ(fieldSelection_p,field))) {
                //cerr<< "Field:"<<field<<"-"<<fieldSelection_p.nelements()<<endl;
                //if (!skipScan_p) cerr<<"ss3=T"<<endl;
                skipScan_p=true; 
            }
          }
          if (!skipScan_p) {
            if_no--; // go from 1-based to 0-based indexing (f2c)
            sourceno--; // same here
            // skip unselected or garbled data
            skipData_p=bool(if_no<0 || !selected(if_no) || sourceno<0);
            // reject auto correlations?
            if (noac_p) skipData_p |= (int(baseline)%257==0);
            //cerr<<"SkipData="<<skipData_p<< " ifno="<<if_no<< " sourceno="<<sourceno<<endl;
          }
        }
      }
      if (!skipScan_p && !skipData_p && firstHeader_p && anten_.nant>0) {
        nAnt_p=anten_.nant;
        int NChan=if_.if_nfreq[if_no];
        int NPol=if_.if_nstok[if_no];
        firstHeader_p=false;
        os_p << LogIO::NORMAL << " First data/header has NAnt="<<nAnt_p<<
          ", NChan="<<NChan<<", NPol="<<NPol<< LogIO::POST;
      } 
      if (!skipScan_p && !skipData_p) {
        if (anten_.nant>0 && anten_.nant!=nAnt_p) {
          os_p << LogIO::WARN << "#antennas changed from "<< nAnt_p <<
            " to "<<anten_.nant<<", skipping scan"<< LogIO::POST;
          //if (!skipScan_p)cerr<<"ss4=T"<<endl;
          skipScan_p=true; 
        }
      }
      if (!skipScan_p && !skipData_p && !storedHeader_p) {
        storeHeader();
        scanNo_p++; 
        storedHeader_p=true;
      }
      if (!skipScan_p) {
        if (baseline==-1) {
          // we want at least some of the syscal data for this scan
          storeSysCal();
        }
        else if (!skipData_p) {
          if (lastUT2!=ut || lastIF!=if_no){
            checkSpW(if_no); // we need to check these every integration to
            if (lastUT2!=ut) checkField();// cope with freq. switching and mosaicing
            lastUT2=ut;
            lastIF=if_no;
          }          
          storeData();
        }
      }
      skipData_p=false;
      break;
    case 1:
      if (skipScan_p || scanNo_p==lastScanNo) {
        //cerr<<"ScanNo_p="<<scanNo_p<<" lastScanNo="<<lastScanNo<<" skipScan_p="<<skipScan_p<<endl;
        os_p << LogIO::NORMAL << "Scan "<<nScan_p <<" skipped"<<LogIO::POST;
      } else {
        os_p << LogIO::NORMAL << "Scan "<<nScan_p <<" stored"<< LogIO::POST;
      }
      lastScanNo=scanNo_p;
      nScan_p++;
      errCount_p=0;
      os_p << LogIO::DEBUGGING << "Read new header "<< LogIO::POST;
      jstat=-1;
      param_.ncard=-1;
      rpfitsin_(&jstat, vis, weight, &baseline, &ut, &u, &v, &w, 
                &flg, &bin, &if_no, &sourceno);  
      jstat=0;
        
      listScan(mjd0_p,nScan_p,ut);
      storedHeader_p=false;
      skipScan_p=false; //cerr<<"ss=F"<<endl;
      eof_p = false;
      if (!appendMode_p) break;
        // suppress this break to return after each end of scan
        // (actually each beginning of a new scan) in on line mode

    case 3:
      if (jstat == 3) {  // because of the break suppression in case 1
        if (!skipScan_p && !skipData_p && !storedHeader_p) {
          storeHeader(true); // store sole header at end of file
          scanNo_p++;    // to capture last commands & log messages
          storedHeader_p=true;
        }
        os_p << LogIO::NORMAL << "End of File" << LogIO::POST;
        eof_p = true;
        nScan_p++; // increment for next scan
        // print flagging stats for last scan
        if (flagCount_p(COUNT)>0) {
          Vector<float> perc(NFLAG);
          for (int i=0; i<NFLAG; i++) perc(i)=0.1*((1000*flagCount_p(i))/flagCount_p(COUNT));
          os_p<< LogIO::NORMAL <<"Number of rows selected  : "<<flagCount_p(COUNT)<<endl; 
          os_p<< LogIO::NORMAL <<"Flagged                  : "<<perc(FLAG)<<"%"<<endl; 
          os_p<< LogIO::NORMAL <<"  Antenna off source     : "<<perc(ONLINE)<<"%"<<endl; 
          os_p<< LogIO::NORMAL <<"  ScanType (Point/Paddle): "<<perc(SCANTYPE)<<"%"<<endl; 
          if (!cabb_p) os_p<< LogIO::NORMAL <<"  Bad Sampler stats      : "<<perc(SYSCAL)<<"%"<<endl; 
          if (shadow_p>0) os_p<< LogIO::NORMAL <<"  Antenna shadowed       : "<<perc(SHADOW)<<"%"<<LogIO::POST; 
        }
      }
      
      if (appendMode_p) {
        // after bumping one time at the end of the file or after the
        // first scan

        RegularFile rFile(file);
        fileSize_p = rFile.size();

        os_p << LogIO::NORMAL << "old file size " << fileSize_p 
             << " Waiting ..." << LogIO::POST;

        flush();
        unlock();

      } else {
        jstat=1; // close file
        rpfitsin_(&jstat, vis, weight, &baseline, &ut, &u, &v, &w, 
                  &flg, &bin, &if_no, &sourceno);  
      }
      jstat=1; // exit loop
      break;
    case 4:
      os_p << LogIO::WARN 
           << "rpfitsin: found FG Table, ignoring it"
           << LogIO::POST;
      jstat=0;
      break;
    case 5:
      // jstat == 5 is usually record padding at the end of an integration.
      // just continue on loading..
      jstat=0;
      break;
    default:
      os_p << LogIO::WARN << "unknown rpfitsin return value: "
           <<jstat<< LogIO::POST;
      jstat=0;
    }
    lastUT=ut;
  }

  // uncomment this if things take unexpectedly long
  // dataAccessor_p.showCacheStatistics(cout);
  // sigmaAccessor_p.showCacheStatistics(cout);
  return true;
}




void ATCAFiller::fillMeasureReferences() 
{
  std::string key("MEASURE_REFERENCE");
  msc_p->time().rwKeywordSet().define(key,"UTC");
  msc_p->uvw().rwKeywordSet().define(key,"J2000");
  msc_p->antenna().position().rwKeywordSet().define(key,"ITRF");
  msc_p->feed().time().rwKeywordSet().define(key,"UTC");
  msc_p->field().time().rwKeywordSet().define(key,"UTC");
  msc_p->field().delayDir().rwKeywordSet().define(key,"J2000");
  msc_p->field().phaseDir().rwKeywordSet().define(key,"J2000");
  msc_p->field().referenceDir().rwKeywordSet().define(key,"J2000");
  msc_p->source().time().rwKeywordSet().define(key,"UTC");
  msc_p->source().direction().rwKeywordSet().define(key,"J2000");
  msc_p->history().time().rwKeywordSet().define(key,"UTC");
  msc_p->spectralWindow().chanFreq().rwKeywordSet().define(key,"TOPO");
  msc_p->spectralWindow().refFrequency().rwKeywordSet().define(key,"TOPO");
  
  MFrequency::Types tp;
  MFrequency::getType(tp, msc_p->spectralWindow().refFrequency().keywordSet().asString("MEASURE_REFERENCE"));
  int meas_freq_ref = tp;
  msc_p->spectralWindow().measFreqRef().fillColumn(meas_freq_ref);
  msc_p->sysCal().time().rwKeywordSet().define(key,"UTC");
  msc_p->weather().time().rwKeywordSet().define(key,"UTC");
  msc_p->pointing().direction().rwKeywordSet().define(key,"J2000");
  msc_p->pointing().pointingOffset().rwKeywordSet().define(key,"AZEL");
}

ATCAFiller & ATCAFiller::scanRange(int first, int last)
{
  firstScan_p=first; 
  lastScan_p=max(0,last);
  return *this;
}

ATCAFiller & ATCAFiller::freqRange(double low, double high)
{ 
  lowFreq_p=low;
  highFreq_p=high;
  return *this;
}

ATCAFiller & ATCAFiller::freqSel(const Vector<int>& spws)
{ 
  spws_p=spws;
  return *this;
}

ATCAFiller & ATCAFiller::fields(const Vector<std::string>& fieldList)
{
  fieldSelection_p=fieldList;
  return *this;
}

ATCAFiller & ATCAFiller::bandwidth1(int bandwidth1)
{ 
  bandWidth1_p=0;
  for (int bw=2; bw<=256; bw*=2) {
    if(bw==bandwidth1) {
      bandWidth1_p=bw;
      break;
    }
  }
  return *this;
}

ATCAFiller & ATCAFiller::numChan1(int numchan1)
{ 
  numChan1_p=0;
  for (int nchan=32; nchan<=16384; nchan*=2) {
    if((numchan1==nchan) || (numchan1==(nchan+1))) {
      numChan1_p=nchan+1;
      break;
    }
  }  
  return *this;
}

ATCAFiller & ATCAFiller::shadow(float diam)
{ 
  shadow_p=0;
  if (diam>0) shadow_p=diam;
  return *this;
}

ATCAFiller & ATCAFiller::edge(float edge)
{ 
  edge_p=edge;
  return *this;
}

void ATCAFiller::storeHeader(bool last) {
  //  Bool skip=false;


  // First check antenna Table and store any new stations encountered
  if (!gotAN_p && anten_.nant>0) {
    if (anten_.an_found) {
      gotAN_p=true;
      
      for (int i=0; i<nAnt_p; i++) {
        int ant=int(anten_.ant_num[i]); // 1-based !
        if (ant!=i+1) { 
          os_p << LogIO::SEVERE 
               << "AN table corrupt, will try next one " << ant <<":"<<i<<":"<<nAnt_p
               << LogIO::POST;
          gotAN_p=false;
          break;
        }
        atms_p.antenna().addRow();
        int n=atms_p.antenna().nrow()-1;

        std::string instrument = withoutTrailingSpaces(std::string(names_.instrument,16));
        std::string station(&names_.sta[i*8],8);
        os_p << LogIO::NORMAL <<"Antenna  : "<< station << " ";
        Vector<double> xyz(3); 
        xyz(0)=doubles_.x[i];xyz(1)=doubles_.y[i];xyz(2)=doubles_.z[i];
        os_p << " position:"<<xyz << endl;
        if (instrument=="ATCA" || cabb_p) {
          std::string antName;
          // construct antenna name
          std::ostringstream ostr; ostr << "CA0" <<i+1;
          std::string str = ostr.str();
          msc_p->antenna().name().put(n,str);
            msc_p->antenna().station().put(n,atcaPosToStation(xyz));         
        } else {
            msc_p->antenna().station().put(n,withoutTrailingSpaces(station));
            msc_p->antenna().name().put(n,withoutTrailingSpaces(station));
        }  
        msc_p->antenna().orbitId().put(n,-1);
        msc_p->antenna().phasedArrayId().put(n,-1);
        msc_p->antenna().dishDiameter().put(n,22.0);
        msc_p->antenna().type().put(n, "GROUND-BASED");

        if (anten_.ant_mount[i]==0) {
          msc_p->antenna().mount().put(n,"alt-az");
        }
        else {
          msc_p->antenna().mount().put(n,"bizarre");
        }
        msc_p->antenna().position().put(n,xyz);
        Vector<double> offset(3); offset=0.; 
        // todo: figure out coordinate system of offset
        offset(0)=doubles_.axis_offset[i];
        msc_p->antenna().offset().put(n,offset);
        // todo: values below may have to be stored elsewhere
        //Vector<String> ft(2);
        //ft(0)=String(&names_.feed_type[i*4],2);
        //ft(1)=String(&names_.feed_type[i*4+2],2);
        //                cFeedType.put(n,ft);
        //Vector<Double> pa(2);
        //pa(0)=doubles_.feed_pa[i*2];pa(1)=doubles_.feed_pa[i*2+1];
        // cFeedPA.put(n,pa);
        //Matrix<Double> feedcal(1,1);//feedcal :split out on if and pol?
        //feedcal(0,0)=0.0;
        // cFeedCal.put(n,feedcal);
      }
      os_p.post();
    } else {
       os_p << LogIO::SEVERE << 
         "No AN Table found before start of data!"<< LogIO::POST;
    }
  }

  // Check if current if_no already in SpW Table, add it if not.
  if (!last) checkSpW(if_no);
  
  // Check if current Observation info already stored, add it if not
  checkObservation();
  
  // Store the ATCA header cards
  storeATCAHeader(last);

  // Check if we've seen current source before, if not add to table
  if (!last) checkField();
}

void ATCAFiller::storeATCAHeader(bool last) {
  unsigned int ncard = abs(param_.ncard);
  //cout<<" #cards = "<<ncard<<endl;
  std::string cards = std::string(names_.card,ncard*80);
  const int nTypes = 10;
  Block<std::string> types(nTypes);
  types[0]=  "OBSLOG";
  types[1] = "ATTEN";
  types[2] = "SUBREFL";
  types[3] = "CORR_CFG";
  types[4] = "SCANTYPE";
  types[5] = "COORDTYP";
  types[6] = "LINEMODE";
  types[7] = "CACALCNT";
  types[8] = "POINTCOR";
  types[9] = "POINTINF";
  std::string obsLog = "";
  std::string config = "none";
  const int nIF = if_.n_if;
  const int nAnt = anten_.nant;
  Cube<int> fine(2,nIF,nAnt,0),coarse(2,nIF,6,0);
  Matrix<int> mmAtt(nIF,nAnt,0);
  Vector<float> subrPos(nAnt,0),subrTilt(nAnt,0);
  Matrix<float> pointCorr(2,nAnt,0);
  newPointingCorr_p=false;
  flagScanType_p=false;
  std::string scanType,coordType,pointInfo;
  Vector<bool> lineMode(nIF);
  int cacalCnt=0;

  bool foundAny = false;
  std::string::size_type pos=cards.find("EPHEM12"); // last 'standard' card
  //cout << "pos="<<pos<<" String::npos=="<<String::npos<<endl;
  if (pos==std::string::npos) return;
  unsigned int iFirst=pos/80+1;
  for (unsigned int i=iFirst; i<ncard; i++) {
    // extract card
    std::string card = cards.substr(i*80,80);
    //cout << "card = "<< card<<endl;
    // read antenna number (if present)
    int ant = 0;
    pos=card.find("CA0");
    if (pos!=std::string::npos) std::istringstream(card.substr(pos+2,2))>> ant;
    ant-=1; // zero based indexing
    if (ant>=nAnt) ant = -1;
    for (int j=0; j<nTypes; j++) {
      if (card.find(types[j])==0) {
        foundAny=true;
        //cout << "Found card :"<<types[j]<<", ant="<<ant<<endl;
        switch (j) {
        case 0: {
                  std::string message = card.substr(8,72);
                  RTrimInPlace(message, ' ');
                  obsLog += message;
                }
                obsLog+="\n";
                break;
        case 1: { //ATTEN
                  std::string::size_type pos=card.find("FINE=");
                  if (pos!=std::string::npos && ant>=0) {
                    for (int k=0; k<nIF; k++) {
                      std::istringstream(card.substr(pos+5+k*2,1))>>fine(0,k,ant);
                      std::istringstream(card.substr(pos+6+k*2,1))>>fine(1,k,ant);
                    }
                  }
                  pos=card.find("COARSE=");
                  if (pos!=std::string::npos && ant>=0) {
                    for (int k=0; k<nIF; k++) {
                     std::istringstream(card.substr(pos+7+k*2,1))>>coarse(0,k,ant);
                      std::istringstream(card.substr(pos+8+k*2,1))>>coarse(1,k,ant);
                    }
                  }
                  pos=card.find("MM=");
                  if (pos!=std::string::npos && ant>=0) {
                    std::istringstream(card.substr(pos+3,2))>>mmAtt(0,ant);
                    std::istringstream(card.substr(pos+6,2))>>mmAtt(1,ant);
                  }
                }
                break;
        case 2: { //SUBREFL
                  std::string::size_type pos=card.find("POS=");
                  if (pos!=std::string::npos && ant>=0) {
                    std::istringstream(card.substr(pos+4,6))>>subrPos(ant);
                  }
                  pos=card.find("TILT=");
                  if (pos!=std::string::npos && ant>=0) {
                    std::istringstream(card.substr(pos+5,6))>>subrTilt(ant);
                  }
                }
                break;
        case 3: {// CORR_CFG
                  std::string::size_type pos=card.find("=");
                  if (pos!=std::string::npos) {
                    config = card.substr(pos+3,80-pos-3);
                    RTrimInPlace(config, ' ');
                  }
                }
                break;
        case 4: {// SCANTYPE
                   std::string::size_type pos=card.find("=");
                   if (pos!=std::string::npos) {
                     scanType = card.substr(pos+2,80-pos-3);
                     RTrimInPlace(scanType, ' ');
                   }
                   if (scanType=="PADDLE"||scanType=="POINT"||scanType=="XPOINT"
                       ||scanType=="EARLY") {
                     flagScanType_p=true;
                   }
                }
                break;
        case 5: {// COORDTYP
                  std::string::size_type pos=card.find("=");
                  if (pos!=std::string::npos) {
                    coordType = card.substr(pos+2,80-pos-3);
                    RTrimInPlace(coordType, ' ');
                  }
                }
                break;
        case 6: {// LINEMODE
                  std::string::size_type pos=card.find("=");
                  if (pos!=std::string::npos) {
                    lineMode(0)=(card[pos+2]=='T');
                    if (nIF>1) lineMode(1)=(card[pos+4]=='T');
                  }
                }
                break;
        case 7: {// CACALCNT
                  std::string::size_type pos=card.find("=");
                  if (pos!=std::string::npos) {
                    std::istringstream(card.substr(pos+1,7))>>cacalCnt;
                  }
                }
                break;
        case 8: {// POINTCOR
                  std::string::size_type pos=card.find("Az=");
                  if (pos!=std::string::npos && ant>=0) {
                    std::istringstream(card.substr(pos+3,6))>>pointCorr(0,ant);
                    newPointingCorr_p=true;
                  }
                  pos=card.find("El=");
                  if (pos!=std::string::npos && ant>=0) {
                    std::istringstream(card.substr(pos+3,6))>>pointCorr(1,ant);
                    newPointingCorr_p=true;
                  }
                }
                break;
        case 9: {// POINTINF
                  pointInfo = card.substr(9);
                  RTrimInPlace(pointInfo, ' ');
                }
                break;
        default:
                cerr << "Missing SCAN_INFO card type in switch statement"<<endl;
        }
        //cout <<" Match: cardname = "<<types[j]<<" : "<<card<<endl;
      }
    }
  }
  if (!foundAny) return;
  Vector<std::string> tmp;
  if (msc_p->observation().log().isDefined(obsId_p)) {
    tmp=msc_p->observation().log()(obsId_p);
  }
  if (tmp.nelements()==0) tmp.resize(1);
  int index=tmp.nelements()-1;
  tmp(index)+=obsLog;
  msc_p->observation().log().put(obsId_p,tmp);
  if ((nAnt*nIF)==0 || last) return;

  // find out spectral window index of IFs
  Vector<int> spwId(nIF,-1);
  if (if_no>=0) spwId(if_no)=spWId_p;
  if (nIF>1) {
    for (int ifNum=0; ifNum<nIF; ifNum++) {
      if (ifNum!=if_no) {
        if (selected(ifNum)) spwId(ifNum)=checkSpW(ifNum);
      }
    }
  }
  // reset to original spW
  if (if_no>0) checkSpW(if_no);
  
  int row=msScanInfo_p.nrow();
  msScanInfo_p.addRow(nAnt*nIF);
  colScanInfoScanId.put(row,scanNo_p+1);
  colScanInfoCacal.put(row,cacalCnt);
  colScanInfoCorrConfig.put(row,config);
  colScanInfoScanType.put(row,scanType);
  colScanInfoCoordType.put(row,coordType);
  colScanInfoPointInfo.put(row,pointInfo);
  if (newPointingCorr_p) { 
    pointingCorr_p.reference(pointCorr);
  } else {
    pointingCorr_p.resize(0,0);
  }
     
  Vector<int> f(2),c(2),m(2);
  Vector<float> sr(2);
  for (int i=0; i<nIF; i++) {
    colScanInfoSpWId.put(row,spwId(i));
    colScanInfoLineMode.put(row,lineMode(i));
    for (int ant=0; ant<nAnt; ant++) {
      colScanInfoAntId.put(row,ant);
      if (!cabb_p) {
        f(0)=fine(0,i,ant); f(1)=fine(1,i,ant);
        c(0)=coarse(0,i,ant); c(1)=coarse(1,i,ant);
        colScanInfoFine.put(row,f);
        colScanInfoCoarse.put(row,c);
      }
      m(0)=mmAtt(0,ant); m(1)=mmAtt(1,ant);
      colScanInfommAtt.put(row,m);
      sr(0)=subrPos(ant)/1000.0; sr(1)=subrTilt(ant)/1000.; // convert to meter
      colScanInfoSubreflector.put(row,sr);
      row++;
    }
  }
}

std::string ATCAFiller::atcaPosToStation(Vector<double>& xyz) {
  std::string station("NONE");
  // determine station from xyz position
  // Use W106 as reference
  double x106 = -4751615.0l;
  double y106 = 2791719.246l;
  double z106 = -3200483.747l;
  double incr = 6000.0l/392;
  bool north = (xyz(2)-z106)>1.0;
  bool east = (xyz(0)-x106)<1.0;
  int n = int(floor(0.5l+
                    sqrt((xyz(0)-x106)*(xyz(0)-x106)+
                         (xyz(1)-y106)*(xyz(1)-y106)+
                         (xyz(2)-z106)*(xyz(2)-z106))/incr));
  bool invalid = (n>392);
  if (!invalid) {
    if (north) {
      std::ostringstream ostr; ostr << "N"<<n;
      station = ostr.str();
    } else {
      if (east) n = 106 -n; else n += 106;
      std::ostringstream ostr; ostr << "W"<<n;
      station = ostr.str();  
    }
  }   
  return station;
}

int ATCAFiller::checkSpW(int ifNumber,bool log) {
  // Check if current if_no already in SpW Table
  // Add it if not, set SpWId_p index for our SpW Table
  // NOTE we should use ddId instead of SpWid everywhere, for now
  // we create one SpWId per ddId so they always match, this may result
  // in duplicate spw rows if only the pol info changed..

  if (if_.if_found) {
    spWId_p=-1;
    for (int i=0; i<nSpW_p; i++) {
      double freq = msc_p->spectralWindow().refFrequency()(i);
      double bw = msc_p->spectralWindow().totalBandwidth()(i);
      int nchan = msc_p->spectralWindow().numChan()(i);
      int polId = msc_p->dataDescription().polarizationId()(i);
      int npol = msc_p->polarization().numCorr()(polId);
      // compare freq and bw, cope with case where birdie option has reduced bw
      if (doubles_.if_freq[ifNumber]==freq &&
                doubles_.if_bw[ifNumber]>=bw && doubles_.if_bw[ifNumber]<2*bw &&
                (if_.if_nfreq[ifNumber] == nchan || (nchan<33 &&
                 if_.if_nfreq[ifNumber]==33)) && 
                if_.if_nstok[ifNumber]==npol) {
              spWId_p=i; 
              break;
      }
    }
    if (spWId_p<0) { // i.e. not found
      spWId_p=nSpW_p++;
      atms_p.spectralWindow().addRow();
      int n=atms_p.spectralWindow().nrow()-1;
      double refFreq=doubles_.if_freq[ifNumber];
      msc_p->spectralWindow().refFrequency().put(n,refFreq);
      // no doppler tracking
      int nchan = if_.if_nfreq[ifNumber];
      int npol =if_.if_nstok[ifNumber];

      if (log) os_p << LogIO::NORMAL<< 
              "IF "<< ifNumber+1 << 
              "     : Frequency = "<< refFreq/1.e6 << " MHz" <<
              ", bandwidth = " << doubles_.if_bw[ifNumber]/1.e6 << "MHz" << 
              ", #channels = "<< nchan << LogIO::POST;

      double refChan=doubles_.if_ref[ifNumber]-1; // make zero based
      double chanSpac = doubles_.if_bw[ifNumber]/max(1,nchan-1);
      int inversion=if_.if_invert[ifNumber];
      msc_p->spectralWindow().netSideband().put(n,inversion);
      chanSpac*=inversion;
      double chanBW = abs(chanSpac);
      if (!cabb_p && nchan==33) chanBW=chanBW*1.6;  // roughly
      if (!cabb_p && nchan==65) chanBW=chanBW*1.3;  // guess
          
      // do birdie check here - reduce number of channels we will store
      // for 33 channel data (drop half the channels + edge) and fix
      // spw description  
      if (birdie_p && nchan == 33 && !cabb_p) {
         int bchan = birdChan(refFreq/1.e9, (int)refChan, chanSpac/1.e9);
         int edge = 3 + (bchan+1)%2;
         nchan = (nchan - 2*edge + 1)/2;
         chanSpac*=2;
         refChan = (refChan - edge)/2;
      }    
      Vector<double> chanFreq(nchan), resolution(nchan),width(nchan);
      for (int ichan=0; ichan<nchan; ichan++)
        chanFreq(ichan)=refFreq+(ichan-refChan)*chanSpac;
      msc_p->spectralWindow().chanFreq().put(n,chanFreq);
      resolution=chanBW;
      width=chanSpac;
      msc_p->spectralWindow().resolution().put(n,resolution);
      msc_p->spectralWindow().chanWidth().put(n, width);
      msc_p->spectralWindow().effectiveBW().put(n, resolution);
      msc_p->spectralWindow().totalBandwidth().put(n,
          (nchan<33 ? abs(nchan*chanSpac) : doubles_.if_bw[ifNumber]));
      msc_p->spectralWindow().numChan().put(n,nchan);

      Vector<int> corrType(npol);
      Matrix<int> corrProduct(2,npol); corrProduct=0;
      if (log) os_p << LogIO::NORMAL << "         : Polarizations ";
      for (int i=0; i<npol; i++) {
          corrType(i) = Stokes::type
            (withoutTrailingSpaces(std::string(&names_.if_cstok[2*(i+ifNumber*MaxNPol)],2)));
      }
      Vector<int> tmp(npol); tmp=corrType;
      // Sort the polarizations to standard order
      GenSort<int>::sort(corrType);
      if (corrIndex_p.nrow()==0) {
        corrIndex_p.resize(64,4);
      }
      if (int(corrIndex_p.nrow())<=spWId_p) {
        corrIndex_p.resize(nSpW_p,4,true);
      }
      // Get the sort indices to rearrange the data to standard order
      for (int i=0;i<npol;i++) {
        for (int j=0;j<npol;j++) {
          if (corrType(j)==tmp(i)) corrIndex_p(spWId_p,i)=j;
        }
      }

      // Figure out the correlation products from the polarizations
      corrProduct.resize(2,npol); corrProduct=0;
      for (int i=0; i<npol; i++) {
        Stokes::StokesTypes s=Stokes::type(corrType(i));
        auto receptor=Stokes::receptor1(s);
        if (receptor) corrProduct(0,i)=*receptor;
        receptor=Stokes::receptor2(s);
        if (receptor) corrProduct(1,i)=*receptor;
        if (i>0 && log) os_p << " , ";
        if (log) os_p << Stokes::name(s)<< " - " << corrType(i);
      } 
      if (log) os_p << LogIO::POST;

      // try to find matching pol row
      int nPolRow = atms_p.polarization().nrow();
      int polRow = -1;
      for (int i = 0; i< nPolRow; i++) {
        if (msc_p->polarization().numCorr()(i)== int(if_.if_nstok[ifNumber])) {
          if (allEQ(msc_p->polarization().corrType()(i),corrType)) {
            polRow=i;
            break;
          }
        }
      }
      // add new pol id if needed
      if (polRow==-1) {
        atms_p.polarization().addRow();
        polRow = nPolRow;
        msc_p->polarization().numCorr().put(polRow,int(if_.if_nstok[ifNumber]));
        msc_p->polarization().corrType().put(polRow,corrType);
        msc_p->polarization().corrProduct().put(polRow,corrProduct);
        msc_p->polarization().flagRow().put(polRow, false);
      }         
      atms_p.dataDescription().addRow();
      msc_p->dataDescription().spectralWindowId().put(n, spWId_p);
      msc_p->dataDescription().polarizationId().put(n, polRow);
      msc_p->dataDescription().flagRow().put(n, false);

      msc_p->spectralWindow().ifConvChain().put(n,int(if_.if_chain[ifNumber])-1);
      if (!cabb_p) colSamplerBits.put(n,int(if_.if_sampl[ifNumber]));

      // set up the TiledStorageManagers
      Record values1, values2, values3, values3c;
      values1.define("DATA_HYPERCUBE_ID",spWId_p);
      values2.define("SIGMA_HYPERCUBE_ID",spWId_p);
      values3.define("FLAG_HYPERCUBE_ID",spWId_p);
      values3c.define("FLAG_CATEGORY_HYPERCUBE_ID",spWId_p);

      Record values4; values4.define("MODEL_HYPERCUBE_ID",spWId_p);
      Record values5; values5.define("CORRECTED_HYPERCUBE_ID",spWId_p);
      //Record values6; values6.define("IMAGING_WT_HYPERCUBE_ID",spWId_p);

      int nChan=msc_p->spectralWindow().numChan()(spWId_p);
      int nCorr=msc_p->polarization().numCorr()(polRow);
      int nCat=3;

      // Choose an appropriate tileshape
      IPosition dataShape(2,nCorr,nChan);
      IPosition tileShape = MSTileLayout::tileShape(dataShape,obsType_p,"ATCA");
      dataAccessor_p.addHypercube(IPosition(3,nCorr,nChan,0),
                                 tileShape,values1);
      sigmaAccessor_p.addHypercube(IPosition(2,nCorr,0),
                                   IPosition(2,tileShape(0),tileShape(2)),
                                   values2);
      flagAccessor_p.addHypercube(IPosition(3,nCorr,nChan,0),
                                  tileShape,values3);
      flagCatAccessor_p.addHypercube(IPosition(4,nCorr,nChan,nCat,0),
                                     IPosition(4,tileShape(0),tileShape(1),
                                               1,tileShape(2)),values3c);

    }
  }
  return spWId_p;
}


void ATCAFiller::checkObservation() {

  // Check if current observer already in OBSERVATION table
  std::string observer;
  obsId_p=-1;
  for (unsigned int i=0; i<atms_p.observation().nrow(); i++) {
    msc_p->observation().observer().get(i,observer);
    if (withoutTrailingSpaces(std::string(names_.rp_observer,16))==observer) {
      obsId_p=i;
      break;
    }
  }
  if (obsId_p<0) {
    // not found, so add it
    atms_p.observation().addRow();
    obsId_p=atms_p.observation().nrow()-1;
    msc_p->observation().observer().put(obsId_p,
                                     withoutTrailingSpaces(std::string(names_.rp_observer,16)));
    // decode project from rpfits file name..
    std::string project=afterLastDot(rpfitsFiles_p(0));
    if (casacore::StringContains(project, ";")) project=std::string(casacore::GetStringUpToExcluding(project, ";"));
    msc_p->observation().project().put(obsId_p,project);
  }
}

void ATCAFiller::checkField() {
  // Check if current source already in Field Table
  // Add it if not, set fieldId_p index for our Field Table
  // For now, we have 1 source per field, we may handle mosaicing differently
  // at some point.

  //0.1 arcsec tolerance for positional coincidence
  const double PosTol=0.1*C::arcsec; 

  if (su_.su_found) {
    fieldId_p=-1;
    bool seenSource = false;
    int numPol;
    std::string name;
    std::string su_name=withoutTrailingSpaces(std::string(&names_.su_name[sourceno*16],16));
    for (int i=0; i<nField_p; i++) {
      msc_p->field().name().get(i,name);
      msc_p->field().numPoly().get(i,numPol);

      if (su_name==name) {
              IPosition shape(2, 2, numPol+1);
              Matrix<double> phaseDir(shape);
              msc_p->field().phaseDir().get(i,phaseDir);
              if (abs(phaseDir(0, 0)-doubles_.su_ra[sourceno])<PosTol) { 
                if (abs(phaseDir(1, 0)-doubles_.su_dec[sourceno])<PosTol) {
                  fieldId_p=i; // found it!
                  // now check if we've seen this field for this spectral window
                  Vector<int> sourceIdCol = msc_p->source().sourceId().getColumn();
                  Vector<int> spwIdCol = msc_p->source().spectralWindowId().getColumn();
                  Vector<int> spwids = spwIdCol(sourceIdCol==i).getCompressedArray();
                  seenSource = (spwids.nelements()>0) && anyEQ(spwids,spWId_p);
                  break;
                }
              }
      }
    }
        
    if (fieldId_p<0 || !seenSource) { // i.e. not found, or not at this spwid
      std::string src = std::string(&names_.su_name[sourceno*16],16);

      nsources_p++;
      sources_p = src;

      double epoch=mjd0_p+double(proper_.pm_epoch);
      int numPol = 0;
      if (abs(proper_.pm_ra)+abs(proper_.pm_dec) > 0) {
        numPol = 1;
      }
      IPosition shape(2, 2, numPol+1);
      Matrix<double> dir(shape);
      // convert proper motions from s & " per year to rad/s
      const double arcsecPerYear=C::arcsec/(365.25*C::day);
      dir(0, 0)=doubles_.su_ra[sourceno]; 
      dir(1, 0)=doubles_.su_dec[sourceno];
      if (numPol>0) {
        dir(0, 1)=proper_.pm_ra*15.*arcsecPerYear; // (15"/s)
        dir(1, 1)=proper_.pm_dec*arcsecPerYear;
      } 

      if (fieldId_p<0) {
        os_p << LogIO::DEBUGGING << "Found field:" << src << LogIO::POST;
        if (numPol>0) os_p << LogIO::DEBUGGING << "Field:" << src << " has proper motion parameters"<<LogIO::POST;
        fieldId_p=nField_p++;
        atms_p.field().addRow();
        int nf=atms_p.field().nrow()-1;
        // for now we have 1 field/source
        msc_p->field().sourceId().put(nf,fieldId_p); 
        msc_p->field().name().put(nf,withoutTrailingSpaces(src));

        msc_p->field().phaseDir().put(nf,dir);
        msc_p->field().delayDir().put(nf,dir);
        msc_p->field().referenceDir().put(nf, dir);
        msc_p->field().numPoly().put(nf, numPol);
        msc_p->field().time().put(nf,epoch);
        msc_p->field().code().put(nf,withoutTrailingSpaces(std::string(&names_.su_cal[sourceno*16],
                                      16)));
      }
      dir(0, 0)=doubles_.su_pra[sourceno]; 
      dir(1, 0)=doubles_.su_pdec[sourceno];
      Vector<double> srcdir(2);
      srcdir(0)=doubles_.su_ra[sourceno]; 
      srcdir(1)=doubles_.su_dec[sourceno];
      atms_p.source().addRow();
      int ns=atms_p.source().nrow()-1;
      msc_p->source().sourceId().put(ns,fieldId_p);
      msc_p->source().name().put(ns,withoutTrailingSpaces(src));
      msc_p->source().direction().put(ns,srcdir);
      Vector<double> rate(2);
      rate(0)=proper_.pm_ra*15.*arcsecPerYear; // (15"/s)
      rate(1)=proper_.pm_dec*arcsecPerYear;
      msc_p->source().properMotion().put(ns,rate);
      msc_p->source().time().put(ns,epoch);
      msc_p->source().interval().put(ns,DBL_MAX);
      // assume source is at infinity, specify as zero
      //Vector<Double> pos(3); pos=0.;
      //msc_p->source().position().put(ns,pos);
      
      //suRow["VelRefFrame"].put(Int(spect_.ivelref));
      // need to specify reference frame for velocity as well
      // vel1 may be velocity at channel 1 instead of ref freq..
      
      msc_p->source().spectralWindowId().put(ns,spWId_p);
      Vector<double> sysv(1),restFreq(1);
      Vector<std::string> transition(1);
      sysv = double(doubles_.vel1);
      msc_p->source().sysvel().put(ns, sysv);
      msc_p->source().numLines().put(ns,1);
      restFreq(0) = double(doubles_.rfreq);
      if (restFreq(0)<1.0) {
        // fill in an appropriate default
        double freq = msc_p->spectralWindow().refFrequency()(spWId_p);
        double bw = msc_p->spectralWindow().totalBandwidth()(spWId_p);
        if ( freq>1200.e6 && freq< 1450.e6 && bw <64.e6) {
          restFreq(0)= 1420.4e6;
          transition(0)="HI";
        } else {
          restFreq(0) = freq;
          transition(0) = "";
        }            
      }
      msc_p->source().transition().put(ns,transition);
      msc_p->source().restFrequency().put(ns,restFreq);
      
      // dummy fill 
      msc_p->source().calibrationGroup().put(ns,-1);
    }

    bool fillPointingTable=false; //Imaging fails with pointing table filled
    if (fillPointingTable && 
        (fieldId_p != prev_fieldId_p || newPointingCorr_p)) {
      prev_fieldId_p = fieldId_p;
      double epoch=mjd0_p+double(proper_.pm_epoch);
      int np=atms_p.pointing().nrow();
      IPosition shape(2, 2, 1);
      Matrix<double> pointingDir(shape,0.0);
      pointingDir(0, 0)=doubles_.su_pra[sourceno]; 
      pointingDir(1, 0)=doubles_.su_pdec[sourceno];
      Matrix<double> pointingOffset(shape,0.0);
      for (int i=0; i<nAnt_p; i++) {
              atms_p.pointing().addRow();
              msc_p->pointing().antennaId().put(np+i, i+1);
        if (newPointingCorr_p) {
          pointingOffset(0, 0)=pointingCorr_p(0,i)*C::arcsec;
          pointingOffset(1, 0)=pointingCorr_p(0,i)*C::arcsec;
        }    
        if (i==0) { // ISM storage
          msc_p->pointing().time().put(np,epoch);
          msc_p->pointing().interval().put(np,DBL_MAX);
          msc_p->pointing().numPoly().put(np, 0);
          msc_p->pointing().direction().put(np,pointingDir);
          msc_p->pointing().pointingOffset().put(np,pointingOffset);
          msc_p->pointing().tracking().put(np,true);
        } else {
          if (newPointingCorr_p) {
            msc_p->pointing().pointingOffset().put(np,pointingOffset);
          }           
        }
      }
    }
  }
}


void ATCAFiller::storeSysCal() 
{
  // Conversion factor for atmospheric pressure
  Vector<std::string> const pressure_unit = msc_p->weather().pressure().keywordSet().asArrayString("QuantumUnits");
  auto const pressure_conversion = Quantum<double>(1.0, Unit("mbar")).getValue(Unit(pressure_unit[0]));

  // RPFITS SysCal table layout:
  // sc_.sc_ant = 7 (1-6 is antenna 1-6 syscal data, 7th has ant=0 weather data)
  // sc_cal(q,if,ant) (in practice sc_.sc_if is always 1 since ~1999)
  // q=0 : ant
  //   1 : if
  //   2 : XYPhase (deg)
  //   3 : tsysX (sqrt(tsys*10))
  //   4 : tsysY
  //  5-7: samp-stats X
  //  8-10:samp-stats Y
  //  11 : Parallactic Angle (deg)
  //  12 : Flag
  //  13 : XYAmp (Jy)
  //  15: Tracking error Max (arcsec)
  //  16: Tracking error RMS (arcsec)
  int last_if_no=-2; // if_no can come out to be -1 if syscal rec is blank
  bool skip=false;
  sourceno=sc_.sc_srcno-1; // 0-based source number for this syscal record
  int scq=sc_.sc_q, scif=sc_.sc_if;
  for (int i=0; i<scif; i++) {
    for (int ant=0; ant<sc_.sc_ant; ant++) {
      if (int(sc_.sc_cal[scq*(i+scif*ant)+0])==0) {
        // special syscal record with antenna==0
        // field 7-12 contain weather data
        if (sc_.sc_ut!=lastWeatherUT_p) {
          lastWeatherUT_p = sc_.sc_ut;
          int nAnt = max(1,sc_.sc_ant-1);
          int row=atms_p.weather().nrow();
          atms_p.weather().addRow(nAnt);
          double time=mjd0_p+double(sc_.sc_ut);
          for (int iAnt=0; iAnt<nAnt; iAnt++,row++) {
            msc_p->weather().antennaId().put(row,iAnt);
            msc_p->weather().time().put(row,time);
            msc_p->weather().interval().put(row,double(param_.intbase));
            msc_p->weather().temperature().put(row,  
                double(sc_.sc_cal[scq*(i+scif*ant)+1])+273.15); // C to K
            msc_p->weather().pressure().put(row,    
                double(sc_.sc_cal[scq*(i+scif*ant)+2])*pressure_conversion); // mBar to Pa/hPa
            msc_p->weather().relHumidity().put(row,  
                double(sc_.sc_cal[scq*(i+scif*ant)+3]));
            msc_p->weather().windSpeed().put(row,   
                double(sc_.sc_cal[scq*(i+scif*ant)+4])/3.6); // km/s to m/s
            msc_p->weather().windDirection().put(row,
                double(sc_.sc_cal[scq*(i+scif*ant)+5])*M_PI/180.0); // deg to rad
            msc_p->weather().temperatureFlag().put(row,  bool(sc_.sc_cal[scq*(i+scif*ant)+6]));
            msc_p->weather().pressureFlag().put(row,     bool(sc_.sc_cal[scq*(i+scif*ant)+6]));
            msc_p->weather().relHumidityFlag().put(row,  bool(sc_.sc_cal[scq*(i+scif*ant)+6]));
            msc_p->weather().windSpeedFlag().put(row,    bool(sc_.sc_cal[scq*(i+scif*ant)+6]));
            msc_p->weather().windDirectionFlag().put(row,bool(sc_.sc_cal[scq*(i+scif*ant)+6]));
            colWeatherRainGauge.put(row,  float(sc_.sc_cal[scq*(i+scif*ant)+7]));
            colWeatherSeeMonPhase.put(row,  float(sc_.sc_cal[scq*(i+scif*ant)+8]));
            colWeatherSeeMonRMS.put(row,  float(sc_.sc_cal[scq*(i+scif*ant)+9])/1000);
            colWeatherSeeMonFlag.put(row,  bool(sc_.sc_cal[scq*(i+scif*ant)+10]));
          }
        }
        continue;
      }
      if_no=int(sc_.sc_cal[scq*(i+scif*ant)+1])-1; // make 0-based
      if (if_no!=last_if_no) { // check if we want this one
          last_if_no=if_no; 
          skip=bool(if_no<0 || if_no>=if_.n_if || !selected(if_no));
          if (!skip) {
              checkSpW(if_no); // sets spWId_p corresponding to this if_no
              checkField(); // sets fieldId_p
          }
      }
      if (!skip) {
              atms_p.sysCal().addRow();
              int n=atms_p.sysCal().nrow()-1;
              double time=mjd0_p+double(sc_.sc_ut);
              msc_p->sysCal().time().put(n,time);
              msc_p->sysCal().antennaId()
                .put(n,int(sc_.sc_cal[scq*(i+scif*ant)+0]-1)); // make 0-based
              msc_p->sysCal().feedId().put(n,0);
              msc_p->sysCal().interval().put(n,double(param_.intbase));
              msc_p->sysCal().spectralWindowId().put(n,spWId_p);

              msc_p->sysCal().phaseDiff().put(n,sc_.sc_cal[scq*(i+scif*ant)+2]);

              Vector<float> tSys(2);
              // convert from sqrt(tsys*10) to true tsys
              tSys(0)=square(sc_.sc_cal[scq*(i+scif*ant)+3])/10.;
              tSys(1)=square(sc_.sc_cal[scq*(i+scif*ant)+4])/10.;

              msc_p->sysCal().tsys().put(n,tSys);

              Vector<float> a(2),b(2),c(2);
              for (int j=0; j<2; j++) {
                a(j)=sc_.sc_cal[scq*(i+scif*ant)+5+j*3];
                b(j)=sc_.sc_cal[scq*(i+scif*ant)+6+j*3];
                c(j)=sc_.sc_cal[scq*(i+scif*ant)+7+j*3];
              }
              if (cabb_p) {
                colGTP.put(n,a);
                colSDO.put(n,b);
                colCalJy.put(n,c);
              } else {
                colSamplerStatsNeg.put(n,a);
                colSamplerStatsZero.put(n,b);
                colSamplerStatsPos.put(n,c);
              } 
              //cParAngle.put(n,sc_.sc_cal[scq*(i+scif*ant)+11]);
              msc_p->sysCal().phaseDiffFlag().
                put(n,(sc_.sc_cal[scq*(i+scif*ant)+12]!=0));
              msc_p->sysCal().tsysFlag().
                put(n,(sc_.sc_cal[scq*(i+scif*ant)+12]!=0));
              colXYAmplitude.put(n,sc_.sc_cal[scq*(i+scif*ant)+13]);
              msc_p->sysCal().tcalFlag().put(n,true);
              msc_p->sysCal().trxFlag().put(n,true);
             colTrackErrMax.put(n,float(sc_.sc_cal[scq*(i+scif*ant)+14]));
             colTrackErrRMS.put(n,float(sc_.sc_cal[scq*(i+scif*ant)+15]));
      }
    }
  }
}


void ATCAFiller::reweight()
{
  int npol =if_.if_nstok[if_no];
  int nfreq=33;
  int n=2*nfreq-2;
  FFTServer<float, Complex> server;

  Vector<Complex> cscr(33);
  Vector<float>   rscr(64);

  static float wts[64]={ 1.000000,    
   1.028847, 1.0526778, 1.0711329, 1.083963, 1.0909837, 1.0921189,    
   1.0873495, 1.0767593, 1.0605253, 1.0389025, 1.0122122,
   0.9808576, 0.9453095, 0.9060848, 0.8637353, 0.8188493,    
   0.7720414, 0.7239398, 0.6751758, 0.6263670, 0.5781130,    
   0.5310048, 0.4856412, 0.4426092, 0.4025391, 0.3661798,    
   0.3346139, 0.3096083, 0.2951138, 0.3024814, 0.6209788, 1.000000,    
   0.6209788, 0.3024814, 0.2951138, 0.3096083, 0.3346139,    
   0.3661798, 0.4025391, 0.4426092, 0.4856412, 0.5310048,    
   0.5781130, 0.6263670, 0.6751758, 0.7239398, 0.7720414,    
   0.8188493, 0.8637353, 0.9060848, 0.9453095, 0.9808576,    
   1.0122122, 1.0389025, 1.0605253, 1.0767593, 1.0873495, 1.0921189,    
   1.0909837, 1.083963, 1.0711329, 1.0526778, 1.028847 };

  for (int p=0; p<npol; p++) {
    for (int i=0; i<nfreq; i++)
      cscr(i) = Complex(vis[0+2*(p+i*npol)],vis[1+2*(p+i*npol)]);
    server.fft0(rscr, cscr);
    for (int i=0; i<n; i++) rscr(i) = rscr(i)*wts[i];
    server.fft0(cscr, rscr);
    for (int i=0; i<nfreq; i++) {
      vis[0+2*(p+i*npol)] = real(cscr(i));
      vis[1+2*(p+i*npol)] = imag(cscr(i));
    }
  }
}

int ATCAFiller::birdChan(double refFreq, int refChan, double chanSpac)
{
  double flo = 0.128* myround(refFreq/0.128);
  int chan = refChan + myround((flo - refFreq)/chanSpac);
  if(chan <= 0) {
    //    os_p << LogIO::NORMAL << "CHAN " << chan << "  ";
    chan = chan + myround(0.128/fabs(chanSpac));
  }
  //os_p << LogIO::NORMAL << "birdie channel = " << chan << " refFreq="<<refFreq << " flo="<<flo <<"\n";
  return chan;
}

void ATCAFiller::storeData()
{
  const double MJD01Jul2004 = 2453187.5; // 12mm receiver xy inversion end
  const double MJD18Oct2007 = 2454390.5; // 3mm CA02 xyphase valid
  
  atms_p.addRow();
  
  const RecordFieldId rfid1("DATA_HYPERCUBE_ID");
  const RecordFieldId rfid2("SIGMA_HYPERCUBE_ID");
  const RecordFieldId rfid3("FLAG_HYPERCUBE_ID");
  const RecordFieldId rfid3c("FLAG_CATEGORY_HYPERCUBE_ID");
  Record values1, values2, values3, values3c;
  values1.define(rfid1,spWId_p);
  values2.define(rfid2,spWId_p);
  values3.define(rfid3,spWId_p);
  values3c.define(rfid3c,spWId_p);

  dataAccessor_p.extendHypercube(1,values1);
  sigmaAccessor_p.extendHypercube(1,values2);
  flagAccessor_p.extendHypercube(1,values3);
  flagCatAccessor_p.extendHypercube(1,values3c);

  Record values4, values5, values6; 

  int n=atms_p.nrow()-1;
  if (n==0) gotSysCalId_p=false;
    
  int npol =if_.if_nstok[if_no];
  int nfreq=if_.if_nfreq[if_no];

  std::string instrument = withoutTrailingSpaces(std::string(names_.instrument,16));
  bool atca = (instrument=="ATCA");
  bool atlba = (instrument=="ATLBA");
  
  // fill in the easy items
  // make antenna numbers 0-based
  int ant1=int(baseline)/256-1, ant2=int(baseline)%256-1;
  msc_p->antenna1().put(n,ant1);  
  msc_p->antenna2().put(n,ant2);
  bool flagData=flg;
  if (flagData) { flagCount_p(ONLINE)++;}
  if (autoFlag_p && flagScanType_p) { flagData=true; flagCount_p(SCANTYPE)++;}
  double exposure=double(param_.intbase);
  // averaging = number of integration periods averaged by correlator: 1,2 or 3
  int averaging = 1;
  if (param_.intime>0) averaging = int(exposure/param_.intime)+1; 
  double interval = averaging*double(param_.intime);
  // check for old data with intbase set to zero
  double blank=51.e-3; // standard 51 ms blank time at end of integration
  if (exposure<0.001) exposure = interval-blank;
  if (interval==0.0) interval = exposure;
  
  // Is binning mode active?
  int nBin = int(floor(param_.intime/exposure+0.01));
  if (nBin<4) nBin=1; // short exposure due to long hold period.. 
  msc_p->dataDescId().put(n, spWId_p);
  if (ut!=lastUT_p) { // the ISM columns that don't change within integration
    msc_p->arrayId().put(n,0);
    msc_p->exposure().put(n,exposure);
    msc_p->feed1().put(n,0);
    msc_p->feed2().put(n,0);
    msc_p->fieldId().put(n,fieldId_p);
    msc_p->interval().put(n,interval);
    msc_p->observationId().put(n,obsId_p);
    msc_p->processorId().put(n,-1);
    msc_p->scanNumber().put(n,scanNo_p);
    msc_p->stateId().put(n,-1);
    double mjd=mjd0_p+ut;
    // try to figure out what the midpoint of the integration interval was
    if (nBin>1 || !atca) {
      msc_p->time().put(n,mjd);
    } else {
      msc_p->time().put(n,floor((mjd+exposure/2+blank*(averaging+1)/2
                              -interval/2)*1000+0.5)/1000);
    }    
    // time centroid is the centroid of the exposure window
    // it is the time used for the uvw & phase calculation 
    // [note that cacor corrects uvw for change in centroid from caobs value
    // due to blank, hold and averaging, but not binning]
    msc_p->timeCentroid().put(n,mjd);
  } 
  int pulsarBin = max(0,bin-1);// make zero-based (but catch unset value) 
  msc_p->pulsarBin().put(n,pulsarBin); 
  if (hires_p && nBin>1) {
    // in hires mode we adjust timeCentroid to match the bin centers, but
    // uvw's still refer to center of interval (now given by time column)
    // Time column will still be in time order, but TimeCentroid is not.
    double midTime = msc_p->time()(n);
    msc_p->timeCentroid().put(n,midTime+(pulsarBin-nBin/2+0.5)*exposure/averaging);
  }
  Vector<double> uvw(3); uvw(0)=u; uvw(1)=v; uvw(2)=w;
  msc_p->uvw().put(n,uvw);

  // use exposure time as weight
  Vector<float> Weight(npol); Weight=exposure;
  msc_p->weight().put(n,Weight); 
  //#  Vector<Float> weightSpectrum(nfreq); weightSpectrum=exposure;
  //#  msc_p->weightSpectrum().put(n,weightSpectrum);
  
  // Find the indices into the sysCal table for this row
  if (!gotSysCalId_p || ut!=lastUT_p || spWId_p!=lastSpWId_p) {
    lastUT_p=ut;
    lastSpWId_p=spWId_p;
    // we need to get the new syscal info
    // search backwards from last syscal row
    bool done=false;
    int nsc=atms_p.sysCal().nrow();
    //# os_p << LogIO::NORMAL << " Current number of syscal rows="<<nsc<<LogIO::POST;
    sysCalId_p.resize(nAnt_p); sysCalId_p=-1;
    // search backwards, as it should be a recent entry
    for (int i=nsc-1; (i>=0 && !done); i--) {
      if (nearAbs(msc_p->sysCal().time()(i),mjd0_p+ut,0.5) && 
          msc_p->sysCal().spectralWindowId()(i)==spWId_p) {
        int ant=msc_p->sysCal().antennaId()(i);
        if (ant>=0 && ant<nAnt_p) { //valid antenna
          sysCalId_p(ant)=i;
          done=(!(anyEQ(sysCalId_p,-1)));
        }
      }
    }
    if (!done && atca) {
      errCount_p++;
      if (errCount_p<3) os_p << LogIO::WARN <<"Warning: some syscal info is missing"<< LogIO::POST;
    }
  }
  // set a sysCalId in the main table to point to
  // the sysCal subtable row - missing points get a -1
  colSysCalIdAnt1.put(n,sysCalId_p(ant1));
  colSysCalIdAnt2.put(n,sysCalId_p(ant2));
  
  // Check for bad sampler stats now that we've found the syscal data
  if (!flagData && autoFlag_p && (!atlba && !cabb_p && samplerFlag(n))) {
    flagData=true; flagCount_p(SYSCAL)++;
  }
  flagCount_p(COUNT)++;
  if (flagData) flagCount_p(FLAG)++;
  msc_p->flagRow().put(n,flagData);
    

  // flags and data
  const int nCat = 3; // three initial categories
  // define the categories
  Vector<std::string> cat(nCat);
  cat(0)="FLAG_CMD";
  cat(1)="ORIGINAL"; 
  cat(2)="USER"; 
  msc_p->flagCategory().rwKeywordSet().define("CATEGORY",cat);

  // Gibbs reweighting
  if (nfreq == 33) {
    if (reweight_p) reweight();
  }

  // do birdie check here - reduce number of channels we will store
  // for 33 channel data (drop half the channels + edge) 
  double refFreq=doubles_.if_freq[if_no];
  double refChan=doubles_.if_ref[if_no]-1; // make zero based
  double chanSpac = doubles_.if_bw[if_no]/max(1,nfreq-1);
  int inversion=if_.if_invert[if_no];
  chanSpac*=inversion;
  int bchan = -1;
  int edge = 0;
  if (birdie_p && atca) {
    bchan = birdChan(refFreq/1.e9, (int)refChan, chanSpac/1.e9);
    if (nfreq == 33) {  // ATCA continuum mode - flag edge + every other channel
     edge = 3 + (bchan+1)%2;
     nfreq = (nfreq - 2*edge + 1)/2;
     chanSpac*=2;
     refChan = (refChan - edge)/2;
     bchan = (bchan -edge)/2;
    } 
  }
  bool band12mm = (refFreq>13.e9 && refFreq<28.e9);
  bool band3mm  = (refFreq>75.e9);
      
  Matrix<Complex> VIS(npol,nfreq);
  Cube<bool> flagCat(npol,nfreq,nCat,false);  
  Matrix<bool> flags= flagCat.xyPlane(1); // references flagCat's storage
  
  
  if (birdie_p) {
    if (bchan >= 0 && bchan < nfreq) {
      for (int i=0; i<npol; i++) {
        flags(i, bchan) = true;       
      }
    }
  }
    
  // Some corrections as specified by Bob Sault(2000/09/07):
  //Conjugate all data if the IF_INVERT switch is negative
  //Negate the XY and YX correlations (both real and imag parts) for all
  // except 12mm observations.
  //The xyphase measurement should also be multiplied by the IF_INVERT switch
  //sign. The xyphase measurement is the phase of a correlation. So to
  //correct the data with the xyphase measurement, you will want to multiply
  //by gains whose phase has the opposite sign to the measurements.
  //Note any Gibbs reweighting needs to be done before any xyphase correction
  //is done.

 
  // correct for inversion - conjugate data; skip birdie channels
  // resort pols
  for (int j=0; j<nfreq; j++) {
    int k = (edge>0 ? (2*j+edge) : j);
    for (int i=0; i<npol; i++) {
      int ipol = corrIndex_p(spWId_p,i);
      VIS(ipol,j)=Complex(vis[0+2*(i+k*npol)],inversion*vis[1+2*(i+k*npol)]);
    }
  }
  // Flag NaNs
  Matrix<bool> nanFlags = isNaN(real(VIS));
  nanFlags |= isNaN(imag(VIS));
  flags |= nanFlags;

  // Flag CABB birdies and RFI
  if (cabb_p) rfiFlag(flags);
    
  // correct for xy phase - multiply y correlation with opposite of xyphase
  int id1 = sysCalId_p(ant1);
  Complex gain1 = (id1!=-1 && !msc_p->sysCal().phaseDiffFlag()(id1) ?
                   exp(Complex(0,1)*msc_p->sysCal().phaseDiff()(id1)*inversion):
                   Complex(1,0));
  // negate xyphase for second antenna since the correlation product uses conjugate for ant2
  int id2 = sysCalId_p(ant2);
  Complex gain2 = (id2!=-1 && !msc_p->sysCal().phaseDiffFlag()(id2) ?
                   exp(-Complex(0,1)*msc_p->sysCal().phaseDiff()(id2)*inversion):
                   Complex(1,0));
  int polId = msc_p->dataDescription().polarizationId()(spWId_p);
  Vector<int> corrType = msc_p->polarization().corrType()(polId);
  // 3mm receiver on CA02 got valid xyphase on 18Oct2007
  if (noxycorr_p || (band3mm && mjd0_p<MJD18Oct2007)) { gain1=gain2=1; }
  if (band3mm && mjd0_p>=MJD18Oct2007) {
    if (ant1!=1) gain1 = 1;
    if (ant2!=1) gain2 = 1;
  }
  // "-" because XY and YX corr need to be negated, except for 12mm until 2004
  if (!band12mm || mjd0_p>MJD01Jul2004) { gain1=-gain1; gain2=-gain2;}
  for (int i=0; i<npol; i++) {
    switch (corrType(i)) {
    case Stokes::XX :
      break;
    case Stokes::XY : 
      {
        Vector<Complex> tmp(VIS.row(i));
        tmp*=gain2; 
      }
    break;
    case Stokes::YX :
      {
        Vector<Complex> tmp(VIS.row(i));
        tmp*=gain1;
      }
    break;
    case Stokes::YY :
      {
        Vector<Complex> tmp(VIS.row(i));
        tmp*=(gain1*gain2);
      }
    break;
    default:
      break;
    }
  }

  msc_p->data().put(n,VIS);
  // CASA wants all flags set if flagRow is set
  if (flagData) flags=flagData;
  msc_p->flag().put(n,flags);
  msc_p->flagCategory().put(n,flagCat);
  
  // now calculate the sigma for this row
  //
  Vector<double> chnbw;  
  msc_p->spectralWindow().resolution().get(spWId_p,chnbw);
  Vector<float> tsys1,tsys2;
  //#  os_p << LogIO::NORMAL << "Looking up syscal info at rows: "<<sysCalId_p(ant1)<<" and "<<
  //#  sysCalId_p(ant2)<< LogIO::POST;

  if (sysCalId_p(ant1)!=-1 && !msc_p->sysCal().tsysFlag()(sysCalId_p(ant1))) 
    msc_p->sysCal().tsys().get(sysCalId_p(ant1),tsys1);
  else { tsys1.resize(nAnt_p); tsys1=50.;}
  if (sysCalId_p(ant2)!=-1 && !msc_p->sysCal().tsysFlag()(sysCalId_p(ant2)))
    msc_p->sysCal().tsys().get(sysCalId_p(ant2),tsys2);
  else { tsys2.resize(nAnt_p); tsys2=50.;}
  Vector<float> sigma(npol); sigma=0.;
  Matrix<int> corrProduct(2,npol);
  msc_p->polarization().corrProduct().get(polId,corrProduct);

  // sigma=sqrt(Tx1*Tx2)/sqrt(chnbw*intTime)*JyPerK;
  float JyPerK=13.; // guess for ATCA dishes at 3-20cm
  float factor=sqrt(chnbw(0)*exposure)/JyPerK;
  for (int pol=0; pol<npol; pol++) {
    float tsysAv=tsys1(corrProduct(0,pol))*tsys2(corrProduct(1,pol));
    if (tsysAv>=0 && factor>0 ) sigma(pol)=sqrt(tsysAv)/factor;
  }
  msc_p->sigma().put(n,sigma);

  // determine shadowing & flag data with shadowed antennas
  if (shadow_p>0) shadow(n);
  
}

void ATCAFiller::rfiFlag(Matrix<bool> & flags) {
  // CABB birdies
  // 1 MHz mode
  const int nb1=11;
  static const int b1[nb1] = {640,256,768,1408,1280,1920,1792,1176,156,128,1152};
  // 64 MHz mode
  const int nb2=3;
  static const int b2[nb2] = {8,16,24};
  
  // Get details of spectrum
  int nfreq=if_.if_nfreq[if_no];
  double bw=doubles_.if_bw[if_no];
  int chn=0;
  // Flag birdies and edge channels
  if (bw>2.e9) {
    chn = nfreq*edge_p/200;
    if (nfreq==2049) {
      // CABB 2049 chan * 1 MHz continuum mode
      for (int i=0; i<nb1; i++) {
        flags.column(b1[i])=true;
      }
    } else if (nfreq==33) {
      // CABB 33 chan * 64 MHz continuum mode
      for (int i=0; i<nb2; i++) {
         flags.column(b2[i])=true;
      }
    }
  } else if (bw<1.e9 && nfreq>=2049) {
    // CABB zoom mode, 2049 or more channels (combined zooms)
    chn = 2049*edge_p/200;
  }  
  for (int i=0; i<chn; i++) flags.column(i)=true;
  for (int i=nfreq-chn; i<nfreq; i++) flags.column(i)=true;  
}

void ATCAFiller::fillFeedTable() {
  // At present there is always only a single feed per antenna (at any
  // given spectralwindow).
  int nAnt=atms_p.antenna().nrow();
  //  Int nSpW=atms_p.spectralWindow().nrow();
  // Only X and Y receptors available
  Vector<std::string> rec_type(2); rec_type(0)="X"; rec_type(1)="Y";
  Matrix<Complex> polResponse(2,2); 
  polResponse=0.; polResponse(0,0)=polResponse(1,1)=1.;
  Matrix<double> offset(2,2); offset=0.;
  Vector<double> position(3); position=0.;
  // X feed is at 45 degrees, Y at 135 degrees for all except 7mm
  Vector<double> receptorAngle(2); 
  receptorAngle(0)=45*C::degree;
  receptorAngle(1)=135*C::degree;
  // Single entry, so we use the first spectral window
  double f = msc_p->spectralWindow().refFrequency()(0);
  if (f>30e9 && f<50e9) receptorAngle+=90*C::degree;

  // fill the feed table
  int row=-1;
  // in principle we should have a separate entry for each SpectralWindow
  // but at present all this is 'dummy' filled
  //  for (Int spw=0; spw<nSpW; spw++) {
  for (int ant=0; ant<nAnt; ant++) {
    atms_p.feed().addRow(); row++;
    msc_p->feed().antennaId().put(row,ant);
    msc_p->feed().beamId().put(row,-1);
    msc_p->feed().feedId().put(row,0);
    msc_p->feed().interval().put(row,DBL_MAX);
    msc_p->feed().phasedFeedId().put(row,-1);
    msc_p->feed().spectralWindowId().put(row,-1);  //spw);
    msc_p->feed().time().put(row,0.);
    msc_p->feed().numReceptors().put(row,2);
    msc_p->feed().beamOffset().put(row,offset);
    msc_p->feed().polarizationType().put(row,rec_type);
    msc_p->feed().polResponse().put(row,polResponse);
    msc_p->feed().position().put(row,position);
    msc_p->feed().receptorAngle().put(row,receptorAngle);
  }
}
 
void ATCAFiller::fillObservationTable() 
{
  Vector<double> tim = msc_p->time().getColumn();
  Vector<int> obsid = msc_p->observationId().getColumn();
  int startInd;
  int endInd;

  int nObs=atms_p.observation().nrow();
  Vector<double> vt(2);
  for (int obs=0; obs<nObs; obs++) {
    // fill time range
    startInd = 0;
    endInd = atms_p.nrow()-1;
    for (unsigned int i=0; i<atms_p.nrow(); i++) {
      if (obsid(i) == obs) { startInd = i; break; }
    }
    for (unsigned int i=startInd; i<atms_p.nrow(); i++) {
      if (obsid(i) > obs) { endInd = i-1; break; }
    }
    vt(0) = tim(startInd);
    vt(1) = tim(endInd);
    msc_p->observation().timeRange().put(obs, vt);
    msc_p->observation().releaseDate().put(obs,vt(1)+18*30.5*86400);
    // telescope name
    msc_p->observation().telescopeName().put(obs, "ATCA");
  }
}

void ATCAFiller::flush()
{
  atms_p.flush();
  atms_p.antenna().flush();
  atms_p.dataDescription().flush();
  atms_p.feed().flush();
  atms_p.field().flush();
  atms_p.observation().flush();
  atms_p.history().flush();
  atms_p.pointing().flush();
  atms_p.polarization().flush();
  atms_p.source().flush();
  atms_p.spectralWindow().flush();
  atms_p.sysCal().flush();
  atms_p.weather().flush();
}

void ATCAFiller::unlock()
{
  atms_p.unlock();
  atms_p.antenna().unlock();
  atms_p.dataDescription().unlock();
  atms_p.feed().unlock();
  atms_p.field().unlock();
  atms_p.observation().unlock();
  atms_p.history().unlock();
  atms_p.pointing().unlock();
  atms_p.polarization().unlock();
  atms_p.source().unlock();
  atms_p.spectralWindow().unlock();
  atms_p.sysCal().unlock();
  atms_p.weather().unlock();
}

bool ATCAFiller::selected(int ifNum)
{
  bool select=true;
  //Check for rotten eggs
  if (if_.if_nfreq[ifNum]==0) 
    select=false;
  // check if we want this frequency 
  if (spws_p.nelements()>0 && spws_p(0)>=0 && !anyEQ(spws_p,ifNum)) {
    select=false;
  } else {
    // check if we want this frequency
    if (lowFreq_p>0 && (doubles_.if_freq[ifNum]-lowFreq_p)<0) 
      select=false;
    else {
      if (highFreq_p>0 && (highFreq_p-doubles_.if_freq[ifNum])<0) 
        select=false;
      else {
        // check if we want this bandwidth on the first IF
        if (bandWidth1_p>0 && 
        (bandWidth1_p != myround(doubles_.if_bw[ifNum]/1.e6))) 
          select=false;
        else {
          // check if we want this number of channels on the first IF
          if (numChan1_p>0 && numChan1_p != if_.if_nfreq[ifNum])
            select=false;
        }
      }
    }
  }
  return select;
}

void ATCAFiller::shadow(int row, bool last)
{
  // 1. collect together all rows with the same time
  // 2. determine which antennas are shadowed
  // 3. flag all baselines involving a shadowed antenna 

  if (last || msc_p->time()(row)!=prevTime_p) {
    // flag previous rows if needed
    if (nRowCache_p>0) {
      Vector<bool> flag(nAnt_p); flag=false;
      Vector<double> uvw;
      for (int i=0; i< nRowCache_p; i++) {
        int k=rowCache_p[i];
        // check for shadowing: projected baseline < shadow diameter
        uvw = msc_p->uvw()(k);
        double uvd2=uvw(0)*uvw(0)+uvw(1)*uvw(1);
        if (uvd2>0) {
          bool shadowed = (uvd2<shadow_p*shadow_p);
          if (shadowed) {
            // w term decides which antenna is being shadowed
            if (uvw(2)>0) {
              flag(msc_p->antenna2()(k))=true;
              //            cout << " Shadowed: antenna2="<<msc_p->antenna2()(k)<<" for row "
              //                 <<k<<" time="<< msc_p->timeMeas()(k) <<endl;
            } else {
              flag(msc_p->antenna1()(k))=true;
              //            cout << " Shadowed: antenna1="<<msc_p->antenna1()(k)<<" for row "
              //                 <<k<<" time="<<msc_p->timeMeas()(k) <<endl;
            }
          }
        }
      }
      // now flag rows with shadowed antennas
      for (int i=0; i< nRowCache_p; i++) {
        int k=rowCache_p[i];
        int ant1 = msc_p->antenna1()(k);
        int ant2 = msc_p->antenna2()(k);
        if (flag(ant1) || flag(ant2)) {
          flagCount_p(SHADOW)++;
          msc_p->flagRow().put(k,true);
        }
      }
    }
    // reinitialize
    if (!last) {
      nRowCache_p=0;
      prevTime_p=msc_p->time()(row);
    }
  }
  if (!last) {
    if (int(rowCache_p.nelements())<=nRowCache_p) {
      rowCache_p.resize(2*(nRowCache_p+1),true);
    }
    rowCache_p[nRowCache_p++]=row;
  }
}

bool ATCAFiller::samplerFlag(int row, double posNegTolerance, 
                             double zeroTolerance) {
  // check the sampler stats for the current row, return false if data needs to
  // be flagged

  const float posNegRef = 17.3;
  const float zeroRef =50.0;
  Vector<int> rows(2);
  rows(0) = colSysCalIdAnt1(row);
  rows(1) = colSysCalIdAnt2(row);
  bool flag = rows(0)<0 || rows(1)<0;
  for (int i=0; (!flag && i<2); i++) {
    Vector<float> neg = colSamplerStatsNeg(rows(i));
    Vector<float> pos = colSamplerStatsPos(rows(i));
    Vector<float> zero = colSamplerStatsZero(rows(i));
    flag |=(abs(neg(0)-posNegRef)>posNegTolerance) ||
           (abs(neg(1)-posNegRef)>posNegTolerance) ||
           (abs(pos(0)-posNegRef)>posNegTolerance) ||
           (abs(pos(1)-posNegRef)>posNegTolerance) ||
           (abs(zero(0)-zeroRef)>zeroTolerance) ||
           (abs(zero(1)-zeroRef)>zeroTolerance);
  }
  return flag;
}

Vector<double> ATCAFiller::opacities(Vector<double> fGHz, float tempK,float humi,float press,
                                     float height) {
  // use (former) ASAP/Miriad code to calculate zenith opacities at a range of frequencies
  // given the surface weather conditions
  
  ATAtmosphere atm = ATAtmosphere(tempK,press*100.,humi/100.);
  atm.setObservatoryElevation(height);
  return atm.zenithOpacities(fGHz*1e9);
}

} //# end casa namespace
