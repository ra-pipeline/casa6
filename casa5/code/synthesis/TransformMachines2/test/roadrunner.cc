//# roadrunner.cc: Driver for the AWProject class of FTMachines
//# Copyright (C) 2021
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This program is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by the Free
//# Software Foundation; either version 2 of the License, or (at your option)
//# any later version.
//#
//# This program is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
//# more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with this program; if not, write to the Free Software Foundation, Inc.,
//# 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$
#define ROADRUNNER_USE_HPG 1
//#undef ROADRUNNER_USE_MPI 

#include <measures/Measures/Stokes.h>
#include <coordinates/Coordinates/CoordinateSystem.h>
#include <coordinates/Coordinates/DirectionCoordinate.h>
#include <coordinates/Coordinates/SpectralCoordinate.h>
#include <coordinates/Coordinates/StokesCoordinate.h>
#include <coordinates/Coordinates/Projection.h>
#include <casa/Arrays/ArrayMath.h>
#include <images/Images/ImageInterface.h>
#include <images/Images/PagedImage.h>
#include <images/Images/TempImage.h>
#include <components/ComponentModels/ComponentList.h>
#include <components/ComponentModels/ComponentShape.h>
#include <components/ComponentModels/Flux.h>
#include <tables/TaQL/ExprNode.h>
#include <measures/Measures/MeasTable.h>
#include <ms/MSSel/MSSelection.h>
#include <synthesis/TransformMachines2/SimpleComponentFTMachine.h>
#include <msvis/MSVis/VisImagingWeight.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <casa/namespace.h>
#include <casa/OS/Directory.h>
#include <casa/Utilities/Regex.h>
#include <casa/Logging/LogFilter.h>
#include <synthesis/TransformMachines2/test/MakeMS.h>
#include <synthesis/TransformMachines/FTMachine.h>
#include <synthesis/TransformMachines2/FTMachine.h>
//#include <synthesis/TransformMachines2/AWProjectWBFTNew.h>
//#include <synthesis/TransformMachines2/AWConvFuncEPJones.h>
#include <synthesis/TransformMachines2/EVLAAperture.h>
#include <synthesis/TransformMachines2/AWVisResampler.h>
#include <synthesis/TransformMachines2/PointingOffsets.h>
#include <synthesis/TransformMachines2/VBStore.h>
#include <images/Images/ImageUtilities.h>
#include <images/Images/ImageOpener.h>
#include <images/Images/ImageSummary.h>
#include <casa/System/ProgressMeter.h>
#include <casa/OS/Timer.h>
#include <cl.h> // C++ized version
#include <clinteract.h>
#include <msvis/MSVis/ViFrequencySelection.h>

#ifdef ROADRUNNER_USE_HPG
# include <synthesis/TransformMachines2/AWVisResamplerHPG.h>
# include <synthesis/TransformMachines2/AWProjectWBFTNewHPG.h>
# include <hpg/hpg.hpp>
#endif
#ifdef ROADRUNNER_USE_MPI
# include <mpi.h>
#endif
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <chrono>

//#include <synthesis/TransformMachines2/HPGModelImage.h>

using namespace casa;
using namespace casacore;
using namespace casa::refim;
using namespace casacore;
using namespace casa::test;

#include <synthesis/TransformMachines2/test/rWeightor.cc>

void createAWPFTMachine(const String ftmName,
			const String modelImageName,
			CountedPtr<refim::FTMachine>& theFT, 
			const String& telescopeName,
			MPosition& observatoryLocation,
			const String cfCache= "testCF.cf",
			const Bool wbAWP= true,
			//------------------------------
			const Int wprojPlane=1,
			//const Float=1.0,
			const Bool useDoublePrec=true,
			//------------------------------
			const Bool aTermOn= true,
			const Bool psTermOn= false,
			const Bool mTermOn= false,
			const Bool doPointing= true,
			const Bool doPBCorr= true,
			const Bool conjBeams= true,
			Float pbLimit_l=1e-3,
			vector<float> posigdev = {300.0,300.0},
			const String imageNamePrefix=String(""),
			const Float computePAStep=360.0,
			const Float rotatePAStep=360.0,
			const Int cache=1000000000,
			const Int tile=16)
  
{
  LogIO os( LogOrigin("tAWPFTM","createAWPFTMachine",WHERE));
  
  if (wprojPlane<=1)
    {
      os << LogIO::NORMAL
	 << "You are using wprojplanes=1. Doing co-planar imaging (no w-projection needed)" 
	 << LogIO::POST;
      os << LogIO::NORMAL << "Performing WBA-Projection" << LogIO::POST; // Loglevel PROGRESS
    }
  else
    os << LogIO::NORMAL << "Performing WBAW-Projection" << LogIO::POST; // Loglevel PROGRESS
  // if((wprojPlane>1)&&(wprojPlane<64)) 
  //   {
  //     os << LogIO::WARN
  // 	 << "No. of w-planes set too low for W projection - recommend at least 128"
  // 	 << LogIO::POST;
  //   }
  
  // MSObservationColumns msoc(mss4vi_p[0].observation());
  // String telescopeName=msoc.telescopeName()(0);
  CountedPtr<refim::ConvolutionFunction> awConvFunc = AWProjectFT::makeCFObject(telescopeName, 
									 aTermOn,
									 psTermOn, true, mTermOn, wbAWP,
									 false);
   CountedPtr<refim::PointingOffsets> po = new refim::PointingOffsets();
   po->setOverSampling(awConvFunc->getOversampling());
   po->setDoPointing(doPointing);
   // awConvFunc->setPointingOffsets(po);
  //
  // Construct the appropriate re-sampler.
  //
  CountedPtr<refim::VisibilityResamplerBase> visResampler;
#ifdef ROADRUNNER_USE_HPG
  if (ftmName == "awphpg") visResampler = new refim::AWVisResamplerHPG(false);
  else visResampler = new refim::AWVisResampler();
#else // !ROADRUNNER_USE_HPG
  visResampler = new refim::AWVisResampler();
#endif // ROADRUNNER_USE_HPG
  visResampler->setModelImage(modelImageName);
  //
  // Construct and initialize the CF cache object.
  //
  CountedPtr<refim::CFCache> cfCacheObj;
  
  //
  // Finally construct the FTMachine with the CFCache, ConvFunc and
  // Re-sampler objects.  
  //
  theFT = new refim::AWProjectWBFTNewHPG(wprojPlane, cache/2, 
					 cfCacheObj, awConvFunc, 
					 visResampler,
					 /*true */doPointing, posigdev, doPBCorr, 
					 tile, computePAStep, pbLimit_l, true,conjBeams,
					 useDoublePrec);
  
  cfCacheObj = new refim::CFCache();
  cfCacheObj->setCacheDir(cfCache.data());
  cfCacheObj->setLazyFill(refim::SynthesisUtils::getenv("CFCache.LAZYFILL",1)==1);
  cfCacheObj->setWtImagePrefix(imageNamePrefix.c_str());
  cfCacheObj->initCache2();
  
  theFT->setCFCache(cfCacheObj);
  
  
  Quantity rotateOTF(rotatePAStep,"deg");
  static_cast<refim::AWProjectWBFTNewHPG &>(*theFT).setObservatoryLocation(observatoryLocation);
  static_cast<refim::AWProjectWBFTNewHPG &>(*theFT).setPAIncrement(Quantity(computePAStep,"deg"),rotateOTF);
  
  //  theIFT = new refim::AWProjectWBFTNew(static_cast<refim::AWProjectWBFTNew &>(*theFT));
  
  //// Send in Freq info.
  // os << "Sending frequency selection information " <<  mssFreqSel_p  <<  " to AWP FTM." << LogIO::POST;
  // theFT->setSpwFreqSelection( mssFreqSel_p );
  // theIFT->setSpwFreqSelection( mssFreqSel_p );
  
}

//
//-------------------------------------------------------------------------
//
#define RestartUI(Label)  {if(clIsInteractive()) {goto Label;}}
//#define RestartUI(Label)  {if(clIsInteractive()) {clRetry();goto Label;}}
//
void UI(Bool restart, int argc, char **argv, string& MSNBuf,
	string& imageName, string& modelImageName,string& sowImageExt,
	string& cmplxGridName, int& ImSize, int& nW,
	float& cellSize, string& stokes, string& refFreqStr,
	string& phaseCenter, string& weighting,
	string& rmode, float& robust,
	//	int& CFBuf,int& CFOverSampling, int& MSNChan,int& MSNInt,
	string& FTMName, string& CFCache, string& imagingMode,
	Bool& WBAwp,string& fieldStr, string& spwStr,
	string& uvDistStr,
	//float& refFreq, float& freqBW,
	Bool& doPointing, Bool& normalize,
	Bool& doPBCorr,
	Bool& conjBeams,
	Float& pbLimit,
	vector<float> &posigdev,
	Bool& doSPWDataIter,
	int& msInflationFactor)
{
  if (!restart)
    {
      BeginCL(argc,argv);
      clInteractive(0);
      //clCmdLineFirst(0);//In an interactive session, this is supposed
			//to keep the order of the keywords presented
			//the same as in the code.  But it does not!
			//The library always behaves like
			//clCmdLineFirst(1).
    }
  else
   clRetry();
  try
    {
      SMap watchPoints; VString exposedKeys;
      int i;
      MSNBuf="";//OutMSBuf=timeStr=baselineStr=uvdistStr=scanStr=arrayStr=polnStr=stateObsModeStr="";
      i=1;clgetSValp("ms", MSNBuf,i);  
      i=1;clgetSValp("imagename", imageName,i);  
      i=1;clgetSValp("modelimagename", modelImageName,i);  
      i=1;clgetSValp("sowimageext", sowImageExt,i);  
      i=1;clgetSValp("complexgrid", cmplxGridName,i);  

      i=1;clgetIValp("imsize", ImSize,i);  
      i=1;clgetFValp("cellsize", cellSize,i);  
      i=1;clgetSValp("stokes", stokes,i);  clSetOptions("stokes",{"I","IV"});
      i=1;clgetSValp("reffreq", refFreqStr,i);  
      i=1;clgetSValp("phasecenter", phaseCenter,i);  

      InitMap(watchPoints,exposedKeys);
      exposedKeys.push_back("rmode");
      exposedKeys.push_back("robust");
      watchPoints["briggs"]=exposedKeys;

      //Add watchpoints for exposing rmode and robust parameters when weight=briggs
      i=1;clgetSValp("weighting", weighting, i ,watchPoints);
      clSetOptions("weighting",{"natural","uniform","briggs"});

      i=1;clgetSValp("rmode", rmode,i);  
      i=1;clgetFValp("robust", robust,i);  
      

      // i=1;clgetIValp("cfbuf", CFBuf,i);  
      // i=1;clgetIValp("oversampling", CFOverSampling,i);  
      // i=1;clgetIValp("nchan", MSNChan,i);  
      // i=1;clgetIValp("nint", MSNInt,i);  
      i=1;clgetIValp("wplanes", nW,i);  
#ifdef ROADRUNNER_USE_HPG
      i=1;clgetSValp("ftm", FTMName,i); clSetOptions("ftm",{"awphpg","awproject"});
#else // !ROADRUNNER_USE_HPG
      i=1;clgetSValp("ftm", FTMName,i); clSetOptions("ftm",{"awproject"});
#endif // ROADRUNNER_USE_HPG
      i=1;clgetSValp("cfcache", CFCache,i);
      i=1;clgetSValp("mode", imagingMode,i); clSetOptions("mode",{"weight","psf","residual"});
      i=1;clgetBValp("wbawp", WBAwp,i); 
      i=1;clgetSValp("field", fieldStr,i);
      i=1;clgetSValp("spw", spwStr,i);
      i=1;clgetSValp("uvdist", uvDistStr,i);
      i=1;clgetBValp("pbcor", doPBCorr,i);
      i=1;clgetBValp("conjbeams", conjBeams,i);
      i=1;clgetFValp("pblimit", pbLimit,i);
#ifdef ROADRUNNER_SUPPORT_MS_INFLATION
      i=1;clgetIValp("msinflation", msInflationFactor,i);
#else // !ROADRUNNER_SUPPORT_MS_INFLATION
      msInflationFactor = 1;
#endif // ROADRUNNER_SUPPORT_MS_INFLATION
      InitMap(watchPoints,exposedKeys);
      exposedKeys.push_back("pointingoffsetsigdev");
      watchPoints["1"]=exposedKeys;


      i=1;clgetBValp("dopointing", doPointing,i,watchPoints);
      i=2;clgetNFValp("pointingoffsetsigdev", posigdev,i);

      i=1;dbgclgetBValp("normalize",normalize,i);
      i=1;dbgclgetBValp("spwdataiter",doSPWDataIter,i);
      EndCL();
    }
  catch (clError& x)
    {
      x << x << endl;
      clRetry();
    }
}

bool mdFromString(casacore::MDirection &theDir, const casacore::String &in)
{
   bool rstat(false);
   String tmpA, tmpB, tmpC;
   std::istringstream iss(in);
   iss >> tmpA >> tmpB >> tmpC;
   casacore::Quantity tmpQA;
   casacore::Quantity tmpQB;
   casacore::Quantity::read(tmpQA, tmpA);
   casacore::Quantity::read(tmpQB, tmpB);
   if(tmpC.length() > 0){
      MDirection::Types theRF;
      MDirection::getType(theRF, tmpC);
      theDir = MDirection (tmpQA, tmpQB, theRF);
      rstat = true;
   } else {
      theDir = MDirection (tmpQA, tmpQB);
      rstat = true;
   }
   return rstat;
}

std::map<casacore::Int, std::map<casacore::Int, casacore::Vector<casacore::Int> > > makeTheChanSelMap(MSSelection& mss)
{
  Matrix<Int> mssChanSel = mss.getChanList();
  IPosition mssChanSelShape=mssChanSel.shape();

  std::map<casacore::Int, std::map<casacore::Int, casacore::Vector<casacore::Int> > > chanselKurfuffel;
  std::map<casacore::Int, casacore::Vector<casacore::Int> > channelsPerSpw;
  for(int i=0;i<mssChanSelShape[0];i++)
    {
      Vector<Int> channels(2,-1);
      int spw=mssChanSel(i,0);
      channels[0]=mssChanSel(i,2)-mssChanSel(i,1)+1;//mssChanSel(i,1);
      channels[1]=mssChanSel(i,1);//mssChanSel(i,2);
      channelsPerSpw[spw]=channels;
      //      cerr << "SPW:CHAN " << spw << " " << channels << endl;
    }
  chanselKurfuffel[0]=channelsPerSpw;
  return chanselKurfuffel;
}
PagedImage<Complex> makeEmptySkyImage(VisibilityIterator2& vi2,
				      const MeasurementSet& selectedMS,
				      MSSelection& msSelection,
				      const String& imageName, const String& startModelImageName,
				      const Vector<Int>& imSize, const float& cellSize,
				      const String& phaseCenter, const String& stokes,
				      const String& refFreq,
				      const String& mode)
{
  Vector<Quantity> qCellSize(2);
  for (int i=0;i<2;i++)
    {
      String qUnit("arcsec");
      qCellSize[i]=Quantity(cellSize, qUnit);
    }

  int imStokes=1;
  if (stokes=="I") imStokes=1;
  else if (stokes=="IV") imStokes=2;
  else if (stokes=="IQUV") imStokes=4;

  int imNChan=1;
  if (mode=="mfs") imNChan=1;
  // else if (mode=="pseudo") {}
  // else if (mode=="spectral") {imnchan=datanchan[0];imstart=datastart[0];imstep=datastep[0];}
  
  MDirection mphaseCenter;
  mdFromString(mphaseCenter, phaseCenter);

  SynthesisParamsGrid gridParams;
  SynthesisParamsImage imageParams;
  imageParams.imageName=imageName;
  imageParams.startModel=startModelImageName;
  imageParams.imsize=imSize;
  imageParams.cellsize=qCellSize;
  imageParams.phaseCenter = mphaseCenter;
  imageParams.stokes=stokes;
  imageParams.mode=mode;
  imageParams.frame=String("LSRK");
  imageParams.veltype=String("radio");

  //
  // There are two items related to ref. freq. "reffreq" (a String) and "refFreq" (a Quantity).
  // Set them both.
  //
  if (refFreq != "")
    {
      imageParams.reffreq=refFreq;
     
      std::istringstream iss(refFreq);
      Double ff;
      iss >> ff;
      //      cerr << "Ref. freq. = " << ff << endl;
      imageParams.refFreq=Quantity(ff,"GHz");
    }
  
  casacore::Block<const casacore::MeasurementSet *> msList(1); msList[0]=&selectedMS;
  CoordinateSystem csys = imageParams.buildCoordinateSystem(vi2,makeTheChanSelMap(msSelection),msList);
  IPosition imshape(4,imSize(0),imSize(1),imStokes,imNChan);
  return PagedImage<Complex>(imshape, csys, imageParams.imageName);
}
//
//-------------------------------------------------------------------------
//
std::tuple<Vector<Int>, Vector<Int> > loadMS(const String& msname,
					     const String& spwStr,
					     const String& fieldStr,
					     const String& uvDistStr,
					     MeasurementSet& thems,
					     MeasurementSet& selectedMS,
					     MSSelection& msSelection)
{
  //MeasurementSet thems;
  if (Table::isReadable(msname))
    thems=MeasurementSet(msname, Table::Update);
  else
    throw(AipsError(msname+" does exist or not readable"));
  //
  //-------------------------------------------------------------------
  //
  msSelection.setSpwExpr(spwStr);
  //msSelection.setAntennaExpr(antStr);
  msSelection.setFieldExpr(fieldStr);
  msSelection.setUvDistExpr(uvDistStr);
  selectedMS = MeasurementSet(thems);
  Vector<int> spwid, fieldid;
  TableExprNode exprNode=msSelection.toTableExprNode(&thems);
  if (!exprNode.isNull())
    {
      selectedMS = MS(thems(exprNode));
      // TODO: should the following statements be moved outside this
      // block?
      spwid=msSelection.getSpwList();
      fieldid=msSelection.getFieldList();
    }
  return std::tuple<Vector<Int>, Vector<Int> >{spwid, fieldid};
}
//
//-------------------------------------------------------------------------
//
std::string remove_extension(const std::string& path) {
    if (path == "." || path == "..")
        return path;

    size_t pos = path.find_last_of("\\/.");
    if (pos != std::string::npos && path[pos] == '.')
        return path.substr(0, pos);

    return path;
}
//
//-------------------------------------------------------------------------
//
//
//-------------------------------------------------------------------------
//

#define UI_MAX_STRING_LEN 48
#define UI_MAX_PATH_LEN 1024

struct UIParams {
  char MSNBuf[UI_MAX_PATH_LEN];
  char cfCache[UI_MAX_PATH_LEN];
  char imageName[UI_MAX_PATH_LEN];
  char modelImageName[UI_MAX_PATH_LEN];
  char cmplxGridName[UI_MAX_PATH_LEN];

  char ftmName[UI_MAX_STRING_LEN];
  char fieldStr[UI_MAX_STRING_LEN];
  char spwStr[UI_MAX_STRING_LEN];
  char uvDistStr[UI_MAX_STRING_LEN];
  char phaseCenter[UI_MAX_STRING_LEN];
  char stokes[UI_MAX_STRING_LEN];
  char refFreqStr[UI_MAX_STRING_LEN];
  char weighting[UI_MAX_STRING_LEN];
  char rmode[UI_MAX_STRING_LEN];
  char sowImageExt[UI_MAX_STRING_LEN];
  char imagingMode[UI_MAX_STRING_LEN];

  int NX;
  int nW;
  int nInt;
  int nchan;
  int msInflationFactor;

  bool WBAwp;
  bool restartUI;
  bool doPointing;
  bool normalize;
  bool doPBCorr;
  bool conjBeams;
  bool doQuit;
  bool doSPWDataIter;

  float robust;
  float cellSize;
  float pbLimit;
  float posigdev[2];

  UIParams() {}

  UIParams(
    string _MSNBuf,
    string _ftmName,
    string _cfCache,
    string _fieldStr,
    string _spwStr,
    string _uvDistStr,
    string _imageName,
    string _modelImageName,
    string _cmplxGridName,
    string _phaseCenter,
    string _stokes,
    string _refFreqStr,
    string _weighting,
    string _rmode,
    float _robust,
    string _sowImageExt,
    string _imagingMode,
    float _cellSize,
    int _NX,
    int _nW,
    int _nInt,
    int _nchan,
    Bool _WBAwp,
    Bool _restartUI,
    Bool _doPointing,
    Bool _normalize,
    Bool _doPBCorr,
    Bool _conjBeams,
    Float _pbLimit,
    vector<float> _posigdev,
    Bool _doSPWDataIter,
    int _msInflationFactor)
  : robust(_robust)
  , cellSize(_cellSize)
  , NX(_NX)
  , nW(_nW)
  , nInt(_nInt)
  , nchan(_nchan)
  , WBAwp(_WBAwp)
  , restartUI(_restartUI)
  , doPointing(_doPointing)
  , normalize(_normalize)
  , doPBCorr(_doPBCorr)
  , conjBeams(_conjBeams)
  , doQuit(false)
  , pbLimit(_pbLimit)
  , doSPWDataIter(_doSPWDataIter)
  , msInflationFactor(_msInflationFactor) {

#define CPY_STR(d, s) do {                      \
      strncpy(d, s.c_str(), sizeof(d));         \
      d[sizeof(d) - 1] = '\0';                  \
    } while(0)
    CPY_STR(MSNBuf, _MSNBuf);
    CPY_STR(ftmName, _ftmName);
    CPY_STR(cfCache, _cfCache);
    CPY_STR(fieldStr, _fieldStr);
    CPY_STR(spwStr, _spwStr);
    CPY_STR(uvDistStr, _uvDistStr);
    CPY_STR(imageName, _imageName);
    CPY_STR(modelImageName, _modelImageName);
    CPY_STR(cmplxGridName, _cmplxGridName);
    CPY_STR(phaseCenter, _phaseCenter);
    CPY_STR(stokes, _stokes);
    CPY_STR(refFreqStr, _refFreqStr);
    CPY_STR(weighting, _weighting);
    CPY_STR(rmode, _rmode);
    CPY_STR(sowImageExt, _sowImageExt);
    CPY_STR(imagingMode, _imagingMode);
#undef CPY_STR
    posigdev[0] = _posigdev[0];
    posigdev[1] = _posigdev[1];
  };

  void
  unpack(
    string& _MSNBuf,
    string& _ftmName,
    string& _cfCache,
    string& _fieldStr,
    string& _spwStr,
    string& _uvDistStr,
    string& _imageName,
    string& _modelImageName,
    string& _cmplxGridName,
    string& _phaseCenter,
    string& _stokes,
    string& _refFreqStr,
    string& _weighting,
    string& _rmode,
    float& _robust,
    string& _sowImageExt,
    string& _imagingMode,
    float& _cellSize,
    int& _NX,
    int& _nW,
    int& _nInt,
    int& _nchan,
    Bool& _WBAwp,
    Bool& _restartUI,
    Bool& _doPointing,
    Bool& _normalize,
    Bool& _doPBCorr,
    Bool& _conjBeams,
    Float& _pbLimit,
    vector<float>& _posigdev,
    Bool& _doSPWDataIter,
    int& _msInflationFactor) {

    _MSNBuf = string(MSNBuf);
    _ftmName = string(ftmName);
    _cfCache = string(cfCache);
    _fieldStr = string(fieldStr);
    _spwStr = string(spwStr);
    _uvDistStr = string(uvDistStr);
    _imageName = string(imageName);
    _modelImageName = string(modelImageName);
    _cmplxGridName = string(cmplxGridName);
    _phaseCenter = string(phaseCenter);
    _stokes = string(stokes);
    _refFreqStr = string(refFreqStr);
    _weighting = string(weighting);
    _rmode = string(rmode);
    _sowImageExt = string(sowImageExt);
    _imagingMode = string(imagingMode);
    _robust = robust;
    _cellSize = cellSize;
    _NX = NX;
    _nW = nW;
    _nInt = nInt;
    _nchan = nchan;
    _WBAwp = WBAwp;
    _restartUI = restartUI;
    _doPointing = doPointing;
    _normalize = normalize;
    _doPBCorr = doPBCorr;
    _conjBeams = conjBeams;
    _pbLimit = pbLimit;
    _posigdev.resize(2);
    _posigdev[0] = posigdev[0];
    _posigdev[1] = posigdev[1];
    _doSPWDataIter = doSPWDataIter;
    _msInflationFactor = msInflationFactor;
  }

#ifdef ROADRUNNER_USE_MPI
  static MPI_Datatype datatype;
  static MPI_Datatype compute_datatype()
    {
      int blocklengths[4] =
        {
          5 * UI_MAX_PATH_LEN + 11 * UI_MAX_STRING_LEN, // chars
          5, // ints
          8, // bools
          5  // floats
        };
      MPI_Aint displacements[4] =
        {
          0,
          offsetof(UIParams, NX),
          offsetof(UIParams, WBAwp),
          offsetof(UIParams, robust)
        };
      MPI_Datatype types[4] =
        {
          MPI_CHAR,
          MPI_INT,
          MPI_C_BOOL,
          MPI_FLOAT
        };
      MPI_Datatype result;
      MPI_Type_create_struct(4, blocklengths, displacements, types, &result);
      return result;
    }
#else
  static int datatype;
  static int compute_datatype()
    {
      return 0;
    }
#endif

};

#ifdef ROADRUNNER_USE_MPI
MPI_Datatype UIParams::datatype;

void mpi_init(int* argc, char*** argv)
{
  const int req = MPI_THREAD_FUNNELED;
  int prov = -1;
  MPI_Init_thread(argc, argv, req, &prov);
  if (prov < req)
    {
      std::cerr << "Available MPI thread level ("
                << prov
                << ") is lower than required level ("
                << req
                << ")"
                << std::endl;
      exit(1);
  }
}

void mpi_finalize()
{
  MPI_Finalize();
}

int mpi_comm_size(MPI_Comm comm, int* size)
{
  return MPI_Comm_size(comm, size);
}

int mpi_comm_rank(MPI_Comm comm, int* rank)
{
  return MPI_Comm_rank(comm, rank);
}

int mpi_barrier(MPI_Comm comm)
{
  return MPI_Barrier(comm);
}

int mpi_bcast(
  void *buffer, int count, MPI_Datatype datatype, int root,
  MPI_Comm comm)
{
  return MPI_Bcast(buffer, count, datatype, root, comm);
}

int mpi_reduce(
  const void* sendbuf, void* recvbuf, int count,
  MPI_Datatype datatype, MPI_Op op, int root, MPI_Comm comm)
{
  return MPI_Reduce(sendbuf, recvbuf, count, datatype, op, root, comm);
}

int mpi_type_commit(MPI_Datatype* dt)
{
  return MPI_Type_commit(dt);
}

int mpi_type_free(MPI_Datatype* dt)
{
  return MPI_Type_free(dt);
}

#ifdef ROADRUNNER_USE_HPG
template <typename T>
struct mpi_datatype {
  static MPI_Datatype constexpr value = MPI_DATATYPE_NULL;
};
template <>
struct mpi_datatype<std::complex<double>> {
  static MPI_Datatype constexpr value = MPI_C_DOUBLE_COMPLEX;
};
template <>
struct mpi_datatype<std::complex<float>> {
  static MPI_Datatype constexpr value = MPI_C_COMPLEX;
};
template <>
struct mpi_datatype<double> {
  static MPI_Datatype constexpr value = MPI_DOUBLE;
};
template <>
struct mpi_datatype<float> {
  static MPI_Datatype constexpr value = MPI_FLOAT;
};

constexpr MPI_Datatype gridValueDatatype =
  mpi_datatype<hpg::GridValueArray::value_type>::value;
constexpr MPI_Datatype gridWeightDatatype =
  mpi_datatype<hpg::GridWeightArray::value_type>::value;
#else // !ROADRUNNER_USE_HPG
// TODO: can this be determined from a CASA data type definition?
constexpr MPI_Datatype gridValueDatatype = MPI_C_DOUBLE_COMPLEX;
constexpr MPI_Datatype gridWeightDatatype = MPI_DOUBLE;
#endif // ROADRUNNER_USE_HPG

#else // !ROADRUNNER_USE_MPI
int UIParams::datatype;

void mpi_init(int*, char***)
{
  // no-op
}

void mpi_finalize()
{
  // no-op
}

int mpi_comm_size(int, int* size)
{
  *size = 1;
  return 0;
}

int mpi_comm_rank(int, int* rank)
{
  *rank = 0;
  return 0;
}

int mpi_barrier(int)
{
  // no-op
  return 0;
}

int mpi_bcast(void *, int, int, int, int)
{
  // no-op
  return 0;
}

int mpi_reduce(const void*, void*, size_t, int, int, int, int)
{
  // no-op
  return 0;
}

int mpi_type_commit(int*)
{
  // no-op
  return 0;
}

int mpi_type_free(int*)
{
  // no-op
  return 0;
}

#define MPI_COMM_WORLD 0
#define MPI_IN_PLACE nullptr
#define MPI_SUM 0
#define MPI_UNSIGNED_LONG 0
int const gridValueDatatype = 0;
int const gridWeightDatatype = 0;

#endif // ROADRUNNER_USE_MPI

#ifdef ROADRUNNER_USE_HPG
bool hpg_initialize()
{
  return hpg::initialize();
}
void hpg_finalize()
{
  hpg::finalize();
}
#else // !ROADRUNNER_USE_HPG
bool hpg_initialize()
{
  return true;
}
void hpg_finalize()
{
  // no-op
}
#endif // ROADRUNNER_USE_HPG

// we need a global variable to know whether the call to UI() on the
// root rank has returned normally or called exit(), because an exit()
// leaves a broadcast pending
bool bcastQuitOnExit;
std::chrono::time_point<std::chrono::steady_clock> startTime;

void tpl_initialize(int* argc, char*** argv)
{
  mpi_init(argc, argv);
  mpi_barrier(MPI_COMM_WORLD);
  startTime = std::chrono::steady_clock::now();
  hpg_initialize();
  UIParams::datatype = UIParams::compute_datatype();
  mpi_type_commit(&UIParams::datatype);
}

void tpl_finalize()
{
  if (bcastQuitOnExit) {
    UIParams params;
    params.doQuit = true;
    mpi_bcast(&params, 1, UIParams::datatype, 0, MPI_COMM_WORLD);
  }
  mpi_type_free(&UIParams::datatype);
  hpg_finalize();
  mpi_barrier(MPI_COMM_WORLD);
  auto endTime = std::chrono::steady_clock::now();
  std::chrono::duration<double> runtime = endTime - startTime;
  int rank;
  mpi_comm_rank(MPI_COMM_WORLD, &rank);
  mpi_finalize();
  if (rank == 0)
    std::cout << "roadrunner runtime: " << runtime.count()
              << " sec" << std::endl;
}

#ifdef ROADRUNNER_USE_HPG
static const char* defaultFtmName = "awphpg";
#else // !ROADRUNNER_USE_HPG
static const char* defaultFtmName = "awproject";
#endif // ROADRUNNER_USE_HPG

Int main(int argc, char **argv)
{
  //
  // -------------------------------------- Just the UI -------------------------------------------------------------------
  //
  string MSNBuf,ftmName=defaultFtmName,cfCache, fieldStr="", spwStr="*", uvDistStr="",
    imageName, modelImageName,cmplxGridName="",phaseCenter, stokes="I",
    refFreqStr="3.0e9", weighting="natural", sowImageExt,
    imagingMode="residual",rmode="none";

  float cellSize;//refFreq=3e09, freqBW=3e9;
  float robust=0.0;
  int NX, nW=1;//cfBufferSize=512, cfOversampling=20, nW=1;
  Bool WBAwp=true;
  Bool restartUI=false;
  Bool doPointing=false;
  Bool normalize=false;
  Bool doPBCorr= true;
  Bool conjBeams= true;
  Float pbLimit=1e-3;
  Bool doSPWDataIter=false;
  vector<float> posigdev = {300.0,300.0};
  int msInflationFactor=1;

  int rank;
  int numRanks;
  mpi_comm_size(MPI_COMM_WORLD, &numRanks);
  mpi_comm_rank(MPI_COMM_WORLD, &rank);
  bool const isRoot = rank == 0;

  // get UI parameter: load on root, then broadcast
  UIParams params;
  int nIntDummy=0, nchanDummy=0; // SB NOTE: Ultimately delete these.  They aren't used any more.
  if (isRoot)
    {
      // because UI may call std::exit on root, while other ranks go
      // straight to mpi_bcast, we track whether parameter processing
      // completed normally through a global variable, which is used
      // in tpl_finalize() (an exit handler) to complete the bcast if
      // needed
      bcastQuitOnExit= true;
      UI(restartUI, argc, argv, MSNBuf,imageName, modelImageName,
         sowImageExt, cmplxGridName, NX, nW, cellSize,
         stokes, refFreqStr, phaseCenter, weighting, rmode, robust,
         ftmName,cfCache, imagingMode, WBAwp,fieldStr,spwStr,uvDistStr,
         doPointing,normalize,doPBCorr, conjBeams, pbLimit, posigdev,
         doSPWDataIter,msInflationFactor);
      set_terminate(NULL);
      // do some input parameter checking now; return on error before
      // bcastQuitOnExit is set to false ensures bcast completion in
      // that cast
      if (phaseCenter == "")
        {
          cerr << "The phasecenter parameter needs to be set" << endl;
          return 1;
        }
      if (refFreqStr == "")
        {
          cerr << "The reffreq parameter needs to be set" << endl;
          return 1;
        }
      if (NX <= 0)
        {
          cerr << "The imsize parameter needs to be set to a positive finite value" << endl;
          return 1;
        }
      if (cellSize <= 0)
        {
          cerr << "The cellsize parameter needs to be set to a positive finite value" << endl;
          return 1;
        }
      if (numRanks % msInflationFactor != 0)
        {
          cerr << "MS inflation factor must divide number of ranks" << endl;
          return 1;
        }

      UIParams rootParams(
          MSNBuf, ftmName, cfCache, fieldStr, spwStr, uvDistStr,
          imageName, modelImageName, cmplxGridName, phaseCenter, stokes,
          refFreqStr, weighting, rmode, robust, sowImageExt, imagingMode,
          cellSize, NX, nW, nIntDummy, nchanDummy, WBAwp, restartUI, doPointing,
          normalize, doPBCorr, conjBeams, pbLimit, posigdev,
          doSPWDataIter, msInflationFactor);
      params = rootParams;
    }

  tpl_initialize(&argc, &argv);
  std::atexit(tpl_finalize);

  bcastQuitOnExit = false;
  // broadcast params
  mpi_bcast(&params, 1, UIParams::datatype, 0, MPI_COMM_WORLD);
  if (params.doQuit) // quit when root has told us to quit
    return 0;
  params.unpack(
    MSNBuf, ftmName, cfCache, fieldStr, spwStr, uvDistStr,
    imageName, modelImageName, cmplxGridName, phaseCenter, stokes,
    refFreqStr, weighting, rmode, robust, sowImageExt, imagingMode,
    cellSize, NX, nW, nIntDummy, nchanDummy, WBAwp, restartUI, doPointing,
    normalize, doPBCorr, conjBeams, pbLimit, posigdev,
    doSPWDataIter, msInflationFactor);
  bool const doSow = sowImageExt != "";
  // to prevent using the same image name by all ranks, we insert
  // substrings into the given image name that encode the rank number
  // on all ranks but the root
  string imageNamePrefix =
    imageName.substr(0, imageName.find_last_of("."));
  if (!isRoot)
    {
      string imageNameSuffix =
        imageName.substr(imageName.find_last_of("."));
      imageName =
        imageNamePrefix + "." + std::to_string(rank) + imageNameSuffix;
    }

  //
  // -------------------------------------- End of UI -------------------------------------------------------------------
  //

  int result = 0;
  Timer timer;
  double griddingTime=0;

  // NB: No exception handling is intentional (for now). It's better
  // to have the program crash than hang due to uncompleted collective
  // MPI calls. Exception handling could be re-introduced, but only
  // with careful consideration of all MPI function call sequences.
  unsigned const ranksPerMS = numRanks / msInflationFactor;

  {
    Directory dirObj(modelImageName);
    if ((modelImageName!="") && ((!dirObj.exists()) || (!dirObj.isReadable())))
      {
        std::string msg;
        msg="Model image \""+modelImageName + "\" not found.";
        throw(AipsError(msg));
      }
  }

  //-------------------------------------------------------------------
  // Load the selected MS.  The original ms (thems), the selected
  // MS and the MSSelection objects are modified.  The selected
  // list of SPW and FIELD IDs are returned as a std::tuple.
  //
  MSSelection msSelection;
  MS theMS, selectedMS;
  //	String msname=MSNBuf;
  Vector<int> spwid, fieldid;
  LogFilter filter(isRoot ? LogMessage::NORMAL : LogMessage::WARN);
  LogSink::globalSink().filter(filter);
  LogIO log_l(LogOrigin("roadrunner","main"));
  log_l << "Opening the MS (\"" << MSNBuf << "\"), applying data selection, "
        << "setting up data iterators...all that boring stuff."
        << LogIO::POST;
  auto lists = loadMS(MSNBuf,
                      spwStr,
                      fieldStr,
                      uvDistStr,
                      theMS,
                      selectedMS,
                      msSelection);
  spwid=std::get<0>(lists);
  fieldid=std::get<1>(lists);

  if (WBAwp && (spwid.nelements() > 1) && (nW > 1)) // AW-Projection.
    doSPWDataIter=true;  // FIXME: Allow user to override the decision

  log_l << "No. of rows selected: " << msInflationFactor * selectedMS.nrow() << LogIO::POST;
  MS subMS;
  if (ranksPerMS > 1)
    {
      size_t const idx = rank % ranksPerMS;
      size_t const nRow = selectedMS.nrow();
      size_t const minRowPerRank = nRow / ranksPerMS;
      size_t const rem = nRow % ranksPerMS;
      size_t const offset = idx * minRowPerRank + std::min(idx, rem);
      size_t const maxRow = minRowPerRank + ((idx < rem) ? 1 : 0);
      subMS = selectedMS(TableExprNode(), maxRow, offset);
    }
  else
    {
      subMS = selectedMS;
    }

  //
  //-------------------------------------------------------------------
  //

  //-------------------------------------------------------------------
  // Set up the data iterator
  //
  float timeSpan=10.0;
  Block<Int> sortCols;
  if (doSPWDataIter)
    {
      sortCols.resize(4);
      sortCols[0]=MS::ARRAY_ID;
      sortCols[1]=MS::DATA_DESC_ID; // Proxy for SPW (in most MEse anyway!)
      sortCols[2]=MS::FIELD_ID;
      sortCols[3]=MS::TIME;
      timeSpan=100000.0;
    }
  vi::VisibilityIterator2 vi2(subMS,vi::SortColumns(sortCols),true,0,timeSpan);
  {
    Matrix<Double> freqSelection= msSelection.getChanFreqList(NULL,true);
    //      vi2.setInterval(50.0);
    VisImagingWeight viw(weighting);
    vi2.useImagingWeight(viw);
    FrequencySelectionUsingFrame fsel(MFrequency::Types::LSRK);
    for(unsigned i=0;i<freqSelection.shape()(0); i++)
      fsel.add(freqSelection(i,0), freqSelection(i,1), freqSelection(i,2));
    vi2.setFrequencySelection (fsel);
  }
  vi::VisBuffer2 *vb=vi2.getVisBuffer();

  //
  //-------------------------------------------------------------------
  // Make the empty grid with the sky image coordinates
  //
  Vector<Int> imSize(2,NX);
  String mode="mfs", startModelImageName="";

  // String gridName="cgrid.tmp";
  // if (cmplxGridName != "") gridName=cmplxGridName;

  // casacore::MDirection pc;
  // Int pcField = casa::refim::getPhaseCenter(selectedMS,pc);
  // std::ostringstream oss;
  // pc.print(oss);
  //      cerr << "PC = " << oss << endl;

  PagedImage<Complex> cgrid=makeEmptySkyImage(vi2, selectedMS, msSelection,
                                              cmplxGridName, startModelImageName,
                                              imSize, cellSize, phaseCenter,
                                              stokes, refFreqStr, mode);
  PagedImage<Float> skyImage(cgrid.shape(),cgrid.coordinates(), imageName);
  if (cmplxGridName=="")
    cgrid.table().markForDelete();

  weightor(vi2,
           cgrid.coordinates(), // CSys of the sky image
           cgrid.shape(),       // X-Y shape of the sky image
           weighting,
           rmode,
           casacore::Quantity(0.0, "Jy"),  // noise
           robust);

  // remove all images except the reduced one on the root rank
  if (!isRoot)
    skyImage.table().markForDelete();

  StokesImageUtil::From(cgrid, skyImage);
  if(vb->polarizationFrame()==MSIter::Linear) StokesImageUtil::changeCStokesRep(cgrid,StokesImageUtil::LINEAR);
  else StokesImageUtil::changeCStokesRep(cgrid, StokesImageUtil::CIRCULAR);

  //-------------------------------------------------------------------
  // Create the AWP FTMachine.  The AWProjectionFT is construed
  // with the re-sampler depending on the ftmName (AWVisResampler
  // for ftmName='awproject' or AWVisResamplerHPG for
  // ftmName='awphpg')
  //
  CountedPtr<refim::FTMachine> ftm;
  //FTMachine * ftm=nullptr;
  MPosition loc;
  MeasTable::Observatory(loc, MSColumns(subMS).observation().telescopeName()(0));
  Bool useDoublePrec=true, aTermOn=true, psTermOn=false, mTermOn=false, doPSF=false;

  createAWPFTMachine(ftmName, modelImageName, ftm,
                     String("EVLA"),
                     loc, cfCache,
                     //cfBufferSize, cfOversampling,
                     WBAwp,nW,
                     useDoublePrec,
                     aTermOn,
                     psTermOn,
                     mTermOn,
                     doPointing,
                     doPBCorr,
                     conjBeams,
                     pbLimit,
                     posigdev,
                     imageNamePrefix
    );
  {
    Matrix<Double> mssFreqSel;
    mssFreqSel  = msSelection.getChanFreqList(NULL,true);
    // Send in Freq info.
    //	cerr << "Sending frequency selection information " <<  mssFreqSel  <<  " to AWP FTM." << endl;
    ftm->setSpwFreqSelection( mssFreqSel );


    if (imagingMode=="weight")    {ftm->setFTMType(casa::refim::FTMachine::WEIGHT);}
    else if (imagingMode=="psf")  {ftm->setFTMType(casa::refim::FTMachine::PSF);doPSF=true;}

  }

  //-------------------------------------------------------------------
  // Iterative over the MS, trigger the gridding.
  //
  cgrid.set(Complex(0.0));
  Matrix<Float> weight;
  vi2.originChunks();
  vi2.origin();
  ftm->initializeToSky(cgrid, weight, *vb);
  //	cerr << "image.shape: " << cgrid.shape() << endl;
  refim::SimpleComponentFTMachine cft;

  // If no normalization is requested, AWProjectWBFT should not
  // grid for .weight image.
  //
  // This de-couples calculations for .weight, .psf, .residual,
  // which can now be done independently and in any order.
  //
  // The run for .residual image also save the sumwt image,
  // since that matches what production CASA does.  Which SoW
  // out of .weight, .psf, or .residual runs is the appropriate
  // one is unresolved.  Probably all should be used, but this
  // needs to be carefully worked out.
  if (!normalize) ftm->setPBReady(true);

  int n=0;
  //Timer tvi;
  // Vector<refim::VBStore> vbsList;
  // vbsList.resize(10);
  unsigned long vol=0;
  ProgressMeter pm(1.0, subMS.nrow(),
                   "Gridding", "","","",true);

  casa::refim::FTMachine::Type dataCol=casa::refim::FTMachine::CORRECTED;
  if(subMS.tableDesc().isColumn("CORRECTED_DATA") ) dataCol = casa::refim::FTMachine::CORRECTED;
  else
    {
      log_l << "CORRECTED_DATA column not found.  Using the DATA column instead." << LogIO::WARN << LogIO::POST;
      dataCol = casa::refim::FTMachine::OBSERVED;
    }

  // barrier needed for accurate elapsed time measurement
  mpi_barrier(MPI_COMM_WORLD);
  timer.mark();

  for (vi2.originChunks();vi2.moreChunks(); vi2.nextChunk())
    {
      for (vi2.origin(); vi2.more(); vi2.next())
        {
	  // cerr << "SPW ID: " << vb->spectralWindows() << endl;
	  // cerr << "FIELD ID: " << vb->nRows() << " " << vb->fieldId().nelements() << " " << vb->fieldId() << endl;

          // casacore::Cube<casacore::Complex> data(vb->visCube());
          // vol+=data.shape().product()*sizeof(casacore::Complex);

          //cft.get(*vb, cl);
          //vb->setVisCube(vb->visCubeModel());

          // Check if CORRECTED_DATA column exits.  Hope is that
          // the VisBuffer does reasonable caching (i.e., the
          // hope is that the code below does not read the data
          // twice).
          if (dataCol==casa::refim::FTMachine::CORRECTED)
            vb->setVisCube(vb->visCubeCorrected());
          else
            vb->setVisCube(vb->visCube());

          ftm->put(*vb,-1,doPSF);

          vol+=vb->nRows();
          if (isRoot)
            pm.update(Double(vol));
          n++;
          // cerr << "Iter " << n << " " << tvi.real() << endl;
          //if (n > 1) break;
        }
      //if (n > 1) break;
    }
  unsigned long allVol;
  mpi_reduce(&vol, &allVol, 1, MPI_UNSIGNED_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
  log_l << "Total rows processed: " << allVol << LogIO::POST;
  {
    // NB: to be safe, we ensure that value returned by getGridPtr()
    // (a shared_ptr) releases its managed object as soon as we're
    // done with it by assigning the value to a variable with block
    // scope
    size_t gridValuesCount;
    auto gridValuesPtr = ftm->getGridPtr(gridValuesCount);
    assert((size_t)((int)gridValuesCount) == gridValuesCount);
    mpi_reduce(
      (isRoot ? MPI_IN_PLACE : gridValuesPtr.get()),
      gridValuesPtr.get(),
      static_cast<int>(gridValuesCount),
      gridValueDatatype,
      MPI_SUM,
      0,
      MPI_COMM_WORLD);
    if (doSow) {
      // NB: similar caution (as getSumWeightsPtr() value) is
      // warranted for value returned by getGridPtr()
      size_t gridWeightsCount;
      auto gridWeightsPtr = ftm->getSumWeightsPtr(gridWeightsCount);
      mpi_reduce(
        (isRoot ? MPI_IN_PLACE : gridWeightsPtr.get()),
        gridWeightsPtr.get(),
        static_cast<int>(gridWeightsCount),
        gridWeightDatatype,
        MPI_SUM,
        0,
        MPI_COMM_WORLD);
    }
  }

  // complete the gridding only on the root, after reduction
  if (isRoot)
    {
      griddingTime += timer.real();
      log_l << "Gridding time: " << griddingTime << ". No. of rows processed: " << allVol << ".  Data rate: " << allVol/griddingTime << " rows/s" << LogIO::POST;
      ftm->finalizeToSky();

      // Get the weights and do the FFT.  Do nothing with the
      // weights for now.  normalize=True will divide the FFT'ed
      // image by the weights (which is SoW)
      //
      //Bool normalize=false;
      ftm->getImage(weight, normalize);

      // Save the SoW as an image.
      //	if ((imagingMode=="residual")&& (modelImageName == "")) // Compute just the Principle Solution (first Dirty Image)
      //	if ((imagingMode=="weight") && (modelImageName == ""))
      if (doSow)
        {
          casacore::Matrix<double> sow_dp=ftm->getSumWeights();
          IPosition shp=sow_dp.shape();
          casacore::Array<float> sow(IPosition(4,shp(0),shp(1),1,1));

          for (auto i=0;i<shp(0);i++)
            for (auto j=0;j<shp(1);j++)
              sow(IPosition(4,i,j,0,0))=sow_dp(i,j);

          log_l << "main: Sum of weights: " << sow << LogIO::POST;

          // Split any extension in imageName to construct a name with
          // same base name and extension given by sowImageExt
          std::string baseName=imageName;
          // std::vector<std::string> svec;
          // split(baseName,svec,'.');
          // for (unsigned i=0; i<svec.size()-1;i++) baseName.append(svec[i]);
          baseName=remove_extension(imageName);

          PagedImage<float> sowImage(sow.shape(),cgrid.coordinates(), baseName+"."+sowImageExt);

          // Not sure what this info. is about, and if it is
          // necessary.  It is present in the SoW image written to
          // the disk from CASA framework.
          Record miscinfo;
          miscinfo.define("INSTRUME", "EVLA");
          miscinfo.define("distance", 0.0);
          miscinfo.define("useweightimage", true);
          sowImage.setMiscInfo(miscinfo);
          sowImage.put(sow);
          //storeArrayAsImage(name+".sumwt", cgrid.coordinates(), sow);
        }
      // Convert the skyImage (retrived in ftm->finalizeToSky()) and
      // convert it from Feed basis to Stokes basis.
      StokesImageUtil::To(skyImage, cgrid);

      //cerr << "val at center " << cgrid.getAt(IPosition(4, NX/2, NX/2, 0, 0)) << endl;
    }
  //detach the ms for cleaning up
  subMS = MeasurementSet();
  selectedMS = MeasurementSet();
  log_l << "...done finalizing gridding" << LogIO::POST;
  return result;
}

