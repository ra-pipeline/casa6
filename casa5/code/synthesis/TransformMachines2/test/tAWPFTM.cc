//# tAWPFTM.cc: Tests the AWProject class of FTMachines
//# Copyright (C) 2016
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
#include <synthesis/TransformMachines2/test/MakeMS.h>
#include <synthesis/TransformMachines/FTMachine.h>
#include <synthesis/TransformMachines2/FTMachine.h>
#include <synthesis/TransformMachines2/AWProjectWBFTNew.h>
//#include <synthesis/TransformMachines2/AWConvFuncEPJones.h>
#include <synthesis/TransformMachines2/EVLAAperture.h>
#include <synthesis/TransformMachines2/AWVisResampler.h>
#include <synthesis/TransformMachines2/AWVisResamplerHPG.h>
#include <synthesis/TransformMachines2/PointingOffsets.h>
#include <synthesis/TransformMachines2/VBStore.h>
#include <casa/OS/Timer.h>
#include <cl.h> // C++ized version
#include <clinteract.h>

using namespace casa;
using namespace casacore;
using namespace casa::refim;
using namespace casacore;
using namespace casa::test;

void createAWPFTMachine(const String ftmName,
			CountedPtr<refim::FTMachine>& theFT, CountedPtr<refim::FTMachine>& theIFT, 
			const String& telescopeName,
			MPosition& observatoryLocation,
			const String cfCache= "testCF.cf",
			const Int cfBufferSize=1024,
			const Int cfOversampling=20,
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
			const Float computePAStep=360.0,
			const Float rotatePAStep=360.0,
			const Int cache=1000000000,
			const Int tile=16,
			const String imageNamePrefix=String(""))
  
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
  if (ftmName == "awphpg") visResampler = new refim::AWVisResamplerHPG();
  else visResampler = new refim::AWVisResampler();
  //
  // Construct and initialize the CF cache object.
  //
  CountedPtr<refim::CFCache> cfCacheObj;
  
  //
  // Finally construct the FTMachine with the CFCache, ConvFunc and
  // Re-sampler objects.  
  //
  Float pbLimit_l=1e-3;
  vector<float> posigdev = {300.0,300.0};
  theFT = new refim::AWProjectWBFTNew(wprojPlane, cache/2, 
				      cfCacheObj, awConvFunc, 
				      visResampler,
				      /*true */doPointing, posigdev, doPBCorr, 
				      tile, computePAStep, pbLimit_l, true,conjBeams,
				      useDoublePrec);
  
  cfCacheObj = new refim::CFCache();
  cfCacheObj->setCacheDir(cfCache.data());
  cfCacheObj->setWtImagePrefix(imageNamePrefix.c_str());
  cfCacheObj->initCache2();
  
  theFT->setCFCache(cfCacheObj);
  
  
  Quantity rotateOTF(rotatePAStep,"deg");
  static_cast<refim::AWProjectWBFTNew &>(*theFT).setObservatoryLocation(observatoryLocation);
  static_cast<refim::AWProjectWBFTNew &>(*theFT).setPAIncrement(Quantity(computePAStep,"deg"),rotateOTF);
  
  theIFT = new refim::AWProjectWBFTNew(static_cast<refim::AWProjectWBFTNew &>(*theFT));
  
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
void UI(Bool restart, int argc, char **argv, string& MSNBuf, int& ImSize, int& nW, float& CellSize, int& CFBuf,
	int& CFOverSampling, int& MSNChan, int& MSNInt, string& FTMName, string& CFCache, Bool& WBAwp,
	string& fieldStr, string& spwStr, string& uvDistStr,
	float& refFreq, float& freqBW, Bool& doPointing)
{
  if (!restart)
    {
      BeginCL(argc,argv);
      clInteractive(0);
    }
  else
   clRetry();
  try
    {
      int i;
      MSNBuf="";//OutMSBuf=timeStr=baselineStr=uvdistStr=scanStr=arrayStr=polnStr=stateObsModeStr="";
      i=1;clgetSValp("ms", MSNBuf,i);  
      i=1;clgetIValp("imsize", ImSize,i);  
      i=1;clgetFValp("cellsize", CellSize,i);  
      i=1;clgetIValp("cfbuf", CFBuf,i);  
      i=1;clgetIValp("oversampling", CFOverSampling,i);  
      i=1;clgetIValp("nchan", MSNChan,i);  
      i=1;clgetIValp("nint", MSNInt,i);  
      i=1;clgetIValp("wplanes", nW,i);  
      i=1;clgetSValp("ftm", FTMName,i); clSetOptions("ftm",{"awphpg","awproject"});
      i=1;clgetSValp("cfcache", CFCache,i); 
      i=1;clgetBValp("wbawp", WBAwp,i); 
      i=1;clgetSValp("field", fieldStr,i);
      i=1;clgetSValp("spw", spwStr,i);
      i=1;clgetSValp("uvdist", uvDistStr,i);
      i=1;clgetFValp("reffreq", refFreq,i);  
      i=1;clgetFValp("freqbw", freqBW,i);  
      i=1;clgetBValp("dopointing", doPointing,i); 
      

      EndCL();
    }
  catch (clError x)
    {
      x << x << endl;
      clRetry();
    }
}
//
//-------------------------------------------------------------------------
//

Int main(int argc, char **argv)
{
  string MSNBuf,ftmName="awphpg",cfCache="testCF.cf", fieldStr="*", spwStr="*", uvDistStr="";
  float CellSize=10.5,refFreq=3e09, freqBW=3e9;
  int NX=256, NY=256, cfBufferSize=512, cfOversampling=20, nW=1;
  int nInt=200;
  int nchan=1000;
  Bool WBAwp=true;
  Bool restartUI=false;
  Bool doPointing=false;
  // RENTER:
  UI(restartUI, argc, argv, MSNBuf,NX, nW, CellSize, cfBufferSize, cfOversampling, nchan, nInt, ftmName,cfCache,
     WBAwp,fieldStr,spwStr,uvDistStr,refFreq, freqBW,doPointing);
  set_terminate(NULL);
  
  //  restartUI=false;
  NY=NX;
  
  // if (argc > 1) {sscanf(argv[1],"%d",&NX); NY=NX;}
  // if (argc > 2) {sscanf(argv[2],"%d",&cfBufferSize);};
  // if (argc > 3) {sscanf(argv[3],"%d",&cfOversampling);};
  // if (argc > 4) ftmName=argv[4]; else ftmName="awp";
  // if (argc > 5) sscanf(argv[5],"%d",&nInt);
  // if (argc > 6) sscanf(argv[6],"%d",&nchan);
 
  std::stringstream strNChan,strNInt;
  
  strNChan << nchan;
  strNInt << nInt;
  Timer timer;
  double griddingTime=0;
  try
    {
      String msname=MSNBuf;
      if (msname=="") msname="Test_"+strNInt.str()+"_"+strNChan.str()+".ms";

      MDirection thedir(Quantity(20.0, "deg"), Quantity(20.0, "deg"));

      casacore::Double freq=1.5e9, chanwidth=1e6;
      MeasurementSet thems;
      if (Table::isReadable(msname))
	thems=MeasurementSet(msname, Table::Update);
      else
	{
	  cerr << "Making the MS (" << msname << ")..." << endl;;
	  MakeMS::makems(msname, thedir, freq, chanwidth, nchan, nInt);
	  thems=MeasurementSet(msname, Table::Update);
	  cerr << "...done" << endl;
	}
      //
      //-------------------------------------------------------------------
      //
      MSSelection msSelection;
      //msSelection.setTimeExpr(timeStr);
      msSelection.setSpwExpr(spwStr);
      //msSelection.setAntennaExpr(antStr);
      msSelection.setFieldExpr(fieldStr);
      msSelection.setUvDistExpr(uvDistStr);
      MS selectedMS(thems);
      Vector<int> spwid, fieldid;
      TableExprNode exprNode=msSelection.toTableExprNode(&thems);
      if (!exprNode.isNull())
      	{
      	  selectedMS = MS(thems(exprNode));
      	  spwid=msSelection.getSpwList();
      	  fieldid=msSelection.getFieldList();
      	}
      //
      //-------------------------------------------------------------------
      //

      //      thems.markForDelete();
      vi::VisibilityIterator2 vi2(selectedMS,vi::SortColumns(),true,0,10.0);
      //      vi2.setInterval(50.0);
      vi::VisBuffer2 *vb=vi2.getVisBuffer();
      VisImagingWeight viw("natural");
      vi2.useImagingWeight(viw);
      ComponentList cl;
      SkyComponent otherPoint(ComponentType::POINT);
      otherPoint.flux() = Flux<Double>(6.66e-2, 0.0, 0.0, 0.00000);
      otherPoint.shape().setRefDirection(thedir);
      cl.add(otherPoint);
      Matrix<Double> xform(2,2);
      xform = 0.0;
      xform.diagonal() = 1.0;
      //      DirectionCoordinate dc(MDirection::J2000, Projection::SIN, Quantity(20.0,"deg"), Quantity(20.0, "deg"),
      DirectionCoordinate dc(MDirection::J2000, Projection::SIN, Quantity(61.25671,"deg"), Quantity(26.5, "deg"),
			     Quantity(CellSize, "arcsec"), Quantity(CellSize,"arcsec"),
			     xform, (NX/2.0), (NY/2.0), 999.0, 
			     999.0);
      Vector<Int> whichStokes(2); whichStokes[0]=Stokes::I; whichStokes[1]=Stokes::V;
      StokesCoordinate stc(whichStokes);
      //      SpectralCoordinate spc(MFrequency::LSRK, 1.54950E9, 20e9, 0.0 , 1.420405752E9);
      SpectralCoordinate spc(MFrequency::LSRK, refFreq, freqBW, 0.0 , refFreq);
      CoordinateSystem cs;
      cs.addCoordinate(dc); cs.addCoordinate(stc); cs.addCoordinate(spc);
      //      TempImage<Complex> im(IPosition(4,NX,NY,1,1), cs);//, "gulu.image");
      PagedImage<Complex> im(IPosition(4,NX,NY,whichStokes.nelements(),1), cs, "gulu.image");

      CountedPtr<refim::FTMachine> ftm,iftm;
      //FTMachine * ftm=nullptr;
      MPosition loc;
      MeasTable::Observatory(loc, MSColumns(selectedMS).observation().telescopeName()(0));
      Bool useDoublePrec=true, aTermOn=true, psTermOn=false, mTermOn=false;
      createAWPFTMachine(ftmName, ftm, iftm,
			 String("EVLA"),
			 loc, cfCache, cfBufferSize, cfOversampling,WBAwp,nW,
			 useDoublePrec,
			 aTermOn,
			 psTermOn,
			 mTermOn,
			 doPointing
			 );
      {
	MSSelection thisSelection;

	// MSInterface msInterface(thems);
    	// thisSelection.reset(msInterface,MSSelection::PARSE_NOW,
    	// 		  ""/*timeStr*/,""/*baselineStr*/,""/*fieldStr*/,String("*")/*spwStr*/,
    	// 		  ""/*uvdistStr*/,""/*taqlStr*/,""/*polnStr*/,""/*scanStr*/,""/*arrayStr*/,
    	// 		  ""/*stateObsModeStr*/,""/*observationStr*/);

	//	thisSelection.setSpwExpr(String("*"));
	// msSelection.setSpwExpr(spwStr);
	// msSelection.setFieldExpr(fieldStr);
	// msSelection.setUvDistExpr(uvDistStr);
	//	TableExprNode exprNode=thisSelection.toTableExprNode(&thems);
	
	Matrix<Double> mssFreqSel;
	mssFreqSel  = msSelection.getChanFreqList(NULL,true);
	// Send in Freq info.
	cerr << "Sending frequency selection information " <<  mssFreqSel  <<  " to AWP FTM." << endl;
	ftm->setSpwFreqSelection( mssFreqSel );
	iftm->setSpwFreqSelection( mssFreqSel );
      }
      {
	im.set(Complex(0.0));
	Matrix<Float> weight;
	vi2.originChunks();
	vi2.origin();
	ftm->initializeToSky(im, weight, *vb);
	cerr << "image.shape: " << im.shape() << endl;
	refim::SimpleComponentFTMachine cft;
	
	timer.mark();
	int n=0;
	Timer tvi;
	Vector<refim::VBStore> vbsList;
	vbsList.resize(10);
	unsigned long vol=0;
	for (vi2.originChunks();vi2.moreChunks(); vi2.nextChunk())
	  {
	    for (vi2.origin(); vi2.more(); vi2.next())
	      {
		tvi.mark();

		// casacore::Cube<casacore::Complex> data(vb->visCube());
		// vol+=data.shape().product()*sizeof(casacore::Complex);

		//cft.get(*vb, cl);
		//vb->setVisCube(vb->visCubeModel());
		vb->setVisCube(vb->visCubeCorrected());

		ftm->put(*vb);	

		n++;
		cerr << "Iter " << n << " " << tvi.real() << endl;
		if (n > 0) break;
	      }
	    if (n > 0) break;
	  }
	griddingTime += timer.real();
	cerr << "Gridding time: " << griddingTime << ". Data volume: " << vol << ".  Data rate: " << vol/griddingTime << "bytes/s" << endl;
	ftm->finalizeToSky();
	
	ftm->getImage(weight, true);
	
	cerr << "val at center " << im.getAt(IPosition(4, NX/2, NY/2, 0, 0)) << endl;
	// AlwaysAssertExit(near(6.66e-2, real( im.getAt(IPosition(4, (NX/2), (NY/2), 0, 0))), 1.0e-5));
	// ///Let us degrid now
	// im.set(Complex(0.0));
	// im.putAt(Complex(999.0, 0.0),IPosition(4, (NX/2), (NY/2), 0, 0) );
	// vi2.originChunks();
	// vi2.origin();
	// ftm->initializeToVis(im, *vb);
	// for (vi2.originChunks();vi2.moreChunks(); vi2.nextChunk())
	//   {
	//     for (vi2.origin(); vi2.more(); vi2.next())
	//       {
	// 	// Initializing the model cube.  It needs to be touched before it can be set.
	// 	vb->visCubeModel();// Touch the cube.  This will "load" it and expand the buffer to the required shape.
	// 	vb->setVisCubeModel(Complex(0.0,0.0)); // Set the internal buffer.
	// 	ftm->get(*vb);
	// 	//		cerr << "mod " << vb->visCubeModel().shape() << " " << (vb->visCubeModel())(0,0,0) << endl;
	// 	AlwaysAssertExit(near(999.0, abs((vb->visCubeModel())(0,0,0)), 1e-5 ));
	//       }
	//   }
      }
      //detach the ms for cleaning up
      selectedMS=MeasurementSet();
    } 
  catch (AipsError x) 
    {
      cerr << "Caught exception " << endl;
      cerr << x.getMesg() << endl;
      return(1);
    }
  catch(clError& x)
    {
      x << "###clError: " << "\t\"" <<  x.what() << "\"" << endl;
      return(1);
    }
  cerr <<"OK" << endl;
  exit(0);
}

