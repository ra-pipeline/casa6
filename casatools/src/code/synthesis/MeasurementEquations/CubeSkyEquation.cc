#include <string>
#include <sstream>
//# CubeSkyEquation.cc: Implementation of Cube Optimized Sky Equation classes
//# Copyright (C) 2007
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

#include <iostream>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/MatrixMath.h>
#include <casacore/casa/OS/HostInfo.h>
#include <casacore/casa/System/ProgressMeter.h>
#include <memory>

#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/lattices/LEL/LatticeExpr.h>

#include <synthesis/MeasurementComponents/SkyModel.h>
#include <synthesis/MeasurementEquations/CubeSkyEquation.h>
#include <synthesis/TransformMachines/SkyJones.h>
#include <synthesis/TransformMachines/FTMachine.h>
#include <synthesis/TransformMachines/SetJyGridFT.h>
#include <synthesis/TransformMachines/GridFT.h>
#include <synthesis/TransformMachines/MosaicFT.h>
#include <synthesis/TransformMachines/MultiTermFT.h>
#include <synthesis/TransformMachines/NewMultiTermFT.h>
#include <synthesis/MeasurementComponents/GridBoth.h>
#include <synthesis/TransformMachines/WProjectFT.h>
#include <synthesis/MeasurementComponents/nPBWProjectFT.h>
#include <synthesis/TransformMachines/AWProjectFT.h>
#include <synthesis/TransformMachines/AWProjectWBFT.h>
#include <synthesis/MeasurementComponents/PBMosaicFT.h>
#include <synthesis/TransformMachines/WPConvFunc.h>
#include <synthesis/TransformMachines/SimplePBConvFunc.h>
#include <synthesis/TransformMachines/ComponentFTMachine.h>
#include <synthesis/TransformMachines/SynthesisError.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <synthesis/TransformMachines/Utils.h>
#include <synthesis/Utilities/SigHandler.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/SubImage.h>

#include <msvis/MSVis/StokesVector.h>
#include <msvis/MSVis/VisBufferUtil.h>
#include <msvis/MSVis/VisSet.h>
#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/VisBuffer.h>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

CubeSkyEquation::CubeSkyEquation(SkyModel& sm, VisSet& vs, FTMachine& ft,
                                 ComponentFTMachine& cft, bool noModelCol)
: SkyEquation(sm, vs, ft, cft, noModelCol),
  destroyVisibilityIterator_p (false),
  internalChangesPut_p(false),
  internalChangesGet_p(false),
  firstOneChangesPut_p(false),
  firstOneChangesGet_p(false)
{

    init(ft);

}

CubeSkyEquation::CubeSkyEquation(SkyModel& sm, ROVisibilityIterator& vi, FTMachine& ft,
                                 ComponentFTMachine& cft, bool noModelCol)
: SkyEquation(sm, vi, ft, cft, noModelCol),
  destroyVisibilityIterator_p (false),
  internalChangesPut_p(false),
  internalChangesGet_p(false),
  firstOneChangesPut_p(false),
  firstOneChangesGet_p(false)
{
    init(ft);
}

void CubeSkyEquation::init(FTMachine& ft){
  int nmod=sm_->numberOfModels()/sm_->numberOfTaylorTerms();

  doflat_p=false;
  
  ///   if(sm_->numberOfTaylorTerms()>1) 
  if( ft.name()=="MultiTermFT" ) 
    {
      nmod = (sm_->numberOfModels()/sm_->numberOfTaylorTerms()) * (2 * sm_->numberOfTaylorTerms() - 1);
    }
  
  //case of component ft only
  if(nmod==0)
    nmod=1;
  
  ftm_p.resize(nmod, true);
  iftm_p.resize(nmod, true);
  
  //make a distinct ift_ as gridding and degridding can occur simultaneously
  if(ft.name() == "MosaicFT"){
    ft_=new MosaicFT(static_cast<MosaicFT &>(ft));
    ift_=new MosaicFT(static_cast<MosaicFT &>(ft));
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    //For mosaic ...outlier fields get normal GridFT's
    
    MPosition loc=ift_->getLocation();
    for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new GridFT(1000000, 16, "SF", loc, 1.0, false));
      iftm_p[k].reset(new GridFT(1000000, 16, "SF", loc, 1.0, false));
    }
  }
  else if(ft.name()== "WProjectFT"){
    ft_=new WProjectFT(static_cast<WProjectFT &>(ft));
    ift_=new WProjectFT(static_cast<WProjectFT &>(ft));
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    std::shared_ptr<WPConvFunc> sharedconvFunc(new WPConvFunc( *(static_cast<WProjectFT &>(ft).getConvFunc())));
    static_cast<WProjectFT &>(ft).setConvFunc(sharedconvFunc);
    static_cast<WProjectFT &>(*ftm_p[0]).setConvFunc(sharedconvFunc);
    static_cast<WProjectFT &>(*iftm_p[0]).setConvFunc(sharedconvFunc);
    // For now have all the fields have WProjectFt machines....
    //but should be seperated between GridFT's for the outliers and 
    //WProject for the facets.
    for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new WProjectFT(static_cast<WProjectFT &>(*ft_)));
      iftm_p[k].reset(new WProjectFT(static_cast<WProjectFT &>(*ift_)));
      // Give each pair of FTMachine a convolution function set to share
      static_cast<WProjectFT &>(*ftm_p[k]).setConvFunc(sharedconvFunc);
      static_cast<WProjectFT &>(*iftm_p[k]).setConvFunc(sharedconvFunc);

    }
  }
  else if(ft.name()== "GridBoth"){
    ft_=new GridBoth(static_cast<GridBoth &>(ft));
    ift_=new GridBoth(static_cast<GridBoth &>(ft));
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    if(nmod > 1){
      throw(AipsError("No multifield with joint gridding allowed"));
    }
  }
  else if(ft.name()== "PBWProjectFT"){
     ft_=new nPBWProjectFT(static_cast<nPBWProjectFT &>(ft));
     ift_=new nPBWProjectFT(static_cast<nPBWProjectFT &>(ft));
     ftm_p[0].reset(ft_);
     iftm_p[0].reset(ift_);
     if(nmod != (2 * sm_->numberOfTaylorTerms() - 1)) /* MFS */
       throw(AipsError("No multifield with pb-projection allowed"));
     for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new nPBWProjectFT(static_cast<nPBWProjectFT &>(*ft_)));
      iftm_p[k].reset(new nPBWProjectFT(static_cast<nPBWProjectFT &>(*ift_)));
    }
  }
  else if(ft.name()== "AWProjectFT"){
     ft_=new AWProjectFT(static_cast<AWProjectFT &>(ft));
     ift_=new AWProjectFT(static_cast<AWProjectFT &>(ft));
     //     ift_=ft_;
     ftm_p[0].reset(ft_);
     iftm_p[0].reset(ift_);
     if(nmod != (2 * sm_->numberOfTaylorTerms() - 1)) /* MFS */
       throw(AipsError("No multifield with a-projection allowed"));
     for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new AWProjectFT(static_cast<AWProjectFT &>(*ft_)));
      iftm_p[k].reset(new AWProjectFT(static_cast<AWProjectFT &>(*ift_)));
      //      iftm_p[k]=ftm_p[k];
    }
  }
  else if(ft.name()== "AWProjectWBFT"){
     ft_=new AWProjectWBFT(static_cast<AWProjectWBFT &>(ft));
     ift_=new AWProjectWBFT(static_cast<AWProjectWBFT &>(ft));
     //     ift_=ft_;
     ftm_p[0].reset(ft_);
     iftm_p[0].reset(ift_);
     // if(nmod != (2 * sm_->numberOfTaylorTerms() - 1)) /* MFS */
     //   throw(AipsError("No multifield with a-projection allowed"));
     for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new AWProjectWBFT(static_cast<AWProjectWBFT &>(*ft_)));
      iftm_p[k].reset(new AWProjectWBFT(static_cast<AWProjectWBFT &>(*ift_)));
      if(sm_->numberOfTaylorTerms()>1) 
	{
	  for (int model=0; model < (sm_->numberOfModels()) ; ++model)
	    {
	      ftm_p[model]->setMiscInfo(sm_->getTaylorIndex(model));
	      iftm_p[model]->setMiscInfo(sm_->getTaylorIndex(model));
	    }
	}
      //      iftm_p[k]=ftm_p[k];
      // if (rvi_p != NULL) cerr << rvi_p->getMSSelectionObj(0).getChanList();
      // if (wvi_p != NULL) cerr << rvi_p->getMSSelectionObj(0).getChanList();
    }
  }
  else if(ft.name()== "PBMosaicFT"){
     ft_=new PBMosaicFT(static_cast<PBMosaicFT &>(ft));
     ift_=new PBMosaicFT(static_cast<PBMosaicFT &>(ft));
     ftm_p[0].reset(ft_);
     iftm_p[0].reset(ift_);
     if(nmod != (2 * sm_->numberOfTaylorTerms() - 1)) /* MFS */
       throw(AipsError("No multifield with pb-mosaic allowed"));
     for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new PBMosaicFT(static_cast<PBMosaicFT &>(*ft_)));
      iftm_p[k].reset(new PBMosaicFT(static_cast<PBMosaicFT &>(*ift_)));
    }
  }
  else if (ft.name() == "SetJyGridFT") {
    ft_=new SetJyGridFT(static_cast<SetJyGridFT &>(ft));
    ift_=new SetJyGridFT(static_cast<SetJyGridFT &>(ft));
    // ftm_p[0]=std::shared_ptr<FTMachine>(ft_, false);
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new SetJyGridFT(static_cast<SetJyGridFT &>(*ft_)));
      iftm_p[k].reset(new SetJyGridFT(static_cast<SetJyGridFT &>(*ift_)));
    }
  }
  else if (ft.name() == "MultiTermFT") {
    ft_=new MultiTermFT(static_cast<MultiTermFT &>(ft));
    ift_=new MultiTermFT(static_cast<MultiTermFT &>(ft));
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new MultiTermFT(static_cast<MultiTermFT &>(*ft_)));
      iftm_p[k].reset(new MultiTermFT(static_cast<MultiTermFT &>(*ift_)));
    }
     for (int k=0; k < (nmod); ++k){ 
       unsigned int tayindex = k/(sm_->numberOfModels()/sm_->numberOfTaylorTerms());
       //cout << "CubeSkyEqn : model : " << k << " : setting taylor index : " << tayindex << endl;
       ftm_p[k]->setMiscInfo(tayindex);
      iftm_p[k]->setMiscInfo(tayindex);
    }
  }
  else if (ft.name() == "NewMultiTermFT") {
    ft_=new NewMultiTermFT(static_cast<NewMultiTermFT &>(ft));
    ift_=new NewMultiTermFT(static_cast<NewMultiTermFT &>(ft));
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new NewMultiTermFT(static_cast<NewMultiTermFT &>(*ft_)));
      iftm_p[k].reset(new NewMultiTermFT(static_cast<NewMultiTermFT &>(*ift_)));
    }
  }
  else if (ft.name() == "SDGrid") {
    ft_=new SDGrid(static_cast<SDGrid &>(ft));
    ift_=new SDGrid(static_cast<SDGrid &>(ft));
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new SDGrid(static_cast<SDGrid &>(*ft_)));
      iftm_p[k].reset(new SDGrid(static_cast<SDGrid &>(*ift_)));
    }
  }
  else {
    ft_=new GridFT(static_cast<GridFT &>(ft));
    ift_=new GridFT(static_cast<GridFT &>(ft));
    // ftm_p[0]=std::shared_ptr<FTMachine>(ft_, false);
    ftm_p[0].reset(ft_);
    iftm_p[0].reset(ift_);
    for (int k=1; k < (nmod); ++k){ 
      ftm_p[k].reset(new GridFT(static_cast<GridFT &>(*ft_)));
      iftm_p[k].reset(new GridFT(static_cast<GridFT &>(*ift_)));
    }
  }

  int nmod2;
  if( ft.name() == "MultiTermFT" || ft.name() == "NewMultiTermFT" )
    {
      nmod2 = (sm_->numberOfModels()/sm_->numberOfTaylorTerms()) * (2 * sm_->numberOfTaylorTerms() - 1);
    }
 else
   {
     nmod2=nmod;
   }

  imGetSlice_p.resize(nmod2, true, false);
  imPutSlice_p.resize(nmod2, true, false);
  weightSlice_p.resize(nmod2, true, false);

}

CubeSkyEquation::~CubeSkyEquation(){
  //As we  make an explicit ift_ in the constructor we need 
  //to take care of it here...
  //if(ift_ && (ift_ != ft_))
  //  delete ift_;

    if (destroyVisibilityIterator_p){
        delete rvi_p;
        rvi_p = NULL;
        delete (vb_p.release ()); // free up the associated VisBuffer
    }
    SigHandler::resetSignalHandlers();
}

void CubeSkyEquation::setPhaseCenterTime(const double time){
  SkyEquation::setPhaseCenterTime(time);
  for(int model=0; model < sm_->numberOfModels(); ++model){
    ftm_p[model]->setPhaseCenterTime(time);
    iftm_p[model]->setPhaseCenterTime(time);
  }
    
}

void  CubeSkyEquation::predict(bool incremental, MS::PredefinedColumns col) {

  VisibilityIterator::DataColumn visCol=VisibilityIterator::Model;
  if(col==MS::DATA){
    visCol=VisibilityIterator::Observed;
  } 
  if(col==MS::CORRECTED_DATA){
    visCol=VisibilityIterator::Corrected;
  }
  AlwaysAssert(cft_, AipsError);
  AlwaysAssert(sm_, AipsError);
  //AlwaysAssert(vs_, AipsError);
  if(sm_->numberOfModels()!= 0)  AlwaysAssert(ok(),AipsError);
  // if(noModelCol_p)
  //  throw(AipsError("Cannot predict visibilities without using scratch columns yet"));
  // Initialize 
  if(wvi_p==NULL)
    throw(AipsError("Cannot save model in non-writable ms"));
  VisIter& vi=*wvi_p;
  //Lets get the channel selection for later use
  vi.getChannelSelection(blockNumChanGroup_p, blockChanStart_p,
                          blockChanWidth_p, blockChanInc_p, blockSpw_p);
  checkVisIterNumRows(vi);
  VisBufferAutoPtr vb (vi); // uses write VI so no ROVIA conversion
  bool changedVI=false;
  // Reset the visibilities only if this is not an incremental
  // change to the model
  bool initialized=false;
  predictComponents(incremental, initialized);
  //set to zero then loop over model...check for size...subimage then loop over  subimages
  
  
  bool isEmpty=true;
  for (int model=0; model < (sm_->numberOfModels());++model){
    isEmpty=isEmpty &&  (sm_->isEmpty(model));                
    
  }
  ////if people want to use model but it isn't there..we'll ignore you
  if(!noModelCol_p)
    noModelCol_p=rvi_p->msColumns().modelData().isNull();
  
  
  if( (sm_->numberOfModels() >0) && isEmpty  && !initialized && !incremental){ 
    // We are at the begining with an empty model as starting point
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin(); vi.more(); vi++) {
	if(!noModelCol_p){
	  vb->setModelVisCube(Complex(0.0,0.0));
	  vi.setVis(vb->modelVisCube(),visCol);
	}
      }
    }
  }
  
    //If all model is zero...no need to continue
  if(isEmpty) 
    return;
  //TODO if nomodel set flat to 0.0
  
  
  // Now do the images
  for (int model=0; model < (sm_->numberOfModels());++model){ 
    // Change the model polarization frame
    if(vb->polFrame()==MSIter::Linear) {
      StokesImageUtil::changeCStokesRep(sm_->cImage(model),
					StokesImageUtil::LINEAR);
    }
    else {
      StokesImageUtil::changeCStokesRep(sm_->cImage(model),
					StokesImageUtil::CIRCULAR);
    }
    //UUU///    ft_=&(*ftm_p[model]);
    scaleImage(model, incremental);
  }
  ft_=&(*ftm_p[0]);
  // Reset the various SkyJones
  resetSkyJones();
  int nCubeSlice=1;
  isLargeCube(sm_->cImage(0), nCubeSlice);
  for (int cubeSlice=0; cubeSlice< nCubeSlice; ++cubeSlice){
    changedVI= getFreqRange(vi, sm_->cImage(0).coordinates(),
			    cubeSlice, nCubeSlice) || changedVI;
    vi.originChunks();
    vi.origin();
    initializeGetSlice(* vb, 0,incremental, cubeSlice, nCubeSlice);
    ///vb->newMS does not seem to be set to true with originchunks
    //so have to monitor msid
    int oldmsid=-1;
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin(); vi.more(); vi++) {
	if(noModelCol_p){
	  //cerr << "noModelCol_p " << noModelCol_p << " newms " << vb->newMS() << " nummod " << (sm_->numberOfModels()) << endl;
	  if(vb->msId() != oldmsid){
	    oldmsid=vb->msId();
	    for (int model=0; model < (sm_->numberOfModels());++model){
	      Record ftrec;
	      std::string error;
	      std::string modImage=vi.ms().getPartNames()[0];
	      if(!(vi.ms().source().isNull()))
		modImage=(vi.ms()).source().tableName();
	      modImage=File::newUniqueName(modImage, "FT_MODEL").absoluteName();
	      //cerr << "in ftrec saving" << endl;
	      if(!(ftm_p[model]->toRecord(error, ftrec, true, modImage)))
		throw(AipsError("Error in record saving:  "+error));
	      vi.putModel(ftrec, false, ((model>0) || incremental || (cubeSlice > 0)));
	    }
	  }
	}
	else{
	  if(!incremental&&!initialized && (cubeSlice==0)) {
	    vb->setModelVisCube(Complex(0.0,0.0));
	  }
	  // get the model visibility and write it to the model MS
	  getSlice(* vb,incremental, cubeSlice, nCubeSlice);
	  vi.setVis(vb->modelVisCube(),visCol);
	}
      }
    }
    finalizeGetSlice();
    if(!incremental&&!initialized) initialized=true;
  }
  
  for(int model=0; model < sm_->numberOfModels(); ++model){
      //For now unscale test on name of ft_
    ft_=&(*ftm_p[model]);
    unScaleImage(model, incremental);
  }
  ft_=&(*ftm_p[0]);
  
  //lets return original selection back to iterator
  if(changedVI)
    vi.selectChannel(blockNumChanGroup_p, blockChanStart_p, 
		     blockChanWidth_p, blockChanInc_p, blockSpw_p); 
  
}

void CubeSkyEquation::makeApproxPSF(Block<ImageInterface<float> * >& psfs) 
{

  if(iftm_p[0]->name()=="MosaicFT")
    makeMosaicPSF(psfs);
  else
    makeSimplePSF(psfs);

}
void CubeSkyEquation::makeMosaicPSF(Block<ImageInterface<float> * >& psfs){
  //lets try to make the psf directly
  LogIO os(LogOrigin("SkyEquation", "makeMosaicPSF"));
  bool centered=true;
  try{
    makeSimplePSF(psfs);
  }
  catch(...){
    centered=false;
  }
  int xpos;
  int ypos;
  Matrix<float> psfplane;
  float peak;
  StokesImageUtil::locatePeakPSF(*(psfs[0]), xpos, ypos, peak, psfplane);
  int nx=psfplane.shape()(0);
  int ny=psfplane.shape()(1);

  //cerr << "xpos " << xpos << "  " << ypos << " " << peak << endl; 
  // lets ignore  misers who made 10x10 pixel images
  centered=centered && (abs(xpos-nx/2) <=5) && (abs(ypos-ny/2) <=5);


  if(centered){
    //for cubes some of the planes may not have a central peak
    int nchana= (psfs[0])->shape()(3);
    if(nchana > 1){
      IPosition blc(4,nx, ny, 0, nchana);
      IPosition trc(4, nx, ny, 0, nchana);
      blc(0)=0; blc(1)=0; trc(0)=nx-1; trc(1)=ny-1;
      Array<float> goodplane(psfplane.reform(IPosition(4, nx,ny,1,1)));
      for (int k=0; k < nchana ; ++k){
	blc(3)=k; trc(3)=k;
	Slicer sl(blc, trc, Slicer::endIsLast);
	SubImage<float> psfSub(*(psfs[0]), sl, true);
	float planeMax;
	LatticeExprNode LEN = max( psfSub );
	planeMax =  LEN.getFloat();
	if( (planeMax >0.0) && (planeMax < 0.8 *peak)){
	  psfSub.put(goodplane);
	  
	}
      }
    }
    return;
  }
  //lets back up the ftmachines
  MosaicFT *ft_back= new MosaicFT(static_cast<MosaicFT &>(*ftm_p[0]));
  MosaicFT *ift_back = new MosaicFT(static_cast<MosaicFT &>(*iftm_p[0]));
  os << LogIO::WARN << "Mosaic psf is off. \nCould be no pointing in center of image \n"
     << "Will retry to make an approximate one without primary beam "
     << LogIO::POST;
  MPosition loc=iftm_p[0]->getLocation();
  ftm_p[0].reset(new GridFT(1000000, 16, "SF", loc, 1.0, false));
  iftm_p[0].reset(new GridFT(1000000, 16, "SF", loc, 1.0, false));
  ft_=&(*ftm_p[0]);
  ift_=&(*iftm_p[0]);
  
  ft_->setBasePrivates(*ft_back);
  ift_->setBasePrivates(*ift_back);
  // try again with simple ftmachines
  makeSimplePSF(psfs);
  //that 's the best psf you'd get
  //restore back MosaicFT machinas
  ftm_p[0].reset(ft_back);
  ft_=ft_back;
  iftm_p[0].reset(ift_back);
  ift_=ift_back;
}

void CubeSkyEquation::makeSimplePSF(Block<ImageInterface<float> * >& psfs) {

    int nmodels=psfs.nelements();
    LogIO os(LogOrigin("CubeSkyEquation", "makeSimplePSF"));
    SigHandler myStopSig;
    ft_->setNoPadding(noModelCol_p);
    isPSFWork_p= true; // avoid PB correction etc for PSF estimation
    bool doPSF=true;
    bool changedVI=false;
    // Initialize the gradients
    sm_->initializeGradients();
    ROVisIter& vi(*rvi_p);
    //Lets get the channel selection for later use
    vi.getChannelSelection(blockNumChanGroup_p, blockChanStart_p,
                           blockChanWidth_p, blockChanInc_p, blockSpw_p);
    // Reset the various SkyJones
    resetSkyJones();
    checkVisIterNumRows(vi);
    // Loop over all visibilities and pixels
    VisBufferAutoPtr vb (vi);
    vi.originChunks();
    vi.origin();
    // Change the model polarization frame
    for (int model=0; model < nmodels; ++model){
        if(vb->polFrame()==MSIter::Linear) {
            StokesImageUtil::changeCStokesRep(sm_->cImage(model),
                                              StokesImageUtil::LINEAR);
        }
        else {
            StokesImageUtil::changeCStokesRep(sm_->cImage(model),
                                              StokesImageUtil::CIRCULAR);
        }
    }


    int nCubeSlice=1;
    isLargeCube(sm_->cImage(0), nCubeSlice);
    for (int cubeSlice=0; cubeSlice< nCubeSlice; ++cubeSlice){
        changedVI= getFreqRange(vi, sm_->cImage(0).coordinates(),
                                cubeSlice, nCubeSlice) || changedVI;
        vi.originChunks();
        vi.origin();
        vb->invalidate();
        int cohDone=0;
        ProgressMeter pm(1.0, double(vb->numberCoh()),
                         "Gridding weights for PSF",
                         "", "", "", true);

        initializePutSlice(* vb, doPSF, cubeSlice, nCubeSlice);

        for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
            for (vi.origin(); vi.more(); vi++) {
	      if(myStopSig.gotStopSignal())
		throw(AipsError("Terminating...."));
                if(noModelCol_p) {
                    //This here forces the modelVisCube shape and prevents reading model column
                    vb->setModelVisCube(Complex(0.0,0.0));
                }
                putSlice(* vb, doPSF, FTMachine::MODEL, cubeSlice, nCubeSlice);
                cohDone+=vb->nRow();
                pm.update(double(cohDone));

            }
        }
        finalizePutSlice(* vb, doPSF, cubeSlice, nCubeSlice);
    }

    //Don't need these for now
    for(int model=0; model < nmodels; ++model){
      
	sm_->work(model).clearCache();
	sm_->cImage(model).clearCache();
    }

    //lets return original selection back to iterator


    if(changedVI)
        vi.selectChannel(blockNumChanGroup_p, blockChanStart_p,
                         blockChanWidth_p, blockChanInc_p, blockSpw_p);
    sm_->finalizeGradients();
    fixImageScale();
    for(int model=0; model < nmodels; ++model){
      {
	//Normalize the gS image
	int nXX=sm_->ggS(model).shape()(0);
	int nYY=sm_->ggS(model).shape()(1);
	int npola= sm_->ggS(model).shape()(2);
	int nchana= sm_->ggS(model).shape()(3);
	IPosition blc(4,nXX, nYY, npola, nchana);
	IPosition trc(4, nXX, nYY, npola, nchana);
	blc(0)=0; blc(1)=0; trc(0)=nXX-1; trc(1)=nYY-1;
	//max weights per plane
	for (int j=0; j < npola; ++j){
	  for (int k=0; k < nchana ; ++k){
	    
	    blc(2)=j; trc(2)=j;
	    blc(3)=k; trc(3)=k;
	    Slicer sl(blc, trc, Slicer::endIsLast);
	    SubImage<float> gSSub(sm_->gS(model), sl, false);
	    SubImage<float> ggSSub(sm_->ggS(model), sl, false);
	    SubImage<float> psfSub(*(psfs[model]), sl, true);
	    float planeMax;
	    LatticeExprNode LEN = max( ggSSub );
	    planeMax =  LEN.getFloat();
	    if(planeMax !=0){
	      psfSub.copyData( (LatticeExpr<float>)
			       (iif(ggSSub > (0.0),
				    (gSSub/planeMax),0.0)));
	    }
	    else{
	      psfSub.set(0.0);
	    }
	  }
	}
	//
      }

        /*
    if(0){
      PagedImage<Float> thisScreen(psfs[model]->shape(), psfs[model]->coordinates(), String("ELPSF).psf"));
	LatticeExpr<Float> le(*psfs[model]);
	thisScreen.copyData(le);
	} 
	*/
      LatticeExprNode maxPSF=max(*psfs[model]);
      float maxpsf=maxPSF.getFloat();
        if(abs(maxpsf-1.0) > 1e-3) {
	  os << "Maximum of approximate PSF for field " << model << " = "
	     << maxpsf << " : renormalizing to unity" <<  LogIO::POST;
        }
        if(maxpsf > 0.0 ){
	  LatticeExpr<float> len((*psfs[model])/maxpsf);
	  psfs[model]->copyData(len);
        }
        else{
	  if(sm_->numberOfTaylorTerms()>1) { /* MFS */
	    os << "PSF calculation resulted in a PSF with its peak being 0 or less. This is ok for MS-MFS." << LogIO::POST;
	  }
	  else{
	    throw(PSFZero("SkyEquation:: PSF calculation resulted in a PSF with its peak being 0 or less!"));
	  }
        }
	
	sm_->PSF(model).clearCache();
	sm_->gS(model).clearCache();
	sm_->ggS(model).clearCache();
    }

    isPSFWork_p=false; // resetting this flag so that subsequent calculation uses
    // the right SkyJones correction;
}

void CubeSkyEquation::gradientsChiSquared(bool /*incr*/, bool commitModel){
    AlwaysAssert(cft_, AipsError);
    AlwaysAssert(sm_, AipsError);
    //AlwaysAssert(vs_, AipsError);
    bool initialized=false;
    bool changedVI=false;

    //For now we don't deal with incremental especially when having multi fields
    bool incremental=false;

    predictComponents(incremental, initialized);
    bool predictedComp=initialized;

    SigHandler myStopSig;
    ////if people want to use model but it isn't there

    if(!noModelCol_p)
      noModelCol_p=rvi_p->msColumns().modelData().isNull();

    ROVisibilityIterator * oldRvi = NULL;
    VisibilityIterator * oldWvi = NULL;

    configureAsyncIo (oldRvi, oldWvi);


    //    Timers tInitGrad=Timers::getTime();
    sm_->initializeGradients();
    // Initialize
    //ROVisIter& vi=*rvi_p;
    //Lets get the channel selection for later use
    //    Timers tGetChanSel=Timers::getTime();
    rvi_p->getChannelSelection(blockNumChanGroup_p, blockChanStart_p,
                               blockChanWidth_p, blockChanInc_p, blockSpw_p);
    //    Timers tCheckVisRows=Timers::getTime();
    checkVisIterNumRows(*rvi_p);
 
    VisBufferAutoPtr vb (rvi_p);

    //    Timers tVisAutoPtr=Timers::getTime();

    /**** Do we need to do this
  if( (sm_->isEmpty(0))  && !initialized && !incremental){ 
    // We are at the begining with an empty model as starting point
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin(); vi.more(); vi++) {
	vb.setModelVisCube(Complex(0.0,0.0));
	vi.setVis(vb.modelVisCube(),VisibilityIterator::Model);
      }
    }
  }
     */
    bool isEmpty=true;
    for (int model=0; model < (sm_->numberOfModels());++model){
        isEmpty=isEmpty &&  sm_->isEmpty(model);
    }
    // Now do the images

    for (int model=0;model< (sm_->numberOfModels()); ++model) {
        // Don't bother with empty images
        // Change the model polarization frame
        if(vb->polFrame()==MSIter::Linear) {
            StokesImageUtil::changeCStokesRep(sm_->cImage(model),
                                              StokesImageUtil::LINEAR);
        }
        else {
            StokesImageUtil::changeCStokesRep(sm_->cImage(model),
                                              StokesImageUtil::CIRCULAR);
        }
        //scaleImage(model, incremental);
        ///UUU///	ft_=&(*ftm_p[model]);
        scaleImage(model);
        // Reset the various SkyJones
    }
    //    Timers tChangeStokes=Timers::getTime();

    ft_=&(*ftm_p[0]);
    resetSkyJones();
    firstOneChangesPut_p=false;
    firstOneChangesGet_p=false;

    int nCubeSlice=1;

    isLargeCube(sm_->cImage(0), nCubeSlice);

    // aInitGrad += tGetChanSel - tInitGrad;
    // aGetChanSel += tCheckVisRows - tGetChanSel;
    // aCheckVisRows += tVisAutoPtr - tCheckVisRows;
    // aChangeStokes += tChangeStokes - tVisAutoPtr;

    for (int cubeSlice=0; cubeSlice< nCubeSlice; ++cubeSlice){

        //      vi.originChunks();
        //      vi.origin();
        //sliceCube(imGetSlice_p, model, cubeSlice, nCubeSlice, 1);
        //Redo the channel selection in case of chunked cube to match
        //data needed for gridding.
        //        Timers tGetFreqRange=Timers::getTime();
        changedVI= getFreqRange(*rvi_p, sm_->cImage(0).coordinates(),
                                cubeSlice, nCubeSlice) || changedVI;

        //	Timers tOrigChunks=Timers::getTime();
        rvi_p->originChunks();
        rvi_p->origin();
        bool useCorrected= !(vb->msColumns().correctedData().isNull());

        //	Timers tVBInValid=Timers::getTime();
        //vb->invalidate();

        //	Timers tInitGetSlice=Timers::getTime();
	//		if(!isEmpty) 
	if( ! isNewFTM() ||  ! isEmpty )
	{
            initializeGetSlice(* vb, 0, false, cubeSlice, nCubeSlice);
        }
        //	Timers tInitPutSlice=Timers::getTime();
        initializePutSlice(* vb, false, cubeSlice, nCubeSlice);
        //	Timers tDonePutSlice=Timers::getTime();
        int cohDone=0;
        ProgressMeter pm(1.0, double(vb->numberCoh()),
                         "Gridding residual",
                         "", "", "", true);
        // aGetFreq += tOrigChunks - tGetFreqRange;
        // aOrigChunks += tVBInValid - tOrigChunks;
        // aVBInValid += tInitGetSlice - tVBInValid;
        // aInitGetSlice += tInitPutSlice - tInitGetSlice;
        // aInitPutSlice += tDonePutSlice - tInitPutSlice;

	int oldmsid=-1;
        for (rvi_p->originChunks();rvi_p->moreChunks();rvi_p->nextChunk()) {
            for (rvi_p->origin(); rvi_p->more(); (*rvi_p)++) {
	      //cerr << "nrow " << vb->nRow() << " ";
	      //  Bool anychanIn=false;
	      //for(Int model=0; model < (sm_->numberOfModels()) ; ++model)
	      //anychanIn=anychanIn || iftm_p[model]->matchChannel(vb->spectralWindow(), *vb);
	      //if(anychanIn)
	      {
	      if(myStopSig.gotStopSignal())
		throw(AipsError("Terminating..."));
                //	      Timers tInitModel=Timers::getTime();
	      if(!incremental && !predictedComp && (cubeSlice==0 || (noModelCol_p) )) {
                    //This here forces the modelVisCube shape and prevents reading model column
                    vb->setModelVisCube(Complex(0.0,0.0));
                }
                // get the model visibility and write it to the model MS
                //	Timers tGetSlice=Timers::getTime();

                //		Timers tgetSlice=Timers::getTime();
		if( vb->newMS() )
		  {
		    useCorrected= !(vb->msColumns().correctedData().isNull());
		  }

//#pragma omp parallel default(shared)
 {
   //  cerr << "num_threads " << omp_get_num_threads() << endl;
   //#pragma omp sections nowait
{
  //#pragma omp section
                if(!isEmpty)
                    getSlice(* vb, (predictedComp || incremental), cubeSlice, nCubeSlice);
  //#pragma omp section
		//if(!useCorrected)
		//  vb->visCube();
		//else
		//  vb->correctedVisCube();
 }

 }                //saving the model for self-cal most probably
                //	Timers tSetModel=Timers::getTime();
                //		Timers tsetModel=Timers::getTime();
                if(commitModel && wvi_p != NULL){
		  ///Bow commit model to disk or to the record keyword
		  if(!noModelCol_p)
                    wvi_p->setVis(vb->modelVisCube(),VisibilityIterator::Model);
		  else{
		    if(vb->msId() != oldmsid){
		      oldmsid=vb->msId();
		      for (int model=0; model < (sm_->numberOfModels());++model){
			Record ftrec;
			std::string error;
			std::string modImage=wvi_p->ms().getPartNames()[0];
			if(!(wvi_p->ms().source().isNull()))
			  modImage=(wvi_p->ms()).source().tableName();
			modImage=File::newUniqueName(modImage, "FT_MODEL").absoluteName();
		       
			//cerr << "in ftrec saving" << endl;
			if(!(ftm_p[model]->toRecord(error, ftrec, true, modImage)))
			  throw(AipsError("Error in saving model;  "+error));
			wvi_p->putModel(ftrec, false, ((model>0) || predictedComp || incremental || (cubeSlice >0)));
		      }
		    }
		  }
		}
                // Now lets grid the -ve of residual
                // use visCube if there is no correctedData
                //		Timers tGetRes=Timers::getTime();
                if (!iftm_p[0]->canComputeResiduals())
                    if(!useCorrected) vb->modelVisCube()-=vb->visCube();
                    else              vb->modelVisCube()-=vb->correctedVisCube();
                else
                    iftm_p[0]->ComputeResiduals(*vb,useCorrected);


                //		Timers tPutSlice = Timers::getTime();
                putSlice(* vb, false, FTMachine::MODEL, cubeSlice, nCubeSlice);
                cohDone+=vb->nRow();
                pm.update(double(cohDone));
                // Timers tDoneGridding=Timers::getTime();
                // aInitModel += tgetSlice - tInitModel;
                // aGetSlice += tsetModel - tgetSlice;
                // aSetModel += tGetRes - tsetModel;
                // aGetRes += tPutSlice - tGetRes;
                // aPutSlice += tDoneGridding - tPutSlice;
                // aExtra += tDoneGridding - tInitModel;
	      }
	    }
	}

        //	Timers tFinalizeGetSlice=Timers::getTime();
        finalizeGetSlice();
        if(!incremental&&!initialized) initialized=true;
        //	Timers tFinalizePutSlice=Timers::getTime();
        finalizePutSlice(* vb, false, cubeSlice, nCubeSlice);
        //	Timers tDoneFinalizePutSlice=Timers::getTime();

        // aFinalizeGetSlice += tFinalizePutSlice - tFinalizeGetSlice;
        // aFinalizePutSlice += tDoneFinalizePutSlice - tFinalizePutSlice;
    }

    for (int model=0;model<sm_->numberOfModels();model++) {
        //unScaleImage(model, incremental);
      sm_->cImage(model).clearCache();
      sm_->gS(model).clearCache();
      sm_->ggS(model).clearCache();
      sm_->work(model).clearCache();
      
      //UUU//      ft_=&(*ftm_p[model]); 
      unScaleImage(model);

    }
    ft_=&(*ftm_p[0]);

    this->fixImageScale();
    //lets return original selection back to iterator
    //	storeImg(String("stokesNormed.im"),sm_->gS(0));
    if(changedVI)
        rvi_p->selectChannel(blockNumChanGroup_p, blockChanStart_p,
                             blockChanWidth_p, blockChanInc_p, blockSpw_p);

    // If using async, put things back the way they were.

    if (oldRvi != NULL){

        delete vb.release(); // get rid of local attached to Vi
        //vb_p.set (oldRvi);   // reattach vb_p to the old vi

        if (oldWvi != NULL){
            delete wvi_p;
            wvi_p = oldWvi;
        }
        else{
            delete rvi_p;        // kill the new vi
        }

        rvi_p = oldRvi;      // make the old vi the current vi
        rvi_p->originChunks(); // reset it
        vb_p->attachToVisIter(* rvi_p);
    }

    // for (Int model=0;model< (sm_->numberOfModels()); ++model) 
    //   if (!isNewFTM(&(*ftm_p[model])))
    // 	{
    // 	  Bool dopsf=false;
    // 	  tmpWBNormalizeImage(dopsf);
    // 	}


    // cerr << "gradChiSq: "
    // 	<< "InitGrad = " << aInitGrad.formatAverage().c_str() << " "
    // 	<< "GetChanSel = " << aGetChanSel.formatAverage().c_str() << " "
    // 	<< "ChangeStokes = " << aChangeStokes.formatAverage().c_str() << " "
    // 	<< "CheckVisRows = " << aCheckVisRows.formatAverage().c_str() << " "
    // 	<< "GetFreq = " << aGetFreq.formatAverage().c_str() << " "
    // 	<< "OrigChunks = " << aOrigChunks.formatAverage().c_str() << " "
    // 	<< "VBInValid = " << aVBInValid.formatAverage().c_str() << " "
    // 	<< "InitGetSlice = " << aInitGetSlice.formatAverage().c_str() << " "
    // 	<< "InitPutSlice = " << aInitPutSlice.formatAverage().c_str() << " "
    // 	<< "PutSlice = " << aPutSlice.formatAverage().c_str() << " "
    // 	<< "FinalGetSlice = " << aFinalizeGetSlice.formatAverage().c_str() << " "
    // 	<< "FinalPutSlice = " << aFinalizePutSlice.formatAverage().c_str() << " "
    // 	<< endl;

    // cerr << "VB loop: "
    // 	<< "InitModel = " << aInitModel.formatAverage().c_str() << " "
    // 	<< "GetSlice = " << aGetSlice.formatAverage().c_str() << " "
    // 	<< "SetModel = " << aSetModel.formatAverage().c_str() << " "
    // 	<< "GetRes = " << aGetRes.formatAverage().c_str() << " "
    // 	<< "PutSlice = " << aPutSlice.formatAverage().c_str() << " "
    // 	<< "Extra = " << aExtra.formatAverage().c_str() << " "
    // 	<< endl;
}

void
CubeSkyEquation::configureAsyncIo (ROVisibilityIterator * & oldRvi, VisibilityIterator * & oldWvi)
{

using namespace casacore;
    using namespace casa::asyncio;

    oldRvi = NULL;
    oldWvi = NULL;

    bool isEnabled;
    AipsrcValue<bool>::find (isEnabled, "Imager.asyncio", false);
    //    Bool foundSetting = AipsrcValue<Bool>::find (isEnabled, "Imager.asyncio", false);

    //isEnabled = ! foundSetting || isEnabled; // let global flag call shots if setting not present
    // For now (release 3.4) make imaging be explicitly turned on

    if (! (isEnabled && ROVisibilityIterator::isAsynchronousIoEnabled())){
        return; // async i/o is not going to be used this time around
    }

    // Async I/O is enabled globally and for imaging so prepare to replace the
    // existing VIs with async implmentations.

    PrefetchColumns prefetchColumns =
            PrefetchColumns::prefetchColumns (VisBufferComponents::Ant1,
                                              VisBufferComponents::Ant2,
                                              VisBufferComponents::ArrayId,
                                              VisBufferComponents::DataDescriptionId,
                                              VisBufferComponents::Direction1,
                                              VisBufferComponents::Direction2,
                                              VisBufferComponents::Feed1,
                                              VisBufferComponents::Feed1_pa,
                                              VisBufferComponents::Feed2,
                                              VisBufferComponents::Feed2_pa,
                                              VisBufferComponents::FieldId,
                                              VisBufferComponents::FlagCube,
                                              VisBufferComponents::Flag,
                                              VisBufferComponents::FlagRow,
                                              VisBufferComponents::Freq,
                                              VisBufferComponents::NChannel,
                                              VisBufferComponents::NCorr,
                                              VisBufferComponents::NRow,
                                              VisBufferComponents::ObservedCube,
                                              VisBufferComponents::PhaseCenter,
                                              VisBufferComponents::PolFrame,
                                              VisBufferComponents::SpW,
                                              VisBufferComponents::Time,
                                              VisBufferComponents::Uvw,
                                              VisBufferComponents::UvwMat,
                                              VisBufferComponents::Weight,
                                              -1);

    bool addCorrectedVisCube = !(rvi_p->msColumns().correctedData().isNull());

    if (addCorrectedVisCube){
        prefetchColumns.insert (VisBufferComponents::CorrectedCube);
        // This can cause an error if a multi-MS has a mixture of MSs with corrected
        // and without corrected data columns.
    }

    // Replace the existing VIs with an async version.  Keep pointers to the old
    // ones around (these are kept by the caller) so they can be swapped back afterwards.

    vb_p->detachFromVisIter();
    oldRvi = rvi_p;

    if (wvi_p != NULL){
        oldWvi = wvi_p;
        wvi_p = new VisibilityIterator (& prefetchColumns, * wvi_p);
        rvi_p = wvi_p;
    }
    else{
        rvi_p = new ROVisibilityIterator (& prefetchColumns, * rvi_p);
    }
}

void  CubeSkyEquation::isLargeCube(ImageInterface<Complex>& theIm, 
				   int& nslice) {

  //non-cube
  if(theIm.shape()[3]==1){
    nslice=1;
  }
  else{
    LogIO os(LogOrigin("CubeSkyEquation", "isLargeCube"));
    long npix=theIm.shape().product();
    // use memory size denfined in aisprc if exists
    long memtot=HostInfo::memoryTotal(true); // Use aipsrc/casarc
    //check for 32 bit OS and limit it to 2Gbyte
    if( sizeof(void*) == 4){
      if(memtot > 2000000)
	memtot=2000000;
    }
    if(memtot < 512000){
      std::ostringstream oss;
      oss << "The amount of memory reported " << memtot << " kB is too small to work with" << endl;
      throw(AipsError(oss.str()));

    }
    long pixInMem=(memtot/8)*1024;
    // cerr << "CSE: " << memtot << " " << pixInMem << endl;
    // cerr << npix << " " << pixInMem/8 << endl;
    nslice=1;
    //There are roughly 13 float images worth held in memory
    //plus some extra
    if(npix > (pixInMem/25)){
      //Lets slice it so grid is at most 1/25th of memory
      pixInMem=pixInMem/25;
      //One plane is
      npix=theIm.shape()(0)*theIm.shape()(1)*theIm.shape()(2);
      nchanPerSlice_p=int(floor(pixInMem/npix));
      // cerr << "Nchan " << nchanPerSlice_p << " " << pixInMem << " " << npix << " " << pixInMem/npix << endl;
      if (nchanPerSlice_p==0){
	nchanPerSlice_p=1;
      }
      nslice=theIm.shape()(3)/nchanPerSlice_p;
      if( (theIm.shape()(3) % nchanPerSlice_p) > 0)
	++nslice;
    }
    if(nslice>1) os << "Detected a Large Cube. Making and using " << nslice << " slices/chunks." << LogIO::POST;
  }
}

void CubeSkyEquation::initializePutSlice(const VisBuffer& vb, bool dopsf,
					 int cubeSlice, int nCubeSlice) {
  AlwaysAssert(ok(),AipsError);

  LogIO os(LogOrigin("CubeSkyEquation", "initializePutSlice"));

  bool newFTM=false;
  newFTM = isNewFTM(&(*ftm_p[0]));
  if (newFTM) newInitializePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
  else        oldInitializePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
  
  // newInitializePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
}


void CubeSkyEquation::oldInitializePutSlice(const VisBuffer& vb, bool /*dopsf*/, 
					 int cubeSlice, int nCubeSlice) {
  AlwaysAssert(ok(),AipsError);
  bool dirDep= (ej_ != NULL);
  for(int model=0; model < (sm_->numberOfModels()) ; ++model){
    sliceCube(imPutSlice_p[model], model, cubeSlice, nCubeSlice, 0);
    weightSlice_p[model].resize();
    if(nCubeSlice>1){
      iftm_p[model]->reset();
    }
    iftm_p[model]->initializeToSky(*(imPutSlice_p[model]),weightSlice_p[model],
				   vb);
    dirDep= dirDep || (ftm_p[model]->name() == "MosaicFT");
  }
  assertSkyJones(vb, -1);
  //vb_p is used to finalize things if vb has changed propoerties
  vb_p->assign(vb, false);
  vb_p->updateCoordInfo(& vb, dirDep);
}

void CubeSkyEquation::newInitializePutSlice(const VisBuffer& vb, bool dopsf, 
					 int cubeSlice, int nCubeSlice) {
  AlwaysAssert(ok(),AipsError);
  bool dirDep= (ej_ != NULL);

  int ntaylors=sm_->numberOfTaylorTerms(),
    nfields = sm_->numberOfModels()/ntaylors;

  for(int field=0; field < nfields ; ++field){

    int ntaylors = sm_->numberOfTaylorTerms();
    if(dopsf) ntaylors = 2 * sm_->numberOfTaylorTerms() - 1;

    Block<std::shared_ptr<ImageInterface<Complex> > > imPutSliceVec(ntaylors);
    Block<Matrix<float> > weightSliceVec(ntaylors);
    for(int taylor=0; taylor < ntaylors ; ++taylor) 
      {
	int model = sm_->getModelIndex(field,taylor);
	sliceCube(imPutSlice_p[model], model, cubeSlice, nCubeSlice, 0);
	weightSlice_p[model].resize();
	imPutSliceVec[taylor] = imPutSlice_p[model];
	weightSliceVec[taylor] = weightSlice_p[model];
      }

    if(nCubeSlice>1){
      iftm_p[field]->reset();
    }
    //U// cout << "CubeSkyEqn :: Calling new initializeToSky with dopsf " << dopsf << endl;
    iftm_p[field]->initializeToSky(imPutSliceVec, weightSliceVec,vb,dopsf);
    dirDep= dirDep || (ftm_p[field]->name() == "MosaicFT");
  }// end of field
  assertSkyJones(vb, -1);
  //vb_p is used to finalize things if vb has changed propoerties
  vb_p->assign(vb, false);
  vb_p->updateCoordInfo(& vb, dirDep);
}




void CubeSkyEquation::getCoverageImage(int model, ImageInterface<float>& im){
  if ((sm_->doFluxScale(model)) && (ftm_p.nelements() > static_cast<unsigned int>(model))){
    ftm_p[model]->getFluxImage(im);
  }

}

void CubeSkyEquation::getWeightImage(int model, ImageInterface<float>& im){
  if (iftm_p.nelements() > static_cast<unsigned int>(model)){
    Matrix<float> weights;
    iftm_p[model]->getWeightImage(im, weights);
  }
}

void
CubeSkyEquation::putSlice(VisBuffer & vb, bool dopsf, FTMachine::Type col, int cubeSlice, int nCubeSlice) {

    AlwaysAssert(ok(),AipsError);
    int nRow=vb.nRow();
    internalChangesPut_p=false;  // Does this VB change inside itself?
    firstOneChangesPut_p=false;  // Has this VB changed from the previous one?
    if((ftm_p[0]->name() != "MosaicFT")    && (ftm_p[0]->name() != "PBWProjectFT") &&
       (ftm_p[0]->name() != "AWProjectFT") && (ftm_p[0]->name() != "AWProjectWBFT")) {
        changedSkyJonesLogic(vb, firstOneChangesPut_p, internalChangesPut_p);
    }
    //First ft machine change should be indicative
    //anyways right now we are allowing only 1 ftmachine for GridBoth
    bool IFTChanged=iftm_p[0]->changed(vb);


    // we might need to recompute the "sky" for every single row, but we
    // avoid this if possible.


    if(internalChangesPut_p || internalChangesGet_p) {

        if(internalChangesGet_p)
            internalChangesGet_p=false;

        // Yes there are changes: go row by row.

        for (int row=0; row<nRow; row++) {

            if(IFTChanged||changedSkyJones(vb,row)) {
                // Need to apply the SkyJones from the previous row
                // and finish off before starting with this row
	      finalizePutSlice(* vb_p, dopsf, cubeSlice, nCubeSlice);
	      initializePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
            }

            for (int model=0; model<sm_->numberOfModels()/( isNewFTM()? sm_->numberOfTaylorTerms() : 1 ); ++model){
                     iftm_p[model]->put(vb, row, dopsf, col);
            }
        }
    }
    else if (IFTChanged || firstOneChangesPut_p || firstOneChangesGet_p) {

        if(firstOneChangesGet_p)
            firstOneChangesGet_p=false;

        if(!isBeginingOfSkyJonesCache_p){
	  finalizePutSlice(*vb_p, dopsf, cubeSlice, nCubeSlice);
        }
        initializePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
        isBeginingOfSkyJonesCache_p=false;
        for (int model=0; model<sm_->numberOfModels()/( isNewFTM()? sm_->numberOfTaylorTerms() : 1 ); ++model){
                 iftm_p[model]->put(vb, -1, dopsf, col);
        }
    }
    else {
      for (int model=0; model<sm_->numberOfModels()/( isNewFTM()? sm_->numberOfTaylorTerms() : 1 ); ++model){
                iftm_p[model]->put(vb, -1, dopsf, col);
        }
    }

    isBeginingOfSkyJonesCache_p=false;

}

bool CubeSkyEquation::isNewFTM(FTMachine* ftm)
{
  return (
	  (ftm->name() == "AWProjectFT")
	  || (ftm->name() == "AWProjectWBFT")
	  || (ftm->name() == "PBWProjectFT")
	  || (ftm->name() == "NewMultiTermFT")
	  //	  || (ftm->name() == "GridFT")
	  );
}

bool CubeSkyEquation::isNewFTM()
{
  AlwaysAssert( &(*ftm_p[0]) ,AipsError );
  return isNewFTM(&(*ftm_p[0]));
}

void CubeSkyEquation::finalizePutSlice(const VisBuffer& vb,  bool dopsf,
				       int cubeSlice, int nCubeSlice) 
{
  //============================================================================
  // NEW CODE BEGINS
  // Iterate across fields
  LogIO os(LogOrigin("CubeSkyEquation", "finalizePutSlice"));

  bool newFTM=false;
  /*
  for (Int field=0; field < sm_->numberOfModels(); ++field)
    {
      newFTM = isNewFTM(&(*ftm_p[field]));
      
      if (newFTM) newFinalizePutSlice(vb, dopsf, cubeSlice, nCubeSlice, field);
      else        oldFinalizePutSlice(vb, dopsf, cubeSlice, nCubeSlice, field);
    }
  */
  newFTM = isNewFTM(&(*ftm_p[0]));
      
  if (newFTM) newFinalizePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
  else        oldFinalizePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
  
  //newFinalizePutSlice(vb, dopsf, cubeSlice, nCubeSlice);
  // if (!newFTM)
  //   tmpWBNormalizeImage(dopsf);
}

void CubeSkyEquation::newFinalizePutSlice(const VisBuffer& vb,  bool dopsf,
					  int cubeSlice, int nCubeSlice) 
{
  //============================================================================
  // NEW CODE BEGINS
  // Iterate across fields
  LogIO os(LogOrigin("CubeSkyEquation", "newFinalizePutSlice"));
    {
      // os << "WARNING!!!  NEW R&D CODE IN USE...DISABLE IT BEFORE CHECK-IN " 
      // 	 << ftm_p[field]->name()
      // 	 << LogIO::WARN << LogIO::POST;
      
      sm_->setImageNormalization(true);
      for (int field=0; field < sm_->numberOfModels()/sm_->numberOfTaylorTerms(); ++field)
	{
	  ft_=&(*ftm_p[field]);
	  ift_=&(*iftm_p[field]);

	  // Number of Taylor terms per field
	  int ntaylors = sm_->numberOfTaylorTerms();
	  if(dopsf) ntaylors = 2 * sm_->numberOfTaylorTerms() - 1;

	  // Build a list of reference images to send into FTMachine
	  Block<SubImage<float> *> gSSliceVec(ntaylors);
	  Block<SubImage<float> *> ggSSliceVec(ntaylors);
	  Block<SubImage<float> *> fluxScaleVec(ntaylors);
	  Block<std::shared_ptr<ImageInterface<Complex> > > imPutSliceVec(ntaylors);
	  Block<Matrix<float> > weightSliceVec(ntaylors); // this is by value
	  for (int taylor=0; taylor < ntaylors; ++taylor)
	    {
	      int model = sm_->getModelIndex(field,taylor);
	      sliceCube(gSSliceVec[taylor], sm_->gS(model), cubeSlice, nCubeSlice);
	      sliceCube(ggSSliceVec[taylor], sm_->ggS(model), cubeSlice, nCubeSlice);
	      sliceCube(fluxScaleVec[taylor], sm_->fluxScale(model), cubeSlice, nCubeSlice);
	      imPutSliceVec[taylor] = imPutSlice_p[model];
	      weightSliceVec[taylor] = weightSlice_p[model];
	    }// end of taylor

	  // Call finalizeToSky for this field.
	  // -- calls getImage, getWeightImage, does Stokes conversion, and gS/ggS normalization
	  //U// cout << "CubeSkyEqn :: calling new finalizeToSky with dopsf " << dopsf << endl;
	  iftm_p[field]->finalizeToSky( imPutSliceVec , gSSliceVec , ggSSliceVec , fluxScaleVec, dopsf , weightSliceVec, vb );
	  
	  // Clean up temporary reference images      
	  for (int taylor=0; taylor < ntaylors; ++taylor)
	    {
	      int model = sm_->getModelIndex(field,taylor);
	      weightSlice_p[model] = weightSliceVec[taylor]; // because this is by value...
	      delete gSSliceVec[taylor]; 
	      delete ggSSliceVec[taylor];
	      delete fluxScaleVec[taylor];
	    }
	}// end of field

      //	  storeImg(String("stokesNormed1.im"), *(gSSliceVec[0]));
      tmpWBNormalizeImage(dopsf,ft_->getPBLimit());
      //	  storeImg(String("stokesNormed2.im"), *(gSSliceVec[0]));
      
      ft_=&(*ftm_p[0]);
      ift_=&(*iftm_p[0]);
      // 4. Finally, we add the statistics
      sm_->addStatistics(sumwt, chisq);
    }
}

void CubeSkyEquation::oldFinalizePutSlice(const VisBuffer& vb,  bool /*dopsf*/,
					  int cubeSlice, int nCubeSlice) 
{
  //  cerr << "### Using old code: " << ftm_p[model]->name() << endl;
    {
      for (int model=0; model < sm_->numberOfModels(); ++model)
	{
	//the different apply...jones use ft_ and ift_
	ft_=&(*ftm_p[model]);
	ift_=&(*iftm_p[model]);
	// Actually do the transform. Update weights as we do so.
	iftm_p[model]->finalizeToSky();
	// 1. Now get the (unnormalized) image and add the 
	// weight to the summed weight
	Matrix<float> delta;
	//imPutSlice_p[model]->copyData(iftm_p[model]->getImage(delta, false));
	iftm_p[model]->getImage(delta, false);
	//iftm_p[field]->finalizeToSky( imPutSliceVec , gSSliceVec , ggSSliceVec , fluxScaleVec, dopsf , weightSliceVec );
	weightSlice_p[model]+=delta;
	
	// 2. Apply the SkyJones and add to grad chisquared
	SubImage<float> *workSlice;
	SubImage<float> *gSSlice;
	sliceCube(workSlice, sm_->work(model), cubeSlice, nCubeSlice);
	sliceCube(gSSlice, sm_->gS(model), cubeSlice, nCubeSlice);
	
	applySkyJonesInv(vb, -1, *(imPutSlice_p[model]), *workSlice,
			 *gSSlice);
	SubImage<float> *ggSSlice;
	sliceCube(ggSSlice, sm_->ggS(model), cubeSlice, nCubeSlice);
      
	// 3. Apply the square of the SkyJones and add this to gradgrad chisquared
	applySkyJonesSquare(vb, -1, weightSlice_p[model], *workSlice,
			    *ggSSlice);
  
	(imPutSlice_p[model])->clearCache();
	//imPutSlice_p[model]->clearCache();
	delete workSlice;
	delete gSSlice;
	delete ggSSlice;
      }
      ft_=&(*ftm_p[0]);
      ift_=&(*iftm_p[0]);
      // 4. Finally, we add the statistics
      sm_->addStatistics(sumwt, chisq);
    }
    sm_->setImageNormalization(false);
}

void CubeSkyEquation::initializeGetSlice(const VisBuffer& vb, 
					   int row, 
					   bool incremental, int cubeSlice, 
					   int nCubeSlice)
{
  LogIO os(LogOrigin("CubeSkyEquation", "initializeGetSlice"));
  
  //  oldInitializeGetSlice(vb, row, incremental, cubeSlice, nCubeSlice);

   bool newFTM=false;
   /*
   for (Int field=0; field < sm_->numberOfModels(); ++field)
     {
       newFTM = isNewFTM(&(*ftm_p[field]));
      
       if (newFTM) newInitializeGetSlice(vb, row, incremental,cubeSlice, nCubeSlice);
       else        oldInitializeGetSlice(vb, row, incremental,cubeSlice, nCubeSlice);
       }*/

       newFTM = isNewFTM(&(*ftm_p[0]));
      
       if (newFTM) newInitializeGetSlice(vb, row, incremental,cubeSlice, nCubeSlice);
       else        oldInitializeGetSlice(vb, row, incremental,cubeSlice, nCubeSlice);
       
       //newInitializeGetSlice(vb, row, incremental,cubeSlice, nCubeSlice);
  // if (!newFTM)
  //   tmpWBNormalizeImage(dopsf);
}

void CubeSkyEquation::newInitializeGetSlice(const VisBuffer& vb, 
					    int /*row*/, 
					    bool incremental, int cubeSlice, 
					    int nCubeSlice)
{
  //  imGetSlice_p.resize(sm_->numberOfModels(), true, false);
  //  for(Int field=0; field < sm_->numberOfFields(); ++field){
  sm_->setImageNormalization(true);
  imGetSlice_p.resize(sm_->numberOfModels(), true, false);
  for(int model=0; model < sm_->numberOfModels()/sm_->numberOfTaylorTerms(); ++model)
    {
      if(nCubeSlice>1)
      ftm_p[model]->reset();
    }

  int ntaylors=sm_->numberOfTaylorTerms(),
    nfields = sm_->numberOfModels()/ntaylors;
  
  for(int field=0; field < nfields; ++field)
    {
      //the different apply...jones user ft_ and ift_
      ft_=&(*ftm_p[field]);
      ift_=&(*iftm_p[field]);
      
      Block<std::shared_ptr<ImageInterface<Complex> > > imGetSliceVec(sm_->numberOfTaylorTerms());
      Block<SubImage<float> *> modelSliceVec(sm_->numberOfTaylorTerms());
      Block<SubImage<float> *> weightSliceVec(sm_->numberOfTaylorTerms());
      Block<SubImage<float> *> fluxScaleVec(sm_->numberOfTaylorTerms());
      Block<Matrix<float> > weightVec(sm_->numberOfTaylorTerms()); // this is by value
      
      for(int taylor=0; taylor < sm_->numberOfTaylorTerms(); ++taylor)
	{
	  int model = sm_->getModelIndex(field,taylor);
	  // NEW : Do the applySkyJones slice-by-slice -- to make it go into initializeToVis :(
	  ///cerr << "Taylor, Model, Field: " << taylor << " " << model << " " << field << endl;
	  if(incremental)
	    sliceCube(modelSliceVec[taylor], sm_->deltaImage(model), cubeSlice, nCubeSlice);
	  else
	    sliceCube(modelSliceVec[taylor], sm_->image(model), cubeSlice, nCubeSlice);

	  sliceCube(fluxScaleVec[taylor], sm_->fluxScale(model), cubeSlice, nCubeSlice);
	  sliceCube(weightSliceVec[taylor], sm_->ggS(model), cubeSlice, nCubeSlice);
	  sliceCube(imGetSlice_p[model], model, cubeSlice, nCubeSlice, 1);
	  imGetSliceVec[taylor] = imGetSlice_p[model];
	  weightVec[taylor] = weightSlice_p[model];
	}// end of taylor
      
      //U// cout << "CubeSkyEquation :: Calling new initializeToVis with " << modelSliceVec.nelements() << " models and " << imGetSliceVec.nelements() << " complex grids " << endl;
      //U// LatticeExprNode LEN = max( *(modelSliceVec[0] ) );
      //U// cout << "CubeSkyEq  : Peak in image to be predicted : " << LEN.getFloat() << endl;
      
      ftm_p[field]->initializeToVis(imGetSliceVec, modelSliceVec, weightSliceVec, 
				    fluxScaleVec, weightVec,vb);
      
      for (int taylor=0; taylor < sm_->numberOfTaylorTerms(); ++taylor)
	{
	  //     Int model = sm_->getModelIndex(field,taylor);
	  // weightSlice_p[model] = weightSliceVec[taylor]; // because this is by value...
	  delete modelSliceVec[taylor];
	  delete weightSliceVec[taylor];
	  delete fluxScaleVec[taylor];
	}
    }//end of field
  ft_=&(*ftm_p[0]);
  ift_=&(*iftm_p[0]);
}

void CubeSkyEquation::oldInitializeGetSlice(const VisBuffer& vb, 
					    int row, 
					    bool incremental, int cubeSlice, 
					    int nCubeSlice){
  sm_->setImageNormalization(false);
  
  imGetSlice_p.resize(sm_->numberOfModels(), true, false);
  for(int model=0; model < sm_->numberOfModels(); ++model){
    if(nCubeSlice>1){
      ftm_p[model]->reset();
    }
    //the different apply...jones user ft_ and ift_
    ft_=&(*ftm_p[model]);
    ift_=&(*iftm_p[model]);
    if(cubeSlice==0){
      if(incremental) {
	applySkyJones(vb, row, sm_->deltaImage(model), sm_->cImage(model));
      }
      else {
	applySkyJones(vb, row, sm_->image(model), sm_->cImage(model));
      }
    }
    sliceCube(imGetSlice_p[model], model, cubeSlice, nCubeSlice, 1);
    ftm_p[model]->initializeToVis(*(imGetSlice_p[model]), vb);
  }
  ft_=&(*ftm_p[0]);
  ift_=&(*iftm_p[0]);
  
  
}

void CubeSkyEquation::sliceCube(std::shared_ptr<ImageInterface<Complex> >& slice,int model, int cubeSlice,
				int nCubeSlice, int typeOfSlice){
  
  IPosition blc(4,0,0,0,0);
  IPosition trc(4,sm_->cImage(model).shape()(0)-1,
		sm_->cImage(model).shape()(1)-1,sm_->cImage(model).shape()(2)-1,
		0);
  int beginChannel=cubeSlice*nchanPerSlice_p;
  int endChannel=beginChannel+nchanPerSlice_p-1;
  if(cubeSlice==(nCubeSlice-1))
    endChannel=sm_->image(model).shape()(3)-1;
  blc(3)=beginChannel;
  trc(3)=endChannel;
  sl_p=Slicer (blc, trc, Slicer::endIsLast);
  SubImage<Complex>* sliceIm= new SubImage<Complex>(sm_->cImage(model), sl_p, true); /// UUU changes to true
  //  cerr << "SliceCube: " << beginChannel << " " << endChannel << endl;
  if(typeOfSlice==0){    
    
    double memoryMB=HostInfo::memoryFree()/1024.0/(5.0*(sm_->numberOfModels()));
    slice.reset(new TempImage<Complex> (TiledShape(sliceIm->shape(),
					     IPosition(4, min(sliceIm->shape()(0)/4, 1000), min(sliceIm->shape()(1)/4, 1000),sliceIm->shape()(2) , 1)), sliceIm->coordinates(), sm_->getMemoryUse() ? memoryMB: 0));
    
 
    //slice->setMaximumCacheSize((sliceIm->shape()[0])*(sliceIm->shape()[1])/4);
    slice->setMaximumCacheSize(sliceIm->shape().product());
    //slice.copyData(sliceIm);
    slice->set(Complex(0.0, 0.0));
    //slice->setCoordinateInfo(sm_->image(model).coordinates());
    delete sliceIm;
  }
  else{
    slice.reset(sliceIm);
  }
  
}

void CubeSkyEquation::sliceCube(SubImage<float>*& slice,
				ImageInterface<float>& image, int cubeSlice, 
				int nCubeSlice){
  
  IPosition blc(4,0,0,0,0);
  IPosition trc(4,image.shape()(0)-1,
		image.shape()(1)-1,image.shape()(2)-1,
		0);
  int beginChannel=cubeSlice*nchanPerSlice_p;
  int endChannel=beginChannel+nchanPerSlice_p-1;
  if(cubeSlice==(nCubeSlice-1))
    endChannel=image.shape()(3)-1;
  blc(3)=beginChannel;
  trc(3)=endChannel;
  sl_p=Slicer(blc, trc, Slicer::endIsLast);
  //writeable if possible
  slice=  new SubImage<float> (image, sl_p, true);
}

VisBuffer& CubeSkyEquation::getSlice(VisBuffer& result,  
				     bool incremental,
				     int cubeSlice, int nCubeSlice) {
  
  int nRow=result.nRow();
  
  result.modelVisCube(); // get the visibility so vb will have it
  VisBuffer vb(result); // method only called using writable VI so no ROVIA
  
  int nmodels=sm_->numberOfModels()/( isNewFTM()? sm_->numberOfTaylorTerms() : 1 );
  bool FTChanged=ftm_p[0]->changed(vb);
  
  // we might need to recompute the "sky" for every single row, but we
  // avoid this if possible.
  internalChangesGet_p=false;  // Does this VB change inside itself?
  firstOneChangesGet_p=false;  // Has this VB changed from the previous one?
  if((ftm_p[0]->name() != "MosaicFT")    && (ftm_p[0]->name() != "PBWProjectFT") &&
     (ftm_p[0]->name() != "AWProjectFT") && (ftm_p[0]->name() != "AWProjectWBFT")) {
    changedSkyJonesLogic(result, firstOneChangesGet_p, internalChangesGet_p);
  }
  
  if(internalChangesGet_p || internalChangesPut_p) {
    if(internalChangesPut_p)
      internalChangesPut_p=false;
    // Yes there are changes within this buffer: go row by row.
    // This will automatically catch a change in the FTMachine so
    // we don't have to check for that.
    
    Matrix<Complex> refres;
    Matrix<Complex> refvb;
    for (int row=0; row<nRow; row++) {
      finalizeGetSlice();
      initializeGetSlice(result, row, false, cubeSlice, 
			 nCubeSlice);
      if(incremental || (nmodels > 1) ){
	for (int model=0; model < nmodels; ++model){
	  ftm_p[model]->get(vb,row);
	  refvb.reference(vb.modelVisCube().xyPlane(row));
	  refres.reference(result.modelVisCube().xyPlane(row));
	  refres += refvb;
	}
      }
      else
	ftm_p[0]->get(result, row);
    }
  }
  else if (FTChanged || firstOneChangesGet_p || firstOneChangesPut_p) {
    if(firstOneChangesPut_p)
      firstOneChangesPut_p=false;
    // This buffer has changed wrt the previous buffer, but
    // this buffer has no changes within it. Again we don't need to
    // check for the FTMachine changing.
    
    finalizeGetSlice();
    initializeGetSlice(result, 0, false, cubeSlice, nCubeSlice);
    if(incremental || (nmodels > 1) ){
      for (int model=0; model < nmodels; ++model){
	ftm_p[model]->get(vb);
	result.modelVisCube()+=vb.modelVisCube();
      }
    }
    else
      ftm_p[0]->get(result);
  }
  else {
    if(incremental || (nmodels >1)  ){
      for (int model=0; model < nmodels; ++model){
	ftm_p[model]->get(vb);
	result.modelVisCube()+=vb.modelVisCube();
      }
    }
    else
      ftm_p[0]->get(result);
  }
  return result;
  
}

void
CubeSkyEquation::finalizeGetSlice(){
  //// place-holders.... there is nothing to do after degridding

  if( ftm_p[0]->name() != "NewMultiTermFT" ) // Added this filter to prevent seg-fault in widebandmosaic regression that started after r30978.
    {
      for (int model=0; model < sm_->numberOfModels(); ++model)
	ftm_p[model]->finalizeToVis();
    }
}

bool
CubeSkyEquation::getFreqRange(ROVisibilityIterator& vi,
                              const CoordinateSystem& coords,
                              int slice, int nslice){
  //bypass this for now
  return false;
    // Enforce that all SPWs are in the same frequency frame.
    //
    // If all the SPWs in the MS are in LSRK frame, we can do data
    // selection (since image is always in LSRK).
    //
    // If not all SPWs in the MS are in the same frequency frame and
    // in LSRK frame, for now, disable data selection since the
    // mapping between image (in LSRK) and MS channels will be time
    // variable.
    VisBufferAutoPtr vb (vi);
    ROScalarMeasColumn<MFrequency> freqFrame=vb->msColumns().spectralWindow().refFrequencyMeas();
    unsigned int nrows=vb->msColumns().spectralWindow().nrow();
    std::string firstString = freqFrame(0).getRefString();
    bool allFramesSame=true;
    for (unsigned int i=0;i<nrows;i++)
        if (freqFrame(i).getRefString() != firstString)
        {allFramesSame = false;break;}

    if (!allFramesSame || (firstString!="LSRK"))
        return false;

    // Only one slice lets keep what the user selected
    if(nslice==1)
        return false;

    double start=0.0; 
    double end=0.0;
    double chanwidth=1.0;
    int specIndex=coords.findCoordinate(Coordinate::SPECTRAL);
    SpectralCoordinate specCoord=coords.spectralCoordinate(specIndex);
    Vector<int>spectralPixelAxis=coords.pixelAxes(specIndex);
    if(nchanPerSlice_p>0){
        specCoord.toWorld(start,double(slice*nchanPerSlice_p)-0.5);
        specCoord.toWorld(end, double(nchanPerSlice_p*(slice+1))+0.5);
        chanwidth=fabs(end-start)/double(nchanPerSlice_p);
    }
    if(end < start){
        double tempoo=start;
        start=end;
        end=tempoo;
    }

    Block<Vector<int> > spwb;
    Block<Vector<int> > startb;
    Block<Vector<int> > nchanb;
    Block<Vector<int> > incrb=blockChanInc_p;
    vi.getSpwInFreqRange(spwb, startb, nchanb, start, end, chanwidth);
    if(spwb.nelements()==0)
        return false;

    //cerr << "Original is " << blockChanStart_p[0] <<  "   " << blockChanWidth_p[0] << "  " <<  blockChanInc_p[0] << "   " 
    //	 <<  blockSpw_p[0] << endl;
    //vi.selectChannel(1, startb[0][0], nchanb[0][0], 1, spwb[0][0]); 
    vi.selectChannel(blockNumChanGroup_p, startb, nchanb, incrb, spwb); 

    return true;

}

void CubeSkyEquation::fixImageScale()
{
  LogIO os(LogOrigin("CubeSkyEquation", "fixImageScale"));
  
  // make a minimum value to ggS
  // This has the same effect as Sault Weighting, but 
  // is implemented somewhat differently.
  // We also keep the fluxScale(mod) images around to
  // undo the weighting.
 
  for (int model=0;model<sm_->numberOfModels()/( isNewFTM()? sm_->numberOfTaylorTerms() : 1 );model++) {

    float ggSMax=0.0;
    {
      
      LatticeExprNode LEN = max( sm_->ggS(model) );
      ggSMax =  max(ggSMax,LEN.getFloat());
    }
    float ggSMin1;
    float ggSMin2;
  
  
    ggSMin1 = ggSMax * constPB_p * constPB_p;
    ggSMin2 = ggSMax * minPB_p * minPB_p;


    if(ej_ || (ftm_p[model]->name() == "MosaicFT") ) {
      
      
      
      /*Don't print this for now
	if (scaleType_p == "SAULT") {
	os << "Using SAULT image plane weighting" << LogIO::POST;
	}
	else {
	os << "Using No image plane weighting" << LogIO::POST;
	}
      */
      sm_->fluxScale(model).removeRegion ("mask0", RegionHandler::Any, false);
      if ((ftm_p[model]->name()!="MosaicFT")) {
	if(scaleType_p=="SAULT"){
	  
	  // Adjust flux scale to account for ggS being truncated at ggSMin1
	  // Below ggSMin2, set flux scale to 0.0
	  // FluxScale * image => true brightness distribution, but
	  // noise increases at edge.
	  // if ggS < ggSMin2, set to Zero;
	  // if ggS > ggSMin2 && < ggSMin1, set to ggSMin1/ggS
	  // if ggS > ggSMin1, set to 1.0
	  
	  sm_->fluxScale(model).copyData( (LatticeExpr<float>) 
					  (iif(sm_->ggS(model) < (ggSMin2), 0.0,
					       sqrt((sm_->ggS(model))/ggSMin1) )) );
	  sm_->fluxScale(model).copyData( (LatticeExpr<float>) 
					  (iif(sm_->ggS(model) > (ggSMin1), 1.0,
					       (sm_->fluxScale(model)) )) );
	  // truncate ggS at ggSMin1
	  sm_->ggS(model).copyData( (LatticeExpr<float>) 
				    (iif(sm_->ggS(model) < (ggSMin1), ggSMin1*(sm_->fluxScale(model)), 
					 sm_->ggS(model)) )
				    );
	  
	}
	
	else{
	  
	  sm_->fluxScale(model).copyData( (LatticeExpr<float>) 
					  (iif(sm_->ggS(model) < (ggSMin2), 0.0,
					       sqrt((sm_->ggS(model))/ggSMax) )) );
	  sm_->ggS(model).copyData( (LatticeExpr<float>) 
				    (iif(sm_->ggS(model) < (ggSMin2), 0.0,
					 sqrt((sm_->ggS(model))*ggSMax) )) );
	  
	}
	
      } else {
	
	int nXX=sm_->ggS(model).shape()(0);
	int nYY=sm_->ggS(model).shape()(1);
	int npola= sm_->ggS(model).shape()(2);
	int nchana= sm_->ggS(model).shape()(3);
	IPosition blc(4,nXX, nYY, npola, nchana);
	IPosition trc(4, nXX, nYY, npola, nchana);
	blc(0)=0; blc(1)=0; trc(0)=nXX-1; trc(1)=nYY-1; 
	
	Vector<float> planeWeightMax(npola*nchana, 0.0);
	//Those damn weights per plane can be wildly different so 
	//deal with it properly here
	for (int j=0; j < npola; ++j){
	  for (int k=0; k < nchana ; ++k){
	    
	    blc(2)=j; trc(2)=j;
	    blc(3)=k; trc(3)=k;
	    Slicer sl(blc, trc, Slicer::endIsLast);
	    SubImage<float> fscalesub(sm_->fluxScale(model), sl, true);
	    SubImage<float> ggSSub(sm_->ggS(model), sl, true);
	    float planeMax;
	    LatticeExprNode LEN = max( ggSSub );
	    planeMax =  LEN.getFloat();
	    planeWeightMax(j*nchana+k)=planeMax;
	    ///////////
	    LatticeExprNode LEN1 = min( ggSSub );
	    os << LogIO::DEBUG1
	       << "Max " << planeMax << " min " << LEN1.getFloat() << LogIO::POST;
	    ////////////
	    ///As we chop the image later...the weight can vary per channel
	    ///lets be conservative and go to 1% of ggsMin2
	    if(planeMax !=0){
	      //cerr << "DOFLAT " << doflat_p << endl;
	      if(doflat_p){
		fscalesub.copyData( (LatticeExpr<float>) 
				    (iif(ggSSub < (ggSMin2/100.0), 
					 0.0, sqrt(ggSSub/planeMax))));
		ggSSub.copyData( (LatticeExpr<float>) 
				 (iif(ggSSub < (ggSMin2/100.0), 0.0, 
				      sqrt(planeMax*ggSSub))));
	      }
	      else{
		fscalesub.copyData( (LatticeExpr<float>) 
				    (iif(ggSSub < (ggSMin2/100.0), 
					 0.0, (ggSSub/planeMax))));
		ggSSub.copyData( (LatticeExpr<float>) 
				 (iif(ggSSub < (ggSMin2/100.0), 0.0, 
				      (planeMax))));
	      }
	      
	     

	      //ggSSub.copyData( (LatticeExpr<Float>) 
	      //		 (iif(ggSSub < (ggSMin2/100.0), 0.0, 
	      //		      planeMax)));
	      
	      
	    }
	  }
	  
	}

	TableRecord info=(sm_->fluxScale(model)).miscInfo();
	info.define("weightMax", planeWeightMax);
	sm_->fluxScale(model).setMiscInfo(info);
	/*
	  
	  ftm_p[model]->getFluxImage(sm_->fluxScale(model));
	  
	  sm_->fluxScale(model).copyData( (LatticeExpr<Float>) 
	  (iif(sm_->ggS(model) < (ggSMin2), 0.0,
	  (sm_->ggS(model)/ggSMax) )) );
	  
	*/
	//}	
      }
      
      //because for usual ft machines a applySJoneInv is done on the gS
      //in the finalizepu tstage...need to understand if its necessary
      /*need to understand that square business
	if( (ft_->name() != "MosaicFT") && (!isPSFWork_p)){
	sm_->gS(model).copyData( (LatticeExpr<Float>) 
	(iif(sm_->fluxScale(model) > 0.0, 
	((sm_->gS(model))/(sm_->fluxScale(model))), 0.0 )) );
	
	}
      */
      ///
      sm_->fluxScale(model).clearCache();
      sm_->ggS(model).clearCache();
    }
    
  }
}

void CubeSkyEquation::tmpWBNormalizeImage(bool& dopsf, const float& pbLimit)
{
  LogIO os(LogOrigin("CubeSkyEquation", "tmpNormalizeImage"));

  if (dopsf) return;

  
  int nCubeSlice;
  // Number of Taylor terms per field
  int ntaylors = sm_->numberOfTaylorTerms();
  isLargeCube(sm_->cImage(0), nCubeSlice);
  
  // PSFs are normalized in makeApproxPSF()
  if(dopsf) ntaylors = 2 * sm_->numberOfTaylorTerms() - 1;
  
  int nfields = sm_->numberOfModels()/ntaylors;
  
  for (int cubeSlice=0; cubeSlice<nCubeSlice;cubeSlice++)
    {
    for (int field=0; field<nfields; field++)
      {
	int baseindex = sm_->getModelIndex(field,0); // field,taylorterm

	SubImage<float> *ggSSliceVec;
	sliceCube(ggSSliceVec, sm_->ggS(baseindex), cubeSlice, nCubeSlice);
	
	for (int taylor=0; taylor < ntaylors; ++taylor)
	  {
	    int index = sm_->getModelIndex(field, taylor);
	    
	    SubImage<float> *gSSliceVec;
	    sliceCube(gSSliceVec, sm_->gS(index), cubeSlice, nCubeSlice);
	    
	    //
	    // If the FTM is NewMultiTermFT and is configure to not
	    // apply PB corrections, don't apply the PB correction
	    // here either.
	    //
	    LatticeExpr<float> le;
	    if ((ft_->name()=="NewMultiTermFT"))
	      {
		if (((NewMultiTermFT *)ft_)->getDOPBCorrection())
		  {
		    ////// PBSQWeight
		    le=LatticeExpr<float>(iif((*ggSSliceVec)>(pbLimit), (*gSSliceVec)/(sqrt(*ggSSliceVec)), 0.0)); // The negative sign is in FTM::normalizeImage()
		    ///// PBWeight
		    //le=LatticeExpr<Float>(iif((*ggSSliceVec)>(pbLimit), (*gSSliceVec)/((*ggSSliceVec)), 0.0)); // The negative sign is in FTM::normalizeImage()
		    gSSliceVec->copyData(le);
		  }
	      }
	    else
	      {
		////// PBSQWeight
		le=LatticeExpr<float>(iif((*ggSSliceVec)>(pbLimit), (*gSSliceVec)/(sqrt(*ggSSliceVec)), 0.0)); // The negative sign is in FTM::normalizeImage()
		////// PBWeight
		//le=LatticeExpr<Float>(iif((*ggSSliceVec)>(pbLimit), (*gSSliceVec)/((*ggSSliceVec)), 0.0)); // The negative sign is in FTM::normalizeImage()
		gSSliceVec->copyData(le);
	      }
	    
	    // if (dopsf) 
	    // 	{
	    // 	  storeImg(String("thePSF.im"), *gSSliceVec);
	    // 	  storeImg(String("thePB.im"), *ggSSliceVec);
	    // 	}		  
	   delete gSSliceVec;
	   
	  }
	  delete ggSSliceVec;

      }
    }

}
} //# NAMESPACE CASA - END
