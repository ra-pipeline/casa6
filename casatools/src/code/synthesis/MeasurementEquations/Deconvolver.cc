#include <string>
#include <memory>
//# DOdeconvolver.cc: this implements the deconvolver DO 
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//# $Id: DOdeconvolver.cc,v 19.16 2005/12/06 20:18:50 wyoung Exp $

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/ArrayMath.h>

#include <casacore/casa/Logging.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/Containers/Record.h>

#include <casacore/tables/TaQL/TableParse.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/TableLock.h>
#include <casacore/tables/TaQL/ExprNode.h>

#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/Fallible.h>

#include <casacore/casa/BasicSL/Constants.h>

#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <casacore/casa/Arrays/ArrayMath.h>

#include <casacore/measures/Measures/Stokes.h>
#include <casacore/casa/Quanta/UnitMap.h>
#include <casacore/casa/Quanta/UnitVal.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <components/ComponentModels/ComponentList.h>
#include <components/ComponentModels/GaussianShape.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/casa/Quanta/MVEpoch.h>
#include <casacore/measures/Measures/MEpoch.h>

#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <casacore/lattices/LEL/LatticeExpr.h> 
#include <casacore/lattices/LatticeMath/LatticeFFT.h> 
#include <casacore/lattices/LatticeMath/LatticeCleaner.h> 
#include <casacore/lattices/LatticeMath/LatticeCleanProgress.h> 
#include <casacore/lattices/LatticeMath/LatticeConvolver.h> 
#include <casacore/lattices/Lattices/TiledLineStepper.h> 
#include <casacore/lattices/Lattices/LatticeStepper.h> 
#include <casacore/lattices/Lattices/LatticeNavigator.h> 
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/lattices/Lattices/SubLattice.h>
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LRegions/LCSlicer.h>

#include <imageanalysis/ImageAnalysis/ComponentImager.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/ImageSummary.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/images/Images/ImageRegrid.h>
#include <casacore/images/Images/ImageInfo.h>

#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/coordinates/Coordinates/Projection.h>

#include <synthesis/MeasurementComponents/ClarkCleanImageSkyModel.h>
#include <synthesis/MeasurementEquations/CEMemProgress.h>
#include <synthesis/MeasurementEquations/CEMemModel.h>
#include <synthesis/MeasurementEquations/ClarkCleanLatModel.h>
#include <synthesis/MeasurementEquations/ClarkCleanProgress.h>
#include <synthesis/DataSampling/ImageDataSampling.h>
#include <synthesis/MeasurementEquations/LatConvEquation.h>
#include <synthesis/MeasurementEquations/IPLatConvEquation.h>
#include <synthesis/MeasurementEquations/Deconvolver.h>
#include <synthesis/MeasurementEquations/Imager.h>
#include <synthesis/MeasurementEquations/ImageMSCleaner.h>
#include <synthesis/MeasurementEquations/ImageNACleaner.h>


#include <sstream>

#include <casacore/casa/namespace.h>
// Implementation comment:
// There are two different philosophies active here:
// ClarkCleanLatModel and CEMemModel are evolutionarily related and
// "solve" a LinearEquation (in this case, a LatticeConvolutionEqaution).
// The LatticeCleaner, which performs Hogbom and MultiScale Cleans,
// has no knowledge of the LatticeConvolutionEqaution (LatConvEquation), 
// but carries the PSF and DIRTY around inside itself.
using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

Deconvolver::Deconvolver() 
  : dirty_p(0),
    psf_p(0), 
    convolver_p(0), 
    cleaner_p( ), 
    mt_nterms_p(-1), 
    mt_cleaner_p(), 
    mt_valid_p(false)
{

  defaults();
};

void Deconvolver::defaults() 
{
  mode_p="none";
  beamValid_p=false;
  scalesValid_p=false;
  beam_p = GaussianBeam();
  residEqn_p = 0;
  latConvEqn_p = 0;
  cleaner_p = 0;
  dirtyName_p = "";
  psfName_p = "";
  nx_p=0; ny_p=0; npol_p=0; nchan_p=0;
  fullPlane_p=false;
}

Deconvolver::Deconvolver(const std::string& dirty, const std::string& psf)
  : dirty_p(0), psf_p(0), convolver_p(0), cleaner_p( ), naCleaner_p(nullptr),
     mt_nterms_p(-1), mt_cleaner_p(), mt_valid_p(false)
{
  LogIO os(LogOrigin("Deconvolver", "Deconvolver(String& dirty, Strong& psf)", WHERE));
  defaults();
  open(dirty, psf);
}

Deconvolver::Deconvolver(const Deconvolver &other)
  : dirty_p(0), psf_p(0), convolver_p(0), cleaner_p( ), naCleaner_p(nullptr),
    mt_nterms_p(-1), mt_cleaner_p(), mt_valid_p(false)
{
  defaults();
  open(other.dirty_p->table().tableName(), other.psf_p->table().tableName());
}

Deconvolver &Deconvolver::operator=(const Deconvolver &other)
{
  if(this != &other){
    if (dirty_p ) {
      *dirty_p = *(other.dirty_p);
    }
    if (psf_p ) {
      *psf_p = *(other.psf_p);
    }
    if (convolver_p && this != &other) {
      *convolver_p = *(other.convolver_p);
    }
    if ((cleaner_p != nullptr) ) {
      *cleaner_p = *(other.cleaner_p);
    }
    if(naCleaner_p)
      *naCleaner_p=*(other.naCleaner_p);
  }
  return *this;
}

Deconvolver::~Deconvolver()
{
  if (psf_p) {
    delete psf_p;
  }
  psf_p = 0;
  if (convolver_p) {
    delete convolver_p;
  }
  convolver_p = 0;
  /*if (cleaner_p) {
    delete cleaner_p;
  }
  cleaner_p = 0;
  */
  if (dirty_p) {
    delete dirty_p;
  }
  dirty_p = 0;
}

bool Deconvolver::open(const std::string& dirty, const std::string& psf, bool warn)
{
  LogIO os(LogOrigin("Deconvolver", "open()", WHERE));
  

  try {
    if (dirty_p) delete dirty_p;  dirty_p = 0;
    dirty_p = new PagedImage<float>(dirty);
    AlwaysAssert(dirty_p, AipsError);
    nx_p=dirty_p->shape()(0);
    ny_p=dirty_p->shape()(1);
    dirty_p->setMaximumCacheSize(2*nx_p*ny_p);
    dirty_p->setCacheSizeInTiles(10000);

    if(dirty_p->shape().nelements()==3){
      findAxes();
      if (chanAxis_p > 0)
	nchan_p=dirty_p->shape()(chanAxis_p);
      else
	nchan_p=0;
    }
    if(dirty_p->shape().nelements()==4){
      findAxes();
      npol_p=dirty_p->shape()(polAxis_p);
      nchan_p=dirty_p->shape()(chanAxis_p);
    }
    dirtyName_p =  dirty_p->table().tableName();
    
    if (psf_p) delete psf_p;  psf_p = 0;
    if (psf == ""){
    	if(warn) {
    		os << LogIO::WARN
    			<< "No psf given; please define one before deconvolving" << LogIO::POST;
    		os << LogIO::WARN
    			<< "Use the function open with the psf" << LogIO::POST;
    	}
    	return true;
    }
    else{
      psf_p = new PagedImage<float>(psf);
      AlwaysAssert(psf_p, AipsError);
      psfName_p   =  psf_p->table().tableName();    
      psf_p->setMaximumCacheSize(2*nx_p*ny_p);
      psf_p->setCacheSizeInTiles(10000);
      
      try{
	os << "Fitting PSF" << LogIO::POST;
	fitpsf(psf, beam_p);
	if(! beam_p.isNull()) {
	  os << "  Fitted beam is valid"<< LogIO::POST;
	}
	else {
	  os << LogIO::WARN << "Fitted beam is invalid: please set using setbeam"
	     << LogIO::POST;
	}
	beamValid_p=true;
	
      } catch (AipsError x) {
	os << LogIO::WARN << "Fitted beam is invalid: please set using setbeam"
	   << LogIO::POST;
      } 
      
      if((psf_p->shape()(0) != nx_p) || psf_p->shape()(1) != ny_p){
	
	os << LogIO::SEVERE 
	   << "PSF and Image does not have the same XY shape" << LogIO::POST;
	os << LogIO::SEVERE
	   << "You may wish to regrid the PSF to the same shape as the dirty image" 
	   << LogIO::POST;
      return false;

      } 
      
      try {
	os << "Making Lattice convolver" << LogIO::POST;
	if (convolver_p) {
	  delete convolver_p;
	}
	
	//      convolver_p = new LatticeConvolver<Float>(*psf_p);
	//      AlwaysAssert(convolver_p, AipsError);
	
	if (residEqn_p) {
	  delete residEqn_p;
	}
	residEqn_p = 0;
	
	if (latConvEqn_p) {
	  delete latConvEqn_p;
	}
	latConvEqn_p = 0;
	
	os << "Making Image cleaner" << LogIO::POST;
	//if (cleaner_p) delete cleaner_p;
	cleaner_p.reset(new ImageMSCleaner(*psf_p, *dirty_p));
	naCleaner_p=make_shared<ImageNACleaner>(*psf_p, *dirty_p);
	if(nchan_p<=1){
	  convolver_p = new LatticeConvolver<float>(*psf_p);
	}
	else{
	  if(npol_p > 0 ){
	    IPosition blc(4, 0, 0, 0, 0);
	    IPosition trc(4, nx_p-1, ny_p-1, 0, 0);
	    trc(polAxis_p)=npol_p-1;
	    Slicer sl(blc, trc, Slicer::endIsLast);
	    SubImage<float> psfSub(*psf_p, sl, true);  
	    convolver_p = new LatticeConvolver<float>(psfSub);
	    AlwaysAssert(convolver_p, AipsError);
	  }
	  else{
	    IPosition blc(3, 0, 0, 0);
	    IPosition trc(3, nx_p-1, ny_p-1, 0);
	    Slicer sl(blc, trc, Slicer::endIsLast);
	    //SubImage<Float> dirtySub(*dirty_p, sl, true);
	    SubImage<float> psfSub(*psf_p, sl, true);
	    convolver_p = new LatticeConvolver<float>(psfSub);
	    AlwaysAssert(convolver_p, AipsError);
	  }
	  
	}
	AlwaysAssert(cleaner_p != nullptr, AipsError);
	
	return true;

      } catch (AipsError x) {
	os << LogIO::SEVERE << "Caught Exception: "<< x.getMesg() << LogIO::POST;
	return false;
      } 
    }
  }
  catch (AipsError y){
    throw(y);
  }
}

bool Deconvolver::reopen()
{
  LogIO os(LogOrigin("Deconvolver", "reopen()", WHERE));
  try {
    if (dirtyName_p != "" && psfName_p != "") {
      return (open(dirtyName_p, psfName_p));
    } else {
      return false;
    }
  }  catch (AipsError x) {
    dirty_p->table().unlock();
    psf_p->table().unlock();
    os << LogIO::SEVERE << "Caught Exception: "<< x.getMesg() << LogIO::POST;
    return false;
  } 
  return false;
}

// Fit the psf. If psf is blank then make the psf first.
bool Deconvolver::fitpsf(const std::string& psf, GaussianBeam& beam)
{
  if(!valid()) return false;
  
  LogIO os(LogOrigin("Deconvolver", "fitpsf()", WHERE));
  
  try {
    
    os << "Fitting to psf" << LogIO::POST;

    if(psf=="") {
      os << LogIO::SEVERE << "Need a psf name" << LogIO::POST;
      return false;
    }
    
    PagedImage<float> psfImage(psf);
    StokesImageUtil::FitGaussianPSF(psfImage, beam);
    beam_p = beam;
    beamValid_p=true;
    
    os << "  Beam fit: " << beam_p.getMajor("arcsec") << " by "
       << beam_p.getMinor("arcsec") << " (arcsec) at pa "
       << beam_p.getPA(Unit("deg")) << " (deg) " << endl;
    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  return true;
}

bool Deconvolver::close()
{
  if(!valid()) return false;
  if (detached()) return true;
  LogIO os(LogOrigin("Deconvolver", "close()", WHERE));
  
  os << "Closing images and detaching from Deconvolver" << LogIO::POST;
  if(psf_p) delete psf_p; psf_p = 0;
  if(dirty_p) delete dirty_p; dirty_p = 0;
  if (convolver_p) delete convolver_p; convolver_p = 0;
  if (residEqn_p) delete  residEqn_p;  residEqn_p = 0;
  if (latConvEqn_p) delete latConvEqn_p; latConvEqn_p = 0;

  return true;
}

std::string Deconvolver::dirtyname() const
{
  if (detached()) {
    return "none";
  }
  return dirty_p->table().tableName();
}

std::string Deconvolver::psfname() const
{
  if (detached()) {
    return "none";
  }
  return psf_p->table().tableName();
}

bool Deconvolver::summary() const
{
  if(!valid()) return false;
  LogOrigin OR("Deconvolver", "Deconvolver::summary()",  WHERE);
  
  LogIO los(OR);
  
  try {
    
    los << "Summary of dirty image" << LogIO::POST;
    dirty_p->table().lock();
    {
       ImageSummary<float> ims(*dirty_p);
       ims.list(los);
    }
    
    los << endl << state() << LogIO::POST;
    dirty_p->table().unlock();

    los << "Summary of PSF" << LogIO::POST;
    psf_p->table().lock();
    {
       ImageSummary<float> psfs(*psf_p);
       psfs.list(los);
    }
    
    los << "Summary of scales" << LogIO::POST;
    if(scalesValid_p) {
      los << "Scales set" << LogIO::POST;
    }
    else {
      los << "Scales not set" << LogIO::POST;
    }

    los << endl << state() << LogIO::POST;
    psf_p->table().unlock();
    return true;
  } catch (AipsError x) {
    los << LogIO::SEVERE << "Caught Exception: " << x.getMesg()
	<< LogIO::POST;
    dirty_p->table().unlock();
    psf_p->table().unlock();
    return false;
  } 
  
  return true;
}

std::string Deconvolver::state() const
{
  std::ostringstream os;
  
  try {
    os << "General: " << endl;
    if(dirty_p != 0){
      os << "  Dirty image is " << dirty_p->table().tableName() << endl; 
      dirty_p->table().unlock();
    }
    if(psf_p !=0){
      os << "  PSF         is " << psf_p->table().tableName() << endl;
      psf_p->table().unlock();
    }
    if(beamValid_p) {
      os << "  Beam fit: " << beam_p.getMajor("arcsec") << " by "
	 << beam_p.getMinor("arcsec") << " (arcsec) at pa "
	 << beam_p.getPA(Unit("deg")) << " (deg) " << endl;
    }
    else {
      os << "  Beam fit is not valid" << endl;
    }
    
  } catch (AipsError x) {
    LogOrigin OR("Deconvolver", "Deconvolver::state()", WHERE); 
    LogIO los(OR);
    los << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::POST;
    dirty_p->table().unlock();
    psf_p->table().unlock();
  } 
  return os.str();
}

// Restore: at least one model must be supplied
bool Deconvolver::restore(const std::string& model, const std::string& image,
			  GaussianBeam& mbeam)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "restore()", WHERE));
  
  dirty_p->table().lock();
  psf_p->table().lock();
  try {
    
    // Validate the names
    if(model=="") {
      os << LogIO::SEVERE << "Need a model"
	 << LogIO::POST;
      return false;
    }
    
    std::string imagename(image);
    if(imagename=="") imagename=model+".restored";
    removeTable(imagename);
    if(!clone(model, imagename)) return false;
    
    // Smooth all the images and add residuals
    PagedImage<float> modelImage0(model);

//
    TiledShape tShape(dirty_p->shape());
    ImageInterface<float>* modelImage_p = new TempImage<float>(tShape, dirty_p->coordinates());
//
    ImageRegrid<float> regridder;
    Vector<double> locate;
    bool missedIt = regridder.insert(*modelImage_p, locate, modelImage0);
    //cerr << "missedIt " << missedIt << endl;
    if (!missedIt) {
      os << LogIO::SEVERE << "Problem in getting model Image on correct grid " << LogIO::POST;
    }

    PagedImage<float> imageImage(modelImage_p->shape(),
				 modelImage_p->coordinates(),
				 image);

    TempImage<float> dirtyModelImage(modelImage_p->shape(),modelImage_p->coordinates());
    //imageImage.copyData(*modelImage_p);
    if(! mbeam.isNull()) {
      os << "  Using specified beam: " << mbeam.getMajor("arcsec") << " by "
	 << mbeam.getMinor("arcsec") << " (arcsec) at pa "
	 << mbeam.getPA(Unit("deg")) << " (deg) " << LogIO::POST;
      //StokesImageUtil::Convolve(imageImage, mbeam, false);
    }
    else {
      if(! beam_p.isNull()) {
	os << "  Using fitted beam: " << beam_p.getMajor("arcsec") << " by "
	   << beam_p.getMinor("arcsec") << " (arcsec) at pa "
	   << beam_p.getPA(Unit("deg")) << " (deg) " << LogIO::POST;
	//StokesImageUtil::Convolve(imageImage, beam_p, false);
	mbeam = beam_p;
      }
      else {
	os << LogIO::SEVERE << "Restoring beam not specified" << LogIO::POST;
	return false;
      }
    }
    //Model * restoring beam 
    {
      IPosition convshp=modelImage_p->shape();
      convshp[0]=nx_p; convshp[1]=ny_p;
      for (unsigned int k=2; k< convshp.nelements(); ++k) convshp[k]=1;
      TempImage<float> gaussim(convshp, modelImage_p->coordinates());
      gaussim.set(0.0);
      ImageInfo ii = gaussim.imageInfo();
      ii.setRestoringBeam(mbeam);
      gaussim.setImageInfo(ii);
      gaussim.setUnits(Unit("Jy/beam"));    
      putGaussian(gaussim, mbeam);
      //////////////////////
      //PagedImage<Float>xx(gaussim.shape(), gaussim.coordinates(), "tempGauss");
      //xx.copyData(gaussim);
      //////////////////
      LatticeConvolver<float> lc(gaussim);
      lc.linear(imageImage, *modelImage_p);
    }
    // PSF * Model    
    convolver_p->circular(dirtyModelImage, *modelImage_p);

    // Smoothed + Dirty - PSF * Model
    imageImage.copyData(LatticeExpr<float>(imageImage+*dirty_p - dirtyModelImage));
    {
      ImageInfo ii = imageImage.imageInfo();
      ii.setRestoringBeam(mbeam);
      imageImage.setImageInfo(ii);
      imageImage.setUnits(Unit("Jy/beam"));
    }

    dirty_p->table().unlock();
    psf_p->table().unlock();
    if (modelImage_p != & modelImage0) {
      delete modelImage_p;
    }
    return true;
  } catch (AipsError x) {
    dirty_p->table().unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::POST;
  } 
  dirty_p->table().unlock();
  return true;
}

// Residual
bool Deconvolver::residual(const std::string& model, const std::string& image)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "residual()", WHERE));
  
  dirty_p->table().lock();
  psf_p->table().lock();
  try {
    
    // Validate the names
    if(model=="") {
      os << LogIO::SEVERE << "Need a model"
	 << LogIO::POST;
    }
    
    std::string imagename(image);
    if(imagename=="") imagename=model+".residual";
    removeTable(imagename);
    if(!clone(dirty_p->table().tableName(), imagename)) return false;
    
    // Smooth all the images and add residuals
    
    // modelImage_p is a pointer to an image with the model data in it, but the
    // shape of the dirty image
    PagedImage<float> modelImage0(model);

    TiledShape tShape(dirty_p->shape());
    ImageInterface<float>* modelImage_p = new TempImage<float>(tShape, dirty_p->coordinates());
//
    ImageRegrid<float> regridder;
    Vector<double> locate;
    bool missedIt = regridder.insert(*modelImage_p, locate, modelImage0);
    if (!missedIt) {
      os << LogIO::SEVERE << "Problem in getting model Image on correct grid " << LogIO::POST;
    }

    PagedImage<float> imageImage(modelImage_p->shape(),
				 modelImage_p->coordinates(),
				 image);
    // PSF * Model    
    convolver_p->circular(imageImage, *modelImage_p);

    // Dirty - PSF * Model
    imageImage.copyData(LatticeExpr<float>(*dirty_p-imageImage));
    imageImage.setUnits(Unit("Jy/beam"));
    
    dirty_p->table().unlock();
    psf_p->table().unlock();
    if (modelImage_p != & modelImage0) {
      delete modelImage_p;
    }
    return true;
  } catch (AipsError x) {
    dirty_p->table().unlock();
    psf_p->table().unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::POST;
  } 
  dirty_p->table().unlock();
  psf_p->table().unlock();
  return true;
}

// Make an empty image
bool Deconvolver::make(const std::string& model)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "make()", WHERE));
  
  dirty_p->table().lock();
  try {
    
    // Make an image with the required shape and coordinates
    std::string modelName(model);
    if(modelName=="") modelName=dirty_p->table().tableName()+".model";
    os << "Making empty image: " << model << LogIO::POST;
    
    removeTable(modelName);
    PagedImage<float> modelImage(dirty_p->shape(),
				 dirty_p->coordinates(), model);
    modelImage.set(0.0);
    
    modelImage.table().tableInfo().setSubType("GENERIC");
    modelImage.setUnits(Unit("Jy/pixel"));
    dirty_p->table().unlock();
    return true;
  } catch (AipsError x) {
    dirty_p->table().unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  dirty_p->table().unlock();
  return true;
};


// Make an empty image, but with only ONE STOKES pixel
bool Deconvolver::make1(const std::string& model)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "make1()", WHERE));
  
  dirty_p->table().lock();
  try {
    
    // Make an image with the required shape and coordinates
    std::string modelName(model);
    if(modelName=="") modelName=dirty_p->table().tableName()+".model";
    os << "Making empty image: " << model << LogIO::POST;
    
    removeTable(modelName);
    IPosition newshape = dirty_p->shape();
    newshape(2) = 1;
    PagedImage<float> modelImage(newshape,
				 dirty_p->coordinates(), model);
    modelImage.set(0.0);
    
    modelImage.table().tableInfo().setSubType("GENERIC");
    modelImage.setUnits(Unit("Jy/pixel"));
    dirty_p->table().unlock();
    return true;
  } catch (AipsError x) {
    dirty_p->table().unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  dirty_p->table().unlock();
  return true;
};


// Make an empty image, modeled in templateImage
bool Deconvolver::make(const std::string& model, ImageInterface<float>& templateImage)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "make()", WHERE));
  
  try {
    
    // Make an image with the required shape and coordinates
    std::string modelName(model);

    os << "Making empty image: " << model << LogIO::POST;
        removeTable(modelName);
    PagedImage<float> modelImage(templateImage.shape(),
				 templateImage.coordinates(), model);
    modelImage.set(0.0);
    
    modelImage.table().tableInfo().setSubType("GENERIC");
    modelImage.setUnits(Unit("Jy/pixel"));
    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  return true;
};


SubImage<float>* 
Deconvolver::innerQuarter(PagedImage<float>& in)
{

  IPosition blc(in.shape().nelements(), 0);
  IPosition trc(in.shape()-1);
  for (int i=0;i<int(in.shape().nelements());i++) {
    blc(i)=in.shape()(i)/4;
    trc(i)=blc(i)+in.shape()(i)/2-1;
    if(trc(i)<0) trc(i)=1;
  }
  LCSlicer quarter(blc, trc);
  SubImage<float>* si = new SubImage<float>(in, quarter, true);
  return si;
};


SubImage<float>* 
Deconvolver::allQuarters(PagedImage<float>& in)
{
  SubImage<float>* si = new SubImage<float>(in, true);
  return si;
};

bool Deconvolver::smooth(const std::string& model,
			 const std::string& image,
			 GaussianBeam& mbeam,
			 bool normalizeVolume)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "smooth()", WHERE));
  
  dirty_p->table().lock();
  try {
    
    os << "Smoothing image" << LogIO::POST;
    
    if(model=="") {
      os << LogIO::SEVERE << "Need a name for model " << LogIO::POST;
      return false;
    }
    
    if(mbeam.getMajor().getValue()==0.0) {
      if(beamValid_p) {
	os << "Using previous beam fit" << LogIO::POST;
	mbeam = beam_p;

      }
      else {
	os << LogIO::SEVERE << "Specified beam is invalid" << LogIO::POST;
      }
    }
    
    // Smooth all the images
    PagedImage<float> modelImage(model);
    PagedImage<float> imageImage(modelImage.shape(),
				 modelImage.coordinates(),
				 image);
//
    imageImage.copyData(modelImage);
    StokesImageUtil::Convolve(imageImage, mbeam, normalizeVolume);
    {
      ImageInfo ii = imageImage.imageInfo();
      ii.setRestoringBeam(mbeam);
      imageImage.setImageInfo(ii);
      imageImage.setUnits(Unit("Jy/beam"));
    }

    dirty_p->table().unlock();
    psf_p->table().unlock();
    return true;
  } catch (AipsError x) {
    dirty_p->table().unlock();
    psf_p->table().unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  dirty_p->table().unlock();
  psf_p->table().unlock();
  return true;
}
//will clean casa axes order images 
bool Deconvolver::clarkclean(const int niter, 
			     const float gain, const Quantity& threshold, 
			     const std::string& model, const std::string& maskName,
			     float& maxresidual, int& iterused,
			     float cycleFactor){

  bool retval=false;
  double thresh=threshold.get("Jy").getValue();
  std::string imagename(model);
  // Make first image with the required shape and coordinates only if
  // it doesn't exist yet. Otherwise we'll throw an exception later
  if(imagename=="") imagename=dirty_p->table().tableName()+".clarkclean";
  if(!Table::isWritable(imagename)) {
    make(imagename);
  }
  PagedImage<float> modelImage(imagename);
  bool hasMask=false;
  if(maskName !="")
    hasMask=Table::isReadable(maskName);
  if(hasMask){
    PagedImage<float> mask(maskName);
    retval=ClarkCleanImageSkyModel::clean(modelImage, *dirty_p, *psf_p, mask, maxresidual, iterused, gain, niter, thresh, cycleFactor, true, true); 
  }
  else{
    ImageInterface<float> *tmpMask=0;
    retval=ClarkCleanImageSkyModel::clean(modelImage, *dirty_p, *psf_p, *tmpMask, maxresidual, iterused, gain, niter, thresh, cycleFactor, false, true); 
  }
    
  return retval;
}
// Clean algorithm
bool Deconvolver::clarkclean(const int niter, 
			     const float gain, const Quantity& threshold, 
			     const bool displayProgress, 
			     const std::string& model, const std::string& maskName,
			     const int histBins, 
			     const Vector<int>& vi_psfPatchSize, const float maxExtPsf,
			     const float speedUp, int maxNumPix,
			     const int maxNumMajorCycles,
			     const int maxNumMinorIterations)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "clarkclean()", WHERE));
  
  IPosition psfPatchSize(vi_psfPatchSize);


  dirty_p->table().lock();
  psf_p->table().lock();

  std::string imagename(model);
  // Make first image with the required shape and coordinates only if
  // it doesn't exist yet. Otherwise we'll throw an exception later
  if(imagename=="") imagename=dirty_p->table().tableName()+".clarkclean";
  if(!Table::isWritable(imagename)) {
    make(imagename);
  }
  PagedImage<float> modelImage(imagename);
  ClarkCleanProgress *ccpp = 0;

  {
    std::ostringstream oos;
    oos << "Clean gain = " <<gain<<", Niter = "<<niter<<", Threshold = "
	<<threshold;                              ;
    os << oos.str() << LogIO::POST;
  }
  {
    std::ostringstream oos;
    oos << "nHhistBins = "
	<<histBins << ", maxExtPsf = "<<maxExtPsf<<", psfPatchSize = "
	<<psfPatchSize<<", maxNumPix = "<<maxNumPix;
    os << oos.str() << LogIO::POST;
  }
  {
    std::ostringstream oos;
    oos << "Speedup Factor = "<<speedUp<<", maxMajorCycles = "
	<< maxNumMajorCycles<<", maxMinorIterations = "<<maxNumMinorIterations;
    os << oos.str() << LogIO::POST;
  }
  
  os << "Cleaning image using Clark Clean algorithm" << LogIO::POST;
  

  

  
  try {    
    if(model=="") {
      os << LogIO::SEVERE << "Need a name for model " << LogIO::POST;
      return false;
    }
    PagedImage<float> *mask = 0;
    bool isCubeMask=false;
 
    int xbeg, xend, ybeg, yend;
    //default clean box
    xbeg=nx_p/4; 
    xend=3*nx_p/4-1;
    ybeg=ny_p/4; 
    yend=3*ny_p/4-1;

   // Deal with mask
    if (maskName != "") {
      if( Table::isReadable(maskName)) {
	mask= new PagedImage<float>(maskName);
	if (chanAxis_p < int(mask->shape().nelements())){
	  if (mask->shape()(chanAxis_p) > 1) 
	    isCubeMask=true;
	}
	checkMask(*mask, xbeg, xend, ybeg, yend);
	AlwaysAssert(mask, AipsError);

      } else {
	os << LogIO::SEVERE << "Mask "<< mask<<" is not readable" << LogIO::POST;
      }
    }
    SubImage<float> *maskSub=0;
    IPosition blc(2,xbeg,ybeg);
    IPosition trc(2,xend,yend);
    bool result=false;
    if(nchan_p >=1){
      for (int k=0; k<nchan_p; ++k){
	os<< "Cleaning channel " << k+1 << LogIO::POST;
	if(npol_p > 0 ){
	  blc.resize(4);
	  blc(chanAxis_p)=k;
	  blc(polAxis_p)=0;
	  trc.resize(4);
	  trc(polAxis_p)=npol_p-1;
	  trc(chanAxis_p)=k;
	  
	}
	else{
	  blc.resize(3);
	  trc.resize(3);  
	  blc(chanAxis_p)=k;
	  trc(chanAxis_p)=k;
	  
	}
      
	
	
	Slicer sl(blc, trc, Slicer::endIsLast);
	SubImage<float> psfSub;

	if(mask != 0){
	  if( (isCubeMask) || (!isCubeMask && maskSub == 0 )){
	    if(maskSub !=0 ) delete maskSub;
	    blc(0)=0; blc(1)=0;
	    trc(0)=nx_p-1; trc(1)=ny_p-1;
	    sl=Slicer(blc, trc, Slicer::endIsLast);
	    maskSub=new SubImage<float> (*mask,sl,false);
	    checkMask(*maskSub, xbeg, xend, ybeg, yend);
	    blc(0)=xbeg; blc(1)=ybeg;
	    trc(0)=xend; trc(1)=yend;
	    sl =Slicer(blc, trc, Slicer::endIsLast);
	    delete maskSub;
	    maskSub=new SubImage<float> (*mask,sl,false);
	  }
	}

   
	SubImage<float> dirtySub(*dirty_p, sl, true);
	SubImage<float> modelSub(modelImage,sl,true);
	IPosition blc_psf=blc; IPosition trc_psf=trc;
	if(psf_p->shape().nelements() != dirty_p->shape().nelements()){
	  blc_psf.resize(psf_p->shape().nelements());
	  trc_psf.resize(psf_p->shape().nelements());
	}
	blc_psf(0)=0; blc_psf(1)=0;
	trc_psf(0)=nx_p-1; trc_psf(1)=ny_p-1;
	sl=Slicer(blc_psf, trc_psf, Slicer::endIsLast);
	psfSub=SubImage<float>(*psf_p, sl, true);
	
	ClarkCleanLatModel myClarkCleaner(modelSub);
	if(mask !=0 )
	  myClarkCleaner.setMask(*maskSub);
	
	myClarkCleaner.setNumberIterations(niter);
	if (maxNumMajorCycles > 0 ) 
	  myClarkCleaner.setMaxNumberMajorCycles((unsigned int)maxNumMajorCycles);
	if (maxNumMinorIterations > 0 ) 
	  myClarkCleaner.setMaxNumberMinorIterations((unsigned int)maxNumMinorIterations); 
	
	myClarkCleaner.setGain(gain);
	double d_thresh = threshold.getValue("Jy");
	myClarkCleaner.setThreshold((float)d_thresh);
	
	myClarkCleaner.setPsfPatchSize(psfPatchSize);
	myClarkCleaner.setHistLength((unsigned int)histBins); 
	myClarkCleaner.setMaxExtPsf(maxExtPsf); 
	myClarkCleaner.setSpeedup(speedUp); 
	
	if (maxNumPix == 0) 
	  maxNumPix = (int)(modelImage.shape().product()*0.04);
	myClarkCleaner.setMaxNumPix((unsigned int)maxNumPix);
	
	//Now actually do the clean
	if (displayProgress) {
	  ccpp = new ClarkCleanProgress ();
	  myClarkCleaner.setProgress(*ccpp);
	}
	if(latConvEqn_p !=0) delete latConvEqn_p;
	latConvEqn_p=0;
	latConvEqn_p = new LatConvEquation (psfSub, dirtySub);
	result=myClarkCleaner.solve(*latConvEqn_p);
      }
    }
    else{
      IPosition blc(modelImage.shape().nelements(),0);
      int elem= npol_p >0 ? npol_p:0;
      IPosition trc(modelImage.shape().nelements(),elem);
      blc(0)=xbeg; blc(1)=ybeg;
      trc(0)=xend; trc(1)=yend;
      Slicer sl(blc, trc, Slicer::endIsLast);
      SubImage<float> maskSub;
      SubImage<float> dirtySub(*dirty_p, sl, true);
      SubImage<float> modelSub(modelImage,sl,true);
      if(psf_p->shape().nelements() != dirty_p->shape().nelements()){
	blc.resize(psf_p->shape().nelements());
	trc.resize(psf_p->shape().nelements());
      }
      blc(0)=0; blc(1)=0;
      trc(0)=nx_p-1; trc(1)=ny_p-1;
      sl=Slicer(blc, trc, Slicer::endIsLast);
      SubImage<float> psfSub(*psf_p, sl, true);
      
      ClarkCleanLatModel myClarkCleaner(modelSub);
      if(mask !=0 ){
	maskSub= SubImage<float>(*mask, sl, false);
	myClarkCleaner.setMask(maskSub);
      }

      myClarkCleaner.setNumberIterations(niter);
      if (maxNumMajorCycles > 0 ) 
	myClarkCleaner.setMaxNumberMajorCycles((unsigned int)maxNumMajorCycles);
      if (maxNumMinorIterations > 0 ) 
	myClarkCleaner.setMaxNumberMinorIterations((unsigned int)maxNumMinorIterations); 
    
      myClarkCleaner.setGain(gain);
      double d_thresh = threshold.getValue("Jy");
      myClarkCleaner.setThreshold((float)d_thresh);
  
      myClarkCleaner.setPsfPatchSize(psfPatchSize);
      myClarkCleaner.setHistLength((unsigned int)histBins); 
      myClarkCleaner.setMaxExtPsf(maxExtPsf); 
      myClarkCleaner.setSpeedup(speedUp); 
  
      if (maxNumPix == 0) 
	maxNumPix = (int)(modelImage.shape().product()*0.04);
      myClarkCleaner.setMaxNumPix((unsigned int)maxNumPix);

      //Now actually do the clean
      if (displayProgress) {
	ccpp = new ClarkCleanProgress ();
	myClarkCleaner.setProgress(*ccpp);
      }
      latConvEqn_p = new LatConvEquation (psfSub, dirtySub);
      result=myClarkCleaner.solve(*latConvEqn_p);
    }
    dirty_p->table().unlock();
    psf_p->table().unlock();
    if (ccpp != 0) { delete ccpp; ccpp = 0;}
    delete latConvEqn_p;  latConvEqn_p = 0;
    if (mask) { delete  mask;}

    return result;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  dirty_p->table().unlock();
  psf_p->table().unlock();
  if (ccpp != 0) {delete ccpp;  ccpp = 0; }
  delete latConvEqn_p;  latConvEqn_p = 0;

  
  return true;
};



bool Deconvolver::setupLatCleaner(const std::string& /*algorithm*/, const int /*niter*/,
				  const float /*gain*/, const Quantity& /*threshold*/, 
				  const bool /*displayProgress*/){

  LogIO os(LogOrigin("Deconvolver", "clean()", WHERE));
  
  /*
  if((algorithm=="msclean")||(algorithm=="fullmsclean" || algorithm=="multiscale" || algorithm=="fullmultiscale")) {
    os << "Cleaning image using multi-scale algorithm" << LogIO::POST;
    if(!scalesValid_p) {
      os << LogIO::SEVERE << "Scales not yet set" << LogIO::POST;
      return false;
    }
    cleaner_p->setscales(scaleSizes_p);
    cleaner_p->setcontrol(CleanEnums::MULTISCALE, niter, gain, threshold);
  }
  else if (algorithm=="hogbom") {
    if(!scalesValid_p) {
      Vector<Float> dummy;
      setscales("nscales", 1, dummy);
    }
    cleaner_p->setscales(scaleSizes_p);
    cleaner_p->setcontrol(CleanEnums::HOGBOM, niter, gain, threshold);
  } else {
    os << LogIO::SEVERE << "Unknown algorithm: " << algorithm << LogIO::POST;
    return false;
  }

  


  if(algorithm=="fullmsclean" || algorithm=="fullmultiscale") {
    os << "Cleaning full image using multi-scale algorithm" << LogIO::POST;
    cleaner_p->ignoreCenterBox(true);
  }
  */
  return true;

}
// Clean algorithm
bool Deconvolver::clean(const std::string& algorithm, const int niter,
			const float gain, const Quantity& threshold, 
			const bool displayProgress,
			const std::string& model, const std::string& mask, float& maxResidual, int& iterationsDone)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "clean()", WHERE));
  
  dirty_p->table().lock();
  psf_p->table().lock();
  try {
    
    if(model=="") {
      os << LogIO::SEVERE << "Need a name for model " << LogIO::POST;
      return false;
    }
    //Int psfnchan=psf_p->shape()(chanAxis_p);
    //Int masknchan=0;
  
    std::string imagename(model);
    // Make first image with the required shape and coordinates only if
    // it doesn't exist yet. Otherwise we'll throw an exception later
    if(imagename=="") imagename=dirty_p->table().tableName()+"."+algorithm;
    if(!Table::isWritable(imagename)) {
      make(imagename);
    }
    
    {
      std::ostringstream oos;
      oos << "Clean gain = " <<gain<<", Niter = "<<niter<<", Threshold = "
	  <<threshold << ", Algorithm " << algorithm ;
      os << oos.str() << LogIO::POST;
    }

    PagedImage<float> modelImage(imagename);

    AlwaysAssert(cleaner_p != nullptr, AipsError);
    PagedImage<float> *maskim = 0;
    // Deal with mask
    if (mask != "") {
      if( Table::isReadable(mask)) {
	maskim = new PagedImage<float>(mask);
	AlwaysAssert(maskim, AipsError);
	cleaner_p->setMask(*maskim);
	 } else {

	os << LogIO::SEVERE << "Mask "<< mask<<" is not readable" << LogIO::POST;
      }
    }

    
    bool result=false;

    result=cleaner_p->clean(modelImage, algorithm, niter, gain, threshold, displayProgress);
    maxResidual=cleaner_p->maxResidual();
    iterationsDone=cleaner_p->numberIterations();
    dirty_p->table().relinquishAutoLocks(true);
    dirty_p->table().unlock();
    psf_p->table().relinquishAutoLocks(true);
    psf_p->table().unlock();
    if (maskim) delete maskim;    

    return result;
  } catch (AipsError x) {
    dirty_p->table().unlock();
    psf_p->table().unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  
  return true;
}

bool Deconvolver::naclean(const int niter,
			const float gain, const Quantity& threshold, 
			  const std::string& model, const std::string& maskname, const int masksupp, const int memType, const float numSigma, float& maxResidual, int& iterationsDone)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "clean()", WHERE));
  
  dirty_p->table().lock();
  psf_p->table().lock();
  try {
    
    if(model=="") {
      os << LogIO::SEVERE << "Need a name for model " << LogIO::POST;
      return false;
    }
    //Int psfnchan=psf_p->shape()(chanAxis_p);
    //Int masknchan=0;
  
    std::string imagename(model);
    // Make first image with the required shape and coordinates only if
    // it doesn't exist yet. Otherwise we'll throw an exception later
    if(imagename=="") imagename=dirty_p->table().tableName()+".naclean";
    if(!Table::isWritable(imagename)) {
      make(imagename);
    }
    
    {
      std::ostringstream oos;
      oos << "Clean gain = " <<gain<<", Niter = "<<niter<<", Threshold = "
	  <<threshold ;
      os << oos.str() << LogIO::POST;
    }

    PagedImage<float> modelImage(imagename);

    AlwaysAssert(naCleaner_p != nullptr, AipsError);
    PagedImage<float> *maskim = 0;
    // Deal with mask
    std::string mask=maskname;
    if (mask == "") {
      mask=dirty_p->table().tableName()+".mask";
    }
    if(!Table::isWritable(mask))
       make(mask);
    
    maskim = new PagedImage<float>(mask);
       
    
    AlwaysAssert(maskim, AipsError);
    naCleaner_p->setMask(*maskim);

    

    
    bool result=false;

    result=naCleaner_p->clean(modelImage, niter, gain, threshold, masksupp, memType, numSigma);
    maxResidual=cleaner_p->maxResidual();
    iterationsDone=cleaner_p->iteration();
    dirty_p->table().relinquishAutoLocks(true);
    dirty_p->table().unlock();
    psf_p->table().relinquishAutoLocks(true);
    psf_p->table().unlock();
    if (maskim) delete maskim;    

    return result;
  } catch (AipsError x) {
    dirty_p->table().unlock();
    psf_p->table().unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  
  return true;
}



// MEM algorithm
bool Deconvolver::mem(const std::string& entropy, const int niter,
		      const Quantity& sigma, const Quantity& targetFlux, 
		      bool constrainTargetFlux, bool displayProgress,
		      const std::string& model, const std::string& priorImage,
		      const std::string& maskImage,
		      const bool imagePlane)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "mem()", WHERE));
  
  //  SubImage<Float>* dirtyQ_p =0; 
  //  SubImage<Float>* modelImageQ_p =0;
  //  SubImage<Float>* priorImageQ_p =0;
  //  SubImage<Float>* maskImageQ_p =0;

  Entropy* myEnt_p =0;
  CEMemProgress * memProgress_p = 0;
  residEqn_p=0;

  try {

    //    if(model=="") {
    //     os << LogIO::SEVERE << "Need a name for model " << LogIO::POST;
    //      return false;
    //   }

    bool initializeModel = false;
    int xbeg, xend, ybeg, yend;
    if (imagePlane) {
      xbeg=0;
      xend=nx_p-1;
      ybeg=0;
      yend=ny_p-1;
      fullPlane_p=true;
    } else {
      xbeg=nx_p/4; 
      xend=3*nx_p/4-1;
      ybeg=ny_p/4; 
      yend=3*ny_p/4-1;
    }

    std::string imagename(model);
    // Make first image with the required shape and coordinates only if
    // it doesn't exist yet. Otherwise we'll throw an exception later
    if(imagename=="") {
      imagename=dirty_p->table().tableName()+"."+entropy;
      os << LogIO::WARN << "No model name given, model will be " 
	 << imagename  << LogIO::POST;
    }
    if(!Table::isWritable(imagename)) {
      initializeModel = true;
      make(imagename);
      dirty_p->table().lock();
      psf_p->table().lock();
    }

    PagedImage<float> modelImage(imagename);
    
    //   if (imagePlane) {
    //      modelImageQ_p = allQuarters(modelImage);
    //   } else {
    //     modelImageQ_p = innerQuarter(modelImage);
    //  }

    {
      std::ostringstream oos;
      oos << "MEM Niter = "<<niter<<", Sigma = "<<sigma << 
	", TargetFlux = "  <<targetFlux << 
	", ConstrainTargetFlux = "  <<constrainTargetFlux << 
	", Entropy = " << entropy;
      os << oos.str() << LogIO::POST;
    }

    if(entropy=="entropy") {
      os << "Deconvolving image using maximum entropy algorithm" << LogIO::POST;
      myEnt_p = new EntropyI;
    }
    else if (entropy=="emptiness") {
      myEnt_p = new EntropyEmptiness;
    }
    else {
      os << " Known MEM entropies: entropy | emptiness " << LogIO::POST;
      os << LogIO::SEVERE << "Unknown MEM entropy: " << entropy << LogIO::POST;
      return false;
    }


    PagedImage<float> *mask = 0;
    bool isCubeMask=false;
    PagedImage<float> *prior =0;
    
    // Deal with mask
    if (maskImage != "") {
      if( Table::isReadable(maskImage)) {
	mask= new PagedImage<float>(maskImage);
	if (chanAxis_p < int(mask->shape().nelements())){
	  if (mask->shape()(chanAxis_p) > 1) 
	    isCubeMask=true;
	}
	checkMask(*mask, xbeg, xend, ybeg, yend);
	AlwaysAssert(mask, AipsError);
	
      } else {
	os << LogIO::SEVERE << "Mask "<< mask<<" is not readable" << LogIO::POST;
      }
    }

    if (priorImage!="") {
      if( Table::isReadable(priorImage)) {
        prior= new PagedImage<float>(priorImage);
      } else {
        os << LogIO::SEVERE << "Prior "<< prior<<" is not readable" << LogIO::POST;
      }
    }

    bool result=false;
    SubImage<float> *maskSub=0;
    IPosition blc(2,xbeg,ybeg);
    IPosition trc(2,xend,yend);
    if(nchan_p >= 1){
      for (int k=0; k< nchan_p; ++k){	
	os<< "Processing channel " << k+1 << LogIO::POST;
	if(npol_p > 0 ){
	  blc.resize(4);
	  blc(chanAxis_p)=k;
	  blc(polAxis_p)=0;
	  trc.resize(4);
	  trc(polAxis_p)=npol_p-1;
	  trc(chanAxis_p)=k;
	
	}
	else{
	  blc.resize(3);
	  trc.resize(3);  
	  blc(chanAxis_p)=k;
	  trc(chanAxis_p)=k;
	
	}

	Slicer sl(blc, trc, Slicer::endIsLast);
	SubImage<float> psfSub;
	SubImage<float> priorSub;

	if(mask != 0){
	  if( (isCubeMask) || (!isCubeMask && maskSub == 0 )){
	    if(maskSub !=0 ) delete maskSub;
	    blc(0)=0; blc(1)=0;
	    trc(0)=nx_p-1; trc(1)=ny_p-1;
	    sl=Slicer(blc, trc, Slicer::endIsLast);
	    maskSub=new SubImage<float> (*mask,sl,false);
	    checkMask(*maskSub, xbeg, xend, ybeg, yend);
	    blc(0)=xbeg; blc(1)=ybeg;
	    trc(0)=xend; trc(1)=yend;
	    sl =Slicer(blc, trc, Slicer::endIsLast);
	    delete maskSub;
	    maskSub=new SubImage<float> (*mask,sl,false);
	  }
	}


	if(prior !=0 ){	  
	  priorSub= SubImage<float>(*prior, false);
	}

	SubImage<float> dirtySub(*dirty_p, sl, true);
	SubImage<float> modelSub(modelImage,sl,true);
	IPosition blc_psf=blc; IPosition trc_psf=trc;
	if(psf_p->shape().nelements() != dirty_p->shape().nelements()){
	  blc_psf.resize(psf_p->shape().nelements());
	  trc_psf.resize(psf_p->shape().nelements());
	}
	blc_psf(0)=0; blc_psf(1)=0;
	trc_psf(0)=nx_p-1; trc_psf(1)=ny_p-1;
	sl=Slicer(blc_psf, trc_psf, Slicer::endIsLast);
	psfSub=SubImage<float>(*psf_p, sl, true);



	CEMemModel myMemer( *myEnt_p, modelSub, niter, sigma.getValue("Jy"),
			    targetFlux.getValue("Jy"),  constrainTargetFlux,
			    initializeModel, imagePlane);
    
	if (!initializeModel) {
	  Record info=modelImage.miscInfo();
	  try {
	    float alpha = 0.0;
	    float beta = 0.0;
	    info.get("ALPHA", alpha);
	    myMemer.setAlpha(alpha);
	    info.get("BETA", beta);
	    myMemer.setBeta(beta); 
	  } catch  (AipsError x) {
	    // could not get Alpha and Beta for initialization
	    // continue
	    os << "Could not retrieve Alpha and Beta from previously initialized model" 
	       << LogIO::POST;
	  } 
	} 



	if(prior != 0){
	  myMemer.setPrior(priorSub);
	}
	if (mask != 0) {
	  myMemer.setMask(*maskSub);
	}
      
    
	// Now actually do the MEM deconvolution
	if (displayProgress) {
	  memProgress_p = new  CEMemProgress ();
	  myMemer.setProgress(*memProgress_p);
	}

	if(residEqn_p !=0) delete residEqn_p;
	residEqn_p=0;
	if (imagePlane) {
	  residEqn_p = new IPLatConvEquation (psfSub, dirtySub);
	} else {
	  residEqn_p = new LatConvEquation (psfSub, dirtySub);
	}    

	result=myMemer.solve(*residEqn_p);
    
	Record info=modelImage.miscInfo();
	info.define("ALPHA", myMemer.getBeta());
	info.define("BETA",  myMemer.getAlpha());
	modelImage.setMiscInfo(info);
      }
    }

    else{
      SubImage<float>* dirtyQ =0; 
      SubImage<float>* modelQ =0; 
      bool initializeModel = false;

      if (imagePlane) {
	dirtyQ = allQuarters(*dirty_p);
      } else {
	dirtyQ = innerQuarter(*dirty_p);
      }
      if (imagePlane) {
	modelQ = allQuarters(modelImage);
      } else {
	modelQ = innerQuarter(modelImage);
      }
      CEMemModel myMemer( *myEnt_p, *modelQ, niter, 
			  sigma.getValue("Jy"),
			  targetFlux.getValue("Jy"),  constrainTargetFlux,
			  initializeModel, imagePlane);
      if (!initializeModel) {
	Record info=modelImage.miscInfo();
	try {
	  float alpha = 0.0;
	  float beta = 0.0;
	  info.get("ALPHA", alpha);
	  myMemer.setAlpha(alpha);
	  info.get("BETA", beta);
	  myMemer.setBeta(beta); 
	} catch  (AipsError x) {
	  // could not get Alpha and Beta for initialization
	  // continue
	  os << "Could not retrieve Alpha and Beta from previously initialized model" 
	     << LogIO::POST;
	} 
      } 
      SubImage<float> * priorQ=NULL;
      if(prior !=0){	

	if (imagePlane) {
	  priorQ = allQuarters(*prior);
	} else {
	  priorQ = innerQuarter(*prior);
	
	}
	 myMemer.setPrior(*priorQ);
      }
      SubImage<float> *maskQ=NULL;
      if(mask !=0){	

	if (imagePlane) {
	  maskQ = allQuarters(*mask);
	} else {
	  maskQ = innerQuarter(*mask);
	
	}
	 myMemer.setMask(*maskQ);
      }
      if (displayProgress) {
	memProgress_p = new  CEMemProgress ();
	myMemer.setProgress(*memProgress_p);
      }

      if (imagePlane) {
	residEqn_p = new IPLatConvEquation (*psf_p, *dirtyQ);
      } else {
	residEqn_p = new LatConvEquation (*psf_p, *dirtyQ);
      }    
      
      result=myMemer.solve(*residEqn_p);
      
      Record info=modelImage.miscInfo();
      info.define("ALPHA", myMemer.getBeta());
      info.define("BETA",  myMemer.getAlpha());
      modelImage.setMiscInfo(info);

      if (dirtyQ != 0) {delete dirtyQ; dirtyQ = 0;}
      if (modelQ != 0) {delete modelQ; modelQ = 0;}
      if (residEqn_p != 0) {delete residEqn_p;    residEqn_p = 0;}
      if (priorQ != 0) {delete priorQ; priorQ = 0;}
      if (maskQ != 0) {delete maskQ; maskQ = 0;}

    }

    modelImage.setUnits(Unit("Jy/pixel"));

    dirty_p->table().unlock();
    psf_p->table().unlock();
    if (myEnt_p != 0) {delete myEnt_p;  myEnt_p = 0;}
    if (memProgress_p!=0) {delete memProgress_p;  memProgress_p = 0; }    

    return result;

  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  
  dirty_p->table().unlock();
  psf_p->table().unlock();
  if (myEnt_p != 0) {delete myEnt_p;  myEnt_p = 0;}
  if (residEqn_p != 0) {delete residEqn_p;    residEqn_p = 0;}
  if (memProgress_p!=0) {delete memProgress_p;  memProgress_p = 0; }    
  
  return true;
}

// makeprior, for MEM
bool Deconvolver::makeprior(const std::string& prior, const std::string& templatename,
			    const Quantity& lowClipFrom, const Quantity& lowClipTo, 
			    const Quantity& highClipFrom, const Quantity& highClipTo, 
			    const Vector<int>& blc, const Vector<int>& trc)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "makeprior()", WHERE));
  
  try {
    if(templatename=="") {
      os << LogIO::SEVERE << "Need a name for template image " << endl
	 << "May I suggest you make a clean or mem image and " << endl
	 << "smooth it for the template?" << LogIO::POST;
      return false;
    }
    if(prior=="") {
      os << LogIO::SEVERE << "Need a name for output prior image " << LogIO::POST;
      return false;
    }

    PagedImage<float> templateImage(templatename);
    std::string priorname(prior);
    if(priorname=="") priorname=templateImage.table().tableName()+".prior";
    if(!Table::isWritable(priorname)) {
      make(priorname);
    }
//
    PagedImage<float> priorImage(priorname);
    ImageInterface<float>* templateImage2_p = 0;
//
    if (priorImage.shape() != templateImage.shape()) {
       TiledShape tShape(priorImage.shape());
       templateImage2_p = new TempImage<float>(tShape, priorImage.coordinates());
//
       ImageRegrid<float> regridder;
       Vector<double> locate;
       bool missedIt = regridder.insert(*templateImage2_p, locate, templateImage);
       if (!missedIt) {
	os << LogIO::SEVERE << "Problem in getting template Image on correct grid " << LogIO::POST;
       }
    } else {
      templateImage2_p = &templateImage;
    }

    {
      std::ostringstream oos;
      oos << "Prior = "<<priorname<<", template = "<<templatename << endl;
      oos <<"   Clip Below = "  << lowClipFrom.getValue("Jy") << 
	", Replace with = "  << lowClipTo.getValue("Jy") << endl;
      
      oos <<"   Clip Above = "  << highClipFrom.getValue("Jy") << 
	", Replace with = "  << highClipTo.getValue("Jy") << endl; 
      // oos <<"   blc = " << blc <<", trc = " << trc << endl;
      os << oos.str() << LogIO::POST;
    }

    priorImage.set(lowClipTo.getValue("Jy"));

    IPosition iblc(blc);
    IPosition itrc(trc);
    IPosition imshape(priorImage.shape());  
    //    Index::convertIPosition(iblc, blc);
    //   Index::convertIPosition(itrc, trc);
    IPosition iinc(imshape.nelements(),1);
    LCBox::verify(iblc, itrc, iinc, imshape);
    LCSlicer box(iblc, itrc);

    SubImage<float> templateBox(*templateImage2_p, ImageRegion(box), false);
    SubImage<float> priorBox(priorImage, ImageRegion(box), true);

    // do Low clipping
    priorBox.copyData( (LatticeExpr<float>) 
		       (iif(templateBox<lowClipFrom.getValue("Jy"), 
			    lowClipTo.getValue("Jy"), templateBox)) );  
    // do High clipping
    priorBox.copyData( (LatticeExpr<float>) 
		       (iif(priorBox > highClipFrom.getValue("Jy"), 
			    highClipTo.getValue("Jy"), priorBox)) );  


    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  
  return true;
}

// clipimage
bool Deconvolver::clipimage(const std::string& clippedImageName, const std::string& inputImageName,
			    const Quantity& threshold)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "clipimage()", WHERE));
  
  try {
    if(inputImageName=="") {
      os << LogIO::SEVERE << "Need a name for the image to clip" <<  LogIO::POST;
      return false;
    }
    if(clippedImageName=="") {
      os << LogIO::SEVERE << "Need a name for output clipped image " << LogIO::POST;
      return false;
    }

    PagedImage<float> inputImage(inputImageName);
    std::string clippedImageName2(clippedImageName);
    if(clippedImageName2=="") clippedImageName2 = inputImage.table().tableName()+".clipped";
    if(!Table::isWritable(clippedImageName2)) {
      make (clippedImageName2);
    }
    PagedImage<float> clippedImage(clippedImageName2);
    if  (clippedImage.shape() != inputImage.shape() ) {
      os << LogIO::SEVERE << "Input and clipped image sizes disagree " << LogIO::POST;
      return false;
    }
    {
      std::ostringstream oos;
      oos << "Clipped Image = "<<clippedImageName2<<", Input Image = "<< inputImageName << endl;
      oos << "Clip with Stokes I below = "  << threshold.getValue("Jy");
      os << oos.str() << LogIO::POST;
    }

    IPosition trc = inputImage.shape() - 1;
    IPosition blc(4,0);
    
    trc(2) = 0;
    blc(2) = 0;
    LCSlicer boxI(blc, trc);
    SubImage<float> stokesISub(inputImage, ImageRegion(boxI), false);
    int iStokes;
    for (iStokes=0; iStokes < inputImage.shape()(2); iStokes++) {
      trc(2) = iStokes;
      blc(2) = iStokes;
      LCSlicer box(blc, trc);
      SubImage<float> stokesClippedSub(clippedImage, ImageRegion(box), true);
      SubImage<float>   stokesInputSub(inputImage, ImageRegion(box), false);
      if (stokesISub.shape() != stokesClippedSub.shape() ) {
	os << LogIO::SEVERE << "Input and clipped image sizes disagree " << LogIO::POST;
	return false;
      }
      stokesClippedSub.copyData( (LatticeExpr<float>) 
				 (iif(stokesISub < threshold.getValue("Jy"), 
				      0.0, stokesInputSub)) );  
    }
    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  
  return true;
}

// boxmask
bool Deconvolver::boxmask(const std::string& boxmask,
			  const Vector<int> blc, const Vector<int> trc,
			  const Quantity& fillValue, const Quantity& externalValue)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "boxmask()", WHERE));
  
  try {
    if(boxmask=="") {
      os << LogIO::SEVERE << "Need a name for output boxmask image " << LogIO::POST;
      return false;
    }
    std::string boxname(boxmask);
    if(boxname=="") boxname="boxmask";
    if(!Table::isWritable(boxname)) {
      make(boxname);
    }
    PagedImage<float> boxImage(boxname);

    {
      std::ostringstream oos;
      oos << "BoxMask = "<<boxname<<
	", blc = " << blc(0) << " " << blc(1)<<
	", trc = " << trc(0) << " " << trc(1);
      os << oos.str() << LogIO::POST;
    }

    boxImage.set(externalValue.getValue("Jy"));

    // This only makes a 2-d box; will need to fix this for other
    // image sorts
    unsigned int dim = boxImage.ndim();
    IPosition pshape = boxImage.shape();
    IPosition blc0(dim, 0);
    IPosition trc0(dim, 0);
    blc0(0) = max(0, blc(0));
    blc0(1) = max(0, blc(1));
    if (trc0(0) == 0) trc0(0) = pshape(0)-1;
    if (trc0(1) == 0) trc0(1) = pshape(1)-1;    
    trc0(0) = min(trc(0), pshape(0)-1);
    trc0(1) = min(trc(1), pshape(1)-1);
    LCSlicer box(blc0, trc0);
    SubImage<float> innerSub(boxImage, ImageRegion(box), true);
    innerSub.set(fillValue.getValue("Jy"));
    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  }   
  return true;
}

//regionmask
bool Deconvolver::regionmask(const std::string& maskimage, Record* imageRegRec, Matrix<Quantity>& blctrcs, const float& value){
 
  LogIO os(LogOrigin("deconvolver", "regionmask()", WHERE));
  if(!dirty_p) {
    os << LogIO::SEVERE << "Program logic error: Dirty image pointer dirty_p not yet set"
       << LogIO::POST;
    return false;
  }
  if(!Table::isWritable(maskimage)) {
    if (!clone(dirty_p->name(),maskimage)) return false;
    PagedImage<float> mim(maskimage);
    mim.set(0.0);
    mim.table().relinquishAutoLocks();
  }
  Matrix<float> circles;
  return Imager::regionToImageMask(maskimage, imageRegRec, blctrcs, circles, value);

}

// Fourier transform the model
bool Deconvolver::ft(const std::string& model, const std::string& transform)
{
  if(!valid()) return false;
  
  LogIO os(LogOrigin("Deconvolver", "ft()", WHERE));
  
  try {
    
    if(model=="") {
      os << LogIO::SEVERE << "Need a name for model " << LogIO::POST;
      return false;
    }
    
    os << "Fourier transforming model" << LogIO::POST;

    std::string transformname(transform);
    if(transformname=="") transformname=model+".ft";
    removeTable(transformname);
    
    PagedImage<float> modelImage(model);
    PagedImage<Complex> transformImage(modelImage.shape(),
				       modelImage.coordinates(),
				       transformname);
    transformImage.copyData(LatticeExpr<Complex>(toComplex(modelImage)));

    LatticeFFT::cfft2d(transformImage);

    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  return true;
}

bool Deconvolver::setscales(const std::string& scaleMethod,
			    const int inscales,
			    const Vector<float>& userScaleSizes)
{
  LogIO os(LogOrigin("Deconvolver", "setscales()", WHERE));

  AlwaysAssert(cleaner_p != nullptr, AipsError);

  Vector<double> cells = psf_p->coordinates().increment();
  os << "Cell size = " << abs(cells(0)/C::arcsec) << LogIO::POST;
  AlwaysAssert (cells(0)!=0.0, AipsError);
  scaleSizes_p.resize();
  if (scaleMethod == "nscales") {
    int nscales=inscales;

    if(nscales<1) {
      os << "Using default of 5 scales" << LogIO::POST;
      nscales=5;
    }
  
    // Validate scales
    float scaleInc=beam_p.getMinor().get("arcsec").getValue()/abs(cells(0)/C::arcsec);

    Vector<float> scaleSizes(nscales);  
    os << "Creating " << nscales << 
      " scales from powerlaw nscales method" << LogIO::POST;
    scaleSizes(0) = 0.0;
    os << "scale 1 = 0.0 pixels " << LogIO::POST;
    for (int scale=1; scale<nscales;scale++) {
      scaleSizes(scale) =
	scaleInc * pow(10.0, (float(scale)-2.0)/2.0);
      os << "scale " << scale+1 << " = " << scaleSizes(scale)
	 << " pixels" << LogIO::POST;
    }  
    scaleSizes_p=scaleSizes;
    cleaner_p->setscales(scaleSizes);   
    scalesValid_p=true;

  } else if (scaleMethod == "uservector") {
    if (userScaleSizes.nelements() <= 0) {
       os << LogIO::SEVERE 
	  << "Need at least one scale for method uservector"
	  << LogIO::POST;
    }
    os << "Creating scales from uservector method: " << LogIO::POST;
    for(unsigned int scale=0; scale < userScaleSizes.nelements(); scale++) {
      os << "scale " << scale+1 << " = " << userScaleSizes(scale)
	 << " pixels" << LogIO::POST;
    }
    scaleSizes_p=userScaleSizes;
    cleaner_p->setscales(userScaleSizes);   
    scalesValid_p=true;

  } else {
    os << LogIO::SEVERE << "Unknown scale setting algorithm: " 
       << scaleMethod << LogIO::POST;
    return false;
  }

  return true;
}
  
bool Deconvolver::clone(const std::string& imageName, const std::string& newImageName)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("Deconvolver", "clone()", WHERE));
  try {
    PagedImage<float> oldImage(imageName);
    PagedImage<float> newImage(oldImage.shape(), oldImage.coordinates(),
			       newImageName);
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  return true;
}



bool Deconvolver::convolve(const std::string& convolvedName,
			   const std::string& modelName)
{
   PagedImage<float> model(modelName);
   PagedImage<float> convolved(model.shape(),
			     model.coordinates(),
			     convolvedName);
   convolver_p->linear( convolved, model );
   return true;
};

bool Deconvolver::makegaussian(const std::string& gaussianName, GaussianBeam& mbeam, bool normalizeVolume)
{
  LogIO os(LogOrigin("Deconvolver", "makegaussian()", WHERE));
  if(!dirty_p) {
    os << LogIO::SEVERE << "Program logic error: Dirty image pointer dirty_p not yet set"
       << LogIO::POST;
    return false;
  }
  PagedImage<float> gaussian(dirty_p->shape(),
			     dirty_p->coordinates(),
			     gaussianName);
  gaussian.set(0.0);
  gaussian.setUnits(Unit("Jy/pixel"));
  putGaussian(gaussian, mbeam);
  if(!normalizeVolume){
    float maxpsf=max(gaussian).getFloat();
    gaussian.copyData((LatticeExpr<float>)(gaussian/maxpsf));
  }
  //uInt naxis=gaussian.shape().nelements();
  // StokesImageUnil::Convolve requires an image with four axes
  /* 
  if(naxis==2){
    IPosition center = gaussian.shape()/2;
    gaussian.putAt(1.0, center);
  }
  else if(naxis==3){
    IPosition center(3, Int((nx_p/4)*2), Int((ny_p/4)*2),0);
    for (Int k=0; k < gaussian.shape()(2); ++k){
      center(2) = k;
      gaussian.putAt(1.0, center);
    }
  }
  */
  /*  if(naxis<4){
    os << LogIO::SEVERE << "Input dirty image: naxis=" <<naxis
       << ". Four axes are required."<< LogIO::POST;
    return false;

  }
  else if(naxis==4){
    IPosition center(4, Int((nx_p/4)*2), Int((ny_p/4)*2),0,0);
    for (Int k=0; k < gaussian.shape()(2); ++k){
      
      center(2) = k;
      for(Int j=0; j < gaussian.shape()(3); ++j){
	center(3)=j;
	gaussian.putAt(1.0, center);
      }
    }


  }
  StokesImageUtil::Convolve(gaussian, mbeam, normalizeVolume);
  */
  return true;
};

bool Deconvolver::putGaussian(ImageInterface<float>& im, const GaussianBeam& beam){
  CoordinateSystem cs=im.coordinates();
  
  Vector<int> dirAxes=CoordinateUtil::findDirectionAxes(cs);
  DirectionCoordinate dirCoord=cs.directionCoordinate(cs.findCoordinate(Coordinate::DIRECTION));
  Vector<double> cenpix(2, double(nx_p)/2.0);
  cenpix(1)=double(ny_p)/2.0;
  MDirection centre;
  dirCoord.toWorld(centre, cenpix);
  MVAngle mvRA=centre.getAngle().getValue()(0);
  MVAngle mvDEC=centre.getAngle().getValue()(1);
  //cerr << "centre " << cenpix <<  "   " << centre.getRefString() << " " << mvRA(0.0).string(MVAngle::TIME,8)  << " " <<  mvDEC(0.0).string(MVAngle::ANGLE_CLEAN,8) << endl;
  //cerr << "maj min pa " << beam.getMajor() << "   " <<  beam.getMinor() << "   " <<  beam.getPA() << endl;
  GaussianShape gshp(centre, beam.getMajor(), beam.getMinor(), beam.getPA());
  SkyComponent gcomp(Flux<double>(1.0), gshp, ConstantSpectrum());
  ComponentList cl;
  cl.add(gcomp);
  ComponentImager::project(im, cl);
  return true;
  


}


bool Deconvolver::detached() const
{
  if (dirty_p == 0) {
    LogIO os(LogOrigin("Deconvolver", "detached()", WHERE));
    os << LogIO::SEVERE << 
      "Deconvolver is detached - cannot perform operation." << endl <<
      "Call Deconvolver.open('dirtyname', 'psfname') to reattach." << LogIO::POST;
    return true;
  }
  return false;
}

bool Deconvolver::removeTable(const std::string& tablename) {
  
  LogIO os(LogOrigin("Deconvolver", "removeTable()", WHERE));
  
  if(Table::isReadable(tablename)) {
    if (! Table::isWritable(tablename)) {
      os << LogIO::SEVERE << "Table " << tablename
	 << " is not writable!: cannot alter it" << LogIO::POST;
      return false;
    }
    else {
      if (Table::isOpened(tablename)) {
	os << LogIO::SEVERE << "Table " << tablename
	   << " is already open in the process. It needs to be closed first"
	   << LogIO::POST;
	  return false;
      } else {
	Table table(tablename, Table::Update);
	if (table.isMultiUsed()) {
	  os << LogIO::SEVERE << "Table " << tablename
	     << " is already open in another process. It needs to be closed first"
	     << LogIO::POST;
	    return false;
	} else {
	  Table table(tablename, Table::Delete);
	}
      }
    }
  }
  return true;
}

bool Deconvolver::valid() const {
  LogIO os(LogOrigin("Deconvolver", "if(!valid()) return false", WHERE));
  if(!dirty_p) {
    os << LogIO::SEVERE << "Program logic error: Dirty image pointer dirty_p not yet set"
       << LogIO::POST;
    return false;
  }
  if(!psf_p) {
    os << LogIO::SEVERE << "Program logic error: PSF  pointer psf_p not yet set"
       << LogIO::POST;
    return false;
  }
  return true;
}

void Deconvolver::findAxes(){

  CoordinateSystem coordsys= dirty_p->coordinates();
  polAxis_p=coordsys.findCoordinate(Coordinate::STOKES);
  if(polAxis_p > coordsys.findCoordinate(Coordinate::DIRECTION))
    polAxis_p+=1;
  chanAxis_p=coordsys.findCoordinate(Coordinate::SPECTRAL);
  if(chanAxis_p > coordsys.findCoordinate(Coordinate::DIRECTION))
    chanAxis_p+=1;
  
}

void Deconvolver::checkMask(ImageInterface<float>& maskImage, int& xbeg, int& xend, 
			    int& ybeg, int& yend){
 

  LogIO os(LogOrigin("Deconvolver","checkMask",WHERE)); 

  xbeg=nx_p/4;
  ybeg=ny_p/4;
  
  xend=xbeg+nx_p/2-1;
  yend=ybeg+ny_p/2-1;  
  Slicer sl;
  if(nchan_p >= 1){
    
    if(npol_p > 0 ){
      IPosition blc(4,0,0,0,0);
      blc(chanAxis_p)=0;
      blc(polAxis_p)=0;
      IPosition trc(4, nx_p-1, ny_p-1, 0, 0);
      trc(chanAxis_p)=0;
      trc(polAxis_p)=0;
      sl=Slicer(blc, trc, Slicer::endIsLast);
    }
    else{
      IPosition blc(3, 0, 0, 0);
      IPosition trc(3, nx_p-1, ny_p-1, 0);
      sl=Slicer(blc, trc, Slicer::endIsLast);
    }
  }
  else{
    if(npol_p > 0 ){
      IPosition blc(3, 0, 0, 0);
      IPosition trc(3, nx_p-1, ny_p-1, 0);
      sl=Slicer(blc, trc, Slicer::endIsLast);
    }
    else{
       IPosition blc(2, 0, 0);
       IPosition trc(2, nx_p-1, ny_p-1);
    }
  }


  Matrix<float> mask= maskImage.getSlice(sl, true);
  // ignore mask if none exists
  if(max(mask) < 0.000001) {
    os << "Mask seems to be empty; will CLEAN inner quarter" 
       << LogIO::WARN;
    return;
  }
  // Now read the mask and determine the bounding box

  xbeg=nx_p-1;
  ybeg=ny_p-1;
  xend=0;
  yend=0;

  
  for (int iy=0;iy<ny_p;iy++) {
    for (int ix=0;ix<nx_p;ix++) {
      if(mask(ix,iy)>0.000001) {
	xbeg=min(xbeg,ix);
	ybeg=min(ybeg,iy);
	xend=max(xend,ix);
	yend=max(yend,iy);

      }
    }
  }
  // Now have possible BLC. Make sure that we don't go over the
  // edge later
  if(((xend - xbeg)>nx_p/2) && (!fullPlane_p)) {
    xbeg=nx_p/4-1; //if larger than quarter take inner of mask
    os << LogIO::WARN << "Mask span over more than half the x-axis: Considering inner half of the x-axis"  << LogIO::POST;
  } 
  if(((yend - ybeg)>ny_p/2) && (!fullPlane_p)) { 
    ybeg=ny_p/4-1;
    os << LogIO::WARN << "Mask span over more than half the y-axis: Considering inner half of the y-axis" << LogIO::POST;
  }  

  // Just making sure we are within limits...
  if(fullPlane_p){
    xend=min(xend,nx_p-1);
    yend=min(yend,ny_p-1);
  }
  else{
    xend=min(xend,xbeg+nx_p/2-1);
    yend=min(yend,ybeg+ny_p/2-1); 
  }



}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////
// Multi-Term Clean algorithm with Taylor-Polynomial basis functions
///////////////////////////////////////////////////////////////////////////////////////////////////////////////
bool Deconvolver::mtopen(const int nTaylor,
			 const Vector<float>& userScaleSizes,
			 const Vector<std::string>& psfs)
{
  
  //  if(!valid()) return false; //make MT version
  LogIO os(LogOrigin("Deconvolver", "mtopen()", WHERE));

  // Check for already-open mt-deconvolver
  
  if(mt_nterms_p != -1)
    {
      os << LogIO::WARN << "Multi-term Deconvolver is already open, and set-up for " << mt_nterms_p << " Taylor-terms. Please close the deconvolver and reopen, or continue with cleaning." << LogIO::POST;
      return false;
    }

  // Check for valid ntaylor
  if( nTaylor <=0 ) 
    {
      os << LogIO::SEVERE << "nTaylor must be at-least 1" << LogIO::POST; 
      return false;
    }

  mt_nterms_p = nTaylor;
  unsigned int mt_npsftaylor = 2*nTaylor-1;

  // Check if the correct number of PSFs exist.
  if( psfs.nelements() != mt_npsftaylor )
    {
      os << LogIO::SEVERE << "For " << mt_nterms_p << " Taylor terms, " << mt_npsftaylor << " PSFs are needed to populate the Hessian matrix. " << LogIO::POST;
      return false;
    }

  os << "Initializing MT-Clean with " << mt_nterms_p << " Taylor terms, " << userScaleSizes.nelements() << " scales and " << psfs.nelements() << " unique Hessian elements (psfs)" << LogIO::POST;

  // Open all the PSFs...
  Block<std::shared_ptr<PagedImage<float> > > mt_psfs(mt_npsftaylor);

  // Open the first PSF and extract shape info.
  mt_psfs[0].reset(new PagedImage<float>(psfs[0]));
  AlwaysAssert(&*mt_psfs[0], AipsError);
  nx_p=mt_psfs[0]->shape()(0);
  ny_p=mt_psfs[0]->shape()(1);
  //mt_psfs_p[0].setMaximumCacheSize(2*nx_p*ny_p);
  //mt_psfs_p[0].setCacheSizeInTiles(10000);

  // Open the other PSFs and verify shape consistency
  for(unsigned int i=1; i<mt_npsftaylor;i++)
    {
      mt_psfs[i].reset(new PagedImage<float>(psfs[i]));
      AlwaysAssert(&*mt_psfs[i], AipsError);
      if( mt_psfs[i]->shape()(0) != nx_p || mt_psfs[i]->shape()(1) != ny_p )
	{
	  os << LogIO::SEVERE << "Supplied PSFs are of different shapes. Please try again." << LogIO::POST;
	  mt_psfs.resize(0); // Not sure if this is safe, with shared pointers. WARN.
	  return false;
	}
    }

  // Initialize the Multi-Term Cleaner
  try
    {
      mt_cleaner_p.setntaylorterms(mt_nterms_p);
      mt_cleaner_p.setscales(userScaleSizes);
      mt_cleaner_p.initialise(nx_p,ny_p); // allocates memory once....
    }
  catch (AipsError x) 
    {
      os << LogIO::WARN << "Cannot allocate required memory for Multi-Term minor cycle" 
       << LogIO::POST;
      return false;
    } 

  // Send the PSFs into the Multi-Term Matrix Cleaner
  for (unsigned int order=0;order<mt_npsftaylor;order++)
    {
      Matrix<float> tempMat;
      Array<float> tempArr;
      (mt_psfs[order])->get(tempArr,true); // by reference.
      tempMat.reference(tempArr);

      mt_cleaner_p.setpsf( order , tempMat ); 
    }

  // Compute Hessian elements for Taylor terms and Scales ( convolutions ), take the Hessian block-diagonal approximation and inverse, Check for invertability.
  int ret = mt_cleaner_p.computeHessianPeak();
  if (ret != 0)
    {
      os << LogIO::SEVERE << "Cannot Invert Hessian matrix. Please close the deconvolver and supply different PSFs." << LogIO::POST; 
      return false;
    }

  // mt_psfs goes out of scope and shared pointers delete themselves automatically.

  mt_valid_p=true;
  
  return true;
}

bool Deconvolver::mtclean(const Vector<std::string>& residuals,
			  const Vector<std::string>& models,
			  const int niter,
			  const float gain, 
			  const Quantity& threshold, 
			  const bool /*displayProgress*/,
			  const std::string& mask,
			  float& maxResidual, int& iterationsDone)
{
  
  LogIO os(LogOrigin("Deconvolver", "mtclean()", WHERE));

  if(mt_valid_p==false)
    {
      os << LogIO::WARN << "Multi-Term Deconvolver is not initialized yet. Please call 'mtopen()' first" << LogIO::POST;
      return false;
    }

  os << "Running MT-Clean with " << mt_nterms_p << " Taylor terms " << LogIO::POST;

  // Send in the mask.
  if( mask != std::string("") )
    {
      PagedImage<float> mt_mask(mask);
      Matrix<float> tempMat;
      Array<float> tempArr;
      (mt_mask).get(tempArr,true);
      tempMat.reference(tempArr);
      
      mt_cleaner_p.setmask( tempMat );
    }

  // Send in the residuals and model images.
  Block<std::shared_ptr<PagedImage<float> > > mt_residuals(mt_nterms_p);
  Block<std::shared_ptr<PagedImage<float> > > mt_models(mt_nterms_p);
  for (int i=0;i<mt_nterms_p;i++)
    {
      mt_residuals[i].reset(new PagedImage<float>(residuals[i]));
      AlwaysAssert(&*mt_residuals[i], AipsError);
      if( mt_residuals[i]->shape()(0) != nx_p || mt_residuals[i]->shape()(1) != ny_p )
	{
	  os << LogIO::SEVERE << "Supplied Residual images don't match PSF shapes." << LogIO::POST;
	  mt_residuals.resize(0); // Not sure if this is safe, with shared pointers. WARN.
	  return false;
	}

      mt_models[i].reset(new PagedImage<float>(models[i]));
      AlwaysAssert(&*mt_models[i], AipsError);
      if( mt_models[i]->shape()(0) != nx_p || mt_models[i]->shape()(1) != ny_p )
	{
	  os << LogIO::SEVERE << "Supplied Model images don't match PSF shapes." << LogIO::POST;
	  mt_models.resize(0); // Not sure if this is safe, with shared pointers. WARN.
	  return false;
	}


      Matrix<float> tempMat;
      Array<float> tempArr;

      (mt_residuals[i])->get(tempArr,true); // by reference.
      tempMat.reference(tempArr);
      mt_cleaner_p.setresidual( i , tempMat ); 

      (mt_models[i])->get(tempArr,true); // by reference.
      tempMat.reference(tempArr);
      mt_cleaner_p.setmodel( i , tempMat ); 

    } // end of for i 


  // Fill in  maxResidual and iterationsDone

  float fractionOfPsf=0.05;
  
  // Call the cleaner
  iterationsDone = mt_cleaner_p.mtclean(niter, fractionOfPsf, gain, threshold.getValue(std::string("Jy")));

  // Get back the model (this is not held in MTMC by reference, because of 'incremental=T/F' logic....
  for (int order=0;order<mt_nterms_p;order++)
    {
      Matrix<float> tempMod;
      mt_cleaner_p.getmodel(order,tempMod);
      mt_models[order]->put(tempMod);

      // Also get the updated residuals. Not really needed, but good to have.
      mt_cleaner_p.getresidual(order,tempMod);
      mt_residuals[order]->put(tempMod);

      if(order==0) maxResidual = max(fabs(tempMod));

    }           

  return maxResidual <= threshold.getValue(std::string("Jy"));
}


bool Deconvolver::mtrestore(const Vector<std::string>& models,
			  const Vector<std::string>& residuals,
			  const Vector<std::string>& images,
			  GaussianBeam& mbeam)
{

  LogIO os(LogOrigin("Deconvolver", "mtrestore()", WHERE));

  // check that the mt_cleaner_p is alive..
  if(mt_valid_p==false)
    {
      os << LogIO::WARN << "Multi-Term Deconvolver is not initialized yet. Please call 'mtopen()' first" << LogIO::POST;
      return false;
    }
  
  os << "Restoring Taylor-coefficient images" << LogIO::POST;

  Block<std::shared_ptr<PagedImage<float> > > mt_residuals(mt_nterms_p);
  for (int i=0;i<mt_nterms_p;i++)
    {
      mt_residuals[i].reset(new PagedImage<float>(residuals[i]));
      AlwaysAssert(&*mt_residuals[i], AipsError);
      if( mt_residuals[i]->shape()(0) != nx_p || mt_residuals[i]->shape()(1) != ny_p )
	{
	  os << LogIO::SEVERE << "Supplied Residual images don't match PSF shapes." << LogIO::POST;
	  mt_residuals.resize(0); // Not sure if this is safe, with shared pointers. WARN.
	  return false;
	}
    }

  // Calculate principal solution on the residuals.
  //// Send in new residuals
  for (int order=0;order<mt_nterms_p;order++)
    {
      Matrix<float> tempMat;
      Array<float> tempArr;
      (mt_residuals[order])->get(tempArr,true); // by reference.
      tempMat.reference(tempArr);
      mt_cleaner_p.setresidual( order , tempMat ); 
    }           

  //// Compute p-soln
  mt_cleaner_p.computeprincipalsolution();

  //// Get residuals out
  for (int order=0;order<mt_nterms_p;order++)
    {
      Matrix<float> tempMat;
      Matrix<float> tempMod;
      mt_cleaner_p.getresidual(order,tempMod);
      mt_residuals[order]->put(tempMod);
    }

  // Convolve models with the clean beam and add new residuals.... per term
  for (int order=0;order<mt_nterms_p;order++)
    {
      PagedImage<float> thismodel(models[order]);
      PagedImage<float> thisimage( thismodel.shape(), thismodel.coordinates(), images[order]);

      LatticeExpr<float> cop(thismodel);
      thisimage.copyData(cop);

      StokesImageUtil::Convolve(thisimage, mbeam);

      LatticeExpr<float> le(thisimage+( *mt_residuals[order] )); 
      thisimage.copyData(le);

      ImageInfo ii = thisimage.imageInfo();
      ii.setRestoringBeam(mbeam);
      thisimage.setImageInfo(ii);
      thisimage.setUnits(Unit("Jy/beam"));
      thisimage.table().unmarkForDelete();

    }

  return true;
}

// This code duplicates WBCleanImageSkyModel::calculateAlphaBeta
// Eventually, This Deconvolver code will replace what's in WBCleanImageSkyModel.cc
//  This function must be callable stand-alone, and must not use private vars.
//      This is to allow easy recalculation of alpha with different thresholds
bool Deconvolver::mtcalcpowerlaw(const Vector<std::string>& images,
				 const Vector<std::string>& residuals,
				 const std::string& alphaname,
				 const std::string& betaname,
				 const Quantity& threshold,
				 const bool calcerror)
{
  LogIO os(LogOrigin("Deconvolver", "mtcalcpowerlaw()", WHERE));

  unsigned int ntaylor = images.nelements();

  if(ntaylor<2)
    {
      os << LogIO::SEVERE << "Please enter at-least two Taylor-coefficient images" << LogIO::POST;
      return false;
    }
  else
    {

      // Check that the images exist on disk

      os << "Calculating spectral index";
      if(ntaylor>3) os << " and spectral curvature";
      os << " from " << ntaylor << " restored images, using a mask defined by a threshold of " << threshold.getValue(std::string("Jy")) << " Jy " << LogIO::POST;
    }
  
  // Open restored images 
  PagedImage<float> imtaylor0(images[0]);
  PagedImage<float> imtaylor1(images[1]);

  // Check shapes
  if( imtaylor0.shape() != imtaylor1.shape() )
    {
      os << LogIO::SEVERE << "Taylor-coefficient image shapes must match." << LogIO::POST;
      return false;
    }

  // Create empty alpha image
  PagedImage<float> imalpha(imtaylor0.shape(),imtaylor0.coordinates(),alphaname); 
  imalpha.set(0.0);

  float specthreshold = threshold.getValue(std::string("Jy"));
  
  // Create a mask - make this adapt to the signal-to-noise 
  LatticeExpr<float> mask1(iif((imtaylor0)>(specthreshold),1.0,0.0));
  LatticeExpr<float> mask0(iif((imtaylor0)>(specthreshold),0.0,1.0));

  /////// Calculate alpha
  LatticeExpr<float> alphacalc( ((imtaylor1)*mask1)/((imtaylor0)+(mask0)) );
  imalpha.copyData(alphacalc);

  // Set the restoring beam for alpha
  ImageInfo ii = imalpha.imageInfo();
  ii.setRestoringBeam( (imtaylor0.imageInfo()).restoringBeam() );
  imalpha.setImageInfo(ii);
  //imalpha.setUnits(Unit("Spectral Index"));
  imalpha.table().unmarkForDelete();

  // Make a mask for the alpha image
  LatticeExpr<bool> lemask(iif((imtaylor0 > specthreshold) , true, false));

  createMask(lemask, imalpha);
  os << "Written Spectral Index Image : " << alphaname << LogIO::POST;


  ////// Calculate error on alpha, if requested.
  if(calcerror)
    {
      if( residuals.nelements() != ntaylor )
	{
	  os << LogIO::WARN << "Number of residual images is different from number of restored images. Not calculating alpha-error map." << LogIO::POST;
	}
      else
	{
	  PagedImage<float> imalphaerror(imtaylor0.shape(),imtaylor0.coordinates(),alphaname+std::string(".error"));
	  imalphaerror.set(0.0);
	  
	  /* Open residual images */
	  PagedImage<float> residual0(residuals[0]);
	  PagedImage<float> residual1(residuals[1]);

	  if( residual0.shape() != residual1.shape() || residual0.shape() != imtaylor0.shape() )
	    {
	      os << LogIO::WARN << "Shapes of residual images (and/or restored images) do not match. Not calculating alpha-error map." << LogIO::POST;
	    }
	  else
	    {
	      LatticeExpr<float> alphacalcerror( abs(alphacalc) * sqrt( ( (residual0*mask1)/(imtaylor0+mask0) )*( (residual0*mask1)/(imtaylor0+mask0) ) + ( (residual1*mask1)/(imtaylor1+mask0) )*( (residual1*mask1)/(imtaylor1+mask0) )  ) );
	      imalphaerror.copyData(alphacalcerror);
	      imalphaerror.setImageInfo(ii);
	      createMask(lemask, imalphaerror);
	      imalphaerror.table().unmarkForDelete();      
	      os << "Written Spectral Index Error Image : " << alphaname << ".error" << LogIO::POST;
	      
	      //          mergeDataError( imalpha, imalphaerror, alphaerrorname+".new" );
	    }

	}

    }// end if calcerror

  ////// Calculate beta, if enough images are given.
  if(ntaylor>2)
    {
      PagedImage<float> imbeta(imtaylor0.shape(),imtaylor0.coordinates(),betaname); 
      imbeta.set(0.0);
      PagedImage<float> imtaylor2(images[2]);
      if( imtaylor2.shape() != imtaylor0.shape() )
	{
	  os << LogIO::WARN << "Restored image shapes do not match. Not calculating 'beta'" << LogIO::POST;
	}
      else
	{
	  LatticeExpr<float> betacalc( ((imtaylor2)*mask1)/((imtaylor0)+(mask0))-0.5*(imalpha)*(imalpha-1.0) );
	  imbeta.copyData(betacalc);
	  imbeta.setImageInfo(ii);
	  //imbeta.setUnits(Unit("Spectral Curvature"));
	  createMask(lemask, imbeta);
	  imbeta.table().unmarkForDelete();
	  
	  os << "Written Spectral Curvature Image : " << betaname << LogIO::POST;
	}
    }
  
  return true;
}

// This is also a copy of WBCleanImageSkyModel::createMask
// Eventually, WBCleanImageSkyModel must use this Deconvolver version.
bool Deconvolver::createMask(LatticeExpr<bool> &lemask, ImageInterface<float> &outimage)
{
      ImageRegion outreg = outimage.makeMask("mask0",false,true);
      LCRegion& outmask=outreg.asMask();
      outmask.copyData(lemask);
      outimage.defineRegion("mask0",outreg, RegionHandler::Masks, true);
      outimage.setDefaultMask("mask0");
      return true;
}


} //# NAMESPACE CASA - END
