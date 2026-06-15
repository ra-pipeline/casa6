//# SIImageStore.h: Imager functionality sits here; 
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
//#
//# $Id$

#ifndef SYNTHESIS_SIIMAGESTORE_H
#define SYNTHESIS_SIIMAGESTORE_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>

#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <synthesis/ImagerObjects/SynthesisUtilMethods.h>

namespace casa { //# NAMESPACE CASA - BEGIN
  
  template <class T>
  void openImage(const stl::String& imagenamefull,stl::CountedPtr<stl::ImageInterface<T> >* img);
    

class SIImageStore 
{
 public:
  enum IMAGE_IDS {MASK=0,PSF,MODEL,RESIDUAL,WEIGHT,IMAGE,SUMWT,GRIDWT,PB,FORWARDGRID,BACKWARDGRID, IMAGEPBCOR, MAX_IMAGE_IDS};

  // Default constructor
  SIImageStore();

  // Construct an Image Store from images on disk
  SIImageStore(
    const stl::String &imagename,
    const stl::Bool ignorefacets=stl::False,
    const stl::Bool noRequireSumwt=stl::False,
    const stl::Bool makeSingleDishStore=stl::False
  );

  SIImageStore(
    const stl::String &imagename,
    const stl::CoordinateSystem &imcoordsys,
    const stl::IPosition &imshape,
    const stl::String &objectname,
    const stl::Record &miscinfo,
    // const stl::Int nfacets=1,
    const stl::Bool overwrite=stl::False,
    const stl::Bool useweightimage=stl::False,
    const stl::Bool issingledishstore=stl::False
  );

  SIImageStore(
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &modelim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &residim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &psfim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &weightim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &restoredim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &maskim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &sumwtim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &gridwtim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &pbim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &restoredpbcorim,
    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &tempworkim,
    const stl::CoordinateSystem &csys,
    const stl::IPosition &imshape,
    const stl::String &imagename,
    const stl::String &objectname,
    const stl::Record &miscinfo,
    const stl::Int facet=0, const stl::Int nfacets=1,
    const stl::Int chan=0, const stl::Int nchanchunks=1,
    const stl::Int pol=0, const stl::Int npolchunks=1,
    const stl::Bool useweightimage=stl::False
  );


  virtual void init();

  virtual ~SIImageStore();


  stl::IPosition getShape();
  stl::String getName();
  stl::String imageFullName(IMAGE_IDS imageId);

  virtual stl::String getType(){return "default";}

  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > psf(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > residual(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > weight(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > model(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > image(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > mask(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Complex> > forwardGrid(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Complex> > backwardGrid(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > sumwt(stl::uInt term=0);


  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > alpha(){throw(stl::AipsError("No Alpha for 1 term"));};
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > beta(){throw(stl::AipsError("No Beta for 1 term"));};
  ///Gridwgt is for weight density sharing (Brigg's) thus only term 0 is done
  //default will be just 1 plane of densities for all fields
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > gridwt(stl::IPosition newshape=stl::IPosition(0));
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > pb(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > imagepbcor(stl::uInt term=0);
  ///This returns a temporary image of same size/coordinates ...it stays alive as long as this object stays up
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > tempworkimage(stl::uInt term=0);

  virtual void setModelImageOne( const stl::String &modelname, stl::Int nterm=-1 );
  virtual void setModelImage( const stl::Vector<stl::String> &modelnames );
  virtual stl::Vector<stl::String> getModelImageName();
  virtual void setWeightDensity( stl::CountedPtr<SIImageStore> imagetoset );
  virtual stl::Bool doesImageExist(stl::String imagename);

  void setObjectName(const stl::String);
  void setMiscInfo(const stl::Record miscinfo);

  virtual void resetImages( stl::Bool resetpsf, stl::Bool resetresidual, stl::Bool resetweight );
  virtual void addImages( stl::CountedPtr<SIImageStore> imagestoadd, 
			  stl::Bool addpsf, stl::Bool addresidual, stl::Bool addweight, stl::Bool adddensity );

  ///// Normalizers
  virtual void dividePSFByWeight(const stl::Float pblimit=FLT_MIN);
  virtual void normalizePrimaryBeam(const stl::Float pblimit=FLT_MIN);
  virtual void divideResidualByWeight(const stl::Float pblimit=FLT_MIN, const stl::String normtype="flatnoise");
  virtual void divideResidualByWeightSD(const stl::Float pblimit=FLT_MIN);
  virtual void divideModelByWeight(const stl::Float pblimit=FLT_MIN, const stl::String normtype="flatnoise");
  virtual void multiplyModelByWeight(const stl::Float pblimit=FLT_MIN, const stl::String normtype="flatnoise");
  virtual void divideWeightBySumwt();
  /// Other
  virtual stl::Bool releaseLocks();
  virtual stl::Bool releaseComplexGrids();
  void releaseImage( stl::CountedPtr<stl::ImageInterface<stl::Float> > &im );
  void releaseImage( stl::CountedPtr<stl::ImageInterface<stl::Complex> > &im );
  virtual stl::Double getReferenceFrequency(){return 0.0;}
  virtual stl::uInt getNTaylorTerms(stl::Bool dopsf=stl::False); //{return 1;};
  stl::GaussianBeam getPSFGaussian(stl::Float psfcutoff=0.35);
  //  virtual stl::GaussianBeam restorePlane();
  virtual void restore(stl::GaussianBeam& rbeam, stl::String& usebeam,stl::uInt term=0, stl::Float psfcutoff=0.35 );
  virtual void pbcor(stl::uInt term);
  virtual void pbcor(){pbcor(0);}


  ////////// Restoring Beams
  virtual void makeImageBeamSet(stl::Float psfcutoff=0.35, const stl::Bool forcefit=false);
  casacore::ImageBeamSet getBeamSet(stl::Float psfcutoff=0.35);
  virtual void setBeamSet(const casacore::ImageBeamSet& bs);
  //get the beamSet of a given channel only
  virtual casacore::ImageBeamSet getChannelBeamSet(const stl::Int chan);
  //get the beamSet for a range of channel begining and end inclusive
  virtual casacore::ImageBeamSet getChannelSliceBeamSet(const stl::Int begChan, const stl::Int endChan);
    
  virtual void printBeamSet(stl::Bool verbose=stl::False);
  stl::GaussianBeam findGoodBeam();
  void lineFit(stl::Vector<stl::Float> &data, stl::Vector<stl::Bool> &flag, stl::Vector<stl::Float> &fit, stl::uInt lim1, stl::uInt lim2);
  stl::Float calcMean(stl::Vector<stl::Float> &vect, stl::Vector<stl::Bool> &flag);
  stl::Float calcStd(stl::Vector<stl::Float> &vect, stl::Vector<stl::Bool> &flag, stl::Vector<stl::Float> &fit);
  stl::Float calcStd(stl::Vector<stl::Float> &vect, stl::Vector<stl::Bool> &flag, stl::Float mean);

  // The images internall will reference back to a given section of the main of this.
  //nfacets = nx_facets*ny_facets...assumption has been made  nx_facets==ny_facets
  virtual stl::CountedPtr<SIImageStore> getSubImageStore(const stl::Int facet=0, const stl::Int nfacets=1, 
						    const stl::Int chan=0, const stl::Int nchanchunks=1, 
						    const stl::Int pol=0, const stl::Int npolchunks=1);

  stl::Bool getUseWeightImage(stl::ImageInterface<stl::Float>& target);

  //  virtual stl::Bool hasSensitivity(){return doesImageExist(itsImageName+imageExts(WEIGHT));}
  virtual stl::Bool hasPB(){return doesImageExist(itsImageName+imageExts(PB));}

  virtual stl::Bool hasSensitivity(){return (bool) itsWeight;}
  //virtual stl::Bool hasPB(){return (bool) itsPB;}

  virtual stl::Bool hasMask(){return doesImageExist(itsImageName+imageExts(MASK)); }
  //  virtual stl::Bool hasModel() {return (bool) itsModel;}
  virtual stl::Bool hasModel() {return doesImageExist(itsImageName+imageExts(MODEL));}
  virtual stl::Bool hasPsf() {return (bool) itsPsf;}
  //  virtual stl::Bool hasPsfImage()  {return doesImageExist(itsImageName+imageExts(PSF));}
  virtual stl::Bool hasResidual() {return (bool) itsResidual;}
  virtual stl::Bool hasResidualImage() {return doesImageExist(itsImageName+imageExts(RESIDUAL));}
  virtual stl::Bool hasSumWt() {return (bool) itsSumWt;}
  //  {return doesImageExist(itsImageName+imageExts(SUMWT));}
  virtual stl::Bool hasRestored() {return doesImageExist(itsImageName+imageExts(IMAGE));}

  // Image Statistics....
  stl::Float getPeakResidual();
  stl::Float getPeakResidualWithinMask();
  stl::Float getModelFlux(stl::uInt term=0);
  virtual stl::Bool isModelEmpty();
  virtual stl::Float getPSFSidelobeLevel();
  virtual void setPSFSidelobeLevel(const stl::Float lev);
  void findMinMax(const stl::Array<stl::Float>& lattice,
		  const stl::Array<stl::Float>& mask,
		  stl::Float& minVal, stl::Float& maxVal,
		  stl::Float& minValMask, stl::Float& maxValMask);
  virtual void printImageStats();
  virtual stl::Array<stl::Double> calcRobustRMS(stl::Array<stl::Double>& mdns, 
                                                        const stl::Float pbmasklevel=0.0, const stl::Bool fastcalc=true); 
  stl::Float getMaskSum();

  //
  //---------------------------------------------------------------
  //
  void makePersistent(stl::String& fileName);
  void recreate(stl::String& fileName);

  void validate();


  void setDataPolFrame(StokesImageUtil::PolRep datapolrep) {itsDataPolRep = datapolrep;};
  StokesImageUtil::PolRep getDataPolFrame(){ return itsDataPolRep;};
  virtual void calcSensitivity();
  virtual stl::Double calcFractionalBandwidth();// Not implemented for SIImageStore. Only for multi-term. 

  stl::CoordinateSystem getCSys(){return itsCoordSys;}

  ///estimate of Memory to be used by the images held in KiloBytes
  
  virtual stl::Long estimateRAM();
  ///Make an existing PagedImage complex the same shape as this imagestore
  ///coordsys and shape...effectively copies intersecting region data 
  stl::Bool intersectComplexImage(const stl::String& inputImage);
  static stl::Bool createMask(casacore::LatticeExpr<stl::Bool> &lemask, stl::CountedPtr<stl::ImageInterface<stl::Float> >outimage);
  static stl::Bool copyMask(stl::CountedPtr<stl::ImageInterface<stl::Float> >inimage, stl::CountedPtr<stl::ImageInterface<stl::Float> >outimage);
  static void removeMask(stl::CountedPtr<stl::ImageInterface<stl::Float> >im);


  stl::CountedPtr<stl::ImageInterface<stl::Float> > makeSubImage(const stl::Int facet, const stl::Int nfacets,
						  const stl::Int chan, const stl::Int nchanchunks,
						  const stl::Int pol, const stl::Int npolchunks,
						  stl::ImageInterface<stl::Float>& image);

protected:
  stl::Double memoryBeforeLattice();
  stl::IPosition tileShape();

  void regridToModelImage(stl::ImageInterface<stl::Float> &inputimage, stl::Int term=0 );

  stl::Matrix<stl::Float> getSumWt(stl::ImageInterface<stl::Float>& target);
  void setSumWt(stl::ImageInterface<stl::Float>& target, stl::Matrix<stl::Float>& sumwt);
  void setUseWeightImage(stl::ImageInterface<stl::Float>& target, stl::Bool useweightimage);

  void fillSumWt(stl::Int term=0);
  stl::Bool divideImageByWeightVal( stl::ImageInterface<stl::Float>& target );
  void normPSF(stl::Int term=0);

  void makePBFromWeight(const stl::Float pblimit);
  void makePBImage(const stl::Float pblimit);

  void accessImage( stl::CountedPtr<stl::ImageInterface<stl::Float> > &ptr, 
		    stl::CountedPtr<stl::ImageInterface<stl::Float> > &parentptr, 
		    const stl::String label );

  stl::CountedPtr<stl::ImageInterface<stl::Float> > openImage(const stl::String imagenamefull, 
					       const stl::Bool overwrite, 
					       const stl::Bool dosumwt=stl::False,
								   const stl::Int nfacetsperside=1, const  stl::Bool checkCoord=stl::True);

  void buildImage(stl::CountedPtr<stl::ImageInterface<stl::Float> > &imptr, stl::IPosition shape, stl::CoordinateSystem csys, const stl::String name);
  void buildImage(stl::CountedPtr<stl::ImageInterface<stl::Float> > &imptr,const stl::String name);


  stl::Double getPbMax();
  stl::Double getPbMax(stl::Int pol, stl::Int chan);

  //stl::Bool copyMask(stl::CountedPtr<stl::ImageInterface<stl::Float> >inimage, stl::CountedPtr<stl::ImageInterface<stl::Float> >outimage);

  
  void rescaleResolution(stl::Int chan, stl::ImageInterface<stl::Float>& subResidual, const stl::GaussianBeam& newbeam, const stl::GaussianBeam& oldbeam);

  

  stl::Bool findMinMaxLattice(const casacore::Lattice<stl::Float>& lattice, const casacore::Lattice<stl::Float>& mask, const casacore::Lattice<stl::Bool>& pixmask,
			 stl::Float& maxAbs, stl::Float& maxAbsMask, stl::Float& minAbs, stl::Float& minAbsMask );


  ///////////////////// Member Objects

  stl::IPosition itsImageShape, itsParentImageShape;
  stl::String itsImageName;
  stl::CoordinateSystem itsCoordSys, itsParentCoordSys;

  stl::Bool itsOverWrite;
  stl::Bool itsUseWeight;
  stl::String itsObjectName;
  stl::Record itsMiscInfo;
  stl::CountedPtr<stl::ImageInterface<stl::Float> > itsMask, itsParentMask, itsGridWt; // mutliterm shares this...
  stl::Double itsPBScaleFactor;

  stl::Int itsNFacets, itsFacetId;
  stl::Int itsNChanChunks, itsChanId;
  stl::Int itsNPolChunks, itsPolId;

  StokesImageUtil::PolRep itsDataPolRep;

  casacore::ImageBeamSet itsPSFBeams;
  casacore::ImageBeamSet itsRestoredBeams;

  stl::Float itsPSFSideLobeLevel;

  // Is this Synthesis Imager imagestore intended to deal with single-dish
  // images ?
  stl::Bool itsIsSingleDishStore;

  //
  //------------------------------------------
  // Non-persistent internal variables
  stl::Vector<stl::String> imageExts;

  stl::Int itsOpened;

private:

  virtual void initMetaInfo(stl::CountedPtr<stl::ImageInterface<stl::Float> > &imptr,
                            const stl::String name);

  stl::CountedPtr<stl::ImageInterface<stl::Float> > itsPsf, itsModel, itsResidual, itsWeight, itsImage, itsSumWt, itsImagePBcor, itsPB, itsTempWorkIm;
  stl::CountedPtr<stl::ImageInterface<stl::Complex> > itsForwardGrid, itsBackwardGrid;

  stl::CountedPtr<stl::ImageInterface<stl::Float> > itsParentPsf, itsParentModel, itsParentResidual, itsParentWeight, itsParentImage, itsParentSumWt, itsParentGridWt, itsParentPB, itsParentImagePBcor;
    


  stl::CountedPtr<stl::LatticeLocker> itsReadLock;

};

} //# NAMESPACE CASA - END

#endif