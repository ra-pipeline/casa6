#include <memory>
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
//#        casacore::Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#
//# $Id$

#ifndef SYNTHESIS_SIIMAGESTORE_H
#define SYNTHESIS_SIIMAGESTORE_H

#include <casacore/casa/aips.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/lattices/Lattices/LatticeLocker.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <synthesis/ImagerObjects/SynthesisUtilMethods.h>

namespace casa { //# NAMESPACE CASA - BEGIN
  
  template <class T>
  void openImage(const casacore::String& imagenamefull,std::shared_ptr<casacore::ImageInterface<T> >* img);
    

class SIImageStore 
{
 public:
  enum IMAGE_IDS {MASK=0,PSF,MODEL,RESIDUAL,WEIGHT,IMAGE,SUMWT,GRIDWT,PB,FORWARDGRID,BACKWARDGRID, IMAGEPBCOR, MAX_IMAGE_IDS};

  // Default constructor
  SIImageStore();

  // Construct an Image Store from images on disk
  SIImageStore(
    const casacore::String &imagename,
    const bool ignorefacets=false,
    const bool noRequireSumwt=false,
    const bool makeSingleDishStore=false
  );

  SIImageStore(
    const casacore::String &imagename,
    const casacore::CoordinateSystem &imcoordsys,
    const casacore::IPosition &imshape,
    const casacore::String &objectname,
    const casacore::Record &miscinfo,
    // const casacore::Int nfacets=1,
    const bool overwrite=false,
    const bool useweightimage=false,
    const bool issingledishstore=false
  );

  SIImageStore(
    const std::shared_ptr<casacore::ImageInterface<float> > &modelim,
    const std::shared_ptr<casacore::ImageInterface<float> > &residim,
    const std::shared_ptr<casacore::ImageInterface<float> > &psfim,
    const std::shared_ptr<casacore::ImageInterface<float> > &weightim,
    const std::shared_ptr<casacore::ImageInterface<float> > &restoredim,
    const std::shared_ptr<casacore::ImageInterface<float> > &maskim,
    const std::shared_ptr<casacore::ImageInterface<float> > &sumwtim,
    const std::shared_ptr<casacore::ImageInterface<float> > &gridwtim,
    const std::shared_ptr<casacore::ImageInterface<float> > &pbim,
    const std::shared_ptr<casacore::ImageInterface<float> > &restoredpbcorim,
    const std::shared_ptr<casacore::ImageInterface<float> > &tempworkim,
    const casacore::CoordinateSystem &csys,
    const casacore::IPosition &imshape,
    const casacore::String &imagename,
    const casacore::String &objectname,
    const casacore::Record &miscinfo,
    const int facet=0, const int nfacets=1,
    const int chan=0, const int nchanchunks=1,
    const int pol=0, const int npolchunks=1,
    const bool useweightimage=false
  );


  virtual void init();

  virtual ~SIImageStore();


  casacore::IPosition getShape();
  casacore::String getName();
  casacore::String imageFullName(IMAGE_IDS imageId);

  virtual casacore::String getType(){return "default";}

  virtual std::shared_ptr<casacore::ImageInterface<float> > psf(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > residual(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > weight(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > model(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > image(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > mask(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<casacore::Complex> > forwardGrid(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<casacore::Complex> > backwardGrid(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > sumwt(unsigned int term=0);


  virtual std::shared_ptr<casacore::ImageInterface<float> > alpha(){throw(casacore::AipsError("No Alpha for 1 term"));};
  virtual std::shared_ptr<casacore::ImageInterface<float> > beta(){throw(casacore::AipsError("No Beta for 1 term"));};
  ///Gridwgt is for weight density sharing (Brigg's) thus only term 0 is done
  //default will be just 1 plane of densities for all fields
  virtual std::shared_ptr<casacore::ImageInterface<float> > gridwt(casacore::IPosition newshape=casacore::IPosition(0));
  virtual std::shared_ptr<casacore::ImageInterface<float> > pb(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > imagepbcor(unsigned int term=0);
  ///This returns a temporary image of same size/coordinates ...it stays alive as long as this object stays up
  virtual std::shared_ptr<casacore::ImageInterface<float> > tempworkimage(unsigned int term=0);

  virtual void setModelImageOne( const casacore::String &modelname, int nterm=-1 );
  virtual void setModelImage( const casacore::Vector<casacore::String> &modelnames );
  virtual casacore::Vector<casacore::String> getModelImageName();
  virtual void setWeightDensity( std::shared_ptr<SIImageStore> imagetoset );
  virtual bool doesImageExist(casacore::String imagename);

  void setObjectName(const casacore::String);
  void setMiscInfo(const casacore::Record miscinfo);

  virtual void resetImages( bool resetpsf, bool resetresidual, bool resetweight );
  virtual void addImages( std::shared_ptr<SIImageStore> imagestoadd, 
			  bool addpsf, bool addresidual, bool addweight, bool adddensity );

  ///// Normalizers
  virtual void dividePSFByWeight(const float pblimit=FLT_MIN);
  virtual void normalizePrimaryBeam(const float pblimit=FLT_MIN);
  virtual void divideResidualByWeight(const float pblimit=FLT_MIN, const casacore::String normtype="flatnoise");
  virtual void divideResidualByWeightSD(const float pblimit=FLT_MIN);
  virtual void divideModelByWeight(const float pblimit=FLT_MIN, const casacore::String normtype="flatnoise");
  virtual void multiplyModelByWeight(const float pblimit=FLT_MIN, const casacore::String normtype="flatnoise");
  virtual void divideWeightBySumwt();
  /// Other
  virtual bool releaseLocks();
  virtual bool releaseComplexGrids();
  void releaseImage( std::shared_ptr<casacore::ImageInterface<float> > &im );
  void releaseImage( std::shared_ptr<casacore::ImageInterface<casacore::Complex> > &im );
  virtual double getReferenceFrequency(){return 0.0;}
  virtual unsigned int getNTaylorTerms(bool dopsf=false); //{return 1;};
  casacore::GaussianBeam getPSFGaussian(float psfcutoff=0.35);
  //  virtual casacore::GaussianBeam restorePlane();
  virtual void restore(casacore::GaussianBeam& rbeam, casacore::String& usebeam,unsigned int term=0, float psfcutoff=0.35 );
  virtual void pbcor(unsigned int term);
  virtual void pbcor(){pbcor(0);}


  ////////// Restoring Beams
  virtual void makeImageBeamSet(float psfcutoff=0.35, const bool forcefit=false);
  casacore::ImageBeamSet getBeamSet(float psfcutoff=0.35);
  virtual void setBeamSet(const casacore::ImageBeamSet& bs);
  //get the beamSet of a given channel only
  virtual casacore::ImageBeamSet getChannelBeamSet(const int chan);
  //get the beamSet for a range of channel begining and end inclusive
  virtual casacore::ImageBeamSet getChannelSliceBeamSet(const int begChan, const int endChan);
    
  virtual void printBeamSet(bool verbose=false);
  casacore::GaussianBeam findGoodBeam();
  void lineFit(casacore::Vector<float> &data, casacore::Vector<bool> &flag, casacore::Vector<float> &fit, unsigned int lim1, unsigned int lim2);
  float calcMean(casacore::Vector<float> &vect, casacore::Vector<bool> &flag);
  float calcStd(casacore::Vector<float> &vect, casacore::Vector<bool> &flag, casacore::Vector<float> &fit);
  float calcStd(casacore::Vector<float> &vect, casacore::Vector<bool> &flag, float mean);

  // The images internall will reference back to a given section of the main of this.
  //nfacets = nx_facets*ny_facets...assumption has been made  nx_facets==ny_facets
  virtual std::shared_ptr<SIImageStore> getSubImageStore(const int facet=0, const int nfacets=1, 
						    const int chan=0, const int nchanchunks=1, 
						    const int pol=0, const int npolchunks=1);

  bool getUseWeightImage(casacore::ImageInterface<float>& target);

  //  virtual casacore::Bool hasSensitivity(){return doesImageExist(itsImageName+imageExts(WEIGHT));}
  virtual bool hasPB(){return doesImageExist(itsImageName+imageExts(PB));}

  virtual bool hasSensitivity(){return (bool) itsWeight;}
  //virtual casacore::Bool hasPB(){return (bool) itsPB;}

  virtual bool hasMask(){return doesImageExist(itsImageName+imageExts(MASK)); }
  //  virtual casacore::Bool hasModel() {return (bool) itsModel;}
  virtual bool hasModel() {return doesImageExist(itsImageName+imageExts(MODEL));}
  virtual bool hasPsf() {return (bool) itsPsf;}
  //  virtual casacore::Bool hasPsfImage()  {return doesImageExist(itsImageName+imageExts(PSF));}
  virtual bool hasResidual() {return (bool) itsResidual;}
  virtual bool hasResidualImage() {return doesImageExist(itsImageName+imageExts(RESIDUAL));}
  virtual bool hasSumWt() {return (bool) itsSumWt;}
  //  {return doesImageExist(itsImageName+imageExts(SUMWT));}
  virtual bool hasRestored() {return doesImageExist(itsImageName+imageExts(IMAGE));}

  // Image Statistics....
  float getPeakResidual();
  float getPeakResidualWithinMask();
  float getModelFlux(unsigned int term=0);
  virtual bool isModelEmpty();
  virtual float getPSFSidelobeLevel();
  virtual void setPSFSidelobeLevel(const float lev);
  void findMinMax(const casacore::Array<float>& lattice,
		  const casacore::Array<float>& mask,
		  float& minVal, float& maxVal,
		  float& minValMask, float& maxValMask);
  virtual void printImageStats();
  virtual casacore::Array<double> calcRobustRMS(casacore::Array<double>& mdns, 
                                                        const float pbmasklevel=0.0, const bool fastcalc=true); 
  float getMaskSum();

  //
  //---------------------------------------------------------------
  //
  void makePersistent(casacore::String& fileName);
  void recreate(casacore::String& fileName);

  void validate();


  void setDataPolFrame(StokesImageUtil::PolRep datapolrep) {itsDataPolRep = datapolrep;};
  StokesImageUtil::PolRep getDataPolFrame(){ return itsDataPolRep;};
  virtual void calcSensitivity();
  virtual double calcFractionalBandwidth();// Not implemented for SIImageStore. Only for multi-term. 

  casacore::CoordinateSystem getCSys(){return itsCoordSys;}

  ///estimate of Memory to be used by the images held in KiloBytes
  
  virtual long estimateRAM();
  ///Make an existing PagedImage complex the same shape as this imagestore
  ///coordsys and shape...effectively copies intersecting region data 
  bool intersectComplexImage(const casacore::String& inputImage);
  static bool createMask(casacore::LatticeExpr<bool> &lemask, std::shared_ptr<casacore::ImageInterface<float> >outimage);
  static bool copyMask(std::shared_ptr<casacore::ImageInterface<float> >inimage, std::shared_ptr<casacore::ImageInterface<float> >outimage);
  static void removeMask(std::shared_ptr<casacore::ImageInterface<float> >im);


  std::shared_ptr<casacore::ImageInterface<float> > makeSubImage(const int facet, const int nfacets,
						  const int chan, const int nchanchunks,
						  const int pol, const int npolchunks,
						  casacore::ImageInterface<float>& image);

protected:
  double memoryBeforeLattice();
  casacore::IPosition tileShape();

  void regridToModelImage(casacore::ImageInterface<float> &inputimage, int term=0 );

  casacore::Matrix<float> getSumWt(casacore::ImageInterface<float>& target);
  void setSumWt(casacore::ImageInterface<float>& target, casacore::Matrix<float>& sumwt);
  void setUseWeightImage(casacore::ImageInterface<float>& target, bool useweightimage);

  void fillSumWt(int term=0);
  bool divideImageByWeightVal( casacore::ImageInterface<float>& target );
  void normPSF(int term=0);

  void makePBFromWeight(const float pblimit);
  void makePBImage(const float pblimit);

  void accessImage( std::shared_ptr<casacore::ImageInterface<float> > &ptr, 
		    std::shared_ptr<casacore::ImageInterface<float> > &parentptr, 
		    const casacore::String label );

  std::shared_ptr<casacore::ImageInterface<float> > openImage(const casacore::String imagenamefull, 
					       const bool overwrite, 
					       const bool dosumwt=false,
								   const int nfacetsperside=1, const  bool checkCoord=true);

  void buildImage(std::shared_ptr<casacore::ImageInterface<float> > &imptr, casacore::IPosition shape, casacore::CoordinateSystem csys, const casacore::String name);
  void buildImage(std::shared_ptr<casacore::ImageInterface<float> > &imptr,const casacore::String name);


  double getPbMax();
  double getPbMax(int pol, int chan);

  //casacore::Bool copyMask(std::shared_ptr<casacore::ImageInterface<casacore::Float> >inimage, std::shared_ptr<casacore::ImageInterface<casacore::Float> >outimage);

  
  void rescaleResolution(int chan, casacore::ImageInterface<float>& subResidual, const casacore::GaussianBeam& newbeam, const casacore::GaussianBeam& oldbeam);

  

  bool findMinMaxLattice(const casacore::Lattice<float>& lattice, const casacore::Lattice<float>& mask, const casacore::Lattice<bool>& pixmask,
			 float& maxAbs, float& maxAbsMask, float& minAbs, float& minAbsMask );


  ///////////////////// Member Objects

  casacore::IPosition itsImageShape, itsParentImageShape;
  casacore::String itsImageName;
  casacore::CoordinateSystem itsCoordSys, itsParentCoordSys;

  bool itsOverWrite;
  bool itsUseWeight;
  casacore::String itsObjectName;
  casacore::Record itsMiscInfo;
  std::shared_ptr<casacore::ImageInterface<float> > itsMask, itsParentMask, itsGridWt; // mutliterm shares this...
  double itsPBScaleFactor;

  int itsNFacets, itsFacetId;
  int itsNChanChunks, itsChanId;
  int itsNPolChunks, itsPolId;

  StokesImageUtil::PolRep itsDataPolRep;

  casacore::ImageBeamSet itsPSFBeams;
  casacore::ImageBeamSet itsRestoredBeams;

  float itsPSFSideLobeLevel;

  // Is this Synthesis Imager imagestore intended to deal with single-dish
  // images ?
  bool itsIsSingleDishStore;

  //
  //------------------------------------------
  // Non-persistent internal variables
  casacore::Vector<casacore::String> imageExts;

  int itsOpened;

private:

  virtual void initMetaInfo(std::shared_ptr<casacore::ImageInterface<float> > &imptr,
                            const casacore::String name);

  std::shared_ptr<casacore::ImageInterface<float> > itsPsf, itsModel, itsResidual, itsWeight, itsImage, itsSumWt, itsImagePBcor, itsPB, itsTempWorkIm;
  std::shared_ptr<casacore::ImageInterface<casacore::Complex> > itsForwardGrid, itsBackwardGrid;

  std::shared_ptr<casacore::ImageInterface<float> > itsParentPsf, itsParentModel, itsParentResidual, itsParentWeight, itsParentImage, itsParentSumWt, itsParentGridWt, itsParentPB, itsParentImagePBcor;
    


  std::shared_ptr<casacore::LatticeLocker> itsReadLock;

};

} //# NAMESPACE CASA - END

#endif
