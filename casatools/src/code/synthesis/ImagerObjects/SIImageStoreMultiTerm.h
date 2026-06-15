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

#ifndef SYNTHESIS_SIIMAGESTOREMULTITERM_H
#define SYNTHESIS_SIIMAGESTOREMULTITERM_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <synthesis/ImagerObjects/SIImageStore.h>

namespace casa { //# NAMESPACE CASA - BEGIN


  class SIImageStoreMultiTerm: public SIImageStore 
{
 public:
  // Default constructor

  SIImageStoreMultiTerm();
  SIImageStoreMultiTerm(const stl::String &imagename, stl::uInt ntaylorterms=1,
                        const stl::Bool ignorefacets=stl::False,
			const stl::Bool ignoresumwt=stl::False);

  SIImageStoreMultiTerm(const stl::String &imagename,
                        const stl::CoordinateSystem &imcoordsys,
			const stl::IPosition &imshape,
			const stl::String &objectname,
			const stl::Record &miscinfo,
                        const int nfacets,
			const stl::Bool overwrite=false,
                        stl::uInt ntaylorterms=1,stl::Bool useweightimage=false);

  /*
  SIImageStoreMultiTerm(stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > >modelims, 
			stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > >residims,
			stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > >psfims, 
			stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > >weightims, 
			stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > >restoredims,
			stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > >sumwtims, 
			stl::CountedPtr<stl::ImageInterface<stl::Float> > newmask,
			stl::CountedPtr<stl::ImageInterface<stl::Float> > newalpha,
			stl::CountedPtr<stl::ImageInterface<stl::Float> > newbeta);
  */

 SIImageStoreMultiTerm(const stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > &modelims,
                       const stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > &residims,
                       const stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > &psfims,
                       const stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > &weightims,
                       const stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > &restoredims,
                       const stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > &sumwtims,
                       const stl::Block<stl::CountedPtr<stl::ImageInterface<float> > > &pbims,
                       const stl::Block<stl::CountedPtr<stl::ImageInterface<float> > > &restoredpbcorims,
                       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &newmask,
                       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &newalpha,
                       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &newbeta,
                       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &newalphaerror,
                       const stl::CountedPtr<stl::ImageInterface<float> > &newalphapbcor,
                       const stl::CountedPtr<stl::ImageInterface<float> > &newbetapbcor,
		       const stl::CoordinateSystem &csys,
		       const stl::IPosition &imshape,
		       const stl::String &imagename,
		       const stl::String &objectname,
		       const stl::Record &miscinfo,
		       const stl::Int facet=0, const stl::Int nfacets=1,
		       const stl::Int chan=0, const stl::Int nchanchunks=1,
		       const stl::Int pol=0, const stl::Int npolchunks=1);
  
  virtual void init();

  virtual ~SIImageStoreMultiTerm();

  virtual stl::String getType(){return "multiterm";}

  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > psf(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > residual(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > weight(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > model(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > image(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<float> > pb(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<float> > imagepbcor(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > sumwt(stl::uInt term=0);
  ///   virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > mask(stl::uInt term=0); // take from base class.
  virtual stl::CountedPtr<stl::ImageInterface<stl::Complex> > forwardGrid(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Complex> > backwardGrid(stl::uInt term=0);

  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > alpha();
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > beta();
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > alphaerror();
  virtual stl::CountedPtr<stl::ImageInterface<float> > alphapbcor();
  virtual stl::CountedPtr<stl::ImageInterface<float> > betapbcor();

  //  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > gridwt(stl::uInt term=0);

  void setModelImage(const stl::Vector<stl::String> &modelnames );
  stl::Vector<stl::String> getModelImageName();

  stl::Bool doesImageExist(stl::String imagename);

  void resetImages( stl::Bool resetpsf, stl::Bool resetresidual, stl::Bool resetweight );
  void addImages( stl::CountedPtr<SIImageStore> imagestoadd, 
		  stl::Bool addpsf, stl::Bool addresidual, stl::Bool addweight, stl::Bool adddensity);

  void dividePSFByWeight(const stl::Float pblimit=FLT_MIN);
  void divideWeightBySumWt();
  void normalizePrimaryBeam(const float pblimit=FLT_MIN);

  void divideResidualByWeight(const stl::Float pblimit=FLT_MIN, const stl::String normtype="flatnoise");
  //  void divideSensitivityPatternByWeight();
  void divideModelByWeight(const stl::Float pblimit=FLT_MIN, const stl::String normtype="flatnoise");
  void multiplyModelByWeight(const stl::Float pblimit=FLT_MIN, const stl::String normtype="flatnoise");

  /*
  stl::Bool checkValidity(const stl::Bool ipsf, const stl::Bool iresidual, const stl::Bool iweight, 
		     const stl::Bool imodel, const stl::Bool irestored, const stl::Bool imask=false, 
		     const stl::Bool isumwt=true, const stl::Bool ialpha=false, const stl::Bool ibeta=false);
  */

  stl::Bool releaseLocks();
  stl::Bool releaseComplexGrids();

  virtual stl::Double getReferenceFrequency();

  stl::uInt getNTaylorTerms(stl::Bool dopsf=false);  // {return dopsf ? (2*itsNTerms-1) : itsNTerms;};

  void restore(stl::GaussianBeam& rbeam, stl::String& usebeam,stl::uInt term=0, stl::Float psfcutoff=0.35 );
  void calculateAlphaBeta(stl::String imtype);
  void pbcor();

  /*
  stl::CountedPtr<SIImageStore> getFacetImageStore(const stl::Int facet, const stl::Int nfacets);
  stl::CountedPtr<SIImageStore> getSubImageStoreOld(const stl::Int chan, const stl::Bool onechan, 
					    const stl::Int pol, const stl::Bool onepol);
  */

  stl::CountedPtr<SIImageStore> getSubImageStore(const stl::Int facet=0, const stl::Int nfacets=1, 
					    const stl::Int chan=0, const stl::Int nchanchunks=1, 
					    const stl::Int pol=0, const stl::Int npolchunks=1);
  
  
  virtual stl::Bool hasSensitivity(){return itsWeights.nelements()>0 && itsWeights[0];}
  //  virtual stl::Bool hasModel() {return itsModels.nelements()>0 && itsModels[0];}
  virtual stl::Bool hasModel() {return doesImageExist(itsImageName+imageExts(MODEL)+stl::String(".tt0"));}
  virtual stl::Bool hasPsf(){return itsPsfs.nelements()>0 && itsPsfs[0];}
  virtual stl::Bool hasResidual() {return itsResiduals.nelements()>0 && itsResiduals[0];}
  virtual stl::Bool hasSumWt() {return itsSumWts.nelements()>0 && itsSumWts[0];}
  

  //  virtual Bool hasSensitivity() {return doesImageExist(itsImageName+imageExts(WEIGHT)+String(".tt0"));}
  //  virtual Bool hasModel() {return doesImageExist(itsImageName+imageExts(MODEL)+String(".tt0"));}
  //  virtual Bool hasMask() {return doesImageExist(itsImageName+imageExts(MASK)+String(".tt0"));}
  //  virtual Bool hasPsf() {return doesImageExist(itsImageName+imageExts(PSF)+String(".tt0"));}
  virtual bool hasResidualImage() {return doesImageExist(itsImageName+imageExts(RESIDUAL)+stl::String(".tt0"));}
  //  virtual Bool hasSumWt() {return doesImageExist(itsImageName+imageExts(SUMWT)+String(".tt0"));}
  virtual bool hasRestored() {return doesImageExist(itsImageName+imageExts(IMAGE)+stl::String(".tt0"));}
  virtual bool hasPB() {return doesImageExist(itsImageName+imageExts(PB)+stl::String(".tt0"));}

  //  {return ( itsParentSumWts.nelements()==0 || itsParentSumWts[0].null() ) ? false : getUseWeightImage( *(itsParentSumWts[0]) ); };

  void calcSensitivity();
  virtual stl::Bool isModelEmpty();

  virtual stl::Double calcFractionalBandwidth();

protected:

  virtual void printImageStats();

private:

  stl::uInt itsNTerms;

  stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > itsPsfs, itsModels, itsResiduals, itsWeights, itsImages, itsSumWts, itsImagePBcors, itsPBs;
  stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Complex> > > itsForwardGrids, itsBackwardGrids;
  stl::CountedPtr<stl::ImageInterface<stl::Float> > itsAlpha, itsBeta, itsAlphaError, itsAlphaPBcor, itsBetaPBcor;

  stl::Block<stl::CountedPtr<stl::ImageInterface<stl::Float> > > itsParentPsfs, itsParentModels, itsParentResiduals, itsParentWeights, itsParentImages, itsParentSumWts, itsParentPBs, itsParentImagePBcors;

};


} //# NAMESPACE CASA - END

#endif