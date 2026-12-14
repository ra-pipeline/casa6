//# SIImageStoreMultiTerm.cc: Implementation of Imager.h
//# Copyright (C) 1997-2008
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
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$

#include <string>
#include <casacore/casa/Exceptions/Error.h>
#include <iostream>
#include <sstream>

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/ArrayLogical.h>

#include <casacore/casa/Logging.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <casacore/casa/OS/DirectoryIterator.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/OS/Path.h>

#include <casacore/casa/OS/HostInfo.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/ms/MeasurementSets/MSHistoryHandler.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Regions/ImageRegion.h>

#include <synthesis/ImagerObjects/SIImageStoreMultiTerm.h>

#include <casacore/casa/Arrays/MatrixMath.h>
#include <casacore/scimath/Mathematics/MatrixMathLA.h>

#include <sys/types.h>
#include <unistd.h>
#include "SIImageStoreMultiTerm.h"
using namespace std;

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

  //////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////
  
  SIImageStoreMultiTerm::SIImageStoreMultiTerm():SIImageStore()
  {
    itsNTerms=0;

    itsPsfs.resize(0);
    itsModels.resize(0);
    itsResiduals.resize(0);
    itsWeights.resize(0);
    itsImages.resize(0);
    itsSumWts.resize(0);
    itsImagePBcors.resize(0);
    itsPBs.resize(0);
    
    itsForwardGrids.resize(0);
    itsBackwardGrids.resize(0);

    itsUseWeight=false;

    init();

    validate();

  }

  // Used from SynthesisNormalizer::makeImageStore()
  SIImageStoreMultiTerm::SIImageStoreMultiTerm(const std::string &imagename,
					       const CoordinateSystem &imcoordsys,
					       const IPosition &imshape,
					       const std::string &objectname,
					       const Record &miscinfo,
					       const int /*nfacets*/,
					       const bool /*overwrite*/,
					       unsigned int ntaylorterms,
					       bool useweightimage)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","Open new Images",WHERE) );

    itsNTerms = ntaylorterms;

    itsPsfs.resize(2 * itsNTerms - 1);
    itsModels.resize(itsNTerms);
    itsResiduals.resize(itsNTerms);
    itsWeights.resize(2 * itsNTerms - 1);
    itsImages.resize(itsNTerms);
    itsSumWts.resize(2 * itsNTerms - 1);
    itsPBs.resize(itsNTerms);
    itsImagePBcors.resize(itsNTerms);

    itsMask.reset( );
    itsGridWt.reset( );

    itsForwardGrids.resize(itsNTerms);
    itsBackwardGrids.resize(2 * itsNTerms - 1);

    //    itsNFacets = nfacets;  // So that sumwt shape happens properly, via checkValidity
    //    itsFacetId = -1;
    itsNFacets=1;
    itsFacetId=0;
    itsNChanChunks = 1;
    itsChanId = 0;
    itsNPolChunks = 1;
    itsPolId = 0;

    itsImageName = imagename;
    itsCoordSys = imcoordsys;
    itsImageShape = imshape;
    itsObjectName = objectname;
    itsMiscInfo = miscinfo;

    itsUseWeight = useweightimage;

    init();

    validate();

  }

  // Used from SynthesisNormalizer::makeImageStore()
  SIImageStoreMultiTerm::SIImageStoreMultiTerm(const std::string &imagename, unsigned int ntaylorterms,
                                               const bool ignorefacets, const bool ignoresumwt)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","Open existing Images",WHERE) );

    itsNTerms = ntaylorterms;

    auto fltPtrReset = [](Block<shared_ptr<ImageInterface<float> > >&a) {for(unsigned int i=0; i < a.nelements(); ++i) a[i].reset();  };
    itsPsfs.resize(2 * itsNTerms - 1); fltPtrReset(itsPsfs);
    itsModels.resize(itsNTerms); fltPtrReset(itsModels);
    itsResiduals.resize(itsNTerms); fltPtrReset(itsResiduals);
    itsWeights.resize(2 * itsNTerms - 1); fltPtrReset(itsWeights);
    itsImages.resize(itsNTerms); fltPtrReset(itsImages);
    itsPBs.resize(itsNTerms); fltPtrReset(itsPBs);
    itsSumWts.resize(2 * itsNTerms - 1); fltPtrReset(itsSumWts);
    itsMask.reset( );
    itsGridWt.reset( );
    itsImagePBcors.resize(itsNTerms); fltPtrReset(itsImagePBcors);
    
    
    
    itsMiscInfo=Record();
    auto cmplxPtrReset = [](Block<shared_ptr<ImageInterface<Complex> > >&a) {for(unsigned int i=0; i < a.nelements(); ++i) a[i].reset();  };
    itsForwardGrids.resize(itsNTerms); cmplxPtrReset(itsForwardGrids);
    itsBackwardGrids.resize(2 * itsNTerms - 1); cmplxPtrReset(itsBackwardGrids);

    itsImageName = imagename;

    itsNFacets=1;
    itsFacetId=0;
    itsNChanChunks = 1;
    itsChanId = 0;
    itsNPolChunks = 1;
    itsPolId = 0;

    bool exists=true;
    bool sumwtexists=true;
    bool modelexists=true;
    for(unsigned int tix=0;tix<2*itsNTerms-1;tix++) 
      {
	if( tix<itsNTerms ) {
	    exists &= ( doesImageExist( itsImageName+".residual.tt"+std::string(casacore::ValueToString(tix)) ) ||
			doesImageExist( itsImageName+".psf.tt"+std::string(casacore::ValueToString(tix)) )  );
	    modelexists &= ( doesImageExist( itsImageName+".model.tt"+std::string(casacore::ValueToString(tix)) ) ||
			doesImageExist( itsImageName+".model.tt"+std::string(casacore::ValueToString(tix)) )  );
	    sumwtexists &= ( doesImageExist( itsImageName+".sumwt.tt"+std::string(casacore::ValueToString(tix)) ) );
	  }else {
	    exists &= ( doesImageExist( itsImageName+".psf.tt"+std::string(casacore::ValueToString(tix)) ) );
	    sumwtexists &= ( doesImageExist( itsImageName+".sumwt.tt"+std::string(casacore::ValueToString(tix)) ) );
	  }
      }

    // The PSF or Residual images must exist. ( or the gridwt image)
    //  All this is just for the shape and coordinate system.
    if( exists || modelexists || doesImageExist(itsImageName+std::string(".gridwt")) )
      {
	std::shared_ptr<ImageInterface<float> > imptr;
	if( doesImageExist(itsImageName+std::string(".psf.tt0")) )
	  {
	    buildImage( imptr, (itsImageName+std::string(".psf.tt0")) );

	    //cout << "Opening PSF image to read csys" << endl;
	    //	    imptr.reset( new PagedImage<Float> (itsImageName+String(".psf.tt0")) );
	  }
	else if( doesImageExist(itsImageName+std::string(".residual.tt0")) )
	  {
	    buildImage( imptr, (itsImageName+std::string(".residual.tt0")) );
	    //cout << "Opening Residual image to read csys" << endl;
	    //	  imptr.reset( new PagedImage<Float> (itsImageName+String(".residual.tt0")) );
	  }
	else if( doesImageExist(itsImageName+std::string(".model.tt0")) )
	  {
	    buildImage( imptr, (itsImageName+std::string(".model.tt0")) );
	    //cout << "Opening Model image to read csys" << endl;
	    //	    imptr.reset( new PagedImage<Float> (itsImageName+String(".model.tt0")) );
	  }
	else
	  {
	    // How can this be right ?
	    //cout << "Opening Sumwt image to read csys" << endl;
	    buildImage( imptr, (itsImageName+std::string(".gridwt")) );
	    //	  imptr.reset( new PagedImage<Float> (itsImageName+String(".gridwt")) );
	  }
	  
	itsObjectName=imptr->imageInfo().objectName();
	itsImageShape = imptr->shape();
	itsCoordSys = imptr->coordinates();
	itsMiscInfo=imptr->miscInfo();

      }
    else
      {
	throw( AipsError( "Multi-term PSF,  Residual or Model Images do not exist. Please create one of them." ) );
      }

    if( doesImageExist(itsImageName+std::string(".residual.tt0")) ||
	doesImageExist(itsImageName+std::string(".psf.tt0")) )
      {
    if( sumwtexists )
      {
	std::shared_ptr<ImageInterface<float> > imptr;
	//	imptr.reset( new PagedImage<Float> (itsImageName+String(".sumwt.tt0")) );
	buildImage( imptr, (itsImageName+std::string(".sumwt.tt0")) );
	itsNFacets = imptr->shape()[0];
	itsFacetId = 0;
	itsUseWeight = getUseWeightImage( *imptr );
	/////redo this here as psf may have different coordinates
	itsCoordSys = imptr->coordinates();
	itsMiscInfo=imptr->miscInfo();
	if(!ignoresumwt)
	  {
	    if( itsUseWeight && ! doesImageExist(itsImageName+std::string(".weight.tt0")) )
	      {
		throw(AipsError("Internal error : MultiTerm Sumwt has a useweightimage=true but the weight image does not exist."));
	      }
	  }
      }
    else
      {
	if(!ignoresumwt)
	  {throw( AipsError( "Multi-term SumWt does not exist. Please create PSFs or Residuals." ) );}
	else
	  {
	    os << "SumWt.ttx do not exist. Proceeding only with PSFs" << LogIO::POST;
	    std::shared_ptr<ImageInterface<float> > imptr;
	    //	imptr.reset( new PagedImage<Float> (itsImageName+String(".sumwt.tt0")) );
	    if( doesImageExist(itsImageName+std::string(".residual.tt0")) )
	      {buildImage( imptr, (itsImageName+std::string(".residual.tt0")) );}
	    else
	      {buildImage( imptr, (itsImageName+std::string(".psf.tt0")) );}
	    
	    itsNFacets = 1;
	    itsFacetId = 0;
	    itsUseWeight = false;
	    itsCoordSys = imptr->coordinates();
	    itsMiscInfo=imptr->miscInfo();
	  }
      }
      }// if psf0 or res0 exist
    
    if( ignorefacets==true ) itsNFacets=1;

    init();
    validate();

  }

  /*
  /////////////Constructor with pointers already created else where but taken over here
  SIImageStoreMultiTerm::SIImageStoreMultiTerm(Block<std::shared_ptr<ImageInterface<Float> > > modelims, 
					       Block<std::shared_ptr<ImageInterface<Float> > >residims,
					       Block<std::shared_ptr<ImageInterface<Float> > >psfims, 
					       Block<std::shared_ptr<ImageInterface<Float> > >weightims, 
					       Block<std::shared_ptr<ImageInterface<Float> > >restoredims,
					       Block<std::shared_ptr<ImageInterface<Float> > >sumwtims, 
					       std::shared_ptr<ImageInterface<Float> > newmask,
					       std::shared_ptr<ImageInterface<Float> > newalpha,
					       std::shared_ptr<ImageInterface<Float> > newbeta)
  {
    
    itsPsfs=psfims;
    itsModels=modelims;
    itsResiduals=residims;
    itsWeights=weightims;
    itsImages=restoredims;
    itsSumWts=sumwtims;
    itsMask = newmask;
    itsAlpha = newalpha;
    itsBeta = newbeta;

    itsNTerms = itsResiduals.nelements();
    itsMiscInfo=Record();

    AlwaysAssert( itsPsfs.nelements() == 2*itsNTerms-1 , AipsError ); 
    AlwaysAssert( itsPsfs.nelements()>0 && itsPsfs[0] , AipsError );
    AlwaysAssert( itsSumWts.nelements()>0 && itsSumWts[0] , AipsError );

    itsForwardGrids.resize( itsNTerms );
    itsBackwardGrids.resize( 2 * itsNTerms - 1 );

    itsImageShape=psfims[0]->shape();
    itsCoordSys = psfims[0]->coordinates();
    itsMiscInfo = psfims[0]->miscInfo();

    itsNFacets=sumwtims[0]->shape()[0];
    itsUseWeight=getUseWeightImage( *(sumwtims[0]) );

    itsImageName = String("reference");  // This is what the access functions use to guard against allocs...

    init();
    validate();
	
  }
  */

  //////////////////////////////////////////////////////////////////////////////////////////////////////
  /////////////Constructor with pointers already created else where but taken over here
  // used from getSubImageStore(), for example when creating the facets list
  // this would be safer if it was refactored as a copy constructor of the generic stuff +
  // initialization of the facet related parameters
  SIImageStoreMultiTerm::SIImageStoreMultiTerm(const Block<std::shared_ptr<ImageInterface<float> > > &modelims,
					       const Block<std::shared_ptr<ImageInterface<float> > > &residims,
					       const Block<std::shared_ptr<ImageInterface<float> > > &psfims,
					       const Block<std::shared_ptr<ImageInterface<float> > > &weightims,
					       const Block<std::shared_ptr<ImageInterface<float> > > &restoredims,
					       const Block<std::shared_ptr<ImageInterface<float> > > &sumwtims,
					       const Block<std::shared_ptr<ImageInterface<float> > > &pbims,
					       const Block<std::shared_ptr<ImageInterface<float> > > &restoredpbcorims,
					       const std::shared_ptr<ImageInterface<float> > &newmask,
					       const std::shared_ptr<ImageInterface<float> > &newalpha,
					       const std::shared_ptr<ImageInterface<float> > &newbeta,
					       const std::shared_ptr<ImageInterface<float> > &newalphaerror,
					       const std::shared_ptr<ImageInterface<float> > &newalphapbcor,
					       const std::shared_ptr<ImageInterface<float> > &newbetapbcor,
					       const CoordinateSystem& csys,
					       const IPosition &imshape,
					       const std::string &imagename,
					       const std::string &objectname,
					       const Record &miscinfo,
					       const int facet, const int nfacets,
					       const int chan, const int nchanchunks,
					       const int pol, const int npolchunks)
  {
    itsPsfs=psfims;
    itsModels=modelims;
    itsResiduals=residims;
    itsWeights=weightims;
    itsImages=restoredims;
    itsSumWts=sumwtims;
    itsMask = newmask;
    itsAlpha = newalpha;
    itsBeta = newbeta;
    itsAlphaError = newalphaerror;
    itsAlphaPBcor = newalphapbcor;
    itsBetaPBcor = newbetapbcor;

    itsPBs=pbims;
    itsImagePBcors=restoredpbcorims;

    itsNTerms = itsResiduals.nelements();
    itsMiscInfo=Record();

    AlwaysAssert( itsPsfs.nelements() == 2*itsNTerms-1 , AipsError ); 
    //    AlwaysAssert( itsPsfs.nelements()>0 && itsPsfs[0] , AipsError );
    //    AlwaysAssert( itsSumWts.nelements()>0 && itsSumWts[0] , AipsError );

    itsForwardGrids.resize( itsNTerms );
    itsBackwardGrids.resize( 2 * itsNTerms - 1 );

    itsObjectName = objectname;
    itsMiscInfo = miscinfo;

    itsNFacets = nfacets;
    itsFacetId = facet;
    itsNChanChunks = nchanchunks;
    itsChanId = chan;
    itsNPolChunks = npolchunks;
    itsPolId = pol;

    itsParentImageShape = imshape; 
    itsImageShape = imshape;
    /////    itsImageShape = IPosition(4,0,0,0,0);

    itsCoordSys = csys; // Hopefully this doesn't change for a reference image
    itsImageName = imagename;

	
    //-----------------------
    init(); // Connect parent pointers to the images.
    //-----------------------

    // Set these to null, to be set later upon first access.
    // Setting to null will hopefully set all elements of each array, to NULL.
    itsPsfs=std::shared_ptr<ImageInterface<float> >();  
    itsModels=std::shared_ptr<ImageInterface<float> >();
    itsResiduals=std::shared_ptr<ImageInterface<float> >();
    itsWeights=std::shared_ptr<ImageInterface<float> >();
    itsImages=std::shared_ptr<ImageInterface<float> >();
    itsSumWts=std::shared_ptr<ImageInterface<float> >();
    itsPBs=std::shared_ptr<ImageInterface<float> >();

    itsMask.reset( );

    validate();

  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////

  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  unsigned int SIImageStoreMultiTerm::getNTaylorTerms(bool dopsf)
  {
    return dopsf ? (2*itsNTerms-1) : itsNTerms;
   }

  // Check if images that are asked-for are ready and all have the same shape.
  /*
  Bool SIImageStoreMultiTerm::checkValidity(const Bool ipsf, const Bool iresidual, 
					    const Bool iweight, const Bool imodel, const Bool irestored, 
					    const Bool imask,const Bool isumwt,
					    const Bool ialpha, const Bool ibeta)
  {

    //    cout << "In MT::checkValidity imask is " << imask << endl;

    Bool valid = true;

    for(uInt tix=0; tix<2*itsNTerms-1; tix++)
      {
	
	if(ipsf==true)
	  { psf(tix); 
	    valid = valid & ( itsPsfs[tix] && itsPsfs[tix]->shape()==itsImageShape ); }
	if(iweight==true)
	  { weight(tix);  
	    valid = valid & ( itsWeights[tix] && itsWeights[tix]->shape()==itsImageShape ); }

	if(isumwt==true) {
	    IPosition useShape(itsImageShape);
	    useShape[0]=itsNFacets; useShape[1]=itsNFacets;
	    sumwt(tix);  
	    valid = valid & ( itsSumWts[tix] && itsSumWts[tix]->shape()==useShape ); 
	  }
	
	if( tix< itsNTerms )
	  {
	    if(iresidual==true)
	      { residual(tix);  
		valid = valid & ( itsResiduals[tix] && itsResiduals[tix]->shape()==itsImageShape ); }
	    if(imodel==true)
	      { model(tix);
		valid = valid & ( itsModels[tix] && itsModels[tix]->shape()==itsImageShape); }
	    if(irestored==true)
	      { image(tix);
		valid = valid & ( itsImages[tix] && itsImages[tix]->shape()==itsImageShape); }
	  }
      }
    
    if(imask==true)
      { mask(); valid = valid & ( itsMask && itsMask->shape()==itsImageShape); 
	//	cout << " Mask null ? " << (bool) itsMask << endl;
      }
    if(ialpha==true)
      { alpha();  valid = valid & ( itsAlpha && itsAlpha->shape()==itsImageShape ); }
    if(ibeta==true)
      { beta();  valid = valid & ( itsBeta && itsBeta->shape()==itsImageShape ); }

    return valid;
    
  }
  */

  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////

  SIImageStoreMultiTerm::~SIImageStoreMultiTerm() 
  {
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////

  bool SIImageStoreMultiTerm::releaseLocks() 
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","releaseLocks",WHERE) );

    for(unsigned int tix=0; tix<2*itsNTerms-1; tix++)
      {
	if( itsPsfs[tix] ) releaseImage( itsPsfs[tix] );
	if( itsWeights[tix] ) releaseImage( itsWeights[tix] );
	if( itsSumWts[tix] ) releaseImage( itsSumWts[tix] );
	if( tix < itsNTerms )
	  {
	    if( itsModels[tix] ) releaseImage( itsModels[tix] );
	    if( itsResiduals[tix] ) releaseImage( itsResiduals[tix] );
	    if( itsImages[tix] ) releaseImage( itsImages[tix] );
	    if( itsPBs[tix] ) releaseImage( itsPBs[tix] );
	    if( itsImagePBcors[tix] ) releaseImage( itsImagePBcors[tix] );
	  }
      }
    if( itsMask ) releaseImage( itsMask );
    if( itsAlpha ) releaseImage( itsAlpha );
    if( itsBeta ) releaseImage( itsBeta );
    if( itsAlphaError ) releaseImage( itsAlphaError );
    if( itsAlphaPBcor ) releaseImage( itsAlphaPBcor );
    if( itsBetaPBcor ) releaseImage( itsBetaPBcor );
    if( itsGridWt ) releaseImage( itsGridWt );
    
    return true; // do something more intelligent here.
  }

  bool SIImageStoreMultiTerm::releaseComplexGrids() 
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","releaseComplexGrids",WHERE) );

    for(unsigned int tix=0; tix<2*itsNTerms-1; tix++)
      {
	if( itsBackwardGrids[tix] ) releaseImage( itsBackwardGrids[tix] );
	if( tix < itsNTerms )
	  {
	    if( itsForwardGrids[tix] ) releaseImage( itsForwardGrids[tix] );
	  }
      }
    return true; // do something more intelligent here.
  }


  double SIImageStoreMultiTerm::getReferenceFrequency()
  {
    double theRefFreq;

    Vector<double> refpix = (itsCoordSys.spectralCoordinate()).referencePixel();
    AlwaysAssert( refpix.nelements()>0, AipsError );
    (itsCoordSys.spectralCoordinate()).toWorld( theRefFreq, refpix[0] );
    //    cout << "Reading ref freq as : " << theRefFreq << endl;
    return theRefFreq;
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////
  Vector<std::string> SIImageStoreMultiTerm::getModelImageName()
  {
    Vector<std::string> mods(itsNTerms);
    for(unsigned int tix=0;tix<itsNTerms;tix++)
      {mods[tix]=itsImageName + imageExts(MODEL)+".tt"+std::string(casacore::ValueToString(tix));}
    return mods;
  }

  void SIImageStoreMultiTerm::setModelImage( const Vector<std::string> &modelnames )
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","setModelImage",WHERE) );

    if( modelnames.nelements() > itsNTerms ) 
      { throw(AipsError("We currently cannot support more than nterms images as the starting model. "));
      }

    if( modelnames.nelements() > 0 && modelnames.nelements() <= itsNTerms )
      {
	for(unsigned int tix=0;tix<modelnames.nelements();tix++)
	  {
	    setModelImageOne( modelnames[tix], tix );
	  }
      }

  }

  /*
  void SIImageStoreMultiTerm::setModelImage( String modelname )
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","setModelImage",WHERE) );

    for(uInt tix=0;tix<itsNTerms;tix++)
      {
	
	Directory immodel( modelname+String(".model.tt")+casacore::String(casacore::ValueToString(tix)) );
	if( !immodel.exists() ) 
	  {
	    os << "Starting model image does not exist for term : " << tix << LogIO::POST;
	  }
	else
	  {
	    std::shared_ptr<PagedImage<Float> > newmodel( new PagedImage<Float>( modelname+String(".model.tt")+casacore::String(casacore::ValueToString(tix)) ) );
	    // Check shapes, coordsys with those of other images.  If different, try to re-grid here.
	    
	    if( newmodel->shape() != model(tix)->shape() )
	      {
		os << "Regridding input model to target coordinate system for term " << tix << LogIO::POST;
		regridToModelImage( *newmodel , tix);
		// For now, throw an exception.
		//throw( AipsError( "Input model image "+modelname+".model.tt"+casacore::String(casacore::ValueToString(tix))+" is not the same shape as that defined for output in "+ itsImageName + ".model" ) );
	      }
	    else
	      {
		os << "Setting " << modelname << " as model for term " << tix << LogIO::POST;
		// Then, add its contents to itsModel.
		//itsModel->put( itsModel->get() + model->get() );
		/////( model(tix) )->put( newmodel->get() );
		model(tix)->copyData( LatticeExpr<Float> (*newmodel) );
	      }
	  }
      }//nterms
  }
  */ 

  //////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::psf(unsigned int term)
  {
    AlwaysAssert( itsPsfs.nelements() > term, AipsError );
    accessImage( itsPsfs[term], itsParentPsfs[term], imageExts(PSF)+".tt"+std::string(casacore::ValueToString(term)) );
    return itsPsfs[term];
  }
  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::residual(unsigned int term)
  {
    accessImage( itsResiduals[term], itsParentResiduals[term], imageExts(RESIDUAL)+".tt"+std::string(casacore::ValueToString(term)) );
    //    Record mi = itsResiduals[term]->miscInfo(); ostringstream oss;mi.print(oss);cout<<"MiscInfo(res) " << term << " : " << oss.str() << endl;

    return itsResiduals[term];
  }
  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::weight(unsigned int term)
  {
    accessImage( itsWeights[term], itsParentWeights[term], imageExts(WEIGHT)+".tt"+std::string(casacore::ValueToString(term)) );
    return itsWeights[term];
  }
  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::sumwt(unsigned int term)
  {
    accessImage( itsSumWts[term], itsParentSumWts[term], imageExts(SUMWT)+".tt"+std::string(casacore::ValueToString(term)) );

    
    if( itsNFacets>1 || itsNChanChunks>1 || itsNPolChunks>1 ) 
      {itsUseWeight = getUseWeightImage( *itsParentSumWts[0] );}
      setUseWeightImage( *(itsSumWts[term]) , itsUseWeight); // Sets a flag in the SumWt image. 

    return itsSumWts[term];
  }
  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::model(unsigned int term)
  {

    accessImage( itsModels[term], itsParentModels[term], imageExts(MODEL)+".tt"+std::string(casacore::ValueToString(term)) );
    LatticeLocker lock1(*(itsModels[term]), FileLocker::Write);
    itsModels[term]->setUnits("Jy/pixel");
    itsModels[term]->flush();
    return itsModels[term];
  }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::image(unsigned int term)
  {

    accessImage( itsImages[term], itsParentImages[term], imageExts(IMAGE)+".tt"+std::string(casacore::ValueToString(term)) );
    itsImages[term]->setUnits("Jy/beam");
    return itsImages[term];
  }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::pb(unsigned int term)
  {

    accessImage( itsPBs[term], itsParentPBs[term], imageExts(PB)+".tt"+std::string(casacore::ValueToString(term)) );
    return itsPBs[term];
  }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::imagepbcor(unsigned int term)
  {

    accessImage( itsImagePBcors[term], itsParentImagePBcors[term], imageExts(IMAGE)+".tt"+std::string(casacore::ValueToString(term))+ ".pbcor" );
    itsImagePBcors[term]->setUnits("Jy/beam");
    return itsImagePBcors[term];
  }

    std::shared_ptr<ImageInterface<Complex> > SIImageStoreMultiTerm::forwardGrid(unsigned int term){
    if( itsForwardGrids[term] )// && (itsForwardGrids[term]->shape() == itsImageShape))
      return itsForwardGrids[term];
    Vector<int> whichStokes(0);
    IPosition cimageShape;
    cimageShape=itsImageShape;
    CoordinateSystem cimageCoord = StokesImageUtil::CStokesCoord( itsCoordSys,
								  whichStokes, itsDataPolRep);
    cimageCoord.setObsInfo(itsCoordSys.obsInfo());
    cimageShape(2)=whichStokes.nelements();
    itsForwardGrids[term].reset(new TempImage<Complex>(TiledShape(cimageShape, tileShape()), cimageCoord, memoryBeforeLattice()));
    return itsForwardGrids[term];
  }
  std::shared_ptr<ImageInterface<Complex> > SIImageStoreMultiTerm::backwardGrid(unsigned int term){

  	  if( itsBackwardGrids[term] && (itsBackwardGrids[term]->shape() == itsImageShape))
  		  return itsBackwardGrids[term];
	  //	  cout << "MT : Making backward grid of shape : " << itsImageShape << endl;
    Vector<int> whichStokes(0);
    IPosition cimageShape;
    cimageShape=itsImageShape;
    CoordinateSystem cimageCoord = StokesImageUtil::CStokesCoord( itsCoordSys,
								  whichStokes, itsDataPolRep);
    cimageCoord.setObsInfo(itsCoordSys.obsInfo());
    cimageShape(2)=whichStokes.nelements();
    itsBackwardGrids[term].reset(new TempImage<Complex>(TiledShape(cimageShape, tileShape()), cimageCoord, memoryBeforeLattice()));
    return itsBackwardGrids[term];
    }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::alpha()
  {
    if( itsAlpha && itsAlpha->shape() == itsImageShape ) { return itsAlpha; }
    //    checkRef( itsAlpha , "alpha" );
    itsAlpha = openImage( itsImageName+std::string(".alpha"), false );
    //    itsAlpha->setUnits("Alpha");
    return itsAlpha;
  }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::beta()
  {
    if( itsBeta && itsBeta->shape() == itsImageShape ) { return itsBeta; }
    //    checkRef( itsBeta , "beta" );
    itsBeta = openImage( itsImageName+std::string(".beta"), false );
    //    itsBeta->setUnits("Beta");
    return itsBeta;
  }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::alphaerror()
  {
    if( itsAlphaError && itsAlphaError->shape() == itsImageShape ) { return itsAlphaError; }
    //    checkRef( itsAlpha , "alpha" );
    itsAlphaError = openImage( itsImageName+std::string(".alpha.error"), false );
    //    itsAlpha->setUnits("Alpha");
    return itsAlphaError;
  }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::alphapbcor()
  {
    if( itsAlphaPBcor && itsAlphaPBcor->shape() == itsImageShape ) { return itsAlphaPBcor; }
    //    checkRef( itsAlphaPBcor , "alpha" );
    itsAlphaPBcor = openImage( itsImageName+std::string(".alpha.pbcor"), false );
    //    itsAlphaPBcor->setUnits("Alpha");
    return itsAlphaPBcor;
  }

  std::shared_ptr<ImageInterface<float> > SIImageStoreMultiTerm::betapbcor()
  {
    if( itsBetaPBcor && itsBetaPBcor->shape() == itsImageShape ) { return itsBetaPBcor; }
    //    checkRef( itsBetaPBcor , "beta" );
    itsBetaPBcor = openImage( itsImageName+std::string(".beta.pbcor"), false );
    //    itsBetaPBcor->setUnits("Beta");
    return itsBetaPBcor;
  }



    // TODO : Move to an image-wrapper class ? Same function exists in SynthesisDeconvolver.
  bool SIImageStoreMultiTerm::doesImageExist(std::string imagename)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","doesImageExist",WHERE) );
    Directory image( imagename );
    return image.exists();
  }


  void SIImageStoreMultiTerm::resetImages( bool resetpsf, bool resetresidual, bool resetweight )
  {
    for(unsigned int tix=0;tix<2*itsNTerms-1;tix++)
      {
	if( resetpsf ) psf(tix)->set(0.0);

	if( tix < itsNTerms ) {
	  if( resetresidual ) {
	    //removeMask( residual(tix) );
	    residual(tix)->set(0.0);
	  } 
	}
	if( resetweight && itsWeights[tix] ) weight(tix)->set(0.0);
	if( resetweight ) sumwt(tix)->set(0.0);
      }//nterms
  }
  
  void SIImageStoreMultiTerm::addImages( std::shared_ptr<SIImageStore> imagestoadd,
					 bool addpsf, bool addresidual, bool addweight, bool adddensity)
  {
    for(unsigned int tix=0;tix<2*itsNTerms-1;tix++)
      {
	
	if(addpsf)
	  {
	    LatticeExpr<float> adderPsf( *(psf(tix)) + *(imagestoadd->psf(tix)) ); 
	    psf(tix)->copyData(adderPsf);	
	  }
	if(addweight)
	  {

	    if(getUseWeightImage( *(imagestoadd->sumwt(tix)) ) ) // Access and add weight only if it is needed.
	      {
		LatticeExpr<float> adderWeight( *(weight(tix)) + *(imagestoadd->weight(tix)) ); 
		weight(tix)->copyData(adderWeight);
	      }

	    LatticeExpr<float> adderSumWt( *(sumwt(tix)) + *(imagestoadd->sumwt(tix)) ); 
	    sumwt(tix)->copyData(adderSumWt);
	    setUseWeightImage( *sumwt(tix),  getUseWeightImage(*(imagestoadd->sumwt(tix)) ) );
	  }

	if(tix < itsNTerms && addresidual)
	  {
	    LatticeExpr<float> adderRes( *(residual(tix)) + *(imagestoadd->residual(tix)) ); 
	    residual(tix)->copyData(adderRes);
	  }

	if( tix==0 && adddensity )
	  {
	    LatticeExpr<float> adderDensity( *(gridwt()) + *(imagestoadd->gridwt()) ); 
	    gridwt()->copyData(adderDensity);
	  }

      }
  }

  void SIImageStoreMultiTerm::dividePSFByWeight(const float /*pblimit*/)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","dividePSFByWeight",WHERE) );

    ////    for(uInt tix=0;tix<2*itsNTerms-1;tix++)
    for(int tix=2*itsNTerms-1-1;tix>-1;tix--) // AAH go backwards so that zeroth term is normalized last..... sigh sigh sigh.
      {

	//cout << "npsfs : " << itsPsfs.nelements() << " and tix : " << tix << endl;

	normPSF(tix);
	
	//if ( itsUseWeight) {
	//  divideImageByWeightVal( *weight(tix) ); 
	//}
	
      }     
  }
  
  void SIImageStoreMultiTerm::divideWeightBySumwt()
  {
    LogIO os(LogOrigin("SIImageStoreMultiTerm", "divideWeightByWeight", WHERE));

    ////    for(uInt tix=0;tix<2*itsNTerms-1;tix++)
    for (int tix = 2 * itsNTerms - 1 - 1;tix > -1;tix--) // AAH go backwards so that zeroth term is normalized last..... sigh sigh sigh.
    {

      if ( itsUseWeight) {
        divideImageByWeightVal( *weight(tix) ); 
      }

    }
  }
 void SIImageStoreMultiTerm::normalizePrimaryBeam(const float pblimit)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","normalizePrimaryBeam",WHERE) );
    if ( itsUseWeight) {
      
      makePBFromWeight(pblimit);
    }
    else { makePBImage(pblimit); }
    //    calcSensitivity();
  }


  // Make another for the PSF too.
  void SIImageStoreMultiTerm::divideResidualByWeight(float pblimit, const std::string normtype)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","divideResidualByWeight",WHERE) );

    if( itsUseWeight )  
    {
	itsPBScaleFactor = getPbMax();
      }

    for(unsigned int tix=0;tix<itsNTerms;tix++)
      {

	divideImageByWeightVal( *residual(tix) );

	//	if(doesImageExist(itsImageName+String(".weight.tt0"))  )
	if( itsUseWeight )
	{
	    LatticeExpr<float> ratio;
	    float scalepb = fabs(pblimit) * itsPBScaleFactor * itsPBScaleFactor ;
	    if( normtype=="flatnoise"){
	      LatticeExpr<float> deno = LatticeExpr<float> ( sqrt( abs(*(weight(0)) ) ) * itsPBScaleFactor );
	      os << LogIO::NORMAL1 << "Dividing " << itsImageName << ".residual.tt" << casacore::ValueToString(tix);
	      os << " by [ sqrt(weightimage) * " << itsPBScaleFactor ;
	      os << " ] to get flat noise with unit pb peak."<< LogIO::POST;
	      LatticeExpr<float> mask( iif( (deno) > scalepb , 1.0, 0.0 ) );
	      LatticeExpr<float> maskinv( iif( (deno) > scalepb , 0.0, 1.0 ) );
	      ratio=LatticeExpr<float> ( ( (*(residual(tix))) * mask ) / ( deno + maskinv ) );
	    }
	    else if(normtype=="pbsquare"){
	      float deno =  itsPBScaleFactor*itsPBScaleFactor ;
	      os << LogIO::NORMAL1 << "Dividing " << itsImageName << ".residual.tt" << casacore::ValueToString(tix);
	      os  << deno ;
	      os << " ] to get optimal sig/noise with unit pb peak."<< LogIO::POST;
	      
	      ratio=LatticeExpr<float> ( ( *(residual(tix)) ) / ( deno ) );
	      


	    }
	    else if( normtype=="flatsky") {
	       LatticeExpr<float> deno( *(weight(0)) );
	      os << LogIO::NORMAL1 << "Dividing " << itsImageName << ".residual.tt" << casacore::ValueToString(tix);
	      os << " by [ weight ] to get flat sky"<< LogIO::POST;
	      LatticeExpr<float> mask( iif( (deno) > scalepb , 1.0, 0.0 ) );
	      LatticeExpr<float> maskinv( iif( (deno) > scalepb , 0.0, 1.0 ) );
	      ratio=LatticeExpr<float> ( ( (*(residual(tix))) * mask ) / ( deno + maskinv ) );
	    }
	    else{
			throw(AipsError("Don't know how to proceed with normtype "+normtype));
		}
	    
	    
	    
	    residual(tix)->copyData(ratio);
	  }

	if( (residual(tix)->getDefaultMask()=="") && hasPB()  && pblimit >= 0.0 )
	  {copyMask(pb(),residual(tix));}

	if( pblimit <0.0 && ((residual(tix)->getDefaultMask()) == "mask0") ) removeMask( residual(tix) );
      }
  }

  void SIImageStoreMultiTerm::divideModelByWeight(float pblimit, const std::string normtype)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","divideModelByWeight",WHERE) );

        if( 	itsUseWeight // only when needed
	&& weight() )// i.e. only when possible. For an initial starting model, don't need wt anyway.
      {

	if( normtype=="flatsky") {
	  Array<float> arrmod;
	  model(0)->get( arrmod, true );

	  os << "Model is already flat sky with peak flux : " << max(arrmod);
	  os << ". No need to divide before prediction" << LogIO::POST;
	  
	  return;
	  }

	  itsPBScaleFactor = getPbMax();

	for(unsigned int tix=0;tix<itsNTerms;tix++)
	  { LatticeExpr<float> deno;
	    if(normtype=="flatnoise"){
	      os << LogIO::NORMAL1 << "Dividing " << itsImageName+".model"+std::string(casacore::ValueToString(tix));
	      os << " by [ sqrt(weight) / " << itsPBScaleFactor ;
	      os <<" ] to get to flat sky model before prediction" << LogIO::POST;
	    
	      deno = LatticeExpr<float> ( sqrt( abs(*(weight(0))) ) / itsPBScaleFactor );
	    }
	    else if(normtype=="pbsquare"){
	      os << LogIO::NORMAL1 << "Dividing " << itsImageName+".model"+std::string(casacore::ValueToString(tix));
	      os << " by [ (weight) / " << itsPBScaleFactor*itsPBScaleFactor ;
	      os <<" ] to get an optimal sig/noise  model before prediction" << LogIO::POST;
	    
	      deno = LatticeExpr<float> (  abs(*(weight(0)))  / (itsPBScaleFactor*itsPBScaleFactor) );
	    }
	    LatticeExpr<float> mask( iif( (deno) > fabs(pblimit) , 1.0, 0.0 ) );
	    LatticeExpr<float> maskinv( iif( (deno) > fabs(pblimit) , 0.0, 1.0 ) );
	    LatticeExpr<float> ratio( ( (*(model(tix))) * mask ) / ( deno + maskinv ) );

	    itsModels[tix]->copyData(ratio);
	  }    
      }
  }


  void SIImageStoreMultiTerm::multiplyModelByWeight(float pblimit, const std::string normtype)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","multiplyModelByWeight",WHERE) );

    
    if(        itsUseWeight // only when needed
	&& weight() )// i.e. only when possible. For an initial starting model, don't need wt anyway.
      {

	if( normtype=="flatsky") {
	  os << "Model is already flat sky. No need to multiply back after prediction" << LogIO::POST;
	  return;
	  }

	  itsPBScaleFactor = getPbMax();

	for(unsigned int tix=0;tix<itsNTerms;tix++)
	  {
	    LatticeExpr<float> deno;
	    if( normtype=="flatnoise") {
	      os << LogIO::NORMAL1 << "Multiplying " << itsImageName+".model"+std::string(casacore::ValueToString(tix));
	      os << " by [ sqrt(weight) / " << itsPBScaleFactor;
	      os <<  " ] to take model back to flat noise with unit pb peak." << LogIO::POST;
	  
	      deno=LatticeExpr<float> ( sqrt( abs(*(weight(0)) ) ) / itsPBScaleFactor );
	    }
	    else if ( normtype=="pbsquare"){
	      os << LogIO::NORMAL1 << "Multiplying " << itsImageName+".model"+std::string(casacore::ValueToString(tix));
	      os << " by [ weight / " << itsPBScaleFactor*itsPBScaleFactor;
	      os <<  " ] to take model back to optima sig/noise with unit pb peak." << LogIO::POST;
	  
	      deno=LatticeExpr<float> (  abs(*(weight(0))  ) / (itsPBScaleFactor*itsPBScaleFactor) );
	    }
	    else{
	      throw(AipsError("No idea of what to do for  "+normtype));
	    }

	  LatticeExpr<float> mask( iif( (deno) > fabs(pblimit) , 1.0, 0.0 ) );
	  LatticeExpr<float> maskinv( iif( (deno) > fabs(pblimit) , 0.0, 1.0 ) );
	  LatticeExpr<float> ratio( ( (*(model(tix))) * mask ) * ( deno + maskinv ) );

	    itsModels[tix]->copyData(ratio);
	  }    
      }
  }


  void SIImageStoreMultiTerm::restore(GaussianBeam& rbeam, std::string& usebeam, unsigned int /*term*/, float psfcutoff)
  {

    LogIO os( LogOrigin("SIImageStoreMultiTerm","restore",WHERE) );

    for(unsigned int tix=0; tix<itsNTerms; tix++)
      {
	SIImageStore::restore(rbeam, usebeam, tix, psfcutoff);
      }
   
    calculateAlphaBeta("image");
 
  }// restore





  void SIImageStoreMultiTerm::calculateAlphaBeta(std::string imtype)
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","calculateAlphaBeta",WHERE) );
    try
      {

	// Check if this is Stokes I.
	bool isOnlyStokesI=true;

	Vector<int> stokes (  (itsParentCoordSys.stokesCoordinate()).stokes() );
	AlwaysAssert( stokes.nelements()>0 , AipsError);
	if( stokes.nelements()>1 || stokes[0]!=1 ) isOnlyStokesI=false;

	if( ! isOnlyStokesI )
	  { os << "Alpha and Beta images will not be computed for images that contain anything other than stokes I in them." << LogIO::POST; }

	//Calculate alpha, beta
	    if( itsNTerms > 1 && isOnlyStokesI)
	      {
		// Calculate alpha and beta
		LatticeExprNode leMaxRes = max( *( residual(0) ) );
		float maxres = leMaxRes.getFloat();
		float specthreshold = maxres/10.0;  //////////// do something better here..... 
		
		os << "Calculating spectral parameters for Intensity > peakresidual/10 = " << specthreshold << " Jy/beam" << LogIO::POST;

		/////////////////////////////////////////////////////////
		/////// Calculate alpha
		if(imtype=="image")
		  {
		    LatticeExpr<float> mask1(iif(((*(image(0))))>(specthreshold),1.0,0.0));
		    LatticeExpr<float> mask0(iif(((*(image(0))))>(specthreshold),0.0,1.0));
		    LatticeExpr<float> alphacalc( (((*(image(1))))*mask1)/(((*(image(0))))+(mask0)) );
		    alpha()->copyData(alphacalc);
		    
		    ImageInfo ii = image(0)->imageInfo();
		    // Set the restoring beam for alpha
		    alpha()->setImageInfo(ii);
		    //alpha()->table().unmarkForDelete();
		    
		    // Make a mask for the alpha image
		    LatticeExpr<bool> lemask(iif(((*(image(0))) > specthreshold) , true, false));
		    removeMask( alpha() );
		    createMask( lemask, (alpha()) );

		    /////// Calculate alpha error
		    alphaerror()->set(0.0);

		    LatticeExpr<float> alphacalcerror( abs(alphacalc) * sqrt( ( (*residual(0)*mask1)/(*image(0)+mask0) )*( (*residual(0)*mask1)/(*image(0)+mask0) ) + ( (*residual(1)*mask1)/(*image(1)+mask0) )*( (*residual(1)*mask1)/(*image(1)+mask0) )  ) );
		    alphaerror()->copyData(alphacalcerror);
		    alphaerror()->setImageInfo(ii);
		    removeMask(alphaerror());
		    createMask(lemask, alphaerror());
		    //		    alphaerror()->table().unmarkForDelete();      
		    os << "Written Spectral Index Error Image : " << alphaerror()->name() << LogIO::POST;

		if(itsNTerms>2) // calculate beta too.
		  {
			beta()->set(0.0);
			LatticeExpr<float> betacalc( (*image(2)*mask1)/((*image(0))+(mask0))-0.5*(*alpha())*((*alpha())-1.0) );
			beta()->copyData(betacalc);
			beta()->setImageInfo(ii);
			//imbeta.setUnits(Unit("Spectral Curvature"));
			removeMask(beta());
			createMask(lemask, beta());
			os << "Written Spectral Curvature Image : " << beta()->name() << LogIO::POST;
		  }

		  }
		else
		  {
		    LatticeExpr<float> mask1(iif(((*(imagepbcor(0))))>(specthreshold),1.0,0.0));
		    LatticeExpr<float> mask0(iif(((*(imagepbcor(0))))>(specthreshold),0.0,1.0));
		    LatticeExpr<float> alphacalc( (((*(imagepbcor(1))))*mask1)/(((*(imagepbcor(0))))+(mask0)) );
		    alphapbcor()->copyData(alphacalc);
		    
		    ImageInfo ii = image(0)->imageInfo();
		    // Set the restoring beam for alpha
		    alphapbcor()->setImageInfo(ii);
		    //alpha()->table().unmarkForDelete();
		    
		    // Make a mask for the alpha image
		    LatticeExpr<bool> lemask(iif(((*(imagepbcor(0))) > specthreshold) , true, false));
		    removeMask( alphapbcor() );
		    createMask( lemask, (alphapbcor()) );

		/////////////////////////////////////////////////////////
		if(itsNTerms>2) // calculate beta too.
		  {
			betapbcor()->set(0.0);
			LatticeExpr<float> betacalc( (*imagepbcor(2)*mask1)/((*imagepbcor(0))+(mask0))-0.5*(*alphapbcor())*((*alphapbcor())-1.0) );
			betapbcor()->copyData(betacalc);
			betapbcor()->setImageInfo(ii);
			//imbeta.setUnits(Unit("Spectral Curvature"));
			removeMask(betapbcor());
			createMask(lemask, betapbcor());
			os << "Written Spectral Curvature Image : " << betapbcor()->name() << LogIO::POST;
		  }
		
		  }// pbcor

	      }//if nterms>1
      }
    catch(AipsError &x)
      {
	throw( AipsError("Error in computing Alpha (and Beta) : " + x.getMesg() ) );
      }

  }// calculateAlphaBeta

  void SIImageStoreMultiTerm::pbcor()
  {

    LogIO os( LogOrigin("SIImageStoreMultiTerm","pbcorPlane",WHERE) );

    os << "Multi-term PBcor : Dividing all Taylor coefficient images by the tt0 average PB. Please refer to documentation of the 'pbcor' parameter in tclean for information about accurate correction of wideband primary beam effects." << LogIO::POST;

    for(unsigned int tix=0; tix<itsNTerms; tix++)
      {
	SIImageStore::pbcor(tix);
      }	

    //calculateAlphaBeta("pbcor");

  }

  void SIImageStoreMultiTerm::calcSensitivity()
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","calcSensitivity",WHERE) );

    // Construct Hessian.
    
    Matrix<float> hess(IPosition(2,itsNTerms,itsNTerms));
    for(unsigned int tay1=0;tay1<itsNTerms;tay1++)
      for(unsigned int tay2=0;tay2<itsNTerms;tay2++)
	{
	  //uInt taymin = (tay1<=tay2)? tay1 : tay2;
	  //uInt taymax = (tay1>=tay2)? tay1 : tay2;
	  //uInt ind = (taymax*(taymax+1)/2)+taymin;

	  unsigned int ind = tay1+tay2;
	  AlwaysAssert( ind < 2*itsNTerms-1, AipsError );

	  Array<float> lsumwt;
	  sumwt( ind )->get( lsumwt, false );
	  //	  cout << "lsumwt shape : " << lsumwt.shape() << endl;
	  AlwaysAssert( lsumwt.shape().nelements()==4, AipsError );
	  AlwaysAssert( lsumwt.shape()[0]>0, AipsError );

	  //	  hess(tay1,tay2) = lsumwt(IPosition(1,0)); //Always pick sumwt from first facet only.
	  hess(tay1,tay2) = lsumwt(IPosition(4,0,0,0,0)); //Always pick sumwt from first facet only.
	}

    os << "Multi-Term Hessian Matrix : " << hess << LogIO::POST;

    // Invert Hessian. 
    try
      {
	float deter=0.0;
	Matrix<float> invhess;
	invertSymPosDef(invhess,deter,hess);
	os << "Multi-Term Covariance Matrix : " << invhess << LogIO::POST;

	// Just print the sqrt of the diagonal elements. 
	
	for(unsigned int tix=0;tix<itsNTerms;tix++)
	  {
	    os << "[" << itsImageName << "][Taylor"<< tix << "] Theoretical sensitivity (Jy/bm):" ;
	    if( invhess(tix,tix) > 0.0 ) { os << sqrt(invhess(tix,tix)) << LogIO::POST; }
	    else { os << "none" << LogIO::POST; }
	  }
      }
    catch(AipsError &x)
      {
	os << LogIO::WARN << "Cannot invert Hessian Matrix : " << x.getMesg()  << " || Calculating approximate sensitivity " << LogIO::POST;
	
	// Approximate : 1/h^2
	for(unsigned int tix=0;tix<itsNTerms;tix++)
	  {
	    Array<float> lsumwt;
	    AlwaysAssert( 2*tix < 2*itsNTerms-1, AipsError );
	    sumwt(2*tix)->get( lsumwt , false ); 
	    
	    IPosition shp( lsumwt.shape() );
	    //cout << "Sumwt shape : " << shp << " : " << lsumwt << endl;
	    //AlwaysAssert( shp.nelements()==4 , AipsError );
	    
	    os << "[" << itsImageName << "][Taylor"<< tix << "] Approx Theoretical sensitivity (Jy/bm):" ;
	    
	    IPosition it(4,0,0,0,0);
	    for ( it[0]=0; it[0]<shp[0]; it[0]++)
	      for ( it[1]=0; it[1]<shp[1]; it[1]++)
		for ( it[2]=0; it[2]<shp[2]; it[2]++)
		  for ( it[3]=0; it[3]<shp[3]; it[3]++)
		    {
		      if( shp[0]>1 ){os << "f"<< it[0]+(it[1]*shp[0]) << ":" ;}
		      if( lsumwt( it )  > 1e-07 ) 
			{ 
			  os << 1.0/(sqrt(lsumwt(it))) << " " ;
			}
		      else
			{
			  os << "none" << " ";
			}
		    }
	    
	    os << LogIO::POST;
	  }
      }

    calcFractionalBandwidth();
  }
 
  double SIImageStoreMultiTerm::calcFractionalBandwidth()
  {

    LogIO os( LogOrigin("SIImageStoreMultiTerm","calcFractionalBandwidth",WHERE) );

    double fbw=1.0;

    for(unsigned int i=0; i<itsCoordSys.nCoordinates(); i++)
    {
      if( itsCoordSys.type(i) == Coordinate::SPECTRAL )
	{
	  SpectralCoordinate speccoord(itsCoordSys.spectralCoordinate(i));
	  double startfreq=0.0,startpixel=-0.5;
	  double endfreq=0.0,endpixel=+0.5;
	  speccoord.toWorld(startfreq,startpixel);
	  speccoord.toWorld(endfreq,endpixel);
	  double midfreq = (endfreq+startfreq)/2.0;
	  fbw = ((endfreq - startfreq)/midfreq) * 100.0;
	  os << "MFS frequency range : " << startfreq/1.0e+9 << " GHz -> " << endfreq/1.0e+9 << "GHz."; 
	  os << "Fractional Bandwidth : " << fbw << " %.";
	  os << "Reference Frequency for Taylor Expansion : "<< getReferenceFrequency()/1.0e+9 << "GHz." << LogIO::POST;
	}
    }
    return fbw;
  }

 
  // Check for non-zero model (this is different from getting model flux, for derived SIIMMT)
  bool SIImageStoreMultiTerm::isModelEmpty()
  {
    /// There MUST be a more efficient way to do this !!!!!  I hope. 
    /// Maybe save this info and change it anytime model() is accessed.... 
    bool emptymodel=true;
    for(unsigned int tix=0;tix<itsNTerms;tix++)
      {
	//if( fabs( getModelFlux(tix) ) > 1e-08  ) emptymodel=false;
	if( doesImageExist(itsImageName+".model.tt"+std::string(casacore::ValueToString(tix))) &&
	    fabs( getModelFlux(tix) ) > 1e-08  ) emptymodel=false;
      } 
    return  emptymodel;
  }

  void SIImageStoreMultiTerm::printImageStats()
  {
    LogIO os( LogOrigin("SIImageStoreMultiTerm","printImageStats",WHERE) );
    // FIXME minresmask needs to be initialized here, or else compiler complains
    float minresmask = 0, maxresmask, minres, maxres;
    ArrayLattice<bool> pixelmask(residual()->getMask());

    //    findMinMax( residual()->get(), mask()->get(), minres, maxres, minresmask, maxresmask );

    if (hasMask())
      {
//	findMinMaxLattice(*residual(), *mask() , maxres,maxresmask, minres, minresmask);
	findMinMaxLattice(*residual(), *mask() , pixelmask, maxres,maxresmask, minres, minresmask);
      }
    else
      {
        LatticeExpr<float> reswithpixmask(iif(pixelmask, *residual(), 0));
	//LatticeExprNode pres( max( *residual() ) );
	LatticeExprNode pres( max( reswithpixmask ) );
	maxres = pres.getFloat();
	//LatticeExprNode pres2( min( *residual() ) );
	LatticeExprNode pres2( min( reswithpixmask ) );
	minres = pres2.getFloat();
      }

    os << "[" << itsImageName << "]" ;
    os << " Peak residual (max,min) " ;
    if( minresmask!=0.0 || maxresmask!=0.0 )
      { os << "within mask : (" << maxresmask << "," << minresmask << ") "; }
    os << "over full image : (" << maxres << "," << minres << ")" << LogIO::POST;

    os << "[" << itsImageName << "] Total Model Flux : " ;
    for(unsigned int tix=0;tix<itsNTerms;tix++)
      {os << getModelFlux(tix) << "(tt" << casacore::ValueToString(tix) << ")"; }
    os<<LogIO::POST;

  }

  std::shared_ptr<SIImageStore> SIImageStoreMultiTerm::getSubImageStore(const int facet, const int nfacets, 
							  const int chan, const int nchanchunks, 
							  const int pol, const int npolchunks)
  {
      std::shared_ptr<SIImageStore> multiTermStore (std::make_shared<SIImageStoreMultiTerm>(itsModels, itsResiduals, itsPsfs, itsWeights, itsImages, itsSumWts, itsPBs, itsImagePBcors, itsMask, itsAlpha, itsBeta, itsAlphaError,itsAlphaPBcor, itsBetaPBcor,  itsCoordSys, itsParentImageShape, itsImageName, itsObjectName, itsMiscInfo, facet, nfacets, chan, nchanchunks, pol, npolchunks));
      return multiTermStore;
  }


  //////////////////////////////////////////////////////////////////////////////////////////////////////

//
  //-------------------------------------------------------------
  // Initialize the internals of the object.  Perhaps other such
  // initializations in the constructors can be moved here too.
  //
  void SIImageStoreMultiTerm::init()
  {
    imageExts.resize(MAX_IMAGE_IDS);
    
    imageExts(MASK)=".mask";
    imageExts(PSF)=".psf";
    imageExts(MODEL)=".model";
    imageExts(RESIDUAL)=".residual";
    imageExts(WEIGHT)=".weight";
    imageExts(IMAGE)=".image";
    imageExts(SUMWT)=".sumwt";
    imageExts(GRIDWT)=".gridwt";
    imageExts(PB)=".pb";
    imageExts(FORWARDGRID)=".forward";
    imageExts(BACKWARDGRID)=".backward";
    //    imageExts(IMAGEPBCOR)=".image.pbcor";

    itsParentPsfs.resize(itsPsfs.nelements());
    itsParentModels.resize(itsModels.nelements());
    itsParentResiduals.resize(itsResiduals.nelements());
    itsParentWeights.resize(itsWeights.nelements());
    itsParentImages.resize(itsImages.nelements());
    itsParentSumWts.resize(itsSumWts.nelements());
    itsParentImagePBcors.resize(itsImagePBcors.nelements());
    itsParentPBs.resize(itsPBs.nelements());
   
    itsParentPsfs = itsPsfs;
    itsParentModels=itsModels;
    itsParentResiduals=itsResiduals;
    itsParentWeights=itsWeights;
    itsParentImages=itsImages;
    itsParentSumWts=itsSumWts;
    itsParentImagePBcors=itsImagePBcors;
    itsParentPBs=itsPBs;

    itsParentMask=itsMask;

    itsParentImageShape = itsImageShape;
    itsParentCoordSys = itsCoordSys;
    if( itsNFacets>1 || itsNChanChunks>1 || itsNPolChunks>1 ) { itsImageShape=IPosition(4,0,0,0,0); }

    itsOpened=0;

  }

  /*
  Bool SIImageStoreMultiTerm::getUseWeightImage()
  {  if( itsParentSumWts.nelements()==0 || ! itsParentSumWts[0] ) 
      {return false;} 
    else
      {
	Bool ret = SIImageStore::getUseWeightImage( *(itsParentSumWts[0]) );
	return ret;
      }
  }
  */
  //////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////

} //# NAMESPACE CASA - END

