//# SynthesisImagerVi2.h: Imager functionality sits here; 
//# Copyright (C) 2016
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
#ifndef SYNTHESIS_SYNTHESISIMAGERVI2_H
#define SYNTHESIS_SYNTHESISIMAGERVI2_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <synthesis/ImagerObjects/SynthesisImager.h>
#include <synthesis/TransformMachines2/FTMachine.h>
#include <msvis/MSVis/ViFrequencySelection.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <msvis/MSVis/VisBuffer2.h>

namespace casa { //# NAMESPACE CASA - BEGIN
class VisImagingWeight;
 class SynthesisImagerVi2  : public SynthesisImager
{

public:
  // Default constructor

  SynthesisImagerVi2();
  virtual ~SynthesisImagerVi2();
  using SynthesisImager::selectData;
  virtual stl::Bool selectData(const SynthesisParamsSelect& selpars);
  virtual stl::Bool defineImage(SynthesisParamsImage& impars, const SynthesisParamsGrid& gridpars);
  virtual stl::Vector<SynthesisParamsSelect> tuneSelectData();
  virtual stl::Bool defineImage(stl::CountedPtr<SIImageStore> imstor, const stl::String& ftmachine);
  //Define image via a predefined SIImageStore object and ftmachines
  virtual stl::Bool defineImage(stl::CountedPtr<SIImageStore> imstor, 
                                     const stl::Record& ftmachine, const stl::Record& invftmachine);
  //This version is for premade imstor but passing extra parameters that may be needed to 
  //make facets 
  virtual stl::Bool defineImage(stl::CountedPtr<SIImageStore> imstor, 
                                     SynthesisParamsImage& impars, const SynthesisParamsGrid& gridpars);
  virtual stl::Bool weight(const stl::String& type="natural", 
	      const stl::String& rmode="norm",
	      const stl::Quantity& noise=stl::Quantity(0.0, "Jy"), 
	      const stl::Double robust=0.0,
	      const stl::Quantity& fieldofview=stl::Quantity(0.0, "arcsec"),
	      const stl::Int npixels=0, 
	      const stl::Bool multiField=false,
	      const stl::Bool useCubeBriggs=false,
	      const stl::String& filtertype=stl::String("Gaussian"),
	      const stl::Quantity& filterbmaj=stl::Quantity(0.0,"deg"),
	      const stl::Quantity& filterbmin=stl::Quantity(0.0,"deg"),
	      const stl::Quantity& filterbpa=stl::Quantity(0.0,"deg"),
          stl::Double fracBW=0.0);
  //set the weight from a Record generated from SynthesisUtils::fillWeightRecord
  virtual stl::Bool weight(const Record& inrec);
  //set the weight density to the visibility iterator
  //the default is to set it from the imagestore griwt() image
  //Otherwise it will use this image passed here; useful for parallelization to
  //share one grid to all children process
  stl::Bool setWeightDensity(const stl::String& imagename=stl::String(""));
  
  void predictModel();
  //make primary beam for standard gridder
  bool makePB();
  virtual void makeSdImage(stl::Bool dopsf=false);
  ///This should replace makeSDImage and makePSF etc in the long run
  ///But for now you can do the following images i.e string recognized by type
  ///"observed", "model", "corrected", "psf", "residual", "singledish-observed", 
  ///"singledish", "coverage", "holography", "holography-observed"
  ///For holography the FTmachine should be SDGrid and the baselines
  //selected should be those that are pointed up with the antenna which is rastering.
  virtual void makeImage(stl::String type, const stl::String& imagename, const stl::String& complexImage=stl::String(""), const Int whichModel=0);

  void dryGridding(const stl::Vector<stl::String>& cfList);
  void fillCFCache(const stl::Vector<stl::String>& cfList,
		   const stl::String& ftmName,
		   const stl::String& cfcPath,
		   const stl::Bool& psTermOn,
		   const stl::Bool& aTermOn,
		   const stl::Bool& conjBeams);
  void reloadCFCache();
  ///load the weightimage in the A projection FT machines if it has already been done
  //this can be called only after defineimage
  bool loadMosaicSensitivity();
  ///
  bool makeMosaicSensitivity();
  //Some access methods
  stl::CountedPtr<vi::VisibilityIterator2> getVi();
  stl::CountedPtr<refim::FTMachine> getFTM(const stl::Int whichfield=0,
												stl::Bool ift=true);
  // Check if code is build with USE_HPG flag
  virtual bool hpg_enabled();
  // init the hpg/kokkos for use. Will also return False if the code is not
  // compatible with gpu available
  virtual bool inithpg();

protected:
  virtual void makeComplexCubeImage(const stl::String& cimage, const refim::FTMachine::Type imtype, const Int whichModel=0);
  void appendToMapperList(stl::String imagename, 
			  stl::CoordinateSystem& csys, 
			  stl::IPosition imshape,
			  stl::CountedPtr<refim::FTMachine>& ftm,
			  stl::CountedPtr<refim::FTMachine>& iftm,
		  	  stl::Quantity distance=stl::Quantity(0.0, "m"), 
			  stl::Int facets=1, 
			  stl::Int chanchunks=1,
			  const stl::Bool overwrite=false,
			  stl::String mappertype=stl::String("default"),
			  stl::Float padding=1.0,
			  stl::uInt ntaylorterms=1,
			  const stl::Vector<stl::String> &startmodel=stl::Vector<stl::String>(0));
  virtual void unlockMSs();
  virtual void lockMSs();
  virtual void lockMS(MeasurementSet& ms);
  virtual void createVisSet(const stl::Bool writeaccess=false);
  void createFTMachine(stl::CountedPtr<casa::refim::FTMachine>& theFT, 
          stl::CountedPtr<casa::refim::FTMachine>& theIFT,
          const stl::String& ftname,
          const stl::uInt nTaylorTerms=1,
          const stl::String mType="default",
          const stl::Int facets=1,
          //------------------------------
          const stl::Int wprojplane=1,
          const stl::Float padding=1.0,
          const stl::Bool useAutocorr=false,
          const stl::Bool useDoublePrec=true,
          const stl::String gridFunction=stl::String("SF"),
          //------------------------------
          const stl::Bool aTermOn    = true,
          const stl::Bool psTermOn   = true,
          const stl::Bool mTermOn    = false,
          const stl::Bool wbAWP      = true,
          const stl::String cfCache  = "",
          const stl::Bool usePointing = false,
          // const stl::Vector<stl::Float>
          //       pointingOffsetSigDev=std::vector<stl::Float>({10,10}),
          const std::vector<float> pointingOffsetSigDev = {10,10},
          const stl::Bool doPBCorr   = true,
          const stl::Bool conjBeams  = true,
          const stl::Float computePAStep   = 360.0,
          const stl::Float rotatePAStep    = 5.0,
          const stl::String interpolation = stl::String("linear"),
          const stl::Bool freqFrameValid = true,
          const stl::Int cache=1000000000,
          const stl::Int tile=16,
          const stl::String stokes="I",
          const stl::String imageNamePrefix="",
          const stl::String &pointingDirCol=stl::String("direction"),
          const stl::String &convertFirst=stl::String("never"),
          const stl::Float skyPosThreshold=0.0,
          const stl::Int convSupport=-1,
          const stl::Quantity &truncateSize=stl::Quantity(-1),
          const stl::Quantity &gwidth=stl::Quantity(-1),
          const stl::Quantity &jwidth=stl::Quantity(-1),
          const stl::Float minWeight=0.1,
          const stl::Bool clipMinMax=false,
          const stl::Bool pseudoI=false);

  void createAWPFTMachine(stl::CountedPtr<refim::FTMachine>& theFT, stl::CountedPtr<refim::FTMachine>& theIFT, 
			  const stl::String& ftmName,
			  const stl::Int facets,          
			  //----------------------------
			  const stl::Int wprojPlane,     
			  const stl::Float padding,      
			  const stl::Bool useAutocorr,   
			  const stl::Bool useDoublePrec, 
			  const stl::String gridFunction,
			  //---------------------------
			  const stl::Bool aTermOn,      
			  const stl::Bool psTermOn,     
			  const stl::Bool mTermOn,      
			  const stl::Bool wbAWP,        
			  const stl::String cfCache,    
			  const stl::Bool usePointing,
			  /* const stl::Vector<stl::Float> pointingOffsetSigDev, */
			  const vector<float> pointingOffsetSigDev,
			  const stl::Bool doPBCorr,     
			  const stl::Bool conjBeams,    
			  const stl::Float computePAStep,
			  const stl::Float rotatePAStep, 
			  const stl::Int cache,          
			  const stl::Int tile,
			  const stl::String imageNamePrefix="");

  void createSDFTMachine(stl::CountedPtr<refim::FTMachine>& theFT,
      stl::CountedPtr<refim::FTMachine>& theIFT,
      const stl::String &pointingDirCol,
      const stl::String &convertFirst,
      const stl::Float skyPosThreshold,
      const stl::Bool doPBCorr,
      const stl::Float rotatePAStep,
      const stl::String& gridFunction,
      const stl::Int convSupport,
      const stl::Quantity& truncateSize,
      const stl::Quantity& gwidth,
      const stl::Quantity& jwidth,
      const stl::Float minWeight,
      const stl::Bool clipMinMax,
      const stl::Int cache,
      const stl::Int tile,
      const stl::String &stokes,
      const stl::Bool pseudoI=false);
 
// Do the major cycle
  virtual void runMajorCycle(const stl::Bool dopsf=false,  const stl::Bool savemodel=false);
  //Version for cubes
  virtual void runMajorCycleCube(const stl::Bool dopsf=false, const stl::Record controlrec=stl::Record());
  // Version of major cycle code with mappers in a loop outside vi/vb.
  virtual void runMajorCycle2(const stl::Bool dopsf=false, const stl::Bool savemodel=false);
  
  virtual bool runCubeGridding(stl::Bool dopsf=false, const stl::Record controlrec=stl::Record());
  
 
 void createMosFTMachine(stl::CountedPtr<casa::refim::FTMachine>& theFT,
                         stl::CountedPtr<casa::refim::FTMachine>&  theIFT,
                         const stl::Float  padding,
                         const stl::Bool useAutoCorr,
                         const stl::Bool useDoublePrec,
                         const stl::Float rotatePAStep,
                         const stl::String Stokes="I", const stl::Bool doConjBeam=false);
  stl::CountedPtr<SIMapper> createSIMapper(stl::String mappertype,  
				      stl::CountedPtr<SIImageStore> imagestore, //// make this inside !!!!!
				      stl::CountedPtr<refim::FTMachine> ftmachine,
				      stl::CountedPtr<refim::FTMachine> iftmachine,
				      stl::uInt ntaylorterms=1);

  // Calculate apparent sensitivity (for _Visibility_ spectrum)
  //  _Image_ spectral grid TBD
  virtual stl::Record apparentSensitivity();

  
  bool makePrimaryBeam(PBMath& pbMath);
  void  andFreqSelection(const stl::Int msId, const stl::Int spwId,  const stl::Double freqBeg, const stl::Double freqEnd, const stl::MFrequency::Types frame);
  void andChanSelection(const stl::Int msId, const stl::Int spwId, const stl::Int startchan, const stl::Int endchan);
  void tuneChunk(const stl::Int gmap);
  //Set up tracking direction ; return False if no tracking is set.
  //return Direction of moving source is in the frame of vb.phaseCenter() at the time of the first row of the vb ..or if useImageEpoch is set at the obsTime in the image header
  stl::Bool getMovingDirection(const vi::VisBuffer2& vb,  stl::MDirection& movingDir, const stl::Bool useImageEpoch=false);

  std::tuple<TcleanProcessingInfo, stl::Vector<stl::Int>, stl::Vector<stl::Int> > nSubCubeFitInMemory(const stl::Int fudge_factor, const stl::IPosition& imshape, const stl::Float padding=1.0);

  void updateImageBeamSet(stl::Record& returnRec);
  //HPG FTMachine is not re-entrant so needs to recreate it every time it is needed
  void resetAWPHPG();
   // Other Options
  //stl::Block<const stl::MeasurementSet *> mss_p;
  stl::CountedPtr<vi::VisibilityIterator2>  vi_p;
  stl::CountedPtr<vi::FrequencySelections> fselections_p;
  std::vector<std::pair<stl::Int, stl::Double> >freqBegs_p;
  std::vector<std::pair<stl::Int, stl::Double> > freqEnds_p;
  std::vector<std::pair<stl::Int, stl::Double> > freqSpws_p;
  //map <msid, map<spwid, vector(nchan, start)> >
  std::map<stl::Int, std::map<stl::Int, stl::Vector<stl::Int> > >  channelSelections_p;
  //	///temporary variable as we carry that for tunechunk
  stl::MFrequency::Types selFreqFrame_p;
  stl::Vector<SynthesisParamsImage> imparsVec_p;
  stl::Vector<SynthesisParamsGrid> gridparsVec_p;
  stl::Record weightParams_p;
  /// need this as writing imageinfo often seems to truncate psf size back to
  /// 0 and back to normal size...so do it only once
  stl::ImageInfo cubePsfImageInfo_p;
};
} //# NAMESPACE CASA - END

#endif

