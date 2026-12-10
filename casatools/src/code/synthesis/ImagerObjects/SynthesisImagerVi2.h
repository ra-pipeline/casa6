#include <memory>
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

#include <synthesis/ImagerObjects/SynthesisImager.h>
#include <synthesis/TransformMachines2/FTMachine.h>
#include <msvis/MSVis/ViFrequencySelection.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <msvis/MSVis/VisBuffer2.h>

namespace casacore{

class MeasurementSet;
template<class T> class ImageInterface;
}

namespace casa { //# NAMESPACE CASA - BEGIN
class VisImagingWeight;
 class SynthesisImagerVi2  : public SynthesisImager
{

public:
  // Default constructor

  SynthesisImagerVi2();
  virtual ~SynthesisImagerVi2();
  using SynthesisImager::selectData;
  virtual bool selectData(const SynthesisParamsSelect& selpars);
  virtual bool defineImage(SynthesisParamsImage& impars, const SynthesisParamsGrid& gridpars);
  virtual casacore::Vector<SynthesisParamsSelect> tuneSelectData();
  virtual bool defineImage(std::shared_ptr<SIImageStore> imstor, const casacore::String& ftmachine);
  //Define image via a predefined SIImageStore object and ftmachines
  virtual bool defineImage(std::shared_ptr<SIImageStore> imstor,
                                     const casacore::Record& ftmachine, const casacore::Record& invftmachine);
  //This version is for premade imstor but passing extra parameters that may be needed to 
  //make facets 
  virtual bool defineImage(std::shared_ptr<SIImageStore> imstor,
                                     SynthesisParamsImage& impars, const SynthesisParamsGrid& gridpars);
  virtual bool weight(const casacore::String& type="natural", 
	      const casacore::String& rmode="norm",
	      const casacore::Quantity& noise=casacore::Quantity(0.0, "Jy"), 
	      const double robust=0.0,
	      const casacore::Quantity& fieldofview=casacore::Quantity(0.0, "arcsec"),
	      const int npixels=0, 
	      const bool multiField=false,
	      const bool useCubeBriggs=false,
	      const casacore::String& filtertype=casacore::String("Gaussian"),
	      const casacore::Quantity& filterbmaj=casacore::Quantity(0.0,"deg"),
	      const casacore::Quantity& filterbmin=casacore::Quantity(0.0,"deg"),
	      const casacore::Quantity& filterbpa=casacore::Quantity(0.0,"deg"),
          double fracBW=0.0);
  //set the weight from a Record generated from SynthesisUtils::fillWeightRecord
  virtual bool weight(const Record& inrec);
  //set the weight density to the visibility iterator
  //the default is to set it from the imagestore griwt() image
  //Otherwise it will use this image passed here; useful for parallelization to
  //share one grid to all children process
  bool setWeightDensity(const casacore::String& imagename=casacore::String(""));
  
  void predictModel();
  //make primary beam for standard gridder
  bool makePB();
  virtual void makeSdImage(bool dopsf=false);
  ///This should replace makeSDImage and makePSF etc in the long run
  ///But for now you can do the following images i.e string recognized by type
  ///"observed", "model", "corrected", "psf", "residual", "singledish-observed", 
  ///"singledish", "coverage", "holography", "holography-observed"
  ///For holography the FTmachine should be SDGrid and the baselines
  //selected should be those that are pointed up with the antenna which is rastering.
  virtual void makeImage(casacore::String type, const casacore::String& imagename, const casacore::String& complexImage=casacore::String(""), const int whichModel=0);

  void dryGridding(const casacore::Vector<casacore::String>& cfList);
  void fillCFCache(const casacore::Vector<casacore::String>& cfList,
		   const casacore::String& ftmName,
		   const casacore::String& cfcPath,
		   const bool& psTermOn,
		   const bool& aTermOn,
		   const bool& conjBeams);
  void reloadCFCache();
  ///load the weightimage in the A projection FT machines if it has already been done
  //this can be called only after defineimage
  bool loadMosaicSensitivity();
  ///
  bool makeMosaicSensitivity();
  //Some access methods
  std::shared_ptr<vi::VisibilityIterator2> getVi();
  std::shared_ptr<refim::FTMachine> getFTM(const int whichfield=0,
												bool ift=true);
  // Check if code is build with USE_HPG flag
  virtual bool hpg_enabled();
  // init the hpg/kokkos for use. Will also return False if the code is not
  // compatible with gpu available
  virtual bool inithpg();

protected:
  virtual void makeComplexCubeImage(const casacore::String& cimage, const refim::FTMachine::Type imtype, const int whichModel=0);
  void appendToMapperList(casacore::String imagename, 
			  casacore::CoordinateSystem& csys, 
			  casacore::IPosition imshape,
			  std::shared_ptr<refim::FTMachine>& ftm,
			  std::shared_ptr<refim::FTMachine>& iftm,
		  	  casacore::Quantity distance=casacore::Quantity(0.0, "m"), 
			  int facets=1, 
			  int chanchunks=1,
			  const bool overwrite=false,
			  casacore::String mappertype=casacore::String("default"),
			  float padding=1.0,
			  unsigned int ntaylorterms=1,
			  const casacore::Vector<casacore::String> &startmodel=casacore::Vector<casacore::String>(0));
  virtual void unlockMSs();
  virtual void lockMSs();
  virtual void lockMS(MeasurementSet& ms);
  virtual void createVisSet(const bool writeaccess=false);
  void createFTMachine(std::shared_ptr<casa::refim::FTMachine>& theFT,
          std::shared_ptr<casa::refim::FTMachine>& theIFT,
          const casacore::String& ftname,
          const unsigned int nTaylorTerms=1,
          const casacore::String mType="default",
          const int facets=1,
          //------------------------------
          const int wprojplane=1,
          const float padding=1.0,
          const bool useAutocorr=false,
          const bool useDoublePrec=true,
          const casacore::String gridFunction=casacore::String("SF"),
          //------------------------------
          const bool aTermOn    = true,
          const bool psTermOn   = true,
          const bool mTermOn    = false,
          const bool wbAWP      = true,
          const casacore::String cfCache  = "",
          const bool usePointing = false,
          // const casacore::Vector<casacore::Float>
          //       pointingOffsetSigDev=std::vector<casacore::Float>({10,10}),
          const std::vector<float> pointingOffsetSigDev = {10,10},
          const bool doPBCorr   = true,
          const bool conjBeams  = true,
          const float computePAStep   = 360.0,
          const float rotatePAStep    = 5.0,
          const casacore::String interpolation = casacore::String("linear"),
          const bool freqFrameValid = true,
          const int cache=1000000000,
          const int tile=16,
          const casacore::String stokes="I",
          const casacore::String imageNamePrefix="",
          const casacore::String &pointingDirCol=casacore::String("direction"),
          const casacore::String &convertFirst=casacore::String("never"),
          const float skyPosThreshold=0.0,
          const int convSupport=-1,
          const casacore::Quantity &truncateSize=casacore::Quantity(-1),
          const casacore::Quantity &gwidth=casacore::Quantity(-1),
          const casacore::Quantity &jwidth=casacore::Quantity(-1),
          const float minWeight=0.1,
          const bool clipMinMax=false,
          const bool pseudoI=false);

  void createAWPFTMachine(std::shared_ptr<refim::FTMachine>& theFT, std::shared_ptr<refim::FTMachine>& theIFT,
			  const casacore::String& ftmName,
			  const int facets,          
			  //----------------------------
			  const int wprojPlane,     
			  const float padding,      
			  const bool useAutocorr,   
			  const bool useDoublePrec, 
			  const casacore::String gridFunction,
			  //---------------------------
			  const bool aTermOn,      
			  const bool psTermOn,     
			  const bool mTermOn,      
			  const bool wbAWP,        
			  const casacore::String cfCache,    
			  const bool usePointing,
			  /* const casacore::Vector<casacore::Float> pointingOffsetSigDev, */
			  const vector<float> pointingOffsetSigDev,
			  const bool doPBCorr,     
			  const bool conjBeams,    
			  const float computePAStep,
			  const float rotatePAStep, 
			  const int cache,          
			  const int tile,
			  const casacore::String imageNamePrefix="");

  void createSDFTMachine(std::shared_ptr<refim::FTMachine>& theFT,
      std::shared_ptr<refim::FTMachine>& theIFT,
      const casacore::String &pointingDirCol,
      const casacore::String &convertFirst,
      const float skyPosThreshold,
      const bool doPBCorr,
      const float rotatePAStep,
      const casacore::String& gridFunction,
      const int convSupport,
      const casacore::Quantity& truncateSize,
      const casacore::Quantity& gwidth,
      const casacore::Quantity& jwidth,
      const float minWeight,
      const bool clipMinMax,
      const int cache,
      const int tile,
      const casacore::String &stokes,
      const bool pseudoI=false);
 
// Do the major cycle
  virtual void runMajorCycle(const bool dopsf=false,  const bool savemodel=false);
  //Version for cubes
  virtual void runMajorCycleCube(const bool dopsf=false, const casacore::Record controlrec=casacore::Record());
  // Version of major cycle code with mappers in a loop outside vi/vb.
  virtual void runMajorCycle2(const bool dopsf=false, const bool savemodel=false);
  
  virtual bool runCubeGridding(bool dopsf=false, const casacore::Record controlrec=casacore::Record());
  
 
 void createMosFTMachine(std::shared_ptr<casa::refim::FTMachine>& theFT,
                         std::shared_ptr<casa::refim::FTMachine>&  theIFT,
                         const float  padding,
                         const bool useAutoCorr,
                         const bool useDoublePrec,
                         const float rotatePAStep,
                         const casacore::String Stokes="I", const bool doConjBeam=false);
  std::shared_ptr<SIMapper> createSIMapper(casacore::String mappertype,
				      std::shared_ptr<SIImageStore> imagestore, //// make this inside !!!!!
				      std::shared_ptr<refim::FTMachine> ftmachine,
				      std::shared_ptr<refim::FTMachine> iftmachine,
				      unsigned int ntaylorterms=1);

  // Calculate apparent sensitivity (for _Visibility_ spectrum)
  //  _Image_ spectral grid TBD
  virtual casacore::Record apparentSensitivity();

  
  bool makePrimaryBeam(PBMath& pbMath);
  void  andFreqSelection(const int msId, const int spwId,  const double freqBeg, const double freqEnd, const casacore::MFrequency::Types frame);
  void andChanSelection(const int msId, const int spwId, const int startchan, const int endchan);
  void tuneChunk(const int gmap);
  //Set up tracking direction ; return False if no tracking is set.
  //return Direction of moving source is in the frame of vb.phaseCenter() at the time of the first row of the vb ..or if useImageEpoch is set at the obsTime in the image header
  bool getMovingDirection(const vi::VisBuffer2& vb,  casacore::MDirection& movingDir, const bool useImageEpoch=false);

  std::tuple<TcleanProcessingInfo, casacore::Vector<int>, casacore::Vector<int> > nSubCubeFitInMemory(const int fudge_factor, const casacore::IPosition& imshape, const float padding=1.0);

  void updateImageBeamSet(casacore::Record& returnRec);
  //HPG FTMachine is not re-entrant so needs to recreate it every time it is needed
  void resetAWPHPG();
   // Other Options
  //casacore::Block<const casacore::MeasurementSet *> mss_p;
  std::shared_ptr<vi::VisibilityIterator2>  vi_p;
  std::shared_ptr<vi::FrequencySelections> fselections_p;
  std::vector<std::pair<int, double> >freqBegs_p;
  std::vector<std::pair<int, double> > freqEnds_p;
  std::vector<std::pair<int, double> > freqSpws_p;
  //map <msid, map<spwid, vector(nchan, start)> >
  std::map<int, std::map<int, casacore::Vector<int> > >  channelSelections_p;
  //	///temporary variable as we carry that for tunechunk
  casacore::MFrequency::Types selFreqFrame_p;
  casacore::Vector<SynthesisParamsImage> imparsVec_p;
  casacore::Vector<SynthesisParamsGrid> gridparsVec_p;
  casacore::Record weightParams_p;
  /// need this as writing imageinfo often seems to truncate psf size back to
  /// 0 and back to normal size...so do it only once
  casacore::ImageInfo cubePsfImageInfo_p;
};
} //# NAMESPACE CASA - END

#endif

