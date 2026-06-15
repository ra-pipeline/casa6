//# SynthesisDeconvolver.h: Imager functionality sits here; 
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

#ifndef SYNTHESIS_SYNTHESISDECONVOLVER_H
#define SYNTHESIS_SYNTHESISDECONVOLVER_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <casacore/casa/OS/Timer.h>

#include<synthesis/ImagerObjects/SDAlgorithmBase.h>
#include<synthesis/ImagerObjects/SDAlgorithmHogbomClean.h>
#include<synthesis/ImagerObjects/SDAlgorithmClarkClean.h>
#include<synthesis/ImagerObjects/SDAlgorithmClarkClean2.h>
#include<synthesis/ImagerObjects/SDAlgorithmMSMFS.h>
#include<synthesis/ImagerObjects/SDAlgorithmMSClean.h>
#include<synthesis/ImagerObjects/SDAlgorithmMEM.h>
#include<synthesis/ImagerObjects/SDAlgorithmAAspClean.h>

#include<synthesis/ImagerObjects/SDMaskHandler.h>
#include <synthesis/ImagerObjects/SIMinorCycleController.h>

#include<synthesis/ImagerObjects/SynthesisUtilMethods.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// Forward declarations

// <summary> Class that contains functions needed for imager </summary>

class SynthesisDeconvolver 
{
 public:
  // Default constructor

  SynthesisDeconvolver();
  ~SynthesisDeconvolver();

  // Copy constructor and assignment operator

  // make all pure-inputs const

  void setupDeconvolution(const SynthesisParamsDeconv& decpars);

  //  void setupDeconvolution(stl::Record recpars);

  stl::Record initMinorCycle();
  stl::Record initMinorCycle(stl::CountedPtr<SIImageStore> imstor); 
  stl::Record executeMinorCycle(stl::Record& subIterBot);
  stl::Record executeCoreMinorCycle(stl::Record& subIterBot);
  //minor cycle for cubes
  //doDeconvAndAutoMask=1 //do automask without deconv
  //doDeconvAndAutoMask=0 //do deconv no automask
  //doDeconvAndAutoMask=-1 //do automask then deconv
  stl::Record executeCubeMinorCycle(stl::Record& minorCycleControlRec, const stl::Int doDeconvAndAutomask=-1);

  stl::Record interactiveGUI(stl::Record& iterRec);

  // Helpers
  /*
  stl::Float getPeakResidual();
  stl::Float getModelFlux();
  stl::Float getPSFSidelobeLevel();
  */
  // Restoration (and post-restoration PB-correction)
  void restore();
  void pbcor();// maybe add a way to take in arbitrary PBs here.

  // For interaction
  void getCopyOfResidualAndMask( stl::TempImage<stl::Float> &/*residual*/, stl::TempImage<stl::Float>& /*mask*/ );
  void setMask( stl::TempImage<stl::Float> &/*mask*/ );

  void setStartingModel();
  stl::Bool setupMask();
  void setAutoMask();
  void checkRestoringBeam();
  ///in case one wants this deconvolver object to start from where another deconvolver left.
  void setIterDone(const stl::Int iterdone);
  ////set the posmask image that is used in automasking...needed for restarting deconvolver
  void setPosMask(stl::CountedPtr<stl::ImageInterface<stl::Float> > posmaskim);
  ////return estimate of memory usage in kB
  stl::Long estimateRAM(const std::vector<int>& imsize);
  ///automask parameters that can be needed for cubes
  void setChanFlag(const stl::Vector<stl::Bool>& chanflag);
  stl::Vector<stl::Bool> getChanFlag();
  void setRobustStats(const stl::Record& rec);
  stl::Record getRobustStats();
  void setMinorCycleControl(const stl::Record& minorCycleControlRec);
protected:

  stl::CountedPtr<SIImageStore> makeImageStore( stl::String imagename, stl::Bool noRequireSumwt );
  //Merge the outputRecord from channels into one that looks like the cube one
  void mergeReturnRecord(const stl::Record& chanRec, stl::Record& outRec, const stl::Int chan);
  stl::Record getSubsetRobustStats(const stl::Int chanBeg, const stl::Int chanEnd);
  void setSubsetRobustStats(const stl::Record& inrec, const stl::Int chanBeg, const stl::Int chanEnd, const stl::Int numchan);
  //for parallel cube partition in block of channels to reduce lock load on model image
  stl::Int numblockchans(stl::Vector<stl::Int>& startch, stl::Vector<stl::Int>& endch); 
  /*
  void findMinMax(const stl::Array<stl::Float>& lattice,
					const stl::Array<stl::Float>& mask,
					stl::Float& minVal, stl::Float& maxVal,
					stl::Float& minValMask, stl::Float& maxValMask);

  void printImageStats();
  */

  // Gather all part images to the 'full' one
  //void gatherImages();
  //void scatterModel();


  // For the deconvolver, decide how many sliced deconvolution calls to make
  //  stl::Vector<stl::Slicer> partitionImages();

  // Check if images exist on disk and are all the same shape
  //stl::Bool setupImagesOnDisk();
  // stl::Bool doImagesExist( stl::String imagename );

  /////////////// Member Objects

  stl::CountedPtr<SDAlgorithmBase> itsDeconvolver;
  stl::CountedPtr<SDMaskHandler> itsMaskHandler;

  stl::CountedPtr<SIImageStore> itsImages;

  stl::IPosition itsImageShape;
  
  stl::String itsImageName;
  stl::Vector<stl::String> itsStartingModelNames;
  stl::Bool itsAddedModel;


  stl::Float itsBeam;

  SIMinorCycleController itsLoopController;

  /////////////// All input parameters

  stl::uInt itsDeconvolverId;
  stl::Vector<stl::Float> itsScales;

  stl::String itsUseBeam;

  ///// for mask
  stl::String itsMaskType;
  stl::Vector<stl::String> itsMaskList;
  stl::String itsMaskString;
  stl::Float itsPBMask;
  stl::String itsAutoMaskAlgorithm;
  stl::String itsMaskThreshold;
  stl::Float itsFracOfPeak;
  stl::String itsMaskResolution;
  stl::Float itsMaskResByBeam;
  stl::Int itsNMask;
  stl::Bool itsAutoAdjust;
  
  //// for new automasking algorithm
  stl::Float itsSidelobeThreshold;
  stl::Float itsNoiseThreshold;
  stl::Float itsLowNoiseThreshold;
  stl::Float itsNegativeThreshold;
  stl::Float itsSmoothFactor;
  stl::Float itsMinBeamFrac;
  stl::Float itsCutThreshold;
  stl::Int itsIterDone;
  stl::Int itsGrowIterations;
  stl::Bool itsDoGrowPrune;
  stl::Float  itsMinPercentChange;
  stl::Bool itsVerbose;  
  stl::Bool itsFastNoise;  
  stl::Vector<stl::Bool> itsChanFlag;
  stl::Record itsRobustStats;
  stl::Bool initializeChanMaskFlag; 
  stl::CountedPtr<stl::ImageInterface<stl::Float> > itsPosMask;
  
  stl::Bool itsIsMaskLoaded; // Try to get rid of this state variable ! 
  stl::Bool itsIsInteractive;
  
  stl::Bool itsFullSummary;

  stl::Float itsMaskSum;

  stl::Float itsNsigma;
  stl::Bool itsNoRequireSumwt;
  SynthesisParamsDeconv itsDecPars;
  stl::Float itsPreviousFutureRes;
  stl::Record itsPreviousIterBotRec_p;
};


} //# NAMESPACE CASA - END

#endif
