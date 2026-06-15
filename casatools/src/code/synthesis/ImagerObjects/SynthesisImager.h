//# SynthesisImager.h: Imager functionality sits here; 
//# Copyright (C) 2012-2013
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

#ifndef SYNTHESIS_SYNTHESISIMAGER_H
#define SYNTHESIS_SYNTHESISIMAGER_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <casacore/casa/OS/Timer.h>
#include<synthesis/ImagerObjects/SynthesisUtilMethods.h>

#include<synthesis/ImagerObjects/SIMapperCollection.h>
#include <msvis/MSVis/ViFrequencySelection.h>


#include <synthesis/TransformMachines/FTMachine.h>
#include <synthesis/TransformMachines/ATerm.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// Forward declarations
 class SIIterBot;
 class VisImagingWeight;

 /**
 * Holds technical processing info related to parallelization and memory use, as introduced
 * in CAS-12204. This is meant to go into the image meta-info, such as the 'miscinfo' record.
 * The TcleanProcessingInfo holds: number of subcubes (chanchunks), number of MPI
 * processors used for these calculations, memory available, estimated required memory.
 */
struct TcleanProcessingInfo
{
  unsigned int mpiprocs = 0;
  unsigned int chnchnks = 0;
  float memavail = -.1;
  float memreq = -.1;
};

// <summary> Class that contains functions needed for imager </summary>
class SynthesisImager 
{
 public:
  // Default constructor

  SynthesisImager();
  virtual ~SynthesisImager();

  // Copy constructor and assignment operator
  //Imager(const Imager&);
  //Imager& operator=(const Imager&);

  virtual stl::Bool selectData(const SynthesisParamsSelect& selpars);
 

  // make all pure-inputs const
  virtual stl::Bool selectData(const stl::String& msname, 
			  const stl::String& spw="*", 
			  const stl::String& freqBeg="", 
			  const stl::String& freqEnd="",
			  const stl::MFrequency::Types freqFrame=stl::MFrequency::LSRK, 
			  const stl::String& field="*", 
			  const stl::String& antenna="",  
			  const stl::String& timestr="", 
			  const stl::String& scan="", 
			  const stl::String& obs="",
			  const stl::String& state="",
			  const stl::String& uvdist="", 
			  const stl::String& taql="",
			  const stl::Bool usescratch=false, 
			  const stl::Bool readonly=false, 
			  const stl::Bool incrementModel=false);

  virtual stl::Bool defineImage(SynthesisParamsImage& impars, const SynthesisParamsGrid& gridpars);

  //When having a facetted image ...call with (facets > 1)  first and  once only ..
  //Easier to keep track of the imstores that way
  ////CAREFUL: make sure you donot overwrite if you want to predict the model or subtract it to make residual
  virtual stl::Bool defineImage(const stl::String& imagename, const stl::Int nx, const stl::Int ny,
			   const stl::Quantity& cellx, const stl::Quantity& celly,
			   const stl::String& stokes,
			   const stl::MDirection& phaseCenter, 
			   const stl::Int nchan,
			   const stl::Quantity& freqStart,
			   const stl::Quantity& freqStep, 
			   const stl::Vector<stl::Quantity>& restFreq,
			   const stl::Int facets=1,
			   //			   const stl::Int chanchunks=1,
			   const stl::String ftmachine="gridft",
			   const stl::Int nTaylorTerms=1,
			   const stl::Quantity& refFreq = stl::Quantity(0,"Hz"),
			   const stl::Projection& projection=stl::Projection::SIN,
			   const stl::Quantity& distance=stl::Quantity(0,"m"),
			   const stl::MFrequency::Types& freqFrame=stl::MFrequency::LSRK,
			   const stl::Bool trackSource=false, 
			   const stl::MDirection& trackDir=stl::MDirection(stl::Quantity(0.0, "deg"), stl::Quantity(90.0, "deg")), 
			   const stl::Bool overwrite=false,
			   const stl::Float padding=1.0, 
			   const stl::Bool useAutocorr=false, 
			   const bool useDoublePrec=true, 
			   const stl::Int wprojplanes=1, 
			   const stl::String convFunc="SF", 
			   const stl::String startmodel="",
			   // The extra params for WB-AWP
			   const stl::Bool aTermOn    = true,
			   const stl::Bool psTermOn   = true,
			   const stl::Bool mTermOn    = false,
			   const stl::Bool wbAWP      = true,
			   const stl::String cfCache  = "",
			   const stl::Bool usePointing = false,
			   const stl::Bool doPBCorr   = true,
			   const stl::Bool conjBeams  = true,
			   const stl::Float computePAStep=360.0,
			   const stl::Float rotatePAStep=5.0
			   );
  //Define image via a predefine SIImageStore object
  virtual stl::Bool defineImage(stl::CountedPtr<SIImageStore> imstor, 
			   const stl::String& ftmachine);

  //Define image via a predefine SIImageStore object and ftmachines
  virtual stl::Bool defineImage(stl::CountedPtr<SIImageStore> , 
                                     const stl::Record& , const stl::Record& ){return false;}; /*not implemented here*/

  stl::Record getcsys() {return itsCsysRec;};
  stl::Int updateNchan() {return itsNchan;};

  //stl::Function to tune the data selection to intersect with image definition chosen
  //This is to optimize the data selection so that unnecessary data is not parsed despite the user
  // deciding to select so.
  // defineimage has to be run first (and thus selectData prior to that) otherwise an exception is thrown
  virtual stl::Vector<SynthesisParamsSelect> tuneSelectData();

  //Defining componentlist to use while degriding
  //This should be called once...if multiple lists are used..they can be merged in one
  //if sdgrid=true then image plane degridding is done

  virtual void setComponentList(const ComponentList& cl, 
				stl::Bool sdgrid=false);
  virtual stl::Bool weight(const stl::String& type="natural", 
	      const stl::String& rmode="norm",
	      const stl::Quantity& noise=stl::Quantity(0.0, "Jy"), 
	      const stl::Double robust=0.0,
	      const stl::Quantity& fieldofview=stl::Quantity(0.0, "arcsec"),
	      const stl::Int npixels=0, 
	      const stl::Bool multiField=false,
	      const stl::Bool usecubebriggs=false,
	      const stl::String& filtertype=stl::String("Gaussian"),
	      const stl::Quantity& filterbmaj=stl::Quantity(0.0,"deg"),
	      const stl::Quantity& filterbmin=stl::Quantity(0.0,"deg"),
	      const stl::Quantity& filterbpa=stl::Quantity(0.0,"deg"), stl::Double fracBW=0.0);

  virtual stl::Bool weight(const Record&){ return false;}; /*not implemented here */
  //Stores the weight density in an image. Returns the image name 
  stl::String getWeightDensity();
  //set the weight density to the visibility iterator
  //the default is to set it from the imagestore griwt() image
  //Otherwise it will use this image passed here; useful for parallelization to
  //share one grid to all children process
  virtual stl::Bool setWeightDensity(const stl::String& imagename=stl::String(""));

  //the following get rid of the mappers in this object
  void resetMappers();

  stl::CountedPtr<SIImageStore> imageStore(const stl::Int id=0);

  //stl::Record getMajorCycleControls();
  Record executeMajorCycle(const stl::Record& controls);

  // make the psf images  i.e grid weight rather than data
  // Returns a record which may contains names of temporary files to be deleted
  stl::Record makePSF();

  // Calculate apparent sensitivity (for _Visibility_ spectrum)
  //  _Image_ spectral grid TBD
  // Throws an exception because not supported in old VI (see SynthesisImagerVi2)
  virtual stl::Record apparentSensitivity();

  virtual bool makePB();
  
  virtual void predictModel();
  virtual void makeSdImage(stl::Bool dopsf=false);
  ///This should replace makeSDImage and makePSF etc in the long run
  ///But for now you can do the following images i.e string recognized by type
  ///"observed", "model", "corrected", "psf", "residual", "singledish-observed", 
  ///"singledish", "coverage", "holography", "holography-observed"
  ///For holography the FTmachine should be SDGrid and the baselines
  //selected should be those that are pointed up with the antenna which is rastering.
  virtual void makeImage(stl::String type, const stl::String& imagename, const stl::String& complexImage=stl::String(""), const Int whichModel=0);

  /* Access method to the Loop Controller held in this class */
  //SIIterBot& getLoopControls();

  virtual void dryGridding(const stl::Vector<stl::String>& cfList);
  virtual void fillCFCache(const stl::Vector<stl::String>& cfList, const stl::String& ftmName, const stl::String& cfcPath,
			   const stl::Bool& psTermOn, const stl::Bool& aTermOn, const stl::Bool& conjBeams); 
  virtual void reloadCFCache();

  static stl::String doubleToString(const stl::Double& df); 
 
  const SynthesisParamsGrid& getSynthesisParamsGrid() {return gridpars_p;};
  const SynthesisParamsImage& getSynthesisParamsImage() {return impars_p;};
  ///This will set the movingSource_p
  void setMovingSource(const stl::String& movsource);
  ///return an estimate of memory it is going to use in kB
  virtual stl::Long estimateRAM();
  ///set and get if using cube gridding
  virtual void setCubeGridding(const stl::Bool val){doingCubeGridding_p=val;};
  virtual stl::Bool getCubeGridding(){return doingCubeGridding_p;};
  //this set the normalizer info record so as we can construct
  //a SynthesisNormalizer in C++ rather than run it from python
  void normalizerinfo(const stl::Record& normpars);

  virtual bool unlockImages();
  virtual void cleanupTempFiles();
   // Check if code is build with USE_HPG flag
  virtual bool hpg_enabled(){return false;};
  // init the hpg/kokkos for use. Will also return False if the code is not
  // compatible with gpu available
  virtual bool inithpg(){return false;};
protected:
 
  /////////////// Internal Functions

  // Choose between different types of FTMs
  void createFTMachine(stl::CountedPtr<FTMachine>& theFT, 
		       stl::CountedPtr<FTMachine>& theIFT,  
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
		       const stl::Bool doPBCorr   = true,
		       const stl::Bool conjBeams  = true,
		       const stl::Float computePAStep   = 360.0,
		       const stl::Float rotatePAStep    = 5.0,
		       const stl::String interpolation = stl::String("linear"),
		       const stl::Bool freqFrameValid = true,
		       const stl::Int cache=1000000000,
		       const stl::Int tile=16,
		       const stl::String stokes="I",
		       const stl::String imageNamePrefix="");

  void createMosFTMachine(stl::CountedPtr<FTMachine>& theFT,
                          stl::CountedPtr<FTMachine>&  theIFT,
                          const stl::Float  padding,
                          const stl::Bool useAutoCorr,
                          const stl::Bool useDoublePrec,
                          const stl::Float rotatePAStep,
                          const stl::String Stokes="I",
						  const stl::Bool doConjConvFunc=false
 						);

  // Choose between different types of ImageStore types:
  // single term, multiterm, faceted
  stl::CountedPtr<SIImageStore> createIMStore(stl::String imageName, 
    stl::CoordinateSystem& cSys,
    stl::IPosition imShape,
    const stl::Bool overwrite,
    stl::MSColumns& msc,
    stl::String mappertype="default",
    stl::uInt ntaylorterms=1,
    stl::Quantity distance=stl::Quantity(0.0, "m"),
    const TcleanProcessingInfo &procInfo = TcleanProcessingInfo(),
    stl::uInt facets=1,
    stl::Bool useweightimage=false,
    const stl::Vector<stl::String> & startmodel =
      stl::Vector<stl::String>(0),
    const stl::Bool makeSingleDishStore=False
  );

  // Choose between different types of Mappers (single term, multiterm, imagemosaic, faceted)
  stl::CountedPtr<SIMapper> createSIMapper(stl::String mappertype,  
					  stl::CountedPtr<SIImageStore> imagestore, //// make this inside !!!!!
				      stl::CountedPtr<FTMachine> ftmachine,
				      stl::CountedPtr<FTMachine> iftmachine,
				      stl::uInt ntaylorterms=1);

  stl::Block<stl::CountedPtr<SIImageStore> > createFacetImageStoreList(
							     stl::CountedPtr<SIImageStore> imagestore,
							     stl::Int facets);
  // void setPsfFromOneFacet();
  stl::Block<stl::CountedPtr<SIImageStore> > createChanChunkImageStoreList(
							     stl::CountedPtr<SIImageStore> imagestore,
							     stl::Int chanchunks);

  stl::Bool toUseWeightImage(stl::CountedPtr<FTMachine>& ftm, stl::String mappertype);

  virtual void createVisSet(const stl::Bool writeaccess=false);
  
  void createAWPFTMachine(stl::CountedPtr<FTMachine>& theFT, stl::CountedPtr<FTMachine>& theIFT, 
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
			  const stl::Bool doPBCorr,     
			  const stl::Bool conjBeams,    
			  const stl::Float computePAStep,
			  const stl::Float rotatePAStep, 
			  const stl::Int cache,          
			  const stl::Int tile,
			  const stl::String imageNamePrefix="");
  ATerm* createTelescopeATerm(const stl::MeasurementSet& ms, const stl::Bool& isATermOn);

  // Get VP record
  void getVPRecord(stl::Record &rec, PBMath::CommonPB &kpb, stl::String telescop);

  // Do the major cycle
  virtual void runMajorCycle(const stl::Bool dopsf=false, const stl::Bool savemodel=false);
  // Do the major cycle for cubes
  virtual void runMajorCycleCube(const stl::Bool dopsf=false, const stl::Record lala=stl::Record()){(void)dopsf; (void)lala;throw(AipsError("Not implemented"));};
  // Version of major cycle code with mappers in a loop outside vi/vb.
  virtual void runMajorCycle2(const stl::Bool dopsf=false, const stl::Bool savemodel=false);
  virtual bool runCubePSFGridding(){throw(AipsError("Not implemented"));};
  
  virtual bool runCubeResidualGridding(stl::Bool savemodel=false){(void)savemodel; throw(AipsError("Not implemented"));};

  /////This function should be called at every define image
  /////It associated the ftmachine with a given field
  ////For facetted image distinct  ft machines will associated with each facets and 
  //// Only one facetted image allowed
  //  void appendToMapperList(stl::String imagename, stl::CoordinateSystem& csys, stl::String ftmachine,
  //		  	  stl::Quantity distance=stl::Quantity(0.0, "m"), stl::Int facets=1, const stl::Bool overwrite=false);
  void appendToMapperList(stl::String imagename, 
			  stl::CoordinateSystem& csys, 
			  stl::IPosition imshape,
			  stl::CountedPtr<FTMachine>& ftm,
			  stl::CountedPtr<FTMachine>& iftm,
		  	  stl::Quantity distance=stl::Quantity(0.0, "m"), 
			  stl::Int facets=1, 
			  stl::Int chanchunks=1,
			  const stl::Bool overwrite=false,
			  stl::String mappertype=stl::String("default"),
			  float padding=1.0,
			  stl::uInt ntaylorterms=1,
			  const stl::Vector<stl::String> &startmodel=stl::Vector<stl::String>(0));

  virtual void unlockMSs();

  bool makePBImage(const stl::String& telescopeName,
		   bool useSymmetricBeam, double diam);
  bool makePBImage(const stl::String telescop);
  virtual bool makePrimaryBeam(PBMath& pbMath);

  ///is any of the images defined spectral cube
  virtual bool isSpectralCube();

  /////////////// Member Objects

  SIMapperCollection itsMappers;
  ///if facetting this storage will keep the unsliced version 
  stl::CountedPtr<SIImageStore> unFacettedImStore_p;
  stl::CountedPtr<SIImageStore> unChanChunkedImStore_p;

  stl::Bool itsDataLoopPerMapper;

  stl::CoordinateSystem itsMaxCoordSys;
  stl::IPosition itsMaxShape;
  stl::Record itsCsysRec;
  stl::Int itsNchan;

  stl::String itsVpTable;
  bool itsMakeVP;

  /////////////// All input parameters

  // stl::Data Selection
  stl::Vector<SynthesisParamsSelect> dataSel_p;
  // Image Definition
  // Imaging/Gridding

  ///Vi2 stuff
  stl::Block<const stl::MeasurementSet *> mss_p;
  //vi::FrequencySelections fselections_p;
  //stl::CountedPtr<vi::VisibilityIterator2>  vi_p;

  // Other Options
  ////////////////////////////////////Till VisibilityIterator2 works as advertised
  stl::Bool useViVb2_p;
  stl::Block<stl::MeasurementSet> mss4vi_p;
  VisibilityIterator* wvi_p;
  ROVisibilityIterator* rvi_p;
  stl::Block<stl::Vector<stl::Int> > blockNChan_p;
  stl::Block<stl::Vector<stl::Int> > blockStart_p;
  stl::Block<stl::Vector<stl::Int> > blockStep_p;
  stl::Block<stl::Vector<stl::Int> > blockSpw_p;
  stl::Matrix<stl::Double> mssFreqSel_p;
  //the 'channel flags' to handle various channel selections in the spw parameter
  stl::Cube<stl::Int > chanSel_p;

  /////////////////////////////////////////////////////////////////////////////////
  stl::Bool writeAccess_p;
  stl::MPosition mLocation_p;
  stl::MDirection phaseCenter_p;
  stl::Int facetsStore_p,chanChunksStore_p;
  VisImagingWeight imwgt_p;
  stl::Bool imageDefined_p;
  stl::Bool useScratch_p,readOnly_p;
  //
  //  stl::Bool freqFrameValid_p;

  FTMachine::Type datacol_p;

  stl::Int nMajorCycles;

  SynthesisParamsGrid gridpars_p;
  SynthesisParamsImage impars_p;
  String movingSource_p;
  stl::Bool doingCubeGridding_p;
  
  stl::Record normpars_p;
  stl::CoordinateSystem csys_p;
  std::vector<stl::String> tempFileNames_p;

};


} //# NAMESPACE CASA - END

#endif
