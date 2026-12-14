#include <memory>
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

#include <string>

#include <casacore/casa/aips.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/MDirection.h>
#include<synthesis/ImagerObjects/SynthesisUtilMethods.h>

#include<synthesis/ImagerObjects/SIMapperCollection.h>
#include <msvis/MSVis/ViFrequencySelection.h>


#include <synthesis/TransformMachines/FTMachine.h>
#include <synthesis/TransformMachines/ATerm.h>

namespace casacore{

class MeasurementSet;
template<class T> class ImageInterface;
}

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

  virtual bool selectData(const SynthesisParamsSelect& selpars);
 

  // make all pure-inputs const
  virtual bool selectData(const std::string& msname,
			  const std::string& spw="*",
			  const std::string& freqBeg="",
			  const std::string& freqEnd="",
			  const casacore::MFrequency::Types freqFrame=casacore::MFrequency::LSRK, 
			  const std::string& field="*",
			  const std::string& antenna="",
			  const std::string& timestr="",
			  const std::string& scan="",
			  const std::string& obs="",
			  const std::string& state="",
			  const std::string& uvdist="",
			  const std::string& taql="",
			  const bool usescratch=false, 
			  const bool readonly=false, 
			  const bool incrementModel=false);

  virtual bool defineImage(SynthesisParamsImage& impars, const SynthesisParamsGrid& gridpars);

  //When having a facetted image ...call with (facets > 1)  first and  once only ..
  //Easier to keep track of the imstores that way
  ////CAREFUL: make sure you donot overwrite if you want to predict the model or subtract it to make residual
  virtual bool defineImage(const std::string& imagename, const int nx, const int ny,
			   const casacore::Quantity& cellx, const casacore::Quantity& celly,
			   const std::string& stokes,
			   const casacore::MDirection& phaseCenter, 
			   const int nchan,
			   const casacore::Quantity& freqStart,
			   const casacore::Quantity& freqStep, 
			   const casacore::Vector<casacore::Quantity>& restFreq,
			   const int facets=1,
			   //			   const casacore::Int chanchunks=1,
			   const std::string ftmachine="gridft",
			   const int nTaylorTerms=1,
			   const casacore::Quantity& refFreq = casacore::Quantity(0,"Hz"),
			   const casacore::Projection& projection=casacore::Projection::SIN,
			   const casacore::Quantity& distance=casacore::Quantity(0,"m"),
			   const casacore::MFrequency::Types& freqFrame=casacore::MFrequency::LSRK,
			   const bool trackSource=false, 
			   const casacore::MDirection& trackDir=casacore::MDirection(casacore::Quantity(0.0, "deg"), casacore::Quantity(90.0, "deg")), 
			   const bool overwrite=false,
			   const float padding=1.0, 
			   const bool useAutocorr=false, 
			   const bool useDoublePrec=true, 
			   const int wprojplanes=1, 
			   const std::string convFunc="SF",
			   const std::string startmodel="",
			   // The extra params for WB-AWP
			   const bool aTermOn    = true,
			   const bool psTermOn   = true,
			   const bool mTermOn    = false,
			   const bool wbAWP      = true,
			   const std::string cfCache  = "",
			   const bool usePointing = false,
			   const bool doPBCorr   = true,
			   const bool conjBeams  = true,
			   const float computePAStep=360.0,
			   const float rotatePAStep=5.0
			   );
  //Define image via a predefine SIImageStore object
  virtual bool defineImage(std::shared_ptr<SIImageStore> imstor,
			   const std::string& ftmachine);

  //Define image via a predefine SIImageStore object and ftmachines
  virtual bool defineImage(std::shared_ptr<SIImageStore> ,
                                     const casacore::Record& , const casacore::Record& ){return false;}; /*not implemented here*/

  casacore::Record getcsys() {return itsCsysRec;};
  int updateNchan() {return itsNchan;};

  //casacore::Function to tune the data selection to intersect with image definition chosen
  //This is to optimize the data selection so that unnecessary data is not parsed despite the user
  // deciding to select so.
  // defineimage has to be run first (and thus selectData prior to that) otherwise an exception is thrown
  virtual casacore::Vector<SynthesisParamsSelect> tuneSelectData();

  //Defining componentlist to use while degriding
  //This should be called once...if multiple lists are used..they can be merged in one
  //if sdgrid=true then image plane degridding is done

  virtual void setComponentList(const ComponentList& cl, 
				bool sdgrid=false);
  virtual bool weight(const std::string& type="natural",
	      const std::string& rmode="norm",
	      const casacore::Quantity& noise=casacore::Quantity(0.0, "Jy"), 
	      const double robust=0.0,
	      const casacore::Quantity& fieldofview=casacore::Quantity(0.0, "arcsec"),
	      const int npixels=0, 
	      const bool multiField=false,
	      const bool usecubebriggs=false,
	      const std::string& filtertype=std::string("Gaussian"),
	      const casacore::Quantity& filterbmaj=casacore::Quantity(0.0,"deg"),
	      const casacore::Quantity& filterbmin=casacore::Quantity(0.0,"deg"),
	      const casacore::Quantity& filterbpa=casacore::Quantity(0.0,"deg"), double fracBW=0.0);

  virtual bool weight(const Record&){ return false;}; /*not implemented here */
  //Stores the weight density in an image. Returns the image name 
  std::string getWeightDensity();
  //set the weight density to the visibility iterator
  //the default is to set it from the imagestore griwt() image
  //Otherwise it will use this image passed here; useful for parallelization to
  //share one grid to all children process
  virtual bool setWeightDensity(const std::string& imagename=std::string(""));

  //the following get rid of the mappers in this object
  void resetMappers();

  std::shared_ptr<SIImageStore> imageStore(const int id=0);

  //casacore::Record getMajorCycleControls();
  Record executeMajorCycle(const casacore::Record& controls);

  // make the psf images  i.e grid weight rather than data
  // Returns a record which may contains names of temporary files to be deleted
  casacore::Record makePSF();

  // Calculate apparent sensitivity (for _Visibility_ spectrum)
  //  _Image_ spectral grid TBD
  // Throws an exception because not supported in old VI (see SynthesisImagerVi2)
  virtual casacore::Record apparentSensitivity();

  virtual bool makePB();
  
  virtual void predictModel();
  virtual void makeSdImage(bool dopsf=false);
  ///This should replace makeSDImage and makePSF etc in the long run
  ///But for now you can do the following images i.e string recognized by type
  ///"observed", "model", "corrected", "psf", "residual", "singledish-observed", 
  ///"singledish", "coverage", "holography", "holography-observed"
  ///For holography the FTmachine should be SDGrid and the baselines
  //selected should be those that are pointed up with the antenna which is rastering.
  virtual void makeImage(std::string type, const std::string& imagename, const std::string& complexImage=std::string(""), const int whichModel=0);

  /* Access method to the Loop Controller held in this class */
  //SIIterBot& getLoopControls();

  virtual void dryGridding(const casacore::Vector<std::string>& cfList);
  virtual void fillCFCache(const casacore::Vector<std::string>& cfList, const std::string& ftmName, const std::string& cfcPath,
			   const bool& psTermOn, const bool& aTermOn, const bool& conjBeams); 
  virtual void reloadCFCache();

  static std::string doubleToString(const double& df);
 
  const SynthesisParamsGrid& getSynthesisParamsGrid() {return gridpars_p;};
  const SynthesisParamsImage& getSynthesisParamsImage() {return impars_p;};
  ///This will set the movingSource_p
  void setMovingSource(const std::string& movsource);
  ///return an estimate of memory it is going to use in kB
  virtual long estimateRAM();
  ///set and get if using cube gridding
  virtual void setCubeGridding(const bool val){doingCubeGridding_p=val;};
  virtual bool getCubeGridding(){return doingCubeGridding_p;};
  //this set the normalizer info record so as we can construct
  //a SynthesisNormalizer in C++ rather than run it from python
  void normalizerinfo(const casacore::Record& normpars);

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
  void createFTMachine(std::shared_ptr<FTMachine>& theFT,
		       std::shared_ptr<FTMachine>& theIFT,
		       const std::string& ftname,
		       const unsigned int nTaylorTerms=1, 
		       const std::string mType="default",
		       const int facets=1,
		       //------------------------------
		       const int wprojplane=1,
		       const float padding=1.0,
		       const bool useAutocorr=false,
		       const bool useDoublePrec=true,
		       const std::string gridFunction=std::string("SF"),
		       //------------------------------
		       const bool aTermOn    = true,
		       const bool psTermOn   = true,
		       const bool mTermOn    = false,
		       const bool wbAWP      = true,
		       const std::string cfCache  = "",
		       const bool usePointing = false,
		       const bool doPBCorr   = true,
		       const bool conjBeams  = true,
		       const float computePAStep   = 360.0,
		       const float rotatePAStep    = 5.0,
		       const std::string interpolation = std::string("linear"),
		       const bool freqFrameValid = true,
		       const int cache=1000000000,
		       const int tile=16,
		       const std::string stokes="I",
		       const std::string imageNamePrefix="");

  void createMosFTMachine(std::shared_ptr<FTMachine>& theFT,
                          std::shared_ptr<FTMachine>&  theIFT,
                          const float  padding,
                          const bool useAutoCorr,
                          const bool useDoublePrec,
                          const float rotatePAStep,
                          const std::string Stokes="I",
						  const bool doConjConvFunc=false
 						);

  // Choose between different types of ImageStore types:
  // single term, multiterm, faceted
  std::shared_ptr<SIImageStore> createIMStore(std::string imageName,
    casacore::CoordinateSystem& cSys,
    casacore::IPosition imShape,
    const bool overwrite,
    casacore::MSColumns& msc,
    std::string mappertype="default",
    unsigned int ntaylorterms=1,
    casacore::Quantity distance=casacore::Quantity(0.0, "m"),
    const TcleanProcessingInfo &procInfo = TcleanProcessingInfo(),
    unsigned int facets=1,
    bool useweightimage=false,
    const casacore::Vector<std::string> & startmodel =
      casacore::Vector<std::string>(0),
    const bool makeSingleDishStore=false
  );

  // Choose between different types of Mappers (single term, multiterm, imagemosaic, faceted)
  std::shared_ptr<SIMapper> createSIMapper(std::string mappertype,
					  std::shared_ptr<SIImageStore> imagestore, //// make this inside !!!!!
				      std::shared_ptr<FTMachine> ftmachine,
				      std::shared_ptr<FTMachine> iftmachine,
				      unsigned int ntaylorterms=1);

  casacore::Block<std::shared_ptr<SIImageStore> > createFacetImageStoreList(
							     std::shared_ptr<SIImageStore> imagestore,
							     int facets);
  // void setPsfFromOneFacet();
  casacore::Block<std::shared_ptr<SIImageStore> > createChanChunkImageStoreList(
							     std::shared_ptr<SIImageStore> imagestore,
							     int chanchunks);

  bool toUseWeightImage(std::shared_ptr<FTMachine>& ftm, std::string mappertype);

  virtual void createVisSet(const bool writeaccess=false);
  
  void createAWPFTMachine(std::shared_ptr<FTMachine>& theFT, std::shared_ptr<FTMachine>& theIFT,
			  const std::string& ftmName,
			  const int facets,          
			  //----------------------------
			  const int wprojPlane,     
			  const float padding,      
			  const bool useAutocorr,   
			  const bool useDoublePrec, 
			  const std::string gridFunction,
			  //---------------------------
			  const bool aTermOn,      
			  const bool psTermOn,     
			  const bool mTermOn,      
			  const bool wbAWP,        
			  const std::string cfCache,
			  const bool usePointing,   
			  const bool doPBCorr,     
			  const bool conjBeams,    
			  const float computePAStep,
			  const float rotatePAStep, 
			  const int cache,          
			  const int tile,
			  const std::string imageNamePrefix="");
  ATerm* createTelescopeATerm(const casacore::MeasurementSet& ms, const bool& isATermOn);

  // Get VP record
  void getVPRecord(casacore::Record &rec, PBMath::CommonPB &kpb, std::string telescop);

  // Do the major cycle
  virtual void runMajorCycle(const bool dopsf=false, const bool savemodel=false);
  // Do the major cycle for cubes
  virtual void runMajorCycleCube(const bool dopsf=false, const casacore::Record lala=casacore::Record()){(void)dopsf; (void)lala;throw(AipsError("Not implemented"));};
  // Version of major cycle code with mappers in a loop outside vi/vb.
  virtual void runMajorCycle2(const bool dopsf=false, const bool savemodel=false);
  virtual bool runCubePSFGridding(){throw(AipsError("Not implemented"));};
  
  virtual bool runCubeResidualGridding(bool savemodel=false){(void)savemodel; throw(AipsError("Not implemented"));};

  /////This function should be called at every define image
  /////It associated the ftmachine with a given field
  ////For facetted image distinct  ft machines will associated with each facets and 
  //// Only one facetted image allowed
  //  void appendToMapperList(casacore::String imagename, casacore::CoordinateSystem& csys, casacore::String ftmachine,
  //		  	  casacore::Quantity distance=casacore::Quantity(0.0, "m"), casacore::Int facets=1, const casacore::Bool overwrite=false);
  void appendToMapperList(std::string imagename,
			  casacore::CoordinateSystem& csys, 
			  casacore::IPosition imshape,
			  std::shared_ptr<FTMachine>& ftm,
			  std::shared_ptr<FTMachine>& iftm,
		  	  casacore::Quantity distance=casacore::Quantity(0.0, "m"), 
			  int facets=1, 
			  int chanchunks=1,
			  const bool overwrite=false,
			  std::string mappertype=std::string("default"),
			  float padding=1.0,
			  unsigned int ntaylorterms=1,
			  const casacore::Vector<std::string> &startmodel=casacore::Vector<std::string>(0));

  virtual void unlockMSs();

  bool makePBImage(const std::string& telescopeName,
		   bool useSymmetricBeam, double diam);
  bool makePBImage(const std::string telescop);
  virtual bool makePrimaryBeam(PBMath& pbMath);

  ///is any of the images defined spectral cube
  virtual bool isSpectralCube();

  /////////////// Member Objects

  SIMapperCollection itsMappers;
  ///if facetting this storage will keep the unsliced version 
  std::shared_ptr<SIImageStore> unFacettedImStore_p;
  std::shared_ptr<SIImageStore> unChanChunkedImStore_p;

  bool itsDataLoopPerMapper;

  casacore::CoordinateSystem itsMaxCoordSys;
  casacore::IPosition itsMaxShape;
  casacore::Record itsCsysRec;
  int itsNchan;

  std::string itsVpTable;
  bool itsMakeVP;

  /////////////// All input parameters

  // casacore::Data Selection
  casacore::Vector<SynthesisParamsSelect> dataSel_p;
  // Image Definition
  // Imaging/Gridding

  ///Vi2 stuff
  casacore::Block<const casacore::MeasurementSet *> mss_p;
  //vi::FrequencySelections fselections_p;
  //std::shared_ptr<vi::VisibilityIterator2>  vi_p;

  // Other Options
  ////////////////////////////////////Till VisibilityIterator2 works as advertised
  bool useViVb2_p;
  casacore::Block<casacore::MeasurementSet> mss4vi_p;
  VisibilityIterator* wvi_p;
  ROVisibilityIterator* rvi_p;
  casacore::Block<casacore::Vector<int> > blockNChan_p;
  casacore::Block<casacore::Vector<int> > blockStart_p;
  casacore::Block<casacore::Vector<int> > blockStep_p;
  casacore::Block<casacore::Vector<int> > blockSpw_p;
  casacore::Matrix<double> mssFreqSel_p;
  //the 'channel flags' to handle various channel selections in the spw parameter
  casacore::Cube<int > chanSel_p;

  /////////////////////////////////////////////////////////////////////////////////
  bool writeAccess_p;
  casacore::MPosition mLocation_p;
  casacore::MDirection phaseCenter_p;
  int facetsStore_p,chanChunksStore_p;
  VisImagingWeight imwgt_p;
  bool imageDefined_p;
  bool useScratch_p,readOnly_p;
  //
  //  casacore::Bool freqFrameValid_p;

  FTMachine::Type datacol_p;

  int nMajorCycles;

  SynthesisParamsGrid gridpars_p;
  SynthesisParamsImage impars_p;
  std::string movingSource_p;
  bool doingCubeGridding_p;
  
  casacore::Record normpars_p;
  casacore::CoordinateSystem csys_p;
  std::vector<std::string> tempFileNames_p;

};


} //# NAMESPACE CASA - END

#endif
