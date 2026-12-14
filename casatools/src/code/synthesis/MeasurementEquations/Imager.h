#include <memory>
//# Imager.h: Imager functionality sits here; 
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

#ifndef SYNTHESIS_IMAGER_H
#define SYNTHESIS_IMAGER_H

#include <string>

#include <casacore/casa/aips.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <components/ComponentModels/ConstantSpectrum.h>

#include <casacore/measures/Measures/MDirection.h>
#include <components/ComponentModels/FluxStandard.h>
//#include <measures/Measures/MDirection.h
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/measures/Measures/MRadialVelocity.h>

#include <synthesis/TransformMachines/FTMachine.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>

#include <synthesis/MeasurementComponents/CleanImageSkyModel.h>
#include <synthesis/TransformMachines/EVLAAperture.h>
#include <synthesis/TransformMachines/BeamSquint.h>
#include <synthesis/MeasurementComponents/WFCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/ClarkCleanImageSkyModel.h>
#include <synthesis/MeasurementEquations/SkyEquation.h>
#include <synthesis/TransformMachines/ATerm.h>
#include <graphics/GenericPlotter/SimplePlotter.h>


namespace casacore{

class MSHistoryHandler;
class MeasurementSet;
class MDirection;
class MFrequency;
class File;
template<class T> class ImageInterface;
}

namespace casa { //# NAMESPACE CASA - BEGIN

// Forward declarations
class VisSet;
class VisImagingWeight_p;
class PBMath;
class VPSkyJones;
class EPJones;
// <summary> Class that contains functions needed for imager </summary>


class Imager 
{
 public:
  // Default constructor

  Imager();

  Imager(casacore::MeasurementSet& ms, bool compress=false, bool useModel=false);
  Imager(casacore::MeasurementSet& ms, bool compress=false);

  // Copy constructor and assignment operator
  Imager(const Imager&);
  Imager& operator=(const Imager&);

  // Destructor
  virtual ~Imager();
  
  // open all the subtables as userNoReadLock
  virtual bool openSubTables();


  // Lock the ms and its subtables
  virtual bool lock();

  // Unlock the ms and its subtables
  virtual bool unlock();


  // Utility function to do channel selection

  bool selectDataChannel(casacore::Vector<int>& spectralwindowids, 
				 std::string& dataMode,
				 casacore::Vector<int>& dataNchan, 
				 casacore::Vector<int>& dataStart, casacore::Vector<int>& dataStep,
				 casacore::MRadialVelocity& mDataStart, 
				 casacore::MRadialVelocity& mDataStep);
  //Utility function to check coordinate match with existing image

  virtual bool checkCoord(const casacore::CoordinateSystem& coordsys, 
			  const std::string& imageName);

  virtual void setImageParam(int& nx, int& ny, int& npol, int& nchan); 

  //VisSet and resort 
  virtual void makeVisSet(casacore::MeasurementSet& ms, 
			  bool compress=false, bool mosaicOrder=false);
  //Just to create the SORTED_TABLE if one can
  //virtual void makeVisSet(casacore::MeasurementSet& ms, 
  //			  casacore::Bool compress=false, casacore::Bool mosaicOrder=false);

  virtual void writeHistory(casacore::LogIO& os);

  virtual void writeCommand(casacore::LogIO& os);

  //make an empty image
  bool makeEmptyImage(casacore::CoordinateSystem& imageCoord, std::string& name, int fieldID=0);

  //Functions to make Primary beams 
  bool makePBImage(casacore::ImageInterface<float>& pbImage, 
		   bool useSymmetricBeam=true);
  bool makePBImage(const casacore::CoordinateSystem& imageCoord, 
		   const std::string& telescopeName, const std::string& diskPBName,
		   bool useSymmetricBeam=true, double dishdiam=-1.0);
  
  bool makePBImage(const casacore::CoordinateSystem& imageCoord, 
		   const casacore::Table& vpTable, const std::string& diskPBName);
  
  bool makePBImage(const casacore::Table& vpTable, casacore::ImageInterface<float>& pbImage);
  
  bool makePBImage(const casacore::CoordinateSystem& imageCoord, PBMath& pbMath, const std::string& diskPBName);
  
  bool makePBImage(PBMath& pbMath, casacore::ImageInterface<float>& pbImage);
  
  void setObsInfo(casacore::ObsInfo& obsinfo);
  casacore::ObsInfo& latestObsInfo();
// Close the current ms, and replace it with the supplied ms.
  // Optionally compress the attached calibration data
  // columns if they are created here.
  bool open(casacore::MeasurementSet &thems, bool compress=false, bool useModel=false);
  
  // Flush the ms to disk and detach from the ms file. All function
  // calls after this will be a no-op.
  bool close();
  
  // Return the name of the MeasurementSet
  std::string name() const;
  
  // The following setup methods define the state of the imager.
  // <group>
  // Set image construction parameters
  virtual bool setimage(const int nx, const int ny,
		const casacore::Quantity& cellx, const casacore::Quantity& celly,
		const std::string& stokes,
                bool doShift,
		const casacore::MDirection& phaseCenter, 
                const casacore::Quantity& shiftx, const casacore::Quantity& shifty,
		const std::string& mode, const int nchan,
                const int start, const int step,
		const casacore::MRadialVelocity& mStart, const casacore::MRadialVelocity& mStep,
		const casacore::Vector<int>& spectralwindowids, const int fieldid,
		const int facets, const casacore::Quantity& distance);

  virtual bool defineImage(const int nx, const int ny,
			   const casacore::Quantity& cellx, const casacore::Quantity& celly,
			   const std::string& stokes,
			   const casacore::MDirection& phaseCenter, 
			   const int fieldid,
			   const std::string& mode, const int nchan,
			   const int start, const int step,
			   const casacore::MFrequency& mFreqStart,
			   const casacore::MRadialVelocity& mStart, 
			   const casacore::Quantity& qStep,
			   const casacore::Vector<int>& spectralwindowids, 
			   const int facets=1, 
			   const casacore::Quantity& restFreq=casacore::Quantity(0,"Hz"),
                           const casacore::MFrequency::Types& mFreqFrame=casacore::MFrequency::LSRK,
			   const casacore::Quantity& distance=casacore::Quantity(0,"m"),
			   const bool trackSource=false, const casacore::MDirection& 
			   trackDir=casacore::MDirection(casacore::Quantity(0.0, "deg"), 
					       casacore::Quantity(90.0, "deg")),
				 const std::string& projection=std::string("SIN"));
  // Set the data selection parameters
 
  // The parameters useModelcol and readonly is dummy here
  //as they are useful for the ImagerMultiMS version only
  virtual  bool setDataPerMS(const std::string& msname, const std::string& mode,
			     const casacore::Vector<int>& nchan, 
			     const casacore::Vector<int>& start,
			     const casacore::Vector<int>& step,
			     const casacore::Vector<int>& spectralwindowids,
			     const casacore::Vector<int>& fieldid,
			     const std::string& msSelect="",
                             const std::string& timerng="",
			     const std::string& fieldnames="",
			     const casacore::Vector<int>& antIndex=casacore::Vector<int>(),
			     const std::string& antnames="",
			     const std::string& spwstring="",
			     const std::string& uvdist="",
                             const std::string& scan="",
                             const std::string& intent="",
                             const std::string& obs="",
                             const bool useModelCol=false,
			     const bool readonly=false);

  // Select some data.
  // Sets nullSelect_p and returns !nullSelect_p.
  // be_calm: lowers the logging level of some messages if true.
  bool setdata(const std::string& mode, const casacore::Vector<int>& nchan,
	       const casacore::Vector<int>& start,
	       const casacore::Vector<int>& step, const casacore::MRadialVelocity& mStart,
	       const casacore::MRadialVelocity& mStep,
	       const casacore::Vector<int>& spectralwindowids,
	       const casacore::Vector<int>& fieldid,
	       const std::string& msSelect="",
	       const std::string& timerng="",
	       const std::string& fieldnames="",
	       const casacore::Vector<int>& antIndex=casacore::Vector<int>(),
	       const std::string& antnames="",
	       const std::string& spwstring="",
	       const std::string& uvdist="",
               const std::string& scan="",
               const std::string& intent="",
               const std::string& obs="",
               const bool usemodelCol=false,
               const bool be_calm=false);
  
  // Set the processing options
  bool setoptions(const std::string& ftmachine, const long cache, const int tile,
		  const std::string& gridfunction, const casacore::MPosition& mLocation,
                  const float padding,
		  const int wprojplanes=-1,
		  const std::string& epJTableName="",
		  const bool applyPointingOffsets=true,
		  const bool doPointingCorrection=true,
		  const std::string& cfCacheDirName="",
		  const float& rotpastep=5.0,
		  const float& computepastep=360.0,
		  const float& pbLimit=5.0e-2,
		  const std::string& freqinterpmethod="linear",
		  const int imageTileSizeInPix=0,
		  const bool singleprecisiononly=false,
		  const int numthreads=-1,
		  const bool psTermOn=true,
		  const bool aTermOn=true,
		  const bool mTermOn=false,
		  const bool wbAWP=false,
		  const bool conjBeams=true);

  // Set the single dish processing options
  bool setsdoptions(const float scale, const float weight, 
                   const int convsupport=-1, std::string pointingColToUse="DIRECTION",
                   const casacore::Quantity truncate=casacore::Quantity(),
                   const casacore::Quantity gwidth=casacore::Quantity(),
                   const casacore::Quantity jwidth=casacore::Quantity(),
                   const float minweight=0.,
                   const bool clipminmax=false,
                   const bool enablecache=false,
                   const std::string & convertfirst="NEVER");

  // Set the voltage pattern
  bool setvp(const bool dovp,
	     const bool defaultVP,
	     const std::string& vpTable,
	     const bool doSquint,
	     const casacore::Quantity &parAngleInc,
	     const casacore::Quantity &skyPosThreshold,
	     std::string defaultTel="",
             const bool verbose=true);

  // Set the scales to be searched in Multi Scale clean
  bool setscales(const std::string& scaleMethod,          // "nscales"  or  "uservector"
		 const int inscales,
		 const casacore::Vector<float>& userScaleSizes);
  // set bias
  bool setSmallScaleBias(const float inbias);

  // Set the number of taylor series terms in the expansion of the
  // image as a function of frequency.
  bool settaylorterms(const int intaylor, 
		      const double inreffreq);

  // </group>
  
  // Advise on suitable values
  bool advise(const bool takeAdvice, const float amplitudeloss,
              const casacore::Quantity& fieldOfView,
	      casacore::Quantity& cell, int& npixels, int& facets,
	      casacore::MDirection& phaseCenter);

  // Output a summary of the state of the object
  bool summary();
  
  // Return the state of the object as a string
  std::string state();
  
  // Return the # of visibilities accessible to *rvi, optionally excluding
  // flagged ones (if unflagged_only is true) and/or ones without imaging
  // weights (if must_have_imwt is true).
  unsigned int count_visibilities(ROVisibilityIterator *rvi,
                          const bool unflagged_only, const bool must_have_imwt);

  // Return the image coordinates
  bool imagecoordinates(casacore::CoordinateSystem& coordInfo, const bool verbose=true);
  // new version
  bool imagecoordinates2(casacore::CoordinateSystem& coordInfo, const bool verbose=true);

  // Return the image shape
  casacore::IPosition imageshape() const;

  // Weight the MeasurementSet
  //For some time of weighting briggs/uniform ...one can do it on a per field basis to calculate 
  //weight density distribution. If that is what is wanted multiField should be set to true
  //multifield is inoperative for natural, radial weighting
  bool weight(const std::string& algorithm, const std::string& rmode,
	      const casacore::Quantity& noise, const double robust,
              const casacore::Quantity& fieldofview, const int npixels, const bool multiField=false);
  
  // Filter the MeasurementSet
  bool filter(const std::string& type, const casacore::Quantity& bmaj, const casacore::Quantity& bmin,
	      const casacore::Quantity& bpa);
  
  // Apply a uvrange
  bool uvrange(const double& uvmin, const double& uvmax);
  
  // Sensitivity
  bool sensitivity(casacore::Quantity& pointsourcesens, double& relativesens, double& sumwt,
		   double& effectiveBandwidth, double& effectiveIntegration, int& mBaselines,
		   casacore::Matrix<int>& mssChanSel,
		   casacore::Vector<casacore::Vector<int> >& nData,
		   casacore::Vector<casacore::Vector<double> >& sumwtChan,
		   casacore::Vector<casacore::Vector<double> >& sumwtsqChan,
		   casacore::Vector<casacore::Vector<double> >& sumInverseVarianceChan);
  
  // Apparent sensitivity calculator 
  //   Accounts for gridding weights and assumes casacore::MS weights have correct units
  bool apparentSensitivity(double& effSensitivity,
			   double& relToNat);

  // Make plain image + keep the complex image as well if complexImageName != "".
  bool makeimage(const std::string& type, const std::string& imageName,
                 const std::string& complexImageName="", const bool verbose=true);
  
  // Fill in a region of a mask
  bool boxmask(const std::string& mask, const casacore::Vector<int>& blc,
	       const casacore::Vector<int>& trc,const float value);

  //Make a region either from record or array of blc trc 
  //(casacore::Matrix(nboxes,4)) into a mask image
  //value is the value of the mask pixels
  //circular masks has form casacore::Matrix(ncircles,3)
  //where the 3 values on a row are radius, x, y pixel values 
  bool regionmask(const std::string& maskimage, casacore::Record* imageRegRec,
		  casacore::Matrix<casacore::Quantity>& blctrcs, casacore::Matrix<float>& circles, 
		  const float& value=1.0);

  static bool regionToImageMask(const std::string& maskimage, casacore::Record* imageRegRec,
				casacore::Matrix<casacore::Quantity>& blctrcs, 
				casacore::Matrix<float>& circles, 
				const float& value=1.0);
  // Clip on casacore::Stokes I
  bool clipimage(const std::string& image, const casacore::Quantity& threshold);

  // Make a mask image
  static bool mask(const std::string& mask, const std::string& imageName,
                   const casacore::Quantity& threshold);
  
  // Restore
  bool restore(const casacore::Vector<std::string>& model, const std::string& complist,
	       const casacore::Vector<std::string>& image, const casacore::Vector<std::string>& residual);

  // similar to restore except this is to be called if you fiddle with the model and complist
  // outside of this object (say you clip stuff etc) ...keep the sm_p and se_p state but just calculate new residuals and 
  // restored images. Will throw an exception is se_p or sm_p is not valid (i.e you should have used clean, mem etc before hand).
  bool updateresidual(const casacore::Vector<std::string>& model, const std::string& complist,
	       const casacore::Vector<std::string>& image, const casacore::Vector<std::string>& residual);

  // Setbeam
  bool setbeam(const casacore::ImageBeamSet& beam);

  // Residual
  bool residual(const casacore::Vector<std::string>& model, const std::string& complist,
	       const casacore::Vector<std::string>& image);

  // Approximate PSF
  bool approximatepsf(const std::string& psf);

  // Smooth
  bool smooth(const casacore::Vector<std::string>& model,
	      const casacore::Vector<std::string>& image, bool usefit,
	      casacore::ImageBeamSet& mbeam,
	      bool normalizeVolume);

  // Clean algorithm
  casacore::Record clean(const std::string& algorithm,
	     const int niter, 
	     const float gain, 
	     const casacore::Quantity& threshold, 
	     const bool displayProgress, 
	     const casacore::Vector<std::string>& model, const casacore::Vector<bool>& fixed,
	     const std::string& complist,
	     const casacore::Vector<std::string>& mask,
	     const casacore::Vector<std::string>& restored,
	     const casacore::Vector<std::string>& residual,
	     const casacore::Vector<std::string>& psf=casacore::Vector<std::string>(0),
             const bool firstrun=true);

  casacore::Record iClean(const std::string& algorithm,
	      const int niter, 
	      const double gain,
	      //const casacore::String& threshold, 
	      const casacore::Quantity& threshold,
	      const bool displayprogress,
	      const casacore::Vector<std::string>& model,
	      const casacore::Vector<bool>& keepfixed, const std::string& complist,
	      const casacore::Vector<std::string>& mask,
	      const casacore::Vector<std::string>& image,
	      const casacore::Vector<std::string>& residual,
	      const casacore::Vector<std::string>& psfnames,
	      const bool interactive, const int npercycle,
	      const std::string& masktemplate);
  
  // MEM algorithm
  bool mem(const std::string& algorithm,
	   const int niter, const casacore::Quantity& sigma, 
	   const casacore::Quantity& targetflux,
	   const bool constrainflux,
	   const bool displayProgress, 
	   const casacore::Vector<std::string>& model, const casacore::Vector<bool>& fixed,
	   const std::string& complist,
	   const casacore::Vector<std::string>& prior,
	   const casacore::Vector<std::string>& mask,
	   const casacore::Vector<std::string>& restored,
	   const casacore::Vector<std::string>& residual);
  
  // NNLS algorithm
  bool nnls(const std::string& algorithm, const int niter, const float tolerance,
	    const casacore::Vector<std::string>& model, const casacore::Vector<bool>& fixed,
	    const std::string& complist,
	    const casacore::Vector<std::string>& fluxMask, const casacore::Vector<std::string>& dataMask,
	    const casacore::Vector<std::string>& restored,
	    const casacore::Vector<std::string>& residual);

  // Multi-field control parameters
  //flat noise is the parameter that control the search of clean components
  //in a flat noise image or an optimum beam^2 image
  bool setmfcontrol(const float cyclefactor,
		    const float cyclespeedup,
		    const float cyclemaxpsffraction,
		    const int stoplargenegatives, 
		    const int stoppointmode,
		    const std::string& scaleType,
		    const float  minPB,
		    const float constPB,
		    const casacore::Vector<std::string>& fluxscale,
		    const bool flatnoise=true);
  
  // Feathering algorithm
  bool feather(const std::string& image,
	       const std::string& highres,
	       const std::string& lowres,
	       const std::string& lowpsf, const float dishDiam=-1.0, const bool lowPassFilterSD=false);
  
  // Apply or correct for Primary Beam or Voltage Pattern
  bool pb(const std::string& inimage,
	  const std::string& outimage,
	  const std::string& incomps,
	  const std::string& outcomps,
	  const std::string& operation,
	  const casacore::MDirection& pointngCenter,
	  const casacore::Quantity& pa,
	  const std::string& pborvp);

  // Make a linear mosaic of several images
  bool linearmosaic(const std::string& mosaic,
		    const std::string& fluxscale,
		    const std::string& sensitivity,
		    const casacore::Vector<std::string>& images,
		    const casacore::Vector<int>& fieldids);
  
  // Fourier transform the model and componentlist.
  // Returns its nominal success value.
  ///For moving time variable phasecenters in field table
  //phasecentertime is usually the time in the data unless 
  //you want to use a specific time which you can set here 
  bool ft(const casacore::Vector<std::string>& model, const std::string& complist,
		    bool incremental=false, const double phasecenterTime=-1.0);

  // Compute the model visibility using specified source flux densities
  bool setjy(const int fieldid, const int spectralwindowid,
	     const casacore::Vector<double>& fluxDensity, const std::string& standard);
  bool setjy(const casacore::Vector<int>& fieldid, const casacore::Vector<int>& spectralwindowid, 
	     const std::string& fieldnames, const std::string& spwstring,
	     const casacore::Vector<double>& fluxDensity, const std::string& standard);
  
  //Setjy with model image. If chanDep=true then the scaling is calculated on a 
  //per channel basis for the model image...otherwise the whole spw gets the
  //same flux density.
  //casacore::Bool setjy(const casacore::Vector<casacore::Int>& fieldid, 
  casacore::Record setjy(const casacore::Vector<int>& fieldid, 
	     const casacore::Vector<int>& spectralwindowid, 
	     const std::string& fieldnames, const std::string& spwstring,
	     const std::string& model,
	     const casacore::Vector<double>& fluxDensity, const std::string& standard,
	     const bool chanDep=false, //const casacore::Double spix=0.0,
             const casacore::Vector<double>& spix=casacore::Vector<double>(),
             const casacore::MFrequency& reffreq=casacore::MFrequency(casacore::Quantity(1.0, "GHz"),
                                                  casacore::MFrequency::LSRK),
             const casacore::Vector<double>& pipars=casacore::Vector<double>(),
             const casacore::Vector<double>& papars=casacore::Vector<double>(),
             const double& rotMeas=0.0, 
             const std::string& timerange="", const std::string& scanstr="",
             const std::string& intentstr="", const std::string& obsidstr="",
             const std::string& interpolation="nearest");

  // Make an empty image
  bool make(const std::string& model);

  // make a model from a SD image. 
  // This model then can be used as initial clean model to include the 
  // shorter spacing.
  bool makemodelfromsd(const std::string& sdImage, const std::string& modelimage,
		       const std::string& lowPSF,
		       std::string& maskImage);

  // Write a component list to disk, starting with prefix, using a setjy
  // standard, and return the name of the list.
  std::string make_comp(const std::string& objName, const std::string& standard,
		   const casacore::MEpoch& mtime, const casacore::Vector<casacore::MFrequency>& freqv,
		   const std::string& prefix);

  // Clone an image
  static bool clone(const std::string& imageName, const std::string& newImageName);
  
  // Fit the psf
  bool fitpsf(const std::string& psf, casacore::ImageBeamSet& mbeam);

  // Correct the visibility data (OBSERVED->CORRECTED)
  bool correct(const bool doparallactic, const casacore::Quantity& t);

  // Plot the uv plane
  bool plotuv(const bool rotate);

  // Plot the visibilities
  bool plotvis(const std::string& type, const int increment);

  // Plot the weights
  bool plotweights(const bool gridded, const int increment);

  // Plot a summary
  bool plotsummary();

  // Clip visibilities
  bool clipvis(const casacore::Quantity& threshold);


  //Check if can proceed with this object
  bool valid() const;


  //Interactive mask drawing
  //forceReload..forces the viewer to dump previous image that is being displayed
  int interactivemask(const std::string& imagename, const std::string& maskname,
		      int& niter, int& ncycles, std::string& threshold, const bool forceReload=false);


  //helper function to copy a mask from one image to another

  static bool copyMask(casacore::ImageInterface<float>& out, const casacore::ImageInterface<float>& in, std::string maskname="mask0", bool setdefault=true);


  // Supports the "[] or -1 => everything" convention using the rule:
  // If v is empty or only has 1 element, and it is < 0, 
  //     replace v with 0, 1, ..., nelem - 1.
  // Returns whether or not it modified v.
  //   If so, v is modified in place.
  static bool expand_blank_sel(casacore::Vector<int>& v, const unsigned int nelem);  

  //spectral gridding calculation for output images (use SubMS::calcChanFreqs)
  bool calcImFreqs(casacore::Vector<double>& imfreqs, casacore::Vector<double>& imfreqres,
                   const casacore::MFrequency::Types& oldRefFrame,
                   const casacore::MEpoch& obsEpoch, const casacore::MPosition& obsPosition,
                   const double& restFreq);

  // Advise the chanselection needed for the frequency range or
  // give the frequency range for a give spwselection  if getFreqRange==true
  // if the parameter msname is used then the MSs associated associated with
  // this object (that have been either 'open'ed or 'selectvis'ed) are ignored
  // In this mode it is a helper function to the general world ...no need to
  // open or selectvis. You need to specify the field_id for which this calculation is 
  // being done for in the helper mode. 
  // If you have already set casacore::MS's and selected data and msname="" then 
  // the calulation is done for the field(s) selected in selectvis.
  // getFreqRange=true then the freqrange in the frame and spwselection  you choose is 
  // returned in freqStart and freqEnd (in the case of msname="" then it is for the fields 
  //and spw you have chosen in selectvis). 
  bool adviseChanSelex(double& freqStart, double& freqEnd, 
		       const double& freqStep,  const casacore::MFrequency::Types& freqframe,
		       casacore::Vector< casacore::Vector<int> >& spw, casacore::Vector< casacore::Vector<int> >& start,
		       casacore::Vector< casacore::Vector<int> >& nchan, const std::string& msname="",
		       const int fieldid=0, const bool getFreqRange=false, 
		       const std::string spwselection="");


  //These are utility functions when weights from different imager instances 
  //need to reconciled in parallel gridding by different instances of imagers 
  //for example.
  // when type is "imaging"
  // getweightGrid will get the weight density for uniform style imaging weight
  // the casacore::Block elements are for different fields if independent field weighting 
  // was done.
  // when type is "ftweight"..then a casacore::Vector of string is expected in weightimage 
  // which is of the same length as the number of models put in clean etc 

  bool getWeightGrid(casacore::Block<casacore::Matrix<float> >&weightgrid, const std::string& type, const casacore::Vector<std::string>& weightImagenames=casacore::Vector<std::string>());
  bool setWeightGrid(const casacore::Block<casacore::Matrix<float> >& weightgrid, const std::string& type);
  std::string dQuantitytoString(const casacore::Quantity& dq);

  // Automatic evaluation of map extent for given visibility.
  //
  //
  // @param[in] referenceFrame reference direction frame
  // @param[in] movingSource name of moving source
  // @param[in] pointingColumn pointing column to use
  // @param[out] center center of the map
  // @param[out] blc bottom left corner of the map
  // @param[out] trc top right corner of the map
  // @param[out] extent map extent
  //
  // @return
  virtual bool mapExtent(const std::string &referenceFrame, const std::string &movingSource,
          const std::string &pointingColumn, casacore::Vector<double> &center, casacore::Vector<double> &blc,
          casacore::Vector<double> &trc, casacore::Vector<double> &extent);

  // Caluculate sampling interval of Raster map
  //
  //
  // @param[in] referenceFrame reference direction frame
  // @param[in] movingSource name of moving source
  // @param[in] pointingColumn pointing column to use
  // @param[in] antenna antenna selection string, e.g., '0&&&'
  // @param[out] sampling the sampling interval in scan direction and orthogonal direction
  // @param[out] positionAngle position angle of scan
  //
  // @return
  virtual bool pointingSampling(const std::string &referenceFrame, const std::string &movingSource,
          const std::string &pointingColumn, const std::string &antenna,
	  casacore::Quantum<casacore::Vector<double>> &sampling, casacore::Quantity &positionAngle);

  //Helper function to transfer history table to a logger holder
  //which can be stored in images
  static void transferHistory(casacore::LoggerHolder& imageLog, casacore::MSHistoryColumns& msHis);

protected:

  std::shared_ptr<casacore::MeasurementSet> ms_p;
  std::shared_ptr<casacore::MSHistoryHandler> hist_p;
  casacore::Table antab_p;
  casacore::Table datadesctab_p;
  casacore::Table feedtab_p;
  casacore::Table fieldtab_p;
  casacore::Table obstab_p;
  casacore::Table pointingtab_p;
  casacore::Table poltab_p;
  casacore::Table proctab_p;
  casacore::Table spwtab_p;
  casacore::Table statetab_p;
  casacore::Table dopplertab_p;
  casacore::Table flagcmdtab_p;
  casacore::Table freqoffsettab_p;
  casacore::Table historytab_p;
  casacore::Table sourcetab_p;
  casacore::Table syscaltab_p;
  casacore::Table weathertab_p;
  int lockCounter_p;
  int nx_p, ny_p, npol_p, nchan_p;
  casacore::ObsInfo latestObsInfo_p;
  //What should be the tile volume on disk
  int imageTileVol_p;



  std::string msname_p;
  std::shared_ptr<casacore::MeasurementSet> mssel_p;
  VisSet *vs_p;
  ROVisibilityIterator* rvi_p;
  VisibilityIterator* wvi_p;
  FTMachine *ft_p;
  ComponentFTMachine *cft_p;
  SkyEquation* se_p;
  CleanImageSkyModel* sm_p;
  VPSkyJones* vp_p;
  VPSkyJones* gvp_p;

  bool setimaged_p, nullSelect_p;
  bool redoSkyModel_p;   // if clean is run multiply ..use this to check
                         // if setimage was changed hence redo the skyModel.
  float rotPAStep_p, computePAStep_p, pbLimit_p;
  int facets_p;
  int wprojPlanes_p;
  casacore::Quantity mcellx_p, mcelly_p;
  std::string stokes_p;
  std::string dataMode_p;
  std::string imageMode_p;           // channel, (optical)velocity, mfs, or frequency
  casacore::Vector<int> dataNchan_p;
  int imageNchan_p;
  casacore::Vector<int> dataStart_p, dataStep_p;
  int imageStart_p, imageStep_p;
  casacore::MRadialVelocity mDataStart_p, mImageStart_p;
  casacore::MRadialVelocity mDataStep_p,  mImageStep_p;
  casacore::MFrequency mfImageStart_p, mfImageStep_p;
  casacore::MFrequency::Types freqFrame_p;
  casacore::MDirection phaseCenter_p;
  casacore::Quantity restFreq_p;
  casacore::Quantity distance_p;
  bool doShift_p;
  casacore::Quantity shiftx_p;
  casacore::Quantity shifty_p;
  std::string ftmachine_p, gridfunction_p;
  bool wfGridding_p;
  long cache_p;
  int  tile_p;
  casacore::MPosition mLocation_p;
  bool doVP_p;
  casacore::ImageBeamSet beam_p;
  bool beamValid_p;
  float padding_p;
  float sdScale_p;
  float sdWeight_p;
  int sdConvSupport_p;

  casacore::Quantity qtruncate_p;
  casacore::Quantity qgwidth_p;
  casacore::Quantity qjwidth_p;

  float minWeight_p;

  bool clipminmax_p;

  bool enablecache_p;

  std::string convertfirst_p;

  // special mf control parms, etc
  float cyclefactor_p;
  float cyclespeedup_p;
  float cyclemaxpsffraction_p;
  int stoplargenegatives_p;
  int stoppointmode_p;
  casacore::Vector<std::string> fluxscale_p;
  std::string scaleType_p;		// type of image-plane scaling: NONE, SAULT
  float minPB_p;		// minimum value of generalized-PB pattern
  float constPB_p;		// above this level, constant flux-scale

  casacore::Vector<int> spectralwindowids_p;
  int fieldid_p;

  casacore::Vector<int> dataspectralwindowids_p;
  casacore::Vector<int> datadescids_p;
  casacore::Vector<int> datafieldids_p;
  //TT
  casacore::Cube<int> spwchansels_p;
  casacore::Matrix<double> freqrange_p;
  casacore::Matrix<double> mssFreqSel_p;
  casacore::Matrix<int> mssChanSel_p;

  int numMS_p;

  std::string telescope_p;
  std::string vpTableStr_p;         // description of voltage patterns for various telescopes
                               //  in the MS
  casacore::Quantity parAngleInc_p;
  casacore::Quantity skyPosThreshold_p;
  BeamSquint::SquintType  squintType_p;
  bool doDefaultVP_p;          // make default VPs, rather than reading in a vpTable


  bool  doMultiFields_p;      // Do multiple fields?
  bool  multiFields_p; 	      // multiple fields have been specified in setdata

  bool doWideBand_p;          // Do Multi Frequency Synthesis Imaging
  std::string freqInterpMethod_p; //frequency interpolation mode

  bool flatnoise_p;

  // Set the defaults
  void defaults();

  // check if it is  dettahced from ms.
  bool detached() const;

  // Create the FTMachines when necessary or when the control parameters
  // have changed. 
  virtual bool createFTMachine();

  void openSubTable (const casacore::Table & otherTable, casacore::Table & table, const casacore::TableLock & tableLock);

  bool removeTable(const std::string& tablename);
  bool updateSkyModel(const casacore::Vector<std::string>& model,
		      const std::string complist);
  bool createSkyEquation(const std::string complist="");
  bool createSkyEquation(const casacore::Vector<std::string>& image,
			 const casacore::Vector<bool>& fixed,
			 const std::string complist="");
  bool createSkyEquation(const casacore::Vector<std::string>& image,
			 const std::string complist="");
  bool createSkyEquation(const casacore::Vector<std::string>& image,
			 const casacore::Vector<bool>& fixed,
			 const casacore::Vector<std::string>& mask,
			 const std::string complist="");
  bool createSkyEquation(const casacore::Vector<std::string>& image,
			 const casacore::Vector<bool>& fixed,
			 const casacore::Vector<std::string>& mask,
			 const casacore::Vector<std::string>& fluxMask,
			 const std::string complist="");
  ATerm* createTelescopeATerm(casacore::MeasurementSet& ms, const bool& isATermOn=true);
  void destroySkyEquation();

  //add residual to the private vars or create residual images
  bool addResiduals(const casacore::Vector<std::string>& residual);
  // Add the residuals to the SkyEquation
  bool addResidualsToSkyEquation(const casacore::Vector<std::string>& residual);

  // Add or replace the masks
  bool addMasksToSkyEquation(const casacore::Vector<std::string>& mask, const casacore::Vector<bool>& fixed=casacore::Vector<bool>(0));

  // Get the rest frequency ..returns 1 element in restfreq 
  // if user specified or try to get the info from the SOURCE table 
  bool getRestFreq(casacore::Vector<double>& restFreq, const int& spw);

  bool restoreImages(const casacore::Vector<std::string>& restored, bool modresiduals=true);

  // names of flux scale images
  bool writeFluxScales(const casacore::Vector<std::string>& fluxScaleNames);

  // Helper functions to hide some setjy code.
  casacore::Unit sjy_setup_arrs(casacore::Vector<casacore::Vector<Flux<double> > >& returnFluxes,
                      casacore::Vector<casacore::Vector<Flux<double> > >& returnFluxErrs,
                      casacore::Vector<casacore::Vector<double> >& fluxUsed, // mainly for logging purpose
                      casacore::Vector<std::string>& tempCLs,
                      casacore::Vector<casacore::Vector<casacore::MFrequency> >& mfreqs,
                      const casacore::MSSpWindowColumns& spwcols, const unsigned int nspws,
                      const casacore::Vector<int>& selToRawSpwIds, const bool chanDep);
  // Returns whether it might have made any visibilities.
  bool sjy_make_visibilities(casacore::TempImage<float> *tmodimage, casacore::LogIO& os,
  //casacore::Bool sjy_make_visibilities(casacore::Block<std::shared_ptr<casacore::TempImage<casacore::Float> > >& tmodimages, casacore::LogIO& os,
                             //const casacore::Int rawspwid, const casacore::Int fldid,
  // for new one                           
  //                           const casacore::Vector<casacore::Int>& rawspwids, const casacore::Int fldid,
                             const int rawspwid, const int fldid,
                             const std::string& clname, const std::string& timerange="",
                             const std::string& scanstr="",
			     const std::string& obsidstr="",
                             const std::string& intentstr="",
			    const casacore::Vector<double>& freqofscale=casacore::Vector<double>(0),
			     const casacore::Vector<double>& scale=casacore::Vector<double>(0) );
  // Concatenate multiple CLs 
  bool sjy_concatComponentLists(casacore::LogIO& os, const casacore::Vector<std::string>& tempCLs, const std::string& outTempCL);
  // Returns whether it found a source.
  bool sjy_computeFlux(casacore::LogIO& os, FluxStandard& fluxStd,
                       casacore::Vector<casacore::Vector<Flux<double> > >& returnFluxes,
                       casacore::Vector<casacore::Vector<Flux<double> > >& returnFluxErrs,
                       casacore::Vector<std::string>& tempCLs,
                       //casacore::Vector<casacore::Double>& fluxUsed,
                       casacore::Vector<casacore::Vector<double> >& fluxUsed,
                       std::string& fluxScaleName, casacore::MEpoch& aveEpoch,
                       const casacore::Vector<casacore::Vector<casacore::MFrequency> >& mfreqs,
                       const std::string& model, const std::string& fieldName,
                       const casacore::MSColumns& msc, const int fldid,
                       const casacore::MDirection& fieldDir, const casacore::Vector<int>& selToRawSpwIds,
                       const std::string& standard);

  void sjy_makeComponentList(casacore::LogIO& os, casacore::Vector<std::string>& tempCLs,
                             casacore::Vector<casacore::Vector<Flux<double> > >& returnFluxes,
                             const casacore::Vector<double>& fluxUsed,
                             const casacore::Vector<int>& selToRawSpwIds,
                             const casacore::Vector<casacore::Vector<casacore::MFrequency> >& mfreqs,
                             const std::string& fieldName,
                             const casacore::MDirection& fieldDir,
                             const casacore::Vector<double>& spix,
                             const casacore::Vector<double>& pipars,
                             const casacore::Vector<double>& papars,
                             const double& rotMeas,
                             //const casacore::Vector<casacore::Double>& cppars,
                             const casacore::MFrequency& reffreq,
                             const casacore::MEpoch& aveEpoch,
                             const int fldId);
  //
  // Returns NULL if no image is prepared.
  casacore::TempImage<float>* sjy_prepImage(casacore::LogIO& os, FluxStandard& fluxStd,
                                  casacore::Vector<double>& fluxUsed, 
				  casacore::Vector<double>& freq, 
				  casacore::Vector<double>& scale, const std::string& model,
                                  const casacore::MSSpWindowColumns& spwcols,
                                  //const casacore::Int rawspwid, const casacore::Bool chanDep,
                                  const casacore::Vector<int> rawspwids, const bool chanDep,
                                  const casacore::Vector<casacore::Vector<casacore::MFrequency> >& mfreqs,
                                  //const casacore::uInt selspw, const casacore::String& fieldName,
                                  const std::string& fieldName,
                                  const casacore::MDirection& fieldDir, const casacore::Unit& freqUnit,
                                  const casacore::Vector<double>& fluxdens,
                                  const bool precompute, 
                                  //const casacore::Double spix,
                                  const casacore::Vector<double>& spix,
                                  const casacore::MFrequency& reffreq, 
				  const casacore::MEpoch& aveEpoch, const int fieldId);
  // Returns true or throws up.
  bool sjy_regridCubeChans(casacore::TempImage<float>* tmodimage,
                           casacore::PagedImage<float>& modimage, int freqAxis);

  // set a radius limit if the model image is one of the known source
  // otherwise simply copy modimage to tmodimage
  bool sjy_setRadiusLimit(casacore::TempImage<float>* tmodimage,
                          casacore::PagedImage<float>& modimage, const std::string& model,
                          casacore::DirectionCoordinate& dircsys);

  bool sjy_calciflux(const casacore::Vector<casacore::MFrequency>& freqs, const casacore::MFrequency& reffreq, 
                     const double refflux, const casacore::Vector<double>& vspix, casacore::Vector<double>& iflux);

  bool sjy_calcquflux(const casacore::Vector<double>& pipars, const casacore::Vector<double>& papars,
                      const casacore::Vector<double>& iflux, const double rotMeas,
                      const casacore::Vector<casacore::MFrequency>& freqs, 
                      const casacore::MFrequency& reffreq, casacore::Vector<double>& qflux,
                      casacore::Vector<double>& uflux);

  std::string imageName();

  bool pbguts(casacore::ImageInterface<float>& in,  
	      casacore::ImageInterface<float>& out, 
	      const casacore::MDirection&,
	      const casacore::Quantity&);

  // Helper func for printing clean's restoring beam to the logger.  May find
  // the restoring beam as a side effect, so sm_p can't be const.
  void printbeam(CleanImageSkyModel *sm_p, casacore::LogIO &os, const bool firstrun=true);

  // Helper func for createFTMachine().  Returns phaseCenter_p as a casacore::String,
  // *assuming* it is set.  It does not check!
  std::string tangentPoint();
  

  bool assertDefinedImageParameters() const;
 // Virtual methods to set the ImageSkyModel and SkyEquation.
  // This allows derived class pimager to set parallelized
  // specializations.
  //
  virtual void setWFCleanImageSkyModel() 
    {sm_p = new WFCleanImageSkyModel(facets_p, wfGridding_p); return;}; 
    
  virtual void setClarkCleanImageSkyModel()
    {sm_p = new ClarkCleanImageSkyModel(); return;};
  virtual void setSkyEquation();
    
  virtual void savePSF(const casacore::Vector<std::string>& psf);

  std::string frmtTime(const double time);

  //copy imageregion to pixels on image as value given
  static bool regionToMask(casacore::ImageInterface<float>& maskImage, casacore::ImageRegion& imagreg, const float& value=1.0);

  //set the mosaic ft machine and right convolution function
  virtual void setMosaicFTMachine(bool useDoublePrec=false); 

  // Makes a component list on disk containing cmp (with fluxval and cspectrum)
  // named msname_p.fieldName.spw<spwid>.tempcl and returns the name.
  std::string makeComponentList(const std::string& fieldName, const int spwid,
                           const Flux<double>& fluxval,
                           const ComponentShape& cmp,
                           const ConstantSpectrum& cspectrum) const;

  casacore::Vector<int> decideNPolPlanes(bool checkwithMS);

  //returns if mLocation_p is set (= non-default casacore::MPosition)
  bool nonDefaultLocation();
 
  // implementation of mapExtent
  bool getMapExtent(const casacore::MeasurementSet &ms,
          const std::string &referenceFrame, const std::string &movingSource,
          const std::string &pointingColumn, casacore::Vector<double> &center, casacore::Vector<double> &blc,
          casacore::Vector<double> &trc, casacore::Vector<double> &extent);

  ComponentList* componentList_p;

  std::string scaleMethod_p;   // "nscales"   or  "uservector"
  int nscales_p;
  int ntaylor_p;
  double reffreq_p;
  bool useNewMTFT_p;
  casacore::Vector<float> userScaleSizes_p;
  bool scaleInfoValid_p;  // This means that we have set the information, not the scale beams
  float smallScaleBias_p; //ms-clean
  int nmodels_p;
  // Everything here must be a real class since we make, handle and
  // destroy these.
  casacore::Block<std::shared_ptr<casacore::PagedImage<float> > > images_p;
  casacore::Block<std::shared_ptr<casacore::PagedImage<float> > > masks_p;
  casacore::Block<std::shared_ptr<casacore::PagedImage<float> > > fluxMasks_p;
  casacore::Block<std::shared_ptr<casacore::PagedImage<float> > > residuals_p;
  
  // Freq frame is good and valid conversions can be done (or not)
  bool freqFrameValid_p;

  // Preferred complex polarization representation
  StokesImageUtil::PolRep polRep_p;

  //Whether to use model column or use it in memory on the fly
  bool useModelCol_p;

  //Force single precision always
  bool singlePrec_p;
  //sink used to store history mainly
  casacore::LogSink logSink_p;


  //
  // Objects required for pointing correction (ftmachine=PBWProject)
  //
  EPJones *epJ;
  std::string epJTableName_p, cfCacheDirName_p;
  bool doPointing, doPBCorr, psTermOn_p, aTermOn_p, mTermOn_p, wbAWP_p, conjBeams_p;
  //SimplePlotterPtr plotter_p;
  casacore::Record interactiveState_p;

  //Track moving source stuff
  bool doTrackSource_p;
  casacore::MDirection trackDir_p;
  std::string pointingDirCol_p;
  VisImagingWeight imwgt_p;

  // viewer connection
  int clean_panel_p;
  int image_id_p;
  int mask_id_p;
  int prev_image_id_p;
  int prev_mask_id_p;
  //numthreads
  int numthreads_p;
  bool avoidTempLatt_p;
  std::string projection_p;
};


} //# NAMESPACE CASA - END

#endif
