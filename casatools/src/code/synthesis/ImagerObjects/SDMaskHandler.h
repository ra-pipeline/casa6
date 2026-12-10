//# SDMaskHandler.h: Definition for SDMaskHandler
//# Copyright (C) 1996,1997,1998,1999,2000,2002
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#ifndef SYNTHESIS_SDMASKHANDLER_H
#define SYNTHESIS_SDMASKHANDLER_H

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <synthesis/Utilities/AppRC.h>

#include<synthesis/ImagerObjects/SIImageStore.h>
#include<synthesis/ImagerObjects/SIImageStoreMultiTerm.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class SDMaskHandler 
{
public:

  // Empty constructor
  SDMaskHandler();
  ~SDMaskHandler();

  void resetMask(std::shared_ptr<SIImageStore> imstore);

  void fillMask(std::shared_ptr<SIImageStore> imstore, casacore::Vector<casacore::String> maskStrings);
  void fillMask(std::shared_ptr<SIImageStore> imstore, casacore::String maskString);

  // Collection of methods translate mask description (text, record, threshold, etc) to
  // mask image where the region(s) of interest are represented by the value (default = 1.0)
  // and the rest of the image is set to 0.0.
  //
  //void makeMask();
  // Create a mask image with maskName from tempim with a threshold applied to the pixel intensity
  std::shared_ptr<casacore::ImageInterface<float> > makeMask(const casacore::String& maskName, const casacore::Quantity threshold, casacore::ImageInterface<float>& tempim);
  
  // Make a mask image from casacore::Record, casacore::Matrix of (nboxes,4) where each row contains [blc_x,blc_y, trc_x,trc_y], 
  // and casacore::Matrix of (ncircles, 3) with the specified 'value'. Each row of circles are radius, x_center, y_center in pixels.
  // blctrcs and circles are applied to all the spectral and stokes while regions specified in record can specify selections 
  // in spectral and stokes axes.
  //static casacore::Bool regionToImageMask(const casacore::String& maskimage, casacore::Record* regionRec, casacore::Matrix<casacore::Quantity> & blctrcs,
  static bool regionToImageMask(casacore::ImageInterface<float>&  maskImage, const casacore::Record* regionRec, const casacore::Matrix<casacore::Quantity> & blctrcs,
                    const casacore::Matrix<float>& circles, const float& value=1.0);
  
  // Convert boxes defined with blcs and trcs to ImageRegion
  static void boxRegionToImageRegion(const casacore::ImageInterface<float>& maskImage, const casacore::Matrix<casacore::Quantity>& blctrcs, casacore::ImageRegion*& boxImageRegions);
  // Convert circles (in pixels)  to ImageRegion
  static void circleRegionToImageRegion(const casacore::ImageInterface<float>& maskImage, const casacore::Matrix<float>& circles, casacore::ImageRegion*& circleImageRegions);
  // Convert region defined by record to Imageregion
  static void recordRegionToImageRegion(const casacore::Record* imageRegRec, casacore::ImageRegion*& imageRegion );
  // Convert casacore::ImageRegion to a mask image with the value
  static bool regionToMask(casacore::ImageInterface<float>& maskImage, casacore::ImageRegion& imageregion, const float& value);
  // Read CRTF format text or the text file contains CRTF definitions and convert it to a ImageRegion
  static void regionTextToImageRegion(const casacore::String& text, const casacore::ImageInterface<float>& regionImage, casacore::ImageRegion*& imageRegion);

  // merge mask images to outimage
  void copyAllMasks(const casacore::Vector< std::shared_ptr<casacore::ImageInterface<float> > > inImageMasks, casacore::ImageInterface<float>& outImageMask);
  // copy and regrid a mask image to outimage
  void copyMask(const casacore::ImageInterface<float>& inimage, casacore::ImageInterface<float>& outimage);
  // expand smaller chan mask image to larger one. - currently only works for a single channel (continuum) input mask 
  void expandMask(const casacore::ImageInterface<float>& inImageMask, casacore::ImageInterface<float>& outImageMask);
  // convert internal mask to imageRegion
  void InMaskToImageRegion(const casacore::ImageInterface<float>& inimage );

  int makeInteractiveMask(std::shared_ptr<SIImageStore>& imstore,
			  int& niter, int& cycleniter,
			  casacore::String& threshold, casacore::String& cyclethreshold);

  // Return a reference to an imageinterface for the mask.
  void makeAutoMask(std::shared_ptr<SIImageStore> imstore);
  // Top level autoMask interface
  // Different automasking algorithm can be choosen by specifying a specific alogrithm name in alg.
  // Not all arguments are used for a choosen alogrithm.
  // 
  //
  // @param[in,out] imstore SIImageStore 
  // @param[in,out] positive only mask
  // @param[in] current iteration number completed 
  // @param[in, out] channel flag
  // @param[in, out] robust image statistics 
  // @param[in] alg autoboxing alogrithm name (currently recongnized names are 'one-box', 'thresh','thresh2', and 'multithresh')
  // @param[in] threshold threshold with a unit
  // @param[in] fracpeak Fraction of the peak
  // @param[in] resolution Resolution with a unit
  // @param[in] resbybeam Multiplier of a beam to specify the resolution
  // @param[in] nmask Number of masks to use
  // @param[in] autoadjust Use autoadjustment of mask threshold (for 'thresh')
  // @param[in] sidlobethreshold Threshold factor in a multiplier of the sidelobe level
  // @param[in] noisethreshold Threshold factor in a multiplier of the rms noise
  // @param[in] lownoisethreshold Threshold factor in a multiplier of the rms noise used in the binary dilation
  // @param[in] negativethreshold Threshold factor in a multiplier of the rms noise used to set threshold for negative features 
  // @param[in] cutthreshold Cut threshold factor for adjust a mask after smoothing of the mask
  // @param[in] smoothfactor Smoothing factor (multiplier of the beam)
  // @param[in] minbeamfrac Percent change in mask size to trigger a new automask creation for 'noise'-based threshold
  // @param[in] growiterations (maximum) number of binary dilation iteartions to grow the mask
  // @param[in] dogrowprune Toggle to do or skip pruning on the grow mask
  // @param[in] minpercentchange Mininum percentage change in mask to stop updating mask 
  // @param[in] verbose Controls automask related logging messages                                
  // @param[in] isthresholdreached Check if cyclethreshold reached threshold
  // @param[in] fastnoise Toggle to turn on and off fast (but less robust) noise calculation
  // @param[in] pblimit Primary beam cut off level
  //
  void autoMask(std::shared_ptr<SIImageStore> imstore, 
                casacore::ImageInterface<float>& posmask,
                const int iterdone,
                casacore::Vector<bool>& chanflag,
                casacore::Record& robuststatsrec,
                const casacore::String& alg="",
                const casacore::String& threshold="",
                const float& fracpeak=0.0,
                const casacore::String& resolution="",
                const float& resbybeam=0.0,
                const int nmask=0, 
                const bool autoadjust=false,
                const float& sidelobethreshold=0.0,
                const float& noisethreshold=0.0, 
                const float& lownoisethreshold=0.0,
                const float& negativethreshold=0.0,
                const float& cutthreshold=0.0,
                const float& smoothfactor=0.0,
                const float& minbeamfrac=0.0, 
                const int growiterations=0,
                const bool dogrowprune=true,
                const float& minpercentchange=0.0,
                const bool verbose=false,
                const bool fastnoise=false,
                const bool isthresholdreached=false,
                float pblimit=0.0);

  // automask by threshold with binning before applying it 
  void autoMaskByThreshold (casacore::ImageInterface<float>& mask,
                           const casacore::ImageInterface<float>& res, 
                           const casacore::ImageInterface<float>& psf, 
                           const casacore::Quantity& resolution, 
                           const float& resbybeam, 
                           const casacore::Quantity& qthreshold, 
                           const float& fracofpeak, 
                           const casacore::Record& theStatsffff,
                           const float& sigma=3.0,
                           const int nmask=0, 
                           const bool autoadjust=false);

  // automask by threshold : no binning version
  void autoMaskByThreshold2 (casacore::ImageInterface<float>& mask,
                           const casacore::ImageInterface<float>& res,
                           const casacore::ImageInterface<float>& psf,
                           const casacore::Quantity& resolution,
                           const float& resbybeam,
                           const casacore::Quantity& qthreshold,
                           const float& fracofpeak,
                           const casacore::Record& theStats,
                           const float& sigma=3.0,
                           const int nmask=0);

  // implementation of Amanda's automasking algorithm using multiple thresholds
  void autoMaskByMultiThreshold(casacore::ImageInterface<float>& mask,
                                          casacore::ImageInterface<float>& posmask,
                                          const casacore::ImageInterface<float>& res, 
                                          const casacore::ImageInterface<float>& psf, 
                                          const casacore::Record& stats, 
                                          const casacore::Record& newstats, 
                                          const int iterdone,
                                          casacore::Vector<bool>& chanFlag,
                                          const float& maskPercentChange=0.0,
                                          const float& sidelobeLevel=0.0,
                                          const float& sidelobeThresholdFactor=3.0,
                                          const float& noiseThresholdFactor=3.0,
                                          const float& lowNoiseThresholdFactor=2.0,
                                          const float& negativeThresholdFactor=0.0,
                                          const float& cutThreshold=0.01,
                                          const float& smoothFactor=1.0,
                                          const float& minBeamFrac=-1.0,
                                          const int growIterations=100,
                                          const bool dogrowprune=true,
                                          const bool verbose=false,
                                          const bool isthresholdreached=false,
                                          double perImageBudgetMB=-1.0);
                           

  std::shared_ptr<casacore::ImageInterface<float> > makeMaskFromBinnedImage (
                               const casacore::ImageInterface<float>& image,
                               const int nx,
                               const int ny,
                               const float& fracofpeak,
                               const float& sigma,
                               const int nmask,
                               const bool autoadjust,
                               double thresh=0.0);

  // Convolve mask image with nx pixel by ny pixel
  std::shared_ptr<casacore::ImageInterface<float> > convolveMask(const casacore::ImageInterface<float>& inmask,
                                                  int nxpix, int nypix);
 
  // Convolve mask image by a gaussian 
  std::shared_ptr<casacore::ImageInterface<float> > convolveMask(const casacore::ImageInterface<float>& inmask,
                                                  const casacore::GaussianBeam& beam);

  // Prune the mask regions found 
  std::shared_ptr<casacore::ImageInterface<float> >  pruneRegions(const casacore::ImageInterface<float>& image,
                                                   double& thresh,
                                                   int nmask=0,
                                                   int npix=0);
  // Prune the mask regions per spectral plane
  std::shared_ptr<casacore::ImageInterface<float> >  pruneRegions2(const casacore::ImageInterface<float>& image,
                                                   double& thresh,
                                                   int nmask=0,
                                                   double prunesize=0.0);

  // Yet another Prune the mask regions per spectral plane
  std::shared_ptr<casacore::ImageInterface<float> >  YAPruneRegions(const casacore::ImageInterface<float>& image,
                                                   casacore::Vector<bool>& chanflag,
                                                   casacore::Vector<bool>& allpruned, 
                                                   casacore::Vector<unsigned int>& nreg,
                                                   casacore::Vector<unsigned int>& npruned,
                                                   double prunesize=0.0, 
                                                   bool showchanlabel=true);

  // create a mask image (1/0 image) applying a different threshold for each channel plane
  void makeMaskByPerChanThreshold(const casacore::ImageInterface<float>& image, 
                                 casacore::Vector<bool>& chanflag,
                                 casacore::ImageInterface<float>& mask, 
                                 casacore::Vector<float>& thresholds,
                                 casacore::Vector<float>& masksizes); 

  // A core method for binary dilation of the input lattice   
  bool binaryDilationCore(casacore::Lattice<float>& inlattice,
                      casacore::Array<float>& structure,
                      casacore::Lattice<bool>& mask,
                      casacore::Array<bool>& chanmask,
                      casacore::Lattice<float>& outlattice);

  // Multiple Binary dilation application of an image with a constraint mask and channel plane based flags
  void binaryDilation(casacore::ImageInterface<float>& inImage,
                      casacore::Array<float>& structure,
                      int niteration,
                      casacore::Lattice<bool>& mask,
                      casacore::Array<bool>& chanmask,
                      casacore::ImageInterface<float>& outImage);
   
  //labeling, blob-size counting, and pruning in memory                    
  void pruneSmallRegionsInArray(casacore::Array<float>& maskarr,const double prunesize,unsigned int& nreg,unsigned int& npruned);

  // return beam area in pixel unit
  float pixelBeamArea(const casacore::GaussianBeam& beam, const casacore::CoordinateSystem& csys); 

  // Create a mask image applying PB level
  // @param[in, out] imstore SIImageStore 
  // @param[in] pblimit Primary beam cut off level
  // @param[in] pblimit Primary beam cut off level
  void makePBMask(std::shared_ptr<SIImageStore> imstore, float pblimit=0.1, bool combinemask=false);

  void autoMaskWithinPB(std::shared_ptr<SIImageStore> imstore, 
                        casacore::ImageInterface<float>& posmask,
                        const int iterdone,
                        casacore::Vector<bool>& chanflag,
                        casacore::Record& robuststatsrec,
                        const casacore::String& alg="",
                        const casacore::String& threshold="",
                        const float& fracpeak=0.0,
                        const casacore::String& resolution="",
                        const float& resbybeam=0.0,
                        const int nmask=0,
                        const bool autoadjust=false,
                        const float& sidelobethreshold=0.0,
                        const float& noisethreshold=0.0, 
                        const float& lownoisethreshold=0.0,
                        const float& negativethreshold=0.0,
                        const float& cutthreshold=0.0,
                        const float& smoothfactor=0.0,
                        const float& minbeamfrac=0.0, 
                        const int growiterations=0,
                        const bool dogrowprune=true,
                        const float& minpercentchange=0.0,
                        const bool verbose=false,
                        const bool fastnoise=false,
                        const bool isthresholdreached=false,
                        float pblimit=0.1);

  // check if mask image is empty (all zeros ) =True or not
  bool isEmptyMask(casacore::ImageInterface<float>& maskiamge);
  int getTotalPixels(casacore::ImageInterface<float>& maskiamge);

  // for warning messages for empy initial mask in automask
  //void noMaskCheck(casacore::ImageInterface<casacore::Float>& mask, casacore::Vector<casacore::String>& thresholdType);
  void noMaskCheck(casacore::ImageInterface<float>& mask, casacore::Matrix<casacore::String>& thresholdType);

  // determining skip channels for the mask changed less than the specfied percentage
  void skipChannels(const float& fracChnage, 
                    casacore::ImageInterface<float>& prevmask, 
                    casacore::ImageInterface<float>& curmask, 
                    const casacore::Matrix<casacore::String>& threshtype,
                    const bool isthresholdreached,
                    casacore::Vector<bool>& chanFlag,
                    casacore::Vector<bool>& zeroChanMask);

  // check if input image is a mask image with 0 or a value (if normalize=true, 1)
  //casacore::Bool checkMaskImage(casacore::ImageInterface<casacore::Float>& maskiamge, casacore::Bool normalize=true);

  // print per-channel automask summary
  void printAutomaskSummary(const casacore::Array<double>& rmss,
                            const casacore::Array<double>& maxs, 
                            const casacore::Array<double>& mins, 
                            const casacore::Array<double>& mdns,
                            //const casacore::Vector<casacore::Float>& maskthreshold, 
                            const casacore::Matrix<float>& maskthreshold, 
                            //const casacore::Vector<casacore::String>& masktype,
                            const casacore::Matrix<casacore::String>& masktype,
                            const casacore::Vector<bool>& chanflag,
                            //const casacore::Vector<casacore::Bool>& zerochanmask,
                            const casacore::Matrix<bool>& zerochanmask,
                            //const casacore::Vector<casacore::uInt>& nreg,
                            const casacore::Matrix<unsigned int>& nreg,
                            //const casacore::Vector<casacore::uInt>& npruned,
                            const casacore::Matrix<unsigned int>& npruned,
                            //const casacore::Vector<casacore::uInt>& ngrowreg,
                            const casacore::Matrix<unsigned int>& ngrowreg,
                            //const casacore::Vector<casacore::uInt>& ngrowpruned,
                            const casacore::Matrix<unsigned int>& ngrowpruned,
                            //const casacore::Vector<casacore::Float>& negmaskpixs,
                            const casacore::Matrix<float>& negmaskpixs,
                            const casacore::Record& miscsummaryinfo);


  // 
  bool compareSpectralCoordinate(const casacore::ImageInterface<float>& inImage, 
                                    const casacore::ImageInterface<float>& outImage);
  static bool cloneImShape(const casacore::ImageInterface<float>& inImage, const casacore::String& outImageName);
  // max MB of memory to use in TempImage
  // Respects system.resources.memory (casarc), system.resources.memfrac, and
  // CASA_MAX_MEMORY env var via AppRC::getMemoryAvailable() (returns bytes).
  static double memoryToUse() {
    return AppRC::getMemoryAvailable() / 1e6;
  };

  // Calculate statistics on a residual image with additional region and LEL mask specifications
  // using classical method
  static casacore::Record calcImageStatistics(casacore::ImageInterface<float>& res, 
                                       casacore::String& lelmask,
                                       casacore::Record* regionPtr,
                                       const bool robust);

  // Calcuate statistics on a residual image using robust methods to estimate RMS noise.
  // Basing on presence of a mask the following logic is used. 
  // a. If there is no existing clean mask, calculate statistics using the chauvenet algorithm with maxiter=5 and zscore=-1.
  // b. If there is an existing clean mask, calculate the classic statistics with robust=True in the region outside the clean mask 
  //    and inside the primary beam mask. 
  static casacore::Record calcRobustImageStatisticsOld(casacore::ImageInterface<float>& res, 
                                       casacore::ImageInterface<float>& prevmask, 
                                       casacore::LatticeExpr<bool>& pbmask,
                                       casacore::String& lelmask,
                                       casacore::Record* regionPtr,
                                       const bool robust,
                                       casacore::Vector<bool>& chanflag);

  static casacore::Record calcRobustImageStatistics(casacore::ImageInterface<float>& res, 
                                       casacore::ImageInterface<float>& prevmask, 
                                       casacore::LatticeExpr<bool>& pbmask,
                                       casacore::String& lelmask,
                                       casacore::Record* regionPtr,
                                       const bool robust,
                                       casacore::Vector<bool>& chanflag);

  // Store pbmask level (a.k.a pblimit for mask)
  void setPBMaskLevel(const float pbmasklevel);
  float getPBMaskLevel();

private:
  double itsRms;
  double itsMax;
  float itsSidelobeLevel;
  float itsPBMaskLevel;
  int itsNAME_MAX;
  bool itsTooLongForFname;
};



} //# NAMESPACE CASA - END


#endif


