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
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include<synthesis/ImagerObjects/SIImageStore.h>
#include<synthesis/ImagerObjects/SIImageStoreMultiTerm.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class SDMaskHandler 
{
public:

  // Empty constructor
  SDMaskHandler();
  ~SDMaskHandler();

  void resetMask(stl::CountedPtr<SIImageStore> imstore);

  void fillMask(stl::CountedPtr<SIImageStore> imstore, stl::Vector<stl::String> maskStrings);
  void fillMask(stl::CountedPtr<SIImageStore> imstore, stl::String maskString);

  // Collection of methods translate mask description (text, record, threshold, etc) to
  // mask image where the region(s) of interest are represented by the value (default = 1.0)
  // and the rest of the image is set to 0.0.
  //
  //void makeMask();
  // Create a mask image with maskName from tempim with a threshold applied to the pixel intensity
  stl::CountedPtr<stl::ImageInterface<stl::Float> > makeMask(const stl::String& maskName, const stl::Quantity threshold, stl::ImageInterface<stl::Float>& tempim);
  
  // Make a mask image from stl::Record, stl::Matrix of (nboxes,4) where each row contains [blc_x,blc_y, trc_x,trc_y], 
  // and stl::Matrix of (ncircles, 3) with the specified 'value'. Each row of circles are radius, x_center, y_center in pixels.
  // blctrcs and circles are applied to all the spectral and stokes while regions specified in record can specify selections 
  // in spectral and stokes axes.
  //static stl::Bool regionToImageMask(const stl::String& maskimage, stl::Record* regionRec, stl::Matrix<stl::Quantity> & blctrcs,
  static stl::Bool regionToImageMask(stl::ImageInterface<stl::Float>&  maskImage, const stl::Record* regionRec, const stl::Matrix<stl::Quantity> & blctrcs,
                    const stl::Matrix<stl::Float>& circles, const stl::Float& value=1.0);
  
  // Convert boxes defined with blcs and trcs to ImageRegion
  static void boxRegionToImageRegion(const stl::ImageInterface<stl::Float>& maskImage, const stl::Matrix<stl::Quantity>& blctrcs, stl::ImageRegion*& boxImageRegions);
  // Convert circles (in pixels)  to ImageRegion
  static void circleRegionToImageRegion(const stl::ImageInterface<stl::Float>& maskImage, const stl::Matrix<stl::Float>& circles, stl::ImageRegion*& circleImageRegions);
  // Convert region defined by record to Imageregion
  static void recordRegionToImageRegion(const stl::Record* imageRegRec, stl::ImageRegion*& imageRegion );
  // Convert stl::ImageRegion to a mask image with the value
  static stl::Bool regionToMask(stl::ImageInterface<stl::Float>& maskImage, stl::ImageRegion& imageregion, const stl::Float& value);
  // Read CRTF format text or the text file contains CRTF definitions and convert it to a ImageRegion
  static void regionTextToImageRegion(const stl::String& text, const stl::ImageInterface<stl::Float>& regionImage, stl::ImageRegion*& imageRegion);

  // merge mask images to outimage
  void copyAllMasks(const stl::Vector< stl::CountedPtr<stl::ImageInterface<stl::Float> > > inImageMasks, stl::ImageInterface<stl::Float>& outImageMask);
  // copy and regrid a mask image to outimage
  void copyMask(const stl::ImageInterface<stl::Float>& inimage, stl::ImageInterface<stl::Float>& outimage);
  // expand smaller chan mask image to larger one. - currently only works for a single channel (continuum) input mask 
  void expandMask(const stl::ImageInterface<stl::Float>& inImageMask, stl::ImageInterface<stl::Float>& outImageMask);
  // convert internal mask to imageRegion
  void InMaskToImageRegion(const stl::ImageInterface<stl::Float>& inimage );

  int makeInteractiveMask(stl::CountedPtr<SIImageStore>& imstore,
			  stl::Int& niter, stl::Int& cycleniter,
			  stl::String& threshold, stl::String& cyclethreshold);

  // Return a reference to an imageinterface for the mask.
  void makeAutoMask(stl::CountedPtr<SIImageStore> imstore);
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
  void autoMask(stl::CountedPtr<SIImageStore> imstore, 
                stl::ImageInterface<stl::Float>& posmask,
                const stl::Int iterdone,
                stl::Vector<stl::Bool>& chanflag,
                stl::Record& robuststatsrec,
                const stl::String& alg="",
                const stl::String& threshold="",
                const stl::Float& fracpeak=0.0,
                const stl::String& resolution="",
                const stl::Float& resbybeam=0.0,
                const stl::Int nmask=0, 
                const stl::Bool autoadjust=false,
                const stl::Float& sidelobethreshold=0.0,
                const stl::Float& noisethreshold=0.0, 
                const stl::Float& lownoisethreshold=0.0,
                const stl::Float& negativethreshold=0.0,
                const stl::Float& cutthreshold=0.0,
                const stl::Float& smoothfactor=0.0,
                const stl::Float& minbeamfrac=0.0, 
                const stl::Int growiterations=0,
                const stl::Bool dogrowprune=true,
                const stl::Float& minpercentchange=0.0,
                const stl::Bool verbose=false,
                const stl::Bool fastnoise=false,
                const stl::Bool isthresholdreached=false,
                stl::Float pblimit=0.0);

  // automask by threshold with binning before applying it 
  void autoMaskByThreshold (stl::ImageInterface<stl::Float>& mask,
                           const stl::ImageInterface<stl::Float>& res, 
                           const stl::ImageInterface<stl::Float>& psf, 
                           const stl::Quantity& resolution, 
                           const stl::Float& resbybeam, 
                           const stl::Quantity& qthreshold, 
                           const stl::Float& fracofpeak, 
                           const stl::Record& theStatsffff,
                           const stl::Float& sigma=3.0,
                           const stl::Int nmask=0, 
                           const stl::Bool autoadjust=stl::False);

  // automask by threshold : no binning version
  void autoMaskByThreshold2 (stl::ImageInterface<stl::Float>& mask,
                           const stl::ImageInterface<stl::Float>& res,
                           const stl::ImageInterface<stl::Float>& psf,
                           const stl::Quantity& resolution,
                           const stl::Float& resbybeam,
                           const stl::Quantity& qthreshold,
                           const stl::Float& fracofpeak,
                           const stl::Record& theStats,
                           const stl::Float& sigma=3.0,
                           const stl::Int nmask=0);

  // implementation of Amanda's automasking algorithm using multiple thresholds
  void autoMaskByMultiThreshold(stl::ImageInterface<float>& mask,
                                          stl::ImageInterface<stl::Float>& posmask,
                                          const stl::ImageInterface<stl::Float>& res, 
                                          const stl::ImageInterface<stl::Float>& psf, 
                                          const stl::Record& stats, 
                                          const stl::Record& newstats, 
                                          const stl::Int iterdone,
                                          stl::Vector<stl::Bool>& chanFlag,
                                          const stl::Float& maskPercentChange=0.0,
                                          const stl::Float& sidelobeLevel=0.0,
                                          const stl::Float& sidelobeThresholdFactor=3.0,
                                          const stl::Float& noiseThresholdFactor=3.0,
                                          const stl::Float& lowNoiseThresholdFactor=2.0,
                                          const stl::Float& negativeThresholdFactor=0.0,
                                          const stl::Float& cutThreshold=0.01,
                                          const stl::Float& smoothFactor=1.0,
                                          const stl::Float& minBeamFrac=-1.0,
                                          const stl::Int growIterations=100,
                                          const stl::Bool dogrowprune=true,
                                          const stl::Bool verbose=false,
                                          const stl::Bool isthresholdreached=false);
                           

  stl::CountedPtr<stl::ImageInterface<float> > makeMaskFromBinnedImage (
                               const stl::ImageInterface<stl::Float>& image,
                               const stl::Int nx,
                               const stl::Int ny,
                               const stl::Float& fracofpeak,
                               const stl::Float& sigma,
                               const stl::Int nmask,
                               const stl::Bool autoadjust,
                               stl::Double thresh=0.0);

  // Convolve mask image with nx pixel by ny pixel
  stl::CountedPtr<stl::ImageInterface<float> > convolveMask(const stl::ImageInterface<stl::Float>& inmask,
                                                  stl::Int nxpix, stl::Int nypix);
 
  // Convolve mask image by a gaussian 
  stl::CountedPtr<stl::ImageInterface<float> > convolveMask(const stl::ImageInterface<stl::Float>& inmask,
                                                  const stl::GaussianBeam& beam);

  // Prune the mask regions found 
  stl::CountedPtr<stl::ImageInterface<float> >  pruneRegions(const stl::ImageInterface<stl::Float>& image,
                                                   stl::Double& thresh,
                                                   stl::Int nmask=0,
                                                   stl::Int npix=0);
  // Prune the mask regions per spectral plane
  stl::CountedPtr<stl::ImageInterface<float> >  pruneRegions2(const stl::ImageInterface<stl::Float>& image,
                                                   stl::Double& thresh,
                                                   stl::Int nmask=0,
                                                   stl::Double prunesize=0.0);

  // Yet another Prune the mask regions per spectral plane
  stl::CountedPtr<stl::ImageInterface<float> >  YAPruneRegions(const stl::ImageInterface<stl::Float>& image,
                                                   stl::Vector<stl::Bool>& chanflag,
                                                   stl::Vector<stl::Bool>& allpruned, 
                                                   stl::Vector<stl::uInt>& nreg,
                                                   stl::Vector<stl::uInt>& npruned,
                                                   stl::Double prunesize=0.0, 
                                                   stl::Bool showchanlabel=true);

  // create a mask image (1/0 image) applying a different threshold for each channel plane
  void makeMaskByPerChanThreshold(const stl::ImageInterface<stl::Float>& image, 
                                 stl::Vector<stl::Bool>& chanflag,
                                 stl::ImageInterface<stl::Float>& mask, 
                                 stl::Vector<stl::Float>& thresholds,
                                 stl::Vector<stl::Float>& masksizes); 

  // A core method for binary dilation of the input lattice   
  void binaryDilationCore(casacore::Lattice<stl::Float>& inlattice,
                      stl::Array<stl::Float>& structure,
                      casacore::Lattice<stl::Bool>& mask,
                      stl::Array<stl::Bool>& chanmask,
                      casacore::Lattice<stl::Float>& outlattice);

  // Multiple Binary dilation application of an image with a constraint mask and channel plane based flags
  void binaryDilation(stl::ImageInterface<stl::Float>& inImage,
                      stl::Array<stl::Float>& structure,
                      stl::Int niteration,
                      casacore::Lattice<stl::Bool>& mask,
                      stl::Array<stl::Bool>& chanmask,
                      stl::ImageInterface<stl::Float>& outImage);

  // return beam area in pixel unit
  stl::Float pixelBeamArea(const stl::GaussianBeam& beam, const stl::CoordinateSystem& csys); 

  // Create a mask image applying PB level
  // @param[in, out] imstore SIImageStore 
  // @param[in] pblimit Primary beam cut off level
  // @param[in] pblimit Primary beam cut off level
  void makePBMask(stl::CountedPtr<SIImageStore> imstore, stl::Float pblimit=0.1, stl::Bool combinemask=false);

  void autoMaskWithinPB(stl::CountedPtr<SIImageStore> imstore, 
                        stl::ImageInterface<stl::Float>& posmask,
                        const stl::Int iterdone,
                        stl::Vector<stl::Bool>& chanflag,
                        stl::Record& robuststatsrec,
                        const stl::String& alg="",
                        const stl::String& threshold="",
                        const stl::Float& fracpeak=0.0,
                        const stl::String& resolution="",
                        const stl::Float& resbybeam=0.0,
                        const stl::Int nmask=0,
                        const stl::Bool autoadjust=false,
                        const stl::Float& sidelobethreshold=0.0,
                        const stl::Float& noisethreshold=0.0, 
                        const stl::Float& lownoisethreshold=0.0,
                        const stl::Float& negativethreshold=0.0,
                        const stl::Float& cutthreshold=0.0,
                        const stl::Float& smoothfactor=0.0,
                        const stl::Float& minbeamfrac=0.0, 
                        const stl::Int growiterations=0,
                        const stl::Bool dogrowprune=true,
                        const stl::Float& minpercentchange=0.0,
                        const stl::Bool verbose=false,
                        const stl::Bool fastnoise=false,
                        const stl::Bool isthresholdreached=false,
                        stl::Float pblimit=0.1);

  
  // depth-first-search algorithm for 2D 
  void depthFirstSearch(stl::Int x,
                        stl::Int y,
                        stl::Int cur_label,
                        stl::Array<stl::Float>& inlatarr,
                        stl::Array<stl::Float>& lablatarr);

  // non-recursive depth-first-search algorithm for 2D
  void depthFirstSearch2(stl::Int x,
                        stl::Int y,
                        stl::Int cur_label,
                        stl::Array<stl::Float>& inlatarr,
                        stl::Array<stl::Float>& lablatarr);

  // returns a Vector of neighboring pixels in IPosition (4-direction connectivity) 
  stl::Vector<stl::IPosition> defineNeighbors(stl::IPosition& pos, 
                                             stl::Int nrow, 
                                             stl::Int ncol);

  // label connected regions using depth-first-search algorithm
  void labelRegions(casacore::Lattice<stl::Float>& inlat, casacore::Lattice<stl::Float>& lablat); 
   
 
 
  // find sizes of bolbs (regions) found by labelRegions 
  stl::Vector<stl::Float>  findBlobSize(casacore::Lattice<stl::Float>& lablat);

  // check if mask image is empty (all zeros ) =True or not
  stl::Bool isEmptyMask(stl::ImageInterface<stl::Float>& maskiamge);
  stl::Int getTotalPixels(stl::ImageInterface<stl::Float>& maskiamge);

  // for warning messages for empy initial mask in automask
  //void noMaskCheck(stl::ImageInterface<stl::Float>& mask, stl::Vector<stl::String>& thresholdType);
  void noMaskCheck(stl::ImageInterface<stl::Float>& mask, stl::Matrix<stl::String>& thresholdType);

  // determining skip channels for the mask changed less than the specfied percentage
  void skipChannels(const stl::Float& fracChnage, 
                    stl::ImageInterface<stl::Float>& prevmask, 
                    stl::ImageInterface<stl::Float>& curmask, 
                    const stl::Matrix<stl::String>& threshtype,
                    const stl::Bool isthresholdreached,
                    stl::Vector<stl::Bool>& chanFlag,
                    stl::Vector<stl::Bool>& zeroChanMask);

  // check if input image is a mask image with 0 or a value (if normalize=true, 1)
  //stl::Bool checkMaskImage(stl::ImageInterface<stl::Float>& maskiamge, stl::Bool normalize=true);

  // print per-channel automask summary
  void printAutomaskSummary(const stl::Array<stl::Double>& rmss,
                            const stl::Array<stl::Double>& maxs, 
                            const stl::Array<stl::Double>& mins, 
                            const stl::Array<stl::Double>& mdns,
                            //const stl::Vector<stl::Float>& maskthreshold, 
                            const stl::Matrix<stl::Float>& maskthreshold, 
                            //const stl::Vector<stl::String>& masktype,
                            const stl::Matrix<stl::String>& masktype,
                            const stl::Vector<stl::Bool>& chanflag,
                            //const stl::Vector<stl::Bool>& zerochanmask,
                            const stl::Matrix<stl::Bool>& zerochanmask,
                            //const stl::Vector<stl::uInt>& nreg,
                            const stl::Matrix<stl::uInt>& nreg,
                            //const stl::Vector<stl::uInt>& npruned,
                            const stl::Matrix<stl::uInt>& npruned,
                            //const stl::Vector<stl::uInt>& ngrowreg,
                            const stl::Matrix<stl::uInt>& ngrowreg,
                            //const stl::Vector<stl::uInt>& ngrowpruned,
                            const stl::Matrix<stl::uInt>& ngrowpruned,
                            //const stl::Vector<stl::Float>& negmaskpixs,
                            const stl::Matrix<stl::Float>& negmaskpixs,
                            const stl::Record& miscsummaryinfo);


  // 
  stl::Bool compareSpectralCoordinate(const stl::ImageInterface<stl::Float>& inImage, 
                                    const stl::ImageInterface<stl::Float>& outImage);
  static stl::Bool cloneImShape(const stl::ImageInterface<stl::Float>& inImage, const stl::String& outImageName);
  // max MB of memory to use in TempImage
  static inline stl::Double memoryToUse() {return -1.0;};

  // Calculate statistics on a residual image with additional region and LEL mask specifications
  // using classical method
  static stl::Record calcImageStatistics(stl::ImageInterface<stl::Float>& res, 
                                       stl::String& lelmask,
                                       stl::Record* regionPtr,
                                       const stl::Bool robust);

  // Calcuate statistics on a residual image using robust methods to estimate RMS noise.
  // Basing on presence of a mask the following logic is used. 
  // a. If there is no existing clean mask, calculate statistics using the chauvenet algorithm with maxiter=5 and zscore=-1.
  // b. If there is an existing clean mask, calculate the classic statistics with robust=True in the region outside the clean mask 
  //    and inside the primary beam mask. 
  static stl::Record calcRobustImageStatisticsOld(stl::ImageInterface<stl::Float>& res, 
                                       stl::ImageInterface<stl::Float>& prevmask, 
                                       casacore::LatticeExpr<stl::Bool>& pbmask,
                                       stl::String& lelmask,
                                       stl::Record* regionPtr,
                                       const stl::Bool robust,
                                       stl::Vector<stl::Bool>& chanflag);

  static stl::Record calcRobustImageStatistics(stl::ImageInterface<stl::Float>& res, 
                                       stl::ImageInterface<stl::Float>& prevmask, 
                                       casacore::LatticeExpr<stl::Bool>& pbmask,
                                       stl::String& lelmask,
                                       stl::Record* regionPtr,
                                       const stl::Bool robust,
                                       stl::Vector<stl::Bool>& chanflag);

  // Store pbmask level (a.k.a pblimit for mask)
  void setPBMaskLevel(const stl::Float pbmasklevel);
  stl::Float getPBMaskLevel();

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

