//# MosaicFT.h: Definition for MosaicFT
//# Copyright (C) 2003-2016
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
//# License for more details.
//#
//# You should have received a copy of the GNU  General Public License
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

#ifndef SYNTHESIS_TRANSFORM2_MOSAICFT_H
#define SYNTHESIS_TRANSFORM2_MOSAICFT_H

#include <synthesis/TransformMachines2/FTMachine.h>
#include <synthesis/TransformMachines2/SkyJones.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
#include <memory>
#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/measures/Measures/Measure.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

namespace casacore{

  class MPosition;
  class UVWMachine;
}

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary>  An FTMachine for Gridded Fourier transforms </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class=FTMachine>FTMachine</linkto> module
//   <li> <linkto class=SkyEquation>SkyEquation</linkto> module
//   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
// </prerequisite>
//
// <etymology>
// FTMachine is a Machine for Fourier Transforms. MosaicFT does
// Grid-based Fourier transforms.
// </etymology>
//
// <synopsis> 
// The <linkto class=SkyEquation>SkyEquation</linkto> needs to be able
// to perform Fourier transforms on visibility data. MosaicFT
// allows efficient Fourier Transform processing using a 
// <linkto class=VisBuffer>VisBuffer</linkto> which encapsulates
// a chunk of visibility (typically all baselines for one time)
// together with all the information needed for processing
// (e.g. UVW coordinates).
//
// Gridding and degridding in MosaicFT are performed using a
// novel sort-less algorithm. In this approach, the gridded plane is
// divided into small patches, a cache of which is maintained in memory
// using a general-purpose <linkto class=casacore::LatticeCache>LatticeCache</linkto> class. As the (time-sorted)
// visibility data move around slowly in the Fourier plane, patches are
// swapped in and out as necessary. Thus, optimally, one would keep at
// least one patch per baseline.  
//
// A grid cache is defined on construction. If the gridded uv plane is smaller
// than this, it is kept entirely in memory and all gridding and
// degridding is done entirely in memory. Otherwise a cache of tiles is
// kept an paged in and out as necessary. Optimally the cache should be
// big enough to hold all polarizations and frequencies for all
// baselines. The paging rate will then be small. As the cache size is
// reduced below this critical value, paging increases. The algorithm will
// work for only one patch but it will be very slow!
//
// This scheme works well for arrays having a moderate number of
// antennas since the saving in space goes as the ratio of
// baselines to image size. For the ATCA, VLBA and WSRT, this ratio is
// quite favorable. For the VLA, one requires images of greater than
// about 200 pixels on a side to make it worthwhile.
//
// The FFT step is done plane by plane for images having less than
// 1024 * 1024 pixels on each plane, and line by line otherwise.
//
// The gridding and degridding steps are implemented in Fortran
// for speed. In gridding, the visibilities are added onto the
// grid points in the neighborhood using a weighting function.
// In degridding, the value is derived by a weight summ of the
// same points, using the same weighting function.
// </synopsis> 
//
// <example>
// See the example for <linkto class=SkyModel>SkyModel</linkto>.
// </example>
//
// <motivation>
// Define an interface to allow efficient processing of chunks of 
// visibility data
// </motivation>
//
// <todo asof="97/10/01">
// <ul> Deal with large VLA spectral line case 
// </todo>
  class MosaicFT;
 

namespace refim{
   class SimplePBConvFunc;

class MosaicFT : public FTMachine {
public:

  // Constructor: cachesize is the size of the cache in words
  // (e.g. a few million is a good number), tilesize is the
  // size of the tile used in gridding (cannot be less than
  // 12, 16 works in most cases). 
  // <group>
  // Note: this takes ownership of the sj pointer
  MosaicFT(SkyJones* sj, casacore::MPosition mloc, casacore::String stokes,
	    long cachesize, int tilesize=16, 
	   bool usezero=true, bool useDoublePrec=false, bool useConjConvFunc=false, bool usePointingTable=false);
  // </group>

  // Construct from a casacore::Record containing the MosaicFT state
  MosaicFT(const casacore::RecordInterface& stateRec);

  // Copy constructor
  MosaicFT(const MosaicFT &other);

  // Assignment operator
  MosaicFT &operator=(const MosaicFT &other);

  ~MosaicFT();

  // CAS-12220: grid the PSF with a flat (PB-free) prolate-spheroidal kernel —
  // the standard gridder's kernel — instead of the PB kernel, so the mtmfs
  // Taylor-term (spectral) PSFs don't inherit the primary beam's frequency
  // dependence. The weight/sensitivity path is unaffected. Default off.
  virtual void setFlatPSF(bool useit=true) {flatPSF_p=useit;};
  virtual bool getFlatPSF() {return flatPSF_p;};

  // Initialize transform to Visibility plane using the image
  // as a template. The image is loaded and Fourier transformed.
  void initializeToVis(casacore::ImageInterface<casacore::Complex>& image,
		       const vi::VisBuffer2& vb);
 
  // Finalize transform to Visibility plane: flushes the image
  // cache and shows statistics if it is being used.
  void finalizeToVis();

  // Initialize transform to Sky plane: initializes the image
  void initializeToSky(casacore::ImageInterface<casacore::Complex>& image,  casacore::Matrix<float>& weight,
		       const vi::VisBuffer2& vb);
  //////
 
  // Finalize transform to Sky plane: flushes the image
  // cache and shows statistics if it is being used. DOES NOT
  // DO THE FINAL TRANSFORM!
  void finalizeToSky();

  // Get actual coherence from grid by degridding
  virtual void get(vi::VisBuffer2& vb, int row=-1);


  // Put coherence to grid by gridding.
  virtual void put(const vi::VisBuffer2& vb, int row=-1, bool dopsf=false, 
	   FTMachine::Type type=FTMachine::OBSERVED);

  virtual void gridImgWeights(const vi::VisBuffer2& vb);
  
  // Make the entire image
  void makeImage(FTMachine::Type type,
		 vi::VisibilityIterator2& vs,
		 casacore::ImageInterface<casacore::Complex>& image,
		 casacore::Matrix<float>& weight);
  
  // Get the final image: do the Fourier transform and
  // grid-correct, then optionally normalize by the summed weights
  casacore::ImageInterface<casacore::Complex>& getImage(casacore::Matrix<float>&, bool normalize=true);
  virtual void normalizeImage(casacore::Lattice<casacore::Complex>& /*skyImage*/,
			      const casacore::Matrix<double>& /*sumOfWts*/,
			      casacore::Lattice<float>& /*sensitivityImage*/,
			      bool /*fftNorm*/)
  {throw(casacore::AipsError("MosaicFT::normalizeImage() called"));}
    
 
  // Get the final weights image
  void getWeightImage(casacore::ImageInterface<float>&, casacore::Matrix<float>&);

  // Get a flux (divide by this to get a flux density correct image) 
  // image if there is one
  virtual void getFluxImage(casacore::ImageInterface<float>& image);

  // Save and restore the MosaicFT to and from a record
  virtual bool toRecord(casacore::String& error, casacore::RecordInterface& outRec, 
		bool withImage=false, const casacore::String diskimage="");
  virtual bool fromRecord(casacore::String& error, const casacore::RecordInterface& inRec);
  
  // Can this FTMachine be represented by Fourier convolutions?
  bool isFourier() {return true;}

  // Return name of this machine

  virtual casacore::String name() const;
  virtual bool useWeightImage(){return true;}; 
  

  // Copy convolution function etc to another FT machine
  // necessary if ft and ift are distinct but can share convfunctions

  void setConvFunc(std::shared_ptr<SimplePBConvFunc>& pbconvFunc);
  std::shared_ptr<SimplePBConvFunc>& getConvFunc();

  std::shared_ptr<casacore::TempImage<float> >& getConvWeightImage();

  //reset weight image
  virtual void reset();
  virtual void setMiscInfo(const int qualifier){(void)qualifier;};
  virtual void ComputeResiduals(vi::VisBuffer2&/*vb*/, bool /*useCorrected*/) {};

  //Sometimes weightimage is already calculated ...just use it
  virtual void setWeightImage(std::shared_ptr<casacore::ImageInterface<float> >& wgtimage);
protected:        

  int nint(double val) {return int(floor(val+0.5));};

  // Find the convolution function
  virtual void findConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
			const vi::VisBuffer2& vb, const casacore::Matrix<double>& uvw, const bool ispsf=false);

  // CAS-12220: fill flatConvFunc_p with the radial prolate-spheroidal kernel
  // (PSTerm — the same one the AWProject flat path uses), mirroring the current
  // convFunc shape/sampling.
  void makeFlatConvFunc();

  // CAS-12220: on a PSF pass under psfmode='flat', replace convFunc with the
  // flat (PB-free) kernel, rebuilding it if the shape or sampling changed.
  // weightConvFunc_p and the shared supports/sizes/maps are left alone, so the
  // weight/sensitivity gridding in the same put() stays PB-correct.
  //
  // deepCopy selects HOW convFunc is pointed at the cached kernel, and the
  // choice is NOT cosmetic. casacore's Array::resize(shape) short-circuits when
  // the shape is unchanged, so it does not detach a reference. A caller whose
  // conv-function builder refills convFunc in place (AWConvFuncHolder does)
  // would therefore write PB values straight into flatConvFunc_p, and the next
  // PSF pass would silently grid a PB-weighted PSF. Such callers must pass
  // deepCopy=true. Callers whose builder calls the no-arg convFunc.resize()
  // first (SimplePBConvFunc, HetArrayConvFunc) always detach, so the cheap
  // rebind is safe and self-healing for them.
  void substituteFlatConvFunc(const bool ispsf, const bool deepCopy=false);



  void addBeamCoverage(casacore::ImageInterface<casacore::Complex>& image);
  void prepGridForDegrid();

  // shared: this is assigned in the copy constructor
  std::shared_ptr<SkyJones> sj_p;


  // Get the appropriate data pointer
  casacore::Array<casacore::Complex>* getDataPointer(const casacore::IPosition&, bool);

  void ok();

  virtual void init(const vi::VisBuffer2& vb);

  // Is this record on Grid? check both ends. This assumes that the
  // ends bracket the middle
  bool recordOnGrid(const vi::VisBuffer2& vb, int rownr) const;


  // Image cache
  casacore::LatticeCache<casacore::Complex> * imageCache;

  // Sizes
  long cachesize;
  int tilesize;

  // Gridder
  std::unique_ptr<casacore::ConvolveGridder<double, casacore::Complex>> gridder;

  // Is this tiled?
  bool isTiled;

  // casacore::Array lattice
  std::shared_ptr<casacore::Lattice<casacore::Complex> > arrayLattice;

  // Lattice. For non-tiled gridding, this will point to arrayLattice,
  //  whereas for tiled gridding, this points to the image
  std::shared_ptr<casacore::Lattice<casacore::Complex> > lattice;
  std::shared_ptr<casacore::Lattice<casacore::Complex> > weightLattice;

  float maxAbsData;

  // Useful IPositions
  casacore::IPosition centerLoc, offsetLoc;

  // Image Scaling and offset
  casacore::Vector<double> uvScale, uvOffset;

  // casacore::Array for non-tiled gridding
  casacore::Array<casacore::Complex> griddedWeight;
  casacore::Array<casacore::DComplex> griddedWeight2;
  // Pointing columns
  casacore::MSPointingColumns* mspc;

  // Antenna columns
  casacore::MSAntennaColumns* msac;

  casacore::DirectionCoordinate directionCoord;

  casacore::MDirection::Convert* pointingToImage;

  casacore::Vector<double> xyPos;

  casacore::MDirection worldPosMeas;

  int priorCacheSize;

  // Grid/degrid zero spacing points?
  bool usezero_p;

  casacore::Array<casacore::Complex> convFunc;
  casacore::Array<casacore::Complex> weightConvFunc_p;
  int convSampling;
  int convSize;
  int convSupport;
  casacore::Vector<int> convSupportPlanes_p;
  casacore::Vector<int> convSizePlanes_p;
  casacore::Vector<int> convRowMap_p;
  casacore::Vector<int> convChanMap_p;
  casacore::Vector<int> convPolMap_p;

  int wConvSize;

  int lastIndex_p;

  int getIndex(const casacore::MSPointingColumns& mspc, const double& time,
	       const double& interval);

  bool getXYPos(const vi::VisBuffer2& vb, int row);

  std::shared_ptr<casacore::TempImage<float> >skyCoverage_p;
  casacore::TempImage<casacore::Complex>* convWeightImage_p;
  std::shared_ptr<SimplePBConvFunc> pbConvFunc_p;
  
 //Later this 
  casacore::String machineName_p;
  bool doneWeightImage_p;
  casacore::String stokes_p;
  bool useConjConvFunc_p;
  bool usePointingTable_p;
  double timemass_p, timegrid_p, timedegrid_p;
  // CAS-12220: flat-PSF toggle (see setFlatPSF()) plus the cached spheroidal
  // substitute for convFunc, rebuilt when the PB convFunc shape or
  // convSampling changes. Its shape always mirrors the PB convFunc so the
  // supports/sizes/maps shared with the weight kernel stay valid.
  bool flatPSF_p;
  casacore::Array<casacore::Complex> flatConvFunc_p;
  int flatConvSampling_p;

};

}// namespace refim ends

} //# NAMESPACE CASA - END

#endif
