#include <memory>
//# WProjectFT.h: Definition for WProjectFT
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
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
//# License for more details.
//#
//# You should have received a copy of the GNU General Public License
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

#ifndef SYNTHESIS_WPROJECTFT_H
#define SYNTHESIS_WPROJECTFT_H

#include <synthesis/TransformMachines/FTMachine.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <msvis/MSVis/VisBuffer.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/measures/Measures/Measure.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

namespace casacore{

template <class K, class V> class SimpleOrderedMap;

}

namespace casa { //# NAMESPACE CASA - BEGIN


class   WPConvFunc; 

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
// FTMachine is a Machine for Fourier Transforms. WProjectFT does
// Grid-based Fourier transforms.
// </etymology>
//
// <synopsis> 
// The <linkto class=SkyEquation>SkyEquation</linkto> needs to be able
// to perform Fourier transforms on visibility data. WProjectFT
// allows efficient Fourier Transform processing using a 
// <linkto class=VisBuffer>VisBuffer</linkto> which encapsulates
// a chunk of visibility (typically all baselines for one time)
// together with all the information needed for processing
// (e.g. UVW coordinates).
//
// Gridding and degridding in WProjectFT are performed using a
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

class WProjectFT : public FTMachine {
public:

  // Constructor: cachesize is the size of the cache in words
  // (e.g. a few million is a good number), tilesize is the
  // size of the tile used in gridding (cannot be less than
  // 12, 16 works in most cases). 
  // <group>
  WProjectFT(
	   int nFacets, long cachesize, int tilesize=16, 
	   bool usezero=true, bool useDoublePrec=false, const double minW=-1.0, const double maxW=-1.0, const double rmsW=-1.0);
  //Constructor without tangent direction
  WProjectFT(int nFacets, casacore::MPosition mLocation,
	     long cachesize, int tilesize=16, 
	     bool usezero=true, float padding=1.0, bool useDoublePrec=false, const double minW=-1.0, const double maxW=-1.0, const double rmsW=-1.0);
  //Deprecated no longer need ms in constructor
  WProjectFT(
	     int nFacets, casacore::MDirection mTangent, casacore::MPosition mLocation,
	     long cachesize, int tilesize=16, 
	     bool usezero=true, float padding=1.0, bool useDoublePrec=false, const double minW=-1.0, const double maxW=-1.0, const double rmsW=-1.0);
  // </group>

  // Construct from a casacore::Record containing the WProjectFT state
  WProjectFT(const casacore::RecordInterface& stateRec);

  // Copy constructor
  WProjectFT(const WProjectFT &other);

  // Assignment operator
  WProjectFT &operator=(const WProjectFT &other);

  ~WProjectFT();

  //clone to FTMachine pointer
  virtual FTMachine* cloneFTM();
  // Initialize transform to Visibility plane using the image
  // as a template. The image is loaded and Fourier transformed.
  void initializeToVis(casacore::ImageInterface<casacore::Complex>& image,
		       const VisBuffer& vb);
  // This version returns the gridded vis...should be used in conjunction 
  
  // Finalize transform to Visibility plane: flushes the image
  // cache and shows statistics if it is being used.
  void finalizeToVis();

  // Initialize transform to Sky plane: initializes the image
  void initializeToSky(casacore::ImageInterface<casacore::Complex>& image,  casacore::Matrix<float>& weight,
		       const VisBuffer& vb);

  // Finalize transform to Sky plane: flushes the image
  // cache and shows statistics if it is being used. DOES NOT
  // DO THE FINAL TRANSFORM!
  void finalizeToSky();

  // Get actual coherence from grid by degridding
  void get(VisBuffer& vb, int row=-1);


  // Put coherence to grid by gridding.
  void put(const VisBuffer& vb, int row=-1, bool dopsf=false,
	   FTMachine::Type type=FTMachine::OBSERVED);

  // Make the entire image
  void makeImage(FTMachine::Type type,
		 VisSet& vs,
		 casacore::ImageInterface<casacore::Complex>& image,
		 casacore::Matrix<float>& weight);
  
  // Get the final image: do the Fourier transform and
  // grid-correct, then optionally normalize by the summed weights
  casacore::ImageInterface<casacore::Complex>& getImage(casacore::Matrix<float>&, bool normalize=true);
  virtual void normalizeImage(casacore::Lattice<casacore::Complex>& /*skyImage*/,
			      const casacore::Matrix<double>& /*sumOfWts*/,
			      casacore::Lattice<float>& /*sensitivityImage*/,
			      bool /*fftNorm*/)
    {throw(casacore::AipsError("WProjectFT::normalizeImage() called"));}
 
  // Get the final weights image
  void getWeightImage(casacore::ImageInterface<float>&, casacore::Matrix<float>&);

  // Save and restore the WProjectFT to and from a record
  bool toRecord(casacore::String& error, casacore::RecordInterface& outRec, 
		bool withImage=false, const casacore::String diskimage="");
  bool fromRecord(casacore::String& error, const casacore::RecordInterface& inRec);
  
  // Can this FTMachine be represented by Fourier convolutions?
  bool isFourier() {return true;}


  // Return name of this machine

  casacore::String name() const;

  // Copy convolution function etc to another FT machine
  // necessary if ft and ift are distinct but can share convfunctions

  void setConvFunc(std::shared_ptr<WPConvFunc>& pbconvFunc);
  std::shared_ptr<WPConvFunc>& getConvFunc();
  virtual void setMiscInfo(const int qualifier){(void)qualifier;};
  virtual void ComputeResiduals(VisBuffer& /*vb*/, bool /*useCorrected*/) {};

  //Helper function to calculate min, max, rms of W in the data set
  static void wStat(ROVisibilityIterator& vi, double& minW, double& maxW, double& rmsW); 


protected:

  // Padding in FFT
  float padding_p;

  int nint(double val) {return int(floor(val+0.5));};

  // Find the convolution function
  void findConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
			const VisBuffer& vb);

  int nWPlanes_p;

  // Get the appropriate data pointer
  casacore::Array<casacore::Complex>* getDataPointer(const casacore::IPosition&, bool);

  void ok();

  void init();

  void prepGridForDegrid();
  // Is this record on Grid? check both ends. This assumes that the
  // ends bracket the middle
  //casacore::Bool recordOnGrid(const VisBuffer& vb, casacore::Int rownr) const;

  /////for openmp sectioning
  void   findGridSector(const int& nxp, const int& nyp, const int& ixsub, const int& iysub, const int& minx, const int& miny, const int& icounter, int& x0, int& y0, int& nxsub, int& nysub, const bool linear); 
  ///
  void tweakGridSector(const int& nx, const int& ny, const int& ixsub, const int& iysub, casacore::Vector<int>& x0, casacore::Vector<int>& y0, casacore::Vector<int>&  nxsub, casacore::Vector<int>& nysub);

  // Image cache
  casacore::LatticeCache<casacore::Complex> * imageCache;

  // Sizes
  long cachesize;
  int tilesize;

  // Gridder
  casacore::ConvolveGridder<double, casacore::Complex>* gridder;

  // Is this tiled?
  bool isTiled;

  // casacore::Array lattice
  std::shared_ptr<casacore::Lattice<casacore::Complex> > arrayLattice;

  // Lattice. For non-tiled gridding, this will point to arrayLattice,
  //  whereas for tiled gridding, this points to the image
  std::shared_ptr<casacore::Lattice<casacore::Complex> > lattice;

  float maxAbsData;

  // Useful IPositions
  casacore::IPosition centerLoc, offsetLoc;

  // Image Scaling and offset
  casacore::Vector<double> uvScale, uvOffset;
  double savedWScale_p;


  // Grid/degrid zero spacing points?
  bool usezero_p;

  casacore::Cube<casacore::Complex> convFunc;
  int convSampling;
  int convSize;
  casacore::Vector<int> convSupport;

  casacore::Vector<int> convSizes_p;


  int wConvSize;

  int lastIndex_p;

  int getIndex(const casacore::MSPointingColumns& mspc, const double& time,
	       const double& interval);

  casacore::String machineName_p;

  std::shared_ptr<WPConvFunc> wpConvFunc_p;
  double timemass_p, timegrid_p, timedegrid_p;
  double minW_p, maxW_p, rmsW_p;
  casacore::Vector<int> xsect_p, ysect_p, nxsect_p, nysect_p;
};

} //# NAMESPACE CASA - END

#endif
