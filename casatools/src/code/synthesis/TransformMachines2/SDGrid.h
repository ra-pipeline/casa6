#include <memory>
//# SDGrid.h: Definition for SDGrid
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#ifndef SYNTHESIS_SDGRID_H
#define SYNTHESIS_SDGRID_H

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/measures/Measures/Measure.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <synthesis/TransformMachines2/FTMachine.h>
#include <synthesis/TransformMachines2/SkyJones.h>
#include <synthesis/Utilities/SDPosInterpolator.h>

namespace casa { //# NAMESPACE CASA - BEGIN

namespace refim { //# namespace for imaging refactor

// <summary> An FTMachine for Gridding Single Dish data
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class=FTMachine>FTMachine</linkto> module
//   <li> <linkto class=SkyEquation>SkyEquation</linkto> module
//   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
// </prerequisite>
//
// <etymology>
// FTMachine is a Machine for Fourier Transforms. SDGrid does
// Single Dish gridding in a similar way
// </etymology>
//
// <synopsis>
// The <linkto class=SkyEquation>SkyEquation</linkto> needs to be able
// to perform Fourier transforms on visibility data and to grid
// single dish data.
// SDGrid allows efficient Single Dish processing using a
// <linkto class=VisBuffer>VisBuffer</linkto> which encapsulates
// a chunk of visibility (typically all baselines for one time)
// together with all the information needed for processing
// (e.g. direction coordinates).
//
// Gridding and degridding in SDGrid are performed using a
// novel sort-less algorithm. In this approach, the gridded plane is
// divided into small patches, a cache of which is maintained in memory
// using a general-purpose <linkto class=casacore::LatticeCache>LatticeCache</linkto> class. As the (time-sorted)
// visibility data move around slowly in the image plane, patches are
// swapped in and out as necessary. Thus, optimally, one would keep at
// least one patch per scan line of data.
//
// A grid cache is defined on construction. If the gridded image plane is smaller
// than this, it is kept entirely in memory and all gridding and
// degridding is done entirely in memory. Otherwise a cache of tiles is
// kept an paged in and out as necessary. Optimally the cache should be
// big enough to hold all polarizations and frequencies for one
// complete scan line.
// The paging rate will then be small. As the cache size is
// reduced below this critical value, paging increases. The algorithm will
// work for only one patch but it will be very slow!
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

class SDGrid final : public FTMachine {
public:

  // Constructor: cachesize is the size of the cache in words
  // (e.g. a few million is a good number), tilesize is the
  // size of the tile used in gridding (cannot be less than
  // 12, 16 works in most cases), and convType is the type of
  // gridding used (SF is prolate spheriodal wavefunction,
  // and BOX is plain box-car summation). mLocation is
  // the position to be used in some phase rotations. If
  // mTangent is specified then the uvw rotation is done for
  // that location iso the image center. userSupport is to allow
  // larger support for the convolution if the user wants it ..-1 will
  // use the default  i.e 1 for BOX and 3 for others
  // USEIMAGINGWEIGHT
  // The parameter useImagingWeight in the constructors is to explicitly
  // use vb.imagingweight while gridding,
  // When doing just SD imaging then setting it to false is fine (in fact recommended as vb.imagingweight
  // is set to zero if any pol is flagged this may change later .....today being 2014/08/06)
  // when using it in conjuction with interferometer gridding then set useImagingWeight to true
  // this is to allow for proper non natural weighting scheme while imaging
  // <group>
  SDGrid(SkyJones& sj, int cachesize, int tilesize,
	 casacore::String convType="BOX", int userSupport=-1, bool useImagingWeight=false);
  SDGrid(casacore::MPosition& ml, SkyJones& sj, int cachesize,
	 int tilesize, casacore::String convType="BOX", int userSupport=-1,
	 float minweight=0., bool clipminmax=false, bool useImagingWeight=false);
  SDGrid(int cachesize, int tilesize,
	 casacore::String convType="BOX", int userSupport=-1, bool useImagingWeight=false);
  SDGrid(casacore::MPosition& ml, int cachesize, int tilesize,
	 casacore::String convType="BOX", int userSupport=-1, float minweight=0., bool clipminmax=false,
	 bool useImagingWeight=false);
  SDGrid(casacore::MPosition& ml, int cachesize, int tilesize,
	 casacore::String convType="TGAUSS", float truncate=-1.0,
	 float gwidth=0.0, float jwidth=0.0, float minweight=0., bool clipminmax=false,
	 bool useImagingWeight=false);
  // </group>

  // Copy constructor
  SDGrid(const SDGrid &other);

  // Assignment operator
  SDGrid &operator=(const SDGrid &other);

  ~SDGrid();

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

  // Finalize transform to Sky plane: flushes the image
  // cache and shows statistics if it is being used. DOES NOT
  // DO THE FINAL TRANSFORM!
  void finalizeToSky();

  // Get actual coherence from grid by degridding
  void get(vi::VisBuffer2& vb, int row=-1);

  // Put coherence to grid by gridding.
  void put(const vi::VisBuffer2& vb, int row=-1, bool dopsf=false,
	   FTMachine::Type type=FTMachine::OBSERVED);

  // Make the entire image using a ROVisIter...
  // This is an overload for FTMachine version as
  //SDGrid now does everything in memory
  // so for large cube ..proceed by slices that fit in memory here.
  virtual void makeImage(FTMachine::Type type,
			 vi::VisibilityIterator2& vi,
			 casacore::ImageInterface<casacore::Complex>& image,
			 casacore::Matrix<float>& weight);

  // Get the final image:
  //  optionally normalize by the summed weights
  casacore::ImageInterface<casacore::Complex>& getImage(casacore::Matrix<float>&, bool normalize=true);
  virtual void normalizeImage(casacore::Lattice<casacore::Complex>& /*skyImage*/,
			      const casacore::Matrix<double>& /*sumOfWts*/,
			      casacore::Lattice<float>& /*sensitivityImage*/,
			      bool /*fftNorm*/)
    {throw(casacore::AipsError("SDGrid::normalizeImage() called"));}

  // SDGrid needs to fill weightimage
  virtual bool useWeightImage(){return true;};

  // Get the final weights image
  void getWeightImage(casacore::ImageInterface<float>&, casacore::Matrix<float>&);

  // Has this operator changed since the last application?
  virtual bool changed(const vi::VisBuffer2& vb);
  virtual void setMiscInfo(const int qualifier){(void)qualifier;};
  virtual void ComputeResiduals(vi::VisBuffer2& /*vb*/, bool /*useCorrected*/) {};

  // Interpolation-Conversion processing scheme
  enum class ConvertFirst {
    NEVER = 0,
    ALWAYS = 1,
    AUTO = 2
  };
  static const casacore::String & toString(const ConvertFirst convertFirst);
  static ConvertFirst fromString(const casacore::String & name);
  void setConvertFirst(const casacore::String &convertFirst);

  virtual casacore::String name() const;

private:
  bool isSD() const override {return true;}

  virtual void initUVWMachine(const vi::VisBuffer2& vb) override;

  // Find the Primary beam and convert it into a convolution buffer
  void findPBAsConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
			    const vi::VisBuffer2& vb);

  SkyJones* sj_p;

  // Get the appropriate data pointer
  casacore::Array<casacore::Complex>* getDataPointer(const casacore::IPosition&, bool);
  casacore::Array<float>* getWDataPointer(const casacore::IPosition&, bool);

  void ok();

  void init();

  // Image cache
  casacore::LatticeCache<casacore::Complex> * imageCache;
  casacore::LatticeCache<float> * wImageCache;

  // Sizes
  int cachesize, tilesize;

  // Is this tiled?
  bool isTiled;

  // Storage for weights
  casacore::ImageInterface<float>* wImage;

  // casacore::Array lattice
  casacore::Lattice<casacore::Complex> * arrayLattice;
  casacore::Lattice<float> * wArrayLattice;

  // Lattice. For non-tiled gridding, this will point to arrayLattice,
  //  whereas for tiled gridding, this points to the image
  casacore::Lattice<casacore::Complex>* lattice;
  casacore::Lattice<float>* wLattice;

  casacore::String convType;

  // Useful IPositions
  casacore::IPosition centerLoc, offsetLoc;

  // casacore::Array for non-tiled gridding
  casacore::Array<float> wGriddedData;


  casacore::DirectionCoordinate directionCoord;

  casacore::MDirection::Convert* pointingToImage;

  casacore::Vector<double> xyPos;
  //Original xypos of moving source
  casacore::Vector<double> xyPosMovingOrig_p;

  casacore::MDirection worldPosMeas;

  casacore::Cube<int> flags;

  casacore::Vector<float> convFunc;
  int convSampling;
  int convSize;
  int convSupport;
  int userSetSupport_p;

  float truncate_p;
  float gwidth_p;
  float jwidth_p;

  float minWeight_p;

  int lastIndex_p;
  casacore::Vector<int> lastIndexPerAnt_p;
  bool useImagingWeight_p;
  int lastAntID_p;
  int msId_p;

  bool isSplineInterpolationReady;
  SDPosInterpolator* interpolator;

  // for minmax clipping
  bool clipminmax_;
  casacore::Array<casacore::Complex> gmin_;
  casacore::Array<casacore::Complex> gmax_;
  casacore::Array<float> wmin_;
  casacore::Array<float> wmax_;
  casacore::Array<int> npoints_;
  void clipMinMax();

  // Interpolation-Conversion processing scheme
  ConvertFirst convertFirst;
  casacore::MSPointing ramPointingTable;
  std::shared_ptr<casacore::MSPointingColumns> ramPointingColumnsPtr;
  void convertPointingColumn(
          const MeasurementSet &ms,
          const MSPointingEnums::PredefinedColumns columnToConvert,
          const MDirection::Types directionRef
  );
  bool mustConvertPointingColumn(const casacore::MeasurementSet &ms);
  void handleNewMs(const MeasurementSet &ms, ImageInterface<Complex>& image);
  void handleNewMs(const casacore::MeasurementSet & ms,
                   std::shared_ptr<SIImageStore> imstore);

  int getIndex(const casacore::MSPointingColumns& mspc, const double& time,
	       const double& interval=-1.0, const int& antid=-1);

  bool getXYPos(const vi::VisBuffer2& vb, int row);

  //get the casacore::MDirection from a chosen column of pointing table
  casacore::MDirection directionMeas(const casacore::MSPointingColumns& mspc, const int& index);
  casacore::MDirection directionMeas(const casacore::MSPointingColumns& mspc, const int& index, const double& time);
  casacore::MDirection interpolateDirectionMeas(const casacore::MSPointingColumns& mspc, const double& time,
                                  const int& index, const int& index1, const int& index2);

  void pickWeights(const vi::VisBuffer2&vb, casacore::Matrix<float>& weight);

  //for debugging
  //FILE *pfile;
};

} //End of namespace refim
} //# NAMESPACE CASA - END

#endif
