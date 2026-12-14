#include <string>
#include <memory>
//# SDGrid.cc: Implementation of SDGrid class
//# Copyright (C) 1997,1998,1999,2000,2001,2002,2003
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
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/MatrixIter.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/casa/Quanta/UnitMap.h>
#include <casacore/casa/Quanta/UnitVal.h>
#include <sstream>
#include <casacore/casa/Utilities/Assert.h>

#include <components/ComponentModels/ConstantSpectrum.h>
#include <components/ComponentModels/Flux.h>
#include <components/ComponentModels/PointShape.h>

#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/Projection.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>

#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>

#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/lattices/Lattices/SubLattice.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LRegions/LCBox.h>

#include <casacore/measures/Measures/Stokes.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <msvis/MSVis/StokesVector.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <casacore/scimath/Mathematics/RigidVector.h>
#include <synthesis/TransformMachines2/SDGrid.h>
#include <synthesis/TransformMachines2/SkyJones.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>

#include <casacore/tables/TaQL/TableParse.h>

using namespace casacore;
namespace casa {
namespace refim {//# namespace for imaging refactor

SDGrid::SDGrid(SkyJones& sj, int icachesize, int itilesize,
	       std::string iconvType, int userSupport, bool useImagingWeight)
  : FTMachine(), sj_p(&sj), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport),
    truncate_p(-1.0), gwidth_p(0.0), jwidth_p(0.0),
    minWeight_p(0.), lastIndexPerAnt_p(), useImagingWeight_p(useImagingWeight), lastAntID_p(-1), msId_p(-1),
    isSplineInterpolationReady(false), interpolator(0), clipminmax_(false)
{
  lastIndex_p=0;
}

SDGrid::SDGrid(MPosition& mLocation, SkyJones& sj, int icachesize, int itilesize,
	       std::string iconvType, int userSupport, float minweight, bool clipminmax, bool useImagingWeight)
  : FTMachine(), sj_p(&sj), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport),
    truncate_p(-1.0), gwidth_p(0.0),  jwidth_p(0.0),
    minWeight_p(minweight), lastIndexPerAnt_p(), useImagingWeight_p(useImagingWeight), lastAntID_p(-1), msId_p(-1),
    isSplineInterpolationReady(false), interpolator(0), clipminmax_(clipminmax)
{
  mLocation_p=mLocation;
  lastIndex_p=0;
}

SDGrid::SDGrid(int icachesize, int itilesize,
	       std::string iconvType, int userSupport, bool useImagingWeight)
  : FTMachine(), sj_p(0), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport),
    truncate_p(-1.0), gwidth_p(0.0), jwidth_p(0.0),
    minWeight_p(0.), lastIndexPerAnt_p(), useImagingWeight_p(useImagingWeight), lastAntID_p(-1), msId_p(-1),
    isSplineInterpolationReady(false), interpolator(0), clipminmax_(false)
{
  lastIndex_p=0;
}

SDGrid::SDGrid(MPosition &mLocation, int icachesize, int itilesize,
	       std::string iconvType, int userSupport, float minweight, bool clipminmax, bool useImagingWeight)
  : FTMachine(), sj_p(0), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport),
    truncate_p(-1.0), gwidth_p(0.0), jwidth_p(0.0),
    minWeight_p(minweight), lastIndexPerAnt_p(), useImagingWeight_p(useImagingWeight), lastAntID_p(-1),
    msId_p(-1),
    isSplineInterpolationReady(false), interpolator(0), clipminmax_(clipminmax)
{
  mLocation_p=mLocation;
  lastIndex_p=0;
}

SDGrid::SDGrid(MPosition &mLocation, int icachesize, int itilesize,
	       std::string iconvType, float truncate, float gwidth, float jwidth,
	       float minweight, bool clipminmax, bool useImagingWeight)
  : FTMachine(), sj_p(0), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(-1),
    truncate_p(truncate), gwidth_p(gwidth), jwidth_p(jwidth),
    minWeight_p(minweight), lastIndexPerAnt_p(), useImagingWeight_p(useImagingWeight), lastAntID_p(-1), msId_p(-1),
    isSplineInterpolationReady(false), interpolator(0), clipminmax_(clipminmax)
{
  mLocation_p=mLocation;
  lastIndex_p=0;
}


//----------------------------------------------------------------------
SDGrid& SDGrid::operator=(const SDGrid& other)
{
  if(this!=&other) {
     //Do the base parameters
    FTMachine::operator=(other);
    sj_p=other.sj_p;
    imageCache=other.imageCache;
    wImage=other.wImage;
    wImageCache=other.wImageCache;
    cachesize=other.cachesize;
    tilesize=other.tilesize;
    isTiled=other.isTiled;
    lattice=other.lattice;
    arrayLattice=other.arrayLattice;
    wLattice=other.wLattice;
    wArrayLattice=other.wArrayLattice;
    convType=other.convType;
    if(other.wImage !=0)
      wImage=(TempImage<float> *)other.wImage->cloneII();
    else
      wImage=0;
    pointingDirCol_p=other.pointingDirCol_p;
    pointingToImage=0;
    xyPos.resize();
    xyPos=other.xyPos;
    xyPosMovingOrig_p=other.xyPosMovingOrig_p;
    convFunc.resize();
    convFunc=other.convFunc;
    convSampling=other.convSampling;
    convSize=other.convSize;
    convSupport=other.convSupport;
    userSetSupport_p=other.userSetSupport_p;
    lastIndex_p=0;
    lastIndexPerAnt_p=0;
    lastAntID_p=-1;
    msId_p=-1;
    useImagingWeight_p=other.useImagingWeight_p;
    clipminmax_=other.clipminmax_;
  };
  return *this;
};

std::string SDGrid::name() const{
    return std::string("SDGrid");
}

//----------------------------------------------------------------------
// Odds are that it changed.....
bool SDGrid::changed(const vi::VisBuffer2& /*vb*/) {
  return false;
}

//----------------------------------------------------------------------
SDGrid::SDGrid(const SDGrid& other):FTMachine()
{
  operator=(other);
}

#define NEED_UNDERSCORES
#if defined(NEED_UNDERSCORES)
#define grdsf grdsf_
#define grdgauss grdgauss_
#define grdjinc1 grdjinc1_
#endif

extern "C" {
    void grdsf(double*, double*);
    void grdgauss(double*, double*, double*);
    void grdjinc1(double*, double*, int*, double*);
}

//----------------------------------------------------------------------
void SDGrid::init() {

    // FIXME: don't mess with parent's class logger
    // unless you make sure you reset it to it's original state
    // when you are done
    logIO() << LogOrigin("SDGrid", "init")  << LogIO::NORMAL;

    //pfile = fopen("ptdata.txt","w");

    ok();

    { // Initialize members
        isTiled = false;

        nx    = image->shape()(0);
        ny    = image->shape()(1);
        npol  = image->shape()(2);
        nchan = image->shape()(3);

        sumWeight.resize(npol, nchan);

        // Set up image cache needed for gridding.
        if (imageCache) delete imageCache;
        imageCache = 0;

        // Initialize weight image
        if (wImage) delete wImage;
        wImage = 0;
        wImage = new TempImage<float>(
            image->shape(),
            image->coordinates()
        );
    }

    { // Compute Convolution Function
        convType = downcase(convType);
        logIO() << LogIO::NORMAL2
                << "Convolution function: " << convType
                << LogIO::POST;

        if (convType == "pb") {  // Primary Beam: do nothing
            //cerr << "CNVFunc " << convFunc << endl;
        }
        else if (convType == "box") { // Box Function
            convSupport = (userSetSupport_p >= 0) ? userSetSupport_p : 0;
            logIO() << LogIO::NORMAL2
                    << "Support: " << convSupport << " pixels"
                    << LogIO::POST;

            convSampling = 100;
            convSize = convSampling*(2*convSupport+2);
            convFunc.resize(convSize);
            convFunc = 0.0;
            for (int i=0; i<convSize/2; i++) {
                convFunc(i) = 1.0;
            }
        }
        else if (convType == "sf") { // Prolate Spheroidal Wave Function
            convSupport = (userSetSupport_p >= 0) ? userSetSupport_p : 3;
            logIO() << LogIO::NORMAL2
                    << "Support: " << convSupport << " pixels"
                    << LogIO::POST;

            // FIXME: why 100 ?
            convSampling = 100;
            convSize = convSampling*(2*convSupport + 2);
            convFunc.resize(convSize);
            convFunc = 0.0;
            for (int i=0; i<convSampling*convSupport; i++) {
                double nu = double(i)/double(convSupport*convSampling);
                double val;
                grdsf(&nu, &val);
                convFunc(i) = (1.0-nu*nu)*val;
            }
        }
        else if (convType == "gauss") { // Gauss function
            // default is b=1.0 (Mangum et al. 2007)
            // FIXME: how does b=1.0 relate to current code ?
            double hwhm = (gwidth_p > 0.0) ? double(gwidth_p) : sqrt(log(2.0));

            float truncate = (truncate_p >= 0.0) ? truncate_p : 3.0 * hwhm;
            convSampling = 100;
            int itruncate = (int)(truncate*double(convSampling) + 0.5);

            logIO() << LogIO::NORMAL2
                    << "hwhm=" << hwhm
                    << LogIO::POST;

            logIO() << LogIO::NORMAL2
                    << "itruncate=" << itruncate
                    << LogIO::POST;

            convSupport = (int)(truncate);
            convSupport += ((truncate - (float)convSupport) > 0.0) ? 1 : 0;

            convSize = convSampling*(2*convSupport + 2);

            convFunc.resize(convSize);
            convFunc = 0.0;
            double val, x;
            for (int i=0; i<=itruncate; i++) {
                x = double(i)/double(convSampling);
                grdgauss(&hwhm, &x, &val);
                convFunc(i)=val;
            }

            //     String outfile = convType + ".dat";
            //     ofstream ofs(outfile.c_str());
            //     for (Int i = 0 ; i < convSize ; i++) {
            //       ofs << i << " " << convFunc[i] << endl;
            //     }
            //     ofs.close();

        }
        else if (convType == "gjinc") { // Gauss * Jinc function
            // default is b=2.52, c=1.55 (Mangum et al. 2007)
            double hwhm = (gwidth_p > 0.0) ? double(gwidth_p) : sqrt(log(2.0))*2.52;
            double c = (jwidth_p > 0.0) ? double(jwidth_p) : 1.55;
            convSampling = 100;
            int itruncate=(int)(truncate_p*double(convSampling) + 0.5);

            logIO() << LogIO::NORMAL2
                    << "hwhm=" << hwhm
                    << LogIO::POST;
            logIO() << LogIO::NORMAL2
                    << "c=" << c
                    << LogIO::POST;
            logIO() << LogIO::NORMAL2
                    << "itruncate=" << itruncate
                    << LogIO::POST;

            float convSupportF = (truncate_p >= 0.0) ? truncate_p : (2*c);
            convSupport = (int)convSupportF;
            convSupport += (((convSupportF-(float)convSupport) > 0.0) ? 1 : 0);
            convSize = convSampling*(2*convSupport + 2);

            convFunc.resize(convSize);
            convFunc = 0.0;
            double x, val1, val2;
            int normalize = 1;

            if (itruncate >= 0) {
                for (int i=0 ; i<itruncate; i++) {
                    x = double(i) / double(convSampling);
                    grdgauss(&hwhm, &x, &val1);
                    grdjinc1(&c, &x, &normalize, &val2);
                    convFunc(i) = val1 * val2;
                }
            }
            else { // default is to truncate at first null
                for (int i=0; i<convSize; i++) {
                    x = double(i) / double(convSampling);
                    grdjinc1(&c, &x, &normalize, &val2);
                    if (val2 <= 0.0) {
                        logIO() << LogIO::NORMAL3
                                << "convFunc is automatically truncated at radius " << x
                                << LogIO::POST;
                        break;
                    }
                    grdgauss(&hwhm, &x, &val1);
                    convFunc(i) = val1 * val2;
                }
            }

            //    String outfile = convType + ".dat";
            //    ofstream ofs(outfile.c_str());
            //    for (Int i = 0 ; i < convSize ; i++) {
            //      ofs << i << " " << convFunc[i] << endl;
            //    }
            //    ofs.close();

        }
        else { // Throw exception
            logIO_p << "Unknown convolution function: " << convType
                    << LogIO::EXCEPTION;
        }
    }

}

// This is nasty, we should use CountedPointers here.
SDGrid::~SDGrid() {
  //fclose(pfile);
  if (imageCache) delete imageCache; imageCache = 0;
  if (arrayLattice) delete arrayLattice; arrayLattice = 0;
  if (wImage) delete wImage; wImage = 0;
  if (wImageCache) delete wImageCache; wImageCache = 0;
  if (wArrayLattice) delete wArrayLattice; wArrayLattice = 0;
  if (interpolator) delete interpolator; interpolator = 0;
}

void SDGrid::initUVWMachine(const vi::VisBuffer2& vb) {
    // UVWMachine is not necessary for single dish imaging
    if (uvwMachine_p) delete uvwMachine_p; uvwMachine_p = 0;
    phaseShifter_p.reset();

    doUVWRotation_p=false;
}

void SDGrid::findPBAsConvFunction(const ImageInterface<Complex>& image,
				  const vi::VisBuffer2& vb) {

  // Get the coordinate system and increase the sampling by
  // a factor of ~ 100.
  CoordinateSystem coords(image.coordinates());

  // Set up the convolution function: make the buffer plenty
  // big so that we can trim it back
  convSupport=max(128, sj_p->support(vb, coords));

  convSampling=100;
  convSize=convSampling*convSupport;

  // Make a one dimensional image to calculate the
  // primary beam. We oversample this by a factor of
  // convSampling.
  int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
  AlwaysAssert(directionIndex>=0, AipsError);
  DirectionCoordinate dc=coords.directionCoordinate(directionIndex);
  Vector<double> sampling;
  sampling = dc.increment();
  sampling*=1.0/double(convSampling);
  dc.setIncrement(sampling);

  // Set the reference value to the first pointing in the coordinate
  // system used in the POINTING table.
  {
    unsigned int row = 0;

    // reset lastAntID_p to use correct antenna position
    lastAntID_p = -1;

    const MSPointingColumns& act_mspc = vb.subtableColumns().pointing();
    bool nullPointingTable = (act_mspc.nrow() < 1);
    int pointIndex = -1;
    if (!nullPointingTable){
      //if(vb.newMS()) This thing is buggy...using msId change
      if (vb.msId() != msId_p) {
	lastIndex_p=0;
	if (lastIndexPerAnt_p.nelements() < (size_t)vb.nAntennas()) {
	  lastIndexPerAnt_p.resize(vb.nAntennas());
	}
	lastIndexPerAnt_p = 0;
	msId_p = vb.msId();
      }
      pointIndex = getIndex(act_mspc, vb.time()(row), -1.0, vb.antenna1()(row));
      if (pointIndex < 0)
	pointIndex = getIndex(act_mspc, vb.time()(row), vb.timeInterval()(row), vb.antenna1()(row));
    }
    if (!nullPointingTable && ((pointIndex < 0) || (pointIndex >= int(act_mspc.time().nrow())))) {
      std::ostringstream o;
      o << "Failed to find pointing information for time " <<
	MVTime(vb.time()(row)/86400.0);
      logIO_p << o.str() << LogIO::EXCEPTION;
    }

    MEpoch epoch(Quantity(vb.time()(row), "s"));
    if (!pointingToImage) {
      lastAntID_p = vb.antenna1()(row);
      MPosition pos = vb.subtableColumns().antenna().positionMeas()(lastAntID_p);
      //mFrame_p = MeasFrame(epoch, pos);
      (!mFrame_p.epoch()) ?  mFrame_p.set(epoch) : mFrame_p.resetEpoch(epoch);
      (!mFrame_p.position()) ? mFrame_p.set(pos) : mFrame_p.resetPosition(pos);
      if (!nullPointingTable) {
	worldPosMeas = directionMeas(act_mspc, pointIndex);
      } else {
	worldPosMeas = vb.direction1()(row);
      }

      // Make a machine to convert from the worldPosMeas to the output
      // Direction Measure type for the relevant frame
      MDirection::Ref outRef(dc.directionType(), mFrame_p);
      pointingToImage = new MDirection::Convert(worldPosMeas, outRef);
      if (!pointingToImage) {
	logIO_p << "Cannot make direction conversion machine" << LogIO::EXCEPTION;
      }

    } else {
      mFrame_p.resetEpoch(epoch);
      if (lastAntID_p != vb.antenna1()(row)) {
        logIO_p << LogIO::DEBUGGING
          << "updating antenna position. MS ID " << msId_p
          << ", last antenna ID " << lastAntID_p
          << " new antenna ID " << vb.antenna1()(row) << LogIO::POST;
	lastAntID_p = vb.antenna1()(row);
	MPosition pos = vb.subtableColumns().antenna().positionMeas()(lastAntID_p);
	mFrame_p.resetPosition(pos);
      }
    }

    if (!nullPointingTable) {
      worldPosMeas = (*pointingToImage)(directionMeas(act_mspc, pointIndex));
    } else {
      worldPosMeas = (*pointingToImage)(vb.direction1()(row));
    }
    delete pointingToImage;
    pointingToImage = 0;
  }

  directionCoord = coords.directionCoordinate(directionIndex);
  //make sure we use the same units
  worldPosMeas.set(dc.worldAxisUnits()(0));

  // Reference pixel may be modified in dc.setReferenceValue when
  // projection type is SFL. To take into account this effect,
  // keep original reference pixel here and subtract it from
  // the reference pixel after dc.setReferenceValue instead
  // of setting reference pixel to (0,0).
  Vector<double> const originalReferencePixel = dc.referencePixel();
  dc.setReferenceValue(worldPosMeas.getAngle().getValue());
  //Vector<Double> unitVec(2);
  //unitVec=0.0;
  //dc.setReferencePixel(unitVec);
  Vector<double> updatedReferencePixel = dc.referencePixel() - originalReferencePixel;
  dc.setReferencePixel(updatedReferencePixel);

  coords.replaceCoordinate(dc, directionIndex);

  IPosition pbShape(4, convSize, 2, 1, 1);
  IPosition start(4, 0, 0, 0, 0);

  TempImage<Complex> onedPB(pbShape, coords);

  onedPB.set(Complex(1.0, 0.0));

  AlwaysAssert(sj_p, AipsError);
  sj_p->apply(onedPB, onedPB, vb, 0);

  IPosition pbSlice(4, convSize, 1, 1, 1);
  Vector<float> tempConvFunc=real(onedPB.getSlice(start, pbSlice, true));
  // Find number of significant points
  unsigned int cfLen=0;
  for(unsigned int i=0;i<tempConvFunc.nelements();++i) {
    if(tempConvFunc(i)<1e-3) break;
    ++cfLen;
  }
  if(cfLen<1) {
    logIO() << LogIO::SEVERE
	    << "Possible problem in primary beam calculation: no points in gridding function"
	    << " - no points to be gridded on this image?" << LogIO::POST;
    cfLen=1;
  }
  Vector<float> trimConvFunc=tempConvFunc(Slice(0,cfLen-1,1));

  // Now fill in the convolution function vector
  convSupport=cfLen/convSampling;
  convSize=convSampling*(2*convSupport+2);
  convFunc.resize(convSize);
  convFunc=0.0;
  convFunc(Slice(0,cfLen-1,1))=trimConvFunc(Slice(0,cfLen-1,1));


}

// Initialize for a transform from the Sky domain. This means that
// we grid-correct, and FFT the image
void SDGrid::initializeToVis(ImageInterface<Complex>& iimage,
			     const vi::VisBuffer2& vb)
{
  image=&iimage;

  ok();

  init();

  if(convType=="pb") {
    findPBAsConvFunction(*image, vb);
  }

  // reset msId_p and lastAntID_p to -1
  // this is to ensure correct antenna position in getXYPos
  msId_p = -1;
  lastAntID_p = -1;

  // Initialize the maps for polarization and channel. These maps
  // translate visibility indices into image indices
  initMaps(vb);

  // First get the CoordinateSystem for the image and then find
  // the DirectionCoordinate
  CoordinateSystem coords=image->coordinates();
  int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
  AlwaysAssert(directionIndex>=0, AipsError);
  directionCoord=coords.directionCoordinate(directionIndex);
  /*if((image->shape().product())>cachesize) {
    isTiled=true;
  }
  else {
    isTiled=false;
    }*/
  isTiled=false;
  nx    = image->shape()(0);
  ny    = image->shape()(1);
  npol  = image->shape()(2);
  nchan = image->shape()(3);

  // If we are memory-based then read the image in and create an
  // ArrayLattice otherwise just use the PagedImage
  /*if(isTiled) {
    lattice=image;
    wLattice=wImage;
  }
  else*/
{
    // Make the grid the correct shape and turn it into an array lattice
    IPosition gridShape(4, nx, ny, npol, nchan);
    griddedData.resize(gridShape);
    griddedData = Complex(0.0);

    wGriddedData.resize(gridShape);
    wGriddedData = 0.0;

    if(arrayLattice) delete arrayLattice; arrayLattice=0;
    arrayLattice = new ArrayLattice<Complex>(griddedData);

    if(wArrayLattice) delete wArrayLattice; wArrayLattice=0;
    wArrayLattice = new ArrayLattice<float>(wGriddedData);
    wArrayLattice->set(0.0);
    wLattice=wArrayLattice;

    // Now find the SubLattice corresponding to the image
    IPosition blc(4, (nx-image->shape()(0)+(nx%2==0))/2, (ny-image->shape()(1)+(ny%2==0))/2, 0, 0);
    IPosition stride(4, 1);
    IPosition trc(blc+image->shape()-stride);
    LCBox gridBox(blc, trc, gridShape);
    SubLattice<Complex> gridSub(*arrayLattice, gridBox, true);

    // Do the copy
    gridSub.copyData(*image);

    lattice=arrayLattice;
  }
  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(wLattice, AipsError);
}

void SDGrid::finalizeToVis()
{
  /*if(isTiled) {

    logIO() << LogOrigin("SDGrid", "finalizeToVis")  << LogIO::NORMAL;

    AlwaysAssert(imageCache, AipsError);
    AlwaysAssert(image, AipsError);
    ostringstream o;
    imageCache->flush();
    imageCache->showCacheStatistics(o);
    logIO() << o.str() << LogIO::POST;
    }*/
  if(pointingToImage) delete pointingToImage; pointingToImage=0;
}


// Initialize the FFT to the Sky.
// Here we have to setup and initialize the grid.
void SDGrid::initializeToSky(ImageInterface<Complex>& iimage,
			     Matrix<float>& weight, const vi::VisBuffer2& vb)
{
  // image always points to the image
  image=&iimage;

  ok();

  init();

  if(convType=="pb") {
    findPBAsConvFunction(*image, vb);
  }

  // reset msId_p and lastAntID_p to -1
  // this is to ensure correct antenna position in getXYPos
  msId_p = -1;
  lastAntID_p = -1;

  // Initialize the maps for polarization and channel. These maps
  // translate visibility indices into image indices
  initMaps(vb);
  //cerr << "ToSky cachesize " << cachesize << " im shape " << (image->shape().product()) << endl;
  /*if((image->shape().product())>cachesize) {
    isTiled=true;
  }
  else {
    isTiled=false;
  }
  */
  //////////////No longer using isTiled
  isTiled=false;
  nx    = image->shape()(0);
  ny    = image->shape()(1);
  npol  = image->shape()(2);
  nchan = image->shape()(3);

  sumWeight=0.0;
  weight.resize(sumWeight.shape());
  weight=0.0;

  // First get the CoordinateSystem for the image and then find
  // the DirectionCoordinate
  CoordinateSystem coords=image->coordinates();
  int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
  AlwaysAssert(directionIndex>=0, AipsError);
  directionCoord=coords.directionCoordinate(directionIndex);

  // Initialize for in memory or to disk gridding. lattice will
  // point to the appropriate Lattice, either the ArrayLattice for
  // in memory gridding or to the image for to disk gridding.
  /*if(isTiled) {
    imageCache->flush();
    image->set(Complex(0.0));
    lattice=image;
    wLattice=wImage;
  }
  else*/
  {
    IPosition gridShape(4, nx, ny, npol, nchan);
    logIO() << LogOrigin("SDGrid", "initializeToSky", WHERE) << LogIO::DEBUGGING
        << "gridShape = " << gridShape << LogIO::POST;
    griddedData.resize(gridShape);
    griddedData=Complex(0.0);
    if(arrayLattice) delete arrayLattice; arrayLattice=0;
    arrayLattice = new ArrayLattice<Complex>(griddedData);
    lattice=arrayLattice;
    wGriddedData.resize(gridShape);
    wGriddedData=0.0;
    if(wArrayLattice) delete wArrayLattice; wArrayLattice=0;
    wArrayLattice = new ArrayLattice<float>(wGriddedData);
    wLattice=wArrayLattice;

    // clipping related stuff
    if (clipminmax_) {
      gmin_.resize(gridShape);
      gmin_ = Complex(FLT_MAX);
      gmax_.resize(gridShape);
      gmax_ = Complex(-FLT_MAX);
      wmin_.resize(gridShape);
      wmin_ = 0.0f;
      wmax_.resize(gridShape);
      wmax_ = 0.0f;
      npoints_.resize(gridShape);
      npoints_ = 0;
    }
  }
  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(wLattice, AipsError);
}

void SDGrid::finalizeToSky()
{

  // Now we flush the cache and report statistics
  // For memory based, we don't write anything out yet.
  /*if(isTiled) {
    logIO() << LogOrigin("SDGrid", "finalizeToSky")  << LogIO::NORMAL;

    AlwaysAssert(image, AipsError);
    AlwaysAssert(imageCache, AipsError);
    imageCache->flush();
    ostringstream o;
    imageCache->showCacheStatistics(o);
    logIO() << o.str() << LogIO::POST;
  }
  */

  if(pointingToImage) delete pointingToImage; pointingToImage=0;
}

Array<Complex>* SDGrid::getDataPointer(const IPosition& centerLoc2D,
				       bool readonly) {
  Array<Complex>* result;
  // Is tiled: get tiles and set up offsets
  centerLoc(0)=centerLoc2D(0);
  centerLoc(1)=centerLoc2D(1);
  result=&imageCache->tile(offsetLoc, centerLoc, readonly);
  return result;
}
Array<float>* SDGrid::getWDataPointer(const IPosition& centerLoc2D,
				      bool readonly) {
  Array<float>* result;
  // Is tiled: get tiles and set up offsets
  centerLoc(0)=centerLoc2D(0);
  centerLoc(1)=centerLoc2D(1);
  result=&wImageCache->tile(offsetLoc, centerLoc, readonly);
  return result;
}

#define NEED_UNDERSCORES
#if defined(NEED_UNDERSCORES)
#define ggridsd ggridsd_
#define dgridsd dgridsd_
#define ggridsdclip ggridsdclip_
#endif

extern "C" { // Gridders interfaces
    void ggridsd(
            double*,
            const Complex*,
            int*,
            int*,
            int*,
            const int*,
            const int*,
            const float*,
            int*,
            int*,
            Complex*,
            float*,
            int*,
            int*,
            int*,
            int*,
            int*,
            int*,
            float*,
            int*,
            int*,
            double*
    );
    void ggridsdclip(
            double*,
            const Complex*,
            int*,
            int*,
            int*,
            const int*,
            const int*,
            const float*,
            int*,
            int*,
            Complex*,
            float*,
            int*,
            Complex*,
            float*,
            Complex*,
            float*,
            int*,
            int*,
            int *,
            int *,
            int*,
            int*,
            float*,
            int*,
            int*,
            double*
    );
    void dgridsd(
            double*,
            Complex*,
            int*,
            int*,
            const int*,
            const int*,
            int*,
            int*,
            const Complex*,
            int*,
            int*,
            int *,
            int *,
            int*,
            int*,
            float*,
            int*,
            int*
    );
}

void SDGrid::put(const vi::VisBuffer2& vb, int row, bool dopsf,
     FTMachine::Type type)
{
  LogIO os(LogOrigin("SDGrid", "put"));

  gridOk(convSupport);

  // There is no channel mapping cache in VI/VB2 version of FTMachine
  // Perform matchChannel everytime
  matchChannel(vb);

  // No point in reading data if its not matching in frequency
  if (max(chanMap)==-1) return;

  Matrix<float> imagingweight;
  //imagingweight=&(vb.imagingWeight());
  pickWeights(vb, imagingweight);

  if (type==FTMachine::PSF || type==FTMachine::COVERAGE) dopsf=true;
  if (dopsf) type=FTMachine::PSF;
  Cube<Complex> data;
  Cube<int> flags; //Fortran gridder need the flag as ints
  Matrix<float> elWeight;
  interpolateFrequencyTogrid(vb, imagingweight,data, flags, elWeight, type);
  //cerr << "number of rows " << vb.nRow()
  //     << " data shape " << data.shape() << endl;
  bool iswgtCopy;
  const float *wgtStorage;
  wgtStorage=elWeight.getStorage(iswgtCopy);
  bool isCopy;
  const Complex *datStorage=0;
  if (!dopsf) datStorage=data.getStorage(isCopy);

  // If row is -1 then we pass through all rows
  int startRow, endRow, nRow;
  if (row==-1) {
    nRow=vb.nRows();
    startRow=0;
    endRow=nRow-1;
  } else {
    nRow=1;
    startRow=row;
    endRow=row;
  }

  Vector<int> rowFlags(vb.flagRow().nelements(), 0);
  for (int rownr=startRow; rownr<=endRow; rownr++) {
    if(vb.flagRow()(rownr)) rowFlags(rownr)=1;
  }

  // Take care of translation of Bools to Integer
  int idopsf = dopsf ? 1 : 0;

  { // Compute spectra pixel coordinates and call gridder
    // Make sure failed getXYPos does not fall on grid
    constexpr double kFarAway = -1e9;
    Matrix<double> xyPositions(2, endRow-startRow+1, kFarAway);
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      if (getXYPos(vb, rownr)) {
        xyPositions(0, rownr)=xyPos(0);
        xyPositions(1, rownr)=xyPos(1);
      }
    }
    { // Call gridder
      bool del;
      const IPosition& fs=flags.shape();
      std::vector<int> s(fs.begin(), fs.end());
      bool datCopy, wgtCopy;
      Complex * datStor=griddedData.getStorage(datCopy);
      float * wgtStor=wGriddedData.getStorage(wgtCopy);

      //Bool call_ggridsd = !clipminmax_ || dopsf;
      bool call_ggridsd = !clipminmax_;

      if (call_ggridsd) { // Call plain gridder

        ggridsd(
          xyPositions.getStorage(del),
          datStorage,
          &s[0],
          &s[1],
          &idopsf,
          flags.getStorage(del),
          rowFlags.getStorage(del),
          wgtStorage,
          &s[2],
          &row,
          datStor,
          wgtStor,
          &nx,
          &ny,
          &npol,
          &nchan,
          &convSupport,
          &convSampling,
          convFunc.getStorage(del),
          chanMap.getStorage(del),
          polMap.getStorage(del),
          sumWeight.getStorage(del)
        );

      } else { // Call clipping gridder
        bool gminCopy;
        Complex *gminStor = gmin_.getStorage(gminCopy);
        bool gmaxCopy;
        Complex *gmaxStor = gmax_.getStorage(gmaxCopy);
        bool wminCopy;
        float *wminStor = wmin_.getStorage(wminCopy);
        bool wmaxCopy;
        float *wmaxStor = wmax_.getStorage(wmaxCopy);
        bool npCopy;
        int *npStor = npoints_.getStorage(npCopy);

        ggridsdclip(
          xyPositions.getStorage(del),
          datStorage,
          &s[0],
          &s[1],
          &idopsf,
          flags.getStorage(del),
          rowFlags.getStorage(del),
          wgtStorage,
          &s[2],
          &row,
          datStor,
          wgtStor,
          npStor,
          gminStor,
          wminStor,
          gmaxStor,
          wmaxStor,
          &nx,
          &ny,
          &npol,
          &nchan,
          &convSupport,
          &convSampling,
          convFunc.getStorage(del),
          chanMap.getStorage(del),
          polMap.getStorage(del),
          sumWeight.getStorage(del)
        );

        gmin_.putStorage(gminStor, gminCopy);
        gmax_.putStorage(gmaxStor, gmaxCopy);
        wmin_.putStorage(wminStor, wminCopy);
        wmax_.putStorage(wmaxStor, wmaxCopy);
        npoints_.putStorage(npStor, npCopy);
      }
      griddedData.putStorage(datStor, datCopy);
      wGriddedData.putStorage(wgtStor, wgtCopy);
    }
  }

  { // Free memory
    if (!dopsf) data.freeStorage(datStorage, isCopy);

    elWeight.freeStorage(wgtStorage, iswgtCopy);
  }

}

void SDGrid::get(vi::VisBuffer2& vb, int row)
{
  LogIO os(LogOrigin("SDGrid", "get"));

  gridOk(convSupport);

  // If row is -1 then we pass through all rows
  int startRow, endRow, nRow;
  if (row==-1) {
    nRow=vb.nRows();
    startRow=0;
    endRow=nRow-1;
    // TODO: ask imager guru if commenting out the following line
    //       is safe for SDGrid
    //unnecessary zeroing
    //vb.modelVisCube()=Complex(0.0,0.0);
  } else {
    nRow=1;
    startRow=row;
    endRow=row;
    // TODO: ask imager guru if commenting out the following line
    //       is safe for SDGrid
    //unnecessary zeroing
    //vb.modelVisCube().xyPlane(row)=Complex(0.0,0.0);
  }

  // There is no channel mapping cache in VI/VB2 version of FTMachine
  // Perform matchChannel everytime
  matchChannel(vb);

  //No point in reading data if its not matching in frequency
  if(max(chanMap)==-1)
    return;
  Cube<Complex> data;
  Cube<int> flags;
  getInterpolateArrays(vb, data, flags);

  Complex *datStorage;
  bool isCopy;
  datStorage=data.getStorage(isCopy);
  // NOTE: with MS V2.0 the pointing could change per antenna and timeslot
  //
  Vector<int> rowFlags(vb.flagRow().nelements());
  rowFlags=0;
  for (int rownr=startRow; rownr<=endRow; rownr++) {
    if(vb.flagRow()(rownr)) rowFlags(rownr)=1;
    //single dish yes ?
    if(max(vb.uvw().column(rownr)) > 0.0) rowFlags(rownr)=1;
  }


  /*if(isTiled) {

    for (Int rownr=startRow; rownr<=endRow; rownr++) {

      if(getXYPos(vb, rownr)) {

	  // Get the tile
	IPosition centerLoc2D(2, Int(xyPos(0)), Int(xyPos(1)));
	Array<Complex>* dataPtr=getDataPointer(centerLoc2D, true);
	Int aNx=dataPtr->shape()(0);
	Int aNy=dataPtr->shape()(1);

	// Now use FORTRAN to do the gridding. Remember to
	// ensure that the shape and offsets of the tile are
	// accounted for.
	Bool del;
	Vector<Double> actualPos(2);
	for (Int i=0;i<2;i++) {
	  actualPos(i)=xyPos(i)-Double(offsetLoc(i));
	}
	//	IPosition s(data.shape());
	const IPosition& fs=data.shape();
	std::vector<Int> s(fs.begin(), fs.end());

	dgridsd(actualPos.getStorage(del),
		datStorage,
		&s[0],
		&s[1],
		flags.getStorage(del),
		rowFlags.getStorage(del),
		&s[2],
		&rownr,
		dataPtr->getStorage(del),
		&aNx,
		&aNy,
		&npol,
		&nchan,
		&convSupport,
		&convSampling,
		convFunc.getStorage(del),
		chanMap.getStorage(del),
		polMap.getStorage(del));
      }
    }
  }
  else*/
  {
    Matrix<double> xyPositions(2, endRow-startRow+1);
    xyPositions=-1e9;
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      if(getXYPos(vb, rownr)) {
	xyPositions(0, rownr)=xyPos(0);
	xyPositions(1, rownr)=xyPos(1);
      }
    }

    bool del;
    //    IPosition s(data.shape());
    const IPosition& fs=data.shape();
    std::vector<int> s(fs.begin(), fs.end());
    dgridsd(xyPositions.getStorage(del),
	    datStorage,
	    &s[0],
	    &s[1],
	    flags.getStorage(del),
	    rowFlags.getStorage(del),
	    &s[2],
	    &row,
	    griddedData.getStorage(del),
	    &nx,
	    &ny,
	    &npol,
	    &nchan,
	    &convSupport,
	    &convSampling,
	    convFunc.getStorage(del),
	    chanMap.getStorage(del),
	    polMap.getStorage(del));

    data.putStorage(datStorage, isCopy);
  }
  interpolateFrequencyFromgrid(vb, data, FTMachine::MODEL);
}


bool SDGrid::mustConvertPointingColumn(const MeasurementSet &ms)
{
  const auto havePointings = ms.pointing().nrow() > 0;
  if (not havePointings) return false;

  switch(convertFirst) {
    case ConvertFirst::ALWAYS: return true;
    case ConvertFirst::NEVER: return false;
    case ConvertFirst::AUTO:
      {
        const auto nPointings = ms.pointing().nrow();
        const auto nSelectedDataRows = ms.nrow();
        return nSelectedDataRows > nPointings ? true : false;
      }
    default:
      LogIO logger(LogOrigin("SDGrid", "mustConvertPointingColumn", WHERE));
      logger << "Bug ! Got unexpected value for SDGrid::convertFirst: "
             << int(convertFirst)
             << LogIO::EXCEPTION;
  }
  return false;
}

void SDGrid::convertPointingColumn(
        const MeasurementSet &ms,
        const MSPointingEnums::PredefinedColumns columnToConvert,
        const MDirection::Types directionRef)
{
  LogIO logger(LogOrigin("SDGrid", "convertPointingColumn"));

  const auto & nameOfColumnToConvert =
    MSPointing::columnName(columnToConvert);

  const auto & nameOfDirectionRef = MDirection::showType(directionRef);

  logger << "Converting POINTING table column: " << nameOfColumnToConvert
         << " to: " << nameOfDirectionRef
         << LogIO::POST;

  { // Check parameters
      using POINTING = MSPointingEnums::PredefinedColumns;
      // Column must be a direction column
      const auto isDirectionColumn = (
             columnToConvert == POINTING::DIRECTION
          or columnToConvert == POINTING::TARGET
          or columnToConvert == POINTING::POINTING_OFFSET
          or columnToConvert == POINTING::SOURCE_OFFSET
          or columnToConvert == POINTING::ENCODER
      );
      if (not isDirectionColumn) {
        logger << nameOfColumnToConvert << ": not a direction column"
               << LogIO::EXCEPTION;
      }
  }

  { // Copy Pointing table structure
      constexpr auto doNotCopyRows = true;
      ramPointingTable = ms.pointing().copyToMemoryTable(
          ms.pointing().tableName() +
          "." + MSPointing::columnName(columnToConvert) +
          "." + MDirection::showType(directionRef),
          doNotCopyRows
      );
      ramPointingColumnsPtr.reset(new MSPointingColumns {ramPointingTable});
  }

  { // Set the reference frame of the direction columns
    // ---- All direction columns, except the encoder column
    ramPointingColumnsPtr->setDirectionRef(directionRef);
    // ---- Encoder column
    ramPointingColumnsPtr->setEncoderDirectionRef(directionRef);
  }

  auto quote = [](const std::string & s) {
      return std::string("\"") + s + std::string("\"");
  };

  { // Perform 1 dummy conversion:
    // Convert the direction of the first pointing
    // 1 day before it was actually recorded
    // to pre-set static variables in casacore functions like dUT1
    // so that we are sure they will be updated when we convert the column
      std::stringstream dummyConversion; // TaQL command
      { // Create it
          dummyConversion <<
              "using style python\n"
              "select\n"
              "      [\n"
              "        meas.direction(\n" <<
              "             " << quote(nameOfDirectionRef) << "\n"
              "           , pointing.DIRECTION\n"
              "           , (pointing.TIME - 1d), 'UTC'\n"
              "           , antenna.POSITION\n"
              "        )\n"
              "      ] as CONVERTED_DIRECTION_ONE_DAY_BEFORE\n"
              "      , (pointing.TIME - 1d) d as oneDayBefore\n"
              "      , pointing.TIME d as pointingDay\n"
              "      , cdatetime(pointing.TIME) as pointingDay_Str\n"
              "      , cdatetime(pointing.TIME -1d) as oneDayBefore_Str\n"
              "from\n"
              "    $1 as pointing\n"
              "join\n"
              "    $2 as antenna\n"
              "    on pointing.ANTENNA_ID == antenna.rowid()\n"
              "where\n"
              "    pointing.rowid() == 0\n"
              ;
      }
      { // Execute it
          vector<const Table*> tables {
              &ms.pointing(),   // $1
              &ms.antenna(),    // $2
          };
          tableCommand(dummyConversion.str(), tables);
      }
  }

  { // Now convert the column
      std::stringstream convertColumn; // TaQL command
      { // Create it
          convertColumn <<
                  "using style python\n"
                  "insert\n"
                  "    into $3 as ram_pointing_table\n"
                  "    (\n"
                  "          ANTENNA_ID\n"
                  "        , TIME\n"
                  "        , INTERVAL\n"
                  "        , NUM_POLY\n"
                  "        , " << nameOfColumnToConvert << "\n"
                  "    )\n"
                  "select\n"
                  "      ANTENNA_ID as ANTENNA_ID_INT INTEGER\n"
                  "    , TIME\n"
                  "    , INTERVAL\n"
                  "    , 0 as NUM_POLY INTEGER\n";
          using Pointing = MSPointingEnums::PredefinedColumns;
          switch(columnToConvert) {
              case Pointing::ENCODER: { // ScalarColumn
                  convertColumn <<
                  "    , meas.direction(\n"
                  "            " <<  quote(nameOfDirectionRef) << "\n"
                  "          , pointing." << nameOfColumnToConvert << "\n"
                  "          , pointing.TIME\n"
                  "          , antenna.POSITION\n"
                  "      )\n"
                  ;
                  break;
              }
              default: { // All other direction columns are ArrayColumns
                  convertColumn <<
                  "    , [\n"
                  "           meas.direction(\n"
                  "                 " << quote(nameOfDirectionRef) << "\n"
                  "               , pointing." << nameOfColumnToConvert << "\n"
                  "               , pointing.TIME\n"
                  "               , antenna.POSITION\n"
                  "           )\n"
                  "      ]\n"
                  ;
              }
          }
          convertColumn <<
                  "from\n"
                  "    $1 as pointing\n"
                  "join\n"
                  "    $2 as antenna\n"
                  "    on pointing.ANTENNA_ID = antenna.rowid()\n";
      }
      { // Execute it
          vector<const casacore::Table*> tables {
              &ms.pointing(),   // $1
              &ms.antenna(),    // $2
              &ramPointingTable // $3
          };
          tableCommand(convertColumn.str(), tables);
      }
  }
  logger << "Converted  POINTING table column: " << nameOfColumnToConvert
         << " to: " << nameOfDirectionRef
         << LogIO::POST;
}

  void SDGrid::handleNewMs(
          const MeasurementSet &ms,
          ImageInterface<Complex>& image)
  {
    if (mustConvertPointingColumn(ms)) {
      const auto columnEnum = MSPointing::columnType(pointingDirCol_p);
      const auto imageDirectionRef =
        image.coordinates().directionCoordinate().directionType();
      convertPointingColumn(ms, columnEnum, imageDirectionRef);
    }
    else {
      ramPointingTable = MSPointing();
      ramPointingColumnsPtr.reset();
    }
  }

  void SDGrid::handleNewMs(const MeasurementSet & ms,
               std::shared_ptr<SIImageStore> imstore)
  {
    if ((imstore == nullptr)) return;

    if (mustConvertPointingColumn(ms)) {
      const auto coordinateSystem = imstore->getCSys();
      const auto imagesDirectionRef =
                    coordinateSystem.directionCoordinate()
                                    .directionType();
      const auto columnEnum = MSPointing::columnType(pointingDirCol_p);
      convertPointingColumn(ms, columnEnum, imagesDirectionRef);
    }
    else {
      ramPointingTable = MSPointing();
      ramPointingColumnsPtr.reset();
    }
  }

  // Make a plain straightforward honest-to-FSM image. This returns
  // a complex image, without conversion to Stokes. The representation
  // is that required for the visibilities.
  //----------------------------------------------------------------------
  void SDGrid::makeImage(
          FTMachine::Type type,
          vi::VisibilityIterator2& vi,
          ImageInterface<Complex>& theImage,
          Matrix<float>& weight) {

    logIO() << LogOrigin("FTMachine", "makeImage0") << LogIO::NORMAL;

    vi::VisBuffer2 *vb = vi.getVisBuffer();
    vi.origin();

    { // Set Stokes Representation
      if (vb->polarizationFrame()==MSIter::Linear) {
        StokesImageUtil::changeCStokesRep(theImage, StokesImageUtil::LINEAR);
      }
      else {
        StokesImageUtil::changeCStokesRep(theImage, StokesImageUtil::CIRCULAR);
      }
    }

    if (type==FTMachine::CORRECTED) { // What if we have no correctedData ?
      const auto haveCorrectedData = not (
        MSMainColumns(vi.ms()).correctedData().isNull()
      );
      if (not haveCorrectedData) {
        type = FTMachine::OBSERVED;
      }
    }

    bool normalize = (type==FTMachine::COVERAGE) ? false : true;

    int Nx = theImage.shape()(0);
    int Ny = theImage.shape()(1);
    int Npol = theImage.shape()(2);
    int Nchan = theImage.shape()(3);

    double memtot = double(HostInfo::memoryTotal(true))*1024.0; // return in kB
    int nchanInMem = int(memtot/2.0/8.0/double(Nx*Ny*Npol));
    int nloop = nchanInMem >= Nchan ? 1 : Nchan/nchanInMem+1;

    ImageInterface<Complex> *imCopy = NULL;
    { // Initialize imCopy if needed
      if (nloop==1) {
        imCopy = &theImage;
        nchanInMem = Nchan;
      }
      else {
        logIO() << "Not enough memory to image in one go \n"
          << " will process the image in   " << nloop << " sections"
          << LogIO::POST;
      }
    }

    weight.resize(Npol, Nchan);
    Matrix<float> wgtcopy(Npol, Nchan);

    bool isWgtZero = true;
    IPosition blc(theImage.shape().size(), 0);
    IPosition trc(theImage.shape() - 1);
    for (int k=0; k < nloop; ++k) {
      int bchan; // Slice boundaries along the channel axis
      int echan;
      { // Compute them
        bchan = k*nchanInMem;
        echan = (k+1)*nchanInMem < Nchan ?  (k+1)*nchanInMem-1 : Nchan-1;
      }

      if (nloop > 1) { // Slide. Copy of a slice of theImage
        blc[3] = bchan;
        trc[3] = echan;
        Slicer sl(blc, trc, Slicer::endIsLast);
        imCopy = new SubImage<Complex>(theImage, sl, true);
        wgtcopy.resize(npol, echan-bchan+1);
      }

      { // Rewind iterator, initializeToSky
        vi.originChunks();
        vi.origin();
        initializeToSky(*imCopy, wgtcopy, *vb);
      }

      { // Debug messages for minmax clipping
        logIO() << LogOrigin("SDGrid", "makeImage", WHERE) << LogIO::DEBUGGING
          << "doclip_ = " << (clipminmax_ ? "TRUE" : "FALSE")
          << " (" << clipminmax_ << ")"
          << LogIO::POST;
        if (clipminmax_) {
          logIO() << LogOrigin("SDGrid", "makeImage", WHERE) << LogIO::DEBUGGING
            << "use ggridsd2 for imaging"
            << LogIO::POST;
        }
      }

      // Loop over the visibilities, putting VisBuffers
      for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
        if (vi.getImpl()->isNewMs()) {
          // When we pre-convert the user-specified POINTING column
          // - e.g. when convertFirst = always -, re-converting it
          // at each slice iteration is an implementation decision.
          // The slice loop is probably rarely used, and when it is
          // it means we have little RAM available.
          handleNewMs(vi.ms(), theImage);
        }
        for (vi.origin(); vi.more(); vi.next()) {
          switch(type) {
          case FTMachine::RESIDUAL:
            vb->setVisCube(vb->visCubeCorrected() - vb->visCubeModel());
            put(*vb, -1, false);
            break;
          case FTMachine::MODEL:
            put(*vb, -1, false, FTMachine::MODEL);
            break;
          case FTMachine::CORRECTED:
            put(*vb, -1, false, FTMachine::CORRECTED);
            break;
          case FTMachine::PSF:
            vb->setVisCube(Complex(1.0,0.0));
            put(*vb, -1, true, FTMachine::PSF);
            break;
          case FTMachine::COVERAGE:
            vb->setVisCube(Complex(1.0));
            put(*vb, -1, true, FTMachine::COVERAGE);
            break;
          case FTMachine::OBSERVED:
          default:
            put(*vb, -1, false, FTMachine::OBSERVED);
            break;
          }
        }
      }

      finalizeToSky();

      // Normalize by dividing out weights, etc.
      getImage(wgtcopy, normalize);

      { // Check if all weights are zero
        if (max(wgtcopy)==0.0) {
          if (nloop > 1) {
            logIO() << LogIO::WARN
              << "No useful data in SDGrid: weights all zero for image slice  "
              << k
              << LogIO::POST;
          }
        }
        else {
          isWgtZero = false;
        }
      }

      weight(Slice(0, Npol), Slice(bchan, echan-bchan+1)) = wgtcopy;
      if (nloop > 1) delete imCopy;

    } // loop k

    if (isWgtZero) { // Log severe warning but don't abort
      logIO() << LogIO::SEVERE
        << "No useful data in SDGrid: weights all zero"
        << LogIO::POST;
    }
  }



// Finalize : optionally normalize by weight image
ImageInterface<Complex>& SDGrid::getImage(Matrix<float>& weights,
					  bool normalize)
{
  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(image, AipsError);

  logIO() << LogOrigin("SDGrid", "getImage") << LogIO::NORMAL;

  // execute minmax clipping
  clipMinMax();

  weights.resize(sumWeight.shape());

  convertArray(weights,sumWeight);

  // If the weights are all zero then we cannot normalize
  // otherwise we don't care.
  ///////////////////////
  /*{
  PagedImage<Float> thisScreen(lattice->shape(), image->coordinates(), "TheData");
  LatticeExpr<Float> le(abs(*lattice));
  thisScreen.copyData(le);
  PagedImage<Float> thisScreen2(lattice->shape(), image->coordinates(), "TheWeight");
  LatticeExpr<Float> le2(abs(*wLattice));
  thisScreen2.copyData(le2);
  }*/
  /////////////////////

  if(normalize) {
    if(max(weights)==0.0) {
      //logIO() << LogIO::WARN << "No useful data in SDGrid: weights all zero"
      //	      << LogIO::POST;
      //image->set(Complex(0.0));
      return *image;
    }
    //Timer tim;
    //tim.mark();
    //lattice->copyData((LatticeExpr<Complex>)(iif((*wLattice<=minWeight_p), 0.0,
    //						 (*lattice)/(*wLattice))));
    //As we are not using disk based lattices anymore the above uses too much memory for
    // ArrayLattice...it does not do a real  inplace math but rather mutiple copies
    // seem to be involved  thus the less elegant but faster and less memory hog loop
    // below.

    IPosition pos(4);
    for (int chan=0; chan < nchan; ++chan){
      pos[3]=chan;
      for( int pol=0; pol < npol; ++ pol){
	pos[2]=pol;
	for (int y=0; y < ny ; ++y){
	  pos[1]=y;
	  for (int x=0; x < nx; ++x){
	    pos[0]=x;
	    float wgt=wGriddedData(pos);
	    if(wgt > minWeight_p)
	      griddedData(pos)=griddedData(pos)/wgt;
	    else
	      griddedData(pos)=0.0;
	  }
	}
      }
      }
    //tim.show("After normalizing");
  }

  //if(!isTiled)
  {
    // Now find the SubLattice corresponding to the image
    IPosition gridShape(4, nx, ny, npol, nchan);
    IPosition blc(4, (nx-image->shape()(0)+(nx%2==0))/2,
		  (ny-image->shape()(1)+(ny%2==0))/2, 0, 0);
    IPosition stride(4, 1);
    IPosition trc(blc+image->shape()-stride);
    LCBox gridBox(blc, trc, gridShape);
    SubLattice<Complex> gridSub(*arrayLattice, gridBox);

    // Do the copy
    image->copyData(gridSub);
  }

  // IMAGER MIGRATION
  // set sumWeight to 1.0
  weights = 1.0;

  return *image;
}

// Return weights image
void SDGrid::getWeightImage(ImageInterface<float>& weightImage, Matrix<float>& weights)
{
  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(image, AipsError);

  logIO() << LogOrigin("SDGrid", "getWeightImage") << LogIO::NORMAL;

  weights.resize(sumWeight.shape());
  // IMAGER MIGRATION
  // set sumWeight to 1.0
  weights = 1.0;
//  convertArray(weights,sumWeight);

  weightImage.copyData(*wArrayLattice);
}

void SDGrid::ok() {
  AlwaysAssert(image, AipsError);
}

// Get the index into the pointing table for this time. Note that the
// in the pointing table, TIME specifies the beginning of the spanned
// time range, whereas for the main table, TIME is the centroid.
// Note that the behavior for multiple matches is not specified! i.e.
// if there are multiple matches, the index returned depends on the
// history of previous matches. It is deterministic but not obvious.
// One could cure this by searching but it would be considerably
// costlier.
int SDGrid::getIndex(const MSPointingColumns& mspc, const double& time,
		     const double& interval, const int& antid) {
  //Int start=lastIndex_p;
  int start=lastIndexPerAnt_p[antid];
  double tol=interval < 0.0 ? time*DBL_EPSILON : interval/2.0;
  // Search forwards
  int nrows=mspc.time().nrow();
  for (int i=start;i<nrows;i++) {
    // Check for ANTENNA_ID. When antid<0 (default) ANTENNA_ID in POINTING table < 0 is ignored.
    // MS v2 definition indicates ANTENNA_ID in POINING >= 0.
    if (antid >= 0 && mspc.antennaId()(i) != antid) {
      continue;
    }

    double midpoint = mspc.time()(i); // time in POINTING table is midpoint
    // If the interval in the pointing table is negative, use the last
    // entry. Note that this may be invalid (-1) but in that case
    // the calling routine will generate an error
    double mspc_interval = mspc.interval()(i);

    if(mspc_interval<0.0) {
      //return lastIndex_p;
      return lastIndexPerAnt_p[antid];
    }
    // Pointing table interval is specified so we have to do a match
    else {
      // Is the midpoint of this pointing table entry within the specified
      // tolerance of the main table entry?
      if(abs(midpoint-time) <= (mspc_interval/2.0+tol)) {
      	//lastIndex_p=i;
      	lastIndexPerAnt_p[antid]=i;
	return i;
      }
    }
  }
  // Search backwards
  for (int i=start;i>=0;i--) {
    if (antid >= 0 && mspc.antennaId()(i) != antid) {
      continue;
    }
    double midpoint = mspc.time()(i); // time in POINTING table is midpoint
    double mspc_interval = mspc.interval()(i);
    if(mspc_interval<0.0) {
      //return lastIndex_p;
      return lastIndexPerAnt_p[antid];
    }
    // Pointing table interval is specified so we have to do a match
    else {
      // Is the midpoint of this pointing table entry within the specified
      // tolerance of the main table entry?
      if (abs(midpoint-time) <= (mspc_interval/2.0+tol)) {
	//lastIndex_p=i;
  lastIndexPerAnt_p[antid]=i;
	return i;
      }
    }
  }
  // No match!
  return -1;
}

bool SDGrid::getXYPos(const vi::VisBuffer2& vb, int row) {

  // Select the POINTING table (and columns) we'll work with
  const auto haveConvertedColumn = ramPointingTable.nrow() > 0;

  const auto & pointingColumns =  haveConvertedColumn ?
      *ramPointingColumnsPtr
    : vb.subtableColumns().pointing();

  const auto nPointings = pointingColumns.nrow();
  const auto havePointings = nPointings > 0;

  // We'll need to call these many times, so let's call them once for good
  const auto rowTime = vb.time()(row);
  const auto rowTimeInterval = vb.timeInterval()(row);
  const auto rowAntenna1 = vb.antenna1()(row);

  // 1. Try to find the index of a pointing recorded:
  //     - for the antenna of the specified row,
  //     - at a time close enough to the time at which data was taken
  int pointingIndex = -1;

  if (havePointings) {
    // if (vb.newMS() vb.newMS does not work well using msid
    // Note about above comment:
    // - vb.newMS probably works well
    // - but if the calling code is iterating over the rows of a subchunk
    //   vb.newMS returns true for all rows belonging to the first subchunk
    //   of the first chunk of a new MS.
    // ???
    // What if vb changed since we were last called ?
    // What if the calling code calls put and get, with different VisBuffers ?
    if (vb.msId() != msId_p) {
      lastIndex_p = 0; // No longer used ?
      if (lastIndexPerAnt_p.nelements() < (size_t)vb.nAntennas()) {
        lastIndexPerAnt_p.resize(vb.nAntennas());
      }
      lastIndexPerAnt_p = 0;
      msId_p = vb.msId();
      lastAntID_p = -1;
    }
    // Try to locate a pointing verifying:
    // | POINTING.TIME - MAIN.TIME | <= 0.5*(POINTING.INTERVAL + tolerance)
    // using first a tiny tolerance, then MAIN.INTERVAL
    constexpr double useTinyTolerance = -1.0;
    bool foundPointing {false};
    for(const auto tolerance : {useTinyTolerance, rowTimeInterval}) {
      pointingIndex = getIndex(
        pointingColumns, rowTime, tolerance , rowAntenna1
      );
      foundPointing = pointingIndex >= 0;
      if (foundPointing) break;
    }

    // Making the implicit type conversion explicit.
    // Conversion is safe because it occurs only when pointingIndex >= 0.
    const auto foundValidPointing = (
      foundPointing and (static_cast<rownr_t>(pointingIndex) < nPointings)
    );

    if (not foundValidPointing) {
      LogIO logger(LogOrigin("SDGrid","getXYPos"));
      logger << LogIO::DEBUGGING;
      logger.output()
        << "Failed to find pointing information for time "
        << MVTime(rowTime/86400.0)
        << " : omitting this point";
      logger << LogIO::POST;
      return false;
    }
  }

  // 2. At this stage we have:
  //       * either no pointings
  //       * or pointings and a valid pointingIndex
  //    Decide now if we need to interpolate antenna's pointing direction
  //    at data-taking time:
  //    we'll do so when data is sampled faster than pointings are recorded
  bool needInterpolation = false;
  if (havePointings) {
    const auto pointingInterval = pointingColumns.interval()(pointingIndex);
    if (rowTimeInterval < pointingInterval) needInterpolation = true;
  }
  const auto mustInterpolate = havePointings && needInterpolation;

  // 3. Create interpolator if needed
  if (mustInterpolate) {
    if (not isSplineInterpolationReady) {
      const auto nAntennas = static_cast<size_t>(
        vb.ms().antenna().nrow()
      );
      interpolator = new SDPosInterpolator(
        pointingColumns,
        pointingDirCol_p,
        nAntennas
      );
      isSplineInterpolationReady = true;
    } else {
      // We have an interpolator. Re-use it if possible.
      const auto canReuseInterpolator =
        interpolator->inTimeRange(rowTime, rowAntenna1);
      if (not canReuseInterpolator) {
        // setup spline interpolator for the current dataset
        // (CAS-11261, 2018/5/22 WK)
        // delete and re-create it
        delete interpolator;
        interpolator = 0;
        const auto nAntennas = static_cast<size_t>(
          vb.ms().antenna().nrow()
        );
        interpolator = new SDPosInterpolator(
          pointingColumns,
          pointingDirCol_p,
          nAntennas
        );
      }
    }
  }

  // 4. Create the direction conversion machine if needed
  if ( pointingDirCol_p == "SOURCE_OFFSET" or
       pointingDirCol_p == "POINTING_OFFSET" ) {
    // it makes no sense to track in offset coordinates...
    // hopefully the user set the image coords right
    fixMovingSource_p = false;
  }

  const auto needDirectionConverter = (
      not havePointings or not haveConvertedColumn or fixMovingSource_p
  );

  if (not pointingToImage and needDirectionConverter) {
    // Setup our Measures container
    const auto & rowAntenna1Position =
      vb.subtableColumns().antenna().positionMeas()(rowAntenna1);
    // Set dummy time stamp 1 day before rowTime
    const MEpoch dummyEpoch(Quantity(rowTime - 86400.0, "s"));
    // mFrame_p = MeasFrame(dummyEpoch, rowAntenna1Position);
    mFrame_p.epoch() ? mFrame_p.resetEpoch(dummyEpoch)
                     : mFrame_p.set(dummyEpoch);
    mFrame_p.position() ? mFrame_p.resetPosition(rowAntenna1Position)
                        : mFrame_p.set(rowAntenna1Position);
    // Remember antenna id for next call,
    // which may be done using a different VisBuffer ...
    lastAntID_p = rowAntenna1;
    // Compute the "model" required to setup the direction conversion machine
    if (havePointings) {
        worldPosMeas = mustInterpolate ?
            directionMeas(pointingColumns, pointingIndex, rowTime)
          : directionMeas(pointingColumns, pointingIndex);
    } else {
        // Without pointings, this sets the direction to the phase center
        worldPosMeas = vb.direction1()(row);
    }
    // Make a direction conversion machine, converting
    // from: the reference frame of the "model"
    // to:   image's reference frame
    MDirection::Ref outRef(directionCoord.directionType(), mFrame_p);
    pointingToImage = new MDirection::Convert(worldPosMeas, outRef);
    if (not pointingToImage) {
      logIO_p << "Cannot make direction conversion machine" << LogIO::EXCEPTION;
    }
    // Perform 1 dummy direction conversion to clear values
    // cached in static variables of casacore functions like MeasTable::dUT1
    MDirection _dir_tmp = (*pointingToImage)();
  }

  const MEpoch rowEpoch(Quantity(rowTime, "s"));
  { // 5. Update the frame holding the measurements for this row
    // ---- Always reset the epoch
    mFrame_p.resetEpoch(rowEpoch);
    // ---- Reset antenna position only if antenna changed
    // since we were last called
    const auto antennaChanged = (lastAntID_p != rowAntenna1);
    if (antennaChanged) {
      { // Debug messages
        if (lastAntID_p == -1) {
          // antenna ID is unset
          logIO_p << LogIO::DEBUGGING
            << "updating antenna position for conversion: new MS ID " << msId_p
            << ", antenna ID " << rowAntenna1 << LogIO::POST;
        } else {
          logIO_p << LogIO::DEBUGGING
            << "updating antenna position for conversion: MS ID " << msId_p
            << ", last antenna ID " << lastAntID_p
            << ", new antenna ID " << rowAntenna1 << LogIO::POST;
        }
      }
      MPosition rowAntenna1Position (
          vb.subtableColumns().antenna().positionMeas()(rowAntenna1)
      );
      mFrame_p.resetPosition(rowAntenna1Position);
      // Remember antenna id for next call,
      // which may be done using a different VisBuffer ...
      lastAntID_p = rowAntenna1;
    }
  }

  // 6. Compute user-specified column direction at data-taking time,
  //    converted to image's direction reference frame
  if (havePointings) {
      const auto columnDirection = mustInterpolate ?
          directionMeas(pointingColumns, pointingIndex, rowTime)
        : directionMeas(pointingColumns, pointingIndex);
      worldPosMeas = haveConvertedColumn ?
          columnDirection
        : (*pointingToImage)(columnDirection);
      { // Old debug stuff
        //Vector<Double> newdirv = newdir.getAngle("rad").getValue();
        //cerr<<"dir0="<<newdirv(0)<<endl;
        //fprintf(pfile,"%.8f %.8f \n", newdirv(0), newdirv(1));
        //printf("%lf %lf \n", newdirv(0), newdirv(1));
      }
  } else {
      // Without pointings, this converts the direction of the phase center ?
      worldPosMeas = (*pointingToImage)(vb.direction1()(row));
  }

  // 7. Convert world direction coordinates to image pixel coordinates
  bool havePixel = directionCoord.toPixel(xyPos, worldPosMeas);
  if (not havePixel) { // Log warning
    logIO_p << LogIO::WARN
      << "Failed to find a pixel for pointing direction of "
      << MVTime(worldPosMeas.getValue().getLong("rad")).string(MVTime::TIME)
      << ", "
      << MVAngle(worldPosMeas.getValue().getLat("rad")).string(MVAngle::ANGLE)
      << LogIO::POST;
    return false;
  }

  // 8. Handle moving sources
  if (fixMovingSource_p) {
    if (xyPosMovingOrig_p.nelements() < 2) {
      directionCoord.toPixel(xyPosMovingOrig_p, firstMovingDir_p);
    }
    //via HADEC or AZEL for parallax of near sources
    MDirection::Ref outref1(MDirection::AZEL, mFrame_p);
    MDirection tmphadec;
    if (casacore::StringContains(upcase(movingDir_p.getRefString()), "APP")) {
      tmphadec = MDirection::Convert(
        vbutil_p->getEphemDir(vb, phaseCenterTime_p),
        outref1
      )();
    } else if (casacore::StringContains(upcase(movingDir_p.getRefString()), "COMET")) {
      MeasComet mcomet(Path(ephemTableName_p).absoluteName());
      mFrame_p.set(mcomet);
      tmphadec = MDirection::Convert(movingDir_p, outref1)();
    } else {
      tmphadec = MDirection::Convert(movingDir_p, outref1)();
    }
    MDirection actSourceDir = (*pointingToImage)(tmphadec);
    Vector<double> actPix;
    directionCoord.toPixel(actPix, actSourceDir);

    //  cout << row
    //  << " scan " << vb.scan()(row)
    //  << " xyPos " << xyPos
    //  << " xyposmovorig " << xyPosMovingOrig_p
    //  << " actPix " << actPix << endl;

    xyPos = xyPos + xyPosMovingOrig_p - actPix;
  }

  return havePixel;
}

MDirection SDGrid::directionMeas(const MSPointingColumns& mspc, const int& index){
  if (pointingDirCol_p == "TARGET") {
    return mspc.targetMeas(index);
  } else if (pointingDirCol_p == "POINTING_OFFSET") {
    if (!mspc.pointingOffsetMeasCol().isNull()) {
      return mspc.pointingOffsetMeas(index);
    }
    cerr << "No PONTING_OFFSET column in POINTING table" << endl;
  } else if (pointingDirCol_p == "SOURCE_OFFSET") {
    if (!mspc.sourceOffsetMeasCol().isNull()) {
      return mspc.sourceOffsetMeas(index);
    }
    cerr << "No SOURCE_OFFSET column in POINTING table" << endl;
  } else if (pointingDirCol_p == "ENCODER") {
    if (!mspc.encoderMeas().isNull()) {
      return mspc.encoderMeas()(index);
    }
    cerr << "No ENCODER column in POINTING table" << endl;
  }

  //default  return this
  return mspc.directionMeas(index);
  }

// for the cases, interpolation of the pointing direction requires
// when data sampling rate higher than the pointing data recording
// (e.g. fast OTF)
MDirection SDGrid::directionMeas(const MSPointingColumns& mspc, const int& index,
                                 const double& time){
  //spline interpolation
  if (isSplineInterpolationReady) {
    int antid = mspc.antennaId()(index);
    if (interpolator->doSplineInterpolation(antid)) {
      return interpolator->interpolateDirectionMeasSpline(mspc, time, index, antid);
    }
  }

  //linear interpolation (as done before CAS-7911)
  int index1, index2;
  if (time < mspc.time()(index)) {
    if (index > 0) {
      index1 = index-1;
      index2 = index;
    } else if (index == 0) {
      index1 = index;
      index2 = index+1;
    }
  } else {
    if (index < int(mspc.nrow()-1)) {
      index1 = index;
      index2 = index+1;
    } else if (index == int(mspc.nrow()-1) || (mspc.time()(index)-mspc.time()(index+1))>2*mspc.interval()(index)) {
      index1 = index-1;
      index2 = index;
    }
  }
  return interpolateDirectionMeas(mspc, time, index, index1, index2);
}

MDirection SDGrid::interpolateDirectionMeas(const MSPointingColumns& mspc,
                                            const double& time,
                                            const int& index,
                                            const int& indx1,
                                            const int& indx2){
  Vector<double> dir1,dir2;
  Vector<double> newdir(2),scanRate(2);
  double dLon, dLat;
  double ftime,ftime2,ftime1,dtime;
  MDirection newDirMeas;
  MDirection::Ref rf;
  bool isfirstRefPt;

  if (indx1 == index) {
    isfirstRefPt = true;
  } else {
    isfirstRefPt = false;
  }

  if (pointingDirCol_p == "TARGET") {
    dir1 = mspc.targetMeas(indx1).getAngle("rad").getValue();
    dir2 = mspc.targetMeas(indx2).getAngle("rad").getValue();
  } else if (pointingDirCol_p == "POINTING_OFFSET") {
    if (!mspc.pointingOffsetMeasCol().isNull()) {
      dir1 = mspc.pointingOffsetMeas(indx1).getAngle("rad").getValue();
      dir2 = mspc.pointingOffsetMeas(indx2).getAngle("rad").getValue();
    } else {
      cerr << "No PONTING_OFFSET column in POINTING table" << endl;
    }
  } else if (pointingDirCol_p == "SOURCE_OFFSET") {
    if (!mspc.sourceOffsetMeasCol().isNull()) {
      dir1 = mspc.sourceOffsetMeas(indx1).getAngle("rad").getValue();
      dir2 = mspc.sourceOffsetMeas(indx2).getAngle("rad").getValue();
    } else {
      cerr << "No SOURCE_OFFSET column in POINTING table" << endl;
    }
  } else if (pointingDirCol_p == "ENCODER") {
    if (!mspc.encoderMeas().isNull()) {
      dir1 = mspc.encoderMeas()(indx1).getAngle("rad").getValue();
      dir2 = mspc.encoderMeas()(indx2).getAngle("rad").getValue();
    } else {
      cerr << "No ENCODER column in POINTING table" << endl;
    }
  } else {
    dir1 = mspc.directionMeas(indx1).getAngle("rad").getValue();
    dir2 = mspc.directionMeas(indx2).getAngle("rad").getValue();
  }

  dLon = dir2(0) - dir1(0);
  dLat = dir2(1) - dir1(1);
  ftime = floor(mspc.time()(indx1));
  ftime2 = mspc.time()(indx2) - ftime;
  ftime1 = mspc.time()(indx1) - ftime;
  dtime = ftime2 - ftime1;
  scanRate(0) = dLon/dtime;
  scanRate(1) = dLat/dtime;
  //scanRate(0) = dir2(0)/dtime-dir1(0)/dtime;
  //scanRate(1) = dir2(1)/dtime-dir1(1)/dtime;
  //Double delT = mspc.time()(index)-time;
  //cerr<<"index="<<index<<" dLat="<<dLat<<" dtime="<<dtime<<" delT="<< delT<<endl;
  //cerr<<"deldirlat="<<scanRate(1)*fabs(delT)<<endl;
  if (isfirstRefPt) {
    newdir(0) = dir1(0)+scanRate(0)*fabs(mspc.time()(index)-time);
    newdir(1) = dir1(1)+scanRate(1)*fabs(mspc.time()(index)-time);
    rf = mspc.directionMeas(indx1).getRef();
  } else {
    newdir(0) = dir2(0)-scanRate(0)*fabs(mspc.time()(index)-time);
    newdir(1) = dir2(1)-scanRate(1)*fabs(mspc.time()(index)-time);
    rf = mspc.directionMeas(indx2).getRef();
  }
  //default  return this
  Quantity rDirLon(newdir(0), "rad");
  Quantity rDirLat(newdir(1), "rad");
  newDirMeas = MDirection(rDirLon, rDirLat, rf);
  //cerr<<"newDirMeas rf="<<newDirMeas.getRefString()<<endl;
  //return mspc.directionMeas(index);
  return newDirMeas;
}

void SDGrid::pickWeights(const vi::VisBuffer2& vb, Matrix<float>& weight){
  //break reference
  weight.resize();

  if (useImagingWeight_p) {
    weight.reference(vb.imagingWeight());
  } else {
    const Cube<float> weightSpec(vb.weightSpectrum());
    weight.resize(vb.nChannels(), vb.nRows());

    // CAS-9957 correct weight propagation from linear/circular correlations to Stokes I
    const auto toStokesWeight = [](float weight0, float weight1) {
          const auto denominator = weight0 + weight1;
          const auto numerator = weight0 * weight1;
          constexpr float fmin = std::numeric_limits<float>::min();
          return abs(denominator) < fmin ? 0.0f : 4.0f * numerator / denominator;
    };

    if (weightSpec.nelements() == 0) {
      const auto &weightMat = vb.weight();
      const ssize_t npol = weightMat.shape()(0);
      if (npol == 1) {
        const auto weight0 = weightMat.row(0);
        for (rownr_t k = 0; k < vb.nRows(); ++k) {
          weight.column(k).set(weight0(k));
        }
      } else if (npol == 2) {
        const auto weight0 = weightMat.row(0);
        const auto weight1 = weightMat.row(1);
        for (rownr_t k = 0; k < vb.nRows(); ++k) {
          //cerr << "nrow " << vb.nRow() << " " << weight.shape() << "  "  << weight.column(k).shape() << endl;
          weight.column(k).set(toStokesWeight(weight0(k), weight1(k)));
        }
      } else {
        // It seems current code doesn't support 4 pol case. So, give up
        // processing such data to avoid producing unintended result
        throw AipsError("Imaging full-Stokes data (npol=4) is not supported.");
      }
    } else {
      const ssize_t npol = weightSpec.shape()(0);
      if (npol == 1) {
        weight = weightSpec.yzPlane(0);
      } else if (npol == 2) {
        const auto weight0 = weightSpec.yzPlane(0);
        const auto weight1 = weightSpec.yzPlane(1);
        for (rownr_t k = 0; k < vb.nRows(); ++k) {
          for (int chan = 0; chan < vb.nChannels(); ++chan) {
            weight(chan, k) = toStokesWeight(weight0(chan, k), weight1(chan, k));
          }
        }
      } else {
        // It seems current code doesn't support 4 pol case. So, give up
        // processing such data to avoid producing unintended result
        throw AipsError("Imaging full-Stokes data (npol=4) is not supported.");
      }
    }
  }
}

void SDGrid::clipMinMax() {
  if (clipminmax_) {
    bool gmin_b, gmax_b, wmin_b, wmax_b, np_b;
    const auto *gmin_p = gmin_.getStorage(gmin_b);
    const auto *gmax_p = gmax_.getStorage(gmax_b);
    const auto *wmin_p = wmin_.getStorage(wmin_b);
    const auto *wmax_p = wmax_.getStorage(wmax_b);
    const auto *np_p = npoints_.getStorage(np_b);

    bool data_b, weight_b, sumw_b;
    auto data_p = griddedData.getStorage(data_b);
    auto weight_p = wGriddedData.getStorage(weight_b);
    auto sumw_p = sumWeight.getStorage(sumw_b);

    auto arrayShape = griddedData.shape();
    size_t num_xy = arrayShape.getFirst(2).product();
    size_t num_polchan = arrayShape.getLast(2).product();
    for (size_t i = 0; i < num_xy; ++i) {
      for (size_t j = 0; j < num_polchan; ++j) {
        auto k = i * num_polchan + j;
        if (np_p[k] == 1) {
          auto wt = wmin_p[k];
          data_p[k] = wt * gmin_p[k];
          weight_p[k] = wt;
          sumw_p[j] += wt;
        } else if (np_p[k] == 2) {
          auto wt = wmin_p[k];
          data_p[k] = wt * gmin_p[k];
          weight_p[k] = wt;
          sumw_p[j] += wt;
          wt = wmax_p[k];
          data_p[k] += wt * gmax_p[k];
          weight_p[k] += wt;
          sumw_p[j] += wt;
        }
      }
    }

    wGriddedData.putStorage(weight_p, weight_b);
    griddedData.putStorage(data_p, data_b);
    sumWeight.putStorage(sumw_p, sumw_b);

    npoints_.freeStorage(np_p, np_b);
    wmax_.freeStorage(wmax_p, wmax_b);
    wmin_.freeStorage(wmin_p, wmin_b);
    gmax_.freeStorage(gmax_p, gmax_b);
    gmin_.freeStorage(gmin_p, gmin_b);
  }
}

const std::string & SDGrid::toString(const ConvertFirst convertFirst) {
  static const std::array<std::string,3> name {
      "never",
      "always",
      "auto"
  };

  switch (convertFirst) {
    case ConvertFirst::NEVER:
    case ConvertFirst::ALWAYS:
    case ConvertFirst::AUTO:
        return name[static_cast<size_t>(convertFirst)];
    default:
        std::string errMsg {"Illegal ConvertFirst enum: "};
        errMsg += casacore::ValueToString(static_cast<int>(convertFirst));
        throw AipsError(
            errMsg,
            __FILE__,
            __LINE__,
            AipsError::Category::INVALID_ARGUMENT
        );
        // Avoid potential compiler warning
        return name[static_cast<size_t>(ConvertFirst::NEVER)];
  }
}

SDGrid::ConvertFirst SDGrid::fromString(const std::string & name) {
  static const std::array<ConvertFirst,3> schemes {
      ConvertFirst::NEVER,
      ConvertFirst::ALWAYS,
      ConvertFirst::AUTO
  };

  for (const auto scheme : schemes) {
      if (name == toString(scheme)) return scheme;
  }

  std::string errMsg {"Illegal ConvertFirst name: "};
  errMsg += name;
  throw AipsError(
      errMsg,
      __FILE__,
      __LINE__,
      AipsError::Category::INVALID_ARGUMENT
  );
  // Avoid potential compiler warning
  return ConvertFirst::NEVER;
}

void SDGrid::setConvertFirst(const std::string &name) {
  convertFirst = fromString(name);
}

} // End of namespace: refim
} // End of namespace: casa
