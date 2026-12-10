#include <memory>
//# nPBWProjectFT.h: Definition for nPBWProjectFT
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

#ifndef SYNTHESIS_PBWPROJECTFT_H
#define SYNTHESIS_PBWPROJECTFT_H

#include <synthesis/TransformMachines/FTMachine.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <msvis/MSVis/VisBuffer.h>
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
#include <synthesis/TransformMachines/VPSkyJones.h>
#include <synthesis/TransformMachines/VLACalcIlluminationConvFunc.h>
#include <synthesis/TransformMachines/VLAIlluminationConvFunc.h>
#include <synthesis/TransformMachines/Utils.h>

//#include <synthesis/MeasurementComponents/EPJones.h>
#include <synthesis/MeasurementComponents/SolvableVisCal.h>
#include <synthesis/MeasurementComponents/ConvFuncDiskCache.h>

namespace casa { //# NAMESPACE CASA - BEGIN
  
  // <summary>  An FTMachine for Gridded Fourier transforms including effects of primary beam and pointing offsets and the w-term</summary>
  
  // <use visibility=export>
  
  // <reviewed reviewer="" date="" tests="" demos="">
  
  // <prerequisite>
  //   <li> <linkto class=FTMachine>FTMachine</linkto> module
  //   <li> <linkto class=SkyEquation>SkyEquation</linkto> module
  //   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
  //   <li> <linto class=EPJones>EPJones</linkto> module
  // </prerequisite>
  //
  // <etymology> 
  // FTMachine is a Machine for Fourier Transforms. Like
  // WProjectFT, nPBWProjectFT does Grid-based Fourier transforms but
  // also includes the effects of primary beam and antenna pointing
  // offsets. 
  // </etymology>
  //
  // <synopsis> 
  //
  // The <linkto class=SkyEquation>SkyEquation</linkto> needs to be
  // able to perform Fourier transforms on visibility
  // data. nPBWProjectFT allows efficient handling of direction
  // dependent effects due to the primary beam and antenna pointing
  // offsets using a <linkto class=VisBuffer>VisBuffer</linkto> which
  // encapsulates a chunk of visibility (typically all baselines for
  // one time) together with all the information needed for processing
  // (e.g. UVW coordinates).
  //
  // Using this FTMachine, errors due antenna pointing offsets can be
  // corrected during deconvolution.  One form of antenna pointing
  // error which is known a-priori is the VLA polarization squint
  // (about 6% of the Primary beam width at any frequency).  For
  // casacore::Stokes imaging, using this FTMachine, the VLA polarization squint
  // and beam polarization can also be corrected.  Also since the
  // effects of antenna pointing errors is strongest in the range of
  // 1-2GHz band (where the sky is not quite empty while the beams are
  // not too large either), this FTMachine can also be setup to
  // correct for the w-term.
  //
  // Switches are provided in the get() method to compute the
  // derivatives with respect to the parameters of the primary beam
  // (only pointing offsets for now).  This is used in the pointing
  // offset solver.
  //
  // See the documentation of other FTMachines for details about the
  // design of the FTMachines in general.
  //
  // </synopsis> 
  //
  // <example>
  // See the example for <linkto class=SkyModel>SkyModel</linkto>.
  // </example>
  //
  // <motivation>
  //
  // Encapsulate the correction of direction dependent effects via
  // visibility plane convolutions with a potentially different
  // convolution function for each baseline.
  //
  // </motivation>
  //
  // <todo asof="2005/07/21">
  //
  // <ul> Include the antenna based complex gain term as well since
  // that can interfere with the effects of pointing offsets.  
  //
  // <ul> Factor out the actual convolution functions as a separate
  // class making FTMachines for various direction dependent effects
  // generic.
  //
  // </todo>
  
  //  class EPJones;
  class SolvableVisJones;
  class nPBWProjectFT : public FTMachine {
  public:
    
    // Constructor: cachesize is the size of the cache in words
    // (e.g. a few million is a good number), tilesize is the
    // size of the tile used in gridding (cannot be less than
    // 12, 16 works in most cases). 
    // <group>
    nPBWProjectFT(int nFacets, long cachesize, casacore::String& cfCacheDirName,
		  bool applyPointingOffset=true,
		  bool doPBCorr=true,
		  int tilesize=16, 
		  float paSteps=5.0, float pbLimit=5e-2,
		  bool usezero=false);
    // </group>
    
    // Construct from a casacore::Record containing the nPBWProjectFT state
    nPBWProjectFT(const casacore::RecordInterface& stateRec);
    
    // Copy constructor
    nPBWProjectFT(const nPBWProjectFT &other);
    
    // Assignment operator
    nPBWProjectFT &operator=(const nPBWProjectFT &other);
    
    ~nPBWProjectFT();
    
    //   void setEPJones(EPJones* ep_j) {epJ = ep_j;}
    void setEPJones(SolvableVisJones* ep_j) {epJ = ep_j;}
    
    void setDOPBCorrection(bool doit=true) {doPBCorrection=doit;};
    // Initialize transform to Visibility plane using the image
    // as a template. The image is loaded and Fourier transformed.
    
    virtual void initializeToVis(casacore::ImageInterface<casacore::Complex>& image,
			 const VisBuffer& vb);
    // This version returns the gridded vis...should be used in conjunction 
    // with the version of 'get' that needs the gridded visdata 
    virtual void initializeToVis(casacore::ImageInterface<casacore::Complex>& image,
			 const VisBuffer& vb, casacore::Array<casacore::Complex>& griddedVis,
			 casacore::Vector<double>& uvscale);
    
    // Finalize transform to Visibility plane: flushes the image
    // cache and shows statistics if it is being used.
    virtual void finalizeToVis();
    
    // Initialize transform to Sky plane: initializes the image
    virtual void initializeToSky(casacore::ImageInterface<casacore::Complex>& image,  casacore::Matrix<float>& weight,
			 const VisBuffer& vb);
    
    // Finalize transform to Sky plane: flushes the image
    // cache and shows statistics if it is being used. DOES NOT
    // DO THE FINAL TRANSFORM!
    virtual void finalizeToSky();
    
    virtual void initVisBuffer(VisBuffer& vb, Type whichVBColumn);
    void initVisBuffer(VisBuffer& vb, Type whichVBColumn, int row);

    // Get actual coherence from grid by degridding
    void get(VisBuffer& vb, int row=-1);
    
    // Get the coherence from grid return it in the degrid 
    // is used especially when scratch columns are not 
    // present in ms.
    void get(VisBuffer& vb, casacore::Cube<casacore::Complex>& degrid, 
	     casacore::Array<casacore::Complex>& griddedVis, casacore::Vector<double>& scale, 
	     int row=-1);
    
    void get(VisBuffer& vb, casacore::Cube<float>& pointingOffsets, int row=-1,
	     Type whichVBColumn=FTMachine::MODEL,int Conj=0)
    {
      get(vb,vb,vb,pointingOffsets,row,whichVBColumn,whichVBColumn,Conj,0);
    }
    
    void get(VisBuffer& vb, VisBuffer& gradAzVB,VisBuffer& gradElVB,
	     casacore::Cube<float>& pointingOffsets,int row=-1,
	     Type whichVBColumn=FTMachine::MODEL,
	     Type whichGradVBColumn=FTMachine::MODEL,
	     int Conj=0, int doGrad=1) ;
  void nget(VisBuffer& vb,
	    // These offsets should be appropriate for the VB
	    casacore::Array<float>& l_off, casacore::Array<float>& m_off,
	    casacore::Cube<casacore::Complex>& Mout,
	    casacore::Cube<casacore::Complex>& dMout1,
	    casacore::Cube<casacore::Complex>& dMout2,
	    int Conj=0, int doGrad=1);
    // Get the coherence from grid return it in the degrid 
    // is used especially when scratch columns are not 
    // present in ms.
    void get(VisBuffer& vb, casacore::Cube<casacore::Complex>& degrid, 
	     casacore::Array<casacore::Complex>& griddedVis, casacore::Vector<double>& scale, 
	     casacore::Cube<float>& pointingOffsets,int row=-1);
    
    
    
    
    
    
    // Put coherence to grid by gridding.
    void put(const VisBuffer&,
	     casacore::TempImage<casacore::Complex>&, casacore::Vector<double>&, int,
	     casacore::UVWMachine*, bool) 
    {
      //    throw(casacore::AipsError("nPBWProjectFT::put is not implemented"));
    }
    void put(const VisBuffer& vb, int row=-1, bool dopsf=false,
	     FTMachine::Type type=FTMachine::OBSERVED);
    
    // Make the entire image
    void makeImage(FTMachine::Type type,
		   VisSet& vs,
		   casacore::ImageInterface<casacore::Complex>& image,
		   casacore::Matrix<float>& weight);
    
    // Get the final image: do the Fourier transform and
    // grid-correct, then optionally normalize by the summed weights
    virtual casacore::ImageInterface<casacore::Complex>& getImage(casacore::Matrix<float>&, bool normalize=true);
    virtual void normalizeImage(casacore::Lattice<casacore::Complex>& /*skyImage*/,
			      const casacore::Matrix<double>& /*sumOfWts*/,
			      casacore::Lattice<float>& /*sensitivityImage*/,
			      bool /*fftNorm*/)
    {throw(casacore::AipsError("nPBWProjectFT::normalizeImage() called"));}
    
    // Get the final weights image
    void getWeightImage(casacore::ImageInterface<float>&, casacore::Matrix<float>&);
    
    // Save and restore the nPBWProjectFT to and from a record
    bool toRecord(casacore::String& error, casacore::RecordInterface& outRec, 
		  bool withImage=false, const casacore::String diskimage="");
    bool fromRecord(casacore::String& error, const casacore::RecordInterface& inRec);
    
    // Can this FTMachine be represented by Fourier convolutions?
    bool isFourier() {return true;}
    
    //  casacore::Bool changed(const VisBuffer& vb) {return vpSJ->changed(vb,1);};
    bool changed(const VisBuffer& ) {return false;}
    
    virtual int findPointingOffsets(const VisBuffer&, casacore::Array<float>&, casacore::Array<float>&,
				    bool Evaluate=true);
    virtual int findPointingOffsets(const VisBuffer&, casacore::Cube<float>&,
			    casacore::Array<float>&, casacore::Array<float>&,
			    bool Evaluate=true);
    virtual double getVBPA(const VisBuffer& vb) 
    {
      // if (!rotateAperture_p) return currentCFPA;
      // else return getPA(vb);
      return getPA(vb);
    };
    casacore::MDirection::Convert makeCoordinateMachine(const VisBuffer&,
					      const casacore::MDirection::Types&,
					      const casacore::MDirection::Types&,
					      casacore::MEpoch& last);
    /*
      void makePB(const VisBuffer& vb,
      casacore::TempImage<casacore::Float>& PB,
      casacore::IPosition& shape,casacore::CoordinateSystem& coord);
      
      void makeAveragePB(const VisBuffer& vb, 
      const casacore::ImageInterface<casacore::Complex>& image,
      casacore::Int& polInUse,
      casacore::TempImage<casacore::Float>& PB,
      casacore::TempImage<casacore::Float>& avgPB);
    */
    //
    // Make a sensitivity image (sensitivityImage), given the gridded
    // weights (wtImage).  These are related to each other by a
    // Fourier transform and normalization by the sum-of-weights
    // (sumWt) and normalization by the product of the 2D FFT size
    // along each axis.  If doFFTNorm=false, normalization by the FFT
    // size is not done.  If sumWt is not provided, normalization by
    // the sum of weights is also not done.
    //
    virtual void makeSensitivityImage(casacore::Lattice<casacore::Complex>& wtImage,
				      casacore::ImageInterface<float>& sensitivityImage,
				      const casacore::Matrix<float>& sumWt=casacore::Matrix<float>(),
				      const bool& doFFTNorm=true);
    virtual bool makeAveragePB0(const VisBuffer& vb, 
		       const casacore::ImageInterface<casacore::Complex>& image,
		       int& polInUse,
		       casacore::TempImage<float>& avgPB);
    /*
    void makeAveragePB(const VisBuffer& vb, 
		       const casacore::ImageInterface<casacore::Complex>& image,
		       casacore::Int& polInUse,
		       casacore::TempImage<casacore::Float>& avgPB);
    */
    void makeConjPolMap(const VisBuffer& vb, const casacore::Vector<int> cfPolMap, casacore::Vector<int>& conjPolMap);
    //    casacore::Vector<casacore::Int> makeConjPolMap(const VisBuffer& vb);
    void makeCFPolMap(const VisBuffer& vb, casacore::Vector<int>& polM);
    //    void reset() {vpSJ->reset();}
    void reset() {paChangeDetector.reset();}

    void setPAIncrement(const casacore::Quantity &paIncrement);

    casacore::Vector<int>& getPolMap() {return polMap;};
    virtual casacore::String name() const { return "PBWProjectFT";};
    virtual bool verifyAvgPB(casacore::ImageInterface<float>& pb, casacore::ImageInterface<float>& sky)
    {return verifyShapes(pb.shape(),sky.shape());}
    virtual bool verifyAvgPB(casacore::ImageInterface<float>& pb, casacore::ImageInterface<casacore::Complex>& sky)
    {return verifyShapes(pb.shape(),sky.shape());}
    virtual bool verifyShapes(casacore::IPosition shape0, casacore::IPosition shape1);
    bool findSupport(casacore::Array<casacore::Complex>& func, float& threshold, int& origin, int& R);
    void makeAntiAliasingOp(casacore::Vector<casacore::Complex>& val, const int len);
    void makeAntiAliasingCorrection(casacore::Vector<casacore::Complex>& correction, 
				    const casacore::Vector<casacore::Complex>& op, 
				    const int nx);
    void applyAntiAliasingOp(casacore::ImageInterface<casacore::Complex>& cf, 
			     casacore::Vector<casacore::IPosition>& offset,
			     int op=0, 
			     bool Square=false);
    void applyAntiAliasingOp(casacore::ImageInterface<float>& cf, 
			     casacore::Vector<casacore::IPosition>& offset,
			     int op=0, 
			     bool Square=false);
    void correctAntiAliasing(casacore::Lattice<casacore::Complex>& cf);
    virtual void setMiscInfo(const int qualifier){(void)qualifier;};
    virtual void ComputeResiduals(VisBuffer&/*vb*/, bool /*useCorrected*/) {};

  protected:
    
    // Padding in FFT
    float padding_p;
    
    int nint(double val){return int(floor(val+0.5));};
    
    // Make the PB part of the convolution function
    int makePBPolnCoords(//const casacore::ImageInterface<casacore::Complex>& image,
			 casacore::CoordinateSystem& coord, const VisBuffer& vb);
    // Locate convolution functions on the disk
    int locateConvFunction(int Nw, int polInUse, const VisBuffer& vb, float &pa);
    void cacheConvFunction(int which, casacore::Array<casacore::Complex>& cf, casacore::CoordinateSystem& coord);
    // Find the convolution function
    void findConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
			  const VisBuffer& vb);
    void makeConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
			  const VisBuffer& vb, float pa);
    
    int nWPlanes_p;
    
    // Get the appropriate data pointer
    casacore::Array<casacore::Complex>* getDataPointer(const casacore::IPosition&, bool);
    
    void ok();
    
    void init();
    //    casacore::Int getVisParams();
    int getVisParams(const VisBuffer& vb);
    // Is this record on Grid? check both ends. This assumes that the
    // ends bracket the middle
    bool recordOnGrid(const VisBuffer& vb, int rownr) const;
    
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
    //casacore::Lattice<casacore::Complex> * arrayLattice;
    std::shared_ptr<casacore::Lattice<casacore::Complex> > arrayLattice;
    
    // Lattice. For non-tiled gridding, this will point to arrayLattice,
    //  whereas for tiled gridding, this points to the image
    //casacore::Lattice<casacore::Complex>* lattice;
    std::shared_ptr<casacore::Lattice<casacore::Complex> > lattice;
    
    float maxAbsData;
    
    // Useful IPositions
    casacore::IPosition centerLoc, offsetLoc;
    
    // Image Scaling and offset
    casacore::Vector<double> uvScale, uvOffset;
    
    // casacore::Array for non-tiled gridding
    casacore::Array<casacore::Complex> griddedData;
    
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
    casacore::Array<casacore::Complex> convWeights;
    casacore::CoordinateSystem convFuncCS_p;
    int convSize;
    //
    // casacore::Vector to hold the support size info. for the convolution
    // functions pointed to by the elements of convFunctions_p.  The
    // co-ordinates of this array are (W-term, Poln, PA).
    //
    int convSampling;
    casacore::Cube<int> convSupport, convWtSupport;
    //
    // Holder for the pointers to the convolution functions. Each
    // convolution function itself is a complex 3D array (U,V,W) per
    // PA.
    //
    casacore::PtrBlock < casacore::Array<casacore::Complex> *> convFuncCache, convWeightsCache;
    //    casacore::Array<casacore::Complex>* convFunc_p;

    //
    // The index into the conv. func. cache for the current conv. func.
    // 
    int PAIndex;
    //
    // If true, all convolution functions are in the cache.
    //
    bool convFuncCacheReady;

    int wConvSize;
    
    int lastIndex_p;
    
    int getIndex(const casacore::MSPointingColumns& mspc, const double& time,
		 const double& interval);
    
    bool getXYPos(const VisBuffer& vb, int row);
    //    VPSkyJones *vpSJ;
    //
    // The PA averaged (and potentially antenna averaged) PB for
    // normalization
    //
    casacore::TempImage<float> avgPB;
    //
    // No. of vis. polarization planes used in making the user defined
    // casacore::Stokes images
    //
    int polInUse, bandID_p;
    int maxConvSupport;
    //
    // Percentage of the peak of the PB after which the image is set
    // to zero.
    //
    float pbLimit_p;

    //    EPJones *epJ;
    SolvableVisJones *epJ;
    double HPBW, Diameter_p, sigma;
    int Nant_p;
    int doPointing;
    bool doPBCorrection;
    bool makingPSF;
    
    casacore::Unit Second, Radian, Day;
    casacore::Array<float> l_offsets,m_offsets;
    int noOfPASteps;
    casacore::Vector<float> pbPeaks;
    bool pbNormalized,resetPBs,rotateAperture_p;
    casacore::Vector<float> paList;
    ConvFuncDiskCache cfCache;
    double currentCFPA;
    ParAngleChangeDetector paChangeDetector;
    casacore::Vector<int> cfStokes;
    casacore::Vector<casacore::Complex> Area;
    double cfRefFreq_p;
    bool avgPBSaved;
    bool avgPBReady;
    casacore::Vector<casacore::Complex> antiAliasingOp,antiAliasingCorrection;
    float lastPAUsedForWtImg;
    //    VLACalcIlluminationConvFunc vlaPB;
    //
    //----------------------------------------------------------------------
    //
    virtual void normalizeAvgPB();
    virtual void runFortranGet(casacore::Matrix<double>& uvw,casacore::Vector<double>& dphase,
		       casacore::Cube<casacore::Complex>& visdata,
		       casacore::IPosition& s,
		       //casacore::Cube<casacore::Complex>& gradVisAzData,
		       //casacore::Cube<casacore::Complex>& gradVisElData,
		       //casacore::IPosition& gradS,
		       int& Conj,
		       casacore::Cube<int>& flags,casacore::Vector<int>& rowFlags,
		       int& rownr,casacore::Vector<double>& actualOffset,
		       casacore::Array<casacore::Complex>* dataPtr,
		       int& aNx, int& aNy, int& npol, int& nchan,
		       VisBuffer& vb,int& Nant_p, int& scanNo,
		       double& sigma,
		       casacore::Array<float>& raoffsets,
		       casacore::Array<float>& decoffsets,
		       double area,
		       int& doGrad,int paIndex);
    virtual void runFortranPut(casacore::Matrix<double>& uvw,casacore::Vector<double>& dphase,
		       const casacore::Complex& visdata_p,
		       casacore::IPosition& s,
		       //casacore::Cube<casacore::Complex>& gradVisAzData,
		       //casacore::Cube<casacore::Complex>& gradVisElData,
		       //casacore::IPosition& gradS,
		       int& Conj,
		       casacore::Cube<int>& flags,casacore::Vector<int>& rowFlags,
		       const casacore::Matrix<float>& weight,
		       int& rownr,casacore::Vector<double>& actualOffset,
		       casacore::Array<casacore::Complex>& dataPtr,
		       int& aNx, int& aNy, int& npol, int& nchan,
		       const VisBuffer& vb,int& Nant_p, int& scanNo,
		       double& sigma,
		       casacore::Array<float>& raoffsets,
		       casacore::Array<float>& decoffsets,
		       casacore::Matrix<double>& sumWeight,
		       double& area,
		       int& doGrad,
		       int& doPSF,int paIndex);
  void runFortranGetGrad(casacore::Matrix<double>& uvw,casacore::Vector<double>& dphase,
			 casacore::Cube<casacore::Complex>& visdata,
			 casacore::IPosition& s,
			 casacore::Cube<casacore::Complex>& gradVisAzData,
			 casacore::Cube<casacore::Complex>& gradVisElData,
			 //			 casacore::IPosition& gradS,
			 int& Conj,
			 casacore::Cube<int>& flags,casacore::Vector<int>& rowFlags,
			 int& rownr,casacore::Vector<double>& actualOffset,
			 casacore::Array<casacore::Complex>* dataPtr,
			 int& aNx, int& aNy, int& npol, int& nchan,
			 VisBuffer& vb,int& Nant_p, int& scanNo,
			 double& sigma,
			 casacore::Array<float>& l_off,
			 casacore::Array<float>& m_off,
			 double area,
			 int& doGrad,
			 int paIndex);
  };
  
  //void saveImmage(casacore::TempImage<casacore::Complex>& convFunc, casacore::Int wConvSize);
} //# NAMESPACE CASA - END

#endif
