#include <memory>
//# AWProjectFT.h: Definition for AWProjectFT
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

#ifndef SYNTHESIS_TRANSFORM2_AWPROJECTFT_H
#define SYNTHESIS_TRANSFORM2_AWPROJECTFT_H

#include <synthesis/TransformMachines2/VLACalcIlluminationConvFunc.h>
#include <synthesis/TransformMachines2/VLAIlluminationConvFunc.h>
#include <synthesis/TransformMachines2/AWVisResampler.h>
//#include <synthesis/MeasurementComponents/ConvolutionFunction.h>
//#include <synthesis/TransformMachines2/EVLAConvFunc.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#include <synthesis/MeasurementComponents/SolvableVisCal.h>
#include <synthesis/TransformMachines2/VPSkyJones.h>
#include <synthesis/TransformMachines2/FTMachine.h>
#include <synthesis/TransformMachines2/PolOuterProduct.h>
//#include <synthesis/MeasurementComponents/CFCache.h>
#include <synthesis/TransformMachines2/Utils.h>

#include <casacore/scimath/Mathematics/FFTServer.h>
//#include <msvis/MSVis/VisBuffer.h>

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
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

#include <synthesis/TransformMachines2/AWConvFunc.h>
#include <synthesis/TransformMachines2/ATerm.h>
#include <synthesis/TransformMachines2/VB2CFBMap.h>
#include <synthesis/TransformMachines2/PointingOffsets.h>

#include <casacore/casa/OS/Timer.h>

namespace casa { //# NAMESPACE CASA - BEGIN
  
  // namespace vi
  // { 
  //   class VisBuffer2;
  //   class VisibilityIterator2;
  // }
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
  // WProjectFT, AWProjectFT does Grid-based Fourier transforms but
  // also includes the effects of primary beam and antenna pointing
  // offsets. 
  // </etymology>
  //
  // <synopsis> 
  //
  // The <linkto class=SkyEquation>SkyEquation</linkto> needs to be
  // able to perform Fourier transforms on visibility
  // data. AWProjectFT allows efficient handling of direction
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
  namespace refim{
  class AWProjectFT : public FTMachine {
  public:
    static ATerm* createTelescopeATerm(const casacore::String& telescopeName, 
				       const bool& isATermOn);
    static std::shared_ptr<ConvolutionFunction> makeCFObject(const casacore::String& telescopeName,
								  const bool aTermOn,
								  const bool psTermOn,
								  const bool wTermOn,
								  const bool mTermOn,
								  const bool wBAWP,
								  const bool conjBeams);
    AWProjectFT();
    
    // Constructor: cachesize is the size of the cache in words
    // (e.g. a few million is a good number), tilesize is the
    // size of the tile used in gridding (cannot be less than
    // 12, 16 works in most cases). 
    // <group>
    AWProjectFT(int nFacets, long cachesize, 
		std::shared_ptr<CFCache>& cfcache,
		std::shared_ptr<ConvolutionFunction>& cf,
		std::shared_ptr<VisibilityResamplerBase>& visResampler,
		bool applyPointingOffset=true,
		/* casacore::Vector<casacore::Float> PointingOffsetSigDev={10,10}, */
		vector<float> pointingOffsetSigDev={10,10},
		bool doPBCorr=true,
		int tilesize=16, 
		float pbLimit=5e-4,
		bool usezero=false,
		bool conjBeams_p=true,
		bool doublePrecGrid=false,
		PolOuterProduct::MuellerType muellerType=PolOuterProduct::FULL);
    // </group>
    
    // Construct from a casacore::Record containing the AWProjectFT state
    AWProjectFT(const casacore::RecordInterface& stateRec);
    
    // Copy constructor
    AWProjectFT(const AWProjectFT &other);
    
    // Assignment operator
    AWProjectFT &operator=(const AWProjectFT &other);
    
    ~AWProjectFT();
    
    //   void setEPJones(EPJones* ep_j) {epJ = ep_j;}
    void setEPJones(SolvableVisJones* ep_j) {epJ_p.reset(ep_j);}
    
    virtual void setDOPBCorrection(bool doit=true) {doPBCorrection=doit;};
    virtual bool getDOPBCorrection() {return doPBCorrection;};
    virtual void setConjBeams(bool useit=true) {conjBeams_p=useit;};
    virtual bool getConjBeams() {return conjBeams_p;};

    // CAS-12220: grid the PSF with a flat (prolate-spheroidal) kernel instead of
    // the A-term CF, so the spectral (Taylor-term) PSF is PB-free. Off by default
    // (preserves the PB-weighted PSF). The weight/sensitivity pass keeps the A-term.
    virtual void setFlatPSF(bool useit=true) {flatPSF_p=useit;};
    virtual bool getFlatPSF() {return flatPSF_p;};
    // CAS-12220: inject the A-term-off convolution-function ctor used to build the
    // flat PSF CFs (cfpsf2_p). Built in the plumbing beside convFuncCtor_p, where the
    // telescope name is available (createTelescopeATerm needs it even with A-term off).
    virtual void setFlatConvFunc(std::shared_ptr<ConvolutionFunction>& cf) {flatConvFuncCtor_p=cf;};

    virtual float getPBLimit() {return pbLimit_p;};
    // Initialize transform to Visibility plane using the image
    // as a template. The image is loaded and Fourier transformed.
    
    void setObservatoryLocation(const casacore::MPosition& mLocation) {mLocation_p=mLocation;};
    
    // Vectorized version of initializeToVis.  Required since
    // MultiTermFTM needs vectorized version. And this is implemented
    // in FTMachine (the baseclass).  And one relies on static_cast in
    // Imager::createFTMachine() (or is it in CSE?) to cast the
    // pointer to specific types such that this methods gets called
    // when the FTMachine pointer is of type AWProjectFT.
    virtual void initializeToVis(casacore::Block<std::shared_ptr<casacore::ImageInterface<casacore::Complex> > > & compImageVec,
				 casacore::PtrBlock<casacore::SubImage<float> *> & modelImageVec, 
				 casacore::PtrBlock<casacore::SubImage<float> *>& weightImageVec, 
				 casacore::PtrBlock<casacore::SubImage<float> *>& fluxScaleVec, 
				 casacore::Block<casacore::Matrix<float> >& weightsVec,
				 const vi::VisBuffer2& vb);

    virtual void initializeToVis(casacore::ImageInterface<casacore::Complex>& image,
				 const vi::VisBuffer2& vb);
    // This version returns the gridded vis...should be used in conjunction 
    // with the version of 'get' that needs the gridded visdata 
    virtual void initializeToVis(casacore::ImageInterface<casacore::Complex>& image,
				 const vi::VisBuffer2& vb, casacore::Array<casacore::Complex>& griddedVis,
				 casacore::Vector<double>& uvscale);
    
    // Finalize transform to Visibility plane: flushes the image
    // cache and shows statistics if it is being used.
    virtual void finalizeToVis();
    
    // Initialize transform to Sky plane: initializes the image
    virtual void initializeToSky(casacore::ImageInterface<casacore::Complex>& image,  casacore::Matrix<float>& weight,
				 const vi::VisBuffer2& vb);
    
    // Finalize transform to Sky plane: flushes the image
    // cache and shows statistics if it is being used. DOES NOT
    // DO THE FINAL TRANSFORM!
    virtual void finalizeToSky();
    
    virtual void initVisBuffer(vi::VisBuffer2& vb, Type whichVBColumn);
    void initVisBuffer(vi::VisBuffer2& vb, Type whichVBColumn, int row);

    // Get actual coherence from grid by degridding
    void get(vi::VisBuffer2& vb, int row=-1);
    
    // Get the coherence from grid return it in the degrid 
    // is used especially when scratch columns are not 
    // present in ms.
    void get(vi::VisBuffer2& vb, casacore::Cube<casacore::Complex>& degrid, 
	     casacore::Array<casacore::Complex>& griddedVis, casacore::Vector<double>& scale, 
	     int row=-1);
    
    void get(vi::VisBuffer2& vb, casacore::Cube<float>& pointingOffsets, int row=-1,
	     FTMachine::Type whichVBColumn=FTMachine::MODEL,int Conj=0)
    {
      get(vb,vb,vb,pointingOffsets,row,whichVBColumn,whichVBColumn,Conj,0);
    }
    
    void get(vi::VisBuffer2& vb, vi::VisBuffer2& gradAzVB,vi::VisBuffer2& gradElVB,
	     casacore::Cube<float>& pointingOffsets,int row=-1,
	     Type whichVBColumn=FTMachine::MODEL,
	     Type whichGradVBColumn=FTMachine::MODEL,
	     int Conj=0, int doGrad=1) ;
    void nget(vi::VisBuffer2& vb,
	    // These offsets should be appropriate for the VB
	    casacore::Array<float>& l_off, casacore::Array<float>& m_off,
	    casacore::Cube<casacore::Complex>& Mout,
	    casacore::Cube<casacore::Complex>& dMout1,
	    casacore::Cube<casacore::Complex>& dMout2,
	    int Conj=0, int doGrad=1);
    // Get the coherence from grid return it in the degrid 
    // is used especially when scratch columns are not 
    // present in ms.
    void get(vi::VisBuffer2& vb, casacore::Cube<casacore::Complex>& degrid, 
	     casacore::Array<casacore::Complex>& griddedVis, casacore::Vector<double>& scale, 
	     casacore::Cube<float>& pointingOffsets,int row=-1);
    
    
    // Put coherence to grid by gridding.
    void put(const vi::VisBuffer2&,
	     casacore::TempImage<casacore::Complex>&, casacore::Vector<double>&, int,
	     casacore::UVWMachine*, bool) 
    {
      //    throw(casacore::AipsError("AWProjectFT::put is not implemented"));
    }
    void put(const vi::VisBuffer2& vb, int row=-1, bool dopsf=false,
	     FTMachine::Type type=FTMachine::OBSERVED);

    virtual std::shared_ptr<std::complex<double>> getGridPtr(size_t& size) const override;
    virtual std::shared_ptr<double> getSumWeightsPtr(size_t& size) const override;

    // Make the entire image using a ROVisIter
    // virtual void makeImage(FTMachine::Type,
    // 			   ROVisibilityIterator&,
    // 			   casacore::ImageInterface<casacore::Complex>&,
    // 			   casacore::Matrix<casacore::Float>&) {};

    // Make the entire image
    // void makeImage(FTMachine::Type type,
    // 		   VisSet& vs,
    // 		   casacore::ImageInterface<casacore::Complex>& image,
    // 		   casacore::Matrix<casacore::Float>& weight);
    
    // Get the final image: do the Fourier transform and
    // grid-correct, then optionally normalize by the summed weights
    virtual casacore::ImageInterface<casacore::Complex>& getImage(casacore::Matrix<float>&, bool normalize=true);

    // Get the final weights image
    void getWeightImage(casacore::ImageInterface<float>&, casacore::Matrix<float>&);
    //Put the weights image so that it is not calculated again
    virtual void setWeightImage(casacore::ImageInterface<float>& weightImage);
    
    
    // Save and restore the AWProjectFT to and from a record
    bool toRecord(casacore::RecordInterface& outRec,  bool withImage=false);
    bool fromRecord(const casacore::RecordInterface& inRec);
    
    // Can this FTMachine be represented by Fourier convolutions?
    bool isFourier() {return true;}
    
    //  casacore::Bool changed(const VisBuffer& vb) {return vpSJ->changed(vb,1);};
    //    casacore::Bool changed(const VisBuffer& vb) {return false;}
    
    virtual int findPointingOffsets(const vi::VisBuffer2&, casacore::Array<float>&, casacore::Array<float>&,
				    bool Evaluate=true);
    virtual int findPointingOffsets(const vi::VisBuffer2&, casacore::Cube<float>&,
				    casacore::Array<float>&, casacore::Array<float>&,
				    bool Evaluate=true);
    virtual double getVBPA(const vi::VisBuffer2& vb) 
    {
      // if (!rotateApertureOTP_p) return currentCFPA;
      // else return getPA(vb);
      return getPA(vb);
    };
    casacore::MDirection::Convert makeCoordinateMachine(const vi::VisBuffer2&,
					      const casacore::MDirection::Types&,
					      const casacore::MDirection::Types&,
					      casacore::MEpoch& last);
    //
    // Make a sensitivity image (sensitivityImage), given the gridded
    // weights (wtImage).  These are related to each other by a
    // Fourier transform and normalization by the sum-of-weights
    // (sumWt) and normalization by the product of the 2D FFT size
    // along each axis.  If doFFTNorm=false, normalization by the FFT
    // size is not done.  If sumWt is not provided, normalization by
    // the sum of weights is also not done.
    //
    virtual void makeSensitivityImage(casacore::Lattice<casacore::Complex>&,// wtImage,
				      casacore::ImageInterface<float>&,// sensitivityImage,
				      const casacore::Matrix<float>&,// sumWt=casacore::Matrix<casacore::Float>(),
				      const bool& ) {};
    virtual void makeSensitivityImage(const vi::VisBuffer2& vb, 
				      const casacore::ImageInterface<casacore::Complex>& imageTemplate,
				      casacore::ImageInterface<float>& sensitivityImage);

    //
    // Given the sky image (Fourier transform of the visibilities),
    // sum of weights and the sensitivity image, this method replaces
    // the skyImage with the normalized image of the sky.
    //
    // These are now implement in the FTMachine base class.  
    //
    // These can't be left here since now the design depends on
    // getting the correct version called due to static type casting
    // of FTM pointer and not on inheretance and and specialization
    // via overloading.

    virtual casacore::ImageInterface<float>& getSensitivityImage() {return *avgPB_p;}
    virtual casacore::Matrix<double>& getSumOfWeights() {return sumWeight;};
    virtual casacore::Matrix<double>& getSumOfCFWeights() {return sumCFWeight;};

    void makeConjPolMap(const vi::VisBuffer2& vb, const casacore::Vector<int> cfPolMap, 
			casacore::Vector<int>& conjPolMap);

    void makeCFPolMap(const vi::VisBuffer2& vb, const casacore::Vector<int>& cfstokes, 
		      casacore::Vector<int>& polM);

    void reset() {paChangeDetector.reset();}

    void setPAIncrement(const casacore::Quantity &computePAIncr, const casacore::Quantity &rotateOTFPAIncr);

    casacore::Vector<int>& getPolMap() {return polMap;};
    virtual casacore::String name() const { return "AWProjectFT";};
    virtual bool verifyAvgPB(casacore::ImageInterface<float>& pb, casacore::ImageInterface<float>& sky)
    {return verifyShapes(pb.shape(),sky.shape());}

    virtual bool verifyAvgPB(casacore::ImageInterface<float>& pb, casacore::ImageInterface<casacore::Complex>& sky)
    {return verifyShapes(pb.shape(),sky.shape());}

    virtual bool verifyShapes(casacore::IPosition shape0, casacore::IPosition shape1);

    inline virtual float pbFunc(const float& a, const float& limit) 
    {float tt=sqrt(a);return  (abs(tt) >= limit)?tt:1.0;};
    // {if (abs(a) >= limit) return (a);else return 1.0;};

    inline virtual casacore::Complex pbFunc(const casacore::Complex& a, const float& limit) 
    {if (abs(a)>=limit) return (a); else return casacore::Complex(1.0,0.0);};

    virtual void setMiscInfo(const int qualifier)
    {
      sensitivityPatternQualifier_p=qualifier;
      sensitivityPatternQualifierStr_p = ".tt"+casacore::ValueToString(sensitivityPatternQualifier_p);
    }
    virtual void ComputeResiduals(vi::VisBuffer2&vb, bool useCorrected);
    void makeWBCFWt(CFStore2& cfs,const double imRefFreq);

    virtual const std::shared_ptr<refim::FTMachine>& getFTM2(const bool )
    {
      return self_p;
    }

    CFBStruct cfbst_pub;
    // Image Scaling and offset
    casacore::Vector<double> uvScale, uvOffset;
  protected:
    
    int nint(double val) {return int(floor(val+0.5));};

    // Find the convolution function
    virtual void findConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
			  const vi::VisBuffer2& vb);
    
    // Get the appropriate data pointer
    casacore::Array<casacore::Complex>* getDataPointer(const casacore::IPosition&, bool);
    
    void ok();
    
    virtual void init(const vi::VisBuffer2& vb);
    //    virtual void initPolInfo(const vi::VisBuffer2& vb);
    // Is this record on Grid? check both ends. This assumes that the
    // ends bracket the middle
    bool recordOnGrid(const vi::VisBuffer2& vb, int rownr) const;
    
    // Padding in FFT
    float padding_p;
    
    int nWPlanes_p;
    // Image cache
    casacore::LatticeCache<casacore::Complex> * imageCache;
    
    // Sizes
    long cachesize;
    int tilesize;
    
    // Gridder
    casacore::ConvolveGridder<double, casacore::Complex>* gridder;
    
    // Is this tiled?
    bool isTiled;
    
    // // casacore::Array lattice
    // std::shared_ptr<casacore::Lattice<casacore::Complex> > arrayLattice;
    
    // Lattice. For non-tiled gridding, this will point to arrayLattice,
    //  whereas for tiled gridding, this points to the image
    std::shared_ptr<casacore::Lattice<casacore::Complex> > lattice;
    
    float maxAbsData;
    
    // Useful IPositions
    casacore::IPosition centerLoc, offsetLoc;
    
    //    casacore::DirectionCoordinate directionCoord;
    casacore::MDirection::Convert* pointingToImage;
    
    // Grid/degrid zero spacing points?
    bool usezero_p;
    
    //
    // casacore::Vector to hold the support size info. for the convolution
    // functions pointed to by the elements of convFunctions_p.  The
    // co-ordinates of this array are (W-term, Poln, PA).
    //
    int // convSize,
      convSampling, wConvSize, lastIndex_p;
    
    //
    // The average PB for sky image normalization
    //
    std::shared_ptr<casacore::ImageInterface<float> > avgPB_p;
    //
    // No. of vis. polarization planes used in making the user defined
    // casacore::Stokes images
    //
    int maxConvSupport;
    //
    // Percentage of the peak of the PB after which the image is set
    // to zero.
    //
    std::shared_ptr<SolvableVisJones> epJ_p;
    double sigma;
    int Nant_p, doPointing;
    bool doPBCorrection, makingPSF, conjBeams_p;
    // CAS-12220: flat (PB-free) PSF gridding toggle. See setFlatPSF().
    bool flatPSF_p;

    ParAngleChangeDetector paChangeDetector;
    double rotateOTFPAIncr_p, computePAIncr_p;

    casacore::Unit Second, Radian, Day;
    casacore::Array<float> l_offsets,m_offsets;
    casacore::Vector<float> pbPeaks, paList;

    double currentCFPA, cfRefFreq_p, imRefFreq_p;
    float lastPAUsedForWtImg;
    bool pbNormalized_p;
    casacore::Vector<bool> paNdxProcessed_p;
    //
    //----------------------------------------------------------------------
    //
    // virtual void normalizeAvgPB();
    // virtual void normalizeAvgPB(casacore::ImageInterface<casacore::Complex>& inImage,
    // 				casacore::ImageInterface<casacore::Float>& outImage);
    virtual void resampleDataToGrid(casacore::Array<casacore::Complex>& griddedData, VBStore& vbs, 
				    const vi::VisBuffer2& vb, bool& dopsf);
    virtual void resampleDataToGrid(casacore::Array<casacore::DComplex>& griddedData, VBStore& vbs, 
				    const vi::VisBuffer2& vb, bool& dopsf);
    virtual void resampleGridToData(VBStore& vbs, casacore::Array<casacore::Complex>& griddedData,
				    const vi::VisBuffer2& vb);

    virtual void setupVBStore(VBStore& vbs,
			      const vi::VisBuffer2& vb,
			      const casacore::Matrix<float>& imagingweight,
			      const casacore::Cube<casacore::Complex>& visData,
			      const casacore::Matrix<double>& uvw,
			      const casacore::Cube<int>& flagCube,
			      const casacore::Vector<double>& dphase,
			      const bool& doPSF,
			      const casacore::Vector<int> &gridShape);

    //    AWVisResampler visResampler_p;
    std::shared_ptr<VisibilityResamplerBase> visResampler_p;
    int sensitivityPatternQualifier_p;
    casacore::String sensitivityPatternQualifierStr_p;
    CFStore rotatedConvFunc_p;
    //std::shared_ptr<CFStore2> cfs2_p, cfwts2_p;
    // CAS-12220: third CF store for the flat (PB-free) PSF pass — analogous to the
    // base cfs2_p/cfwts2_p. flatConvFuncCtor_p is an AWConvFunc built with the A-term
    // switched off (prolate spheroidal only); cfpsf2_p holds its CFs, filled once and
    // guarded by cfpsfReady_p. Not made persistent (kept out of the on-disk CFCache).
    std::shared_ptr<CFStore2> cfpsf2_p;
    std::shared_ptr<ConvolutionFunction> flatConvFuncCtor_p;
    bool cfpsfReady_p;
    casacore::Vector<int> ConjCFMap_p, CFMap_p;

    casacore::Timer timer_p;
    double runTime1_p;

    PolOuterProduct::MuellerType muellerType_p;

    int previousSPWID_p;

    std::shared_ptr<refim::FTMachine> self_p;
    std::shared_ptr<refim::VB2CFBMap> vb2CFBMap_p;
    std::shared_ptr<refim::PointingOffsets> po_p;
    bool wbAWP_p;
    double timemass_p, timegrid_p, timedegrid_p;
#include "AWProjectFT.FORTRANSTUFF.INC"
  };
} //# NAMESPACE CASA - END
};
#endif
