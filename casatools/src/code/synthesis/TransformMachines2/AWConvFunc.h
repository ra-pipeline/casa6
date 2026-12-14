#include <memory>
// -*- C++ -*-
//# AWConvFunc.h: Definition of the AWConvFunc class
//# Copyright (C) 1997-2023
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
//
#ifndef SYNTHESIS_TRANSFORM2_AWCONVFUNC_H
#define SYNTHESIS_TRANSFORM2_AWCONVFUNC_H

#include <string>

#include <synthesis/TransformMachines2/ConvolutionFunction.h>
#include <synthesis/TransformMachines2/PolOuterProduct.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <synthesis/TransformMachines2/CFStore.h>
#include <synthesis/TransformMachines2/CFStore2.h>
#include <synthesis/TransformMachines2/CFBuffer.h>
#include <synthesis/TransformMachines2/VB2CFBMap.h>
#include <synthesis/TransformMachines2/PSTerm.h>
#include <synthesis/TransformMachines2/WTerm.h>
#include <synthesis/TransformMachines2/ATerm.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/Arrays/ArrayFwd.h>
#include <msvis/MSVis/VisBuffer2.h>
namespace casacore{

  template<class T> class ImageInterface;

}

namespace casa { //# NAMESPACE CASA - BEGIN
  using namespace vi;
  //  class VisBuffer2;
  //
  //-------------------------------------------------------------------------------------------
  //
  namespace refim{
    //forward decs
    class WPConvFunc;
    class EVLAAperture;
  class AWConvFunc : public ConvolutionFunction
  {
  public:
    AWConvFunc(const std::shared_ptr<ATerm> ATerm,
	       const std::shared_ptr<PSTerm> psTerm,
	       const std::shared_ptr<WTerm> wTerm,
	       const bool wbAWP=false,
	       const bool conjPB=true);
    
    //this constructor is from 2023 to generate aw convfunc on the fly
    //For now noot using generic Aterm but specificall ELVA/VLA specialization
    AWConvFunc(std::shared_ptr<EVLAAperture> aterm, std::shared_ptr<WPConvFunc> wterm);
    
    
    
    

    ~AWConvFunc() {};
    //Makes the FT of PB (should be replicated to apply product of 2 different VP for 
    //heterogenous array
    // No oversampling at this stage
    // return conv function RR, RL, LR LL and freq axis as long a freq vector, 
    // supports are freqlist long
    // if dosquint=false pa ignored and a average RR, LL  beam is made
    // The shape of convFunc is [convSize, convSize, 4, len(freqlist)]
    // npix will be support on which the beam will be calculated
    // this can be used to rescale the beam along with the csys to the grid it is being 
    //applied
    void makeAConvFunc(casacore::Array<casacore::Complex> &convFunc,
                       casacore::Array<casacore::Complex> &wtconv,
                       casacore::CoordinateSystem &csys,
                       casacore::Vector<int> &asupport,
                       int &npix,
                       const casacore::Vector<double> &freqlist,
                       const bool dosquint = false,
                       const double &pa = 0.0, const bool isSingleField=false);
    // same as above except used for squint so reduce fov
    void makeSmallAConvFunc(casacore::Array<casacore::Complex> &convFunc,
                      casacore::Array<casacore::Complex> &wtconv,
                      casacore::CoordinateSystem &csys,
                      casacore::Vector<int> &asupport,
                      int &npix,
                      const casacore::Vector<double> &freqlist,
                      const double &pa = 0.0);

    //Makes the combination of wvals along A terms freqScale
    //return shapes of convFunc as [convSize, convSize, 4, len(freq), len(Wvals)]
    //returned matrix support is of shape [len(freq], len(wVals)]
    void makeAWConvFunc(casacore::Array<casacore::Complex>& convFunc, 
                       casacore::Array<casacore::Complex>& wtconv,
                       casacore::CoordinateSystem& csys,
                       casacore::Matrix<int>& awsupport,
                       int& npix,
                       const casacore::Vector<double>& freqlist, 
                       const casacore::Vector<double>& wVals,
                       const bool dosquint=false,
                       const double& pa=0.0, const bool isSingleField=false);
    
    
    
    
    AWConvFunc& operator=(const AWConvFunc& other);
    virtual void makeConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
				  const VisBuffer2& vb,
				  const int wConvSize,
				  const std::shared_ptr<PolOuterProduct>& pop,
				  const float pa,
				  const float dpa,
				  const casacore::Vector<double>& uvScale, const casacore::Vector<double>& uvOffset,
				  const casacore::Matrix<double>& vbFreqSelection,
				  CFStore2& cfs,
				  CFStore2& cfwts,
				  bool fillCF=true);
    virtual void fillConvFuncBuffer(CFBuffer& cfb, CFBuffer& cfWtb,
				    const int& skyNX, const int& skyNY,
				    const casacore::Vector<double>& skyIncr,
				    const int& nx, const int& ny,
				    const casacore::Vector<double>& freqValues,
				    const casacore::Vector<double>& wValues,
				    const double& wScale,
				    const double& vbPA, const double& freqHi,
				    const PolMapType& muellerElements,
				    const PolMapType& muellerElementsIndex,
				    const VisBuffer2& vb, const float& psScale,
				    PSTerm& psTerm, WTerm& wTerm, ATerm& aTerm, 
				    bool isDryRun=false);
    static void makeConvFunction2(const std::string& uvGridDiskimage,
				  const casacore::Vector<double>& uvScale, const casacore::Vector<double>& uvOffset,
				  const casacore::Matrix<double>& vbFreqSelection,
				  CFStore2& cfs,
				  CFStore2& cfwts,
				  const bool psTermOn,
				  const bool aTermOn,
				  const bool conjBeams);
    static void fillConvFuncBuffer2(CFBuffer& cfb, CFBuffer& cfWtb,
				    const int& nx, const int& ny,
				    const casacore::ImageInterface<casacore::Complex>& skyImage,
				    const CFCStruct& miscInfo,
				    PSTerm& psTerm, WTerm& wTerm, ATerm& aTerm,
				    bool conjBeams);

    virtual bool makeAverageResponse(const VisBuffer2& vb, 
				     const casacore::ImageInterface<casacore::Complex>& image,
				     casacore::ImageInterface<float>& theavgPB,
				     bool reset=true);
    virtual bool makeAverageResponse(const VisBuffer2& vb, 
				     const casacore::ImageInterface<casacore::Complex>& image,
				     casacore::ImageInterface<casacore::Complex>& theavgPB,
				     bool reset=true);
    virtual int getVisParams(const VisBuffer2& vb,const casacore::CoordinateSystem& skyCoord=casacore::CoordinateSystem())
    {return aTerm_p->getVisParams(vb,skyCoord);};
    virtual void setPolMap(const casacore::Vector<int>& polMap) {aTerm_p->setPolMap(polMap);};
    //    virtual void setFeedStokes(const casacore::Vector<casacore::Int>& feedStokes) {aTerm_p->setFeedStokes(feedStokes);};
    virtual bool findSupport(casacore::Array<casacore::Complex>& func, float& threshold,int& origin, int& R);
    virtual casacore::Vector<double> findPointingOffset(const casacore::ImageInterface<casacore::Complex>& /*image*/,
					      const VisBuffer2& /*vb*/) {casacore::Vector<double> tt(2); tt=0;return tt;};
    //virtual void prepareConvFunction(const VisBuffer2& vb, VBRow2CFBMapType& cfs);
    virtual void prepareConvFunction(const VisBuffer2& vb, VB2CFBMap& cfs);
    int mapAntIDToAntType(const int& ant) {return aTerm_p->mapAntIDToAntType(ant);};

    virtual casacore::Vector<double> makeFreqValList(double& freqScale,
							       const VisBuffer2& vb, 
							       const casacore::ImageInterface<casacore::Complex>& uvGrid,
							       casacore::Vector<std::string>& bandNames);
    virtual casacore::Vector<double> makeWValList(const double &dW, const int &nW);

    virtual void setMiscInfo(const casacore::RecordInterface& params);
    virtual casacore::Matrix<double> getFreqRangePerSpw(const VisBuffer2& vb);



    //
    // Global methods (services)
    //
    static void makeConjPolAxis(casacore::CoordinateSystem& cs, int conjStokes_in=-1);
    static casacore::Complex cfArea(casacore::Matrix<casacore::Complex>& cf, const int& xSupport, const int& ySupport, const float& sampling);
    static bool awFindSupport(casacore::Array<casacore::Complex>& func, float& threshold, int& origin, int& radius);
    static bool setUpCFSupport(casacore::Array<casacore::Complex>& func, int& xSupport, int& ySupport,
			       const float& sampling, const casacore::Complex& peak);
    static bool resizeCF(casacore::Array<casacore::Complex>& func,  int& xSupport, int& ySupport,
			 const int& supportBuffer, const float& sampling, const casacore::Complex& peak);
    static int getOversampling(PSTerm& psTerm, WTerm& wTerm, ATerm& aTerm);
    int getOversampling(){return getOversampling(*psTerm_p, *wTerm_p, *aTerm_p);}

    virtual std::shared_ptr<CFTerms> getTerm(const std::string& name)
    {if (name=="ATerm") return aTerm_p; else return NULL;}
    
    virtual bool isWBAWP() {return wbAWP_p;};
    
    // virtual casacore::Vector<casacore::Vector<casacore::Double> >findPointingOffset(const casacore::ImageInterface<casacore::Complex>& /*image*/,
    // 								  const VisBuffer2& /*vb*/, const casacore::Bool& doPointing);



    std::shared_ptr<ATerm> aTerm_p;
    std::shared_ptr<PSTerm> psTerm_p;
    std::shared_ptr<WTerm> wTerm_p;

  protected:
    void normalizeAvgPB(casacore::ImageInterface<casacore::Complex>& inImage,
			casacore::ImageInterface<float>& outImage);
    // void makePBSq(casacore::ImageInterface<casacore::Complex>& inImage);

    //for now this will support EVLA and VLA defined bands in evla L to Q
    //and VLA L to Q
    // return optimal cellsize and npix to calculate beam on
    std::pair<casacore::Quantity, int> getBeamCellSize(const std::string& bandName="EVLA_L");
    //find support and normalize convfunc for A Term only
    bool supportAndNormalizeAFunc(int& sup, 
                                       casacore::Array<casacore::Complex>& conv,
                                       casacore::Array<casacore::Complex>& wtconv, const bool widefield=false);
    //support returned is row is freq axis, col is w axis
    //It will reduce the array XY size to match largest support found 
    // aTermsup is just to make sure any support found is not smaller than support for
    // just a Aterm conv
    bool supportResizeAWConv(casacore::Matrix<int>& sup, casacore::Array<casacore::Complex>& conv, const casacore::Vector<int>& aTermSup);

	
	

    casacore::Vector<double> thePix_p;
    casacore::Vector<casacore::Vector<double> >pixFieldGrad_p;
    double imRefFreq_p;
    bool wbAWP_p, conjPB_p;
    std::shared_ptr<CFBuffer> baseCFB_p;
    ///These are the object that generates image/and UV domains A and W term
    std::shared_ptr<EVLAAperture> atermMaker_p;
    std::shared_ptr<WPConvFunc> wtermMaker_p;
    refim::MathUtils mutils_p;
    casacore::CoordinateSystem csys_p;
  };
  //
  //-------------------------------------------------------------------------------------------
  //
};
};
#endif
