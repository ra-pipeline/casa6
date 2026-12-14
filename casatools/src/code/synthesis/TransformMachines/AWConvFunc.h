#include <memory>
// -*- C++ -*-
//# AWConvFunc.h: Definition of the AWConvFunc class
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
//
#ifndef SYNTHESIS_AWCONVFUNC_H
#define SYNTHESIS_AWCONVFUNC_H

#include <string>

#include <synthesis/TransformMachines/ConvolutionFunction.h>
#include <synthesis/TransformMachines/PolOuterProduct.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <synthesis/TransformMachines/CFStore.h>
#include <synthesis/TransformMachines/CFStore2.h>
#include <synthesis/TransformMachines/CFBuffer.h>
#include <synthesis/TransformMachines/PSTerm.h>
#include <synthesis/TransformMachines/WTerm.h>
#include <synthesis/TransformMachines/ATerm.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/Arrays/ArrayFwd.h>

namespace casacore{

  template<class T> class ImageInterface;

}

namespace casa { //# NAMESPACE CASA - BEGIN
  class VisBuffer;
  //
  //-------------------------------------------------------------------------------------------
  //
  class AWConvFunc : public ConvolutionFunction
  {
  public:
    AWConvFunc(const std::shared_ptr<ATerm> ATerm,
	       const std::shared_ptr<PSTerm> psTerm,
	       const std::shared_ptr<WTerm> wTerm,
	       const bool wbAWP=false,
	       const bool conjPB=true);

    ~AWConvFunc() {};
    AWConvFunc& operator=(const AWConvFunc& other);
    virtual void makeConvFunction(const casacore::ImageInterface<casacore::Complex>& image,
				  const VisBuffer& vb,
				  const int wConvSize,
				  const std::shared_ptr<PolOuterProduct>& pop,
				  const float pa,
				  const float dpa,
				  const casacore::Vector<double>& uvScale,
				  const casacore::Vector<double>& uvOffset,
				  const casacore::Matrix<double>& vbFreqSelection,
				  CFStore2& cfs,
				  CFStore2& cfwts,
				  bool fillCF=true);
    virtual void fillConvFuncBuffer(CFBuffer& cfb, CFBuffer& cfWtb,
				    const int& nx, const int& ny,
				    const casacore::Vector<double>& freqValues,
				    const casacore::Vector<double>& wValues,
				    const double& wScale,
				    const double& vbPA, const double& freqHi,
				    const PolMapType& muellerElements,
				    const PolMapType& muellerElementsIndex,
				    const VisBuffer& vb, const float& psScale,
				    PSTerm& psTerm, WTerm& wTerm, ATerm& aTerm, 
				    bool isDryRun=false);
    static void makeConvFunction2(const std::string& uvGridDiskimage,
				  const casacore::Vector<double>& uvScale,
				  const casacore::Vector<double>& uvOffset,
				  const casacore::Matrix<double>& vbFreqSelection,
				  CFStore2& cfs,
				  CFStore2& cfwts,
				  const bool psTermOn,
				  const bool aTermOn,
				  const bool conjBeams);
    static void fillConvFuncBuffer2(CFBuffer& cfb, CFBuffer& cfWtb,
				    const int& nx, const int& ny,
				    const casacore::ImageInterface<casacore::Complex>& skyImage,
				    //const CoordinateSystem& skyCoords,
				    const CFCStruct& miscInfo,
				    PSTerm& psTerm, WTerm& wTerm, ATerm& aTerm,
				    bool conjPB);

    virtual bool makeAverageResponse(const VisBuffer& vb, 
				     const casacore::ImageInterface<casacore::Complex>& image,
				     casacore::ImageInterface<float>& theavgPB,
				     bool reset=true);
    virtual bool makeAverageResponse(const VisBuffer& vb, 
				     const casacore::ImageInterface<casacore::Complex>& image,
				     casacore::ImageInterface<casacore::Complex>& theavgPB,
				     bool reset=true);

    virtual int getVisParams(const VisBuffer& vb,const casacore::CoordinateSystem& skyCoord=casacore::CoordinateSystem())
    {return aTerm_p->getVisParams(vb,skyCoord);};

    virtual void setPolMap(const casacore::Vector<int>& polMap) {aTerm_p->setPolMap(polMap);};
    //    virtual void setFeedStokes(const casacore::Vector<casacore::Int>& feedStokes) {aTerm_p->setFeedStokes(feedStokes);};

    virtual bool findSupport(casacore::Array<casacore::Complex>& func, float& threshold,int& origin, int& R);

    virtual casacore::Vector<double> findPointingOffset(const casacore::ImageInterface<casacore::Complex>& /*image*/,
								  const VisBuffer& /*vb*/)
    {casacore::Vector<double> tt(2); tt=0;return tt;};

    virtual void prepareConvFunction(const VisBuffer& vb, VBRow2CFBMapType& cfs);
    int mapAntIDToAntType(const int& ant) {return aTerm_p->mapAntIDToAntType(ant);};

    virtual casacore::Vector<double> makeFreqValList(double& freqScale,const VisBuffer& vb, 
							       const casacore::ImageInterface<casacore::Complex>& uvGrid,
							       casacore::Vector<std::string>& bandNames);
    virtual casacore::Vector<double> makeWValList(const double &dW, const int &nW);

    virtual void setMiscInfo(const casacore::RecordInterface& params);

    virtual casacore::Matrix<double> getFreqRangePerSpw(const VisBuffer& vb);



    //
    // Global methods (services)
    //
    static void makeConjPolAxis(casacore::CoordinateSystem& cs, int conjStokes_in=-1);
    static casacore::Complex cfArea(casacore::Matrix<casacore::Complex>& cf, const int& xSupport,
				    const int& ySupport, const float& sampling);
    static bool awFindSupport(casacore::Array<casacore::Complex>& func, float& threshold,
					int& origin, int& radius);
    static bool setUpCFSupport(casacore::Array<casacore::Complex>& func, int& xSupport,
					 int& ySupport,const float& sampling, const casacore::Complex& peak);
    static bool resizeCF(casacore::Array<casacore::Complex>& func,  int& xSupport,
				   int& ySupport, const int& supportBuffer, const float& sampling,
				   const casacore::Complex& peak);
    static int getOversampling(PSTerm& psTerm, WTerm& wTerm, ATerm& aTerm);
    virtual std::shared_ptr<CFTerms> getTerm(const std::string& name)
    {if (name=="ATerm") return aTerm_p; else return NULL;}

    
    std::shared_ptr<ATerm> aTerm_p;
    std::shared_ptr<PSTerm> psTerm_p;
    std::shared_ptr<WTerm> wTerm_p;

  protected:
    void normalizeAvgPB(casacore::ImageInterface<casacore::Complex>& inImage,
			casacore::ImageInterface<float>& outImage);
    bool makeAverageResponse_org(const VisBuffer& vb, 
					   const casacore::ImageInterface<casacore::Complex>& image,
					   casacore::ImageInterface<float>& theavgPB,
					   bool reset=true);
    void makePBSq(casacore::ImageInterface<casacore::Complex>& inImage);


    casacore::Vector<double> thePix_p, pixFieldGrad_p;
    double imRefFreq_p;
    bool wbAWP_p, conjPB_p;
    std::shared_ptr<CFBuffer> baseCFB_p;
  };
  //
  //-------------------------------------------------------------------------------------------
  //
};
#endif
