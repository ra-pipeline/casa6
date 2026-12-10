#include <memory>
//# IlluminationConvFunc.h: Definition for IlluminationConvFunc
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

#ifndef SYNTHESIS_TRANSFORM2_ILLUMINATIONCONVFUNC_H
#define SYNTHESIS_TRANSFORM2_ILLUMINATIONCONVFUNC_H

#include <casacore/casa/Exceptions.h>
#include <synthesis/TransformMachines2/TabulatedConvFunc.h>
#include <synthesis/MeasurementComponents/ExpCache.h>
#include <synthesis/MeasurementComponents/CExp.new3.h>
#include <synthesis/TransformMachines2/PolOuterProduct.h>
#include <synthesis/TransformMachines2/VB2CFBMap.h>
using namespace casa::vi;
namespace casa{
  namespace refim{
  class IlluminationConvFunc: public TabulatedConvFunc
  {
  public:
    IlluminationConvFunc(): 
      TabulatedConvFunc(), ExpTable(), CExpTable(),sigma(0), pa_p(0)
    {expTableReady=cexpTableReady=sigmaReady=false;pa_p=1000.0;};
    IlluminationConvFunc(int n): 
      TabulatedConvFunc(n), ExpTable(), CExpTable(),sigma(0), pa_p(0)
    {expTableReady=cexpTableReady=sigmaReady=false;pa_p=1000.0;};
    ~IlluminationConvFunc() {};

    IlluminationConvFunc& operator=(const IlluminationConvFunc& /*other*/)
    {
      return *this;
    }
    IlluminationConvFunc& operator=(const ConvolutionFunction& /*other*/)
    {
      return *this;
    }
    void initExpTable(int n, CF_TYPE step)  {ExpTable.build(n,step);expTableReady=true;};
    void initCExpTable(int n)               {CExpTable.build(n);cexpTableReady=true;};
    void setSigma(double s)                 {sigma = s;sigmaReady=true;}

    bool isReady() {return (expTableReady & cexpTableReady & sigmaReady);}

    CF_TYPE area(casacore::Vector<int>& convSupport, casacore::Vector<double>& uvScale);
    casacore::Vector<int> supportSize(casacore::Vector<double>& uvScale);

    CF_TYPE getValue(casacore::Vector<CF_TYPE>& coord, casacore::Vector<CF_TYPE>& offset) 
    {
      (void)coord;(void)offset;
      throw(casacore::AipsError("This version of IlluminationConvFunc::getValue() is not useful."));
      return 0;
    };
    virtual CF_TYPE getValue(double *coord,
			     double *raoff1,  double *raoff2, 
			     double *decoff1, double *decoff2,
			     double *area,
			     int *doGrad,
			     casacore::Complex& weight,
			     casacore::Complex& dweight1,
			     casacore::Complex& dweight2,
			     double& currentCFPA
			     //		  ,casacore::Double lsigma
			     );
    int getVisParams(const VisBuffer2& vb, const casacore::CoordinateSystem& skyCoord=casacore::CoordinateSystem()) 
    {(void)vb;(void)skyCoord;return 0;};
    void makeConvFunction(const casacore::ImageInterface<std::complex<float> >&,
			  const VisBuffer2&, int,
			  const std::shared_ptr<PolOuterProduct>& ,//pop,
			  float, float,
			  const casacore::Vector<double>& /*uvScale*/, const casacore::Vector<double>& /*uvOffset*/,
			  const casacore::Matrix<double>& /*freqSelection*/,
			  CFStore2&, CFStore2&, bool /*fillCF=true*/ ) {};
    void setPolMap(const casacore::Vector<int>&polMap) {(void)polMap;};
    void setFeedStokes(const casacore::Vector<int>&feedStokes) {(void)feedStokes;};
    void setParams(const casacore::Vector<int>& polMap, const casacore::Vector<int>& feedStokes)
    {(void)polMap;(void)feedStokes;};

    bool findSupport(casacore::Array<casacore::Complex>&, float& ,int&, int&) 
    {throw(casacore::AipsError("IlluminationConvFunc::findSupport() not implemented"));};
    virtual casacore::Vector<double> findPointingOffset(const casacore::ImageInterface<casacore::Complex>& /*image*/,
					      const VisBuffer2& /*vb*/)
    {throw(casacore::AipsError("IlluminationConvFunc::findPointingOffset() not implemented"));};
    //virtual void prepareConvFunction(const VisBuffer2& /*vb*/, VBRow2CFBMapType& /*theMap*/)
    virtual void prepareConvFunction(const VisBuffer2& /*vb*/, VB2CFBMap& /*theMap*/)
    {throw(casacore::AipsError("IlluminationConvFunc::prepareConvFunction() not implemented"));};

    virtual bool makeAverageResponse(const VisBuffer2&,
				     const casacore::ImageInterface<casacore::Complex>&,
				     casacore::ImageInterface<float>&,
				     bool)
      {throw(casacore::AipsError("IlluminationConvFunc::makeAverageRes() called"));};

    virtual bool makeAverageResponse(const VisBuffer2&,
				     const casacore::ImageInterface<casacore::Complex>&,
				     casacore::ImageInterface<casacore::Complex>&,
				     bool)
      {throw(casacore::AipsError("IlluminationConvFunc::makeAverageRes() called"));};

		  
    // virtual casacore::Vector< casacore::Vector<casacore::Double> > findPointingOffset(const casacore::ImageInterface<casacore::Complex>& /*image*/,
    // 								  const VisBuffer2& /*vb*/, const casacore::Bool& /*doPointing*/)
    // {throw(casacore::AipsError("IlluminationConvFunc::findPointingOffset() not implemented"));};

  private:
    ExpCache<CF_TYPE> ExpTable;
    CExp3<CF_TYPE> CExpTable;
    double sigma, pa_p;
    bool expTableReady,cexpTableReady,sigmaReady;
  };
  };
};
#endif
