//# WPConvFunc.h: Definition for WPConvFunc
//# Copyright (C) 2007-2016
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

#ifndef SYNTHESIS_TRANSFORM2_WPCONVFUNC_H
#define SYNTHESIS_TRANSFORM2_WPCONVFUNC_H

#include <string>

#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/Block.h>
#include <memory>
#include <casacore/casa/Arrays/ArrayFwd.h>
#include <fftw3.h>

namespace casacore{

	template<class T> class ImageInterface;

}

namespace casa{
	namespace vi{class VisBuffer2;}

namespace refim{// namespace for imaging refactoring

  // <summary>  A class to support FTMachines get their convolution casacore::Function </summary>
  
  // <use visibility=export>
  // <prerequisite>
  //   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
// </prerequisite>
  // <etymology>
  // WP for W-casacore::Projection 
  // ConvFunc => returns the convolution functions
  // </etymology>
  //
  // <synopsis> 
  // FTMachines like WProjection and MosaicFT need convolution functions to 
  // deal with directional dependent issues...
  // this class and related ones provide and cache  such functions for re-use 
  //</synopsis>

  class WPConvFunc 
    {
    public:
      WPConvFunc(const double minW=-1.0, const double maxW=-1.0, const double rmsW=-1.0);
      WPConvFunc(const casacore::RecordInterface& rec);
      //Copy constructor
      WPConvFunc(const WPConvFunc& other);
      //
      WPConvFunc& operator=(const WPConvFunc&other);
      

      virtual ~WPConvFunc();

      // Inputs are the image, visbuffer,  wConvsize
      // findconv return a cached convolution function appropriate for this 
      // visbuffer and number of w conv plane
      void findConvFunction(const casacore::ImageInterface<casacore::Complex>& iimage, 
			    const vi::VisBuffer2& vb,
			    const int& wConvSize,
			    const casacore::Vector<double>& uvScale,
			    const casacore::Vector<double>& uvOffset,
			    const float& padding, 
			    int& convSampling,
			    casacore::Cube<casacore::Complex>& convFunc, 
			    int& convsize,
			    casacore::Vector<int>& convSupport,
			    double& wScale);

      
      virtual bool makeAverageResponse(const vi::VisBuffer2& /*vb*/,
				       const casacore::ImageInterface<casacore::Complex>& /*image*/,
				     //				     casacore::TempImage<casacore::Float>& theavgPB,
				       casacore::ImageInterface<float>& /*theavgPB*/,
				       bool /*reset=true*/)
    {throw(casacore::AipsError("WPConvFunc::makeAverageRes() called"));};
    ///Make full WConfFunction, despite it being circularly symmetric; can be used along 
    // with A-term convolution for a Vector of W values
    // is the coordinateSystem to get the scale of pixels
    // csys is the image based csys it will be returned in the UV domain
    bool makeWConvFuncs(casacore::Cube<casacore::Complex>& wconv, casacore::Vector<int>& supports,  casacore::CoordinateSystem& cs, const int& npix, const casacore::Vector<double>& wVals); 
    
    // wVal is the w-value in lambda
    bool makeSkyWFunc(casacore::Matrix<casacore::Complex>& wSkyFunc, const casacore::CoordinateSystem& cs, const int& npix, const double& wVal); 
    
      //Serialization
      bool toRecord(casacore::RecordInterface& rec);
      bool fromRecord(std::string& err, const casacore::RecordInterface& rec);
    private:
      bool checkCenterPix(const casacore::ImageInterface<casacore::Complex>& image);
	void makeGWplane(casacore::Matrix<casacore::Complex> &screen,
			const int iw, double s0, double s1,
			const fftwf_plan &plan, int &inner,
			casacore::Complex *&cor, double &cpWscale);
      int findSupport(casacore::Matrix<casacore::Complex>& scr); 
      casacore::Block <std::shared_ptr<casacore::Cube<casacore::Complex> > > convFunctions_p;
      casacore::Block <std::shared_ptr<casacore::Vector<int> > > convSupportBlock_p;
      std::map <std::string, int> convFunctionMap_p;
      casacore::Vector<int> convSizes_p;

      int actualConvIndex_p;
      int convSize_p;
      casacore::Vector<int> convSupport_p;
      casacore::Cube<casacore::Complex> convFunc_p;
      double wScaler_p;
      int convSampling_p;
      int nx_p, ny_p;
      double minW_p, maxW_p, rmsW_p;

    };
} //end of namespace refim
} // end namespace casa
#endif
