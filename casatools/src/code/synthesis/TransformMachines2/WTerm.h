//# WTerm.h: Definition for WTerm
//# Copyright (C) 2007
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

#ifndef SYNTHESIS_TRANSFORM2_WTERM_H
#define SYNTHESIS_TRANSFORM2_WTERM_H

#include <string>


#include <casacore/casa/Arrays/Vector.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <synthesis/TransformMachines2/CFTerms.h>


namespace casa{
  namespace refim{
  // <summary>  A class to apply the W-Term to the given image </summary>
  
  // <use visibility=export>
  // <prerequisite>
  // </prerequisite>
  // <etymology>
  // W-Term to account for non co-planar baselines
  // </etymology>
  //
  // <synopsis> 
  // 
  //</synopsis>
  class WTerm: public CFTerms
  {
  public:
    WTerm () : CFTerms() {};
    ~WTerm () {};

    virtual void applySky(casacore::Matrix<casacore::Complex>& screen, 
			  const int wPixel, 
			  const casacore::Vector<double>& sampling,
			  const double wScale,
			  const int inner);
    virtual void applySky(casacore::Matrix<casacore::Complex>& screen, 
			  const casacore::Vector<double>& sampling,
			  const double wValue,
			  const int inner);
    int getVisParams(const VisBuffer2& vb,const casacore::CoordinateSystem& skyCoord=casacore::CoordinateSystem()) 
    {(void)vb;(void)skyCoord;return 0;};
    void setPolMap(const casacore::Vector<int>& polMap) {(void)polMap;};
    virtual float getSupportThreshold() {return 1e-3;};

    // WTerm normalizes the image be unity
    virtual void normalizeImage(casacore::Lattice<casacore::Complex>& skyImage,
				const casacore::Matrix<float>& weights) 
    {(void)skyImage;(void)weights;};
    virtual std::string name() {return std::string("W Term");};
    //
    // The following functions are not required for W-Term but need to
    // be implemented here since they are pure virtuals in CFTerms
    // base class.
    void applySky(casacore::ImageInterface<float>&,// outputImages,
		  const VisBuffer2&,// vb, 
		  const bool,/* doSquint=true,*/
		  const int&,/* cfKey=0,*/
	          const int&,/* muellerTerm=0,*/
		  const double /*freqVal*=-1*/) 
    {};
    void applySky(casacore::ImageInterface<casacore::Complex>&,// outputImages,
		  const VisBuffer2&,// vb, 
		  const bool,/* doSquint=true,*/
		  const int&,/* cfKey=0,*/
		  const int&,/* muellerTerm=0,*/
		  const double /*freqVal=-1*/) 
    {};
    casacore::Vector<int> vbRow2CFKeyMap(const VisBuffer2& vb, int& nUnique) 
    {(void)vb;(void)nUnique;return casacore::Vector<int>();};
    int makePBPolnCoords(const VisBuffer2& vb,
			 const int& convSize,
			 const int& convSampling,
			 const casacore::CoordinateSystem& skyCoord,
			 const int& skyNx, const int& skyNy,
			 casacore::CoordinateSystem& feedCoord) 
    {
      (void)vb;(void)convSize;(void)convSampling;(void)skyCoord;(void)skyNx;(void)skyNy;(void)feedCoord;
      return 0;
    };

    bool rotationallySymmetric() {return true;};


    int getConvSize() {return 0;};
    int getOversampling() {return 4;};
    void setConvSize(const int) {};
    float getConvWeightSizeFactor() {return 1.0;};
  };
  };
};

#endif
