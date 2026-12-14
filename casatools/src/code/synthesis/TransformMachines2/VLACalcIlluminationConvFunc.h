//# VLAIlluminationConvFunc.h: Definition for VLAIlluminationConvFunc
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

#ifndef SYNTHESIS_TRANSFORM2_VLACALCILLUMINATIONCONVFUNC_H
#define SYNTHESIS_TRANSFORM2_VLACALCILLUMINATIONCONVFUNC_H

#include <string>

#include <synthesis/TransformMachines2/IlluminationConvFunc.h>
//#include <synthesis/MeasurementComponents/BeamCalcConstants.h>
#include <synthesis/TransformMachines/BeamCalc.h>
//#include <synthesis/MeasurementComponents/BeamCalcAntenna.h>
#include <synthesis/MeasurementComponents/CExp.new3.h>
#include <synthesis/MeasurementComponents/ExpCache.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Exceptions.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <sstream>
#include <synthesis/TransformMachines2/Utils.h>
namespace casa{
  namespace refim{
    using namespace vi;
  //  casacore::Int getVLABandID(casacore::Double& freq,casacore::String&telescopeName);
  class VLACalcIlluminationConvFunc: public IlluminationConvFunc
  {
  public:

    VLACalcIlluminationConvFunc();
    VLACalcIlluminationConvFunc(int n):
      IlluminationConvFunc(n),
      convFunc_p(),resolution(),pbRead_p(false),freq_p(0),lastPA(0),ap()
    {pbRead_p=false;};
    ~VLACalcIlluminationConvFunc() {delete ap.aperture;};

    void setBandID(int bandID) {ap.band=bandID;}
    // void storeImg(casacore::String &fileName,casacore::ImageInterface<casacore::Complex>& img);
    // void storeImg(casacore::String &fileName,casacore::ImageInterface<casacore::Float>& img);
    // void store(casacore::String &fileName);
    void loadFromImage(std::string &fileName);
    void getIdealConvFunc(casacore::Array<casacore::Complex>& buf);
    //void ftAperture(casacore::TempImage<casacore::Complex>& uvgrid);
    void ftAperture(casacore::ImageInterface<casacore::Complex>& uvgrid, bool makeMueller);
    void ftAperture(casacore::ImageInterface<casacore::Complex>& uvgrid, int makeMuerller=0);
    void ftAperture() {ftAperture(convFunc_p); pbRead_p=true;};
    void storePB(std::string& fileName);

    bool pbReady() {return pbRead_p;}

    static casacore::CoordinateSystem makeUVCoords(const casacore::CoordinateSystem& imageCoordSys,
				  const casacore::IPosition& shape, double refFreq=-1.0);
    void regridAperture(casacore::CoordinateSystem& skyCS, 
			casacore::IPosition& skyShape, 
			casacore::TempImage<casacore::Complex>& uvGrid, 
			//const VisBuffer2& vb,
			double& pa,
			bool doSquint=true,int bandID=-1,int muellerTerm=0 ,double freqVal=-1.0);
    void regridAperture(casacore::CoordinateSystem& skyCS,
			casacore::IPosition& skyShape,
			casacore::TempImage<casacore::Complex>& uvGrid,
			const VisBuffer2 &vb,
			const casacore::Vector<float>& paList,
			bool doSquint, int bandID);
    void regridApertureEngine(ApertureCalcParams& ap,
			      const int& inStokes);
    void setApertureParams(ApertureCalcParams& ap,
			   const float& Freq, const float& pa, 
			   const int& bandID,
			   const casacore::IPosition& skyShape,
			   const casacore::Vector<double>& uvIncr);


    void applyPB(casacore::ImageInterface<float>& pbImage, double& pa,//const VisBuffer2& vb, 
		 const casacore::Vector<float>& paList, int bandID, bool doSquint=false);
    void applyPB(casacore::ImageInterface<float>& pbImage, double& pa,//const VisBuffer2& vb, 
		 int bandID=-1, bool doSquint=false, double freqVal=-1.0);
    void applyPB(casacore::ImageInterface<casacore::Complex>& pbImage, double& pa,//const VisBuffer2& vb, 
		 bool doSquint=true,int bandID=-1, int muellerTerm=0, double freqVal=-1.0);
    void applyPBSq(casacore::ImageInterface<float>& pbImage, double& pa,//const VisBuffer2& vb, 
		   const casacore::Vector<float>& paList, int bandID, bool doSquint=false);
    void applyPBSq(casacore::ImageInterface<float>& pbImage, double& pa,//const VisBuffer2& vb, 
		   int bandID=-1, bool doSquint=false);
    void applyPBSq(casacore::ImageInterface<casacore::Complex>& pbImage, double& pa,//const VisBuffer2& vb, 
		   int bandID=-1,  bool doSquint=true);
    void makeFullJones(casacore::ImageInterface<casacore::Complex>& pbImage, const VisBuffer2& vb, bool doSquint, 
	       int bandID, double freqVal=-1.0);
    void skyMuller(casacore::ImageInterface<casacore::Complex>& skyJones);
    void skyMuller(casacore::ImageInterface<casacore::Complex>& skyJones, int muellerTerm=0);
    void skyMuller(casacore::Array<casacore::Complex>& skyJones, const casacore::IPosition& shape, const int& inStokes);

    bool findSupport(casacore::Array<casacore::Complex>& /*func*/, float& /*threshold*/,int& /*origin*/, int& /*R*/)
    {throw(casacore::AipsError("VLACalcIlluminationConvFunc::findSupport() not implemented"));};
    virtual bool makeAverageResponse(const VisBuffer2& /*vb*/,
				     const casacore::ImageInterface<casacore::Complex>& /*image*/,
				     //				     casacore::TempImage<casacore::Float>& theavgPB,
				     casacore::ImageInterface<float>& /*theavgPB*/,
				     bool /*reset*/=true)
    {throw(casacore::AipsError("VLACalc::makeAverageRes() called"));};


  private:
    
    void fillPB(casacore::ImageInterface<casacore::Complex>& inImg, casacore::ImageInterface<float>& outImg, bool Square=false);
    void fillPB(casacore::ImageInterface<casacore::Complex>& inImg, casacore::ImageInterface<casacore::Complex>& outImg, bool Square=false);

    casacore::TempImage<casacore::Complex> convFunc_p;
    //    casacore::TempImage<casacore::Float> reAperture_p, imAperture_p;
    casacore::Vector<double> resolution;
    bool pbRead_p;
    float freq_p,lastPA;
    ApertureCalcParams ap;
  };
  };
};
#endif
