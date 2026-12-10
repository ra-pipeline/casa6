//# ALMAIlluminationConvFunc.h: Definition for ALMAIlluminationConvFunc
//# Copyright (C) 1996,1997,1998,1999,2000,2002
//# Associated Universities, Inc. Washington DC, USA.
//# Copyright by ESO (in the framework of the ALMA collaboration)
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

#ifndef SYNTHESIS_ALMACALCILLUMINATIONCONVFUNC_H
#define SYNTHESIS_ALMACALCILLUMINATIONCONVFUNC_H

#include <synthesis/TransformMachines/IlluminationConvFunc.h>
#include <synthesis/TransformMachines/BeamCalc.h>
#include <synthesis/TransformMachines/ALMAAperture.h>
#include <synthesis/MeasurementComponents/CExp.new3.h>
#include <synthesis/MeasurementComponents/ExpCache.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Exceptions.h>
#include <msvis/MSVis/VisBuffer.h>
#include <sstream>
#include <synthesis/TransformMachines/Utils.h>
namespace casa{

  class ALMACalcIlluminationConvFunc: public IlluminationConvFunc
  {
  public:

    ALMACalcIlluminationConvFunc();
    ALMACalcIlluminationConvFunc(int n):IlluminationConvFunc(n)
      {pbRead_p=false;};
    ~ALMACalcIlluminationConvFunc() 
      {delete ap.aperture;};

    void setBandID(int /*bandID*/) {/*ap.band=(ALMABeamCalcBandCode)bandID;*/}

    void setAntRayPath(const casacore::String& antRayPath) {otherAntRayPath_p = antRayPath;}

    void loadFromImage(casacore::String &fileName);
    void getIdealConvFunc(casacore::Array<casacore::Complex>& buf);
    void ftAperture(casacore::ImageInterface<casacore::Complex>& uvgrid);
    void ftAperture() {ftAperture(convFunc_p); pbRead_p=true;};
    void storePB(casacore::String& fileName);

    bool pbReady() {return pbRead_p;}

    casacore::CoordinateSystem makeUVCoords(casacore::CoordinateSystem& imageCoordSys,
				  casacore::IPosition& shape, double refFreq=-1.0);
    void regridAperture(casacore::CoordinateSystem& skyCS, 
			casacore::IPosition& skyShape, 
			casacore::TempImage<casacore::Complex>& uvGrid, 
			const VisBuffer& vb,
			bool doSquint=true,int bandID=-1);
    void regridAperture(casacore::CoordinateSystem& skyCS,
			casacore::IPosition& skyShape,
			casacore::TempImage<casacore::Complex>& uvGrid,
			const VisBuffer &vb,
			const casacore::Vector<float>& paList,
			bool doSquint, int bandID);

    void regridAperture(casacore::CoordinateSystem& skyCS, 
			casacore::IPosition& skyShape, 
			casacore::TempImage<casacore::Complex>& uvGrid, 
			const casacore::String& telescope,
			const casacore::MVFrequency& freqQ,
			float pa = 0.,
			bool doSquint=true,
			int bandID=-1);

    void applyPB(casacore::ImageInterface<float>& pbImage, 
		 const VisBuffer& vb, bool doSquint=false, int cfKey=0);

    void applyPB(casacore::ImageInterface<casacore::Complex>& pbImage, 
		 const VisBuffer& vb, bool doSquint=true, int cfKey=0);

    void applyPB(casacore::ImageInterface<float>& pbImage, 
		 const casacore::String& telescope, const casacore::MEpoch& obsTime, 
		 const casacore::String& antType0, const casacore::String& antType1,
		 const casacore::MVFrequency& freqQ, double pa=0.,
		 bool doSquint=false);

    void applyPB(casacore::ImageInterface<casacore::Complex>& pbImage, 
		 const casacore::String& telescope, const casacore::MEpoch& obsTime,
		 const casacore::String& antType0, const casacore::String& antType1,
		 const casacore::MVFrequency& freqQ, double pa=0.,
		 bool doSquint=true);

    void applyVP(casacore::ImageInterface<casacore::Complex>& pbImage, 
		 const casacore::String& telescope, const casacore::MEpoch& obsTime,
		 const casacore::String& antType0, const casacore::String& antType1,
		 const casacore::MVFrequency& freqQ, double pa=0.,
		 bool doSquint=true);

    void skyMuller(casacore::ImageInterface<casacore::Complex>& skyJones);

    //    casacore::Int getALMABandId(const casacore::Double& freq);
    virtual void prepareConvFunction(const VisBuffer& /*vb*/, CFStore& /*cfs*/){};

    

  private:
    
    void fillPB(casacore::ImageInterface<casacore::Complex>& inImg, casacore::ImageInterface<float>& outImg, bool Square=false);
    void fillPB(casacore::ImageInterface<casacore::Complex>& inImg, casacore::ImageInterface<casacore::Complex>& outImg, bool Square=false);
    void fillVP(casacore::ImageInterface<casacore::Complex>& inImg, casacore::ImageInterface<casacore::Complex>& outImg, bool Square=false);

    casacore::TempImage<casacore::Complex> convFunc_p;
    casacore::Vector<double> resolution;
    bool pbRead_p;
    float freq_p,lastPA;
    ApertureCalcParams ap;

    bool haveCannedResponses;

    casacore::String otherAntRayPath_p;
  };

};
#endif
