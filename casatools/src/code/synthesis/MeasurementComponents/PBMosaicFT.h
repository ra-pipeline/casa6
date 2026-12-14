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

#ifndef SYNTHESIS_PBMOSAICFT_H
#define SYNTHESIS_PBMOSAICFT_H

#include <string>

// #include <synthesis/TransformMachines/FTMachine.h>
// #include <casa/Arrays/Matrix.h>
// #include <scimath/Mathematics/FFTServer.h>
// #include <msvis/MSVis/VisBuffer.h>
// #include <images/Images/ImageInterface.h>
// #include <images/Images/ImageInterface.h>
// #include <casa/Containers/Block.h>
// #include <casa/Arrays/Array.h>
// #include <casa/Arrays/Vector.h>
// #include <casa/Arrays/Matrix.h>
// #include <scimath/Mathematics/ConvolveGridder.h>
#include <synthesis/MeasurementComponents/nPBWProjectFT.h>

namespace casa { //# NAMESPACE CASA - BEGIN
  
  class EPJones;
  //  class nPBWProjectFT;
  class PBMosaicFT : public nPBWProjectFT {

  public:
    // Constructor: cachesize is the size of the cache in words
    // (e.g. a few million is a good number), tilesize is the
    // size of the tile used in gridding (cannot be less than
    // 12, 16 works in most cases). 
    // <group>
    PBMosaicFT(casacore::MeasurementSet& ms, 
	       int nFacets, long cachesize, std::string& cfCacheDirName,
	       bool applyPointingOffset=true,
	       bool doPBCorr=true,
	       int tilesize=16, 
	       float paSteps=5.0, float pbLimit=5e-2,
	       bool usezero=false);
    // </group>
    
    // Construct from a casacore::Record containing the PBMosaicFT state
    PBMosaicFT(const casacore::RecordInterface& stateRec);
    
    // Copy constructor
    //    PBMosaicFT(const PBMosaicFT &other);
    
    // Assignment operator
    PBMosaicFT &operator=(const PBMosaicFT &othher);
    
    ~PBMosaicFT() {};

    bool makeAveragePB0(const VisBuffer& vb, 
			const casacore::ImageInterface<casacore::Complex>& image,
			int& polInUse,
			casacore::TempImage<float>& avgPB);
    int findPointingOffsets(const VisBuffer& vb, 
			    casacore::Array<float> &l_off,
			    casacore::Array<float> &m_off,
			    bool Evaluate);
    void normalizeAvgPB();
    void normalizePB(casacore::ImageInterface<float> &pb,const float& nSamp=1);
    virtual casacore::ImageInterface<casacore::Complex>& getImage(casacore::Matrix<float>&, bool normalize=true);
    inline virtual float pbFunc(float& a) {return (a);};
    void setObservatoryLocation(const casacore::MPosition& mLocation) {mLocation_p=mLocation;};
    virtual void finalizeToSky();
    virtual void initializeToSky(casacore::ImageInterface<casacore::Complex>& image,  casacore::Matrix<float>& weight,
				 const VisBuffer& vb);
    virtual std::string name() {return "PBMosaicFT";};
    virtual bool verifyShapes(casacore::IPosition , casacore::IPosition )
    {return true;};

  private:
    casacore::Complex nApertures;
    casacore::Vector<int> fieldIds_p;
    casacore::TempImage<casacore::Complex> griddedWeights;
    //casacore::Float pbNorm;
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
    virtual void runFortranGetGrad(casacore::Matrix<double>& uvw,casacore::Vector<double>& dphase,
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

} //# NAMESPACE CASA - END

#endif
