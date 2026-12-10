// -*- C++ -*-
//# Utils.h: Definition of global functions in Utils.cc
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
#ifndef SYNTHESIS_TRANSFORM2_UTILS_H
#define SYNTHESIS_TRANSFORM2_UTILS_H


#include <casacore/casa/aips.h>
#include <casacore/casa/Exceptions/Error.h>
#include <msvis/MSVis/VisBuffer2.h>

#include <casacore/images/Images/ImageOpener.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/ImageOpener.h>
//#include <ms/MeasurementSets/MeasurementSet.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <synthesis/TransformMachines/CFCell.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Logging/LogIO.h>
#include <iostream>
#include <array>

namespace casa
{
  using namespace vi;
  namespace refim {
    int getPhaseCenter(casacore::MeasurementSet& ms, casacore::MDirection& dir0, int whichField=-1);
    bool findMaxAbsLattice(const casacore::ImageInterface<float>& lattice,
			   float& maxAbs,casacore::IPosition& posMaxAbs);
    bool findMaxAbsLattice(const casacore::ImageInterface<float>& masklat,
			   const casacore::Lattice<float>& lattice,
			   float& maxAbs,casacore::IPosition& posMaxAbs, 
			   bool flip=false);
    double getCurrentTimeStamp(const VisBuffer2& vb);
    void makeStokesAxis(int npol_p, casacore::Vector<casacore::String>& polType, casacore::Vector<int>& whichStokes);
    double getPA(const vi::VisBuffer2& vb);
    void storeImg(casacore::String fileName,casacore::ImageInterface<casacore::Complex>& theImg, bool writeReIm=false);
    void storeImg(casacore::String fileName,casacore::ImageInterface<float>& theImg);
    void storeArrayAsImage(casacore::String fileName, const casacore::CoordinateSystem& coords, const casacore::Array<casacore::Complex>& cf);
    void storeArrayAsImage(casacore::String fileName, const casacore::CoordinateSystem& coords, const casacore::Array<casacore::DComplex>& cf);
    void storeArrayAsImage(casacore::String fileName, const casacore::CoordinateSystem& coords, const casacore::Array<float>& cf);
    void storeArrayAsImage(casacore::String fileName, const casacore::CoordinateSystem& coords, const casacore::Array<double>& cf);
    
    bool isVBNaN(const VisBuffer2& vb, casacore::String& mesg);
    namespace SynthesisUtils
    { 
        //using namespace vi;
          void rotateComplexArray(casacore::LogIO& logIO, casacore::Array<casacore::Complex>& inArray, 
                    casacore::CoordinateSystem& inCS,
                    casacore::Array<casacore::Complex>& outArray, 
			      double dAngleRad, 
			      casacore::String interpMathod=casacore::String("CUBIC"),
			      bool modifyInCS=true);
          void findLatticeMax(const casacore::Array<casacore::Complex>& lattice,
			  casacore::Vector<float>& maxAbs,
			  casacore::Vector<casacore::IPosition>& posMaxAbs) ;
          void findLatticeMax(const casacore::ImageInterface<casacore::Complex>& lattice,
			  casacore::Vector<float>& maxAbs,
			  casacore::Vector<casacore::IPosition>& posMaxAbs) ;
          void findLatticeMax(const casacore::ImageInterface<float>& lattice,
			  casacore::Vector<float>& maxAbs,
			  casacore::Vector<casacore::IPosition>& posMaxAbs) ;
      inline  int nint(const double& v) {return (int)std::floor(v+0.5);}
      inline int nint(const float& v) {return (int)std::floor(v+0.5);}
      inline bool near(const double& d1, const double& d2, 
			const double EPS=1E-6) 
      {
        bool b1=(fabs(d1-d2) < EPS)?true:false;
        return b1;
      }
      template <class T>
      inline void SETVEC(casacore::Vector<T>& lhs, const casacore::Vector<T>& rhs)
      {lhs.resize(rhs.shape()); lhs = rhs;};
      template <class T>
      inline void SETVEC(casacore::Array<T>& lhs, const casacore::Array<T>& rhs)
      {lhs.resize(rhs.shape()); lhs = rhs;};
      
      template <class T>
      T getenv(const char *name, const T defaultVal);
      float libreSpheroidal(float nu);
      double getRefFreq(const VisBuffer2& vb);
      void makeFTCoordSys(const casacore::CoordinateSystem& coords,
			  const int& convSize,
			  const casacore::Vector<double>& ftRef,
			  casacore::CoordinateSystem& ftCoords);
      
      void expandFreqSelection(const casacore::Matrix<double>& freqSelection,
			       casacore::Matrix<double>& expandedFreqList,
			       casacore::Matrix<double>& expandedConjFreqList);
      
      template <class T>
      void libreConvolver(casacore::Array<T>& c1, const casacore::Array<T>& c2);
      inline static double conjFreq(const double& freq, const double& refFreq) 
      {return sqrt(2*refFreq*refFreq - freq*freq);};
      
      double nearestValue(const casacore::Vector<double>& list, const double& val, int& index);
      
      template <class T>
      T stdNearestValue(const std::vector<T>& list, const T& val, int& index);
      
      casacore::CoordinateSystem makeUVCoords(const casacore::CoordinateSystem& imageCoordSys,
				    const casacore::IPosition& shape);
      
      casacore::Vector<int> mapSpwIDToDDID(const VisBuffer2& vb, const int& spwID);
      casacore::Vector<int> mapSpwIDToPolID(const VisBuffer2& vb, const int& spwID);
      void calcIntersection(const int blc1[2], const int trc1[2], const float blc2[2], const float trc2[2],
			    float blc[2], float trc[2]);
      bool checkIntersection(const int blc1[2], const int trc1[2], const float blc2[2], const float trc2[2]);
      
      casacore::String mjdToString(casacore::Time& mjd);
      
      template<class Iterator>
      Iterator Unique(Iterator first, Iterator last);
      
      void showCS(const casacore::CoordinateSystem& cs, std::ostream& os, const casacore::String& msg=casacore::String());
      const casacore::Array<casacore::Complex> getCFPixels(const casacore::String& Dir, const casacore::String& fileName);
      void putCFPixels(const casacore::String& Dir, const casacore::String& fileName,
		       const casacore::Array<casacore::Complex>& srcpix);
      const casacore::IPosition getCFShape(const casacore::String& Dir, const casacore::String& fileName);

      void rotate2(const double& actualPA, CFCell& baseCFC, CFCell& cfc, const double& rotAngleIncr);
      
      casacore::TableRecord getCFParams(const casacore::String& dirName,const casacore::String& fileName,
					casacore::IPosition& cfShape,
					casacore::Array<casacore::Complex>& pixelBuffer,
					casacore::CoordinateSystem& coordSys, 
					double& sampling,
					double& paVal,
					int& xSupport, int& ySupport,
					double& fVal, double& wVal, int& mVal,
					double& conjFreq, int& conjPoln,
					bool loadPixels,
					bool loadMiscInfo=true); 

      casacore::Vector<casacore::String> parseBandName(const casacore::String& fullName);

      casacore::CoordinateSystem makeModelGridFromImage(const std::string& modelImageName,
				  casacore::TempImage<casacore::DComplex>& modelImageGrid);

      void makeAWLists(const casacore::Vector<double>& wVals,
		       const casacore::Vector<double>& fVals,
		       const bool& wbAWP, const uint& nw,
		       const double& imRefFreq, const double& spwRefFreq,
		       casacore::Vector<int>& wNdxList, casacore::Vector<int>& spwNdxList,
		       const int vbSPW);
      
      
    
      
      
    }; ///end of  namespace SynthesisUtils 
    
    class MathUtils
    {
    public:
      MathUtils();
      float interpLanczos( const double& x , const double& y, const double& nx, const double& ny,   const float* data, const float a=3);
      float sinc(const float x) ;
      casacore::Array<casacore::Complex> resample(const casacore::Array<casacore::Complex>& inarray, const double factorX, const double factorY);
      static casacore::Array<casacore::Complex> resampleViaFFT(const casacore::Array<casacore::Complex>& inarray, const double factorX, const double factorY);
      static casacore::Array<casacore::Complex> resampleViaFFT(const casacore::Array<casacore::Complex>& inarray, const int nX, const int nY);
      //get the middle nx, ny of inArr ...obviously inArr fist 2 dim must be bigger or 
      //equal to nx ny 
      static casacore::Array<casacore::Complex> getMiddle(const casacore::Array<casacore::Complex>& inArr, const int nx, const int ny);
      //put inArr in the middle of ouArr...first 2 dim of inArr have to be smaller or equal to outArr and all other axes have to be of the same length
      static void putMiddle(casacore::Array<casacore::Complex>& outArr, const casacore::Array<casacore::Complex>& inArr);  
    private:
      std::array<float,8000> sincCache_p;
      float *sincCachePtr_p;
      void initSincCache();
      
      
      
    };
      
    void getHADec(casacore::MeasurementSet& ms, const VisBuffer2& vb, double &HA, double& RA, double& Dec);

    /////////////////////////////////////////////////////////////////////////////
    // 
    // An interface class to detect changes in the VisBuffer
    // Exact meaning of the "change" is defined in the derived classes
    //
    struct IChangeDetector {
      // return true if a change occurs in the given row since the last call of update
      virtual bool changed(const VisBuffer2 &vb, int row) const = 0;
      // start looking for a change from the given row of the VisBuffer
      virtual void update(const VisBuffer2 &vb, int row) = 0;
      
      // reset to the state which exists just after construction
      virtual void reset() = 0;
      
      // some derived methods, which use the abstract virtual function changed(vb,row)
      
      // return true if a change occurs somewhere in the buffer
      bool changed(const VisBuffer2 &vb) const;
      // return true if a change occurs somewhere in the buffer starting from row1
      // up to row2 (row2=-1 means up to the end of the buffer). The row number, 
      // where the change occurs is returned in the row2 parameter
      bool changedBuffer(const VisBuffer2 &vb, int row1, int &row2) const;
    protected:
      // a virtual destructor to make the compiler happy
      virtual ~IChangeDetector();
    };
    //
    //////////////////////////////////////////////////////////////////////////////
    
    //////////////////////////////////////////////////////////////////////////////
    //
    // ParAngleChangeDetector - a class to detect a change in the parallactic 
    //                          angle. 
    //
    class ParAngleChangeDetector : public IChangeDetector {
      double pa_tolerance_p;   // a parallactic angle tolerance. If exeeded, 
      // the angle is considered to be changed.
      double last_pa_p;        // last value of the parallactic angle
    public:
      // The default constructor
      ParAngleChangeDetector():pa_tolerance_p(0.0) {};
      // set up the tolerance, which determines how much the position angle should
      // change to report the change by this class
      ParAngleChangeDetector(const casacore::Quantity &pa_tolerance);
      
      virtual void setTolerance(const casacore::Quantity &pa_tolerance);
      // reset to the state which exists just after construction
      virtual void reset();
      
      // return parallactic angle tolerance
      casacore::Quantity getParAngleTolerance() const;
      
      // implementation of the base class' virtual functions
      
      // return true if a change occurs in the given row since the last call of update
      virtual bool changed(const VisBuffer2 &vb, int row) const;
      // start looking for a change from the given row of the VisBuffer
      virtual void update(const VisBuffer2 &vb, int row);
    };
    
    //
    /////////////////////////////////////////////////////////////////////////////
    
  };
};
#endif
