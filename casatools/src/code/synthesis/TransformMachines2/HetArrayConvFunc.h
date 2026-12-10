#include <cstdint>
#include <memory>
//# HetArrayConvFunc.h: Definition for HetArrayConvFunc
//# Copyright (C) 2008
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU  General Public
//# License for more details.
//#
//# You should have received a copy of the GNU  General Public License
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
#ifndef SYNTHESIS_TRANSFORM2_HETARRAYCONVFUNC_H
#define SYNTHESIS_TRANSFORM2_HETARRAYCONVFUNC_H

#include <synthesis/TransformMachines2/SimplePBConvFunc.h>
#include <casacore/casa/Arrays/ArrayFwd.h>

namespace casacore{

  template<class T> class ImageInterface;

}

namespace casa {

  // <summary>  A class to support FTMachines get their convolution casacore::Function </summary>
  
  // <use visibility=export>
  // <prerequisite>
  //   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
  // </prerequisite>
  // <etymology>
  // "HetArray" for Heterogeneous casacore::Array => different dish sizes
  // "ConvFunc" for Convolution Functions 
  //  appropriate convfunctions for each pair of antenna generated and cached
  // </etymology>
  //
  // <synopsis> 
  // FTMachines like WProjection and MosaicFT need convolution functions to 
  // deal with directional dependent issues...
  // this class and related ones provide and cache  such functions for re-use 
  //</synopsis>
  //Forward declarations
 namespace vi{class VisBuffer2;}
 namespace refim{
  
  class HetArrayConvFunc : public SimplePBConvFunc

  {
  public:
    HetArrayConvFunc();
    HetArrayConvFunc(const PBMathInterface::PBClass 
		     typeToUse, const casacore::String vpTable="");
    //Constructor from record
    //if for prediction only no need to recover fluxscale
    HetArrayConvFunc(const casacore::RecordInterface& rec, bool calcFluxscale);
    virtual ~HetArrayConvFunc();

    //Returns the convfunctions in the Arrays...the rowMap maps the vb.row 
    //to the  plane of the convfunc appropriate...chanMap and polMap similarly 

    virtual void findConvFunction(const casacore::ImageInterface<casacore::Complex>& iimage, 
				  const vi::VisBuffer2& vb,
				    const int& convSampling,
				  const casacore::Vector<double>& visFreq,
				    casacore::Array<casacore::Complex>& convFunc,
				    casacore::Array<casacore::Complex>& weightConvFunc,
				    casacore::Vector<int>& convsize,
				    casacore::Vector<int>& convSupport,
				    casacore::Vector<int>& polMap, casacore::Vector<int>& chanMap, casacore::Vector<int>& rowMap,
				  const bool getConjConvFuncs=false,
				  const casacore::MVDirection& extraShift=casacore::MVDirection(0.0), const bool useExtraShift=false
 								);

    virtual casacore::ImageInterface<float>&  getFluxScaleImage();
    // slice flux scale images 
    virtual void sliceFluxScale(const int npol);
    //Serialization
   virtual bool toRecord(casacore::RecordInterface& rec);
   virtual bool fromRecord(casacore::String& err, const casacore::RecordInterface& rec, bool calcFluxscale=false);
   virtual void reset();
   virtual casacore::String name() {return casacore::String("HetArrayConvFunc");}
    //----------------------------------------------
    //Spply phase gradient to convfuncs 5 dim convfuncs expected X,Y, pol, chan, row
    virtual void rephaseConvFunc(const casacore::ImageInterface<casacore::Complex>& iimage, 
                                 const vi::VisBuffer2& vb,const int& convSampling, casacore::Array<casacore::Complex>& convFunc, 
                                 casacore::Array<casacore::Complex>& weightConvFunc,const std::vector<int>& pmap, const std::vector<int>& cmap, const std::vector<int>& rmap, const casacore::MVDirection& extraShift, const bool useExtraShift);

    private:
   void applyGradientToYLine(const int iy, casacore::Complex*& convFunctions, 
			     casacore::Complex*& convWeights, const double pixXdir, const double pixYdir, 
			     int convSize, const int ndishpair, const int nchan, const int nPol);
   //same as above except apply phasegradient on selected planes as defined by
   //pmap, cmap and rmap
   void applyGradientToYLine(const int iy, casacore::Complex*& convFunctions, 
			     casacore::Complex*& convWeights, const double pixXdir, const double pixYdir, 
			     int convSize, const int ndishpair, const int nchan, const int nPol, const std::vector<int>& pmap, const std::vector<int>& cmap, const std::vector<int>& rmap);
   void fillConjConvFunc(const casacore::Vector<double>& beamFreqs);
   int conjSupport(const casacore::Vector<double>& beamFreqs);
      int factorial(int n);
      // the return value are -1 or false for not in cache yet but pointing direction 
      //seems to be inside image
      // 1 if value is cached..we have stopped caching..so it should not return this value
      // 2 pointing is off image ...thus valid but not useful
      int checkPBOfField(const vi::VisBuffer2& vb, casacore::Vector<int>& rowMap, const casacore::MVDirection& extraShift=casacore::MVDirection(0.0), const bool useExtraShift=false);
      void findAntennaSizes(const vi::VisBuffer2& vb);
      void supportAndNormalize(int plane, int convSampling);
      void supportAndNormalizeLatt(int plane, int convSampling, casacore::TempLattice<casacore::Complex>& convFuncLat,
				   casacore::TempLattice<casacore::Complex>& weightConvFuncLat);
      void init(const PBMathInterface::PBClass typeToUse);
      void makerowmap(const vi::VisBuffer2& vb, casacore::Vector<int>& rowMap);
      float interpLanczos( const double& x , const double& y, const double& nx, const double& ny,   const float* data, const float a=3);
      float sinc(const float x) ;
      casacore::Array<casacore::Complex> resample(const casacore::Array<casacore::Complex>& inarray, const double factor);
      casacore::Matrix<casacore::Complex> resample2(const casacore::Matrix<casacore::Complex>& inarray, const double factor);
      PBMathInterface::PBClass pbClass_p;
      //std::map <casacore::String, casacore::Int> convFunctionMap_p;
      casacore::Vector<std::int64_t> convFunctionMap_p;
      std::int64_t nDefined_p;
      std::map<casacore::String, int> antDiam2IndexMap_p;
      casacore::Vector<int> antIndexToDiamIndex_p;
      casacore::Block<std::shared_ptr<PBMathInterface> > antMath_p;
      int msId_p;
      int actualConvIndex_p;
      casacore::Array<casacore::Complex> convFunc_p;
      casacore::Array<casacore::Complex> weightConvFunc_p;
      casacore::Array<casacore::Complex> convSave_p;
      casacore::Array<casacore::Complex> weightSave_p;
      int convSize_p; 
      casacore::String vpTable_p;
      casacore::Vector<int> convSupport_p;
      casacore::Block <std::shared_ptr<casacore::Array<casacore::Complex> > > convFunctions_p;
      casacore::Block < std::shared_ptr<casacore::Array<casacore::Complex> > > convFunctionsConjFreq_p;
      casacore::Block <std::shared_ptr<casacore::Array<casacore::Complex> > > convWeights_p;
      casacore::Block<std::shared_ptr<casacore::Vector<int> > > convSizes_p;
      casacore::Block <std::shared_ptr<casacore::Vector<int> > > convSupportBlock_p;

    };
}; //end of namespace refim
} // end namespace casa
#endif
