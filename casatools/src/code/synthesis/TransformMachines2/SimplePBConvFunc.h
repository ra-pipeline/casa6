//# SimplePBConvFunc.h: Definition for PixelatedConvFunc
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
#ifndef SYNTHESIS_TRANSFORM2_SIMPLEPBCONVFUNC_H
#define SYNTHESIS_TRANSFORM2_SIMPLEPBCONVFUNC_H

#include <casacore/casa/Arrays/Vector.h>
#include <synthesis/TransformMachines/PBMathInterface.h>
#include <casacore/casa/Containers/Block.h>
#include <memory>
#include <msvis/MSVis/VisBufferUtil.h>
#include <synthesis/Utilities/FFT2D.h>
#include <casacore/casa/Arrays/ArrayFwd.h>

#include <wcslib/wcsconfig.h>  /** HAVE_SINCOS **/

#if HAVE_SINCOS
#define SINCOS(a,s,c) sincos(a,&s,&c)
#else
#define SINCOS(a,s,c)                   \
     s = sin(a);                        \
     c = cos(a)
#endif


namespace casacore{

  template<class T> class ImageInterface;
  class CoordinateSystem;
  class DirectionCoordinate;
}

namespace casa{

  // <summary>  A class to support FTMachines get their convolution casacore::Function </summary>
  
  // <use visibility=export>
  // <prerequisite>
  //   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
// </prerequisite>
  // <etymology>
  // "Simple" for cases that does not need parallactic angle and or frequency 
  // dependence ...hence one convolution function per pointing
  // "PB" for primary beam based convolution function
  // </etymology>
  //
  // <synopsis> 
  // FTMachines like WProjection and MosaicFT need convolution functions to 
  // deal with directional dependent issues...
  // this class and related ones provide and cache  such functions for re-use 
  //</synopsis>
  //Forward declarations
  
 
  namespace vi{class VisBuffer2;}


namespace refim{ //namespace for imaging refactor
  class SkyJones;
  class AWConvFuncHolder;  

  class SimplePBConvFunc 

    {
    public:
      SimplePBConvFunc();
      SimplePBConvFunc(const PBMathInterface::PBClass typeToUse);
      SimplePBConvFunc(const casacore::RecordInterface& rec, bool calcFlux_needed);
      virtual ~SimplePBConvFunc();
      // Inputs are the image, visbuffer, convSampling and skyjones
      // findconv return a cached convvolution function appropriate for this 
      // visbuffer and skyjones ...this one should be superseded 
      // by the one below and call setSkyJones when necessary
      virtual void findConvFunction(const casacore::ImageInterface<casacore::Complex>& , 
				    const vi::VisBuffer2& ,const int& ,
			    SkyJones& ,
			    casacore::Matrix<casacore::Complex>& , 
			    casacore::Matrix<casacore::Complex>& , int& ,
				    int& ){};
      
      ////Returns the convfunctions in the Cubes...the casacore::Matrix rowChanMap maps 
      // the vb.row and channel 
      //to the plane of the convfunc appropriate 
      
      virtual void findConvFunction(const casacore::ImageInterface<casacore::Complex>& iimage, 
				    const vi::VisBuffer2& vb,
				    const int& convSampling,
				    const casacore::Vector<double>& visFreq,
				    casacore::Array<casacore::Complex>& convFunc,
				    casacore::Array<casacore::Complex>& weightConvFunc,
				    casacore::Vector<int>& convsize,
				    casacore::Vector<int>& convSupport,
				    casacore::Vector<int>& polMap, casacore::Vector<int>& chanMap, casacore::Vector<int>& rowMap, const bool getConjFreqConvFunc=false, const casacore::MVDirection& extraShift=casacore::MVDirection(0.0), const bool useExtraShift=false);
      virtual casacore::ImageInterface<float>&  getFluxScaleImage();
      // slice fluxscale image by npol 
      virtual void sliceFluxScale(int npol);
      //This is a function to just store the final weight image
      //as FT machines will share this object ...they can get share this too
      virtual void setWeightImage(std::shared_ptr<casacore::TempImage<float> >& wgtimage);

      virtual void setSkyJones(SkyJones* sj);
      virtual void setVBUtil(std::shared_ptr<VisBufferUtil> vbutil) {vbutil_p=vbutil;};
      virtual  std::shared_ptr<VisBufferUtil> getVBUtil() {return vbutil_p;};
      bool findSupport(casacore::Array<casacore::Complex>& /*func*/, float& /*threshold*/,int& /*origin*/, int& /*R*/) 
      {throw(casacore::AipsError("SimplePBConvFunc::findSupport() not implemented"));};
      virtual bool makeAverageResponse(const vi::VisBuffer2& /*vb*/, 
				       const casacore::ImageInterface<casacore::Complex>& /*image*/,
				       casacore::ImageInterface<float>& /*theavgPB*/,
				       bool /*reset=true*/)
      {throw(casacore::AipsError("SimplePBConvFunc::makeAverageRes() called"));};

      //Serialization
     virtual  bool toRecord(casacore::RecordInterface& outRec);
      //From record 
      //set calcfluxneeded to true if flux scale need to be computed
      virtual bool fromRecord(casacore::String& err, const casacore::RecordInterface& rec, bool calcFluxneeded=false);
      //give possibility to erase history
      virtual void reset();
      virtual casacore::String name() {return casacore::String("SimplePBConvFunc");};
      void setUsePointing(bool usepointing){usePointingTable_p=usepointing;};
      static void findUsefulChannels(std::vector<double>& freqs, const vi::VisBuffer2& vb);
      /// same as above except return frequencies in a given range ...an empty vector is returned
      /// if not useful beam frequencies are found
      static void findUsefulChannels(std::vector<double>& freqs, const vi::VisBuffer2& vb, const std::pair<double, double>& range);
      //Spply phase gradient to convfuncs 5 dim convfuncs expected X,Y, pol, chan, row
      virtual void rephaseConvFunc(const casacore::ImageInterface<casacore::Complex>& iimage, 
                                 const vi::VisBuffer2& vb,const int& convSampling, casacore::Array<casacore::Complex>& convFunc, 
                                 casacore::Array<casacore::Complex>& weightConvFunc,
                                 const std::vector<int>& pmap, 
                                 const std::vector<int>& cmap, 
                                 const std::vector<int>& rmap, 
                                 const casacore::MVDirection& extraShift, const bool useExtraShift);


    // Just holding AWPConvFuncHolder so as ftmachines don't need to re-create them
     void setAWConvFuncHolder(std::shared_ptr<AWConvFuncHolder> awptr);                            
     std::shared_ptr<AWConvFuncHolder> getAWConvFuncHolder();


    protected:
      SkyJones* sj_p;
      casacore::TempImage<float> fluxScale_p;
      int nx_p; 
      int ny_p;
      int nchan_p;
      int npol_p;
      casacore::CoordinateSystem csys_p;
      casacore::DirectionCoordinate dc_p;
      casacore::MDirection::Convert pointToPix_p;
      casacore::MeasFrame pointFrame_p;
      casacore::MEpoch::Types timeMType_p;
      casacore::Unit timeUnit_p;
      int directionIndex_p;
      casacore::MDirection direction1_p;
      casacore::MDirection direction2_p;
      casacore::Vector<double> thePix_p;
      bool filledFluxScale_p;
      casacore::Vector<bool> doneMainConv_p;
      bool calcFluxScale_p;
      std::map<casacore::String, int> vbConvIndex_p;
      virtual int convIndex(const vi::VisBuffer2& vb, const unsigned int nchan);
      std::map<casacore::String, int> ant1PointVal_p;
      casacore::Vector<casacore::MDirection> ant1PointingCache_p;
      const casacore::MDirection& pointingDirAnt1(const vi::VisBuffer2& vb);
      virtual void storeImageParams(const casacore::ImageInterface<casacore::Complex>& iimage, const vi::VisBuffer2& vb);
      virtual void findUsefulChannels(casacore::Vector<int>& chanMap, casacore::Vector<double>& chanFreqs,  const vi::VisBuffer2& vb, const casacore::Vector<double>& visFreq);
      //return the direction pixel corresponding to a direction
      virtual void toPix(const vi::VisBuffer2& vb, const casacore::MVDirection& extraShift=casacore::MVDirection(0.0), const bool useExtraShift=false);
      FFT2D ft_p;
      std::shared_ptr<casacore::TempImage<float> > convWeightImage_p;
      casacore::String bandName_p;
      std::shared_ptr<VisBufferUtil> vbutil_p;
      bool usePointingTable_p;
      std::shared_ptr<AWConvFuncHolder> awConvs_p;
    private:
      bool checkPBOfField(const vi::VisBuffer2& vb);
      void addPBToFlux(const vi::VisBuffer2& vb);
      std::map <casacore::String, int> convFunctionMap_p;
      int actualConvIndex_p;
      PBMathInterface::PBClass pbClass_p;

      casacore::Matrix<casacore::Complex> convFunc_p;
      casacore::Matrix<casacore::Complex> weightConvFunc_p;
      casacore::Matrix<casacore::Complex> convSave_p;
      casacore::Matrix<casacore::Complex> weightSave_p;
      int convSize_p; 
      int convSupport_p;
      //These are Arrays of 5 dimension (x, y, npol, nchan, nrow)
      //Thus every baseline may have its own.
      casacore::Block <std::shared_ptr<casacore::Array<casacore::Complex> > > convFunctions_p;
      casacore::Block <std::shared_ptr<casacore::Array<casacore::Complex> > > convWeights_p;
      casacore::Block<std::shared_ptr<casacore::Vector<int> > > convSizes_p;
      casacore::Block <std::shared_ptr<casacore::Vector<int> > > convSupportBlock_p;
      casacore::Matrix<bool> pointingPix_p;
      
    };
  }; //end of refim namespace
};// end of namespace
#endif
