// -*- C++ -*-
//# AWVisResamplerHPG.h: Definition of the AWVisResamplerHPG class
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
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$

#ifndef SYNTHESIS_TRANSFORM2_AWVISRESAMPLERHPG_H
#define SYNTHESIS_TRANSFORM2_AWVISRESAMPLERHPG_H

#include <synthesis/TransformMachines2/CFStore.h>
#include <synthesis/TransformMachines2/VBStore.h>
#include <synthesis/TransformMachines2/VisibilityResampler.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <casa/Arrays/Array.h>
#include <casa/Arrays/Vector.h>

#include <casa/Logging/LogIO.h>
#include <casa/Logging/LogSink.h>
#include <casa/Logging/LogMessage.h>
#include <synthesis/TransformMachines2/AWVisResampler.h>
#include <synthesis/TransformMachines2/VBStoreHPG.h>
//#include <synthesis/TransformMachines2/MyCFArray.h>
//#include <synthesis/TransformMachines2/hpg.hpp>
#include <hpg/hpg.hpp>
#include <hpg/hpg_indexing.hpp>
#include <tuple>
#define HPGNPOL 2
#include <chrono>

namespace casa { //# NAMESPACE CASA - BEGIN
  namespace refim{


  class AWVisResamplerHPG: public AWVisResampler
  {

  public:
    AWVisResamplerHPG(bool hpgInitAndFin=false): AWVisResampler(), hpgGridder_p(NULL), vis(), grid_cubes(), cf_cubes(), weights(), frequencies(),
						 cf_phase_screens(), hpgPhases(), visUVW(),
						 //hpgCFInit(0),
						 nVBS_p(0),  maxVBList_p(1), cachedVBSpw_p(-1),
						 vbsList_p(), hpgVBList_p(), HPGModelImageName_p(),hpgSoW_p(),HPGDevice_p(hpg::Device::Cuda),isHPGCustodian_p(hpgInitAndFin),
						 cfsi_p({1,false},{1,false},{1,true},{1,true}, 1), cfArray_p(),dcf_ptr_p(),rwdcf_ptr_p(),
						 mkHPGVB_startTime(), mkHPGVB_duration()

    {
      vbsList_p.resize(maxVBList_p);
      hpgVBList_p.reserve(maxVBList_p);

      String hpgDevice="cuda";
      std::tie(hpgDevice, HPGDevice_p) = getHPGDevice();
      LogIO log_l(LogOrigin("AWVRHPG", "AWVRHPG()"));
      log_l << "Using HPG device " << hpgDevice << LogIO::POST;

      //      cached_PointingOffset_p.resize(2);cached_PointingOffset_p=-1000.0;runTimeG_p=runTimeDG_p=0.0;
    };

    virtual ~AWVisResamplerHPG()
    {
      LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","~AWVisResamplerHPG"));
      log_l << "Gridding time: " << griddingTime << " sec" << LogIO::POST;
      cerr << "Cumulative time in makeHPGV: " << mkHPGVB_duration.count() << " sec" << endl;
      //hpg::finalize();
    };

    std::tuple<String, hpg::Device> getHPGDevice();

    virtual String name(){return String("HPGResampler");};
    virtual Bool needCFPhaseScreen() {return false;};
    // virtual VisibilityResamplerBase* clone()
    // {
    //   return new AWVisResamplerHPG(*this);
    // }

    virtual void copyMaps(const AWVisResamplerHPG& other)
    {
      setCFMaps(other.cfMap_p, other.conjCFMap_p);
    }

    virtual void copy(const VisibilityResamplerBase& other)
    {
      VisibilityResampler::copy(other);
    }

    virtual void copy(const AWVisResamplerHPG& other)
    {
      VisibilityResampler::copy(other);
      SynthesisUtils::SETVEC(cached_phaseGrad_p, other.cached_phaseGrad_p);
      SynthesisUtils::SETVEC(cached_PointingOffset_p, other.cached_PointingOffset_p);
    }

    AWVisResamplerHPG& operator=(const AWVisResamplerHPG& other)
    {
      copy(other);
      SynthesisUtils::SETVEC(cached_phaseGrad_p, other.cached_phaseGrad_p);
      SynthesisUtils::SETVEC(cached_PointingOffset_p, other.cached_PointingOffset_p);
      hpgGridder_p = other.hpgGridder_p;
      cfsi_p = other.cfsi_p;
      cfArray_p = other.cfArray_p;
      //      dcf_ptr_p = other.dcf_ptr_p;
      return *this;
    }

    virtual void setCFMaps(const casacore::Vector<casacore::Int>& cfMap, const casacore::Vector<casacore::Int>& conjCFMap)
    {SETVEC(cfMap_p,cfMap);SETVEC(conjCFMap_p,conjCFMap);}


    virtual void DataToGrid(casacore::Array<casacore::DComplex>& griddedData, VBStore& vbs, casacore::Matrix<casacore::Double>& sumwt,
    			    const casacore::Bool& dopsf,casacore::Bool useConjFreqCF=false)
    {DataToGridImpl_p(griddedData, vbs, sumwt,dopsf,useConjFreqCF);}

    virtual void DataToGrid(casacore::Array<casacore::Complex>& griddedData, VBStore& vbs, casacore::Matrix<casacore::Double>& sumwt,
			    const casacore::Bool& dopsf,casacore::Bool useConjFreqCF=false)
    {DataToGridImpl_p(griddedData, vbs, sumwt,dopsf,useConjFreqCF);}

    //    virtual void setModelImage(const std::unique_ptr<hpg::GridValueArray> HPGModelImage) {HPGModelImage_p = HPGModelImage;}
    virtual void setModelImage(const std::string& HPGModelImageName) {HPGModelImageName_p = HPGModelImageName;}

    //    virtual void sendModelImage(const std::unique_ptr<hpg::GridValueArray>& HPGModelImage)
    virtual bool sendModelImage(const std::string& HPGModelImageName,
				const std::array<unsigned, 4>& gridSize);

    //
    //---------------------------------------------------------------------------------------------------------------------
    // These specialized methods reterive the products from the external Device and do the necessary finalization for it.
    //
    virtual void finalizeToSky(casacore::Array<casacore::DComplex>& griddedData, casacore::Matrix<casacore::Double>& sumwt);
    virtual void GatherGrids(casacore::Array<casacore::DComplex>& griddedData, casacore::Matrix<casacore::Double>& sumwt);

    virtual void finalizeToSky(casacore::Array<casacore::Complex>& griddedData, casacore::Matrix<casacore::Double>& sumwt)
    {
      LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","finalizeToSky(Complex)"));
      log_l << "Single precision AWVisResamplerHPG::finalizeToSky() is not yet supported for HPG" << LogIO::POST << LogIO::EXCEPTION;
      (void)griddedData;(void)sumwt;
    };
    //---------------------------------------------------------------------------------------------------------------------

    virtual void initGridder(const uInt& NProcs,
			     const hpg::CFArray* cfArray_ptr,
			     const std::array<unsigned, 4>& grid_size,
			     const std::array<float, 2>& grid_scale);

  template <unsigned N>
  hpg::Gridder* initGridder2(const hpg::Device HPGDevice_l,
			     const uInt& NProcs,
			     const hpg::CFArray* cfArray_ptr,
			     const std::array<unsigned, 4>& grid_size,
			     const std::array<double, 2>& grid_scale,
			     const PolMapType& mNdx,
			     const PolMapType& mVals,
			     const PolMapType& conjMNdx,
			     const PolMapType& conjMVals,
			     const int& nAntenna,
			     const int& nChannel
			     // std::vector<std::array<int, N> > mueller_indexes,
			     // std::vector<std::array<int, N> > conjugate_mueller_indexes
			     );
    // resetGridder() is depricated.  The functionality is moved to
    // finalizeToSky() and GatherGrids()
    // methods. VisibilityResamplerBase::finalizeToSky() is the
    // framework-level interface to finalize/reset the resampler.

   //  virtual sumofweight_fp resetGridder(casacore::Array<casacore::DComplex>& griddedData2)
   //  {
   //    LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","resetGridder"));
   //    log_l << "Finalizing gridding..." << LogIO::POST;

   //    // hpgGridder_p->normalize();
   //    // hpgGridder_p->apply_fft();
   //    // hpgGridder_p->shift_grid();

   //    {
   //    	auto gg=hpgGridder_p->grid_values();
   // 	std::unique_ptr<hpg::GridWeightArray> wts=hpgGridder_p->grid_weights();
   // 	log_l << "Got the grid from the device " << griddedData2.shape() << LogIO::POST;
   // 	cerr << std::setprecision(20) << "Weights shape " << wts->extent(0) << " x " << wts->extent(1) << "; " << (*wts)(0,0) << endl;
   // 	hpgSoW_p.resize(wts->extent(0));
   // 	for (int i=0;i<hpgSoW_p.size();i++)
   // 	  hpgSoW_p[i].resize(wts->extent(1));

   // 	for (int i=0;i<hpgSoW_p.size();i++)
   // 	  for (int j=0;j<hpgSoW_p[i].size();j++)
   // 	    hpgSoW_p[i][j]=(*wts)(i,j);

   // 	cerr << "XXX " << hpgSoW_p.size() << endl;
   // 	cerr << "XXX " << hpgSoW_p[0].size() << endl;

   //    	// for (size_t i = 0; i < 4; ++i)
   //    	//   cerr << gg->extent(i) << " ";
   //    	IPosition shp = griddedData2.shape(),ndx(4);
   // 	Bool dummy;
   // 	casacore::DComplex *stor = griddedData2.getStorage(dummy);
   // 	DComplex val, max=casacore::DComplex(0.0);

   // 	// std::memcpy((void *)(griddedData2.getStorage(dummy)),
   // 	// 	    (void *)(gg->data()),
   // 	// 	    shp.product()*sizeof(casacore::DComplex));

   //      // To TEST: All the following nested loops could be replaced with
   //      // gg->copy_to(hpg::Device::OpenMP, stor);
   // 	unsigned long k=0;
   // 	for(ndx[3]=0;  ndx[3]<shp[3];  ndx[3]++)
   // 	  for(ndx[2]=0;  ndx[2]<shp[2];  ndx[2]++)
   // 	    for(ndx[1]=0;  ndx[1]<shp[1];  ndx[1]++)
   // 	      for(ndx[0]=0;  ndx[0]<shp[0];  ndx[0]++)
   //    	      		//griddedData2(ndx) = (*gg)(ndx[0],ndx[1],ndx[2],ndx[3]);
   // 		{
   // 		  val = (*gg)(ndx[0],ndx[1],ndx[2],ndx[3]);
   // 		  stor[k++] = val;
   // 		  // if (val > max) max = val;
   // 		  // if (abs(val) > 1e-4) cout << val << " " << stor[k-1]  << endl;
   // 		}
   // 	log_l << "Copied grid to CPU buffer " << dummy << " " << max << LogIO::POST;
   //    }
   //    //      cerr << endl << "HPG::resetGridder()" << endl;
   //    hpgGridder_p->reset_grid();
   //    if (hpgGridder_p != NULL) delete hpgGridder_p;
   //    hpgGridder_p=NULL;

   //    hpg::finalize();
   //    log_l << "...done finalizing gridding" << LogIO::POST;
   //    return hpgSoW_p;
   // }

    //    hpg::CFSimpleIndexer loadCFOld(VBStore& vbs, Int& nGridPol, Int& nDataPol, bool send_to_device=false);
    //    hpg::CFSimpleIndexer loadCF(VBStore& vbs, Int& nGridPol, Int& nDataPol, bool send_to_device=false);
    std::tuple<hpg::opt_t<hpg::Error>, hpg::CFSimpleIndexer> loadCF(VBStore& vbs, Int& nGridPol, Int& nDataPol,
								    Vector<Int>& wNdxList, Vector<Int>& spwNdxList,
								    bool send_to_device=false);

    virtual hpg::CFSimpleIndexer setCFSI(const hpg::CFSimpleIndexer cfsi) {cfsi_p = cfsi; return cfsi_p;}
    virtual bool set_cf(casa::refim::MyCFArray& cfArray)// Can't figure out how to create hpg::opt_t<hpg::Error> to return!
    {
      cfArray_p = cfArray;

      // auto err=hpgGridder_p->set_convolution_function(hpg::Device::OpenMP, std::move(cfArray));
      // if (err)
      // 	{
      // 	  throw(AipsError("Error in AWVRHPG::set_cf()"));
      // 	}

      return true;
    }  
    virtual bool set_cf(std::shared_ptr<hpg::DeviceCFArray>& dcfArray)// Can't figure out how to create hpg::opt_t<hpg::Error> to return!
    {
      dcf_ptr_p = dcfArray;
      return (dcf_ptr_p!=NULL);
    }
    virtual bool set_cf(std::shared_ptr<hpg::RWDeviceCFArray>& rwdcfArray)// Can't figure out how to create hpg::opt_t<hpg::Error> to return!
    {
      rwdcf_ptr_p = rwdcfArray;
      return (rwdcf_ptr_p!=NULL);
    }
    virtual std::shared_ptr<std::complex<double>> getGridPtr(size_t& size) const override;
    virtual std::shared_ptr<double> getSumWeightsPtr(size_t& size) const override;
    //
    //------------------------------------------------------------------------------
    //
    // Re-sample VisBuffer to a regular grid (griddedData) (a.k.a. de-gridding)
    //
    // virtual void GridToData(VBStore& vbs,const casacore::Array<casacore::Complex>& griddedData);
    // //    virtual void GridToData(VBStore& vbs, casacore::Array<casacore::Complex>& griddedData);
  protected:
    //    casacore::CountedPtr<hpg::Gridder> hpgGridder_p;
    hpg::Gridder* hpgGridder_p;
    template <class T>
    void DataToGridImpl_p(casacore::Array<T>& griddedData, VBStore& vb,
			  casacore::Matrix<casacore::Double>& sumwt,const casacore::Bool& dopsf,
			  casacore::Bool /*useConjFreqCF*/);

    std::vector<std::complex<hpg::visibility_fp>> vis;
    std::vector<unsigned> grid_cubes, cf_cubes;
    std::vector<hpg::vis_weight_fp> weights;
    std::vector<hpg::vis_frequency_fp> frequencies;
    std::vector<hpg::cf_phase_gradient_t> cf_phase_screens;
    std::vector<hpg::vis_phase_fp> hpgPhases;
    std::vector<hpg::vis_uvw_t> visUVW;
    //    uInt hpgCFInit;
    uInt nVBS_p, maxVBList_p;
    Int cachedVBSpw_p;
    Vector<casa::refim::VBStoreHPG> vbsList_p;
    std::vector < std::vector<hpg::VisData<HPGNPOL> > > hpgVBList_p;
    //std::unique_ptr<hpg::GridValueArray> HPGModelImage_p;
    std::string HPGModelImageName_p;
    sumofweight_fp hpgSoW_p;
    hpg::Device HPGDevice_p;
    bool isHPGCustodian_p;
    hpg::CFSimpleIndexer cfsi_p;
    casa::refim::MyCFArray cfArray_p;
    std::shared_ptr<hpg::DeviceCFArray> dcf_ptr_p;
    std::shared_ptr<hpg::RWDeviceCFArray> rwdcf_ptr_p;
    std::chrono::time_point<std::chrono::steady_clock> mkHPGVB_startTime;
    std::chrono::duration<double> mkHPGVB_duration;
  };
  }; //# NAMESPACE CASA - END
};
#endif //
