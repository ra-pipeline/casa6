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
//#include <synthesis/TransformMachines2/hpg.hpp>
#include <hpg.hpp>

namespace casa { //# NAMESPACE CASA - BEGIN
  namespace refim{
  struct MyCFArray final: public hpg::CFArray
  {
    std::array<unsigned, 4> m_extent;
    std::vector<std::complex<hpg::cf_fp>> m_values;
    unsigned cf_oversampling=0;
    
    MyCFArray(): m_extent(), m_values(), cf_oversampling(0) {};

    void setSize(const unsigned& cfX,const unsigned& cfY,
		 const unsigned& cfNPol,const unsigned& cfNChan,
		 const unsigned& oversampling)
    {
      cf_oversampling=oversampling;
      m_extent[0] = 2*(cfX+2) * cf_oversampling + 1;
      m_extent[1] = 2*(cfY+2) * cf_oversampling + 1;
      m_extent[2] = cfNPol;
      m_extent[3] = cfNChan;
      m_values.resize(m_extent[0]*m_extent[1]*m_extent[2]*m_extent[3]);
      cerr << "CFArray size: " << m_extent[0] << " " << m_extent[1] << " " << m_extent[2] << " " << m_extent[3] << endl;
    }

    void setValues(const Complex* values,
		   const unsigned pol, const unsigned cube)
    {
      int k=0;
      for (uInt i=0;i<m_extent[0]; i++)
	for (uInt j=0; j<m_extent[1]; j++)
	  m_values[((i * m_extent[1] + j) * m_extent[2] + pol) * m_extent[3]+ cube]
	    =values[k++];
    }

    unsigned oversampling() const override
    {
      return cf_oversampling;
    }

    unsigned
    extent(unsigned dim) const override
    {
      return m_extent[dim];
    }

    std::complex<hpg::cf_fp>
    operator()(unsigned x, unsigned y, unsigned stokes, unsigned cube)
      const override
    {
      return
  	m_values[((x * m_extent[1] + y) * m_extent[2] + stokes) * m_extent[3]+ cube];
    }
  };

  class AWVisResamplerHPG: public AWVisResampler
  {
  public: 
    AWVisResamplerHPG(): AWVisResampler(), hpgGridder_p(NULL), cfArray(),vis(), grid_cubes(), cf_cubes(), weights(), frequencies(), hpgPhases(), visUVW(),
			 hpgCFInit(0), nVBS_p(0), vbsList_p(), maxVBList_p(1)
    {
      vbsList_p.resize(maxVBList_p);
      //      cached_PointingOffset_p.resize(2);cached_PointingOffset_p=-1000.0;runTimeG_p=runTimeDG_p=0.0;
    };

    virtual ~AWVisResamplerHPG()
    {
      LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","~AWVisResamplerHPG"));
      log_l << "Gridding time: " << griddingTime << " sec" << LogIO::POST;
      //hpg::finalize();
    };

    virtual VisibilityResamplerBase* clone()
    {
      return new AWVisResamplerHPG(*this);
    }
    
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

    virtual void initGridder(const uInt& NProcs,
			     const std::array<unsigned, 4>& grid_size,
			     const std::array<float, 2>& grid_scale);
    virtual void resetGridder(casacore::Array<casacore::DComplex>& griddedData2)
    {
      // hpgGridder_p->normalize();
      // hpgGridder_p->apply_fft();
      // hpgGridder_p->shift_grid();
      
      cerr << "Finalizing gridding...";
      {
      	auto gg=hpgGridder_p->grid_values();
      	for (size_t i = 0; i < 4; ++i)
      	  cerr << gg->extent(i) << " ";
      	cerr << griddedData2.shape() << endl;
      	IPosition shp = griddedData2.shape(),ndx(4);

      	for(ndx[0]=0;  ndx[0]<shp[0];  ndx[0]++)
      	  for(ndx[1]=0;  ndx[1]<shp[1];  ndx[1]++)
      	    for(ndx[2]=0;  ndx[2]<shp[2];  ndx[2]++)
      	      for(ndx[3]=0;  ndx[3]<shp[3];  ndx[3]++)
      		griddedData2(ndx) = (*gg)(ndx[0],ndx[1],ndx[2],ndx[3]);
      }
      cerr << endl << "HPG::resetGridder()" << endl;
      hpgGridder_p->reset_grid();
      if (hpgGridder_p != NULL) delete hpgGridder_p;
      hpgGridder_p=NULL;

      hpg::finalize();
    }

    void loadVB(const VisBuffer2* vb2, const unsigned& nVis);
    //
    //------------------------------------------------------------------------------
    //
    // Re-sample VisBuffer to a regular grid (griddedData) (a.k.a. de-gridding)
    //
    virtual void GridToData(VBStore& vbs,const casacore::Array<casacore::Complex>& griddedData); 
    //    virtual void GridToData(VBStore& vbs, casacore::Array<casacore::Complex>& griddedData); 
  protected:
    //    casacore::CountedPtr<hpg::Gridder> hpgGridder_p;
    hpg::Gridder* hpgGridder_p;
    template <class T>
    void DataToGridImpl_p(casacore::Array<T>& griddedData, VBStore& vb,  
			  casacore::Matrix<casacore::Double>& sumwt,const casacore::Bool& dopsf,
			  casacore::Bool /*useConjFreqCF*/);
    void fillHPGData(const Complex& visValue, const Float& imWeights,
		     const Double& freq, const Double& dphase,
		     const std::array<hpg::vis_uvw_fp, 3>& uvw,
		     const uInt nDataPol, const uInt index);

    MyCFArray cfArray;

    std::vector<std::complex<hpg::visibility_fp>> vis;
    std::vector<unsigned> grid_cubes, cf_cubes;
    std::vector<hpg::vis_weight_fp> weights;
    std::vector<hpg::vis_frequency_fp> frequencies;
    std::vector<hpg::vis_phase_fp> hpgPhases;
    std::vector<hpg::vis_uvw_t> visUVW;
    uInt hpgCFInit, nVBS_p, maxVBList_p;
    Vector<casa::refim::VBStoreHPG> vbsList_p;
    
  };
  }; //# NAMESPACE CASA - END
};
#endif // 
