// -*- C++ -*-
//# VBStore.h: Definition of the VBStore class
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
#ifndef SYNTHESIS_TRANSFORM2_VBSTOREHPG_H
#define SYNTHESIS_TRANSFORM2_VBSTOREHPG_H
#include <synthesis/TransformMachines2/Utils.h>
#include <synthesis/TransformMachines2/CFBuffer.h>
#include <hpg.hpp>

namespace casa { //# NAMESPACE CASA - BEGIN
  namespace refim{
  class VBStoreHPG
  {
  public:
    VBStoreHPG():dopsf_p(false) {};
    ~VBStoreHPG() {};

    inline int nRow()              {return nRow_p;};
    inline int beginRow()          {return beginRow_p;}
    inline int endRow()            {return endRow_p;}
    inline int spwID()             {return spwID_p;}
    inline bool dopsf()            {return dopsf_p;}

    void resize(const unsigned& nVis)
    {
      // vis.resize(nVis); grid_cubes.resize(nVis), cf_cubes.resize(nVis);
      // weights.resize(nVis); frequencies.resize(nVis); hpgPhases.resize(nVis);
      // visUVW.resize(nVis);
      vis.reserve(nVis); grid_cubes.reserve(nVis), cf_indexes.reserve(nVis);
      weights.reserve(nVis); frequencies.reserve(nVis); hpgPhases.reserve(nVis);
      visUVW.reserve(nVis);cf_phase_screens.reserve(nVis);
    }
    std::vector<std::complex<hpg::visibility_fp>> vis;
    std::vector<unsigned> grid_cubes;
    std::vector<hpg::vis_cf_index_t> cf_indexes;
    std::vector<hpg::vis_weight_fp> weights;
    std::vector<hpg::vis_frequency_fp> frequencies;
    std::vector<hpg::vis_phase_fp> hpgPhases;
    std::vector<hpg::vis_uvw_t> visUVW;
    std::vector<hpg::cf_phase_screen_t> cf_phase_screens;
    bool dopsf_p;
    casacore::Int nRow_p, beginRow_p, endRow_p, spwID_p, startChan_p, endChan_p,nDataChan_p, nDataPol_p;
  };
  }
} //# NAMESPACE CASA - END
#endif
