//-*- C++ -*-
//# PolarizationMapper.h: Definition of the PolarizationMapper class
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
//
#include <synthesis/TransformMachines/SynthesisMath.h>
#include <casa/Logging/LogIO.h>
#include <casa/Logging/LogSink.h>
#include <casa/Logging/LogOrigin.h>
#include <casa/Arrays/Matrix.h>
#include <casa/Arrays/Vector.h>
#include <casa/Arrays/Array.h>
#include <casa/Utilities/CountedPtr.h>
#include <synthesis/TransformMachines2/CFStore2.h>
#include <synthesis/TransformMachines2/ConvolutionFunction.h>
#include <synthesis/TransformMachines2/CFBuffer.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <synthesis/TransformMachines2/PolarizationMapper.h>
#include <synthesis/TransformMachines2/Utils.h>
namespace casa{
  using namespace vi;
  namespace refim{

    enum GenericMueller{PP,     PP2Q,   P2QP,   P2QP2Q,
			PQ2P,   PQ,     P2QQ2P, P2QQ,
			Q2PP,   Q2PP2Q, QP,     QP2Q,
			Q2PQ2P, Q2PQ,   QQ2P,   QQ,
			JUSTWRONGGENERIC};

    
    // PolarizationMapper::PolarizationMapper(): visPolIndex_p(), gridVisPolIndex_p(), muellerIndex_p(), conjMuellerIndex_p(), gridMuellerIndex_p(),gridConjMuellerIndex_p(), fmAWP_p(false), hybrid_p(false), vbPol_p()
    // {
    //   visPolIndex_p.resize(0);
    //   gridVisPolIndex_p.resize(0);
    //   muellerIndex_p.resize(0);
    //   conjMuellerIndex_p.resize(0);
    //   gridMuellerIndex_p.resize(0);
    //   gridConjMuellerIndex_p.resize(0);
    //   vbPol_p.resize(0);
    //   fmAWP_p=false;
    //   hybrid_p = SynthesisUtils::getenv("PolarizationMapper.HYBRID",false);

    // };

    PolarizationMapper& PolarizationMapper::operator=(const PolarizationMapper& other)
    {
      if(this!=&other) 
	{
	  visPolIndex_p = other.visPolIndex_p ;
	  gridVisPolIndex_p = other.gridVisPolIndex_p;
	  muellerIndex_p = other.muellerIndex_p;
	  conjMuellerIndex_p = other.conjMuellerIndex_p;
	  gridMuellerIndex_p = other.gridMuellerIndex_p;
	  gridConjMuellerIndex_p = other.gridConjMuellerIndex_p;
	  fmAWP_p = other.fmAWP_p;
	  vbPol_p = other.vbPol_p;
	};
      return *this;
    };

    // void PolarizationMapper::fillMuellerIndices(bool fmAWP_p)
    // {
    //   if (vbPol_p.size() == 4){
    // 	uint n = vbPol_p.size();
    // 	muellerIndex_p.resize(n);
    // 	conjMuellerIndex_p.resize(n);
      
    // 	for (uint ii=0; ii<n; ii++){
    // 	  muellerIndex_p[ii].resize(n,-1);
    // 	  conjMuellerIndex_p[ii].resize(n,-1);
    // 	}
      
    // 	if (!fmAWP_p){
    // 	  for (uint ii=0; ii<n; ii++){
    // 	    muellerIndex_p[ii][ii] = ii*(n+1);
    // 	    conjMuellerIndex_p
    // 	      }
    // 	}
    // 	else{
    // 	  for (uint ii=0; ii<n; ii++)
    // 	    for (uint jj=0; jj<n; jj++)
    // 	      {
    // 		vec[ii][jj] = ii*n + jj ;
    // 	      }
    // 	}
    // 	if (conj) {
    // 	  for (uint ii=0; ii<n; ii++)
    // 	    for (uint jj=0; jj<n; jj++)
    // 	      {
    // 		vec[ii][jj] = (n*n -1) - vec[ii][jj];
    // 	      }
	  
    // 	}
    //   }
    //   else{ vbPol_p.size() == 2){
    // 	if (vbPol_p [0] == Stokes::RR && vbPol_p[1] == Stokes::LL) || (vbPol_p [1] == Stokes::RR && vbPol_p[0] == Stokes::LL){
    // 	    	uint n = vbPol_p.size();
    // 		muellerIndex_p.resize(n);
    // 		conjMuellerIndex_p.resize(n);

    // 		}


    // 	  }
    //   }
    //   }
    // };
    
    
  };
};
