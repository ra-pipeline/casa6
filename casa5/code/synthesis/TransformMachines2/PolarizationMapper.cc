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
    PolarizationMapper::PolarizationMapper(): visPolIndex_p(), gridVisPolIndex_p(), muellerIndex_p(), conjMuellerIndex_p(), gridMuellerIndex_p(),gridConjMuellerIndex_p(), fmAWP_p(false), vbPol_p()
    {
      visPolIndex_p.resize(0);
      gridVisPolIndex_p.resize(0);
      muellerIndex_p.resize(0);
      conjMuellerIndex_p.resize(0);
      gridMuellerIndex_p.resize(0);
      gridConjMuellerIndex_p.resize(0);
      vbPol_p.resize(0);
      fmAWP_p=false;
    };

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

    void PolarizationMapper::fillIndexes()
    {
      int n = vbPol_p.size();
      for (int ii=0; ii<n; ii++)
	{
	  gridVisPolIndex_p[ii] = ii;
	  
	}
    };

  };
};
