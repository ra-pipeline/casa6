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
#ifndef SYNTHESIS_TRANSFORM2_POLARIZATIONMAPPER_H
#define SYNTHESIS_TRANSFORM2_POLARIZATIONMAPPER_H

#include <casa/Arrays/Array.h>
#include <casa/Arrays/Matrix.h>
#include <casa/Arrays/Vector.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <synthesis/TransformMachines2/CFBuffer.h>
#include <synthesis/TransformMachines2/CFStore2.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <synthesis/TransformMachines2/Utils.h>
#include <casa/OS/Timer.h>
using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN
 namespace refim{
   class PolarizationMapper
   {
   public:
     PolarizationMapper();

     PolarizationMapper(vector<int> vbpol, bool fmAWP)
     {
       int n = vbPol_p.size();
       vbPol_p = vbpol;
       fmAWP_p = fmAWP;
       visPolIndex_p.resize(n);
       gridVisPolIndex_p.resize(n);
       muellerIndex_p.resize(n);
       conjMuellerIndex_p.resize(n);
       gridMuellerIndex_p.resize(n);
       gridConjMuellerIndex_p.resize(n);
     }
     
     ~PolarizationMapper() 
     {
       LogIO log_l(LogOrigin("PolarizationMapper", "~VB2CFMap[R&D]"));

       /* log_l << "Total extra cost of heterogeneous array pointing correction = " << totalCost_p << "sec.  Total VBs processed =  " << totalVB_p <<  */
       /* 	 ". The pointingoffsetsigdev used was = "<< sigmaDev <<LogIO::POST; */
       
     };
     
     PolarizationMapper& operator=(const PolarizationMapper& other);

     void fillIndexes();

     vector<int> vbPol_p;
     bool fmAWP_p=false;
     vector<int>  visPolIndex_p, gridVisPolIndex_p;
     vector<vector<int>> muellerIndex_p, conjMuellerIndex_p, gridMuellerIndex_p, gridConjMuellerIndex_p;
   };
 };
};
#endif
