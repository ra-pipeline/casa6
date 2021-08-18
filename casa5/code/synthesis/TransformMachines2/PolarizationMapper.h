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

#include <msvis/MSVis/VisBuffer2.h>
#include <coordinates/Coordinates/StokesCoordinate.h>
#include <synthesis/TransformMachines2/Utils.h>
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

     inline int countElements(vector<vector<int>>& vec) 
     {
       int counter=0;
       for (uint i=0;i<vec.size();i++)
	 for (uint j=0;j<vec[i].size();j++)
	   if (vec[i][j] >= 0) counter++;
       return counter;
     }

     inline vector<vector<int>> fillVectCounter(vector<vector<int>>& vec) 
     {
       vector<vector<int>> cvec ;
       cvec.resize(vec.size());
       int counter=0;
       for (uint i=0;i<vec.size();i++){
	 cvec.resize(vec.size());
	 for (uint j=0;j<vec[i].size();j++){
	   if (vec[i][j] >= 0){
	     cvec[i][j] = counter;
	     counter++;
	   }
	   else cvec[i][j]=-1;
	 }
       }
       return cvec;
     };

     inline vector<vector<int>> reverseVector(vector<vector<int>>& vec)
     {
       vector<vector<int>> cvec;
       int n = cvec.size();
       cvec.resize(n);
       for (uint i=0;i<cvec.size();i++){
	 int m = cvec[i].size();
	 cvec[n-i].resize(m);
	 for (uint j=0;j<cvec[i].size();i++)	   
	   cvec[n-(i+1)][m-(j+1)] = vec[i][j];
       }
       return cvec;
     }
       
     enum genericFullJones {GPP, GPQ, GQP, GQQ, JUSTWRONGVBPOL};
     enum genericTwoJones {PPG, QQG, JUSTWRONGJONES};
     enum genericMueller{PP,     PP2Q,   P2QP,   P2QP2Q,
			  PQ2P,   PQ,     P2QQ2P, P2QQ,
			  Q2PP,   Q2PP2Q, QP,     QP2Q,
			  Q2PQ2P, Q2PQ,   QQ2P,   QQ,
			  JUSTWRONGMUELLER};

     void fillMuellerIndices(bool fmAWP_p)
     {
       //
       // Make the (damn) mappings!  Phew.
       //
       vector<int> el;
       el.resize(vbPol_p.size(),-1);

       if ((fmAWP_p) && (vbPol_p.size()==4)){

	   el[0]=PP;     el[1]=PP2Q;   el[2]=P2QP;    el[3]=P2QP2Q;  muellerIndex_p[GPP] = el;
	   el[0]=PQ2P;   el[1]=PQ;     el[2]=P2QQ2P;  el[3]=P2QQ;    muellerIndex_p[GPQ] = el;
	   el[0]=Q2PP;   el[1]=Q2PP2Q; el[2]=QP;      el[3]=QP2Q;    muellerIndex_p[GQP] = el;
	   el[0]=Q2PQ2P; el[1]=Q2PQ;   el[2]=QQ2P;    el[3]=QQ;      muellerIndex_p[GQQ] = el;

	   el[0]=QQ;     el[1]=QQ2P;   el[2]=Q2PQ;   el[3]=Q2PQ2P;   conjMuellerIndex_p[GPP]=el;
	   el[0]=QP2Q;   el[1]=QP;     el[2]=Q2PP2Q; el[3]=Q2PP;     conjMuellerIndex_p[GPQ]=el;
	   el[0]=P2QQ;   el[1]=P2QQ2P; el[2]=PQ;     el[3]=PQ2P;     conjMuellerIndex_p[GQP]=el;
	   el[0]=P2QP2Q; el[1]=P2QP;   el[2]=PP2Q;   el[3]=PP;       conjMuellerIndex_p[GQQ]=el;

	   gridMuellerIndex_p = fillVectCounter(muellerIndex_p);
	   
	 }
       if ((fmAWP_p) && (hybrid_p)&&(vbPol_p.size()==4)){
	   // The rule here is simple. No second order terms. They are not experimentally well defined

	 el[0]=PP;     el[1]=PP2Q;   el[2]=P2QP;    el[3]=-1;      muellerIndex_p[GPP] = el; 
	 el[0]=PQ2P;   el[1]=PQ;     el[2]=-1;      el[3]=P2QQ;    muellerIndex_p[GPQ] = el;
	 el[0]=Q2PP;   el[1]=-1;     el[2]=QP;      el[3]=QP2Q;    muellerIndex_p[GQP] = el;
	 el[0]=-1;     el[1]=Q2PQ;   el[2]=QQ2P;    el[3]=QQ;      muellerIndex_p[GQQ] = el;

	 el[0]=QQ;     el[1]=QQ2P;   el[2]=Q2PQ;   el[3]=-1;       conjMuellerIndex_p[GPP]=el;
	 el[0]=QP2Q;   el[1]=QP;     el[2]=-1;     el[3]=Q2PP;     conjMuellerIndex_p[GPQ]=el;
	 el[0]=P2QQ;   el[1]=-1;     el[2]=PQ;     el[3]=PQ2P;     conjMuellerIndex_p[GQP]=el;
	 el[0]=-1;     el[1]=P2QP;   el[2]=PP2Q;   el[3]=PP;       conjMuellerIndex_p[GQQ]=el;

	 }
       else if (vbPol_p.size()==2){

	 el[0]=PP; el[1]=-1;  muellerIndex_p[PPG] = el; //visPolIndex_p[PPG] = vbPol_p[PP];
	 el[0]=-1; el[1]=QQ;  muellerIndex_p[QQG] = el;

	 el[0]=QQ; el[1]=-1;   conjMuellerIndex_p[PPG]=el;
	 el[0]=-1; el[1]=PP;   conjMuellerIndex_p[QQG]=el;

       }
     
     }

     vector<int> vbPol_p;
     bool fmAWP_p=false, hybrid_p=false;
     vector<int>  visPolIndex_p, gridVisPolIndex_p;
     vector<vector<int>> muellerIndex_p, conjMuellerIndex_p, gridMuellerIndex_p, gridConjMuellerIndex_p;
   };
 };
};
#endif
