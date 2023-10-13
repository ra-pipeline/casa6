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
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <synthesis/TransformMachines2/Utils.h>
using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN
 namespace refim{
   class PolarizationMapper
   {
   public:
     /* PolarizationMapper(); */

     PolarizationMapper(vector<int> vbpol={0})
     {
       int n = vbPol_p.size();
       vbPol_p = vbpol;
       fmAWP_p = false;
       visPolIndex_p.resize(n,-1);
       gridVisPolIndex_p.resize(n,-1);
       initialize2Val(muellerIndex_p, -1, n, n);
       initialize2Val(conjMuellerIndex_p, -1, n, n);
       initialize2Val(gridMuellerIndex_p, -1, n, n);
       initialize2Val(gridConjMuellerIndex_p, -1, n, n);
       cerr <<"Constructor with fmAWP" <<endl;
       fillMuellerIndices(vbPol_p);
     };
     
     ~PolarizationMapper() 
     {
       LogIO log_l(LogOrigin("PolarizationMapper", "~PolarizationMapper[R&D]"));

       /* log_l << "Total extra cost of heterogeneous array pointing correction = " << totalCost_p << "sec.  Total VBs processed =  " << totalVB_p <<  */
       /* 	 ". The pointingoffsetsigdev used was = "<< sigmaDev <<LogIO::POST; */
       
     };
     

    PolarizationMapper& operator=(const PolarizationMapper& other)
    {
      if(this!=&other) 
	{
	  visPolIndex_p = other.visPolIndex_p ;
	  gridVisPolIndex_p = other.gridVisPolIndex_p;
	  muellerIndex_p = other.muellerIndex_p;
	  for(uInt i=0;i<muellerIndex_p.size();i++) muellerIndex_p[i] = other.muellerIndex_p[i];
	  conjMuellerIndex_p = other.conjMuellerIndex_p;
	  for(uInt i=0;i<conjMuellerIndex_p.size();i++) conjMuellerIndex_p[i] = other.conjMuellerIndex_p[i];
	  gridMuellerIndex_p = other.gridMuellerIndex_p;
	  for(uInt i=0;i<gridMuellerIndex_p.size();i++) gridMuellerIndex_p[i] = other.gridMuellerIndex_p[i];
	  gridConjMuellerIndex_p = other.gridConjMuellerIndex_p;
	  for(uInt i=0;i<gridConjMuellerIndex_p.size();i++) gridConjMuellerIndex_p[i] = other.gridConjMuellerIndex_p[i];
	  fmAWP_p = other.fmAWP_p;
	  vbPol_p = other.vbPol_p;
	};
      return *this;
    };

     inline int countElements(vector<vector<int>>& vec) 
     {
       int counter=0;
       for (uint i=0;i<vec.size();i++)
	 for (uint j=0;j<vec[i].size();j++)
	   if (vec[i][j] >= 0) counter++;
       return counter;
     }

     inline void initialize2Val(vector<vector<int>>& vec, int val, int m, int n) 
     {
       vec.resize(m);
       for (int i=0;i<m;i++){
	 vec[i].resize(n);
	 for (int j=0;j<n;j++)
	   vec[i][j] = val ;
       }
     }


     inline vector<vector<int>> fillVectCounter(vector<vector<int>>& vec, bool conj=false) 
     {
       vector<vector<int>> cvec ;
       cvec.resize(vec.size());
       int counter=0;
       for (uint i=0;i<vec.size();i++){
	 cvec[i].resize(vec[i].size());
	 for (uint j=0;j<vec[i].size();j++){
	   if (vec[i][j] >= 0) {
	     cvec[i][j] = counter;
	     counter++;
	   }
	   else cvec[i][j]=-1;
	 }
       }
       if (conj) return reverseVector(cvec);
       else return cvec;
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

     inline void fillVectorRow(vector<vector<int>>&vec, vector<int> rowvec, int row)
     {
       uint n = vec[row].size();
      
       for (uint i=0;i<n;i++){
	 vec[row][i]=rowvec[i]; 
       }
     }

     inline void printVec2(vector<vector<int>> &vec)
     {
       /* cerr <<"Vector is of size : "<< vec.size() <<endl; */
       for (uint i=0; i<vec.size();++i){
	 /* cerr <<"Vector row :" <<i <<" is of size :" << vec[i].size() <<endl;; */
	 for (uint j=0; j<vec[i].size();++j){
	   cerr << vec[i][j] << "\t";
	 }
	 cerr<<endl;
       }
     }

       
     enum genericFullJones {GPP, GPQ, GQP, GQQ, JUSTWRONGVBPOL};
     enum genericTwoJones {PPG, QQG, JUSTWRONGJONES};
     enum genericMueller{PP,     PP2Q,   P2QP,   P2QP2Q,
			  PQ2P,   PQ,     P2QQ2P, P2QQ,
			  Q2PP,   Q2PP2Q, QP,     QP2Q,
			  Q2PQ2P, Q2PQ,   QQ2P,   QQ,
			  JUSTWRONGMUELLER};

     void fillMuellerIndices(vector<int> vbPol)
     {
       int n = vbPol.size();
       visPolIndex_p.resize(n,-1);
       gridVisPolIndex_p.resize(n,-1);

       /* cerr <<"PMAP:fillMuellerIndices : "<<vbPol[0] <<endl; */

       initialize2Val(muellerIndex_p, -1, n, n);
       initialize2Val(conjMuellerIndex_p, -1, n, n);
       initialize2Val(gridMuellerIndex_p, -1, n, n);
       initialize2Val(gridConjMuellerIndex_p, -1, n, n);
     
       vector<int> el;
       el.resize(vbPol.size(),-1);
       /* cerr << "PMAP:fillMuellerIndices : "<<fmAWP_p << " vbPol.size()" << vbPol.size() <<endl; */
       if ((fmAWP_p) && (vbPol.size()==4)){

	 el[0]=PP;     el[1]=PP2Q;   el[2]=P2QP;    el[3]=P2QP2Q;  fillVectorRow(muellerIndex_p, el, GPP); 
	 el[0]=PQ2P;   el[1]=PQ;     el[2]=P2QQ2P;  el[3]=P2QQ;    fillVectorRow(muellerIndex_p, el, GPQ); 
	 el[0]=Q2PP;   el[1]=Q2PP2Q; el[2]=QP;      el[3]=QP2Q;    fillVectorRow(muellerIndex_p, el, GQP); 
	 el[0]=Q2PQ2P; el[1]=Q2PQ;   el[2]=QQ2P;    el[3]=QQ;      fillVectorRow(muellerIndex_p, el, GQQ); 

	 el[0]=QQ;     el[1]=QQ2P;   el[2]=Q2PQ;   el[3]=Q2PQ2P;   fillVectorRow(conjMuellerIndex_p, el, GPP); 
	 el[0]=QP2Q;   el[1]=QP;     el[2]=Q2PP2Q; el[3]=Q2PP;     fillVectorRow(conjMuellerIndex_p, el, GPQ); 
	 el[0]=P2QQ;   el[1]=P2QQ2P; el[2]=PQ;     el[3]=PQ2P;     fillVectorRow(conjMuellerIndex_p, el, GQP); 
	 el[0]=P2QP2Q; el[1]=P2QP;   el[2]=PP2Q;   el[3]=PP;       fillVectorRow(conjMuellerIndex_p, el, GQQ); 

	 gridMuellerIndex_p = fillVectCounter(muellerIndex_p);
	 gridConjMuellerIndex_p = fillVectCounter(conjMuellerIndex_p, true);
	   
	 }
       if ((fmAWP_p) && (hybrid_p)&&(vbPol.size()==4)){
	   // The rule here is simple. No second order terms. They are not experimentally well defined

	 el[0]=PP;     el[1]=PP2Q;   el[2]=P2QP;    el[3]=-1;      fillVectorRow(muellerIndex_p, el, GPP); 
	 el[0]=PQ2P;   el[1]=PQ;     el[2]=-1;      el[3]=P2QQ;    fillVectorRow(muellerIndex_p, el, GPQ); 
	 el[0]=Q2PP;   el[1]=-1;     el[2]=QP;      el[3]=QP2Q;    fillVectorRow(muellerIndex_p, el, GQP); 
	 el[0]=-1;     el[1]=Q2PQ;   el[2]=QQ2P;    el[3]=QQ;      fillVectorRow(muellerIndex_p, el, GQQ); 

	 el[0]=QQ;     el[1]=QQ2P;   el[2]=Q2PQ;   el[3]=-1;       fillVectorRow(conjMuellerIndex_p, el, GPP); 
	 el[0]=QP2Q;   el[1]=QP;     el[2]=-1;     el[3]=Q2PP;     fillVectorRow(conjMuellerIndex_p, el, GPQ); 
	 el[0]=P2QQ;   el[1]=-1;     el[2]=PQ;     el[3]=PQ2P;     fillVectorRow(conjMuellerIndex_p, el, GQP); 
	 el[0]=-1;     el[1]=P2QP;   el[2]=PP2Q;   el[3]=PP;       fillVectorRow(conjMuellerIndex_p, el, GQQ); 

	 gridMuellerIndex_p = fillVectCounter(muellerIndex_p);
	 gridConjMuellerIndex_p = fillVectCounter(conjMuellerIndex_p, true);


	 }
       else if (vbPol.size()==2){
	 
	 /* cerr << "vbPol size is  : "<<vbPol.size() << " muellerIndex_p size : " << muellerIndex_p.size() << endl; */

	 el[0]=PP; el[1]=-1;  fillVectorRow(muellerIndex_p, el, PPG); 
	 el[0]=-1; el[1]=QQ;  fillVectorRow(muellerIndex_p, el, QQG); 

	 el[0]=QQ; el[1]=-1;  fillVectorRow(conjMuellerIndex_p, el, PPG); 
	 el[0]=-1; el[1]=PP;  fillVectorRow(conjMuellerIndex_p, el, QQG); 

	 gridMuellerIndex_p = fillVectCounter(muellerIndex_p);
	 gridConjMuellerIndex_p = fillVectCounter(conjMuellerIndex_p, true);


	 printVec2(muellerIndex_p);
	 printVec2(conjMuellerIndex_p);
	 printVec2(gridMuellerIndex_p);
	 printVec2(gridConjMuellerIndex_p);

       /* cerr << "muellerIndex_p : "<< muellerIndex_p[0][0] << " conjMuellerIndex_p : "<<conjMuellerIndex_p[0][0]<< "gridMuellerIndex_p : "<< gridMuellerIndex_p[0][0] << endl; */

       }
     


     }

     vector<int> vbPol_p;
     bool fmAWP_p=false, hybrid_p=false;
     vector<int>  visPolIndex_p, gridVisPolIndex_p;
     PMapType muellerIndex_p, conjMuellerIndex_p, gridMuellerIndex_p, gridConjMuellerIndex_p;
   };
 };
};
#endif
