// -*- C++ -*-
//# AWVisResampler.cc: Implementation of the AWVisResampler class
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

#include <synthesis/TransformMachines/SynthesisError.h>
#include <synthesis/TransformMachines2/AWVisResamplerHPG.h>
#include <synthesis/TransformMachines2/Utils.h>
#include <synthesis/TransformMachines/SynthesisMath.h>
#include <coordinates/Coordinates/SpectralCoordinate.h>
#include <coordinates/Coordinates/CoordinateSystem.h>
#include <casa/OS/Timer.h>
#include <fstream>
#include <iostream>
#include <typeinfo>
#include <iomanip>
#include <synthesis/TransformMachines2/FortranizedLoops.h>
//#include <synthesis/TransformMachines2/hpg.hpp>
#include <hpg.hpp>

#ifdef _OPENMP
#include <omp.h>
#endif
//#include <casa/BasicMath/Functors.h>
using namespace casacore;
using namespace hpg;
namespace casa{
  using namespace refim;


  template
  void AWVisResamplerHPG::DataToGridImpl_p(Array<DComplex>& grid, VBStore& vbs, 
  					Matrix<Double>& sumwt,const Bool& dopsf,
  					Bool useConjFreqCF); // __restrict__;
  template
  void AWVisResamplerHPG::DataToGridImpl_p(Array<Complex>& grid, VBStore& vbs, 
					Matrix<Double>& sumwt,const Bool& dopsf,
					Bool useConjFreqCF); // __restrict__;

  // Moved the accumulateFromGrid() method to file to play with
  // multi-threading it to not clutter this file.  Both versions
  // (threaded and non-threaded) are in this file.
#include "accumulateFromGrid.cc"

  void AWVisResamplerHPG::initGridder(const uInt& NProcs,
				      const std::array<unsigned, 4>& grid_size,
				      const std::array<float, 2>& grid_scale)
    {
      LogIO log_l(LogOrigin("AWVRHPG", "initGridder[R&D]"));

      log_l << "HPG::initGridder()"  << LogIO::POST;
      log_l << "grid_size: " << grid_size[0] << " " << grid_size[1] << " "  << grid_size[2] << " "  << grid_size[3] << " " << LogIO::POST;
      hpg::initialize();
      hpgGridder_p = new hpg::Gridder(hpg::Device::Cuda, 1, grid_size, grid_scale);
    };
  
  void AWVisResamplerHPG::fillHPGData(const Complex& visValue, const Float& imWeights,
				      const Double& freq, const Double& dphase,
				      const std::array<hpg::vis_uvw_fp, 3>& uvw,
				      const uInt index)
  {
    // vis.resize(); //From vbs
    // grid_cubes.resize(); cf_cubes.resize(); // Built here.
    // weights.resize();//From vbs
    // frequencies.resize();//From vbs
    // phases.resize();//From dphase_p
    // visUVW.resize(); //From vbs

    vis[index] = visValue;
    weights[index]=imWeights;
    frequencies[index]=freq;
    hpgPhases[index]=dphase;
    visUVW[index]=uvw;
    grid_cubes[index] = 0;
    cf_cubes[index] = index%2;
  }
  //
  //-----------------------------------------------------------------------------------
  // Template implementation for DataToGrid
  //
  template <class T>
  void AWVisResamplerHPG::DataToGridImpl_p(Array<T>& grid,  VBStore& vbs, 
					Matrix<Double>& sumwt,const Bool& dopsf,
					Bool /*useConjFreqCF*/)
  {
    Int nDataChan, nDataPol, nGridPol, nGridChan, nx, ny, nw;//, nCFFreq;
    Int targetIMChan, targetIMPol, rbeg, rend;//, PolnPlane, ConjPlane;
    Int startChan, endChan;
    

    Vector<Float> sampling(2),scaledSampling(2);
    Vector<Int> support(2),loc(3), iloc(4),scaledSupport(2);
    Vector<Double> pos(3), off(3);
    Vector<Int> igrdpos(4);

    Complex phasor, nvalue /*, wt */;
    Complex norm;
    Vector<Int> cfShape;
    // cfShape=(*vb2CFBMap_p)[0]->getStorage()(0,0,0)->getStorage()->shape().asVector();

    Vector<Int> convOrigin;// = (cfShape)/2;
    Double cfRefFreq;
    //    Double cfScale=1.0;

    //timer_p.mark();
    rbeg = 0;       rend = vbs.nRow_p;
    rbeg = vbs.beginRow_p;
    rend = vbs.endRow_p;
    
    nx = grid.shape()[0]; ny = grid.shape()[1]; 
    nGridPol = grid.shape()[2]; nGridChan = grid.shape()[3];

    // const std::array<unsigned, 4> grid_size{(uInt)nx, (uInt)ny, (uInt)nGridPol, (uInt)nGridChan};
    // const std::array<unsigned, 4> cf_size{31, 21, 2, 3};
    // const std::array<float, 2> grid_scale{0.1, -0.1};
    // auto st0 = hpg::Gridder(hpg::Device::Cuda, 2, grid_size, grid_scale);


    nDataPol  = vbs.flagCube_p.shape()[0];
    nDataChan = vbs.flagCube_p.shape()[1];

    Bool Dummy, gDummy, 
      accumCFs=((vbs.uvw_p.nelements() == 0) && dopsf);

    T* __restrict__ gridStore = grid.getStorage(gDummy);
      
    Double *freq=vbs.freq_p.getStorage(Dummy);

    cacheAxisIncrements(grid.shape().asVector(), gridInc_p);

    Bool * __restrict__ flagCube_ptr=vbs.flagCube_p.getStorage(Dummy);
    Bool * __restrict__ rowFlag_ptr = vbs.rowFlag_p.getStorage(Dummy);;
    Float * __restrict__ imgWts_ptr = vbs.imagingWeight_p.getStorage(Dummy);
    Complex * __restrict__ visCube_ptr = vbs.visCube_p.getStorage(Dummy);

    Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
    Double fIncr, wIncr;
    CountedPtr<CFBuffer> cfb = (*vb2CFBMap_p)[0];
    bool finitePointingOffsets=cfb->finitePointingOffsets();


    cfb->getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);
    //    runTimeG1_p += timer_p.real();

    nw = wVals.nelements();
    iloc = 0;

    // timer.mark();
    IPosition shp=vbs.flagCube_p.shape();
    Cube<Bool> allPolNChanDone_l(shp(0),shp(1),1);
   if (accumCFs)
     {
       for (Int ipol=0;ipol<nDataPol;ipol++)
         {
           if (polMap_p(ipol) < 0)
             {
               for (Int ichan=0;ichan<nDataChan;ichan++)
                 //for (Int irow=rbeg;irow<rend;irow++)
                   allPolNChanDone_l(ipol,ichan,0)=true;
             }
         }

	startChan = vbs.startChan_p;
	endChan = vbs.endChan_p;
     }
    else 
      {
	startChan = 0;
	endChan = nDataChan;
      }

   Int vbSpw = (vbs.vb_p)->spectralWindows()(0);
   Double vbPA = vbs.paQuant_p.getValue("rad");
   //Int vbFieldID = -1;//((const Int)((vbs.vb_p)->fieldId()(0)));
   
   uInt nVisPol=0, nRows=rend-rbeg, nVisChan=endChan - startChan;
   //   cerr << polMap_p << " " << grid.shape() << endl;
   for(Int ipol=0; ipol< nDataPol; ipol++)
     {
       //       if((!(*(flagCube_ptr + ipol + ichan*nDataPol + irow*nDataPol*nDataChan))))
	 {
	   targetIMPol=polMap_p(ipol);
	   if ((targetIMPol>=0) && (targetIMPol<nGridPol)) 
	     nVisPol++;
	 }
     }
   //
   // HPG related data members
   //
   uInt hpgNRows=nRows*nVisPol*nVisChan;
   //   cerr << "HPG size: " << nRows << " " << nVisPol << " " << nVisChan << " " << hpgNRows << endl;
   vis.resize(hpgNRows); grid_cubes.resize(hpgNRows), cf_cubes.resize(hpgNRows);
   weights.resize(hpgNRows); frequencies.resize(hpgNRows); hpgPhases.resize(hpgNRows);
   visUVW.resize(hpgNRows);

   //   cerr << "ChanMap: " << chanMap_p << " " << nGridChan << endl;

   hpgNRows=0;

   for(Int irow=rbeg; irow< rend; irow++){   
      //      if ((vbs.uvw_p.nelements() == 0)) 
      //if (accumCFs) if (allTrue(allPolNChanDone_l)) break;
      
      if(!(*(rowFlag_ptr+irow)))
	{   
	  //	  setFieldPhaseGrad(vb2CFBMap_p->phaseGradCalculator_p->getFieldPointingGrad());
	  setFieldPhaseGrad((vb2CFBMap_p->vectorPhaseGradCalculator_p[vb2CFBMap_p->vbRow2BLMap_p[irow]])->field_phaseGrad_p);
	  //setFieldPhaseGrad(vb2CFBMap_p->getCFPhaseGrad(irow));
	  cfb = (*vb2CFBMap_p)[irow];
	  for(Int ichan=startChan; ichan< endChan; ichan++)
	    {
	      if (*(imgWts_ptr + ichan+irow*nDataChan)!=0.0) 
		{  
		  targetIMChan=chanMap_p[ichan];

		  if((targetIMChan>=0) && (targetIMChan<nGridChan)) 
		    {
		      //timer_p.mark();
		      Double dataWVal = vbs.vb_p->uvw()(2,irow);
		      Int wndx = cfb->nearestWNdx(abs(dataWVal)*freq[ichan]/C::c);
		      // Double conjFreq=sqrt(2*conjRefFreq*conjRefFreq - freq[ichan]*freq[ichan]);
		      // Int fndx = cfb.nearestFreqNdx(freq[ichan]),
		      // 	conjFNdx =cfb.nearestFreqNdx(conjFreq);

		      // Int fndx=cfb.nearestFreqNdx(vbSpw,ichan), conjFNdx=cfb.nearestFreqNdx(vbSpw,ichan,true);
		      // Int cfFreqNdx;
		      // if (vbs.conjBeams_p) cfFreqNdx = cfb.nearestFreqNdx(vbSpw,ichan,true);// Get the conj. freq. index
		      // else  cfFreqNdx = cfb.nearestFreqNdx(vbSpw,ichan);
		      Int cfFreqNdx = cfb->nearestFreqNdx(vbSpw,ichan,vbs.conjBeams_p);

		      //runTimeG3_p += timer_p.real();
		      
		      Float s;
		      //
		      //------------------------------------------------------------------------------
		      //
		      // Using the int-index version for Freq, W and Muellerelements
		      //	      cfb.getParams(cfRefFreq, s, support(0), support(1),0,wndx,0);
		      //
		      //------------------------------------------------------------------------------
		      //
		      // if (vbs.conjBeams_p)
		      // 	{
		      // 	  timer_p.mark();
		      // 	  cfb.getParams(cfRefFreq, s, support(0), support(1),conjFNdx,wndx,0);
		      // 	  runTimeG4_p += timer_p.real();
		      // 	}
		      // else
		      // 	cfb.getParams(cfRefFreq, s, support(0), support(1),fndx,wndx,0);

		      //timer_p.mark();
		      cfb->getParams(cfRefFreq, s, support(0), support(1),cfFreqNdx,wndx,0);
		      //runTimeG4_p += timer_p.real();

		      sampling(0) = sampling(1) = SynthesisUtils::nint(s);
		      // sampling[0] = SynthesisUtils::nint(sampling[0]*cfScale);
		      // sampling[1] = SynthesisUtils::nint(sampling[1]*cfScale);
		      // support[0]  = SynthesisUtils::nint(support[0]/cfScale);
		      // support[1]  = SynthesisUtils::nint(support[1]/cfScale);

		      if (cfArray.oversampling()==0)
			{
			  LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","DataToGridImpl_p"));
			  uInt nChan=1;
			  log_l << "Setting cfArray size: " << support(0) << " " << nVisPol << " " << nChan << " " << sampling(0) << LogIO::POST;

			  cfArray.setSize((unsigned)support(0), (unsigned)support(1), (unsigned)nVisPol, nChan,//(unsigned)nDataChan,
					  (unsigned)sampling(0));
			}
		      //timer_p.mark();
		      sgrid(pos,loc,off, phasor, irow, vbs.uvw_p, dphase_p[irow], freq[ichan], 
			    uvwScale_p, offset_p, sampling);
		      //runTimeG5_p += timer_p.real();
		      
		      //  if (onGrid(nx, ny, nw, loc, support)) 
			{
			  // Loop over all image-plane polarization planes.
			  for(Int ipol=0; ipol< nDataPol; ipol++) 
			    { 
			      if((!(*(flagCube_ptr + ipol + ichan*nDataPol + irow*nDataPol*nDataChan))))
				{  
				  targetIMPol=polMap_p(ipol);
				  if ((targetIMPol>=0) && (targetIMPol<nGridPol)) 
				    {
				      igrdpos[2]=targetIMPol; igrdpos[3]=targetIMChan;
				      
				      if(accumCFs)     allPolNChanDone_l(ipol,ichan,0)=true;
				      
				      norm = 0.0;
				      // Loop over all relevant elements of the Mueller matrix for the polarization
				      // ipol.
				      Vector<int> conjMRow = conjMNdx[ipol];
				      //for (uInt mCols=0;mCols<conjMNdx[ipol].nelements(); mCols++)

				      // ipol determines the targetIMPol.  Each targetIMPol gets a row of CFs (mRow).
				      // visVecElements is gridded using the convFuncV and added to the target grid.

				      for (uInt mCols=0;mCols<conjMRow.nelements(); mCols++) 
					{
					  int visVecElement=mCols, muellerElement;

					  Complex* convFuncV=NULL;
					  //timer_p.mark();
					  try
					    {
					      convFuncV=getConvFunc_p(vbPA,
								      cfShape, support,muellerElement,
								      cfb, dataWVal, cfFreqNdx,
								      wndx, mNdx, conjMNdx, ipol,  mCols);
					      if (hpgCFInit==0)
						{
						  cerr << "Loading CF..." << ipol<< " " << targetIMPol << " " <<  mNdx[ipol][mCols] << " " << targetIMChan << " " << cfShape << endl;
						  //						  cfArray.setValues(convFuncV, ipol, ichan);
						  //cfArray.setValues(convFuncV, mNdx[ipol][mCols], targetIMChan);
						}
					      else if (hpgCFInit==1)
						{
						  cerr << "Sending CFs...";
						  std::unique_ptr<Error> err=
						    hpgGridder_p->set_convolution_function(hpg::Device::Serial, cfArray);
						  if (err) cerr << "1" << endl; else cerr << "0" << endl;
						  hpgCFInit=2;
						}
					    }
					  catch (SynthesisFTMachineError& x)
					    {
					      LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","DataToGridImpl_p"));
					      log_l << x.getMesg() << LogIO::EXCEPTION;
					    }
					  if ((ipol == 3) && (hpgCFInit==0))
					    hpgCFInit=1;
					  // Extract the vis. vector element corresponding to the mCols column of the conjMRow row of the Mueller matrix.

					  visVecElement=(int)(muellerElement%nDataPol);
					  // If the vis. vector element is flagged, don't grid it.
					  if(((*(flagCube_ptr + visVecElement + ichan*nDataPol + irow*nDataPol*nDataChan)))) break;

					  //cerr << "G: " << mCols << "-->" << visVecElement << "-->" << ipol << " " << polMap_p[ipol] << endl;

					  if(dopsf) nvalue=Complex(*(imgWts_ptr + ichan + irow*nDataChan));
					  else      nvalue=Complex(*(imgWts_ptr+ichan+irow*nDataChan))*
					   	      (*(visCube_ptr+visVecElement+ichan*nDataPol+irow*nDataChan*nDataPol)*phasor);

			
					  // std::array<hpg::vis_uvw_fp, 3> hpgUVW;
					  // hpgUVW[0]=vbs.vb_p->uvw()(0,irow);
					  // hpgUVW[1]=vbs.vb_p->uvw()(1,irow);
					  // hpgUVW[2]=vbs.vb_p->uvw()(2,irow);
					  
					  // //cerr << irow << " " << ichan << " " << ipol << endl;
					  // fillHPGData(nvalue, *(imgWts_ptr + ichan + irow*nDataChan),
					  // 	      freq[ichan], dphase_p[irow], hpgUVW, hpgNRows++);


					  if (!onGrid(nx, ny, nw, loc, support)) break;
					  //runTimeG6_p += timer_p.real();
					  
					  
					  convOrigin=cfShape/2;
					  //Bool psfOnly=((dopsf==true) && (accumCFs==false));
					  // if (finitePointingOffsets )
					  //   cachePhaseGrad_p(pointingOffset, cfShape, convOrigin, cfRefFreq, vbs.imRefFreq(),
					  // 		     vbSpw, vbFieldID);

					  
					  cacheAxisIncrements(cfShape, cfInc_p);
					  
					  // accumulateOnGrid() is a local C++ method with the inner loops.  The include
					  // file (FortanizedLoopsToGrid.cc) has the interface code to call the inner 
					  // loops re-written in FORTRAN (in synthesis/fortran/faccumulateOnGrid.f)

					  //timer_p.mark();
					  // norm += accumulateOnGrid(grid,convFuncV,nvalue,dataWVal,
					  // 			   support,sampling,
					  // 			   off, convOrigin, cfShape, loc, igrdpos,
					  // 			   sinDPA, cosDPA,finitePointingOffsets,psfOnly);
// #include <synthesis/TransformMachines2/accumulateToGrid.inc>
// //#include <synthesis/TransformMachines2/FortranizedLoopsToGrid.cc>
// //clLoopsToGrid();
// //runTimeG7_p += timer_p.real();
					}
				      sumwt(targetIMPol,targetIMChan) += vbs.imagingWeight_p(ichan, irow)*abs(norm);
				      //		      *(sumWt_ptr+apol+achan*nGridChan)+= *(imgWts_ptr+ichan+irow*nDataChan);
				    }
				}
			    } // End poln-loop
			}
		    }
		}
	    } // End chan-loop
	}
    } // End row-loop
    // exit(0);
   //runTimeG_p = timer_p.real() + runTimeG1_p + runTimeG2_p + runTimeG3_p + runTimeG4_p + runTimeG5_p + runTimeG6_p + runTimeG7_p;
   //   cerr << "HPG filled: " << nRows << " " << nVisPol << " " << nVisChan << " " << hpgNRows << endl;
   cerr << "Done VB..." << endl;
   //   hpgCFInit=0;
   T *tt=(T *)gridStore;
   grid.putStorage(tt,gDummy);
  }
  //
  //-----------------------------------------------------------------------------------
  // Re-sample VisBuffer to a regular grid (griddedData) (a.k.a. de-gridding)
  //
  void AWVisResamplerHPG::GridToData(VBStore& vbs, const Array<Complex>& grid)
  {
    Int nDataChan, nDataPol, nGridPol, nGridChan, nx, ny,nw;//, nCFFreq;
    Int achan, apol, rbeg, rend;//, PolnPlane, ConjPlane;
    Vector<Float> sampling(2);//scaledSampling(2);
    Vector<Int> support(2),loc(3), iloc(4);
    Vector<Double> pos(3), off(3);
    
    IPosition grdpos(4);
    
    Vector<Complex> norm(4,0.0);
    Complex phasor, nvalue;
    CountedPtr<CFBuffer> cfb=(*vb2CFBMap_p)[0];
    Vector<Int> cfShape=cfb->getStorage()(0,0,0)->getStorage()->shape().asVector();
    Bool finitePointingOffset=cfb->finitePointingOffsets();
    
    //    Vector<Int> convOrigin = (cfShape-1)/2;
    Vector<Int> convOrigin = (cfShape)/2;
    Double cfRefFreq;//cfScale=1.0
    
    rbeg=0;
    rend=vbs.nRow_p;
    rbeg = vbs.beginRow_p;
    rend = vbs.endRow_p;
    nx       = grid.shape()[0]; ny        = grid.shape()[1];
    nGridPol = grid.shape()[2]; nGridChan = grid.shape()[3];
    
    nDataPol  = vbs.flagCube_p.shape()[0];
    nDataChan = vbs.flagCube_p.shape()[1];
    
    //
    // The following code reduces most array accesses to the simplest
    // possible to improve performance.  However this made no
    // difference in the run-time performance compared to Vector,
    // Matrix and Cube indexing.
    //
    Bool Dummy;
    const Complex* __restrict__ gridStore = grid.getStorage(Dummy);
    (void)gridStore;
    Vector<Int> igrdpos(4);
    Double *freq=vbs.freq_p.getStorage(Dummy);
    Bool *rowFlag=vbs.rowFlag_p.getStorage(Dummy);
    
    Matrix<Double>& uvw=vbs.uvw_p;
    Cube<Complex>&  visCube=vbs.visCube_p;
    Cube<Bool>&     flagCube=vbs.flagCube_p;
    
    Vector<Int> gridInc, cfInc;
    
    cacheAxisIncrements(grid.shape().asVector(), gridInc_p);
    //cacheAxisIncrements(cfShape, cfInc_p);
    // Initialize the co-ordinates used for reading the CF values The
    // CFs are 4D arrays, with the last two axis degenerate (of length
    // 1).  The last two axis were formerly the W-, and
    // Polarization-axis.
    iloc = 0;
    Int vbSpw = (vbs.vb_p)->spectralWindows()(0);
    Double vbPA = vbs.paQuant_p.getValue("rad");
    //    Int vbFieldID = -1;//((const Int)((vbs.vb_p)->fieldId()(0)));

    Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
    Double fIncr, wIncr;
    cfb->getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);
    nw = wVals.nelements();
    //	nCFFreq = fVals.nelements()-1;

    for(Int irow=rbeg; irow<rend; irow++) {
      if(!rowFlag[irow]) {
	//setFieldPhaseGrad(vb2CFBMap_p->phaseGradCalculator_p->getFieldPointingGrad());
	// setFieldPhaseGrad(vb2CFBMap_p->getCFPhaseGrad(irow));
	setFieldPhaseGrad((vb2CFBMap_p->vectorPhaseGradCalculator_p[vb2CFBMap_p->vbRow2BLMap_p[irow]])->field_phaseGrad_p);
	cfb = (*vb2CFBMap_p)[irow];
	
	for (Int ichan=0; ichan < nDataChan; ichan++) {
	  achan=chanMap_p[ichan];
	  
	  if((achan>=0) && (achan<nGridChan)) {
	    Double dataWVal = (vbs.vb_p->uvw()(2,irow));
	    Int wndx = cfb->nearestWNdx(abs(dataWVal)*freq[ichan]/C::c);
	    Int fndx = cfb->nearestFreqNdx(vbSpw,ichan);
	    Float s;

	    cfb->getParams(cfRefFreq,s,support(0),support(1),fndx,wndx,0);
	    sampling(0) = sampling(1) = SynthesisUtils::nint(s);
	    
	    sgrid(pos,loc,off,phasor,irow,uvw,dphase_p[irow],freq[ichan],
		  uvwScale_p,offset_p,sampling);
	    
	    Bool isOnGrid;
	    //  if ((isOnGrid=onGrid(nx, ny, nw, loc, support)))
	    {
	      for(Int ipol=0; ipol < nDataPol; ipol++)
		{
		  if(!flagCube(ipol,ichan,irow))
		    { 
		      apol=polMap_p[ipol];
		  
		      if((apol>=0) && (apol<nGridPol))
			{
			  igrdpos[2]=apol; igrdpos[3]=achan;
			  nvalue=0.0;      norm(ipol)=0.0;
		    
		    // With VBRow2CFMap in use, CF for each pol. plane is a separate 2D Array.  
			  for (uInt mCol=0; mCol<conjMNdx[ipol].nelements(); mCol++)
			    {
			      //
			      int visGridElement, muellerElement;
			      // Get the pointer to the storage for the CF
			      // indexed by the Freq, W-term and Mueller
			      // Element.
			      //
			      Complex*  convFuncV=NULL;
			      try
				{
				  convFuncV = getConvFunc_p(vbPA,cfShape, support, muellerElement,
							    cfb, dataWVal, fndx, wndx, conjMNdx,mNdx,
							    ipol, mCol);
				}
			      catch (SynthesisFTMachineError& x)
				{
				  LogIO log_l(LogOrigin("AWVisResampler[R&D]","GridToData"));
				  log_l << x.getMesg() << LogIO::EXCEPTION;
				}
			      // Set the polarization plane of the gridded data to use for predicting with the CF from mCols column
			      visGridElement=(int)(muellerElement%nDataPol);
			      igrdpos[2]=polMap_p[visGridElement];
			      //
			      // Compute the incrmenets and center pixel for the current CF
			      //
			      if ((isOnGrid=onGrid(nx, ny, nw, loc, support))==false) break;
			      cacheAxisIncrements(cfShape, cfInc_p);
			      convOrigin = (cfShape)/2;
			      // if (finitePointingOffset)
			      // 	cachePhaseGrad_p(pointingOffset, cfShape, convOrigin, cfRefFreq, vbs.imRefFreq(),
			      // 			 vbSpw, vbFieldID);

			      // accumulateFromGrid() is a local C++ method with the inner loops.  The include
			      // file (FortanizedLoopsFromGrid.cc) has the interface code to call the inner 
			      // loops re-written in FORTRAN (in synthesis/fortran/faccumulateOnGrid.f)
// Timer timer;
			      // accumulateFromGrid(nvalue, norm[ipol], gridStore, igrdpos, convFuncV, dataWVal,
			      // 		   support, sampling, off, convOrigin,
			      // 			 cfShape, loc, phasor, dummy, dummy,
			      // 		   finitePointingOffset, cached_phaseGrad_p);
#include <synthesis/TransformMachines2/accumulateFromGrid.inc>
//#include <synthesis/TransformMachines2/FortranizedLoopsFromGrid.cc>

// runTimeDG_p += timer.real();

			    }
			  if (norm[ipol] != Complex(0.0)) visCube(ipol,ichan,irow)=nvalue/norm[ipol]; // Goes with FortranizedLoopsFromGrid.cc
			}
		    }
		}
	    }
	  }
	}
      }
    } // End row-loop
  }
  //
  //-----------------------------------------------------------------------------------
  //
using namespace casacore;
};// end namespace casa
