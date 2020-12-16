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
#include <type_traits>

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
	  //hpgGridder_p = new hpg::Gridder(hpg::Device::Cuda, 1, grid_size, grid_scale);
	  //hpgGridder_p = new hpg::Gridder(hpg::Device::Serial, 1, grid_size, grid_scale);
#include "accumulateFromGrid.cc"

  void AWVisResamplerHPG::initGridder(const uInt& NProcs,
				      const std::array<unsigned, 4>& grid_size,
				      const std::array<float, 2>& grid_scale)
    {
      LogIO log_l(LogOrigin("AWVRHPG", "initGridder[R&D]"));

      //      log_l << "HPG::initGridder()"  << LogIO::POST;
      log_l << "grid_size: " << grid_size[0] << " " << grid_size[1] << " "  << grid_size[2] << " "  << grid_size[3] << " " << LogIO::POST;

      hpg::initialize();
      // int userHPGDevice = 0;
      // userHPGDevice = SynthesisUtils::getenv("HPG_DEVICE", userHPGDevice);

      if (hpgGridder_p==NULL)
	{
	  //hpg::rval_t<Gridder> g = Gridder::create(hpg::Device::Serial, 1, grid_size, grid_scale);

	  size_t max_visibilities_batch_size = 351*2*10000;
	  hpg::rval_t<Gridder> g = Gridder::create(hpg::Device::Cuda, NProcs, max_visibilities_batch_size, grid_size, grid_scale);
	  hpgGridder_p = new hpg::Gridder(hpg::get_value(std::move(g)));
	}
    };
  
  void AWVisResamplerHPG::fillHPGData(const Complex& visValue, const Float& imWeights,
				      const Double& freq, const Double& dphase,
				      const std::array<hpg::vis_uvw_fp, 3>& uvw,
                                      const uInt /* nDataPol*/,
				      const hpg::vis_cf_index_t index)
  {
    // vis.push_back(visValue);
    // weights.push_back(imWeights);
    // frequencies.push_back(freq);
    // hpgPhases.push_back(dphase);
    // visUVW.push_back(uvw);
    // grid_cubes.push_back(0);
    // cf_cubes.push_back(index%nDataPol);

    unsigned n=nVBS_p-1;
    // vbsList_p[n].vis[index]=visValue;
    // vbsList_p[n].weights[index]=imWeights;
    // vbsList_p[n].frequencies[index]=freq;
    // vbsList_p[n].hpgPhases[index]=dphase;
    // vbsList_p[n].visUVW[index]=uvw;
    // vbsList_p[n].grid_cubes[index]=0;
    // vbsList_p[n].cf_cubes[index]=index%nDataPol;

    vbsList_p[n].vis.push_back(visValue);
    vbsList_p[n].weights.push_back(imWeights);
    vbsList_p[n].frequencies.push_back(freq);
    vbsList_p[n].hpgPhases.push_back(dphase);
    vbsList_p[n].visUVW.push_back(uvw);
    vbsList_p[n].grid_cubes.push_back(0);
    vbsList_p[n].cf_indexes.push_back(index);
    //cerr << index.first << " " << index.second << endl;
}
  //
  //-----------------------------------------------------------------------------------
  void AWVisResamplerHPG::loadVB(const VisBuffer2* // vb2
				 , const unsigned& nVis)
  {
    nVBS_p++;
    //vbsList_p.resize(++nVBS_p,true);
    unsigned n=nVBS_p-1;
    vbsList_p[n].resize(nVis);
    cerr << "### " << n << " " << vbsList_p[n].vis.size() << endl;
  };
  //
  //-----------------------------------------------------------------------------------
  // 
  void AWVisResamplerHPG::loadCF(VBStore& vbs, Int& nGridPol, Int& nDataPol, Int& nDataChan)
  {
    Bool Dummy;
    Int irow=0,ichan=0, nW, wndx,cfFreqNdx;;
    Int vbSpw = (vbs.vb_p)->spectralWindows()(0);
    Vector<float> sampling(2);
    Vector<Int> support(2), cfShape;
    Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
    Double vbPA = vbs.paQuant_p.getValue("rad"),
      *freq=vbs.freq_p.getStorage(Dummy),
      cfRefFreq,dataWVal,fIncr, wIncr;
    Float s;
    CountedPtr<CFBuffer> cfb = (*vb2CFBMap_p)[irow];
    cfb->getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);

    nW = wVals.nelements();


    dataWVal = vbs.vb_p->uvw()(2,irow);
    wndx = cfb->nearestWNdx(abs(dataWVal)*freq[ichan]/C::c);
    cfFreqNdx = cfb->nearestFreqNdx(vbSpw,ichan,vbs.conjBeams_p);

    cfb->getParams(cfRefFreq, s, support(0), support(1),cfFreqNdx,wndx,0);
    sampling(0) = sampling(1) = SynthesisUtils::nint(s);

    if (cfArray.oversampling()==0)
      {
	LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","DataToGridImpl_p"));
	uInt nChan=1;
	log_l << "Setting cfArray size: " << support(0)
	      << " " << (nChan * nDataPol) << " " << sampling(0) << LogIO::POST;

	cfArray.setSize((unsigned)(nW),(unsigned)sampling(0));
	// cfArray.setSize((unsigned)support(0), (unsigned)support(1),
	//                 (unsigned)nVisPol, nChan * nDataPol,//(unsigned)nDataChan,
	// 		  (unsigned)sampling(0));
      }
		      
    for (Int iw=0;iw<nW;iw++)
      {
	wndx=iw;
	// Loop over all image-plane polarization planes.
	for(Int ipol=0; ipol< nDataPol; ipol++) 
	  { 
	    {  
	      Int targetIMPol=polMap_p(ipol);
	      if ((targetIMPol>=0) && (targetIMPol<nGridPol)) 
		{
		  Vector<int> conjMRow = conjMNdx[ipol];
		  // ipol determines the targetIMPol.  Each targetIMPol gets a row of CFs (mRow).
		  // visVecElements is gridded using the convFuncV and added to the target grid.
				  
		  for (uInt mCols=0;mCols<conjMRow.nelements(); mCols++) 
		    {
		      int visVecElement=mCols, muellerElement;
				      
		      Complex* convFuncV=NULL;
		      if (hpgCFInit==0)
			{
			  convFuncV=getConvFunc_p(vbPA,
						  cfShape, support,muellerElement,
						  cfb, dataWVal, cfFreqNdx,
						  wndx, mNdx, conjMNdx, ipol,  mCols);
			  visVecElement=(int)(muellerElement%nDataPol);
			  cerr << "(" << iw << "," << conjMNdx[ipol][mCols] <<") " ;
			  //CFIndex=mNdx[ipol][mCols]*nW+wndx;
			  // cerr << "Loading CF..."
			  //      << ipol<< " " << targetIMPol << " " << mCols << " " << nW 
			  //      << " " <<  mNdx[ipol][mCols]
			  //      << " " << (targetIMChan * nDataPol + visVecElement)
			  //      << " " << cfShape
			  //      << " " << CFIndex
			  //      << endl;
			  // //cfArray.setValues(convFuncV, mNdx[ipol][mCols], targetIMChan * nDataPol + visVecElement);

			  // cfArray.resize(CFIndex,cfShape(0), cfShape(1));
			  // cfArray.setValues(convFuncV, CFIndex,mNdx[ipol][mCols], 0); 
			  cfArray.resize(iw,cfShape(0), cfShape(1));
			  cfArray.setValues(convFuncV, iw,mNdx[ipol][mCols], 0); 
			}
		      //if ((ipol == 3) && (hpgCFInit==0))
		      if ((iw == nW-1) && (hpgCFInit==0))
			{
			  std::array<unsigned,4> extents=cfArray.extents(0);
			  cerr << "Sending CFs..."
			       << extents[0] << " " << extents[1] << " " << extents[2] << " " << extents[3];
			  std::unique_ptr<Error> err=
			    hpgGridder_p->set_convolution_function(hpg::Device::OpenMP, std::move(cfArray));
			  if (err!=nullptr)
			    {
			      cerr << "HPGError: " ;//<< err->message();
			      cerr << " " << static_cast<int>(err->type()) << endl;
			    }
			  hpgCFInit=2;
			  cerr << endl;
			}
		    }
		}
	    }
	  } // End poln-loop
      } //iw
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
    Int nDataChan, nDataPol, nGridPol, nGridChan, nx, ny, nW;//, nCFFreq;
    Int targetIMChan, targetIMPol, rbeg, rend;//, PolnPlane, ConjPlane;
    Int startChan, endChan;
    

    Vector<Float> sampling(2),scaledSampling(2);
    Vector<Int> support(2),loc(3), iloc(4),scaledSupport(2);
    Vector<Double> pos(3), off(3);
    Vector<Int> igrdpos(4);

    Complex phasor, nvalue /*, wt */;
    Complex norm;
    Vector<Int> cfShape;
    Vector<Int> convOrigin;// = (cfShape)/2;
    Double cfRefFreq;
    //    Double cfScale=1.0;

    if (nVBS_p < maxVBList_p)
      {
    rbeg = 0;       rend = vbs.nRow_p;
    rbeg = vbs.beginRow_p;
    rend = vbs.endRow_p;
    
    nx = grid.shape()[0]; ny = grid.shape()[1]; 
    nGridPol = grid.shape()[2]; nGridChan = grid.shape()[3];

    nDataPol  = vbs.flagCube_p.shape()[0];
    nDataChan = vbs.flagCube_p.shape()[1];

    Bool Dummy, accumCFs=((vbs.uvw_p.nelements() == 0) && dopsf);

    //    T* __restrict__ gridStore = grid.getStorage(gDummy);
      
    Double *freq=vbs.freq_p.getStorage(Dummy);

    //cacheAxisIncrements(grid.shape().asVector(), gridInc_p);

    Bool * __restrict__ flagCube_ptr=vbs.flagCube_p.getStorage(Dummy);
    Bool * __restrict__ rowFlag_ptr = vbs.rowFlag_p.getStorage(Dummy);;
    Float * __restrict__ imgWts_ptr = vbs.imagingWeight_p.getStorage(Dummy);
    Complex * __restrict__ visCube_ptr = vbs.visCube_p.getStorage(Dummy);

    Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
    Double fIncr, wIncr;
    CountedPtr<CFBuffer> cfb = (*vb2CFBMap_p)[0];
    //bool finitePointingOffsets=cfb->finitePointingOffsets();


    cfb->getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);
    //    runTimeG1_p += timer_p.real();

    nW = wVals.nelements();
    cerr << "Nw = " << nW << endl;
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
   loadVB(vbs.vb_p, hpgNRows);
   //cerr << "-------------------------------" << endl << "HPG size: " << nRows << " " << nVisPol << " " << nDataPol << " " << nVisChan << " " << hpgNRows << endl;
   // vis.reserve(hpgNRows); grid_cubes.reserve(hpgNRows), cf_cubes.reserve(hpgNRows);
   // weights.reserve(hpgNRows); frequencies.reserve(hpgNRows); hpgPhases.reserve(hpgNRows);
   // visUVW.reserve(hpgNRows);


   timer_p.mark();
   // vis.resize(hpgNRows); grid_cubes.resize(hpgNRows), cf_cubes.resize(hpgNRows);
   // weights.resize(hpgNRows); frequencies.resize(hpgNRows); hpgPhases.resize(hpgNRows);
   // visUVW.resize(hpgNRows);
     
   cerr << "ChanMap: " << chanMap_p << " " << nGridChan << endl << rbeg << " " << rend << endl;
   cerr << "SPW, NRows: " << vbSpw << " " << nRows << " " << grid.shape() << endl;
   unsigned CFIndex=0;
   Timer timer_l;
   hpgNRows=0;
   timer_l.mark();
   
   //   if (hpgCFInit == 0)
   for(Int irow=rbeg; irow< rend; irow++){   
     //      if(!(*(rowFlag_ptr+irow)))
	{   
	  if (hpgCFInit==0) cfb = (*vb2CFBMap_p)[irow];
	  for(Int ichan=startChan; ichan< endChan; ichan++)
	    {
	      if (*(imgWts_ptr + ichan+irow*nDataChan)!=0.0) 
		{  
		  targetIMChan=chanMap_p[ichan];

		  if((targetIMChan>=0) && (targetIMChan<nGridChan)) 
		    {
		      //timer_p.mark();
		      Double dataWVal;
		      Int wndx,cfFreqNdx;
		      Float s;
		      //if (hpgCFInit==0)
			{
			  dataWVal = vbs.vb_p->uvw()(2,irow);
			  wndx = cfb->nearestWNdx(abs(dataWVal)*freq[ichan]/C::c);
			  cfFreqNdx = cfb->nearestFreqNdx(vbSpw,ichan,vbs.conjBeams_p);
			}
		      //timer_p.mark();

		      //if (hpgCFInit==0)
			{
			cfb->getParams(cfRefFreq, s, support(0), support(1),cfFreqNdx,wndx,0);
			//runTimeG4_p += timer_p.real();

			sampling(0) = sampling(1) = SynthesisUtils::nint(s);
			}
		      if (cfArray.oversampling()==0)
			{
			  LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","DataToGridImpl_p"));
			  uInt nChan=1;
			  log_l << "Setting cfArray size: " << support(0) << " " << nVisPol
			        << " " << (nChan * nDataPol) << " " << sampling(0) << LogIO::POST;

			  cfArray.setSize((unsigned)(nW),(unsigned)sampling(0));
			  // cfArray.setSize((unsigned)support(0), (unsigned)support(1),
			  //                 (unsigned)nVisPol, nChan * nDataPol,//(unsigned)nDataChan,
			  // 		  (unsigned)sampling(0));
			}
		      //timer_p.mark();
		      sgrid(pos,loc,off, phasor, irow, vbs.uvw_p, dphase_p[irow], freq[ichan], 
			    uvwScale_p, offset_p, sampling);
		      //runTimeG5_p += timer_p.real();
		      
		      for (Int iw=0;iw<nW;iw++)
			{
			  wndx=iw;
		      // Loop over all image-plane polarization planes.
		      for(Int ipol=0; ipol< nDataPol; ipol++) 
			{ 
			  //			  if((!(*(flagCube_ptr + ipol + ichan*nDataPol + irow*nDataPol*nDataChan))))
			    {  
			      targetIMPol=polMap_p(ipol);
			      if ((targetIMPol>=0) && (targetIMPol<nGridPol)) 
				{
				  Vector<int> conjMRow = conjMNdx[ipol];
				  // ipol determines the targetIMPol.  Each targetIMPol gets a row of CFs (mRow).
				  // visVecElements is gridded using the convFuncV and added to the target grid.
				  
				  for (uInt mCols=0;mCols<conjMRow.nelements(); mCols++) 
				    {
				      int visVecElement=mCols, muellerElement;
				      
				      Complex* convFuncV=NULL;
				      //timer_p.mark();
				      if (hpgCFInit==0)
					{
					  convFuncV=getConvFunc_p(vbPA,
								  cfShape, support,muellerElement,
								  cfb, dataWVal, cfFreqNdx,
								  wndx, mNdx, conjMNdx, ipol,  mCols);
				          visVecElement=(int)(muellerElement%nDataPol);
					  cerr << "(" << iw << "," << conjMNdx[ipol][mCols] <<") " ;
					  //CFIndex=mNdx[ipol][mCols]*nW+wndx;
					  // cerr << "Loading CF..."
					  //      << ipol<< " " << targetIMPol << " " << mCols << " " << nW 
					  //      << " " <<  mNdx[ipol][mCols]
					  //      << " " << (targetIMChan * nDataPol + visVecElement)
					  //      << " " << cfShape
					  //      << " " << CFIndex
					  //      << endl;
					  // //cfArray.setValues(convFuncV, mNdx[ipol][mCols], targetIMChan * nDataPol + visVecElement);

					  // cfArray.resize(CFIndex,cfShape(0), cfShape(1));
					  // cfArray.setValues(convFuncV, CFIndex,mNdx[ipol][mCols], 0); 
					  cfArray.resize(iw,cfShape(0), cfShape(1));
					  cfArray.setValues(convFuncV, iw,mNdx[ipol][mCols], 0); 
					}
				      //if ((ipol == 3) && (hpgCFInit==0))
				      if ((iw == nW-1) && (hpgCFInit==0))
					{
					  std::array<unsigned,4> extents=cfArray.extents(0);
					  cerr << "Sending CFs..."
					       << extents[0] << " " << extents[1] << " " << extents[2] << " " << extents[3];
					  std::unique_ptr<Error> err=
					    hpgGridder_p->set_convolution_function(hpg::Device::OpenMP, std::move(cfArray));
					  if (err!=nullptr)
					    {
					      cerr << "HPGError: " ;//<< err->message();
					      cerr << " " << static_cast<int>(err->type()) << endl;
					    }
					  hpgCFInit=2;
					  cerr << endl;
					}
				      //if (!onGrid(nx, ny, nW, loc, support)) break;
				      
				      //cerr << irow << " " << ichan << " " << visVecElement << endl;
				      
				      if(dopsf) nvalue=Complex(*(imgWts_ptr + ichan + irow*nDataChan));
				      else      nvalue=Complex(*(imgWts_ptr+ichan+irow*nDataChan))*
						  (*(visCube_ptr+visVecElement+ichan*nDataPol+irow*nDataChan*nDataPol)*phasor);

				      std::array<hpg::vis_uvw_fp, 3> hpgUVW;
				      hpgUVW[0]=vbs.vb_p->uvw()(0,irow);
				      hpgUVW[1]=vbs.vb_p->uvw()(1,irow);
				      hpgUVW[2]=vbs.vb_p->uvw()(2,irow);
				      
				      //cerr << irow << " " << ichan << " " << ipol << endl;
				      fillHPGData(nvalue, *(imgWts_ptr + ichan + irow*nDataChan),
				      		  freq[ichan], dphase_p[irow], hpgUVW, nDataPol,
				      		  {(hpgNRows++)%2,wndx});//CFIndex});//hpgNRows++); 
				      //nVisGridded_p++;
				    }
				  sumwt(targetIMPol,targetIMChan) += vbs.imagingWeight_p(ichan, irow);//*abs(norm);
				}
			    }
			} // End poln-loop
			} //iw
		    }
		}
	    } // End chan-loop
	}
   } // End row-loop
   unsigned n=nVBS_p-1;
   return;

   cerr << "AWVR loops time: " << timer_l.real() << " for " << vbsList_p[n].vis.size() << " visibilities" << endl;
      }
    else
      {
	double totalT=0, tt;
	unsigned nVis=0, nVisThisCycle=0;
	for(unsigned i=0;i<vbsList_p.size();i++)
	{
	  nVis=vbsList_p[i].vis.size();
	  cerr << "NVis: " << i << " " << nVis << endl;
	  nVisThisCycle+=nVis;
	  double t0=timer_p.real();
	  std::unique_ptr<Error>
	    err = hpgGridder_p->grid_visibilities(
						  hpg::Device::OpenMP,
						  std::move(vbsList_p[i].vis),
						  std::move(vbsList_p[i].grid_cubes),
						  std::move(vbsList_p[i].cf_indexes),
						  std::move(vbsList_p[i].weights),
						  std::move(vbsList_p[i].frequencies),
						  std::move(vbsList_p[i].hpgPhases),
						  std::move(vbsList_p[i].visUVW)
						  );

	  
	  // if (nVisGridded_p >= 1.6526e+09) break;
	  // auto err = hpgGridder_p->grid_visibilities(
	  // 				   hpg::Device::OpenMP,
	  // 				   decltype(vis)(vis),
	  // 				   decltype(grid_cubes)(grid_cubes),
	  // 				   decltype(cf_cubes)(cf_cubes),
	  // 				   decltype(weights)(weights),
	  // 				   decltype(frequencies)(frequencies),
	  // 				   decltype(hpgPhases)(hpgPhases),
	  // 				   decltype(visUVW)(visUVW)
	  // 				   );
	  if (err != nullptr)
	      cerr << "failed grid_visibilities " << static_cast<int>(err->type()) << endl;

	  nVisGridded_p+=nVis;
	  tt=timer_p.real() - t0;
	  totalT+=tt;
	  cerr << "HPG time: " << tt << " " << nVis << " " << totalT << " " << nVisThisCycle/totalT << " vis/s" << endl;
        }
	nVBS_p=0;
      }
    
   nVBs_p++;
   griddingTime += timer_p.real();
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
