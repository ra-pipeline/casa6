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
#include <map>
#include <synthesis/TransformMachines2/FortranizedLoops.h>
//#include <synthesis/TransformMachines2/hpg.hpp>
#include <hpg.hpp>
#include <hpg_indexing.hpp>
#include <type_traits>
#include <synthesis/TransformMachines2/HPGVisBuffer.cc>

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

  //
  // This is the method that can be used via the imaging framework.  A
  // dummy for now.  Perhaps the global function below is a better,
  // design-wise. In which case it should move to SynthesisUltils, so
  // that it can be used wherever necessary in the system.
  //
  void AWVisResamplerHPG::initGridder(const uInt& NProcs,
				      const hpg::CFArray* cfArray_ptr,
				      const std::array<unsigned, 4>& grid_size,
				      const std::array<float, 2>& grid_scale)
  {}

  void AWVisResamplerHPG::sendModelImage(const std::string& HPGModelImageName,
					 const std::array<unsigned, 4>& gridSize)
  {
    LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","sendModelImage"));

    if (HPGModelImageName == "")
      {
	log_l << "Name for model image is blank!  No model image sent to the device" << LogIO::WARN << LogIO::POST;
	return;
      }
      
    std::unique_ptr<hpg::GridValueArray> HPGModelImage;
    // Open the CASA image and transfer it to hpg::GridValueArray in
    // a code-block so that the CASA image storage is released at the end
    // of the block.
    {
      log_l << "Loading model image " << "\"" << HPGModelImageName << "\"" <<  LogIO::POST;
      casacore::TempImage<casacore::DComplex> modelImageGrid; // This will be used for in-place FFT on the GPU for prediction
      SynthesisUtils::makeModelGridFromImage(HPGModelImageName, modelImageGrid);

      // Stop if the model image sname is not the same as the grid shape
      {
	for (auto i : {0,1,2,3})
	  if (modelImageGrid.shape()[i] != gridSize[i])
	    {
	      log_l << "Model image shape: " << modelImageGrid.shape() << ". "
		    << "Grid shape: [" << gridSize[0] << "," << gridSize[1] << "," << gridSize[2] << "," << gridSize[3] << "]"
		    << LogIO::WARN;
	      log_l << "Model image is of incorrect shape " << LogIO::EXCEPTION << LogIO::POST;
	    }
      }
      Bool dummy;
      string name("whatever");
      assert(hpg::GridValueArray::rank == modelImageGrid.shape().nelements());
      std::array<unsigned,hpg::GridValueArray::rank> extents={(unsigned)modelImageGrid.shape()[0],
							      (unsigned)modelImageGrid.shape()[1],
							      (unsigned)modelImageGrid.shape()[2],
							      (unsigned)modelImageGrid.shape()[3]};
      casacore::Array<casacore::DComplex> tarr=modelImageGrid.get();
      //tarr = 0.0;
      //      cerr << "#@%RWFSDGF$@#% " << max(tarr) << " " << min(tarr) << endl;
      casacore::DComplex *tstor = tarr.getStorage(dummy);
      HPGModelImage = hpg::GridValueArray::copy_from(name.c_str(),
						     hpg::Device::Cuda, //target_device
						     hpg::Device::OpenMP,//Device host_device,
						     (hpg::GridValueArray::value_type*)tstor,
						     extents);
    }


    // {
    //   std::complex<double> max=0.0;
    //   for(unsigned i=0;i<HPGModelImage->extent(0);i++)
    // 	for(unsigned j=0;j<HPGModelImage->extent(1);j++)
    // 	  for(unsigned k=0;k<HPGModelImage->extent(2);k++)
    // 	    for(unsigned l=0;l<HPGModelImage->extent(3);l++)
    // 	      if (fabs((*HPGModelImage)(i,j,k,l)) > fabs(max)) max=(*HPGModelImage)(i,j,k,l);

    //   //      cerr << "max(HPGModelImage) = " << max.real() << "," << max.imag() << endl;
    // }

    unsigned shape[hpg::GridValueArray::rank];
      
    log_l << "Sending model image of shape ";
    for (unsigned i=0;i<hpg::GridValueArray::rank;i++)
      {
	shape[i]=HPGModelImage->extent(i);
	log_l << shape[i] << " ";
      }
    log_l << LogIO::POST;

    hpgGridder_p->set_model(hpg::Device::OpenMP,std::move(*HPGModelImage));
    log_l << "Finished sending image to the device" << LogIO::POST;
	

    grid_value_fp norm = 1.0;//((grid_value_fp)(shape[0]*shape[1]));
    log_l << "Applying (in-place) FFT on the model image.  Norm = " << norm << LogIO::POST;
    hpgGridder_p->shift_model();
    hpgGridder_p->apply_model_fft(norm);
    log_l << "...finished FFT." << LogIO::POST;

    // // Debugging code
    // {
    //   std::unique_ptr<GridValueArray> cgrid = hpgGridder_p->grid_values();
    //   cerr << "GridValueArray::extents:";
    //   for(unsigned i=0;i<4;i++) cerr << cgrid->extent(i) << " "; cerr << endl;

    //   Bool dd;
    //   casacore::TempImage<casacore::DComplex>  ttt( modelImageGrid.shape(), modelImageGrid.coordinates());
    //   casacore::Array<casacore::DComplex> arr=ttt.get();
    //   casacore::DComplex* stor = arr.getStorage(dd);
    //   cgrid->copy_to(hpg::Device::Serial, (hpg::GridValueArray::value_type*)stor);
    //   arr.putStorage(stor,dd);
    //   cerr << "@#@#$@#$ " << max(arr) << endl;
      
    //   casacore::Array<casacore::Complex> arrr(arr.shape());
    //   convertArray(arrr,arr);
    //   casacore::PagedImage<casacore::Complex>  tt(modelImageGrid.shape(), modelImageGrid.coordinates(),"tt.im");
    //   tt.put(arrr);
    // }
  }
  //
  //--------------------------------------------------------------------------------------
  //
  template <unsigned N>
  void makeMuellerIndexes(const PolMapType& mNdx,
			  const PolMapType& mValues,
			  const unsigned& nGridPol,
			  std::vector<std::array<int, N>>& muellerIndexes)
  {
    PolMapType tt;

    // for(unsigned i=0;i<mNdx.size();i++)
    //   {
    // 	cerr << mNdx[i] << endl;
    //   }
    // cerr << endl;

    for(unsigned i=0,k=0;i<mNdx.size();i++)
      {
	if (mNdx[i].size()>0)
	  {
	    tt.resize(k+1,true);
	    tt[k].resize(mNdx[i].size());
	    tt[k]=mNdx[i];
	    k++;
	  }
      }

    muellerIndexes.resize(nGridPol);
    for(unsigned i=0;i<muellerIndexes.size();i++)
      for(unsigned j=0;j<muellerIndexes.size();j++)
	muellerIndexes[i][j]=-1;

    for(unsigned i=0;i<mValues.size();i++)
      {
	//	cerr << mValues[i] << " " << tt[i] << endl;
	for(unsigned j=0;j<mValues[i].size();j++)
	  {
	    muellerIndexes[j][mValues[i][j]%N]=tt[i][j];
	  }
      }

    // for(unsigned ir=0;ir<muellerIndexes.size();ir++)
    //   {
    // 	for(unsigned ic=0;ic<muellerIndexes[ir].size();ic++)
    // 	    cerr << muellerIndexes[ir][ic] << " ";
    // 	cerr << endl;
    //   }
  }

  // This is a global method, used in AWVRHPG::DataToGrid_impl().
  template <unsigned N>
  hpg::Gridder* initGridder2(const uInt& NProcs,
			     const hpg::CFArray* cfArray_ptr,
			     const std::array<unsigned, 4>& grid_size,
			     const std::array<float, 2>& grid_scale,
			     const PolMapType& mNdx,
			     const PolMapType& mVals,
			     const PolMapType& conjMNdx,
			     const PolMapType& conjMVals
			     
			     // std::vector<std::array<int, N> > mueller_indexes,
			     // std::vector<std::array<int, N> > conjugate_mueller_indexes
			     )
    {
      //
      // FYI:  gridSize{(uInt)nx,(uInt)ny,(uInt)nGridPol,(uInt)nGridChan};
      //
      LogIO log_l(LogOrigin("AWVRHPG", "initGridder2[R&D]"));
      String hpgDevice="cuda";
      
      hpgDevice=refim::SynthesisUtils::getenv("HPGDEVICE",hpgDevice);
      log_l << "Using HPG device " << hpgDevice << LogIO::POST;

      //      log_l << "HPG::initGridder()"  << LogIO::POST;
      log_l << "grid_size: " << grid_size[0] << " " << grid_size[1] << " "  << grid_size[2] << " "  << grid_size[3] << " " << LogIO::POST;

      hpg::initialize();
	{
	  std::vector<std::array<int, N> > mueller_indexes,conjugate_mueller_indexes;

	  makeMuellerIndexes<N>(mNdx, mVals, grid_size[2]/*nGridPol*/, mueller_indexes);
	  makeMuellerIndexes<N>(conjMNdx, conjMVals, grid_size[2]/*nGridPol*/, conjugate_mueller_indexes);


	  size_t max_visibilities_batch_size = 351*2*1000;
	  hpg::rval_t<Gridder> g;

    	  cerr << "Mueller indexes: initgridder2: " << endl;
	  cerr << "M: " << endl;
	  for(unsigned ir=0;ir<mueller_indexes.size();ir++)
	    {
	      for(unsigned ic=0;ic<mueller_indexes[ir].size();ic++)
		cerr << mueller_indexes[ir][ic] << " ";
	      cerr << endl;
	    }
	  cerr << "M*: " << endl;
	  for(unsigned ir=0;ir<conjugate_mueller_indexes.size();ir++)
	    {
	      for(unsigned ic=0;ic<conjugate_mueller_indexes[ir].size();ic++)
	  	cerr << conjugate_mueller_indexes[ir][ic] << " ";
	      cerr << endl;
	    }

    // 	  mueller_indexes.resize(N);  conjugate_mueller_indexes.resize(N);

	  //	  cerr << "Mueller index shape: " << mueller_indexes.size() << "X" << HPGNPOL << endl;
	  hpg::Device Device=hpg::Device::Cuda;
	  if (hpgDevice=="serial") Device=hpg::Device::Serial;
	  g = Gridder::create<N>(Device, NProcs, max_visibilities_batch_size, cfArray_ptr, grid_size, grid_scale, mueller_indexes, conjugate_mueller_indexes);
	  //hpgGridder_p = new hpg::Gridder(hpg::get_value(std::move(g)));

	  return new hpg::Gridder(hpg::get_value(std::move(g)));
	}
    };
#include "HPGLoadCF.cc"
  //
  //-----------------------------------------------------------------------------------
  // Page-in the required CFs and load them on the device.
  //
  hpg::CFSimpleIndexer AWVisResamplerHPG::loadCFOld(VBStore& vbs, Int& nGridPol, Int& nDataPol, bool send_to_device)
  {
    LogIO log_l(LogOrigin("AWVisResamplerHPG[R&D]","loadCF"));


    Int wProjPlanes=1; // No W-projection for now.

    Int vbSpw = (vbs.vb_p)->spectralWindows()(0);
    cachedVBSpw_p=vbSpw;

    Bool Dummy;
    Int irow=0,ichan=0, nWCF=1, nFreqCF, nPolCF, wndx=0,cfFreqNdx=0;
    Vector<float> sampling(2);
    Vector<Int> support(2), cfShape;
    Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
    Double vbPA = vbs.paQuant_p.getValue("rad"),
      *freq=vbs.freq_p.getStorage(Dummy),
      cfRefFreq,dataWVal,fIncr, wIncr;
    Float s;
    CountedPtr<CFBuffer> cfb = (*vb2CFBMap_p)[irow];
    cfb->getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);

    if (wProjPlanes > 1) nWCF = wVals.nelements();
    nFreqCF = fVals.nelements();

    
    dataWVal = vbs.vb_p->uvw()(2,irow);
    if (wProjPlanes > 1) wndx = cfb->nearestWNdx(abs(dataWVal)*freq[ichan]/C::c);
    cfFreqNdx = cfb->nearestFreqNdx(vbSpw,ichan,false);//vbs.conjBeams_p);

cfFreqNdx=0;
    
    //    cerr << "wndx, cfFreqNdx, vbSpw: " << wndx << " " << cfFreqNdx << " " << vbSpw << endl;

    // Load all SPW-CFs for a given W  // For A-Only
    unsigned nCF; // SB: =nFreq;
    // Load all W-CFs for a given SPW // For W-only
    //    unsigned nCF=nW;

    cfb->getParams(cfRefFreq, s, support(0), support(1),cfFreqNdx,wndx,0);
    sampling(0) = sampling(1) = SynthesisUtils::nint(s);

    nPolCF=0;
    std::map<int,int> p2m; // MP: map of mNdx[][] value to mueller index for CFArray
    if (cfArray.oversampling()==0)
      {
	uInt nChan=1;
	unsigned nc=mNdx[0].shape()(0),nr=mNdx.shape()(0);
	for (int r=0;r<nr;r++)
	  {
            // MP: the use of "p2m" fixes the issue mentioned below
            for (int c=0;c<mNdx[r].shape()[0];c++) {
              auto p = mNdx[r][c];
              if (p >= 0 && p2m.count(p) == 0) {
                auto m = p2m.size();
                p2m[p] = m;
              }
            }
	    // This assumes that all entries are unique elements of
	    // the Mueller matrix.  In effect, this ignores symmetries
	    // in the Mueller matrix elements, which can (should?) be
	    // exploited to reduce memory footprint.
	    // SB: nPolCF += conjMNdx[r].shape()(0); 
	    cerr  << mNdx[r] << endl;
	  }
        nPolCF = p2m.size();
	log_l << "CFBuffer shape (nW x nF x nPol): " << nWCF << " x " << nFreqCF << " x " << nPolCF << LogIO::POST;

        nCF = nWCF * nFreqCF;// * nPolCF; // MP: Sanjay, this doesn't seem correct in all contexts it's used in
	log_l << "Setting cfArray size: " << "nCF: " << nCF << " x " << nPolCF << " sampling: " << sampling(0) << LogIO::POST;
	


	cfArray.setSize((unsigned)(nCF),(unsigned)sampling(0));
      }
		      
    // This is for the W-axis for A-only and for the Freq-axis for
    // W-Only This allows us to pick all SPW-CFs for a single W (w=),
    // or all W-CFs for a single SPW
    int dummyNdx=cfFreqNdx; 
    // CFSimpleIndexer(
    //   const axis_desc_t& baseline_class,
    //   const axis_desc_t& time,
    //   const axis_desc_t& w_plane,
    //   const axis_desc_t& frequency,
    //   unsigned mueller)

    hpg::CFSimpleIndexer cfsi({1,false},{1,false},{nWCF,true},{nFreqCF,true}, nPolCF);
    for (int iCF=0;iCF<(int)nCF;iCF++) // MP: Sanjay, should this differentiate between W and freq iteration?
      {
	// Loop over all image-plane polarization planes.
	for(Int ipol=0; ipol< nDataPol; ipol++) 
	  { 
	    {  
	      Int targetIMPol=polMap_p(ipol);
	      if ((targetIMPol>=0) && (targetIMPol<nGridPol)) 
		{
		  Vector<int> mRow = mNdx[ipol];
		  // ipol determines the targetIMPol.  Each targetIMPol gets a row of CFs (mRow).
		  // visVecElements is gridded using the convFuncV and added to the target grid.
				  
		  for (uInt mCols=0;mCols<mRow.nelements(); mCols++) 
		    {
		      //int visVecElement=mCols;
		      int muellerElement;
		      Complex* convFuncV=NULL;
		      if (hpgCFInit==0)
			{
			  convFuncV=getConvFunc_p(vbPA,cfShape, support,muellerElement,
						  cfb, dataWVal,
						  //cfFreqNdx, iCF,
						  //dummyNdx, iCF,    //For W-Only  fndx=dummyNdx=0, wndx=iCF
						  iCF, dummyNdx, //for A-Only  fndx=iCF,        wndx=dummyNdx=0
						  mNdx, conjMNdx, ipol,  mCols);
			  //visVecElement=(int)(muellerElement%nDataPol);

			  // SB: hpg::CFCellIndex cfCellNdx(0,0,0,iCF,mNdx[ipol][mCols],mCols);

			  // Reference:
			  // CFCellIndex(unsigned baseline_class,  unsigned time, unsigned w_plane, unsigned frequency, unsigned mueller)

                          // MP: Sanjay, the 3rd and 4th indexes aren't right -- related to comment above on iCF loop
                          // we need to differentiate between W and freq indexes
			  //hpg::CFCellIndex cfCellNdx(0,0,dummyNdx,iCF,mNdx[ipol][mCols]); // MP: last arg changed from mNdx[ipol][mCols]
			  hpg::CFCellIndex cfCellNdx(0,0,dummyNdx,iCF,p2m.at(mNdx[ipol][mCols])); // MP: last arg changed from mNdx[ipol][mCols]
                                                                                                  // SB: Check if p2m.at(mNdx[ipol][mCols] should go to mNdx[ipol][mCols]
			  std::array<unsigned, 3> tt=cfsi.cf_index(cfCellNdx);
			  cerr << "NDX: " << dummyNdx << " iCF: " << iCF << " mNdx[ipol][mCols]: " << mNdx[ipol][mCols]
			       << " ipol: " << ipol << " mCols: " << mCols << " targetIMPol: " << targetIMPol << endl
                               << "m: " << p2m.at(mNdx[ipol][mCols]) << endl // MP
			       << "tt: " << tt[0] << " " << tt[1] <<  " " << tt[2] << endl;

			  cerr << "(" << iCF << "," << support(0) <<") " ;

			  cfArray.resize(iCF,cfShape(0), cfShape(1));//This allocates internal buffers in CFArray.
			  // SB: cfArray.setValues(convFuncV, iCF, cfShape(0), cfShape(1), mNdx[ipol][mCols], 0); 

                          // MP: Sanjay, something along these lines is required, but we need to sort out the iCF issue first
                          // cfArray.setValues(convFuncV, tt[2], cfShape(0), cfShape(1), tt[0], tt[2]);
			  cfArray.setValues(convFuncV, iCF, cfShape(0), cfShape(1), tt[0], tt[1]); // MP

			  cerr << "Extents: " << cfArray.extents(iCF)[0] << " " << cfArray.extents(iCF)[1] << endl;
			}
		    }
		}
	    }
	  } // End poln-loop
	cerr << "CFArray.extents: " << cfArray.extents(iCF)[0] << " " << cfArray.extents(iCF)[1] << " " << cfArray.extents(iCF)[2] << " " << cfArray.extents(iCF)[3] << endl;

      } //iw
    cerr << endl;
    if (send_to_device)
      {
	log_l << "Sending CFs..." << LogIO::POST;
	std::unique_ptr<Error> err=
	  hpgGridder_p->set_convolution_function(hpg::Device::OpenMP, std::move(cfArray));
	if (err!=nullptr)
	  {
	    log_l << "HPGError: "  //<< err->message();
		  << " " << static_cast<int>(err->type()) << LogIO::WARN;
	  }
	hpgCFInit=2;
	log_l << "...done (sending CFs)." << LogIO::POST;

	//cerr << endl;
      }
    return cfsi;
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
    Int targetIMPol, rbeg, rend;//, PolnPlane, ConjPlane;
    Int startChan, endChan;
    
    //
    // Load the VB in the vbsList_p.  This list is emptied, once it is
    // full, in the code at the end of this block.
    //

      rbeg = 0;       rend = vbs.nRow_p;
      rbeg = vbs.beginRow_p;
      rend = vbs.endRow_p;
    
      nx = grid.shape()[0]; ny = grid.shape()[1]; 
      nGridPol = grid.shape()[2]; nGridChan = grid.shape()[3];

      nDataPol  = vbs.flagCube_p.shape()[0];
      nDataChan = vbs.flagCube_p.shape()[1];

      Bool accumCFs=((vbs.uvw_p.nelements() == 0) && dopsf);
      // Bool Dummy;
      // Double *freq=vbs.freq_p.getStorage(Dummy);

      Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
      Double fIncr, wIncr;
      CountedPtr<CFBuffer> cfb = (*vb2CFBMap_p)[0];

      // This loads the all-importnat conjMNDx and mNdx maps
      //
      cfb->getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);
      //    runTimeG1_p += timer_p.real();

      nW = wVals.nelements();

      // timer.mark();
      startChan = 0;
      endChan = nDataChan;
      // if (accumCFs) {startChan = vbs.startChan_p;  endChan = vbs.endChan_p;}
      // else          {startChan = 0;                endChan = nDataChan;}

      Int vbSpw = (vbs.vb_p)->spectralWindows()(0);
      uInt nVisPol=0;// nRows=rend-rbeg+1, nVisChan=endChan - startChan+1;
      for(Int ipol=0; ipol< nDataPol; ipol++)
	{
	  targetIMPol=polMap_p(ipol);
	  if ((targetIMPol>=0) && (targetIMPol<nGridPol)) 
	    nVisPol++;
	}
      //
      // Page-in the new CFs and load them on the device upon SPW change.
      //
      hpg::CFSimpleIndexer cfsi({1,false},{1,false},{1,true},{1,true}, 1);
      if (cachedVBSpw_p != vbSpw)
	{
	  cachedVBSpw_p = vbSpw;
	  // LogIO log_l(LogOrigin("AWVisResamplerHPG","DataToGrid_impl"));
	  // log_l << "SPW: " << vbSpw << " " << "Field: " << (vbs.vb_p)->fieldId()(0) << LogIO::POST; 
	  // Set the flag to re-load and re-send the CFs.
	  //hpgCFInit=0;
	  if (hpgGridder_p==NULL)
	    {
	      // The grid is always a 4D array: NX x NY x NPol x NChan
	      const std::array<unsigned, 4> gridSize{(uInt)nx,(uInt)ny,(uInt)nGridPol,(uInt)nGridChan};
	      const std::array<float, 2> gridScale{(float)uvwScale_p(0), (float)uvwScale_p(1)};
	      // std::vector<std::array<int, HPGNPOL> > mueller_indexes,conjugate_mueller_indexes;

	      // makeMuellerIndexes<HPGNPOL>(mNdx, mVals, (uInt)nGridPol, mueller_indexes);
	      // makeMuellerIndexes<HPGNPOL>(conjMNdx, conjMVals, (uInt)nGridPol, conjugate_mueller_indexes);

	      hpgGridder_p = initGridder2<HPGNPOL>(1,&cfArray, gridSize, gridScale,mNdx,mVals,conjMNdx,conjMVals);
						   //mueller_indexes,conjugate_mueller_indexes);
	      sendModelImage(HPGModelImageName_p,gridSize);

	    }
	  //loadCF(vbs, nGridPol, nDataPol,  nDataChan;
	  if (hpgCFInit <= 0) 
	    cfsi = loadCF(vbs, nGridPol, nDataPol,true);
	}
      
      casacore::Vector<casacore::Vector<casacore::Double> > pointingOffsets = cfb->getPointingOffset();

      // rbeg=19;
      // rend=20; //For a single-vis test
      //startChan=32; endChan=33;
      //      cerr << chanMap_p << endl;

      //cerr << "Pointing offsets: " << pointingOffsets << " " << rbeg << " " << rend << " " << startChan << " " << endChan << " " << max(vbs.vb_p->visCube()) << endl;
      std::vector<hpg::VisData<HPGNPOL> >
	hpgVB = makeHPGVisBuffer<HPGNPOL>(sumwt,
					  vbs,
					  vb2CFBMap_p,
					  nGridPol, nGridChan, nVisPol,
					  rbeg, rend, startChan, endChan,
					  chanMap_p, polMap_p,
					  conjMNdx, conjMVals,
					  dphase_p,pointingOffsets,
					  cfsi);
      hpgVBList_p.push_back(hpgVB);
      //
      // If the vbsList_p is full, send the VBs loaded in vbsList_p for gridding, and empty vbsList_p.
      // std::move() empties the storage of its argument.
      //
      //      cerr << "hpgVBList.size() = " << hpgVBList_p.size() << endl;

      timer_p.mark();
      if (hpgVBList_p.size() >= maxVBList_p)
	{
	  for(unsigned i=0;i<hpgVBList_p.size();i++)
	    {
	      nVisGridded_p += hpgVBList_p[i].size()*HPGNPOL;
	      //	    cerr << "Not yet doing gridding!" << endl;
	      //	    std::vector<hpg::VisData<HPGNPOL> > thisHPGVB = std::move(hpgVBList_p[i]);
	      std::unique_ptr<Error>
		err = hpgGridder_p->grid_visibilities(
						      hpg::Device::OpenMP,
						      std::move(hpgVBList_p[i])
						      );

	      hpgVBList_p.resize(0);
	      if (err != nullptr)
		{
		  LogIO log_l(LogOrigin("AWVisResamplerHPG","DataToGrid_impl"));
		  log_l << "Failed hpg::grid_visibilities(). Error type: " << static_cast<int>(err->type()) << LogIO::SEVERE;
		}
	    }
	}
    
      griddingTime += timer_p.real();
      return;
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
