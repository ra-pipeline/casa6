//# WPConvFunc.cc: implementation of WPConvFunc
//# Copyright (C) 2007-2016
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
//# License for more details.
//#
//# You should have received a copy of the GNU General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$
#include <string>
#include <cstdint>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/OS/HostInfo.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/CompositeNumber.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/Lattices/SubLattice.h>
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <fftw3.h>   // single precision API (fftwf_*); link with -lfftw3f
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisibilityIterator.h>
#include <synthesis/TransformMachines/SimplePBConvFunc.h> //por SINCOS

#include <synthesis/TransformMachines2/WPConvFunc.h>
#ifdef _OPENMP
#include <omp.h>
#endif




using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN
namespace refim{ //namespace for refactoring imager

using namespace casacore;
using namespace casa;
using namespace casacore;
using namespace casa::refim;
  typedef unsigned long long ooLong; 
 WPConvFunc::WPConvFunc(const double minW, const double maxW, const double rmsW):
   actualConvIndex_p(-1), convSize_p(0), convSupport_p(0), minW_p(minW), maxW_p(maxW), rmsW_p(rmsW) {
   //
  }
WPConvFunc::WPConvFunc(const WPConvFunc& other):
   actualConvIndex_p(-1), convSize_p(0), convSupport_p(0){

    operator=(other);
  }

  WPConvFunc& WPConvFunc::operator=(const WPConvFunc& other){
    if(this != &other){
      unsigned int numConv=other.convFunctions_p.nelements();
      convFunctions_p.resize(numConv, true, false);
      convSupportBlock_p.resize(numConv, true, false);
      for (unsigned int k=0; k < numConv; ++k){
	convFunctions_p[k].reset(new Cube<Complex>());
	*(convFunctions_p[k])=*(other.convFunctions_p[k]);
	convSupportBlock_p[k].reset(new Vector<int> ());
	*(convSupportBlock_p[k]) = *(other.convSupportBlock_p[k]);
      }
     
      convFunctionMap_p=other.convFunctionMap_p;
      convSizes_p.resize();
      convSizes_p=other.convSizes_p;
      actualConvIndex_p=other.actualConvIndex_p;
      convSize_p=other.convSize_p;
      convSupport_p.resize();
      convSupport_p=other.convSupport_p;
      convFunc_p.resize();
      convFunc_p=other.convFunc_p;
      wScaler_p=other.wScaler_p;
      convSampling_p=other.convSampling_p;
      nx_p=other.nx_p; 
      ny_p=other.ny_p;
      minW_p=other.minW_p;
      maxW_p=other.maxW_p;
      rmsW_p=other.rmsW_p;


      
    }
    return *this;
  }

  WPConvFunc::~WPConvFunc(){
    //usage of std::shared_ptr keeps this simple

  }

  WPConvFunc::WPConvFunc(const RecordInterface& rec):
   actualConvIndex_p(-1), convSize_p(0), convSupport_p(0){
    std::string error;
    if (!fromRecord(error, rec)) {
      throw (AipsError("Failed to create WPConvFunc: " + error));
    }

  }

void WPConvFunc::findConvFunction(const ImageInterface<Complex>& image, 
				  const vi::VisBuffer2& vb,
				    const int& wConvSizeUser,
				    const Vector<double>& uvScale,
				    const Vector<double>& uvOffset, 
				    const float& padding,
				    int& convSampling,
				    Cube<Complex>& convFunc, 
				    int& convSize,
				    Vector<int>& convSupport, double& wScale){
   if(checkCenterPix(image)){ 
     convFunc.resize();
     convFunc.reference(convFunc_p);
     convSize=convSize_p;
     convSampling=convSampling_p;
     convSupport.resize();
     convSupport=convSupport_p;
    wScale=float((convFunc.shape()(2)-1)*(convFunc.shape()(2)-1))/wScaler_p;
    return;
   }
   LogIO os;
   os << LogOrigin("WPConvFunc", "findConvFunction")  << LogIO::NORMAL;
   
   
  // Get the coordinate system
   CoordinateSystem coords(image.coordinates());
   int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
   nx_p=int(image.shape()(directionIndex)); 
   ny_p=int(image.shape()(directionIndex+1));
   
   int wConvSize=wConvSizeUser;
   ////Automatic mode
   double maxUVW;
   if(wConvSize < 1){
     maxUVW=rmsW_p < 0.5*(minW_p+maxW_p) ? 1.05*maxW_p: (rmsW_p /(0.5*((minW_p)+maxW_p))*1.05*maxW_p) ;
     wConvSize=int(maxUVW*fabs(sin(fabs(image.coordinates().increment()(0))*max(nx_p, ny_p)/2.0)));  
     convSupport.resize(wConvSize);
   }
   else{    
     if(maxW_p> 0.0)
       maxUVW= 1.05*maxW_p;
     else
       maxUVW=0.25/abs(image.coordinates().increment()(0));
     
   }
   if(wConvSize>1) {
     os << "W projection using " << wConvSize << " planes" << LogIO::POST;
     
     os << "Using maximum possible W = " << maxUVW
	<< " (wavelengths)" << LogIO::POST;
    
     double invLambdaC=vb.getFrequency(0,0)/C::c;
     os << "Typical wavelength = " << 1.0/invLambdaC
	<< " (m)" << LogIO::POST;
     
    
     wScale=float((wConvSize-1)*(wConvSize-1))/maxUVW;
     //wScale=Float(wConvSize-1)/maxUVW;
     wScaler_p=maxUVW;;
     os << "Scaling in W (at maximum W) = " << 1.0/wScale
	<< " wavelengths per pixel" << LogIO::POST;
   }

   int planesPerChunk=100;


   if(wConvSize>1) {
     int maxMemoryMB=min(std::uint64_t(HostInfo::memoryTotal(true)), std::uint64_t(HostInfo::memoryFree()))/1024;
     ////Common you have to have 4 GB...memoryFree sometimes is whacky
     if(maxMemoryMB < 4000)
       maxMemoryMB=4000;
     convSize=max(int(nx_p*padding),int(ny_p*padding));
     ///Do the same thing as in WProject::init
     CompositeNumber cn(convSize);    
     convSize    = cn.nextLargerEven(convSize);
    //nominal  100 wprojplanes above that you may (or not) go swapping
     
     planesPerChunk=int((double(maxMemoryMB)/8.0*1024.0*1024.0)/double(convSize)/double(convSize));
     //cerr << "planesPerChunk" << planesPerChunk << endl;
     planesPerChunk=min(planesPerChunk, 100);
     //    CompositeNumber cn(Int(maxConvSizeConsidered/2.0)*2);
    convSampling_p=4;
    
    //convSize=min(convSize,(Int)cn.nearestEven(Int(maxConvSizeConsidered/2.0)*2));

   }
   else{
     convSampling_p=1;
    convSize=max(int(nx_p*padding),int(ny_p*padding));
   }
   convSampling=convSampling_p;
   int maxConvSize=convSize;
   convSupport.resize(wConvSize);
   convSupport.set(-1);
   ////set sampling
   AlwaysAssert(directionIndex>=0, AipsError);
   DirectionCoordinate dc=coords.directionCoordinate(directionIndex);
   Vector<double> sampling;
   sampling = dc.increment();
   sampling*=double(convSampling_p);
   //sampling*=Double(max(nx,ny))/Double(convSize);
   sampling[0]*=double(padding*float(nx_p))/double(convSize);
   sampling[1]*=double(padding*float(ny_p))/double(convSize);
   /////
   int inner=convSize/convSampling_p;
   ConvolveGridder<double, Complex>
     ggridder(IPosition(2, inner, inner), uvScale, uvOffset, "SF");
   
   int nchunk=wConvSize/planesPerChunk;
   if((wConvSize%planesPerChunk) !=0)
     nchunk +=1;
   Vector<int> chunksize(nchunk, planesPerChunk);
   if((wConvSize%planesPerChunk) !=0)
    chunksize(nchunk-1)=wConvSize%planesPerChunk;
   
   int warner=0;
   Vector<Complex> maxes(wConvSize);
  // Bool maxdel;
  // Complex* maxptr=maxes.getStorage(maxdel);
  Matrix<Complex> corr(inner, inner);
  Vector<Complex> correction(inner);
   for (int iy=-inner/2;iy<inner/2;iy++) {
     
     ggridder.correctX1D(correction, iy+inner/2);
     corr.row(iy+inner/2)=correction;
   }
   bool cpcor;
  
   Complex *cor=corr.getStorage(cpcor);
   Vector<int>pcsupp;
   pcsupp=convSupport;
   bool delsupstor;
   int* suppstor=pcsupp.getStorage(delsupstor);
   double s1=sampling(1);
   double s0=sampling(0);
   ///////////FFTW plan (replaces FFTPack work arrays)
   // Planning is NOT thread safe in FFTW: do it once, here, outside any
   // parallel region. Executing a plan with fftwf_execute_dft() on
   // different arrays IS thread safe, so all threads share this one plan.
   // FFTW_UNALIGNED: casacore storage is not guaranteed to be SIMD aligned
   // and fftwf_execute_dft requires the same alignment as at plan time.
   // FFTW_ESTIMATE does not touch the arrays and keeps planning cheap; use
   // FFTW_MEASURE (on a scratch buffer) if you want faster transforms.
   // The 2-D transform is square, so Fortran (column-major) vs C ordering of
   // the casacore Matrix does not matter.
   fftwf_plan fftPlan;
   {
     Matrix<Complex> planBuf(convSize, convSize);
     bool planBufCopy;
     Complex *planPtr=planBuf.getStorage(planBufCopy);
     fftwf_complex *fp=reinterpret_cast<fftwf_complex*>(planPtr);
     fftPlan=fftwf_plan_dft_2d(convSize, convSize, fp, fp,
                               FFTW_FORWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);
     planBuf.putStorage(planPtr, planBufCopy);
   }
   if(fftPlan==0)
     throw(AipsError("WPConvFunc: could not create FFTW plan"));
   // make sure the plan is released even if an exception is thrown below
   struct PlanGuard {
     fftwf_plan p;
     ~PlanGuard(){ if(p) fftwf_destroy_plan(p); }
   } planGuard={fftPlan};
   ////////// 
   Matrix<Complex> screen(convSize, convSize);
   makeGWplane(screen, 0, s0, s1, fftPlan, inner, cor, wScale);
   float maxconv=abs(screen(0,0));
   for (int chunkId=nchunk-1; chunkId >= 0;  --chunkId){
     //cerr << "chunkId " << chunkId << endl;
     Cube<Complex> convFuncSect( maxConvSize/2-1, maxConvSize/2-1, chunksize(chunkId));
     convFuncSect.set(0.0);
     bool convFuncStor=false;
     Complex *convFuncPtr=convFuncSect.getStorage(convFuncStor);
      //////openmp like to share reference param ...but i don't like to share
     int cpConvSize=maxConvSize;
     //cerr << "orig convsize " << convSize << endl;
     // Int cpWConvSize=wConvSize;
     double cpWscale=wScale;
     int wstart=planesPerChunk*chunkId;
     int wend=wstart+chunksize(chunkId)-1;
     
#ifdef _OPENMP
     omp_set_nested(0);
     int nthreads=omp_get_max_threads();
     nthreads=min(nthreads, chunksize(chunkId));
     omp_set_num_threads(nthreads);
     
#endif
#pragma omp parallel for default(none) firstprivate(/*cpWConvSize,*/ cpConvSize, convFuncPtr, s0, s1, fftPlan, cor, inner, cpWscale,  wstart, wend) schedule(dynamic, 1)
     

     for (int iw=wstart; iw < (wend+1)  ; ++iw) {
       Matrix<Complex> screen1(cpConvSize, cpConvSize);
       makeGWplane(screen1, iw, s0, s1, fftPlan, inner, cor, cpWscale);
       ooLong offset=ooLong(ooLong(iw-wstart)*ooLong(cpConvSize/2-1)*ooLong(cpConvSize/2-1));
       for (ooLong y=0; y< ooLong(cpConvSize/2)-1; ++y){
	 for (ooLong x=0; x< ooLong(cpConvSize/2)-1; ++x){
	   ////////convFuncPtr[offset+y*(convSize/2-1)+x] = quarter(x,y);
	   convFuncPtr[offset+y*ooLong(cpConvSize/2-1)+x] = screen1(x,y);
	 }
       }

     }//iw

     convFuncSect.putStorage(convFuncPtr, convFuncStor);
     for (unsigned int iw=0; iw< static_cast<unsigned int>(chunksize(chunkId)); ++iw){
       convFuncSect.xyPlane(iw)=convFuncSect.xyPlane(iw)/(maxconv);
     }
     convFuncPtr=convFuncSect.getStorage(convFuncStor);
     int thischunkSize=chunksize(chunkId);
     //cerr << "chunkId* planesPerChunk " << chunkId* planesPerChunk << "  chunksize " << thischunkSize << endl;
#pragma omp parallel for default(none) firstprivate(suppstor, cpConvSize, /*cpWConvSize,*/ convFuncPtr, maxConvSize, thischunkSize, wstart, planesPerChunk, chunkId) reduction(+: warner)      
     for (int iw=0; iw<thischunkSize; iw++) {
       bool found=false;
       int trial=0;
       ooLong ploffset=(ooLong)(cpConvSize/2-1)*(ooLong)(cpConvSize/2-1)*(ooLong)iw;
       for (trial=cpConvSize/2-2;trial>0;trial--) {
	 // if((abs(convFunc(trial,0,iw))>1e-3)||(abs(convFunc(0,trial,iw))>1e-3) ) {
	 if((abs(convFuncPtr[(ooLong)(trial)+ploffset])>1e-3)||(abs(convFuncPtr[(ooLong)(trial*(cpConvSize/2-1))+ploffset])>1e-3) ) {
	   //cout <<"iw " << iw << " x " << abs(convFunc(trial,0,iw)) << " y " 
	   //   <<abs(convFunc(0,trial,iw)) << endl; 
	   found=true;
	   break;
	 }
       }
       int trueIw=iw+chunkId* planesPerChunk;
       if(found) {
	 suppstor[trueIw]=int(0.5+float(trial)/float(convSampling_p))+1;
	 if(suppstor[trueIw]*convSampling_p*2 >= maxConvSize){
	   suppstor[trueIw]=cpConvSize/2/convSampling_p-1;
	   ++warner;
	 }
       }
       else{
	 suppstor[trueIw]=cpConvSize/2/convSampling_p-1;
	 ++warner;
       }
     }
     convFuncSect.putStorage(convFuncPtr, convFuncStor);
     if(chunkId==(nchunk-1)){
	 int newConvSize=2*(suppstor[wConvSize-1]+2)*convSampling;
	 if(newConvSize < convSize){
	   convFunc.resize((newConvSize/2-1),
		  (newConvSize/2-1),
			   wConvSize);
	   convSize=newConvSize;
	 }
	 else{
	   convFunc.resize((convSize/2-1),
		  (convSize/2-1),
			   wConvSize);
	 }	 	 
     }
    IPosition blc(3, 0,0,wstart);
    IPosition trc(3, (convSize/2-2),(convSize/2-2),wend);
    convFunc(blc, trc)=convFuncSect(IPosition(3, 0,0,0), IPosition(3, (convSize/2-2),
								  (convSize/2-2), thischunkSize-1));


   }//chunkId
   corr.putStorage(cor, cpcor);
   pcsupp.putStorage(suppstor, delsupstor);
   convSupport=pcsupp;
   double pbSum=0.0;
   for (int iy=-convSupport(0);iy<=convSupport(0);iy++) {
     for (int ix=-convSupport(0);ix<=convSupport(0);ix++) {
       pbSum+=real(convFunc(abs(ix)*convSampling_p,abs(iy)*convSampling_p,0));
     }
   }
   if(pbSum>0.0) {
     convFunc*=Complex(1.0/pbSum,0.0);
   }
   else {
     os << "Convolution function integral is not positive"
	<< LogIO::EXCEPTION;
  } 


    os << "Convolution support = " << convSupport*convSampling_p
	  << " pixels in Fourier plane"
	  << LogIO::POST;
    convSupportBlock_p.resize(actualConvIndex_p+1);
    convSupportBlock_p[actualConvIndex_p].reset(new Vector<int>());
    convSupportBlock_p[actualConvIndex_p]->assign(convSupport);
    convFunctions_p.resize(actualConvIndex_p+1);
    convFunctions_p[actualConvIndex_p].reset(new Cube<Complex>(convFunc));
    convSizes_p.resize(actualConvIndex_p+1, true);
    convSizes_p(actualConvIndex_p)=convSize;
    int maxMemoryMB=HostInfo::memoryTotal(true)/1024;
  int memoryMB;
  memoryMB = int(double(convSize/2-1)*double(convSize/2-1)*
		 double(wConvSize)*8.0/1024.0/1024.0);
  os << "Memory used in gridding function = "
     << memoryMB << " MB from maximum "
	  << maxMemoryMB << " MB" << LogIO::POST;
  convSampling=convSampling_p;
  wScale=float((wConvSize-1)*(wConvSize-1))/wScaler_p;

}//end func

void WPConvFunc::makeGWplane(Matrix<Complex> &screen, const int iw, double s0,
		double s1, const fftwf_plan &plan, int &inner, Complex *&cor,
		double &cpWscale) {

	int cpConvSize = screen.shape()(0);
	//cerr << "cpConvSize " << cpConvSize << "   shape " << screen.shape() << endl;
	screen.set(0.0);
	bool cpscr;
	Complex *scr = screen.getStorage(cpscr);
	double twoPiW = 2.0 * M_PI * double(iw * iw) / cpWscale;
	for (int iy = -inner / 2; iy < inner / 2; iy++) {
		double m = s1 * double(iy);
		double msq = m * m;
		//////Int offset= (iy+convSize/2)*convSize;
		///FFT origin at [0,0]: negative indices wrap to the end ("flipped")
		ooLong offset = (iy > -1 ? ooLong(iy) : ooLong(iy + cpConvSize))
				* ooLong(cpConvSize);
		for (int ix = -inner / 2; ix < inner / 2; ix++) {
			//////	  Int ind=offset+ix+convSize/2;
			///FFT origin at [0,0]: negative indices wrap to the end
			ooLong ind = offset
					+ (ix > -1 ? ooLong(ix) : ooLong(ix + cpConvSize));
			double l = s0 * double(ix);
			double rsq = l * l + msq;
			if (rsq < 1.0) {
				double phase = twoPiW * (sqrt(1.0 - rsq) - 1.0);
				double cval, sval;
				SINCOS(phase, sval, cval);
				Complex comval(cval, sval);
				scr[ind] = (cor[ix + inner / 2 + (iy + inner / 2) * inner])
						* comval;
				//screen(ix+convSize/2, iy+convSize/2)=comval;
			}
		}
	}
	// In-place forward 2-D FFT (unnormalised, exp(-i...) like cfft2f).
	// fftwf_execute_dft is thread safe: the shared plan is only read, and
	// each thread passes its own screen buffer. No work array needed.
	fftwf_complex *fp = reinterpret_cast<fftwf_complex*>(scr);
	fftwf_execute_dft(plan, fp, fp);

	screen.putStorage(scr, cpscr);

}


bool WPConvFunc::checkCenterPix(const ImageInterface<Complex>& image){

  CoordinateSystem imageCoord=image.coordinates();
  MDirection wcenter;  
  int directionIndex=imageCoord.findCoordinate(Coordinate::DIRECTION);
  DirectionCoordinate
    directionCoord=imageCoord.directionCoordinate(directionIndex);
  Vector<double> incr=directionCoord.increment();
  nx_p=image.shape()(directionIndex);
  ny_p=image.shape()(directionIndex+1);


  //Images with same number of pixels and increments can have the same conv functions
  std::ostringstream oos;
  oos << std::setprecision(6);

  oos << nx_p << "_"<< fabs(incr(0)) << "_";
  oos << ny_p << "_"<< fabs(incr(1));
  std::string imageKey(oos.str());

  if(convFunctionMap_p.size( ) == 0){
    convFunctionMap_p.insert(std::pair<std::string, int>(imageKey, 0));
    actualConvIndex_p=0;
    return false;
  }
   
  if( convFunctionMap_p.find(imageKey) == convFunctionMap_p.end( ) ){
    actualConvIndex_p=convFunctionMap_p.size( );
    convFunctionMap_p.insert(std::pair<std::string, int>(imageKey,actualConvIndex_p));
    return false;
  }
  else{
    actualConvIndex_p=convFunctionMap_p[imageKey];
    convFunc_p.resize(); // break any reference
    convFunc_p.reference(*convFunctions_p[actualConvIndex_p]);
    convSupport_p.resize();
    convSupport_p.reference(*convSupportBlock_p[actualConvIndex_p]);
    convSize_p=convSizes_p[actualConvIndex_p];

  }

  return true;
}

bool WPConvFunc::toRecord(RecordInterface& rec){

  int numConv=convFunctions_p.nelements();
  try{
    rec.define("numconv", numConv);
    auto convptr = convFunctionMap_p.begin( );
    for (int k=0; k < numConv; ++k, ++convptr){
      rec.define("convfunctions"+std::string(casacore::ValueToString(k)), *(convFunctions_p[k]));
      rec.define("convsupportblock"+std::string(casacore::ValueToString(k)), *(convSupportBlock_p[k]));
      rec.define("key"+std::string(casacore::ValueToString(k)), convptr->first);
      rec.define("val"+std::string(casacore::ValueToString(k)), convptr->second);
    }
    rec.define("convsizes", convSizes_p);
    rec.define("actualconvIndex",actualConvIndex_p);
    rec.define("convsize", convSize_p);
    rec.define("convsupport", convSupport_p);
    rec.define("convfunc",convFunc_p);
    rec.define("wscaler", wScaler_p);
    rec.define("convsampling", convSampling_p);
    rec.define("nx", nx_p);
    rec.define("ny", ny_p);
  }
  catch(AipsError x) {
    return false;
  }
  return true;

 

}

 bool WPConvFunc::fromRecord(std::string& err, const RecordInterface& rec){
  
  int numConv=0;
  try{
    rec.get("numconv", numConv);
    convFunctions_p.resize(numConv, true, false);
    convSupportBlock_p.resize(numConv, true, false);
    convFunctionMap_p.clear( );
    for (int k=0; k < numConv; ++k){
      convFunctions_p[k].reset(new Cube<Complex>());
      convSupportBlock_p[k].reset(new Vector<int>());
      rec.get("convfunctions"+std::string(casacore::ValueToString(k)), *(convFunctions_p[k]));
      rec.get("convsupportblock"+std::string(casacore::ValueToString(k)), *(convSupportBlock_p[k]));
      std::string key;
      int val;
      rec.get("key"+std::string(casacore::ValueToString(k)), key);
      rec.get("val"+std::string(casacore::ValueToString(k)), val);
      convFunctionMap_p.insert(std::pair<std::string, int>(key,val));
    }
    rec.get("convsizes", convSizes_p);
    rec.get("actualconvIndex",actualConvIndex_p);
    rec.get("convsize", convSize_p);
    rec.get("convsupport", convSupport_p);
    rec.get("convfunc",convFunc_p);
    if(rec.isDefined("wscaler"))
      rec.get("wscaler", wScaler_p);
    rec.get("convsampling", convSampling_p);
    rec.get("nx", nx_p);
    rec.get("ny", ny_p);
  }
  catch(AipsError x) {
    err=x.getMesg();
    return false;
  }
  return true;

  }
  bool WPConvFunc::makeWConvFuncs(Cube<Complex>& wconv, Vector<int>& supports,  CoordinateSystem& cs, const int& npix, const Vector<double>& wVals){
    unsigned int nw=wVals.nelements();
    supports.resize(nw);
    //cerr << "wVals" << wVals << endl;
    double wVal=wVals(nw-1);
    Matrix<Complex> screen;
    makeSkyWFunc(screen, cs, npix, wVal);
    FFT2D ft(true);
    bool isCopyScr;
    Complex* scr=screen.getStorage(isCopyScr);
    ft.c2cFFT(scr, npix, npix);
    screen.putStorage(scr,isCopyScr);
    int sup=findSupport(screen);
    ///TESTOO
    //sup=256;
    /////
    if (sup < 1)
      throw(AipsError("Could not find support for w term"));
    int convSize=2*(sup+2);
    if (convSize > npix)
      convSize=npix;
    wconv.resize(convSize, convSize, nw);
    IPosition blc(2, npix/2-convSize/2, npix/2-convSize/2);
    IPosition trc(2, npix/2+convSize/2-1, npix/2+convSize/2-1);
    wconv.xyPlane(nw-1).assign(screen(blc, trc));
    supports(nw-1)=sup;
    for(int k=0; k < (nw-1); ++k){
      wVal=wVals[k];
      makeSkyWFunc(screen, cs, npix, wVal);
      Complex* scr=screen.getStorage(isCopyScr);
      ft.c2cFFT(scr, npix, npix);
      screen.putStorage(scr,isCopyScr);
      sup=findSupport(screen);
      supports[k]=sup;
      wconv.xyPlane(k)=screen(blc, trc);
    }
    
    
    
    return true;
  }
  int WPConvFunc::findSupport(Matrix<Complex>& arr){
    int shape=arr.shape()[0];
    float maxval=real(max((fabs(arr))));
    float minval=real(min((fabs(arr))));
    float maxshift=maxval-minval;
    //cerr << "####maxval " << maxval << " shift " << maxshift << endl;
    int trial=0;
    bool found=false;
    float sqrt_2=1.0/sqrt(2);
    while(!found && (trial < (shape/2))){
      float frac=(fabs( arr(shape/2, (shape/2+ trial) ) )-minval)/maxshift;
      if( frac < 1e-2){
        found=true;
        //cerr << "found at trial " << trial << endl;
        
      }
      ++trial;
      
    }
    
    if(!found)
      return shape/2;
      
    return trial;
    
  }
   bool WPConvFunc::makeSkyWFunc(Matrix<Complex>& screen,
       const CoordinateSystem& cs, const int& npix, const double& wVal){
     
    screen.resize(npix, npix);
    //cerr << "SCR shape " << screen.shape() << endl;
    screen.set(0.0);
    //Assuming largest wVals is latest
    double scale1=cs.increment()(0); 
    double scale2=cs.increment()(1); 
    double uvoff=double(npix)/2.0;
    bool isScrCopy;
    Complex *scr=screen.getStorage(isScrCopy);
    
    double twoPiW=2.0*M_PI* wVal;
      for (unsigned int iy=0; iy < static_cast<unsigned int>(npix); ++iy){
         double m=scale2*(double(iy)-uvoff);
         double msq=m*m;
         for(unsigned int ix=0; ix < static_cast<unsigned int>(npix); ++ix){
          double l=scale1*(double(ix)-uvoff);
          double rsq=l*l+msq;
          if(rsq<1.0) {
	       double phase=twoPiW*(sqrt(1.0-rsq)-1.0);
	       double cval, sval;
	       SINCOS(phase, sval, cval);
           //cerr << "ix " << ix << " iy " << iy << " pix " << ix+ iy*npix << endl;
	       scr[ix+iy*npix]=Complex(cval, sval);
           //screen(ix, iy)=Complex(cval, sval);
          }
	     }
           
           
      }
      screen.putStorage(scr, isScrCopy);
        
        
        
    
      
    return true;
    
    
     
   }



} //end of namespace refim
} //# NAMESPACE CASA - END
