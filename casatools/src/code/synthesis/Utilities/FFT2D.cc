#include <sstream>
//# FFT2D.cc: implementation of FFT2D
//# Copyright (C) 2016
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU  General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU  General Public
//# License for more details.
//#
//# You should have received a copy of the GNU  General Public License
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
//# $kgolap$
//DEDICATED TO HONGLIN YE 

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/OS/HostInfo.h>
#include <synthesis/Utilities/FFT2D.h>
#include <casacore/lattices/Lattices/Lattice.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include<mutex>
using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN
// fftw planner calls (and plan_with_nthreads) are not thread safe; execute is.
static std::mutex& fftwPlannerMutex(){
  static std::mutex m;
  return m;
}
// Utility function to try to give as much info as possible - CAS-12604
void throw_programmer_error(long nx_p, long ny_p, long x, long y, const char *file,
                            int line)
{
  AipsError exc;
  std::ostringstream msg;
  msg << "Programmer error: called FFT2D with wrong size. In " << file << ":" << line
      << ", with nx_p: " << nx_p << ", ny_p: " << ny_p << ", x: " << x << ", y: " << y
      << "\n Stack trace: " << exc.getStackTrace();
  exc.setMessage(msg.str());
  throw(exc);
}

FFT2D::FFT2D(bool useThreadedFFTW) :
		planC2C_forw_p(nullptr), planC2C_back_p(nullptr), planR2C_p(nullptr), planC2CD_forw_p(
				nullptr), planC2CD_back_p(nullptr), useThreadedFFTW_p(useThreadedFFTW)
				, nx_p(-1), ny_p(-1) {
	if (useThreadedFFTW_p) {
		int numThreads = HostInfo::numCPUs(true);
#ifdef _OPENMP
      numThreads=omp_get_max_threads();
#endif      
		fftwf_init_threads();
		fftwf_plan_with_nthreads(numThreads);
		///For double precision
		fftw_init_threads();
		fftw_plan_with_nthreads(numThreads);
	}
	else {
		fftwf_init_threads();
		fftwf_plan_with_nthreads(1);
		///For double precision
		fftw_init_threads();
		fftw_plan_with_nthreads(1);
	}

}
  FFT2D::FFT2D(const FFT2D& other) : FFT2D(other.useThreadedFFTW_p){
	  operator=(other);
  }
  FFT2D::~FFT2D(){

	destroyPlans();
	////Have to leak the cleanup part as it is thread unsafe to perform this, see CAS-12486
	// fftw_cleanup_threads();
	// fftw_cleanup();
	// fftwf_cleanup_threads();
	// fftwf_cleanup();



  }
  void FFT2D::destroyPlans(){
  	std::lock_guard<std::mutex> lock(fftwPlannerMutex());
  	if (planC2CD_forw_p)
  		fftw_destroy_plan(planC2CD_forw_p);
  	if (planC2C_forw_p)
  		fftwf_destroy_plan(planC2C_forw_p);
  	if (planR2C_p)
  		fftwf_destroy_plan(planR2C_p);
  	if (planC2CD_back_p)
  		fftw_destroy_plan(planC2CD_back_p);
  	if (planC2C_back_p)
  		fftwf_destroy_plan(planC2C_back_p);
  	planC2CD_forw_p = nullptr;
  	planC2C_forw_p = nullptr;
  	planR2C_p = nullptr;
  	planC2CD_back_p = nullptr;
  	planC2C_back_p = nullptr;
    }
  void FFT2D::makeThreadSafePlan(const long nx, const long ny, fftwf_plan& plan, const bool& forward){
	 if(useThreadedFFTW_p){
		 throw(AipsError("Programmer error in using unthreaded fftw"));
	 }
	 if (plan) return;
	 nx_p=nx;
	 ny_p=ny;
	 Matrix<Complex> planBuf(nx_p, ny_p);
	 bool planBufCopy;
	 Complex *planPtr=planBuf.getStorage(planBufCopy);
	 fftwf_complex *fp=reinterpret_cast<fftwf_complex*>(planPtr);
	 //remember fftw takes y, x aka C order
     fftwf_plan_with_nthreads(1);
	 if(forward)
		 plan=fftwf_plan_dft_2d(ny_p, nx_p, fp, fp,
             FFTW_FORWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);
	 else
		 plan=fftwf_plan_dft_2d(ny_p, nx_p, fp, fp,
		              FFTW_BACKWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);

  }
  void FFT2D::makeThreadSafePlan(const long nx, const long ny, fftw_plan& plan, const bool& forward){
  	 if(useThreadedFFTW_p){
  		 throw(AipsError("Programmer error in using unthreaded fftw"));
  	 }
	 if (plan) return;
  	 nx_p=nx;
  	 ny_p=ny;
  	 Matrix<DComplex> planBuf(nx_p, ny_p);
  	 bool planBufCopy;
  	 DComplex *planPtr=planBuf.getStorage(planBufCopy);
  	 fftw_complex *fp=reinterpret_cast<fftw_complex*>(planPtr);
  	 //remember fftw takes y, x aka C order
     fftw_plan_with_nthreads(1);
  	 if(forward)
  		 plan=fftw_plan_dft_2d(ny_p, nx_p, fp, fp,
               FFTW_FORWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);
  	 else
  		 plan=fftw_plan_dft_2d(ny_p, nx_p, fp, fp,
  		              FFTW_BACKWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);

    }
  void FFT2D::makeUnthreadedPlan(long nx, long ny,bool forward, bool doubleprec){
      if (nx_p != -1 && (nx_p != nx || ny_p != ny))
          throw_programmer_error(nx_p, ny_p, nx, ny, __FILE__, __LINE__);
	  if(doubleprec){
		  if(forward){
			  makeThreadSafePlan(nx, ny, planC2CD_forw_p, true);
		  }
		  else{
			  makeThreadSafePlan(nx, ny, planC2CD_back_p, false);
		  }
	  }else{
		  if(forward){
			  makeThreadSafePlan(nx, ny, planC2C_forw_p, true);
		  }
		  else{
		  	makeThreadSafePlan(nx, ny, planC2C_back_p, false);
		  }
	  }
  }
FFT2D& FFT2D::operator=(const FFT2D& other){
    if(this != &other){
      destroyPlans();
      /*planC2C_forw_p=other.planC2C_forw_p;
		 planR2C_p=other.planR2C_p;
		 planC2CD_forw_p=other.planC2CD_forw_p;
		 planC2C_back_p=other.planC2C_back_p;
		 planC2CD_back_p=other.planC2CD_back_p;
		 */
		planC2C_forw_p = nullptr;
		planR2C_p = nullptr;
		planC2CD_forw_p = nullptr;
		planC2C_back_p = nullptr;
		planC2CD_back_p = nullptr;
		//cerr << "copy: planc2cd " <<  planC2CD_back_p << endl;
		useThreadedFFTW_p = other.useThreadedFFTW_p;
		nx_p = -1;
		ny_p = -1;
//compiler complains  about fftw_copy_plan ...though the doc says so. uncomment when we get a fftw with it
		if (!useThreadedFFTW_p) {
			nx_p = other.nx_p;
			ny_p = other.ny_p;
            if (other.planC2C_forw_p) makeUnthreadedPlan(nx_p, ny_p, true, false);
            if (other.planC2C_back_p) makeUnthreadedPlan(nx_p, ny_p, false, false);
            if (other.planC2CD_forw_p) makeUnthreadedPlan(nx_p, ny_p, true, true);
            if (other.planC2CD_back_p) makeUnthreadedPlan(nx_p, ny_p, false, true);
	/*
			if (other.planC2C_forw_p)
				planC2C_forw_p = fftwf_copy_plan(other.planC2C_forw_p);
			if (other.planR2C_p)
				planR2C_p = fftwf_copy_plan(other.planR2C_p);
			if (other.planC2CD_forw_p)
				planC2CD_forw_p = fftw_copy_plan(other.planC2CD_back_p);
			if (other.planC2C_back_p)
				planC2C_back_p = fftwf_copy_plan(other.planC2C_back_p);
			if (other.planC2CD_back_p)
				planC2CD_back_p = fftw_copy_plan(other.planC2CD_back_p);
				*/
		}
	}

return *this;
}

  void FFT2D::r2cFFT(Lattice<Complex>& out, Lattice<float>& in){
    
    IPosition shp=in.shape();
    if(shp.nelements() <2)
      throw(AipsError("Lattice has to be 2 dimensional to use FFT2D"));
    long x= in.shape()(0);
    long y=in.shape()(1);
    if(out.shape()(0) < (x/2+1))
      throw(AipsError("out shape has to be x/2+1 in size  for real to complex FFT2D"));
    for(unsigned int k=1; k < shp.nelements(); ++k){
      if(shp(k) != out.shape()(k))
	throw(AipsError("shapes of out lattice does not match in lattice for FFT2D")); 
    }
    long numplanes=shp.product()/x/y;
    IPosition blc(shp.nelements(), 0);
    IPosition shape=in.shape();
   
    for (unsigned int ax=2; ax < shp.nelements(); ++ax)
      shape(ax)=1;
    IPosition outshape=shape;
    outshape(0)=x/2+1;
 
    Array<Complex> arr;
    Array<float> arrf;
    bool isRef;
    bool del;
    bool delf;
    Complex *scr;
    float *scrf;
    
    
    
    for (long n=0; n< numplanes; ++n){
      isRef=out.getSlice(arr, blc, outshape); 
      scr=arr.getStorage(del);
      ///Use this method rather than arrf=in.getSlice(blc,shape) 
      ///as this may be a reference ..the other is a copy always...
      /// can gain 0.8s or so for a 10000x10000 array circa 2016
      in.getSlice( arrf, blc, shape);
      scrf=arrf.getStorage(delf);
      r2cFFT(scr, scrf, x, y);      
      arr.putStorage(scr, del);
      arrf.putStorage(scrf, delf);
      
      if(!isRef){
	out.putSlice(arr, blc);
	
      }
      //Now calculate next plane
       
      bool addNextAx=true;
      for (unsigned int ax=2; ax < shp.nelements(); ++ax){
	if(addNextAx){
	  blc(ax) +=1;
	  addNextAx=false;
	}
	if(blc(ax)> shp(ax)-1){
	  blc(ax)=0;
	  addNextAx=true;
	}
       
      }
      
    }
  }
  void  FFT2D::r2cFFT(Complex*& out,  float*& in, long x, long y){
    if(x%2 != 0 || y%2 != 0)
      throw(AipsError("Programmer error: FFT2D does not deal with odd numbers on x-y plane"));
    fftShift(in, x, y);
    doFFT(out, in, x, y);
    //fft1_p.plan_r2c(IPosition(2,x,y), in, out);
    //fft1_p.r2c(IPosition(2,x,y), in, out);
    //flipArray out is of shape x/2+1, y
    Complex* scr=out;
    Matrix<Complex> tmpo(x/2+1, y/2);
    bool gool;
    Complex* tmpptr=tmpo.getStorage(gool);
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
    for (long jj=0; jj< y/2; ++jj){
      for(long ii=0; ii < (x/2+1); ++ii){
	tmpptr[jj*(x/2+1)+ii]=scr[jj*(x/2+1)+ii];
	scr[jj*(x/2+1)+ii]=scr[(y/2)*(x/2+1)+jj*(x/2+1)+ii];
      }
    }
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
	for (long jj=0; jj< y/2; ++jj){
	  for(long ii=0; ii < x/2; ++ii){
	    scr[(y/2)*(x/2+1)+jj*(x/2+1)+ii]=tmpptr[jj*(x/2+1)+ii];
	  }
	} 

  }
  void FFT2D::c2cFFT(Lattice<Complex>& inout, bool toFreq){
    IPosition shp=inout.shape();
    if(shp.nelements() <2)
      throw(AipsError("Lattice has to be 2 dimensional to use FFT2D"));
    long x= inout.shape()(0);
    long y=inout.shape()(1);
    long numplanes=inout.shape().product()/x/y;
    IPosition blc(inout.shape().nelements(), 0);
    IPosition shape=inout.shape();
    for (unsigned int ax=2; ax < shp.nelements(); ++ax)
      shape(ax)=1;
    Array<Complex> arr;
    bool isRef;
    bool del;
    Complex *scr;

    for (long n=0; n< numplanes; ++n){
      isRef=inout.getSlice(arr, blc, shape); 
      scr=arr.getStorage(del);
      c2cFFT(scr, x, y, toFreq);
      arr.putStorage(scr, del);
      if(!isRef)
	inout.putSlice(arr, blc);
      //Now calculate next plane 
      bool addNextAx=true;
      for (unsigned int ax=2; ax < shp.nelements(); ++ax){
	if(addNextAx){
	  blc(ax) +=1;
	  addNextAx=false;
	}
	if(blc(ax)> shp(ax)-1){
	  blc(ax)=0;
	  addNextAx=true;
	}
       
      }
    }
  }
void FFT2D::c2cFFTInDouble(Lattice<Complex>& inout, bool toFreq){
    IPosition shp=inout.shape();
    if(shp.nelements() <2)
      throw(AipsError("Lattice has to be 2 dimensional to use FFT2D"));
    long x= inout.shape()(0);
    long y=inout.shape()(1);
    long numplanes=inout.shape().product()/x/y;
    IPosition blc(inout.shape().nelements(), 0);
    IPosition shape=inout.shape();
    for (unsigned int ax=2; ax < shp.nelements(); ++ax)
      shape(ax)=1;
    Array<Complex> arr;
    bool isRef;
    bool del, delD;
    Complex *scr;
    DComplex *scrD;
    Array<DComplex> arrD(shape);
    scrD=arrD.getStorage(delD);
    for (long n=0; n< numplanes; ++n){
      isRef=inout.getSlice(arr, blc, shape);
      scr=arr.getStorage(del);
      complexConvert(scrD, scr, (ooLong)shape(0)*(ooLong)shape(1), false); 
      c2cFFT(scrD, x, y, toFreq);
      complexConvert(scrD, scr, (ooLong)shape(0)*(ooLong)shape(1), true); 
      arr.putStorage(scr, del);
      if(!isRef)
	inout.putSlice(arr, blc);
      //Now calculate next plane 
      bool addNextAx=true;
      for (unsigned int ax=2; ax < shp.nelements(); ++ax){
	if(addNextAx){
	  blc(ax) +=1;
	  addNextAx=false;
	}
	if(blc(ax)> shp(ax)-1){
	  blc(ax)=0;
	  addNextAx=true;
	}
       
      }
    }
    arrD.putStorage(scrD, delD);
  }
  void FFT2D::c2cFFT(Lattice<DComplex>& inout, bool toFreq){
    IPosition shp=inout.shape();
    if(shp.nelements() <2)
      throw(AipsError("Lattice has to be 2 dimensional to use FFT2D"));
    long x= inout.shape()(0);
    long y=inout.shape()(1);
    long numplanes=inout.shape().product()/x/y;
    IPosition blc(inout.shape().nelements(), 0);
    IPosition shape=inout.shape();
    for (unsigned int ax=2; ax < shp.nelements(); ++ax)
      shape(ax)=1;
    Array<DComplex> arr;
    bool isRef;
    bool del;
    DComplex *scr;

    for (long n=0; n< numplanes; ++n){
      isRef=inout.getSlice(arr, blc, shape); 
      scr=arr.getStorage(del);
      c2cFFT(scr, x, y, toFreq);
      arr.putStorage(scr, del);
      if(!isRef)
	inout.putSlice(arr, blc);
      //Now calculate next plane 
      bool addNextAx=true;
      for (unsigned int ax=2; ax < shp.nelements(); ++ax){
	if(addNextAx){
	  blc(ax) +=1;
	  addNextAx=false;
	}
	if(blc(ax)> shp(ax)-1){
	  blc(ax)=0;
	  addNextAx=true;
	}
       
      }
    }
  }

  void FFT2D::c2cFFT(Complex*& out, long x, long y, bool toFreq){
    if(x%2 != 0 || y%2 !=0)
      throw(AipsError("Programmer error: FFT2D does not deal with odd numbers on x-y plane"));
    fftShift(out, x, y, true);
    doFFT(out, x, y, toFreq);
    /*Int dim[2]={Int(x), Int(y)};
    if(toFreq){
      
      planC2C_p=fftwf_plan_dft(2, dim,  reinterpret_cast<fftwf_complex *>(out),  reinterpret_cast<fftwf_complex *>(out), FFTW_FORWARD, FFTW_ESTIMATE);
      
      //fft1_p.plan_c2c_forward(IPosition(2, x, y),  out);
    }
    else{
       planC2C_p=fftwf_plan_dft(2, dim,  reinterpret_cast<fftwf_complex *>(out),  reinterpret_cast<fftwf_complex *>(out), FFTW_BACKWARD, FFTW_ESTIMATE);
      //  fft1_p.plan_c2c_backward(IPosition(2, x, y),  out);
    }
    fftwf_execute(planC2C_p);
    */
    fftShift(out, x, y, toFreq);

  }
 void FFT2D::c2cFFT(DComplex*& out, long x, long y, bool toFreq){
    if(x%2 != 0 || y%2 !=0)
      throw(AipsError("Programmer error: FFT2D does not deal with odd numbers on x-y plane"));
    fftShift(out, x, y, true);
    doFFT(out, x, y, toFreq); 
    fftShift(out, x, y, toFreq);

  }
  void FFT2D::doFFT(DComplex*& out, long x, long y, bool toFreq){
    if(useThreadedFFTW_p){
      //Will need to seperate the plan from the execute if we want to run this in multiple threads
      int dim[2]={int(y), int(x)};
      if(toFreq){
	if(!planC2CD_forw_p){
          planC2CD_forw_p=fftw_plan_dft(2, dim,  reinterpret_cast<fftw_complex *>(out),  reinterpret_cast<fftw_complex *>(out), FFTW_FORWARD, FFTW_ESTIMATE);
          fftw_execute(planC2CD_forw_p);
          nx_p=x;
          ny_p=y;
        }
        else{
          if((nx_p != x) || (ny_p !=y)) {
            throw_programmer_error(nx_p, ny_p, x, y, __FILE__, __LINE__);
          }
          fftw_execute_dft(planC2CD_forw_p,  reinterpret_cast<fftw_complex *>(out), reinterpret_cast<fftw_complex *>(out));
        }
	//fft1_p.plan_c2c_forward(IPosition(2, x, y),  out);
      }
      else{
        if(!planC2CD_back_p){
          planC2CD_back_p=fftw_plan_dft(2, dim,  reinterpret_cast<fftw_complex *>(out),  reinterpret_cast<fftw_complex *>(out), FFTW_BACKWARD, FFTW_ESTIMATE);
          fftw_execute(planC2CD_back_p);
          nx_p=x;
          ny_p=y;
        }
        else{
          if((nx_p != x) || (ny_p !=y)) {
            throw_programmer_error(nx_p, ny_p, x, y, __FILE__,  __LINE__);
          }
          fftw_execute_dft(planC2CD_back_p,  reinterpret_cast<fftw_complex *>(out), reinterpret_cast<fftw_complex *>(out));
        }
	//  fft1_p.plan_c2c_backward(IPosition(2, x, y),  out);
      }
    }
    else {
		if (toFreq) {
			if (!planC2CD_forw_p) {
				//makeThreadSafePlan(x, y, planC2CD_forw_p, True);
				throw(AipsError("In this mode run FFT2D::makeUnthreadedPlan before doFFT"));
			}
			if ((nx_p != x) || (ny_p != y)) {
				throw_programmer_error(nx_p, ny_p, x, y, __FILE__, __LINE__);
			}
			fftw_execute_dft(planC2CD_forw_p,
					reinterpret_cast<fftw_complex*>(out),
					reinterpret_cast<fftw_complex*>(out));
		} else {
			if (!planC2CD_back_p) {
				//makeThreadSafePlan(x, y, planC2CD_back_p, False);
				throw(AipsError("In this mode run FFT2D::makeUnthreadedPlan before doFFT"));
			}
			if ((nx_p != x) || (ny_p != y)) {
				throw_programmer_error(nx_p, ny_p, x, y, __FILE__, __LINE__);
			}
			fftw_execute_dft(planC2CD_back_p,
					reinterpret_cast<fftw_complex*>(out),
					reinterpret_cast<fftw_complex*>(out));

		}
	}
  }
   void FFT2D::doFFT(Complex*& out, long x, long y, bool toFreq){
    if(useThreadedFFTW_p){
      //Will need to seperate the plan from the execute if we want to run this in multiple threads
      int dim[2]={int(y), int(x)};
      if(toFreq){
	if(!planC2C_forw_p){
          planC2C_forw_p=fftwf_plan_dft(2, dim,  reinterpret_cast<fftwf_complex *>(out),  reinterpret_cast<fftwf_complex *>(out), FFTW_FORWARD, FFTW_ESTIMATE);
          fftwf_execute(planC2C_forw_p);
          nx_p=x;
          ny_p=y;
          
        }
        else{
          if((nx_p != x) || (ny_p !=y))  {
            throw_programmer_error(nx_p, ny_p, x, y, __FILE__, __LINE__);
          }
          fftwf_execute_dft(planC2C_forw_p, reinterpret_cast<fftwf_complex *>(out),  reinterpret_cast<fftwf_complex *>(out) );
        }
	//fft1_p.plan_c2c_forward(IPosition(2, x, y),  out);
      }
      else{
        if(!planC2C_back_p){
	planC2C_back_p=fftwf_plan_dft(2, dim,  reinterpret_cast<fftwf_complex *>(out),  reinterpret_cast<fftwf_complex *>(out), FFTW_BACKWARD, FFTW_ESTIMATE);
        fftwf_execute(planC2C_back_p);
        nx_p=x;
        ny_p=y;
        }
        else{
          if((nx_p != x) || (ny_p !=y)) {
            throw_programmer_error(nx_p, ny_p, x, y, __FILE__,  __LINE__);
          }
          fftwf_execute_dft(planC2C_back_p, reinterpret_cast<fftwf_complex *>(out),  reinterpret_cast<fftwf_complex *>(out) );
        }
	//  fft1_p.plan_c2c_backward(IPosition(2, x, y),  out);
      }
      
      
    }
    else {
		if (toFreq) {
			if (!planC2C_forw_p) {
				//makeThreadSafePlan(x, y, planC2C_forw_p, True);
				throw(AipsError("In this mode run FFT2D::makeUnthreadedPlan before doFFT"));
			}
			if ((nx_p != x) || (ny_p != y)) {
				throw_programmer_error(nx_p, ny_p, x, y, __FILE__, __LINE__);
			}
			fftwf_execute_dft(planC2C_forw_p,
					reinterpret_cast<fftwf_complex*>(out),
					reinterpret_cast<fftwf_complex*>(out));
		} else {
			if (!planC2C_back_p) {
				//makeThreadSafePlan(x, y, planC2C_back_p, False);
				throw(AipsError("In this mode run FFT2D::makeUnthreadedPlan before doFFT"));
			}
			if ((nx_p != x) || (ny_p != y)) {
				throw_programmer_error(nx_p, ny_p, x, y, __FILE__, __LINE__);
			}
			fftwf_execute_dft(planC2C_back_p,
					reinterpret_cast<fftwf_complex*>(out),
					reinterpret_cast<fftwf_complex*>(out));

		}
	}
  }
  void FFT2D::doFFT(Complex*& out, float*& in, long x, long y){
    if(useThreadedFFTW_p){
      int dim[2]={int(y), int(x)};
      if(!planR2C_p){
        planR2C_p=fftwf_plan_dft_r2c(2, dim,  in, reinterpret_cast<fftwf_complex *>(out), FFTW_ESTIMATE);
      
      //fft1_p.plan_c2c_forward(IPosition(2, x, y),  out);
     
        fftwf_execute(planR2C_p);
        nx_p=x;
        ny_p=y;
      }
      else{
        if((nx_p != x) || (ny_p !=y)) {
            throw_programmer_error(nx_p, ny_p, x, y, __FILE__, __LINE__);
          }
        fftwf_execute_dft_r2c(planR2C_p,  in, reinterpret_cast<fftwf_complex *>(out));
      }
    }
    else{

      throw(AipsError("Not implemented unthreaded plan making for r2c yet"));
    }
  }

  void FFT2D::fftShift(Complex*& s,  long x, long y, bool toFreq){
    ////Lets try our own flip
    
    bool gool;
    Complex* scr=s;
    {
      Matrix<Complex> tmpo(x/2, y/2);
      Complex* tmpptr=tmpo.getStorage(gool);
      ////TEST
	  //omp_set_num_threads(1);
	  /////
	  /*
	    #pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
	    for (Long jj=0; jj< y/2; ++jj){
	    for(Long ii=0; ii < x/2; ++ii){
	    tmpptr[jj*x/2+ii]=scr[(y/2-jj-1)*x+(x/2-ii-1)];
	    scr[(y/2)*x+(jj*x+x/2)+ii]=scr[jj*x+ii];
	    }
	    }
	  */
      float divid=1.0f;
      if(!toFreq)
	divid=1.0f/(float(x)*float(y));
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr, divid)
      for (long jj=0; jj< y/2; ++jj){
	for(long ii=0; ii < x/2; ++ii){
	  tmpptr[jj*x/2+ii]=scr[(y/2)*x+(jj*x+x/2)+ii]*divid;
	  scr[(y/2)*x+(jj*x+x/2)+ii]=scr[jj*x+ii]*divid;
	}
      }
#pragma omp parallel for default(none) firstprivate(x,y, tmpptr, scr)
	  for (long jj=0; jj< y/2; ++jj){
	    for(long ii=0; ii < x/2; ++ii){
	      scr[jj*x+ii]=tmpptr[jj*x/2+ii];
	    }
	  }
#pragma omp parallel for default(none) firstprivate(x,y, tmpptr, scr, divid)
	  for (long jj=0; jj< y/2; ++jj){
	    for(long ii=0; ii < x/2; ++ii){
	      tmpptr[jj*x/2+ii]=scr[(jj*x+x/2)+ii]*divid;
	      scr[(jj*x+x/2)+ii]=scr[(y/2)*x+jj*x+ii]*divid;
	    }
	  }
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
	  for (long jj=0; jj< y/2; ++jj){
	    for(long ii=0; ii < x/2; ++ii){
	      scr[(y/2)*x+jj*x+ii]=tmpptr[jj*x/2+ii];
	    }
	  }
	  tmpo.putStorage(tmpptr, gool);
    }
    
    ////
    
    //if(rot)
    /*{
      
      Matrix<Complex> tmpo(x, y/2);
      Complex* tmpptr=tmpo.getStorage(gool);
      for (Long jj=0; jj< y/2; ++jj){
      for(Long ii=0; ii < x; ++ii){
      tmpptr[jj*x+ii]=scr[(y-jj-1)*x+(x-ii-1)];
      scr[(y-jj-1)*x+(x-ii-1)]=scr[jj*x+ii];
      }
      }
      for (Long jj=0; jj< y/2; ++jj){
      for(Long ii=0; ii < x; ++ii){
      scr[jj*x+ii]= tmpptr[jj*x+ii];
      }
      }
      }*/
    
    
    

  }

void FFT2D::fftShift(DComplex*& s,  long x, long y, bool toFreq){
    ////Lets try our own flip
    
    bool gool;
    DComplex* scr=s;
    {
      Matrix<DComplex> tmpo(x/2, y/2);
      DComplex* tmpptr=tmpo.getStorage(gool);
      ////TEST
	  //omp_set_num_threads(1);
	  /////
	  /*
	    #pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
	    for (Long jj=0; jj< y/2; ++jj){
	    for(Long ii=0; ii < x/2; ++ii){
	    tmpptr[jj*x/2+ii]=scr[(y/2-jj-1)*x+(x/2-ii-1)];
	    scr[(y/2)*x+(jj*x+x/2)+ii]=scr[jj*x+ii];
	    }
	    }
	  */
      double divid=1.0f;
      if(!toFreq)
	divid=1.0f/(double(x)*double(y));
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr, divid)
      for (long jj=0; jj< y/2; ++jj){
	for(long ii=0; ii < x/2; ++ii){
	  tmpptr[jj*x/2+ii]=scr[(y/2)*x+(jj*x+x/2)+ii]*divid;
	  scr[(y/2)*x+(jj*x+x/2)+ii]=scr[jj*x+ii]*divid;
	}
      }
#pragma omp parallel for default(none) firstprivate(x,y, tmpptr, scr)
	  for (long jj=0; jj< y/2; ++jj){
	    for(long ii=0; ii < x/2; ++ii){
	      scr[jj*x+ii]=tmpptr[jj*x/2+ii];
	    }
	  }
#pragma omp parallel for default(none) firstprivate(x,y, tmpptr, scr, divid)
	  for (long jj=0; jj< y/2; ++jj){
	    for(long ii=0; ii < x/2; ++ii){
	      tmpptr[jj*x/2+ii]=scr[(jj*x+x/2)+ii]*divid;
	      scr[(jj*x+x/2)+ii]=scr[(y/2)*x+jj*x+ii]*divid;
	    }
	  }
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
	  for (long jj=0; jj< y/2; ++jj){
	    for(long ii=0; ii < x/2; ++ii){
	      scr[(y/2)*x+jj*x+ii]=tmpptr[jj*x/2+ii];
	    }
	  }
	  tmpo.putStorage(tmpptr, gool);
    }
    
    ////
    
    //if(rot)
    /*{
      
      Matrix<Complex> tmpo(x, y/2);
      Complex* tmpptr=tmpo.getStorage(gool);
      for (Long jj=0; jj< y/2; ++jj){
      for(Long ii=0; ii < x; ++ii){
      tmpptr[jj*x+ii]=scr[(y-jj-1)*x+(x-ii-1)];
      scr[(y-jj-1)*x+(x-ii-1)]=scr[jj*x+ii];
      }
      }
      for (Long jj=0; jj< y/2; ++jj){
      for(Long ii=0; ii < x; ++ii){
      scr[jj*x+ii]= tmpptr[jj*x+ii];
      }
      }
      }*/
    
    
    

  }
  void FFT2D::fftShift(float*& s,  long x, long y){
    ////Lets try our own flip
      
    bool gool;
    float* scr=s;
    Matrix<float> tmpo(x/2, y/2);
    float* tmpptr=tmpo.getStorage(gool);
    ////TEST
    //omp_set_num_threads(1);
    /////
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
    for (long jj=0; jj< y/2; ++jj){
      for(long ii=0; ii < x/2; ++ii){
	tmpptr[jj*x/2+ii]=scr[(y/2)*x+(jj*x+x/2)+ii];
	scr[(y/2)*x+(jj*x+x/2)+ii]=scr[jj*x+ii];
      }
    }
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
    for (long jj=0; jj< y/2; ++jj){
      for(long ii=0; ii < x/2; ++ii){
	scr[jj*x+ii]=tmpptr[jj*x/2+ii];
      }
    }
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
    for (long jj=0; jj< y/2; ++jj){
      for(long ii=0; ii < x/2; ++ii){
	tmpptr[jj*x/2+ii]=scr[(jj*x+x/2)+ii];
	scr[(jj*x+x/2)+ii]=scr[(y/2)*x+jj*x+ii];
      }
    }
#pragma omp parallel for default(none) firstprivate(x, y, tmpptr, scr)
    for (long jj=0; jj< y/2; ++jj){
      for(long ii=0; ii < x/2; ++ii){
	scr[(y/2)*x+jj*x+ii]=tmpptr[jj*x/2+ii];
      }
    }
    

    
  }
  void FFT2D::complexConvert(DComplex*& scrD, Complex*& scr,  const ooLong len, const bool down){
    if(down){
      for(ooLong k=0; k< len; ++k){
	scr[k]=(Complex)(scrD[k]);
      }
    }
    else{
      for(ooLong k=0; k< len; ++k){
	scrD[k]=(DComplex)(scr[k]);
      }
    }
  }
  std::tuple<long, long> FFT2D::getShape() { 
      
      return std::make_tuple(nx_p, ny_p); 
  }
  

} //# NAMESPACE CASA - END
