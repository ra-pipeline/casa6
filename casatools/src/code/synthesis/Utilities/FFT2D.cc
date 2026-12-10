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
using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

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

  FFT2D::FFT2D(bool useFFTW):planC2C_forw_p(nullptr),planC2C_back_p(nullptr), planR2C_p(nullptr), planC2CD_forw_p(nullptr), planC2CD_back_p(nullptr),  useFFTW_p(useFFTW), wsave_p(0), lsav_p(0), nx_p(-1), ny_p(-1) {
    if(useFFTW_p){
      int numThreads=HostInfo::numCPUs(true);
#ifdef _OPENMP
      numThreads=omp_get_max_threads();
#endif      
      fftwf_init_threads();
      fftwf_plan_with_nthreads(numThreads);
      ///For double precision
      fftw_init_threads();
      fftw_plan_with_nthreads(numThreads);
    }
   
  }
  FFT2D::~FFT2D(){
    if(useFFTW_p){
      if(planC2CD_forw_p)
        fftw_destroy_plan(planC2CD_forw_p);
      if(planC2C_forw_p)
        fftwf_destroy_plan(planC2C_forw_p);
      if(planR2C_p)
         fftwf_destroy_plan(planR2C_p);
      if(planC2CD_back_p)
        fftw_destroy_plan(planC2CD_back_p);
      if(planC2C_back_p)
        fftwf_destroy_plan(planC2C_back_p);
      ////Have to leak the cleanup part as it is thread unsafe to perform this, see CAS-12486
      // fftw_cleanup_threads();
      // fftw_cleanup();
      // fftwf_cleanup_threads();
      // fftwf_cleanup();

      planC2CD_forw_p=nullptr;
      planC2C_forw_p=nullptr;
      planC2CD_back_p=nullptr;
      planC2C_back_p=nullptr;
    }
  }

  FFT2D& FFT2D::operator=(const FFT2D& other){
    if(this != &other){
      /*planC2C_forw_p=other.planC2C_forw_p;
      planR2C_p=other.planR2C_p;
      planC2CD_forw_p=other.planC2CD_forw_p;
      planC2C_back_p=other.planC2C_back_p;
      planC2CD_back_p=other.planC2CD_back_p;
      */
      planC2C_forw_p=nullptr;
      planR2C_p=nullptr;
      planC2CD_forw_p=nullptr;
      planC2C_back_p=nullptr;
      planC2CD_back_p=nullptr;
      //cerr << "copy: planc2cd " <<  planC2CD_back_p << endl;
      useFFTW_p=other.useFFTW_p;
      wsave_p.resize(other.wsave_p.size());
      wsave_p=other.wsave_p;
      lsav_p=other.lsav_p;
      nx_p=-1;
      ny_p=-1;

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
    if(useFFTW_p){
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
    else{
      throw(AipsError("Double precision FFT with FFTPack is not implemented"));
    }
  }
   void FFT2D::doFFT(Complex*& out, long x, long y, bool toFreq){
    if(useFFTW_p){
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
    else{
      int ier;
      int x1=int(x);
      int y1=int(y);
      if(wsave_p.size()==0){
	wsave_p.resize(2*x1*y1+15);
	lsav_p=2*x1*y1+15;
	float *wsaveptr=wsave_p.data();
	FFTPack::cfft2i(x1, y1, wsaveptr, lsav_p, ier);
      }
      std::vector<float> work(2*x1*y1);
      int lenwrk=2*x1*y1;
      float* workptr=work.data();
      float* wsaveptr=wsave_p.data();
      if(toFreq)
	FFTPack::cfft2f(x1, x1, y1, out, wsaveptr, lsav_p, workptr, lenwrk, ier);
      else
	FFTPack::cfft2b(x1, x1, y1, out, wsaveptr, lsav_p, workptr, lenwrk, ier);
    }
  }
  void FFT2D::doFFT(Complex*& out, float*& in, long x, long y){
    if(useFFTW_p){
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
      /*
      Int ier;
      Int x1=Int(x);
      Int y1=Int(y);
      if(wsave_p.size()==0){
	wsave_p.resize(2*x1*y1+15);
	lsav_p=2*x1*y1+15;
	Float *wsaveptr=wsave_p.data();
	FFTPack::cfft2i(x1, y1, wsaveptr, lsav_p, ier);
      }
      std::vector<Float> work(2*x1*y1);
      Int lenwrk=2*x1*y1;
      Float* workptr=work.data();
      Float* wsaveptr=wsave_p.data();
      if(toFreq)
	FFTPack::cfft2f(x1, y1, x1, out, wsaveptr, lsav_p, workptr, lenwrk, ier);
      else
	FFTPack::cfft2b(x1, y1, x1, out, wsaveptr, lsav_p, workptr, lenwrk, ier);
      */
      throw(AipsError("Not implemented FFTPack r2c yet"));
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
