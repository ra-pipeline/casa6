//# Copyright (C) 1997-2010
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
//# $Id:  $WSMatrixCleaner.cc

// Same include list as in MatrixCleaner.cc
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/MatrixMath.h>
//#include <casa/Arrays/ArrayIO.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/Containers/Record.h>

#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/casa/Arrays/Slicer.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/casa/OS/HostInfo.h>
#include <casacore/casa/Arrays/ArrayError.h>
#include <casacore/casa/Arrays/ArrayIter.h>
#include <casacore/casa/Arrays/VectorIter.h>

#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/Fallible.h>

#include <casacore/casa/BasicSL/Constants.h>

#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <synthesis/MeasurementEquations/MatrixCleaner.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <synthesis/TransformMachines2/Utils.h>
#include <casacore/coordinates/Coordinates/TabularCoordinate.h>

#ifdef _OPENMP
#include <omp.h>
#endif

// Additional include files
#include <algorithm>
#include <chrono>
#include <fstream>
#include <cstdio>

#include <synthesis/MeasurementEquations/WSMatrixCleaner.h>

//for gsl bfgs
//#include <synthesis/MeasurementEquations/gslobjfunc.h>
// for gsl
//using Eigen::VectorXd;

// for alglib
#include <synthesis/MeasurementEquations/ws_objfunc_alglib.h>
using namespace alglib;

using namespace casacore;
using namespace std::chrono;
namespace casa { //# NAMESPACE CASA - BEGIN
WSMatrixCleaner::WSMatrixCleaner():
  MatrixCleaner(),
  itsInitGaussianScaleSizes(0),
  itsInitMoffatWidth(0),
  itsInitMoffatPower(0),
  //itsAspScaleSizes(0),
  //itsAspAmplitude(0),
  itsNInitScales(5),
  itsPsfWidth(0.0),
  itsSwitchedToHogbom(false),
  itsNumHogbomIter(0),
  itsNthHogbom(0),
  itsOptimumScalei(0),
  itsOptimumScalej(0),
  itsOptimumGaussianScaleSize(0.0),
  itsPeakResidual(1000.0), // temp. should this be changed to MAX?
  itsPrevPeakResidual(0.0),
  itsOrigDirty( ),
  itsFusedThreshold(0.0),
  itsNumNoChange(0),
  itsBinSizeForSumFlux(4),
  itsUserLargestScale(-1.0),
  itsGaussianWidth(0.0),
  itsMoffatWidth(0.0),
  itsMoffatPower(0.0),
  itsOptimumMoffatWidth(0.0),
  itsOptimumMoffatPower(0.0),
  itsStrengthOptimumMoffat(0.0)
{
  itsInitScales.resize(0);
  itsInitScaleXfrs.resize(0);
  itsDirtyConvInitScales.resize(0);
  itsInitScaleMasks.resize(0);
  itsNumIterNoGoodAspen.resize(0);
  //itsAspCenter.resize(0);
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);
  //itsPrevAspActiveSet.resize(0);
  //itsPrevAspAmplitude.resize(0);
  itsUsedMemoryMB = double(HostInfo::memoryUsed()/2014);
  itsNormMethod = casa::refim::SynthesisUtils::getenv("ASP_NORM", itsDefaultNorm);
}

WSMatrixCleaner::~WSMatrixCleaner()
{
  destroyAspScales();
  destroyInitMasks();
  destroyInitScales();
  if(!itsMask.null())
    itsMask=0;
}

Bool WSMatrixCleaner::setwscontrol(const Int niter,
           const Float gain,
           const Quantity& aThreshold,
           const Quantity& fThreshold)
{
  itsMaxNiter=niter;
  itsGain=gain;
  itsThreshold=aThreshold;
  itsFracThreshold=fThreshold;
  return true;
}

// Do the clean as set up
Int WSMatrixCleaner::wsclean(Matrix<Float>& model,
                         Bool /*showProgress*/)
{
  AlwaysAssert(model.shape()==itsDirty->shape(), AipsError);

  LogIO os(LogOrigin("WSMatrixCleaner", "aspclean()", WHERE));
  os << LogIO::NORMAL1 << "Asp clean algorithm" << LogIO::POST;


  //Int scale;

  AlwaysAssert(itsScalesValid, AipsError);
  //no need to use all cores if possible
  Int nth = itsNscales;
#ifdef _OPENMP

    nth = min(nth, omp_get_max_threads());

#endif

  // Define a subregion for the inner quarter. No longer used
  /*IPosition blcDirty(model.shape().nelements(), 0);
  IPosition trcDirty(model.shape()-1);

  if(!itsMask.null())
  {
    os << "Cleaning using given mask" << LogIO::POST;
    if (itsMaskThreshold < 0)
    {
        os << LogIO::NORMAL
           << "Mask thresholding is not used, values are interpreted as weights"
           <<LogIO::POST;
    }
    else
    {
      // a mask that does not allow for clean was sent
      if(noClean_p)
        return 0;

      os << LogIO::NORMAL
         << "Cleaning pixels with mask values above " << itsMaskThreshold
         << LogIO::POST;
    }

    Int nx=model.shape()(0);
    Int ny=model.shape()(1);

    AlwaysAssert(itsMask->shape()(0)==nx, AipsError);
    AlwaysAssert(itsMask->shape()(1)==ny, AipsError);
    Int xbeg=nx-1;
    Int ybeg=ny-1;
    Int xend=0;
    Int yend=0;
    for (Int iy=0;iy<ny;iy++)
    {
      for (Int ix=0;ix<nx;ix++)
      {
        if((*itsMask)(ix,iy)>0.000001)
        {
          xbeg=min(xbeg,ix);
          ybeg=min(ybeg,iy);
          xend=max(xend,ix);
          yend=max(yend,iy);
        }
      }
    }

    if (!itsIgnoreCenterBox) // this is false
    {
      if((xend - xbeg)>nx/2)
      {
        xbeg=nx/4-1; //if larger than quarter take inner of mask
        os << LogIO::WARN << "Mask span over more than half the x-axis: Considering inner half of the x-axis"  << LogIO::POST;
      }
      if((yend - ybeg)>ny/2)
      {
        ybeg=ny/4-1;
        os << LogIO::WARN << "Mask span over more than half the y-axis: Considering inner half of the y-axis" << LogIO::POST;
      }
      xend=min(xend,xbeg+nx/2-1);
      yend=min(yend,ybeg+ny/2-1);
    }

    blcDirty(0)=xbeg;
    blcDirty(1)=ybeg;
    trcDirty(0)=xend;
    trcDirty(1)=yend;
  }
  else
  {
    if (itsIgnoreCenterBox) {
      os << LogIO::NORMAL << "Cleaning entire image" << LogIO::POST;
      os << LogIO::NORMAL1 << "as per MF/WF" << LogIO::POST; // ???
    }
    else {
      os << "Cleaning inner quarter of the image" << LogIO::POST;
      for (Int i=0;i<Int(model.shape().nelements());i++)
      {
        blcDirty(i)=model.shape()(i)/4;
        trcDirty(i)=blcDirty(i)+model.shape()(i)/2-1;
        if(trcDirty(i)<0)
          trcDirty(i)=1;
      }
    }
  }
  LCBox centerBox(blcDirty, trcDirty, model.shape());*/

  // Start the iteration
  Float totalFlux=0.0;
  Int converged=0;
  Int stopPointModeCounter = 0;
  Float tmpMaximumResidual = 0.0;
  Float minMaximumResidual = 1000.0;
  Float initRMSResidual = 1000.0;
  float initModelFlux = 0.0;

  os <<LogIO::NORMAL3<< "Starting iteration"<< LogIO::POST;
  vector<Float> tempScaleSizes;
  itsIteration = itsStartingIter; // 0

  Matrix<Float> itsScale0 = Matrix<Float>(psfShape_p);
  Matrix<Complex>itsScaleXfr0 = Matrix<Complex> ();

  Matrix<Float> itsScale = Matrix<Float>(psfShape_p);
  Matrix<Complex>itsScaleXfr = Matrix<Complex> ();

  // Define a subregion so that the peak is centered
  IPosition support(model.shape());
  support(0) = max(Int(itsInitGaussianScaleSizes[itsNInitScales-1] + 0.5), support(0));
  support(1) = max(Int(itsInitGaussianScaleSizes[itsNInitScales-1] + 0.5), support(1));
  // genie temp
  //support(0) = max(Int(300 + 0.5), support(0));
  //support(1) = max(Int(300 + 0.5), support(1));
  IPosition inc(model.shape().nelements(), 1);

  // get init peakres
  // this is important so we have correct peakres for each channel in cube imaging
  Float maxVal=0;
  IPosition posmin((*itsDirty).shape().nelements(), 0);
  Float minVal=0;
  IPosition posmax((*itsDirty).shape().nelements(), 0);
  minMaxMasked(minVal, maxVal, posmin, posmax, (*itsDirty), itsInitScaleMasks[0][0]);
  itsPeakResidual = (fabs(maxVal) > fabs(minVal)) ? fabs(maxVal) : fabs(minVal);

  vector<Float> vecItsStrengthOptimum;
  vector<Float> vecItsOptimumScaleSize;
  vecItsStrengthOptimum.clear();
  vecItsOptimumScaleSize.clear();

  // calculate rms residual
  float rms = 0.0;
  // should be masked
  int num = int((trcDirty(0) -blcDirty(0))* (trcDirty(1) - blcDirty(1))); 
  for (int j = blcDirty(1); j <= trcDirty(1); ++j)
  {
    for (int i = blcDirty(0); i <= trcDirty(0); ++i)
    {
      rms += pow((*itsDirty)(i, j), 2);
    }
  }
  rms = rms / num;
  initRMSResidual = rms;
  //os << LogIO::NORMAL3 << "initial rms residual " << initRMSResidual << LogIO::POST;

  initModelFlux = sum(model); 
  //os << LogIO::NORMAL3 << "initial model flux " << initModelFlux << LogIO::POST; 

  for (Int ii = itsStartingIter; ii < itsMaxNiter; ii++)
  {
    //cout << "cur iter " << itsIteration << " max iter is "<< itsMaxNiter << endl;
    itsIteration++;

    // calculate rms residual
    rms = 0.0;
    for (int j = blcDirty(1); j <= trcDirty(1); ++j)
    {
      for (int i = blcDirty(0); i <= trcDirty(0); ++i)
      {
        rms += pow((*itsDirty)(i, j), 2);
      }
    }
    rms = rms / num;

    // make single optimized scale image
    os << LogIO::NORMAL3 << "Making optimized scale " << itsOptimumGaussianScaleSize << ", " << itsOptimumMoffatWidth;
    os << LogIO::NORMAL3 << ", " <<  itsOptimumMoffatPower << " at location " << itsPositionOptimum << LogIO::POST;

    if (itsSwitchedToHogbom)
    {
      makeScaleImage(itsScale0, 0.0, itsStrengthOptimum, itsPositionOptimum, 0.0, 0.0, itsStrengthOptimumMoffat);
    	itsScale = 0.0;
    	//itsScale = itsScale0 * (*itsDirty)(itsPositionOptimum); //handled earlier already
      itsScale = itsScale0;
      cout << "In Hogbom, peakres " << (*itsDirty)(itsPositionOptimum) << " strengthOpt " << itsStrengthOptimum << " " << itsStrengthOptimumMoffat << endl;
    	itsScaleXfr.resize();
      //itsScaleXfr = itsScaleXfr0;
      fft.fft0(itsScaleXfr, itsScale);
      vecItsStrengthOptimum.push_back(itsStrengthOptimum);
      vecItsOptimumScaleSize.push_back(0);
    }
    else
    {
      makeScaleImage(itsScale, itsOptimumGaussianScaleSize, itsStrengthOptimum, itsPositionOptimum, itsOptimumMoffatWidth, itsOptimumMoffatPower, itsStrengthOptimumMoffat);
      itsScaleXfr.resize();
      fft.fft0(itsScaleXfr, itsScale);
      vecItsStrengthOptimum.push_back(itsStrengthOptimum);
      vecItsOptimumScaleSize.push_back(itsOptimumGaussianScaleSize);
    }

    // trigger hogbom when
    // (1) itsStrengthOptimum is small enough & peakres rarely changes or itsPeakResidual is small enough
    // (2) peakres rarely changes
    if (itsNormMethod == 1) // only Norm Method 1 needs hogbom for speedup
    {
      /*if(!itsSwitchedToHogbom && (abs(itsPeakResidual) < itsFusedThreshold
         || ((abs(itsStrengthOptimum) < (5e-4 * itsFusedThreshold)) && (itsNumNoChange >= 2))))
      	// 5e-4 is a experimental number here assuming under that threshold itsStrengthOptimum is too small to take affect.
      {
  	    os << LogIO::NORMAL3 << "Switch to hogbom b/c peak residual or optimum strength is small enough: " << itsFusedThreshold << LogIO::POST;
  	    
        bool runlong = false;
        
        //option 1: use rms residual to detect convergence
        if (initRMSResidual > rms && initRMSResidual/rms < 1.5)
        {
          runlong = true;
          os << LogIO::NORMAL3 << "Run hogbom for longer iterations b/c it's approaching convergence. initial rms " << initRMSResidual << " rms " << rms << LogIO::POST;
        }
        //option 2: use model flux to detect convergence
        /*float modelFlux = 0.0;
        modelFlux = sum(model);
        if (initModelFlux != 0 && (abs(initModelFlux - modelFlux)/initModelFlux < 0.01))
        {
          runlong = true;
          os << LogIO::NORMAL3 << "Run hogbom for longer iterations b/c it's approaching convergence. init model flux " << initModelFlux << " model flux " << modelFlux << LogIO::POST;
        }* /

        switchedToHogbom(runlong);

        if (itsNumNoChange >= 2)
          itsNumNoChange = 0;
      }*/
      if (!itsSwitchedToHogbom && itsNumNoChange >= 2)
      {
        os << LogIO::NORMAL3 << "Switched to hogbom at iteration "<< ii << " b/c peakres rarely changes" << LogIO::POST;
        itsNumNoChange = 0;

        os << LogIO::NORMAL3 << "total flux " << totalFlux << " model flux " << sum(model) << LogIO::POST; 
        bool runlong = false;

        //option 1: use rms residual to detect convergence
        if (initRMSResidual > rms && initRMSResidual/rms < 1.5)
        {
          runlong = true;
          os << LogIO::NORMAL3 << "Run hogbom for longer iterations b/c it's approaching convergence. initial rms " << initRMSResidual << " rms " << rms << LogIO::POST;
        }
        //option 2: use model flux to detect convergence
        /*float modelFlux = 0.0;
        modelFlux = sum(model);
        if (initModelFlux != 0 && (abs(initModelFlux - modelFlux)/initModelFlux < 0.01))
        {
          runlong = true;
          os << LogIO::NORMAL3 << "Run hogbom for longer iterations b/c it's approaching convergence. init model flux " << initModelFlux << " model flux " << modelFlux << LogIO::POST;
        }*/

        switchedToHogbom(runlong);
      }
    }

    if (!itsSwitchedToHogbom)
    {
	    if (itsNumIterNoGoodAspen.size() >= 10)
	  	  itsNumIterNoGoodAspen.pop_front(); // only track the past 10 iters
	    if (itsOptimumGaussianScaleSize == 0)
	      itsNumIterNoGoodAspen.push_back(1); // Zhang 2018 fused-Asp approach
	    else
	      itsNumIterNoGoodAspen.push_back(0);
    }

    // Now add to the total flux
    totalFlux = totalFlux + (itsStrengthOptimum*itsGain + itsStrengthOptimumMoffat*itsGain);
    itsTotalFlux = totalFlux;

    if(ii == itsStartingIter)
    {
      itsMaximumResidual = abs(itsPeakResidual);
      tmpMaximumResidual = itsMaximumResidual;
      os <<LogIO::NORMAL3 << "Initial maximum residual is " << itsMaximumResidual;
      if( !itsMask.null() )
        os <<LogIO::NORMAL3 << " within the mask ";

      os <<LogIO::NORMAL3 << LogIO::POST;
    }

    //save the min peak residual
    if (abs(minMaximumResidual) > abs(itsPeakResidual))
      minMaximumResidual = abs(itsPeakResidual);

    // Various ways of stopping:
    //    0. stop if below cycle threshold.- same as MS-Clean
    if (abs(itsPeakResidual) < threshold())
    {
      os << "Reached stopping threshold " << threshold() << " at iteration "<<
            ii << LogIO::POST;
      os << "peakres is " << abs(itsPeakResidual) << LogIO::POST;
      converged = 1;
      itsSwitchedToHogbom = false;
      os << LogIO::NORMAL3 << "final rms residual " << rms << ", model flux " << sum(model) << LogIO::POST; 
     
      break;
    }
    //    1. stop if below threshold. 1e-6 is an experimental number
    /*if (abs(itsStrengthOptimum) < (1e-6 * itsFusedThreshold))
    {
    	//cout << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<< ii << endl;
      os << LogIO::NORMAL3 << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<<
            ii << LogIO::POST;
      os <<LogIO::NORMAL3 << "Optimum flux is " << abs(itsStrengthOptimum) << LogIO::POST;
      converged = 1;
      itsSwitchedToHogbom = false;
      os << LogIO::NORMAL3 << "final rms residual " << rms << ", modelflux " << sum(model) << LogIO::POST; 

      break;
    }*/
    //    2. negatives on largest scale?
    if ((itsNscales > 1) && itsStopAtLargeScaleNegative &&
    	  (itsOptimumScalei == (itsNInitScales - 1) || itsOptimumScalej == (itsNInitScales - 1)) &&
        itsStrengthOptimum < 0.0)

    {
      os <<LogIO::NORMAL3 << "Reached negative on largest scale" << LogIO::POST;
      converged = -2;
      break;
    }
    //  3. stop point mode at work
    if (itsStopPointMode > 0)
    {
      if (itsOptimumScalei == 0 || itsOptimumScalej == 0)
        stopPointModeCounter++;
      else
        stopPointModeCounter = 0;

      if (stopPointModeCounter >= itsStopPointMode)
      {
        os <<LogIO::NORMAL3 << "Cleaned " << stopPointModeCounter <<
          " consecutive components from the smallest scale, stopping prematurely"
           << LogIO::POST;
        itsDidStopPointMode = true;
        converged = -1;
        break;
      }
    }
    //4. Diverging large scale
    //If actual value is 50% above the maximum residual. ..good chance it will not recover at this stage
    /*if(((abs(itsStrengthOptimum)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0))
       && !(itsStopAtLargeScaleNegative))
    {
      cout << "Diverging due to large scale?" << endl;
      os <<LogIO::NORMAL3 << "Diverging due to large scale?" << LogIO::POST;
      os <<LogIO::NORMAL3 << "itsStrengthOptimum " << itsStrengthOptimum << " tmp " << tmpMaximumResidual << LogIO::POST;
       //clean is diverging most probably due to the large scale
      converged=-2;
      break;
    }*/
    //5. Diverging for some other reason; may just need another CS-style reconciling
    if((abs(itsStrengthOptimum)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0) ||
       (abs(itsPeakResidual)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0) ||
       (abs(itsPeakResidual)-abs(minMaximumResidual)) > (abs(minMaximumResidual)/2.0))
    {
      os << LogIO::NORMAL3 << "Diverging due to unknown reason" << LogIO::POST;
      os << LogIO::NORMAL3 << "tmpMaximumResidual " << abs(tmpMaximumResidual) << " itsStrengthOptimum " << abs(itsStrengthOptimum) << " itsPeakResidual " << abs(itsPeakResidual) << LogIO::POST;
      os << LogIO::NORMAL3 << "minMaximumResidual " << abs(minMaximumResidual) << LogIO::POST;

      converged=-3;
      itsSwitchedToHogbom = false;
      os << LogIO::NORMAL3 << "final rms residual " << rms << ", modelflux " << sum(model) << LogIO::POST;

      break;
    }

    if (itsIteration == itsStartingIter + 1)
      os <<LogIO::NORMAL3 << "iteration    MaximumResidual   CleanedFlux" << LogIO::POST;
    if ((itsIteration % (itsMaxNiter/10 > 0 ? itsMaxNiter/10 : 1)) == 0)
    {
      //Good place to re-up the fiducial maximum residual
      //tmpMaximumResidual=abs(itsStrengthOptimum);
      os <<LogIO::NORMAL3 << itsIteration <<"      "<< abs(itsPeakResidual) <<"      "
         << totalFlux <<LogIO::POST;
    }


    IPosition blc(itsPositionOptimum - support/2);
    IPosition trc(itsPositionOptimum + support/2 - 1);
    // try 2.5 sigma
    /*Int sigma5 = (Int)(5 * itsOptimumScaleSize / 2);
    IPosition blc(itsPositionOptimum - sigma5);
    IPosition trc(itsPositionOptimum + sigma5 -1);*/

    LCBox::verify(blc, trc, inc, model.shape());
    IPosition blcPsf(blc);
    IPosition trcPsf(trc);
    //blcDirty = blc;  // update blcDirty/trcDirty is bad for Asp
    //trcDirty = trc;

    // Update the model image
    Matrix<Float> modelSub = model(blc, trc);
    Float scaleFactor;
    // scaleFactor = itsGain * itsStrengthOptimum; // itsStrengthOptimum is embedded in itsScale now
    scaleFactor = itsGain;
    Matrix<Float> scaleSub = (itsScale)(blcPsf,trcPsf);
    cout << "before: modelSub optPos " << modelSub(itsPositionOptimum) << endl;
    modelSub += scaleFactor * scaleSub;
    cout << "after: modelSub optPos " << modelSub(itsPositionOptimum) << endl;

    // Now update the residual image
    // PSF * model
    Matrix<Complex> cWork;
    cWork = ((*itsXfr)*(itsScaleXfr)); //Asp's
    Matrix<Float> itsPsfConvScale = Matrix<Float>(psfShape_p);
    fft.fft0(itsPsfConvScale, cWork, false);
    fft.flip(itsPsfConvScale, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
    Matrix<Float> psfSub = (itsPsfConvScale)(blcPsf, trcPsf);
    Matrix<Float> dirtySub=(*itsDirty)(blc,trc);

    //debug info
    float maxvalue;
    IPosition peakpos;
    findMaxAbs(psfSub, maxvalue, peakpos);
    cout << "blcDirty " << blcDirty << " trcDirty " << trcDirty << endl;
    cout << "blc " << blc << " trc " << trc << endl;
    cout << "psfSub pos " << peakpos << " maxval " << psfSub(peakpos) << endl;
    cout << "dirtySub pos " << peakpos << " val " << dirtySub(peakpos) << endl;
    findMaxAbs(itsPsfConvScale, maxvalue, peakpos);
    cout << "itsPsfConvScale pos " << peakpos << " maxval " << itsPsfConvScale(peakpos) << endl;
    cout << "itsDirty pos " << peakpos << " val " << (*itsDirty)(peakpos) << endl;
    findMaxAbs(dirtySub, maxvalue, peakpos);
    cout << "dirtySub pos " << peakpos << " maxval " << dirtySub(peakpos) << endl;
    findMaxAbs((*itsDirty), maxvalue, peakpos);
    cout << "itsDirty pos " << peakpos << " maxval " << (*itsDirty)(peakpos) << endl;
    cout << "itsPositionOptimum " << itsPositionOptimum << endl;
    cout << " maxPsfSub " << max(fabs(psfSub)) << " maxPsfConvScale " << max(fabs(itsPsfConvScale)) << " itsGain " << itsGain << endl;
    
    os <<LogIO::NORMAL3 << "itsStrengthOptimum " << itsStrengthOptimum << LogIO::POST;
    cout << "before: itsDirty optPos " << (*itsDirty)(itsPositionOptimum) << endl;
    cout << "itsPsfConvScale optPos " << itsPsfConvScale(itsPositionOptimum) << endl;

    // subtract the peak that we found from the dirty image
    dirtySub -= scaleFactor * psfSub;


    // update peakres
    itsPrevPeakResidual = itsPeakResidual;
    maxVal=0;
    posmin = 0;
    minVal=0;
    posmax = 0;
    minMaxMasked(minVal, maxVal, posmin, posmax, (*itsDirty), itsInitScaleMasks[0][0]);
    itsPeakResidual = (fabs(maxVal) > fabs(minVal)) ? fabs(maxVal) : fabs(minVal);
    os <<LogIO::NORMAL3 << "current peakres " << itsPeakResidual << LogIO::POST;
    cout << "after: itsDirty optPos " << (*itsDirty)(itsPositionOptimum) << endl;

    if (!itsSwitchedToHogbom &&
        (fabs(itsPeakResidual - itsPrevPeakResidual) < 1e-4)) //peakres rarely changes
      itsNumNoChange += 1;
    

    // If we switch to hogbom (i.e. only have 0 scale size),
    // we still need to do the following Aspen update to get the new optimumStrength
    if (itsSwitchedToHogbom)
    {
      if (itsNumHogbomIter == 0)
      {
        itsSwitchedToHogbom = false;

        os << LogIO::NORMAL3 << "switched back to Asp." << LogIO::POST;

        //option 1: use rms residual to detect convergence
        if (!(initRMSResidual > rms && initRMSResidual/rms < 1.5))
        {
          os << "Reached convergence at iteration "<< ii << " b/c hogbom finished" << LogIO::POST;
          converged = 1;
          os << LogIO::NORMAL3 << "initial rms " << initRMSResidual << " final rms residual " << rms << LogIO::POST; 

          break;
        }
        //option 2: use model flux to detect convergence
        /*float modelFlux = 0.0;
        modelFlux = sum(model);
        if (!(initModelFlux != 0 && (abs(initModelFlux - modelFlux)/initModelFlux < 0.01)))
        {
          os << "Reached convergence at iteration "<< ii << " b/c hogbom finished" << LogIO::POST;
          converged = 1;
          os << LogIO::NORMAL3 << "initial model flux " << initModelFlux << " final model flux " << modelFlux << LogIO::POST; 

          break;
        }*/
      }
      else
        itsNumHogbomIter -= 1;
    }

    tempScaleSizes.clear();
    tempScaleSizes = getActiveSetAspen();
    tempScaleSizes.push_back(0.0); // put 0 scale
    defineAspScales(tempScaleSizes);
  }
  // End of iteration

   vector<Float> sumFluxByBins(itsBinSizeForSumFlux,0.0);
   vector<Float> rangeFluxByBins(itsBinSizeForSumFlux+1,0.0);

   getFluxByBins(vecItsOptimumScaleSize,vecItsStrengthOptimum,itsBinSizeForSumFlux,sumFluxByBins,rangeFluxByBins);



  os << " The number of bins for collecting the sum of Flux: " << itsBinSizeForSumFlux << endl;

  for (Int ii = 0; ii < itsBinSizeForSumFlux ; ii++)
  {
    os << " Bin " << ii << "(" << rangeFluxByBins[ii] * itsGain << " , " << rangeFluxByBins[ii+1] * itsGain << "). Sum of Flux : " << sumFluxByBins[ii] * itsGain << LogIO :: POST;
  }

  // memory used
  //itsUsedMemoryMB = double(HostInfo::memoryUsed()/1024);
  //cout << "Memory allocated in aspclean " << itsUsedMemoryMB << " MB." << endl;

  if(!converged)
    os << "Failed to reach stopping threshold" << LogIO::POST;

  return converged;
}


Bool WSMatrixCleaner::destroyAspScales()
{
  if(itsInitScales.nelements() == 0)
    return true;

	destroyInitScales();

  for (int scalei = 0; scalei < itsInitScales[0].nelements(); ++scalei)
  {
    for (int scalej = 0; scalej < itsInitScales[0].nelements(); ++scalej)
    {
      itsDirtyConvInitScales[scalei][scalej].resize();
    }
  }

  for(uInt scalei=0; scalei < itsInitScales[0].nelements(); scalei++)
  {  
      itsDirtyConvInitScales[scalei].resize(0);
  }

  itsDirtyConvInitScales.resize(0);

  return true;
}

Bool WSMatrixCleaner::destroyInitScales()
{ 
  if(itsInitScales.nelements() == 0)
    return true;

  // resize matrix to 0 is critical or it gets runtime error in fft0 of ScalesXfrs
  for (int scalei = 0; scalei < itsInitScales[0].nelements(); ++scalei)
  {
    for (int scalej = 0; scalej < itsInitScales[0].nelements(); ++scalej)
    {
      itsInitScales[scalei][scalej].resize();
      itsInitScaleXfrs[scalei][scalej].resize();
    }
  }

  for(uInt scalei=0; scalei < itsInitScales[0].nelements(); scalei++)
  {  
    itsInitScales[scalei].resize(0);
    itsInitScaleXfrs[scalei].resize(0);
  } 
  
  itsInitScales.resize(0);
  itsInitScaleXfrs.resize(0);

  return true;
}

Bool WSMatrixCleaner::destroyInitMasks()
{
  if(itsInitScales.nelements() == 0)
    return true;

   for (int scalei = 0; scalei < itsInitScales[0].nelements(); ++scalei)
  {
    for (int scalej = 0; scalej < itsInitScales[0].nelements(); ++scalej)
    {
       itsInitScaleMasks[scalei][scalej].resize(); 
    }
  }
  for(uInt scalei=0; scalei < itsInitScales[0].nelements(); scalei++)
  {  
      itsInitScaleMasks[scalei].resize(0);
  }

  itsInitScaleMasks.resize(0);

  return true;
}


float WSMatrixCleaner::getPsfGaussianWidth(ImageInterface<Float>& psf)
{
	LogIO os( LogOrigin("WSMatrixCleaner","getPsfGaussianWidth",WHERE) );

  GaussianBeam beam;
  try
  {
      StokesImageUtil::FitGaussianPSF(psf, beam);
  }
  catch(AipsError &x)
  {
    os << "Error in fitting a Gaussian to the PSF : " << x.getMesg() << LogIO::POST;
    throw( AipsError("Error in fitting a Gaussian to the PSF" + x.getMesg()) );
  }

  CoordinateSystem cs = psf.coordinates();
  String dirunit = cs.worldAxisUnits()(0);
  Vector<String> unitas = cs.worldAxisUnits();
  unitas(0) = "arcsec";
  unitas(1) = "arcsec";
  cs.setWorldAxisUnits(unitas);

  os << "major width " << beam.getMajor("arcsec") << " in " << cs.worldAxisUnits()(0) << LogIO::POST;
  os << "minor width " << beam.getMinor("arcsec") << LogIO::POST;
  os << " pixel sizes are " << abs(cs.increment()(0)) << " and ";
  os << abs(cs.increment()(1)) << LogIO::POST;
  const auto xpixels = beam.getMajor("arcsec") / abs(cs.increment()(0));
  const auto ypixels = beam.getMinor("arcsec") / abs(cs.increment()(1));
  os << "xpixels " << xpixels << " ypixels " << ypixels << LogIO::POST;

  itsPsfWidth = float(ceil((xpixels + ypixels)/2));
  os << "PSF width: " << itsPsfWidth << " pixels." << LogIO::POST;

  return itsPsfWidth;
}

// Make a single initial scale size image by Gaussian + Moffat
void WSMatrixCleaner::makeInitScaleImage(Matrix<Float>& iscale, const Float& scaleSize, const Float& mwidth, const Float& mpower)
{
  LogIO os( LogOrigin("WSMatrixCleaner","makeInitScaleImage",WHERE) );

  const Int nx = iscale.shape()(0);
  const Int ny = iscale.shape()(1);
  iscale = 0.0;

  const Double refi = nx/2;
  const Double refj = ny/2;

  if(scaleSize == 0.0 || mwidth == 0.0)
  { 
    iscale(Int(refi), Int(refj)) = 1.0;
  }
  else
  {
    AlwaysAssert(scaleSize>0.0, AipsError);

    Matrix<Float> mscale;
    mscale.resize(nx, ny);

    /* const Int mini = max(0, (Int)(refi - scaleSize));
    const Int maxi = min(nx-1, (Int)(refi + scaleSize));
    const Int minj = max(0, (Int)(refj - scaleSize));
    const Int maxj = min(ny-1, (Int)(refj + scaleSize));*/

    os << "Initial scale size " << scaleSize << ", " << mwidth << " pixels." << LogIO::POST;

    //Gaussian2D<Float> gbeam(1.0/(sqrt(2*M_PI)*scaleSize), 0, 0, scaleSize, 1, 0);

    // 04/06/2022 Has to make the whole scale image. If only using min/max i/j, 
    // .image looks spotty and not as smooth as before.
    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        mscale(i,j) = pow(1.0 + ((pow(i-refi,2) + pow(j-refj,2))/pow(mwidth,2)), -mpower); 
      }
    }

    Float volume = sum(mscale);
    mscale /= volume;

    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        //const int px = i - refi;
        //const int py = j - refj;
        //iscale(i,j) = gbeam(px, py); // gbeam with the above def is equivalent to the following
        iscale(i,j) = (1.0/(sqrt(2*M_PI)*scaleSize))*exp(-(pow(i-refi,2) + pow(j-refj,2))*0.5/pow(scaleSize,2))
                      + mscale(i,j);
      }
    }

  }
}

// Make a single scale size image by Gaussian
void WSMatrixCleaner::makeScaleImage(Matrix<Float>& iscale, const Float& scaleSize, const Float& amp, const IPosition& center, const Float& mwidth, const Float& mpower, const Float& mamp)
{

  const Int nx = iscale.shape()(0);
  const Int ny = iscale.shape()(1);
  iscale = 0.0;

  if(scaleSize == 0.0 || mwidth == 0.0)
  {
    iscale(Int(center[0]), Int(center[1])) = 1.0 * (*itsDirty)(itsPositionOptimum); // or center
    cout << "delta component, peakres " << (*itsDirty)(itsPositionOptimum) << " strengthOpt " << itsStrengthOptimum << " " << itsStrengthOptimumMoffat << endl;
  }
  else
  {
    AlwaysAssert(scaleSize>0.0, AipsError);

    /* const Double refi = nx/2;
    const Double refj = ny/2;
    const Int mini = max(0, (Int)(refi - scaleSize));
    const Int maxi = min(nx-1, (Int)(refi + scaleSize));
    const Int minj = max(0, (Int)(refj - scaleSize));
    const Int maxj = min(ny-1, (Int)(refj + scaleSize));*/
    //cout << "makeScaleImage: scalesize " << scaleSize << " center " << center << " amp " << amp << endl;

    ////Gaussian2D<Float> gbeam(1.0 / (sqrt(2*M_PI)*scaleSize), center[0], center[1], scaleSize, 1, 0);

    // all of the following was trying to replicate Sanjay's code but doesn't work
    //const Float d = sqrt(pow(1.0/itsPsfWidth, 2) + pow(1.0/scaleSize, 2));
    //Gaussian2D<Float> gbeam(amp / (sqrt(2*M_PI)*scaleSize), center[0], center[1], scaleSize, 1, 0);
    //Gaussian2D<Float> gbeam(amp * sqrt(2*M_PI)/d, center[0], center[1], scaleSize * d, 1, 0);
    //Gaussian2D<Float> gbeam(amp / (2*M_PI), center[0], center[1], scaleSize, 1, 0);
    //Gaussian2D<Float> gbeam(amp / pow(2,scaleSize-1), center[0], center[1], itsInitScaleSizes[scaleSize], 1, 0);

    Matrix<Float> mscale;
    mscale.resize(nx, ny);

    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        mscale(i,j) = pow(1.0 + ((pow(i-center[0],2) + pow(j-center[1],2))/pow(mwidth,2)), -mpower);
      }
    }

    Float volume = sum(mscale);
    mscale /= volume;

    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        //const int px = i;
        //const int py = j;
        // iscale(i,j) = gbeam(px, py); // this is equivalent to the following with the above gbeam definition
        // This is for 1D, but represents Sanjay's and gives good init scale
        // Note that "amp" is not used in the expression
        iscale(i,j) = amp * (1.0/(sqrt(2*M_PI)*scaleSize))*exp(-(pow(i-center[0],2) + pow(j-center[1],2))*0.5/pow(scaleSize,2))
                      + (mamp * mscale(i,j));

        // This is for 2D, gives unit area but bad init scale (always picks 0)
        // iscale(i,j) = (1.0/(2*M_PI*pow(scaleSize,2)))*exp(-(pow(i-center[0],2) + pow(j-center[1],2))*0.5/pow(scaleSize,2));
      }
    }

  }
}


void WSMatrixCleaner::getLargestScaleSize(ImageInterface<Float>& psf)
{
  LogIO os( LogOrigin("WSMatrixCleaner","getLargestScaleSize",WHERE) );

  //cout << "user's largest scale " << itsUserLargestScale << endl;

  itsLargestInitScale = 5.0 * itsPsfWidth; // default in pixels
  const Int nx = psfShape_p(0);
  const Int ny = psfShape_p(1);

  CoordinateSystem cs = psf.coordinates();
  String dirunit = cs.worldAxisUnits()(0);
  Vector<String> unitas = cs.worldAxisUnits();
  unitas(0) = "arcsec";
  unitas(1) = "arcsec";
  cs.setWorldAxisUnits(unitas);

  //cout << "ncoord " << cs.nCoordinates() << endl;
  //cout << "coord type " << cs.type(0) << endl;


  const float baseline = 100.0; // default shortest baseline = 100m (for both ALMA and VLA)

  for (uInt i = 0; i < cs.nCoordinates(); i++)
  {
    if (cs.type(i) == Coordinate::SPECTRAL)
    {
      SpectralCoordinate speccoord(cs.spectralCoordinate(i));
      //Double startfreq = 0.0, startpixel = -0.5;
      Double endfreq = 0.0, endpixel = 0.5;
      //speccoord.toWorld(startfreq, startpixel);
      speccoord.toWorld(endfreq, endpixel);
      //Double midfreq = (endfreq + startfreq) / 2.0;
      //cout << "coord i " << i << " MFS end frequency range : " << endfreq/1.0e+9 << " GHz" << endl;

      float nu = float(endfreq); // 1e9;
      // largest scale = ( (c/nu)/baseline )  converted from radians to degrees to arcsec
      itsLargestInitScale = float(ceil(((3e+8/nu)/baseline) * 180.0/3.14 * 60.0 * 60.0 / abs(cs.increment()(0))));

      // if user provides largest scale, use it instead.
      if (itsUserLargestScale > 0)
      {
        if (itsUserLargestScale > itsLargestInitScale)
          itsStopAtLargeScaleNegative = true;

        itsLargestInitScale = itsUserLargestScale;

        // ensure the largest scale is smaller than imsize/4/sqrt(2pi) = imsize/10 (could try imsize/4 later)
        if(itsLargestInitScale > min(nx/10, ny/10))
        {
           os << LogIO::WARN << "Scale size of " << itsLargestInitScale << " pixels is too big for an image size of " << nx << " x " << ny << " pixels. This scale size will be reset.  " << LogIO::POST;
           itsLargestInitScale = float(ceil(min(nx/10, ny/10))); // based on the idea of MultiTermMatrixCleaner::verifyScaleSizes()
        }

        return;
      }

      // make a conservative largest allowed scale, 5 is a trial number
      itsLargestInitScale = float(ceil(itsLargestInitScale / 5.0));

      // ensure the largest scale is smaller than imsize/4/sqrt(2pi) = imsize/10 (could try imsize/4 later)
      if(itsLargestInitScale > min(nx/10, ny/10))
      {
         os << LogIO::WARN << "Scale size of " << itsLargestInitScale << " pixels is too big for an image size of " << nx << " x " << ny << " pixels. This scale size will be reset.  " << LogIO::POST;
         itsLargestInitScale = float(ceil(min(nx/10, ny/10))); // based on the idea of MultiTermMatrixCleaner::verifyScaleSizes()
      }

      //cout << "largest scale " << itsLargestInitScale << endl;

      return;
    }
  }

}

/* // think later for wsclean + user's largest scale

void WSMatrixCleaner::setInitScales()
{
  LogIO os(LogOrigin("WSMatrixCleaner", "setInitScales()", WHERE));

  // if user does not provide the largest scale, use the default.
  if (itsUserLargestScale < 0)
  {
    itsInitScaleSizes = {0.0f, itsPsfWidth, 2.0f*itsPsfWidth, 4.0f*itsPsfWidth, 8.0f*itsPsfWidth};
    return;
  }
  else
  {
    const Int nx = psfShape_p(0);
    const Int ny = psfShape_p(1);
    
    // ensure the largest scale is smaller than imsize/4/sqrt(2pi) = imsize/10 (could try imsize/4 later)
    if(itsUserLargestScale> min(nx/10, ny/10))
    {
       os << LogIO::WARN << "`largestscale " << itsUserLargestScale << " pixels is too big for an image size of " << nx << " x " << ny << " pixels. This scale size will be reset.  " << LogIO::POST;
       itsUserLargestScale = float(ceil(min(nx/10, ny/10))); // based on the idea of MultiTermMatrixCleaner::verifyScaleSizes()
    }

    int numscale = floor(itsUserLargestScale / itsPsfWidth);
    if (numscale == 0)
    {
      itsNInitScales = 1;
      itsInitScaleSizes.resize(itsNInitScales);
      itsInitScaleSizes[0] = 0.0f;
      os << LogIO::WARN << "`largestscale` " << itsUserLargestScale << " is smaller than the psf width. Only 0 scale is used" << LogIO::POST;
    }
    else 
    {
      itsInitScaleSizes.resize(1, false);
      itsInitScaleSizes[0] = 0.0f;

      Int scale = 1;
      while (((itsPsfWidth * pow(2, scale-1)) < itsUserLargestScale) && (scale < 5))
      {
        itsInitScaleSizes.push_back(itsPsfWidth * pow(2, scale-1));
        scale++;
      }

      if (scale <= 4) // restricted the # init scales based on `largestscale"
        itsInitScaleSizes.push_back(itsUserLargestScale);

      itsNInitScales = itsInitScaleSizes.size();     
    }

  }

}*/



void WSMatrixCleaner::setInitScaleXfrs()
{ 
  if(itsInitScales.nelements() > 0) 
    destroyAspScales();
  
  

  if (itsSwitchedToHogbom)
  {
  	itsNInitScales = 1;
  	itsInitGaussianScaleSizes.resize(itsNInitScales, false);
    itsInitMoffatWidth.resize(itsNInitScales, false);
    itsInitMoffatPower.resize(itsNInitScales, false);

    itsInitGaussianScaleSizes = {0.0f};
    itsInitMoffatWidth = {0.0f};
    itsInitMoffatPower = {0.0f};
  }
  else
  {
  	itsNInitScales = 5;
  	itsInitGaussianScaleSizes.resize(itsNInitScales, false);
    itsInitMoffatWidth.resize(itsNInitScales, false);
    itsInitMoffatPower.resize(itsNInitScales, false);

    // old approach may cause Asp to pick unreasonable large scale but this can be avoided by setting `largestscalesize`.
    // try 0, width, 2width, 4width and 8width which is also restricted by `largestscale` if provided
    itsInitGaussianScaleSizes = {0.0f, itsGaussianWidth, 2.0f*itsGaussianWidth, 4.0f*itsGaussianWidth, 8.0f*itsGaussianWidth};
    itsInitMoffatWidth = {0.0f, itsMoffatWidth, 2.0f*itsMoffatWidth, 4.0f*itsMoffatWidth, 8.0f*itsMoffatWidth};
    itsInitMoffatPower = {0.0f, itsMoffatPower, 2.0f*itsMoffatPower, 4.0f*itsMoffatPower, 8.0f*itsMoffatPower};
    // comment it for now to think about later
    //setInitScales();
  }
  
  itsInitScales.resize(itsNInitScales);
  itsInitScaleXfrs.resize(itsNInitScales);

  fft = FFTServer<Float,Complex>(psfShape_p);
  for (int scalei = 0; scalei < itsNInitScales; scalei++)
  {
    itsInitScales[scalei].resize(itsNInitScales);
    itsInitScaleXfrs[scalei].resize(itsNInitScales);

    for (int scalej = 0; scalej < itsNInitScales; scalej++)
    { 
      itsInitScales[scalei][scalej] = Matrix<Float>(psfShape_p);
      makeInitScaleImage(itsInitScales[scalei][scalej], itsInitGaussianScaleSizes[scalei], itsInitMoffatWidth[scalej], itsInitMoffatPower[scalej]);
      //cout << "made itsInitScales[" << scale << "] = " << itsInitScaleSizes[scale] << endl;
     
      itsInitScaleXfrs[scalei][scalej] = Matrix<Complex> ();
      fft.fft0(itsInitScaleXfrs[scalei][scalej], itsInitScales[scalei][scalej]);
     
    }
  }
}


// Set up the masks for the initial scales (i.e. 0, 1.5width, 5width and 10width)
Bool WSMatrixCleaner::setInitScaleMasks(const Array<Float> arrmask, const Float& maskThreshold)
{
  LogIO os(LogOrigin("WSMatrixCleaner", "setInitScaleMasks()", WHERE));

  destroyMasks();

  Matrix<Float> mask(arrmask);
  itsMask = new Matrix<Float>(mask.shape());
  itsMask->assign(mask);
  itsMaskThreshold = maskThreshold;
  noClean_p=(max(*itsMask) < itsMaskThreshold) ? true : false;

  if(itsMask.null() || noClean_p)
    return false;

  // make scale masks
  if(itsInitGaussianScaleSizes.size() < 1)
  {
    os << "Initial scales are not yet set - cannot set initial scale masks"
       << LogIO::EXCEPTION;
  }

  AlwaysAssert((itsMask->shape() == psfShape_p), AipsError);

  Matrix<Complex> maskFT;
  fft.fft0(maskFT, *itsMask);
  itsInitScaleMasks.resize(itsNInitScales);

  // Now we can do all the convolutions
  Matrix<Complex> cWork;
  for (int scalei=0; scalei < itsNInitScales; scalei++)
  {
    itsInitScaleMasks[scalei].resize(itsNInitScales);
    for (int scalej=0; scalej < itsNInitScales; scalej++)
    {
      // Mask * scale
      // Allow only 10% overlap by default, hence 0.9 is a default mask threshold
      // if thresholding is not used, just extract the real part of the complex mask
      itsInitScaleMasks[scalei][scalej] = Matrix<Float>(itsMask->shape());
      cWork=((maskFT)*(itsInitScaleXfrs[scalei][scalej]));
      fft.fft0(itsInitScaleMasks[scalei][scalej], cWork, false);
      fft.flip(itsInitScaleMasks[scalei][scalej], false, false);
      for (Int j=0 ; j < (itsMask->shape())(1); ++j)
      {
        for (Int k =0 ; k < (itsMask->shape())(0); ++k)
        {
          if(itsMaskThreshold > 0)
            (itsInitScaleMasks[scalei][scalej])(k,j) =  (itsInitScaleMasks[scalei][scalej])(k,j) > itsMaskThreshold ? 1.0 : 0.0;
        }
      }
      Float mysum = sum(itsInitScaleMasks[scalei][scalej]);
      if (mysum <= 0.1) {
        os << LogIO::WARN << "Ignoring initial scale " << itsInitGaussianScaleSizes[scalei] <<
    " since it is too large to fit within the mask" << LogIO::POST;
      }
    }
  }

   Int nx = itsInitScaleMasks[0][0].shape()(0);
   Int ny = itsInitScaleMasks[0][0].shape()(1);

   /* Set the edges of the masks according to the scale size */
   // Set the values OUTSIDE the box to zero....
  for(Int scalei=0; scalei < itsNInitScales; scalei++)
  {
    for(Int scalej=0; scalej < itsNInitScales; scalej++)
    {
      Int border = (Int)(itsInitGaussianScaleSizes[scalei]*1.5);  //genie rethink this
      // bottom
      IPosition blc1(2, 0 , 0 );
      IPosition trc1(2, nx-1, border);
      IPosition inc1(2, 1);
      LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scalei][scalej].shape());
      (itsInitScaleMasks[scalei][scalej])(blc1, trc1) = 0.0;
      // top
      blc1[0]=0; blc1[1] = ny-border-1;
      trc1[0] = nx-1; trc1[1] = ny-1;
      LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scalei][scalej].shape());
      (itsInitScaleMasks[scalei][scalej])(blc1, trc1) = 0.0;
      // left
      blc1[0]=0; blc1[1]=border;
      trc1[0]=border; trc1[1] = ny-border-1;
      LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scalei][scalej].shape());
      (itsInitScaleMasks[scalei][scalej])(blc1, trc1) = 0.0;
      // right
      blc1[0] = nx-border-1; blc1[1]=border;
      trc1[0] = nx; trc1[1] = ny-border-1;
      LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scalei][scalej].shape());
      (itsInitScaleMasks[scalei][scalej])(blc1,trc1) = 0.0;
    }
  }

  // set blcDirty and trcDirty here for speedup
  blcDirty = IPosition(itsInitScaleMasks[0][0].shape().nelements(), 0);
  trcDirty = IPosition(itsInitScaleMasks[0][0].shape() - 1);

  if(!itsMask.null())
  {
    os << LogIO::NORMAL3 << "Finding initial scales for WSClean using given mask" << LogIO::POST;
    if (itsMaskThreshold < 0)
    {
        os << LogIO::NORMAL3
           << "Mask thresholding is not used, values are interpreted as weights"
           <<LogIO::POST;
    }
    else
    {
      // a mask that does not allow for clean was sent
      if(noClean_p)
        return true;

      os << LogIO::NORMAL3
         << "Finding initial scales with mask values above " << itsMaskThreshold
         << LogIO::POST;
    }

    AlwaysAssert(itsMask->shape()(0) == nx, AipsError);
    AlwaysAssert(itsMask->shape()(1) == ny, AipsError);
    Int xbeg=nx-1;
    Int ybeg=ny-1;
    Int xend=0;
    Int yend=0;
    for (Int iy=0;iy<ny;iy++)
    {
      for (Int ix=0;ix<nx;ix++)
      {
        if((*itsMask)(ix,iy)>0.000001)
        {
          xbeg=min(xbeg,ix);
          ybeg=min(ybeg,iy);
          xend=max(xend,ix);
          yend=max(yend,iy);
        }
      }
    }
    blcDirty(0)=xbeg;
    blcDirty(1)=ybeg;
    trcDirty(0)=xend;
    trcDirty(1)=yend;
  }
  else
    os << LogIO::NORMAL3 << "Finding initial scales using the entire image" << LogIO::POST; 


  return true;
}

void WSMatrixCleaner::maxDirtyConvInitScales(float& strengthOptimum, int& optimumScalei, int& optimumScalej, IPosition& positionOptimum)
{
  LogIO os(LogOrigin("WSMatrixCleaner", "maxDirtyConvInitScales()", WHERE));

  /* We still need the following to define a region. Using minMaxMasked itself is NOT sufficient and results in components outside of mask.
  // this can be done only once at setup since maxDirtyConvInitScales is called every iter
  const int nx = itsDirty->shape()[0];
  const int ny = itsDirty->shape()[1];

  IPosition blcDirty(itsDirty->shape().nelements(), 0);
  IPosition trcDirty(itsDirty->shape() - 1);

  if(!itsMask.null())
  {
    os << LogIO::NORMAL3 << "Finding initial scales for Asp using given mask" << LogIO::POST;
    if (itsMaskThreshold < 0)
    {
        os << LogIO::NORMAL3
           << "Mask thresholding is not used, values are interpreted as weights"
           <<LogIO::POST;
    }
    else
    {
      // a mask that does not allow for clean was sent
      if(noClean_p)
        return;

      os << LogIO::NORMAL3
         << "Finding initial scales with mask values above " << itsMaskThreshold
         << LogIO::POST;
    }

    AlwaysAssert(itsMask->shape()(0) == nx, AipsError);
    AlwaysAssert(itsMask->shape()(1) == ny, AipsError);
    Int xbeg=nx-1;
    Int ybeg=ny-1;
    Int xend=0;
    Int yend=0;
    for (Int iy=0;iy<ny;iy++)
    {
      for (Int ix=0;ix<nx;ix++)
      {
        if((*itsMask)(ix,iy)>0.000001)
        {
          xbeg=min(xbeg,ix);
          ybeg=min(ybeg,iy);
          xend=max(xend,ix);
          yend=max(yend,iy);
        }
      }
    }
    blcDirty(0)=xbeg;
    blcDirty(1)=ybeg;
    trcDirty(0)=xend;
    trcDirty(1)=yend;
  }
  else
    os << LogIO::NORMAL3 << "Finding initial scales using the entire image" << LogIO::POST;  */


  vector<vector<Float>> maxima(itsNInitScales, vector<Float>(itsNInitScales));
  Block<Block<IPosition>> posMaximum;
  posMaximum.resize(itsNInitScales);

  /*int nth = itsNInitScales;
  #ifdef _OPENMP
    nth = min(nth, omp_get_max_threads());
  #endif*/

  //#pragma omp parallel default(shared) private(scale) num_threads(nth)
  //{
  //  #pragma omp for // genie pragma seems to sometimes return wrong value to maxima on tesla

    /* debug info
    Float maxVal=0;
    IPosition posmin((*itsDirty).shape().nelements(), 0);
    Float minVal=0;
    IPosition posmax((*itsDirty).shape().nelements(), 0);
    minMaxMasked(minVal, maxVal, posmin, posmax, (*itsDirty), itsInitScaleMasks[0]);
    cout << "orig itsDirty : min " << minVal << " max " << maxVal << endl;
    cout << "posmin " << posmin << " posmax " << posmax << endl; */

    IPosition gip;
    const int nx = itsDirty->shape()[0];
    const int ny = itsDirty->shape()[1];
    gip = IPosition(2, nx, ny);
    Block<Block<Matrix<Float>>> vecWork_p;
    vecWork_p.resize(itsNInitScales); 

    for (int scalei = 0; scalei < itsNInitScales; ++scalei)
    {
      vecWork_p[scalei].resize(itsNInitScales); 
      posMaximum[scalei].resize(itsNInitScales);

      for (int scalej = 0; scalej < itsNInitScales; ++scalej)
      {
        // Find absolute maximum of each smoothed residual
        vecWork_p[scalei][scalej].resize(gip); 
        Matrix<Float> work = (vecWork_p[scalei][scalej])(blcDirty,trcDirty);
        work = 0.0;
        work = work + (itsDirtyConvInitScales[scalei][scalej])(blcDirty,trcDirty);
        maxima[scalei][scalej] = 0;
        posMaximum[scalei][scalej] = IPosition(itsDirty->shape().nelements(), 0);
        
        //debug info
        Float maxVal=0;
        Float minVal=0;
        IPosition posmin(itsDirty->shape().nelements(), 0);
        IPosition posmax(itsDirty->shape().nelements(), 0);
        minMaxMasked(minVal, maxVal, posmin, posmax, itsDirtyConvInitScales[scalei][scalej], itsInitScaleMasks[scalei][scalej]);
        cout << "DirtyConvInitScale " << scalei << ", " << scalej << ": min " << minVal << " max " << maxVal << endl;
        cout << "posmin " << posmin << " posmax " << posmax << endl; 

        // Note, must find peak from the (blcDirty, trcDirty) subregion to ensure components are within mask
        // this is using patch already
        if (!itsMask.null())
        {
          findMaxAbsMask(vecWork_p[scalei][scalej], itsInitScaleMasks[scalei][scalej],
            maxima[scalei][scalej], posMaximum[scalei][scalej]);
        }
        else
          findMaxAbs(vecWork_p[scalei][scalej], maxima[scalei][scalej], posMaximum[scalei][scalej]);
      }
    }
  //}//End parallel section

  // Find the peak residual among the 4 initial scales, which will be the next Aspen
  for (int scalei = 0; scalei < itsNInitScales; scalei++)
  {
     for (int scalej = 0; scalej < itsNInitScales; scalej++)
    {
      if(abs(maxima[scalei][scalej]) > abs(strengthOptimum))
      {
        optimumScalei = scalei;
        optimumScalej = scalej;
        strengthOptimum = maxima[scalei][scalej];
        positionOptimum = posMaximum[scalei][scalej];
      }
    }
  }

  if (optimumScalei > 0)
  {
    //const float normalization = 2 * M_PI / (pow(1.0/itsPsfWidth, 2) + pow(1.0/itsInitScaleSizes[optimumScale], 2)); // sanjay
    const float normalization = sqrt(2 * M_PI / (pow(1.0/itsPsfWidth, 2) + pow(1.0/itsInitGaussianScaleSizes[optimumScalei], 2))); // this is good.

    strengthOptimum /= normalization;
    cout << "normalization " << normalization << " strengthOptimum " << strengthOptimum << endl;
  }

  AlwaysAssert(optimumScalei < itsNInitScales, AipsError);
  AlwaysAssert(optimumScalej < itsNInitScales, AipsError);
}


// ALGLIB
vector<Float> WSMatrixCleaner::getActiveSetAspen()
{
  LogIO os(LogOrigin("WSMatrixCleaner", "getActiveSetAspen()", WHERE));

  if(int(itsInitScaleXfrs.nelements()) == 0)
    throw(AipsError("Initial scales for Asp are not defined"));

  if (!itsSwitchedToHogbom &&
  	  accumulate(itsNumIterNoGoodAspen.begin(), itsNumIterNoGoodAspen.end(), 0) >= 5)
  {
  	os << "Switched to hogbom because of frequent small components." << LogIO::POST;
    switchedToHogbom();
  }

  if (itsSwitchedToHogbom)
  	itsNInitScales = 1;
  else
  	itsNInitScales = itsInitGaussianScaleSizes.size();

  // Dirty * initial scales
  Matrix<Complex> dirtyFT;
  fft.fft0(dirtyFT, *itsDirty);
  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width
  //cout << "itsInitScaleSizes.size() " << itsInitScaleSizes.size() << " itsInitScales.size() " << itsInitScales.size() << " NInitScales # " << itsNInitScales << endl;
  for (int scalei=0; scalei < itsNInitScales; scalei++)
  {
    itsDirtyConvInitScales[scalei].resize(itsNInitScales);

    for (int scalej=0; scalej < itsNInitScales; scalej++)
    {
      Matrix<Complex> cWork;

      itsDirtyConvInitScales[scalei][scalej] = Matrix<Float>(itsDirty->shape());
      cWork=((dirtyFT)*(itsInitScaleXfrs[scalei][scalej]));
      fft.fft0((itsDirtyConvInitScales[scalei][scalej]), cWork, false);
      fft.flip((itsDirtyConvInitScales[scalei][scalej]), false, false);

      //cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << max(fabs(itsInitScales[scale])) << endl;
      //cout << " max itsInitScaleXfrs[" << scale << "] = " << max(fabs(itsInitScaleXfrs[scale])) << endl;
    }
  }

  float strengthOptimum = 0.0;
  int optimumScalei = 0;
  int optimumScalej = 0;
  IPosition positionOptimum(itsDirty->shape().nelements(), 0);
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScalei, optimumScalej, positionOptimum);

  os << LogIO::NORMAL3 << "Peak among the smoothed residual image is " << strengthOptimum  << " and initial scale: " << optimumScalei << ", " << optimumScalej << LogIO::POST;
  cout << "Peak among the smoothed residual image is " << strengthOptimum  << " and initial scale: " << optimumScalei << ", " << optimumScalej << endl;
  // cout << " its itsDirty is " << (*itsDirty)(positionOptimum);
  // cout << " at location " << positionOptimum[0] << " " << positionOptimum[1] << " " << positionOptimum[2];


  itsStrengthOptimum = strengthOptimum;
  itsPositionOptimum = positionOptimum;
  itsOptimumScalei = optimumScalei;
  itsOptimumScalej = optimumScalej;
  itsOptimumGaussianScaleSize = itsInitGaussianScaleSizes[optimumScalei];
  itsOptimumMoffatWidth = itsInitMoffatWidth[optimumScalej];
  itsOptimumMoffatPower = itsInitMoffatPower[optimumScalej];
  itsStrengthOptimumMoffat = strengthOptimum;

  // debug
    os << LogIO::NORMAL3 << "before: strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumGaussianScaleSize << LogIO::POST;
    os << LogIO::NORMAL3 << "before: OptimumMoffatWidth " << itsOptimumMoffatWidth << " OptimumMoffatPower " << itsOptimumMoffatPower << LogIO::POST;
    os << LogIO::NORMAL3 << "before: strengthOptimumMoffat " << itsStrengthOptimumMoffat << LogIO::POST;

  // initial scale size = 0 gives the peak res, so we don't
  // need to do the LBFGS optimization for it
  if (itsOptimumScalei == 0 || itsOptimumScalej == 0)
    return {};
  else
  {
    // the new aspen is always added to the active-set
    vector<Float> tempx;
    vector<IPosition> activeSetCenter;

    tempx.push_back(itsStrengthOptimum); // for Gaussian
    tempx.push_back(itsInitGaussianScaleSizes[itsOptimumScalei]);
    tempx.push_back(itsInitMoffatWidth[itsOptimumScalej]);
    tempx.push_back(itsInitMoffatPower[itsOptimumScalej]);
    tempx.push_back(itsStrengthOptimumMoffat); // for moffat

    activeSetCenter.push_back(positionOptimum);

    // initialize alglib option
	  unsigned int length = tempx.size();
    real_1d_array x;
	  x.setlength(length);

    real_1d_array s;
    s.setlength(length);

	  // initialize starting point
	  for (unsigned int i = 0; i < length; i+=5)
	  {
	      x[i] = tempx[i];
	      x[i+1] = tempx[i+1];
        x[i+2] = tempx[i+2];
        x[i+3] = tempx[i+3];
        x[i+4] = tempx[i+4];

        s[i] = tempx[i];
        s[i+1] = tempx[i+1];
        s[i+2] = tempx[i+2];
        s[i+3] = tempx[i+3];
        s[i+4] = tempx[i+4];
	  }

	  ParamAlglibObj optParam(*itsDirty, *itsXfr, activeSetCenter, fft);
    ParamAlglibObj *ptrParam;
    ptrParam = &optParam;

	  //real_1d_array s = "[1,1,1,1,1]";
	  double epsg = 1e-3;
	  double epsf = 1e-3;
	  double epsx = 1e-3;
	  ae_int_t maxits = 5;
	  minlbfgsstate state;
	  minlbfgscreate(1, x, state);
	  minlbfgssetcond(state, epsg, epsf, epsx, maxits);
	  minlbfgssetscale(state, s);
	  minlbfgsreport rep;
	  alglib::minlbfgsoptimize(state, ws_objfunc_alglib, NULL, (void *) ptrParam);
	  minlbfgsresults(state, x, rep);
	  
    double *x1 = x.getcontent();
	  //cout << "x1[0] " << x1[0] << " x1[1] " << x1[1] << " x1[2] " << x1[2] << " x1[3] " << x1[3] << " x1[4] " << x1[4] << endl;

	  // end alglib bfgs optimization

    double amp = x[0]; // i
    double scale = x[1]; // i+1
    double mwidth = x[2]; 
    double mpower = x[3];
    double mamp = x[4];

    if (fabs(scale) < 0.4)
    {
      scale = 0;
      amp = (*itsDirty)(itsPositionOptimum); // This is to avoid divergence due to amp being too large.
                                             // amp=strengthOptimum gives similar results
      mamp = 0; // only 1 delta func
    }
    else if (fabs(mwidth) < 0.4)
    {
      mwidth = 0;
      mamp = (*itsDirty)(itsPositionOptimum); // This is to avoid divergence due to amp being too large.
                                             // amp=strengthOptimum gives similar results
      amp = 0; // only 1 delta func
    }
    else
    {
      scale = fabs(scale);
      mwidth = fabs(mwidth);
    }

    // genie trial to avoid "too nagetive" components 
    // can also try if one of them is neg, make it delta or both are -1e-6
    if ((amp < 0 || mamp < 0) && (amp < mamp))
    {
      //amp = -1e-6;
      //mamp = -1e-6;
      scale = 0.0;
      mwidth = 0.0;
      mamp = (*itsDirty)(itsPositionOptimum);
      amp = (*itsDirty)(itsPositionOptimum);
    }

    itsGoodAspAmplitude.push_back(amp); // active-set amplitude
    itsGoodAspActiveSet.push_back(scale); // active-set

    itsStrengthOptimum = amp;
    itsOptimumGaussianScaleSize = scale;
    itsOptimumMoffatWidth = mwidth;
    itsOptimumMoffatPower = mpower;
    itsGoodAspCenter = activeSetCenter;
    itsStrengthOptimumMoffat = mamp;

    // debug
    os << LogIO::NORMAL3 << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumGaussianScaleSize << LogIO::POST;
    os << LogIO::NORMAL3 << "optimized OptimumMoffatWidth " << itsOptimumMoffatWidth << " OptimumMoffatPower " << itsOptimumMoffatPower << LogIO::POST;
    os << LogIO::NORMAL3 << "optimized strengthOptimumMoffat " << itsStrengthOptimumMoffat << LogIO::POST;
    //cout << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << endl;

  } // finish bfgs optimization

  AlwaysAssert(itsGoodAspCenter.size() == itsGoodAspActiveSet.size(), AipsError);
  AlwaysAssert(itsGoodAspAmplitude.size() == itsGoodAspActiveSet.size(), AipsError);

  // debug info
  /*for (unsigned int i = 0; i < itsAspAmplitude.size(); i++)
  {
    //cout << "After opt AspApm[" << i << "] = " << itsAspAmplitude[i] << endl;
    //cout << "After opt AspScale[" << i << "] = " << itsAspScaleSizes[i] << endl;
    //cout << "After opt AspCenter[" << i << "] = " << itsAspCenter[i] << endl;
    cout << "AspScale[ " << i << " ] = " << itsAspScaleSizes[i] << " center " << itsAspCenter[i] << endl;
  }*/

  return itsGoodAspActiveSet; // return optimized scale
}


// Define the Asp scales without doing anything else
void WSMatrixCleaner::defineAspScales(vector<Float>& scaleSizes)
{
  sort(scaleSizes.begin(), scaleSizes.end());
  // No longe needed since we only update with the latest Aspen. Remove the duplicated scales
  // scaleSizes.erase(unique(scaleSizes.begin(),scaleSizes.end(),[](Float l, Float r) { return abs(l - r) < 1e-3; }), scaleSizes.end());

  itsNscales = Int(scaleSizes.size());
  itsScaleSizes.resize(itsNscales);
  itsScaleSizes = Vector<Float>(scaleSizes);  // make a copy that we can call our own


  itsScalesValid = true;
}

void WSMatrixCleaner::switchedToHogbom(bool runlong)
{
	LogIO os(LogOrigin("WSMatrixCleaner", "switchedToHogbom", WHERE));

	itsSwitchedToHogbom = true;
  itsNthHogbom += 1;
  itsNumIterNoGoodAspen.resize(0);
  //itsNumHogbomIter = ceil(100 + 50 * (exp(0.05*itsNthHogbom) - 1)); // zhang's formula
  //itsNumHogbomIter = ceil(50 + 2 * (exp(0.05*itsNthHogbom) - 1)); // genie's formula
  itsNumHogbomIter = 51; // genie's formula - removed itsNthHogbom to remove the state dependency. The diff from the above is neligible

  if (runlong)
    //itsNumHogbomIter = ceil(500 + 50 * (exp(0.05*itsNthHogbom) - 1));
    itsNumHogbomIter = 510;

  os << LogIO::NORMAL3 << "Run hogbom for " << itsNumHogbomIter << " iterations." << LogIO::POST;
}

void WSMatrixCleaner::setOrigDirty(const Matrix<Float>& dirty){
  itsOrigDirty=new Matrix<Float>(dirty.shape());
  itsOrigDirty->assign(dirty);
}


void WSMatrixCleaner::getFluxByBins(const vector<Float>& scaleSizes,const vector<Float>& optimum, Int binSize, vector<Float>&  sumFluxByBins,vector<Float>& rangeFluxByBins) {

  double maxScaleSize = *std::max_element(scaleSizes.begin(),scaleSizes.end());
  double minScaleSize = *std::min_element(scaleSizes.begin(),scaleSizes.end());
  double deltaScale = (maxScaleSize-minScaleSize) / binSize;


  for(Int j=0; j < binSize+1; j++)
  {
    rangeFluxByBins[j] = minScaleSize+j*deltaScale;
    if ( j == binSize)
      rangeFluxByBins[j] = maxScaleSize;
  }

  for(Int i=0; i < Int(scaleSizes.size()); i++)
    for(Int j=0; j < binSize+1; j++)
  {
    if ( scaleSizes[i] < rangeFluxByBins[j+1]  && (scaleSizes[i] >= rangeFluxByBins[j] ))
        sumFluxByBins[j] += optimum[i];
  }


}


// voigt fitting
void WSMatrixCleaner::readPsfAspen(const Matrix<Float>& psf)
{
  LogIO os(LogOrigin("WSMatrixCleaner", "readPsfAspen()", WHERE));


  const Int nx = psfShape_p(0);
  const Int ny = psfShape_p(1);

  std::vector<casacore::Float> AspenParam(4,0);
  //casacore::Matrix<casacore::Float> AspenParam;
  //AspenParam.resize(psfShape_p);

  if (itsSwitchedToHogbom)
    return;

  itsNInitScales = 5; // somehow it can be reset to 1 at a new cycle

  // read the psf aspen from an image file generated by 2D fit python script for now
  /*cout << "start to read psfaspenparams" << endl;
  PagedImage<Float> psfaspen("psfaspenparam");
  cout << "read in psfaspen well" << endl;
  AspenParam = psfaspen.get();
  cout << "psf aspen shape " << AspenParam.shape() << endl;*/
  cout << "start to read psfaspenparams" << endl;
  /*ifstream fin("psfaspenparam.txt");
  if (fin.is_open())
  {
    fin >> AspenParam[0];
    fin >> AspenParam[1];
    fin >> AspenParam[2];
    fin >> AspenParam[3];
    cout << "read in psfaspen well" << endl;
    cout << "psfaspen param " << AspenParam[0] << " " << AspenParam[1] << " " << AspenParam[2] << " " << AspenParam[3] << endl;
  }
  else
    cout << "psfaspenparam.txt can't be opened" << endl;*/

  int display;
  FILE* fp = fopen("psfaspenparam.txt","r");
  
  while (fscanf(fp,"%f %f %f %f", &AspenParam[0], &AspenParam[1], &AspenParam[2], &AspenParam[3]) != EOF)
    cout << "psfaspen params " << AspenParam[0] << " " << AspenParam[1] << " " << AspenParam[2] << " " << AspenParam[3] << endl;

  fclose(fp);
  
  itsMoffatWidth = AspenParam[0];
  itsMoffatPower = AspenParam[1];
  itsGaussianWidth = AspenParam[2];
  itsSwitchedToHogbom = (AspenParam[3] == 0) ? false : true;  

  cout << "2. psfaspen params " << itsMoffatWidth << " " << itsMoffatPower << " " << itsGaussianWidth << " " << itsSwitchedToHogbom << endl;
  
}



} //# NAMESPACE CASA - END
