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
//# $Id:  $AspMatrixCleaner.cc

// Same include list as in MatrixCleaner.cc
#include <casa/Arrays/Matrix.h>
#include <casa/Arrays/Cube.h>
#include <casa/Arrays/ArrayMath.h>
#include <casa/Arrays/MatrixMath.h>
//#include <casa/Arrays/ArrayIO.h>
#include <casa/BasicMath/Math.h>
#include <casa/BasicSL/Complex.h>
#include <casa/Logging/LogIO.h>
#include <casa/OS/File.h>
#include <casa/Containers/Record.h>

#include <lattices/LRegions/LCBox.h>
#include <casa/Arrays/Slicer.h>
#include <scimath/Mathematics/FFTServer.h>
#include <casa/OS/HostInfo.h>
#include <casa/Arrays/ArrayError.h>
#include <casa/Arrays/ArrayIter.h>
#include <casa/Arrays/VectorIter.h>

#include <casa/Utilities/GenSort.h>
#include <casa/BasicSL/String.h>
#include <casa/Utilities/Assert.h>
#include <casa/Utilities/Fallible.h>

#include <casa/BasicSL/Constants.h>

#include <casa/Logging/LogSink.h>
#include <casa/Logging/LogMessage.h>

#include <synthesis/MeasurementEquations/MatrixCleaner.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <synthesis/TransformMachines2/Utils.h>
#include <coordinates/Coordinates/TabularCoordinate.h>

#ifdef _OPENMP
#include <omp.h>
#endif

// Additional include files
#include <algorithm>
#include <chrono>

#include<synthesis/MeasurementEquations/AspMatrixCleaner.h>

//for gsl bfgs
#include <synthesis/MeasurementEquations/gslobjfunc.h>
// for gsl
using Eigen::VectorXd;

// for alglib
#include <synthesis/MeasurementEquations/objfunc_alglib.h>
using namespace alglib;

using namespace casacore;
using namespace std::chrono;
namespace casa { //# NAMESPACE CASA - BEGIN

#define MIN(a,b) ((a)<=(b) ? (a) : (b))
#define MAX(a,b) ((a)>=(b) ? (a) : (b))

AspMatrixCleaner::AspMatrixCleaner():
  MatrixCleaner(),
  itsInitScaleSizes(0),
  //itsAspScaleSizes(0),
  //itsAspAmplitude(0),
  itsNInitScales(5),
  nscales_p(2), // always 2 (0 scale and the opt scale)
  itsPsfWidth(0.0),
  itsUseZhang(false),
  itsSwitchedToHogbom(false),
  itsNumHogbomIter(0),
  itsNthHogbom(0),
  itsOptimumScale(0),
  itsOptimumScaleSize(0.0),
  itsPeakResidual(1000.0), // temp. should this be changed to MAX?
  itsOrigDirty( ),
  itsFusedThreshold(0.0),
  ntaylor_p(0),
  psfntaylor_p(0),
  nx_p(0),
  ny_p(0)
{
  itsInitScales.resize(0);
  itsInitScaleXfrs.resize(0);
  itsDirtyConvInitScales.resize(0);
  itsInitScaleMasks.resize(0);
  itsPsfConvInitScales.resize(0);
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

AspMatrixCleaner::~AspMatrixCleaner()
{
  destroyAspScales();
  destroyInitMasks();
  destroyInitScales();
  if(!itsMask.null())
    itsMask=0;
}

Bool AspMatrixCleaner::setaspcontrol(const Int niter,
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
Int AspMatrixCleaner::aspclean(Matrix<Float>& model,
                         Bool /*showProgress*/)
{
  AlwaysAssert(model.shape()==itsDirty->shape(), AipsError);

  LogIO os(LogOrigin("AspMatrixCleaner", "aspclean()", WHERE));
  os << LogIO::NORMAL1 << "Asp clean algorithm" << LogIO::POST;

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

    if (!itsIgnoreCenterBox)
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

  os << "Starting iteration"<< LogIO::POST;
  vector<Float> tempScaleSizes;
  itsIteration = itsStartingIter; // 0

  Matrix<Float> itsScale0 = Matrix<Float>(psfShape_p);
  Matrix<Complex>itsScaleXfr0 = Matrix<Complex> ();

  Matrix<Float> itsScale = Matrix<Float>(psfShape_p);
  Matrix<Complex>itsScaleXfr = Matrix<Complex> ();

  // Define a subregion so that the peak is centered
  IPosition support(model.shape());
  support(0) = max(Int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support(0)); //ms-clean's way
  support(1) = max(Int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support(1));
  IPosition inc(model.shape().nelements(), 1);

  for (Int ii = itsStartingIter; ii < itsMaxNiter; ii++)
  {
    //cout << "cur iter " << itsIteration << " max iter is "<< itsMaxNiter << endl;
    itsIteration++;

    // make single optimized scale image
    os << "Making optimized scale " << itsOptimumScaleSize << LogIO::POST;

    if (itsSwitchedToHogbom)
    {
      makeScaleImage(itsScale0, 0.0/*, itsStrengthOptimum*/, itsPositionOptimum);
      fft.fft0(itsScaleXfr0, itsScale0);
    	itsScale = 0.0;
    	itsScale = itsScale0;
    	itsScaleXfr.resize();
      itsScaleXfr = itsScaleXfr0;
    }
    else
    {
      makeScaleImage(itsScale, itsOptimumScaleSize/*, itsStrengthOptimum*/, itsPositionOptimum);
      itsScaleXfr.resize();
      fft.fft0(itsScaleXfr, itsScale);
    }

    // trigger hogbom when itsStrengthOptimum or itsPeakResidual is small enough
    if (itsNormMethod == 1) // only Norm Method 1 needs hogbom for speedup
    {
    	//if (!itsSwitchedToHogbom && abs(itsStrengthOptimum) < 0.001) // M31 value - new Asp + gaussian
      //if (!itsSwitchedToHogbom && abs(itsStrengthOptimum) < 2.8) // M31 value-new asp: 1k->5k
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 8e-5 && abs(itsStrengthOptimum) < 1e-4) // G55
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 7e-3 && abs(itsStrengthOptimum) < 1e-7) // Points
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 0.138) //GSL M100 channel 22
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 0.15) // GSL M100 channel 22 & 23 & others
      //if (!itsSwitchedToHogbom && (abs(itsPeakResidual) < 2.5 || abs(itsStrengthOptimum) < 1e-3)) // GSL, CygA

      if(!itsSwitchedToHogbom && (abs(itsPeakResidual) < itsFusedThreshold
         || abs(itsStrengthOptimum) < (5e-4 * itsFusedThreshold))) // GSL, CygA.
      	// 5e-4 is a experimental number here assuming under that threshold itsStrengthOptimum is too small to take affect.
      {
  	    os << "Switch to hogbom b/c peak residual or optimum strength is small enough: " << itsFusedThreshold << LogIO::POST;
  	    switchedToHogbom();
      }
      /*if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 1.3e-3) // Points
      {
        cout << "Switch to hogbom b/c optimum strength is small enough: " << itsStrenThres << endl;
        switchedToHogbom();
      }*/
    }

    if (!itsSwitchedToHogbom)
    {
	    if (itsNumIterNoGoodAspen.size() >= 10)
	  	  itsNumIterNoGoodAspen.pop_front(); // only track the past 10 iters
	    if (itsOptimumScaleSize == 0)
	      itsNumIterNoGoodAspen.push_back(1); // Zhang 2018 fused-Asp approach
	    else
	      itsNumIterNoGoodAspen.push_back(0);
    }

    // Now add to the total flux
    totalFlux += (itsStrengthOptimum*itsGain);
    itsTotalFlux = totalFlux;

    if(ii == itsStartingIter)
    {
      itsMaximumResidual = abs(itsStrengthOptimum);
      tmpMaximumResidual = itsMaximumResidual;
      os << "Initial maximum residual is " << itsMaximumResidual;
      if( !itsMask.null() )
        os << " within the mask ";

      os << LogIO::POST;
    }

    // Various ways of stopping:
    //    1. stop if below threshold. 1e-6 is an experimental number
    if (!itsSwitchedToHogbom && abs(itsStrengthOptimum) < (1e-6 * itsFusedThreshold))
    {
    	//cout << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<< ii << endl;
      os << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<<
            ii << LogIO::POST;
      os << "Optimum flux is " << abs(itsStrengthOptimum) << LogIO::POST;
      converged = 1;
      break;
    }
    //    2. negatives on largest scale?
    if ((itsNscales > 1) && itsStopAtLargeScaleNegative &&
    	  itsOptimumScale == (itsNInitScales - 1) &&
        itsStrengthOptimum < 0.0)
    {
      os << "Reached negative on largest scale" << LogIO::POST;
      converged = -2;
      break;
    }
    //  3. stop point mode at work
    if (itsStopPointMode > 0)
    {
      if (itsOptimumScale == 0)
        stopPointModeCounter++;
      else
        stopPointModeCounter = 0;

      if (stopPointModeCounter >= itsStopPointMode)
      {
        os << "Cleaned " << stopPointModeCounter <<
          " consecutive components from the smallest scale, stopping prematurely"
           << LogIO::POST;
        itsDidStopPointMode = true;
        converged = -1;
        break;
      }
    }
    //4. Diverging large scale
    //If actual value is 50% above the maximum residual. ..good chance it will not recover at this stage
    if(((abs(itsStrengthOptimum)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0))
       && !(itsStopAtLargeScaleNegative))
    {
      cout << "Diverging due to large scale?" << endl;
      os << "Diverging due to large scale?" << LogIO::POST;
      os << "itsStrengthOptimum " << itsStrengthOptimum << " tmp " << tmpMaximumResidual << LogIO::POST;
       //clean is diverging most probably due to the large scale
      converged=-2;
      break;
    }
    //5. Diverging for some other reason; may just need another CS-style reconciling
    if((abs(itsStrengthOptimum)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0))
    {
      os << "Diverging due to unknown reason" << LogIO::POST;
      converged=-3;
      break;
    }

    if (itsIteration == itsStartingIter + 1)
      os << "iteration    MaximumResidual   CleanedFlux" << LogIO::POST;
    if ((itsIteration % (itsMaxNiter/10 > 0 ? itsMaxNiter/10 : 1)) == 0)
    {
      //Good place to re-up the fiducial maximum residual
      //tmpMaximumResidual=abs(itsStrengthOptimum);
      os << itsIteration <<"      "<<itsStrengthOptimum<<"      "
         << totalFlux <<LogIO::POST;
    }

    //IPosition blc(itsPositionOptimum - support/2);
    //IPosition trc(itsPositionOptimum + support/2 - 1);
    // try 2.5 sigma
    Int sigma5 = (Int)(5 * itsOptimumScaleSize / 2);
    IPosition blc(itsPositionOptimum - sigma5);
    IPosition trc(itsPositionOptimum + sigma5 -1);

    LCBox::verify(blc, trc, inc, model.shape());
    IPosition blcPsf(blc);
    IPosition trcPsf(trc);
    //blcDirty = blc;
    //trcDirty = trc;

    // Update the model image
    Matrix<Float> modelSub = model(blc, trc);
    Float scaleFactor;
    scaleFactor = itsGain * itsStrengthOptimum;
    Matrix<Float> scaleSub = (itsScale)(blcPsf,trcPsf);
    modelSub += scaleFactor * scaleSub;

    // Now update the residual image
    // PSF * model
    Matrix<Complex> cWork;
    cWork = ((*itsXfr)*(itsScaleXfr)); //Asp's
    Matrix<Float> itsPsfConvScale = Matrix<Float>(psfShape_p);
    fft.fft0(itsPsfConvScale, cWork, false);
    fft.flip(itsPsfConvScale, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
    Matrix<Float> psfSub = (itsPsfConvScale)(blcPsf, trcPsf);
    Matrix<Float> dirtySub=(*itsDirty)(blc,trc);

    /* debug info
    float maxvalue;
    IPosition peakpos;
    findMaxAbs(psfSub, maxvalue, peakpos);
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
    cout << " maxPsfSub " << max(fabs(psfSub)) << " maxPsfConvScale " << max(fabs(itsPsfConvScale)) << " itsGain " << itsGain << endl;*/
    os << "itsStrengthOptimum " << itsStrengthOptimum << LogIO::POST;

    // subtract the peak that we found from the dirty image
    dirtySub -= scaleFactor * psfSub;

    // further update the model and residual with the remaining aspen of the active-set
    // This is no longer needed since we found out using the last Aspen to update model/residual is good enough
    /*if (itsOptimumScaleSize != 0)
    {
    	bool aspenUnchanged = true;
    	if ((Int)itsGoodAspActiveSet.size() <= 1)
    		aspenUnchanged = false;

      for (scale = 0; scale < (Int)itsGoodAspActiveSet.size() - 1; ++scale)
      // -1 because we counted the latest aspen in the previous step already
      {
        if (itsPrevAspActiveSet[scale] == itsGoodAspActiveSet[scale])
          continue;

        cout << "I have active-set to adjust" << endl;
        aspenUnchanged = false;
        // "center" is unchanged for aspen
        IPosition blc1(itsGoodAspCenter[scale] - support/2);
        IPosition trc1(itsGoodAspCenter[scale] + support/2 - 1);
        LCBox::verify(blc1, trc1, inc, model.shape());

        IPosition blcPsf1(blc1);
        IPosition trcPsf1(trc1);

        Matrix<Float> modelSub1 = model(blc1, trc1);
        Matrix<Float> dirtySub1 = (*itsDirty)(blc1,trc1);

        // First remove the previous values of aspen in the active-set
        cout << "aspclean: restore with previous scale " << itsPrevAspActiveSet[scale];
        cout << " amp " << itsPrevAspAmplitude[scale] << endl;

        makeScaleImage(itsScale, itsPrevAspActiveSet[scale], itsPrevAspAmplitude[scale], itsGoodAspCenter[scale]);
        itsScaleXfr.resize();
        fft.fft0(itsScaleXfr, itsScale);
        Matrix<Float> scaleSubPrev = (itsScale)(blcPsf1,trcPsf1);
        const float scaleFactorPrev = itsGain * itsPrevAspAmplitude[scale];
        // restore the model image...
        modelSub1 -= scaleFactorPrev * scaleSubPrev;
        // restore the residual image
        Matrix<Complex> cWorkPrev;
        cWorkPrev = ((*itsXfr)*(itsScaleXfr));
        Matrix<Float> itsPsfConvScalePrev = Matrix<Float>(psfShape_p);
        fft.fft0(itsPsfConvScalePrev, cWorkPrev, false);
        fft.flip(itsPsfConvScalePrev, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
        Matrix<Float> psfSubPrev = (itsPsfConvScalePrev)(blcPsf1, trcPsf1);
        dirtySub1 += scaleFactorPrev * psfSubPrev;

        // Then update with the new values of aspen in the active-set
        cout << "aspclean: update with new scale " << itsGoodAspActiveSet[scale];
        cout << " amp " << itsGoodAspAmplitude[scale] << endl;
        makeScaleImage(itsScale, itsGoodAspActiveSet[scale], itsGoodAspAmplitude[scale], itsGoodAspCenter[scale]);
        itsScaleXfr.resize();
        fft.fft0(itsScaleXfr, itsScale);
        Matrix<Float> scaleSubNew = (itsScale)(blcPsf1,trcPsf1);
        const float scaleFactorNew = itsGain * itsGoodAspAmplitude[scale];

        // Now do the addition of the active-set scales to the model image...
        modelSub1 += scaleFactorNew * scaleSubNew;
        // Now subtract the active-set scales from the residual image
        Matrix<Complex> cWorkNew;
        cWorkNew = ((*itsXfr)*(itsScaleXfr));
        Matrix<Float> itsPsfConvScaleNew = Matrix<Float>(psfShape_p);
        fft.fft0(itsPsfConvScaleNew, cWorkNew, false);
        fft.flip(itsPsfConvScaleNew, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
        Matrix<Float> psfSubNew = (itsPsfConvScaleNew)(blcPsf1, trcPsf1);
        dirtySub1 -= scaleFactorNew * psfSubNew;
      } //update updating model/residual from aspen in active-set

      // switch to hogbom if aspen is unchaned?
	    / *if (!itsSwitchedToHogbom && aspenUnchanged)
	    {
	    	cout << "Switched to hogbom b/c aspen is unchanged" << endl;
	    	switchedToHogbom();
	    }* /
    }*/

    Float maxVal=0;
    IPosition posmin((*itsDirty).shape().nelements(), 0);
    Float minVal=0;
    IPosition posmax((*itsDirty).shape().nelements(), 0);
    minMaxMasked(minVal, maxVal, posmin, posmax, (*itsDirty), itsInitScaleMasks[0]);
    itsPeakResidual = (fabs(maxVal) > fabs(minVal)) ? fabs(maxVal) : fabs(minVal);
    os << "current peakres " << itsPeakResidual << LogIO::POST;
    //cout << "after: itsDirty optPos " << (*itsDirty)(itsPositionOptimum) << endl;

    // If we switch to hogbom (i.e. only have 0 scale size),
    // we still need to do the following Aspen update to get the new optimumStrength
    if (itsSwitchedToHogbom)
    {
      if (itsNumHogbomIter == 0)
      {
        itsSwitchedToHogbom = false;
        os << "switched back to Asp." << LogIO::POST;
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

  // memory used
  //itsUsedMemoryMB = double(HostInfo::memoryUsed()/1024);
  //cout << "Memory allocated in aspclean " << itsUsedMemoryMB << " MB." << endl;

  if(!converged)
    os << "Failed to reach stopping threshold" << LogIO::POST;

  return converged;
}

// MT asp-clean
Int AspMatrixCleaner::mtaspclean()
{
  LogIO os(LogOrigin("AspMatrixCleaner", "mtaspclean()", WHERE));
  os << LogIO::NORMAL1 << "MT Asp clean algorithm" << LogIO::POST;

  Int scale;

  //no need to use all cores if possible
  Int nth = itsNscales;
#ifdef _OPENMP

    nth = min(nth, omp_get_max_threads());

#endif

  // Start the iteration
  Float totalFlux=0.0;
  Int converged=0;
  Float tmpMaximumResidual = 0.0;

  os << "Starting iteration"<< LogIO::POST;
  vector<Float> tempScaleSizes;
  itsIteration = itsStartingIter; // 0

  Matrix<Float> itsScale0 = Matrix<Float>(gip);
  Matrix<Complex> itsScaleXfr0 = Matrix<Complex> ();

  Matrix<Float> itsScale = Matrix<Float>(gip);
  Matrix<Complex> itsScaleXfr = Matrix<Complex> ();

  // Define a subregion so that the peak is centered
  IPosition support(gip);
  //support(0) = max(Int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support(0)); //ms-clean's way
  //support(1) = max(Int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support(1));

  // try beampatch - same as mtmfs' buildImagePatches()
  Int psupport = findBeamPatch(itsInitScaleSizes[itsNInitScales-1], nx_p, ny_p);
  support(0) = psupport;
  support(1) = psupport;
  // Generic support-size.
  psfsupport_p = IPosition(2, psupport, psupport);
  psfpeak_p = IPosition(2, psupport/2, psupport/2);

  IPosition inc(2, 1);

  for (Int ii = itsStartingIter; ii < itsMaxNiter; ii++)
  {
    //cout << "cur iter " << itsIteration << " max iter is "<< itsMaxNiter << endl;
    itsIteration++;

    // make single optimized scale image
    os << "Making optimized scale " << itsOptimumScaleSize << LogIO::POST;
    cout << "Making optimized scale " << itsOptimumScaleSize << endl;

    /*if (itsSwitchedToHogbom)
    {
      makeScaleImage(itsScale0, 0.0, itsStrengthOptimum, itsPositionOptimum);
      fft.fft0(itsScaleXfr0, itsScale0);
      itsScale = 0.0;
      itsScale = itsScale0;
      itsScaleXfr.resize();
      itsScaleXfr = itsScaleXfr0;
    }
    else
    {
      makeScaleImage(itsScale, itsOptimumScaleSize, itsStrengthOptimum, itsPositionOptimum);
      itsScaleXfr.resize();
      fft.fft0(itsScaleXfr, itsScale);
    }*/

    // save scales & its FFT
    IPosition immid(2,nx_p/2, ny_p/2);
    makeMTScaleImage(itsScale0, 0.0);
    fft.fft0(itsScaleXfr0, itsScale0);
    Matrix<Float> psfpatch0 = (itsScale0)(immid-psfsupport_p/2, immid+psfsupport_p/2-IPosition(2,1,1));
    //vecScales_p[0] = itsScale0;
    vecScales_p[0] = psfpatch0;
    vecScalesFT_p[0] = itsScaleXfr0;

    // Opt scale which can be 0 scale too. There may be more efficient way to handle 0 scale as opt scale.
    makeMTScaleImage(itsScale, itsOptimumScaleSize);
    itsScaleXfr.resize();
    fft.fft0(itsScaleXfr, itsScale);
    Matrix<Float> psfpatch = (itsScale)(immid-psfsupport_p/2, immid+psfsupport_p/2-IPosition(2,1,1));
    //vecScales_p[1] = itsScale;
    vecScales_p[1] = psfpatch;
    vecScalesFT_p[1] = itsScaleXfr;

    // try beampatch - same as mtmfs' buildImagePatches()
    /*Int psupport = setSupport(itsOptimumScaleSize, nx_p, ny_p);
    support(0) = psupport;
    support(1) = psupport;*/

    IPosition blc(itsPositionOptimum - support/2); // mtmfs
    IPosition trc(itsPositionOptimum + support/2 - 1);
    // try 2.5 sigma
    /*Int sigma5 = (Int)(5 * itsOptimumScaleSize / 2);
    IPosition blc(itsPositionOptimum - sigma5);
    IPosition trc(itsPositionOptimum + sigma5 -1);*/
    LCBox::verify(blc, trc, inc, gip);

    IPosition blcPsf(blc + psfpeak_p - itsPositionOptimum);
    IPosition trcPsf(trc + psfpeak_p - itsPositionOptimum);
    LCBox::verify(blcPsf, trcPsf, inc, psfsupport_p);

   // Reconcile box sizes/locations with the image size
   makeBoxesSameSize(blc, trc, blcPsf, trcPsf);

    // Compute all convolutions and matA, invMatA
    // If matrix is not invertible, return!
    // This is done repeatedly because opt scale is different each time
    bool compPrinSol = false;
    bool usePatch = true;
    if (computeHessianPeak(compPrinSol, usePatch, blcPsf, trcPsf) == -1)
      return -1;

    // Only need to do once for init. The rest of the RHS update is handled by updateRHS
    // matR = residuals * the opt scale
    if (ii == itsStartingIter)
    {
      os << "Calculating convolutions of residual images with the optimal scale" << LogIO::POST;
      cout << "Calculating convolutions of residual images with the optimal scale" << endl;
      computeRHS();
    }

    // solve matCoeffs (amplitudes) from invMatA and matR
    for(scale=0; scale<nscales_p; scale++)
      solveMatrixEqn(ntaylor_p, scale, blc, trc);
    //cout << "matCoeffs_p[IND2(0,0)] " << matCoeffs_p[IND2(0,0)](itsPositionOptimum) << endl;
    cout << "matCoeffs_p[IND2(0,1)] " << matCoeffs_p[IND2(0,1)](itsPositionOptimum) << endl;

    // updates itsPeakResidual
    cout << "updates itsPeakResidual" << endl;
    updatePeakResidual();

    if(ii == itsStartingIter)
    {
      tmpMaximumResidual = itsPeakResidual;
      os << "Initial maximum residual is " << itsPeakResidual;
      if( !itsMask.null() )
        os << " within the mask ";

      os << LogIO::POST;
    }

    // Various ways of stopping
    // matCoeffs should be available now.
    checkMTConvergence(converged, tmpMaximumResidual);

    // Break out of minor-cycle loop
    if(converged != 0)
        break;

    // determine if switch to hogbom or not
    // genie redo this
    // trigger hogbom when optimal strength or itsPeakResidual is small enough
    if (itsNormMethod == 1) // only Norm Method 1 needs hogbom for speedup
    {
      if(!itsSwitchedToHogbom && (abs(itsPeakResidual) < itsFusedThreshold
         || abs(getOptStrength()) < (5e-4 * itsFusedThreshold))) // GSL, CygA.
        // 5e-4 is a experimental number here assuming under that threshold opt strength is too small to take affect.
      {
        os << "Switch to hogbom b/c peak residual or optimum strength is small enough: " << itsFusedThreshold << LogIO::POST;
        switchedToHogbom();
      }
    }

    if (!itsSwitchedToHogbom)
    {
      if (itsNumIterNoGoodAspen.size() >= 10)
        itsNumIterNoGoodAspen.pop_front(); // only track the past 10 iters
      if (itsOptimumScaleSize == 0)
        itsNumIterNoGoodAspen.push_back(1); // Zhang 2018 fused-Asp approach
      else
        itsNumIterNoGoodAspen.push_back(0);
    }

    // Update the model and matR from cubeA and matCoeffs
    // also updates flux counters by nterm
    cout << "update model and rhs" << endl;
    updateModelAndRHS(itsGain, blc, trc, blcPsf, trcPsf);

    // Fill the updated residual image for scale 0 back into vecDirty_p
    for(Int taylor=0; taylor<ntaylor_p; taylor++)
    {
      vecDirty_p[taylor] = matR_p[IND2(taylor,0)]; // This is the one that gets updated during iters.
      cout << "update residual: vecDirty_p[" << taylor <<"](positionOptimum) " << vecDirty_p[taylor](itsPositionOptimum) << " at " << itsPositionOptimum << endl;
    }

    // Update the model image
    /*Matrix<Float> modelSub = model(blc, trc);
    Float scaleFactor;
    scaleFactor = itsGain * itsStrengthOptimum;
    Matrix<Float> scaleSub = (itsScale)(blcPsf,trcPsf);
    modelSub += scaleFactor * scaleSub;

    // Now update the residual image
    // PSF * model
    Matrix<Complex> cWork;
    cWork = ((*itsXfr)*(itsScaleXfr)); //Asp's
    Matrix<Float> itsPsfConvScale = Matrix<Float>(psfShape_p);
    fft.fft0(itsPsfConvScale, cWork, false);
    fft.flip(itsPsfConvScale, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
    Matrix<Float> psfSub = (itsPsfConvScale)(blcPsf, trcPsf);
    Matrix<Float> dirtySub=(*itsDirty)(blc,trc);
    os << "itsStrengthOptimum " << itsStrengthOptimum << LogIO::POST;

    // subtract the peak that we found from the dirty image
    dirtySub -= scaleFactor * psfSub;*/

    // If we switch to hogbom (i.e. only have 0 scale size),
    // we still need to do the following Aspen update to get the new optimumStrength
    if (itsSwitchedToHogbom)
    {
      if (itsNumHogbomIter == 0)
      {
        itsSwitchedToHogbom = false;
        os << "switched back to Asp." << LogIO::POST;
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

  if(!converged)
    os << "Failed to reach stopping threshold" << LogIO::POST;

  // Print out flux counts so far
  {
    os << "Total flux by Taylor coefficient :";
    for(Int taylor=0; taylor<ntaylor_p; taylor++)
      os << "  [" << taylor << "]: " << totalTaylorFlux_p[taylor] ;
    os << LogIO::POST;
  }
  cout << "end of minor cycle: vecDirty_p[0](256,231) " << (vecDirty_p[0])(256,231) << endl;
  return converged;
}


Bool AspMatrixCleaner::destroyAspScales()
{
	destroyInitScales();
  destroyScales();

  for(uInt scale=0; scale < itsDirtyConvInitScales.nelements(); scale++)
    itsDirtyConvInitScales[scale].resize();

  itsDirtyConvInitScales.resize(0, true);

  return true;
}

Bool AspMatrixCleaner::destroyInitScales()
{
  for(uInt scale=0; scale < itsInitScales.nelements(); scale++)
    itsInitScales[scale].resize();
  for(uInt scale=0; scale < itsInitScaleXfrs.nelements(); scale++)
    itsInitScaleXfrs[scale].resize();
  for(uInt scale=0; scale < itsPsfConvInitScales.nelements(); scale++)
    itsPsfConvInitScales[scale].resize();

  itsInitScales.resize(0, true);
  itsInitScaleXfrs.resize(0, true);
  itsPsfConvInitScales.resize(0, true);

  return true;
}

Bool AspMatrixCleaner::destroyInitMasks()
{
  for(uInt scale=0; scale<itsInitScaleMasks.nelements();scale++)
    itsInitScaleMasks[scale].resize();

  itsInitScaleMasks.resize(0);

  return true;
}


float AspMatrixCleaner::getPsfGaussianWidth(ImageInterface<Float>& psf)
{
	LogIO os( LogOrigin("AspMatrixCleaner","getPsfGaussianWidth",WHERE) );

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

// Make a single initial scale size image by Gaussian
void AspMatrixCleaner::makeInitScaleImage(Matrix<Float>& iscale, const Float& scaleSize)
{
  LogIO os( LogOrigin("AspMatrixCleaner","makeInitScaleImage",WHERE) );

  const Int nx = iscale.shape()(0);
  const Int ny = iscale.shape()(1);
  iscale = 0.0;

  const Double refi = nx/2;
  const Double refj = ny/2;

  if(scaleSize == 0.0)
    iscale(Int(refi), Int(refj)) = 1.0;
  else
  {
    AlwaysAssert(scaleSize>0.0, AipsError);

    /*const Int mini = max(0, (Int)(refi - scaleSize));
    const Int maxi = min(nx-1, (Int)(refi + scaleSize));
    const Int minj = max(0, (Int)(refj - scaleSize));
    const Int maxj = min(ny-1, (Int)(refj + scaleSize));*/
    os << "Initial scale size " << scaleSize << " pixels." << LogIO::POST;

    //Gaussian2D<Float> gbeam(1.0/(sqrt(2*M_PI)*scaleSize), 0, 0, scaleSize, 1, 0);

    // has to make the whole scale image
    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        //const int px = i - refi;
        //const int py = j - refj;
        //iscale(i,j) = gbeam(px, py); // gbeam with the above def is equivalent to the following
        iscale(i,j) = (1.0/(sqrt(2*M_PI)*scaleSize))*exp(-(pow(i-refi,2) + pow(j-refj,2))*0.5/pow(scaleSize,2)); //this is for 1D, but represents Sanjay's and gives good init scale
        //iscale(i,j) = (1.0/(2*M_PI*pow(scaleSize,2)))*exp(-(pow(i-refi,2) + pow(j-refj,2))*0.5/pow(scaleSize,2)); // this is for 2D, gives unit area but bad init scale (always picks 0)
      }
    }

  }
}

// Make a single scale size image by Gaussian
void AspMatrixCleaner::makeScaleImage(Matrix<Float>& iscale, const Float& scaleSize/*, const Float& amp*/, const IPosition& center)
{

  const Int nx = iscale.shape()(0);
  const Int ny = iscale.shape()(1);
  iscale = 0.0;

  if(scaleSize == 0.0)
    iscale(Int(center[0]), Int(center[1])) = 1.0;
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

    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        //const int px = i;
        //const int py = j;
        // iscale(i,j) = gbeam(px, py); // this is equivalent to the following with the above gbeam definition
        // This is for 1D, but represents Sanjay's and gives good init scale
        // Note that "amp" is not used in the expression
        iscale(i,j) = (1.0/(sqrt(2*M_PI)*scaleSize))*exp(-(pow(i-center[0],2) + pow(j-center[1],2))*0.5/pow(scaleSize,2));

        // This is for 2D, gives unit area but bad init scale (always picks 0)
        // iscale(i,j) = (1.0/(2*M_PI*pow(scaleSize,2)))*exp(-(pow(i-center[0],2) + pow(j-center[1],2))*0.5/pow(scaleSize,2));
      }
    }

  }
}


void AspMatrixCleaner::setInitScaleXfrs(const Float width)
{
  if(itsInitScales.nelements() > 0)
    destroyAspScales();

  if (itsSwitchedToHogbom)
  {
  	itsNInitScales = 1;
  	itsInitScaleSizes.resize(itsNInitScales, false);
    itsInitScaleSizes = {0.0f};
  }
  else
  {
  	// try 0, width, 2width, 4width and 8width
  	itsNInitScales = 5;
  	itsInitScaleSizes.resize(itsNInitScales, false);
  	itsInitScaleSizes = {0.0f, width, 2.0f*width, 4.0f*width, 8.0f*width};
  }

  itsInitScales.resize(itsNInitScales, false);
  itsInitScaleXfrs.resize(itsNInitScales, false);
  fft = FFTServer<Float,Complex>(psfShape_p);
  for (int scale = 0; scale < itsNInitScales; scale++)
  {
    itsInitScales[scale] = Matrix<Float>(psfShape_p);
    makeInitScaleImage(itsInitScales[scale], itsInitScaleSizes[scale]);
    //cout << "made itsInitScales[" << scale << "] = " << itsInitScaleSizes[scale] << endl;
    itsInitScaleXfrs[scale] = Matrix<Complex> ();
    fft.fft0(itsInitScaleXfrs[scale], itsInitScales[scale]);
  }
}

// no longer used
// calculate the convolutions of the psf with the initial scales
void AspMatrixCleaner::setInitScalePsfs()
{
  itsPsfConvInitScales.resize((itsNInitScales+1)*(itsNInitScales+1), false);
  itsNscales = itsNInitScales; // # initial scales. This will be updated in defineAspScales later.

  Matrix<Complex> cWork;

  for (Int scale=0; scale < itsNInitScales; scale++)
  {
    //cout << "Calculating convolutions of psf for initial scale size " << itsInitScaleSizes[scale] << endl;
    //PSF * scale
    itsPsfConvInitScales[scale] = Matrix<Float>(psfShape_p);
    cWork=((*itsXfr)*(itsInitScaleXfrs[scale])*(itsInitScaleXfrs[scale]));
    fft.fft0((itsPsfConvInitScales[scale]), cWork, false);
    fft.flip(itsPsfConvInitScales[scale], false, false);

    for (Int otherscale = scale; otherscale < itsNInitScales; otherscale++)
    {
      AlwaysAssert(index(scale, otherscale) < Int(itsPsfConvInitScales.nelements()),
       AipsError);

      // PSF *  scale * otherscale
      itsPsfConvInitScales[index(scale,otherscale)] = Matrix<Float>(psfShape_p);
      cWork=((*itsXfr)*(itsInitScaleXfrs[scale])*(itsInitScaleXfrs[otherscale]));
      fft.fft0(itsPsfConvInitScales[index(scale,otherscale)], cWork, false);
    }
  }
}

// Set up the masks for the initial scales (i.e. 0, 1.5width, 5width and 10width)
Bool AspMatrixCleaner::setInitScaleMasks(const Array<Float> arrmask, const Float& maskThreshold)
{
  LogIO os(LogOrigin("AspMatrixCleaner", "setInitScaleMasks()", WHERE));

  destroyMasks();

  Matrix<Float> mask(arrmask);
  itsMask = new Matrix<Float>(mask.shape());
  itsMask->assign(mask);
  itsMaskThreshold = maskThreshold;
  noClean_p=(max(*itsMask) < itsMaskThreshold) ? true : false;

  if(itsMask.null() || noClean_p)
    return false;

  // make scale masks
  if(itsInitScaleSizes.size() < 1)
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
  for (int scale=0; scale < itsNInitScales; scale++)
  {
    // Mask * scale
    // Allow only 10% overlap by default, hence 0.9 is a default mask threshold
    // if thresholding is not used, just extract the real part of the complex mask
    itsInitScaleMasks[scale] = Matrix<Float>(itsMask->shape());
    cWork=((maskFT)*(itsInitScaleXfrs[scale]));
    fft.fft0(itsInitScaleMasks[scale], cWork, false);
    fft.flip(itsInitScaleMasks[scale], false, false);
    for (Int j=0 ; j < (itsMask->shape())(1); ++j)
    {
      for (Int k =0 ; k < (itsMask->shape())(0); ++k)
      {
        if(itsMaskThreshold > 0)
          (itsInitScaleMasks[scale])(k,j) =  (itsInitScaleMasks[scale])(k,j) > itsMaskThreshold ? 1.0 : 0.0;
      }
    }
    Float mysum = sum(itsInitScaleMasks[scale]);
    if (mysum <= 0.1) {
      os << LogIO::WARN << "Ignoring initial scale " << itsInitScaleSizes[scale] <<
  " since it is too large to fit within the mask" << LogIO::POST;
    }

  }

   Int nx = itsInitScaleMasks[0].shape()(0);
   Int ny = itsInitScaleMasks[0].shape()(1);

   /* Set the edges of the masks according to the scale size */
   // Set the values OUTSIDE the box to zero....
  for(Int scale=0; scale < itsNInitScales; scale++)
  {
    Int border = (Int)(itsInitScaleSizes[scale]*1.5);
    // bottom
    IPosition blc1(2, 0 , 0 );
    IPosition trc1(2, nx-1, border);
    IPosition inc1(2, 1);
    LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scale].shape());
    (itsInitScaleMasks[scale])(blc1, trc1) = 0.0;
    // top
    blc1[0]=0; blc1[1] = ny-border-1;
    trc1[0] = nx-1; trc1[1] = ny-1;
    LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scale].shape());
    (itsInitScaleMasks[scale])(blc1, trc1) = 0.0;
    // left
    blc1[0]=0; blc1[1]=border;
    trc1[0]=border; trc1[1] = ny-border-1;
    LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scale].shape());
    (itsInitScaleMasks[scale])(blc1, trc1) = 0.0;
    // right
    blc1[0] = nx-border-1; blc1[1]=border;
    trc1[0] = nx; trc1[1] = ny-border-1;
    LCBox::verify(blc1, trc1, inc1, itsInitScaleMasks[scale].shape());
    (itsInitScaleMasks[scale])(blc1,trc1) = 0.0;
  }

  return true;
}

void AspMatrixCleaner::maxDirtyConvInitScales(float& strengthOptimum, int& optimumScale, IPosition& positionOptimum)
{
  LogIO os(LogOrigin("AspMatrixCleaner", "maxDirtyConvInitScales()", WHERE));

  /* It seems we don't need the following to define a region. Using minMaxMasked should be sufficient.

  const int nx = itsDirty->shape()[0];
  const int ny = itsDirty->shape()[1];

  IPosition blcDirty(itsDirty->shape().nelements(), 0);
  IPosition trcDirty(itsDirty->shape() - 1);

  if(!itsMask.null())
  {
    os << "Finding initial scales for Asp using given mask" << LogIO::POST;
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
        return;

      os << LogIO::NORMAL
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
    os << LogIO::NORMAL << "Finding initial scales using the entire image" << LogIO::POST;*/

  Vector<Float> maxima(itsNInitScales);
  Block<IPosition> posMaximum(itsNInitScales);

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

    for (int scale = 0; scale < itsNInitScales; ++scale)
    {
      // Find absolute maximum for the dirty image
      maxima(scale) = 0;
      posMaximum[scale] = IPosition(2/*itsDirty->shape().nelements()*/, 0);

      /* debug info
      Float maxVal=0;
      Float minVal=0;
      IPosition posmin(itsDirty->shape().nelements(), 0);
      IPosition posmax(itsDirty->shape().nelements(), 0);
      minMaxMasked(minVal, maxVal, posmin, posmax, itsDirtyConvInitScales[scale], itsInitScaleMasks[scale]);
      cout << "DirtyConvInitScale " << scale << ": min " << minVal << " max " << maxVal << endl;
      cout << "posmin " << posmin << " posmax " << posmax << endl; */

      if (!itsMask.null())
      {
        findMaxAbsMask(itsDirtyConvInitScales[scale], itsInitScaleMasks[scale],
          maxima(scale), posMaximum[scale]);
      }
      else
        findMaxAbs(itsDirtyConvInitScales[scale], maxima(scale), posMaximum[scale]);

      if (itsNormMethod == 2)
      {
        if (scale > 0)
        {
  	      float normalization;
  	      //normalization = 2 * M_PI / pow(itsInitScaleSizes[scale], 2); //sanjay's
  	      //normalization = 2 * M_PI / pow(itsInitScaleSizes[scale], 1); // this looks good on M31 but bad on G55
          normalization = sqrt(2 * M_PI *itsInitScaleSizes[scale]); //GSL. Need to recover and re-norm later
  	      maxima(scale) /= normalization;
        } //sanjay's code doesn't normalize peak here.
         // Norm Method 2 may work fine with GSL with derivatives, but Norm Method 1 is still the preferred approach.
      }
    }
  //}//End parallel section

  // Find the peak residual among the 4 initial scales, which will be the next Aspen
  for (int scale = 0; scale < itsNInitScales; scale++)
  {
    if(abs(maxima(scale)) > abs(strengthOptimum))
    {
      optimumScale = scale;
      strengthOptimum = maxima(scale);
      positionOptimum = posMaximum[scale];
    }
  }

  if (optimumScale > 0)
  {
    //const float normalization = 2 * M_PI / (pow(1.0/itsPsfWidth, 2) + pow(1.0/itsInitScaleSizes[optimumScale], 2)); // sanjay
    const float normalization = sqrt(2 * M_PI / (pow(1.0/itsPsfWidth, 2) + pow(1.0/itsInitScaleSizes[optimumScale], 2))); // this is good.

    // norm method 2 recovers the optimal strength and then normalize it to get the init guess
    if (itsNormMethod == 2)
      strengthOptimum *= sqrt(2 * M_PI *itsInitScaleSizes[optimumScale]); // this is needed if we also first normalize and then compare.

    strengthOptimum /= normalization;
    // cout << "normalization " << normalization << " strengthOptimum " << strengthOptimum << endl;
  }

  AlwaysAssert(optimumScale < itsNInitScales, AipsError);
}

// ALGLIB
vector<Float> AspMatrixCleaner::getActiveSetAspen()
{
  LogIO os(LogOrigin("AspMatrixCleaner", "getActiveSetAspen()", WHERE));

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
  	itsNInitScales = itsInitScaleSizes.size();

  // Dirty * initial scales
  Matrix<Complex> dirtyFT;
  if (ntaylor_p > 1) //wide-band
    fft.fft0(dirtyFT, vecDirty_p[0]); //use 0 nterm residual to getActiveSetAspen
  else //narrow-band
    fft.fft0(dirtyFT, *itsDirty);

  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width
  //cout << "itsInitScaleSizes.size() " << itsInitScaleSizes.size() << " itsInitScales.size() " << itsInitScales.size() << " NInitScales # " << itsNInitScales << endl;
  for (int scale=0; scale < itsNInitScales; scale++)
  {
    Matrix<Complex> cWork;

    itsDirtyConvInitScales[scale] = Matrix<Float>(psfShape_p);
    cWork=((dirtyFT)*(itsInitScaleXfrs[scale]));
    fft.fft0((itsDirtyConvInitScales[scale]), cWork, false);
    fft.flip((itsDirtyConvInitScales[scale]), false, false);

    //cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << max(fabs(itsInitScales[scale])) << endl;
    //cout << " max itsInitScaleXfrs[" << scale << "] = " << max(fabs(itsInitScaleXfrs[scale])) << endl;
  }

  float strengthOptimum = 0.0;
  int optimumScale = 0;
  IPosition positionOptimum(2/*itsDirty->shape().nelements()*/, 0);
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);
  os << "Peak among the smoothed residual image is " << strengthOptimum  << " and initial scale: " << optimumScale << LogIO::POST;
  //cout << " its itsDirty is " << (*itsDirty)(positionOptimum);
  cout << "Peak among the smoothed residual image (strengthOptimum) is " << strengthOptimum  << " and initial scale: " << optimumScale << endl;
  cout << " its dirty vecDirty_p[0] is " << (vecDirty_p[0])(positionOptimum);
  cout << " at location " << positionOptimum[0] << " " << positionOptimum[1] << endl;


  itsStrengthOptimum = strengthOptimum;
  itsPositionOptimum = positionOptimum;
  itsOptimumScale = optimumScale;
  itsOptimumScaleSize = itsInitScaleSizes[optimumScale];

  // initial scale size = 0 gives the peak res, so we don't
  // need to do the LBFGS optimization for it
  if (itsOptimumScale == 0)
    return {};
  else
  {
    // the new aspen is always added to the active-set
    vector<Float> tempx;
    vector<IPosition> activeSetCenter;

    tempx.push_back(strengthOptimum);
    tempx.push_back(itsInitScaleSizes[optimumScale]);
    activeSetCenter.push_back(positionOptimum);

    // initialize alglib option
	  unsigned int length = tempx.size();
    real_1d_array x;
	  x.setlength(length);

	  // initialize starting point
	  for (unsigned int i = 0; i < length; i+=2)
	  {
	      x[i] = tempx[i];
	      x[i+1] = tempx[i+1];
	  }

    ParamAlglibObj *ptrParam;
    /*if (ntaylor_p > 1) //wide-band
    {
      ParamAlglibObj optParam(vecDirty_p[0], vecPsfFT_p[0], activeSetCenter, fft);
      ptrParam = &optParam;
    }
    else //narrow-band
    {*/
    /*itsDirty=new Matrix<Float>(psfShape_p);
    itsDirty->assign(vecDirty_p[0]);
    itsXfr=new Matrix<Complex>();
    itsXfr->assign(vecPsfFT_p[0]);*/
    if (ntaylor_p > 1)
      itsDirty->assign(vecDirty_p[0]); // update residual
	  ParamAlglibObj optParam(*itsDirty, *itsXfr, activeSetCenter, fft);
    ptrParam = &optParam;
    //}

	  real_1d_array s = "[1,1]";
	  double epsg = 1e-3;
	  double epsf = 1e-3;
	  double epsx = 1e-3;
	  ae_int_t maxits = 5;
	  minlbfgsstate state;
	  minlbfgscreate(1, x, state);
	  minlbfgssetcond(state, epsg, epsf, epsx, maxits);
	  minlbfgssetscale(state, s);
	  minlbfgsreport rep;
	  alglib::minlbfgsoptimize(state, objfunc_alglib, NULL, (void *) ptrParam);
	  minlbfgsresults(state, x, rep);
	  //double *x1 = x.getcontent();
	  //cout << "x1[0] " << x1[0] << " x1[1] " << x1[1] << endl;

	  // end alglib bfgsoptimization

    double amp = x[0]; // i
    double scale = x[1]; // i+1
    scale = (scale = fabs(scale)) < 0.4 ? 0 : scale;
    itsGoodAspAmplitude.push_back(amp); // active-set amplitude
    itsGoodAspActiveSet.push_back(scale); // active-set

    itsStrengthOptimum = amp;
    itsOptimumScaleSize = scale;
    itsGoodAspCenter = activeSetCenter;

    // debug
    os << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << LogIO::POST;
    cout << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << endl;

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


// gsl lbfgs
/*
vector<Float> AspMatrixCleaner::getActiveSetAspen()
{
  LogIO os(LogOrigin("AspMatrixCleaner", "getActiveSetAspen()", WHERE));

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
  	itsNInitScales = itsInitScaleSizes.size();

  // Dirty * initial scales
  Matrix<Complex> dirtyFT;
  FFTServer<Float,Complex> fft(itsDirty->shape());
  fft.fft0(dirtyFT, *itsDirty);
  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width

  for (int scale=0; scale < itsNInitScales; scale++)
  {
    Matrix<Complex> cWork;

    itsDirtyConvInitScales[scale] = Matrix<Float>(itsDirty->shape());
    cWork=((dirtyFT)*(itsInitScaleXfrs[scale]));
    fft.fft0((itsDirtyConvInitScales[scale]), cWork, false);
    fft.flip((itsDirtyConvInitScales[scale]), false, false);

    // cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << max(fabs(itsInitScales[scale])) << endl;
    // cout << " max itsInitScaleXfrs[" << scale << "] = " << max(fabs(itsInitScaleXfrs[scale])) << endl;
  }

  float strengthOptimum = 0.0;
  int optimumScale = 0;
  IPosition positionOptimum(itsDirty->shape().nelements(), 0);
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);
  //itsPrevAspActiveSet.resize(0);
  //itsPrevAspAmplitude.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);
  os << "Peak among the smoothed residual image is " << strengthOptimum  << " and initial scale: " << optimumScale << LogIO::POST;
  // cout << " its itsDirty is " << (*itsDirty)(positionOptimum);
  // cout << " at location " << positionOptimum[0] << " " << positionOptimum[1] << " " << positionOptimum[2];

  // memory used
  //itsUsedMemoryMB = double(HostInfo::memoryUsed()/1024);
  //cout << "Memory allocated in getActiveSetAspen " << itsUsedMemoryMB << " MB." << endl;

  itsStrengthOptimum = strengthOptimum;
  itsPositionOptimum = positionOptimum;
  itsOptimumScale = optimumScale;
  itsOptimumScaleSize = itsInitScaleSizes[optimumScale];

  // initial scale size = 0 gives the peak res, so we don't
  // need to do the LBFGS optimization for it
  if (itsOptimumScale == 0)
    return {};
  else
  {
    // AlwaysAssert(itsAspScaleSizes.size() == itsAspAmplitude.size(), AipsError);
    // AlwaysAssert(itsAspScaleSizes.size() == itsAspCenter.size(), AipsError);

    // No longer needed. heuristiclly determine active set for speed up
    /*Float resArea = 0.0;
    Int nX = itsDirty->shape()(0);
    Int nY = itsDirty->shape()(1);

    for (Int j = 0; j < nY; ++j)
    {
      for(Int i = 0; i < nX; ++i)
        resArea += abs((*itsDirty)(i,j));
    }
    const Float lamda = 318; //M31 new Asp - gold

    const Float threshold = lamda * resArea;

    vector<Float> tempx;
    vector<IPosition> activeSetCenter;

    vector<pair<Float,int>> vp; //(LenDev, idx)

    sort(vp.begin(),vp.end(), [](const pair<Float,int> &l, const pair<Float,int> &r) {return l.first > r.first;});

    // select the top 5
    vector<int> goodvp;
    for (unsigned int i = 0; i < vp.size(); i++)
    {
      if (i >= 20)
        break;
      goodvp.push_back(vp[i].second);
    }
    sort(goodvp.begin(), goodvp.end(), [](const int &l, const int &r) {return l > r;});

    for (unsigned int i = 0; i < goodvp.size(); i++)
    {
      tempx.push_back(itsAspAmplitude[goodvp[i]]);
      tempx.push_back(itsAspScaleSizes[goodvp[i]]);
      activeSetCenter.push_back(itsAspCenter[goodvp[i]]);
      itsAspAmplitude.erase(itsAspAmplitude.begin() + goodvp[i]);
      itsAspScaleSizes.erase(itsAspScaleSizes.begin() + goodvp[i]);
      itsAspCenter.erase(itsAspCenter.begin() + goodvp[i]);
      itsAspGood.erase(itsAspGood.begin() + goodvp[i]);
    }* /

    // the new aspen is always added to the active-set
    vector<Float> tempx;
    vector<IPosition> activeSetCenter;

    tempx.push_back(strengthOptimum);
    tempx.push_back(itsInitScaleSizes[optimumScale]);
    activeSetCenter.push_back(positionOptimum);

    // GSL: set the initial guess
    unsigned int length = tempx.size();
    gsl_vector *x = NULL;
    x = gsl_vector_alloc(length);
    gsl_vector_set_zero(x);

    for (unsigned int i = 0; i < length; i+=2)
    {
      gsl_vector_set(x, i, tempx[i]);
      gsl_vector_set(x, i+1, tempx[i+1]);

      // No longer needed. save aspen before optimization
      // itsPrevAspAmplitude.push_back(tempx[i]); // active-set amplitude before bfgs
      // itsPrevAspActiveSet.push_back(tempx[i+1]); // prev active-set before bfgs
    }

    // GSL optimization
    //fdf
    gsl_multimin_function_fdf my_func;
    gsl_multimin_fdfminimizer *s = NULL;

    // setupSolver
    ParamObj optParam(*itsDirty, *itsXfr, activeSetCenter);
    ParamObj *ptrParam;
    ptrParam = &optParam;
    // fdf
    const gsl_multimin_fdfminimizer_type *T;
    T = gsl_multimin_fdfminimizer_vector_bfgs2;
    s = gsl_multimin_fdfminimizer_alloc(T, length);
    my_func.n      = length;
    my_func.f      = my_f;
    my_func.df     = my_df;
    my_func.fdf    = my_fdf;
    my_func.params = (void *)ptrParam;

    // fdf
    const float InitStep = gsl_blas_dnrm2(x);
    gsl_multimin_fdfminimizer_set(s, &my_func, x, InitStep, 0.1);

    // ---------- BFGS algorithm begin ----------
    // fdf
    findComponent(5, s); // has to be > =5
    //----------  BFGS algorithm end  ----------

    // update x is needed here.
    gsl_vector *optx = NULL;
    optx = gsl_multimin_fdfminimizer_x(s); //fdf
    // end GSL optimization

    // put the updated latest Aspen back to the active-set. Permanent list is no longer needed.
    //for (unsigned int i = 0; i < length; i+= 2)
    //{
      double amp = gsl_vector_get(optx, 0); // i
      double scale = gsl_vector_get(optx, 1); // i+1
      scale = (scale = fabs(scale)) < 0.4 ? 0 : scale;
      itsGoodAspAmplitude.push_back(amp); // active-set amplitude
      itsGoodAspActiveSet.push_back(scale); // active-set

      // No longer needed. permanent list that doesn't get clear
      //itsAspAmplitude.push_back(amp);
      //itsAspScaleSizes.push_back(scale);
      //itsAspCenter.push_back(activeSetCenter[i/2]);
    //}

    //itsStrengthOptimum = itsAspAmplitude[itsAspAmplitude.size() -1]; // the latest aspen is the last element of x
    //itsOptimumScaleSize = itsAspScaleSizes[itsAspScaleSizes.size() -1]; // the latest aspen is the last element of x
    itsStrengthOptimum = amp;
    itsOptimumScaleSize = scale;
    itsGoodAspCenter = activeSetCenter;

    // debug
    os << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << LogIO::POST;

    // free GSL stuff
    gsl_multimin_fdfminimizer_free(s); //fdf
    gsl_vector_free(x);
    //gsl_vector_free(optx); // Dont do it. Free this causes seg fault!!!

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
  }* /

  return itsGoodAspActiveSet; // return optimized scale
}*/

// Define the Asp scales without doing anything else
void AspMatrixCleaner::defineAspScales(vector<Float>& scaleSizes)
{
  sort(scaleSizes.begin(), scaleSizes.end());
  // No longe needed since we only update with the latest Aspen. Remove the duplicated scales
  // scaleSizes.erase(unique(scaleSizes.begin(),scaleSizes.end(),[](Float l, Float r) { return abs(l - r) < 1e-3; }), scaleSizes.end());

  itsNscales = Int(scaleSizes.size());
  itsScaleSizes.resize(itsNscales);
  itsScaleSizes = Vector<Float>(scaleSizes);  // make a copy that we can call our own

  // analytically calculate component scale by Asp 2016
  if (itsUseZhang)
  {
    for (Int i = 0; i < itsNscales; i++)
    {
      if (itsScaleSizes[i] >= itsPsfWidth)
        itsScaleSizes[i] = sqrt(pow(itsScaleSizes[i], 2) - pow(Float(itsPsfWidth), 2));
    }
  }
  // end Asp 2016

  itsScalesValid = true;
}

void AspMatrixCleaner::switchedToHogbom()
{
	LogIO os(LogOrigin("AspMatrixCleaner", "switchedToHogbom", WHERE));

	itsSwitchedToHogbom = true;
  itsNthHogbom += 1;
  itsNumIterNoGoodAspen.resize(0);
  //itsNumHogbomIter = ceil(100 + 50 * (exp(0.05*itsNthHogbom) - 1)); // zhang's formula
  itsNumHogbomIter = ceil(50 + 2 * (exp(0.05*itsNthHogbom) - 1)); // genie's formula
  os << "Run hogbom for " << itsNumHogbomIter << " iterations." << LogIO::POST;
}

void AspMatrixCleaner::setOrigDirty(const Matrix<Float>& dirty){
  itsOrigDirty=new Matrix<Float>(dirty.shape());
  itsOrigDirty->assign(dirty);
}

Bool AspMatrixCleaner::setNTaylorTerms(const int & nterms)
{
   ntaylor_p = nterms;
   psfntaylor_p = 2*nterms-1;
   totalTaylorFlux_p.resize(ntaylor_p);
   totalTaylorFlux_p.set(0.0);
   return true;
}

Int AspMatrixCleaner::allocateMemory(casacore::Int nx,casacore::Int ny)
{
  LogIO os(LogOrigin("AspMatrixCleaner", "allocateMemory()", WHERE));

  nx_p = nx;
  ny_p = ny;

  Int ntotal4d = (nscales_p*(nscales_p+1)/2) * (ntaylor_p*(ntaylor_p+1)/2);

  // shape of all matrices
  gip = IPosition(2, nx_p, ny_p);
  IPosition tgip(2, ntaylor_p, ntaylor_p);
  psfShape_p = gip;

  // Small HessianPeak matrix to be inverted for each point..
  matA_p.resize(nscales_p);
  invMatA_p.resize(nscales_p);
  for (Int i=0; i<nscales_p; i++)
  {
    matA_p[i].resize(tgip);
    invMatA_p[i].resize(tgip);
  }

  // I_D
  //dirtyFT_p.resize();

  cWork_p.resize();

  // Scales
  vecScales_p.resize(nscales_p);
  vecScalesFT_p.resize(nscales_p);
  vecWork_p.resize(nscales_p);
  for(Int i=0; i<nscales_p; i++)
  {
    //vecScales_p[i].resize(gip);
    vecScales_p[i].resize(psfsupport_p);
    vecScalesFT_p[i].resize();
    vecWork_p[i].resize(gip);
  }

  // Psfs and Models
  vecPsfFT_p.resize(psfntaylor_p);
  for(Int i=0; i < psfntaylor_p; i++)
    vecPsfFT_p[i].resize();

  // Dirty/Residual Images
  vecDirty_p.resize(ntaylor_p);
  vecModel_p.resize(ntaylor_p);
  for(Int i=0; i<ntaylor_p; i++)
  {
    vecDirty_p[i].resize();
    vecModel_p[i].resize(gip);
  }

  // (Psf * Scales) * (Psf * Scales)
  cubeA_p.resize(ntotal4d);
  for(Int i=0; i<ntotal4d; i++)
    cubeA_p[i].resize();

  // I_D * (Psf * Scales)
  matR_p.resize(ntaylor_p * nscales_p);
  // Coefficients to be solved for.
  matCoeffs_p.resize(ntaylor_p * nscales_p);

  for(Int i=0; i < ntaylor_p * nscales_p; i++)
  {
    matR_p[i].resize(gip);
    matCoeffs_p[i].resize(gip);
    matCoeffs_p[i] = 0.0;
  }

  return 0;
}

Int AspMatrixCleaner::setSupport(const Float scaleSize, const Int& nx, const Int& ny,
         const Float psfBeam, const Float nBeams)
{
  Int psupport = (Int)(sqrt(psfBeam*psfBeam + scaleSize*scaleSize) * nBeams);

  // At least this big...
  if(psupport < psfBeam*nBeams)
    psupport = static_cast<Int>(psfBeam*nBeams);

  // Not too big...
  if(psupport > nx || psupport > ny)
    psupport = std::min(nx,ny);

  // Make it even.
  if (psupport%2 != 0)
    psupport -= 1;

  return psupport;
}

bool AspMatrixCleaner::setMTPsf(int order, Matrix<Float> & psf)
{
  AlwaysAssert((order >= (int)0 && order < (int)vecPsfFT_p.nelements()), AipsError);
  if (order == 0)
  {
    AlwaysAssert(validatePsf(psf), AipsError);
    psfShape_p.resize(0, false);
    psfShape_p=psf.shape(); // init this so wide-band can re-use narrow-band code
  }

  // Directly store the FFT of the PSFs.
  // The FT'd matrix is reshaped automatically.
  fft.fft0(vecPsfFT_p[order], psf, false);

  if (order == 0)
  {
    itsXfr = new Matrix<Complex>();
    itsXfr->assign(vecPsfFT_p[0]);
  }

  return true;
}

Bool AspMatrixCleaner::setResidual(int order, Matrix<Float> & dirty)
{
  AlwaysAssert((order >= (int)0 && order < (int)vecDirty_p.nelements()), AipsError);
  vecDirty_p[order].reference(dirty);

  if (order == 0)
  {
    itsDirty=new Matrix<Float>(psfShape_p);
    itsDirty->assign(vecDirty_p[0]); cout << "setResidual: vecDirty_p[0](256,231) " << (vecDirty_p[0])(256,231) << endl;
  }

  return true;
}

Bool AspMatrixCleaner::getResidual(int order, Matrix<Float> & residual)
{
  AlwaysAssert((order >= (int)0 && order < (int)vecDirty_p.nelements()), AipsError);
  residual.assign(vecDirty_p[order]);

  if (order == 0)
    cout << "getResidual: vecDirty_p[0](256,231) " << (vecDirty_p[0])(256,231) << endl;

  return true;
}

Bool AspMatrixCleaner::setModel(int order, Matrix<Float> & model)
{
  AlwaysAssert((order >= (int)0 && order < (int)vecModel_p.nelements()), AipsError);
  vecModel_p[order].assign(model);
  totalTaylorFlux_p[order] = (sum(vecModel_p[order]));

  return true;
}

Bool AspMatrixCleaner::getModel(int order, Matrix<Float> & model)
{
  AlwaysAssert((order>=(int)0 && order<(int)vecModel_p.nelements()), AipsError);
  model.assign(vecModel_p[order]);
  return true;
}

/* Indexing Rules... */
Int AspMatrixCleaner::IND2(Int taylor, Int scale)
{
  return  taylor * nscales_p + scale;
}

Int AspMatrixCleaner::IND4(Int taylor1, Int taylor2, Int scale1, Int scale2)
{
  Int tt1=taylor1;
  Int tt2=taylor2;
  Int ts1=scale1;
  Int ts2=scale2;
  scale1 = MAX(ts1,ts2);
  scale2 = MIN(ts1,ts2);
  taylor1 = MAX(tt1,tt2);
  taylor2 = MIN(tt1,tt2);
  Int totscale = nscales_p*(nscales_p+1)/2;
  return ((taylor1*(taylor1+1)/2)+taylor2)*totscale + ((scale1*(scale1+1)/2)+scale2);
}

// Compute the convolutions of the smoothed psfs with each other.
Int AspMatrixCleaner::computeHessianPeak(Bool compPrinSol, Bool usePatch, IPosition blcPsf, IPosition trcPsf)
{
  LogIO os(LogOrigin("AspMatrixCleaner", "computeHessianPeak", WHERE));
  gip = IPosition(2, nx_p, ny_p);
  IPosition tgip(2, ntaylor_p, ntaylor_p);

  // computePrincipalSolution only needs Hessian, invMatA, for 0 scale
  if (compPrinSol)
  {
    vecScalesFT_p[0] = itsInitScaleXfrs[0];
    vecScalesFT_p[1] = itsInitScaleXfrs[0];
  }

  // (PSF * opt scale) * (PSF * opt scale) -> cubeA_p [nx_p,ny_p,ntaylor,ntaylor]
  os << "Calculating PSF and optimal scale convolutions " << LogIO::POST;
  for (Int taylor1=0; taylor1<ntaylor_p; taylor1++)
  {
    for (Int taylor2=0; taylor2<=taylor1; taylor2++)
    {
      for (Int scale1=0; scale1<nscales_p; scale1++)
      {
        for (Int scale2=0; scale2<=scale1; scale2++)
        {
          Int ttay1 = taylor1 + taylor2;
          // CALC Hess : Calculate  PSF_(t1+t2)  * opt scale * opt scale
          cWork_p.assign((vecPsfFT_p[ttay1])*(vecScalesFT_p[scale1])*(vecScalesFT_p[scale2]));

          // genie. since we verify against gip (nx, ny). Ignore computational efficiency for now.
          if(usePatch)
          {
            cubeA_p[IND4(taylor1,taylor2,scale1,scale2)].resize(psfsupport_p, false); //mtmfs's
            //cubeA_p[IND4(taylor1,taylor2,scale1,scale2)].resize(gip, false); // this fixes gip but has error at "I'm fine 2"

            fft.fft0(vecWork_p[0], cWork_p, false);
            Matrix<Float> psfpatch = (vecWork_p[0])(itsPositionPeakPsf-psfsupport_p/2,itsPositionPeakPsf+psfsupport_p/2-IPosition(2,1,1)); //cout << "I'm fine " << endl;
            cubeA_p[IND4(taylor1,taylor2,scale1,scale2)] = psfpatch; //cout << "I'm fine 2" << endl;
          }
          else
          {
            cubeA_p[IND4(taylor1,taylor2,scale1,scale2)].resize(gip, false);
            fft.fft0(cubeA_p[IND4(taylor1,taylor2,scale1,scale2)], cWork_p, false);
          }
        }
      }
    }
  }

  // debug info
  float maxvalue;
  IPosition peakpos;
  findMaxAbs(vecScales_p[0], maxvalue, peakpos);
  cout << "vecScales_p[0] pos " << peakpos << " maxval " << maxvalue << " itsPositionOptimum " << itsPositionOptimum << endl;
  findMaxAbs(vecScales_p[1], maxvalue, peakpos);
  cout << "vecScales_p[1] pos " << peakpos << " maxval " << maxvalue << endl;
  findMaxAbs(cubeA_p[IND4(0,0,0,0)], maxvalue, peakpos);
  cout << "cubeA_p[0] pos " << peakpos << " maxval " << maxvalue << endl;
  psfpeak_p = peakpos; //genie trial or norm to make cubeA_p[0](psfpeak_p) 1
  cout << "cubeA_p[0](psfpeak_p) " << cubeA_p[0](psfpeak_p) << " (psfpeak_p) " << (psfpeak_p) << endl;

  // Construct A, invA for each scale.
  if (itsPositionPeakPsf != IPosition(2,(nx_p/2),(ny_p/2)))
    os << LogIO::WARN << "The PSF peak is not at the center of the image..." << LogIO::POST;

  bool stopnow = false;
  for (Int scale=0; scale<nscales_p; scale++)
  {
    // Fill up A
    for (Int taylor1=0; taylor1<ntaylor_p; taylor1++)
    {
      for (Int taylor2=0; taylor2<ntaylor_p; taylor2++)
      {
        matA_p[scale].resize(tgip, false);
        invMatA_p[scale].resize(tgip, false);
        //cout << "taylor1 " << taylor1 << " taylor2 " << taylor2 << " scale " << scale << " psfpeak_p " << psfpeak_p << endl;
        (matA_p[scale])(taylor1,taylor2) = (cubeA_p[IND4(taylor1,taylor2,scale,scale)])(psfpeak_p);
        // Check for exact zeros ON MAIN DIAGONAL. Usually indicative of error
        if (taylor1==taylor2 && fabs((matA_p[scale])(taylor1,taylor2)) == 0.0)
          stopnow = true;
      }
    }

    if (stopnow)
    {
      os << "Multi-Term Hessian has exact zeros on its main diagonal. Not proceeding further." << LogIO::WARN << endl;
      os << "The Matrix [A] is : " << (matA_p[scale]) << LogIO::POST;
      return -1;
    }

    // If all elements are non-zero, check by brute-force if the rows/cols
    // are nearly linearly dependant, making the matrix nearly singular.
    Vector<Float> ratios(ntaylor_p);
    for (Int taylor1=0; taylor1<ntaylor_p-1; taylor1++)
    {
      for (Int taylor2=0; taylor2<ntaylor_p; taylor2++)
        ratios[taylor2] = (matA_p[scale])(taylor1,taylor2) / (matA_p[scale])(taylor1+1,taylor2);

      Float tsum=0.0;
      for (Int taylor2=0; taylor2<ntaylor_p-1; taylor2++)
        tsum += fabs(ratios[taylor2] - ratios[taylor2+1]);
      tsum /= ntaylor_p-1;

      if (tsum < 1e-04)
        stopnow = true;
    }

    if(stopnow)
    {
      os << "Multi-Term Hessian has linearly-dependent rows/cols. Not proceeding further." << LogIO::WARN << endl;
      os << "The Matrix [A] is : " << (matA_p[scale]) << LogIO::POST;
      return -1;
    }

    // Try to invert the matrix. If it fails, return.
    try
    {
      Double deter = 0.0;
      os << "The Matrix [H] for scale[" << scale << "] is : " << (matA_p[scale]) << LogIO::POST;
      //invert((invMatA_p[scale]), deter, (matA_p[scale])); //genie this works for full image
      //os << "Matrix Inverse : inv(A) : " << (invMatA_p[scale]) << LogIO::POST;

      invertSymPosDef((invMatA_p[scale]), deter, (matA_p[scale]));
      os << "Lapack Cholesky Decomposition Inverse of [A] is : " << (invMatA_p[scale]) << LogIO::POST;
    }

    catch(AipsError &x)
    {
      os << "The Matrix [A] is : " << (matA_p[scale]) << LogIO::POST;
      os << "Cannot Invert matrix : " << x.getMesg() << LogIO::WARN;
      return -1;
    }
  } // end of scales

   return 0;
}

/***************************************
 *  Compute residual images (all terms) * with the opt scale.
 *  --> the Right-Hand-Side of the matrix equation.
 ****************************************/
Int AspMatrixCleaner::computeRHS()
{ cout << "computeRHS: before update matR_p[0](256,231) " << (matR_p[IND2(0,0)])(256,231) << endl;
  cout << "computeRHS: vecDirty_p[0](256,231) " << (vecDirty_p[0])(256,231) << endl;
  // debug
  Float maxres = 0.0;
  IPosition maxrespos;
  findMaxAbsMask((matR_p[IND2(0,0)]), itsInitScaleMasks[0], maxres, maxrespos);
  cout << "computeRHS: before matR_p[0] maxres " << fabs(maxres) << ", maxrespos " << maxrespos << endl;

  // (I_D * scale) -> matR_p [nx_p,ny_p,ntaylor]
  for (Int taylor=0; taylor<ntaylor_p; taylor++)
  {
     /* Compute FT of dirty image */
    fft.fft0(dirtyFT_p, vecDirty_p[taylor], false);

    for (Int scale=0; scale<nscales_p; scale++)
    {
      cWork_p.assign((dirtyFT_p) * (vecScalesFT_p[scale]));
      fft.fft0(matR_p[IND2(taylor,scale)], cWork_p, false);
      fft.flip(matR_p[IND2(taylor,scale)], false, false);
    }
  }
  cout << "computeRHS: after compute matR_p[0](256,231) " << (matR_p[IND2(0,0)])(256,231) << endl;
  // debug
  findMaxAbsMask((matR_p[IND2(0,0)]), itsInitScaleMasks[0], maxres, maxrespos);
  cout << "computeRHS: after matR_p[0] maxres " << fabs(maxres) << ", maxrespos " << maxrespos << endl;

  return 0;
}

/***************************************
 *  Solve for the coefficients, matCoeff_p, for the opt scale
 ****************************************/
Int AspMatrixCleaner::solveMatrixEqn(Int ntaylor, Int scale, IPosition blc, IPosition trc)
{
  //cout << "solveMatrixEqn: matR_p[0," << scale << "](256,56) " << (matR_p[IND2(0,scale)])(256,56) << " " << blc << " " << trc << endl;
  //cout << "solveMatrixEqn: matR_p[1," << scale << "](256,56) " << (matR_p[IND2(1,scale)])(256,56) << endl;
  //cout << "solveMatrixEqn: matR_p[2," << scale << "](256,56) " << (matR_p[IND2(2,scale)])(256,56) << endl;
  for(Int taylor1=0; taylor1<ntaylor; taylor1++)
  {
    Matrix<Float> coeffs = (matCoeffs_p[IND2(taylor1,scale)])(blc,trc);
    coeffs = 0.0;

    for(Int taylor2=0; taylor2<ntaylor; taylor2++)
    {
      Matrix<Float> rhs = (matR_p[IND2(taylor2,scale)])(blc,trc);
      coeffs = coeffs + ((Float)(invMatA_p[scale])(taylor1,taylor2)) * rhs;
    }
  }

  return 0;
}

/*void AspMatrixCleaner::checkConvergence(Int &converged)
{
  //    1. stop if below threshold. 1e-6 is an experimental number
  if (!itsSwitchedToHogbom && abs(itsStrengthOptimum) < (1e-6 * itsFusedThreshold))
  {
    //cout << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<< ii << endl;
    os << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<<
          ii << LogIO::POST;
    os << "Optimum flux is " << abs(itsStrengthOptimum) << LogIO::POST;
    converged = 1;
    break;
  }
  //  2. negatives on largest scale? -- genie this is always false, useless

  //  3. stop point mode at work -- genie this is always false, useless

  //4. Diverging large scale
  //If actual value is 50% above the maximum residual. ..good chance it will not recover at this stage
  if ((abs(itsStrengthOptimum)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0))
  {
    cout << "Diverging due to large scale?" << endl;
    os << "Diverging due to large scale?" << LogIO::POST;
    os << "itsStrengthOptimum " << itsStrengthOptimum << " tmp " << tmpMaximumResidual << LogIO::POST;
     //clean is diverging most probably due to the large scale
    converged=-2;
    break;
  }
  //5. Diverging for some other reason; may just need another CS-style reconciling
  //-- genie this never gets executed, useless
}*/

void AspMatrixCleaner::updatePeakResidual()
{
  LogIO os(LogOrigin("AspMatrixCleaner", "updatePeakResidual()", WHERE));
  Float rmaxval = 0.0;
  Float maxres = 0.0;
  IPosition maxrespos;

  findMaxAbsMask((matR_p[IND2(0,0)]), itsInitScaleMasks[0], maxres, maxrespos);
  Float norma = (1.0/(matA_p[0])(0,0));
  //rmaxval = fabs(maxres * norma);
  rmaxval = fabs(maxres); //genie, I probably don't need norma. In mtmfs, norma is always 1.
  itsPeakResidual = fabs(rmaxval);
  cout << "maxres " << maxres << ", maxrespos " << maxrespos << " norma " << (1.0/(matA_p[0])(0,0)) << endl;
  cout << "current peakres " << itsPeakResidual << endl;
  os << "current peakres " << itsPeakResidual << LogIO::POST;
}

//mtasp
void AspMatrixCleaner::checkMTConvergence(Int &converged, Float tmpMaximumResidual)
{
  LogIO os(LogOrigin("AspMatrixCleaner", "checkMTConvergence()", WHERE));

  // Use the maximum residual from term0 to compare against the convergence threshold
  if(itsPeakResidual < threshold())
  {
    os << "Reached stopping threshold " << threshold()<< ". Peak residual " << itsPeakResidual ;
    if( ! itsMask.null() ) {os << " (within mask) " ;}
    os << LogIO::POST;
    converged = 1;
    return;
  }

  // Stop if below fusedthreshold. 1e-6 is an experimental number
  if (!itsSwitchedToHogbom && abs(getOptStrength()) < (1e-6 * itsFusedThreshold))
  {
    //cout << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<< ii << endl;
    os << "Reached stopping fusedthreshold " << 1e-6 * itsFusedThreshold << LogIO::POST;
    os << "Optimum flux is " << abs(getOptStrength()) << LogIO::POST;
    converged = 1;
    return;
  }

  //4. Diverging large scale
  //If actual value is 50% above the maximum residual. ..good chance it will not recover at this stage
  if ((abs(itsPeakResidual) - abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0))
  {
    cout << "Diverging due to large scale?" << endl;
    os << "Diverging due to large scale?" << LogIO::POST;
    os << "itsPeakResidual " << itsPeakResidual << " tmp " << tmpMaximumResidual << LogIO::POST;
    converged = -2;
    return;
  }
}

/***************************************
 *  Update the model images and the convolved residuals
 ****************************************/
Int AspMatrixCleaner::updateModelAndRHS(Float loopgain, IPosition blc, IPosition trc, IPosition blcPsf, IPosition trcPsf)
{
  // Update the model images
  Matrix<Float> scaleSub = (vecScales_p[1])(blcPsf, trcPsf);
  for(Int taylor=0; taylor<ntaylor_p; taylor++)
  {
    Matrix<Float> modelSub = (vecModel_p[taylor])(blc,trc);
    modelSub += scaleSub * loopgain * (matCoeffs_p[IND2(taylor,1)])(itsPositionOptimum);

    // debug
    float maxvalue;
    IPosition peakpos;
    findMaxAbs(vecModel_p[taylor], maxvalue, peakpos);
    cout << "model[t" << taylor << "]: maxval " << maxvalue << endl;
  }
  //cout << "(vecModel_p[0])(itsPositionOptimum) " << (vecModel_p[0])(itsPositionOptimum) << " itsPositionOptimum " << itsPositionOptimum << endl;

  // Update the convolved residuals
  Vector<Float> coeffs(ntaylor_p);
  for(Int taylor=0; taylor<ntaylor_p; taylor++)
    coeffs[taylor] = (matCoeffs_p[IND2(taylor,1)])(itsPositionOptimum);
  cout << "coeffs[t0] " << coeffs[0] << endl;
  cout << "coeffs[t1] " << coeffs[1] << endl;
  cout << "coeffs[t2] " << coeffs[2] << endl;

  for (Int scale=0; scale<nscales_p; scale++)
    updateRHS(ntaylor_p, scale, loopgain, coeffs, blc, trc, blcPsf, trcPsf);

  // Update flux counters
  for(Int taylor=0; taylor<ntaylor_p; taylor++)
    totalTaylorFlux_p[taylor] += loopgain*(matCoeffs_p[IND2(taylor,1)])(itsPositionOptimum);

  return 0;
}

// Update the RHS vector, matR
Int AspMatrixCleaner::updateRHS(Int ntaylor, Int scale, Float loopgain, Vector<Float> coeffs, IPosition blc, IPosition trc, IPosition blcPsf, IPosition trcPsf)
{ cout << "before update matR_p[0](256,231) " << (matR_p[IND2(0,0)])(256,231) << " blc trc " << blc << " " << trc << " " << blcPsf << " " << trcPsf << endl;
  for (Int taylor1=0; taylor1<ntaylor; taylor1++)
  {
    Matrix<Float> residSub = (matR_p[IND2(taylor1,scale)])(blc,trc);
    for (Int taylor2=0; taylor2<ntaylor; taylor2++)
    {
      Matrix<Float> smoothSub = (cubeA_p[IND4(taylor1,taylor2,scale,1)])(blcPsf,trcPsf);
      residSub -= smoothSub * loopgain * coeffs[taylor2];

      if (taylor1 == 0 && taylor2 == 0 && scale == 0)
        cout << " smoothSub " << smoothSub(256,231) << " loopgain " << loopgain << " coeffs " << coeffs[0] << endl;
        //cout << "t1 " << taylor1 << " t2 " << taylor2 << " scale " << scale << " residSub[t1] " << residSub(256,56) << endl;
        //cout << " smoothSub " << smoothSub(256,56) << " loopgain " << loopgain << " coeffs[t2] " << coeffs[taylor2] << endl;
    }
  }
  cout << "after update matR_p[0](256,231) " << (matR_p[IND2(0,0)])(256,231) << endl;

  // debug
  Float rmaxval = 0.0;
  Float maxres = 0.0;
  IPosition maxrespos;
  findMaxAbsMask((matR_p[IND2(0,0)]), itsInitScaleMasks[0], maxres, maxrespos);
  cout << "updateRHS: matR_p[0] maxres " << fabs(maxres) << ", maxrespos " << maxrespos << endl;


  return 0;
}

Float AspMatrixCleaner::getOptStrength()
{
  Float maxOptStrength = 0.0;
  Float maxval = 0.0;
  IPosition maxpos;

  for(Int taylor=0; taylor<ntaylor_p; taylor++)
  {
    findMaxAbsMask((matCoeffs_p[IND2(taylor,1)]), itsInitScaleMasks[0], maxval, maxpos);
    if (maxval > maxOptStrength)
      maxOptStrength = maxval;
  }

  return maxOptStrength;
}

// Compute principal solution in-place on the list of residual images (vecDirty)
Bool AspMatrixCleaner::computePrincipalSolution()
{
    LogIO os(LogOrigin("AspMatrixCleaner", "computeprincipalsolution()", WHERE));

    os << "Asp-Clean:: Computing principal solution on residuals" << LogIO::POST;

    bool compPrinSol = true;
    bool usePatch = false;
    if (computeHessianPeak(compPrinSol, usePatch, IPosition(2,0,0), IPosition(2,nx_p-1,ny_p-1)) == -1)
      return false;

    AlwaysAssert((vecDirty_p.nelements()>0), AipsError);

    /* Solve for the coefficients at the delta-function scale*/
    for (Int taylor1=0; taylor1<ntaylor_p; taylor1++)
    {
      (matCoeffs_p[IND2(taylor1,0)]) = 0.0;
      for (Int taylor2=0; taylor2<ntaylor_p; taylor2++)
        matCoeffs_p[IND2(taylor1,0)] = matCoeffs_p[IND2(taylor1,0)] + ((Float)(invMatA_p[0])(taylor1,taylor2))*(vecDirty_p[taylor2]);
    }

    /* Copy this into the residual vector */
    for (Int taylor=0; taylor<ntaylor_p; taylor++)
      vecDirty_p[taylor].assign(matCoeffs_p[IND2(taylor,0)]);

    return true;
}

// Make a single scale size image by Gaussian with peak at the center
void AspMatrixCleaner::makeMTScaleImage(Matrix<Float>& iscale, const Float& scaleSize)
{
  LogIO os( LogOrigin("AspMatrixCleaner","makeMTScaleImage",WHERE) );

  const Int nx = iscale.shape()(0);
  const Int ny = iscale.shape()(1);
  iscale = 0.0;

  const Double refi = nx/2;
  const Double refj = ny/2;

  if(scaleSize == 0.0)
    iscale(Int(refi), Int(refj)) = 1.0;
  else
  {
    AlwaysAssert(scaleSize>0.0, AipsError);
    os << "Making MTAsp scale size " << scaleSize << " pixels." << LogIO::POST;

    // has to make the whole scale image
    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        iscale(i,j) = (1.0/(sqrt(2*M_PI)*scaleSize))*exp(-(pow(i-refi,2) + pow(j-refj,2))*0.5/pow(scaleSize,2)); //this is for 1D, but represents Sanjay's and gives good init scale
      }
    }

  }
}


} //# NAMESPACE CASA - END
