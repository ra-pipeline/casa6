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
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id:  $AspMatrixCleaner.cc

#include <synthesis/MeasurementEquations/AspMatrixCleanerSTL.h>
#include <synthesis/MeasurementEquations/FFTW2D.h>
#include <synthesis/MeasurementEquations/objfunc_alglib_stl.h>
#include <synthesis/ImagerObjects/DeconvLogger.h>

#include <algorithm>
#include <numeric>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <cassert>
#include <stdexcept>
#include <deque>
#include <vector>
#include <array>
#include <iostream>

#include "lbfgs/optimization.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace casa { //# NAMESPACE CASA - BEGIN

namespace {
using casa::FMat;
using casa::CFMat;
using casa::FFTW2D;

void minMaxMaskedMat(float& minVal, float& maxVal,
                     std::array<int,2>& posMin, std::array<int,2>& posMax,
                     const FMat& m, const FMat& mask)
{
    minVal =  1e38f; posMin = {0,0};
    maxVal = -1e38f; posMax = {0,0};
    for (int j = 0; j < m.ny(); ++j)
        for (int i = 0; i < m.nx(); ++i) {
            if (mask(i,j) <= 0.0f) continue;
            float v = m(i,j);
            if (v < minVal) { minVal = v; posMin = {i,j}; }
            if (v > maxVal) { maxVal = v; posMax = {i,j}; }
        }
}

CFMat cplxMultiply(const CFMat& a, const CFMat& b) {
    CFMat r(a.nx(), a.ny());
    for (size_t k = 0; k < a.size(); ++k) r.data()[k] = a.data()[k] * b.data()[k];
    return r;
}
} // anonymous namespace

AspMatrixCleanerSTL::AspMatrixCleanerSTL():
  MatrixCleanerSTL(),
  itsInitScaleSizes(0),
  //itsAspScaleSizes(0),
  //itsAspAmplitude(0),
  itsNInitScales(5),
  itsPsfWidth(0.0),
  itsUseZhang(false),
  itsSwitchedToHogbom(false),
  itsNumHogbomIter(0),
  itsNthHogbom(0),
  itsOptimumScale(0),
  itsOptimumScaleSize(0.0),
  itsPeakResidual(1000.0), // temp. should this be changed to MAX?
  itsPrevPeakResidual(0.0),
  itsOrigDirty( ),
  itsFusedThreshold(0.0),
  itsNumNoChange(0),
  itsBinSizeForSumFlux(4),
  itsUserLargestScale(-1.0)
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
  itsUsedMemoryMB = 0.0;
  {
    const char* env = std::getenv("ASP_NORM");
    itsNormMethod = env ? std::atoi(env) : itsDefaultNorm;
  }
}

AspMatrixCleanerSTL::~AspMatrixCleanerSTL()
{
  destroyAspScales();
  destroyInitMasks();
  destroyInitScales();
  if(itsMask)
    itsMask.reset();
}

bool AspMatrixCleanerSTL::setaspcontrol(int niter, float gain,
                                              float thresholdJy, float fracThreshold)
{
  itsMaxNiter = niter;
  itsGain = gain;
  itsThreshold = thresholdJy;
  itsFracThreshold = fracThreshold;
  return true;
}

// Do the clean as set up
int AspMatrixCleanerSTL::aspclean(FMat& model,
                         bool /*showProgress*/)
{
  if (!(model.nx()==itsDirty->nx() && model.ny()==itsDirty->ny())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

  //int scale;

  if (!(itsScalesValid)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
  //no need to use all cores if possible
  int nth = itsNscales;
#ifdef _OPENMP

    nth = std::min(nth, omp_get_max_threads());

#endif

  // Define a subregion for the inner quarter. No longer used
  /*std::array<int,2> blcDirty{0, 0};
  std::array<int,2> trcDirty = {model.nx()-1, model.ny()-1};

  if(itsMask)
  {
    if (itsMaskThreshold < 0)
    {
    }
    else
    {
      // a mask that does not allow for clean was sent
      if(noClean_p)
        return 0;
    }

    int nx=model.nx();
    int ny=model.ny();

    if (!(itsMask->nx()==nx)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
    if (!(itsMask->ny()==ny)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
    int xbeg=nx-1;
    int ybeg=ny-1;
    int xend=0;
    int yend=0;
    for (int iy=0;iy<ny;iy++)
    {
      for (int ix=0;ix<nx;ix++)
      {
        if((*itsMask)(ix,iy)>0.000001)
        {
          xbeg=std::min(xbeg,ix);
          ybeg=std::min(ybeg,iy);
          xend=std::max(xend,ix);
          yend=std::max(yend,iy);
        }
      }
    }

    if (!itsIgnoreCenterBox) // this is false
    {
      if((xend - xbeg)>nx/2)
      {
        xbeg=nx/4-1; //if larger than quarter take inner of mask
      }
      if((yend - ybeg)>ny/2)
      {
        ybeg=ny/4-1;
      }
      xend=std::min(xend,xbeg+nx/2-1);
      yend=std::min(yend,ybeg+ny/2-1);
    }

    blcDirty[0]=xbeg;
    blcDirty[1]=ybeg;
    trcDirty[0]=xend;
    trcDirty[1]=yend;
  }
  else
  {
    if (itsIgnoreCenterBox) {
    }
    else {
      for (int i=0;i<int(2);i++)
      {
        blcDirty[i]=model.shape()[i]/4;
        trcDirty[i]=blcDirty[i]+model.shape()[i]/2-1;
        if(trcDirty(i)<0)
          trcDirty(i)=1;
      }
    }
  }
  LCBox centerBox(blcDirty, trcDirty, model.shape());*/

  // Start the iteration
  float totalFlux=0.0;
  int converged=0;
  int stopPointModeCounter = 0;
  float tmpMaximumResidual = 0.0;
  float minMaximumResidual = 1000.0;
  float initRMSResidual = 1000.0;
  float initModelFlux = 0.0;
  std::vector<float> tempScaleSizes;
  itsIteration = itsStartingIter; // 0

  FMat itsScale0 = FMat(psfShape_p[0], psfShape_p[1]);
  CFMat itsScaleXfr0 = CFMat ();

  FMat itsScale = FMat(psfShape_p[0], psfShape_p[1]);
  CFMat itsScaleXfr = CFMat ();

  // Define a subregion so that the peak is centered
  std::array<int,2> support = model.shape();
  support[0] = std::max(int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support[0]);
  support[1] = std::max(int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support[1]);
  std::array<int,2> inc{1, 1};

  // get init peakres
  // this is important so we have correct peakres for each channel in cube imaging
  float maxVal=0;
  std::array<int,2> posmin{0, 0};
  float minVal=0;
  std::array<int,2> posmax{0, 0};
  minMaxMaskedMat(minVal, maxVal, posmin, posmax, *itsDirty, itsInitScaleMasks[0]);
  itsPeakResidual = (fabs(maxVal) > fabs(minVal)) ? fabs(maxVal) : fabs(minVal);

  std::vector<float> vecItsStrengthOptimum;
  std::vector<float> vecItsOptimumScaleSize;
  vecItsStrengthOptimum.clear();
  vecItsOptimumScaleSize.clear();

  // calculate rms residual
  float rms = 0.0;
  // should be masked
  int num = int((trcDirty[0] -blcDirty[0])* (trcDirty[1] - blcDirty[1])); 
  for (int j = blcDirty[1]; j <= trcDirty[1]; ++j)
  {
    for (int i = blcDirty[0]; i <= trcDirty[0]; ++i)
    {
      rms += pow((*itsDirty)(i, j), 2);
    }
  }
  rms = rms / num;
  initRMSResidual = rms;

  initModelFlux = sum(model); 

  for (int ii = itsStartingIter; ii < itsMaxNiter; ii++)
  {
    //cout << "cur iter " << itsIteration << " max iter is "<< itsMaxNiter << endl;
    itsIteration++;

    // calculate rms residual
    rms = 0.0;
    for (int j = blcDirty[1]; j <= trcDirty[1]; ++j)
    {
      for (int i = blcDirty[0]; i <= trcDirty[0]; ++i)
      {
        rms += pow((*itsDirty)(i, j), 2);
      }
    }
    rms = rms / num;

    // make single optimized scale image
    if (itsSwitchedToHogbom)
    {
      makeScaleImage(itsScale0, 0.0, itsStrengthOptimum, itsPositionOptimum);
      fftEngine().fft0(itsScaleXfr0, itsScale0);
    	itsScale.fill(0.0f);
    	itsScale = itsScale0;
      itsScaleXfr = itsScaleXfr0;
      vecItsStrengthOptimum.push_back(itsStrengthOptimum);
      vecItsOptimumScaleSize.push_back(0);
    }
    else
    {
      makeScaleImage(itsScale, itsOptimumScaleSize, itsStrengthOptimum, itsPositionOptimum);
      fftEngine().fft0(itsScaleXfr, itsScale);
      vecItsStrengthOptimum.push_back(itsStrengthOptimum);
      vecItsOptimumScaleSize.push_back(itsOptimumScaleSize);
    }

    // trigger hogbom when
    // (1) itsStrengthOptimum is small enough & peakres rarely changes or itsPeakResidual is small enough
    // (2) peakres rarely changes
    if (itsNormMethod == 1) // only Norm Method 1 needs hogbom for speedup
    {
    	//if (!itsSwitchedToHogbom && abs(itsStrengthOptimum) < 0.001) // M31 value - new Asp + gaussian
      //if (!itsSwitchedToHogbom && abs(itsStrengthOptimum) < 2.8) // M31 value-new asp: 1k->5k
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 8e-5 && abs(itsStrengthOptimum) < 1e-4) // G55
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 7e-3 && abs(itsStrengthOptimum) < 1e-7) // Points
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 0.138) //GSL M100 channel 22
      //if (!itsSwitchedToHogbom && abs(itsPeakResidual) < 0.15) // GSL M100 channel 22 & 23 & others
      //if (!itsSwitchedToHogbom && (abs(itsPeakResidual) < 2.5 || abs(itsStrengthOptimum) < 1e-3)) // GSL, CygA

      /*if(!itsSwitchedToHogbom && (abs(itsPeakResidual) < itsFusedThreshold
         || abs(itsStrengthOptimum) < (5e-4 * itsFusedThreshold)))*/ // GSL, CygA.
      if(!itsSwitchedToHogbom && (abs(itsPeakResidual) < itsFusedThreshold
         || ((abs(itsStrengthOptimum) < (5e-4 * itsFusedThreshold)) && (itsNumNoChange >= 2))))
      	// 5e-4 is a experimental number here assuming under that threshold itsStrengthOptimum is too small to take affect.
      {
        bool runlong = false;
        
        //option 1: use rms residual to detect convergence
        if (initRMSResidual > rms && initRMSResidual/rms < 1.5)
        {
          runlong = true;
        }
        //option 2: use model flux to detect convergence
        /*float modelFlux = 0.0;
        modelFlux = sum(model);
        if (initModelFlux != 0 && (abs(initModelFlux - modelFlux)/initModelFlux < 0.01))
        {
          runlong = true;
        }*/

        switchedToHogbom(runlong);

        if (itsNumNoChange >= 2)
          itsNumNoChange = 0;
      }
      if (!itsSwitchedToHogbom && itsNumNoChange >= 2)
      {
        itsNumNoChange = 0;
        bool runlong = false;

        //option 1: use rms residual to detect convergence
        if (initRMSResidual > rms && initRMSResidual/rms < 1.5)
        {
          runlong = true;
        }
        //option 2: use model flux to detect convergence
        /*float modelFlux = 0.0;
        modelFlux = sum(model);
        if (initModelFlux != 0 && (abs(initModelFlux - modelFlux)/initModelFlux < 0.01))
        {
          runlong = true;
        }*/
        
        switchedToHogbom(runlong);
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

    // Now add to the total flux
    totalFlux += (itsStrengthOptimum*itsGain);
    itsTotalFlux = totalFlux;

    if(ii == itsStartingIter)
    {
      itsMaximumResidual = abs(itsPeakResidual);
      tmpMaximumResidual = itsMaximumResidual;
      // mask status logged at init if needed
    }

    //save the min peak residual
    if (abs(minMaximumResidual) > abs(itsPeakResidual))
      minMaximumResidual = abs(itsPeakResidual);

    // Various ways of stopping:
    //    0. stop if below cycle threshold.- same as MS-Clean
    if (abs(itsPeakResidual) < threshold())
    {
      converged = 1;
      itsSwitchedToHogbom = false;
      break;
    }
    //    1. stop if below threshold. 1e-6 is an experimental number
    if (abs(itsStrengthOptimum) < (1e-6 * itsFusedThreshold))
    {
    	//cout << "Reached stopping threshold " << 1e-6 * itsFusedThreshold << " at iteration "<< ii << endl;
      converged = 1;
      itsSwitchedToHogbom = false;
      break;
    }
    //    2. negatives on largest scale?
    if ((itsNscales > 1) && itsStopAtLargeScaleNegative &&
    	  itsOptimumScale == (itsNInitScales - 1) &&
        itsStrengthOptimum < 0.0)

    {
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
       //clean is diverging most probably due to the large scale
      converged=-2;
      break;
    }*/
    //5. Diverging for some other reason; may just need another CS-style reconciling
    if((abs(itsStrengthOptimum)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0) ||
       (abs(itsPeakResidual)-abs(tmpMaximumResidual)) > (abs(tmpMaximumResidual)/2.0) ||
       (abs(itsPeakResidual)-abs(minMaximumResidual)) > (abs(minMaximumResidual)/2.0))
    {
      converged=-3;
      itsSwitchedToHogbom = false;
      break;
    }

    if (itsIteration == itsStartingIter + 1)
    if ((itsIteration % (itsMaxNiter/10 > 0 ? itsMaxNiter/10 : 1)) == 0)
    {
      //Good place to re-up the fiducial maximum residual
      //tmpMaximumResidual=abs(itsStrengthOptimum);
    }


    std::array<int,2> blc(subArray(itsPositionOptimum, divArray(support, 2)));
    std::array<int,2> trc(subArray(addArray(itsPositionOptimum, divArray(support, 2)), {1, 1}));
    // try 2.5 sigma
    /*int sigma5 = (int)(5 * itsOptimumScaleSize / 2);
    std::array<int,2> blc(itsPositionOptimum - sigma5);
    std::array<int,2> trc(itsPositionOptimum + sigma5 -1);*/

    MatrixCleanerSTL::verifyBox(blc, trc, model.shape());
    std::array<int,2> blcPsf(blc);
    std::array<int,2> trcPsf(trc);
    //blcDirty = blc;  // update blcDirty/trcDirty is bad for Asp
    //trcDirty = trc;

    // Update the model image
    float scaleFactor = itsGain * itsStrengthOptimum;
    addScaledSubmat(model, blc, trc, scaleFactor, submat(itsScale, blcPsf, trcPsf));

    // Now update the residual image
    // PSF * model
    CFMat cWork;
    cWork = complexMultiply(*itsXfr, itsScaleXfr); //Asp's
    FMat itsPsfConvScale = FMat(psfShape_p[0], psfShape_p[1]);
    fftEngine().fft0(itsPsfConvScale, cWork);
    FFTW2D::flip(itsPsfConvScale, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
    subScaledSubmat(*itsDirty, blc, trc, scaleFactor,
                      submat(itsPsfConvScale, blcPsf, trcPsf));

    // further update the model and residual with the remaining aspen of the active-set
    // This is no longer needed since we found out using the last Aspen to update model/residual is good enough
    /*if (itsOptimumScaleSize != 0)
    {
    	bool aspenUnchanged = true;
    	if ((int)itsGoodAspActiveSet.size() <= 1)
    		aspenUnchanged = false;

      for (scale = 0; scale < (int)itsGoodAspActiveSet.size() - 1; ++scale)
      // -1 because we counted the latest aspen in the previous step already
      {
        if (itsPrevAspActiveSet[scale] == itsGoodAspActiveSet[scale])
          continue;

        cout << "I have active-set to adjust" << endl;
        aspenUnchanged = false;
        // "center" is unchanged for aspen
        std::array<int,2> blc1(subArray(itsGoodAspCenter[scale], divArray(support, 2)));
        std::array<int,2> trc1(subArray(addArray(itsGoodAspCenter[scale], divArray(support, 2)), {1, 1}));
        MatrixCleanerSTL::verifyBox(blc1, trc1, model.shape());

        std::array<int,2> blcPsf1(blc1);
        std::array<int,2> trcPsf1(trc1);

        FMat modelSub1 = model(blc1, trc1);
        FMat dirtySub1 = (*itsDirty)(blc1,trc1);

        // First remove the previous values of aspen in the active-set
        cout << "aspclean: restore with previous scale " << itsPrevAspActiveSet[scale];
        cout << " amp " << itsPrevAspAmplitude[scale] << endl;

        makeScaleImage(itsScale, itsPrevAspActiveSet[scale], itsPrevAspAmplitude[scale], itsGoodAspCenter[scale]);
        fftEngine().fft0(itsScaleXfr, itsScale);
        FMat scaleSubPrev = (itsScale)(blcPsf1,trcPsf1);
        const float scaleFactorPrev = itsGain * itsPrevAspAmplitude[scale];
        // restore the model image...
        modelSub1 -= scaleFactorPrev * scaleSubPrev;
        // restore the residual image
        CFMat cWorkPrev;
        cWorkPrev = complexMultiply(*itsXfr, itsScaleXfr);
        FMat itsPsfConvScalePrev = FMat(psfShape_p[0], psfShape_p[1]);
        fftEngine().fft0(itsPsfConvScalePrev, cWorkPrev);
        FFTW2D::flip(itsPsfConvScalePrev, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
        FMat psfSubPrev = (itsPsfConvScalePrev)(blcPsf1, trcPsf1);
        dirtySub1 += scaleFactorPrev * psfSubPrev;

        // Then update with the new values of aspen in the active-set
        cout << "aspclean: update with new scale " << itsGoodAspActiveSet[scale];
        cout << " amp " << itsGoodAspAmplitude[scale] << endl;
        makeScaleImage(itsScale, itsGoodAspActiveSet[scale], itsGoodAspAmplitude[scale], itsGoodAspCenter[scale]);
        fftEngine().fft0(itsScaleXfr, itsScale);
        FMat scaleSubNew = (itsScale)(blcPsf1,trcPsf1);
        const float scaleFactorNew = itsGain * itsGoodAspAmplitude[scale];

        // Now do the addition of the active-set scales to the model image...
        modelSub1 += scaleFactorNew * scaleSubNew;
        // Now subtract the active-set scales from the residual image
        CFMat cWorkNew;
        cWorkNew = complexMultiply(*itsXfr, itsScaleXfr);
        FMat itsPsfConvScaleNew = FMat(psfShape_p[0], psfShape_p[1]);
        fftEngine().fft0(itsPsfConvScaleNew, cWorkNew);
        FFTW2D::flip(itsPsfConvScaleNew, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
        FMat psfSubNew = (itsPsfConvScaleNew)(blcPsf1, trcPsf1);
        dirtySub1 -= scaleFactorNew * psfSubNew;
      } //update updating model/residual from aspen in active-set

      // switch to hogbom if aspen is unchaned?
	    / *if (!itsSwitchedToHogbom && aspenUnchanged)
	    {
	    	cout << "Switched to hogbom b/c aspen is unchanged" << endl;
	    	switchedToHogbom();
	    }* /
    }*/

    // update peakres
    itsPrevPeakResidual = itsPeakResidual;
    maxVal=0;
    posmin = {0,0};
    minVal=0;
    posmax = {0,0};
    minMaxMaskedMat(minVal, maxVal, posmin, posmax, *itsDirty, itsInitScaleMasks[0]);
    itsPeakResidual = (fabs(maxVal) > fabs(minVal)) ? fabs(maxVal) : fabs(minVal);
    if (!itsSwitchedToHogbom &&
        (fabs(itsPeakResidual - itsPrevPeakResidual) < 1e-4)) //peakres rarely changes
      itsNumNoChange += 1;
    //cout << "after: itsDirty optPos " << (*itsDirty)(itsPositionOptimum[0], itsPositionOptimum[1]) << endl;

    // If we switch to hogbom (i.e. only have 0 scale size),
    // we still need to do the following Aspen update to get the new optimumStrength
    if (itsSwitchedToHogbom)
    {
      if (itsNumHogbomIter == 0)
      {
        itsSwitchedToHogbom = false;
        //option 1: use rms residual to detect convergence
        if (!(initRMSResidual > rms && initRMSResidual/rms < 1.5))
        {
          converged = 1;
          break;
        }
        //option 2: use model flux to detect convergence
        /*float modelFlux = 0.0;
        modelFlux = sum(model);
        if (!(initModelFlux != 0 && (abs(initModelFlux - modelFlux)/initModelFlux < 0.01)))
        {
          converged = 1;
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

   std::vector<float> sumFluxByBins(itsBinSizeForSumFlux,0.0);
   std::vector<float> rangeFluxByBins(itsBinSizeForSumFlux+1,0.0);

   getFluxByBins(vecItsOptimumScaleSize,vecItsStrengthOptimum,itsBinSizeForSumFlux,sumFluxByBins,rangeFluxByBins);




  for (int ii = 0; ii < itsBinSizeForSumFlux ; ii++)
  {
  }

  // memory used
  //itsUsedMemoryMB = double(HostInfo::memoryUsed()/1024);
  //cout << "Memory allocated in aspclean " << itsUsedMemoryMB << " MB." << endl;

  return converged;
}


bool AspMatrixCleanerSTL::destroyAspScales()
{
	destroyInitScales();
  destroyScales();
  itsDirtyConvInitScales.clear();
  return true;
}

bool AspMatrixCleanerSTL::destroyInitScales()
{
  itsInitScales.clear();
  itsInitScaleXfrs.clear();
  itsPsfConvInitScales.clear();
  return true;
}

bool AspMatrixCleanerSTL::destroyInitMasks()
{
  itsInitScaleMasks.clear();
  return true;
}


float AspMatrixCleanerSTL::getPsfGaussianWidth(const FMat& psf, float pixelScaleArcsec)
{
  itsPsfWidth = fitGaussianPSFWidth(psf, pixelScaleArcsec);
  return itsPsfWidth;
}

// Make a single initial scale size image by Gaussian
void AspMatrixCleanerSTL::makeInitScaleImage(FMat& iscale, float scaleSize)
{

  const int nx = iscale.nx();
  const int ny = iscale.ny();
  iscale.fill(0.0f);

  const double refi = nx/2;
  const double refj = ny/2;

  if(scaleSize == 0.0)
    iscale(int(refi), int(refj)) = 1.0;
  else
  {
    if (!(scaleSize>0.0)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

    /* const int mini = std::max(0, (int)(refi - scaleSize));
    const int maxi = std::min(nx-1, (int)(refi + scaleSize));
    const int minj = std::max(0, (int)(refj - scaleSize));
    const int maxj = std::min(ny-1, (int)(refj + scaleSize));*/
    //Gaussian2D<float> gbeam(1.0/(sqrt(2*M_PI)*scaleSize), 0, 0, scaleSize, 1, 0);

    // 04/06/2022 Has to make the whole scale image. If only using min/max i/j, 
    // .image looks spotty and not as smooth as before.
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
void AspMatrixCleanerSTL::makeScaleImage(FMat& iscale, float scaleSize, float amp, const std::array<int,2>& center)
{

  const int nx = iscale.nx();
  const int ny = iscale.ny();
  iscale.fill(0.0f);

  if(scaleSize == 0.0)
    iscale(int(center[0]), int(center[1])) = 1.0;
  else
  {
    if (!(scaleSize>0.0)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

    /* const double refi = nx/2;
    const double refj = ny/2;
    const int mini = std::max(0, (int)(refi - scaleSize));
    const int maxi = std::min(nx-1, (int)(refi + scaleSize));
    const int minj = std::max(0, (int)(refj - scaleSize));
    const int maxj = std::min(ny-1, (int)(refj + scaleSize));*/
    //cout << "makeScaleImage: scalesize " << scaleSize << " center " << center << " amp " << amp << endl;

    ////Gaussian2D<float> gbeam(1.0 / (sqrt(2*M_PI)*scaleSize), center[0], center[1], scaleSize, 1, 0);

    // all of the following was trying to replicate Sanjay's code but doesn't work
    //const float d = sqrt(pow(1.0/itsPsfWidth, 2) + pow(1.0/scaleSize, 2));
    //Gaussian2D<float> gbeam(amp / (sqrt(2*M_PI)*scaleSize), center[0], center[1], scaleSize, 1, 0);
    //Gaussian2D<float> gbeam(amp * sqrt(2*M_PI)/d, center[0], center[1], scaleSize * d, 1, 0);
    //Gaussian2D<float> gbeam(amp / (2*M_PI), center[0], center[1], scaleSize, 1, 0);
    //Gaussian2D<float> gbeam(amp / pow(2,scaleSize-1), center[0], center[1], itsInitScaleSizes[scaleSize], 1, 0);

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


void AspMatrixCleanerSTL::getLargestScaleSize(const FMat& psf, float pixelScaleArcsec)
{
  (void)psf;
  (void)pixelScaleArcsec;
  // Largest scale from shortest baseline — not used by SDAlgorithmAAspClean (CAS-940).
}


void AspMatrixCleanerSTL::setInitScales()
{

  // if user does not provide the largest scale, use the default.
  if (itsUserLargestScale < 0)
  {
    itsInitScaleSizes.resize(5);
    itsInitScaleSizes[0] = 0.0f;
    itsInitScaleSizes[1] = itsPsfWidth;
    itsInitScaleSizes[2] = 2.0f * itsPsfWidth;
    itsInitScaleSizes[3] = 4.0f * itsPsfWidth;
    itsInitScaleSizes[4] = 8.0f * itsPsfWidth;
    return;
  }
  else
  {
    const int nx = psfShape_p[0];
    const int ny = psfShape_p[1];
    
    // ensure the largest scale is smaller than imsize/4/sqrt(2pi) = imsize/10 (could try imsize/4 later)
    if(itsUserLargestScale> std::min(nx/10, ny/10))
    {
       itsUserLargestScale = float(ceil(std::min(nx/10, ny/10))); // based on the idea of MultiTermMatrixCleanerSTL::verifyScaleSizes()
    }

    int numscale = floor(itsUserLargestScale / itsPsfWidth);
    if (numscale == 0)
    {
      itsNInitScales = 1;
      itsInitScaleSizes.resize(itsNInitScales);
      itsInitScaleSizes[0] = 0.0f;
    }
    else 
    {
      std::vector<float> tmpScales;
      tmpScales.push_back(0.0f);

      int scale = 1;
      while (((itsPsfWidth * pow(2, scale-1)) < itsUserLargestScale) && (scale < 5))
      {
        tmpScales.push_back(itsPsfWidth * pow(2, scale-1));
        scale++;
      }

      if (scale <= 4) // restricted the # init scales based on `largestscale"
        tmpScales.push_back(itsUserLargestScale);

      itsInitScaleSizes = tmpScales;
      itsNInitScales = itsInitScaleSizes.size();     
    }

  }

}

/* for shortest baseline approach
void AspMatrixCleanerSTL::setInitScalesOld()
{

  // Validate scales
  itsInitScaleSizes[0] = 0.0f;
  itsInitScaleSizes[1] = itsPsfWidth;

  // based on the normalized power-law distribution of ratio(i) = pow(10.0, (float(i)-2.0)/2.0) for i >= 1
  // 1. there is enough difference to make 5 scales
  if ((itsLargestInitScale - itsPsfWidth) >= 4.0)
  {
    std::vector<float> ratio = {0.09, 0.31, 1.0};

    for (int scale = 2; scale < itsNInitScales; scale++)
    {
      itsInitScaleSizes[scale] =
        ceil(itsPsfWidth + ((itsLargestInitScale - itsPsfWidth) * ratio[scale- 2]));
    }
  }
  // 2. there is NOT enough difference to make 5 scales, so just make 4 scales
  else if ((itsLargestInitScale - itsPsfWidth) >= 2.0)
  {
    std::vector<float> ratio = {0.31, 1.0};
    itsNInitScales = 4;
    itsInitScaleSizes.resize(itsNInitScales);

    for (int scale = 2; scale < itsNInitScales; scale++)
    {
      itsInitScaleSizes[scale] =
        ceil(itsPsfWidth + ((itsLargestInitScale - itsPsfWidth) * ratio[scale- 2]));
    }
  }
  // 3. there is NOT enough difference to make 4 scales, so just make 3 scales
  else
  {
    itsNInitScales = 3;
    itsInitScaleSizes.resize(itsNInitScales);

    itsInitScaleSizes[2] = itsLargestInitScale;
  }
}
*/

void AspMatrixCleanerSTL::setInitScaleXfrs(const float width)
{
  itsPsfWidth = width;
  if(itsInitScales.size() > 0)
    destroyAspScales();

  if (itsSwitchedToHogbom)
  {
  	itsNInitScales = 1;
  	itsInitScaleSizes.resize(itsNInitScales);
    itsInitScaleSizes = {0.0f};
  }
  else
  {
  	itsNInitScales = 5;
  	itsInitScaleSizes.resize(itsNInitScales);
    setInitScales();
  }

  itsInitScales.resize(itsNInitScales);
  itsInitScaleXfrs.resize(itsNInitScales);
  FFTW2D& fft = fftEngine();
  for (int scale = 0; scale < itsNInitScales; scale++)
  {
    itsInitScales[scale] = FMat(psfShape_p[0], psfShape_p[1]);
    makeInitScaleImage(itsInitScales[scale], itsInitScaleSizes[scale]);
    itsInitScaleXfrs[scale] = CFMat();
    fft.fft0(itsInitScaleXfrs[scale], itsInitScales[scale]);
  }
}

// calculate the convolutions of the psf with the initial scales
void AspMatrixCleanerSTL::setInitScalePsfs()
{
  itsPsfConvInitScales.resize((itsNInitScales+1)*(itsNInitScales+1));
  itsNscales = itsNInitScales; // # initial scales. This will be updated in defineAspScales later.

  CFMat cWork;

  for (int scale=0; scale < itsNInitScales; scale++)
  {
    //cout << "Calculating convolutions of psf for initial scale size " << itsInitScaleSizes[scale] << endl;
    //PSF * scale
    itsPsfConvInitScales[scale] = FMat(psfShape_p[0], psfShape_p[1]);
    cWork = complexMultiply(complexMultiply(*itsXfr, itsInitScaleXfrs[scale]), itsInitScaleXfrs[scale]);
    fftEngine().fft0((itsPsfConvInitScales[scale]), cWork);
    FFTW2D::flip(itsPsfConvInitScales[scale], false, false);

    for (int otherscale = scale; otherscale < itsNInitScales; otherscale++)
    {
      if (index(scale, otherscale) >= int(itsPsfConvInitScales.size()))
        throw std::runtime_error("AspMatrixCleanerSTL: psf conv index out of range");

      // PSF *  scale * otherscale
      itsPsfConvInitScales[index(scale,otherscale)] = FMat(psfShape_p[0], psfShape_p[1]);
      cWork = complexMultiply(complexMultiply(*itsXfr, itsInitScaleXfrs[scale]), itsInitScaleXfrs[otherscale]);
      fftEngine().fft0(itsPsfConvInitScales[index(scale,otherscale)], cWork);
    }
  }
}

// Set up the masks for the initial scales (i.e. 0, 1.5width, 5width and 10width)
bool AspMatrixCleanerSTL::setInitScaleMasks(const FMat& arrmask, float maskThreshold)
{
  destroyMasks();

  FMat maskCopy = arrmask;
  setMask(maskCopy, maskThreshold);
  if (!itsMask || noClean_p)
    return false;

  if (itsInitScaleSizes.size() < 1)
    throw std::runtime_error(
        "Initial scales are not yet set - cannot set initial scale masks");

  if (itsMask->shape() != psfShape_p)
    throw std::runtime_error("AspMatrixCleanerSTL assertion failed");

  if (static_cast<int>(itsInitScaleXfrs.size()) != itsNInitScales)
    throw std::runtime_error(
        "Initial scale transforms are not set - call setInitScaleXfrs first");

  CFMat maskFT;
  fftEngine().fft0(maskFT, *itsMask);
  itsInitScaleMasks.resize(itsNInitScales);
  // Now we can do all the convolutions
  CFMat cWork;
  for (int scale = 0; scale < itsNInitScales; scale++)
  {
    // Mask * scale
    itsInitScaleMasks[scale] = FMat(itsMask->nx(), itsMask->ny());
    cWork = complexMultiply(maskFT, itsInitScaleXfrs[scale]);
    fftEngine().fft0(itsInitScaleMasks[scale], cWork);
    FFTW2D::flip(itsInitScaleMasks[scale], false, false);
    for (int j = 0; j < itsMask->ny(); ++j)
    {
      for (int k = 0; k < itsMask->nx(); ++k)
      {
        if (itsMaskThreshold > 0)
          (itsInitScaleMasks[scale])(k,j) =
              (itsInitScaleMasks[scale])(k,j) > itsMaskThreshold ? 1.0f : 0.0f;
      }
    }
  }

  const int nx = itsInitScaleMasks[0].nx();
  const int ny = itsInitScaleMasks[0].ny();

  /* Set the edges of the masks according to the scale size */
  for (int scale = 0; scale < itsNInitScales; scale++)
  {
    const int border = static_cast<int>(itsInitScaleSizes[scale] * 1.5f);
    // bottom
    std::array<int,2> blc1{0, 0};
    std::array<int,2> trc1{nx - 1, border};
    MatrixCleanerSTL::verifyBox(blc1, trc1, itsInitScaleMasks[scale].shape());
    fillSubmat(itsInitScaleMasks[scale], blc1, trc1, 0.0f);
    // top
    blc1 = {0, ny - border - 1};
    trc1 = {nx - 1, ny - 1};
    MatrixCleanerSTL::verifyBox(blc1, trc1, itsInitScaleMasks[scale].shape());
    fillSubmat(itsInitScaleMasks[scale], blc1, trc1, 0.0f);
    // left
    blc1 = {0, border};
    trc1 = {border, ny - border - 1};
    MatrixCleanerSTL::verifyBox(blc1, trc1, itsInitScaleMasks[scale].shape());
    fillSubmat(itsInitScaleMasks[scale], blc1, trc1, 0.0f);
    // right
    blc1 = {nx - border - 1, border};
    trc1 = {nx - 1, ny - border - 1};
    MatrixCleanerSTL::verifyBox(blc1, trc1, itsInitScaleMasks[scale].shape());
    fillSubmat(itsInitScaleMasks[scale], blc1, trc1, 0.0f);
  }

  // set blcDirty and trcDirty here for speedup
  blcDirty = {0, 0};
  trcDirty = shapeMinusOne(itsInitScaleMasks[0].shape());

  if (itsMask)
  {
    if (itsMaskThreshold >= 0 && noClean_p)
      return true;

    if (itsMask->nx() != nx || itsMask->ny() != ny)
      throw std::runtime_error("AspMatrixCleanerSTL assertion failed");

    int xbeg = nx - 1;
    int ybeg = ny - 1;
    int xend = 0;
    int yend = 0;
    for (int iy = 0; iy < ny; iy++)
    {
      for (int ix = 0; ix < nx; ix++)
      {
        if ((*itsMask)(ix, iy) > 0.000001f)
        {
          xbeg = std::min(xbeg, ix);
          ybeg = std::min(ybeg, iy);
          xend = std::max(xend, ix);
          yend = std::max(yend, iy);
        }
      }
    }
    blcDirty[0] = xbeg;
    blcDirty[1] = ybeg;
    trcDirty[0] = xend;
    trcDirty[1] = yend;
  }

  return true;
}

void AspMatrixCleanerSTL::maxDirtyConvInitScales(float& strengthOptimum, int& optimumScale, std::array<int,2>& positionOptimum)
{

  /* We still need the following to define a region. Using minMaxMasked itself is NOT sufficient and results in components outside of mask.
  // this can be done only once at setup since maxDirtyConvInitScales is called every iter
  const int nx = itsDirty->shape()[0];
  const int ny = itsDirty->shape()[1];

  std::array<int,2> blcDirty{0, 0};
  std::array<int,2> trcDirty = shapeMinusOne(itsDirty->shape());

  if(itsMask)
  {
    if (itsMaskThreshold < 0)
    {
    }
    else
    {
      // a mask that does not allow for clean was sent
      if(noClean_p)
        return;
    }

    if (!(itsMask->nx() == nx)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
    if (!(itsMask->ny() == ny)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
    int xbeg=nx-1;
    int ybeg=ny-1;
    int xend=0;
    int yend=0;
    for (int iy=0;iy<ny;iy++)
    {
      for (int ix=0;ix<nx;ix++)
      {
        if((*itsMask)(ix,iy)>0.000001)
        {
          xbeg=std::min(xbeg,ix);
          ybeg=std::min(ybeg,iy);
          xend=std::max(xend,ix);
          yend=std::max(yend,iy);
        }
      }
    }
    blcDirty[0]=xbeg;
    blcDirty[1]=ybeg;
    trcDirty[0]=xend;
    trcDirty[1]=yend;
  }
  else
    ; // blcDirty/trcDirty set in setInitScaleMasks for the full image
  */


  std::vector<float> maxima(itsNInitScales);
  std::vector<std::array<int,2>> posMaximum(itsNInitScales);

  /*int nth = itsNInitScales;
  #ifdef _OPENMP
    nth = std::min(nth, omp_get_max_threads());
  #endif*/

  //#pragma omp parallel default(shared) private(scale) num_threads(nth)
  //{
  //  #pragma omp for // genie pragma seems to sometimes return wrong value to maxima on tesla

    /* debug info
    float maxVal=0;
    std::array<int,2> posmin{0, 0};
    float minVal=0;
    std::array<int,2> posmax{0, 0};
    minMaxMaskedMat(minVal, maxVal, posmin, posmax, *itsDirty, itsInitScaleMasks[0]);
    cout << "orig itsDirty : min " << minVal << " max " << maxVal << endl;
    cout << "posmin " << posmin << " posmax " << posmax << endl; */

    std::array<int,2> gip;
    const int nx = itsDirty->shape()[0];
    const int ny = itsDirty->shape()[1];
    gip = {nx, ny};
    std::vector<FMat> vecWork_p;
    vecWork_p.resize(itsNInitScales);

    for (int scale = 0; scale < itsNInitScales; ++scale)
    {
      // Find absolute maximum of each smoothed residual
      vecWork_p[scale] = FMat(nx, ny);
      vecWork_p[scale].fill(0.0f);
      addScaledSubmat(vecWork_p[scale], blcDirty, trcDirty, 1.0f,
                      submat(itsDirtyConvInitScales[scale], blcDirty, trcDirty));

      maxima[scale] = 0;
      posMaximum[scale] = {0, 0};

      /* debug info
      float maxVal=0;
      float minVal=0;
      std::array<int,2> posmin{0, 0};
      std::array<int,2> posmax{0, 0};
      minMaxMasked(minVal, maxVal, posmin, posmax, itsDirtyConvInitScales[scale], itsInitScaleMasks[scale]);
      cout << "DirtyConvInitScale " << scale << ": min " << minVal << " max " << maxVal << endl;
      cout << "posmin " << posmin << " posmax " << posmax << endl; */

      // Note, must find peak from the (blcDirty, trcDirty) subregion to ensure components are within mask
      // this is using patch already
      if (!!itsMask)
      {
        findMaxAbsMask(vecWork_p[scale], itsInitScaleMasks[scale],
          maxima[scale], posMaximum[scale]);
      }
      else
        findMaxAbs(vecWork_p[scale], maxima[scale], posMaximum[scale]);

      if (itsNormMethod == 2)
      {
        if (scale > 0)
        {
  	      float normalization;
  	      //normalization = 2 * M_PI / pow(itsInitScaleSizes[scale], 2); //sanjay's
  	      //normalization = 2 * M_PI / pow(itsInitScaleSizes[scale], 1); // this looks good on M31 but bad on G55
          normalization = sqrt(2 * M_PI *itsInitScaleSizes[scale]); //GSL. Need to recover and re-norm later
  	      maxima[scale] /= normalization;
        } //sanjay's code doesn't normalize peak here.
         // Norm Method 2 may work fine with GSL with derivatives, but Norm Method 1 is still the preferred approach.
      }
    }
  //}//End parallel section

  // Find the peak residual among the 4 initial scales, which will be the next Aspen
  for (int scale = 0; scale < itsNInitScales; scale++)
  {
    if(abs(maxima[scale]) > abs(strengthOptimum))
    {
      optimumScale = scale;
      strengthOptimum = maxima[scale];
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

  if (!(optimumScale < itsNInitScales)) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
}


// ALGLIB - "beta" = 1/2scale^2
/*std::vector<float> AspMatrixCleanerSTL::getActiveSetAspen()
{

  if(int(itsInitScaleXfrs.size()) == 0)
    throw std::runtime_error("Initial scales for Asp are not defined");

  if (!itsSwitchedToHogbom &&
      accumulate(itsNumIterNoGoodAspen.begin(), itsNumIterNoGoodAspen.end(), 0) >= 5)
  {
    switchedToHogbom();
  }

  if (itsSwitchedToHogbom)
    itsNInitScales = 1;
  else
    itsNInitScales = itsInitScaleSizes.size();

  // Dirty * initial scales
  CFMat dirtyFT;
  fftEngine().fft0(dirtyFT, *itsDirty);
  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width
  //cout << "itsInitScaleSizes.size() " << itsInitScaleSizes.size() << " itsInitScales.size() " << itsInitScales.size() << " NInitScales # " << itsNInitScales << endl;
  for (int scale=0; scale < itsNInitScales; scale++)
  {
    CFMat cWork;

    itsDirtyConvInitScales[scale] = FMat(itsDirty->nx(), itsDirty->ny());
    cWork = complexMultiply(dirtyFT, itsInitScaleXfrs[scale]);
    fftEngine().fft0((itsDirtyConvInitScales[scale]), cWork);
    FFTW2D::flip((itsDirtyConvInitScales[scale]), false, false);

    //cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << std::max(fabs(itsInitScales[scale])) << endl;
    //cout << " max itsInitScaleXfrs[" << scale << "] = " << std::max(fabs(itsInitScaleXfrs[scale])) << endl;
  }

  float strengthOptimum = 0.0;
  int optimumScale = 0;
  std::array<int,2> positionOptimum{0, 0};
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);
  // cout << " its itsDirty is " << (*itsDirty)(positionOptimum);
  // cout << " at location " << positionOptimum[0] << " " << positionOptimum[1] << " " << positionOptimum[2];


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
    std::vector<float> tempx;
    std::vector<std::array<int,2>> activeSetCenter;

    tempx.push_back(strengthOptimum);
    tempx.push_back(itsInitScaleSizes[optimumScale]);
    activeSetCenter.push_back(positionOptimum);

    // initialize alglib option
    unsigned int length = tempx.size();
    alglib::real_1d_array x;
    x.setlength(length);

    float beta = 0.0;

    // initialize starting point
    for (unsigned int i = 0; i < length; i+=2)
    {
      beta = 1 / (2*pow(tempx[i+1], 2));

      x[i] = tempx[i]; // amp
      x[i+1] = beta; //beta
    }
    
    std::cout << "before: opt strength/scale " << tempx[0] << " " << tempx[1] << endl;
    std::cout << "before: beta " << beta << std::endl;

    ParamAlglibObjSTL optParam(*itsDirty, *itsXfr, activeSetCenter, fft, itsOptimumScaleSize);
    ParamAlglibObjSTL *ptrParam;
    ptrParam = &optParam;

    //alglib::real_1d_array s = "[1,1]";
    alglib::real_1d_array s = "[1,10]";
    double epsg = 1e-3;
    double epsf = 1e-3;
    double epsx = 1e-3;
    alglib::ae_int_t maxits = 5;
    alglib::minlbfgsstate state;
    alglib::minlbfgscreate(1, x, state);
    alglib::minlbfgssetcond(state, epsg, epsf, epsx, maxits);
    alglib::minlbfgssetscale(state, s);
    minlbfgssetprecscale(state);
    alglib::minlbfgsreport rep;
    alglib::minlbfgsoptimize(state, objfunc_alglib_stl, NULL, (void *) ptrParam);
    alglib::minlbfgsresults(state, x, rep);
    
    double *x1 = x.getcontent();
    cout << "x1[0] " << x1[0] << " x1[1] " << x1[1] << endl;

    // end alglib bfgs optimization

    double amp = 0;
    double scale = 0;

    amp = x[0]; // i
    beta = fabs(x[1]); // i+1

    if (isnan(amp) || isnan(beta) || beta == 0)
    {
      scale = 0;
      amp = (*itsDirty)(itsPositionOptimum[0], itsPositionOptimum[1]); // This is to avoid divergence due to amp being too large.
                                             // amp=strengthOptimum gives similar results
    }
    else{
      scale = sqrt(1/(2.0 * beta)) ;
      if (scale < 0.4)
      {
        scale = 0;
        amp = (*itsDirty)(itsPositionOptimum[0], itsPositionOptimum[1]);
      }
    }


    itsGoodAspAmplitude.push_back(amp); // active-set amplitude
    itsGoodAspActiveSet.push_back(scale); // active-set

    itsStrengthOptimum = amp;
    itsOptimumScaleSize = scale;
    itsGoodAspCenter = activeSetCenter;

    // debug
    cout << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << endl;

  } // finish bfgs optimization

  if (!(itsGoodAspCenter.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
  if (!(itsGoodAspAmplitude.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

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


// ALGLIB - "log(PSF*Aspen)
/*std::vector<float> AspMatrixCleanerSTL::getActiveSetAspen()
{

  if(int(itsInitScaleXfrs.size()) == 0)
    throw std::runtime_error("Initial scales for Asp are not defined");

  if (!itsSwitchedToHogbom &&
      accumulate(itsNumIterNoGoodAspen.begin(), itsNumIterNoGoodAspen.end(), 0) >= 5)
  {
    switchedToHogbom();
  }

  if (itsSwitchedToHogbom)
    itsNInitScales = 1;
  else
    itsNInitScales = itsInitScaleSizes.size();

  // Dirty * initial scales
  CFMat dirtyFT;
  fftEngine().fft0(dirtyFT, *itsDirty);
  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width
  //cout << "itsInitScaleSizes.size() " << itsInitScaleSizes.size() << " itsInitScales.size() " << itsInitScales.size() << " NInitScales # " << itsNInitScales << endl;
  for (int scale=0; scale < itsNInitScales; scale++)
  {
    CFMat cWork;

    itsDirtyConvInitScales[scale] = FMat(itsDirty->nx(), itsDirty->ny());
    cWork = complexMultiply(dirtyFT, itsInitScaleXfrs[scale]);
    fftEngine().fft0((itsDirtyConvInitScales[scale]), cWork);
    FFTW2D::flip((itsDirtyConvInitScales[scale]), false, false);

    //cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << std::max(fabs(itsInitScales[scale])) << endl;
    //cout << " max itsInitScaleXfrs[" << scale << "] = " << std::max(fabs(itsInitScaleXfrs[scale])) << endl;
  }

  float strengthOptimum = 0.0;
  int optimumScale = 0;
  std::array<int,2> positionOptimum{0, 0};
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);
  // cout << " its itsDirty is " << (*itsDirty)(positionOptimum);
  // cout << " at location " << positionOptimum[0] << " " << positionOptimum[1] << " " << positionOptimum[2];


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
    std::vector<float> tempx;
    std::vector<std::array<int,2>> activeSetCenter;

    tempx.push_back(strengthOptimum);
    tempx.push_back(itsInitScaleSizes[optimumScale]);
    activeSetCenter.push_back(positionOptimum);

    // initialize alglib option
    unsigned int length = tempx.size();
    alglib::real_1d_array x;
    x.setlength(length);

    float a = 0.0;
    float b = 0.0;
    float c = 0.0;

    // initialize starting point
    for (unsigned int i = 0; i < length; i+=2)
    {
      a = log(tempx[i]) - ((pow(positionOptimum[0], 2)+pow(positionOptimum[1], 2))/(2*pow(tempx[i+1]+itsPsfWidth, 2)));
      b = (positionOptimum[0]+positionOptimum[1]) / pow(tempx[i+1]+itsPsfWidth, 2);
      c = -1 / (2*pow(tempx[i+1]+itsPsfWidth, 2));

      x[i] = a;
      x[i+1] = b;
      x[i+2] = c;
    }
    
    std::cout << "before: itsPSFWidth " << itsPsfWidth << " opt strength/scale " << tempx[0] << " " << tempx[1] << endl;
    std::cout << "before: a/b/c " << a << " " << b << " " << c << std::endl;

    ParamAlglibObjSTL optParam(*itsDirty, *itsXfr, activeSetCenter, fft, itsOptimumScaleSize);
    ParamAlglibObjSTL *ptrParam;
    ptrParam = &optParam;

    alglib::real_1d_array s = "[1,1,1]";
    double epsg = 1e-3;
    double epsf = 1e-3;
    double epsx = 1e-3;
    alglib::ae_int_t maxits = 5;
    alglib::minlbfgsstate state;
    alglib::minlbfgscreate(1, x, state);
    alglib::minlbfgssetcond(state, epsg, epsf, epsx, maxits);
    alglib::minlbfgssetscale(state, s);
    alglib::minlbfgsreport rep;
    alglib::minlbfgsoptimize(state, objfunc_alglib_stl, NULL, (void *) ptrParam);
    alglib::minlbfgsresults(state, x, rep);
    
    double *x1 = x.getcontent();
    cout << "x1[0] " << x1[0] << " x1[1] " << x1[1] << " x1[2] " << x1[2] << endl;

    // end alglib bfgs optimization

    double amp = 0;
    double scale = 0;

    a = x[0]; // i
    b = x[1]; // i+1
    c = x[2]; // i+2

    amp = exp(a - (pow(b,2)/(4.0*c)));
    scale = sqrt(-1/(2.0 * c)) - itsPsfWidth;

    if (fabs(scale) < 0.4)
    {
      scale = 0;
      amp = (*itsDirty)(itsPositionOptimum[0], itsPositionOptimum[1]); // This is to avoid divergence due to amp being too large.
                                             // amp=strengthOptimum gives similar results
    }
    else
      scale = fabs(scale);

    itsGoodAspAmplitude.push_back(amp); // active-set amplitude
    itsGoodAspActiveSet.push_back(scale); // active-set

    itsStrengthOptimum = amp;
    itsOptimumScaleSize = scale;
    itsGoodAspCenter = activeSetCenter;

    // debug
    cout << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << endl;

  } // finish bfgs optimization

  if (!(itsGoodAspCenter.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
  if (!(itsGoodAspAmplitude.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

  // debug info
  /*for (unsigned int i = 0; i < itsAspAmplitude.size(); i++)
  {
    //cout << "After opt AspApm[" << i << "] = " << itsAspAmplitude[i] << endl;
    //cout << "After opt AspScale[" << i << "] = " << itsAspScaleSizes[i] << endl;
    //cout << "After opt AspCenter[" << i << "] = " << itsAspCenter[i] << endl;
    cout << "AspScale[ " << i << " ] = " << itsAspScaleSizes[i] << " center " << itsAspCenter[i] << endl;
  }* / 

  return itsGoodAspActiveSet; // return optimized scale
}
*/

// ALGLIB - LM
/*
std::vector<float> AspMatrixCleanerSTL::getActiveSetAspen()
{

  if(int(itsInitScaleXfrs.size()) == 0)
    throw std::runtime_error("Initial scales for Asp are not defined");

  if (!itsSwitchedToHogbom &&
      accumulate(itsNumIterNoGoodAspen.begin(), itsNumIterNoGoodAspen.end(), 0) >= 5)
  {
    switchedToHogbom();
  }

  if (itsSwitchedToHogbom)
    itsNInitScales = 1;
  else
    itsNInitScales = itsInitScaleSizes.size();

  // Dirty * initial scales
  CFMat dirtyFT;
  fftEngine().fft0(dirtyFT, *itsDirty);
  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width
  //cout << "itsInitScaleSizes.size() " << itsInitScaleSizes.size() << " itsInitScales.size() " << itsInitScales.size() << " NInitScales # " << itsNInitScales << endl;
  for (int scale=0; scale < itsNInitScales; scale++)
  {
    CFMat cWork;

    itsDirtyConvInitScales[scale] = FMat(itsDirty->nx(), itsDirty->ny());
    cWork = complexMultiply(dirtyFT, itsInitScaleXfrs[scale]);
    fftEngine().fft0((itsDirtyConvInitScales[scale]), cWork);
    FFTW2D::flip((itsDirtyConvInitScales[scale]), false, false);

    //cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << std::max(fabs(itsInitScales[scale])) << endl;
    //cout << " max itsInitScaleXfrs[" << scale << "] = " << std::max(fabs(itsInitScaleXfrs[scale])) << endl;
  }

  float strengthOptimum = 0.0;
  int optimumScale = 0;
  std::array<int,2> positionOptimum{0, 0};
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);
  //cout << "Peak among the smoothed residual image is " << strengthOptimum  << " and initial scale: " << optimumScale << endl;
  // cout << " its itsDirty is " << (*itsDirty)(positionOptimum);
  // cout << " at location " << positionOptimum[0] << " " << positionOptimum[1] << " " << positionOptimum[2];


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
    std::vector<float> tempx;
    std::vector<std::array<int,2>> activeSetCenter;

    tempx.push_back(strengthOptimum);
    tempx.push_back(itsInitScaleSizes[optimumScale]);
    activeSetCenter.push_back(positionOptimum);

    // initialize alglib option
    unsigned int length = tempx.size();
    alglib::real_1d_array x;
    x.setlength(length);
    
    alglib::real_1d_array s; //G55
    s.setlength(length);

    // initialize starting point
    for (unsigned int i = 0; i < length; i+=2)
    {
        x[i] = tempx[i]; //amp
        x[i+1] = tempx[i+1]; //scale

        // G55 like
        s[i] = tempx[i]; //amp
        s[i+1] = tempx[i+1]; //scale
    }

    ParamAlglibObjSTL optParam(*itsDirty, *itsXfr, activeSetCenter);
    ParamAlglibObjSTL *ptrParam;
    ptrParam = &optParam;

    //alglib::real_1d_array s = "[0.001,10]"; //G55
    //alglib::real_1d_array s = "[1,1]";
    double epsg = 1e-3;
    double epsf = 1e-3;
    double epsx = 1e-3;
    alglib::ae_int_t maxits = 5;
    minlmstate state;
    minlmcreatev(1, x, 0.0001, state);
    minlmsetcond(state, epsx, maxits);
    minlmsetscale(state, s);
    minlmreport rep;
    alglib::minlmoptimize(state, objfunc_alglib_stl, NULL, (void *) ptrParam);
    minlmresults(state, x, rep);
    double *x1 = x.getcontent();
    //cout << "x1[0] " << x1[0] << " x1[1] " << x1[1] << endl;

    // end alglib bfgs optimization

    double amp = x[0]; // i
    double scale = x[1]; // i+1

    if (fabs(scale) < 0.4)
    {
      scale = 0;
      amp = (*itsDirty)(itsPositionOptimum[0], itsPositionOptimum[1]); // This is to avoid divergence due to amp being too large.
                                             // amp=strengthOptimum gives similar results
    }
    else
      scale = fabs(scale);

    itsGoodAspAmplitude.push_back(amp); // active-set amplitude
    itsGoodAspActiveSet.push_back(scale); // active-set

    itsStrengthOptimum = amp;
    itsOptimumScaleSize = scale;
    itsGoodAspCenter = activeSetCenter;

    // debug
    //cout << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << " at " << itsPositionOptimum << endl;

  } // finish bfgs optimization

  if (!(itsGoodAspCenter.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
  if (!(itsGoodAspAmplitude.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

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


// ALGLIB - gold - not "log"

std::vector<float> AspMatrixCleanerSTL::getActiveSetAspen()
{

  if(int(itsInitScaleXfrs.size()) == 0)
    throw std::runtime_error("Initial scales for Asp are not defined");

  if (!itsSwitchedToHogbom &&
  	  accumulate(itsNumIterNoGoodAspen.begin(), itsNumIterNoGoodAspen.end(), 0) >= 5)
  {
    switchedToHogbom();
  }

  if (itsSwitchedToHogbom)
  	itsNInitScales = 1;
  else
  	itsNInitScales = itsInitScaleSizes.size();

  // Dirty * initial scales
  CFMat dirtyFT;
  fftEngine().fft0(dirtyFT, *itsDirty);
  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width
  //cout << "itsInitScaleSizes.size() " << itsInitScaleSizes.size() << " itsInitScales.size() " << itsInitScales.size() << " NInitScales # " << itsNInitScales << endl;
  for (int scale=0; scale < itsNInitScales; scale++)
  {
    CFMat cWork;

    itsDirtyConvInitScales[scale] = FMat(itsDirty->nx(), itsDirty->ny());
    cWork = complexMultiply(dirtyFT, itsInitScaleXfrs[scale]);
    fftEngine().fft0((itsDirtyConvInitScales[scale]), cWork);
    FFTW2D::flip((itsDirtyConvInitScales[scale]), false, false);

    //cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << std::max(fabs(itsInitScales[scale])) << endl;
    //cout << " max itsInitScaleXfrs[" << scale << "] = " << std::max(fabs(itsInitScaleXfrs[scale])) << endl;
  }

  float strengthOptimum = 0.0;
  int optimumScale = 0;
  std::array<int,2> positionOptimum{0, 0};
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);
  //cout << "Peak among the smoothed residual image is " << strengthOptimum  << " and initial scale: " << optimumScale << endl;
  // cout << " its itsDirty is " << (*itsDirty)(positionOptimum);
  // cout << " at location " << positionOptimum[0] << " " << positionOptimum[1] << " " << positionOptimum[2];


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
    std::vector<float> tempx;
    std::vector<std::array<int,2>> activeSetCenter;

    tempx.push_back(strengthOptimum);
    tempx.push_back(itsInitScaleSizes[optimumScale]);
    activeSetCenter.push_back(positionOptimum);

    // initialize alglib option
	  unsigned int length = tempx.size();
    alglib::real_1d_array x;
	  x.setlength(length);

    // for G55 ,etc
    alglib::real_1d_array s;
    s.setlength(length);

	  // initialize starting point
	  for (unsigned int i = 0; i < length; i+=2)
	  {
	      x[i] = tempx[i]; //amp
	      x[i+1] = tempx[i+1]; //scale

        s[i] = tempx[i]; //amp
        s[i+1] = tempx[i+1]; //scale
	  }

	  ParamAlglibObjSTL optParam(*itsDirty, *itsXfr, activeSetCenter);
    ParamAlglibObjSTL *ptrParam;
    ptrParam = &optParam;

	  //alglib::real_1d_array s = "[1,1]";
      //alglib::real_1d_array s = "[0.001,10]";
	  double epsg = 1e-3;
	  double epsf = 1e-3;
	  double epsx = 1e-3;
	  alglib::ae_int_t maxits = 5;
	  alglib::minlbfgsstate state;
	  alglib::minlbfgscreate(1, x, state);
	  alglib::minlbfgssetcond(state, epsg, epsf, epsx, maxits);
	  alglib::minlbfgssetscale(state, s);
	  alglib::minlbfgsreport rep;
	  alglib::minlbfgsoptimize(state, objfunc_alglib_stl, NULL, (void *) ptrParam);
	  alglib::minlbfgsresults(state, x, rep);
	  double *x1 = x.getcontent();
	  //cout << "x1[0] " << x1[0] << " x1[1] " << x1[1] << endl;

	  // end alglib bfgs optimization

    double amp = x[0]; // i
    double scale = x[1]; // i+1

    if (fabs(scale) < 0.4)
    {
      scale = 0;
      amp = (*itsDirty)(itsPositionOptimum[0], itsPositionOptimum[1]); // This is to avoid divergence due to amp being too large.
                                             // amp=strengthOptimum gives similar results
    }
    else
      scale = fabs(scale);

    itsGoodAspAmplitude.push_back(amp); // active-set amplitude
    itsGoodAspActiveSet.push_back(scale); // active-set

    itsStrengthOptimum = amp;
    itsOptimumScaleSize = scale;
    itsGoodAspCenter = activeSetCenter;

    // debug
    //cout << "optimized strengthOptimum " << itsStrengthOptimum << " scale size " << itsOptimumScaleSize << " at " << itsPositionOptimum << endl;

  } // finish bfgs optimization

  if (!(itsGoodAspCenter.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
  if (!(itsGoodAspAmplitude.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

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
std::vector<float> AspMatrixCleanerSTL::getActiveSetAspen()
{

  if(int(itsInitScaleXfrs.size()) == 0)
    throw std::runtime_error("Initial scales for Asp are not defined");

  if (!itsSwitchedToHogbom &&
  	  accumulate(itsNumIterNoGoodAspen.begin(), itsNumIterNoGoodAspen.end(), 0) >= 5)
  {
    switchedToHogbom();
  }

  if (itsSwitchedToHogbom)
  	itsNInitScales = 1;
  else
  	itsNInitScales = itsInitScaleSizes.size();

  // Dirty * initial scales
  CFMat dirtyFT;
  fftEngine().fft0(dirtyFT, *itsDirty);
  itsDirtyConvInitScales.resize(0);
  itsDirtyConvInitScales.resize(itsNInitScales); // 0, 1width, 2width, 4width and 8width

  for (int scale=0; scale < itsNInitScales; scale++)
  {
    CFMat cWork;

    itsDirtyConvInitScales[scale] = FMat(itsDirty->nx(), itsDirty->ny());
    cWork = complexMultiply(dirtyFT, itsInitScaleXfrs[scale]);
    fftEngine().fft0((itsDirtyConvInitScales[scale]), cWork);
    FFTW2D::flip((itsDirtyConvInitScales[scale]), false, false);

    // cout << "remake itsDirtyConvInitScales " << scale << " max itsInitScales[" << scale << "] = " << std::max(fabs(itsInitScales[scale])) << endl;
    // cout << " max itsInitScaleXfrs[" << scale << "] = " << std::max(fabs(itsInitScaleXfrs[scale])) << endl;
  }

  float strengthOptimum = 0.0;
  int optimumScale = 0;
  std::array<int,2> positionOptimum{0, 0};
  itsGoodAspActiveSet.resize(0);
  itsGoodAspAmplitude.resize(0);
  itsGoodAspCenter.resize(0);
  //itsPrevAspActiveSet.resize(0);
  //itsPrevAspAmplitude.resize(0);

  maxDirtyConvInitScales(strengthOptimum, optimumScale, positionOptimum);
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
    // if (!(itsAspScaleSizes.size() == itsAspAmplitude.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
    // if (!(itsAspScaleSizes.size() == itsAspCenter.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

    // No longer needed. heuristiclly determine active set for speed up
    /*float resArea = 0.0;
    int nX = itsDirty->shape()(0);
    int nY = itsDirty->shape()(1);

    for (int j = 0; j < nY; ++j)
    {
      for(int i = 0; i < nX; ++i)
        resArea += abs((*itsDirty)(i,j));
    }
    const float lamda = 318; //M31 new Asp - gold

    const float threshold = lamda * resArea;

    std::vector<float> tempx;
    std::vector<std::array<int,2>> activeSetCenter;

    std::vector<std::pair<float,int>> vp; //(LenDev, idx)

    std::sort(vp.begin(),vp.end(), [](const pair<float,int> &l, const pair<float,int> &r) {return l.first > r.first;});

    // select the top 5
    std::vector<int> goodvp;
    for (unsigned int i = 0; i < vp.size(); i++)
    {
      if (i >= 20)
        break;
      goodvp.push_back(vp[i].second);
    }
    std::sort(goodvp.begin(), goodvp.end(), [](const int &l, const int &r) {return l > r;});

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
    std::vector<float> tempx;
    std::vector<std::array<int,2>> activeSetCenter;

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

    // free GSL stuff
    gsl_multimin_fdfminimizer_free(s); //fdf
    gsl_vector_free(x);
    //gsl_vector_free(optx); // Dont do it. Free this causes seg fault!!!

  } // finish bfgs optimization

  if (!(itsGoodAspCenter.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;
  if (!(itsGoodAspAmplitude.size() == itsGoodAspActiveSet.size())) throw std::runtime_error("AspMatrixCleanerSTL assertion failed");;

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
void AspMatrixCleanerSTL::defineAspScales(std::vector<float>& scaleSizes)
{
  std::sort(scaleSizes.begin(), scaleSizes.end());
  // No longe needed since we only update with the latest Aspen. Remove the duplicated scales
  // scaleSizes.erase(unique(scaleSizes.begin(),scaleSizes.end(),[](float l, float r) { return abs(l - r) < 1e-3; }), scaleSizes.end());

  itsNscales = int(scaleSizes.size());
  itsScaleSizes.resize(itsNscales);
  itsScaleSizes = scaleSizes;  // make a copy that we can call our own

  // analytically calculate component scale by Asp 2016
  if (itsUseZhang)
  {
    for (int i = 0; i < itsNscales; i++)
    {
      if (itsScaleSizes[i] >= itsPsfWidth)
        itsScaleSizes[i] = sqrt(pow(itsScaleSizes[i], 2) - pow(float(itsPsfWidth), 2));
    }
  }
  // end Asp 2016

  itsScalesValid = true;
}

void AspMatrixCleanerSTL::switchedToHogbom(bool runlong)
{

  itsSwitchedToHogbom = true;

  // if users set it, do not automatically switch to hogbom 
  // this makes G55 result even better 
  if (itsFusedThreshold < 0)
    itsSwitchedToHogbom = false;
  
  itsNthHogbom += 1;
  itsNumIterNoGoodAspen.resize(0);
  //itsNumHogbomIter = ceil(100 + 50 * (exp(0.05*itsNthHogbom) - 1)); // zhang's formula
  //itsNumHogbomIter = ceil(50 + 2 * (exp(0.05*itsNthHogbom) - 1)); // genie's formula
  itsNumHogbomIter = 51; // genie's formula - removed itsNthHogbom to remove the state dependency. The diff from the above is neligible

  if (runlong)
    //itsNumHogbomIter = ceil(500 + 50 * (exp(0.05*itsNthHogbom) - 1));
    itsNumHogbomIter = 510;
}

void AspMatrixCleanerSTL::setOrigDirty(const FMat& dirty){
  itsOrigDirty = std::make_shared<FMat>(dirty.nx(), dirty.ny());
  itsOrigDirty->assign(dirty);
}


void AspMatrixCleanerSTL::getFluxByBins(const std::vector<float>& scaleSizes,const std::vector<float>& optimum, int binSize, std::vector<float>&  sumFluxByBins,std::vector<float>& rangeFluxByBins) {

  double maxScaleSize = *std::max_element(scaleSizes.begin(),scaleSizes.end());
  double minScaleSize = *std::min_element(scaleSizes.begin(),scaleSizes.end());
  double deltaScale = (maxScaleSize-minScaleSize) / binSize;


  for(int j=0; j < binSize+1; j++)
  {
    rangeFluxByBins[j] = minScaleSize+j*deltaScale;
    if ( j == binSize)
      rangeFluxByBins[j] = maxScaleSize;
  }

  // There are binSize bins delimited by the binSize+1 edges in rangeFluxByBins,
  // so j must stop at binSize-1. Iterating to binSize (as the original casacore
  // AspMatrixCleaner did) reads rangeFluxByBins[binSize+1] and writes
  // sumFluxByBins[binSize], both out of bounds.
  for(int i=0; i < int(scaleSizes.size()); i++)
    for(int j=0; j < binSize; j++)
  {
    if ( scaleSizes[i] < rangeFluxByBins[j+1]  && (scaleSizes[i] >= rangeFluxByBins[j] ))
        sumFluxByBins[j] += optimum[i];
  }


}



FMat AspMatrixCleanerSTL::getterResidual() const {
  if (!itsDirty) throw std::runtime_error("AspMatrixCleanerSTL: dirty not set");
  return *itsDirty;
}


FFTW2D& AspMatrixCleanerSTL::fftEngine() const
{
  int nx = 0, ny = 0;
  if (itsDirty) {
    nx = itsDirty->nx();
    ny = itsDirty->ny();
  } else if (psfShape_p[0] > 0 && psfShape_p[1] > 0) {
    nx = psfShape_p[0];
    ny = psfShape_p[1];
  } else {
    throw std::runtime_error("AspMatrixCleanerSTL::fftEngine: PSF/dirty not set");
  }
  if (!itsFftEngine || itsFftEngine->nx() != nx || itsFftEngine->ny() != ny)
    itsFftEngine = std::make_unique<FFTW2D>(nx, ny);
  return *itsFftEngine;
}

} //# NAMESPACE CASA - END
