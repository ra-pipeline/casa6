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

#include<synthesis/MeasurementEquations/WSMatrixCleaner.h>

// for fitting
#include <casacore/scimath/Fitting/NonLinearFitLM.h>
#include <casacore/scimath/Functionals/Gaussian2D.h>
#include <images/Images/PagedImage.h>

//for gsl bfgs
//#include <synthesis/MeasurementEquations/gslobjfunc.h>
// for gsl
//using Eigen::VectorXd;

// for alglib
//#include <synthesis/MeasurementEquations/objfunc_alglib.h>
//using namespace alglib;

using namespace casacore;
using namespace std::chrono;
namespace casa { //# NAMESPACE CASA - BEGIN
WSMatrixCleaner::WSMatrixCleaner():
  MatrixCleaner(),
  //itsInitScaleSizes(0),
  //itsNInitScales(5),
  itsPsfWidth(0.0),
  itsOptimumScaleSize(0.0),
  itsPeakResidual(1000.0), // temp. should this be changed to MAX?
  itsPrevPeakResidual(0.0),
  itsOrigDirty( ),
  //itsFusedThreshold(0.0),
  itsBinSizeForSumFlux(4),
  itsUserLargestScale(-1.0),
  itsSwitchedToHogbom(false)
{
  itsScale = 0.0;
  itsScaleXfr.resize(); 
  itsPsfConvScale =0.0;

  itsUsedMemoryMB = double(HostInfo::memoryUsed()/2014);
  //itsNormMethod = casa::refim::SynthesisUtils::getenv("ASP_NORM", itsDefaultNorm);
}

WSMatrixCleaner::~WSMatrixCleaner()
{
  itsScale.resize();
  itsScaleXfr.resize();
  itsPsfConvScale.resize();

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

  LogIO os(LogOrigin("WSMatrixCleaner", "wsclean()", WHERE));
  os << LogIO::NORMAL1 << "Wide-scale clean algorithm" << LogIO::POST;


  //no need to use all cores if possible
  Int nth = itsNscales;
#ifdef _OPENMP

    nth = min(nth, omp_get_max_threads());

#endif


  // Start the iteration
  Float totalFlux=0.0;
  Int converged=0;
  Int stopPointModeCounter = 0;
  Float tmpMaximumResidual = 0.0;
  Float minMaximumResidual = 1000.0;
  Float initRMSResidual = 1000.0;
  float initModelFlux = 0.0;

  os <<LogIO::NORMAL3<< "Starting iteration"<< LogIO::POST;

  itsIteration = itsStartingIter; // 0

  //Matrix<Float> itsScale = Matrix<Float>(psfShape_p);
  //Matrix<Complex>itsScaleXfr = Matrix<Complex> ();

  // Define a subregion so that the peak is centered genie re-check
  // genie maybe a subregion is not required for WS since the "scale" is from PSF, not an estimate.
  // but in this case, itsScale needs to be "masked"
  // genie need to redefine "support"
  IPosition support(model.shape());
  //support(0) = max(Int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support(0));
  //support(1) = max(Int(itsInitScaleSizes[itsNInitScales-1] + 0.5), support(1));
  support(0) = Int(itsPsfWidth * 20 + 0.5);
  support(1) = Int(itsPsfWidth * 20 + 0.5);
  IPosition inc(model.shape().nelements(), 1);

  // get init peakres
  // this is important so we have correct peakres for each channel in cube imaging
  Float maxVal=0;
  IPosition posmax((*itsDirty).shape().nelements(), 0);
  //minMaxMasked(minVal, maxVal, posmin, posmax, (*itsDirty), (*itsMask));
  //itsPeakResidual = (fabs(maxVal) > fabs(minVal)) ? fabs(maxVal) : fabs(minVal);
  if (!itsMask.null())
    findMaxAbsMask((*itsDirty), (*itsMask), maxVal, posmax);
  else
    findMaxAbs((*itsDirty), maxVal, posmax);

  itsPeakResidual = maxVal;
  itsStrengthOptimum = itsPeakResidual;
  itsPositionOptimum = posmax;

  vector<Float> vecItsStrengthOptimum;
  //vector<Float> vecItsOptimumScaleSize;
  vecItsStrengthOptimum.clear();
  //vecItsOptimumScaleSize.clear();

  // calculate rms residual
  float rms = 0.0;
  int num = int(model.shape()(0) * model.shape()(1));
  for (int j = 0; j < model.shape()(1); ++j)
  {
    for (int i = 0; i < model.shape()(0); ++i)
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
    for (int j = 0; j < model.shape()(1); ++j)
    {
      for (int i = 0; i < model.shape()(0); ++i)
      {
        rms += pow((*itsDirty)(i, j), 2);
      }
    }
    rms = rms / num;

    // make single optimized scale image
    //os << LogIO::NORMAL3 << "Making optimized scale " << itsOptimumScaleSize << " at location " << itsPositionOptimum << LogIO::POST;

    //makeScaleImage(itsScale, itsOptimumScaleSize, itsStrengthOptimum, itsPositionOptimum);
    
    // sets itsScale (i.e. PSF "main lobe") 
    // only needs to be done once at the beginning of the minor cycle 
    /*makePsfAspen();
    itsScaleXfr.resize();
    fft.fft0(itsScaleXfr, itsScale);*/
    
    
    // update peakres
    itsPrevPeakResidual = itsPeakResidual;
    maxVal=0;
    posmax = 0;
    
    if (!itsMask.null())
      findMaxAbsMask((*itsDirty), (*itsMask), maxVal, posmax);
    else
      findMaxAbs((*itsDirty), maxVal, posmax);

    itsPeakResidual = maxVal;
    itsStrengthOptimum = itsPeakResidual;
    itsPositionOptimum = posmax;
    os <<LogIO::NORMAL3 << "current peakres " << itsPeakResidual << LogIO::POST;
    cout << "before: current peakres " << itsPeakResidual << " at " << itsPositionOptimum << endl;

    vecItsStrengthOptimum.push_back(itsStrengthOptimum);
    //vecItsOptimumScaleSize.push_back(itsOptimumScaleSize);

    // Now add to the total flux
    totalFlux += (itsStrengthOptimum*itsGain);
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
      os << LogIO::NORMAL3 << "final rms residual " << rms << ", model flux " << sum(model) << LogIO::POST; 
     
      break;
    }
    //    2. negatives on largest scale?
    /*if ((itsNscales > 1) && itsStopAtLargeScaleNegative &&
    	  itsOptimumScale == (itsNInitScales - 1) &&
        itsStrengthOptimum < 0.0)

    {
      os <<LogIO::NORMAL3 << "Reached negative on largest scale" << LogIO::POST;
      converged = -2;
      break;
    }*/
    //  3. stop point mode at work
    if (itsStopPointMode > 0)
    {
      if (itsOptimumScale == 0)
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
    //IPosition blcPsf(blc); for aspclean
    //IPosition trcPsf(trc);
    IPosition blcPsf(blc+itsPositionPeakPsf-itsPositionOptimum);
    IPosition trcPsf(trc+itsPositionPeakPsf-itsPositionOptimum);
    LCBox::verify(blcPsf, trcPsf, inc, model.shape());
    makeBoxesSameSize(blc,trc,blcPsf,trcPsf);
    cout << "blcPsf " << blcPsf.asVector() << " trcPsf " << trcPsf.asVector() << endl;
    cout << "blc " << blc.asVector() << " trc " << trc.asVector() << endl;

    //blcDirty = blc;  // update blcDirty/trcDirty is bad for Asp
    //trcDirty = trc;

    // Update the model image
    Matrix<Float> modelSub = model(blc, trc);
    Float scaleFactor;
    scaleFactor = itsGain;/* * itsStrengthOptimum;*/
    Matrix<Float> scaleSub = (itsScale)(blcPsf,trcPsf);
    modelSub += scaleFactor * itsPeakResidual * scaleSub /** 2.5 /** 5*/;

    // Now update the residual image
    // PSF * model for aspclean
    // PSF * peakres for wsclean
    /*Matrix<Complex> cWork;
    cWork = ((*itsXfr)*(itsScaleXfr)); //Asp's
    itsPsfConvScale.resize(psfShape_p);
    fft.fft0(itsPsfConvScale, cWork, false);
    fft.flip(itsPsfConvScale, false, false); //need this if conv with 1 scale; don't need this if conv with 2 scales
    Matrix<Float> psfSub = (itsPsfConvScale)(blcPsf, trcPsf);*/
    Matrix<Float> psfSub = (*itsPsf)(blcPsf, trcPsf);
    Matrix<Float> dirtySub = (*itsDirty)(blc,trc);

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
    os <<LogIO::NORMAL3 << "itsStrengthOptimum " << itsStrengthOptimum << LogIO::POST;

    // subtract the peak that we found from the dirty image
    // for wsclean, psf has the scale information, so there is no need of aspen * psf on RHS
    //dirtySub -= scaleFactor * psfSub;
    cout << "itsDirty(1181,1165)" << (*itsDirty)(1181,1665) << endl;
    cout << "model(1181,1165)" << model(1181,1665) << endl;
    dirtySub -= scaleFactor * itsPeakResidual * psfSub;


    // update peakres
    itsPrevPeakResidual = itsPeakResidual;
    maxVal=0;
    posmax = 0;
    
    if (!itsMask.null())
      findMaxAbsMask((*itsDirty), (*itsMask), maxVal, posmax);
    else
      findMaxAbs((*itsDirty), maxVal, posmax);

    itsPeakResidual = maxVal;
    itsStrengthOptimum = itsPeakResidual;
    itsPositionOptimum = posmax;

    os <<LogIO::NORMAL3 << "current peakres " << itsPeakResidual << LogIO::POST;
    cout << "after: current peakres " << maxVal << " at " << posmax << endl;

  }
  // End of iteration

   /*vector<Float> sumFluxByBins(itsBinSizeForSumFlux,0.0);
   vector<Float> rangeFluxByBins(itsBinSizeForSumFlux+1,0.0);

   getFluxByBins(vecItsOptimumScaleSize,vecItsStrengthOptimum,itsBinSizeForSumFlux,sumFluxByBins,rangeFluxByBins);



  os << " The number of bins for collecting the sum of Flux: " << itsBinSizeForSumFlux << endl;

  for (Int ii = 0; ii < itsBinSizeForSumFlux ; ii++)
  {
    os << " Bin " << ii << "(" << rangeFluxByBins[ii] * itsGain << " , " << rangeFluxByBins[ii+1] * itsGain << "). Sum of Flux : " << sumFluxByBins[ii] * itsGain << LogIO :: POST;
  }*/


  if(!converged)
    os << "Failed to reach stopping threshold" << LogIO::POST;

  return converged;
}


/*Bool AspMatrixCleaner::destroyAspScales()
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
}*/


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



// Make a single scale size image by Gaussian
void WSMatrixCleaner::makeScaleImage(Matrix<Float>& iscale, const Float& scaleSize, const Float& amp, const IPosition& center)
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


/*void AspMatrixCleaner::getLargestScaleSize(ImageInterface<Float>& psf)
{
  LogIO os( LogOrigin("AspMatrixCleaner","getLargestScaleSize",WHERE) );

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

}*/

/*void AspMatrixCleaner::setInitScales()
{
  LogIO os(LogOrigin("AspMatrixCleaner", "setInitScales()", WHERE));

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



/*void AspMatrixCleaner::setInitScaleXfrs(const Float width)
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
  	itsNInitScales = 5;
  	itsInitScaleSizes.resize(itsNInitScales, false);
  
    setInitScales();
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
}*/



// Set up the masks for the initial scales (i.e. 0, 1.5width, 5width and 10width)
Bool WSMatrixCleaner::setMask(const Array<Float> arrmask, const Float& maskThreshold)
{
  LogIO os(LogOrigin("WSMatrixCleaner", "setMask()", WHERE));

  if(!itsMask.null())
    itsMask=0;

  Matrix<Float> mask(arrmask);
  itsMask = new Matrix<Float>(mask.shape());
  itsMask->assign(mask);
  itsMaskThreshold = maskThreshold;
  noClean_p=(max(*itsMask) < itsMaskThreshold) ? true : false;

  if(itsMask.null() || noClean_p)
    return false;


  AlwaysAssert((itsMask->shape() == psfShape_p), AipsError);

 
    /*for (Int j=0 ; j < (itsMask->shape())(1); ++j)
    {
      for (Int k =0 ; k < (itsMask->shape())(0); ++k)
      {
        if(itsMaskThreshold > 0)
          (*itsMask)(k,j) =  (*itsMask)(k,j) > itsMaskThreshold ? 1.0 : 0.0;
      }
    }*/
 

  return true;
}

/*void AspMatrixCleaner::maxDirtyConvPsfAspen(float& strengthOptimum, int& optimumScale, IPosition& positionOptimum)
{
  LogIO os(LogOrigin("WSMatrixCleaner", "maxDirtyConvPsfAspen()", WHERE));

  // /* We still need the following to define a region. Using minMaxMasked itself is NOT sufficient and results in components outside of mask.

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
    os << LogIO::NORMAL3 << "Finding initial scales using the entire image" << LogIO::POST;  // * /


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
    cout << "posmin " << posmin << " posmax " << posmax << endl; * /

    IPosition gip;
    gip = IPosition(2, nx, ny);
    Block<casacore::Matrix<Float>> vecWork_p;
    vecWork_p.resize(itsNInitScales);

    for (int scale = 0; scale < itsNInitScales; ++scale)
    {
      // Find absolute maximum of each smoothed residual
      vecWork_p[scale].resize(gip);
      Matrix<Float> work = (vecWork_p[scale])(blcDirty,trcDirty);
      work = 0.0;
      work = work + (itsDirtyConvInitScales[scale])(blcDirty,trcDirty);

      maxima(scale) = 0;
      posMaximum[scale] = IPosition(itsDirty->shape().nelements(), 0);

      /* debug info
      Float maxVal=0;
      Float minVal=0;
      IPosition posmin(itsDirty->shape().nelements(), 0);
      IPosition posmax(itsDirty->shape().nelements(), 0);
      minMaxMasked(minVal, maxVal, posmin, posmax, itsDirtyConvInitScales[scale], itsInitScaleMasks[scale]);
      cout << "DirtyConvInitScale " << scale << ": min " << minVal << " max " << maxVal << endl;
      cout << "posmin " << posmin << " posmax " << posmax << endl; * /

      // Note, must find peak from the (blcDirty, trcDirty) subregion to ensure components are within mask
      if (!itsMask.null())
      {
        findMaxAbsMask(vecWork_p[scale], itsInitScaleMasks[scale],
          maxima(scale), posMaximum[scale]);
      }
      else
        findMaxAbs(vecWork_p[scale], maxima(scale), posMaximum[scale]);
    }

  //}//End parallel section

  // Find the peak from the smoothed residual 
      strengthOptimum = maxima(0);
      positionOptimum = posMaximum[0];

}
*/

// voigt fitting
void WSMatrixCleaner::makePsfAspen(const Matrix<Float>& psf)
{
  LogIO os(LogOrigin("WSMatrixCleaner", "makePsfAspen()", WHERE));

  // set psf
  itsPsf=new Matrix<Float>(psf.shape());
  itsPsf->assign(psf);

  itsScale.resize(psfShape_p);

  const Int nx = psfShape_p(0);
  const Int ny = psfShape_p(1);

  if (itsSwitchedToHogbom)
  {
    itsScale = 0;
    itsScale(Int(nx/2), Int(ny/2)) = 1.0;

    return;
  }
  // aspclean way just to test the framwork 
  //makeScaleImage(itsScale, itsPsfWidth, 1/*itsStrengthOptimum*/, IPosition(2, nx/2, ny/2));
  
  // read the psf aspen from an image file generated by 2D fit python script for now
  PagedImage<Float> psfaspen("psfaspen");
  cout << "read in psfaspen well" << endl;
  itsScale = psfaspen.get();
  cout << "psf aspen shape " << itsScale.shape() << endl;
  //debug
  Float maxval=0;
  IPosition posmax(psf.shape().nelements(), 0);
  findMaxAbs(itsScale, maxval, posmax);
  cout << "psfaspen itsScale max " << maxval << " at " << posmax << endl;

  Float volume0 = sum(itsScale);
  Float thres = 0.3;

  uint count = 0;
  // threshold the aspen
  for (Int j=0 ; j < ny; ++j)
  {
    for (Int k =0 ; k < nx; ++k)
    {
        itsScale(k,j) =  itsScale(k,j) > thres ? itsScale(k,j) : 0.0;
        
        if (itsScale(k,j) > thres)
          count += 1; 
    }
  }

  const float radius = 20; //13; //40;//33;
  if (sqrt(count/3.14) < radius)
  {
    itsScale = 0;
    itsScale(Int(nx/2), Int(ny/2)) = 1.0;
    cout << "switched to hogbom, radius is " << sqrt(count/3.14) << endl;
    itsSwitchedToHogbom = true;
  }
  else
  {
    // normalize the peak of the psf aspen to 1 
    // devide it by area of aspen so the unit of model is Jy/pixel  
    ////itsScale /= maxval; // with this only model is too high
    Float volume = sum(itsScale);
    itsScale /= volume;

    findMaxAbs(itsScale, maxval, posmax);
    cout << "normalized psfaspen itsScale max " << maxval << " at " << posmax << endl;  
    cout << "aspen keeps " << volume/volume0 << " of the flux" << endl;
  }

  // 2-step fitting approach. Moffat2d fit and then Gaussian2D fit
  // 1. Moffat2D fit

  // 2. Gaussian2D fit
  /*Vector<Float> gparam2d(3);

  try
  {
      StokesImageUtil::FitGaussian2DParamPSF(psf, gparam2d);
  }
  catch(AipsError &x)
  {
    os << "Error in fitting a Gaussian to the PSF : " << x.getMesg() << LogIO::POST;
    throw( AipsError("Error in fitting a Gaussian to the PSF" + x.getMesg()) );
  }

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
  os << "xpixels " << xpixels << " ypixels " << ypixels << LogIO::POST;*/
   // construct the function to be fitted
  /*Gaussian2D<AutoDiff<Float> > gauss2d_auto;
  Vector<AutoDiff<Float> > V(2);
  V(0) = AutoDiff<Float>(nx/2, 6, Gaussian2D<AutoDiff<Float> >::XCENTER);
  V(1) = AutoDiff<Float>(ny/2, 6, Gaussian2D<AutoDiff<Float> >::YCENTER);
  gauss2d_auto.setHeight(AutoDiff<Float>
                         (1.0, 6, Gaussian2D<AutoDiff<Float> >::HEIGHT));
  gauss2d_auto.setCenter(V);
  gauss2d_auto[Gaussian2D<AutoDiff<Float> >::YWIDTH] =
    AutoDiff<Float>(itsPsfWidth, 6, Gaussian2D<AutoDiff<Float> >::YWIDTH);
  
  gauss2d_auto.mask(4) = False; //ratio
  gauss2d_auto.mask(5) = False; //PA

  Gaussian2D<AutoDiff<Float> > gauss2d2 = gauss2d_auto;

  NonLinearFitLM<Float> afitter;

  // Set the function
  afitter.setFunction(gauss2d2);

  afitter.setMaxIter(100);
  afitter.setCriteria(0.0001);

  // perform fit
  Vector<Float> solution;
  solution.resize(0);
  solution = afitter.fit(z, y, 1);

  // compute new chi-square for the solution
  newChiSquare = afitter.chiSquare();

  if (afitter.converged()) {
    cout << endl;
    cout << "*** Test Four: fit a circular 2D gaussian "
      "function to circular data ***" << endl;
    cout << "Converged after " <<
      afitter.currentIteration() << " iterations" << endl;
    cout << "Expected values for fitted parameters " <<
      gauss2d1.parameters().getParameters() << endl;
    cout << "Initial guess for fitted parameters " <<
      parameters << endl;
    cout << "chi-square after convergence " <<  newChiSquare << endl;
    cout << "Converge criteria " << afitter.getCriteria() << endl;
    cout << "Test four succeeded" << endl;
  } else {
    cout << "Did not converge after " << afitter.currentIteration();
    cout << " interations." << endl;
    cout << "failed" << endl;
  }*/



  //
  // todo: construct the aspen using Gaussian2D from the fitted param above


  // wsclean actually does not need this
  itsScaleXfr.resize();
  fft.fft0(itsScaleXfr, itsScale);

  //for wsclean debugging
  /*itsScale=0.0;
  
  Double refi=nx/2;
  Double refj=ny/2;
  
  itsScale(Int(refi), Int(refj)) = 1.0;
  maxval=0;
  findMaxAbs(itsScale, maxval, posmax);
  cout << "debug: psfaspen itsScale max " << maxval << " at " << posmax << endl;*/
  
}





/*void AspMatrixCleaner::getFluxByBins(const vector<Float>& scaleSizes,const vector<Float>& optimum, Int binSize, vector<Float>&  sumFluxByBins,vector<Float>& rangeFluxByBins) {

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


}*/

/* Save a matrix to disk */
Int WSMatrixCleaner::writeMatrixToDisk(String imagename, Matrix<Float>& themat)
{
  TabularCoordinate tab1(0, 1.0, 0, String("deg"), String("axis1"));
  TabularCoordinate tab2(0, 1.0, 0, String("deg"), String("axis2"));
  CoordinateSystem csys;
  csys.addCoordinate(tab1);
  csys.addCoordinate(tab2);
  PagedImage<Float> limage(themat.shape(), csys, imagename);
  limage.put(themat);
  //return value does not seemed to be used so will make compiler happy
  return 1;
}



} //# NAMESPACE CASA - END
