//# AspMatrixCleaner.h: Minor Cycle for Asp deconvolution
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//#
//# $Id: AspMatrixCleaner.h Genie H. 2020-04-06 <mhsieh@nrao.edu $

#ifndef SYNTHESIS_ASPMATRIXCLEANER_H
#define SYNTHESIS_ASPMATRIXCLEANER_H

//# Includes
#include <scimath/Mathematics/FFTServer.h>
#include <synthesis/MeasurementEquations/MatrixCleaner.h>
#include <deque>

namespace casa { //# NAMESPACE CASA - BEGIN

class AspMatrixCleaner : public MatrixCleaner
{
public:
  // Create a cleaner : default constructor
  AspMatrixCleaner();

  // The destructor does nothing special.
  ~AspMatrixCleaner();

  casacore::Bool setaspcontrol(const casacore::Int niter,
      const casacore::Float gain, const casacore::Quantity& aThreshold,
      const casacore::Quantity& fThreshold);


  // Clean an image.
  //return value gives you a hint of what's happening
  //  1 = converged
  //  0 = not converged but behaving normally
  // -2 = not converged and either large scale hit negative or diverging
  casacore::Int aspclean(casacore::Matrix<casacore::Float> & model, casacore::Bool doPlotProgress=false);

  // helper functions for ASP
  float getPsfGaussianWidth(casacore::ImageInterface<casacore::Float>& psf);

  // Make an image of the specified scale by Gaussian
  void makeInitScaleImage(casacore::Matrix<casacore::Float>& iscale, const casacore::Float& scaleSize);
  void makeScaleImage(casacore::Matrix<casacore::Float>& iscale, const casacore::Float& scaleSize/*, const casacore::Float& amp*/, const casacore::IPosition& center);

  void setInitScaleXfrs(const casacore::Float width);

  // calculate the convolutions of the psf with the initial scales
  void setInitScalePsfs();

  casacore::Bool setInitScaleMasks(const casacore::Array<casacore::Float> arrmask, const casacore::Float& maskThreshold = 0.9);

  void maxDirtyConvInitScales(float& strengthOptimum, int& optimumScale, casacore::IPosition& positionOptimum);

  // returns the active-set aspen for cleaning
  std::vector<casacore::Float> getActiveSetAspen();

  // Juat define the active-set aspen scales
  void defineAspScales(std::vector<casacore::Float>& scaleSizes);

  void switchedToHogbom();
  void setOrigDirty(const casacore::Matrix<casacore::Float>& dirty);
  void setFusedThreshold(const casacore::Float fusedThreshold = 0.0) { itsFusedThreshold = fusedThreshold; }

  // setter/getter
  float getterPsfWidth() { return itsPsfWidth; }
  bool getterSwitchedHogbom() { return itsSwitchedToHogbom; }
  // casacore::Matrix<casacore::Float>  getterResidual() { return (*itsDirty); }
  float getterPeakResidual() { return itsPeakResidual; }

  // mtasp
  casacore::Int mtaspclean();
  casacore::Int allocateMemory(casacore::Int nx,casacore::Int ny);
  casacore::Bool setNTaylorTerms(const int & nterms);
  bool setMTPsf(int order, casacore::Matrix<casacore::Float> & psf);
  casacore::Bool getResidual(int order, casacore::Matrix<casacore::Float> & residual);
  casacore::Bool setResidual(int order, casacore::Matrix<casacore::Float> & dirty);
  casacore::Bool setModel(int order, casacore::Matrix<casacore::Float> & model);
  casacore::Bool getModel(int order, casacore::Matrix<casacore::Float> & model);
  // Calculate Hessian elements and check for invertibility
  casacore::Int computeHessianPeak(casacore::Bool compPrinSol, casacore::Bool usePatch, casacore::IPosition blcPsf, casacore::IPosition trcPsf);
  casacore::Bool computePrincipalSolution();
  void makeMTScaleImage(casacore::Matrix<casacore::Float>& iscale, const casacore::Float& scaleSize);


//protected:
private:

  using MatrixCleaner::findMaxAbs;
  using MatrixCleaner::findMaxAbsMask;
  using MatrixCleaner::itsGain;
  using MatrixCleaner::itsMaxNiter;
  using MatrixCleaner::itsThreshold;
  using MatrixCleaner::itsMask;
  using MatrixCleaner::itsScalesValid;
  using MatrixCleaner::itsNscales;
  using MatrixCleaner::itsMaskThreshold;
  using MatrixCleaner::itsDirty;
  using MatrixCleaner::itsXfr;
  using MatrixCleaner::itsScaleSizes;
  casacore::Block<casacore::Matrix<casacore::Float> > itsInitScales;
  casacore::Block<casacore::Matrix<casacore::Complex> > itsInitScaleXfrs;
  casacore::Block<casacore::Matrix<casacore::Float> > itsDirtyConvInitScales;
  casacore::Block<casacore::Matrix<casacore::Float> > itsInitScaleMasks;
  casacore::Block<casacore::Matrix<casacore::Float> > itsPsfConvInitScales;

  using MatrixCleaner::itsIteration;
  using MatrixCleaner::itsStartingIter;
  using MatrixCleaner::itsFracThreshold;
  using MatrixCleaner::itsMaximumResidual;
  using MatrixCleaner::itsStrengthOptimum;
  using MatrixCleaner::itsTotalFlux;
  using MatrixCleaner::index;

  using MatrixCleaner::destroyScales;
  casacore::Bool destroyAspScales();
  casacore::Bool destroyInitScales();
  using MatrixCleaner::destroyMasks;
  casacore::Bool destroyInitMasks();

  using MatrixCleaner::itsIgnoreCenterBox;
  using MatrixCleaner::itsStopAtLargeScaleNegative;
  using MatrixCleaner::itsStopPointMode;
  using MatrixCleaner::itsDidStopPointMode;
  using MatrixCleaner::psfShape_p;
  using MatrixCleaner::noClean_p;

  // FFTServer
  casacore::FFTServer<casacore::Float,casacore::Complex> fft;

  // set to 0, 1*, 2*, 4*, and 8* width for initial scales in Asp
  std::vector<casacore::Float> itsInitScaleSizes;
  //std::vector<casacore::Float> itsAspScaleSizes; // No longer needed. permanent list for making model image
  //std::vector<casacore::Float> itsAspAmplitude;
  //std::vector<casacore::IPosition> itsAspCenter;
  casacore::Int itsNInitScales;
  std::deque<int> itsNumIterNoGoodAspen;
  float itsPsfWidth;
  bool itsUseZhang;
  bool itsSwitchedToHogbom;
  unsigned int itsNumHogbomIter;
  unsigned int itsNthHogbom;
  std::vector<casacore::Float> itsGoodAspActiveSet; // avtice-set of aspens (updated)
  std::vector<casacore::Float> itsGoodAspAmplitude; // amplitude of avtice-set of aspens (updated)
  std::vector<casacore::IPosition> itsGoodAspCenter; // center of aspens in active-set
  //std::vector<casacore::Float> itsPrevAspActiveSet; // No longer needed. avtice-set of aspens (before bfgs)
  //std::vector<casacore::Float> itsPrevAspAmplitude; // No longer needed. amplitude of avtice-set of aspens (before bfgs)
  casacore::Int itsOptimumScale;
  casacore::IPosition itsPositionOptimum;
  casacore::Float itsOptimumScaleSize;
  double itsUsedMemoryMB;
  float itsPeakResidual;
  casacore::CountedPtr<casacore::Matrix<casacore::Float> > itsOrigDirty;

  const casacore::Int itsDefaultNorm = 1;
  casacore::Int itsNormMethod;
  casacore::Float itsFusedThreshold;

  // for multi-term
  casacore::IPosition gip;
  casacore::Int nx_p;
  casacore::Int ny_p;
  casacore::Int ntaylor_p; // Number of terms in the Taylor expansion to use.
  casacore::Int psfntaylor_p; // Number of terms in the Taylor expansion for PSF.
  casacore::IPosition psfsupport_p;
  casacore::IPosition psfpeak_p;
  casacore::Int nscales_p; // Number of scales. It's always 2 for asp-clean (i.e. 0 scale and the opt scale)
  casacore::Vector<casacore::Float> totalTaylorFlux_p; // casacore::Vector of total flux in each taylor term.
  casacore::Matrix<casacore::Complex> cWork_p; // Temporary work-holder
  casacore::Block<casacore::Matrix<casacore::Float> > vecWork_p; // Temporary work-holder
  casacore::Matrix<casacore::Complex> dirtyFT_p;

  // h(s) [nx,ny,nscales]
  casacore::Block<casacore::Matrix<casacore::Float> > vecScales_p;
  casacore::Block<casacore::Matrix<casacore::Complex> > vecScalesFT_p;

  casacore::Block<casacore::Matrix<casacore::Complex> > vecPsfFT_p;
  // I_D : Residual/Dirty Images [nx,ny,ntaylor]
  casacore::Block<casacore::Matrix<casacore::Float> > vecDirty_p;
  // I_M : Model Images [nx,ny,ntaylor]
  casacore::Block<casacore::Matrix<casacore::Float> > vecModel_p;
  // A_{smn} = B_{sm} * B{sn} [nx,ny,ntaylor,ntaylor]
  casacore::Block<casacore::Matrix<casacore::Float> > cubeA_p;
  // R_{sk} = I_D * B_{sk} [nx,ny,ntaylor]
  casacore::Block<casacore::Matrix<casacore::Float> > matR_p;
  // a_{sk} = Solution vectors. [nx,ny,ntaylor]
  casacore::Block<casacore::Matrix<casacore::Float> > matCoeffs_p;
  // Solve [A][Coeffs] = [I_D * B]
  // Shape of A : [ntaylor,ntaylor]
  casacore::Block<casacore::Matrix<casacore::Double>> matA_p;    // 2D matrix to be inverted.
  casacore::Block<casacore::Matrix<casacore::Double>> invMatA_p; // Inverse of matA_p;

  casacore::Int setSupport(const casacore::Float scaleSize, const casacore::Int& nx, const casacore::Int& ny,
        const casacore::Float psfBeam=4.0, const casacore::Float nBeams=20.0);

  casacore::Int solveMatrixEqn(casacore::Int ntaylor, casacore::Int scale, casacore::IPosition blc, casacore::IPosition trc);
  casacore::Int computeRHS(); // residuals * opt scale
  void checkConvergence(casacore::Int &converged);
  void checkMTConvergence(casacore::Int &converged, casacore::Float tmpMaximumResidual);
  casacore::Int updateModelAndRHS(casacore::Float loopgain, casacore::IPosition blc, casacore::IPosition trc, casacore::IPosition blcPsf, casacore::IPosition trcPsf);
  casacore::Int updateRHS(casacore::Int ntaylor, casacore::Int scale, casacore::Float loopgain, casacore::Vector<casacore::Float> coeffs, casacore::IPosition blc, casacore::IPosition trc, casacore::IPosition blcPsf, casacore::IPosition trcPsf);
  casacore::Bool buildImagePatches();
  casacore::Float getOptStrength();
  void updatePeakResidual();

  casacore::Int IND2(casacore::Int taylor,casacore::Int scale);
  casacore::Int IND4(casacore::Int taylor1, casacore::Int taylor2, casacore::Int scale1, casacore::Int scale2);
};

} //# NAMESPACE CASA - END

#endif
