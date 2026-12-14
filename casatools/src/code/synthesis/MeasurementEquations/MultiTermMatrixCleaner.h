//# MultiTermMatrixCleaner.h: Minor Cycle for MSMFS deconvolution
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
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id: MultiTermMatrixCleaner Urvashi R.V.  2010-12-04 <rurvashi@aoc.nrao.edu$

#ifndef SYNTHESIS_MULTITERMLATTICECLEANER_H
#define SYNTHESIS_MULTITERMLATTICECLEANER_H

#include <string>

#include <casacore/scimath/Mathematics/FFTServer.h>
#include <synthesis/MeasurementEquations/MatrixCleaner.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class MultiTermMatrixCleaner : public MatrixCleaner
{
public:
  // Create a cleaner 
  MultiTermMatrixCleaner();

  // The copy constructor uses reference semantics
  //  MultiTermMatrixCleaner(const MultiTermMatrixCleaner & other);

  // The assignment operator also uses reference semantics
  //  MultiTermMatrixCleaner & operator=(const MultiTermMatrixCleaner & other); 

  // The destructor resizes arrays to empty before destruction.
  ~MultiTermMatrixCleaner();

  // casacore::Input : number of Taylor terms
  //         Reshapes PtrBlocks to hold the correct number of PSFs and Residual images
  bool setntaylorterms(const int & nterms);
  
  // casacore::Input : scales
  bool setscales(const casacore::Vector<float> & scales);

  // Initialize all the memory being used.
  bool initialise(int nx,int ny);

  // Calculate Hessian elements and check for invertibility
  // Does not have to be called externally, but can be. Either way, it executes only once.
  int computeHessianPeak();

  // casacore::Input : psfs and dirty images
  bool setpsf(int order, casacore::Matrix<float> & psf);
  
  // casacore::Input : psfs and dirty images
  bool setresidual(int order, casacore::Matrix<float> & dirty);
 
  // casacore::Input : model images
  bool setmodel(int order, casacore::Matrix<float> & model);

  // casacore::Input : mask
  bool setmask(casacore::Matrix<float> & mask);
 
  // Run the minor cycle
  int mtclean(int maxniter, float stopfraction, float inputgain, float userthreshold);

  // Output : Model images
  bool getmodel(int order, casacore::Matrix<float> & model);
  
  // Output : psfs and dirty images
  bool getresidual(int order, casacore::Matrix<float> & residual);
  
  // Compute principal solution - in-place on the residual images in vecDirty. 
  bool computeprincipalsolution();
 
  // Output : Hessian matrix
  bool getinvhessian(casacore::Matrix<double> & invhessian);

  // Output : Peak residual computed from matR_p (residual convolved with PSF).
  float getpeakresidual(){return rmaxval_p;}


private:
  casacore::LogIO os;

  using MatrixCleaner::itsCleanType;
  using MatrixCleaner::itsMaxNiter;
  using MatrixCleaner::itsGain;
  using MatrixCleaner::itsThreshold;
  using MatrixCleaner::itsMask;
  using MatrixCleaner::itsPositionPeakPsf;
  //  using MatrixCleaner::itsScaleMasks;
  //  using MatrixCleaner::itsScaleXfrs;
  //  using MatrixCleaner::itsNscales;
  //  using MatrixCleaner::itsScalesValid;
  using MatrixCleaner::itsMaskThreshold;

  using MatrixCleaner::findMaxAbs;
  using MatrixCleaner::findMaxAbsMask;
  using MatrixCleaner::findMaxAbsBox;
  using MatrixCleaner::findMaxAbsMaskBox;
  using MatrixCleaner::addScaledBox;
  using MatrixCleaner::linearCombination;
  //  using MatrixCleaner::addTo;
  using MatrixCleaner::makeBoxesSameSize;
  using MatrixCleaner::validatePsf;
  //using MatrixCleaner::makeScaleMasks;

  int ntaylor_p; // Number of terms in the Taylor expansion to use.
  int psfntaylor_p; // Number of terms in the Taylor expansion for PSF.
  int nscales_p; // Number of scales to use for the multiscale part.
  int nx_p;
  int ny_p;
  int totalIters_p; // Total number of minor-cycle iterations
  float globalmaxval_p;
  int maxscaleindex_p;
  casacore::IPosition globalmaxpos_p;
  int itercount_p; // Number of minor cycle iterations
  int maxniter_p;
  float stopfraction_p;
  float inputgain_p;
  float userthreshold_p;
  float prev_max_p;
  float min_max_p;
  float rmaxval_p;

  casacore::IPosition psfsupport_p;
  casacore::IPosition psfpeak_p;
  casacore::IPosition blc_p, trc_p, blcPsf_p, trcPsf_p;

  casacore::Vector<float> scaleSizes_p; // casacore::Vector of scale sizes in pixels.
  casacore::Vector<float> scaleBias_p; // casacore::Vector of scale biases !!
  casacore::Vector<float> totalScaleFlux_p; // casacore::Vector of total scale fluxes.
  casacore::Vector<float> totalTaylorFlux_p; // casacore::Vector of total flux in each taylor term.
  casacore::Vector<float> maxScaleVal_p; // casacore::Vector for peaks at each scale size
  casacore::Vector<casacore::IPosition> maxScalePos_p; // casacore::Vector of peak positions at each scale size.

  casacore::IPosition gip;
  //casacore::Int nx,ny;
  bool /*donePSF_p,*/ donePSP_p, doneCONV_p;
 
  casacore::Matrix<casacore::Complex> dirtyFT_p;
  casacore::Block<casacore::Matrix<float> > vecScaleMasks_p;
  
  casacore::Matrix<casacore::Complex> cWork_p;
  casacore::Block<casacore::Matrix<float> > vecWork_p;
  
  // h(s) [nx,ny,nscales]
  casacore::Block<casacore::Matrix<float> > vecScales_p; 
  casacore::Block<casacore::Matrix<casacore::Complex> > vecScalesFT_p; 
  
  // B_k  [nx,ny,ntaylor]
  // casacore::Block<casacore::Matrix<casacore::Float> > vecPsf_p; 
  casacore::Block<casacore::Matrix<casacore::Complex> > vecPsfFT_p; 
  
  // I_D : Residual/Dirty Images [nx,ny,ntaylor]
  casacore::Block<casacore::Matrix<float> > vecDirty_p; 
 
  // I_M : Model Images [nx,ny,ntaylor]
  casacore::Block<casacore::Matrix<float> > vecModel_p; 

  // Previous I_M : Model images at the start of mtclean(). Used for residual calculations. 
  casacore::Block<casacore::Matrix<float> > vecInitialModel_p; 

  //  casacore::Block <casacore::Matrix<casacore::Float> > vecScaleModel_p;
 
  // A_{smn} = B_{sm} * B{sn} [nx,ny,ntaylor,ntaylor,nscales,nscales]
  // A_{s1s2mn} = B_{s1m} * B{s2n} [nx,ny,ntaylor,ntaylor,nscales,nscales]
  casacore::Block<casacore::Matrix<float> > cubeA_p; 

  // R_{sk} = I_D * B_{sk} [nx,ny,ntaylor,nscales]
  casacore::Block<casacore::Matrix<float> > matR_p; 
  
  // a_{sk} = Solution vectors. [nx,ny,ntaylor,nscales]
  casacore::Block<casacore::Matrix<float> > matCoeffs_p; 

  // casacore::Memory to be allocated per Matrix
  double memoryMB_p;
  
  // Solve [A][Coeffs] = [I_D * B]
  // Shape of A : [ntaylor,ntaylor]
  casacore::Block<casacore::Matrix<double> > matA_p;    // 2D matrix to be inverted.
  casacore::Block<casacore::Matrix<double> > invMatA_p; // Inverse of matA_p;

  // FFTserver
  casacore::FFTServer<float,casacore::Complex> fftcomplex;

  // Initial setup functions  
  int verifyScaleSizes();
  int allocateMemory();
  int setupScaleFunctions();

  // Setup per major cycle
  int setupUserMask();
  int computeFluxLimit(float &fluxlimit, float threshold);
  int computeRHS();

  // Solver functions : minor-cycle iterations. Need to be efficient.
  int solveMatrixEqn(int ntaylor,int scale, casacore::IPosition blc, casacore::IPosition trc);
  int chooseComponent(int ntaylor,int scale, int criterion, casacore::IPosition blc, casacore::IPosition trc);
  int updateModelAndRHS(float loopgain);
  int updateRHS(int ntaylor, int scale, float loopgain,casacore::Vector<float> coeffs, casacore::IPosition blc, casacore::IPosition trc, casacore::IPosition blcPsf, casacore::IPosition trcPsf);
  int checkConvergence(int updatetype, float &fluxlimit, float &loopgain); 
  bool buildImagePatches();

  // Helper functions
  int writeMatrixToDisk(std::string imagename, casacore::Matrix<float> &themat);
  int IND2(int taylor,int scale);
  int IND4(int taylor1, int taylor2, int scale1, int scale2);
  
  bool adbg;
};

} //# NAMESPACE CASA - END

#endif

