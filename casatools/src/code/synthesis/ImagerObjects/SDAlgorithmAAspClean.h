//# SDAlgorithmAAspClean.h: casacore-FREE Adaptive Scale Pixel deconvolver driver.
//#
//# This is the ASP deconvolver as it will be lifted into astroviper (which has
//# NO casacore) and bound with pybind11. It depends ONLY on the casacore-free
//# ASP engine (AspMatrixCleaner) and the STL/mdspan helper layer. It knows
//# nothing about casacore Images or the CASA imager framework.
//#
//# The CASA-side integration (SDAlgorithmBase subclass, casacore Image get/put,
//# PSF Gaussian fit) lives separately in SDAlgorithmAAspCleanCASA.{h,cc}, which
//# is NOT part of this file's dependency closure and is not moved to astroviper.

#ifndef SYNTHESIS_SDALGORITHMAASPCLEAN_H
#define SYNTHESIS_SDALGORITHMAASPCLEAN_H

#include <synthesis/MeasurementEquations/AspArray.h>
#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>

#include <vector>

namespace casa { //# NAMESPACE CASA - BEGIN

class SDAlgorithmAAspClean
{
public:
  using FArray = asp::Array2D<float>;

  SDAlgorithmAAspClean(float fusedThreshold = 0.0f, bool isSingle = true,
                       int largestScale = -1, int stopPointMode = -1);
  ~SDAlgorithmAAspClean();

  // Per-minor-cycle-start setup. The caller supplies the 2D image planes
  // (already extracted) and the PSF Gaussian width in pixels (computed outside,
  // since fitting it needs image metadata that does not belong in the algorithm).
  void initializeDeconvolver(const FArray& residual, const FArray& psf,
                             const FArray& mask, float psfGaussianWidth);

  // Run one set of minor-cycle iterations. Updates `model` in place. Returns the
  // cleaner status code (1 converged, 0 normal, -1/-2/-3 stop reasons) and sets
  // peakresidual, modelflux, iterdone.
  int takeOneStep(float loopgain, int cycleNiter, float cycleThreshold,
                  FArray& model, float& peakresidual, float& modelflux,
                  int& iterdone);

  // The updated residual after the last takeOneStep (caller writes it back).
  const FArray& getResidual() const { return itsResidual; }

private:
  AspMatrixCleaner itsCleaner;
  std::vector<float> itsScaleSizes;
  int   itsStopPointMode;
  float itsFusedThreshold;
  int   itsUserLargestScale;
  bool  itsMCsetup;
  float itsPrevPsfWidth;
  bool  itsIsSingle;
  FArray itsResidual;
};

} //# NAMESPACE CASA - END

#endif
