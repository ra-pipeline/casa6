//# SDAlgorithmAAspClean.cc: casacore-FREE ASP deconvolver driver implementation.
//# Drives the casacore-free AspMatrixCleaner engine on STL/mdspan arrays.
//# No casacore, no SDAlgorithmBase, no SIImageStore. See header.

#include <synthesis/ImagerObjects/SDAlgorithmAAspClean.h>

namespace casa { //# NAMESPACE CASA - BEGIN

SDAlgorithmAAspClean::SDAlgorithmAAspClean(float fusedThreshold, bool isSingle,
                                           int largestScale, int stopPointMode)
    : itsStopPointMode(stopPointMode),
      itsFusedThreshold(fusedThreshold),
      itsUserLargestScale(largestScale),
      itsMCsetup(true),
      itsPrevPsfWidth(0.0f),
      itsIsSingle(isSingle) {}

SDAlgorithmAAspClean::~SDAlgorithmAAspClean() {}

void SDAlgorithmAAspClean::initializeDeconvolver(const FArray& residual,
                                                 const FArray& psf,
                                                 const FArray& mask,
                                                 float psfGaussianWidth) {
  // One-time (or per-channel) expensive setup.
  if (itsMCsetup) {
    itsCleaner.setPsf(psf);
    itsCleaner.setPsfGaussianWidth(psfGaussianWidth);
    itsCleaner.setUserLargestScale(itsUserLargestScale);

    if (itsPrevPsfWidth != psfGaussianWidth) {
      itsPrevPsfWidth = psfGaussianWidth;
      itsCleaner.setInitScaleXfrs(psfGaussianWidth);
    }

    itsCleaner.stopPointMode(itsStopPointMode);
    itsCleaner.ignoreCenterBox(true);  // clean the full image
    if (itsIsSingle) itsMCsetup = false;
    itsCleaner.setFusedThreshold(itsFusedThreshold);
  }

  // Repeated at each minor-cycle start.
  itsCleaner.setInitScaleMasks(mask);
  itsCleaner.setaspcontrol(0, 0, 0.0, 0.0);  // must precede the rest
  itsCleaner.setDirty(residual);
  itsScaleSizes.clear();
  itsScaleSizes = itsCleaner.getActiveSetAspen();
  itsScaleSizes.push_back(0.0f);  // the 0 scale
  itsCleaner.defineAspScales(itsScaleSizes);
}

int SDAlgorithmAAspClean::takeOneStep(float loopgain, int cycleNiter,
                                      float cycleThreshold, FArray& model,
                                      float& peakresidual, float& modelflux,
                                      int& iterdone) {
  itsCleaner.setaspcontrol(cycleNiter, loopgain, double(cycleThreshold), 0.0);
  itsCleaner.startingIteration(0);
  const int retval = itsCleaner.aspclean(model);
  iterdone = itsCleaner.numberIterations();

  itsResidual = itsCleaner.getterResidual();
  peakresidual = itsCleaner.getterPeakResidual();
  modelflux = asp::sum(model);
  return retval;
}

} //# NAMESPACE CASA - END
