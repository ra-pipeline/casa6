//# SDAlgorithmAAspCleanCASA.h: CASA-imager integration for the ASP deconvolver.
//#
//# This is the casacore/SDAlgorithmBase glue that stays in casa6 (it is NOT
//# moved to astroviper). It pulls per-plane Float images from the casacore
//# SIImageStore, fits the PSF Gaussian width, converts casacore Array<Float>
//# <-> asp::Array2D<float>, and delegates all deconvolution to the casacore-free
//# SDAlgorithmAAspClean driver. Registered as deconvolver "asp".
//#
//# The casacore-free driver is held by pointer behind a forward declaration so
//# that this header (and everything that includes it, e.g. SynthesisDeconvolver)
//# does NOT pull in std::mdspan / the C++23 ASP headers. The C++23 surface stays
//# confined to the three ASP .cc files.

#ifndef SYNTHESIS_SDALGORITHMAASPCLEANCASA_H
#define SYNTHESIS_SDALGORITHMAASPCLEANCASA_H

#include <casacore/casa/Arrays/Array.h>
#include <casacore/images/Images/ImageInterface.h>

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>

#include <memory>

namespace casa { //# NAMESPACE CASA - BEGIN

class SDAlgorithmAAspClean;  //# casacore-free driver (full def only in the .cc)

class SDAlgorithmAAspCleanCASA : public SDAlgorithmBase
{
public:
  SDAlgorithmAAspCleanCASA(casacore::Float fusedThreshold = 0.0, bool isSingle = true,
                           casacore::Int largestScale = -1, casacore::Int stoppointmode = -1);
  virtual ~SDAlgorithmAAspCleanCASA();

protected:
  virtual void takeOneStep(casacore::Float loopgain, casacore::Int cycleNiter,
                           casacore::Float cycleThreshold, casacore::Float& peakresidual,
                           casacore::Float& modelflux, casacore::Int& iterdone);
  virtual void initializeDeconvolver();
  virtual void finalizeDeconvolver();

  // casacore PSF Gaussian fit -> width in pixels (image/coordinate code).
  float getPsfGaussianWidth(casacore::ImageInterface<casacore::Float>& psf);

  casacore::Array<casacore::Float> itsMatPsf, itsMatResidual, itsMatModel, itsMatMask;

  // The casacore-free deconvolver this adapter drives (pimpl-style).
  std::unique_ptr<SDAlgorithmAAspClean> itsDriver;
};

} //# NAMESPACE CASA - END

#endif
