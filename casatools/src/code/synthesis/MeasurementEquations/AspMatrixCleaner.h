//# AspMatrixCleaner.h: Minor Cycle for Asp deconvolution — STL-only port.
//#
//# Casacore-free rewrite, swapped into the tree (originals backed up under
//# asp-migration/orig/; SynthesisDeconvolver now builds the CASA adapter
//# SDAlgorithmAAspCleanCASA). Builds on the validated
//# helpers AspArray.h / AspFFT.h / AspScales.h.
//#
//# Design notes:
//#  - No casacore, no MatrixCleaner inheritance. The ~22 base members and the
//#    handful of base methods AspMatrixCleaner actually used (setPsf, setDirty,
//#    findMaxAbs, findMaxAbsMask, index, threshold, destroyScales/Masks, the
//#    control setters) are ABSORBED here as STL.
//#  - All images are asp::Array2D<float> (row-major (ny,nx)); transfer
//#    functions are asp::Array2D<std::complex<float>> half-complex (ny, nx/2+1).
//#  - casacore::Quantity thresholds collapse to plain doubles: itsThreshold in
//#    Jy, itsFracThreshold as a fraction (the driver passed "%" Quantities).
//#  - getPsfGaussianWidth / getLargestScaleSize were SDAlgorithmBase-boundary
//#    code (ImageInterface/CoordinateSystem); they move to the driver, which
//#    injects scalars via setPsfGaussianWidth()/setUserLargestScale(). This also
//#    serves the future pybind11 binding (pure array-in/array-out interface).

#ifndef SYNTHESIS_ASPMATRIXCLEANER_H
#define SYNTHESIS_ASPMATRIXCLEANER_H

#include <synthesis/MeasurementEquations/AspArray.h>
#include <synthesis/MeasurementEquations/AspFFT.h>
#include <synthesis/MeasurementEquations/AspScales.h>

#include <complex>
#include <cstddef>
#include <deque>
#include <memory>
#include <vector>

namespace casa { //# NAMESPACE CASA - BEGIN

class AspMatrixCleaner
{
public:
  using FArray = asp::Array2D<float>;
  using CArray = asp::Array2D<std::complex<float>>;

  AspMatrixCleaner();
  ~AspMatrixCleaner();

  // Control. aThreshold in Jy, fThreshold as a fraction (0..1) of the peak.
  bool setaspcontrol(int niter, float gain, double aThreshold, double fThreshold);

  // Clean an image. Return code: 1 converged, 0 normal, -1/-2/-3 stop reasons.
  int aspclean(FArray& model);

  // --- PSF / dirty / mask setup (absorbed from MatrixCleaner, STL) ----------
  void setPsf(const FArray& psf);          // builds itsXfr, psfShape, peak loc
  void setDirty(const FArray& dirty);
  bool setInitScaleMasks(const FArray& mask, float maskThreshold = 0.99f);

  // --- ASP scale machinery --------------------------------------------------
  void setInitScales();
  void setInitScaleXfrs(float width);
  void setInitScalePsfs();
  void makeInitScaleImage(FArray& iscale, float scaleSize);
  void makeScaleImage(FArray& iscale, float scaleSize, float amp, asp::Pos2 center);
  void maxDirtyConvInitScales(float& strengthOptimum, int& optimumScale,
                              asp::Pos2& positionOptimum);
  std::vector<float> getActiveSetAspen();
  void defineAspScales(std::vector<float>& scaleSizes);

  void switchedToHogbom(bool runlong = false);
  void setOrigDirty(const FArray& dirty);
  void setFusedThreshold(float fusedThreshold = 0.0f) { itsFusedThreshold = fusedThreshold; }
  void setUserLargestScale(int largestScale = -1) { itsUserLargestScale = float(largestScale); }

  // psf width: computed by the (casacore) driver from the PSF image and injected
  // here, replacing the old getPsfGaussianWidth(ImageInterface&).
  void setPsfGaussianWidth(float width) { itsPsfWidth = width; }
  // optional explicit largest init scale (replaces getLargestScaleSize(image)).
  void setLargestInitScale(float scalePixels) { itsLargestInitScale = scalePixels; }

  // --- getters --------------------------------------------------------------
  float getterPsfWidth() const { return itsPsfWidth; }
  bool  getterSwitchedHogbom() const { return itsSwitchedToHogbom; }
  FArray getterResidual() const { return *itsDirty; }
  float getterPeakResidual() const { return itsPeakResidual; }

  void setBinSizeForSumFlux(int binSize = 4) { itsBinSizeForSumFlux = binSize; }
  void getFluxByBins(const std::vector<float>& scaleSizes,
                     const std::vector<float>& optimum, int binSize,
                     std::vector<float>& sumFluxByBins,
                     std::vector<float>& rangeFluxByBins);

  // --- control setters absorbed from MatrixCleaner --------------------------
  void stopPointMode(int nStopPointMode) { itsStopPointMode = nStopPointMode; }
  void ignoreCenterBox(bool huh) { itsIgnoreCenterBox = huh; }
  void startingIteration(int starting = 0) { itsStartingIter = starting; }
  int  numberIterations() const { return itsIteration; }
  float totalFlux() const { return itsTotalFlux; }
  float threshold() const;    // includes speedup factor (unused → returns Jy thr)

private:
  // --- absorbed base helpers ------------------------------------------------
  static bool findMaxAbs(const FArray& a, float& maxAbs, asp::Pos2& posMax);
  static bool findPSFMaxAbs(const FArray& a, float& maxAbs, asp::Pos2& posMax,
                            int supportSize = 100);
  bool findMaxAbsMask(const FArray& a, const FArray& mask,
                      float& maxAbs, asp::Pos2& posMax);
  bool validatePsf(const FArray& psf);
  int  index(int scale, int otherscale);   // into itsPsfConvInitScales
  bool destroyScales();
  bool destroyMasks();
  bool destroyAspScales();
  bool destroyInitScales();
  bool destroyInitMasks();

  // --- absorbed base state (STL) --------------------------------------------
  float  itsGain = 0.0f;
  int    itsMaxNiter = 0;
  double itsThreshold = 0.0;       // Jy (was Quantum<Double>)
  double itsFracThreshold = 0.0;   // fraction (was Quantum<Double> in %)
  std::shared_ptr<FArray> itsMask;
  std::shared_ptr<FArray> itsDirty;
  std::shared_ptr<CArray> itsXfr;  // half-complex transfer fn of the PSF
  bool   itsScalesValid = false;
  int    itsNscales = 0;
  float  itsMaskThreshold = 0.9f;
  std::vector<float> itsScaleSizes;
  int    itsIteration = 0;
  int    itsStartingIter = 0;
  float  itsMaximumResidual = 0.0f;
  float  itsStrengthOptimum = 0.0f;
  float  itsTotalFlux = 0.0f;
  bool   itsIgnoreCenterBox = false;
  bool   itsStopAtLargeScaleNegative = false;
  int    itsStopPointMode = -1;
  bool   itsDidStopPointMode = false;
  std::size_t psfNx = 0, psfNy = 0;     // psfShape_p (x, y)
  bool   noClean_p = false;
  asp::Pos2 itsPositionPeakPsf;

  // --- ASP-specific state ---------------------------------------------------
  std::vector<FArray> itsInitScales;
  std::vector<CArray> itsInitScaleXfrs;
  std::vector<FArray> itsDirtyConvInitScales;
  std::vector<FArray> itsInitScaleMasks;
  std::vector<FArray> itsPsfConvInitScales;   // index(scale,otherscale) layout

  std::vector<float> itsInitScaleSizes;
  int    itsNInitScales = 5;
  std::deque<int> itsNumIterNoGoodAspen;
  float  itsPsfWidth = 0.0f;
  bool   itsUseZhang = false;
  bool   itsSwitchedToHogbom = false;
  unsigned itsNumHogbomIter = 0;
  unsigned itsNthHogbom = 0;
  std::vector<float> itsGoodAspActiveSet;
  std::vector<float> itsGoodAspAmplitude;
  std::vector<asp::Pos2> itsGoodAspCenter;
  int    itsOptimumScale = 0;
  asp::Pos2 itsPositionOptimum;
  float  itsOptimumScaleSize = 0.0f;
  double itsUsedMemoryMB = 0.0;
  float  itsPeakResidual = 0.0f;
  float  itsPrevPeakResidual = 0.0f;
  std::shared_ptr<FArray> itsOrigDirty;

  static constexpr int itsDefaultNorm = 1;
  int    itsNormMethod = 1;
  float  itsFusedThreshold = 0.0f;
  int    itsBinSizeForSumFlux = 4;
  unsigned itsNumNoChange = 0;
  float  itsLargestInitScale = 0.0f;
  float  itsUserLargestScale = -1.0f;
  asp::Box itsDirtyBox;            // blcDirty / trcDirty (inclusive)
};

} //# NAMESPACE CASA - END

#endif
