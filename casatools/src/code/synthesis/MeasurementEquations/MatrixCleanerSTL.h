//# MatrixCleanerSTL.h: Casacore-free 2-D multi-scale/Hogbom CLEAN
//#
//# Phase 4 refactoring: all casacore types removed; replaced with:
//#   casacore::Matrix<Float>             → casa::FMat (Mat2D<float>)
//#   casacore::Block<Matrix<Float>>      → casa::FMatBlock (std::vector<FMat>)
//#   casacore::CountedPtr<Matrix<Float>> → std::shared_ptr<FMat>
//#   casacore::Vector<Float>             → std::vector<float>
//#   casacore::IPosition                 → std::array<int,2>
//#   casacore::Quantum<Double>           → double (absolute Jy, fraction 0-1)
//#   casacore::CleanEnums::CleanType     → casa::CleanType enum class
//#   casacore::Bool / Float / Int        → bool / float / int
//#
//# The algorithm and data layout are identical to the original MatrixCleaner.
//# This class is used by AspMatrixCleaner (casacore-free chain).
//# The original casacore MatrixCleaner is preserved in MatrixCleaner.h.

#ifndef SYNTHESIS_MATRIXCLEANERSTL_H
#define SYNTHESIS_MATRIXCLEANERSTL_H

#include <synthesis/MeasurementEquations/Mat2D.h>
#include <synthesis/MeasurementEquations/FFTW2D.h>

#include <memory>
#include <vector>
#include <array>
#include <string>
#include <stdexcept>

namespace casa {

// ---------------------------------------------------------------------------
// CleanType — phase 4 replacement for casacore::CleanEnums::CleanType
// ---------------------------------------------------------------------------
enum class CleanType { HOGBOM, MULTISCALE };

// ---------------------------------------------------------------------------
// MatrixCleanerSTL
//   2-D multi-scale / Hogbom CLEAN deconvolver.  Casacore-free.
// ---------------------------------------------------------------------------
class MatrixCleanerSTL {
public:

    // -----------------------------------------------------------------
    // Construction
    // -----------------------------------------------------------------
    MatrixCleanerSTL();

    // Construct from a PSF and dirty image (both as Mat2D<float>)
    MatrixCleanerSTL(const FMat& psf, const FMat& dirty);

    MatrixCleanerSTL(const MatrixCleanerSTL& other);
    MatrixCleanerSTL& operator=(const MatrixCleanerSTL& other);
    virtual ~MatrixCleanerSTL();

    // -----------------------------------------------------------------
    // Scale setup
    // -----------------------------------------------------------------

    /// Define scales (pixel sizes) without computing convolutions.
    /// Call setPsf+makePsfScales+setDirty+makeDirtyScales separately.
    void defineScales(const std::vector<float>& scaleSizes);

    /// Set dirty image without recomputing convolutions.
    void setDirty(const FMat& dirty);

    /// Recompute dirty-image scale convolutions.
    void makeDirtyScales();

    /// Update dirty (equiv: setDirty + makeDirtyScales)
    void update(const FMat& dirty);

    /// Set the PSF (computes its FFT).
    void setPsf(const FMat& psf);

    /// Compute PSF × scale convolutions.
    void makePsfScales();

    /// Set N regularly-spaced scales; calls setscales(Vector).
    bool setscales(int nscales, float scaleInc = 1.0f);

    /// Set explicit scale sizes; computes all convolutions.
    bool setscales(const std::vector<float>& scaleSizes);

    // -----------------------------------------------------------------
    // Control parameters
    // -----------------------------------------------------------------

    /// Set control parameters.
    /// thresholdJy   — absolute stopping threshold in Jy
    /// fracThreshold — fractional threshold (0–1); set 0 to disable
    bool setcontrol(CleanType cleanType, int niter, float gain,
                    double thresholdJy, double fracThreshold = 0.0);

    // -----------------------------------------------------------------
    // Mask
    // -----------------------------------------------------------------
    void setMask(FMat& mask, float maskThreshold = 0.9f);
    bool makeScaleMasks();
    void unsetMask();

    // -----------------------------------------------------------------
    // Clean
    // -----------------------------------------------------------------

    /// Run the clean algorithm on model (modified in-place).
    /// Returns: 1=converged, 0=not converged, -1/-2/-3=stopped early.
    virtual int clean(FMat& model, bool showProgress = false);

    // -----------------------------------------------------------------
    // Queries
    // -----------------------------------------------------------------
    int  iteration()        const { return itsIteration; }
    int  numberIterations() const { return itsIteration; }
    void startingIteration(int starting = 0) { itsStartingIter = starting; }

    float totalFlux()       const { return itsTotalFlux; }
    float strengthOptimum() const { return itsStrengthOptimum; }

    double threshold() const;

    void   ignoreCenterBox(bool huh)      { itsIgnoreCenterBox = huh; }
    void   setSmallScaleBias(float x=0.5f){ itsSmallScaleBias = x; }
    void   stopAtLargeScaleNegative()     { itsStopAtLargeScaleNegative = true; }
    void   stopPointMode(int n)           { itsStopPointMode = n; }
    bool   queryStopPointMode() const     { return itsDidStopPointMode; }
    void   speedup(float nDouble);

    /// Return the scale-0 dirty convolution (approximates the residual).
    const FMat& residual() const           { return itsDirtyConvScales.at(0); }

    /// Compute a fresh residual for the given model.
    FMat residual(const FMat& model);

protected:

    // -----------------------------------------------------------------
    // Internal helpers
    // -----------------------------------------------------------------
    bool validatePsf(const FMat& psf);
    void makeScale(FMat& scale, float scaleSize);
    static float spheroidal(float nu);

    // findMaxAbs: max |value| and its position
    static bool findMaxAbs(const FMat& m, float& maxAbs,
                            std::array<int,2>& posMax);

    // findPSFMaxAbs: max |value| in a central support region
    static bool findPSFMaxAbs(const FMat& m, float& maxAbs,
                               std::array<int,2>& posMax,
                               int supportSize = 100);

    int findBeamPatch(float maxScaleSize, int nx, int ny,
                      float psfBeam = 4.0f, float nBeams = 20.0f);

    // findMaxAbsMask: max |value| restricted to mask > maskThr
    bool findMaxAbsMask(const FMat& m, const FMat& mask,
                        float& maxAbs, std::array<int,2>& posMax);

    // Shrink two boxes so they have the same size (centred)
    static void makeBoxesSameSize(std::array<int,2>& blc1,
                                   std::array<int,2>& trc1,
                                   std::array<int,2>& blc2,
                                   std::array<int,2>& trc2);

    // LCBox::verify equivalent: clamp blc/trc to [0, shape-1]
    static void verifyBox(std::array<int,2>& blc,
                           std::array<int,2>& trc,
                           const std::array<int,2>& shape);

    // Index into itsPsfConvScales for the pair (scale, otherscale)
    int index(int scale, int otherscale);

    bool destroyScales();
    bool destroyMasks();

    // -----------------------------------------------------------------
    // Protected state (accessed by AspMatrixCleaner subclass)
    // -----------------------------------------------------------------
    CleanType             itsCleanType  = CleanType::HOGBOM;
    float                 itsGain       = 0.1f;
    int                   itsMaxNiter   = 0;
    double                itsThreshold  = 0.0;      // Jy
    double                itsFracThreshold = 0.0;   // fraction 0-1
    float                 itsSmallScaleBias       = 0.0f;
    float                 itsMaskThreshold        = 0.9f;
    bool                  itsScalesValid          = false;
    int                   itsNscales              = 0;
    bool                  itsIgnoreCenterBox      = false;
    bool                  itsStopAtLargeScaleNegative = false;
    int                   itsStopPointMode        = -1;
    bool                  itsDidStopPointMode     = false;
    bool                  noClean_p               = false;

    int                   itsIteration    = 0;
    int                   itsStartingIter = 0;
    float                 itsMaximumResidual  = 0.0f;
    float                 itsStrengthOptimum  = 0.0f;
    float                 itsTotalFlux        = 0.0f;

    std::array<int,2>     itsPositionPeakPsf  = {0, 0};
    std::array<int,2>     psfShape_p          = {0, 0};

    std::shared_ptr<FMat>  itsDirty;          // current dirty image
    std::shared_ptr<CFMat> itsXfr;            // PSF FFT (complex half-spectrum)

    std::vector<float>     itsScaleSizes;     // sorted scale sizes in pixels
    FMatBlock              itsScales;         // scale images
    CFMatBlock             itsScaleXfrs;      // FFT of each scale image
    FMatBlock              itsPsfConvScales;  // PSF convolved with scale pairs
    FMatBlock              itsDirtyConvScales;// dirty convolved with each scale
    FMatBlock              itsScaleMasks;     // mask convolved with each scale

    std::shared_ptr<FMat>  itsMask;           // user-supplied mask

private:
    bool   itsChoose      = true;
    bool   itsDoSpeedup   = false;
    float  itsNDouble     = 0.0f;
    bool   itsJustStarting = true;
};

} // namespace casa

#endif // SYNTHESIS_MATRIXCLEANERSTL_H
