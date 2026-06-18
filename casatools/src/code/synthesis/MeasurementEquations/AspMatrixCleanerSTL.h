//# AspMatrixCleanerSTL.h: Casacore-free Asp deconvolution minor-cycle cleaner
//#
//# Phase 5: STL port of AspMatrixCleaner, inheriting from MatrixCleanerSTL.
//# The original casacore-based AspMatrixCleaner is preserved for compatibility.

#ifndef SYNTHESIS_ASPMATRIXCLEANERSTL_H
#define SYNTHESIS_ASPMATRIXCLEANERSTL_H

#include <synthesis/MeasurementEquations/MatrixCleanerSTL.h>
#include <synthesis/MeasurementEquations/FFTW2D.h>
#include <synthesis/MeasurementEquations/GaussianFit2D.h>

#include <deque>
#include <memory>
#include <vector>
#include <array>

namespace casa {

class AspMatrixCleanerSTL : public MatrixCleanerSTL
{
public:
    AspMatrixCleanerSTL();
    ~AspMatrixCleanerSTL();

    // Control — thresholds in Jy and fraction (0–1); replaces casacore::Quantity
    bool setaspcontrol(int niter, float gain,
                       float thresholdJy, float fracThreshold = 0.0f);

    // ASP clean
    int aspclean(FMat& model, bool showProgress = false);

    // PSF helpers — pixelScaleArcsec replaces ImageInterface coordinate access
    float getPsfGaussianWidth(const FMat& psf, float pixelScaleArcsec);
    void  getLargestScaleSize(const FMat& psf, float pixelScaleArcsec);

    // Scale image construction
    void makeInitScaleImage(FMat& iscale, float scaleSize);
    void makeScaleImage(FMat& iscale, float scaleSize, float amp,
                        const std::array<int,2>& center);

    void setInitScales();
    void setInitScalesOld();
    void setInitScaleXfrs(float width);
    void setInitScalePsfs();

    bool setInitScaleMasks(const FMat& arrmask, float maskThreshold = 0.99f);

    void maxDirtyConvInitScales(float& strengthOptimum, int& optimumScale,
                                 std::array<int,2>& positionOptimum);

    // Active set
    std::vector<float> getActiveSetAspen();

    void defineAspScales(std::vector<float>& scaleSizes);
    void switchedToHogbom(bool runlong = false);
    void setOrigDirty(const FMat& dirty);

    void getFluxByBins(const std::vector<float>& scaleSizes,
                       const std::vector<float>& optimum, int binSize,
                       std::vector<float>& sumFluxByBins,
                       std::vector<float>& rangeFluxByBins);

    // Queries
    float getterPsfWidth()       const { return itsPsfWidth; }
    bool  getterSwitchedHogbom() const { return itsSwitchedToHogbom; }
    float getterPeakResidual()   const { return itsPeakResidual; }
    FMat  getterResidual() const;

    void setFusedThreshold(float ft)  { itsFusedThreshold = ft; }
    void setUserLargestScale(int s)   { itsUserLargestScale = static_cast<float>(s); }
    void setBinSizeForSumFlux(int bs) { itsBinSizeForSumFlux = bs; }

private:
    bool destroyAspScales();
    bool destroyInitScales();
    bool destroyInitMasks();

    FMatBlock  itsInitScales;
    CFMatBlock itsInitScaleXfrs;
    FMatBlock  itsDirtyConvInitScales;
    FMatBlock  itsInitScaleMasks;
    FMatBlock  itsPsfConvInitScales;

    std::vector<float> itsInitScaleSizes;
    int itsNInitScales = 5;

    float itsPsfWidth         = 0.0f;
    bool  itsUseZhang         = false;
    bool  itsSwitchedToHogbom = false;
    unsigned int itsNumHogbomIter = 0;
    unsigned int itsNthHogbom     = 0;

    std::deque<int> itsNumIterNoGoodAspen;

    int               itsOptimumScale    = 0;
    std::array<int,2> itsPositionOptimum = {0, 0};
    float             itsOptimumScaleSize = 0.0f;
    double            itsUsedMemoryMB     = 0.0;

    float itsPeakResidual     = 1000.0f;
    float itsPrevPeakResidual = 0.0f;

    std::shared_ptr<FMat> itsOrigDirty;

    float itsFusedThreshold    = 0.0f;
    int   itsBinSizeForSumFlux = 4;
    unsigned int itsNumNoChange = 0;
    float itsLargestInitScale  = 0.0f;
    float itsUserLargestScale  = -1.0f;

    std::array<int,2> blcDirty = {0, 0};
    std::array<int,2> trcDirty = {0, 0};

    std::vector<float>             itsGoodAspActiveSet;
    std::vector<float>             itsGoodAspAmplitude;
    std::vector<std::array<int,2>> itsGoodAspCenter;
    std::vector<float>             itsPrevAspActiveSet;
    std::vector<float>             itsPrevAspAmplitude;

    const int itsDefaultNorm = 1;
    int itsNormMethod = 1;

    mutable std::unique_ptr<FFTW2D> itsFftEngine;

    FFTW2D& fftEngine() const;
};

} // namespace casa

#endif // SYNTHESIS_ASPMATRIXCLEANERSTL_H
