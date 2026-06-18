//# MatrixCleanerSTL.cc: Casacore-free 2-D multi-scale CLEAN implementation
//#
//# All casacore types have been replaced with STL equivalents:
//#   Matrix<Float>  → FMat (Mat2D<float>)
//#   FFTServer      → FFTW2D
//#   IPosition      → std::array<int,2>
//#   Quantum        → double (Jy / fraction)
//#   LogIO          → casa::deconv_log
//#
//# The algorithm logic is identical to the original MatrixCleaner_orig.cc.

#include <synthesis/MeasurementEquations/MatrixCleanerSTL.h>
#include <synthesis/ImagerObjects/DeconvLogger.h>

#ifdef _OPENMP
#  include <omp.h>
#endif

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace casa {

// ---------------------------------------------------------------------------
// Static / anonymous helpers
// ---------------------------------------------------------------------------
namespace {

static const std::string kLogOriginMC = "MatrixCleanerSTL";

/// Sum all elements of a FMat.
float matSum(const FMat& m) {
    return std::accumulate(m.begin(), m.end(), 0.0f);
}

/// Element-wise: a[k] = a[k] * b[k]  (complex × complex)
void cplxMultiplyInPlace(CFMat& a, const CFMat& b) {
    assert(a.size() == b.size());
    for (size_t k = 0; k < a.size(); ++k)
        a.data()[k] *= b.data()[k];
}

/// Element-wise: result = a * conj(b)
CFMat cplxMultiplyConj(const CFMat& a, const CFMat& b) {
    assert(a.size() == b.size());
    CFMat result(a.nx(), a.ny());
    for (size_t k = 0; k < a.size(); ++k)
        result.data()[k] = a.data()[k] * std::conj(b.data()[k]);
    return result;
}

/// Return the product a*b*c (complex triple product)
CFMat cplxTriple(const CFMat& a, const CFMat& b, const CFMat& c) {
    assert(a.size() == b.size() && a.size() == c.size());
    CFMat result(a.nx(), a.ny());
    for (size_t k = 0; k < a.size(); ++k)
        result.data()[k] = a.data()[k] * b.data()[k] * c.data()[k];
    return result;
}

/// minMax: find minimum and maximum (with positions) of a FMat
void minMaxMat(float& minVal, float& maxVal,
               std::array<int,2>& posMin, std::array<int,2>& posMax,
               const FMat& m)
{
    minVal =  1e38f; posMin = {0,0};
    maxVal = -1e38f; posMax = {0,0};
    for (int j = 0; j < m.ny(); ++j)
        for (int i = 0; i < m.nx(); ++i) {
            float v = m(i,j);
            if (v < minVal) { minVal = v; posMin = {i,j}; }
            if (v > maxVal) { maxVal = v; posMax = {i,j}; }
        }
}

/// minMaxMasked: min/max over pixels where mask > 0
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

/// Add scaled sub-region of src into dst sub-region (in-place on dst).
void addScaledSubregion(FMat& dst, float scale,
                         const FMat& src,
                         const std::array<int,2>& dstBlc,
                         const std::array<int,2>& dstTrc,
                         const std::array<int,2>& srcBlc)
{
    int w = dstTrc[0] - dstBlc[0] + 1;
    int h = dstTrc[1] - dstBlc[1] + 1;
    for (int j = 0; j < h; ++j)
        for (int i = 0; i < w; ++i)
            dst(dstBlc[0]+i, dstBlc[1]+j) +=
                scale * src(srcBlc[0]+i, srcBlc[1]+j);
}

/// Set all pixels in a sub-region to zero.
void zeroSubregion(FMat& m,
                    const std::array<int,2>& blc,
                    const std::array<int,2>& trc)
{
    for (int j = blc[1]; j <= trc[1]; ++j)
        for (int i = blc[0]; i <= trc[0]; ++i)
            m(i,j) = 0.0f;
}

} // anonymous namespace


// ===========================================================================
// MatrixCleanerSTL — implementation
// ===========================================================================

MatrixCleanerSTL::MatrixCleanerSTL() = default;

MatrixCleanerSTL::MatrixCleanerSTL(const FMat& psf, const FMat& dirty)
{
    psfShape_p = {psf.nx(), psf.ny()};
    validatePsf(psf);
    itsDirty = std::make_shared<FMat>(dirty);
    setPsf(psf);
    itsStartingIter = 0;
}

MatrixCleanerSTL::MatrixCleanerSTL(const MatrixCleanerSTL& other) {
    *this = other;
}

MatrixCleanerSTL& MatrixCleanerSTL::operator=(const MatrixCleanerSTL& other) {
    if (this == &other) return *this;
    itsCleanType              = other.itsCleanType;
    itsGain                   = other.itsGain;
    itsMaxNiter               = other.itsMaxNiter;
    itsThreshold              = other.itsThreshold;
    itsFracThreshold          = other.itsFracThreshold;
    itsSmallScaleBias         = other.itsSmallScaleBias;
    itsMaskThreshold          = other.itsMaskThreshold;
    itsScalesValid            = other.itsScalesValid;
    itsNscales                = other.itsNscales;
    itsIgnoreCenterBox        = other.itsIgnoreCenterBox;
    itsStopAtLargeScaleNegative = other.itsStopAtLargeScaleNegative;
    itsStopPointMode          = other.itsStopPointMode;
    itsDidStopPointMode       = other.itsDidStopPointMode;
    noClean_p                 = other.noClean_p;
    itsIteration              = other.itsIteration;
    itsStartingIter           = other.itsStartingIter;
    itsMaximumResidual        = other.itsMaximumResidual;
    itsStrengthOptimum        = other.itsStrengthOptimum;
    itsTotalFlux              = other.itsTotalFlux;
    itsPositionPeakPsf        = other.itsPositionPeakPsf;
    psfShape_p                = other.psfShape_p;
    itsXfr                    = other.itsXfr;
    itsMask                   = other.itsMask;
    itsDirty                  = other.itsDirty;
    itsScaleSizes             = other.itsScaleSizes;
    itsScales                 = other.itsScales;
    itsScaleXfrs              = other.itsScaleXfrs;
    itsPsfConvScales          = other.itsPsfConvScales;
    itsDirtyConvScales        = other.itsDirtyConvScales;
    itsScaleMasks             = other.itsScaleMasks;
    itsChoose                 = other.itsChoose;
    itsDoSpeedup              = other.itsDoSpeedup;
    itsNDouble                = other.itsNDouble;
    itsJustStarting           = other.itsJustStarting;
    return *this;
}

MatrixCleanerSTL::~MatrixCleanerSTL() {
    destroyScales();
    itsMask.reset();
}

// ---------------------------------------------------------------------------
// validatePsf
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::validatePsf(const FMat& psf) {
    if (psf.size() == 0)
        throw std::runtime_error("MatrixCleanerSTL::validatePsf: PSF is empty");

    float maxPsf = 0.0f;
    std::array<int,2> pos = {0,0};
    int support = findBeamPatch(0.0f, psf.nx(), psf.ny(), 4.0f, 20.0f);
    findPSFMaxAbs(psf, maxPsf, pos, support);
    itsPositionPeakPsf = pos;
    deconv_log::info(kLogOriginMC,
        "Peak of PSF = " + std::to_string(maxPsf));
    return true;
}

// ---------------------------------------------------------------------------
// setPsf
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::setPsf(const FMat& psf) {
    validatePsf(psf);
    psfShape_p = {psf.nx(), psf.ny()};
    FFTW2D fft(psf.nx(), psf.ny());
    itsXfr = std::make_shared<CFMat>();
    fft.fft0(*itsXfr, psf);
}

// ---------------------------------------------------------------------------
// setDirty
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::setDirty(const FMat& dirty) {
    itsDirty = std::make_shared<FMat>(dirty);
}

// ---------------------------------------------------------------------------
// defineScales
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::defineScales(const std::vector<float>& scaleSizes) {
    if (!itsScales.empty()) destroyScales();
    destroyMasks();
    itsNscales   = static_cast<int>(scaleSizes.size());
    itsScaleSizes = scaleSizes;
    std::sort(itsScaleSizes.begin(), itsScaleSizes.end());
    itsScalesValid = false;
}

// ---------------------------------------------------------------------------
// makeDirtyScales
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::makeDirtyScales() {
    if (!itsScalesValid || itsNscales < 1 || !itsDirty ||
        static_cast<int>(itsScaleXfrs.size()) != itsNscales)
        return;
    if (psfShape_p[0] != itsDirty->nx() || psfShape_p[1] != itsDirty->ny())
        throw std::runtime_error("MatrixCleanerSTL::makeDirtyScales: PSF and dirty have different shapes");

    if (itsCleanType == CleanType::HOGBOM) {
        itsDirtyConvScales.resize(1);
        itsDirtyConvScales[0] = *itsDirty;
        return;
    }

    FFTW2D fft(itsDirty->nx(), itsDirty->ny());
    CFMat dirtyFT;
    fft.fft0(dirtyFT, *itsDirty);

    itsDirtyConvScales.resize(itsNscales);
    for (int scale = 0; scale < itsNscales; ++scale) {
        CFMat cWork = complexMultiply(dirtyFT, itsScaleXfrs[scale]);
        fft.fft0(itsDirtyConvScales[scale], cWork);
        FFTW2D::flip(itsDirtyConvScales[scale], false, false);
    }
}

// ---------------------------------------------------------------------------
// update
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::update(const FMat& dirty) {
    itsDirty->assign(dirty);
    makeDirtyScales();
}

// ---------------------------------------------------------------------------
// makePsfScales
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::makePsfScales() {
    if (itsNscales < 1)
        throw std::runtime_error("MatrixCleanerSTL::makePsfScales: scales not set");
    if (!itsXfr)
        throw std::runtime_error("MatrixCleanerSTL::makePsfScales: PSF not defined");

    destroyScales();
    itsScales.resize(itsNscales);
    itsScaleXfrs.resize(itsNscales);
    itsPsfConvScales.resize((itsNscales+1)*(itsNscales+1));

    FFTW2D fft(psfShape_p[0], psfShape_p[1]);

    for (int scale = 0; scale < itsNscales; ++scale) {
        itsScales[scale] = FMat(psfShape_p[0], psfShape_p[1]);
        makeScale(itsScales[scale], itsScaleSizes[scale]);
        fft.fft0(itsScaleXfrs[scale], itsScales[scale]);
    }

    for (int scale = 0; scale < itsNscales; ++scale) {
        deconv_log::info(kLogOriginMC,
            "Calculating convolutions for scale " + std::to_string(scale));

        itsPsfConvScales[scale] = FMat(psfShape_p[0], psfShape_p[1]);
        {
            CFMat cWork = cplxTriple(*itsXfr, itsScaleXfrs[scale], itsScaleXfrs[scale]);
            fft.fft0(itsPsfConvScales[scale], cWork);
            FFTW2D::flip(itsPsfConvScales[scale], false, false);
        }

        for (int os = scale; os < itsNscales; ++os) {
            int idx = index(scale, os);
            assert(idx < static_cast<int>(itsPsfConvScales.size()));
            itsPsfConvScales[idx] = FMat(psfShape_p[0], psfShape_p[1]);
            CFMat cWork = cplxTriple(*itsXfr, itsScaleXfrs[scale], itsScaleXfrs[os]);
            fft.fft0(itsPsfConvScales[idx], cWork);
        }
    }

    itsScalesValid = true;
}

// ---------------------------------------------------------------------------
// setscales (int nscales, float scaleInc)
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::setscales(int nscales, float scaleInc) {
    if (nscales < 1) {
        deconv_log::info(kLogOriginMC, "Using default of 5 scales");
        nscales = 5;
    }
    std::vector<float> sz(nscales);
    sz[0] = 0.00001f * scaleInc;
    for (int s = 1; s < nscales; ++s)
        sz[s] = scaleInc * std::pow(10.0f, (float(s)-2.0f)/2.0f);
    return setscales(sz);
}

// ---------------------------------------------------------------------------
// setscales (vector)
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::setscales(const std::vector<float>& scaleSizes) {
    defineScales(scaleSizes);

    if (!itsDirty)
        throw std::runtime_error("MatrixCleanerSTL::setscales: dirty image not set");

    int nx = itsDirty->nx(), ny = itsDirty->ny();
    int nImages = 3*itsNscales + itsNscales*(itsNscales+1);
    deconv_log::info(kLogOriginMC,
        "Expect to use " + std::to_string(nImages) + " scratch images");

    itsDirtyConvScales.assign(itsNscales, FMat());
    itsScaleMasks.assign(itsNscales, FMat());
    itsScaleXfrs.assign(itsNscales, CFMat());
    itsPsfConvScales.assign((itsNscales+1)*(itsNscales+1), FMat());
    itsScales.assign(itsNscales, FMat());

    FFTW2D fft(nx, ny);
    CFMat dirtyFT;
    fft.fft0(dirtyFT, *itsDirty);

    for (int scale = 0; scale < itsNscales; ++scale) {
        deconv_log::info(kLogOriginMC,
            "Calculating scale image and FT for scale " + std::to_string(scale));
        itsScales[scale] = FMat(nx, ny);
        makeScale(itsScales[scale], itsScaleSizes[scale]);
        fft.fft0(itsScaleXfrs[scale], itsScales[scale]);
    }

    for (int scale = 0; scale < itsNscales; ++scale) {
        deconv_log::info(kLogOriginMC,
            "Calculating convolutions for scale " + std::to_string(scale));

        {
            CFMat cWork = complexMultiply(*itsXfr, itsScaleXfrs[scale]);
            itsPsfConvScales[scale] = FMat(nx, ny);
            fft.fft0(itsPsfConvScales[scale], cWork);
            FFTW2D::flip(itsPsfConvScales[scale], false, false);
        }

        {
            CFMat cWork = complexMultiply(dirtyFT, itsScaleXfrs[scale]);
            itsDirtyConvScales[scale] = FMat(nx, ny);
            fft.fft0(itsDirtyConvScales[scale], cWork);
            FFTW2D::flip(itsDirtyConvScales[scale], false, false);
        }

        for (int os = scale; os < itsNscales; ++os) {
            int idx = index(scale, os);
            assert(idx < static_cast<int>(itsPsfConvScales.size()));
            CFMat cWork = cplxMultiplyConj(
                complexMultiply(*itsXfr, itsScaleXfrs[os]),
                itsScaleXfrs[scale]);
            itsPsfConvScales[idx] = FMat(nx, ny);
            fft.fft0(itsPsfConvScales[idx], cWork);
        }
    }

    itsScalesValid = true;

    if (itsMask) makeScaleMasks();

    return true;
}

// ---------------------------------------------------------------------------
// setcontrol
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::setcontrol(CleanType cleanType, int niter, float gain,
                                double thresholdJy, double fracThreshold)
{
    itsCleanType     = cleanType;
    itsMaxNiter      = niter;
    itsGain          = gain;
    itsThreshold     = thresholdJy;
    itsFracThreshold = fracThreshold;
    return true;
}

// ---------------------------------------------------------------------------
// speedup
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::speedup(float nDouble) {
    itsDoSpeedup = true;
    itsNDouble   = nDouble;
}

// ---------------------------------------------------------------------------
// setMask
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::setMask(FMat& mask, float maskThreshold) {
    itsMaskThreshold = maskThreshold;
    itsMask = std::make_shared<FMat>(mask);

    float maxMask = 0.0f;
    for (float v : mask) maxMask = std::max(maxMask, v);
    noClean_p = (maxMask < itsMaskThreshold);

    if (itsScalesValid) makeScaleMasks();
}

// ---------------------------------------------------------------------------
// unsetMask
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::unsetMask() {
    destroyMasks();
    itsMask.reset();
    noClean_p = false;
}

// ---------------------------------------------------------------------------
// makeScaleMasks
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::makeScaleMasks() {
    if (!itsScalesValid)
        throw std::runtime_error("MatrixCleanerSTL::makeScaleMasks: scales not valid");

    destroyMasks();
    if (!itsMask || noClean_p) return false;

    // The base-class scale transforms must be populated and consistent with
    // itsNscales. AspMatrixCleanerSTL::defineAspScales() sets itsScalesValid and
    // itsNscales but drives the Asp init-scales (itsInitScaleXfrs); it never fills
    // the base itsScaleXfrs. In that case there are no base scale masks to make,
    // and indexing itsScaleXfrs[scale] below would read out of bounds. (Mirrors
    // the same guard used by makeDirtyScales.)
    if (itsNscales < 1 || static_cast<int>(itsScaleXfrs.size()) != itsNscales)
        return false;

    if (itsMask->nx() != psfShape_p[0] || itsMask->ny() != psfShape_p[1])
        throw std::runtime_error("MatrixCleanerSTL::makeScaleMasks: mask shape mismatch");

    FFTW2D fft(itsMask->nx(), itsMask->ny());
    CFMat maskFT;
    fft.fft0(maskFT, *itsMask);

    itsScaleMasks.resize(itsNscales);
    for (int scale = 0; scale < itsNscales; ++scale) {
        deconv_log::info(kLogOriginMC,
            "Calculating mask convolution for scale " + std::to_string(scale));
        CFMat cWork = complexMultiply(maskFT, itsScaleXfrs[scale]);
        itsScaleMasks[scale] = FMat(itsMask->nx(), itsMask->ny());
        fft.fft0(itsScaleMasks[scale], cWork);
        FFTW2D::flip(itsScaleMasks[scale], false, false);

        if (itsMaskThreshold > 0.0f) {
            for (float& v : itsScaleMasks[scale])
                v = (v > itsMaskThreshold) ? 1.0f : 0.0f;
        }

        float mysum = matSum(itsScaleMasks[scale]);
        if (mysum <= 0.1f) {
            deconv_log::warn(kLogOriginMC,
                "Ignoring scale " + std::to_string(scale) +
                " since it is too large to fit within the mask");
        }
    }

    int nx = itsScaleMasks[0].nx();
    int ny = itsScaleMasks[0].ny();

    for (int scale = 0; scale < itsNscales; ++scale) {
        int border = static_cast<int>(itsScaleSizes[scale] * 1.5f);
        zeroSubregion(itsScaleMasks[scale], {0,0}, {nx-1, border});
        zeroSubregion(itsScaleMasks[scale], {0, ny-border-1}, {nx-1, ny-1});
        zeroSubregion(itsScaleMasks[scale], {0, border}, {border, ny-border-1});
        zeroSubregion(itsScaleMasks[scale], {nx-border-1, border}, {nx-1, ny-border-1});
    }

    return true;
}

// ---------------------------------------------------------------------------
// clean
// ---------------------------------------------------------------------------
int MatrixCleanerSTL::clean(FMat& model, bool /*showProgress*/) {
    if (model.nx() != itsDirty->nx() || model.ny() != itsDirty->ny())
        throw std::runtime_error("MatrixCleanerSTL::clean: model and dirty shapes differ");

    float tmpMaximumResidual = 0.0f;
    int nScalesToClean = itsNscales;

    if (itsCleanType == CleanType::HOGBOM) {
        deconv_log::info(kLogOriginMC, "Hogbom clean algorithm");
        nScalesToClean = 1;
    } else if (itsCleanType == CleanType::MULTISCALE) {
        deconv_log::info(kLogOriginMC, "Multi-scale clean algorithm");
    }

    std::vector<float> scaleBias(nScalesToClean, 1.0f);
    if (nScalesToClean > 1) {
        for (int s = 0; s < nScalesToClean; ++s) {
            scaleBias[s] = 1.0f - itsSmallScaleBias *
                itsScaleSizes[s] / itsScaleSizes[nScalesToClean-1];
            deconv_log::info(kLogOriginMC,
                "scale " + std::to_string(s+1) + " = " +
                std::to_string(itsScaleSizes[s]) + " px, bias = " +
                std::to_string(scaleBias[s]));
        }
    }

    if (!itsScalesValid)
        throw std::runtime_error("MatrixCleanerSTL::clean: scales not valid");

    int nth = nScalesToClean;
#ifdef _OPENMP
    nth = std::min(nth, omp_get_max_threads());
#endif

    std::vector<float> maxPsfConvScales(nScalesToClean, 0.0f);
    int naxes = 2;
    (void)naxes;
#pragma omp parallel for num_threads(nth)
    for (int scale = 0; scale < nScalesToClean; ++scale) {
        std::array<int,2> pp = {0,0};
        findMaxAbs(itsPsfConvScales[scale], maxPsfConvScales[scale], pp);
    }
    for (int scale = 0; scale < nScalesToClean; ++scale) {
        if (maxPsfConvScales[scale] < 0.0f) {
            deconv_log::warn(kLogOriginMC,
                "Peak of PSF scale " + std::to_string(scale) +
                " is negative; setscales() with smaller scale size");
            return -1;
        }
    }

    int nx = model.nx(), ny = model.ny();

    std::array<int,2> blcDirty = {0, 0};
    std::array<int,2> trcDirty = {nx-1, ny-1};

    if (itsMask) {
        if (itsMaskThreshold < 0.0f) {
            deconv_log::info(kLogOriginMC,
                "Mask thresholding disabled; values used as weights");
        } else {
            if (noClean_p) return 0;
            deconv_log::info(kLogOriginMC,
                "Cleaning pixels with mask values above " +
                std::to_string(itsMaskThreshold));
        }
        if (itsMask->nx() != nx || itsMask->ny() != ny)
            throw std::runtime_error("MatrixCleanerSTL::clean: mask shape mismatch");

        int xbeg=nx-1, ybeg=ny-1, xend=0, yend=0;
        for (int iy=0; iy<ny; ++iy)
            for (int ix=0; ix<nx; ++ix)
                if ((*itsMask)(ix,iy) > 0.000001f) {
                    xbeg=std::min(xbeg,ix); ybeg=std::min(ybeg,iy);
                    xend=std::max(xend,ix); yend=std::max(yend,iy);
                }

        if (!itsIgnoreCenterBox) {
            if ((xend-xbeg) > nx/2) {
                xbeg = nx/4-1;
                deconv_log::warn(kLogOriginMC,
                    "Mask spans >half x-axis: using inner half");
            }
            if ((yend-ybeg) > ny/2) {
                ybeg = ny/4-1;
                deconv_log::warn(kLogOriginMC,
                    "Mask spans >half y-axis: using inner half");
            }
            xend = std::min(xend, xbeg + nx/2 - 1);
            yend = std::min(yend, ybeg + ny/2 - 1);
        }
        blcDirty = {xbeg, ybeg};
        trcDirty = {xend, yend};
    } else {
        if (itsIgnoreCenterBox) {
            deconv_log::info(kLogOriginMC, "Cleaning entire image");
        } else {
            deconv_log::info(kLogOriginMC, "Cleaning inner quarter");
            for (int i = 0; i < 2; ++i) {
                int sz = (i==0) ? nx : ny;
                blcDirty[i] = sz/4;
                trcDirty[i] = blcDirty[i] + sz/2 - 1;
                if (trcDirty[i] < 0) trcDirty[i] = 1;
            }
        }
    }

    std::vector<FMat> vecWork(nScalesToClean, FMat(nx, ny));

    std::vector<float>            maxima(nScalesToClean, 0.0f);
    std::vector<std::array<int,2>> posMaximum(nScalesToClean, {0,0});
    float totalFlux = 0.0f;
    int converged = 0;
    int stopPointModeCounter = 0;
    int optimumScale = 0;
    itsStrengthOptimum = 0.0f;
    std::array<int,2> positionOptimum = {0,0};

    deconv_log::info(kLogOriginMC, "Starting iteration");

    itsIteration = itsStartingIter;
    for (int ii = itsStartingIter; ii < itsMaxNiter; ++ii) {
        ++itsIteration;
        itsStrengthOptimum = 0.0f;
        optimumScale = 0;

#pragma omp parallel for num_threads(nth)
        for (int scale = 0; scale < nScalesToClean; ++scale) {
            vecWork[scale].fill(0.0f);
            for (int j = blcDirty[1]; j <= trcDirty[1]; ++j)
                for (int i = blcDirty[0]; i <= trcDirty[0]; ++i)
                    vecWork[scale](i,j) = itsDirtyConvScales[scale](i,j);

            maxima[scale] = 0.0f;
            posMaximum[scale] = {0,0};

            if (itsMask) {
                findMaxAbsMask(vecWork[scale], itsScaleMasks[scale],
                               maxima[scale], posMaximum[scale]);
            } else {
                findMaxAbs(vecWork[scale], maxima[scale], posMaximum[scale]);
            }

            maxima[scale] /= maxPsfConvScales[scale];
            maxima[scale] *= scaleBias[scale];
            maxima[scale] *= itsDirtyConvScales[scale](posMaximum[scale][0],
                                                        posMaximum[scale][1]);
        }

        for (int scale = 0; scale < nScalesToClean; ++scale) {
            if (std::abs(maxima[scale]) > std::abs(itsStrengthOptimum)) {
                optimumScale   = scale;
                itsStrengthOptimum = maxima[scale];
                positionOptimum = posMaximum[scale];
            }
        }

        if (std::abs(itsStrengthOptimum) == 0.0f) {
            deconv_log::warn(kLogOriginMC, "StrengthOptimum is zero; skipping");
        } else {
            if (std::abs(scaleBias[optimumScale]) == 0.0f) {
                deconv_log::warn(kLogOriginMC, "Scale bias is zero; skipping");
            }
            itsStrengthOptimum /= scaleBias[optimumScale];
            itsStrengthOptimum /= itsDirtyConvScales[optimumScale](
                posMaximum[optimumScale][0], posMaximum[optimumScale][1]);
        }

        assert(optimumScale < nScalesToClean);

        totalFlux += itsStrengthOptimum * itsGain;
        itsTotalFlux = totalFlux;

        if (ii == itsStartingIter) {
            itsMaximumResidual  = std::abs(itsStrengthOptimum);
            tmpMaximumResidual  = itsMaximumResidual;
            deconv_log::info(kLogOriginMC,
                "Initial maximum residual: " + std::to_string(itsMaximumResidual));
        }

        if (std::abs(itsStrengthOptimum) < threshold()) {
            deconv_log::info(kLogOriginMC,
                "Reached stopping threshold " + std::to_string(threshold()) +
                " at iteration " + std::to_string(ii));
            converged = 1;
            break;
        }
        if ((nScalesToClean > 1) && itsStopAtLargeScaleNegative &&
            optimumScale == (nScalesToClean-1) && itsStrengthOptimum < 0.0f) {
            deconv_log::info(kLogOriginMC, "Reached negative on largest scale");
            converged = -2;
            break;
        }
        if (itsStopPointMode > 0) {
            if (optimumScale == 0) ++stopPointModeCounter;
            else stopPointModeCounter = 0;
            if (stopPointModeCounter >= itsStopPointMode) {
                deconv_log::info(kLogOriginMC,
                    "Cleaned " + std::to_string(stopPointModeCounter) +
                    " consecutive smallest-scale components; stopping");
                itsDidStopPointMode = true;
                converged = -1;
                break;
            }
        }
        if ((std::abs(itsStrengthOptimum) - std::abs(tmpMaximumResidual)) >
            (std::abs(tmpMaximumResidual)/2.0f))
        {
            if (!itsStopAtLargeScaleNegative) {
                deconv_log::warn(kLogOriginMC, "Diverging due to large scale?");
                converged = -2;
                break;
            }
            deconv_log::warn(kLogOriginMC, "Diverging for unknown reason");
            converged = -3;
            break;
        }

        if ((itsIteration % std::max(1, itsMaxNiter/10)) == 0) {
            deconv_log::info(kLogOriginMC,
                std::to_string(itsIteration) + "  " +
                std::to_string(itsStrengthOptimum) + "  " +
                std::to_string(totalFlux));
        }

        float scaleFactor = itsGain * itsStrengthOptimum;

        int largest = (itsNscales > 0)
            ? static_cast<int>(itsScaleSizes[itsNscales-1] + 0.5f)
            : 0;
        std::array<int,2> support = {
            std::max(largest, nx),
            std::max(largest, ny)
        };

        std::array<int,2> blc = {
            positionOptimum[0] - support[0]/2,
            positionOptimum[1] - support[1]/2
        };
        std::array<int,2> trc = {
            positionOptimum[0] + support[0]/2 - 1,
            positionOptimum[1] + support[1]/2 - 1
        };
        verifyBox(blc, trc, {nx, ny});

        std::array<int,2> blcPsf = {
            blc[0] + itsPositionPeakPsf[0] - positionOptimum[0],
            blc[1] + itsPositionPeakPsf[1] - positionOptimum[1]
        };
        std::array<int,2> trcPsf = {
            trc[0] + itsPositionPeakPsf[0] - positionOptimum[0],
            trc[1] + itsPositionPeakPsf[1] - positionOptimum[1]
        };
        verifyBox(blcPsf, trcPsf, {nx, ny});
        makeBoxesSameSize(blc, trc, blcPsf, trcPsf);

        addScaledSubregion(model, scaleFactor,
                           itsScales[optimumScale],
                           blc, trc, blcPsf);

#pragma omp parallel for num_threads(nth)
        for (int scale = 0; scale < nScalesToClean; ++scale) {
            addScaledSubregion(itsDirtyConvScales[scale], -scaleFactor,
                               itsPsfConvScales[index(scale,optimumScale)],
                               blc, trc, blcPsf);
        }

        blcDirty = blc;
        trcDirty = trc;
    }

    if (!converged)
        deconv_log::warn(kLogOriginMC, "Failed to reach stopping threshold");

    return converged;
}

// ---------------------------------------------------------------------------
// makeScale
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::makeScale(FMat& iscale, float scaleSize) {
    int nx = iscale.nx(), ny = iscale.ny();
    iscale.fill(0.0f);
    double refi = nx / 2.0, refj = ny / 2.0;

    if (scaleSize == 0.0f) {
        iscale(static_cast<int>(refi), static_cast<int>(refj)) = 1.0f;
        return;
    }

    if (scaleSize <= 0.0f)
        throw std::runtime_error("MatrixCleanerSTL::makeScale: scaleSize must be positive");

    int mini = std::max(0, static_cast<int>(refi - scaleSize));
    int maxi = std::min(nx-1, static_cast<int>(refi + scaleSize));
    int minj = std::max(0, static_cast<int>(refj - scaleSize));
    int maxj = std::min(ny-1, static_cast<int>(refj + scaleSize));

    float volume = 0.0f;
    for (int j = minj; j <= maxj; ++j) {
        float ypart = static_cast<float>(
            ((refj - double(j)) / scaleSize) *
            ((refj - double(j)) / scaleSize));
        for (int i = mini; i <= maxi; ++i) {
            float rad2 = ypart + static_cast<float>(
                ((refi - double(i)) / scaleSize) *
                ((refi - double(i)) / scaleSize));
            if (rad2 < 1.0f) {
                float rad = (rad2 <= 0.0f) ? 0.0f : std::sqrt(rad2);
                iscale(i,j) = (1.0f - rad2) * spheroidal(rad);
                volume += iscale(i,j);
            }
        }
    }
    if (volume > 0.0f)
        for (float& v : iscale) v /= volume;
}

// ---------------------------------------------------------------------------
// spheroidal
// ---------------------------------------------------------------------------
float MatrixCleanerSTL::spheroidal(float nu) {
    if (nu <= 0.0f) return 1.0f;
    if (nu >= 1.0f) return 0.0f;

    static const float p[5][2] = {
        { 8.203343e-2f,  4.028559e-3f},
        {-3.644705e-1f, -3.697768e-2f},
        { 6.278660e-1f,  1.021332e-1f},
        {-5.335581e-1f, -1.201436e-1f},
        { 2.312756e-1f,  6.412774e-2f}
    };
    static const float q[3][2] = {
        {1.0000000e0f, 1.0000000e0f},
        {8.212018e-1f, 9.599102e-1f},
        {2.078043e-1f, 2.918724e-1f}
    };

    int part = 0;
    float nuend = 0.75f;
    if (nu >= 0.75f) { part = 1; nuend = 1.0f; }

    float delnusq = nu*nu - nuend*nuend;
    float top = p[0][part];
    for (int k = 1; k < 5; ++k) top += p[k][part] * std::pow(delnusq, float(k));
    float bot = q[0][part];
    for (int k = 1; k < 3; ++k) bot += q[k][part] * std::pow(delnusq, float(k));
    return (bot != 0.0f) ? top/bot : 0.0f;
}

// ---------------------------------------------------------------------------
// index
// ---------------------------------------------------------------------------
int MatrixCleanerSTL::index(int scale, int otherscale) {
    return (otherscale > scale)
        ? scale + itsNscales*(otherscale+1)
        : otherscale + itsNscales*(scale+1);
}

// ---------------------------------------------------------------------------
// findMaxAbs
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::findMaxAbs(const FMat& m, float& maxAbs,
                                 std::array<int,2>& posMax)
{
    posMax = {0,0};
    maxAbs = 0.0f;
    float minVal, maxVal;
    std::array<int,2> posMin = {0,0}, posMaxT = {0,0};
    minMaxMat(minVal, maxVal, posMin, posMaxT, m);
    if (std::abs(minVal) > std::abs(maxVal)) {
        maxAbs = minVal; posMax = posMin;
    } else {
        maxAbs = maxVal; posMax = posMaxT;
    }
    return true;
}

// ---------------------------------------------------------------------------
// findPSFMaxAbs
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::findPSFMaxAbs(const FMat& m, float& maxAbs,
                                    std::array<int,2>& posMax,
                                    int supportSize)
{
    posMax = {0,0};
    maxAbs = 0.0f;
    int nx = m.nx(), ny = m.ny();
    int blc0 = (nx > supportSize) ? nx/2 - supportSize/2 : 0;
    int blc1 = (ny > supportSize) ? ny/2 - supportSize/2 : 0;
    int trc0 = (nx > supportSize) ? nx/2 + supportSize/2 : nx-1;
    int trc1 = (ny > supportSize) ? ny/2 + supportSize/2 : ny-1;
    float best = 0.0f;
    for (int j = blc1; j < trc1; ++j)
        for (int i = blc0; i < trc0; ++i) {
            float v = std::abs(m(i,j));
            if (v > best) { best = v; posMax = {i,j}; }
        }
    maxAbs = best;
    return true;
}

// ---------------------------------------------------------------------------
// findMaxAbsMask
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::findMaxAbsMask(const FMat& m, const FMat& mask,
                                     float& maxAbs,
                                     std::array<int,2>& posMax)
{
    posMax = {0,0};
    maxAbs = 0.0f;
    float minVal, maxVal;
    std::array<int,2> posMin = {0,0}, posMaxT = {0,0};
    minMaxMaskedMat(minVal, maxVal, posMin, posMaxT, m, mask);
    if (std::abs(minVal) > std::abs(maxVal)) {
        maxAbs = minVal; posMax = posMin;
    } else {
        maxAbs = maxVal; posMax = posMaxT;
    }
    return true;
}

// ---------------------------------------------------------------------------
// findBeamPatch
// ---------------------------------------------------------------------------
int MatrixCleanerSTL::findBeamPatch(float maxScaleSize, int nx, int ny,
                                   float psfBeam, float nBeams)
{
    int ps = static_cast<int>(
        std::sqrt(psfBeam*psfBeam + maxScaleSize*maxScaleSize) * nBeams);
    if (ps < static_cast<int>(psfBeam*nBeams))
        ps = static_cast<int>(psfBeam*nBeams);
    if (ps > nx || ps > ny) ps = std::min(nx, ny);
    if (ps % 2 != 0) --ps;
    return ps;
}

// ---------------------------------------------------------------------------
// makeBoxesSameSize
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::makeBoxesSameSize(std::array<int,2>& blc1,
                                        std::array<int,2>& trc1,
                                        std::array<int,2>& blc2,
                                        std::array<int,2>& trc2)
{
    for (int i = 0; i < 2; ++i) {
        int sh1 = trc1[i] - blc1[i];
        int sh2 = trc2[i] - blc2[i];
        if (sh1 == sh2) continue;
        int minLen = std::min(sh1, sh2);
        assert(minLen >= 0);
        int inc1 = sh1 - minLen, inc2 = sh2 - minLen;
        blc1[i] += inc1/2;       trc1[i] -= inc1/2 + (inc1%2);
        blc2[i] += inc2/2;       trc2[i] -= inc2/2 + (inc2%2);
    }
}

// ---------------------------------------------------------------------------
// verifyBox
// ---------------------------------------------------------------------------
void MatrixCleanerSTL::verifyBox(std::array<int,2>& blc,
                                std::array<int,2>& trc,
                                const std::array<int,2>& shape)
{
    for (int i = 0; i < 2; ++i) {
        blc[i] = std::max(blc[i], 0);
        trc[i] = std::min(trc[i], shape[i]-1);
    }
}

// ---------------------------------------------------------------------------
// destroyScales / destroyMasks
// ---------------------------------------------------------------------------
bool MatrixCleanerSTL::destroyScales() {
    if (!itsScalesValid) return true;
    itsScales.clear();
    itsScaleXfrs.clear();
    itsDirtyConvScales.clear();
    itsPsfConvScales.clear();
    destroyMasks();
    itsScalesValid = false;
    return true;
}

bool MatrixCleanerSTL::destroyMasks() {
    itsScaleMasks.clear();
    return true;
}

// ---------------------------------------------------------------------------
// threshold
// ---------------------------------------------------------------------------
double MatrixCleanerSTL::threshold() const {
    double base = std::max(itsFracThreshold * itsMaximumResidual,
                           itsThreshold);
    if (!itsDoSpeedup) return base;
    double factor = std::exp(double(itsIteration - itsStartingIter) /
                              double(itsNDouble)) / 2.7182818;
    return factor * base;
}

// ---------------------------------------------------------------------------
// residual(model)
// ---------------------------------------------------------------------------
FMat MatrixCleanerSTL::residual(const FMat& model) {
    if (!itsDirty || model.nx() != itsDirty->nx() || model.ny() != itsDirty->ny())
        throw std::runtime_error("MatrixCleanerSTL::residual: dirty/model size mismatch");
    if (!itsXfr)
        throw std::runtime_error("MatrixCleanerSTL::residual: PSF not defined");

    FFTW2D fft(model.nx(), model.ny());
    CFMat modelFT;
    fft.fft0(modelFT, model);
    CFMat cWork = complexMultiply(*itsXfr, modelFT);
    FMat conv(model.nx(), model.ny());
    fft.fft0(conv, cWork);
    FFTW2D::flip(conv, false, false);
    FMat res(*itsDirty);
    for (size_t k = 0; k < res.size(); ++k)
        res.data()[k] -= conv.data()[k];
    return res;
}

} // namespace casa
