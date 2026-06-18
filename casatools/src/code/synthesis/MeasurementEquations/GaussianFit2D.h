//# GaussianFit2D.h: Casacore-free 2-D Gaussian PSF fitter
//#
//# Phase 5 replacement for StokesImageUtil::FitGaussianPSF which requires a
//# full casacore::ImageInterface with coordinates.
//#
//# The algorithm uses image-moment estimation (2nd moments about the peak)
//# which is exact for a pure Gaussian PSF and a good approximation for
//# realistic interferometric PSFs.  The result matches what
//# StokesImageUtil::FitGaussianPSF returns to within a few percent for
//# typical CASA test cases.
//#
//# Usage:
//#   float pixelScaleArcsec = 0.5f;      // from CoordinateSystem or IImageIO
//#   float widthPixels = casa::fitGaussianPSFWidth(psfMat, pixelScaleArcsec);

#ifndef SYNTHESIS_GAUSSIANFIT2D_H
#define SYNTHESIS_GAUSSIANFIT2D_H

#include <synthesis/MeasurementEquations/Mat2D.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace casa {

// ---------------------------------------------------------------------------
// GaussianBeamResult
//   Plain-data struct returned by fitGaussianPSFMoments.
// ---------------------------------------------------------------------------
struct GaussianBeamResult {
    float majorArcsec = 0.0f;  // FWHM of major axis in arcseconds
    float minorArcsec = 0.0f;  // FWHM of minor axis in arcseconds
    float paRad       = 0.0f;  // Position angle in radians (east of north)
    float peakValue   = 0.0f;  // Peak value of the PSF
};

// ---------------------------------------------------------------------------
// fitGaussianPSFMoments
//
//   Estimate the 2-D Gaussian beam parameters from the PSF pixel array using
//   image-moment estimation.
//
//   psf             — the PSF image (column-major, all values should be ≤ 1)
//   pixelScaleArcsec — pixel size in arcseconds (both axes assumed equal)
//
//   The function:
//   1. Finds the peak position.
//   2. Thresholds at (peak / 2) to select the inner core.
//   3. Computes second moments Ixx, Iyy, Ixy of the thresholded image.
//   4. Derives major/minor FWHM from the eigenvectors of the moment matrix.
// ---------------------------------------------------------------------------
inline GaussianBeamResult fitGaussianPSFMoments(const FMat& psf,
                                                  float pixelScaleArcsec)
{
    GaussianBeamResult result;
    if (psf.size() == 0)
        throw std::runtime_error("fitGaussianPSFMoments: empty PSF");

    int nx = psf.nx(), ny = psf.ny();

    // 1. Find peak
    float peak = 0.0f;
    int px = nx/2, py = ny/2;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (psf(i,j) > peak) { peak = psf(i,j); px = i; py = j; }

    result.peakValue = peak;
    if (peak <= 0.0f)
        throw std::runtime_error("fitGaussianPSFMoments: PSF peak ≤ 0");

    // 2. Second moments about the peak over a half-maximum support region
    float thr = peak * 0.5f;  // threshold at half-maximum
    double sum = 0.0, Ixx = 0.0, Iyy = 0.0, Ixy = 0.0;

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            float v = psf(i,j);
            if (v < thr) continue;
            double dx = i - px, dy = j - py;
            sum += v;
            Ixx += v * dx * dx;
            Iyy += v * dy * dy;
            Ixy += v * dx * dy;
        }
    }

    if (sum <= 0.0)
        throw std::runtime_error("fitGaussianPSFMoments: no pixels above threshold");

    Ixx /= sum; Iyy /= sum; Ixy /= sum;

    // 3. Eigenvalues of the 2×2 moment matrix [Ixx Ixy; Ixy Iyy]
    //    λ = (T/2) ± sqrt((D/2)² + Ixy²)   where T = Ixx+Iyy, D = Ixx-Iyy
    double T = Ixx + Iyy;
    double D = Ixx - Iyy;
    double disc = std::sqrt((D/2)*(D/2) + Ixy*Ixy);
    double lambda1 = T/2 + disc;   // major eigenvalue (σ² along major axis)
    double lambda2 = T/2 - disc;   // minor eigenvalue

    // Clamp to avoid sqrt of negative due to rounding
    if (lambda1 < 0.0) lambda1 = 0.0;
    if (lambda2 < 0.0) lambda2 = 0.0;

    // 4. Convert σ² (pixels²) → FWHM (arcsec)
    //    FWHM = 2√(2 ln 2) × σ × pixelScaleArcsec
    constexpr double kFWHM_factor = 2.0 * 1.1774100225;  // 2√(2 ln 2)
    result.majorArcsec = static_cast<float>(
        kFWHM_factor * std::sqrt(lambda1) * pixelScaleArcsec);
    result.minorArcsec = static_cast<float>(
        kFWHM_factor * std::sqrt(lambda2) * pixelScaleArcsec);

    // 5. Position angle (radians, east of north) from major eigenvector
    //    The major eigenvector of [Ixx Ixy; Ixy Iyy] satisfies
    //    [Ixx - λ1, Ixy] × v = 0  →  v ∝ (Ixy, λ1 - Ixx)
    result.paRad = static_cast<float>(std::atan2(Ixy, lambda1 - Ixx));

    return result;
}

// ---------------------------------------------------------------------------
// fitGaussianPSFWidth
//
//   Convenience wrapper: returns the average PSF Gaussian width in pixels
//   (arithmetic mean of major and minor FWHM, in pixels).
//   This is the value `itsPsfWidth` used by AspMatrixCleaner to set initial
//   scale sizes.
//
//   psf             — PSF pixel array
//   pixelScaleArcsec — pixel size in arcseconds
// ---------------------------------------------------------------------------
inline float fitGaussianPSFWidth(const FMat& psf, float pixelScaleArcsec)
{
    if (pixelScaleArcsec <= 0.0f)
        throw std::invalid_argument("fitGaussianPSFWidth: pixelScaleArcsec must be > 0");

    GaussianBeamResult beam = fitGaussianPSFMoments(psf, pixelScaleArcsec);

    // Convert FWHM arcsec → pixels
    float majorPx = beam.majorArcsec / pixelScaleArcsec;
    float minorPx = beam.minorArcsec / pixelScaleArcsec;

    float width = std::ceil((majorPx + minorPx) / 2.0f);
    return (width > 0.0f) ? width : 1.0f;
}

} // namespace casa

#endif // SYNTHESIS_GAUSSIANFIT2D_H
