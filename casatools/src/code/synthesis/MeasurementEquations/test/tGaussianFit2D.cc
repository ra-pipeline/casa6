//# tGaussianFit2D.cc: Tests for casacore-free Gaussian PSF width estimation

#include <synthesis/MeasurementEquations/GaussianFit2D.h>
#include <synthesis/MeasurementEquations/Mat2D.h>

#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace casa;

static FMat makeGaussian(int nx, int ny, float cx, float cy, float sigma)
{
    FMat g(nx, ny, 0.0f);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            float dx = i - cx, dy = j - cy;
            g(i, j) = std::exp(-(dx*dx + dy*dy) / (2.0f * sigma * sigma));
        }
    return g;
}

static void test_fit_width_matches_sigma()
{
    std::cout << "test_fit_width_matches_sigma ... ";
    const int N = 128;
    const float sigma = 4.0f;
    const float pixelScale = 0.5f;  // arcsec/pixel
    FMat psf = makeGaussian(N, N, N/2.0f, N/2.0f, sigma);

    float widthPx = fitGaussianPSFWidth(psf, pixelScale);
    // Width should be within a reasonable factor of sigma (moment estimator on grid)
    if (widthPx < sigma || widthPx > 4.0f * sigma)
        throw std::runtime_error("widthPx=" + std::to_string(widthPx) +
                                 " outside [" + std::to_string(sigma) + ", " +
                                 std::to_string(4.0f*sigma) + "]");
    std::cout << "PASS  (widthPx=" << widthPx << " sigma=" << sigma << ")\n";
}

static void test_moments_finite()
{
    std::cout << "test_moments_finite ... ";
    FMat psf = makeGaussian(64, 64, 32.0f, 32.0f, 3.0f);
    GaussianBeamResult beam = fitGaussianPSFMoments(psf, 1.0f);
    if (!std::isfinite(beam.majorArcsec) || !std::isfinite(beam.minorArcsec))
        throw std::runtime_error("non-finite beam result");
    if (beam.majorArcsec <= 0.0f || beam.minorArcsec <= 0.0f)
        throw std::runtime_error("non-positive beam axes");
    std::cout << "PASS  (major=" << beam.majorArcsec << " minor=" << beam.minorArcsec << ")\n";
}

static void test_empty_psf_throws()
{
    std::cout << "test_empty_psf_throws ... ";
    FMat empty;
    bool threw = false;
    try { fitGaussianPSFWidth(empty, 1.0f); }
    catch (const std::runtime_error&) { threw = true; }
    if (!threw) throw std::runtime_error("expected exception for empty PSF");
    std::cout << "PASS\n";
}

int main()
{
    try {
        test_fit_width_matches_sigma();
        test_moments_finite();
        test_empty_psf_throws();
        std::cout << "\ntGaussianFit2D: all tests PASSED\n";
        return 0;
    }
    catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
