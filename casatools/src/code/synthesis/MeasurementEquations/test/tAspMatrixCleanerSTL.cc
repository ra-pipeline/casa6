//# tAspMatrixCleanerSTL.cc: Tests for casacore-free AspMatrixCleanerSTL
//#
//# Mirrors tAspMatrixCleaner.cc using FMat and AspMatrixCleanerSTL.

#include <synthesis/MeasurementEquations/AspMatrixCleanerSTL.h>
#include <synthesis/MeasurementEquations/Mat2D.h>

#include <cmath>
#include <iostream>
#include <vector>
#include <limits>
#include <memory>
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

static FMat makeDirty(const FMat& psf, float amplitude, float noise)
{
    FMat dirty = psf;
    for (size_t k = 0; k < dirty.size(); ++k)
        dirty.data()[k] *= amplitude;
    srand(42);
    for (int j = 0; j < psf.ny(); ++j)
        for (int i = 0; i < psf.nx(); ++i)
            dirty(i, j) += noise * (static_cast<float>(rand()) / RAND_MAX - 0.5f) * 2.0f;
    return dirty;
}

static float maxAbs(const FMat& m)
{
    float mx = 0.0f;
    for (float v : m) mx = std::max(mx, std::abs(v));
    return mx;
}

static void setupCleaner(AspMatrixCleanerSTL& cleaner,
                         const FMat& psf,
                         const FMat& dirty,
                         float psfWidth = 3.0f)
{
    FMat tempPsf = psf;
    cleaner.setPsf(tempPsf);
    cleaner.setInitScaleXfrs(psfWidth);
    cleaner.ignoreCenterBox(true);

    FMat mask(dirty.nx(), dirty.ny(), 1.0f);
    cleaner.setInitScaleMasks(mask);

    FMat tempDirty = dirty;
    cleaner.setDirty(tempDirty);

    std::vector<float> scaleSizes = cleaner.getActiveSetAspen();
    scaleSizes.push_back(0.0f);
    cleaner.defineAspScales(scaleSizes);
}

static void test_aspclean_reduces_peak()
{
    std::cout << "test_aspclean_reduces_peak ... ";
    const int N = 128;
    const float psfWidth = 3.0f;
    FMat psf   = makeGaussian(N, N, N/2.0f, N/2.0f, psfWidth);
    FMat dirty = makeDirty(psf, 1.0f, 0.005f);

    float peakBefore = maxAbs(dirty);

    AspMatrixCleanerSTL cleaner;
    cleaner.setFusedThreshold(0.0f);
    setupCleaner(cleaner, psf, dirty, psfWidth);

    cleaner.setaspcontrol(0, 0, 0.0f, 0.0f);

    FMat dirtyRef = dirty;
    cleaner.setDirty(dirtyRef);
    auto aspScales = cleaner.getActiveSetAspen();
    cleaner.defineAspScales(aspScales);

    cleaner.setaspcontrol(200, 0.1f, 0.05f, 0.0f);

    FMat model(N, N, 0.0f);
    cleaner.startingIteration(0);
    int retval = cleaner.aspclean(model);

    float peakAfter = cleaner.getterPeakResidual();

    if (!std::isfinite(peakAfter)) throw std::runtime_error("peakAfter not finite");
    if (peakAfter < 0.0f) throw std::runtime_error("peakAfter negative");
    if (peakAfter >= peakBefore) throw std::runtime_error("peak did not decrease");
    if (retval < -3) throw std::runtime_error("invalid retval");

    std::cout << "PASS  (peakBefore=" << peakBefore
              << " peakAfter=" << peakAfter
              << " iters=" << cleaner.numberIterations()
              << " retval=" << retval << ")\n";
}

static void test_residual_shape()
{
    std::cout << "test_residual_shape ... ";
    const int N = 64;
    const float psfWidth = 3.0f;
    FMat psf   = makeGaussian(N, N, N/2.0f, N/2.0f, psfWidth);
    FMat dirty = makeDirty(psf, 1.0f, 0.005f);

    AspMatrixCleanerSTL cleaner;
    setupCleaner(cleaner, psf, dirty, psfWidth);

    cleaner.setaspcontrol(0, 0, 0.0f, 0.0f);
    FMat dirtyRef = dirty;
    cleaner.setDirty(dirtyRef);

    cleaner.setaspcontrol(50, 0.1f, 0.1f, 0.0f);

    FMat model(N, N, 0.0f);
    cleaner.startingIteration(0);
    cleaner.aspclean(model);

    FMat residual = cleaner.getterResidual();
    if (residual.nx() != N || residual.ny() != N)
        throw std::runtime_error("residual shape mismatch");

    std::cout << "PASS  (shape=" << N << "x" << N << ")\n";
}

static void test_active_set_aspen()
{
    std::cout << "test_active_set_aspen ... ";
    const int N = 64;
    const float psfWidth = 3.0f;
    FMat psf   = makeGaussian(N, N, N/2.0f, N/2.0f, psfWidth);
    FMat dirty = makeDirty(psf, 1.0f, 0.005f);

    AspMatrixCleanerSTL cleaner;
    FMat tempPsf = psf;
    cleaner.setPsf(tempPsf);
    cleaner.setInitScaleXfrs(psfWidth);

    FMat mask(dirty.nx(), dirty.ny(), 1.0f);
    cleaner.setInitScaleMasks(mask);

    FMat tempDirty = dirty;
    cleaner.setDirty(tempDirty);

    std::vector<float> scaleSizes = cleaner.getActiveSetAspen();
    for (float s : scaleSizes)
        if (s < 0.0f) throw std::runtime_error("negative scale size");

    std::cout << "PASS  (nScales=" << scaleSizes.size() << ")\n";
}

int main(int /*argc*/, char** /*argv*/)
{
    try {
        test_aspclean_reduces_peak();
        test_residual_shape();
        test_active_set_aspen();

        std::cout << "\ntAspMatrixCleanerSTL: all tests PASSED\n";
        return 0;
    }
    catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
