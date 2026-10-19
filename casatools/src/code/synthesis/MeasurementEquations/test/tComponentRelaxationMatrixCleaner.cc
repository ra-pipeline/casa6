#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>
#include <synthesis/MeasurementEquations/PointComponentOptimizer.h>
#include <synthesis/MeasurementEquations/lbfgs/optimization.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>

#include <algorithm>
#include <cmath>
#include <iostream>

using namespace casacore;
using namespace casa;

namespace {

class TestableCleaner : public ComponentRelaxationMatrixCleaner
{
public:
  bool relax(Matrix<Float>& model, const Matrix<Float>& modelAtStart)
  {
    return relaxMinorCycleComponents(model, modelAtStart);
  }

  Matrix<Float> convolve(const Matrix<Float>& image)
  {
    return convolveWithPsf(image);
  }

  Int runHogbom(Matrix<Float>& model)
  {
    return runHogbomMinorCycle(model);
  }

  Matrix<Float> pointResponse(const IPosition& shape)
  {
    return relaxationPointResponse(shape);
  }

  Matrix<Float> directConvolve(const Matrix<Float>& image,
                               const Matrix<Float>& response)
  {
    return PointComponentOptimizer::convolveComponentsDirect(image, response);
  }

  Matrix<Float> adaptiveConvolve(const Matrix<Float>& image,
                                 const Matrix<Float>& response)
  {
    return PointComponentOptimizer::convolveComponents(
        image, response,
        [this](const Matrix<Float>& input) { return convolve(input); });
  }

  Bool useDirect(uInt64 imagePixels, uInt64 occupiedPixels)
  {
    return PointComponentOptimizer::preferDirectConvolution(
        imagePixels, occupiedPixels);
  }

};

void addBilinearPoint(Matrix<Float>& image, Double flux, Double x, Double y)
{
  const Int x0 = Int(std::floor(x));
  const Int y0 = Int(std::floor(y));
  const Double dx = x - x0;
  const Double dy = y - y0;
  image(x0, y0) += Float(flux * (1.0 - dx) * (1.0 - dy));
  image(x0 + 1, y0) += Float(flux * dx * (1.0 - dy));
  image(x0, y0 + 1) += Float(flux * (1.0 - dx) * dy);
  image(x0 + 1, y0 + 1) += Float(flux * dx * dy);
}

Double squaredNorm(const Matrix<Float>& image)
{
  Double result = 0.0;
  for (auto it = image.begin(); it != image.end(); ++it)
    result += Double(*it) * Double(*it);
  return result;
}

} // namespace

int main()
{
  try {
    const IPosition shape(2, 32, 32);
    Matrix<Float> psf(shape, 0.0f);
    for (Int y = 0; y < shape(1); ++y) {
      for (Int x = 0; x < shape(0); ++x) {
        const Double dx = x - shape(0) / 2;
        const Double dy = y - shape(1) / 2;
        psf(x, y) = Float(std::exp(-(dx * dx + dy * dy) / 8.0));
      }
    }

    TestableCleaner cleaner;
    cleaner.setPsf(psf);
    cleaner.setRelaxationControl(1.0f, 16, 0.0f);

    Matrix<Float> truth(shape, 0.0f);
    addBilinearPoint(truth, 1.0, 16.30, 15.65);
    const Matrix<Float> dirty = cleaner.convolve(truth);

    // Direct shifted-PSF accumulation must retain the FFT convolution's
    // circular centering and edge behavior.
    const Matrix<Float> response = cleaner.pointResponse(shape);
    Matrix<Float> sparse(shape, 0.0f);
    sparse(16, 16) = 0.75f;
    sparse(2, 30) = 0.25f;
    const Matrix<Float> fftSparse = cleaner.convolve(sparse);
    AlwaysAssertExit(max(abs(cleaner.directConvolve(sparse, response)
                             - fftSparse)) < 1.0e-5f);
    AlwaysAssertExit(max(abs(cleaner.adaptiveConvolve(sparse, response)
                             - fftSparse)) < 1.0e-5f);
    AlwaysAssertExit(cleaner.useDirect(shape.product(), 2));
    AlwaysAssertExit(cleaner.useDirect(shape.product(), 20));
    AlwaysAssertExit(!cleaner.useDirect(shape.product(), 21));
    AlwaysAssertExit(!cleaner.useDirect(shape.product(), 100));
    AlwaysAssertExit(cleaner.useDirect(512u * 512u, 10));
    AlwaysAssertExit(!cleaner.useDirect(512u * 512u, 11));
    Matrix<Float> denseComponents(shape, 0.0f);
    for (Int pixel = 0; pixel < 100; ++pixel)
      denseComponents(pixel % shape(0), pixel / shape(0)) = 0.01f;
    AlwaysAssertExit(max(abs(cleaner.adaptiveConvolve(
        denseComponents, response) - cleaner.convolve(denseComponents)))
        < 1.0e-5f);

    Matrix<Float> modelAtStart(shape, 0.0f);
    Matrix<Float> model(shape, 0.0f);
    model(16, 16) = 1.0f;
    const Matrix<Float> initialResidual = dirty - cleaner.convolve(model);
    cleaner.setDirty(initialResidual);
    const Double initialObjective = squaredNorm(initialResidual);

    const Bool accepted = cleaner.relax(model, modelAtStart);
    AlwaysAssertExit(accepted);
    const Double finalResidualNorm = squaredNorm(cleaner.getterResidual());
    AlwaysAssertExit(finalResidualNorm < initialObjective);
    AlwaysAssertExit(std::abs(sum(model) - 1.0f) < 1.0e-2f);

    // The analytic optimization is deterministic for identical inputs.
    TestableCleaner repeatedCleaner;
    repeatedCleaner.setPsf(psf);
    repeatedCleaner.setRelaxationControl(1.0f, 16, 0.0f);
    repeatedCleaner.setDirty(initialResidual);
    Matrix<Float> repeatedModel(shape, 0.0f);
    repeatedModel(16, 16) = 1.0f;
    AlwaysAssertExit(repeatedCleaner.relax(repeatedModel, modelAtStart));
    AlwaysAssertExit(max(abs(repeatedModel - model)) < 1.0e-7f);

    // A deliberately impossible minimum improvement must reject the result
    // without modifying either the minor-cycle model or residual.
    TestableCleaner rejectingCleaner;
    rejectingCleaner.setPsf(psf);
    rejectingCleaner.setRelaxationControl(1.0f, 16, 1.0f);
    rejectingCleaner.setDirty(initialResidual);
    Matrix<Float> rejectedModel(shape, 0.0f);
    rejectedModel(16, 16) = 1.0f;
    AlwaysAssertExit(!rejectingCleaner.relax(rejectedModel, modelAtStart));
    Matrix<Float> expectedModel(shape, 0.0f);
    expectedModel(16, 16) = 1.0f;
    AlwaysAssertExit(max(abs(rejectedModel - expectedModel)) == 0.0f);
    AlwaysAssertExit(max(abs(rejectingCleaner.getterResidual()
                             - initialResidual)) == 0.0f);

    // The shared optimizer also preserves negative seed signs for absorption
    // components used by spectralhogbom.
    Matrix<Float> negativeTruth(shape, 0.0f);
    addBilinearPoint(negativeTruth, -1.0, 15.7, 16.35);
    const Matrix<Float> negativeDirty = cleaner.convolve(negativeTruth);
    std::vector<PointComponentOptimizer::Component> negativeSeed{
        {-1.0, 16.0, 16.0}};
    Matrix<Float> negativeSeedImage(shape, 0.0f);
    PointComponentOptimizer::render(negativeSeed, negativeSeedImage);
    const Matrix<Float> negativeResidual =
        negativeDirty - cleaner.convolve(negativeSeedImage);
    PointComponentOptimizer pointOptimizer;
    const auto negativeResult = pointOptimizer.optimize(
        negativeResidual, negativeSeed, 1.0, 0.0,
        [&cleaner](const Matrix<Float>& image) {
          return cleaner.convolve(image);
        });
    AlwaysAssertExit(negativeResult.accepted);
    AlwaysAssertExit(negativeResult.components[0].flux < 0.0);
    AlwaysAssertExit(negativeResult.finalResidualNorm
                     < negativeResult.initialResidualNorm);

    // A zero position radius is the amplitude-only mode used when
    // spectralhogbom is called with relaxpositions=false.  The optimizer must
    // improve the flux without moving the coarse-grid component at all.
    Matrix<Float> fixedTruth(shape, 0.0f);
    fixedTruth(16, 16) = 1.0f;
    const Matrix<Float> fixedDirty = cleaner.convolve(fixedTruth);
    std::vector<PointComponentOptimizer::Component> fixedSeed{
        {0.4, 16.0, 16.0}};
    Matrix<Float> fixedSeedImage(shape, 0.0f);
    PointComponentOptimizer::render(fixedSeed, fixedSeedImage);
    const Matrix<Float> fixedResidual =
        fixedDirty - cleaner.convolve(fixedSeedImage);
    const auto fixedResult = pointOptimizer.optimize(
        fixedResidual, fixedSeed, 0.0, 0.0,
        [&cleaner](const Matrix<Float>& image) {
          return cleaner.convolve(image);
        });
    AlwaysAssertExit(fixedResult.accepted);
    AlwaysAssertExit(fixedResult.components[0].x == fixedSeed[0].x);
    AlwaysAssertExit(fixedResult.components[0].y == fixedSeed[0].y);
    AlwaysAssertExit(std::abs(fixedResult.components[0].flux - 1.0) < 1.0e-4);
    AlwaysAssertExit(fixedResult.finalResidualNorm
                     < fixedResult.initialResidualNorm);

    // Exercise the end-to-end minor-cycle entry used by
    // ComponentRelaxationMatrixCleaner::aspclean().  This specifically
    // verifies that MatrixCleaner::setscales() allocates the point-scale
    // image before indexing it.
    TestableCleaner hogbomCleaner;
    hogbomCleaner.setPsf(psf);
    hogbomCleaner.setUserLargestScale(0);
    hogbomCleaner.setInitScaleXfrs(4.0f);
    Matrix<Float> mask(shape, 1.0f);
    AlwaysAssertExit(hogbomCleaner.setInitScaleMasks(mask));
    hogbomCleaner.ignoreCenterBox(true);
    Matrix<Float> hogbomResidual(dirty.copy());
    hogbomCleaner.setDirty(hogbomResidual);
    hogbomCleaner.setaspcontrol(
        5, 0.1f, Quantity(0.0, "Jy"), Quantity(0.0, "%"));
    const Double hogbomInitialNorm = squaredNorm(hogbomResidual);
    Matrix<Float> storedHogbomModel(shape, 0.0f);
    Matrix<Float> hogbomModel;
    hogbomModel.reference(storedHogbomModel);
    hogbomCleaner.aspclean(hogbomModel);
    AlwaysAssertExit(sum(storedHogbomModel) > 0.0f);
    AlwaysAssertExit(squaredNorm(hogbomCleaner.getterResidual())
                     < hogbomInitialNorm);
    Matrix<Float> centeredPoint(shape, 0.0f);
    centeredPoint(shape(0) / 2, shape(1) / 2) = 1.0f;
    AlwaysAssertExit(max(abs(hogbomCleaner.pointResponse(shape)
                             - hogbomCleaner.convolve(centeredPoint)))
                     < 1.0e-6f);

    std::cout << "Component relaxation test passed: "
              << initialObjective << " -> " << finalResidualNorm << std::endl;
    return 0;
  }
  catch (const alglib::ap_error& error) {
    std::cerr << error.msg << std::endl;
    return 1;
  }
  catch (const std::exception& error) {
    std::cerr << error.what() << std::endl;
    return 1;
  }
}
