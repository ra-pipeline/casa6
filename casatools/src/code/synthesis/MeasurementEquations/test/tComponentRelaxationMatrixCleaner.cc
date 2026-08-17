#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>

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

Double peakAbsolute(const Matrix<Float>& image)
{
  Double result = 0.0;
  for (auto it = image.begin(); it != image.end(); ++it)
    result = std::max(result, std::abs(Double(*it)));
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
    cleaner.setRelaxationControl(
        1.0f, 16, 25, true, 5, 0, -1.0f, 0.7f, 0.25f, 14844,
        "l2", false, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0, 0.5f);

    Matrix<Float> truth(shape, 0.0f);
    addBilinearPoint(truth, 1.0, 16.30, 15.65);
    const Matrix<Float> dirty = cleaner.convolve(truth);

    Matrix<Float> modelAtStart(shape, 0.0f);
    Matrix<Float> model(shape, 0.0f);
    model(16, 16) = 1.0f;
    const Matrix<Float> initialResidual = dirty - cleaner.convolve(model);
    cleaner.setDirty(initialResidual);
    const Double initialObjective = squaredNorm(initialResidual);

    const Bool accepted = cleaner.relax(model, modelAtStart);
    AlwaysAssertExit(accepted);
    AlwaysAssertExit(cleaner.lastRelaxationAccepted());
    AlwaysAssertExit(std::abs(cleaner.lastInitialObjective() - initialObjective)
                     < 1.0e-5);
    AlwaysAssertExit(std::abs(cleaner.lastInitialResidualNorm()
                              - initialObjective) < 1.0e-5);
    AlwaysAssertExit(cleaner.lastFinalObjective() < cleaner.lastInitialObjective());
    const Double finalResidualNorm = squaredNorm(cleaner.getterResidual());
    AlwaysAssertExit(finalResidualNorm < initialObjective);
    AlwaysAssertExit(std::abs(finalResidualNorm - cleaner.lastFinalObjective())
                     < 1.0e-5);
    AlwaysAssertExit(std::abs(finalResidualNorm
                              - cleaner.lastFinalResidualNorm()) < 1.0e-5);
    AlwaysAssertExit(cleaner.lastOptimizerEvaluations() < 100);
    AlwaysAssertExit(std::abs(sum(model) - 1.0f) < 1.0e-2f);

    // The bounded random walks must be reproducible for identical inputs.
    TestableCleaner repeatedCleaner;
    repeatedCleaner.setPsf(psf);
    repeatedCleaner.setRelaxationControl(
        1.0f, 16, 25, true, 5, 0, -1.0f, 0.7f, 0.25f, 14844,
        "l2", false, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0, 0.5f);
    repeatedCleaner.setDirty(initialResidual);
    Matrix<Float> repeatedModel(shape, 0.0f);
    repeatedModel(16, 16) = 1.0f;
    AlwaysAssertExit(repeatedCleaner.relax(repeatedModel, modelAtStart));
    AlwaysAssertExit(max(abs(repeatedModel - model)) < 1.0e-7f);

    // Dimensionless amplitude and position penalties are included in the
    // optimizer objective while acceptance is checked against the actual
    // post-convolution residual.
    TestableCleaner regularizedCleaner;
    regularizedCleaner.setPsf(psf);
    regularizedCleaner.setRelaxationControl(
        1.0f, 16, 25, true, 5, 0, -1.0f, 0.7f, 0.25f, 14844,
        "l2", false, 0.1f, 0.1f, 0.01f, 0.0f, 0.0f, 0, 0.5f);
    regularizedCleaner.setDirty(initialResidual);
    Matrix<Float> regularizedModel(shape, 0.0f);
    regularizedModel(16, 16) = 1.0f;
    AlwaysAssertExit(
        regularizedCleaner.relax(regularizedModel, modelAtStart));
    AlwaysAssertExit(regularizedCleaner.lastFinalResidualNorm()
                     < regularizedCleaner.lastInitialResidualNorm());
    AlwaysAssertExit(regularizedCleaner.lastFinalObjective()
                     > regularizedCleaner.lastFinalResidualNorm());

    // The unguarded fit above reduces L2 while increasing normalized
    // first-difference energy.  A unit roughness ratio must reject it and
    // leave both the minor-cycle model and residual untouched.
    TestableCleaner guardedCleaner;
    guardedCleaner.setPsf(psf);
    guardedCleaner.setRelaxationControl(
        1.0f, 16, 25, true, 5, 3, -1.0f, 0.7f, 0.25f, 14844,
        "l2", false, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0, 0.5f);
    guardedCleaner.setDirty(initialResidual);
    Matrix<Float> guardedModel(shape, 0.0f);
    guardedModel(16, 16) = 1.0f;
    AlwaysAssertExit(
        !guardedCleaner.relax(guardedModel, modelAtStart));
    AlwaysAssertExit(!guardedCleaner.lastRelaxationAccepted());
    Matrix<Float> expectedGuardedModel(shape, 0.0f);
    expectedGuardedModel(16, 16) = 1.0f;
    AlwaysAssertExit(max(abs(guardedModel - expectedGuardedModel)) == 0.0f);
    AlwaysAssertExit(max(abs(guardedCleaner.getterResidual()
                             - initialResidual)) == 0.0f);

    // Backtracking must salvage a guarded optimization by accepting the
    // largest interpolated step that passes the true-residual checks.
    TestableCleaner backtrackingCleaner;
    backtrackingCleaner.setPsf(psf);
    backtrackingCleaner.setRelaxationControl(
        1.0f, 16, 25, true, 5, 3, -1.0f, 0.7f, 0.25f, 14844,
        "l2", false, 0.0f, 0.0f, 0.0f, 0.0f, 1.5f, 4, 0.5f);
    backtrackingCleaner.setDirty(initialResidual);
    Matrix<Float> backtrackingModel(shape, 0.0f);
    backtrackingModel(16, 16) = 1.0f;
    AlwaysAssertExit(
        backtrackingCleaner.relax(backtrackingModel, modelAtStart));
    AlwaysAssertExit(backtrackingCleaner.lastRelaxationAccepted());
    AlwaysAssertExit(backtrackingCleaner.lastAcceptedStepFraction() > 0.0);
    AlwaysAssertExit(backtrackingCleaner.lastAcceptedStepFraction() < 1.0);
    AlwaysAssertExit(backtrackingCleaner.lastFinalResidualNorm()
                     < backtrackingCleaner.lastInitialResidualNorm());

    // With fixed flux enabled, relaxation may move the component but must not
    // change the amplitude supplied by the minor cycle.
    TestableCleaner fixedFluxCleaner;
    fixedFluxCleaner.setPsf(psf);
    fixedFluxCleaner.setRelaxationControl(
        1.0f, 16, 25, true, 5, 0, -1.0f, 0.7f, 0.25f, 14844,
        "l2", true, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0, 0.5f);
    Matrix<Float> fixedFluxModel(shape, 0.0f);
    fixedFluxModel(16, 16) = 0.8f;
    fixedFluxCleaner.setDirty(
        dirty - fixedFluxCleaner.convolve(fixedFluxModel));
    AlwaysAssertExit(fixedFluxCleaner.relax(fixedFluxModel, modelAtStart));
    AlwaysAssertExit(std::abs(sum(fixedFluxModel) - 0.8f) < 1.0e-6f);
    AlwaysAssertExit(fixedFluxCleaner.lastFinalObjective()
                     < fixedFluxCleaner.lastInitialObjective());

    // Exercise the nonsmooth peak-residual objective and the no-walk
    // shortcut.  A constraint radius of 0.5 means half one fitted beam FWHM.
    TestableCleaner peakCleaner;
    peakCleaner.setPsf(psf);
    peakCleaner.setRelaxationControl(
        0.5f, 16, 25, true, 5, 0, -1.0f, 0.7f, 0.25f, 14844,
        "peak", false, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0, 0.5f);
    peakCleaner.setDirty(initialResidual);
    Matrix<Float> peakModel(shape, 0.0f);
    peakModel(16, 16) = 1.0f;
    AlwaysAssertExit(peakCleaner.relax(peakModel, modelAtStart));
    AlwaysAssertExit(peakCleaner.lastFinalObjective()
                     < peakCleaner.lastInitialObjective());
    AlwaysAssertExit(std::abs(
        peakAbsolute(peakCleaner.getterResidual())
        - peakCleaner.lastFinalObjective()) < 1.0e-5);
    AlwaysAssertExit(std::abs(
        squaredNorm(peakCleaner.getterResidual())
        - peakCleaner.lastFinalResidualNorm()) < 1.0e-5);
    AlwaysAssertExit(std::abs(
        peakCleaner.lastInitialResidualNorm() - initialObjective) < 1.0e-5);
    AlwaysAssertExit(peakCleaner.lastOptimizerIterations() <= 25);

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
    Matrix<Float> storedHogbomModel(shape, 0.0f);
    Matrix<Float> hogbomModel;
    hogbomModel.reference(storedHogbomModel);
    hogbomCleaner.aspclean(hogbomModel);
    AlwaysAssertExit(sum(storedHogbomModel) > 0.0f);
    AlwaysAssertExit(hogbomCleaner.lastRelaxationAccepted());

    std::cout << "Component relaxation test passed: "
              << cleaner.lastInitialObjective() << " -> "
              << cleaner.lastFinalObjective() << std::endl;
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
