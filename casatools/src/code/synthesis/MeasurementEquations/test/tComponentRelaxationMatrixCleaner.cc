#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>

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
    cleaner.setRelaxationControl(1.0f, 16, 50, true);

    Matrix<Float> truth(shape, 0.0f);
    addBilinearPoint(truth, 1.0, 16.30, 15.65);
    const Matrix<Float> dirty = cleaner.convolve(truth);

    Matrix<Float> modelAtStart(shape, 0.0f);
    Matrix<Float> model(shape, 0.0f);
    model(16, 16) = 1.0f;
    const Matrix<Float> initialResidual = dirty - cleaner.convolve(model);
    cleaner.setDirty(initialResidual);
    const Double initialObjective = squaredNorm(initialResidual);

    AlwaysAssertExit(cleaner.relax(model, modelAtStart));
    AlwaysAssertExit(cleaner.lastRelaxationAccepted());
    AlwaysAssertExit(cleaner.lastFinalObjective() < cleaner.lastInitialObjective());
    AlwaysAssertExit(squaredNorm(cleaner.getterResidual()) < initialObjective);
    AlwaysAssertExit(std::abs(sum(model) - 1.0f) < 1.0e-2f);

    std::cout << "Component relaxation test passed: "
              << cleaner.lastInitialObjective() << " -> "
              << cleaner.lastFinalObjective() << std::endl;
    return 0;
  }
  catch (const std::exception& error) {
    std::cerr << error.what() << std::endl;
    return 1;
  }
}
