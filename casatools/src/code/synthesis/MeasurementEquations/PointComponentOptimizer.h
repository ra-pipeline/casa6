//# PointComponentOptimizer.h: shared sub-pixel point-component optimization
#ifndef SYNTHESIS_POINTCOMPONENTOPTIMIZER_H
#define SYNTHESIS_POINTCOMPONENTOPTIMIZER_H

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/BasicSL/String.h>
#include <synthesis/MeasurementEquations/lbfgs/optimization.h>

#include <functional>
#include <vector>

namespace casa {

// Jointly fit point-component amplitudes and sub-pixel positions against an
// image-plane residual.  The expensive forward operator is evaluated only for
// setup and final validation; MINBLEIC callbacks use precomputed correlations.
class PointComponentOptimizer {
public:
  struct Component {
    casacore::Double flux;
    casacore::Double x;
    casacore::Double y;
  };

  struct Result {
    bool accepted = false;
    std::vector<Component> components;
    casacore::Matrix<casacore::Float> selectedModel;
    casacore::Matrix<casacore::Float> fittedModel;
    casacore::Matrix<casacore::Float> residual;
    casacore::Double initialObjective = 0.0;
    casacore::Double finalObjective = 0.0;
    casacore::Double initialResidualNorm = 0.0;
    casacore::Double finalResidualNorm = 0.0;
    casacore::Double dataImprovement = 0.0;
    casacore::Int iterations = 0;
    casacore::Int evaluations = 0;
  };

  using Convolver = std::function<casacore::Matrix<casacore::Float>(
      const casacore::Matrix<casacore::Float>&)>;

  Result optimize(const casacore::Matrix<casacore::Float>& currentResidual,
      const std::vector<Component>& components,
      casacore::Double constraintRadiusPixels,
      casacore::Double minimumImprovement,
      const Convolver& convolve,
      casacore::Int maximumIterations = 10000,
      const casacore::Matrix<casacore::Float>* pointResponse = nullptr) const;

  static void render(const std::vector<Component>& components,
      casacore::Matrix<casacore::Float>& image);

  // Component images are sparse. Choose between accumulating shifted point
  // responses and the supplied full-image convolution independently for each
  // rendered model.
  static casacore::Bool preferDirectConvolution(
      casacore::uInt64 imagePixels, casacore::uInt64 occupiedPixels);
  static casacore::Matrix<casacore::Float> convolveComponentsDirect(
      const casacore::Matrix<casacore::Float>& components,
      const casacore::Matrix<casacore::Float>& pointResponse);
  static casacore::Matrix<casacore::Float> convolveComponents(
      const casacore::Matrix<casacore::Float>& components,
      const casacore::Matrix<casacore::Float>& pointResponse,
      const Convolver& convolve);

private:
  struct ObjectiveContext {
    casacore::Matrix<casacore::Float> residualPsfCorrelation;
    casacore::Matrix<casacore::Float> psfAutocorrelation;
    casacore::Double baseResidualNorm;
    casacore::Int nx;
    casacore::Int ny;
  };

  static void objectiveGradient(const alglib::real_1d_array& x,
      double& value, alglib::real_1d_array& gradient, void* ptr);
  static double evaluate(const alglib::real_1d_array& x,
      const ObjectiveContext& context,
      alglib::real_1d_array* gradient = nullptr);
  static casacore::Matrix<casacore::Float> correlate(
      const casacore::Matrix<casacore::Float>& left,
      const casacore::Matrix<casacore::Float>& right);
  static casacore::Double squaredNorm(
      const casacore::Matrix<casacore::Float>& image);
};

} // namespace casa
#endif
