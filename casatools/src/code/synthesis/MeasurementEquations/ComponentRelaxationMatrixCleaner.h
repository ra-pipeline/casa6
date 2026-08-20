//# ComponentRelaxationMatrixCleaner.h: terminal Högbom component relaxation
#ifndef SYNTHESIS_COMPONENTRELAXATIONMATRIXCLEANER_H
#define SYNTHESIS_COMPONENTRELAXATIONMATRIXCLEANER_H

#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>
#include <synthesis/MeasurementEquations/lbfgs/optimization.h>

namespace casa {

// Experimental Asp-CLEAN-derived cleaner. The minor cycle is constrained to
// scale-zero components and its newly added components are jointly relaxed
// once, immediately before returning to the major cycle.
class ComponentRelaxationMatrixCleaner : public AspMatrixCleaner
{
public:
  ComponentRelaxationMatrixCleaner();
  ~ComponentRelaxationMatrixCleaner() override = default;

  std::vector<casacore::Float> getActiveSetAspen() override;
  casacore::Int aspclean(
      casacore::Matrix<casacore::Float>& model,
      casacore::Bool doPlotProgress=false) override;

  // Start relaxation for strongly compressible component sets, or delay it
  // until ordinary Högbom stalls. This is enabled by the component-relaxation
  // imaging algorithm; direct cleaner users and focused unit tests retain the
  // single-cycle behavior.
  void setAdaptiveRelaxationStart(casacore::Bool enabled,
      casacore::Float rapidProgressRmsRatio = 0.25f,
      casacore::Float stalledProgressRmsRatio = 0.78f,
      casacore::Int rmsNormalizationIterations = 100) {
    itsAdaptiveRelaxationStart = enabled;
    itsRelaxationActivated = !enabled;
    itsRapidProgressRmsRatio = rapidProgressRmsRatio;
    itsStalledProgressRmsRatio = stalledProgressRmsRatio;
    itsRmsNormalizationIterations = rmsNormalizationIterations;
  }

  void setRelaxationControl(casacore::Float constraintRadiusBeams,
      casacore::Int maxActiveComponents = 100,
      casacore::Int maxOptimizerIterations = 12,
      casacore::Bool positiveFlux = true,
      casacore::Int optimizerBlockIterations = 5,
      casacore::Int randomWalkSteps = 0,
      casacore::Float randomWalkRadiusPixels = -1.0f,
      casacore::Float randomWalkCooling = 0.7f,
      casacore::Float movedComponentFraction = 0.25f,
      casacore::Int randomSeed = 14844,
      const casacore::String& objective = "l2",
      casacore::Bool fixedFlux = false,
      casacore::Float amplitudeRegularization = 0.1f,
      casacore::Float positionRegularization = 0.1f,
      casacore::Float minimumImprovement = 0.001f,
      casacore::Float maximumPeakRatio = 0.0f,
      casacore::Float maximumRoughnessRatio = 0.0f,
      casacore::Int backtrackSteps = 4,
      casacore::Float backtrackFactor = 0.5f);

  casacore::Bool lastRelaxationAccepted() const { return itsLastAccepted; }
  casacore::Double lastInitialObjective() const { return itsLastInitialObjective; }
  casacore::Double lastFinalObjective() const { return itsLastFinalObjective; }
  casacore::Double lastInitialResidualNorm() const {
    return itsLastInitialResidualNorm;
  }
  casacore::Double lastFinalResidualNorm() const {
    return itsLastFinalResidualNorm;
  }
  casacore::Int lastOptimizerIterations() const { return itsLastOptimizerIterations; }
  casacore::Int lastOptimizerEvaluations() const { return itsLastOptimizerEvaluations; }
  casacore::Double lastAcceptedStepFraction() const {
    return itsLastAcceptedStepFraction;
  }

protected:
  bool relaxMinorCycleComponents(
      casacore::Matrix<casacore::Float>& model,
      const casacore::Matrix<casacore::Float>& modelAtStart);

private:
  struct Component {
    casacore::Double flux;
    casacore::Double x;
    casacore::Double y;
  };

  struct ObjectiveContext {
    casacore::Matrix<casacore::Float> residualPsfCorrelation;
    casacore::Matrix<casacore::Float> psfAutocorrelation;
    casacore::Matrix<casacore::Float> baseResidual;
    casacore::Matrix<casacore::Float> pointResponse;
    casacore::Double baseResidualNorm;
    casacore::Int nx;
    casacore::Int ny;
    casacore::Bool peakObjective;
    std::vector<casacore::Double> initialParameters;
    casacore::Double amplitudeDenominator;
    casacore::Double positionDenominator;
    casacore::Double regularizationScale;
    casacore::Double amplitudeRegularization;
    casacore::Double positionRegularization;
  };

  static void objectiveGradient(const alglib::real_1d_array& x,
      double& value, alglib::real_1d_array& gradient, void* ptr);
  static double evaluate(const alglib::real_1d_array& x,
      const ObjectiveContext& context, alglib::real_1d_array* gradient=nullptr);
  static casacore::Matrix<casacore::Float> correlate(
      const casacore::Matrix<casacore::Float>& left,
      const casacore::Matrix<casacore::Float>& right);
  void renderComponents(const alglib::real_1d_array& x,
      casacore::Matrix<casacore::Float>& image) const;
  static casacore::Double peakAbsolute(
      const casacore::Matrix<casacore::Float>& residual);
  static casacore::Double normalizedRoughness(
      const casacore::Matrix<casacore::Float>& residual);

  casacore::Float itsConstraintRadiusBeams;
  casacore::Int itsMaxActiveComponents;
  casacore::Int itsMaxOptimizerIterations;
  casacore::Bool itsPositiveFlux;
  casacore::Int itsOptimizerBlockIterations;
  casacore::Int itsRandomWalkSteps;
  casacore::Float itsRandomWalkRadiusPixels;
  casacore::Float itsRandomWalkCooling;
  casacore::Float itsMovedComponentFraction;
  casacore::Int itsRandomSeed;
  casacore::Bool itsPeakObjective;
  casacore::Bool itsFixedFlux;
  casacore::Float itsAmplitudeRegularization;
  casacore::Float itsPositionRegularization;
  casacore::Float itsMinimumImprovement;
  casacore::Float itsMaximumPeakRatio;
  casacore::Float itsMaximumRoughnessRatio;
  casacore::Int itsBacktrackSteps;
  casacore::Float itsBacktrackFactor;
  casacore::Bool itsAdaptiveRelaxationStart;
  casacore::Bool itsRelaxationActivated;
  casacore::Float itsRapidProgressRmsRatio;
  casacore::Float itsStalledProgressRmsRatio;
  casacore::Int itsRmsNormalizationIterations;
  casacore::Bool itsLastAccepted;
  casacore::Double itsLastInitialObjective;
  casacore::Double itsLastFinalObjective;
  casacore::Double itsLastInitialResidualNorm;
  casacore::Double itsLastFinalResidualNorm;
  casacore::Int itsLastOptimizerIterations;
  casacore::Int itsLastOptimizerEvaluations;
  casacore::Double itsLastAcceptedStepFraction;
};

} // namespace casa

#endif
