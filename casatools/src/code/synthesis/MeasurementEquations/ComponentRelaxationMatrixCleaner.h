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
      casacore::Float minimumImprovement = 0.001f);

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
    casacore::Double baseResidualNorm;
    casacore::Int nx;
    casacore::Int ny;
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
  casacore::Float itsConstraintRadiusBeams;
  casacore::Int itsMaxActiveComponents;
  casacore::Float itsMinimumImprovement;
  casacore::Bool itsAdaptiveRelaxationStart;
  casacore::Bool itsRelaxationActivated;
  casacore::Float itsRapidProgressRmsRatio;
  casacore::Float itsStalledProgressRmsRatio;
  casacore::Int itsRmsNormalizationIterations;
};

} // namespace casa

#endif
