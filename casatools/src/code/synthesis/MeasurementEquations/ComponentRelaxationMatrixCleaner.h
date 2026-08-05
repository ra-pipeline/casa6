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

  void setRelaxationControl(casacore::Float trustRegionPixels,
      casacore::Int maxActiveComponents = 256,
      casacore::Int maxOptimizerIterations = 25,
      casacore::Bool positiveFlux = true);

  casacore::Bool lastRelaxationAccepted() const { return itsLastAccepted; }
  casacore::Double lastInitialObjective() const { return itsLastInitialObjective; }
  casacore::Double lastFinalObjective() const { return itsLastFinalObjective; }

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
    ComponentRelaxationMatrixCleaner* cleaner;
    const casacore::Matrix<casacore::Float>* baseResidual;
    casacore::IPosition shape;
    casacore::Matrix<casacore::Float> trialModel;
    casacore::Matrix<casacore::Float> trialResidual;
  };

  static void objective(const alglib::real_1d_array& x, double& value, void* ptr);
  double evaluate(const alglib::real_1d_array& x, ObjectiveContext& context);
  void renderComponents(const alglib::real_1d_array& x,
      casacore::Matrix<casacore::Float>& image) const;

  casacore::Float itsTrustRegionPixels;
  casacore::Int itsMaxActiveComponents;
  casacore::Int itsMaxOptimizerIterations;
  casacore::Bool itsPositiveFlux;
  casacore::Bool itsLastAccepted;
  casacore::Double itsLastInitialObjective;
  casacore::Double itsLastFinalObjective;
};

} // namespace casa

#endif
