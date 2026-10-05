//# SDAlgorithmSpectralHogbomClean.h: fine-cube point-component refinement
#ifndef SYNTHESIS_SDALGORITHMSPECTRALHOGBOMCLEAN_H
#define SYNTHESIS_SDALGORITHMSPECTRALHOGBOMCLEAN_H

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>
#include <synthesis/MeasurementEquations/SpectralHogbomCleaner.h>

namespace casa {

class SDAlgorithmSpectralHogbomClean : public SDAlgorithmBase {
public:
  SDAlgorithmSpectralHogbomClean(const casacore::String& componentTable,
      casacore::Float constraintRadiusBeams,
      casacore::Bool fitPositions,
      casacore::Int maxComponents,
      casacore::Float minimumImprovement);
protected:
  void initializeDeconvolver() override;
  void finalizeDeconvolver() override;
  void takeOneStep(casacore::Float loopgain, casacore::Int cycleNiter,
      casacore::Float cycleThreshold, casacore::Float& peakresidual,
      casacore::Float& modelflux, casacore::Int& iterdone) override;
private:
  SpectralHogbomCleaner cleaner_;
  casacore::Array<casacore::Float> model_;
  casacore::Float constraintRadiusBeams_;
  casacore::Bool fitPositions_;
  casacore::Int maxComponents_;
  casacore::Float minimumImprovement_;
};

} // namespace casa
#endif
