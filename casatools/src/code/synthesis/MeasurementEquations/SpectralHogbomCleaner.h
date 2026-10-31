//# SpectralHogbomCleaner.h: refine coarse-cube point components on fine planes
#ifndef SYNTHESIS_SPECTRALHOGBOMCLEANER_H
#define SYNTHESIS_SPECTRALHOGBOMCLEANER_H

#include <synthesis/MeasurementEquations/PointComponentOptimizer.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>

namespace casa {

class SpectralHogbomCleaner {
public:
  explicit SpectralHogbomCleaner(const casacore::String& componentTable="")
    : componentTable_(componentTable) {}

  void configure(const casacore::Matrix<casacore::Float>& psf,
      const casacore::Matrix<casacore::Float>& residual,
      const casacore::Matrix<casacore::Float>& mask,
      const casacore::CoordinateSystem& coordinates,
      casacore::Int channel, casacore::Int polarization,
      casacore::Double constraintRadiusPixels,
      casacore::Bool fitPositions,
      casacore::Int maxComponents,
      casacore::Double minimumImprovement);
  casacore::Int clean(casacore::Matrix<casacore::Float>& model,
      casacore::Int maxIterations);
  casacore::Matrix<casacore::Float> getterResidual() const { return residual_; }
  casacore::Float getterPeakResidual() const;

private:
  casacore::Matrix<casacore::Float> convolve(
      const casacore::Matrix<casacore::Float>& image) const;
  void loadComponents(const casacore::Matrix<casacore::Float>& model);

  casacore::String componentTable_;
  casacore::CoordinateSystem coordinates_;
  casacore::Matrix<casacore::Float> residual_, mask_;
  casacore::Matrix<casacore::Complex> psfFT_;
  std::vector<PointComponentOptimizer::Component> components_;
  std::vector<PointComponentOptimizer::Component> fixedComponents_;
  casacore::Int channel_ = 0, polarization_ = 0, maxComponents_ = 100;
  casacore::Double constraintRadiusPixels_ = 0.0;
  casacore::Bool fitPositions_ = true;
  casacore::Double minimumImprovement_ = 0.001;
};

} // namespace casa
#endif
