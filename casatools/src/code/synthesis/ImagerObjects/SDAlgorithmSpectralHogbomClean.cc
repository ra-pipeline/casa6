//# SDAlgorithmSpectralHogbomClean.cc: fine-cube point-component refinement
#include <synthesis/ImagerObjects/SDAlgorithmSpectralHogbomClean.h>
#include <synthesis/ImagerObjects/SIImageStore.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

#include <cmath>

using namespace casacore;

namespace casa {

SDAlgorithmSpectralHogbomClean::SDAlgorithmSpectralHogbomClean(
    const String& componentTable, Float constraintRadiusBeams,
    Bool fitPositions, Int maxComponents, Float minimumImprovement)
  : cleaner_(componentTable), constraintRadiusBeams_(constraintRadiusBeams),
    fitPositions_(fitPositions), maxComponents_(maxComponents),
    minimumImprovement_(minimumImprovement)
{
  itsAlgorithmName="spectralhogbom";
}

void SDAlgorithmSpectralHogbomClean::initializeDeconvolver()
{
  Array<Float> psf, residual, mask;
  itsImages->psf()->get(psf,true);
  itsImages->residual()->get(residual,true);
  itsImages->mask()->get(mask,true);
  itsImages->model()->get(model_,true);

  GaussianBeam beam;
  StokesImageUtil::FitGaussianPSF(*(itsImages->psf()),beam);
  CoordinateSystem coordinates=itsImages->model()->coordinates();
  Vector<String> units=coordinates.worldAxisUnits();
  units(0)="arcsec"; units(1)="arcsec";
  coordinates.setWorldAxisUnits(units);
  const Double xPixels=beam.getMajor("arcsec")/std::abs(coordinates.increment()(0));
  const Double yPixels=beam.getMinor("arcsec")/std::abs(coordinates.increment()(1));
  const Double beamWidth=std::ceil((xPixels+yPixels)/2.0);
  cleaner_.configure(Matrix<Float>(psf),Matrix<Float>(residual),
      Matrix<Float>(mask),itsImages->model()->coordinates(),
      componentChannel_,componentPolarization_,
      constraintRadiusBeams_*std::max(1.0,beamWidth),
      fitPositions_,maxComponents_,minimumImprovement_);
}

void SDAlgorithmSpectralHogbomClean::takeOneStep(Float, Int cycleNiter,
    Float, Float& peakresidual, Float& modelflux, Int& iterdone)
{
  Matrix<Float> model(model_);
  iterdone=cleaner_.clean(model,cycleNiter);
  peakresidual=cleaner_.getterPeakResidual();
  modelflux=sum(model_);
}

void SDAlgorithmSpectralHogbomClean::finalizeDeconvolver()
{
  itsImages->model()->put(model_);
  itsImages->residual()->put(cleaner_.getterResidual());
}

} // namespace casa
