//# SpectralHogbomCleaner.cc: refine coarse-cube point components on fine planes
#include <synthesis/MeasurementEquations/SpectralHogbomCleaner.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/TableRecord.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <limits>

using namespace casacore;

namespace casa {

void SpectralHogbomCleaner::configure(const Matrix<Float>& psf,
    const Matrix<Float>& residual, const Matrix<Float>& mask,
    const CoordinateSystem& coordinates, Int channel, Int polarization,
    Double constraintRadiusPixels, Bool fitPositions, Int maxComponents,
    Double minimumImprovement)
{
  if (psf.shape()!=residual.shape() || mask.shape()!=residual.shape())
    throw AipsError("spectralhogbom: PSF, residual and mask shapes differ");
  residual_ = residual.copy();
  mask_ = mask.copy();
  coordinates_ = coordinates;
  channel_ = channel;
  polarization_ = polarization;
  constraintRadiusPixels_ = std::max(0.0, constraintRadiusPixels);
  fitPositions_ = fitPositions;
  maxComponents_ = std::max(1, maxComponents);
  minimumImprovement_ = std::max(0.0, minimumImprovement);
  components_.clear();

  Matrix<Float> shifted(psf.shape());
  for (Int y=0; y<psf.ncolumn(); ++y) for (Int x=0; x<psf.nrow(); ++x)
    shifted(x,y)=psf((x+psf.nrow()/2)%psf.nrow(),
                     (y+psf.ncolumn()/2)%psf.ncolumn());
  FFTServer<Float,Complex> fft(psf.shape());
  psfFT_.resize();
  fft.fft0(psfFT_,shifted);
}

Matrix<Float> SpectralHogbomCleaner::convolve(const Matrix<Float>& image) const
{
  FFTServer<Float,Complex> fft(image.shape());
  Matrix<Complex> ft;
  fft.fft0(ft,image);
  ft *= psfFT_;
  Matrix<Float> result(image.shape());
  fft.fft0(result,ft,false);
  return result;
}

void SpectralHogbomCleaner::loadComponents(const Matrix<Float>& model)
{
  if (componentTable_.empty() || !Table::isReadable(componentTable_))
    throw AipsError("spectralhogbom: componenttable must name a readable CASA component table");
  Table table(componentTable_,Table::Old);
  const auto& keywords=table.keywordSet();
  if (!keywords.isDefined("FORMAT_VERSION") ||
      keywords.dataType("FORMAT_VERSION")!=TpInt ||
      keywords.asInt("FORMAT_VERSION")!=1)
    throw AipsError("spectralhogbom: component table requires FORMAT_VERSION=1");
  if (!keywords.isDefined("PIXEL_ORIGIN") ||
      keywords.dataType("PIXEL_ORIGIN")!=TpInt ||
      keywords.asInt("PIXEL_ORIGIN")!=0)
    throw AipsError("spectralhogbom: component table requires PIXEL_ORIGIN=0");
  if (!keywords.isDefined("SOURCE_ALGORITHM") ||
      keywords.dataType("SOURCE_ALGORITHM")!=TpString ||
      keywords.asString("SOURCE_ALGORITHM")!="hogbom")
    throw AipsError("spectralhogbom: input table must be written by deconvolver='hogbom'");
  if (!keywords.isDefined("IMAGE_SHAPE") ||
      keywords.dataType("IMAGE_SHAPE")!=TpArrayInt)
    throw AipsError("spectralhogbom: component table requires IMAGE_SHAPE");
  const Vector<Int> shape(keywords.asArrayInt("IMAGE_SHAPE"));
  if (shape.size()!=2 || shape[0]!=model.nrow() || shape[1]!=model.ncolumn())
    throw AipsError("spectralhogbom: component table IMAGE_SHAPE does not match image");
  if (!keywords.isDefined("COORDINATE_SYSTEM") ||
      keywords.dataType("COORDINATE_SYSTEM")!=TpRecord)
    throw AipsError("spectralhogbom: component table requires COORDINATE_SYSTEM");
  Record saved;
  saved.defineRecord("coordsys",keywords.asRecord("COORDINATE_SYSTEM"));
  std::unique_ptr<CoordinateSystem> sourceCoordinates(
      CoordinateSystem::restore(saved,"coordsys"));
  if (!sourceCoordinates ||
      sourceCoordinates->findCoordinate(Coordinate::DIRECTION)<0 ||
      coordinates_.findCoordinate(Coordinate::DIRECTION)<0 ||
      !sourceCoordinates->directionCoordinate().near(
          coordinates_.directionCoordinate(),1.e-10))
    throw AipsError("spectralhogbom: component-table direction coordinates do not match image");
  for (const auto name:{"INTEGRATED_FLUX","X_PIX","Y_PIX",
                        "CHANNEL_INDEX","POLARIZATION_INDEX"})
    if (!table.tableDesc().isColumn(name) ||
        !table.tableDesc().columnDesc(name).isScalar())
      throw AipsError(String("spectralhogbom: missing scalar column ")+name);

  Int seedChannel=channel_;
  Int seedChannelCount=-1;
  if (keywords.isDefined("FULL_IMAGE_SHAPE")) {
    const Vector<Int> fullShape(keywords.asArrayInt("FULL_IMAGE_SHAPE"));
    if (fullShape.size()!=4 || fullShape[3]<=0)
      throw AipsError("spectralhogbom: invalid FULL_IMAGE_SHAPE");
    seedChannelCount=fullShape[3];
    if (seedChannelCount>1) {
      if (sourceCoordinates->findCoordinate(Coordinate::SPECTRAL)<0 ||
          coordinates_.findCoordinate(Coordinate::SPECTRAL)<0)
        throw AipsError("spectralhogbom: cube mapping requires spectral coordinates");
      auto source=sourceCoordinates->spectralCoordinate();
      auto target=coordinates_.spectralCoordinate();
      if (source.frequencySystem(True)!=target.frequencySystem(True))
        throw AipsError("spectralhogbom: component and image spectral frames must match");
      Vector<String> hz(1); hz[0]="Hz";
      if (!source.setWorldAxisUnits(hz) || !target.setWorldAxisUnits(hz))
        throw AipsError("spectralhogbom: cannot convert spectral coordinates to Hz");
      Double frequency, sourcePixel;
      if (!target.toWorld(frequency,0.0) ||
          !source.toPixel(sourcePixel,frequency) ||
          !std::isfinite(sourcePixel) || sourcePixel < -0.5 ||
          sourcePixel >= seedChannelCount-0.5)
        throw AipsError("spectralhogbom: image channel lies outside component cube");
      seedChannel=Int(std::floor(sourcePixel+0.5));
    }
  }

  TableColumn fluxes(table,"INTEGRATED_FLUX"), xs(table,"X_PIX"),
      ys(table,"Y_PIX"), channels(table,"CHANNEL_INDEX"),
      polarizations(table,"POLARIZATION_INDEX");
  std::map<std::pair<Int,Int>,Double> merged;
  for (rownr_t row=0; row<table.nrow(); ++row) {
    if (channels.asInt(row)!=seedChannel ||
        polarizations.asInt(row)!=polarization_) continue;
    const Double flux=fluxes.asdouble(row);
    const Int x=xs.asInt(row), y=ys.asInt(row);
    if (!std::isfinite(flux) || x<0 || y<0 ||
        x>=model.nrow() || y>=model.ncolumn())
      throw AipsError("spectralhogbom: invalid component-table row");
    merged[{x,y}] += flux;
  }
  for (const auto& item:merged)
    if (item.second!=0.0)
      components_.push_back({item.second,Double(item.first.first),
          Double(item.first.second)});
  std::sort(components_.begin(),components_.end(),
      [](const PointComponentOptimizer::Component& a,
         const PointComponentOptimizer::Component& b) {
        return std::abs(a.flux)>std::abs(b.flux);
      });
  if (Int(components_.size())>maxComponents_)
    components_.resize(maxComponents_);
  LogIO os;
  os << "SpectralHogbom seed mapping: image channel " << channel_
     << " -> component channel " << seedChannel << "; "
     << components_.size() << " point components" << LogIO::POST;
}

Int SpectralHogbomCleaner::clean(Matrix<Float>& model, Int maxIterations)
{
  if (maxIterations<=0) return 0;
  if (model.shape()!=residual_.shape())
    throw AipsError("spectralhogbom: model shape mismatch");
  if (components_.empty()) loadComponents(model);
  if (components_.empty()) return 0;

  // Fit a total point model. Restore any existing model into the data, then
  // construct the residual corresponding to the coarse point seeds so the
  // shared optimizer can replace those seeds exactly as in CAS-14844.
  const Matrix<Float> data = residual_ + convolve(model);
  Matrix<Float> seedModel(model.shape(),0.0f);
  PointComponentOptimizer::render(components_,seedModel);
  const Matrix<Float> seedResidual = data - convolve(seedModel);
  PointComponentOptimizer optimizer;
  auto result=optimizer.optimize(seedResidual,components_,
      fitPositions_ ? constraintRadiusPixels_ : 0.0,
      -std::numeric_limits<Double>::infinity(),
      [this](const Matrix<Float>& image) { return convolve(image); },
      maxIterations);
  Double currentNorm=0.0;
  for (auto value=residual_.begin(); value!=residual_.end(); ++value)
    currentNorm+=Double(*value)*Double(*value);
  const Double improvement=(currentNorm-result.finalResidualNorm)/
      std::max(currentNorm,std::numeric_limits<Double>::epsilon());
  if (!result.accepted || !std::isfinite(result.finalResidualNorm) ||
      improvement<minimumImprovement_) {
    LogIO os;
    os << "Rejected SpectralHogbom fit: residual improvement " << improvement
       << " is below minimum " << minimumImprovement_ << LogIO::POST;
    return std::max(1,result.iterations);
  }
  model=result.fittedModel;
  residual_=result.residual;
  components_=result.components;
  LogIO os;
  os << "Accepted SpectralHogbom fit of " << components_.size()
     << (fitPositions_ ? " points with free positions; "
                       : " fixed-position points; ")
     << "residual improvement " << improvement << ", "
     << result.iterations << " MINBLEIC iterations and "
     << result.evaluations << " objective/gradient evaluations" << LogIO::POST;
  return std::max(1,result.iterations);
}

Float SpectralHogbomCleaner::getterPeakResidual() const
{
  Float peak=0.0f;
  for (size_t i=0; i<residual_.nelements(); ++i)
    if (mask_.data()[i]>0)
      peak=std::max(peak,std::abs(residual_.data()[i]));
  return peak;
}

} // namespace casa
