//# SpectralComponentTableMapper.cc: validate and map coarse-cube component tables
#include <synthesis/MeasurementEquations/SpectralComponentTableMapper.h>

#include <casacore/casa/Exceptions/Error.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/TableRecord.h>

#include <cmath>
#include <memory>

using namespace casacore;

namespace casa {
namespace {

String errorPrefix(const String& caller) {
  return caller + ": ";
}

}

SpectralComponentTableMapper::Mapping
SpectralComponentTableMapper::openAndMap(
    const String& componentTable, Int imageWidth, Int imageHeight,
    const CoordinateSystem& targetCoordinates, Int targetChannel,
    Bool requirePlaneColumns, const String& caller)
{
  const String prefix=errorPrefix(caller);
  if (componentTable.empty() || !Table::isReadable(componentTable))
    throw AipsError(prefix+
        "componenttable must name a readable CASA component table");

  Table table(componentTable,Table::Old);
  const auto& keywords=table.keywordSet();
  if (!keywords.isDefined("FORMAT_VERSION") ||
      keywords.dataType("FORMAT_VERSION")!=TpInt ||
      (keywords.asInt("FORMAT_VERSION")!=1 &&
       !(caller=="spectralasp" && keywords.asInt("FORMAT_VERSION")==2)))
    throw AipsError(prefix+(caller=="spectralasp"
        ? "component table requires FORMAT_VERSION=1 (Gaussian) or 2 (native wavelet)"
        : "component table requires FORMAT_VERSION=1"));
  if (!keywords.isDefined("PIXEL_ORIGIN") ||
      keywords.dataType("PIXEL_ORIGIN")!=TpInt ||
      keywords.asInt("PIXEL_ORIGIN")!=0)
    throw AipsError(prefix+"component table requires PIXEL_ORIGIN=0");
  if (!keywords.isDefined("IMAGE_SHAPE") ||
      keywords.dataType("IMAGE_SHAPE")!=TpArrayInt)
    throw AipsError(prefix+"component table requires IMAGE_SHAPE=[nx,ny]");
  const Vector<Int> shape(keywords.asArrayInt("IMAGE_SHAPE"));
  if (shape.size()!=2 || shape[0]!=imageWidth || shape[1]!=imageHeight)
    throw AipsError(prefix+
        "component table IMAGE_SHAPE does not match image");
  if (!keywords.isDefined("COORDINATE_SYSTEM") ||
      keywords.dataType("COORDINATE_SYSTEM")!=TpRecord)
    throw AipsError(prefix+
        "component table requires a COORDINATE_SYSTEM record");

  Record saved;
  saved.defineRecord("coordsys",keywords.asRecord("COORDINATE_SYSTEM"));
  std::unique_ptr<CoordinateSystem> sourceCoordinates(
      CoordinateSystem::restore(saved,"coordsys"));
  if (!sourceCoordinates ||
      sourceCoordinates->findCoordinate(Coordinate::DIRECTION)<0 ||
      targetCoordinates.findCoordinate(Coordinate::DIRECTION)<0 ||
      !sourceCoordinates->directionCoordinate().near(
          targetCoordinates.directionCoordinate(),1.e-10))
    throw AipsError(prefix+
        "component-table direction coordinates do not match image");

  const Bool hasChannel=table.tableDesc().isColumn("CHANNEL_INDEX");
  const Bool hasPolarization=
      table.tableDesc().isColumn("POLARIZATION_INDEX");
  if (hasChannel!=hasPolarization)
    throw AipsError(prefix+
        "both component plane-index columns are required");
  const Bool hasPlaneColumns=hasChannel;
  if (requirePlaneColumns && !hasPlaneColumns)
    throw AipsError(prefix+
        "component table requires CHANNEL_INDEX and POLARIZATION_INDEX");
  if (hasPlaneColumns) {
    for (const auto name:{"CHANNEL_INDEX","POLARIZATION_INDEX"})
      if (!table.tableDesc().columnDesc(name).isScalar() ||
          table.tableDesc().columnDesc(name).dataType()!=TpInt)
        throw AipsError(prefix+
            "plane-index columns must be scalar int32");
  }

  Int seedChannel=targetChannel;
  Int seedChannelCount=-1;
  if (hasPlaneColumns && keywords.isDefined("FULL_IMAGE_SHAPE")) {
    if (keywords.dataType("FULL_IMAGE_SHAPE")!=TpArrayInt)
      throw AipsError(prefix+"invalid FULL_IMAGE_SHAPE");
    const Vector<Int> fullShape(keywords.asArrayInt("FULL_IMAGE_SHAPE"));
    if (fullShape.size()!=4 || fullShape[3]<=0)
      throw AipsError(prefix+
          "FULL_IMAGE_SHAPE must describe a four-axis image");
    seedChannelCount=fullShape[3];
    if (seedChannelCount>1) {
      if (sourceCoordinates->findCoordinate(Coordinate::SPECTRAL)<0 ||
          targetCoordinates.findCoordinate(Coordinate::SPECTRAL)<0)
        throw AipsError(prefix+
            "cube component mapping requires spectral coordinates");
      auto source=sourceCoordinates->spectralCoordinate();
      auto target=targetCoordinates.spectralCoordinate();
      if (source.frequencySystem(True)!=target.frequencySystem(True))
        throw AipsError(prefix+
            "component and image spectral frames must match");
      Vector<String> hz(1); hz[0]="Hz";
      if (!source.setWorldAxisUnits(hz) || !target.setWorldAxisUnits(hz))
        throw AipsError(prefix+
            "cannot convert spectral coordinates to Hz");
      Double frequency, sourcePixel;
      // The target coordinates describe the sliced fine-cube plane, so pixel
      // zero is the target channel. Source pixel k is a coarse-bin center;
      // nearest-center rounding implements half-open bins [k-0.5,k+0.5) and
      // also works for decreasing spectral axes.
      if (!target.toWorld(frequency,0.0) ||
          !source.toPixel(sourcePixel,frequency) ||
          !std::isfinite(sourcePixel) || sourcePixel < -0.5 ||
          sourcePixel >= seedChannelCount-0.5)
        throw AipsError(prefix+
            "image channel lies outside the component cube");
      seedChannel=Int(std::floor(sourcePixel+0.5));
    }
  }

  return Mapping(table,seedChannel,seedChannelCount,hasPlaneColumns);
}

} // namespace casa
