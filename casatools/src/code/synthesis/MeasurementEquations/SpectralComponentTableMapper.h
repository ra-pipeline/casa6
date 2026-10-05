//# SpectralComponentTableMapper.h: validate and map coarse-cube component tables
#ifndef SYNTHESIS_SPECTRALCOMPONENTTABLEMAPPER_H
#define SYNTHESIS_SPECTRALCOMPONENTTABLEMAPPER_H

#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/tables/Tables/Table.h>

namespace casa {

// Common component-table handling for spectral refinement algorithms.  The
// algorithm-specific reader remains responsible for validating its component
// columns and interpreting the selected rows.
class SpectralComponentTableMapper {
public:
  struct Mapping {
    Mapping(const casacore::Table& componentTable,
            casacore::Int mappedChannel,
            casacore::Int channelCount,
            casacore::Bool planeColumns)
      : table(componentTable), seedChannel(mappedChannel),
        seedChannelCount(channelCount), hasPlaneColumns(planeColumns) {}

    casacore::Table table;
    casacore::Int seedChannel;
    casacore::Int seedChannelCount;
    casacore::Bool hasPlaneColumns;
  };

  static Mapping openAndMap(
      const casacore::String& componentTable,
      casacore::Int imageWidth, casacore::Int imageHeight,
      const casacore::CoordinateSystem& targetCoordinates,
      casacore::Int targetChannel,
      casacore::Bool requirePlaneColumns,
      const casacore::String& caller);
};

} // namespace casa
#endif
