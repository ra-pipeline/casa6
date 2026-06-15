#ifndef STDCASA_CASASTL_CASA_HEAVY_TYPES_H
#define STDCASA_CASASTL_CASA_HEAVY_TYPES_H

// Phase 2+ boundary types: casacore-backed aliases until dedicated
// replacements exist.  Headers use casa::stl::; implementations keep
// casacore APIs via these type aliases (zero behavior change).

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Slicer.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/Utilities/CountedPtr.h>

#include <memory>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/OS/Directory.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/OS/RegularFile.h>
#include <casacore/casa/Quanta/QuantumHolder.h>
#include <casacore/casa/Utilities/DataType.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/Projection.h>
#include <casacore/images/Images/ImageInfo.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/lattices/Lattices/Lattice.h>
#include <casacore/lattices/Lattices/LatticeLocker.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/measures/Measures/MFrequency.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/measures/Measures/MRadialVelocity.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/scimath/Mathematics/GaussianBeam.h>

namespace casa {
namespace stl {

using Bool = casacore::Bool;
using Int = casacore::Int;
using uInt = casacore::uInt;
using Float = casacore::Float;
using Double = casacore::Double;
using String = casacore::String;
using Long = casacore::Int64;

using Complex = casacore::Complex;
using DComplex = casacore::DComplex;

constexpr Bool False = casacore::False;
constexpr Bool True = casacore::True;

template <typename T>
using Vector = casacore::Vector<T>;
template <typename T>
using Matrix = casacore::Matrix<T>;
template <typename T>
using Cube = casacore::Cube<T>;
template <typename T>
using Array = casacore::Array<T>;
template <typename T>
using Block = casacore::Block<T>;
using IPosition = casacore::IPosition;
using Slicer = casacore::Slicer;

using Record = casacore::Record;
using RecordFieldId = casacore::RecordFieldId;
using AipsError = casacore::AipsError;
using LogIO = casacore::LogIO;
using LogMessage = casacore::LogMessage;
using LogOrigin = casacore::LogOrigin;
using LogSink = casacore::LogSink;
using DataType = casacore::DataType;
using Directory = casacore::Directory;
using File = casacore::File;
using QuantumHolder = casacore::QuantumHolder;
using RegularFile = casacore::RegularFile;

using Quantity = casacore::Quantity;
using MDirection = casacore::MDirection;
using MPosition = casacore::MPosition;
using MEpoch = casacore::MEpoch;
using MFrequency = casacore::MFrequency;
using MRadialVelocity = casacore::MRadialVelocity;
using CoordinateSystem = casacore::CoordinateSystem;
using DirectionCoordinate = casacore::DirectionCoordinate;
using Projection = casacore::Projection;
using SpectralCoordinate = casacore::SpectralCoordinate;

template <typename T>
using CountedPtr = casacore::CountedPtr<T>;

// Non-owning std::shared_ptr view for external APIs still on std::shared_ptr.
template <typename T>
std::shared_ptr<T> sharedFromCounted(const CountedPtr<T>& cp) {
  return std::shared_ptr<T>(cp.get(), [](T*) {});
}

// Owning shared_ptr when the CountedPtr is a temporary (e.g. function return).
template <typename T>
std::shared_ptr<T> sharedFromCountedOwning(CountedPtr<T> cp) {
  auto holder = std::make_shared<CountedPtr<T>>(cp);
  return std::shared_ptr<T>(holder->get(), [holder](T*) {});
}
using GaussianBeam = casacore::GaussianBeam;
using MeasurementSet = casacore::MeasurementSet;
using MSColumns = casacore::MSColumns;
using ImageInfo = casacore::ImageInfo;
using ImageRegion = casacore::ImageRegion;
using LatticeLocker = casacore::LatticeLocker;

template <typename T>
using Lattice = casacore::Lattice<T>;

template <typename T>
using LatticeExpr = casacore::LatticeExpr<T>;

template <typename T>
using ImageInterface = casacore::ImageInterface<T>;

template <typename T>
using PagedImage = casacore::PagedImage<T>;

template <typename T>
using TempImage = casacore::TempImage<T>;

template <typename T>
using SubImage = casacore::SubImage<T>;

}  // namespace stl
}  // namespace casa

#endif
