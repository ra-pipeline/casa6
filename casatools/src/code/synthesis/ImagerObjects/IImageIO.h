//# IImageIO.h: Casacore-free interface for image plane I/O
//#
//# This is the Phase 2 boundary interface introduced as part of the
//# casacore-removal refactoring.  SDAlgorithmAAspClean (and future casacore-
//# free deconvolvers) use this interface instead of accessing SIImageStore
//# directly.  The concrete implementation (SIImageStoreAdapter) lives behind
//# this interface and is free to use casacore internally.
//#
//# Future pybind11 bindings will be able to supply alternative implementations
//# that bypass casacore entirely.

#ifndef SYNTHESIS_IIMAGEIO_H
#define SYNTHESIS_IIMAGEIO_H

#include <vector>
#include <array>
#include <cstddef>

namespace casa {

// ---------------------------------------------------------------------------
// ImagePlane
//   Holds a 2-D float image as a flat row-major array.
//   shape[0] = number of rows (first axis, 'nx')
//   shape[1] = number of columns (second axis, 'ny')
//   data.size() == shape[0] * shape[1]
// ---------------------------------------------------------------------------
struct ImagePlane {
    std::vector<float>  data;
    std::array<size_t,2> shape = {0, 0};   // {nx, ny}

    ImagePlane() = default;
    ImagePlane(size_t nx, size_t ny, float fill = 0.0f)
        : data(nx * ny, fill), shape({nx, ny}) {}

    size_t nx() const { return shape[0]; }
    size_t ny() const { return shape[1]; }
    size_t size() const { return shape[0] * shape[1]; }

    float& operator()(size_t i, size_t j)       { return data[j * shape[0] + i]; }
    float  operator()(size_t i, size_t j) const  { return data[j * shape[0] + i]; }
};

// ---------------------------------------------------------------------------
// IImageIO
//   Pure abstract interface for reading and writing deconvolution image planes.
//   Implementations are free to use casacore internally (SIImageStoreAdapter)
//   or to provide in-memory/pybind11 alternatives.
// ---------------------------------------------------------------------------
class IImageIO {
public:
    virtual ~IImageIO() = default;

    // Read image planes into ImagePlane structs
    virtual ImagePlane readResidual() = 0;
    virtual ImagePlane readModel()    = 0;
    virtual ImagePlane readPsf()      = 0;
    virtual ImagePlane readMask()     = 0;

    // Write image planes back
    virtual void writeResidual(const ImagePlane& plane) = 0;
    virtual void writeModel(const ImagePlane& plane)    = 0;

    // Return the pixel scale in arcseconds (needed by getPsfGaussianWidth
    // after the casacore CoordinateSystem is removed from AspMatrixCleaner)
    virtual float pixelScaleArcsec() const = 0;
};

} // namespace casa

#endif // SYNTHESIS_IIMAGEIO_H
