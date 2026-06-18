//# Mat2DConvert.h: Conversion helpers between ImagePlane / casacore arrays and FMat
//#
//# Boundary utilities used during the casacore → STL transition.

#ifndef SYNTHESIS_MAT2DCONVERT_H
#define SYNTHESIS_MAT2DCONVERT_H

#include <synthesis/MeasurementEquations/Mat2D.h>
#include <synthesis/ImagerObjects/IImageIO.h>

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Matrix.h>

namespace casa {

/// ImagePlane → FMat (column-major layout preserved)
inline FMat toFMat(const ImagePlane& plane) {
    FMat m(static_cast<int>(plane.nx()), static_cast<int>(plane.ny()));
    for (size_t j = 0; j < plane.ny(); ++j)
        for (size_t i = 0; i < plane.nx(); ++i)
            m(static_cast<int>(i), static_cast<int>(j)) = plane(i, j);
    return m;
}

/// FMat → ImagePlane
inline ImagePlane toImagePlane(const FMat& m) {
    ImagePlane plane(static_cast<size_t>(m.nx()), static_cast<size_t>(m.ny()));
    for (int j = 0; j < m.ny(); ++j)
        for (int i = 0; i < m.nx(); ++i)
            plane(static_cast<size_t>(i), static_cast<size_t>(j)) = m(i, j);
    return plane;
}

/// casacore::Matrix<float> → FMat
inline FMat toFMat(const casacore::Matrix<float>& m) {
    FMat r(static_cast<int>(m.shape()(0)), static_cast<int>(m.shape()(1)));
    for (int j = 0; j < r.ny(); ++j)
        for (int i = 0; i < r.nx(); ++i)
            r(i, j) = m(i, j);
    return r;
}

/// casacore::Array<float> (2-D) → FMat
inline FMat toFMat(const casacore::Array<float>& arr) {
    casacore::IPosition sh = arr.shape();
    FMat r(static_cast<int>(sh(0)), static_cast<int>(sh(1)));
    casacore::Array<float>::const_iterator it = arr.begin();
    for (int j = 0; j < r.ny() && it != arr.end(); ++j)
        for (int i = 0; i < r.nx() && it != arr.end(); ++i, ++it)
            r(i, j) = *it;
    return r;
}

/// FMat → casacore::Matrix<float>
inline void fromFMat(casacore::Matrix<float>& m, const FMat& r) {
    casacore::IPosition sh(2, r.nx(), r.ny());
    if (m.shape() != sh) m.resize(sh);
    for (int j = 0; j < r.ny(); ++j)
        for (int i = 0; i < r.nx(); ++i)
            m(i, j) = r(i, j);
}

/// FMat → casacore::Array<float>
inline casacore::Array<float> toCasaArray(const FMat& r) {
    casacore::IPosition sh(2, r.nx(), r.ny());
    casacore::Array<float> arr(sh);
    casacore::Array<float>::iterator it = arr.begin();
    for (int j = 0; j < r.ny() && it != arr.end(); ++j)
        for (int i = 0; i < r.nx() && it != arr.end(); ++i, ++it)
            *it = r(i, j);
    return arr;
}

} // namespace casa

#endif // SYNTHESIS_MAT2DCONVERT_H
