//# SIImageStoreAdapter.h: IImageIO adapter backed by SIImageStore
//#
//# Phase 2 implementation.  Wraps an SIImageStore shared_ptr and
//# translates between casacore image planes (casacore::Array<Float>) and
//# the casacore-free ImagePlane struct used by the refactored deconvolvers.
//#
//# SIImageStore itself is NOT modified in Phase 2; all casacore types stay
//# inside this adapter class and behind the IImageIO interface boundary.

#ifndef SYNTHESIS_SIIMAGESTOREadapter_H
#define SYNTHESIS_SIIMAGESTOREADAPTER_H

#include <synthesis/ImagerObjects/IImageIO.h>
#include <synthesis/ImagerObjects/SIImageStore.h>

#include <casacore/casa/Arrays/Array.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/casa/Quanta/Quantum.h>

#include <memory>
#include <stdexcept>

namespace casa {

class SIImageStoreAdapter : public IImageIO {
public:
    explicit SIImageStoreAdapter(std::shared_ptr<SIImageStore> imageStore)
        : itsStore(std::move(imageStore))
    {
        if (!itsStore)
            throw std::runtime_error("SIImageStoreAdapter: null SIImageStore pointer");
    }

    // -------------------------------------------------------------------
    // IImageIO interface implementation
    // -------------------------------------------------------------------

    ImagePlane readResidual() override {
        casacore::Array<casacore::Float> arr;
        itsStore->residual()->get(arr, true);
        return fromCasaArray(arr);
    }

    ImagePlane readModel() override {
        casacore::Array<casacore::Float> arr;
        itsStore->model()->get(arr, true);
        return fromCasaArray(arr);
    }

    ImagePlane readPsf() override {
        casacore::Array<casacore::Float> arr;
        itsStore->psf()->get(arr, true);
        return fromCasaArray(arr);
    }

    ImagePlane readMask() override {
        casacore::Array<casacore::Float> arr;
        itsStore->mask()->get(arr, true);
        return fromCasaArray(arr);
    }

    void writeResidual(const ImagePlane& plane) override {
        casacore::Array<casacore::Float> arr = toCasaArray(plane);
        itsStore->residual()->put(arr);
    }

    void writeModel(const ImagePlane& plane) override {
        casacore::Array<casacore::Float> arr = toCasaArray(plane);
        itsStore->model()->put(arr);
    }

    float pixelScaleArcsec() const override {
        // Extract the pixel scale from the image CoordinateSystem.
        // We read from the residual image's coordinate system.
        const casacore::CoordinateSystem& cs =
            itsStore->residual()->coordinates();
        int dirIdx = cs.findCoordinate(casacore::Coordinate::DIRECTION);
        if (dirIdx < 0)
            return 1.0f;  // fallback: 1 arcsec
        const casacore::DirectionCoordinate& dc =
            cs.directionCoordinate(dirIdx);
        casacore::Vector<casacore::Double> inc = dc.increment();
        casacore::Vector<casacore::String> units = dc.worldAxisUnits();
        // Convert first axis increment to arcseconds
        double incVal = std::abs(inc(0));
        casacore::String unit = (units.nelements() > 0) ? units(0) : "rad";
        casacore::Quantity q(incVal, unit);
        return static_cast<float>(q.getValue("arcsec"));
    }

    // -------------------------------------------------------------------
    // Accessor to the underlying store (used by SDAlgorithmBase during the
    // transition period before SDAlgorithmBase is fully ported in Phase 6)
    // -------------------------------------------------------------------
    std::shared_ptr<SIImageStore> store() const { return itsStore; }

private:
    std::shared_ptr<SIImageStore> itsStore;

    // Convert casacore::Array<Float> (2-D slice) → ImagePlane
    static ImagePlane fromCasaArray(const casacore::Array<casacore::Float>& arr) {
        casacore::IPosition shape = arr.shape();
        size_t nx = (shape.nelements() > 0) ? static_cast<size_t>(shape(0)) : 0;
        size_t ny = (shape.nelements() > 1) ? static_cast<size_t>(shape(1)) : 0;
        ImagePlane plane(nx, ny);
        // casacore::Array stores data in column-major (FORTRAN) order when
        // accessed via the iterator; we copy element-by-element preserving
        // (i,j) ↔ data[j*nx + i] convention.
        casacore::Array<casacore::Float>::const_iterator it = arr.begin();
        for (size_t j = 0; j < ny && it != arr.end(); ++j)
            for (size_t i = 0; i < nx && it != arr.end(); ++i, ++it)
                plane(i, j) = *it;
        return plane;
    }

    // Convert ImagePlane → casacore::Array<Float> (2-D)
    static casacore::Array<casacore::Float> toCasaArray(const ImagePlane& plane) {
        casacore::IPosition shape(2,
            static_cast<casacore::Int>(plane.nx()),
            static_cast<casacore::Int>(plane.ny()));
        casacore::Array<casacore::Float> arr(shape);
        casacore::Array<casacore::Float>::iterator it = arr.begin();
        for (size_t j = 0; j < plane.ny() && it != arr.end(); ++j)
            for (size_t i = 0; i < plane.nx() && it != arr.end(); ++i, ++it)
                *it = plane(i, j);
        return arr;
    }
};

} // namespace casa

#endif // SYNTHESIS_SIIMAGESTOREADAPTER_H
