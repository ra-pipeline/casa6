//# AspScales.h: STL-only Gaussian scale-image generators for the Adaptive Scale
//# Pixel cleaner. Row-major (ny,nx) replacements for
//# AspMatrixCleaner::makeInitScaleImage / makeScaleImage. No casacore.
//#
//# Both reproduce the casacore formulas exactly (computed in double, stored to
//# float), with the index transpose i<->x, j<->y for row-major (ny,nx) storage.

#ifndef SYNTHESIS_MEASUREMENTEQUATIONS_ASPSCALES_H
#define SYNTHESIS_MEASUREMENTEQUATIONS_ASPSCALES_H

#include <synthesis/MeasurementEquations/AspArray.h>

#include <cmath>
#include <cstddef>

namespace casa { //# NAMESPACE CASA - BEGIN
namespace asp {

// makeInitScaleImage: centered Gaussian "init scale" of width scaleSize (pixels).
// scaleSize==0 => unit delta at the image center (nx/2, ny/2).
// Formula (1D-normalized, per Sanjay): amp 1/(sqrt(2pi)*s) * exp(-r^2/(2 s^2)).
inline void makeInitScaleImage(Array2D<float>& iscale, float scaleSize) {
  const std::size_t nx = iscale.nx(), ny = iscale.ny();
  iscale.setZero();
  const long refi = static_cast<long>(nx / 2);   // integer division, as casacore
  const long refj = static_cast<long>(ny / 2);
  if (scaleSize == 0.0f) {
    iscale(static_cast<std::size_t>(refj), static_cast<std::size_t>(refi)) = 1.0f;
    return;
  }
  const double s = static_cast<double>(scaleSize);
  const double norm = 1.0 / (std::sqrt(2.0 * M_PI) * s);
  const double inv2s2 = 0.5 / (s * s);
  for (std::size_t y = 0; y < ny; ++y) {
    const double dy = static_cast<double>(static_cast<long>(y) - refj);
    for (std::size_t x = 0; x < nx; ++x) {
      const double dx = static_cast<double>(static_cast<long>(x) - refi);
      iscale(y, x) = static_cast<float>(norm * std::exp(-(dx * dx + dy * dy) * inv2s2));
    }
  }
}

// makeScaleImage: Gaussian of width scaleSize centered at (cx,cy). amp is NOT
// used in the casacore expression (kept in the signature for call-site parity).
// scaleSize==0 => unit delta at (cx,cy).
inline void makeScaleImage(Array2D<float>& iscale, float scaleSize,
                           float /*amp*/, std::size_t cx, std::size_t cy) {
  const std::size_t nx = iscale.nx(), ny = iscale.ny();
  iscale.setZero();
  if (scaleSize == 0.0f) {
    iscale(cy, cx) = 1.0f;
    return;
  }
  const double s = static_cast<double>(scaleSize);
  const double norm = 1.0 / (std::sqrt(2.0 * M_PI) * s);
  const double inv2s2 = 0.5 / (s * s);
  for (std::size_t y = 0; y < ny; ++y) {
    const double dy = static_cast<double>(static_cast<long>(y) - static_cast<long>(cy));
    for (std::size_t x = 0; x < nx; ++x) {
      const double dx = static_cast<double>(static_cast<long>(x) - static_cast<long>(cx));
      iscale(y, x) = static_cast<float>(norm * std::exp(-(dx * dx + dy * dy) * inv2s2));
    }
  }
}

} //# namespace asp
} //# NAMESPACE CASA - END

#endif
