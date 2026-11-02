//# SpectralAspCleaner.h: Fixed-component amplitude fitting
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU Library General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
//# License for more details.
//#
//# You should have received a copy of the GNU Library General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#

#ifndef SYNTHESIS_SPECTRALASPCLEANER_H
#define SYNTHESIS_SPECTRALASPCLEANER_H
#include <casacore/images/Images/ImageInterface.h>

#include <vector>

namespace casa {
// Fit amplitudes of fixed Gaussian components, without a CLEAN peak search.
// Components and image-grid metadata are read from a versioned CASA table.
class SpectralAspCleaner {
public:
  explicit SpectralAspCleaner(const casacore::String& componentTable="",
                              casacore::Int maxComponents=150)
    : componentTable_(componentTable),
      maximumActive_(maxComponents>0 ? maxComponents : 1) {}
  void configure(const casacore::Matrix<casacore::Float>& psf,
                 const casacore::Matrix<casacore::Float>& residual,
                 const casacore::Matrix<casacore::Float>& mask,
                 const casacore::CoordinateSystem& coordinates,
                 casacore::Int channel=0, casacore::Int polarization=0);
  casacore::Int MFaspclean(casacore::Matrix<casacore::Float>& model,
                          casacore::Int maxIterations);
  casacore::Matrix<casacore::Float> getterResidual() const { return residual_; }
  casacore::Float getterPeakResidual() const;
private:
  casacore::Int channel_=-1, polarization_=-1;
  casacore::String componentTable_;
  // Cached columns of the masked PSF response; only one plane is retained.
  std::vector<size_t> fitPixels_;
  std::vector<std::vector<casacore::Float>> responseColumns_;
  // Unconvolved fixed-width templates, shared by all components of that width.
  // Offsets span the full possible image displacement, including broad tails.
  struct GaussianPixel {
    casacore::Int dx, dy;
    casacore::Float value;
  };
  std::vector<std::vector<GaussianPixel>> gaussianTemplates_;
  std::vector<size_t> componentTemplate_;
  std::vector<size_t> fixedComponentTemplate_;
  casacore::Int fitAmplitudes(casacore::Matrix<casacore::Float>& model,
                             casacore::Int maxIterations);
  casacore::CoordinateSystem coordinates_;
  casacore::Matrix<casacore::Float> residual_, mask_;
  casacore::Matrix<casacore::Complex> psfFT_;
  casacore::Int maximumActive_;
  std::vector<double> amplitudes_, widths_;
  std::vector<casacore::IPosition> centers_;
  std::vector<double> fixedAmplitudes_, fixedWidths_;
  std::vector<casacore::IPosition> fixedCenters_;
};
}
#endif
