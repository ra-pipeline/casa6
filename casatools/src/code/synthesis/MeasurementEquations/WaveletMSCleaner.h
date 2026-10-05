//# Copyright (C) 1997-2010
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
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id:  $

#ifndef SYNTHESIS_WAVELETMSCLEANER_H
#define SYNTHESIS_WAVELETMSCLEANER_H

#include <synthesis/MeasurementEquations/MatrixCleaner.h>

namespace casa {

// Adjacent DoG/DoB/Meyer bands and a final low-pass. Zero width is the
// identity low-pass limit, so a leading zero produces a complementary band.
// DoG scales are Gaussian sigma; DoB scales are inverse disk cutoffs;
// Meyer scales parameterize the low-pass transition [1/(3s), 2/(3s)].
// Low-pass atoms have unit sum, and bands have zero sum and negative centers.
// Selection follows Mueller & Lobanov (2023), Eq. 19--21:
// |<B*Phi, residual>| / (||B*Phi||_2 ||Phi||_2).
// DoB positive bands are disjoint; DoG and Meyer bands overlap.
// DoB/Meyer kernels are sampled on the periodic Fourier grid.
class WaveletMSCleaner : public MatrixCleaner
{
public:
  WaveletMSCleaner();
  ~WaveletMSCleaner();
  // Shared with SpectralAsp: identical samples, sign and normalization.
  static void makeKernel(casacore::Matrix<casacore::Float>& kernel,
                         const casacore::String& family,
                         casacore::Float scale, casacore::Float next);
  void setWaveletType(const casacore::String& type);
  void makePsfScales() override;
  void makeDirtyScales() override;
  casacore::Bool makeScaleMasks() override;
  using MatrixCleaner::setscales;
  casacore::Bool setscales(const casacore::Vector<casacore::Float>& scales) override;

protected:
  void recordCleanComponent(casacore::Float amplitude, casacore::Float scale,
      const casacore::IPosition& position, const casacore::Matrix<casacore::Float>& kernel,
      const casacore::IPosition& lower, const casacore::IPosition& upper,
      const casacore::IPosition& kernelLower) override;
  void recordComponent(casacore::Int scale, casacore::Float amplitude,
                       const casacore::IPosition& position) const override;
  casacore::Bool periodicComponents() const override { return waveletType != "dog"; }
  void makeWavelet(casacore::Matrix<casacore::Float>& kernel,
                   casacore::Float scale, casacore::Float next);
  casacore::String waveletType = "dog";
  casacore::Float selectionScore(casacore::Int scale, casacore::Float peak,
      casacore::Float pixel, casacore::Float response,
      casacore::Float bias) const override;
  casacore::Float componentAmplitude(casacore::Int scale, casacore::Float score,
      casacore::Float pixel, casacore::Float response,
      casacore::Float bias) const override;
  casacore::Vector<casacore::Double> selectionNorms;
  casacore::Block<casacore::Matrix<casacore::Complex>> analysisXfrs;
  static void makeScaleDiff(casacore::Matrix<casacore::Float>& kernel,
                     const casacore::Float& sigma1, const casacore::Float& sigma2);
};
} // namespace casa
#endif
