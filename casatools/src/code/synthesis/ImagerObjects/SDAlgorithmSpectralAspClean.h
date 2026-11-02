//# AspMatrixCleaner.h: Minor Cycle for Asp deconvolution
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
//# $Id: AspMatrixCleaner.h Genie H. 2020-04-06 <mhsieh@nrao.edu $

#ifndef SYNTHESIS_SDALGORITHMSPECTRALASPCLEAN_H
#define SYNTHESIS_SDALGORITHMSPECTRALASPCLEAN_H
#include <synthesis/ImagerObjects/SDAlgorithmBase.h>
#include <synthesis/MeasurementEquations/SpectralAspCleaner.h>
namespace casa {
class SDAlgorithmSpectralAspClean : public SDAlgorithmBase {
public:
  explicit SDAlgorithmSpectralAspClean(const casacore::String& componentTable,
                                       casacore::Int maxComponents);
protected:
  void initializeDeconvolver() override;
  void finalizeDeconvolver() override;
  void takeOneStep(casacore::Float loopgain, casacore::Int cycleNiter,
                   casacore::Float cycleThreshold, casacore::Float& peakresidual,
                   casacore::Float& modelflux, casacore::Int& iterdone) override;
private:
  SpectralAspCleaner cleaner_;
  casacore::Array<casacore::Float> model_;
};
}
#endif
