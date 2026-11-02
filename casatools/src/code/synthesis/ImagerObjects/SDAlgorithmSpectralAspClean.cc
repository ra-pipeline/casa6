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

#include <synthesis/ImagerObjects/SDAlgorithmSpectralAspClean.h>
#include <synthesis/ImagerObjects/SIImageStore.h>
#include <casacore/casa/Arrays/ArrayMath.h>
using namespace casacore;
namespace casa {
SDAlgorithmSpectralAspClean::SDAlgorithmSpectralAspClean(
    const String& componentTable, Int maxComponents)
  : cleaner_(componentTable,maxComponents) {
  itsAlgorithmName="spectralasp";
}
void SDAlgorithmSpectralAspClean::initializeDeconvolver() {
  Array<Float> psf, residual, mask;
  itsImages->psf()->get(psf,true);
  itsImages->residual()->get(residual,true);
  itsImages->mask()->get(mask,true);
  itsImages->model()->get(model_,true);
  cleaner_.configure(Matrix<Float>(psf),Matrix<Float>(residual),Matrix<Float>(mask),
                     itsImages->model()->coordinates(),componentChannel_,componentPolarization_);
}
void SDAlgorithmSpectralAspClean::takeOneStep(Float, Int cycleNiter, Float,
                                             Float& peakresidual, Float& modelflux,
                                             Int& iterdone) {
  Matrix<Float> model(model_);
  iterdone=cleaner_.MFaspclean(model,cycleNiter);
  peakresidual=cleaner_.getterPeakResidual();
  modelflux=sum(model_);
}
void SDAlgorithmSpectralAspClean::finalizeDeconvolver() {
  itsImages->model()->put(model_);
  itsImages->residual()->put(cleaner_.getterResidual());
}
}
