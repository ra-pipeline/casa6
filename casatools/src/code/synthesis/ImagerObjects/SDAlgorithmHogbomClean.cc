//# SDAlgorithmHogbomClean.cc: Implementation of SDAlgorithmHogbomClean classes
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
//# $Id$
//#
//# ---------------------------------------------------------------------------
//# The Hogbom minor cycle itself no longer depends on casacore or on the
//# historical Fortran routine `hclean`: it lives in the STL-only, C++23,
//# std::mdspan-based kernel casa::stdcleaner::hogbomCleanStep.  What remains in
//# this file is the thin adaptor that moves image data between the casacore
//# SIImageStore and that kernel, which is the only casacore boundary that
//# cannot be removed without also rewriting SDAlgorithmBase / SIImageStore
//# (out of scope here).

#include <synthesis/ImagerObjects/SDAlgorithmHogbomClean.h>
#include <synthesis/ImagerObjects/stdcleaner/HogbomCleanStd.h>

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>

#include <sstream>

using namespace casacore;

namespace casa { //# NAMESPACE CASA - BEGIN

namespace {

// Copy one casacore image plane into a contiguous std::vector<float> and record
// its (nx, ny) shape.  The array returned by get(..., removeDegenerateAxes) is
// contiguous, so its storage maps directly onto the vector.
void loadPlane(ImageInterface<Float>* image, std::vector<float>& dst,
               int& nx, int& ny) {
  Array<Float> tmp;
  image->get(tmp, true);  // drop degenerate axes -> 2-D (nx, ny)
  const IPosition shp = tmp.shape();
  nx = shp[0];
  ny = (tmp.ndim() > 1) ? shp[1] : 1;
  Bool deleteIt = false;
  const Float* p = tmp.getStorage(deleteIt);
  dst.assign(p, p + tmp.nelements());
  tmp.freeStorage(p, deleteIt);
}

// Write a contiguous std::vector<float> plane back into a casacore image,
// reproducing exactly the (nx, ny) shape used when the plane was loaded.
void storePlane(ImageInterface<Float>* image, std::vector<float>& src,
                int nx, int ny) {
  Array<Float> out(IPosition(2, nx, ny), src.data(), SHARE);
  image->put(out);
}

}  // namespace

  SDAlgorithmHogbomClean::SDAlgorithmHogbomClean():
    SDAlgorithmBase()
 {
   itsAlgorithmName = String("Hogbom");
 }

  SDAlgorithmHogbomClean::~SDAlgorithmHogbomClean()
 {

 }

  void SDAlgorithmHogbomClean::initializeDeconvolver()
  {
    LogIO os( LogOrigin("SDAlgorithmHogbomClean","initializeDeconvolver",WHERE) );

    loadPlane( itsImages->residual().get(), itsMatResidual, itsNx, itsNy );
    loadPlane( itsImages->model().get(),    itsMatModel,    itsNx, itsNy );
    loadPlane( itsImages->psf().get(),      itsMatPsf,      itsNx, itsNy );
    loadPlane( itsImages->mask().get(),     itsMatMask,     itsNx, itsNy );
  }


  void SDAlgorithmHogbomClean::takeOneStep( float loopgain,
					    int cycleNiter,
					    float cycleThreshold,
					    float &peakresidual,
					    float &modelflux,
					    int &iterdone)
  {
    LogIO os( LogOrigin("SDAlgorithmHogbomClean","takeOneStep",WHERE) );

    // Preserve the historical per-iteration peak reporting (single-polarisation
    // branch of the old Fortran "msgput" callback) via LogIO.  px/py are 1-based
    // and a negative iter marks the final report for the plane.
    stdcleaner::HogbomMsgCallback msg =
      [&os](int npol, int /*pol*/, int iter, int px, int py, float peak) {
        if( npol >= 0 ) {
          std::ostringstream o;
          if( iter == 0 )
            o << "Before iteration, peak is " << peak << " at " << px-1 << "," << py-1;
          else if( iter > -1 )
            o << "Iteration " << iter << " peak is " << peak << " at " << px-1 << "," << py-1;
          else
            o << "Final iteration " << std::abs(iter) << " peak is " << peak << " at " << px-1 << "," << py-1;
          os << LogIO::NORMAL1 << o.str() << LogIO::POST;
        }
      };

    // The historical implementation always cleaned with the mask enabled
    // (domask=1), over the full image, with cyclespeedup disabled and starting
    // iteration 0.
    const stdcleaner::HogbomStepResult res = stdcleaner::hogbomCleanStep(
        itsMatModel.data(), itsMatResidual.data(), itsMatPsf.data(),
        itsMatMask.data(), itsNx, itsNy, /*useMask=*/true, loopgain, cycleNiter,
        cycleThreshold, /*cycleSpeedup=*/-1.0f, /*startIter=*/0, msg);

    iterdone = res.iterdone;

    itsPeakResidual = res.peakResidual;
    peakresidual = res.peakResidual;
    modelflux = res.modelFlux;
  }

  void SDAlgorithmHogbomClean::finalizeDeconvolver()
  {
    storePlane( itsImages->residual().get(), itsMatResidual, itsNx, itsNy );
    storePlane( itsImages->model().get(),    itsMatModel,    itsNx, itsNy );
  }


} //# NAMESPACE CASA - END
