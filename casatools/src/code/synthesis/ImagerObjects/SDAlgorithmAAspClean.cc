//# SDAlgorithmAAspClean.cc: Implementation of SDAlgorithmAAspClean classes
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

#include <synthesis/ImagerObjects/SDAlgorithmAAspClean.h>
#include <synthesis/ImagerObjects/stdcleaner/StdImageMath.h>

//# The Asp minor cycle is delegated to AspMatrixCleaner, whose public interface
//# is expressed in casacore Matrix/Array/Quantity, so those types remain at this
//# boundary.  Only the genuinely reducible pieces (the model-flux reduction)
//# and the previously unused includes have been de-casacored here.
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Quanta/Quantum.h>  // casacore::Quantity (Quantum<Double>)
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Logging/LogIO.h>

#include <algorithm>
#include <cstdlib>
#include <sstream>
#include <vector>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

  SDAlgorithmAAspClean::SDAlgorithmAAspClean(Float fusedThreshold, bool isSingle, Int largestScale, Int stoppointmode):
    SDAlgorithmBase(),
    itsMatPsf(), itsMatResidual(), itsMatModel(),
    itsCleaner(),
    itsStopPointMode(stoppointmode),
    itsMCsetup(true),
    itsFusedThreshold(fusedThreshold),
    itsPrevPsfWidth(0),
    itsIsSingle(isSingle),
    itsUserLargestScale(largestScale),
    itsUseStdAsp(false)
  {
    itsAlgorithmName = String("asp");
    // Opt-in: drive the casacore-free StdAspCleaner engine instead of the
    // casacore AspMatrixCleaner.  Default off (env unset) keeps the reference
    // asp behaviour; set CASA_STDCLEANER_ASP=1 to exercise the STL port.
    const char* env = std::getenv("CASA_STDCLEANER_ASP");
    itsUseStdAsp = (env != nullptr && env[0] != '\0' && env[0] != '0');
    if (itsUseStdAsp) {
      LogIO os(LogOrigin("SDAlgorithmAAspClean", "ctor", WHERE));
      os << "CASA_STDCLEANER_ASP set: using casacore-free StdAspCleaner engine."
         << LogIO::POST;
    }
  }

  SDAlgorithmAAspClean::~SDAlgorithmAAspClean()
  {

  }

  void SDAlgorithmAAspClean::initializeDeconvolver()
  {
    LogIO os(LogOrigin("SDAlgorithmAAspClean", "initializeDeconvolver", WHERE));
    AlwaysAssert((bool)itsImages, AipsError);

    itsImages->residual()->get( itsMatResidual, true );
    itsImages->model()->get( itsMatModel, true );
    itsImages->psf()->get( itsMatPsf, true );
    itsImages->mask()->get( itsMatMask, true );

    // --- casacore-free path: drive StdAspCleaner from the raw buffers --------
    // The casacore Matrix<Float>(nx,ny) storage is bit-identical to the
    // row-major (ny,nx) float* the engine expects, so getStorage() is a direct
    // hand-off (no transpose).  PSF width is computed casacore-free by StdPsfFit
    // inside setPsf(psf,nx,ny), replacing getPsfGaussianWidth.
    if (itsUseStdAsp)
    {
      const IPosition shp = itsMatPsf.shape();
      const int nx = shp(0), ny = shp(1);
      if (itsMCsetup)
      {
        Bool delPsf = false;
        const Float* psfp = itsMatPsf.getStorage(delPsf);
        const float width = itsStdAsp.setPsf(psfp, nx, ny);
        itsMatPsf.freeStorage(psfp, delPsf);
        itsStdAsp.setInitScaleXfrs();
        itsPrevPsfWidth = width;
        if (itsIsSingle) itsMCsetup = false;
      }
      // Repeated each minor-cycle start.
      Bool delMask = false;
      const Float* maskp = itsMatMask.getStorage(delMask);
      itsStdAsp.setInitScaleMasks(maskp, 0.99f);
      itsMatMask.freeStorage(maskp, delMask);
      // gain/niter/threshold are set per step in takeOneStep; seed with the
      // fused threshold, mirroring setaspcontrol(0,0,0)+setFusedThreshold.
      itsStdAsp.setControl(0.0f, 0, 0.0f, itsFusedThreshold, 0);
      Bool delRes = false;
      const Float* resp = itsMatResidual.getStorage(delRes);
      itsStdAsp.setDirty(resp, nx, ny);
      itsMatResidual.freeStorage(resp, delRes);
      // Seed the optimum (StdAspCleaner defines its scales internally); no
      // separate defineAspScales call is needed.
      itsStdAsp.getActiveSetAspen();
      return;
    }

    // Initialize the AspMatrixCleaner.
    // If it's single channel, this only needs to be computed once.
    // Otherwise, it needs to be called repeatedly at each minor cycle start to
    // get psf for each channel
    if (itsMCsetup)
    {
      Matrix<Float> tempMat(itsMatPsf);
      itsCleaner.setPsf(tempMat);
      // Initial scales are unchanged and only need to be
      // computed when psf width is updated
      const Float width = itsCleaner.getPsfGaussianWidth(*(itsImages->psf()));
      //if user does not provide the largest scale, we calculate it internally.
      itsCleaner.setUserLargestScale(itsUserLargestScale);
      // we do not use the shortest baseline approach below b/c of reasons in CAS-940 dated around Jan 2022
      // itsCleaner.getLargestScaleSize(*(itsImages->psf()));

      if (itsPrevPsfWidth != width)
      {
        itsPrevPsfWidth = width;
        itsCleaner.setInitScaleXfrs(width);
      }

      itsCleaner.stopPointMode( itsStopPointMode );
      itsCleaner.ignoreCenterBox( true ); // Clean full image
      // If it's single channel, we do not do the expensive set up repeatedly
      if (itsIsSingle)
        itsMCsetup = false;

      itsCleaner.setFusedThreshold(itsFusedThreshold);
    }

    // Parts to be repeated at each minor cycle start....
    itsCleaner.setInitScaleMasks(itsMatMask);
    itsCleaner.setaspcontrol(0, 0, 0, Quantity(0.0, "%"));/// Needs to come before the rest

    Matrix<Float> tempMat1;
    tempMat1.reference(itsMatResidual);
    itsCleaner.setDirty( tempMat1 );
    // InitScaleXfrs and InitScaleMasks should already be set
    itsScaleSizes.clear();
    itsScaleSizes = itsCleaner.getActiveSetAspen();
    itsScaleSizes.push_back(0.0); // put 0 scale
    itsCleaner.defineAspScales(itsScaleSizes);
  }


  void SDAlgorithmAAspClean::takeOneStep( float loopgain,
					  int cycleNiter,
					  float cycleThreshold,
					  float &peakresidual,
					  float &modelflux,
					  int &iterdone)
  {
    LogIO os( LogOrigin("SDAlgorithmAAspClean","takeOneStep", WHERE) );

    // --- casacore-free path: run StdAspCleaner::aspclean on the raw model ----
    if (itsUseStdAsp)
    {
      itsStdAsp.setControl(loopgain, cycleNiter, cycleThreshold, itsFusedThreshold, 0);
      Bool delModel = false;
      Float* modelp = itsMatModel.getStorage(delModel);  // read + updated in place
      const int retval = itsStdAsp.aspclean(modelp);
      itsMatModel.putStorage(modelp, delModel);
      iterdone = itsStdAsp.iterationDone();

      if( retval==-1 ) {os << LogIO::WARN << "AspClean minor cycle stopped on cleaning consecutive smallest scale" << LogIO::POST; }
      if( retval==-2 ) {os << LogIO::WARN << "AspClean minor cycle stopped at large scale negative or diverging" << LogIO::POST;}
      if( retval==-3 ) {os << LogIO::WARN << "AspClean minor cycle stopped because it is diverging" << LogIO::POST; }

      // Copy the engine's residual back and report peak/flux.
      const std::vector<float>& res = itsStdAsp.residual();
      Bool delRes = false;
      Float* resp = itsMatResidual.getStorage(delRes);
      std::copy(res.begin(), res.end(), resp);
      itsMatResidual.putStorage(resp, delRes);
      peakresidual = itsStdAsp.peakResidual();

      Bool deleteModel = false;
      const Float* modelStorage = itsMatModel.getStorage( deleteModel );
      modelflux = stdcleaner::sumArray( modelStorage, itsMatModel.nelements() );
      itsMatModel.freeStorage( modelStorage, deleteModel );
      return;
    }

    //# NOTE: the casacore-free StdAspCleaner engine (StdAspCleaner.{h,cc}) is a
    //# verified port of this minor cycle, but the tclean asp reference test
    //# (test_onefield_asp, gain=0.2) expects the exact convergence profile of
    //# casacore's FFTW + ALGLIB build to the 3rd-4th decimal; a PocketFFT-based
    //# build diverges more (the test itself documents asp's build-dependence).
    //# So asp keeps the casacore AspMatrixCleaner here to stay reference-exact,
    //# while StdAspCleaner remains available for casacore-free (astroviper) use.
    Quantity thresh(cycleThreshold, "Jy");
    itsCleaner.setaspcontrol(cycleNiter, loopgain, thresh, Quantity(0.0, "%"));
    Matrix<Float> tempModel;
    tempModel.reference( itsMatModel );

    itsCleaner.startingIteration( 0 );
    int retval = itsCleaner.aspclean( tempModel );
    iterdone = itsCleaner.numberIterations();

    if( retval==-1 ) {os << LogIO::WARN << "AspClean minor cycle stopped on cleaning consecutive smallest scale" << LogIO::POST; }
    if( retval==-2 ) {os << LogIO::WARN << "AspClean minor cycle stopped at large scale negative or diverging" << LogIO::POST;}
    if( retval==-3 ) {os << LogIO::WARN << "AspClean minor cycle stopped because it is diverging" << LogIO::POST; }

    // update residual - this is critical
    itsMatResidual = itsCleaner.getterResidual();
    peakresidual = itsCleaner.getterPeakResidual();

    // Model-flux reduction via the casacore-free STL helper.
    Bool deleteModel = false;
    const Float* modelStorage = itsMatModel.getStorage( deleteModel );
    modelflux = stdcleaner::sumArray( modelStorage, itsMatModel.nelements() );
    itsMatModel.freeStorage( modelStorage, deleteModel );
  }

  void SDAlgorithmAAspClean::finalizeDeconvolver()
  {
    (itsImages->residual())->put( itsMatResidual );
    (itsImages->model())->put( itsMatModel );
  }

} //# NAMESPACE CASA - END
