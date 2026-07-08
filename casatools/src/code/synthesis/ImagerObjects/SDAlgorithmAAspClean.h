//# SDAlgorithmAAspClean.h: Definition for SDAlgorithmAAspClean
//# Copyright (C) 1996,1997,1998,1999,2000,2002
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#ifndef SYNTHESIS_SDALGORITHMAASPCLEAN_H
#define SYNTHESIS_SDALGORITHMAASPCLEAN_H

#include <vector>

#include <casacore/casa/Arrays/Array.h>

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>
//# AspMatrixCleaner is the casacore minor-cycle engine this adaptor drives by
//# default.  A casacore-free port (stdcleaner/StdAspCleaner) exists and is
//# verified; it is selected at run time by the CASA_STDCLEANER_ASP environment
//# variable (see the note in SDAlgorithmAAspClean.cc::takeOneStep).  The default
//# stays on casacore to remain bit-close to the tclean asp reference values,
//# which depend on the exact FFTW/ALGLIB convergence profile.
#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>
#include <synthesis/ImagerObjects/stdcleaner/StdAspCleaner.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  /* Forware Declaration */
  class SIMinorCycleController;


  class SDAlgorithmAAspClean : public SDAlgorithmBase
  {
  public:

    // Empty constructor
    SDAlgorithmAAspClean(float fusedThreshold = 0.0, bool isSingle = true, int largestScale = -1, int stoppointmode = -1);
    virtual  ~SDAlgorithmAAspClean();

  protected:

    // Local functions to be overloaded by various algorithm deconvolvers.
    // (casacore::Float is float and casacore::Int is int, so these match the
    //  SDAlgorithmBase virtuals while staying casacore-free at this signature.)
    virtual void takeOneStep( float loopgain, int cycleNiter, float cycleThreshold, float &peakresidual, float &modelflux, int &iterdone );
    virtual void initializeDeconvolver();
    virtual void finalizeDeconvolver();


    /*
    void findNextComponent( casacore::Float loopgain );
    void updateModel();
    void updateResidual();
    */

    /*
    casacore::SubImage<casacore::Float> itsResidual, itsPsf, itsModel, itsImage;
    casacore::Float itsComp;
    */
    //casacore::SubImage<casacore::Float> itsResidual, itsPsf, itsModel, itsImage;

    //# These buffers are handed to AspMatrixCleaner as casacore Matrix/Array, so
    //# they keep the casacore array type at that boundary.
    casacore::Array<casacore::Float> itsMatPsf, itsMatResidual, itsMatModel;
    casacore::Array<casacore::Float> itsMatMask;  // Make an array if we eventually use multi-term masks...

    AspMatrixCleaner itsCleaner;
    //# Casacore-free minor-cycle engine, used instead of itsCleaner when
    //# itsUseStdAsp is set (env CASA_STDCLEANER_ASP).  Driven from raw float*
    //# buffers (the casacore Matrix storage is bit-identical to the row-major
    //# layout the engine expects).
    stdcleaner::StdAspCleaner itsStdAsp;
    std::vector<float> itsScaleSizes;
    int itsStopPointMode;
    float itsFusedThreshold;
    int itsUserLargestScale;

    /*
    casacore::IPosition itsMaxPos;
    casacore::Float itsPeakResidual;
    casacore::Float itsModelFlux;
    */
    private:
    bool itsMCsetup; // if we should do setup or not
    float itsPrevPsfWidth;
    bool itsIsSingle;
    bool itsUseStdAsp;  // drive StdAspCleaner (casacore-free) instead of itsCleaner

  };

} //# NAMESPACE CASA - END

#endif
