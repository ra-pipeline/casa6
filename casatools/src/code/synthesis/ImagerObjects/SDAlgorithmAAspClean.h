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
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <casacore/casa/System/PGPlotter.h>

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>
#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  /* Forware Declaration */
  class SIMinorCycleController;


  class SDAlgorithmAAspClean : public SDAlgorithmBase
  {
  public:

    // Empty constructor
    SDAlgorithmAAspClean(stl::Float fusedThreshold = 0.0, bool isSingle = true, stl::Int largestScale = -1, stl::Int stoppointmode = -1);
    virtual  ~SDAlgorithmAAspClean();

  protected:

    // Local functions to be overloaded by various algorithm deconvolvers.
    virtual void takeOneStep( stl::Float loopgain, stl::Int cycleNiter, stl::Float cycleThreshold, stl::Float &peakresidual, stl::Float &modelflux, stl::Int &iterdone );
    virtual void initializeDeconvolver();
    virtual void finalizeDeconvolver();


    /*
    void findNextComponent( stl::Float loopgain );
    void updateModel();
    void updateResidual();
    */

    /*
    stl::SubImage<stl::Float> itsResidual, itsPsf, itsModel, itsImage;
    stl::Float itsComp;
    */
    //stl::SubImage<stl::Float> itsResidual, itsPsf, itsModel, itsImage;

    stl::Array<stl::Float> itsMatPsf, itsMatResidual, itsMatModel;
    stl::Array<stl::Float> itsMatMask;  // Make an array if we eventually use multi-term masks...

    AspMatrixCleaner itsCleaner;
    std::vector<stl::Float> itsScaleSizes;
    stl::Int itsStopPointMode;
    stl::Float itsFusedThreshold;
    stl::Int itsUserLargestScale;

    /*
    stl::IPosition itsMaxPos;
    stl::Float itsPeakResidual;
    stl::Float itsModelFlux;
    */
    private:
    stl::Bool itsMCsetup; // if we should do setup or not   
    stl::Float itsPrevPsfWidth;
    bool itsIsSingle;

  };

} //# NAMESPACE CASA - END

#endif
