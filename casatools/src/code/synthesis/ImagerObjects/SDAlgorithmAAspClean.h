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

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/System/PGPlotter.h>

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>
#include <synthesis/MeasurementEquations/AspMatrixCleaner.h>
#include <memory>

namespace casa { //# NAMESPACE CASA - BEGIN

  /* Forware Declaration */
  class SIMinorCycleController;


  class SDAlgorithmAAspClean : public SDAlgorithmBase
  {
  public:

    // Empty constructor
    SDAlgorithmAAspClean(casacore::Float fusedThreshold = 0.0,
        bool isSingle = true, casacore::Int largestScale = -1,
        casacore::Int stoppointmode = -1,
        bool componentRelaxation = false,
        casacore::Float relaxConstraintRadius = 0.5f,
        casacore::Int relaxMaxComponents = 100,
        casacore::Int relaxMaxIter = 10000,
        casacore::Bool relaxPositive = true,
        casacore::Int relaxBlockIter = 5,
        casacore::Int relaxWalkSteps = 0,
        casacore::Float relaxWalkRadius = -1.0f,
        casacore::Float relaxWalkCooling = 0.7f,
        casacore::Float relaxMovedFraction = 0.25f,
        casacore::Int relaxSeed = 14844,
        const casacore::String& relaxObjective = "l2",
        casacore::Bool relaxSuperresolve = true,
        casacore::Float relaxSuperresolveFactor = 0.5f,
        casacore::Bool relaxFixedFlux = false,
        casacore::Float relaxAmplitudeReg = 0.1f,
        casacore::Float relaxPositionReg = 0.1f,
        casacore::Float relaxMinImprovement = 0.001f,
        casacore::Float relaxMaxPeakRatio = 0.0f,
        casacore::Float relaxMaxRoughnessRatio = 0.0f,
        casacore::Int relaxBacktrackSteps = 4,
        casacore::Float relaxBacktrackFactor = 0.5f,
        casacore::Float relaxRapidProgressRatio = 0.25f,
        casacore::Float relaxStalledProgressRatio = 0.78f,
        casacore::Int relaxRmsNormalizationIter = 100);
    virtual  ~SDAlgorithmAAspClean();

  protected:

    // Local functions to be overloaded by various algorithm deconvolvers.
    virtual void takeOneStep( casacore::Float loopgain, casacore::Int cycleNiter, casacore::Float cycleThreshold, casacore::Float &peakresidual, casacore::Float &modelflux, casacore::Int &iterdone );
    virtual void initializeDeconvolver();
    virtual void finalizeDeconvolver();
    void restore(std::shared_ptr<SIImageStore> imagestore) override;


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

    casacore::Array<casacore::Float> itsMatPsf, itsMatResidual, itsMatModel;
    casacore::Array<casacore::Float> itsMatMask;  // Make an array if we eventually use multi-term masks...

    std::unique_ptr<AspMatrixCleaner> itsCleaner;
    std::vector<casacore::Float> itsScaleSizes;
    casacore::Int itsStopPointMode;
    casacore::Float itsFusedThreshold;
    casacore::Int itsUserLargestScale;

    /*
    casacore::IPosition itsMaxPos;
    casacore::Float itsPeakResidual;
    casacore::Float itsModelFlux;
    */
    private:
    casacore::Bool itsMCsetup; // if we should do setup or not   
    casacore::Float itsPrevPsfWidth;
    bool itsIsSingle;
    casacore::Bool itsComponentRelaxation;
    casacore::Bool itsRelaxSuperresolve;
    casacore::Double itsCumulativeRelaxationRmsRatio;
    casacore::Double itsSuperresolutionBeamFactor;
    casacore::Int itsRelaxationTraceCycle;
    casacore::Bool itsHasPendingRelaxationTrace;
    casacore::Double itsPendingPostMinorResidualNorm;

  };

} //# NAMESPACE CASA - END

#endif
