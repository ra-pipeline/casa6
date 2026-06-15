//# SISubterBot.h: This file contains the interface definition SISubIterBot class
//#
//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)
//#  Copyright (C) Associated Universities, Inc. Washington DC, USA 2011, All rights reserved.
//#  Copyright (C) European Southern Observatory, 2011, All rights reserved.
//#
//#  This library is free software; you can redistribute it and/or
//#  modify it under the terms of the GNU Lesser General Public
//#  License as published by the Free software Foundation; either
//#  version 2.1 of the License, or (at your option) any later version.
//#
//#  This library is distributed in the hope that it will be useful,
//#  but WITHOUT ANY WARRANTY, without even the implied warranty of
//#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
//#  Lesser General Public License for more details.
//#
//#  You should have received a copy of the GNU Lesser General Public
//#  License along with this library; if not, write to the Free Software
//#  Foundation, Inc., 59 Temple Place, Suite 330, Boston,
//#  MA 02111-1307  USA
//# $Id: $

#ifndef SYNTHESIS_MINORCYCLECONTROLLER
#define SYNTHESIS_MINORCYCLECONTROLLER

#include <sys/time.h>

#include <stdcasa/CasaSTL/CasaArray.h>
#include <stdcasa/CasaSTL/CasaRecord.h>
#include <stdcasa/CasaSTL/CasaTypes.h>

namespace casacore {
  class Record;
}

namespace casa { //# NAMESPACE CASA - BEGIN

  class SIMinorCycleController
 {
  public:
    static const stl_native::Int nSummaryFields = 17;

    SIMinorCycleController( const SIMinorCycleController& ) = delete;
    SIMinorCycleController &operator=( const SIMinorCycleController& ) = delete;
    SIMinorCycleController();

    virtual ~SIMinorCycleController();

    virtual stl_native::Int majorCycleRequired(stl_native::Float currentPeakResidual);

    void setCycleControls(stl_native::Record& recordIn);
    void setCycleControls(casacore::Record& recordIn);

    stl_native::Record getCycleExecutionRecord();
    casacore::Record getCycleExecutionRecordCasacore();

    stl_native::Record getCycleInitializationRecord();
    casacore::Record getCycleInitializationRecordCasacore();

    stl_native::Float getLoopGain();

    void incrementMinorCycleCount(stl_native::Int itersDonePerStep=1);

    stl_native::Int getIterDone();
    stl_native::Int getCycleNiter();
    stl_native::Float getCycleThreshold();
    stl_native::Bool isThresholdReached();

    stl_native::Float getPBMask();

    void resetCycleIter();

    void setUpdatedModelFlag(stl_native::Bool updatedmodel);

   void addSummaryMinor(stl_native::uInt deconvolverid, stl_native::uInt channel, stl_native::uInt polarity,
                        stl_native::Int cycleStartIter, stl_native::Int startIterDone, stl_native::Float startmodel, stl_native::Float startpeakresidual, stl_native::Float startpeakresidualnomask,
                        stl_native::Float model, stl_native::Float peakresidual, stl_native::Float peakresidualnomask, stl_native::Float masksum, stl_native::Int mpiRank, stl_native::Int stopCode, bool fullsummary);

    stl_native::Float getPeakResidual();
    stl_native::Float getIntegratedFlux();
    stl_native::Float getMaxPsfSidelobe();

    stl_native::Float getNsigma();

    void setPeakResidual(stl_native::Float peakResidual);
    void setPeakResidualNoMask(stl_native::Float peakResidual);
    void addIntegratedFlux(stl_native::Float integratedFlux);
    void setMaxPsfSidelobe(stl_native::Float maxPsfSidelobe);
   void setMadRMS(stl_native::Float madRMS);
   void setNsigmaThreshold(stl_native::Float nsigmaThreshold);
   void setMaskSum(stl_native::Float maskSum);
   void setNsigma(stl_native::Float nsigma);

   void setPBMask(stl_native::Float pbMaskLevel);
   void setFullSummary(bool fullSummary);

   void resetMinResidual();

 protected:
    stl_native::Int    itsCycleNiter;
    stl_native::Float itsCycleThreshold;
    stl_native::Float itsNsigmaThreshold;
    stl_native::Float itsLoopGain;
    stl_native::Bool itsIsThresholdReached;

    stl_native::Bool  itsUpdatedModelFlag;

    stl_native::Int   itsIterDone;
    stl_native::Int   itsCycleIterDone;
   stl_native::Int   itsIterDiff;

    stl_native::Int   itsTotalIterDone;
    stl_native::Int   itsMaxCycleIterDone;

   stl_native::Float itsPeakResidual;
   stl_native::Float itsIntegratedFlux;
   stl_native::Float itsMaxPsfSidelobe;

   stl_native::Float itsMinResidual;
   stl_native::Float itsMinResidualNoMask;
   stl_native::Float itsPeakResidualNoMask;
   stl_native::Float itsNsigma;
   stl_native::Float itsMadRMS;
   stl_native::Float itsMaskSum;

   stl_native::Float itsPBMaskLevel;

    stl_native::Array<stl_native::Double> itsSummaryMinor;
    stl_native::Int itsDeconvolverID;
    bool itsFullSummary;
  };


} //# NAMESPACE CASA - END

#endif /* SISUBITERBOT_H_ */
