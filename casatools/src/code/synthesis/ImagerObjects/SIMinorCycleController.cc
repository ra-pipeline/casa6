//# SIISubterBot.cc: This file contains the implementation of the SISubIterBot class.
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

#include <synthesis/ImagerObjects/SIMinorCycleController.h>

#include <casacore/casa/Containers/Record.h>

#include <algorithm>
#include <cmath>
#include <math.h>

#include <stdcasa/CasaSTL/CasaException.h>
#include <stdcasa/CasaSTL/CasaLog.h>
#include <stdcasa/CasaSTL/CasaRecordBridge.h>
#include <stdcasa/CasaSTL/CasaRecordFieldId.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  using stl_native::AipsError;
  using stl_native::Array;
  using stl_native::Bool;
  using stl_native::Double;
  using stl_native::Float;
  using stl_native::Int;
  using stl_native::IPosition;
  using stl_native::LogIO;
  using stl_native::LogOrigin;
  using stl_native::Record;
  using stl_native::RecordFieldId;
  using stl_native::uInt;

  SIMinorCycleController::SIMinorCycleController():
                                itsCycleNiter(0),
                                itsCycleThreshold(0.0),
                                itsNsigmaThreshold(0.0),
                                itsLoopGain(0.1),
                                itsIsThresholdReached(false),
                                itsUpdatedModelFlag(false),
                                itsIterDone(0),
                                itsCycleIterDone(0),
                                itsTotalIterDone(0),
                                itsMaxCycleIterDone(0),
                                itsPeakResidual(0),
                                itsIntegratedFlux(0),
                                itsMaxPsfSidelobe(0),
                                itsMinResidual(0),itsMinResidualNoMask(0),
                                itsPeakResidualNoMask(0), itsNsigma(0),
                                itsMadRMS(0), itsMaskSum(0),
                                itsSummaryMinor(IPosition(2, SIMinorCycleController::nSummaryFields,
                                                            0)),
				itsDeconvolverID(0)
  {}

  SIMinorCycleController::~SIMinorCycleController(){}

  Int SIMinorCycleController::majorCycleRequired(Float currentPeakResidual)
  {
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,CASA_STL_NATIVE_WHERE) );

    Int stopCode=0;

    if (itsCycleIterDone >= itsCycleNiter ) {stopCode=1;}
    os << LogIO::DEBUG1<< "itsNsigmaThreshoild="<<itsNsigmaThreshold<<" itsCycleThreshold="<<itsCycleThreshold<<" currentPeakRes="<<currentPeakResidual<<LogIO::POST;
    if (itsCycleThreshold >= itsNsigmaThreshold) {
      if( std::fabs(currentPeakResidual) <= itsCycleThreshold ) {
        stopCode=2;
      }
    }
    else {
      if( std::fabs(currentPeakResidual) <= itsNsigmaThreshold && !(itsIterDiff<=0)) { if (itsNsigma!=0.0) stopCode=6; }
    }
    if( itsIterDiff==0 ) {stopCode=3;}
    if( itsIterDiff>0 &&
	( std::fabs(itsMinResidual) > 0.0 ) &&
	( std::fabs(currentPeakResidual) - std::fabs(itsMinResidual) )/ std::fabs(itsMinResidual) >0.1  )
      {stopCode=4;}

    return stopCode;
  }

  Float SIMinorCycleController::getLoopGain()
  {
    return itsLoopGain;
  }

  void SIMinorCycleController::setUpdatedModelFlag(Bool updatedmodel)
  {
    itsUpdatedModelFlag = updatedmodel;
  }

  void SIMinorCycleController::incrementMinorCycleCount(Int itersDonePerStep)
  {
    itsIterDiff = itersDonePerStep;
    itsIterDone += itersDonePerStep;
    itsTotalIterDone += itersDonePerStep;
    itsCycleIterDone += itersDonePerStep;
  }

  Float SIMinorCycleController::getPeakResidual()
  {
    return itsPeakResidual;
  }

  void SIMinorCycleController::setPeakResidual(Float peakResidual)
  {
    itsPeakResidual = peakResidual;

    if( itsMinResidual > itsPeakResidual )
      itsMinResidual = itsPeakResidual;
  }

  void SIMinorCycleController::setPeakResidualNoMask(Float peakResidual)
  {
    itsPeakResidualNoMask = peakResidual;

    if( itsMinResidualNoMask > itsPeakResidualNoMask )
      itsMinResidualNoMask = itsPeakResidualNoMask;
  }

  void SIMinorCycleController::setMadRMS(Float madRMS)
  {
    itsMadRMS = madRMS;
  }

  Float SIMinorCycleController::getNsigma()
  {
    return itsNsigma;
  }

  void SIMinorCycleController::setNsigma(Float nSigma)
  {
    itsNsigma = nSigma;
  }

  void SIMinorCycleController::setNsigmaThreshold(Float nsigmaThreshold)
  {
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,CASA_STL_NATIVE_WHERE) );
    itsNsigmaThreshold = nsigmaThreshold;
  }

  void SIMinorCycleController::setPBMask(Float pbMaskLevel)
  {
    itsPBMaskLevel = pbMaskLevel;
  }

  void SIMinorCycleController::setMaskSum(Float maskSum)
  {
    itsMaskSum = maskSum;
  }

  void SIMinorCycleController::setFullSummary(bool fullSummary)
  {
    itsFullSummary = fullSummary;
  }

  void SIMinorCycleController::resetMinResidual()
  {
    itsMinResidual = itsPeakResidual;
    itsIterDiff=-1;
  }

  Float SIMinorCycleController::getIntegratedFlux()
  {
    return itsIntegratedFlux;
  }

  void SIMinorCycleController::addIntegratedFlux(Float integratedFlux)
  {
    itsIntegratedFlux += integratedFlux;
  }

  Float SIMinorCycleController::getMaxPsfSidelobe()
  {
    return itsMaxPsfSidelobe;
  }

  void SIMinorCycleController::setMaxPsfSidelobe(Float maxPsfSidelobe)
  {
    itsMaxPsfSidelobe = maxPsfSidelobe;
  }

  Int SIMinorCycleController::getIterDone()
  {
    return itsIterDone;
  }

  Int SIMinorCycleController::getCycleNiter()
  {
    return itsCycleNiter;
  }

  Float SIMinorCycleController::getCycleThreshold()
  {
    return itsCycleThreshold;
  }

  Bool SIMinorCycleController::isThresholdReached()
  {
    return itsIsThresholdReached;
  }

  Record SIMinorCycleController::getCycleExecutionRecord() {
    LogIO os( LogOrigin("SISkyModel",__FUNCTION__,CASA_STL_NATIVE_WHERE) );
    Record returnRecord;

    returnRecord.define( RecordFieldId("iterdone"),  itsIterDone);
    returnRecord.define(RecordFieldId("peakresidual"), itsPeakResidual);
    returnRecord.define(RecordFieldId("updatedmodelflag"),
                        itsUpdatedModelFlag);
    returnRecord.define(RecordFieldId("summaryminor"), itsSummaryMinor);
    returnRecord.define(RecordFieldId("updatedmodelflag"),
                        itsUpdatedModelFlag);
    returnRecord.define(RecordFieldId("maxcycleiterdone"),
                        itsMaxCycleIterDone);
    returnRecord.define( RecordFieldId("peakresidualnomask"), itsPeakResidualNoMask);

    return returnRecord;
  }

  casacore::Record SIMinorCycleController::getCycleExecutionRecordCasacore() {
    return stl_native::recordToCasacore(getCycleExecutionRecord());
  }

  Float SIMinorCycleController::getPBMask() {
    return itsPBMaskLevel;
  }

  Record SIMinorCycleController::getCycleInitializationRecord() {
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,CASA_STL_NATIVE_WHERE) );

    Record returnRecord;

    itsIterDone = 0;
    itsIterDiff = -1;
    int nSummaryFields = !itsFullSummary ? 7 : SIMinorCycleController::nSummaryFields;
    itsSummaryMinor.resize( IPosition( 2, nSummaryFields, 0) , true );

    returnRecord.define(RecordFieldId("peakresidual"), itsPeakResidual);
    returnRecord.define(RecordFieldId("maxpsfsidelobe"), itsMaxPsfSidelobe);
    returnRecord.define( RecordFieldId("peakresidualnomask"), itsPeakResidualNoMask);
    returnRecord.define( RecordFieldId("madrms"), itsMadRMS);
    returnRecord.define( RecordFieldId("masksum"), itsMaskSum);
    returnRecord.define( RecordFieldId("nsigmathreshold"), itsNsigmaThreshold);
    returnRecord.define( RecordFieldId("nsigma"), itsNsigma);
    returnRecord.define( RecordFieldId("fullsummary"), static_cast<Bool>(itsFullSummary));
    returnRecord.define(RecordFieldId("summaryminor"), itsSummaryMinor);

    return returnRecord;
  }

  casacore::Record SIMinorCycleController::getCycleInitializationRecordCasacore() {
    return stl_native::recordToCasacore(getCycleInitializationRecord());
  }

  void SIMinorCycleController::setCycleControls(Record &recordIn) {
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,CASA_STL_NATIVE_WHERE) );

    if (recordIn.isDefined("cycleniter"))
      {recordIn.get(RecordFieldId("cycleniter"), itsCycleNiter);}
    else
      {throw(AipsError("cycleniter not defined in input minor-cycle controller") );}

    if (recordIn.isDefined("cyclethreshold"))
      {recordIn.get(RecordFieldId("cyclethreshold"),itsCycleThreshold);}
    else
      {throw(AipsError("cyclethreshold not defined in input minor-cycle controller") );}

    if (recordIn.isDefined("thresholdreached"))
      {recordIn.get(RecordFieldId("thresholdreached"), itsIsThresholdReached);}
    else
      { throw(AipsError("thresholdreached not defined in input minor-cycle controller") );}

    if (recordIn.isDefined("loopgain"))
      {recordIn.get(RecordFieldId("loopgain"), itsLoopGain);}
    else
      {throw(AipsError("loopgain not defined in input minor-cycle controller") );}

    if (recordIn.isDefined("nsigma"))
      {recordIn.get(RecordFieldId("nsigma"), itsNsigma);}
    else
      { throw(AipsError(" nsigma is not defined in input minor-cycle controller ") );}

    itsMaxCycleIterDone = 0;
    itsCycleIterDone = 0;
    itsUpdatedModelFlag = false;
  }

  void SIMinorCycleController::setCycleControls(casacore::Record& recordIn) {
    stl_native::Record local = stl_native::recordFromCasacore(recordIn);
    setCycleControls(local);
    recordIn = stl_native::recordToCasacore(local);
  }

  void SIMinorCycleController::resetCycleIter(){
    itsMaxCycleIterDone = std::max(itsCycleIterDone, itsMaxCycleIterDone);
    itsCycleIterDone = 0;
  }

  void SIMinorCycleController::addSummaryMinor(uInt deconvolverid, uInt chan, uInt pol,
                                               Int cycleStartIter, Int startIterDone, Float startmodelflux, Float startpeakresidual, Float startpeakresidualnomask,
                                               Float modelflux, Float peakresidual, Float peakresidualnomask, Float masksum, Int mpiRank, Int stopCode, bool fullsummary)
  {
    LogIO os( LogOrigin("SIMinorCycleController", __FUNCTION__ ,CASA_STL_NATIVE_WHERE) );
    IPosition shp = itsSummaryMinor.shape();
    int nSummaryFields = !fullsummary ? 7 : SIMinorCycleController::nSummaryFields;
    if( shp.nelements() != 2 || shp[0] != nSummaryFields )
      throw(AipsError("Internal error in shape of minor-cycle summary record"));
     itsSummaryMinor.resize( IPosition( 2, nSummaryFields, shp[1]+1 ) , true );
     itsSummaryMinor( IPosition(2, 0, shp[1] ) ) = itsIterDone - startIterDone;
     itsSummaryMinor( IPosition(2, 1, shp[1] ) ) = (Double) peakresidual;
     itsSummaryMinor( IPosition(2, 2, shp[1] ) ) = (Double) modelflux;
     itsSummaryMinor( IPosition(2, 3, shp[1] ) ) = itsCycleThreshold;
     itsSummaryMinor( IPosition(2, 4, shp[1] ) ) = deconvolverid;
     itsSummaryMinor( IPosition(2, 5, shp[1] ) ) = chan;
     itsSummaryMinor( IPosition(2, 6, shp[1] ) ) = pol;
     if (fullsummary) {
         itsSummaryMinor( IPosition(2, 7, shp[1] ) ) = cycleStartIter;
         itsSummaryMinor( IPosition(2, 8, shp[1] ) ) = startIterDone;
         itsSummaryMinor( IPosition(2, 9, shp[1] ) ) = (Double) startpeakresidual;
         itsSummaryMinor( IPosition(2, 10, shp[1] ) ) = (Double) startmodelflux;
         itsSummaryMinor( IPosition(2, 11, shp[1] ) ) = (Double) startpeakresidualnomask;
         itsSummaryMinor( IPosition(2, 12, shp[1] ) ) = (Double) peakresidualnomask;
         itsSummaryMinor( IPosition(2, 13, shp[1] ) ) = (Double) masksum;
         itsSummaryMinor( IPosition(2, 14, shp[1] ) ) = mpiRank;
         itsSummaryMinor( IPosition(2, 15, shp[1] ) ) = 0;
         itsSummaryMinor( IPosition(2, 16, shp[1] ) ) = stopCode;
     }

  }

} //# NAMESPACE CASA - END
