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

/* Records Interface */
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/casa/Exceptions/Error.h>
#include <math.h> // For FLT_MAX
#include <algorithm> // std::max
#include <stdexcept>

namespace casa { //# NAMESPACE CASA - BEGIN
  
  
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
                                itsSummaryMinor(casacore::IPosition(2, SIMinorCycleController::nSummaryFields, 0)),
				itsDeconvolverID(0) 
  {}



  SIMinorCycleController::~SIMinorCycleController(){}


  int SIMinorCycleController::majorCycleRequired(float currentPeakResidual)
  {
    casacore::LogIO os( casacore::LogOrigin("SIMinorCycleController",__FUNCTION__,WHERE) );

    int stopCode=0;

    // Reached iteration limit
    if (itsCycleIterDone >= itsCycleNiter ) {stopCode=1;}
    // Reached cyclethreshold
    //if( fabs(currentPeakResidual) <= itsCycleThreshold ) { stopCode=2; }
    // Reached cyclethreshold or n-sigma threshold
    //debug (TT)
    //os << LogIO::DEBUG1<< "itsNsigma="<<itsNsigma<<" itsIterDiff="<<itsIterDiff<<LogIO::POST;
    os << casacore::LogIO::DEBUG1<< "itsNsigmaThreshoild="<<itsNsigmaThreshold<<" itsCycleThreshold="<<itsCycleThreshold<<" currentPeakRes="<<currentPeakResidual<<casacore::LogIO::POST;
    if (itsCycleThreshold >= itsNsigmaThreshold) {
      //if( fabs(currentPeakResidual) <= itsCycleThreshold ) { stopCode=2; }
      if( fabs(currentPeakResidual) <= itsCycleThreshold ) { 
        //itsNsigmaThreshold = 0.0; // since stopped by gobal threshold, reset itsNsigmaThreshold 
        stopCode=2; 
      }
    }
    else {
      if( fabs(currentPeakResidual) <= itsNsigmaThreshold && !(itsIterDiff<=0)) { if (itsNsigma!=0.0) stopCode=6; }
    }
    // Zero iterations done
    if( itsIterDiff==0 ) {stopCode=3;}
    // Diverged : CAS-8767, CAS-8584
    //cout << " itsIterDiff : " << itsIterDiff << "  itsPeak : " << itsPeakResidual << " currentPeak : " << currentPeakResidual << " itsMin : " << itsMinResidual << " stopcode so far : " << stopCode ;
    if( itsIterDiff>0 &&
	( fabs(itsMinResidual) > 0.0 ) && 
	( fabs(currentPeakResidual) - fabs(itsMinResidual) )/ fabs(itsMinResidual) >0.1  ) 
      {stopCode=4;}

   //  cout << " -> " << stopCode << endl;

    /*    // Going nowhere
    if( itsIterDiff > 1500 && 
	( fabs(itsPeakResidual) > 0.0 ) && 
	( fabs(currentPeakResidual) - fabs(itsPeakResidual) )/ fabs(itsPeakResidual) < itsLoopGain  ) 
      {stopCode=5;}
    */

    return stopCode;


  }


  float SIMinorCycleController::getLoopGain()
  {
    return itsLoopGain;
  }
  
  
  void SIMinorCycleController::setUpdatedModelFlag(bool updatedmodel)
  {
    itsUpdatedModelFlag = updatedmodel;
  }

  void SIMinorCycleController::incrementMinorCycleCount(int itersDonePerStep)
  {
    /*
    if( itersDonePerStep <= 0 )
      {
	LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,WHERE) );
	os << LogIO::WARN << "Zero iterations done after " << itsCycleIterDone << LogIO::POST;
      }
    */

    itsIterDiff = itersDonePerStep;
    itsIterDone += itersDonePerStep;
    itsTotalIterDone += itersDonePerStep;
    itsCycleIterDone += itersDonePerStep;
  }

  float SIMinorCycleController::getPeakResidual()
  {
    return itsPeakResidual;
  }

  // This is the max residual across all channels/stokes (subimages).
  // This is returned in the end-minor-cycle record.
  /// TODO : Make arrays/lists for peakresidual per 'subimage'. Max over subims gets returned.
  void SIMinorCycleController::setPeakResidual(float peakResidual)
  {
    itsPeakResidual = peakResidual;
    //    cout << "Setting peak res (SIMinorCycleController) : " << itsPeakResidual << endl;

    if( itsMinResidual > itsPeakResidual )
      itsMinResidual = itsPeakResidual;

  }

  void SIMinorCycleController::setPeakResidualNoMask(float peakResidual)
  {
    itsPeakResidualNoMask = peakResidual;

    if( itsMinResidualNoMask > itsPeakResidualNoMask )
      itsMinResidualNoMask = itsPeakResidualNoMask;

  }

  void SIMinorCycleController::setMadRMS(float madRMS)
  {
    itsMadRMS = madRMS;
  }

  float SIMinorCycleController::getNsigma()
  {
    return itsNsigma;
  }

  void SIMinorCycleController::setNsigma(float nSigma)
  {
    itsNsigma = nSigma;
  }

  void SIMinorCycleController::setNsigmaThreshold(float nsigmaThreshold)
  {
    itsNsigmaThreshold = nsigmaThreshold;
  }

  void SIMinorCycleController::setPBMask(float pbMaskLevel)
  {
    itsPBMaskLevel = pbMaskLevel;
  }

  void SIMinorCycleController::setMaskSum(float maskSum)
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

  float SIMinorCycleController::getIntegratedFlux()
  {
    return itsIntegratedFlux;
  }

  void SIMinorCycleController::addIntegratedFlux(float integratedFlux)
  {
    itsIntegratedFlux += integratedFlux;
  }

  float SIMinorCycleController::getMaxPsfSidelobe()
  {
    return itsMaxPsfSidelobe;
  }

  void SIMinorCycleController::setMaxPsfSidelobe(float maxPsfSidelobe)
  {
    itsMaxPsfSidelobe = maxPsfSidelobe;
  }

  int SIMinorCycleController::getIterDone()
  {
    return itsIterDone;
  }

  int SIMinorCycleController::getCycleNiter()
  {
    return itsCycleNiter;
  }

  float SIMinorCycleController::getCycleThreshold()
  {
    return itsCycleThreshold;
  }
 
  bool SIMinorCycleController::isThresholdReached()
  {
    return itsIsThresholdReached;
  }

  casacore::Record SIMinorCycleController::getCycleExecutionRecord() {
    casacore::LogIO os( casacore::LogOrigin("SISkyModel",__FUNCTION__,WHERE) );
    casacore::Record returnRecord;

    returnRecord.define( casacore::RecordFieldId("iterdone"),  itsIterDone);
    returnRecord.define( casacore::RecordFieldId("peakresidual"), itsPeakResidual);
    returnRecord.define( casacore::RecordFieldId("updatedmodelflag"), itsUpdatedModelFlag);
    returnRecord.define( casacore::RecordFieldId("summaryminor"), itsSummaryMinor);
    returnRecord.define( casacore::RecordFieldId("maxcycleiterdone"), itsMaxCycleIterDone);
    returnRecord.define( casacore::RecordFieldId("peakresidualnomask"), itsPeakResidualNoMask);

    return returnRecord;
  }

  float SIMinorCycleController::getPBMask() {
    return itsPBMaskLevel;
  }

  casacore::Record SIMinorCycleController::getCycleInitializationRecord() {
    casacore::LogIO os( casacore::LogOrigin("SIMinorCycleController",__FUNCTION__,WHERE) );

    casacore::Record returnRecord;

    /* Reset Counters and summary for the current set of minorcycle iterations */
    itsIterDone = 0;
    itsIterDiff = -1;
    int nFields = !itsFullSummary ? 7 : SIMinorCycleController::nSummaryFields;
    itsSummaryMinor.resize( casacore::IPosition( 2, nFields, 0) , true );

    /* Control Variables */
    returnRecord.define( casacore::RecordFieldId("peakresidual"), itsPeakResidual);
    returnRecord.define( casacore::RecordFieldId("maxpsfsidelobe"), itsMaxPsfSidelobe);
    returnRecord.define( casacore::RecordFieldId("peakresidualnomask"), itsPeakResidualNoMask);
    returnRecord.define( casacore::RecordFieldId("madrms"), itsMadRMS);
    returnRecord.define( casacore::RecordFieldId("masksum"), itsMaskSum);
    returnRecord.define( casacore::RecordFieldId("nsigmathreshold"), itsNsigmaThreshold);
    returnRecord.define( casacore::RecordFieldId("nsigma"), itsNsigma);
    returnRecord.define( casacore::RecordFieldId("fullsummary"), itsFullSummary);
    returnRecord.define( casacore::RecordFieldId("summaryminor"), itsSummaryMinor);

    return returnRecord;
  }

  void SIMinorCycleController::setCycleControls(casacore::Record &recordIn) {
    if (recordIn.isDefined("cycleniter"))
      { recordIn.get( casacore::RecordFieldId("cycleniter"), itsCycleNiter); }
    else
      { throw std::runtime_error("cycleniter not defined in input minor-cycle controller"); }

    if (recordIn.isDefined("cyclethreshold"))
      { recordIn.get( casacore::RecordFieldId("cyclethreshold"), itsCycleThreshold); }
    else
      { throw std::runtime_error("cyclethreshold not defined in input minor-cycle controller"); }

    if (recordIn.isDefined("thresholdreached"))
      { recordIn.get( casacore::RecordFieldId("thresholdreached"), itsIsThresholdReached); }
    else
      { throw std::runtime_error("thresholdreached not defined in input minor-cycle controller"); }

    if (recordIn.isDefined("loopgain"))
      { recordIn.get( casacore::RecordFieldId("loopgain"), itsLoopGain); }
    else
      { throw std::runtime_error("loopgain not defined in input minor-cycle controller"); }

    if (recordIn.isDefined("nsigma"))
      { recordIn.get( casacore::RecordFieldId("nsigma"), itsNsigma); }
    else
      { throw std::runtime_error("nsigma is not defined in input minor-cycle controller"); }

    /* Reset the counters for the new cycle */
    itsMaxCycleIterDone = 0;
    itsCycleIterDone = 0;
    itsUpdatedModelFlag = false;
  }

  void SIMinorCycleController::resetCycleIter(){
    itsMaxCycleIterDone = std::max(itsCycleIterDone, itsMaxCycleIterDone);
    itsCycleIterDone = 0;
  }

  void SIMinorCycleController::addSummaryMinor(unsigned int deconvolverid, unsigned int chan, unsigned int pol,
                                               int cycleStartIter, int startIterDone, float startmodelflux, float startpeakresidual, float startpeakresidualnomask,
                                               float modelflux, float peakresidual, float peakresidualnomask, float masksum, int mpiRank, int stopCode, bool fullsummary)
  {
    casacore::IPosition shp = itsSummaryMinor.shape();
    int nFields = !fullsummary ? 7 : SIMinorCycleController::nSummaryFields;
    if( shp.nelements() != 2 && shp[0] != nFields )
      throw std::runtime_error("Internal error in shape of minor-cycle summary record");
     itsSummaryMinor.resize( casacore::IPosition( 2, nFields, shp[1]+1 ) , true );
     const int col = shp[1];
     // iterations done (non-cumulative)
     itsSummaryMinor( casacore::IPosition(2, 0, col) ) = double(itsIterDone - startIterDone);
     // peak residual
     itsSummaryMinor( casacore::IPosition(2, 1, col) ) = double(peakresidual);
     // model flux
     itsSummaryMinor( casacore::IPosition(2, 2, col) ) = double(modelflux);
     // cycle threshold
     itsSummaryMinor( casacore::IPosition(2, 3, col) ) = double(itsCycleThreshold);
     // mapper id (or multifield id — temporary CAS-13683 workaround)
     itsSummaryMinor( casacore::IPosition(2, 4, col) ) = double(deconvolverid);
     // channel id
     itsSummaryMinor( casacore::IPosition(2, 5, col) ) = double(chan);
     // Stokes id
     itsSummaryMinor( casacore::IPosition(2, 6, col) ) = double(pol);
     if (fullsummary) {
         // cycle start iterations done
         itsSummaryMinor( casacore::IPosition(2, 7,  col) ) = double(cycleStartIter);
         // starting iterations done
         itsSummaryMinor( casacore::IPosition(2, 8,  col) ) = double(startIterDone);
         // starting peak residual
         itsSummaryMinor( casacore::IPosition(2, 9,  col) ) = double(startpeakresidual);
         // starting model flux
         itsSummaryMinor( casacore::IPosition(2, 10, col) ) = double(startmodelflux);
         // starting peak residual, not limited to the user's mask
         itsSummaryMinor( casacore::IPosition(2, 11, col) ) = double(startpeakresidualnomask);
         // peak residual, not limited to the user's mask
         itsSummaryMinor( casacore::IPosition(2, 12, col) ) = double(peakresidualnomask);
         // number of pixels in the mask
         itsSummaryMinor( casacore::IPosition(2, 13, col) ) = double(masksum);
         // mpi server
         itsSummaryMinor( casacore::IPosition(2, 14, col) ) = double(mpiRank);
         // outlier field id
         itsSummaryMinor( casacore::IPosition(2, 15, col) ) = 0.0;
         // stopcode
         itsSummaryMinor( casacore::IPosition(2, 16, col) ) = double(stopCode);
     }

  }// end of addSummaryMinor

  // temporary CAS-13683 workaround
  /***
  Bool SIMinorCycleController::useSmallSummaryminor()
  {
    if (const char* use_small_summaryminor_p = std::getenv("USE_SMALL_SUMMARYMINOR"))
    {
        string use_small_summaryminor(use_small_summaryminor_p);
        if (use_small_summaryminor.compare("TRUE") == 0 || use_small_summaryminor.compare("true") == 0) {
            return true;
        }
    }
    return false;
  }
  ***/
  
} //# NAMESPACE CASA - END

