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
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <math.h> // For FLT_MAX

using namespace casacore;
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
                                //itsSummaryMinor(IPosition(2,
                                //                            SIMinorCycleController::useSmallSummaryminor() ? 6 : SIMinorCycleController::nSummaryFields, // temporary CAS-13683 workaround
                                itsSummaryMinor(IPosition(2, SIMinorCycleController::nSummaryFields, // temporary CAS-13683 workaround
                                                            0)),
				itsDeconvolverID(0) 
  {}



  SIMinorCycleController::~SIMinorCycleController(){}


  int SIMinorCycleController::majorCycleRequired(float currentPeakResidual)
  {
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,WHERE) );
    
    int stopCode=0;

    // Reached iteration limit
    if (itsCycleIterDone >= itsCycleNiter ) {stopCode=1;}
    // Reached cyclethreshold
    //if( fabs(currentPeakResidual) <= itsCycleThreshold ) { stopCode=2; }
    // Reached cyclethreshold or n-sigma threshold
    //debug (TT)
    //os << LogIO::DEBUG1<< "itsNsigma="<<itsNsigma<<" itsIterDiff="<<itsIterDiff<<LogIO::POST;
    os << LogIO::DEBUG1<< "itsNsigmaThreshoild="<<itsNsigmaThreshold<<" itsCycleThreshold="<<itsCycleThreshold<<" currentPeakRes="<<currentPeakResidual<<LogIO::POST;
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
    //    cout << "Setting peak res (SIMinorCycleController) : " << itsPeakResidual << endl;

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
    
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,WHERE) );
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

  Record SIMinorCycleController::getCycleExecutionRecord() {
    LogIO os( LogOrigin("SISkyModel",__FUNCTION__,WHERE) );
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

  float SIMinorCycleController::getPBMask() {
    return itsPBMaskLevel;
  }

  Record SIMinorCycleController::getCycleInitializationRecord() {
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,WHERE) );

    Record returnRecord;
    
    /* Reset Counters and summary for the current set of minorcycle iterations */
    itsIterDone = 0;
    itsIterDiff = -1;
    int nSummaryFields = !itsFullSummary ? 7 : SIMinorCycleController::nSummaryFields; // temporary CAS-13683 workaround
    itsSummaryMinor.resize( IPosition( 2, nSummaryFields, 0) , true );

    /* Control Variables */
    returnRecord.define(RecordFieldId("peakresidual"), itsPeakResidual);
    returnRecord.define(RecordFieldId("maxpsfsidelobe"), itsMaxPsfSidelobe);
    returnRecord.define( RecordFieldId("peakresidualnomask"), itsPeakResidualNoMask);
    returnRecord.define( RecordFieldId("madrms"), itsMadRMS);
    returnRecord.define( RecordFieldId("masksum"), itsMaskSum);
    returnRecord.define( RecordFieldId("nsigmathreshold"), itsNsigmaThreshold);
    returnRecord.define( RecordFieldId("nsigma"), itsNsigma);
    returnRecord.define( RecordFieldId("fullsummary"), itsFullSummary);
    returnRecord.define(RecordFieldId("summaryminor"), itsSummaryMinor);

    return returnRecord;
  }

  void SIMinorCycleController::setCycleControls(Record &recordIn) {
    LogIO os( LogOrigin("SIMinorCycleController",__FUNCTION__,WHERE) );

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

    //if (recordIn.isDefined("fullsummary"))
   //  {recordIn.get(RecordFieldId("fullsummary"), itsFullSummary);}
    //else 
    //  { throw(AipsError(" fullsummary is not defined in input minor-cycle controller ") );}
    //os<<" in setCycleControls done... "<<LogIO::POST;

    /* Reset the counters for the new cycle */
    itsMaxCycleIterDone = 0;
    itsCycleIterDone = 0;
    itsUpdatedModelFlag = false;
  }

  void SIMinorCycleController::resetCycleIter(){
    itsMaxCycleIterDone = max(itsCycleIterDone, itsMaxCycleIterDone);
    itsCycleIterDone = 0;
  }

  void SIMinorCycleController::addSummaryMinor(unsigned int deconvolverid, unsigned int chan, unsigned int pol,
                                               int cycleStartIter, int startIterDone, float startmodelflux, float startpeakresidual, float startpeakresidualnomask,
                                               float modelflux, float peakresidual, float peakresidualnomask, float masksum, int mpiRank, int stopCode, bool fullsummary)
  {
    LogIO os( LogOrigin("SIMinorCycleController", __FUNCTION__ ,WHERE) );
    IPosition shp = itsSummaryMinor.shape();
    int nSummaryFields = !fullsummary ? 7 : SIMinorCycleController::nSummaryFields;
    if( shp.nelements() != 2 && shp[0] != nSummaryFields ) 
      throw(AipsError("Internal error in shape of minor-cycle summary record"));
     itsSummaryMinor.resize( IPosition( 2, nSummaryFields, shp[1]+1 ) , true );
     // iterations done
     // make it non-cummulative for all cases
     itsSummaryMinor( IPosition(2, 0, shp[1] ) ) = itsIterDone - startIterDone;
     // peak residual
     itsSummaryMinor( IPosition(2, 1, shp[1] ) ) = (double) peakresidual;
     // model flux
     itsSummaryMinor( IPosition(2, 2, shp[1] ) ) = (double) modelflux;
     // cycle threshold
     itsSummaryMinor( IPosition(2, 3, shp[1] ) ) = itsCycleThreshold;
     // mapper id (or multifield id temporary CAS-13683 workaround)
     itsSummaryMinor( IPosition(2, 4, shp[1] ) ) = deconvolverid;
     // channel id
     itsSummaryMinor( IPosition(2, 5, shp[1] ) ) = chan;
     // Stokes id
     itsSummaryMinor( IPosition(2, 6, shp[1] ) ) = pol;
     if (fullsummary) {
         // cycle start iterations done (ie earliest iterDone for the entire minor cycle)
         itsSummaryMinor( IPosition(2, 7, shp[1] ) ) = cycleStartIter;
         // starting iterations done
         itsSummaryMinor( IPosition(2, 8, shp[1] ) ) = startIterDone;
         // starting peak residual
         itsSummaryMinor( IPosition(2, 9, shp[1] ) ) = (double) startpeakresidual;
         // starting model flux
         itsSummaryMinor( IPosition(2, 10, shp[1] ) ) = (double) startmodelflux;
         // starting peak residual, not limited to the user's mask
         itsSummaryMinor( IPosition(2, 11, shp[1] ) ) = (double) startpeakresidualnomask;
         // peak residual, not limited to the user's mask
         itsSummaryMinor( IPosition(2, 12, shp[1] ) ) = (double) peakresidualnomask;
         // number of pixels in the mask
         itsSummaryMinor( IPosition(2, 13, shp[1] ) ) = (double) masksum;
         // mpi server
         itsSummaryMinor( IPosition(2, 14, shp[1] ) ) = mpiRank;
         // outlier field id, to be provided in grpcInteractiveCleanManager::mergeMinorCycleSummary
         itsSummaryMinor( IPosition(2, 15, shp[1] ) ) = 0;
         // stopcode
         itsSummaryMinor( IPosition(2, 16, shp[1] ) ) = stopCode;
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

