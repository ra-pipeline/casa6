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

#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Array.h>
#include <sys/time.h>


// Include files for the DBus Service
//#include <casadbus/interfaces/SynthImager.adaptor.h>

namespace casacore{

  class Record;
}

namespace casa { //# NAMESPACE CASA - BEGIN
  

  class SIMinorCycleController
 {
  public:
    //   0           1          2            3              4           5       6      7                  8                9               10                11 "No Mask"      12           13         14          15         16        
    // ["iterDone", "peakRes", "modelFlux", "cycleThresh", "mapperId", "chan", "pol", "cycleStartIters", "startIterDone", "startPeakRes", "startModelFlux", "startPeakResNM", "peakResNM", "masksum", "mpiServer", "immod", "stopCode"]
    static const int nSummaryFields = 17;

    // make noncopyable...
    SIMinorCycleController( const SIMinorCycleController& ) = delete;
    SIMinorCycleController &operator=( const SIMinorCycleController& ) = delete;
    SIMinorCycleController();

    virtual ~SIMinorCycleController();

    /* Method to call to determine if a major cycle is required, true if
         - exceeded number maxcycleniter
         - exceeded cycle threshold
    */
    virtual int majorCycleRequired(float currentPeakResidual);

    /* This method sets the following controls for the Minor Cycle Controller:
       - niter
       - cycleniter
       - interactiveniter?
       - threshold
       - cyclethreshold
       - interactive theshold?
       - loop gain
       - cycle factor
    */
    void setCycleControls(casacore::Record& );

    /* Get Cycle Execution Data:
       Returns information about the set of cycles just executed:
       - iterdone
       - maxcycleiterdone
       - updated model flag
       - peak residual
       - minor cycle summary
    */
    casacore::Record getCycleExecutionRecord();


    /* Get Initialization Data
       Returns information at the beginning of a cycle:
       - peak residual
       - maxPSFSidelobe
    */
    casacore::Record getCycleInitializationRecord();

    /* Getter Methods for the control variables */
    float getLoopGain(); 

    void incrementMinorCycleCount(int itersDonePerStep=1);

    int  getIterDone();
    int  getCycleNiter();
    float getCycleThreshold();
    bool isThresholdReached();

    float getPBMask();

    /* This method resets the iteration counter for the cycle */
    void resetCycleIter();

    /* Flag to note that the model has been updated */
    void setUpdatedModelFlag(bool updatedmodel);

   void addSummaryMinor(unsigned int deconvolverid, unsigned int channel, unsigned int polarity,
                        int cycleStartIter, int startIterDone, float startmodel, float startpeakresidual, float startpeakresidualnomask,
                        float model, float peakresidual, float peakresidualnomask, float masksum, int mpiRank, int stopCode, bool fullsummary);
    
    /* Variables to track status inside each Deconvolver */
    float getPeakResidual();
    float getIntegratedFlux();
    float getMaxPsfSidelobe();

    /* user input for n-sigma */
    float getNsigma();
    
    void setPeakResidual(float peakResidual);
    void setPeakResidualNoMask(float peakResidual);
    void addIntegratedFlux(float integratedFlux);
    void setMaxPsfSidelobe(float maxPsfSidelobe);
   void setMadRMS(float madRMS);
   void setNsigmaThreshold(float nsigmaThreshold);
   void setMaskSum(float maskSum);
   void setNsigma(float nsigma);

   void setPBMask(float pbMaskLevel);
   void setFullSummary(bool fullSummary);

   void resetMinResidual();

    // temporary CAS-13683 workaround
    //static casacore::Bool useSmallSummaryminor();

 protected:
    /* Control Variables */
    int   itsCycleNiter;
    float itsCycleThreshold;
    float itsNsigmaThreshold;
    float itsLoopGain;
    bool  itsIsThresholdReached;

    bool  itsUpdatedModelFlag;

    /* Status Reporting Variables */
    int   itsIterDone;      // Iterations done during this set of cycles
    int   itsCycleIterDone; // Iterations done on this subimage
    int   itsIterDiff;      // Difference between latest and previous count

    /* Useful only for reporting */
    int   itsTotalIterDone; // Total iterations done by deconvolver

    /* This variable keeps track of the maximum number of iterations done
       during a major cycle */
    int   itsMaxCycleIterDone;

    float itsPeakResidual;
    float itsIntegratedFlux;
    float itsMaxPsfSidelobe;

    float itsMinResidual;
    float itsMinResidualNoMask;
    float itsPeakResidualNoMask;
    float itsNsigma;
    float itsMadRMS;
    float itsMaskSum;

    float itsPBMaskLevel;

    /* Summary Variable — kept as casacore::Array<Double> because it is passed
       directly into casacore::Record in getCycle*Record().  Will migrate in a
       later phase once the Record boundary is replaced. */
    casacore::Array<casacore::Double> itsSummaryMinor;
    int  itsDeconvolverID;    /* An ID per Deconvolver. Used only for the summary */
    bool itsFullSummary;    
  };

    
} //# NAMESPACE CASA - END

#endif /* SISUBITERBOT_H_ */
