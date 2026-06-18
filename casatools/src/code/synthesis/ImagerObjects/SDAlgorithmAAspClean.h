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

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>
#include <synthesis/ImagerObjects/IImageIO.h>
#include <synthesis/MeasurementEquations/AspMatrixCleanerSTL.h>

#include <vector>

namespace casa { //# NAMESPACE CASA - BEGIN

  /* Forware Declaration */
  class SIMinorCycleController;


  class SDAlgorithmAAspClean : public SDAlgorithmBase
  {
  public:

    SDAlgorithmAAspClean(float fusedThreshold = 0.0f, bool isSingle = true,
                         int largestScale = -1, int stoppointmode = -1);
    virtual  ~SDAlgorithmAAspClean();

  protected:

    virtual void takeOneStep( float loopgain, int cycleNiter,
                              float cycleThreshold,
                              float &peakresidual, float &modelflux,
                              int &iterdone );
    virtual void initializeDeconvolver();
    virtual void finalizeDeconvolver();

    // Image plane data — casacore-free ImagePlane structs (Phase 1/2).
    ImagePlane itsMatPsf;
    ImagePlane itsMatResidual;
    ImagePlane itsMatModel;
    ImagePlane itsMatMask;

    AspMatrixCleanerSTL itsCleaner;
    std::vector<float> itsScaleSizes;
    int itsStopPointMode;
    float itsFusedThreshold;
    int itsUserLargestScale;

    private:
    bool itsMCsetup;
    float itsPrevPsfWidth;
    bool itsIsSingle;

  };

} //# NAMESPACE CASA - END

#endif
