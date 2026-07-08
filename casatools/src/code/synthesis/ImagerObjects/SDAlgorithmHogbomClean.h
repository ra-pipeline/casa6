//# SDAlgorithmHogbomClean.h: Definition for SDAlgorithmHogbomClean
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

#ifndef SYNTHESIS_SDALGORITHMHOGBOMCLEAN_H
#define SYNTHESIS_SDALGORITHMHOGBOMCLEAN_H

#include <vector>

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  /* Forward Declaration */
  class SIMinorCycleController;

  // Hogbom CLEAN deconvolver.
  //
  // The numerical minor cycle is implemented in the casacore-free,
  // std::mdspan-based kernel casa::stdcleaner::hogbomCleanStep (see
  // synthesis/ImagerObjects/stdcleaner/HogbomCleanStd.h).  This adaptor only
  // bridges the casacore SIImageStore image data to/from that kernel; the image
  // planes are held in plain contiguous std::vector<float> buffers, laid out to
  // match a casacore column-major (nx,ny) plane (which the kernel reads as a
  // row-major (ny,nx) std::mdspan, with no transpose or copy of the values).
  class SDAlgorithmHogbomClean : public SDAlgorithmBase
  {
  public:

    // Empty constructor
    SDAlgorithmHogbomClean();
    virtual  ~SDAlgorithmHogbomClean();

  protected:

    // Local functions to be overloaded by various algorithm deconvolvers.
    // (casacore::Float is float and casacore::Int is int, so these signatures
    //  match the SDAlgorithmBase virtuals while staying casacore-free here.)
    virtual void takeOneStep( float loopgain, int cycleNiter, float cycleThreshold, float &peakresidual, float &modelflux, int &iterdone );
    virtual void initializeDeconvolver();
    virtual void finalizeDeconvolver();

    // Contiguous STL-only image buffers for the current minor-cycle plane.
    std::vector<float> itsMatResidual, itsMatModel, itsMatPsf, itsMatMask;
    int itsNx = 0;
    int itsNy = 0;

  };

} //# NAMESPACE CASA - END

#endif
