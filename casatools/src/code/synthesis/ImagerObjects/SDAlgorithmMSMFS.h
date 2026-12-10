//# SDAlgorithmMSMFS.h: Definition for SDAlgorithmMSMFS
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

#ifndef SYNTHESIS_SDALGORITHMMSMFS_H
#define SYNTHESIS_SDALGORITHMMSMFS_H

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <synthesis/MeasurementComponents/SkyModel.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/System/PGPlotter.h>

#include<synthesis/ImagerObjects/SDAlgorithmBase.h>
#include <synthesis/MeasurementEquations/MultiTermMatrixCleaner.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  /* Forware Declaration */
  class SIMinorCycleController;


  class SDAlgorithmMSMFS : public SDAlgorithmBase 
  {
  public:
    
    // Empty constructor
    SDAlgorithmMSMFS(unsigned int nTaylorTerms, casacore::Vector<float> scalesizes, float smallscalebias);
    virtual  ~SDAlgorithmMSMFS();
    
    void restore( std::shared_ptr<SIImageStore> imagestore );
     ///returns the estimate of memory used in kilobytes (kB);
    virtual long estimateRAM(const std::vector<int>& imsize);
  protected:
    
    // Local functions to be overloaded by various algorithm deconvolvers.
    void takeOneStep( float loopgain, int cycleNiter, float cycleThreshold, float &peakresidual, float &modelflux, int &iterdone );
    //    void initializeDeconvolver( casacore::Float &peakresidual, casacore::Float &modelflux );
    void initializeDeconvolver();
    void finalizeDeconvolver();
    //    void queryDesiredShape(Bool &onechan, Bool &onepol, IPosition imshape); // , nImageFacets.

    unsigned int getNTaylorTerms(){ return itsNTerms; };
    
    //    void initializeSubImages( std::shared_ptr<SIImageStore> &imagestore, casacore::uInt subim);

    bool createMask(casacore::LatticeExpr<bool> &lemask, casacore::ImageInterface<float> &outimage);

    //    std::shared_ptr<SIImageStore> itsImages;

    casacore::Vector< casacore::Array<float> > itsMatPsfs, itsMatResiduals, itsMatModels;
    casacore::Array<float> itsMatMask;  // Make an array if we eventually use multi-term masks...

    /*    
    casacore::IPosition itsMaxPos;
    casacore::Float itsPeakResidual;
    casacore::Float itsModelFlux;

    casacore::Matrix<casacore::Float> itsMatMask;
    */

    unsigned int itsNTerms;
    casacore::Vector<float> itsScaleSizes;
    float itsSmallScaleBias;

    MultiTermMatrixCleaner itsMTCleaner;

  private:
    bool itsMTCsetup; 

  };

} //# NAMESPACE CASA - END

#endif
