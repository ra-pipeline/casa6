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
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <synthesis/MeasurementComponents/SkyModel.h>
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
    SDAlgorithmMSMFS(stl::uInt nTaylorTerms, stl::Vector<stl::Float> scalesizes, stl::Float smallscalebias);
    virtual  ~SDAlgorithmMSMFS();
    
    void restore( stl::CountedPtr<SIImageStore> imagestore );
     ///returns the estimate of memory used in kilobytes (kB);
    virtual stl::Long estimateRAM(const std::vector<int>& imsize);
  protected:
    
    // Local functions to be overloaded by various algorithm deconvolvers.
    void takeOneStep( stl::Float loopgain, stl::Int cycleNiter, stl::Float cycleThreshold, stl::Float &peakresidual, stl::Float &modelflux, stl::Int &iterdone );
    //    void initializeDeconvolver( stl::Float &peakresidual, stl::Float &modelflux );
    void initializeDeconvolver();
    void finalizeDeconvolver();
    //    void queryDesiredShape(Bool &onechan, Bool &onepol, IPosition imshape); // , nImageFacets.

    stl::uInt getNTaylorTerms(){ return itsNTerms; };
    
    //    void initializeSubImages( stl::CountedPtr<SIImageStore> &imagestore, stl::uInt subim);

    stl::Bool createMask(stl::LatticeExpr<stl::Bool> &lemask, stl::ImageInterface<stl::Float> &outimage);

    //    stl::CountedPtr<SIImageStore> itsImages;

    stl::Vector< stl::Array<stl::Float> > itsMatPsfs, itsMatResiduals, itsMatModels;
    stl::Array<stl::Float> itsMatMask;  // Make an array if we eventually use multi-term masks...

    /*    
    stl::IPosition itsMaxPos;
    stl::Float itsPeakResidual;
    stl::Float itsModelFlux;

    stl::Matrix<stl::Float> itsMatMask;
    */

    stl::uInt itsNTerms;
    stl::Vector<stl::Float> itsScaleSizes;
    stl::Float itsSmallScaleBias;

    MultiTermMatrixCleaner itsMTCleaner;

  private:
    stl::Bool itsMTCsetup; 

  };

} //# NAMESPACE CASA - END

#endif
