//# SDAlgorithmBase.h: Definition for SDAlgorithmBase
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

#ifndef SYNTHESIS_SDALGORITHMBASE_H
#define SYNTHESIS_SDALGORITHMBASE_H

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
//#include <synthesis/MeasurementComponents/SkyModel.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/System/PGPlotter.h>

#include <casacore/casa/aips.h>
#include <casacore/images/Images/ImageInterface.h>
#include <components/ComponentModels/ComponentList.h>
#include <casacore/casa/BasicSL/String.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>

#include<synthesis/ImagerObjects/SDMaskHandler.h>
#include<synthesis/ImagerObjects/SIImageStore.h>
#include<synthesis/ImagerObjects/SIImageStoreMultiTerm.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  /* Forware Declaration */
  class SIMinorCycleController;


class SDAlgorithmBase {
public:

  // Empty constructor
  SDAlgorithmBase();
 virtual  ~SDAlgorithmBase();

  // Non virtual. Wrapper function implemented only in the base class. 
  void deconvolve( SIMinorCycleController& loopController,  
		   std::shared_ptr<SIImageStore> &imagestore,
		   int deconvolverid, 
                   bool isautomasking=false, 
                   //casacore::Bool fastnoise=true);
                   bool fastnoise=true,
                   casacore::Record robuststats=casacore::Record(),
                   bool fullsummary=false);

  void setRestoringBeam( casacore::GaussianBeam restbeam, casacore::String usebeam );
  //  void setMaskOptions( casacore::String maskstring );

  // Base Class contains standard restoration. Overload for more complex behaviour.
  virtual void restore( std::shared_ptr<SIImageStore> imagestore );
  virtual void pbcor( std::shared_ptr<SIImageStore> imagestore );

  virtual casacore::String getAlgorithmName(){return itsAlgorithmName;};

  virtual unsigned int getNTaylorTerms(){return 1;};
  ///returns the estimate of memory used in kilobytes (kB);
  virtual long estimateRAM(const std::vector<int>& imsize);
protected:

  // Pure virtual functions to be implemented by various algorithm deconvolvers.
  virtual void takeOneStep( float loopgain, int cycleNiter, float cycleThreshold, 
			    float &peakresidual, float &modelflux, int& iterdone )=0;
  //  virtual void initializeDeconvolver( casacore::Float &peakresidual, casacore::Float &modelflux )=0;
  virtual void initializeDeconvolver()=0;
  virtual void finalizeDeconvolver()=0;

  // Base Class implements the option of single-plane images for the minor cycle.
  virtual void queryDesiredShape(int &nchanchunks, int& npolchunks, casacore::IPosition imshape);


  // Non virtual. Implemented only in the base class.
  int checkStop( SIMinorCycleController &loopcontrols, float currentresidual );
  bool findMaxAbs(const casacore::Array<float>& lattice,float& maxAbs,casacore::IPosition& posMaxAbs);
  bool findMaxAbsMask(const casacore::Array<float>& lattice,const casacore::Array<float>& mask,
		      float& maxAbs,casacore::IPosition& posMaxAbs);

  // Algorithm name
  casacore::String itsAlgorithmName;

  std::shared_ptr<SIImageStore> itsImages; //sOriginalImages;

  //    casacore::Vector<casacore::Slicer> itsDecSlices;
  //   casacore::SubImage<casacore::Float> itsResidual, itsPsf, itsModel, itsImage;
  
  casacore::IPosition itsMaxPos;
  float itsPeakResidual;
  float itsModelFlux;

  SDMaskHandler itsMaskHandler;
  //casacore::Array<casacore::Float> itsMatMask;

  casacore::GaussianBeam itsRestoringBeam;
  casacore::String itsUseBeam;
  //  casacore::String itsMaskString;
  //  casacore::Bool itsIsMaskLoaded; // Annoying state variable. Remove if possible. 

};

} //# NAMESPACE CASA - END

#endif
