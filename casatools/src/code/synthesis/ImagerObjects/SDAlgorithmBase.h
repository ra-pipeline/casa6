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
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


//#include <synthesis/MeasurementComponents/SkyModel.h>
#include <casacore/casa/System/PGPlotter.h>

#include <components/ComponentModels/ComponentList.h>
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
		   stl::CountedPtr<SIImageStore> &imagestore,
		   stl::Int deconvolverid, 
                   stl::Bool isautomasking=false, 
                   //stl::Bool fastnoise=true);
                   stl::Bool fastnoise=true,
                   stl::Record robuststats=stl::Record(),
                   bool fullsummary=false);

  void setRestoringBeam( stl::GaussianBeam restbeam, stl::String usebeam );
  //  void setMaskOptions( stl::String maskstring );

  // Base Class contains standard restoration. Overload for more complex behaviour.
  virtual void restore( stl::CountedPtr<SIImageStore> imagestore );
  virtual void pbcor( stl::CountedPtr<SIImageStore> imagestore );

  virtual stl::String getAlgorithmName(){return itsAlgorithmName;};

  virtual stl::uInt getNTaylorTerms(){return 1;};
  ///returns the estimate of memory used in kilobytes (kB);
  virtual stl::Long estimateRAM(const std::vector<int>& imsize);
protected:

  // Pure virtual functions to be implemented by various algorithm deconvolvers.
  virtual void takeOneStep( stl::Float loopgain, stl::Int cycleNiter, stl::Float cycleThreshold, 
			    stl::Float &peakresidual, stl::Float &modelflux, stl::Int& iterdone )=0;
  //  virtual void initializeDeconvolver( stl::Float &peakresidual, stl::Float &modelflux )=0;
  virtual void initializeDeconvolver()=0;
  virtual void finalizeDeconvolver()=0;

  // Base Class implements the option of single-plane images for the minor cycle.
  virtual void queryDesiredShape(stl::Int &nchanchunks, stl::Int& npolchunks, stl::IPosition imshape);


  // Non virtual. Implemented only in the base class.
  stl::Int checkStop( SIMinorCycleController &loopcontrols, stl::Float currentresidual );
  stl::Bool findMaxAbs(const stl::Array<stl::Float>& lattice,stl::Float& maxAbs,stl::IPosition& posMaxAbs);
  stl::Bool findMaxAbsMask(const stl::Array<stl::Float>& lattice,const stl::Array<stl::Float>& mask,
		      stl::Float& maxAbs,stl::IPosition& posMaxAbs);

  // Algorithm name
  stl::String itsAlgorithmName;

  stl::CountedPtr<SIImageStore> itsImages; //sOriginalImages;

  //    stl::Vector<stl::Slicer> itsDecSlices;
  //   stl::SubImage<stl::Float> itsResidual, itsPsf, itsModel, itsImage;
  
  stl::IPosition itsMaxPos;
  stl::Float itsPeakResidual;
  stl::Float itsModelFlux;

  SDMaskHandler itsMaskHandler;
  //stl::Array<stl::Float> itsMatMask;

  stl::GaussianBeam itsRestoringBeam;
  stl::String itsUseBeam;
  //  stl::String itsMaskString;
  //  stl::Bool itsIsMaskLoaded; // Annoying state variable. Remove if possible. 

};

} //# NAMESPACE CASA - END

#endif
