//# SIMapper.h: Imager functionality sits here; 
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#
//# $Id$

#ifndef SYNTHESIS_SIMAPPER_H
#define SYNTHESIS_SIMAPPER_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <casacore/casa/OS/Timer.h>

#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <synthesis/TransformMachines/FTMachine.h>
#include <synthesis/TransformMachines2/FTMachine.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// Forward declarations
  class ComponentFTMachine;
  namespace refim{class ComponentFTMachine;}
  class SkyJones;

// <summary> Class that contains functions needed for imager </summary>

  class SIMapper// : public SIMapperBase
{
 public:
  // Default constructor

  SIMapper( stl::CountedPtr<SIImageStore>& imagestore,
            stl::CountedPtr<FTMachine>& ftm, 
	    stl::CountedPtr<FTMachine>& iftm);

  ///Vi2/VisBuffer2 constructor
   SIMapper( stl::CountedPtr<SIImageStore>& imagestore,
	     stl::CountedPtr<refim::FTMachine>& ftm, 
	     stl::CountedPtr<refim::FTMachine>& iftm);

  SIMapper(const ComponentList& cl, 
	   stl::String& whichMachine);
  virtual ~SIMapper();

  ///// Major Cycle Functions
  virtual void initializeGrid(vi::VisBuffer2& vb, stl::Bool dopsf, stl::Bool firstaccess=false);
  virtual void handleNewMs(const stl::MeasurementSet &ms);
  virtual void grid(vi::VisBuffer2& vb, stl::Bool dopsf, refim::FTMachine::Type col, const stl::Int whichFTM=-1);
  virtual void finalizeGrid(vi::VisBuffer2& vb, stl::Bool dopsf);
  virtual void initializeDegrid(vi::VisBuffer2& vb, stl::Int row=-1);
  virtual void degrid(vi::VisBuffer2& vb);
  virtual void addPB(vi::VisBuffer2& vb, PBMath& pbMath, const stl::MDirection& altDir=MDirection(), const stl::Bool useAltDir=False);
  /////////////////////// OLD VI/VB versions
  virtual void initializeGrid(VisBuffer& vb, stl::Bool dopsf, stl::Bool firstaccess=false);
  virtual void grid(VisBuffer& vb, stl::Bool dopsf, FTMachine::Type col, const stl::Int whichFTM=-1);
  virtual void finalizeGrid(VisBuffer& vb, stl::Bool dopsf);
  virtual void initializeDegrid(VisBuffer& vb, stl::Int row=-1);
  virtual void degrid(VisBuffer& vb);
  virtual void addPB(VisBuffer& vb, PBMath& pbMath);

  virtual void finalizeDegrid();

  //////////////the return value is false if no valid record is being returned
  stl::Bool getCLRecord(stl::Record& rec);
  stl::Bool getFTMRecord(stl::Record& rec, const stl::String diskimage="");

  virtual stl::String getImageName(){return itsImages->getName();};
  virtual stl::CountedPtr<SIImageStore> imageStore(){return itsImages;};
  virtual stl::Bool releaseImageLocks(){return itsImages->releaseLocks();};

  const stl::CountedPtr<FTMachine>& getFTM(const stl::Bool ift=true) {if (ift) return ift_p; else return ft_p;};
  const stl::CountedPtr<refim::FTMachine>& getFTM2(const stl::Bool ift=true) {if (ift) return ift2_p; else return ft2_p;};
  void setFTM2(stl::CountedPtr<refim::FTMachine>& ftmptr, const stl::Bool ift=true){if(ift) ift2_p=ftmptr; else ft2_p=ftmptr;};
  
  
  virtual void initPB();
  

protected:

  stl::CountedPtr<FTMachine> ft_p, ift_p; 
  stl::CountedPtr<refim::FTMachine> ft2_p, ift2_p; 
  stl::CountedPtr<ComponentFTMachine> cft_p;
  stl::CountedPtr<refim::ComponentFTMachine> cft2_p;
  ComponentList cl_p;
  stl::Bool useViVb2_p;
  stl::CountedPtr<SIImageStore> itsImages;

};


} //# NAMESPACE CASA - END

#endif
