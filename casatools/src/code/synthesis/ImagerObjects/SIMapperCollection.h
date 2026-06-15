//# SIMapperCollection.h: Imager functionality sits here; 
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

#ifndef SYNTHESIS_SIMAPPERCOLLECTION_H
#define SYNTHESIS_SIMAPPERCOLLECTION_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <casacore/casa/OS/Timer.h>

#include <synthesis/ImagerObjects/SIMapper.h>
#include <synthesis/ImagerObjects/SIMapperImageMosaic.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class SIMapperCollection 
{
 public:
  // Default constructor

  SIMapperCollection();
  ~SIMapperCollection();

  void addMapper(stl::CountedPtr <SIMapper> map);
  stl::Int nMappers();
  stl::Vector<stl::String> getImageNames();

  /*  // No need for now.
      // Write this function only if we need to support multiple facets on outlier fields too.
      // In that case, hold a list of original ImageStores and a map to the list of Mappers
      //  to keep track of which original image points to which subset of the Mapper list.
      //  Also add code into "finalizeGrid" to copy only one PSF to the original. 
  void addMapper( stl::Int mapperId, 
		  stl::String mapperType,
		  stl::uInt nTaylorTerms,
		  stl::CountedPtr<FTMachine> ftm,
		  stl::CountedPtr<FTMachine> iftm,
		  stl::String imageName,
		  stl::CoordinateSystem& cSys,
		  stl::IPosition imShape, 
		  const stl::Bool overwrite );
  */
  void initializeGrid(vi::VisBuffer2& vb, stl::Bool dopsf=false,const stl::Int mapperid=-1);
  ///This version is for initializing BriggsCubeWeightor
  void initializeGrid(vi::VisibilityIterator2& vi, stl::Bool dopsf=false, const stl::Int mapperid=-1);
  void handleNewMs(const stl::MeasurementSet &ms, const stl::Int mapperid=-1);
  void grid(vi::VisBuffer2& vb, stl::Bool dopsf=false, refim::FTMachine::Type col=refim::FTMachine::CORRECTED,
	    const stl::Int mapperid=-1);
  void finalizeGrid(vi::VisBuffer2& vb, stl::Bool dopsf=false,const stl::Int mapperid=-1);
  void initializeDegrid(vi::VisBuffer2& vb,const stl::Int mapperid=-1);
  void degrid(vi::VisBuffer2& vb, stl::Bool saveVirtualMod=false,const stl::Int mapperid=-1);
  void saveVirtualModel(vi::VisBuffer2& vb);
  void finalizeDegrid(vi::VisBuffer2& vb,const stl::Int mapperid=-1);
  void addPB(vi::VisBuffer2& vb, PBMath& pbMath, const stl::MDirection& altDir=stl::MDirection(), const stl::Bool useAltDir=False);

  //////////// OLD VI/VB : Version that use old vi/vb can be removed the vi2/vb2 works
  void initializeGrid(VisBuffer& vb, stl::Bool dopsf=false,const stl::Int mapperid=-1);
  void grid(VisBuffer& vb, stl::Bool dopsf=false, FTMachine::Type col=FTMachine::CORRECTED,
	    const stl::Int mapperid=-1);
  void finalizeGrid(VisBuffer& vb, stl::Bool dopsf=false,const stl::Int mapperid=-1);
  void initializeDegrid(VisBuffer& vb,const stl::Int mapperid=-1);
  void degrid(VisBuffer& vb, stl::Bool saveVirtualMod=false,const stl::Int mapperid=-1);
  void saveVirtualModel(VisBuffer& vb);
  void finalizeDegrid(VisBuffer& vb,const stl::Int mapperid=-1);
  void addPB(VisBuffer& vb, PBMath& pbMath);
  ////////////////////////////////////////////////////
  stl::Record getFTMRecord(stl::Int mapperid);

  stl::CountedPtr<SIImageStore> imageStore(const stl::Int id=0);
  stl::Bool releaseImageLocks();
  std::vector<stl::String> cleanupTempFiles(const stl::String& mes=stl::String(""));
  void checkOverlappingModels(stl::String action); // action='blank' or 'restore'

  stl::Bool anyNonZeroModels();

  const stl::CountedPtr<FTMachine> getFTM(stl::Int which, const stl::Bool ift=true) 
  {
    AlwaysAssert(which>=0 && which<(stl::Int)itsMappers.nelements(),stl::AipsError);
    return itsMappers[which]->getFTM(ift);
  };
  const stl::CountedPtr<refim::FTMachine>& getFTM2(stl::Int which, const stl::Bool ift=true) 
  {
    AlwaysAssert(which>=0 && which<(stl::Int)itsMappers.nelements(),stl::AipsError);
    return itsMappers[which]->getFTM2(ift);
  };
  ////Have to reset the ftmachine for the 1 shot FTM like AWPHPG
  void setFTM2(const stl::Int which, stl::CountedPtr<refim::FTMachine>& ftm, const stl::Bool ift=true){
    AlwaysAssert(which>=0 && which<(stl::Int)itsMappers.nelements(),stl::AipsError);
    itsMappers[which]->setFTM2(ftm, ift);
  }
  
  void initPB();

  const stl::CountedPtr<SIMapper> getMapper(stl::Int which)
  {AlwaysAssert(which>=0 && which<(stl::Int)itsMappers.nelements(),stl::AipsError);
    return itsMappers[which];};
  virtual stl::Long estimateRAM();
  
protected:

  ///////////////////// Member Objects

  stl::Block<stl::CountedPtr<SIMapper> >  itsMappers;
  stl::Int oldMsId_p;

  stl::Bool itsIsNonZeroModel;

};


} //# NAMESPACE CASA - END

#endif
