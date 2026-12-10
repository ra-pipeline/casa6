#include <memory>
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

#include <casacore/casa/aips.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/MDirection.h>

#include <synthesis/ImagerObjects/SIMapper.h>
#include <synthesis/ImagerObjects/SIMapperImageMosaic.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class SIMapperCollection 
{
 public:
  // Default constructor

  SIMapperCollection();
  ~SIMapperCollection();

  void addMapper(std::shared_ptr <SIMapper> map);
  int nMappers();
  casacore::Vector<casacore::String> getImageNames();

  /*  // No need for now.
      // Write this function only if we need to support multiple facets on outlier fields too.
      // In that case, hold a list of original ImageStores and a map to the list of Mappers
      //  to keep track of which original image points to which subset of the Mapper list.
      //  Also add code into "finalizeGrid" to copy only one PSF to the original. 
  void addMapper( casacore::Int mapperId, 
		  casacore::String mapperType,
		  casacore::uInt nTaylorTerms,
		  std::shared_ptr<FTMachine> ftm,
		  std::shared_ptr<FTMachine> iftm,
		  casacore::String imageName,
		  casacore::CoordinateSystem& cSys,
		  casacore::IPosition imShape, 
		  const casacore::Bool overwrite );
  */
  void initializeGrid(vi::VisBuffer2& vb, bool dopsf=false,const int mapperid=-1);
  ///This version is for initializing BriggsCubeWeightor
  void initializeGrid(vi::VisibilityIterator2& vi, bool dopsf=false, const int mapperid=-1);
  void handleNewMs(const casacore::MeasurementSet &ms, const int mapperid=-1);
  void grid(vi::VisBuffer2& vb, bool dopsf=false, refim::FTMachine::Type col=refim::FTMachine::CORRECTED,
	    const int mapperid=-1);
  void finalizeGrid(vi::VisBuffer2& vb, bool dopsf=false,const int mapperid=-1);
  void initializeDegrid(vi::VisBuffer2& vb,const int mapperid=-1);
  void degrid(vi::VisBuffer2& vb, bool saveVirtualMod=false,const int mapperid=-1);
  void saveVirtualModel(vi::VisBuffer2& vb);
  void finalizeDegrid(vi::VisBuffer2& vb,const int mapperid=-1);
  void addPB(vi::VisBuffer2& vb, PBMath& pbMath, const casacore::MDirection& altDir=casacore::MDirection(), const bool useAltDir=false);

  //////////// OLD VI/VB : Version that use old vi/vb can be removed the vi2/vb2 works
  void initializeGrid(VisBuffer& vb, bool dopsf=false,const int mapperid=-1);
  void grid(VisBuffer& vb, bool dopsf=false, FTMachine::Type col=FTMachine::CORRECTED,
	    const int mapperid=-1);
  void finalizeGrid(VisBuffer& vb, bool dopsf=false,const int mapperid=-1);
  void initializeDegrid(VisBuffer& vb,const int mapperid=-1);
  void degrid(VisBuffer& vb, bool saveVirtualMod=false,const int mapperid=-1);
  void saveVirtualModel(VisBuffer& vb);
  void finalizeDegrid(VisBuffer& vb,const int mapperid=-1);
  void addPB(VisBuffer& vb, PBMath& pbMath);
  ////////////////////////////////////////////////////
  casacore::Record getFTMRecord(int mapperid);

  std::shared_ptr<SIImageStore> imageStore(const int id=0);
  bool releaseImageLocks();
  std::vector<casacore::String> cleanupTempFiles(const casacore::String& mes=casacore::String(""));
  void checkOverlappingModels(casacore::String action); // action='blank' or 'restore'

  bool anyNonZeroModels();

  const std::shared_ptr<FTMachine> getFTM(int which, const bool ift=true)
  {
    AlwaysAssert(which>=0 && which<(int)itsMappers.nelements(),casacore::AipsError);
    return itsMappers[which]->getFTM(ift);
  };
  const std::shared_ptr<refim::FTMachine>& getFTM2(int which, const bool ift=true)
  {
    AlwaysAssert(which>=0 && which<(int)itsMappers.nelements(),casacore::AipsError);
    return itsMappers[which]->getFTM2(ift);
  };
  ////Have to reset the ftmachine for the 1 shot FTM like AWPHPG
  void setFTM2(const int which, std::shared_ptr<refim::FTMachine>& ftm, const bool ift=true){
    AlwaysAssert(which>=0 && which<(int)itsMappers.nelements(),casacore::AipsError);
    itsMappers[which]->setFTM2(ftm, ift);
  }
  
  void initPB();

  const std::shared_ptr<SIMapper> getMapper(int which)
  {AlwaysAssert(which>=0 && which<(int)itsMappers.nelements(),casacore::AipsError);
    return itsMappers[which];};
  virtual long estimateRAM();
  
protected:

  ///////////////////// Member Objects

  casacore::Block<std::shared_ptr<SIMapper> >  itsMappers;
  int oldMsId_p;

  bool itsIsNonZeroModel;

};


} //# NAMESPACE CASA - END

#endif
