//# SynthesisNormalizer.h: Gather and Scatter operations for parallel major cycles.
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

#ifndef SYNTHESIS_SYNTHESISPARSYNC_H
#define SYNTHESIS_SYNTHESISPARSYNC_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>


#include <casacore/casa/OS/Timer.h>

#include <synthesis/ImagerObjects/SDAlgorithmBase.h>
#include <synthesis/ImagerObjects/SDAlgorithmHogbomClean.h>
#include <synthesis/ImagerObjects/SDMaskHandler.h>
#include <synthesis/ImagerObjects/SIMinorCycleController.h>

#include <synthesis/ImagerObjects/SIImageStore.h>
#include <synthesis/ImagerObjects/SIImageStoreMultiTerm.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// Forward declarations

// <summary> Class that contains functions needed for imager </summary>

class SynthesisNormalizer
{
 public:
  // Default constructor

  SynthesisNormalizer();
  ~SynthesisNormalizer();

  // Copy constructor and assignment operator

  // make all pure-inputs const
  void setupNormalizer(stl::Record normpars);

  // Gather all part images to the 'full' one
  void gatherImages(stl::Bool dopsf, stl::Bool doresidual, stl::Bool dodensity);

  // 'Gather' the pb ( just one node makes it.. )
  void gatherPB();

  // Copy out model to all pieces. Currently a No-Op.
  void scatterModel();

  // Gather all part gridded weights and add them up and store some 
  // Briggs weighting factors in miscinfo
  void gatherWeightDensity();
  // Scatter summed gridded weights to all parts
  // return the disk name if it exists of the sum gridded weights
  string scatterWeightDensity();

  stl::CountedPtr<SIImageStore> getImageStore();
  void setImageStore( SIImageStore* imstore );
  void setImageStore( stl::CountedPtr<SIImageStore>& imstore );

  void divideResidualByWeight();
  void divideResidualByWeightSD();
  void dividePSFByWeight();
  void makePSFBeamset();
  void divideModelByWeight();
  void multiplyModelByWeight();
  void divideWeightBySumWt();

  void normalizePrimaryBeam();

protected:

  // Normalize. This can later change to be more general, i.e. used for PB-correction too...
  // Check if images exist on disk and are all the same shape
  stl::Bool setupImagesOnDisk();
  stl::Bool doImagesExist( stl::String imagename );

  stl::CountedPtr<SIImageStore> makeImageStore( const stl::String &imagename, const bool useweightimage=true);
  stl::CountedPtr<SIImageStore> makeImageStore( const stl::String &imagename,
                                           const stl::PagedImage<stl::Float> &part,
                                           stl::Bool useweightimage );

  void setPsfFromOneFacet();
  //Merge the imageinfo from the part image weightdensities to the gathered weight density
  void mergeWeightDensityInfo(stl::Record &finalIminfo, const stl::Record &partIminfo);

  /////////////// Member Objects

  stl::CountedPtr<SIImageStore> itsImages;
  stl::Vector<stl::CountedPtr<SIImageStore> > itsPartImages;
  stl::Block<stl::CountedPtr<SIImageStore> > itsFacetImageStores;

  stl::IPosition itsImageShape;

  stl::String itsImageName;
  stl::Vector<stl::String> itsPartImageNames;
  stl::String itsStartingModelName;
  stl::Float itsPBLimit;

  stl::String itsMapperType;
  stl::uInt itsNTaylorTerms, itsNFacets;

  stl::String itsNormType;

  stl::String itsUseBeam;

  stl::Float itsPsfcutoff;

  stl::Bool itsIsSingleDish;

};


} //# NAMESPACE CASA - END

#endif
