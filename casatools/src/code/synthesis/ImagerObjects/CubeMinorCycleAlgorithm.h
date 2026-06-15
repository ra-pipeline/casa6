//# CubeMinorCycleAlgorithm.h: class to deconvolve Cubes in parallel/serial 
//# Copyright (C) 2019
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 3 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
//# License for more details.
//#
//# https://www.gnu.org/licenses/
//#
//# Queries concerning CASA should be submitted at
//#        https://help.nrao.edu
//#
//#        Postal address: CASA Project Manager 
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$


#ifndef SYNTHESIS_CUBEMINORCYCLEALGORITHM_H
#define SYNTHESIS_CUBEMINORCYCLEALGORITHM_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>

#include <synthesis/Parallel/Algorithm.h>
#include <synthesis/Parallel/Applicator.h>
#include <synthesis/ImagerObjects/SynthesisUtilMethods.h>
namespace casa { //# NAMESPACE CASA - BEGIN

	class SIImageStore;

	class CubeMinorCycleAlgorithm : public Algorithm {
	public:
		//Constructor/desctructor
		CubeMinorCycleAlgorithm();
		~CubeMinorCycleAlgorithm();
		//Functions that needs to be overloaded
		void get();

		// Return the results to the controller
		void put();

		// Return the name of the algorithm
		stl::String &name();
	private:
	  void task();
	  stl::CountedPtr<SIImageStore> subImageStore();
          void reset();
          void makeTempImage(stl::CountedPtr<stl::ImageInterface<stl::Float> >& outptr,  const stl::String& imagename, const stl::Int chanBeg, const stl::Int chanEnd, const stl::Bool writelock=false);
          void writeBackToFullImage(const stl::String imagename, const stl::Int chanBeg, const stl::Int chanEnd, stl::CountedPtr<stl::ImageInterface<stl::Float> > subimptr);
	  stl::String myName_p;
	  SynthesisParamsDeconv decPars_p;
	  stl::Record iterBotRec_p;
	  stl::String modelName_p;
	  stl::String residualName_p;
	  stl::String psfName_p;
	  stl::String maskName_p;
          stl::String pbName_p;
          stl::String posMaskName_p;
	  stl::Vector<stl::Int> chanRange_p;
	  stl::Record returnRec_p;
          stl::Record beamsetRec_p;
          stl::Float psfSidelobeLevel_p;
          stl::Bool autoMaskOn_p;
          stl::Vector<stl::Bool> chanFlag_p;
	  stl::Record statsRec_p;
	  stl::Record chanFlagRec_p;
	  stl::Bool status_p;
	};
	
	
} //# NAMESPACE CASA - END
#endif //SYNTHESIS_CUBEMINORCYCLEALGORITHM_H


