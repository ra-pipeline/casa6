//# CubeMajorCycleAlgorithm.h: class to grid and degrid (and write model vis when necessary) in parallel/serial 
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


#ifndef SYNTHESIS_CUBEMAJORCYCLEALGORITHM_H
#define SYNTHESIS_CUBEMAJORCYCLEALGORITHM_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>

#include <synthesis/Parallel/Algorithm.h>
#include <synthesis/Parallel/Applicator.h>
#include <synthesis/ImagerObjects/SynthesisUtilMethods.h>
/*ControlRecord_p : necessary keys
 * dividebyweight : True or False
 * weightnames : Vector of Empty string or names of sensitivity images
 * Optional keys:
 * nmajorcycles : number printed in the logger 
 * weightdensity: weightdensity image for non per chan briggs weighting
 * modelnames: Vector of string for possible model images to use to grid residual visibilities 
 * 
 */
namespace casa { //# NAMESPACE CASA - BEGIN

	class SIImageStore;

	class CubeMajorCycleAlgorithm : public Algorithm {
	public:
		//Constructor/desctructor
		CubeMajorCycleAlgorithm();
		~CubeMajorCycleAlgorithm();
		//Functions that needs to be overloaded
		void get();

		// Return the results to the controller
		void put();

		// Return the name of the algorithm
		stl::String &name();
	private:
		void task();
		void reset();
          void writeBackToFullImage(const stl::String imagename, const stl::Int chanBeg, const stl::Int chanEnd, stl::CountedPtr<stl::ImageInterface<stl::Float> > subimptr);
          void getSubImage(stl::CountedPtr<stl::ImageInterface<stl::Float> >& subimptr, const stl::Int chanBeg, const stl::Int chanEnd, const stl::String imagename, const stl::Bool lock=false);
          void divideModelByWeight(stl::String imageName, stl::CountedPtr<stl::ImageInterface<stl::Float> >&submodel, const stl::Int startchan, const stl::Int endchan, const stl::String weightname);
          stl::CountedPtr<SIImageStore> subImageStore(const int whichImageId=0);
          stl::CountedPtr<SIImageStore> multiTermImageStore(const stl::Int imId);
	  
	  void copyBeamSet(stl::ImageInterface<stl::Float>& subpsf, const stl::Int imageid);
	  stl::String myName_p;
		stl::Vector<SynthesisParamsSelect> dataSel_p;
		stl::Vector<SynthesisParamsImage> imSel_p;
		stl::Vector<SynthesisParamsGrid> gridSel_p;
		stl::Vector<stl::Record> ftmRec_p;
		stl::Vector<stl::Record> iftmRec_p;
		stl::Vector<stl::Int> polRep_p;
		stl::Vector<stl::Int> chanRange_p;
		stl::Bool dopsf_p;
		stl::Record controlRecord_p;
		stl::Record weightParams_p;
		stl::Record returnRec_p;
		stl::Vector<stl::Vector<stl::String> > startmodel_p;
          stl::Vector<stl::String> residualNames_p;
          stl::Vector<stl::String> psfNames_p;
          stl::Vector<stl::String> sumwtNames_p;
	  stl::Vector<stl::String> weightNames_p;
          stl::Vector<stl::String> pbNames_p;
          stl::String movingSource_p;
		stl::Bool status_p;
		stl::Bool retuning_p;
          stl::Bool doPB_p;
          stl::Vector<stl::Int> nterms_p;
	};
	
	
} //# NAMESPACE CASA - END
#endif //SYNTHESIS_CUBEMAJORCYCLEALGORITHM_H


