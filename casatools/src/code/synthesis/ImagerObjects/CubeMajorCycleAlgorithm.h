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

#include <string>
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
		std::string &name();
	private:
		void task();
		void reset();
          void writeBackToFullImage(const std::string imagename, const int chanBeg, const int chanEnd, std::shared_ptr<casacore::ImageInterface<float> > subimptr);
          void getSubImage(std::shared_ptr<casacore::ImageInterface<float> >& subimptr, const int chanBeg, const int chanEnd, const std::string imagename, const bool lock=false);
          void divideModelByWeight(std::string imageName, std::shared_ptr<casacore::ImageInterface<float> >&submodel, const int startchan, const int endchan, const std::string weightname);
          std::shared_ptr<SIImageStore> subImageStore(const int whichImageId=0);
          std::shared_ptr<SIImageStore> multiTermImageStore(const int imId);
	  
	  void copyBeamSet(casacore::ImageInterface<float>& subpsf, const int imageid);
	  std::string myName_p;
		casacore::Vector<SynthesisParamsSelect> dataSel_p;
		casacore::Vector<SynthesisParamsImage> imSel_p;
		casacore::Vector<SynthesisParamsGrid> gridSel_p;
		casacore::Vector<casacore::Record> ftmRec_p;
		casacore::Vector<casacore::Record> iftmRec_p;
		casacore::Vector<int> polRep_p;
		casacore::Vector<int> chanRange_p;
		bool dopsf_p;
		casacore::Record controlRecord_p;
		casacore::Record weightParams_p;
		casacore::Record returnRec_p;
		casacore::Vector<casacore::Vector<std::string> > startmodel_p;
          casacore::Vector<std::string> residualNames_p;
          casacore::Vector<std::string> psfNames_p;
          casacore::Vector<std::string> sumwtNames_p;
	  casacore::Vector<std::string> weightNames_p;
          casacore::Vector<std::string> pbNames_p;
          std::string movingSource_p;
		bool status_p;
		bool retuning_p;
          bool doPB_p;
          casacore::Vector<int> nterms_p;
	};
	
	
} //# NAMESPACE CASA - END
#endif //SYNTHESIS_CUBEMAJORCYCLEALGORITHM_H


