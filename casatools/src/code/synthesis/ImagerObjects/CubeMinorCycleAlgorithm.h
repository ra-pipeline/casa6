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

#include <string>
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
		std::string &name();
	private:
	  void task();
	  std::shared_ptr<SIImageStore> subImageStore();
          void reset();
          void makeTempImage(std::shared_ptr<casacore::ImageInterface<float> >& outptr,  const std::string& imagename, const int chanBeg, const int chanEnd, const bool writelock=false);
          void writeBackToFullImage(const std::string imagename, const int chanBeg, const int chanEnd, std::shared_ptr<casacore::ImageInterface<float> > subimptr);
	  std::string myName_p;
	  SynthesisParamsDeconv decPars_p;
	  casacore::Record iterBotRec_p;
	  std::string modelName_p;
	  std::string residualName_p;
	  std::string psfName_p;
	  std::string maskName_p;
          std::string pbName_p;
          std::string posMaskName_p;
	  casacore::Vector<int> chanRange_p;
	  casacore::Record returnRec_p;
          casacore::Record beamsetRec_p;
          float psfSidelobeLevel_p;
          bool autoMaskOn_p;
          casacore::Vector<bool> chanFlag_p;
	  casacore::Record statsRec_p;
	  casacore::Record chanFlagRec_p;
	  bool status_p;
	};
	
	
} //# NAMESPACE CASA - END
#endif //SYNTHESIS_CUBEMINORCYCLEALGORITHM_H


