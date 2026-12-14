//# SpectralCollapser.h: Header file for class SpectralCollapser
//# Copyright (C) 1998,1999,2000,2001,2003
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This program is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by the Free
//# Software Foundation; either version 2 of the License, or (at your option)
//# any later version.
//#
//# This program is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
//# more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with this program; if not, write to the Free Software Foundation, Inc.,
//# 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id: tSubImage.cc 20567 2009-04-09 23:12:39Z gervandiepen $

#ifndef IMAGEANALYSIS_SPECTRALCOLLAPSER_H
#define IMAGEANALYSIS_SPECTRALCOLLAPSER_H

#include <string>

#include <imageanalysis/ImageAnalysis/ImageTask.h>

#include <casacore/casa/namespace.h>

namespace casacore{

template <class T> class SubImage;
}

namespace casa {


class SpectralCollapser {
	// <summary>
	// Class to collapse an image along the spectral axis.
	// </summary>

	// <reviewed reviewer="" date="" tests="" demos="">
	// </reviewed>

	// <prerequisite>
	//   <li> <linkto class=ImageCollapser>ImageCollapser</linkto>
	// </prerequisite>

	// <etymology>
	// Collapses an image along the spectral axis
	// </etymology>

	// <synopsis>
	// Helper class to collapse an image along the spectral axis. The spectral
	// range to combine is provided interactively from the profiler. The class
	// transforms the range to the channels to be combined. The actual image
	// combination is then done with the class "ImageCollapser".
	// </synopsis>

public:
	// The different collapse types
	enum CollapseType {
		PMEAN,
		PMEDIAN,
		PSUM,
		CUNKNOWN
		//PVRMSE,
	};

	enum CollapseError {
		PNOERROR,
		PERMSE,
		PPROPAG,
		EUNKNOWN
	};

	// Constructor
	SpectralCollapser(const SPCIIF image);

	// Constructor
	SpectralCollapser(const SPCIIF image, const std::string storePath);

	// Destructor
	virtual ~SpectralCollapser();

	// Parameters:
	// <src>specVals</src>  - the vector of spectral values
	// <src>startVal</src>  - the spectral value to start the collapse
	// <src>endVal</src>    - the spectral value to end the collapse
	// <src>unit</src>      - the unit of the spectral values
	// <src>collType</src>  - the collapse type (e.g. "mean" or "median")
	// <src>collError</src> - information on what the error
	// <src>outname</src>   - name of the collapsed image (output)
	// <src>msg</src>       - message string (output)
	virtual bool collapse(const casacore::Vector<float> &specVals, const float startVal, const float endVal,
			const std::string &unit, const SpectralCollapser::CollapseType &collType, const SpectralCollapser::CollapseError &collError, std::string &outname, std::string &msg);

	std::string summaryHeader() const;

   void collapseTypeToVector(const SpectralCollapser::CollapseType &collType, casacore::Vector<int> &momentVec);

   // Convert from string to collapse type
	static void stringToCollapseType(const std::string &text,  SpectralCollapser::CollapseType &collType);

	// Convert from string to error type
	static void stringToCollapseError(const std::string &text, SpectralCollapser::CollapseError &collError);

	// Convert from collapse type to string
   static void collapseTypeToString(const SpectralCollapser::CollapseType &collType, std::string &strCollType);

   // Convert from error type to string
   static void collapseErrorToString(const SpectralCollapser::CollapseError &collError, std::string &strCollError);

private:
   SPCIIF _image;
   casacore::LogIO *_log;

   std::string _storePath;
   std::string _all; // = CasacRegionManager::ALL;
   casacore::IPosition _specAxis;
   bool _hasQualAxis;

	// Disallow default constructor
   SpectralCollapser();

   void _setUp();
   bool _cleanTmpData(const std::string &tmpFileName) const;
   bool _cleanTmpData(const std::string &tmpData, const std::string &tmpError) const;
   bool _getQualitySubImg(const casacore::ImageInterface<float>* image, const bool &data, casacore::SubImage<float> &qualitySub);
   bool _getQualitySubImgs(SPCIIF image, std::shared_ptr<casacore::SubImage<float> > &subData, std::shared_ptr<casacore::SubImage<float> > &subError) const;
   bool _getOutputName(const std::string &wcsInp, std::string &outImg, std::string &outImgData, std::string &outImgError) const;
   bool _collapse(const SPCIIF image, const std::string &aggString,
                const std::string& chanInp, const std::string& outname) const;
   bool _moments(const casacore::ImageInterface<float> *image, const casacore::Vector<int> &momentVec,
                const int & startIndex, const int &endIndex, const std::string& outname);
   bool _mergeDataError(const std::string &outImg, const std::string &dataImg, const std::string &errorImg, const float &normError=1.0) const;
	void _addMiscInfo(const std::string &outName, const std::string &wcsInput, const std::string &chanInput,
			const SpectralCollapser::CollapseType &collType, const SpectralCollapser::CollapseError &collError) const;
	void _collTypeToImCollString(const SpectralCollapser::CollapseType &collType, std::string &colType) const;
	void _collErrorToImCollString(const SpectralCollapser::CollapseError &collError, std::string &colError) const ;

};
}

#endif
