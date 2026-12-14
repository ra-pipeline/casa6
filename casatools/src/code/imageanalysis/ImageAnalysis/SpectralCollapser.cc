#include <string>
#include <sstream>
//# SpectralCollapser.cc: Implementation of class SpectralCollapser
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
//# $Id: $

#include <imageanalysis/ImageAnalysis/SpectralCollapser.h>
#include <imageanalysis/ImageAnalysis/ImageCollapser.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/OS/Directory.h>
#include <casacore/casa/OS/RegularFile.h>
#include <casacore/casa/OS/SymLink.h>
#include <casacore/coordinates/Coordinates/QualityCoordinate.h>
#include <casacore/images/Images/ImageUtilities.h>
#include <imageanalysis/ImageAnalysis/ImageMoments.h>
#include <casacore/images/Images/FITSImage.h>
#include <casacore/images/Images/FITSQualityImage.h>
#include <casacore/images/Images/MIRIADImage.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/lattices/LRegions/LCSlicer.h>

#include <imageanalysis/ImageAnalysis/ImageMoments.h>

using namespace casacore;
namespace casa {
SpectralCollapser::SpectralCollapser(const SPCIIF image):
		_image(image), _log(new LogIO()), _storePath(""){
	_setUp();
}

SpectralCollapser::SpectralCollapser(const SPCIIF image, const std::string storePath):
		_image(image), _log(new LogIO()), _storePath(storePath){
	_setUp();
}

SpectralCollapser::~SpectralCollapser(){delete _log;}

bool SpectralCollapser::collapse(const Vector<float> &specVals, const float startVal, const float endVal,
		const std::string &unit, const SpectralCollapser::CollapseType &collType, const SpectralCollapser::CollapseError &collError, std::string &outname, std::string &msg){

	//Bool ok;
	std::string unit_(unit);
	std::string outnameData;
	std::string outnameError;

	*_log << LogOrigin("SpectralCollapser", "collapse");

	if (specVals.size() < 1){
		msg = std::string("No spectral values provided!");
		*_log << LogIO::WARN << msg << LogIO::POST;
		return false;
	}

	// in the unit, replace a "/" with "_p_"
	if (unit_.find(std::string("/"))!=std::string::npos)	{
		std::string::size_type slashPos=unit_.find(std::string("/"));
		unit_.replace(slashPos, 1, std::string("_p_"));
	}

	bool ascending=true;
	if (specVals(specVals.size()-1)<specVals(0))
		ascending=false;

	int startIndex, endIndex;
	if (ascending){
		if (endVal < specVals(0)){
			msg = "Start value: " + casacore::ValueToString(endVal) + " is smaller than all spectral values!";
			*_log << LogIO::WARN << msg << LogIO::POST;
			return false;
		}
		if (startVal > specVals(specVals.size()-1)){
			msg = "End value: " + casacore::ValueToString(startVal) + " is larger than all spectral values!";
			*_log << LogIO::WARN << msg << LogIO::POST;
			return false;
		}
		startIndex=0;
		while (specVals(startIndex)<startVal)
			startIndex++;

		endIndex=specVals.size()-1;
		while (specVals(endIndex)>endVal)
			endIndex--;
	}
	else {
		if (endVal < specVals(specVals.size()-1)){
			msg = "Start value: " + casacore::ValueToString(endVal) + " is smaller than all spectral values!";
			*_log << LogIO::WARN << msg << LogIO::POST;
			return false;
		}
		if (startVal > specVals(0)){
			msg = "End value: " + casacore::ValueToString(startVal) + " is larger than all spectral values!";
			*_log << LogIO::WARN << msg << LogIO::POST;
			return false;
		}
		startIndex=0;
		while (specVals(startIndex)>endVal)
			startIndex++;

		endIndex=specVals.size()-1;
		while (specVals(endIndex)<startVal)
			endIndex--;
	}

	std::string chanInp;
	chanInp = std::string(casacore::ValueToString(startIndex)) + "~" + std::string(casacore::ValueToString(endIndex));

	std::string wcsInp;
	wcsInp = std::string(casacore::ValueToString(startVal)) + "~" + std::string(casacore::ValueToString(endVal)) + unit_;

	if (startIndex > endIndex){
		msg = std::string("Spectral window ") + wcsInp + std::string(" too narrow!");
		*_log << LogIO::WARN << msg << LogIO::POST;
		return false;
	}

	std::string dataAggStr, errorAggStr;
	_collTypeToImCollString(collType,   dataAggStr);
	_collErrorToImCollString(collError, errorAggStr);

	// for ImageMoments:
	//Vector<Int> momentVec;
	//collapseTypeToVector(collType, momentVec);

	_getOutputName(wcsInp, outname, outnameData, outnameError);

	if (_hasQualAxis){
		std::shared_ptr<SubImage<float> > subData;
		std::shared_ptr<SubImage<float> > subError;
		if (!_getQualitySubImgs(_image, subData, subError)){
			msg = std::string("Can not split image: ") + _image->name(true) + std::string(" to data and error array!");
			*_log << LogIO::WARN << msg << LogIO::POST;
			return false;
		}

		switch (collError)
		{
		case SpectralCollapser::PNOERROR:
			// collapse the data
			//ok = _collapse(subData, dataAggStr, chanInp, outname);
			_collapse(subData, dataAggStr, chanInp, outname);
			break;
		case SpectralCollapser::PERMSE:
			// collapse the data
			//ok = _collapse(subData, dataAggStr, chanInp, outnameData);
			_collapse(subData, dataAggStr, chanInp, outnameData);

			// collapse the error
			//ok = _collapse(subData, errorAggStr, chanInp, outnameError);
			_collapse(subData, errorAggStr, chanInp, outnameError);

			// merge the data and the error
			//ok = _mergeDataError(outname, outnameData, outnameError);
			_mergeDataError(outname, outnameData, outnameError);

			// merge the data and the error
			//ok = _cleanTmpData(outnameData, outnameError);
			_cleanTmpData(outnameData, outnameError);

			break;
		case SpectralCollapser::PPROPAG:
			// collapse the data
			//ok = _collapse(subData, dataAggStr, chanInp, outnameData);
			_collapse(subData, dataAggStr, chanInp, outnameData);

			// collapse the error
			//ok = _collapse(subError, errorAggStr, chanInp, outnameError);
			_collapse(subError, errorAggStr, chanInp, outnameError);

			// merge the data and the error
			//ok = _mergeDataError(outname, outnameData, outnameError, Float(endIndex-startIndex));
			_mergeDataError(outname, outnameData, outnameError, float(endIndex-startIndex));

			// remove the tmp-images
			//ok = _cleanTmpData(outnameData, outnameError);
			_cleanTmpData(outnameData, outnameError);

			break;
		default:
			// this should not happen
			*_log << LogIO::EXCEPTION << "The error type does not fit!" << LogIO::POST;

		}

		// for ImageMoments:
		//ok = _moments(&subData, momentVec, startIndex,  endIndex, outname);
	}
	else {
		switch (collError)
		{
		case SpectralCollapser::PNOERROR:
			// collapse the data
			//ok = _collapse(_image, dataAggStr, chanInp, outname);
			_collapse(_image, dataAggStr, chanInp, outname);
			break;
		case SpectralCollapser::PERMSE:
			// collapse the data
			//ok = _collapse(_image, dataAggStr, chanInp, outnameData);
			_collapse(_image, dataAggStr, chanInp, outnameData);

			// collapse the error
			//ok = _collapse(_image, errorAggStr, chanInp, outnameError);
			_collapse(_image, errorAggStr, chanInp, outnameError);

			// merge the data and the error
			//ok = _mergeDataError(outname, outnameData, outnameError);
			_mergeDataError(outname, outnameData, outnameError);

			// merge the data and the error
			//ok = _cleanTmpData(outnameData, outnameError);
			_cleanTmpData(outnameData, outnameError);
			break;
		default:
			// this should not happen
			*_log << LogIO::EXCEPTION << "The error type does not fit!" << LogIO::POST;
		}
		// for ImageMoments:
		//ok = _moments(_image, momentVec, startIndex,  endIndex, outname);
	}

	_addMiscInfo(outname, wcsInp, chanInp, collType, collError);
	msg = std::string("Collapsed image: ") + outname;

	return true;
}

std::string SpectralCollapser::summaryHeader() const {
	std::ostringstream os;
	os << "Input parameters ---" << endl;
	os << "       --- imagename:           " << _image->name() << endl;
	os << "       --- storage path:        " << _storePath << endl;
	os << "       --- spectral axis:       " << _specAxis << endl;
	os << "       --- quality axis:        " << _hasQualAxis << endl;
	//os << "       --- channels:            " << _chan << endl;
	//os << "       --- stokes:              " << _stokesString << endl;
	//os << "       --- mask:                " << _mask << endl;
	return os.str();
}

void SpectralCollapser::stringToCollapseType(const std::string &text, SpectralCollapser::CollapseType &collType){
	if (!text.compare(std::string("mean")))
		collType = SpectralCollapser::PMEAN;
	else if (!text.compare(std::string("median")))
		collType = SpectralCollapser::PMEDIAN;
	else if (!text.compare(std::string("sum")))
		collType = SpectralCollapser::PSUM;
	else
		collType = SpectralCollapser::CUNKNOWN;
}

void SpectralCollapser::stringToCollapseError(const std::string &text, SpectralCollapser::CollapseError &collError){
	if (!text.compare(std::string("no error")))
		collError = SpectralCollapser::PNOERROR;
	else if (!text.compare(std::string("rmse")))
		collError = SpectralCollapser::PERMSE;
	else if (!text.compare(std::string("propagated")))
		collError = SpectralCollapser::PPROPAG;
	else
		collError = SpectralCollapser::EUNKNOWN;
}

void SpectralCollapser::collapseTypeToString(const SpectralCollapser::CollapseType &collType, std::string &strCollType){
	switch (collType)
	{
	case SpectralCollapser::PMEAN:
		strCollType=std::string("mean");
		break;
	case SpectralCollapser::PMEDIAN:
		strCollType=std::string("median");
		break;
	case SpectralCollapser::PSUM:
		strCollType=std::string("sum");
		break;
	case SpectralCollapser::CUNKNOWN:
		strCollType=std::string("unknown");
		break;
	default:
		strCollType=std::string("No Idea!");
	}
}

void SpectralCollapser::collapseErrorToString(const SpectralCollapser::CollapseError &collError, std::string &strCollError){
	switch (collError)
	{
	case SpectralCollapser::PNOERROR:
		strCollError=std::string("noerror");
		break;
	case SpectralCollapser::PERMSE:
		strCollError=std::string("rmse");
		break;
	case SpectralCollapser::PPROPAG:
		strCollError=std::string("propagated");
		break;
	case SpectralCollapser::EUNKNOWN:
		strCollError=std::string("unknown");
		break;
	default:
		strCollError=std::string("No Idea!");
	}
}

void SpectralCollapser::_collTypeToImCollString(const SpectralCollapser::CollapseType &collType, std::string &strCollType) const {
	switch (collType)
	{
	case SpectralCollapser::PMEAN:
		strCollType=std::string("mean");
		break;
	case SpectralCollapser::PMEDIAN:
		strCollType=std::string("median");
		break;
	case SpectralCollapser::PSUM:
		strCollType=std::string("sum");
		break;
	case SpectralCollapser::CUNKNOWN:
		strCollType=std::string("unknown");
		break;
	default:
		strCollType=std::string("No Idea!");
	}
}

void SpectralCollapser::_collErrorToImCollString(const SpectralCollapser::CollapseError &collError, std::string &strCollError) const {
	switch (collError)
	{
	case SpectralCollapser::PNOERROR:
		strCollError=std::string("noerror");
		break;
	case SpectralCollapser::PERMSE:
		strCollError=std::string("variance");
		break;
	case SpectralCollapser::PPROPAG:
		strCollError=std::string("sum");
		break;
	case SpectralCollapser::EUNKNOWN:
		strCollError=std::string("unknown");
		break;
	default:
		strCollError=std::string("No Idea!");
	}
}

// for ImageMoments:
void SpectralCollapser::collapseTypeToVector(const SpectralCollapser::CollapseType &collType, Vector<int> &momentVec){
	momentVec.resize(1);
	switch (collType)
	{
	case SpectralCollapser::PMEAN:
		momentVec(0) = MomentsBase<float>::AVERAGE;
		break;
	case SpectralCollapser::PMEDIAN:
		momentVec(0) = MomentsBase<float>::MEDIAN;
		break;
	case SpectralCollapser::PSUM:
		momentVec(0) = MomentsBase<float>::INTEGRATED;
		break;
	case SpectralCollapser::CUNKNOWN:
		momentVec(0) = MomentsBase<float>::DEFAULT ;
		break;
	default:
		momentVec(0) = MomentsBase<float>::DEFAULT ;
	}
}

void SpectralCollapser::_setUp(){
	*_log << LogOrigin("SpectralCollapser", "_setUp");

	_all = CasacRegionManager::ALL;

	// get the pixel axis number of the spectral axis
	CoordinateSystem cSys = _image->coordinates();
	int specAx = cSys.findCoordinate(Coordinate::SPECTRAL);
	if (specAx < 0){
		specAx = cSys.findCoordinate(Coordinate::TABULAR);
		if ( specAx < 0 ){
			*_log << LogIO::WARN << "No spectral axis in image: " << _image->name() << LogIO::POST;
			return;
		}
	}
	Vector<int> nPixelSpec = cSys.pixelAxes(specAx);
	_specAxis = IPosition(1, nPixelSpec(0));

	// check for a quality axis
	_hasQualAxis = (cSys.findCoordinate(Coordinate::QUALITY) < 0) ? false : true;
}

bool SpectralCollapser::_cleanTmpData(const std::string &tmpData, const std::string &tmpError) const {
	// remove the tmp-data
	bool okData = _cleanTmpData(tmpData);

	// remove the tmp-error
	bool okError = _cleanTmpData(tmpError);

	return (okData&&okError);
}

bool SpectralCollapser::_cleanTmpData(const std::string &tmpFileName) const {
	// get the tmp-data file
	Path tmpFilePath(tmpFileName);
	File tmpFile(tmpFilePath);

	// check its existence
	if (tmpFile.exists ()){
		// delete it as file
		if (tmpFile.isRegular() && tmpFile.isWritable()){
			RegularFile tmpRegFile(tmpFilePath);
			tmpRegFile.remove();
		}
		// delete it as directory
		else if (tmpFile.isWritable()){
			Directory tmpDir(tmpFilePath);
			tmpDir.removeRecursive(false);
		}
		else{
			*_log << LogIO::EXCEPTION << "Can not remove the tmp-image: " << tmpFilePath.absoluteName() << LogIO::POST;
		}
	}
	return true;
}

bool SpectralCollapser::_getQualitySubImg(const ImageInterface<float>* image, const bool &getData, SubImage<float> &qualitySub){
	int specAx = (image->coordinates()).findCoordinate(Coordinate::QUALITY);
	Vector<int> nPixelQual = (image->coordinates()).pixelAxes(specAx);
	unsigned int nAxisQual=nPixelQual(0);

	// build the appropriate slicer
	IPosition startPos(image->ndim(), 0);
	IPosition lengthPos=image->shape();
	if (!getData)
		startPos(nAxisQual) = 1;
	lengthPos(nAxisQual) = 1;
	Slicer subSlicer(startPos, lengthPos, Slicer::endIsLength);

	qualitySub = SubImage<float>(*image, subSlicer, AxesSpecifier(false));

	return true;
}

bool SpectralCollapser::_getQualitySubImgs(SPCIIF image, std::shared_ptr<SubImage<float> > &subData, std::shared_ptr<SubImage<float> > &subError) const{

	// check whether the image origin is FITS
	const FITSQualityImage  * const qImg = dynamic_cast<const FITSQualityImage*const>(image.get());
	if (qImg){
		// create the data image from the FITS data extension
		subData.reset(new SubImage<float>(*(qImg->fitsData())));

		// create the error image from the FITS error extension
		subError.reset(new SubImage<float>(*(qImg->fitsError())));
	}
	else{
		// get the coordinate system and the
		// info on the quality axis
		int dataIndex, errorIndex;
		CoordinateSystem qSys = image->coordinates();
		int qualAx = qSys.findCoordinate(Coordinate::QUALITY);
		Vector<int> nPixelQual = qSys.pixelAxes(qualAx);
		unsigned int nAxisQual=nPixelQual(0);

		// get the data and the error index
		(qSys.qualityCoordinate(qualAx)).toPixel(dataIndex,  Quality::DATA);
		(qSys.qualityCoordinate(qualAx)).toPixel(errorIndex, Quality::ERROR);

		// build the slicer for the data and error
		IPosition startPos(image->ndim(), 0);
		IPosition lengthPos=image->shape();
		startPos(nAxisQual) = dataIndex;
		lengthPos(nAxisQual)= 1;
		Slicer sliceData(startPos, lengthPos, Slicer::endIsLength);
		startPos(nAxisQual) = errorIndex;
		Slicer sliceError(startPos, lengthPos, Slicer::endIsLength);

		// create an axis specifier that removes
		// only the degenerated quality axis
		IPosition iposKeep(lengthPos.size(), 1);
		iposKeep(nAxisQual) = 0;
		AxesSpecifier axSpec(iposKeep);

		// create the data sub-image
		subData.reset(new SubImage<float>(*image, sliceData, axSpec));

		// create the error sub-image
		subError.reset(new SubImage<float>(*image, sliceError, axSpec));
	}
	return true;
}

bool SpectralCollapser::_getOutputName(const std::string &wcsInp, std::string &outImg, std::string &outImgData, std::string &outImgError)const{
	Path   imgPath(_image->name());
	Path   collImgName(_storePath);
	std::string imgName(imgPath.baseName());

	*_log << LogOrigin("SpectralCollapser", "_getOutputName");

	// check that the storage path is OK
	if (!collImgName.isValid ())
		*_log << LogIO::EXCEPTION << "Not a valid storage path: " << collImgName.absoluteName() << LogIO::POST;

	// strip ".fits" or ".img"
	if ((int)imgName.find(".fits") > -1)
		imgName = imgName.substr(0, imgName.find(".fits"));
	else if ((int)imgName.find(".img") > -1)
		imgName = imgName.substr(0, imgName.find(".img"));

	// build a new name
	imgName += "_" + wcsInp;
	collImgName.append(imgName);
	File imgFile(collImgName);
	File imgFileData(collImgName.absoluteName()+std::string("DATA"));
	File imgFileError(collImgName.absoluteName()+std::string("ERROR"));

	// make sure the name is unique
	int index=1;
	while (imgFile.exists() || imgFileData.exists() || imgFileError.exists()){
		imgFile = File(collImgName.absoluteName() + "(" + std::string(casacore::ValueToString(index))+ ")");
		imgFileData = File(collImgName.absoluteName() + "DATA(" + std::string(casacore::ValueToString(index))+ ")");
		imgFileError = File(collImgName.absoluteName() + "ERROR(" + std::string(casacore::ValueToString(index))+ ")");
		index++;
	}

	// feed the names back
	outImg = (imgFile.path()).absoluteName();
	outImgData  = (imgFileData.path()).absoluteName();
	outImgError = (imgFileError.path()).absoluteName();

	return true;
}

bool SpectralCollapser::_collapse(const SPCIIF image, const std::string &aggString,
		const std::string& chanInp, const std::string& outname) const {
	CasacRegionManager rm(image->coordinates());
	std::string diagnostics;
	unsigned int nSelectedChannels;
	std::string stokes = _all;
	Record myreg = rm.fromBCS(
		diagnostics, nSelectedChannels, stokes, 0, "", chanInp,
		CasacRegionManager::USE_ALL_STOKES, "", image->shape(), "", false
	);
	// create and execute the imcollapse-class
	ImageCollapser<float> collapser(
			aggString,                  // String aggString
			image,                      // const ImageInterface<Float> *const image
			&myreg,                          // const Record *const regionRec
			"",                         // const String& maskInp
			_specAxis,                  // const IPosition& axes
			false,                      // do not invert axes selection
			outname,                    // String& outname
			true                        // const Bool overwrite
		);
		collapser.collapse();
		return true;
}

bool SpectralCollapser::_moments(const ImageInterface<float> *image, const Vector<int> &momentVec,
		const int & startIndex, const int &endIndex, const std::string& outname){
   IPosition blc(image->ndim(),0);
   IPosition trc=image->shape()-1;
   blc(_specAxis(0))=(unsigned int)startIndex;
   trc(_specAxis(0))=(unsigned int)endIndex;
   const LCSlicer region(blc, trc);
   //cout << "before getregion()" << endl;
   //ImageRegion mask = fitsImage.getRegion(fitsImage.getDefaultMask(), RegionHandler::Masks);
   //cout << "after getregion()" << endl;
   SubImage<float> subImage(*image, ImageRegion(region));
   ImageMoments<float> moment(subImage, *_log, true, true);
   if (!moment.setMoments(momentVec)) {
   	*_log << LogIO::SEVERE << moment.errorMessage() << LogIO::POST;
      return false;
   }
   try {
	   moment.setMomentAxis(_specAxis(0));
   }
   catch (const AipsError& exc) {
	   std::string errorMsg = exc.getMesg();
	   *_log << LogIO::SEVERE << exc.getMesg() << LogIO::POST;
	   return false;
   }
   std::vector<std::shared_ptr<MaskedLattice<float> > > images;
   try {
	   images = moment.createMoments(false, outname, false);
   }
   catch (const AipsError& exc) {
	   *_log << LogIO::SEVERE << exc.getMesg() << LogIO::POST;
	   return false;
   }
	for (unsigned int i=0; i<images.size(); i++) {
		cout << "out shape: " << images[i]->shape() << endl;
		//delete images[i];
	}

   //pSubImage2 = new SubImage<Float>(subImage, ImageRegion(region));


		return true;
}

bool SpectralCollapser::_mergeDataError( const std::string &outImg, const std::string &dataImg, const std::string &errorImg, const float &normError) const {

	// open the data and the error image
	ImageInterface<float>  *data  = new PagedImage<float>(dataImg, TableLock::AutoNoReadLocking);
	ImageInterface<float>  *error = new PagedImage<float>(errorImg, TableLock::AutoNoReadLocking);

	// create the tiled shape for the output image
	IPosition newShape=IPosition(data->shape());
	newShape.append(IPosition(1, 2));
	TiledShape tiledShape(newShape);

	// create the coordinate system for the output image
	CoordinateSystem newCSys = data->coordinates();
	Vector<int> quality(2);
	quality(0) = Quality::DATA;
	quality(1) = Quality::ERROR;
	QualityCoordinate qualAxis(quality);
	newCSys.addCoordinate(qualAxis);

	Array<float> outData=Array<float>(newShape, 0.0f);
	Array<bool>  outMask;

	// get all the data values
	Array<float> inData, inError;
	Array<bool> inDataMask, inErrorMask;
	Slicer inSlicer(IPosition((data->shape()).size(), 0), IPosition(data->shape()));
	data->doGetSlice(inData, inSlicer);

	// define in the output array
	// the slicers for data and error
	int qualCooPos, qualIndex;
	qualCooPos = newCSys.findCoordinate(Coordinate::QUALITY);
	(newCSys.qualityCoordinate(qualCooPos)).toPixel(qualIndex, Quality::DATA);
	IPosition outStart(newShape.size(), 0);
	outStart(newShape.size()-1)=qualIndex;
	IPosition outLength(newShape);
	outLength(newShape.size()-1)=1;
	Slicer outDataSlice(outStart, outLength);
	(newCSys.qualityCoordinate(qualCooPos)).toPixel(qualIndex, Quality::ERROR);
	outStart(newShape.size()-1)=qualIndex;
	Slicer outErrorSlice(outStart, outLength);

	// get all the error values
	error->doGetSlice(inError, inSlicer);

	// check whether a mask is necessary
	if (data->hasPixelMask() || error->hasPixelMask()){
		// create the output mask
		outMask=Array<bool>(newShape, true);

		// make the mask for the data values
		if (data->hasPixelMask()){
			inDataMask  = (data->pixelMask()).get();
		}
		else{
			inDataMask = Array<bool>(data->shape(), true);
		}

		// make the mask for the error values
		if (error->hasPixelMask()){
			inErrorMask  = (error->pixelMask()).get();
		}
		else{
			inErrorMask = Array<bool>(error->shape(), true);
		}
	}

	// normalise the error
	// TODO: check whether for masked arrays there are problems
	if (normError==0.0){
		if (inErrorMask.ndim() > 0){
			inErrorMask = false;
		}
		else{
			outMask=Array<bool>(newShape, true);

			inDataMask  = Array<bool>(data->shape(), true);
			inErrorMask = Array<bool>(error->shape(), false);
		}
	}
	else if (normError>1.0){
		inError = inError / (normError*normError);
	}


	// add the data and error values to the output array
	outData(outDataSlice)  = inData.addDegenerate(1);
	outData(outErrorSlice) = inError.addDegenerate(1);

	// check whether there is a mask
	if (inDataMask.ndim() > 0 && inErrorMask.ndim() > 0){
		// add the data and error mask to the output
		outMask(outDataSlice)  = inDataMask.addDegenerate(1);
		outMask(outErrorSlice) = inErrorMask.addDegenerate(1);
	}

   // write out the combined image
	ImageUtilities::writeImage(tiledShape, newCSys, outImg, outData, *_log, outMask);

	delete data;
	delete error;
	return true;
}


void SpectralCollapser::_addMiscInfo(const std::string &outName, const std::string &wcsInput, const std::string &chanInput,
		const SpectralCollapser::CollapseType &collType, const SpectralCollapser::CollapseError &collError) const {
	ImageInterface<float>  *outImg  = new PagedImage<float>(outName, TableLock::AutoNoReadLocking);

	// get the collapse type and error type as strings
	std::string strCollType, strCollError;
	SpectralCollapser::collapseTypeToString(collType, strCollType);
	SpectralCollapser::collapseErrorToString(collError, strCollError);

	// compile and set the miscInfo
	TableRecord miscInfo=outImg->miscInfo();
	miscInfo.define("inimage", _image->name(true));
	miscInfo.setComment("inimage", "name input image");
	miscInfo.define("specsel", wcsInput);
	miscInfo.setComment("specsel", "spectral selection");
	miscInfo.define("chansel", chanInput);
	miscInfo.setComment("chansel", "channel selection");
	miscInfo.define("colltype", strCollType);
	miscInfo.setComment("colltype", "collapse type");
	miscInfo.define("collerr", strCollError);
	miscInfo.setComment("collerr", "collapse error");
	miscInfo.define("origin", "CASA viewer / 2D recombination");
	miscInfo.setComment("origin", "origin of the image");

	// put to miscInfo
	outImg->setMiscInfo(miscInfo);

   delete outImg;
}
}

