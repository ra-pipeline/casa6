//# tSubImage.cc: Test program for class SubImage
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

#include <string>
#include <imageanalysis/ImageAnalysis/ImagePadder.h>

#include <imageanalysis/ImageAnalysis/SubImageFactory.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/ImageUtilities.h>

using namespace casacore;
namespace casa {

const std::string ImagePadder::_class = "ImagePadder";

ImagePadder::ImagePadder(
        const SPCIIF image,
    const Record *const regionRec,
    const std::string& box,
    const std::string& chanInp, const std::string& stokes,
    const std::string& maskInp, const std::string& outname,
    const bool overwrite
) : ImageTask<float>(
        image, "", regionRec, box, chanInp, stokes,
        maskInp, outname, overwrite
    ), _nPixels(0), _value(0), _good(false) {
    _construct();
}

ImagePadder::~ImagePadder() {}

void ImagePadder::setPaddingPixels(
    const unsigned int nPixels, const float value,
    const bool good
) {
    _nPixels = nPixels;
    _value = value;
    _good = good;
}

SPIIF ImagePadder::pad(const bool wantReturn) const {
    *_getLog() << LogOrigin(_class, __FUNCTION__, WHERE);
    std::shared_ptr<const SubImage<float> > subImage (SubImageFactory<float>::createSubImageRO(
        *this->_getImage(), *_getRegion(), _getMask(),
        _getLog().get(), AxesSpecifier(), _getStretch()
    ));
    Vector<int> dirAxes = subImage->coordinates().directionAxesNumbers();
    IPosition outShape = subImage->shape();
    outShape[dirAxes[0]] += 2*_nPixels;
    outShape[dirAxes[1]] += 2*_nPixels;
    CoordinateSystem newCoords = subImage->coordinates();
    Vector<double> refpix = newCoords.referencePixel();
    refpix[dirAxes[0]] += _nPixels;
    refpix[dirAxes[1]] += _nPixels;
    newCoords.setReferencePixel(refpix);
    ArrayLattice<bool> mask(outShape);
    mask.set(_good);
    IPosition blc(subImage->ndim(), 0);
    blc[dirAxes[0]] = _nPixels;
    blc[dirAxes[1]] = _nPixels;
    if (subImage->isMasked() || ! _good) {
        IPosition end = subImage->shape();
        Slicer slice(blc, end, Slicer::endIsLength);
        SubLattice<bool> subLatt(mask, slice, true);
        ImageTask<float>::_copyMask(subLatt, *subImage);
    }
    Array<float> valArray(outShape, _value);
    ArrayLattice<float> values(valArray);
    values.putSlice(subImage->get(), blc);
    const Array<float>& vals = values.get();
    this->_reportOldNewImageShapes(outShape);
    SPIIF outImage = _prepareOutputImage(
        *subImage, &vals, &mask, &outShape, &newCoords
    );
    if (! wantReturn) {
        outImage.reset();
    }
    return outImage;
}

std::string ImagePadder::getClass() const {
    return _class;
}

}


