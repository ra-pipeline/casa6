#include <string>
#include <sstream>
#include <algorithm>
/*
 * ImageReorderer.cc
 *
 *  Created on: May 7, 2010
 *      Author: dmehring
 */

#include <imageanalysis/ImageAnalysis/ImageTransposer.h>

#include <casacore/images/Images/ImageUtilities.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>

#include <imageanalysis/ImageAnalysis/SubImageFactory.h>

using namespace casacore;
namespace casa {

const std::string ImageTransposer::_class = "ImageTransposer";

ImageTransposer::ImageTransposer(
        const SPCIIF image, const std::string& order, const std::string& outputImage
)
    : ImageTask<float>(
        image, "", 0, "", "", "",
        "", outputImage, false
    ),
    _order(Vector<int>(0)), _reverse(IPosition(0)) {
    LogOrigin origin(_class, std::string(__FUNCTION__) + "_1");
    *_getLog() << origin;
    //_construct();
    *_getLog() << origin;
    Regex intRegex("^(-?[0-9])+$");
    if (casacore::RegexMatches(order, intRegex)) {
        _order = _getOrder(order);
    }
    else {
        *_getLog() << "Incorrect order specification " << order
            << ". All characters must be digits." << LogIO::EXCEPTION;
    }
}

ImageTransposer::ImageTransposer(
        const SPCIIF image, const Vector<std::string> order,
    const std::string& outputImage
)
:  ImageTask<float>(
        image, "", 0, "", "", "",
        "", outputImage, false
    ), _order(Vector<int>()), _reverse(IPosition(0)) {
    LogOrigin origin(_class, std::string(__FUNCTION__) + "_2");
    *_getLog() << origin;
    //_construct();
    *_getLog() << origin;
    Vector<std::string> orderCopy = order;
    std::vector<bool> rev(orderCopy.size());
    unsigned int nRev = 0;

    for (unsigned int i=0; i<orderCopy.size(); i++) {
        if (orderCopy[i].starts_with("-")) {
            orderCopy[i] = orderCopy[i].substr(1);
            rev[i] = true;
            nRev++;
        }
        else {
            rev[i] = false;
        }
    }
    _order = _getImage()->coordinates().getWorldAxesOrder(orderCopy, true);
    unsigned int n = 0;
    if (nRev > 0) {
        _reverse.resize(nRev);
        for (unsigned int i=0; i<orderCopy.size(); i++) {
            if (rev[i]) {
                _reverse[n] = _order[i];
                n++;
            }
        }
    }
    *_getLog() << "Old to new axis mapping is " << _order << LogIO::NORMAL;
}

ImageTransposer::ImageTransposer(
        const SPCIIF image, unsigned int order,
    const std::string& outputImage
)
:  ImageTask<float>(
        image, "", 0, "", "", "",
        "", outputImage, false
    ), _order(Vector<int>()), _reverse(IPosition(0)) {
    LogOrigin origin(_class, std::string(__FUNCTION__) + "_3");
    *_getLog() << origin;
    //_construct();
    *_getLog() << origin;
    _order = _getOrder(order);
}

SPIIF ImageTransposer::transpose() const {
    *_getLog() << LogOrigin(_class, __FUNCTION__);
    // get the image data
    Array<float> dataCopy = _getImage()->get();
    CoordinateSystem newCsys = _getImage()->coordinates();
    IPosition shape = _getImage()->shape();
    if (_reverse.size() > 0) {
        Vector<double> refPix = newCsys.referencePixel();
        Vector<double> inc = newCsys.increment();
        for (
            IPosition::const_iterator iter=_reverse.begin();
            iter!=_reverse.end(); iter++
        ) {
            refPix[*iter] = shape[*iter] - 1 - refPix[*iter];
            inc[*iter] *= -1;
        }
        newCsys.setReferencePixel(refPix);
        newCsys.setIncrement(inc);
    }
    newCsys.transpose(_order, _order);
    IPosition newShape(_order.size());
    for (unsigned int i=0; i<newShape.size(); ++i) {
        newShape[i] = shape[_order[i]];
    }
    SPIIF output(
        new TempImage<float>(TiledShape(newShape), newCsys)
    );
    if (_reverse.size() > 0) {
        dataCopy = reverseArray(dataCopy, _reverse);
    }
    output->put(reorderArray(dataCopy, _order));
    if (_getImage()->hasPixelMask()) {
        std::unique_ptr<Lattice<bool> > maskLattice(
            _getImage()->pixelMask().clone()
        );
        Array<bool> maskCopy = maskLattice->get();
        if (_reverse.size() > 0) {
            maskCopy = reverseArray(maskCopy, _reverse);
        }
        dynamic_cast<TempImage<float> *>(output.get())->attachMask(
            ArrayLattice<bool>(reorderArray(maskCopy, _order))
        );
    }
    ImageUtilities::copyMiscellaneous(*output, *this->_getImage());
    return this->_prepareOutputImage(*output);
}

ImageTransposer::~ImageTransposer() {}

Vector<int> ImageTransposer::_getOrder(unsigned int order) const {
    *_getLog() << LogOrigin(_class, std::string(__func__));
    unsigned int naxes = _getImage()->ndim();
    unsigned int raxes = static_cast<unsigned int>(log10(order)) + 1;
    if (naxes != raxes) {
        std::istringstream is;
        is >> order;
        if (! casacore::StringContains(std::string(is.str()), "0")) {
            raxes++;
        }
    }
    if (raxes != naxes) {
        *_getLog() << "Image has " << naxes << " axes but " << raxes
                << " were given for reordering. Number of axes to reorder must match the number of image axes"
                << LogIO::EXCEPTION;
    }
    if (raxes > 10) {
        *_getLog() << "Only images with less than 10 axes can currently be reordered. This image has "
                << naxes << " axes" << LogIO::EXCEPTION;
    }
    Vector<int> myorder(naxes);
    unsigned int mag = 1;
    for (unsigned int i=1; i<myorder.size(); i++) {
        mag *= 10;
    }
    unsigned int scratchOrder = order;
    for (unsigned int i=0; i<myorder.size(); i++) {
        unsigned int index = scratchOrder/mag;
        if (index >= naxes) {
            *_getLog() << "Image does not contain zero-based axis number " << index
                    << " but this was incorrectly specified in order parameter. "
                    << order << " All digits in the order parameter must be greater "
                    << "than or equal to zero and less than the number of image axes."
                    << LogIO::EXCEPTION;
        }
        for (unsigned int j=0; j<i; j++) {
            if ((int)index == myorder[j]) {
                *_getLog() << "Axis number " << index
                        << " specified multiple times in order parameter "
                        << order << " . It can only be specified once."
                        << LogIO::EXCEPTION;
            }
        }
        myorder[i] = index;
        scratchOrder -= index*mag;
        mag /= 10;
    }
    return myorder;
}

Vector<int> ImageTransposer::_getOrder(const std::string& order) {
    std::string orderCopy = order;
    if ((casacore::IndexString(orderCopy, '-', 0) != std::string::npos)) {
        unsigned int maxn = std::count(orderCopy.begin(), orderCopy.end(), '-') + 1;
        std::string *parts = new std::string[maxn];
        split(order, parts, maxn, '-');
        // disregard the first element because that won't have a -
        _reverse.resize(maxn - 1);
        orderCopy = parts[0];
        for (unsigned int i=1; i<maxn; i++) {
            _reverse[i-1] = casacore::StringToInt(parts[i].substr(0, 1));
            orderCopy += parts[i];
        }
        delete [] parts;

    }
    return _getOrder(casacore::StringToInt(orderCopy));
}

}
