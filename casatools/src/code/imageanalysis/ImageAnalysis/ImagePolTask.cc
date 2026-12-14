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
//#                        Charlottesville, VA 22903-2475 USA
//#

#include <string>
#include <imageanalysis/ImageAnalysis/ImagePolTask.h>

#include <casacore/lattices/LRegions/LCSlicer.h>

using namespace casacore;
namespace casa {

const std::string ImagePolTask::CLASS_NAME = "ImagePolTask";

ImagePolTask::ImagePolTask(
    const SPCIIF image, const std::string& outname, bool overwrite
) : ImageTask<float>(image, nullptr, "", outname, overwrite) {
    _findStokes();
    _createBeamsEqMat();
}

ImagePolTask::~ImagePolTask() {}

std::string ImagePolTask::getClass() const {
    return CLASS_NAME;
}

float ImagePolTask::sigmaLinPolInt(float clip, float sigma) {
    *_getLog() <<LogOrigin(CLASS_NAME, __func__, WHERE);
    ThrowIf(
        ! _stokesImage[Q] && ! _stokesImage[U]==0,
        "This image does not have Stokes Q and U so cannot provide linear polarization"
    );
    _checkQUBeams(false);
    float sigma2 = 0.0;
    if (sigma > 0) {
        sigma2 = sigma;
    }
    else {
       float sq = _sigma(Q, clip);
       float su = _sigma(U, clip);
       sigma2 = (sq+su)/2.0;
       *_getLog() << LogIO::NORMAL << "Determined noise from Q&U images to be "
           << sigma2 << LogIO::POST;
   }
   return sigma2;
}

bool ImagePolTask::_checkBeams(
    const std::vector<StokesTypes>& stokes,
    bool requireChannelEquality, bool throws
) const {
    for (const auto i: stokes) {
        for (const auto j: stokes) {
            if (i == j) {
                continue;
            }
            if (! _beamsEqMat(i, j)) {
                ThrowIf(
                    throws,
                    "Input image has multiple beams and the corresponding "
                    "beams for the stokes planes necessary for this computation "
                    "are not equal."
                );
                return false;
            }
        }
    }
    auto image0 = _stokesImage[stokes[0]];
    if (
        requireChannelEquality
        && image0->coordinates().hasSpectralAxis()
        && image0->imageInfo().hasMultipleBeams()
    ) {
        const auto& beamSet = image0->imageInfo().getBeamSet().getBeams();
        auto firstBeam = *(beamSet.begin());
        for (const auto& beam: beamSet) {
            if (beam != firstBeam) {
                ThrowIf(
                    throws, "At least one beam in this image is not equal "
                    "to all the others along its spectral axis so this "
                    "computation cannot be performed"
                );
                return false;
            }
        }
    }
    return true;
}

void ImagePolTask::_createBeamsEqMat() {
    const auto hasMultiBeams = _getImage()->imageInfo().hasMultipleBeams();
    for (unsigned int i=0; i<4; ++i) {
        for (unsigned int j=i; j<4; ++j) {
            if (! _stokesImage[i] || ! _stokesImage[j]) {
                _beamsEqMat(i, j) = false;
            }
            else if (i == j) {
                _beamsEqMat(i, j) = true;
            }
            else if (hasMultiBeams) {
                _beamsEqMat(i, j) = (
                    _stokesImage[i]->imageInfo().getBeamSet()
                    == _stokesImage[j]->imageInfo().getBeamSet()
                );
            }
            else {
                _beamsEqMat(i, j) = true;
            }
            _beamsEqMat(j, i) = _beamsEqMat(i, j);
        }
    }
}

bool ImagePolTask::_checkIQUBeams(
    bool requireChannelEquality, bool throws
) const {
    std::vector<StokesTypes> types { I, Q, U };
    return _checkBeams(types, requireChannelEquality, throws);
}

bool ImagePolTask::_checkIVBeams(
    bool requireChannelEquality, bool throws
) const {
    std::vector<StokesTypes> types {I, V};
    return _checkBeams(types, requireChannelEquality, throws);
}

bool ImagePolTask::_checkQUBeams(
    bool requireChannelEquality, bool throws
) const {
    std::vector<StokesTypes> types {Q, U};
    return _checkBeams(types, requireChannelEquality, throws);
}

void ImagePolTask::_fiddleStokesCoordinate(
    ImageInterface<float>& im, Stokes::StokesTypes type
) const {
   CoordinateSystem cSys = im.coordinates();
   _fiddleStokesCoordinate(cSys, type);
   im.setCoordinateInfo(cSys);
}

void ImagePolTask::_fiddleStokesCoordinate(
    CoordinateSystem& cSys, Stokes::StokesTypes type
) const {
    int afterCoord = -1;
    int iStokes = cSys.findCoordinate(Coordinate::STOKES, afterCoord);
    Vector<int> which(1);
    which(0) = int(type);
    StokesCoordinate stokes(which);
    cSys.replaceCoordinate(stokes, iStokes);
}


void ImagePolTask::_findStokes() {
    *_getLog() << LogOrigin(CLASS_NAME, __func__, WHERE);
    // Do we have any Stokes ?
    const auto& csys = _getImage()->coordinates();
    ThrowIf(
        ! csys.hasPolarizationCoordinate(),
        "There is no Stokes Coordinate in this image"
    );
    // Find the pixel axis of the image which is Stokes
    auto stokesAxis = csys.polarizationAxisNumber();
    // Make the regions
    const auto& stokes = csys.stokesCoordinate();
    const auto ndim = _getImage()->ndim();
    const auto shape = _getImage()->shape();
    IPosition blc(ndim, 0);
    auto trc = shape - 1;
    int pix;
    if (stokes.toPixel(pix, Stokes::I)) {
        _stokesImage[I] = _makeSubImage(blc, trc, stokesAxis, pix);
    }
    if (stokes.toPixel(pix, Stokes::Q)) {
        _stokesImage[Q] = _makeSubImage(blc, trc, stokesAxis, pix);
    }
    if (stokes.toPixel(pix, Stokes::U)) {
        _stokesImage[U] = _makeSubImage(blc, trc, stokesAxis, pix);
    }
    if (stokes.toPixel(pix, Stokes::V)) {
        _stokesImage[V] = _makeSubImage(blc, trc, stokesAxis, pix);
    }
    ThrowIf (
        (_stokesImage[Q] && ! _stokesImage[U])
        || (! _stokesImage[Q] && _stokesImage[U]),

        "This Stokes coordinate has only one of Q and U. This is not useful"
    );
    ThrowIf(
        ! _stokesImage[Q] && ! _stokesImage[U] && ! _stokesImage[V],
        "This image has no Stokes Q, U, or V.  This is not useful"
    );
}

SPCIIF ImagePolTask::_getStokesImage(StokesTypes type) const {
    return _stokesImage[type];
}

LatticeExprNode ImagePolTask::_makePolIntNode(
    bool debias, float clip, float sigma,
    bool doLin, bool doCirc
) {
    LatticeExprNode linNode, circNode;
    if (doLin) {
        linNode = LatticeExprNode(
            pow(*_stokesImage[U],2) + pow(*_stokesImage[Q],2)
        );
    }
    if (doCirc) {
        circNode = LatticeExprNode(pow(*_stokesImage[V],2));
    }
    auto node = (doLin && doCirc) ? linNode + circNode
        : doLin ? linNode : circNode;
    if (debias) {
        auto sigma2 = sigma > 0 ? sigma : _sigma(clip);
        node = node - LatticeExprNode(sigma2*sigma2);
        // node = iif(node >= 0, node, 0);
        *_getLog() << LogIO::NORMAL << "Debiasing with sigma = "
            << sigma2 << LogIO::POST;
    }
    return sqrt(node);
}

SPIIF ImagePolTask::_makeSubImage(
    IPosition& blc, IPosition& trc, int axis, int pix
) const {
    blc(axis) = pix;
    trc(axis) = pix;
    LCSlicer slicer(blc, trc, RegionType::Abs);
    ImageRegion region(slicer);
    return SPIIF(new SubImage<float>(*_getImage(), region));
}

void ImagePolTask::_maskAndZeroNaNs(SPIIF out) {
    auto isnan = isNaN(*out);
    if (any(isnan).getBool()) {
        LatticeExpr<bool> mask(! isnan);
        if (! out->hasPixelMask()) {
            std::string x;
            ImageMaskAttacher::makeMask(*out, x, true, true, *_getLog(), false);
        }
        auto& pixelMask = out->pixelMask();
        LatticeExpr<bool> newMask(mask && LatticeExpr<bool>(out->pixelMask()));
        pixelMask.copyData(newMask);
        out->copyData(LatticeExpr<float>(iif(isnan, 0, *out)));
    }
}

void ImagePolTask::_setDoLinDoCirc(bool& doLin, bool& doCirc, bool requireI) const {
    *_getLog() << LogOrigin(CLASS_NAME, __func__, WHERE);
    doLin = _stokesImage[Q] && _stokesImage[U];
    doCirc = bool(_stokesImage[V]);
    AlwaysAssert((doLin||doCirc), AipsError);    // Should never happen
    if (requireI && ! _stokesImage[I]) {
        *_getLog() << "This image does not have Stokes I so this calculation cannot be carried out"
            << LogIO::EXCEPTION;
    }
    if (doLin) {
        if (_stokesImage[I]) {
            if (! _checkIQUBeams(false, false)) {
                *_getLog() << LogIO::WARN
                    << "I, Q, and U beams are not the same, cannot do linear portion"
                    << LogIO::POST;
                doLin = false;
            }
        }
        else {
            if (! _checkQUBeams(false, false)) {
                *_getLog() << LogIO::WARN
                    << "Q, and U beams are not the same, cannot do linear portion"
                    << LogIO::POST;
                doLin = false;
            }
        }
    }
    if (doCirc) {
        if (_stokesImage[I] && ! _checkIVBeams(false, false)) {
            *_getLog() << LogIO::WARN
                << "I and V beams are not the same, cannot do circular portion"
                << LogIO::POST;
            doCirc = false;
        }
    }
    if (! doLin && ! doCirc) {
        throw AipsError("Can do neither linear nor circular portions");
    }
}

void ImagePolTask::_setInfo(ImageInterface<float>& im, const StokesTypes stokes) const {
    ImageInfo info = _getImage()->imageInfo();
    if (info.hasMultipleBeams()) {
        info.setBeams(_stokesImage[stokes]->imageInfo().getBeamSet());
    }
    im.setImageInfo(info);
}

float ImagePolTask::_sigma(float clip) {
    *_getLog() << LogOrigin(CLASS_NAME, __func__, WHERE);
    float sigma2 = 0.0;
    if (_stokesImage[V]) {
        *_getLog() << LogIO::NORMAL << "Determined noise from V image to be ";
        sigma2 = _sigma(V, clip);
    }
    else if (
        _stokesImage[Q] && _stokesImage[U] && _checkQUBeams(false, false)
    ) {
        sigma2 = sigmaLinPolInt(clip);
    }
    else if (_stokesImage[Q]) {
        *_getLog() << LogIO::NORMAL << "Determined noise from Q image to be " << LogIO::POST;
        sigma2 = _sigma(Q, clip);
    }
    else if (_stokesImage[U]) {
         *_getLog() << LogIO::NORMAL << "Determined noise from U image to be " << LogIO::POST;
         sigma2 = _sigma(U, clip);
    }
    else if (_stokesImage[I]) {
        *_getLog() << LogIO::NORMAL << "Determined noise from I image to be " << LogIO::POST;
        sigma2 = _sigma(I, clip);
    }
    *_getLog() << sigma2 << LogIO::POST;
    return sigma2;
}

float ImagePolTask::_sigma (StokesTypes index, float clip) {
    auto clip2 = abs(clip);
    if (clip2==0.0) {
        clip2 = 10.0;
    }
    if (clip2 != _oldClip) {
        _stokesStats[index].reset();
    }
    if (! _stokesStats[index]) {
        // Find sigma for all points inside +/- clip-sigma of the mean
        // More joys of LEL
        const auto p = _stokesImage[index];
        LatticeExprNode n1 (*p);
        LatticeExprNode n2 (n1[abs(n1-mean(n1)) < clip2*stddev(n1)]);
        LatticeExpr<float> le(n2);
        _stokesStats[index].reset(new LatticeStatistics<float>(le, false, false));
    }
    Array<float> sigmaA;
    _stokesStats[index]->getConvertedStatistic(sigmaA, LatticeStatsBase::SIGMA);
    ThrowIf(
        sigmaA.empty(), "No good points in clipped determination of the noise "
        "for the Stokes " + _stokesName(index) + " image"
    );
    _oldClip = clip2;
    return sigmaA(IPosition(1,0));
}

std::string ImagePolTask::_stokesName (StokesTypes index) const {
    switch(index) {
    case I: return "I";
    case Q: return "Q";
    case U: return "U";
    case V: return "V";
    default:
        ThrowCc("Unsupported stokes index " + std::string(casacore::ValueToString(index)));
    }
}

}

