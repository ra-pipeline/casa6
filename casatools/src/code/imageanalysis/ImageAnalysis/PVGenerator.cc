#include <string>
#include <cstdint>
#include <sstream>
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

#include <imageanalysis/ImageAnalysis/PVGenerator.h>

#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/tables/Tables/PlainTable.h>

#include <imageanalysis/ImageAnalysis/ImageCollapser.h>
#include <imageanalysis/ImageAnalysis/ImageMetaData.h>
#include <imageanalysis/ImageAnalysis/ImagePadder.h>
#include <imageanalysis/ImageAnalysis/ImageRotator.h>
#include <imageanalysis/ImageAnalysis/SubImageFactory.h>

#include <iomanip>

using namespace casacore;
namespace casa {

const std::string PVGenerator::_class = "PVGenerator";

PVGenerator::PVGenerator(
    const SPCIIF image,
    const Record *const &regionRec,
    const std::string& chanInp, const std::string& stokes,
    const std::string& maskInp, const std::string& outname,
    const bool overwrite
) : ImageTask<float>(
        image, "", regionRec, "", chanInp, stokes,
        maskInp, outname, overwrite
    ), _start(), _end(), _width(1), _unit("arcsec") {
    _construct();
}

PVGenerator::~PVGenerator() {}

void PVGenerator::setEndpoints(
    const std::pair<double, double>& start,
    const std::pair<double, double>& end
) {
    *_getLog() << LogOrigin(_class, __func__, WHERE);
    double startx = start.first;
    double starty = start.second;
    double endx = end.first;
    double endy = end.second;
    ThrowIf(
        startx == endx && starty == endy,
        "Start and end pixels must be different."
    );
    ThrowIf(
        startx < 2 || endx < 2 || starty < 2 || endy < 2,
        "Line segment end point positions must be contained in the image and be "
        "farther than two pixels from image edges. The pixel positions for "
        "the specified line segment are at " + _pairToString(start) + " and "
        + _pairToString(end)
    );
    Vector<int> dirAxes = _getImage()->coordinates().directionAxesNumbers();
    int xShape = _getImage()->shape()[dirAxes[0]];
    int yShape = _getImage()->shape()[dirAxes[1]];
    ThrowIf(
        startx > xShape-3 || endx > xShape-3
        || starty > yShape-3 || endy > yShape-3,
        "Line segment end point positions must be contained in the image and must fall "
        "farther than two pixels from the image edges. The pixel positions for "
        "the specified line segment are at " + _pairToString(start) + " and "
        + _pairToString(end)
    );
    _start.reset(new vector<double>(2));
    _end.reset(new vector<double>(2));
    (*_start)[0] = startx;
    (*_start)[1] = starty;
    (*_end)[0] = endx;
    (*_end)[1] = endy;
}

std::string PVGenerator::_pairToString(const std::pair<double, double>& p) {
    std::ostringstream os;
    os << "[" << p.first << ", " << p.second << "]";
    return os.str();
}

void PVGenerator::setEndpoints(
    const std::pair<double, double>& center, double length,
    const Quantity& pa
) {
    ThrowIf(
        length <= 0,
        "Length must be positive"
    );
    setEndpoints(center, length*_increment(), pa);
}

void PVGenerator::setEndpoints(
    const std::pair<double, double>& center, const Quantity& length,
    const Quantity& pa
) {
    Vector<double> centerV(2);
    const CoordinateSystem csys = _getImage()->coordinates();
    if (csys.isDirectionAbscissaLongitude()) {
        centerV[0] = center.first;
        centerV[1] = center.second;
    }
    else {
        centerV[0] = center.second;
        centerV[1] = center.first;
    }
    setEndpoints(
        csys.directionCoordinate().toWorld(centerV),
        length, pa
    );
}

void PVGenerator::setEndpoints(
    const MDirection& center, const Quantity& length,
    const Quantity& pa
) {
    ThrowIf(
        ! pa.isConform("rad"),
        "Position angle must have angular units"
    );
    Quantity inc = _increment();
    ThrowIf(
        ! length.isConform(inc),
        "Units of length are not conformant with direction axes units"
    );
    MDirection start = center;
    start.shiftAngle(length/2, pa);
    MDirection end = center;
    end.shiftAngle(length/2, pa - Quantity(180, "deg"));
    setEndpoints(start, end);
}

void PVGenerator::setEndpoints(
    const MDirection& center, double length,
    const Quantity& pa
) {
    setEndpoints(center, length*_increment(), pa);
}

Quantity PVGenerator::_increment() const {
    const DirectionCoordinate dc = _getImage()->coordinates().directionCoordinate();
    Vector<std::string> units = dc.worldAxisUnits();
    ThrowIf(
        units[0] != units[1],
        "Cannot calculate the direction pixel increment because the"
        "axes have different units of " + units[0] + " and " + units[1]
    );
    return Quantity(fabs(dc.increment()[0]), units[0]);
}

void PVGenerator::setEndpoints(
    const MDirection& start, const MDirection& end
) {
    *_getLog() << LogOrigin(_class, __func__, WHERE);
    const DirectionCoordinate dc = _getImage()->coordinates().directionCoordinate();
    Vector<double> sPixel = dc.toPixel(start);
    Vector<double> ePixel = dc.toPixel(end);
    *_getLog() << LogIO::NORMAL << "Setting pixel end points "
        << sPixel << ", " << ePixel << LogIO::POST;
    setEndpoints(
        std::make_pair(sPixel[0], sPixel[1]),
        std::make_pair(ePixel[0], ePixel[1])
    );
}

void PVGenerator::setWidth(unsigned int width) {
    ThrowIf(
        width % 2 == 0,
        "Width must be odd."
    );
    _width = width;
}

void PVGenerator::setWidth(const Quantity& q) {
    *_getLog() << LogOrigin(_class, __func__, WHERE);
    const DirectionCoordinate dc = _getImage()->coordinates().directionCoordinate();
    Quantity inc(fabs(dc.increment()[0]), dc.worldAxisUnits()[0]);
    ThrowIf(
        ! q.isConform(inc),
        "Nonconformant units specified for quantity"
    );
    double nPixels = (q/inc).getValue("");
    if (nPixels < 1) {
        nPixels = 1;
        *_getLog() << LogIO::NORMAL << "Using a width of 1 pixel or "
            << inc.getValue(q.getUnit()) << q.getUnit() << LogIO::POST;
    }
    else if (near(fmod(nPixels, 2), 1.0)) {
        nPixels = floor(nPixels + 0.5);
    }
    else {
        nPixels = ceil(nPixels);
        if (near(fmod(nPixels, 2), 0.0)) {
            nPixels += 1;
        }
        Quantity qq = nPixels*inc;
        *_getLog() << LogIO::NORMAL << "Rounding width up to next odd number of pixels ("
            << nPixels << "), or " << qq.getValue(q.getUnit()) << q.getUnit() << LogIO::POST;
    }
    setWidth((unsigned int)nPixels);
}

SPIIF PVGenerator::generate() const {
    *_getLog() << LogOrigin(_class, __func__, WHERE);
    ThrowIf(
        _start.get() == 0 || _end.get() == 0,
        "Start and/or end points have not been set"
    );
    SPIIF subImage(
        SubImageFactory<float>::createImage(
            *_getImage(), "", *_getRegion(),
            _getMask(), false, false, false, _getStretch()
         )
    );
    *_getLog() << LogOrigin(_class, __func__, WHERE);
    auto subCoords = subImage->coordinates();
    auto dirAxes = subCoords.directionAxesNumbers();
    int xAxis = dirAxes[0];
    int yAxis = dirAxes[1];
    auto subShape = subImage->shape();
    auto origShape = _getImage()->shape();
    ThrowIf(
        subShape[xAxis] != origShape[xAxis]
        || subShape[yAxis] != origShape[yAxis],
        "You are not permitted to make a region selection "
        "in the direction coordinate"
    );
    _checkWidth(subShape[xAxis], subShape[yAxis]);
    *_getLog() << LogOrigin(_class, __func__, WHERE);
    // get the PA of the end points
    auto start = *_start;
    auto end = *_end;
    double paInRad = start[1] == end[1] ?
        start[0] < end[0]
            ? 0 : M_PI
        : atan2(
            end[0] - start[0], end[1] - start[1]
        ) - M_PI_2;
    double halfwidth = (_width - 1)/2;
    if (_width > 1) {
        // check already done when setting the points if _width == 1
        _checkWidthSanity(paInRad, halfwidth, start, end, subImage, xAxis, yAxis);
    }
    SPCIIF rotated = subImage;
    auto paInDeg = paInRad*180/M_PI;
    auto mustRotate = abs(fmod(paInDeg, 360)) > 0.001;
    if (mustRotate) {
        _moveRefPixel(subImage, subCoords, start, end, paInDeg, xAxis, yAxis);
        rotated = _doRotate(
            subImage, start, end, 
            xAxis, yAxis, halfwidth, paInRad
        );
    }
    else {
        *_getLog() << LogIO::NORMAL
            << "Rotation angle (very nearly) 0 degrees, no rotation required"
            << LogIO::POST;
    }
    // done with this pointer
    subImage.reset();
    Vector<double> origStartPixel(subShape.size(), 0);
    origStartPixel[xAxis] = start[0];
    origStartPixel[yAxis] = start[1];
    Vector<double> origEndPixel(subShape.size(), 0);
    origEndPixel[xAxis] = end[0];
    origEndPixel[yAxis] = end[1];
    auto startWorld = subCoords.toWorld(origStartPixel);
    auto endWorld = subCoords.toWorld(origEndPixel);
    const auto& rotCoords = rotated->coordinates();
    auto rotPixStart = rotCoords.toPixel(startWorld);
    auto rotPixEnd = rotCoords.toPixel(endWorld);
    if (mustRotate) {
        double xdiff = fabs(end[0] - start[0]);
        double ydiff = fabs(end[1] - start[1]);
        _checkRotatedImageSanity(
            rotated, rotPixStart, rotPixEnd,
            xAxis, yAxis, xdiff, ydiff
        );
    }
    int collapsedAxis;
    auto collapsed = _doCollapse(
        collapsedAxis, rotated, xAxis, yAxis, rotPixStart, rotPixEnd, halfwidth
    );
    return _dropDegen(collapsed, collapsedAxis);
}

SPIIF PVGenerator::_doCollapse(
    int& collapsedAxis, SPCIIF rotated, int xAxis, int yAxis, const Vector<double>& rotPixStart,
    const Vector<double>& rotPixEnd, double halfwidth
) const {
    IPosition blc(rotated->ndim(), 0);
    auto trc = rotated->shape() - 1;
    blc[xAxis] = (int)(rotPixStart[xAxis] + 0.5);
    blc[yAxis] = (int)(rotPixStart[yAxis] + 0.5 - halfwidth);
    trc[xAxis] = (int)(rotPixEnd[xAxis] + 0.5);
    trc[yAxis] = (int)(rotPixEnd[yAxis] + 0.5 + halfwidth);
    auto lcbox = (Record)LCBox(blc, trc, rotated->shape()).toRecord("");
    IPosition axes(1, yAxis);
    ImageCollapser<float> collapser(
        "mean", rotated, &lcbox, "", axes, false, "", false
    );
    SPIIF collapsed = collapser.collapse();
    auto newRefPix = rotated->coordinates().referencePixel();
    newRefPix[xAxis] = rotPixStart[xAxis] - blc[xAxis];
    newRefPix[yAxis] = rotPixStart[yAxis] - blc[yAxis];
    auto collCoords = collapsed->coordinates();

    // to determine the pixel increment of the angular offset axis, get the
    // distance between the end points
    ImageMetaData<float> md(collapsed);
    Vector<int> dirShape = md.directionShape();
    AlwaysAssert(dirShape[1] == 1, AipsError);
    const auto& dc = collCoords.directionCoordinate();
    collapsedAxis = collCoords.directionAxesNumbers()[1];
    Vector<double> pixStart(2, 0);
    auto collapsedStart = dc.toWorld(pixStart);
    Vector<double> pixEnd(2, 0);
    pixEnd[0] = dirShape[0];
    auto collapsedEnd = dc.toWorld(pixEnd);
    auto separation = collapsedEnd.separation(
        collapsedStart, dc.worldAxisUnits()[0]
    );
    // The new coordinate must have the same number of axes as the coordinate
    // it replaces, so 2 for the linear coordinate, we will remove the degenerate
    // axis later
    Vector<std::string> axisName(2, "Offset");
    Vector<std::string> axisUnit(2, _unit);
    Vector<double> crval(2, 0);
    Vector<double> cdelt(2, separation.getValue(axisUnit[0])/dirShape[0]);
    Matrix<double> xform(2, 2, 1);
    xform(0, 1) = 0;
    xform(1, 0) = 0;
    Vector<double> crpix(2, (dirShape[0] - 1)/2);
    LinearCoordinate lc(
        axisName, axisUnit, crval,
        cdelt, xform, crpix
    );
    collCoords.replaceCoordinate(
        lc, collCoords.directionCoordinateNumber()
    );
    TableRecord misc = collapsed->miscInfo();
    collapsed->coordinates().save(misc, "secondary_coordinates");
    collapsed->setMiscInfo(misc);
    collapsed->setCoordinateInfo(collCoords);
    return collapsed;
}

SPIIF PVGenerator::_dropDegen(SPIIF collapsed, int collapsedAxis) const {
    IPosition keep, axisPath;
    unsigned int j = 0;
    for (unsigned int i=0; i<collapsed->ndim(); ++i) {
        if ((int)i != collapsedAxis) {
            axisPath.append(IPosition(1, j));
            j++;
            if (collapsed->shape()[i] == 1) {
                keep.append(IPosition(1, i));
            }
        }
    }
    // now remove the degenerate linear axis
    std::shared_ptr<const SubImage<float> > cDropped (SubImageFactory<float>::createSubImageRO(
        *collapsed, Record(), "", 0, AxesSpecifier(keep, axisPath), false, true
    ));
    std::unique_ptr<ArrayLattice<bool> > newMask;
    if (dynamic_cast<TempImage<float> *>(collapsed.get())->hasPixelMask()) {
        // because the mask doesn't lose its degenerate axis when subimaging.
        Array<bool> newArray = collapsed->pixelMask().get().reform(cDropped->shape());
        newMask.reset(new ArrayLattice<bool>(cDropped->shape()));
        newMask->put(newArray);
    }
    return _prepareOutputImage(*cDropped, 0, newMask.get());
}

SPCIIF PVGenerator::_doRotate(
    SPIIF subImage, const vector<double>& start, const vector<double>& end,
    int xAxis, int yAxis, double halfwidth, double paInRad
) const {
    Vector<double> worldStart, worldEnd;
    const auto& dc1 = subImage->coordinates().directionCoordinate();
    ThrowIf(
        ! dc1.toWorld(worldStart, Vector<double>(start)),
        "dc1.toWorld() of start pixel coordinate failed"
    );
    ThrowIf(
        ! dc1.toWorld(worldEnd, Vector<double>(end)),
        "dc1.toWorld() of end coordinate failed"
    );
    std::unique_ptr<DirectionCoordinate> rotCoord(
        dynamic_cast<DirectionCoordinate *>(
            dc1.rotate(Quantity(paInRad, "rad"))
        )
    );
    Vector<double> startPixRot, endPixRot;
    ThrowIf(
        ! rotCoord->toPixel(startPixRot, worldStart),
        "Error converting start world coordinate to pixel coordinate"
    );
    ThrowIf(
        ! rotCoord->toPixel(endPixRot, worldEnd),
        "Error converting end world coordinate to pixel coordinate"
    );
    AlwaysAssert(abs(startPixRot[1] - endPixRot[1]) < 1e-6, AipsError);
    double xdiff = fabs(end[0] - start[0]);
    double ydiff = fabs(end[1] - start[1]);
    AlwaysAssert(
        abs(
            (endPixRot[0] - startPixRot[0])
            - sqrt(xdiff*xdiff + ydiff*ydiff)
        ) < 1e-6, AipsError
    );
    double padNumber = max(0.0, 1 - startPixRot[0]);
    padNumber = max(padNumber, -(startPixRot[1] - halfwidth - 1));
    auto imageToRotate = subImage;
    int nPixels = 0;
    if (padNumber > 0) {
        nPixels = (int)padNumber + 1;
        *_getLog() << LogIO::NORMAL
            << "Some pixels will fall outside the rotated image, so "
            << "padding before rotating with " << nPixels << " pixels."
            << LogIO::POST;
        ImagePadder padder(subImage);
        padder.setPaddingPixels(nPixels);
        auto padded = padder.pad(true);
        imageToRotate = padded;
    }
    IPosition blc(subImage->ndim(), 0);
    auto subShape = subImage->shape();
    auto trc = subShape - 1;
    // ensure we have enough real estate after the rotation
    blc[xAxis] = (int)min(min(start[0], end[0]) - 1 - halfwidth, 0.0);
    blc[yAxis] = (int)min(min(start[1], end[1]) - 1 - halfwidth, 0.0);
    trc[xAxis] = (int)max(
        max(start[0], end[0]) + 1 + halfwidth,
        blc[xAxis] + (double)subShape[xAxis] - 1
    ) + nPixels;
    trc[yAxis] = (int)max(
        max(start[1], end[1]) + 1 + halfwidth,
        (double)subShape[yAxis] - 1
    ) + nPixels;
    Record lcbox = LCBox(blc, trc, imageToRotate->shape()).toRecord("");
    SPIIF rotated;
    if (paInRad == 0) {
        *_getLog() << LogIO::NORMAL << "Slice is along x-axis, no rotation necessary.";
        return SubImageFactory<float>::createSubImageRW(
            *imageToRotate, lcbox, "", 0, AxesSpecifier(), true
        );
    }
    else {
        auto outShape = subShape;
        outShape[xAxis] = (int)(endPixRot[0] + nPixels + 6);
        outShape[yAxis] = (int)(startPixRot[1] + halfwidth) + nPixels + 6;
        ImageRotator<float> rotator(imageToRotate, &lcbox, "", "", false);
        rotator.setAngle(Quantity(paInRad, "rad"));
        rotator.setShape(outShape);
        return rotator.rotate();
    }
}

void PVGenerator::_checkRotatedImageSanity(
    SPCIIF rotated, const Vector<double>& rotPixStart, const Vector<double>& rotPixEnd,
    int xAxis, int yAxis, double xdiff, double ydiff
) const {
    // sanity checks, can be removed when this is well tested and used without issue
    // The rotated start and end pixels should lie in the image
    auto rotShape = rotated->shape();
    for (unsigned int i=0; i<2 ;i++) {
        std::int64_t shape = i == 0 ? rotShape[xAxis] : rotShape[yAxis];
        AlwaysAssert(
            rotPixStart[i] > 0 && rotPixEnd[i] > 0
            && rotPixStart[i] < shape - 1 && rotPixEnd[i] < shape - 1,
            AipsError
        );
    }

    // We've rotated to make the slice coincident with the x axis, therefore, the y axis
    // values of the endpoints should be equal
    AlwaysAssert(abs(rotPixStart[yAxis] - rotPixEnd[yAxis]) < 1e-6, AipsError);
    // the difference in the x axis coordinate of rotated endpoints should simply be
    // the distance between those points before rotation
    AlwaysAssert(
        abs(
            (rotPixEnd[xAxis] - rotPixStart[xAxis])
            - sqrt(xdiff*xdiff + ydiff*ydiff)
        ) < 1e-6, AipsError
    );
    // CAS-6043, because it's possible for the above conditions to be true but the y values to still be
    // just a little different and on either side of the 0.5 pixel mark
    //rotPixEnd[yAxis] = rotPixStart[yAxis];
    // We have rotated so the position of the starting pixel x is smaller than
    // the ending pixel x.
    AlwaysAssert(rotPixStart[xAxis] < rotPixEnd[xAxis], AipsError);
}

void PVGenerator::_moveRefPixel(
    SPIIF subImage, CoordinateSystem& subCoords, const std::vector<double>& start,
    const std::vector<double>& end, double paInDeg, int xAxis, int yAxis
) const {
    // rotation occurs about the reference pixel, so move the reference pixel to be
    // on the segment, near the midpoint so that the y value is an integer.
    std::vector<double> midpoint(end.size());
    // THESE CAN EASILLY BE CHANGED TO ONE PASS WITH C++11 AND LAMBDA FUNCTIONS
    std::transform( end.begin( ), end.end( ), start.begin( ), midpoint.begin( ), std::plus<double>( ) );
    std::transform( midpoint.begin( ), midpoint.end( ), midpoint.begin( ), std::bind(std::divides<double>(), std::placeholders::_1, 2.0) );
    Vector<double> newRefPix = subCoords.referencePixel();
    auto useExactMidPoint = true;
    if (abs(end[1] - end[0]) > 1) {
        double targety = int(midpoint[1]);
        double targetx = (near(targety, midpoint[1], 1e-8))
            ? midpoint[0]
            : (
                start[0]*(end[1] - targety) + end[0]*(targety - start[1])
            )/(end[1] - start[1]);
        newRefPix[xAxis] = targetx;
        newRefPix[yAxis] = targety;
        useExactMidPoint = targetx < min(start[0], start[1]) || targetx > max(start[0], start[1]);
    }
    if (useExactMidPoint) {
        // no or small rotation required, rotate around exact midpoint of segment
        newRefPix[xAxis] = midpoint[0];
        newRefPix[yAxis] = midpoint[1];
    }
    Vector<double> newRefVal;
    ThrowIf(
        ! subCoords.toWorld(newRefVal, newRefPix),
        "Failed to find world coordinate value at midpoint of segment"
    );
    ThrowIf(
        ! subCoords.setReferencePixel(newRefPix),
        "Failed to set reference pixel"
    );
    ThrowIf(
        ! subCoords.setReferenceValue(newRefVal),
        "Failed to set reference value"
    );
    ThrowIf(
        ! subImage->setCoordinateInfo(subCoords),
        "Failed to set coordinate system"
    );
    // rotate the image through this angle, in the opposite direction.
    *_getLog() << LogIO::NORMAL << "Rotating image by " << paInDeg
        << " degrees about direction coordinate pixel (" << newRefPix[xAxis] << ", "
        << newRefPix[yAxis] << ") to align specified slice with the x axis" << LogIO::POST;
}

void PVGenerator::_checkWidthSanity(
    double paInRad, double halfwidth, const vector<double>& start,
    const vector<double>& end, SPCIIF subImage, int xAxis, int yAxis
) const {
    double angle1 = paInRad + M_PI/2;
    double halfx = halfwidth*cos(angle1);
    double halfy = halfwidth*sin(angle1);
    Vector<double> xs(4);
    xs[0] = start[0] - halfx;
    xs[1] = start[0] + halfx;
    xs[2] = end[0] - halfx;
    xs[3] = end[0] + halfx;
    Vector<double> ys(4);
    ys[0] = start[1] - halfy;
    ys[1] = start[1] + halfy;
    ys[2] = end[1] - halfy;
    ys[3] = end[1] + halfy;
    ThrowIf(
        min(xs) < 2 || max(xs) > subImage->shape()[xAxis] - 3
        || min(ys) < 2 || max(ys) > subImage->shape()[yAxis] - 3,
        "Error: specified end points and half width are such "
        "that chosen directional region falls outside or within "
        "two pixels of the edge of the image."
    );
}

void PVGenerator::setOffsetUnit(const std::string& s) {
    Quantity q(1, s);
    ThrowIf(
        ! q.isConform("rad"),
        s + " is not a unit of angular measure"
    );
    _unit = s;
}

std::string PVGenerator::getClass() const {
    return _class;
}

void PVGenerator::_checkWidth(const std::int64_t xShape, const std::int64_t yShape) const {
    *_getLog() << LogOrigin(_class, __func__, WHERE);
    if (_width == 1) {
        return;
    }
    vector<double> start = *_start;
    vector<double> end = *_end;

    double angle = (start[0] == end[0])
        ? 0 : atan2((end[1] - start[1]),(end[0] - start[0])) + M_PI_2;
    double halfwidth = (_width - 1)/2;

    double delX = halfwidth * cos(angle);
    double delY = halfwidth * sin(angle);
    if (
        start[0] - delX < 0 || start[0] + delX > xShape
        || start[1] - delY < 0 || start[1] + delY > yShape
        || end[0] - delX < 0 || end[0] + delX > xShape
        || end[1] - delY < 0 || end[1] + delY > yShape
    ) {
        *_getLog() << LogIO::WARN << "The half width chosen is too large "
            << "to include all pixels along the chosen slice. The half "
            << "width extends beyond the image edge(s) at some location(s)."
            << LogIO::POST;
    }
}

}


