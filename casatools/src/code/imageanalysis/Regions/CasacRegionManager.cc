#include <string>
#include <sstream>
//# RegionManager.cc: framework independent class that provides 
//# functionality to tool of same name
//# Copyright (C) 2007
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

#include <imageanalysis/Regions/CasacRegionManager.h>

#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/OS/File.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/casa/Utilities/Regex.h>

#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/images/Regions/WCBox.h>
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/tables/Tables/TableRecord.h>

#include <imageanalysis/Annotations/AnnRegion.h>
#include <imageanalysis/Annotations/RegionTextList.h>
#include <imageanalysis/IO/ParameterParser.h>
#include <imageanalysis/ImageAnalysis/ImageMetaData.h>
#include <imageanalysis/ImageAnalysis/SubImageFactory.h>

#include <casacore/lattices/LRegions/LCSlicer.h>

#include <casacore/casa/namespace.h>
#include <algorithm>
#include <cstddef>
#include <memory>

using namespace casacore;
namespace casa { //# name space casa begins

const std::string CasacRegionManager::ALL = "ALL";

CasacRegionManager::CasacRegionManager() : RegionManager() {}

CasacRegionManager::CasacRegionManager(
    const CoordinateSystem& csys
) : RegionManager(csys) {}

CasacRegionManager::~CasacRegionManager() {}

vector<unsigned int> CasacRegionManager::_setPolarizationRanges(
    std::string& specification, const std::string& firstStokes, const unsigned int nStokes,
    const StokesControl stokesControl
) const {
    LogOrigin origin("CasacRegionManager", __func__);
    //const LogIO *myLog = _getLog();
    *_getLog() << origin;

    vector<unsigned int> ranges(0);
    CoordinateSystem csys = getcoordsys();
    if (! csys.hasPolarizationCoordinate()) {
        return ranges;
    }
    casacore::TrimInPlace(specification);
    casacore::LTrimInPlace(specification, '[');
    casacore::RTrimInPlace(specification, ']');

    casacore::ToUpperCaseInPlace(specification);
    if (specification == ALL) {
        ranges.push_back(0);
        ranges.push_back(nStokes - 1);
        return ranges;
    }
    if (specification.empty()) {
        // ranges.resize(2);
        // ranges[0] = 0;
        ranges.push_back(0);
        switch (stokesControl) {
        case USE_FIRST_STOKES:
            ranges.push_back(0);
            specification = firstStokes;
            break;
        case USE_ALL_STOKES:
            ranges.push_back(nStokes - 1);
            specification = ALL;
            break;
        default:
            // bug if we get here
            ThrowCc("Logic error, unhandled stokes control");
            break;
        };
        return ranges;
    }
    // First split on commas and semi-colons.
    // in the past for polarization specification.

    Vector<std::string> parts = stringToVector(specification, std::regex("[,;]"));
    Vector<std::string> polNames = Stokes::allNames(false);
    unsigned int nNames = polNames.size();
    Vector<unsigned int> nameLengths(nNames);
    for (unsigned int i=0; i<nNames; i++) {
        nameLengths[i] = polNames[i].length();
    }
    unsigned int *lengthData = nameLengths.data();

    Vector<unsigned int> idx(nNames);
    Sort sorter;
    sorter.sortKey(lengthData, TpUInt, 0, Sort::Descending);
    sorter.sort(idx, nNames);

    Vector<std::string> sortedNames(nNames);
    for (unsigned int i=0; i<nNames; i++) {
        sortedNames[i] = polNames[idx[i]];
        casacore::ToUpperCaseInPlace(sortedNames[i]);
    }
    for (unsigned int i=0; i<parts.size(); i++) {
        std::string part = parts[i];
        casacore::TrimInPlace(part);
        Vector<std::string>::iterator iter = sortedNames.begin();
        while (iter != sortedNames.end() && ! part.empty()) {
            if (part.starts_with(*iter)) {
                int stokesPix = csys.stokesPixelNumber(*iter);
                if (stokesPix >= int(nStokes)) {
                    *_getLog() << "Polarization " << *iter << " specified in "
                        << parts[i] << " does not exist in the specified "
                        << "coordinate system for the specified number of "
                        << "polarization parameters" << LogIO::EXCEPTION;
                }
                ranges.push_back(stokesPix);
                ranges.push_back(stokesPix);
                // consume the string
                part = part.substr(iter->length());
                if (! part.empty()) {
                    // reset the iterator to start over at the beginning of the list for
                    // the next specified polarization
                    iter = sortedNames.begin();
                }
            }
            else {
                iter++;
            }
        }
        if (! part.empty()) {
            *_getLog() << "(Sub)String " << part << " in stokes specification part " << parts[i]
                << " does not match a known polarization." << LogIO::EXCEPTION;
        }
    }
    unsigned int nSel;
    return ParameterParser::consolidateAndOrderRanges(nSel, ranges);
}

bool CasacRegionManager::_supports2DBox(bool except) const {
    bool ok = true;
    const CoordinateSystem& csys = getcoordsys();
    Vector<int> axes;
    if (csys.hasDirectionCoordinate()) {
        axes = csys.directionAxesNumbers();
    }
    else if (csys.hasLinearCoordinate()) {
        axes = csys.linearAxesNumbers();
    }
    else {
        ok = false;
    }
    if (ok) {
        unsigned int nGood = 0;
        for (unsigned int i=0; i<axes.size(); i++) {
            if (axes[i] >= 0) {
                nGood++;
            }
        }
        if (nGood != 2) {
            ok = false;
        }
    }
    if (except && ! ok) {
        *_getLog() << LogOrigin("CasacRegionManager", __func__)
            << "This image does not have a 2-D direction or linear coordinate";
    }
    return ok;
}

vector<double> CasacRegionManager::_setBoxCorners(const std::string& box) const {
    if (! box.empty()) {
        _supports2DBox(true);
    }
    Vector<std::string> boxParts = stringToVector(box);
    AlwaysAssert(boxParts.size() % 4 == 0, AipsError);
    vector<double> corners(boxParts.size());
    for(unsigned int i=0; i<boxParts.size()/4; i++) {
        unsigned int index = 4*i;
        for (unsigned int j=0; j<4; j++) {
            casacore::TrimInPlace(boxParts[index + j]);
            if (! casacore::RegexMatches(boxParts[index + j], RXdouble)) {
                *_getLog() << "Box spec contains non numeric characters and so is invalid"
                        << LogIO::EXCEPTION;
            }
            corners[index + j] = casacore::StringToDouble(boxParts[index + j]);
        }
    }
    return corners;
}

Record CasacRegionManager::fromBCS(
    std::string& diagnostics, unsigned int& nSelectedChannels, std::string& stokes,
    const Record  * const &regionPtr, const std::string& regionName,
    const std::string& chans, const StokesControl stokesControl,
    const std::string& box, const IPosition& imShape, const std::string& imageName,
    bool verbose
) {
    LogOrigin origin("CasacRegionManager", __func__);
    Record regionRecord;
    if (! box.empty()) {
        ThrowIf(
            regionPtr != nullptr,
            "box and regionPtr cannot be simultaneously specified"
        );
        ThrowIf(
            casacore::SubStringCount(box, ",") % 4 != 3,
             "box not specified correctly"
        );
        if (regionName.empty()) {
            regionRecord = fromBCS(
                diagnostics, nSelectedChannels, stokes,
                chans, stokesControl, box, imShape
            ).toRecord("");
            if (verbose) {
                *_getLog() << origin;
                *_getLog() << LogIO::NORMAL << "Using specified box(es) "
                    << box << LogIO::POST;
            }
        }
        else {
            auto corners = stringToVector(box, ',');
            auto iter = corners.begin();
            auto end = corners.end();
            std::string crtfBoxString = "box[[";
            auto count = 0;
            for (; iter != end; ++iter, ++count) {
                casacore::TrimInPlace((*iter));
                if (count > 0 && count % 4 == 0) {
                    crtfBoxString += "\nbox[[";
                }
                crtfBoxString += *iter + "pix";
                if (count % 2 == 0) {
                    crtfBoxString += ",";
                }
                else {
                    // close pixel pair
                    crtfBoxString += "]";
                    if (count - 1 % 4 == 0) {
                        // first pixel pair done, start second pixel pair
                        crtfBoxString += ",[";
                    }
                    else {
                        // second pixel pair done, close box
                        crtfBoxString += "]";
                    }
                }
            }
            _setRegion(
                regionRecord, diagnostics, regionName, imShape,
                imageName, crtfBoxString, chans, stokes, verbose
            );
        }
    }
    else if (regionPtr) {
        ThrowIf(
            ! (regionName.empty() && chans.empty() && stokes.empty()),
            "regionPtr and regionName, chans, and/or stokes cannot "
            "be simultaneously specified"
        );
        _setRegion(regionRecord, diagnostics, regionPtr);
        stokes = _stokesFromRecord(regionRecord, stokesControl, imShape);
    }
    else if (! regionName.empty()) {
        _setRegion(
            regionRecord, diagnostics, regionName,
            imShape, imageName, "", chans, stokes, verbose
        );
        if (verbose) {
            *_getLog() << origin;
            *_getLog() << LogIO::NORMAL << diagnostics << LogIO::POST;
        }
        stokes = _stokesFromRecord(regionRecord, stokesControl, imShape);
    }
    else {
        vector<unsigned int> chanEndPts, polEndPts;
        regionRecord = fromBCS(
            diagnostics, nSelectedChannels, stokes,
            chans, stokesControl, box, imShape
        ).toRecord("");
        if (verbose) {
            *_getLog() << origin;
            *_getLog() << LogIO::NORMAL << "No directional region specified. Using full positional plane."
                << LogIO::POST;
        }
        const CoordinateSystem& csys = getcoordsys();
        if (csys.hasSpectralAxis()) {
            if (verbose) {
                if (chans.empty()) {
                    *_getLog() << LogIO::NORMAL << "Using all spectral channels."
                        << LogIO::POST;
                }
                else {
                    *_getLog() << LogIO::NORMAL << "Using channel range(s) "
                        << _pairsToString(chanEndPts) << LogIO::POST;
                }
            }
        }
        if (csys.hasPolarizationCoordinate() && verbose) {
            if (stokes.empty()) {
                switch (stokesControl) {
                case USE_ALL_STOKES:
                    *_getLog() << LogIO::NORMAL << "Using all polarizations " << LogIO::POST;
                    break;
                case USE_FIRST_STOKES:
                    *_getLog() << LogIO::NORMAL << "polarization "
                        << csys.stokesAtPixel(0) << LogIO::POST;
                    break;
                default:
                    break;
                }
            }
            else {
                *_getLog() << LogIO::NORMAL << "Using polarizations " << stokes << LogIO::POST;
            }
        }
    }
    return regionRecord;
}

Record CasacRegionManager::regionFromString(
    const CoordinateSystem& csys, const std::string& regionStr,
    const std::string& imageName, const IPosition& imShape,
    bool verbose
) {
    CasacRegionManager mgr(csys);
    Record reg;
    std::string diag;
    mgr._setRegion(
        reg, diag, regionStr, imShape, imageName, "", "", "", verbose
    );
    return reg;
}

void CasacRegionManager::_setRegion(
    Record& regionRecord, std::string& diagnostics,
    const Record* regionPtr
)  {
    // region record pointer provided
    regionRecord = *(regionPtr);
    // set stokes from the region record
    diagnostics = "used provided region record";
}

void CasacRegionManager::_setRegion(
    Record& regionRecord, std::string& diagnostics,
    const std::string& regionName, const IPosition& imShape,
    const std::string& imageName,
    const std::string& prependBox,
    const std::string& globalOverrideChans,
    const std::string& globalStokesOverride,
    bool verbose
) {
    if (regionName.empty() && imageName.empty()) {
        regionRecord = Record();
        diagnostics = "No region string";
        return;
    }
    // region name provided
    const static Regex image("(.+):(.+)");
// OSX no longer seems to like this one
//    const static Regex regionText(
//        "^[[:space:]]*[[:alpha:]]+[[:space:]]*\\[(.*)+,(.*)+\\]"
//    );
    const static Regex regionText(
        "^[[:space:]]*[[:alpha:]]+[[:space:]]*\\["
    );
    File myFile(regionName);
    const CoordinateSystem csys = getcoordsys();
    if (myFile.exists()) {
        ThrowIf(
            ! myFile.isReadable(),
            "File " + regionName + " exists but is not readable."
        );
        std::unique_ptr<Record> rec;
        try {
            rec.reset(readImageFile(regionName, ""));
        }
        catch(const AipsError& x) {
        }
        if (rec) {
            ThrowIf(
                ! globalOverrideChans.empty() || ! globalStokesOverride.empty()
                || ! prependBox.empty(),
                "a binary region file and any of box, chans and/or stokes cannot "
                "be specified simultaneously"
            );
            regionRecord = *rec;
            diagnostics = "Region read from binary region file " + regionName;
            return;
        }
        try {
            // CRTF file attempt
            RegionTextList annList(
                regionName, csys, imShape, prependBox,
                globalOverrideChans, globalStokesOverride
            );
            regionRecord = annList.regionAsRecord();
            diagnostics = "Region read from CRTF file " + regionName;
        }
        catch (const AipsError& x) {
            ThrowCc(
                regionName + " is neither a valid binary region file, "
                "nor a valid region text file."
            );
        }
    }
    else if ((casacore::RegexIndex(regionName, regionText) != std::string::npos)) {
        // region spec is raw CASA region plaintext
        try {
            RegionTextList annList(
                csys, regionName, imShape, prependBox, globalOverrideChans,
                globalStokesOverride, verbose
            );
            regionRecord = annList.regionAsRecord();
            diagnostics = "Region read from text string " + regionName;
        }
        catch (const AipsError& x) {
            ThrowCc(x.getMesg());
        }
    }
    else if (casacore::RegexMatches(regionName, image) || ! imageName.empty()) {
        ImageRegion imRegion;
        std::string imagename, region;
        if (casacore::RegexMatches(regionName, image)) {
            std::string res[2];
            casacore::split(regionName, res, 2, ":");
            imagename = res[0];
            region = res[1];
        }
        else {
            // imageName is not empty if we get here
            imagename = imageName;
            region = regionName;
        }
        try {
            Record *myRec = tableToRecord(imagename, region);
            ThrowIf(
                ! globalOverrideChans.empty() || ! globalStokesOverride.empty()
                || ! prependBox.empty(),
                "a region-in-image and any of box, chans and/or stokes cannot "
                "be specified simultaneously"
            );
            if (Table::isReadable(imagename)) {
                ThrowIf(
                    myRec == 0,
                    "Region " + region + " not found in image "
                    + imagename
                );
                regionRecord = *myRec;
                diagnostics = "Used region " + region + " from image "
                    + imagename + " table description";
            }
            else {
                *_getLog() << "Cannot read image " << imagename
                        << " to get region " << region << LogIO::EXCEPTION;
            }
        }
        catch (const AipsError&) {
            ThrowCc(
                "Unable to open region file or region table description "
                + region + " in image " + imagename
            );
        }
    }
    else {
        std::ostringstream oss;
        oss << "Unable to open region file or region table description "
            << regionName << "." << endl
            << "If it is supposed to be a text string its format is incorrect";
        ThrowCc(oss.str());
    }
}

ImageRegion CasacRegionManager::fromBCS(
    std::string& diagnostics, unsigned int& nSelectedChannels, std::string& stokes,
    const std::string& chans,
    const StokesControl stokesControl, const std::string& box,
    const IPosition& imShape
) const {
    const CoordinateSystem& csys = getcoordsys();
    vector<unsigned int> chanEndPts = setSpectralRanges(
        chans, nSelectedChannels, imShape
    );
    int polAxisNumber = csys.polarizationAxisNumber();
    unsigned int nTotalPolarizations = polAxisNumber >= 0 ? imShape[polAxisNumber] : 0;
    std::string firstStokes = polAxisNumber >= 0 ? csys.stokesAtPixel(0) : "";
    vector<unsigned int> polEndPts = _setPolarizationRanges(
        stokes, firstStokes,
        nTotalPolarizations, stokesControl
    );
    vector<double> boxCorners;
    if (box.empty()) {
        if (_supports2DBox(false)) {
            if (
                csys.hasDirectionCoordinate()
                || csys.hasLinearCoordinate()
            ) {
                Vector<int> dirAxesNumbers;
                if (csys.hasDirectionCoordinate()) {
                    dirAxesNumbers = csys.directionAxesNumbers();
                }
                else {
                    dirAxesNumbers = csys.linearAxesNumbers();
                }
                Vector<int> dirShape(2);
                dirShape[0] = imShape[dirAxesNumbers[0]];
                dirShape[1] = imShape[dirAxesNumbers[1]];
                boxCorners.resize(4);
                boxCorners[0] = 0;
                boxCorners[1] = 0;
                boxCorners[2] = dirShape[0] - 1;
                boxCorners[3] = dirShape[1] - 1;
            }
        }
    }
    else {
        boxCorners = _setBoxCorners(box);
    }
    return _fromBCS(
        diagnostics, boxCorners,
        chanEndPts, polEndPts, imShape
    );
}

ImageRegion CasacRegionManager::_fromBCS(
        std::string& diagnostics, const vector<double>& boxCorners,
        const vector<unsigned int>& chanEndPts, const vector<unsigned int>& polEndPts,
        const IPosition imShape
) const {
    LogOrigin origin("CasacRegionManager", __func__);
    *_getLog() << origin;
    Vector<double> blc(imShape.nelements(), 0);
    Vector<double> trc(imShape.nelements(), 0);
    const CoordinateSystem csys = getcoordsys();
    Vector<int> directionAxisNumbers = csys.directionAxesNumbers();
    vector<int> linearAxisNumbers = csys.linearAxesNumbers().tovector();
    // Stupidly, sometimes the values returned by linearAxesNumbers can be less than 0
    // This needs to be fixed in the implementation of that method
    vector<int>::iterator iter = linearAxisNumbers.begin();
    vector<int>::iterator end = linearAxisNumbers.end();
    while(iter != end) {
        if (*iter < 0) {
            iter = linearAxisNumbers.erase(iter);
        }
        ++iter;
    }
    int spectralAxisNumber = csys.spectralAxisNumber();
    int polarizationAxisNumber = csys.polarizationAxisNumber();

    Vector<double> xCorners(boxCorners.size()/2);
    Vector<double> yCorners(xCorners.size());
    for (unsigned int i=0; i<xCorners.size(); i++) {
        double x = boxCorners[2*i];
        double y = boxCorners[2*i + 1];

        if (x < 0 || y < 0 ) {
            *_getLog() << "blc in box spec is less than 0" << LogIO::EXCEPTION;
        }
        if (csys.hasDirectionCoordinate()) {
            if (
                x >= imShape[directionAxisNumbers[0]]
                || y >= imShape[directionAxisNumbers[1]]
            ) {
                *_getLog() << "dAxisNum0=" <<directionAxisNumbers[0] <<" dAxisNum1="<<directionAxisNumbers[1];
                *_getLog() << "x="<<x<<" imShape[0]="<<imShape[directionAxisNumbers[0]]<< " y="<<y<<" imShape[1]="<<imShape[directionAxisNumbers[1]]<<LogIO::POST;
                *_getLog() << "trc in box spec is greater than or equal to number "
                    << "of direction coordinate pixels in the image" << LogIO::EXCEPTION;
            }
        }
        else if (
            csys.hasLinearCoordinate()
            && (
                x >= imShape[linearAxisNumbers[0]]
                || y >= imShape[linearAxisNumbers[1]]
            )
        ) {
            *_getLog() << "trc in box spec is greater than or equal to number "
                << "of linear coordinate pixels in the image" << LogIO::EXCEPTION;
        }
        xCorners[i] = x;
        yCorners[i] = y;
    }
    Vector<double> polEndPtsDouble(polEndPts.size());
    for (unsigned int i=0; i<polEndPts.size(); ++i) {
        polEndPtsDouble[i] = (double)polEndPts[i];
    }

    bool csysSupports2DBox = _supports2DBox(false);
    unsigned int nRegions = 1;
    if (csysSupports2DBox) {
        if (csys.hasDirectionCoordinate())  {
            nRegions *= boxCorners.size()/4;
        }
        if (csys.hasLinearCoordinate())  {
            nRegions *= boxCorners.size()/4;
        }
    }
    if (csys.hasPolarizationCoordinate()) {
        nRegions *= polEndPts.size()/2;
    }
    if (csys.hasSpectralAxis()) {
        nRegions *= chanEndPts.size()/2;
    }
    Vector<double> extXCorners(2*nRegions, 0);
    Vector<double> extYCorners(2*nRegions, 0);
    Vector<double> extPolEndPts(2*nRegions, 0);
    Vector<double> extChanEndPts(2*nRegions, 0);

    unsigned int count = 0;

    if (csysSupports2DBox) {
        for (unsigned int i=0; i<std::max<std::size_t>(1, xCorners.size()/2); i++) {
            for (unsigned int j=0; j<std::max<std::size_t>(1, polEndPts.size()/2); j++) {
                for (unsigned int k=0; k<std::max<std::size_t>(1, chanEndPts.size()/2); k++) {
                    if (
                        csys.hasDirectionCoordinate()
                        || csys.hasLinearCoordinate()
                    ) {
                        extXCorners[2*count] = xCorners[2*i];
                        extXCorners[2*count + 1] = xCorners[2*i + 1];
                        extYCorners[2*count] = yCorners[2*i];
                        extYCorners[2*count + 1] = yCorners[2*i + 1];
                    }
                    if (csys.hasPolarizationCoordinate()) {
                        extPolEndPts[2*count] = polEndPtsDouble[2*j];
                        extPolEndPts[2*count + 1] = polEndPtsDouble[2*j + 1];

                    }
                    if (csys.hasSpectralAxis()) {
                        extChanEndPts[2*count] = chanEndPts[2*k];
                        extChanEndPts[2*count + 1] = chanEndPts[2*k + 1];
                    }
                    count++;
                }
            }
        }
    }
    else {
        // here we have neither a direction nor linear coordinate with two
        // pixel axes which are greater than 0
        for (unsigned int j=0; j<std::max<std::size_t>(1, polEndPts.size()/2); j++) {
            for (unsigned int k=0; k<std::max<std::size_t>(1, chanEndPts.size()/2); k++) {
                if (csys.hasPolarizationCoordinate()) {
                    extPolEndPts[2*count] = polEndPtsDouble[2*j];
                    extPolEndPts[2*count + 1] = polEndPtsDouble[2*j + 1];
                }
                if (csys.hasSpectralAxis()) {
                    extChanEndPts[2*count] = chanEndPts[2*k];
                    extChanEndPts[2*count + 1] = chanEndPts[2*k + 1];
                }
                count++;
            }
        }
    }
    map<unsigned int, Vector<double> > axisCornerMap;
    for (unsigned int i=0; i<nRegions; i++) {
        for (unsigned int axisNumber=0; axisNumber<csys.nPixelAxes(); axisNumber++) {
            if (
                (
                    directionAxisNumbers.size() > 1
                    && (int)axisNumber == directionAxisNumbers[0]
                )
                || (
                    ! csys.hasDirectionCoordinate()
                    && linearAxisNumbers.size() > 1
                    && (int)axisNumber == linearAxisNumbers[0]
                )
            ) {
                axisCornerMap[axisNumber] = extXCorners;
            }
            else if (
                (
                    directionAxisNumbers.size() > 1
                    && (int)axisNumber == directionAxisNumbers[1]
                )
                || (
                    ! csys.hasDirectionCoordinate()
                    && linearAxisNumbers.size() > 1
                    && (int)axisNumber == linearAxisNumbers[1]
                )
            ) {
                axisCornerMap[axisNumber] = extYCorners;
            }
            else if ((int)axisNumber == spectralAxisNumber) {
                axisCornerMap[axisNumber] = extChanEndPts;
            }
            else if ((int)axisNumber == polarizationAxisNumber) {
                axisCornerMap[axisNumber] = extPolEndPts;
            }
            else {
                Vector<double> range(2, 0);
                range[1] = imShape[axisNumber] - 1;
                axisCornerMap[axisNumber] = range;
            }
        }
    }
    ImageRegion imRegion;
    for (unsigned int i=0; i<nRegions; i++) {
        for (unsigned int axisNumber=0; axisNumber<csys.nPixelAxes(); axisNumber++) {
            blc(axisNumber) = axisCornerMap[axisNumber][2*i];
            trc(axisNumber) = axisCornerMap[axisNumber][2*i + 1];
        }
        LCBox lcBox(blc, trc, imShape);
        WCBox wcBox(lcBox, csys);
        ImageRegion thisRegion(wcBox);
        imRegion = (i == 0)
              ? thisRegion
              : imRegion = *(doUnion(imRegion, thisRegion));
    }
    std::ostringstream os;
    os << "Used image region from " << endl;
    if (csys.hasDirectionCoordinate()) {
        os << "    position box corners: ";
        for (unsigned int i=0; i<boxCorners.size()/4; i++) {
            os << boxCorners[4*i] << ", " << boxCorners[4*i + 1]
                << ", " << boxCorners[4*i + 2] << ", " << boxCorners[4*i + 3];
            if (i < boxCorners.size()/4 - 1) {
                os << "; ";
            }
        }
    }
    if (getcoordsys().hasSpectralAxis()) {
        os << "    spectral channel ranges: " << _pairsToString(chanEndPts);
    }
    if (getcoordsys().hasPolarizationCoordinate()) {
        os << "    polarization pixel ranges: " << _pairsToString(polEndPts);
    }
    diagnostics = os.str();
    return imRegion;
}

std::string CasacRegionManager::_pairsToString(const vector<unsigned int>& pairs) const {
    std::ostringstream os;
    unsigned int nPairs = pairs.size()/2;
    for (unsigned int i=0; i<nPairs; i++) {
        os << pairs[2*i] << " - " << pairs[2*i + 1];
        if (i < nPairs - 1) {
            os << "; ";
        }
    }
    return os.str();
}

std::string CasacRegionManager::_stokesFromRecord(
        const Record& region, const StokesControl stokesControl, const IPosition& shape
) const {
    // FIXME This implementation is incorrect for complex, recursive records
    std::string stokes = "";
    CoordinateSystem csys = getcoordsys();
    if(! csys.hasPolarizationCoordinate()) {
        return stokes;
    }
    int polAxis = csys.polarizationAxisNumber();
    if (shape[polAxis] == 1) {
        // degenerate stokes axis
        return csys.stokesAtPixel(0);
    }
    unsigned int stokesBegin = 0;
    unsigned int stokesEnd = 0;
    if (region.empty()) {
        stokesEnd = stokesControl == USE_FIRST_STOKES
            ? 0
            : csys.stokesCoordinate().stokes().size() - 1;
    }
    else {
        std::unique_ptr<ImageRegion> imreg(ImageRegion::fromRecord(region, ""));
        Array<float> blc, trc;
        bool oneRelAccountedFor = false;
        if (imreg->isLCSlicer()) {
            blc = imreg->asLCSlicer().blc();
            if ((int)blc.size() <= polAxis) {
                *_getLog() << LogIO::WARN << "Cannot determine stokes. "
                    << "blc of input region does not include the polarization coordinate."
                    << LogIO::POST;
                return stokes;
            }
            trc = imreg->asLCSlicer().trc();
            if ((int)trc.size() <= polAxis) {
                *_getLog() << LogIO::WARN << "Cannot determine stokes. "
                    << "trc of input region does not include the polarization coordinate."
                    << LogIO::POST;
                return stokes;
            }
            stokesBegin = (unsigned int)((Vector<float>)blc)[polAxis];
            stokesEnd = (unsigned int)((Vector<float>)trc)[polAxis];
            oneRelAccountedFor = true;
        }
        else if (
                RegionManager::isPixelRegion(
                    *(ImageRegion::fromRecord(region, ""))
                )
        ) {
            region.toArray("blc", blc);
            region.toArray("trc", trc);
            stokesBegin = (unsigned int)((Vector<float>)blc)[polAxis];
            stokesEnd = (unsigned int)((Vector<float>)trc)[polAxis];
        }
        else if (region.fieldNumber("x") >= 0 && region.fieldNumber("y") >= 0) {
            // world polygon
            oneRelAccountedFor = true;
            stokesBegin = 0;
            stokesEnd = stokesControl == USE_FIRST_STOKES
                ? 0 : shape[polAxis];
        }
        else if (region.fieldNumber("blc") >= 0 && region.fieldNumber("blc") >= 0) {
            // world box
            Record blcRec = region.asRecord("blc");
            Record trcRec = region.asRecord("trc");
            std::string polField = "*" + std::string(casacore::ValueToString(polAxis + 1));
            stokesBegin = blcRec.isDefined(polField)
                ? (int)blcRec.asRecord(
                    std::string(polField)
                ).asDouble("value")
                : 0;
            stokesEnd = trcRec.isDefined(polField)
                ? (int)blcRec.asRecord(
                    std::string(polField)
                ).asDouble("value")
                : stokesControl == USE_FIRST_STOKES
                  ? 0
                  : shape[polAxis];
            if (! blcRec.isDefined(polField)) {
                oneRelAccountedFor = true;
            }
        }
        else {
            // FIXME not very nice, but until all can be implemented this will have to do
            *_getLog() << LogIO::WARN << "Stokes cannot be determined because this "
                << "region type is not handled yet. But chances are very good this is no need to be alarmed."
                << LogIO::POST;
            return stokes;
        }
        if (
            ! oneRelAccountedFor
            && region.isDefined("oneRel")
            && region.asBool("oneRel")
        ) {
            stokesBegin--;
            stokesEnd--;
        }
    }
    for (unsigned int i=stokesBegin; i<=stokesEnd; i++) {
        stokes += csys.stokesAtPixel(i);
    }
    return stokes;
}

vector<unsigned int> CasacRegionManager::_initSpectralRanges(
    unsigned int& nSelectedChannels, const IPosition& imShape
) const {
    vector<unsigned int> ranges(0);
    if (! getcoordsys().hasSpectralAxis()) {
        nSelectedChannels = 0;
        return ranges;
    }
    unsigned int specNum = getcoordsys().spectralAxisNumber();
    ThrowIf(
        specNum >= imShape.size(),
        "Spectral axis number " + std::string(casacore::ValueToString(specNum))
        + " must be less than number of shape dimensions "
        + std::string(casacore::ValueToString(imShape.size()))
    );
    unsigned int nChannels = imShape[getcoordsys().spectralAxisNumber()];
    ranges.push_back(0);
    ranges.push_back(nChannels - 1);
    nSelectedChannels = nChannels;
    return ranges;
}

vector<unsigned int> CasacRegionManager::setSpectralRanges(
    unsigned int& nSelectedChannels,
    const Record *const regionRec, const IPosition& imShape
) const {
    if (regionRec == 0 || ! getcoordsys().hasSpectralAxis()) {
        return _initSpectralRanges(nSelectedChannels, imShape);
    }
    else {
        return _spectralRangeFromRegionRecord(nSelectedChannels, regionRec, imShape);
    }
}

vector<unsigned int> CasacRegionManager::setSpectralRanges(
    std::string specification, unsigned int& nSelectedChannels,
    /*const String& globalChannelOverride,
    const String& globalStokesOverride, */ const IPosition& imShape
) const {
    LogOrigin origin("CasacRegionManager", __func__);
    *_getLog() << origin;
    casacore::TrimInPlace(specification);
    std::string x = specification;
    casacore::ToUpperCaseInPlace(x);
    if (x.empty() || x == ALL) {
        return _initSpectralRanges(nSelectedChannels, imShape);
    }
    else if (! getcoordsys().hasSpectralAxis()) {
        *_getLog() << LogIO::WARN << "Channel specification is "
            << "not empty but the coordinate system has no spectral axis."
            << "Channel specification will be ignored" << LogIO::POST;
        nSelectedChannels = 0;
        return vector<unsigned int>(0);
    }
    else if (casacore::StringContains(specification, "range")) {
        // this is a specification in the "new" ASCII region format
        return _spectralRangeFromRangeFormat(nSelectedChannels, specification, imShape);
    }
    else {
        unsigned int nChannels = imShape[getcoordsys().spectralAxisNumber()];
        return ParameterParser::spectralRangesFromChans(
            nSelectedChannels, specification, nChannels
        );
    }
}

vector<unsigned int> CasacRegionManager::_spectralRangeFromRegionRecord(
    unsigned int& nSelectedChannels, const Record *const regionRec,
    const IPosition& imShape
) const {
    const CoordinateSystem& csys = getcoordsys();
    TempImage<float> x(imShape, csys);
    x.set(0);
    SPCIIF subimage = SubImageFactory<float>::createSubImageRO(
        x, *regionRec, "", _getLog(), AxesSpecifier(), false, true
    );
    unsigned int nChan = 0;
    {
        ImageMetaData<float> md(subimage);
        nChan = md.nChannels();
    }
    const SpectralCoordinate& subsp = subimage->coordinates().spectralCoordinate();
    double subworld;
    subsp.toWorld(subworld, 0);
    const SpectralCoordinate& imsp = csys.spectralCoordinate();
    double pixOff;
    imsp.toPixel(pixOff, subworld);
    int specAxisNumber = csys.spectralAxisNumber();
    IPosition start(subimage->ndim(), 0);
    ArrayLattice<bool> mask(subimage->getMask());
    IPosition planeShape = subimage->shape();
    vector<unsigned int> myList;
    planeShape[specAxisNumber] = 1;
    for (unsigned int i=0; i<nChan; i++) {
        start[specAxisNumber] = i;
        Array<bool> maskSlice;
        mask.getSlice(maskSlice, start, planeShape);
        if (anyTrue(maskSlice)) {
            unsigned int real = i + (unsigned int)rint(pixOff);
            myList.push_back(real);
            myList.push_back(real);
        }
    }
    return ParameterParser::consolidateAndOrderRanges(nSelectedChannels, myList);
}

vector<unsigned int> CasacRegionManager::_spectralRangeFromRangeFormat(
    unsigned int& nSelectedChannels, const std::string& specification,
    const IPosition& imShape /*, const String& globalChannelOverride,
    const String& globalStokesOverride */
) const {
    bool spectralParmsUpdated;
    // check and make sure there are no disallowed parameters
    const CoordinateSystem csys = getcoordsys();
    RegionTextParser::ParamSet parms = RegionTextParser::getParamSet(
        spectralParmsUpdated, *_getLog(),
        specification, "", csys, std::shared_ptr<std::pair<MFrequency, MFrequency> >(nullptr),
        std::shared_ptr<Vector<Stokes::StokesTypes> >(nullptr)
    );
    RegionTextParser::ParamSet::const_iterator end = parms.end();
    for (
        RegionTextParser::ParamSet::const_iterator iter=parms.begin();
        iter!=end; iter++
    ) {
        AnnotationBase::Keyword key = iter->first;
        ThrowIf(
            key != AnnotationBase::FRAME && key != AnnotationBase::RANGE
            && key != AnnotationBase::VELTYPE && key != AnnotationBase::RESTFREQ,
            "Non-frequency related keyword '"
            + AnnotationBase::keywordToString(key)
            + "' found."
        );
    }
    // Parameters OK. We need to modify the input string so we can construct an AnnRegion
    // from which to get the spectral range information
    std::string regSpec = "box[[0pix, 0pix], [1pix, 1pix]] " + specification;
    RegionTextParser parser(csys, imShape, regSpec);
    vector<unsigned int> range(2);
    ThrowIf(
        parser.getLines().empty(),
        "The specified spectral range " + specification
        + " does not intersect the image spectral range."
    );
    auto ann = parser.getLines()[0].getAnnotationBase();
    /*const AnnRegion*/ auto *reg = dynamic_cast<const AnnRegion*>(ann.get());
    ThrowIf(! reg, "Dynamic cast failed");
    /*vector<Double>*/ const auto drange = reg->getSpectralPixelRange();
    range[0] = static_cast<unsigned int>(max(0.0, floor(drange[0] + 0.5)));
    range[1] = static_cast<unsigned int>(floor(drange[1] + 0.5));
    nSelectedChannels = range[1] - range[0] + 1;
    return range;
}

}
