//# Copyright (C) 2009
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
//# $Id$

#ifndef IMAGEANALYSIS_IMAGEMETADATARW_H
#define IMAGEANALYSIS_IMAGEMETADATARW_H

#include <string>

#include <imageanalysis/ImageAnalysis/ImageMetaDataBase.h>

#include <casacore/casa/aips.h>
#include <memory>

namespace casa {

// <summary>
// A class in which to store and allow read-write access to image metadata.
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> <linkto class=casacore::ImageInterface>ImageInterface</linkto>
// </prerequisite>

// <etymology>
// The ImageMetaDataRW class name is derived from its role as holding image metadata
// and providing read-write access.
// </etymology>

// <synopsis> 
// The ImageMetaDataRW object is meant to allow access to image metadata (eg, shape,
// coordinate system info such as spectral and polarization axes numbers, etc). It allows
// write access to some values. This class contains the writable methods and extends
// ImageMetaData which contains the read-only methods.
// </synopsis>

// <example>
// Construct an object of this class by passing the associated image to the constructor.
// <srcblock>
// casacore::PagedImage<casacore::Float> myImage("myImage");
// ImageMetaDataRW<casacore::Float> myImageMetaData(myImage);
// </srcblock>
// </example>

// <motivation> 
// This class is meant to provide an object-oriented interface for accessing
// image metadata without polluting the casacore::ImageInterface and CoordinateSystem
// classes with these methods.
// </motivation>

template <class T> class ImageMetaDataRW : public ImageMetaDataBase<T> {

public:

    ImageMetaDataRW() = delete;

    ImageMetaDataRW(SPIIT image);

    // remove, if possible, the specified parameter. Returns true if removal
    // was successful.
    bool remove(const std::string& key);

    // remove the specified mask. If the empty string is given, all masks will
    // be removed. Returns true if successful, false otherwise or if the specfied
    // mask does not exist.
    bool removeMask(const std::string& maskName);

    casacore::Record toRecord(bool verbose) const;

    // add a key-value pair
    bool add(const std::string& key, const casacore::ValueHolder& value);

    // set (update) the value associated with the key.
    bool set(const std::string& key, const casacore::ValueHolder& value);

    // set the coordinate system from a Record.
    void setCsys(const casacore::Record& coordinates);

protected:
    const casacore::ImageInfo& _getInfo() const;

    const casacore::CoordinateSystem& _getCoords() const;

    casacore::Vector<std::string> _getAxisNames() const;

    casacore::Vector<std::string> _getAxisUnits() const;

    casacore::GaussianBeam _getBeam() const;

    std::string _getBrightnessUnit() const;

    std::string _getImType() const;

    std::vector<casacore::Quantity> _getIncrements() const;

    casacore::Vector<std::string> _getMasks() const;

    std::string _getObject() const;

    std::string _getEquinox() const;

    casacore::MEpoch _getObsDate() const;

    std::string _getObserver() const;

    std::string _getProjection() const;

    std::string _getRefFreqType() const;

    casacore::Vector<double> _getRefPixel() const;

    casacore::Vector<casacore::Quantity> _getRefValue() const;

    casacore::Quantity _getRestFrequency() const;

    std::string _getTelescope() const;

    casacore::Record _getStatistics() const;

    casacore::Vector<std::string> _getStokes() const;

private:
    SPIIT _image;

    // These are mutable because they are only to be set once and
    // then cached. If this contract is broken, and they are set elsewhere
    // defects will likely occur.
    mutable std::string _bunit, _imtype, _object, _equinox, _observer, _projection,
        _reffreqtype, _telescope;
    mutable casacore::MEpoch _obsdate;
    mutable casacore::Quantity _restFreq;
    mutable casacore::Vector<std::string> _masks, _stokes;
    mutable casacore::GaussianBeam _beam;
    mutable casacore::Vector<std::string> _axisNames, _axisUnits;
    mutable casacore::Vector<double> _refPixel;
    mutable std::vector<casacore::Quantity> _refVal, _increment;
    mutable casacore::Record _header, _stats;

    std::unique_ptr<casacore::CoordinateSystem> _makeCoordinateSystem(
        const casacore::Record& coordinates, const casacore::IPosition& shape
    );

    void _setCoordinateValue(const std::string& key, const casacore::ValueHolder& value);

    std::string  _getString(const std::string& key, const casacore::ValueHolder& value) const;

    void _setUserDefined(const std::string& key, const casacore::ValueHolder& v);

    bool _setUnit(const std::string& unit);

    bool _setCsys(const casacore::CoordinateSystem& csys);

    bool _setImageInfo(const casacore::ImageInfo& info);

    const casacore::TableRecord _miscInfo() const;

    void _setMiscInfo(const casacore::TableRecord& rec);

    bool _hasRegion(const std::string& maskName) const;

    static casacore::Quantity _getQuantity(const casacore::ValueHolder& v);

    bool _isWritable() const;

    template <class U, class V> void _modHistory(
        const std::string& func, const std::string& keyword,
        const U& oldVal, const V& newVal
    );

    template <class U> void _addHistory(
        const std::string& func, const std::string& keyword, const U& newVal
    );

    void _toHistory(const std::string& origin, const std::string& record);

    template <class U> static std::string _quotify(const U& val);
};

}

#ifndef AIPS_NO_TEMPLATE_SRC
#include <imageanalysis/ImageAnalysis/ImageMetaDataRW.tcc>
#endif //# AIPS_NO_TEMPLATE_SRC

#endif
