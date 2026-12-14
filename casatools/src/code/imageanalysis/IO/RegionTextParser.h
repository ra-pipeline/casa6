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

#ifndef IMAGES_ASCIIANNOTATIONFILEPARSER_H
#define IMAGES_ASCIIANNOTATIONFILEPARSER_H

#include <string>

#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/OS/RegularFile.h>
#include <casacore/casa/Utilities/Regex.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <imageanalysis/Annotations/AnnotationBase.h>
#include <imageanalysis/IO/AsciiAnnotationFileLine.h>


#include <casacore/coordinates/Coordinates/CoordinateSystem.h>

namespace casa {

// <summary>
// Parse and store regions and annotations from an ascii region file
// </summary>
// <author>Dave Mehringer</author>
// <use visibility=export>
// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>
// <prerequisite>

// </prerequisite>

// <etymology>
// This is a class designed to parse and store regions and annotations from an ascii region file
// </etymology>

// <synopsis>
// This class is for parsing and storing regions and annotations from an ascii region (CRTF) file.
// The format spec can be found at
// https://casa.nrao.edu/casadocs-devel/stable/imaging/image-analysis/region-file-format
// </synopsis>

class RegionTextParser {

public:

    static const int CURRENT_VERSION;
    static const casacore::Regex MAGIC;

    // because of nonstandard access patterns, be careful when using ParamValue and ParamSet
    // outside this class. These should probably be made into full fledged classes at some
    // point.
    struct ParamValue {
        double doubleVal;
        int intVal;
        std::string stringVal;
        bool boolVal;
        AnnotationBase::LineStyle lineStyleVal;
        AnnotationBase::FontStyle fontStyleVal;
        std::shared_ptr<std::pair<casacore::MFrequency, casacore::MFrequency> > freqRange;
        casacore::Vector<casacore::Stokes::StokesTypes> stokes;
        AnnotationBase::RGB color;
        std::vector<int> intVec;
    };

    using ParamSet = std::map<AnnotationBase::Keyword, ParamValue>;

    RegionTextParser() = delete;

    // <group>
    // differentiating between the filename and simple text constructors
    // <src>globalOverrideChans</src> override all spectral selections in the file
    // or text by using this channel selection<src>
    // <src>globalOverrideStokes</src> override all correlation selections in the file
    // or text by using this polarization selection<src>
    // <src>prependRegion</src> allows one to specify region(s) that will be prepended to
    // any text in <src>filename</src> or <src>text</src>
	// <src>requireImageRegion</src> is passed to the AnnRegion constructors
	// to indicate whether to rethrow ToLCRegionConversionError exception when
	// the region is outside the image lattice, or create the object even if
	// the ImageRegion has no lattice region. The default (true) rethrows the exception.
	// CAS-12631: added for CARTA, which can import regions outside an image.
    RegionTextParser(
        const std::string& filename, const casacore::CoordinateSystem& csys,
        const casacore::IPosition& imShape, const int requireAtLeastThisVersion,
        const std::string& prependRegion="",
        const std::string& globalOverrideChans="",
        const std::string& globalOverrrideStokes="",
        bool verbose=true,
        bool requireImageRegion=true
    );

    RegionTextParser(
        const casacore::CoordinateSystem& csys,
        const casacore::IPosition& imShape,
        const std::string& text,
        const std::string& prependRegion="",
        const std::string& globalOverrideChans="",
        const std::string& globalOverrrideStokes="",
        bool verbose=true,
        bool requireImageRegion=true
    );
    //</group>

    ~RegionTextParser();

    RegionTextParser& operator=(const RegionTextParser&) = delete;

    int getFileVersion() const;

    std::vector<AsciiAnnotationFileLine> getLines() const;

    // get the parameter set from a line of <src>text</src>. <src>preamble</src> is prepended to exception messages.
    static ParamSet getParamSet(
        bool& spectralParmsUpdated,
        casacore::LogIO& log, const std::string& text, const std::string& preamble,
        const casacore::CoordinateSystem& csys,
        std::shared_ptr<std::pair<casacore::MFrequency, casacore::MFrequency> > overridingFreqRange,
        std::shared_ptr<casacore::Vector<casacore::Stokes::StokesTypes> > overridingCorrRange
    );

private:

    const static std::string sOnePair;
    const static std::string bTwoPair;
    const static std::string sNPair;
    const static casacore::Regex startOnePair;
    const static casacore::Regex startNPair;

    casacore::CoordinateSystem _csys;
    std::unique_ptr<casacore::LogIO> _log;
    ParamSet _currentGlobals;
    std::vector<AsciiAnnotationFileLine> _lines;
    casacore::Vector<AnnotationBase::Keyword> _globalKeysToApply;
    int _fileVersion;
    casacore::IPosition _imShape;
    unsigned int _regions;
    bool _verbose = true;

    std::shared_ptr<std::pair<casacore::MFrequency, casacore::MFrequency> > _overridingFreqRange;

    std::shared_ptr<casacore::Vector<casacore::Stokes::StokesTypes> > _overridingCorrRange;

    void _parse(const std::string& contents, const std::string& fileDesc, bool requireImageRegion);

    casacore::Array<std::string> _extractTwoPairs(unsigned int& end, const std::string& string) const;

    // extract s1 and s2 from a string of the form "[s1, s2]"
    static casacore::Vector<std::string> _extractSinglePair(const std::string& string);

    void _addLine(const AsciiAnnotationFileLine& line);

    AnnotationBase::Type _getAnnotationType(
        casacore::Vector<casacore::Quantity>& qDirs,
        std::vector<casacore::Quantity>& quantities,
        std::string& textString,
        std::string& consumeMe, const std::string& preamble
    ) const;

    ParamSet _getCurrentParamSet(
        bool& spectralParmsUpdated, ParamSet& newParams,
        std::string& consumeMe, const std::string& preamble
    ) const;

    void _createAnnotation(
        const AnnotationBase::Type annType,
        //const casacore::Vector<casacore::MDirection> dirs,
        const casacore::Vector<casacore::Quantity>& qDirs,
        const std::pair<casacore::Quantity, casacore::Quantity>& qFreqs,
        const std::vector<casacore::Quantity>& quantities,
        const std::string& textString,
        const ParamSet& currentParamSet,
        const bool annOnly, const bool isDifference,
        const std::string& preamble, bool requireImageRegion
    );

    std::pair<casacore::Quantity, casacore::Quantity> _quantitiesFromFrequencyString(
        const std::string& freqString, const std::string& preamble
    ) const;

    static std::string _doLabel(std::string& consumeMe, const std::string& logPreamble);

    static std::string _getKeyValue(std::string& consumeMe, const std::string& preamble);

    casacore::Vector<casacore::Quantity> _extractQuantityPairAndSingleQuantity(
        std::string& consumeMe, const std::string& preamble
    ) const;

    casacore::Vector<casacore::Quantity> _extractNQuantityPairs(
            std::string& consumeMe, const std::string& preamble
    ) const;

    casacore::Vector<casacore::Quantity> _extractTwoQuantityPairs(
        std::string& consumeMe, const std::string& preamble
    ) const;

    std::pair<casacore::Quantity, casacore::Quantity> _extractSingleQuantityPair(
        const std::string& pair, const std::string& preamble
    ) const;

    void _setInitialGlobals();

    static casacore::Vector<casacore::Stokes::StokesTypes> _stokesFromString(
        const std::string& stokes, const std::string& preamble
    );

    casacore::Vector<casacore::Quantity> _extractTwoQuantityPairsAndSingleQuantity(
        std::string& consumeMe, const std::string& preamble
    ) const;

    void _extractQuantityPairAndString(
        std::pair<casacore::Quantity, casacore::Quantity>& quantities, std::string& string,
        std::string& consumeMe, const std::string& preamble,
        const bool requireQuotesAroundString
    ) const;

    casacore::Vector<casacore::Quantity> _extractQuantitiesFromPair(
        const std::string& pair, const std::string& preamble
    ) const;

    void _determineVersion(
        const std::string& chunk, const std::string& filename,
        const int requireAtLeastThisVersion
    );

    // set the casacore::Stokes/polarizations/correlations that will override all global and per line correlation
    // specifications. If multiple ranges are specified, an exception will be thrown.
    void _setOverridingCorrelations(const std::string& globalOverrideStokes);

    // set the (single) channel range that will override all global and per line frequency
    // specifications. If multiple ranges are specified, an exception will be thrown.
    void _setOverridingChannelRange(const std::string& globalOverrideChans);

};
}

#endif
