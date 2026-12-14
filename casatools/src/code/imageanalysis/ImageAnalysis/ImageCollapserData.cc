#include <string>
#include <imageanalysis/ImageAnalysis/ImageCollapserData.h>

#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Exceptions/Error.h>

using namespace casacore;
namespace casa {

std::shared_ptr<std::map<unsigned int, std::string>> ImageCollapserData::_funcNameMap = nullptr;
std::shared_ptr<std::map<unsigned int, std::string>> ImageCollapserData::_minMatchMap = nullptr;
std::shared_ptr<std::set<ImageCollapserData::AggregateType>>
ImageCollapserData::_degenAxesSupported = nullptr;

std::shared_ptr<const std::map<unsigned int, std::string>> ImageCollapserData::funcNameMap() {
	if (! _funcNameMap) {
		std::map<unsigned int, std::string> ref;
		ref[(unsigned int)FLUX] = "flux";
		ref[(unsigned int)MADM] = "madm";
		ref[(unsigned int)MAX] = "max";
		ref[(unsigned int)MEAN] = "mean";
		ref[(unsigned int)MEDIAN] = "median";
		ref[(unsigned int)MIN] = "min";
		ref[(unsigned int)NPTS] = "npts";
		ref[(unsigned int)RMS] = "rms";
		ref[(unsigned int)SQRTSUM] = "sqrtsum";
		ref[(unsigned int)SQRTSUM_NPIX_BEAM] = "sqrtsum_npix_beam";
		ref[(unsigned int)SQRTSUM_NPIX] = "sqrtsum_npix";
		ref[(unsigned int)STDDEV] = "stddev";
		ref[(unsigned int)SUM] = "sum";
		ref[(unsigned int)VARIANCE] = "variance";
		ref[(unsigned int)XMADM] = "xmadm";
		ref[(unsigned int)ZERO] = "zero";
		_funcNameMap.reset(new std::map<unsigned int, std::string>(ref));
	}
	return _funcNameMap;
}

std::shared_ptr<const std::map<unsigned int, std::string>> ImageCollapserData::minMatchMap() {
	if (! _minMatchMap) {
		std::map<unsigned int, std::string> ref;
		ref[(unsigned int)FLUX] = "f";
		ref[(unsigned int)MADM] = "mad";
		ref[(unsigned int)MAX] = "max";
		ref[(unsigned int)MEAN] = "mea";
		ref[(unsigned int)MEDIAN] = "med";
		ref[(unsigned int)MIN] = "mi";
		ref[(unsigned int)NPTS] = "n";
		ref[(unsigned int)RMS] = "r";
		ref[(unsigned int)SQRTSUM] = "sqrtsum";
		ref[(unsigned int)SQRTSUM_NPIX_BEAM] = "sqrtsum_npix_beam";
		ref[(unsigned int)SQRTSUM_NPIX] = "sqrtsum_npix";
		ref[(unsigned int)STDDEV] = "st";
		ref[(unsigned int)SUM] = "su";
		ref[(unsigned int)VARIANCE] = "v";
		ref[(unsigned int)XMADM] = "x";
		ref[(unsigned int)ZERO] = "z";
		_minMatchMap.reset(new std:: map<unsigned int, std::string>(ref));
	}
	return _minMatchMap;
}

ImageCollapserData::AggregateType ImageCollapserData::aggregateType(
	const std::string& aggString
) {
	ThrowIf (
		aggString.empty(),
		"Aggregate function name is not specified and it must be."
	);
	std::string agg = aggString;
	casacore::ToLowerCaseInPlace(agg);
	auto funcNamePtr = funcNameMap();
	auto minMatch = minMatchMap();
	for (const auto& p: *minMatch) {
	    auto key = p.first;
	    auto minMatch = p.second;
	    auto funcName = (*funcNamePtr).at(key);
	    if (
	        agg.starts_with(minMatch)
	        && funcName.starts_with(agg)
	    ) {
	        return (AggregateType)key;
	    }
	}
	ThrowCc("Unknown aggregate function specified by " + aggString);
}

std::shared_ptr<const std::set<ImageCollapserData::AggregateType>>
ImageCollapserData::aggTypesSupportedDegenAxes() {
    if (! _degenAxesSupported) {
        std::set<AggregateType> ref;
        ref.insert(MADM);
        ref.insert(MAX);
        ref.insert(MEAN);
        ref.insert(MEDIAN);
        ref.insert(MIN);
        ref.insert(NPTS);
        ref.insert(RMS);
        ref.insert(STDDEV);
        ref.insert(SUM);
        ref.insert(VARIANCE);
        ref.insert(XMADM);
        _degenAxesSupported.reset(new std::set<AggregateType>(ref));
    }
    return _degenAxesSupported;
}


}
