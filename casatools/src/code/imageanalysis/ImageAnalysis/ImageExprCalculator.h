#ifndef IMAGEANALYSIS_IMAGEEXPRCALCULATOR_H
#define IMAGEANALYSIS_IMAGEEXPRCALCULATOR_H

#include <string>

#include <casacore/casa/namespace.h>

namespace casacore{

}

namespace casa {


template <class T> class ImageExprCalculator {
	// <summary>
	// Top level interface for computing the results of an image expression
	// </summary>

	// <reviewed reviewer="" date="" tests="" demos="">
	// </reviewed>

	// <prerequisite>
	// </prerequisite>

	// <etymology>
	// </etymology>

	// <synopsis>
	// </synopsis>

public:

    ImageExprCalculator() = delete;

    // expression is the lattice expression to compute
	ImageExprCalculator(
		const std::string& expression, const std::string& outname, bool overwrite
	);

	~ImageExprCalculator() {}

	// the image from which to copy metadata, including the coordinate system,
	// imageInfo() and miscInfo()
	void setCopyMetaDataFromImage(const std::string& name) { _copyMetaDataFromImage = name; }

	std::string getClass() const { const static std::string s = "ImageExprCalculator"; return s; }

	// Compute the expression and return the image.
	SPIIT compute() const;


	// modify image in place
    static void compute2(SPIIT image, const std::string& expr, bool verbose);

private:
    std::string _expr, _copyMetaDataFromImage, _outname;
    bool _overwrite;
    mutable casacore::LogIO _log;

    SPIIT _imagecalc(
    	const casacore::LatticeExprNode& node, const casacore::IPosition& shape,
    	const casacore::CoordinateSystem& csys, const casacore::LELImageCoord* const imCoord
    ) const;

    static void _makeRegionBlock(
    	casacore::Block<const casacore::ImageRegion*>& regions,
    	const casacore::Record& Regions
    );

    void _checkImages() const;

    static void _calc(SPIIT image, const casacore::LatticeExprNode& node);
};
}

#ifndef AIPS_NO_TEMPLATE_SRC
#include <imageanalysis/ImageAnalysis/ImageExprCalculator.tcc>
#endif

#endif
