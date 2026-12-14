#ifndef IMAGEANALYSIS_STATIMAGECREATOR_H
#define IMAGEANALYSIS_STATIMAGECREATOR_H

#include <string>

#include <imageanalysis/ImageAnalysis/ImageStatsBase.h>

#include <casacore/scimath/Mathematics/Interpolate2D.h>

#include <casacore/casa/namespace.h>

namespace casa {

class StatImageCreator : public ImageStatsBase<float> {
	// <summary>
	// Create a "statistic" image from an image.
	// </summary>

	// <reviewed reviewer="" date="" tests="" demos="">
	// </reviewed>

	// <prerequisite>
	// </prerequisite>

	// <etymology>
	// </etymology>

	// <synopsis>
    // See CAS-9195.
	// </synopsis>

public:

	StatImageCreator() = delete;

	// <src>region</src> is the usual region used in image analysis tasks.
	// It is the region in the image over which to perform the computations.
	// The subregion over which to carry out a single statistic computation is
	// set separately after the object has been constructed.
	StatImageCreator(
		SPCIIF image, const Record *const region, const std::string& mask,
		const std::string& outname, bool overwrite
	);

	// destructor
	~StatImageCreator() {}

	SPIIF compute();

	std::string getClass() const { const static std::string s = "StatImageCreator"; return s; }

	// set the anchor pixel value. Note that this applies to the image used at construction,
	// not the resulting subimage if a region was also specified.
	void setAnchorPosition(int x, int y);

    // rounds reference pixel to nearest ints, if necessary
    void useReferencePixelAsAnchor();

	// set spacing between grid pixels.
	void setGridSpacing(unsigned int x, unsigned int y);

	// set interpolation algortihm
	void setInterpAlgorithm(Interpolate2D::Method alg);

	// set radius for circle subregion over which to carry out individual statistics computations.
	void setRadius(const Quantity& radius);

	// set a rectangular subregion over which to carry out individual statistics computations.
	void setRectangle(const Quantity& xLength, const Quantity& yLength);

	// void setStatType(casacore::LatticeStatsBase::StatisticsTypes s);
    void setStatType(casacore::StatisticsData::STATS s);

	void setStatType(const std::string& s);

protected:

	inline  CasacRegionManager::StokesControl _getStokesControl() const {
		return CasacRegionManager::USE_ALL_STOKES;
	}

	inline std::vector<Coordinate::Type> _getNecessaryCoordinates() const {
		return std::vector<Coordinate::Type>(1, Coordinate::DIRECTION);
	}

	bool _mustHaveSquareDirectionPixels() const { return false; }

    bool _supportsMultipleBeams() const {return true;}

private:

    Quantity _xlen = Quantity(1, "pix");
    Quantity _ylen = Quantity(1, "pix");

    std::pair<unsigned int, unsigned int> _grid = std::make_pair(1,1);
    // _anchor pixel world coordinates
    Vector<double> _anchor;
    IPosition _dirAxes = IPosition(2);
    casacore::Interpolate2D _interpolater = Interpolate2D(Interpolate2D::LINEAR);
    std::string _interpName = "LINEAR";
    std::string _statName = "standard deviation";
    casacore::StatisticsData::STATS _statType
        = casacore::StatisticsData::STDDEV;
    bool _doMask = false;
    bool _doProbit = false;

    void _doInterpolation(
        SPIIF output, TempImage<float>& store, SPCIIF subImage,
        unsigned int nxpts, unsigned int nypts, int xstart, int ystart
    ) const;

    void _computeStat(
        TempImage<float>& writeTo, SPCIIF subImage, unsigned int nxpts,
        unsigned int nypts, int xstart, int ystart
    );

    void _doStatsLoop(
        casacore::TempImage<float>& writeTo,
        casacore::RO_MaskedLatticeIterator<float>& lattIter,
        unsigned int nxpts, unsigned int nypts, int xstart,
        int ystart, unsigned int xBlcOff, unsigned int yBlcOff,
        unsigned int xChunkSize, unsigned int yChunkSize,
        const casacore::IPosition& imshape,
        const casacore::IPosition& chunkShape,
        std::shared_ptr<casacore::Array<bool>> regionMask,
        std::shared_ptr<
            casacore::StatisticsAlgorithm<
                double,
                casacore::Array<float>::const_iterator,
                casacore::Array<bool>::const_iterator,
                casacore::Array<float>::const_iterator
            >
        >& alg, const casacore::Array<bool>& regMaskCopy,
        const casacore::IPosition& loopAxes, unsigned int nPts
    );

    // start is the pixel offset in the result matrix relative the
    // storage matrix. If one or both values are 0, then pixel 0 of the
    // result matrix corresponds to pixel 0 in the storage matrix. If one or both
    // of the start values are positive, then pixel 0 in the result matrix
    // corresponds to pixel (start/pointsPerCell - 1) in the storage matrix (which
    // is always negative and always greater than -1).
    void _interpolate(
        casacore::Matrix<float>& result,
        casacore::Matrix<bool>& resultMask,
        const casacore::Matrix<float>& storage,
        const casacore::Matrix<bool>& storeMask,
        const std::pair<unsigned int, unsigned int>& start
    ) const;

    // the Blc offsets are the pixel offsets from the grid point
    void _nominalChunkInfo(
        std::shared_ptr<Array<bool>>& chunkMask,
        unsigned int& xBlcOff, unsigned int& yBlcOff, unsigned int& xChunkSize, unsigned int& yChunkSize,
        SPCIIF subimage
    ) const;

    std::shared_ptr<StatisticsAlgorithm<
        double, Array<float>::const_iterator, Array<bool>::const_iterator>
    > _getStatsAlgorithm(std::string& algName) const;

};
}

#endif
