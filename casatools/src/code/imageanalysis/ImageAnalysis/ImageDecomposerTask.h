#ifndef IMAGEANALYSIS_IMAGEDECOMPOSERTASK_H
#define IMAGEANALYSIS_IMAGEDECOMPOSERTASK_H

#include <string>

#include <imageanalysis/ImageAnalysis/ImageTask.h>

#include <casacore/casa/namespace.h>

namespace casa {

template <class T> class ImageDecomposerTask : public ImageTask<T> {
	// <summary>
	// Top level interface for decomposing of images.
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

	ImageDecomposerTask() = delete;

	ImageDecomposerTask(
		SPCIIT image, const casacore::Record *const region, const std::string& mask
	);

	// destructor
	~ImageDecomposerTask() {}

	casacore::Matrix<T> decompose(casacore::Matrix<int>& blcs, casacore::Matrix<int>& trcs);

	std::string getClass() const { const static std::string s = "ImageDecomposerTask"; return s; }

	void setSimple(bool b) { _simple = b; }

	void setDeblendOptions(double threshold, int nContour, int minRange, int nAxis);

	void setFit(bool b) { _fit = b; }

	void setFitOptions(double maxrms, int maxRetry, int maxIter, double convCriteria);

protected:

	inline  CasacRegionManager::StokesControl _getStokesControl() const {
		return CasacRegionManager::USE_ALL_STOKES;
	}

	inline std::vector<casacore::Coordinate::Type> _getNecessaryCoordinates() const {
		return std::vector<casacore::Coordinate::Type>();
	}

    inline bool _supportsMultipleBeams() const {return true;}

private:
    bool _simple = false;
    double _threshold = -1;
    int _ncontour = 11;
    int _minrange = 1;
    int _naxis = 2;
    bool _fit = true;
    double _maxrms = -1;
    int _maxretry = -1;
    int _maxiter = 256;
    double _convcriteria = 0.0001;
};
}

#ifndef AIPS_NO_TEMPLATE_SRC
#include <imageanalysis/ImageAnalysis/ImageDecomposerTask.tcc>
#endif

#endif
