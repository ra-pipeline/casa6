//# AspMatrixCleaner.h: Minor Cycle for Asp deconvolution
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

#ifndef SYNTHESIS_ASPMATRIXCLEANER_H
#define SYNTHESIS_ASPMATRIXCLEANER_H

#include <casacore/casa/aips.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/ArrayFwd.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Utilities/CountedPtr.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <synthesis/MeasurementEquations/MatrixCleaner.h>

#include <deque>
#include <memory>
#include <vector>

namespace casacore {
    template <class T> class ImageInterface;
}

namespace casa { //# NAMESPACE CASA - BEGIN

class AspMatrixCleaner : public MatrixCleaner
{
public:

    AspMatrixCleaner();
    ~AspMatrixCleaner();

    // -----------------------------------------------------------------
    // Control
    // -----------------------------------------------------------------
    casacore::Bool setaspcontrol(const casacore::Int niter,
                                  const casacore::Float gain,
                                  const casacore::Quantity& aThreshold,
                                  const casacore::Quantity& fThreshold);

    // -----------------------------------------------------------------
    // ASP clean
    // -----------------------------------------------------------------
    casacore::Int aspclean(casacore::Matrix<casacore::Float>& model,
                            casacore::Bool showProgress = false);

    // -----------------------------------------------------------------
    // PSF helpers
    // -----------------------------------------------------------------
    float getPsfGaussianWidth(casacore::ImageInterface<casacore::Float>& psf);

    void getLargestScaleSize(casacore::ImageInterface<casacore::Float>& psf);

    // -----------------------------------------------------------------
    // Scale image construction
    // -----------------------------------------------------------------
    void makeInitScaleImage(casacore::Matrix<casacore::Float>& iscale,
                             const casacore::Float& scaleSize);

    void makeScaleImage(casacore::Matrix<casacore::Float>& iscale,
                         const casacore::Float& scaleSize,
                         const casacore::Float& amp,
                         const casacore::IPosition& center);

    void setInitScales();
    void setInitScalesOld();

    void setInitScaleXfrs(const casacore::Float width);

    void setInitScalePsfs();

    casacore::Bool setInitScaleMasks(const casacore::Array<casacore::Float> arrmask,
                                      const casacore::Float& maskThreshold = 0.99f);

    void maxDirtyConvInitScales(float& strengthOptimum,
                                  int& optimumScale,
                                  casacore::IPosition& positionOptimum);

    // -----------------------------------------------------------------
    // Active set
    // -----------------------------------------------------------------
    std::vector<casacore::Float> getActiveSetAspen();

    void defineAspScales(std::vector<casacore::Float>& scaleSizes);

    void switchedToHogbom(bool runlong = false);

    void setOrigDirty(const casacore::Matrix<casacore::Float>& dirty);

    void getFluxByBins(const std::vector<casacore::Float>& scaleSizes,
                        const std::vector<casacore::Float>& optimum,
                        casacore::Int binSize,
                        std::vector<casacore::Float>& sumFluxByBins,
                        std::vector<casacore::Float>& rangeFluxByBins);

    // -----------------------------------------------------------------
    // Queries (inline getters)
    // -----------------------------------------------------------------
    float getterPsfWidth()         const { return itsPsfWidth; }
    bool  getterSwitchedHogbom()   const { return itsSwitchedToHogbom; }
    float getterPeakResidual()     const { return itsPeakResidual; }
    casacore::Matrix<casacore::Float> getterResidual() const { return *itsDirty; }

    void setFusedThreshold(float ft)   { itsFusedThreshold = ft; }
    void setUserLargestScale(int s)    { itsUserLargestScale = casacore::Float(s); }
    void setBinSizeForSumFlux(int bs)  { itsBinSizeForSumFlux = bs; }

private:

    bool destroyAspScales();
    bool destroyInitScales();
    bool destroyInitMasks();

    // Initial scale images (Gaussian, for initial active-set selection)
    casacore::Block<casacore::Matrix<casacore::Float>>   itsInitScales;
    casacore::Block<casacore::Matrix<casacore::Complex>> itsInitScaleXfrs;
    casacore::Block<casacore::Matrix<casacore::Float>>   itsDirtyConvInitScales;
    casacore::Block<casacore::Matrix<casacore::Float>>   itsInitScaleMasks;
    casacore::Block<casacore::Matrix<casacore::Float>>   itsPsfConvInitScales;

    casacore::Vector<casacore::Float> itsInitScaleSizes;
    casacore::Int itsNInitScales = 5;

    casacore::Float itsPsfWidth         = 0.0f;
    casacore::Bool  itsUseZhang         = false;
    casacore::Bool  itsSwitchedToHogbom = false;
    casacore::uInt  itsNumHogbomIter    = 0;
    casacore::uInt  itsNthHogbom        = 0;

    std::deque<int> itsNumIterNoGoodAspen;

    casacore::Int      itsOptimumScale     = 0;
    casacore::IPosition itsPositionOptimum;
    casacore::Float    itsOptimumScaleSize  = 0.0f;
    double             itsUsedMemoryMB      = 0.0;

    casacore::Float itsPeakResidual     = 1000.0f;
    casacore::Float itsPrevPeakResidual = 0.0f;

    casacore::CountedPtr<casacore::Matrix<casacore::Float>> itsOrigDirty;

    float itsFusedThreshold    = 0.0f;
    int   itsBinSizeForSumFlux = 4;
    casacore::uInt itsNumNoChange = 0;
    casacore::Float itsLargestInitScale  = 0.0f;
    casacore::Float itsUserLargestScale  = -1.0f;

    casacore::IPosition blcDirty, trcDirty;

    std::vector<casacore::Float>     itsGoodAspActiveSet;
    std::vector<casacore::Float>     itsGoodAspAmplitude;
    std::vector<casacore::IPosition> itsGoodAspCenter;
    std::vector<casacore::Float>     itsPrevAspActiveSet;
    std::vector<casacore::Float>     itsPrevAspAmplitude;

    const int itsDefaultNorm = 1;
    int itsNormMethod = 1;

    casacore::FFTServer<casacore::Float, casacore::Complex> fft;
};

} // namespace casa

#endif // SYNTHESIS_ASPMATRIXCLEANER_H
