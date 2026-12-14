//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)
//#  Copyright (C) Associated Universities, Inc. Washington DC, USA 2011, All rights reserved.
//#  Copyright (C) European Southern Observatory, 2011, All rights reserved.
//#
//#  This library is free software; you can redistribute it and/or
//#  modify it under the terms of the GNU Lesser General Public
//#  License as published by the Free software Foundation; either
//#  version 2.1 of the License, or (at your option) any later version.
//#
//#  This library is distributed in the hope that it will be useful,
//#  but WITHOUT ANY WARRANTY, without even the implied warranty of
//#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
//#  Lesser General Public License for more details.
//#
//#  You should have received a copy of the GNU Lesser General Public
//#  License along with this library; if not, write to the Free Software
//#  Foundation, Inc., 59 Temple Place, Suite 330, Boston,
//#  MA 02111-1307  USA

#ifndef STATWTTVI_H_
#define STATWTTVI_H_

#include <string>

#include <msvis/MSVis/TransformingVi2.h>

#include <casacore/casa/aipstype.h>
#include <casacore/casa/Arrays/ArrayIter.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/scimath/StatsFramework/StatisticsAlgorithmFactory.h>

#include <msvis/MSVis/VisBuffer2.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <mstransform/TVI/StatWtClassicalDataAggregator.h>
#include <mstransform/TVI/StatWtTypes.h>
#include <mstransform/TVI/UtilsTVI.h>
#include <stdcasa/variant.h>
#include <stdcasa/StdCasa/CasacSupport.h>

#include <map>
#include <vector>
#include <utility>
#include <set>
#include <memory>

namespace casa {

class StatWtVarianceAndWeightCalculator;

namespace vi {

class StatWtTVI : public TransformingVi2 {

public:

    static const std::string CHANBIN;

    // The following fields are supported in the input configuration record
    // combine           String, if contains "corr", data will be aggregated
    //                   across correlations.
    // value in CHANBIN: Int or Quantity String, describes channel bin widths
    //                   in which to aggregate data within spectral windows
    //                   (spw boundaries are not crossed). If not supplied,
    //                   data for all channels in each spectral window are
    //                   aggregated.
    // minsamp:          Int, minimum number of samples required in an
    //                   aggregated set, if less than that, stats are not
    //                   computed and the data in the sample are flagged. If
    //                   not supplied, 2 is used.
    // statalg           String representing what statistics algorithm to use.
    //                   "cl", "ch", "f", "h".
    // maxiter           Int max number of iterations for Chauvenet algorithm
    // zscore            Double zscore for Chauvenet algorithm
    // center            String center for FitToHalf algorithm, "mean",
    //                   "median", or "zero"
    // lside             Bool side to use for FitToHalf algorithm, True means
    //                   <= center side.
    // fence             Double fence value for HingesFences algorithm
    // wtrange           Zero or two element Array<Double>. Specifies the range
    //                   of "good"
    //                   weight values. Data with weights computed to be outside
    //                   this range will be flagged. Both elements must be
    //                   non-negative. If zero length, all weights are
    //                   acceptable.
    // fitspw            String. MSSelection string representing channels to
    //                   exclude from weight computation.
    // datacolumn        String. Data column to use for computing weights.
    //                   Supports 'data' or 'corrected'. Minimum match, case
    //                   insensitive. If not provided. 'corrected' is used.
    // slidetimebin      Bool. If true, use a sliding window for binning in
    //                   time.
    // timebin           Double. Width of sliding time window. Not used if
    //                   doslidetime is not supplied or if doslidetime = false;
    StatWtTVI(
        ViImplementation2* inputVii, const casacore::Record &configuration
    );

    virtual ~StatWtTVI();

    virtual std::string ViiType() const {
        return std::string("StatWt( ") + getVii()->ViiType() + " )";
    };

    void initWeightSpectrum (const casacore::Cube<float>& wtspec);

    void initSigmaSpectrum (const casacore::Cube<float>& sigspec);

    void next();

    void origin();

    virtual void weightSpectrum(casacore::Cube<float>& wtsp) const;

    virtual void sigmaSpectrum(casacore::Cube<float>& sigmaSp) const;

    virtual void weight(casacore::Matrix<float> & wtmat) const;
    
    virtual void sigma(casacore::Matrix<float> & sigmaMat) const;

    virtual void flag(casacore::Cube<bool>& flagCube) const;

    virtual void flagRow (casacore::Vector<bool> & flagRow) const;

    void summarizeFlagging() const;

    void summarizeStats(
        double& mean, double& variance
    ) const;

    // Override unimplemented TransformingVi2 version
    void writeBackChanges(VisBuffer2* vb);

    // these are public so that class StatWt can call them. In general, other
    // clients shouldn't call them.
    static double getTimeBinWidthInSec(
        const casacore::Quantity& binWidth
    );

    static void checkTimeBinWidth(double binWidth);

protected:

    void originChunks(bool forceRewind);

    void nextChunk();
    
private:

    mutable bool _weightsComputed = false;
    mutable std::shared_ptr<bool> _mustComputeWtSp {};
    mutable casacore::Cube<float> _newWtSp {};
    mutable casacore::Matrix<float> _newWt {};
    mutable casacore::Cube<bool> _newFlag {};
    mutable casacore::Vector<bool> _newFlagRow {};
    // The key refers to the spw, the value vector refers to the
    // channel numbers within that spw that are the first, last channel pair
    // in their respective bins
    std::map<int, std::vector<StatWtTypes::ChanBin>> _chanBins {};
    int _minSamp = 2;
    bool _combineCorr {false};
    std::shared_ptr<
        casacore::StatisticsAlgorithm<
            double, casacore::Array<float>::const_iterator,
            casacore::Array<bool>::const_iterator,
            casacore::Array<double>::const_iterator
        >
    > _statAlg {} ;
    std::shared_ptr<std::pair<double, double>> _wtrange {};
    // The _chanSelFlags key is the spw. The value is a Cube for convenience
    // for subchunk computations that require the same shaped cube of flags to
    // be applied. The dimension that counts is the second (zero-based 1) as it
    // has length equal to the number of channels in the spw. A value of True
    // indicates that the channel is "flagged", ie should not be used.
    std::map<unsigned int, casacore::Cube<bool>> _chanSelFlags {};

    mutable size_t _nTotalPts = 0;
    mutable size_t _nNewFlaggedPts = 0;
    mutable size_t _nOrigFlaggedPts = 0;
    mutable StatWtTypes::Column _column = StatWtTypes::CORRECTED;
    mutable std::shared_ptr<
            std::map<unsigned int, std::pair<unsigned int, unsigned int>>
        > _samples {
        new std::map<
            unsigned int, std::pair<unsigned int, unsigned int>
        >()
    };
    // mutable std::set<casacore::uInt> _processedRowIDs {};
    // mutable std::vector<std::vector<casacore::Double>> _timeWindowWts {};
    // mutable casacore::Cube<casacore::Double> _multiLoopWeights {};
    // if False, the a sliding time window is being used
    bool _timeBlockProcessing = true;
    // we can process using classical VI/VB2 algorithm. Only happens if
    // we are not using a sliding time window and if we are not using an
    // integer number of time bins
    bool _doClassicVIVB = true;
    // if defined means we are using a window width in seconds
    std::shared_ptr<double> _binWidthInSeconds {};
    // if defined means we are using an integer number of timestamps for the
    // bin width
    std::shared_ptr<int> _nTimeStampsInBin {};

    bool _mustComputeSigma = false;
    bool _updateWeight = true;
    bool _noModel = false;

    std::shared_ptr<StatWtDataAggregator> _dataAggregator {};

    std::shared_ptr<
        casacore::ClassicalStatistics<double,
        casacore::Array<float>::const_iterator,
        casacore::Array<bool>::const_iterator>
    > _wtStats {};

    void _computeWeightSpectrumAndFlags() const;

    // combines the flag cube with the channel selection flags (if any)
    casacore::Cube<bool> _getResultantFlags(
        casacore::Cube<bool>& chanSelFlagTemplate,
        casacore::Cube<bool>& chanSelFlags,
        bool& initChanSelFlags, int spw,
        const casacore::Cube<bool>& flagCube
    ) const;

    // CAS-12358
    void _logUsedChannels() const;

    bool _parseConfiguration(const casacore::Record &configuration);
	
    std::pair<
        casacore::Cube<float>, casacore::Cube<bool>
    > _getLowerLayerWtSpFlags(size_t& nOrigFlagged) const;

    void _setChanBinMap(int binWidth);

    void _setChanBinMap(const casacore::Quantity& binWidth);

    void _setDefaultChanBinMap();

    void _clearCache();

    void _configureStatAlg(const casacore::Record& config);

};

}

}

#endif 

