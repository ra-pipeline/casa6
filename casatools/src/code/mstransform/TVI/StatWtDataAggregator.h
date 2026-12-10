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

#ifndef STATWTDATAAGGREGATOR_H_
#define STATWTDATAAGGREGATOR_H_

#include <msvis/MSVis/VisBuffer2.h>
#include <casacore/scimath/StatsFramework/ClassicalStatistics.h>

#include <mstransform/TVI/StatWtTypes.h>
#include <mstransform/TVI/StatWtVarianceAndWeightCalculator.h>
#include <casacore/tables/Tables/RowNumbers.h>

#include <map>

namespace casa {

namespace vi {

// Pure virtual base class of various statwt data aggregators. Only StatWt
// needs to use this; developers should not use this code directly.

class StatWtDataAggregator {

public:
    
    StatWtDataAggregator() = delete;

    StatWtDataAggregator(
        ViImplementation2 *const vii,
        const std::map<
            int, std::vector<StatWtTypes::ChanBin>
        >& chanBins,
        std::shared_ptr<
            std::map<unsigned int, std::pair<unsigned int, unsigned int>>
        >& samples,
        StatWtTypes::Column column, bool noModel,
        const std::map<unsigned int, casacore::Cube<bool>>&
            chanSelFlags,
        // std::shared_ptr<casacore::Bool>& mustComputeWtSp,
        std::shared_ptr<
            casacore::ClassicalStatistics<double,
            casacore::Array<float>::const_iterator,
            casacore::Array<bool>::const_iterator>
        >& wtStats,
        std::shared_ptr<
            const std::pair<double, double>
        > wtrange,
        bool combineCorr,
        std::shared_ptr<
            casacore::StatisticsAlgorithm<
                double,
                casacore::Array<float>::const_iterator,
                casacore::Array<bool>::const_iterator,
                casacore::Array<double>::const_iterator
            >
        >& statAlg, int minSamp
    );

    virtual ~StatWtDataAggregator();

    // aggregates the data and computes the weights
    virtual void aggregate() = 0;
    
    bool mustComputeWtSp() const;

    void setMustComputeWtSp(std::shared_ptr<bool> mcwp);

    // gets data TVI needs
    virtual void weightSpectrumFlags(
        casacore::Cube<float>& wtsp,
        casacore::Cube<bool>& flagCube, bool& checkFlags,
        const casacore::Vector<int>& ant1,
        const casacore::Vector<int>& ant2,
        const casacore::Vector<int>& spws,
        const casacore::Vector<double>& exposures,
        const casacore::Vector<casacore::rownr_t>& rowIDs
    ) const = 0;

    virtual void weightSingleChanBin(
        casacore::Matrix<float>& wtmat, int nrows
    ) const = 0;

protected:

    ViImplementation2 *const _vii;
    const std::map<int, std::vector<StatWtTypes::ChanBin>> _chanBins;
    mutable std::set<unsigned int> _processedRowIDs {};
    mutable std::shared_ptr<
        std::map<unsigned int, std::pair<unsigned int, unsigned int>>
    > _samples {};
    std::unique_ptr<StatWtVarianceAndWeightCalculator> _varianceComputer;
    const StatWtTypes::Column _column;
    // TODO you can probably get rid of this in StatWtTVI
    const bool _noModel;
    // The _chanSelFlags key is the spw. The value is a Cube for convenience
    // for subchunk computations that require the same shaped cube of flags to
    // be applied. The dimension that counts is the second (zero-based 1) as it
    // has length equal to the number of channels in the spw. A value of True
    // indicates that the channel is "flagged", ie should not be used.
    const std::map<unsigned int, casacore::Cube<bool>>
        _chanSelFlags;
    std::shared_ptr<bool> _mustComputeWtSp {};
    std::shared_ptr<
        casacore::ClassicalStatistics<double,
        casacore::Array<float>::const_iterator,
        casacore::Array<bool>::const_iterator>
    > _wtStats;
    // TODO you can probably get rid of this in StatWtTVI
    std::shared_ptr<const std::pair<double, double>>
        _wtrange;
    const bool _combineCorr;

    // swaps ant1/ant2 if necessary
    static StatWtTypes::Baseline _baseline(
        unsigned int ant1, unsigned int ant2
    );

    // returns True if this chunk has already been processed. This can happen
    // for the last chunk.
    bool _checkFirstSubChunk(
        int& spw, bool& firstTime,
        const vi::VisBuffer2 * const vb
    ) const;

    const casacore::Cube<casacore::Complex> _dataCube(
        const VisBuffer2 *const vb
    ) const;

    // combines the flag cube with the channel selection flags (if any)
    casacore::Cube<bool> _getResultantFlags(
        casacore::Cube<bool>& chanSelFlagTemplate,
        casacore::Cube<bool>& chanSelFlags,
        bool& initChanSelFlags, int spw,
        const casacore::Cube<bool>& flagCube
    ) const;

    void _updateWtSpFlags(
        casacore::Cube<float>& wtsp,
        casacore::Cube<bool>& flags, bool& checkFlags,
        const casacore::Slicer& slice, float wt
    ) const;

};

}

}

#endif 

