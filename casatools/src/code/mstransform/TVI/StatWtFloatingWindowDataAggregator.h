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

#ifndef STATWTFLOATINGWINDOWDATAAGGREGATOR_H_
#define STATWTFLOATINGWINDOWDATAAGGREGATOR_H_

#include <mstransform/TVI/StatWtDataAggregator.h>

#include <casacore/casa/Arrays/Cube.h>

#include <map>

namespace casa {

namespace vi {

// Used by StatWt. Developers should not directly use this API.
// Aggregates data allowing a sliding window inside the chunk, which allows
// aggregating data that span subchunks. This algorithm is used when timebin is
// an int and or when slidetimewindow is true.

class StatWtFloatingWindowDataAggregator: public StatWtDataAggregator {

public:
    
    StatWtFloatingWindowDataAggregator() = delete;

    // out of necessity, the passed in pointer-like variables are shared with
    // the caller.
    StatWtFloatingWindowDataAggregator(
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
        bool combineCorr,
        std::shared_ptr<
            casacore::ClassicalStatistics<double,
            casacore::Array<float>::const_iterator,
            casacore::Array<bool>::const_iterator>
        >& wtStats,
        std::shared_ptr<
            const std::pair<double, double>
        > wtrange,
        std::shared_ptr<const double> binWidthInSeconds,
        std::shared_ptr<const int> nTimeStampsInBin,
        const bool timeBlockProcessing,
        std::shared_ptr<
            casacore::StatisticsAlgorithm<
                double,
                casacore::Array<float>::const_iterator,
                casacore::Array<bool>::const_iterator,
                casacore::Array<double>::const_iterator
            >
        >& statAlg, int minSamp
    );

    ~StatWtFloatingWindowDataAggregator();

    // aggregates the data and computes the weights
    void aggregate();

    void weightSingleChanBin(
        casacore::Matrix<float>& wtmat, int nrows
    ) const;

    void weightSpectrumFlags(
        casacore::Cube<float>& wtsp,
        casacore::Cube<bool>& flagCube, bool& checkFlags,
        const casacore::Vector<int>& ant1,
        const casacore::Vector<int>& ant2,
        const casacore::Vector<int>& spws,
        const casacore::Vector<double>& exposures,
        const casacore::Vector<casacore::rownr_t>& rowIDs
     ) const;

private:

    std::shared_ptr<const double> _binWidthInSeconds {};

    mutable casacore::Cube<double> _weights {};

    std::shared_ptr<const int> _nTimeStampsInBin {};

    // TODO can probably get rid of this in StatWtTVI
    // for running time window, for each subchunk, map the rowID (in the MS)
    // to the row index in the chunk
    mutable std::map<unsigned int, unsigned int>
        _rowIDInMSToRowIndexInChunk {};

    const bool _timeBlockProcessing;

    // TODO can probably get rid of this in StatWtTVI
    void _computeWeights(
        const casacore::Cube<casacore::Complex>& data,
        const casacore::Cube<bool>& flags,
        const casacore::Vector<double>& exposures,
        const std::vector<std::set<unsigned int>>& rowMap, unsigned int spw
    ) const;

    // idToChunksNeededByIDMap maps subchunkIDs to the range of subchunk IDs
    // they need. chunkNeededToIDsThatNeedChunkIDMap maps subchunk IDs that are
    // needed to the subchunkIDs that need them. min/max IDs (.first/.second)
    // in both cases
    void _limits(
        std::vector<
            std::pair<unsigned int, unsigned int>
        >& idToChunksNeededByIDMap,
        std::vector<
            std::pair<unsigned int, unsigned int>
        >& chunkNeededToIDsThatNeedChunkIDMap
    ) const;

};

}

}

#endif 
