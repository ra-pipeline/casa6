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

#ifndef STATWTCLASSICALDATAAGGREGATOR_H_
#define STATWTCLASSICALDATAAGGREGATOR_H_

#include <mstransform/TVI/StatWtDataAggregator.h>
#include <msvis/MSVis/TransformingVi2.h>

#include <map>

namespace casa {

namespace vi {

// Used by StatWt. Developers should not directly use this API.
// Aggregates data according to the fundamental VI/VB2 methodology. That is,
// only one subchunk is loaded into memory and aggregated at a time.
// This algorithm is used when timebin is a time quantity (not an int) and
// when slidetimewindow is false.

class StatWtClassicalDataAggregator: public StatWtDataAggregator {

public:
    
    StatWtClassicalDataAggregator() = delete;

    // out of necessity, the passed in pointer like variables are shared with
    // the caller.
    StatWtClassicalDataAggregator(
        ViImplementation2 *const vii,
        // std::shared_ptr<casacore::Bool>& mustComputeWtSp,
        const std::map<
            int, std::vector<StatWtTypes::ChanBin>
        >& chanBins,
        std::shared_ptr<
            std::map<unsigned int, std::pair<unsigned int, unsigned int>>
        >& samples,
        StatWtTypes::Column column, bool noModel,
        const std::map<unsigned int, casacore::Cube<bool>>&
            chanSelFlags,
        std::shared_ptr<
            casacore::ClassicalStatistics<double,
            casacore::Array<float>::const_iterator,
            casacore::Array<bool>::const_iterator>
        >& wtStats,
        std::shared_ptr<
            const std::pair<double, double>
        > wtrange, bool combineCorr,
        std::shared_ptr<
            casacore::StatisticsAlgorithm<
                double,
                casacore::Array<float>::const_iterator,
                casacore::Array<bool>::const_iterator,
                casacore::Array<double>::const_iterator
            >
        >& statAlg, int minSamp
    );

    ~StatWtClassicalDataAggregator();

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

    mutable std::map<
        StatWtTypes::BaselineChanBin, casacore::Vector<double>
    > _variances {};

    void _computeVariances(
        const std::map<
            StatWtTypes::BaselineChanBin, casacore::Cube<casacore::Complex>
        >& data,
        const std::map<
            StatWtTypes::BaselineChanBin, casacore::Cube<bool>
        >& flags,
        const std::map<
            StatWtTypes::BaselineChanBin, casacore::Vector<double>
        >& exposures
    ) const;
};

}

}

#endif 
