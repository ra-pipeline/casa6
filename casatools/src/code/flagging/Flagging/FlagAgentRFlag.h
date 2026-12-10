#include <string>
//# FlagAgentRFlag.h: This file contains the interface definition of the FlagAgentRFlag class.
//#
//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)
//#  Copyright (C) Associated Universities, Inc. Washington DC, USA 2012, All rights reserved.
//#  Copyright (C) European Southern Observatory, 2012, All rights reserved.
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
//# $Id: $

#ifndef FlagAgentRFlag_H_
#define FlagAgentRFlag_H_

#include <flagging/Flagging/FlagAgentBase.h>
#include <casacore/casa/Utilities/DataType.h>

namespace casa { //# NAMESPACE CASA - BEGIN

/**
 * <summary>
 * A flag agent that implements the 'rflag' flagdata mode.
 * </summary>
 *
 * Uses the FlagAgentBase::ANTENNA_PAIRS iteration approach.
 *
 * Note that the user interface provided by flagdata is
 * complex/misleading in trying to replicate the use patterns of RFlag
 * in AIPS. This produces a potentially confusing pattern when
 * implementing the virtuals of FlagAgentBase. The per-channel
 * RMS/variance values are calculated in
 * computeAntennaPairFlagsCore(). Then, the overall thresholds
 * (timedev, freqdev) are calculated in getReport().  The different
 * display modes are essentially implemented in getReportCore().
 *
 * This implementation takes as reference implementation the AIPS task RFlag
 * by Erich Greisen, see
 * The AIPS Cookbook
 * Appendix E : Special Considerations for EVLA data calibration and imaging in AIPS
 * E.5 Detailed Flagging
 * http://www.aips.nrao.edu/cook.html#CEE
 */
class FlagAgentRFlag : public FlagAgentBase {

	enum optype {

		MEAN,
		ROBUST_MEAN,
		MEDIAN,
		ROBUST_MEDIAN
	};

public:

	FlagAgentRFlag(FlagDataHandler *dh, casacore::Record config, bool writePrivateFlagCube = false, bool flag = true);
	~FlagAgentRFlag();

protected:

	// Parse configuration parameters
	void setAgentParameters(casacore::Record config);

	// Compute flags for a given (time,freq) map
	bool computeAntennaPairFlags(const vi::VisBuffer2 &visBuffer, VisMapper &visibilities,FlagMapper &flags,int antenna1,int antenna2,std::vector<unsigned int> &rows);

	// Extract automatically computed thresholds to use them in the next pass
	void passIntermediate(const vi::VisBuffer2 &visBuffer);

	// Remove automatically computed thresholds for the following scans
	void passFinal(const vi::VisBuffer2 &visBuffer);

	// Convenience function to get simple averages
	double mean(std::vector<double> &data,std::vector<double> &counts);

	// Convenience function to compute median
	double median(std::vector<double> &data);

	//
	void noiseVsRef(std::vector<double> &data, double ref);

	// Convenience function to get simple averages
	double computeThreshold(std::vector<double> &data, std::vector<double> &dataSquared, std::vector<double> &counts);

	// casacore::Function to be called for each timestep/channel
	void computeAntennaPairFlagsCore(std::pair<int,int> spw_field,
										double noise,
										double scutoff,
										unsigned int timeStart,
										unsigned int timeStop,
										unsigned int centralTime,
										VisMapper &visibilities,
										FlagMapper &flags);

	void robustMean(	unsigned int timestep_i,
						unsigned int pol_k,
						unsigned int nChannels,
						double &AverageReal,
						double &AverageImag,
						double &StdReal,
						double &StdImag,
						double &SumWeightReal,
						double &SumWeightImag,
						VisMapper &visibilities,
						FlagMapper &flags);

	void simpleMedian(	unsigned int timestep_i,
						unsigned int pol_k,
						unsigned int nChannels,
						double &AverageReal,
						double &AverageImag,
						double &StdReal,
						double &StdImag,
						double &SumWeightReal,
						double &SumWeightImag,
						VisMapper &visibilities,
						FlagMapper &flags);

	// casacore::Function to return histograms
	FlagReport getReport();

	// casacore::Function to return histograms
	FlagReport getReportCore(	map< std::pair<int,int>,std::vector<double> > &data,
								map< std::pair<int,int>,std::vector<double> > &dataSquared,
								map< std::pair<int,int>,std::vector<double> > &counts,
								map< std::pair<int,int>,double > &threshold,
								FlagReport &totalReport,
								std::string label,
								double scale);

	// Dedicated method to generate threshold values
	void generateThresholds(	map< std::pair<int,int>,std::vector<double> > &data,
								map< std::pair<int,int>,std::vector<double> > &dataSquared,
								map< std::pair<int,int>,std::vector<double> > &counts,
								map< std::pair<int,int>,double > &threshold,
								std::string label);

private:

	// General parameters
	bool doflag_p;
	bool doplot_p;
	unsigned int nTimeSteps_p;
	// flagdata task param timedevscale
	double noiseScale_p;
	// flagdata task param freqdevscale
	double scutoffScale_p;

	// Spectral Robust fit
	unsigned int nIterationsRobust_p;
	std::vector<double> thresholdRobust_p;
	double spectralmin_p;
	double spectralmax_p;
	unsigned int optype_p;
	void (casa::FlagAgentRFlag::*spectralAnalysis_p)(unsigned int,unsigned int,unsigned int,double&,double&,double&,double&,double&,double&,VisMapper&,FlagMapper&);

	// Store frequency to be used in Reports
	map< std::pair<int,int>,std::vector<double> > field_spw_frequency_p;
	map< std::pair<int,int>,double > field_spw_frequencies_p;

	// casacore::Time-direction analysis
	double noise_p;
	// holds the timedev thresholds for every field-SPW pair
	map< std::pair<int,int>,double > field_spw_noise_map_p;
	map< std::pair<int,int>,bool > user_field_spw_noise_map_p;
	map< std::pair<int,int>,std::vector<double> > field_spw_noise_histogram_sum_p;
	map< std::pair<int,int>,std::vector<double> > field_spw_noise_histogram_sum_squares_p;
	map< std::pair<int,int>,std::vector<double> > field_spw_noise_histogram_counts_p;

	// Spectral analysis
	double scutoff_p;
	// holds the freqdev thresholds for every field-SPW pair
	map< std::pair<int,int>,double > field_spw_scutoff_map_p;
	map< std::pair<int,int>,bool > user_field_spw_scutoff_map_p;
	map< std::pair<int,int>,std::vector<double> > field_spw_scutoff_histogram_sum_p;
	map< std::pair<int,int>,std::vector<double> > field_spw_scutoff_histogram_sum_squares_p;
	map< std::pair<int,int>,std::vector<double> > field_spw_scutoff_histogram_counts_p;
};


} //# NAMESPACE CASA - END

#endif /* FlagAgentRFlag_H_ */

