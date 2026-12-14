#include <string>
//# FlagAgentRFlag.cc: This file contains the implementation of the FlagAgentRFlag class.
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

#include <flagging/Flagging/FlagAgentRFlag.h>

using std::pair;
using namespace casacore;

namespace casa { //# NAMESPACE CASA - BEGIN


FlagAgentRFlag::FlagAgentRFlag(FlagDataHandler *dh, Record config, bool writePrivateFlagCube, bool flag):
		FlagAgentBase(dh,config,ANTENNA_PAIRS,writePrivateFlagCube,flag)
{
	setAgentParameters(config);

	// Request pre-loading spw
	flagDataHandler_p->preLoadColumn(VisBufferComponent2::SpectralWindows);
	// flagDataHandler_p->preLoadColumn(vi::Freq);

	// Initialize parameters for robust stats (spectral analysis)
	nIterationsRobust_p = 12;
	thresholdRobust_p = vector<double>(nIterationsRobust_p);
	thresholdRobust_p[0] = 6.0;
	thresholdRobust_p[1] = 5.0;
	thresholdRobust_p[2] = 4.0;
	thresholdRobust_p[3] = 3.6;
	thresholdRobust_p[4] = 3.2;
	thresholdRobust_p[5] = 3.0;
	thresholdRobust_p[6] = 2.7;
	thresholdRobust_p[7] = 2.6;
	thresholdRobust_p[8] = 2.5;
	thresholdRobust_p[9] = 2.5;
	thresholdRobust_p[10] = 2.5;
	thresholdRobust_p[11] = 3.5;
}

FlagAgentRFlag::~FlagAgentRFlag()
{
	// Compiler automagically calls FlagAgentBase::~FlagAgentBase()
}

void FlagAgentRFlag::setAgentParameters(Record config)
{
	logger_p->origin(LogOrigin(agentName_p,__FUNCTION__));

	int exists;

	// Determine if we have to apply the flags in the modified flag cube
	std::string display("none");
	exists = config.fieldNumber ("display");
	if (exists >= 0)
	{
	        if( config.type(exists) != TpString )
	        {
			 throw( AipsError ( "Parameter 'display' must be of type 'string'" ) );
	        }
		display = config.asString("display");
		*logger_p << LogIO::NORMAL << " display is: " << display << LogIO::POST;
	}

	// Determine if we have to generate plot reports.
	if ( (display == std::string("report")) or (display == std::string("both")) )
	{
		doplot_p = true;
	}
	else
	{
	        doplot_p = false;
	}

	// Do we actually flag, or just calculate thresholds without applying flags?
	bool writeflags(display != "report");
	exists = config.fieldNumber ("writeflags");
	if (exists >= 0)
	{
		if( config.type(exists) != TpBool )
		{
			throw( AipsError ( "Parameter 'writeflags' must be of type 'bool'" ) );
		}
		writeflags = config.asBool("writeflags");
		*logger_p << LogIO::NORMAL << " writeflags is: " << writeflags << LogIO::POST;
	}

	if( (writeflags == true) or (display == std::string("data")) or (display == std::string("both")) )
	{
		doflag_p = true;
		*logger_p << LogIO::NORMAL << " (writeflags OR display)=(" <<  writeflags << "," << display << "), will apply flags on modified flag cube " << LogIO::POST;
	}
	else
	{
		doflag_p = false;
	}

	// AIPS RFlag FPARM(1)
	exists = config.fieldNumber ("winsize");
	if (exists >= 0)
	{
	        if( config.type(exists) != TpInt )
	        {
			 throw( AipsError ( "Parameter 'winsize' must be of type 'Int'" ) );
	        }
		
		nTimeSteps_p = config.asuInt("winsize");
	}
	else
	{
		nTimeSteps_p = 3;
	}
	
	*logger_p << logLevel_p << " winsize is " << nTimeSteps_p << LogIO::POST;

	// AIPS RFlag FPARM(5)
	exists = config.fieldNumber ("spectralmax");
	if (exists >= 0)
	{
	        if( config.type(exists) != TpDouble && config.type(exists) != TpFloat  && config.type(exists) != TpInt)
	        {
			 throw( AipsError ( "Parameter 'spectralmax' must be of type 'double'" ) );
	        }
		
		spectralmax_p = config.asDouble("spectralmax");
	}
	else
	{
		spectralmax_p  = 1E6;
	}
	
	*logger_p << logLevel_p << " spectralmax is " << spectralmax_p << LogIO::POST;

	// AIPS RFlag FPARM(6)
	exists = config.fieldNumber ("spectralmin");
	if (exists >= 0)
	{
	        if( config.type(exists) != TpDouble && config.type(exists) != TpFloat && config.type(exists) != TpInt )
	        {
			 throw( AipsError ( "Parameter 'spectralmin' must be of type 'double'" ) );
	        }
		
		spectralmin_p = config.asDouble("spectralmin");
	}
	else
	{
		spectralmin_p = 0;
	}

	*logger_p << logLevel_p << " spectralmin is " << spectralmin_p << LogIO::POST;

	// AIPS RFlag OPTYPE (type of operation for spectral analysis)
	std::string optype("MEDIAN");
	optype_p = MEDIAN;
	spectralAnalysis_p = &FlagAgentRFlag::simpleMedian;
	exists = config.fieldNumber ("optype");
	if (exists >= 0)
	{
		if( config.type(exists) != TpString )
		{
			throw( AipsError ( "Parameter 'optype' must be of type 'string'" ) );
		}

		optype = config.asString("optype");
		casacore::ToUpperCaseInPlace(optype);

		if (optype == std::string("MEDIAN"))
		{
			optype_p = MEDIAN;
			spectralAnalysis_p = &FlagAgentRFlag::simpleMedian;
			*logger_p << LogIO::NORMAL << " optype for spectral analysis is simple median" << LogIO::POST;
		}
		else if (optype == std::string("RMEDIAN"))
		{
			optype_p = ROBUST_MEDIAN;
			*logger_p << LogIO::NORMAL << " optype for spectral analysis is robust median" << LogIO::POST;
		}
		else if (optype == std::string("MEAN"))
		{
			optype_p = MEAN;
			*logger_p << LogIO::NORMAL << " optype for spectral analysis is simple mean" << LogIO::POST;
		}
		else if (optype == std::string("RMEAN"))
		{
			optype_p = ROBUST_MEAN;
			spectralAnalysis_p = &FlagAgentRFlag::robustMean;
			*logger_p << LogIO::NORMAL << " optype for spectral analysis is robust mean" << LogIO::POST;
		}
		else
		{
			optype_p = MEDIAN;
			spectralAnalysis_p = &FlagAgentRFlag::simpleMedian;
			*logger_p << LogIO::NORMAL << " optype for spectral analysis is simple median" << LogIO::POST;
		}
	}

	// AIPS RFlag FPARM(9)
	exists = config.fieldNumber ("timedevscale");
	if (exists >= 0)
	{
	        if( config.type(exists) != TpDouble && config.type(exists) != TpFloat  && config.type(exists) != TpInt)
	        {
			 throw( AipsError ( "Parameter 'timedevscale' must be of type 'double'" ) );
	        }
		
		noiseScale_p = config.asDouble("timedevscale");
	}
	else
	{
		noiseScale_p  = 5;
	}

	*logger_p << logLevel_p << " timedevscale is " << noiseScale_p << LogIO::POST;
	const auto thresholds_note = "Note: not applying flags, simply calculating "
	  "thresholds (action not 'apply')";
	if (not writeflags) {
	  *logger_p << logLevel_p << " " << thresholds_note <<
	    " so timedevscale is not used." << LogIO::POST;
	}

	// AIPS RFlag FPARM(10)
	exists = config.fieldNumber ("freqdevscale");
	if (exists >= 0)
	{
	        if( config.type(exists) != TpDouble && config.type(exists) != TpFloat  && config.type(exists) != TpInt )
	        {
		         throw( AipsError ( "Parameter 'freqdevscale' must be of type 'double'" ) );
	        }
		
		scutoffScale_p = config.asDouble("freqdevscale");
	}
	else
	{
		scutoffScale_p = 5;
	}

	*logger_p << logLevel_p << " freqdevscale is " << scutoffScale_p << LogIO::POST;
	if (not writeflags) {
	  *logger_p << logLevel_p << " " << thresholds_note <<
	    "so freqdevscale is not used." << LogIO::POST;
	}

	// timedev - Matrix for time analysis deviation thresholds - (old AIPS RFlag FPARM(3)/NOISE)
	noise_p = 0;
	exists = config.fieldNumber ("timedev");
        bool nonempty = exists >= 0;
        // Special empty values
        if (nonempty) {
            // when no value is given to timedev, it 'exists' but as an empty string
            if (casacore::TpString == config.type(exists)) {
                auto value = config.asString(exists);
                if (0 == value.length()) {
                    nonempty = false;
                }
            }
            // "timedev=[]" arrives here as an empty array of bool!
            else if (casacore::TpArrayBool == config.type(exists)) {
                auto tdev = config.asArrayBool(RecordFieldId("timedev"));
                if (0 == tdev.size()) {
                    nonempty = false;
                }
            }
        }
        if (nonempty)
	{
	  if ( config.type( exists ) == casacore::TpFloat ||  config.type( exists ) == casacore::TpDouble || config.type(exists) == casacore::TpInt )
		{
			noise_p = config.asDouble("timedev");
			*logger_p << logLevel_p << " timedev (same for all fields and spws) "
			  "is " << noise_p  << LogIO::POST;
		}
		else if( config.type(exists) == casacore::TpArrayDouble || config.type(exists) == casacore::TpArrayFloat || config.type(exists) == casacore::TpArrayInt)
		{
			Matrix<double> timedev = config.asArrayDouble( RecordFieldId("timedev") );
			if(timedev.ncolumn()==3)
			{
				*logger_p << logLevel_p << " timedev [field,spw,dev] is "
					  << timedev << LogIO::POST;

			    IPosition shape = timedev.shape();
			    unsigned int nDevs = shape[0];
			    for(unsigned int dev_i=0; dev_i<nDevs; ++dev_i)
			    {
			    	auto field_spw = std::make_pair((int)timedev(dev_i, 0),
								(int)timedev(dev_i, 1));
			    	field_spw_noise_map_p[field_spw] = timedev(dev_i, 2);
			    	user_field_spw_noise_map_p[field_spw] = true;
			    	*logger_p << LogIO::DEBUG1 << "timedev matrix - field=" << timedev(dev_i,0) << " spw=" << timedev(dev_i,1) << " dev=" << timedev(dev_i,2) << LogIO::POST;
			    }
			}
			else
			{
			  throw( AipsError( " Matrix for time analysis deviation thresholds (timedev) must have 3 columns [[field,spw,dev]]. Set to [] to use automatically-computed thresholds." ) );
			}
		}
		else
		{
                    if (writeflags) {
                        // action='calculate' (not writeflags) will pass the file name if
                        // given. But we still want to accept the values to compute stats,
                        // if they're valid
                        // (see for example test_rflag_CAS_5037 / test_rflag_return_dict1)
                        throw AipsError("The timedev value given cannot be interpreted as a "
                                        "numerical value or array of numerical values. Refusing "
                                        "to run RFlag!");
                    }
		}
	}
	else
	{
	        *logger_p << logLevel_p << "No timedev value given. Will Use automatically "
                    "computed values if applying flags." << LogIO::POST;
		// noise_p initialized to 0 above.
	}


	// freqdev - Matrix for time analysis deviation thresholds (freqdev) - (old AIPS RFlag FPARM(4)/SCUTOFF)
	scutoff_p = 0;
	exists = config.fieldNumber ("freqdev");
        nonempty = exists >= 0;
        // Special empty values
        if (nonempty) {
            // when no value is given to freqdev, it 'exists' but as an empty string
            if (casacore::TpString == config.type(exists)) {
                auto value = config.asString(exists);
                if (0 == value.length()) {
                    nonempty = false;
                }
            }
            // "freqdev=[]" arrives here as an empty array of bool!
            else if (casacore::TpArrayBool == config.type(exists)) {
                auto fdev = config.asArrayBool(RecordFieldId("freqdev"));
                if (0 == fdev.size()) {
                    nonempty = false;
                }
            }
        }
        if (nonempty)
	{
		if ( config.type( exists ) == casacore::TpFloat ||  config.type( exists ) == casacore::TpDouble  || config.type(exists) == casacore::TpInt )
		{
			scutoff_p = config.asDouble("freqdev");
			*logger_p << logLevel_p << " freqdev (same for all fields and spws) "
			  "is " << scutoff_p << LogIO::POST;
		}
		else if( config.type(exists) == casacore::TpArrayDouble || config.type(exists) == casacore::TpArrayFloat || config.type(exists) == casacore::TpArrayInt)
		{
			Matrix<double> freqdev = config.asArrayDouble( RecordFieldId("freqdev") );
			if(freqdev.ncolumn()==3)
			{
				*logger_p << logLevel_p << " freqdev [field,spw,dev] is " <<
				  freqdev << LogIO::POST;

			    IPosition shape = freqdev.shape();
			    unsigned int nDevs = shape[0];
			    for(unsigned int dev_i=0; dev_i<nDevs; ++dev_i)
			    {
			    	auto field_spw = std::make_pair(static_cast<int>(freqdev(dev_i, 0)),
								static_cast<int>(freqdev(dev_i, 1)));
			    	field_spw_scutoff_map_p[field_spw] = freqdev(dev_i, 2);
			    	user_field_spw_scutoff_map_p[field_spw] = true;
				*logger_p << LogIO::DEBUG1 << "freqdev matrix - field=" << freqdev(dev_i,0) << " spw=" << freqdev(dev_i,1) << " dev=" << freqdev(dev_i,2) << LogIO::POST;
			    }
			}
			else
			{
			  throw( AipsError( " Matrix for spectral analysis deviation thresholds (freqdev) must have 3 columns [[field,spw,dev]]. Set to [] to use automatically-computed thresholds." ) );
			}
		}
		else
		{
                    if (writeflags) {
                        throw AipsError("The freqdev value given cannot be interpreted as a "
                                        "numerical value or array of numerical values. Refusing "
                                        "to run RFlag!");
                    }
		}
	}
	else
	{
	        *logger_p << logLevel_p << "No freqdev value given. Will Use automatically "
                    "computed values if applying flags." << LogIO::POST;
		// scutoff initialized to zero above.
	}

	return;
}

double FlagAgentRFlag::mean(vector<double> &data,vector<double> &counts)
{
	double sumAvg = 0;
	double avg = 0;

	if (data.size() == 0)
	{
		for (size_t index = 0; index < data.size(); ++index)
		{
			if (counts[index] > 0)
			{
				sumAvg += data[index]/counts[index];
			}
		}
		avg = sumAvg/data.size();
	}
	else
	{
		avg = 0;
	}

	return avg;
}

void FlagAgentRFlag::noiseVsRef(vector<double> &data, double ref)
{
	for (size_t index = 0; index < data.size(); ++index)
	{
		data[index] -= ref;
	}

	return;
}

double FlagAgentRFlag::median(vector<double> &data)
{
	double med;
	vector<double> datacopy = data;
	sort(data.begin(),data.end());

	if (data.size() == 0)
	{
		med = 0;
	}
	else if (data.size() % 2 == 1)
	{
		med = data[(data.size()-1)/2];
	}
	else
	{
		med = 0.5*(data[data.size()/2] + data[(data.size()/2)-1]);
	}

	return med;
}

double FlagAgentRFlag::computeThreshold(vector<double> &data,vector<double> &/*dataSquared*/,vector<double> &counts)
{
	// Declare working variables
	double avg;//,avgSquared,std;

	// Produce samples for median
	vector<double> samplesForMedian(data.size(),0);
	for (size_t index = 0; index < data.size(); ++index)
	{
		if (counts[index] > 0)
		{
			avg = data[index]/counts[index];
			samplesForMedian[index] = avg;
		}
	}

	// Compute median
	double med = median(samplesForMedian);

	// Produce samples for median absolute deviation
	vector<double> samplesForMad(samplesForMedian.size(),0);
	for (size_t index = 0; index < samplesForMedian.size(); ++index)
	{
		samplesForMad[index] = abs(samplesForMedian[index] - med);
	}

	// Compute median absolute deviation
	double mad = median(samplesForMad);

	return (med + 1.4826*mad);
}

/**
 * This will calculate the timedev and freqdev thresholds, using the
 * RMS/variance values calculated in computeAntennaPairFlagsCore(()
 * (into the field_spw_noise_histogram_).
 *
 * @return a FlagReport with the overall thresholds (timedev and
 * freqdev thresholds for every field-SPW pair).
 */
FlagReport FlagAgentRFlag::getReport()
{
    FlagReport totalRep(std::string("list"),agentName_p);

    if (doflag_p) {
        return totalRep;
    }

    FlagReport plotRepCont(std::string("list"),agentName_p);

    // Calculate thresholds
    generateThresholds(	field_spw_noise_histogram_sum_p,
			field_spw_noise_histogram_sum_squares_p,
			field_spw_noise_histogram_counts_p,
			field_spw_noise_map_p,
			"Time analysis");
    generateThresholds(	field_spw_scutoff_histogram_sum_p,
			field_spw_scutoff_histogram_sum_squares_p,
			field_spw_scutoff_histogram_counts_p,
			field_spw_scutoff_map_p,
			"Spectral analysis");

    // Threshold reports (should be returned if params were calculated)
    Record threshList;
    int nEntriesNoise = field_spw_noise_map_p.size();
    int nEntriesScutoff = field_spw_scutoff_map_p.size();

    if(nEntriesNoise > 0 || nEntriesScutoff > 0)
    {
        Matrix<double> timedev(nEntriesNoise,3), freqdev(nEntriesScutoff,3);
        int threshCountTime = 0, threshCountFreq = 0;
        pair<int,int> field_spw;
        for (auto spw_field_iter = field_spw_noise_map_p.begin();
             spw_field_iter != field_spw_noise_map_p.end();
             ++spw_field_iter)
        {
            field_spw = spw_field_iter->first;

            timedev(threshCountTime,0) = field_spw.first;
            timedev(threshCountTime,1) = field_spw.second;
            timedev(threshCountTime,2) = field_spw_noise_map_p[field_spw];
            ++threshCountTime;
        }

        for (auto spw_field_iter = field_spw_scutoff_map_p.begin();
             spw_field_iter != field_spw_scutoff_map_p.end();
             ++spw_field_iter)
        {
            field_spw = spw_field_iter->first;

            freqdev(threshCountFreq,0) = field_spw.first;
            freqdev(threshCountFreq,1) = field_spw.second;
            freqdev(threshCountFreq,2) = field_spw_scutoff_map_p[field_spw];
            ++threshCountFreq;
        }

        threshList.define( RecordFieldId("timedev") , timedev );
        threshList.define( RecordFieldId("freqdev") , freqdev );

        FlagReport returnThresh("rflag",agentName_p, threshList);
        totalRep.addReport(returnThresh);
    }

    // Add the plot-reports last. Display needs plot-reports to be at the end of the list
    // Should be fixed in the display agent....
    if(doplot_p==true)
    {
        // Plot reports (should be returned if params were calculated and display is activated)
        getReportCore(field_spw_noise_histogram_sum_p,
                      field_spw_noise_histogram_sum_squares_p,
                      field_spw_noise_histogram_counts_p,
                      field_spw_noise_map_p,
                      plotRepCont,
                      "Time analysis",
                      noiseScale_p);
        getReportCore(field_spw_scutoff_histogram_sum_p,
                      field_spw_scutoff_histogram_sum_squares_p,
                      field_spw_scutoff_histogram_counts_p,
                      field_spw_scutoff_map_p,
                      plotRepCont,
                      "Spectral analysis",
                      scutoffScale_p);

        int nReports = plotRepCont.nReport();
        for (int report_idx=0; report_idx<nReports; ++report_idx)
        {
            FlagReport report_i;
            bool valid = plotRepCont.accessReport(report_idx,report_i);
            if (valid) totalRep.addReport(report_i);
        }
    }

    return totalRep;
}

FlagReport FlagAgentRFlag::getReportCore(	map< pair<int,int>,vector<double> > &data,
											map< pair<int,int>,vector<double> > &dataSquared,
											map< pair<int,int>,vector<double> > &counts,
											map< pair<int,int>,double > &threshold,
											FlagReport &totalReport,
											std::string label,
											double scale)
{
    // Set logger origin
    logger_p->origin(LogOrigin(agentName_p,__FUNCTION__,WHERE));

    // First of all determine each SPW frequency in order to produce ordered vectors
    pair<int,int> current_field_spw;
    map< int, vector<pair<double,int> > > field_spw_order;
    for (auto field_spw_iter = data.begin();
	 field_spw_iter != data.end();
	 ++field_spw_iter)
    {
    	current_field_spw = field_spw_iter->first;
    	auto freq_spw = std::make_pair(field_spw_frequencies_p[current_field_spw],current_field_spw.second);
    	field_spw_order[current_field_spw.first].push_back(freq_spw);
    }


    // Now iterate over the field-frequency-spw map, and sort it on the fly
    int field,spw;
    double spwStd;
    std::string fieldName;
    for (auto field_freq_spw_iter = field_spw_order.begin();
	 field_freq_spw_iter != field_spw_order.end();
	 ++field_freq_spw_iter)
    {
    	// Get field
    	field = field_freq_spw_iter->first;
    	fieldName = flagDataHandler_p->fieldNames_p->operator()(field);

    	// Create specific report per field
        FlagReport fieldReport = FlagReport("plotpoints",agentName_p,fieldName + std::string(" - ") + std::string(label), "Frequency (GHz)", "Deviation");

    	// Sort SPWs by ascending frequency
    	sort(field_freq_spw_iter->second.begin(),field_freq_spw_iter->second.end());

    	// Initialize tmp vectors
        vector<double> total_frequency;
        vector<double> total_threshold;
        vector<double> total_threshold_squared;
        vector<double> total_threshold_counts;
        vector<float> total_threshold_spw_average;
        vector<float> spw_separator_frequency;
        vector<float> spw_separator_central;
        vector<float> spw_separator_bar;

    	// Log info
    	*logger_p << logLevel_p << label.c_str() << " gathering stats for field "
    			<< field << " (" << fieldName << ")" << LogIO::POST;

    	// Now iterate over SPWs
    	for (unsigned int spw_i=0; spw_i<field_freq_spw_iter->second.size(); ++spw_i)
    	{
    		// Get SPW
    		spw = field_freq_spw_iter->second[spw_i].second;

    		// Create field-spw pair for accessing the data
    		current_field_spw = std::make_pair(field,spw);

    		// Access the data for this specific field-spw
		vector<double> &current_spw_frequency = field_spw_frequency_p[current_field_spw];
		vector<double> &current_spw_threshold = data[current_field_spw];
		vector<double> &current_spw_threshold_squared = dataSquared[current_field_spw];
		vector<double> &current_spw_threshold_counts = counts[current_field_spw];

        	// Insert this field-spw data in total arrays
        	total_frequency.insert(total_frequency.end(),current_spw_frequency.begin(),current_spw_frequency.end());
        	total_threshold.insert(total_threshold.end(),current_spw_threshold.begin(),current_spw_threshold.end());
        	total_threshold_squared.insert(total_threshold_squared.end(),current_spw_threshold_squared.begin(),current_spw_threshold_squared.end());
        	total_threshold_counts.insert(total_threshold_counts.end(),current_spw_threshold_counts.begin(),current_spw_threshold_counts.end());

        	// Prepare threshold array for plotting (note: display using scale factor)
        	spwStd = scale * threshold[current_field_spw];
        	vector<float> aux(current_spw_threshold.size(),spwStd);
        	total_threshold_spw_average.insert(total_threshold_spw_average.end(),aux.begin(),aux.end());

        	// Prepare bars for separating SPWs
        	spw_separator_frequency.push_back(current_spw_frequency[0]);
        	spw_separator_central.push_back(0);
        	spw_separator_bar.push_back(spwStd);
        	spw_separator_frequency.push_back(current_spw_frequency[current_spw_frequency.size()-1]);
        	spw_separator_central.push_back(0);
        	spw_separator_bar.push_back(spwStd);
    	}

    	// Now copy values from std::vector to casa::vector
        size_t idx = 0;
        double avg,sumSquare,variance = 0;
        // Vector<Float> threshold_index(total_threshold_counts.size(),0);
        Vector<float> threshold_frequency(total_threshold_counts.size(),0);
        Vector<float> threshold_avg(total_threshold_counts.size(),0);
        Vector<float> threshold_up(total_threshold_counts.size(),0);
        //Vector<Float> threshold_down(total_threshold_counts.size(),0);
        //Vector<Float> threshold_variance(total_threshold_counts.size(),0);
        Vector<float> threshold_dev(total_threshold_counts.size(),0);
        for (auto iter = total_threshold.begin(); iter != total_threshold.end(); ++iter)
        {
        	// threshold_index(idx) = idx;
        	threshold_frequency(idx) = total_frequency[idx];
        	threshold_dev(idx) = total_threshold_spw_average[idx];
        	if (total_threshold_counts[idx] > 0)
        	{
        		avg = total_threshold[idx]/total_threshold_counts[idx];
        		sumSquare = total_threshold_squared[idx]/total_threshold_counts[idx];
        	}
        	else
        	{
        		avg = 0;
        		sumSquare = 0;
        	}

        	variance = sumSquare - avg*avg;
        	variance = sqrt(variance > 0?  variance:0);

        	threshold_avg(idx) = avg;
        	threshold_up(idx) = avg+variance;
        	//threshold_down(idx) = avg-variance;
        	//threshold_variance(idx) = variance; // New
        	++idx;
        }

        // Finally add plots to field report
        fieldReport.addData("line", threshold_frequency,threshold_dev,"",Vector<float>(),"rflag threshold");
        fieldReport.addData("line",threshold_frequency,threshold_up,"",Vector<float>(),"median_deviation + variance");
        fieldReport.addData("scatter",threshold_frequency,threshold_avg,"",Vector<float>(),"median_deviation");
        // fieldReport.addData("line", threshold_frequency,threshold_down,"",Vector<Float>(),"median_deviation - variance");
        Vector<float> const xData(spw_separator_frequency);
        Vector<float> const yData(spw_separator_central);
        Vector<float> const error(spw_separator_bar);
        fieldReport.addData("scatter", xData, yData, "separator", error, "SPW separator");

        // Add bars to separate SPWs
        totalReport.addReport(fieldReport);
    }
    
    return totalReport;
}

void FlagAgentRFlag::generateThresholds(map< pair<int,int>,vector<double> > &data,
					map< pair<int,int>,vector<double> > &dataSquared,
					map< pair<int,int>,vector<double> > &counts,
					map< pair<int,int>,double > &threshold,
					std::string label)
{
    // Set logger origin
    logger_p->origin(LogOrigin(agentName_p,__FUNCTION__,WHERE));

    // First of all determine each SPW frequency in order to produce ordered vectors
    pair<int,int> current_field_spw;
    for (auto field_spw_iter = data.begin(); field_spw_iter != data.end();
	 ++field_spw_iter)
    {
    	current_field_spw = field_spw_iter->first;

    	// Compute threshold
    	threshold[current_field_spw] = computeThreshold(data[current_field_spw],
							dataSquared[current_field_spw],
							counts[current_field_spw]);

    	// Log info
        auto nfreq = field_spw_frequency_p[current_field_spw].size();
	auto freqStart = field_spw_frequency_p[current_field_spw][0];
	auto freqEnd = field_spw_frequency_p[current_field_spw][nfreq-1];
    	*logger_p << logLevel_p << label.c_str() << " - Field " << current_field_spw.first
		  << " - Spw " << current_field_spw.second
		  << " - Frequency " << freqStart << "~" << freqEnd << "GHz"
		  << " threshold (over baselines/timesteps) avg: "
		  << threshold[current_field_spw] << LogIO::POST;
    }

    return;
}

void FlagAgentRFlag::computeAntennaPairFlagsCore(pair<int,int> spw_field,
						 double noise,
						 double scutoff,
						 unsigned int timeStart,
						 unsigned int timeStop,
						 unsigned int centralTime,
						 VisMapper &visibilities,
						 FlagMapper &flags)
{
  // Get flag cube size
  int nPols,nChannels,nTimesteps;
  visibilities.shape(nPols, nChannels, nTimesteps);

  // Declare variables
  Complex visibility;
  double SumWeight = 0;
  double SumWeightReal = 0;
  double SumWeightImag = 0;
  double StdTotal = 0;
  double SumReal = 0;
  double SumRealSquare = 0;
  double AverageReal = 0;
  double StdReal = 0;
  double SumImag = 0;
  double SumImagSquare = 0;
  double AverageImag = 0;
  double StdImag = 0;
  double deviationReal = 0;
  double deviationImag = 0;

  // Time-Direction analysis: Fix channel/polarization and compute stats with all time-steps
  // NOTE: It is better to operate in channel/polarization sequence for data contiguity
  if ( (noise <= 0) or ((noise >= 0) and (doflag_p == true) and (prepass_p == false)) )
    {
      for (unsigned int chan_j=0; chan_j<(unsigned int)nChannels; ++chan_j)
	{
	  // Compute variance
	  for (unsigned int pol_k=0;pol_k<(unsigned int)nPols; ++pol_k)
	    {
	      SumWeight = 0;
	      StdTotal = 0;
	      SumReal = 0;
	      SumRealSquare = 0;
	      AverageReal = 0;
	      StdReal = 0;
	      SumImag = 0;
	      SumImagSquare = 0;
	      AverageImag = 0;
	      StdImag = 0;

	      for (unsigned int timestep_i=timeStart; timestep_i<=(unsigned int) timeStop; ++timestep_i)
		{
		  // Ignore data point if it is already flagged
		  // NOTE: In our case visibilities come w/o weights, so we check vs flags instead
		  if (flags.getOriginalFlags(pol_k,chan_j,timestep_i)) continue;

		  visibility = visibilities.correlationProduct(pol_k,chan_j,timestep_i);
		  SumWeight += 1;
		  SumReal += visibility.real();
		  SumRealSquare += visibility.real()*visibility.real();
		  SumImag += visibility.imag();
		  SumImagSquare += visibility.imag()*visibility.imag();
		}

	      // Now flag all timesteps if variance is greater than threshold
	      // NOTE: In our case, SumWeight is zero when all the data is already flagged so we don't need to re-flag it
	      if (SumWeight > 0)
		{
		  AverageReal = SumReal / SumWeight;
		  SumRealSquare = SumRealSquare / SumWeight;
		  StdReal = SumRealSquare - AverageReal * AverageReal;

		  AverageImag = SumImag / SumWeight;
		  SumImagSquare = SumImagSquare / SumWeight;
		  StdImag = SumImagSquare - AverageImag * AverageImag;

		  // NOTE: It it not necessary to extract the square root if then we are going to pow2
		  // StdReal = sqrt (StdReal > 0?  StdReal:0);
		  // StdImag = sqrt (StdImag > 0?  StdImag:0);
		  // StdTotal = sqrt (StdReal*StdReal + StdImag*StdImag);
		  StdReal = StdReal > 0?  StdReal:0;
		  StdImag = StdImag > 0?  StdImag:0;
		  StdTotal = sqrt(StdReal + StdImag);

		  // Apply flags or generate histogram?
		  // NOTE: AIPS RFlag has the previous code duplicated in two separated
		  // routines, but I don't see a reason to do this, performance-wise
		  if (noise <= 0)
		    {
		      field_spw_noise_histogram_counts_p[spw_field][chan_j] += 1;
		      field_spw_noise_histogram_sum_p[spw_field][chan_j]  += StdTotal;
		      field_spw_noise_histogram_sum_squares_p[spw_field][chan_j]  += StdTotal*StdTotal;
		    }

		  if (noise >=0 and StdTotal > noise)
		    {
		      for (unsigned int timestep_i=timeStart; timestep_i<=timeStop; ++timestep_i)
			{
			  if (!flags.getModifiedFlags(pol_k,chan_j,timestep_i))
			    {
			      flags.setModifiedFlags(pol_k,chan_j,timestep_i);
			      visBufferFlags_p += 1;
			    }
			}
		    }
		}
	    }
	}
    }

  // Spectral analysis: Fix timestep/polarization and compute stats with all channels
  if ( (scutoff <= 0) or ((scutoff >= 0) and (doflag_p == true) and (prepass_p == false)) )
    {
      for (unsigned int timestep_i=centralTime; timestep_i<=centralTime; ++timestep_i)
	{
	  for (unsigned int pol_k=0; pol_k<(unsigned int) nPols; ++pol_k)
	    {

	      (*this.*spectralAnalysis_p)(	timestep_i,
						pol_k,
						nChannels,
						AverageReal,
						AverageImag,
						StdReal,
						StdImag,
						SumWeightReal,
						SumWeightImag,
						visibilities,
						flags);

	      if (scutoff <= 0)
		{
		  for (unsigned int chan_j=0; chan_j<(unsigned int) nChannels; ++chan_j)
		    {
		      // Ignore data point if it is already flagged
		      // NOTE: In our case visibilities come w/o weights, so we check vs flags instead
		      if (flags.getOriginalFlags(pol_k,chan_j,timestep_i)) continue;

		      visibility = visibilities.correlationProduct(pol_k,chan_j,timestep_i);

		      if (SumWeightReal > 0)
			{
			  deviationReal = abs(visibility.real()-AverageReal);
			  field_spw_scutoff_histogram_counts_p[spw_field][chan_j]  += 1;
			  field_spw_scutoff_histogram_sum_p[spw_field][chan_j]  += deviationReal;
			  field_spw_scutoff_histogram_sum_squares_p[spw_field][chan_j]  += deviationReal*deviationReal;
			}

		      if (SumWeightImag > 0)
			{
			  deviationImag = abs(visibility.imag()-AverageImag);
			  field_spw_scutoff_histogram_counts_p[spw_field][chan_j]  += 1;
			  field_spw_scutoff_histogram_sum_p[spw_field][chan_j]  += deviationImag;
			  field_spw_scutoff_histogram_sum_squares_p[spw_field][chan_j]  += deviationImag*deviationImag;
			}
		    }
		}

	      if (scutoff >=0)
		{
		  // Flag all channels?
		  if (	(StdReal > spectralmax_p) or
			(StdImag > spectralmax_p) or
			(StdReal < spectralmin_p) or
			(StdImag < spectralmin_p)		)
		    {
		      for (unsigned int chan_j=0; chan_j<(unsigned int) nChannels; ++chan_j)
			{
			  if (!flags.getModifiedFlags(pol_k,chan_j,timestep_i))
			    {
			      flags.setModifiedFlags(pol_k,chan_j,timestep_i);
			      visBufferFlags_p += 1;
			    }
			}
		    }
		  // Check each channel separately vs the scutoff level
		  else
		    {
		      for (unsigned int chan_j=0; chan_j<(unsigned int) nChannels; ++chan_j)
			{
			  visibility = visibilities.correlationProduct(pol_k,chan_j,timestep_i);
			  if (	(abs(visibility.real()-AverageReal)>scutoff) or
				(abs(visibility.imag()-AverageImag)>scutoff)	)
			    {
			      if (!flags.getModifiedFlags(pol_k,chan_j,timestep_i))
				{
				  flags.setModifiedFlags(pol_k,chan_j,timestep_i);
				  visBufferFlags_p += 1;
				}
			    }
			}
		    }
		}
	    }
	}
    }

  return;
}

void FlagAgentRFlag::robustMean(	unsigned int timestep_i,
									unsigned int pol_k,
									unsigned int nChannels,
									double &AverageReal,
									double &AverageImag,
									double &StdReal,
									double &StdImag,
									double &SumWeightReal,
									double &SumWeightImag,
									VisMapper &visibilities,
									FlagMapper &flags)
{
	// NOTE: To apply the robust coefficients we need some initial values of avg/std
	//       In AIPS they simply use Std=1000 for the first iteration
	//       I'm not very convinced with this but if we have to cross-validate...
	AverageReal = 0;
	AverageImag = 0;
	StdReal = 1000.0;
	StdImag = 1000.0;
	SumWeightReal = 0;
	SumWeightImag = 0;

	// Temporal working variables
	Complex visibility;
	double SumReal = 0;
	double SumRealSquare = 0;
	double SumImag = 0;
	double SumImagSquare = 0;

	for (unsigned int robustIter=0; robustIter<nIterationsRobust_p; ++robustIter)
	{
		SumWeightReal = 0;
		SumWeightImag = 0;
		SumReal = 0;
		SumRealSquare = 0;
		SumImag = 0;
		SumImagSquare = 0;

		for (unsigned int chan_j=0; chan_j<(unsigned int) nChannels; ++chan_j)
		{
			// Ignore data point if it is already flagged or weight is <= 0
			// NOTE: In our case visibilities come w/o weights, so we check only vs flags
			if (flags.getOriginalFlags(pol_k,chan_j,timestep_i)) continue;

			visibility = visibilities.correlationProduct(pol_k,chan_j,timestep_i);
			if (abs(visibility.real()-AverageReal)<thresholdRobust_p[robustIter]*StdReal)
			{
				SumWeightReal += 1;
				SumReal += visibility.real();
				SumRealSquare += visibility.real()*visibility.real();
			}

			if (abs(visibility.imag()-AverageImag)<thresholdRobust_p[robustIter]*StdImag)
			{
				SumWeightImag += 1;
				SumImag += visibility.imag();
				SumImagSquare += visibility.imag()*visibility.imag();
			}
		}

		if (SumWeightReal > 0)
		{
			AverageReal = SumReal / SumWeightReal;
			SumRealSquare = SumRealSquare / SumWeightReal;
			StdReal = SumRealSquare - AverageReal * AverageReal;
			StdReal = sqrt(StdReal > 0?  StdReal:0);
		}
		else
		{
			AverageReal = 0;
			StdReal = 1000.0;
		}

		if (SumWeightImag > 0)
		{
			AverageImag = SumImag / SumWeightImag;
			SumImagSquare = SumImagSquare / SumWeightImag;
			StdImag = SumImagSquare - AverageImag * AverageImag;
			StdImag = sqrt(StdImag > 0?  StdImag:0);
		}
		else
		{
			AverageImag = 0;
			StdImag = 1000.0;
		}
	}

	return;
}

void FlagAgentRFlag::simpleMedian(	unsigned int timestep_i,
									unsigned int pol_k,
									unsigned int nChannels,
									double &AverageReal,
									double &AverageImag,
									double &StdReal,
									double &StdImag,
									double &SumWeightReal,
									double &SumWeightImag,
									VisMapper &visibilities,
									FlagMapper &flags)
{
	// NOTE: To apply the robust coefficients we need some initial values of avg/std
	//       In AIPS they simply use Std=1000 for the first iteration
	//       I'm not very convinced with this but if we have to cross-validate...
	AverageReal = 0;
	AverageImag = 0;
	StdReal = 1000.0;
	StdImag = 1000.0;
	SumWeightReal = 0;
	SumWeightImag = 0;

	// Temporal working variables
	Complex visibility = Complex(0,0);
	vector<double> realVisForMedian;
	vector<double> imagVisForMedian;
//	Double realMedian = 0;
//	Double imagMedian = 0;

	for (unsigned int chan_j=0; chan_j<(unsigned int) nChannels; ++chan_j)
	{
		// Ignore data point if it is already flagged or weight is <= 0
		// NOTE: In our case visibilities come w/o weights, so we check only vs flags
		if (flags.getOriginalFlags(pol_k,chan_j,timestep_i)) continue;

		visibility = visibilities.correlationProduct(pol_k,chan_j,timestep_i);
		realVisForMedian.push_back(visibility.real());
		imagVisForMedian.push_back(visibility.imag());
		SumWeightReal += 1;
		SumWeightImag += 1;
	}

	if (SumWeightReal)
	{
		AverageReal = median(realVisForMedian);
		AverageImag = median(imagVisForMedian);

		noiseVsRef(realVisForMedian,AverageReal);
		noiseVsRef(imagVisForMedian,AverageImag);

		StdReal = 1.4826 * median(realVisForMedian);
		StdImag = 1.4826 * median(imagVisForMedian);
	}

	return;
}

bool
FlagAgentRFlag::computeAntennaPairFlags(const vi::VisBuffer2 &visBuffer, VisMapper &visibilities,
                                        FlagMapper &flags,int /*antenna1*/,int /*antenna2*/,vector<unsigned int> &/*rows*/)
{
	// Set logger origin
	logger_p->origin(LogOrigin(agentName_p,__FUNCTION__,WHERE));

	// Get flag cube size
	int nPols,nChannels,nTimesteps;
	visibilities.shape(nPols, nChannels, nTimesteps);

	// Make field-spw pair
	auto field = visBuffer.fieldId()(0);
	auto spw = visBuffer.spectralWindows()(0);
	auto field_spw = std::make_pair(field,spw);

	// Check if frequency array has to be initialized
	bool initFreq = false;

	// Get noise and scutofff levels
	double noise = -1;
	if ( (field_spw_noise_map_p.find(field_spw) != field_spw_noise_map_p.end()) and
			field_spw_noise_map_p[field_spw] > 0)
	{
		noise = field_spw_noise_map_p[field_spw];
	}
	else if (noise_p > 0)
	{
		noise = noise_p;
	}
	else if (field_spw_noise_histogram_sum_p.find(field_spw) == field_spw_noise_histogram_sum_p.end())
	{
		field_spw_noise_histogram_sum_p[field_spw] = vector<double>(nChannels,0);
		field_spw_noise_histogram_counts_p[field_spw] = vector<double>(nChannels,0);
		field_spw_noise_histogram_sum_squares_p[field_spw] = vector<double>(nChannels,0);
		field_spw_frequency_p[field_spw] = vector<double>(nChannels,0);
		if (doflag_p) prepass_p = true;
		initFreq = true;
	}
	// Apply scale factor to the flagging threshold
	noise *= noiseScale_p;

	// Get cutoff level
	double scutoff = -1;
	if ((field_spw_scutoff_map_p.find(field_spw) != field_spw_scutoff_map_p.end()) and
			(field_spw_scutoff_map_p[field_spw] > 0))
	{
		scutoff = field_spw_scutoff_map_p[field_spw];
	}
	else if (scutoff_p > 0)
	{
		scutoff = scutoff_p;
	}
	else if (field_spw_scutoff_histogram_sum_p.find(field_spw) == field_spw_scutoff_histogram_sum_p.end())
	{
		field_spw_scutoff_histogram_sum_p[field_spw] = vector<double>(nChannels,0);
		field_spw_scutoff_histogram_counts_p[field_spw] = vector<double>(nChannels,0);
		field_spw_scutoff_histogram_sum_squares_p[field_spw] = vector<double>(nChannels,0);

		if (field_spw_frequency_p.find(field_spw) == field_spw_frequency_p.end())
		{
			field_spw_frequency_p[field_spw] = vector<double>(nChannels,0);
			initFreq = true;
		}

		if (doflag_p) prepass_p = true;
	}
	// Apply scale factor to the flagging threshold
	scutoff *= scutoffScale_p;

	// Initialize frequency array has to be initialized
	if (initFreq)
	{
		Vector<double> freqInHz = visBuffer.getFrequencies(0,MFrequency::TOPO);
		// jagonzal (CAS-4312): We have to take into account channel selection for the frequency mapping
		for (unsigned int channel_idx=0; channel_idx < channelIndex_p.size(); ++channel_idx)
		{
			field_spw_frequency_p[field_spw][channel_idx] = freqInHz[channelIndex_p[channel_idx]]/1E9;
		}
		field_spw_frequencies_p[field_spw] = freqInHz[channelIndex_p[0]]/1E9;
	}


	unsigned int effectiveNTimeSteps;
	if (nTimesteps > (int) nTimeSteps_p)
	{
		effectiveNTimeSteps = nTimeSteps_p;
	}
	else
	{
		effectiveNTimeSteps = nTimesteps;
	}

	unsigned int effectiveNTimeStepsDelta = (effectiveNTimeSteps - 1)/2;

	// Beginning time range: Move only central point (only for spectral analysis)
	// We set start/stop time with decreasing values to deactivate time analysis
	for (unsigned int timestep_i=0; timestep_i<effectiveNTimeStepsDelta; ++timestep_i)
	{
		// computeAntennaPairFlagsCore(field_spw,scutoff,0,effectiveNTimeSteps,timestep_i,visibilities,flags);
		computeAntennaPairFlagsCore(field_spw,noise,scutoff,-1,-2,timestep_i,visibilities,flags);
	}

	for (unsigned int timestep_i=effectiveNTimeStepsDelta; timestep_i<nTimesteps-effectiveNTimeStepsDelta; ++timestep_i)
	{
		computeAntennaPairFlagsCore(field_spw,noise,scutoff,timestep_i-effectiveNTimeStepsDelta,timestep_i+effectiveNTimeStepsDelta,timestep_i,visibilities,flags);
	}

	// End time range: Move only central point (only for spectral analysis)
	// We set start/stop time with decreasing values to deactivate time analysis
	for (unsigned int timestep_i=nTimesteps-effectiveNTimeStepsDelta; timestep_i<(unsigned int) nTimesteps; ++timestep_i)
	{
		// computeAntennaPairFlagsCore(field_spw,scutoff,nTimesteps-effectiveNTimeSteps,nTimesteps-1,timestep_i,visibilities,flags);
		computeAntennaPairFlagsCore(field_spw,noise,scutoff,-1,-2,timestep_i,visibilities,flags);
	}

	return false;
}

void
FlagAgentRFlag::passIntermediate(const vi::VisBuffer2 &visBuffer)
{
	// Set logger origin
	logger_p->origin(LogOrigin(agentName_p,__FUNCTION__,WHERE));

	// Make field-spw pair
	auto field = visBuffer.fieldId()(0);
	auto spw = visBuffer.spectralWindows()(0);
	auto field_spw = std::make_pair(field,spw);

	if (field_spw_noise_map_p.find(field_spw) == field_spw_noise_map_p.end() && !noise_p)
	{
	  double noise = computeThreshold(field_spw_noise_histogram_sum_p[field_spw],
					  field_spw_noise_histogram_sum_squares_p[field_spw],
					  field_spw_noise_histogram_counts_p[field_spw]);

		field_spw_noise_map_p[field_spw] = noise;
		*logger_p << LogIO::DEBUG1 << " field=" << field << " spw=" <<  spw << " noise=" << noise << LogIO::POST;
	}

	if (field_spw_scutoff_map_p.find(field_spw) == field_spw_scutoff_map_p.end() && !scutoff_p)
	{
	  double scutoff = computeThreshold(field_spw_scutoff_histogram_sum_p[field_spw],
					    field_spw_scutoff_histogram_sum_squares_p[field_spw],
					    field_spw_scutoff_histogram_counts_p[field_spw]);

		field_spw_scutoff_map_p[field_spw] = scutoff;
		*logger_p << LogIO::DEBUG1 << " field=" << field << " spw=" <<  spw << " scutoff=" << scutoff << LogIO::POST;
	}

	return;
}

void
FlagAgentRFlag::passFinal(const vi::VisBuffer2 &visBuffer)
{

	// Make field-spw pair
	auto field = visBuffer.fieldId()(0);
	auto spw = visBuffer.spectralWindows()(0);
	auto field_spw = std::make_pair(field,spw);
	if (user_field_spw_noise_map_p.find(field_spw) == user_field_spw_noise_map_p.end())
	{
		field_spw_noise_map_p.erase(field_spw);
		field_spw_noise_histogram_sum_p.erase(field_spw);
		field_spw_noise_histogram_sum_squares_p.erase(field_spw);
		field_spw_noise_histogram_counts_p.erase(field_spw);
	}

	if (user_field_spw_scutoff_map_p.find(field_spw) == user_field_spw_scutoff_map_p.end())
	{
		field_spw_scutoff_map_p.erase(field_spw);
		field_spw_scutoff_histogram_sum_p.erase(field_spw);
		field_spw_scutoff_histogram_sum_squares_p.erase(field_spw);
		field_spw_scutoff_histogram_counts_p.erase(field_spw);
	}

	return;
}

} //# NAMESPACE CASA - END


