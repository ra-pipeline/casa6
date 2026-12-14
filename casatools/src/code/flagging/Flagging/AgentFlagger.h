//# AgentFlagger.h: this defines AgentFlagger
//# Copyright (C) 2000,2001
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
//# $Id$
#ifndef FLAGGING_FLAGGER_H
#define FLAGGING_FLAGGER_H

#include <string>

#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/Record.h>

// This is needed for FlagAgentList, which should probably go into a separate header
#include <flagging/Flagging/FlagAgentBase.h>

// To handle variant parameters
#include <stdcasa/StdCasa/CasacSupport.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class FlagAgentSummary;
class FlagDataHandler;

class FlagAgentDisplay;

// <summary>
// AgentFlagger: high-performance automated flagging
// </summary>

// <use visibility=global>

// <reviewed reviewer="" date="" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> <linkto class="FlagDataHandler:description">FlagDataHandler</linkto>
//   <li> <linkto class="FlagMSHandlerr:description">FlagMSHandler</linkto>
//   <li> <linkto class="FlagCalTableHandler:description">FlagCalTableHandler</linkto>
// </prerequisite>
//
// <etymology>
//
// </etymology>
//
// <synopsis>
// AgentFlagger performs automated flagging operations on a measurement set or calibration
// table. The class is constructed from an casacore::MS or cal table. After that, the run method may be used
// to run any number of flagging agents.
// </synopsis>
//
// <example>
// <srcblock>
// // The following is a typical way of using this class and its methods to perform flagging.
//
// // Open the casacore::MS or a calibration file and attach it to the tool. This will create an object of the
// // FlagDataHandler (fdh) type. The constructor of the fdh takes three arguments,
// // the casacore::MS or CAL table, the iteration approach to use and the time interval. Only the MS
// // is mandatory to use. By default it will use the FlagDataHandler::SUB_INTEGRATION iteration
// // approach and 0.0 seconds as the time interval.
//
//    AgentFlagger *tf = new AgentFlagger();
//    af->open('my.ms')
//
// // Select the data where to flag. If left blank, the whole casacore::MS will be selected. This step
// // will use the casacore::MS Selection class. There are two methods to perform the selection. One takes
// // a casacore::Record of the parameters, the other takes the individual parameters as arguments.
//
// // 1) First method:
//    casacore::String spw = "0:1~10";
//    casacore::String scan = "1";
//    casacore::Record selection = casacore::Record();
//    selection.define("spw", spw);
//    selection.define("scan", scan);
//    af->selectData(selection);
//
// // 2) Second method:
//    af->selectData(spw=spw, scan=scan);
//
// // Now it is time to build a list of the agents that we want to run to process the data. This
// // step will create a list of all the agents that will be executed to flag/unflag the data.
// // This method can be called multiple times. Every call should contain the desired parameters of
// // the agent and optionally data selection parameters. When data selection parameters are present,
// // the agent will loop through only that portion of the data.
//
// // This method will check if the requested agent (mode) is known from the following list
// // (manual, clip, quack, shadow, elevation, tfcrop, rflag, extend, unflag, summary, and antint). If
// // empty or unknown, it will give a warning and return.
//
// // If any tfcrop, rflag or extend mode is present, this method will calculate the maximum value
// // of time interval (ntime) from these agents. The maximum value will be used for all agents in
// // the list.
//
// // A similar situation will happen with the combinescans parameter. If any of the combinescans is
// // true, it will be taken as true to all agents.
//
// // Async I/O will be activated if any of the modes clip, tfcrop or rflag is requested. Also for
// // these three modes, there will be a call to a function that will validate the requested
// // datacolumn parameter. It will detect if the input is an casacore::MS or a cal table and validate the
// // column. The default is the DATA column. If the input is a cal table, the function will
// // first check if FPARAM is available, then CPARAM. If none of them is available it will return
// // false and the agent will not be created.
//
// // Only for the tfcrop agent, if a correlation ALL is requested, this method will create one
// // agent for each available polarization in the MS. For example, if the casacore::MS contains polarizations
// // XX and YY and the parameter is correlation="ABS_ALL", then there will be two tfcrop agents,
// // one with correlation="ABS_XX" and the other with correlation="ABS_YY". The apply parameter
// // is set by default to true to apply the flags.
//
//     casacore::Record agent_pars = casacore::Record();
//     agent_pars.define("mode", "clip");
//     agent_pars.define("clipzeros", true);
//     agent_pars.define("apply", true);
//     af->parseAgentParameters(agent_pars);
//
//     casacore::Record agent_pars = casacore::Record();
//     agent_pars.define("mode", "manual");
//     agent_pars.define("autocorr", true);
//     af->parseAgentParameters(agent_pars);
//
//     casacore::Record agent_pars = casacore::Record();
//     agent_pars.define("mode", "summary");
//     agent_pars.define("basecnt", true);
//     af->parseAgentParameters(agent_pars);
//
// // There are convenience functions to parse the agent's parameters, one specific for each agent.
// // The above calls can also be done using these functions instead.
//
//     af->parseClipParameters(clipzeros=true, apply=true);
//     af->parseManualParameters(autocorr=true);
//     af->parseSummaryParameters(basecnt=true);
//
// // In either one of the cases, three agents will be created.
// //
// // NOTE: it is possible to add multiple summary agents to the list and gather a list of summary
// // reports when executing the tool.
//
// // We need to initialize the agents, which
// // will call the constructor of each one of them and set the parameters that were given in the previous
// // calls. Some basic checks will be performed at this stage for types and values of the parameters.
//
// // If any tfcrop, rflag, extend or display agent is in the list, the iteration approach will be
// // set to a different value depending on whether combinescans is true or not. When true, the
// // iteration approach will be set to FlagDataHandler::COMBINE_SCANS_MAP_ANTENNA_PAIRS_ONLY, otherwise
// // to FlagDataHandler::COMPLETE_SCAN_MAP_ANTENNA_PAIRS_ONLY.
//
// // This method will create agents and add them to a FlagAgentList. If for any reason, the call to
// // FlagAgentBase::create(fdh_p, agent_rec) fails, an error message will be displayed. Any agents previously
// // added to the FlagAgentList will remain there. A subsequent call to this method can be done to add
// // more agents to the same FlagAgentList.
//
//     af->initAgents();
//
// // Before next step which will write the new flags, it is advisable to create a backup of
// // the current flags in the MS.
//
//    af.saveflagversion(versionname='backup_before_manual_1',
//                       comment='Backup of flags before running manual',merge='replace')
//
// // The next step in the chain is to actually process the flags and write them or
// // not to the MS. The run method takes two parameters, writeflags and sequential.
// // The parameter writeflags controls whether to write the flags or not to the MS.
// // By default it is set to true. Setting writeflags to false is useful when one
// // wants to run the tool together with the display agent to see what is going to be
// // flagged before deciding to write or not to the MS. The sequential parameter
// // controls if the order of the agent's list needs to be preserved or not. If set to false,
// // the order will not be preserved and the framework may execute the agent's list in parallel.
// // By default sequential is set to true.
//
// // The run method gathers several reports, depending on which agents are run. The display and summary agents
// // produce reports that can be retrieved from calling the run method. The reports are returned via a Record
// // that may contain multiple reports at the same time.

//     casacore::Record myReports;
//     myReports = af->run();
//
// // To destroy the tool, call a method to execute the destructor.
//
//     af->done();
//
// </srcblock>
// </example>
//
// <motivation>
// To flag data using different algorithms.
// </motivation>
//


class AgentFlagger
{
protected:

	static casacore::LogIO os;

	// variables used to initialize the FlagDataHandler
	std::string msname_p;
	unsigned short iterationApproach_p;
	double timeInterval_p;
	bool isMS_p;


	// members to parse to selectData
	std::string spw_p;
	std::string scan_p;
	std::string field_p;
	std::string antenna_p;
	std::string timerange_p;
	std::string correlation_p;
	std::string intent_p;
	std::string feed_p;
	std::string array_p;
	std::string uvrange_p;
	std::string observation_p;
	casacore::Record dataselection_p;

	// agent's members
	std::string mode_p;
	casacore::Record agentParams_p;
	FlagAgentSummary *summaryAgent_p;
	bool combinescans_p;
	bool extendflags_p;

	// true if there are apply and unapply parameters in the list
	bool mixed_p;

	// Display agent parameters
    casa::FlagAgentDisplay *displayAgent_p;

	// variables for initAgents
	FlagDataHandler *fdh_p;
	std::vector<casacore::Record> agents_config_list_p;
	std::vector<casacore::Record> agents_config_list_copy_p;
	FlagAgentList agents_list_p;

public:  
	// default constructor
	AgentFlagger();

	// destructor
	~AgentFlagger();

	// reset everything
	void done();

	// configure the tool, open the MS
	bool open(std::string msname, double ntime);

	// parse the data selection
	bool selectData(casacore::Record selrec);
	bool selectData(std::string field, std::string spw, std::string array, std::string feed, std::string scan,
                            std::string antenna, std::string uvrange, std::string timerange,
                            std::string correlation, std::string intent, std::string observation="");

	// parse the parameters of the agent
	bool parseAgentParameters(casacore::Record agent_params);
	std::string getExpressionFunction(std::string expression);
	bool isExpressionPolarizationAll(std::string expression);

        // initialize the agents list
        void checkAveragingConfig(const std::string &mode, const casacore::Record &agent_rec,
                                  const std::string &anyNotAvg);
        std::string searchAnyAgentsNotAvg(const std::vector<casacore::Record> &configs);
        bool initAgents();

	// Run the tool and write the flags to the MS
	casacore::Record run(bool writeflags, bool sequential=true);

	// Flag backup methods
	bool printFlagSelections();
	bool saveFlagVersion(std::string versionname, std::string comment, std::string merge);
	bool restoreFlagVersion(casacore::Vector<std::string> versionname, std::string merge);
	bool deleteFlagVersion(casacore::Vector<std::string> versionname);
	bool getFlagVersionList(casacore::Vector<std::string> &verlist);

	// Agent's specific parsing methods (for convenience only)
	// Parse parameters for manual
	bool parseManualParameters(std::string field, std::string spw, std::string array, std::string feed, std::string scan,
            std::string antenna, std::string uvrange, std::string timerange,std::string correlation,
            std::string intent, std::string observation, bool autocorr, bool apply);

	// Parse parameters for clip
	bool parseClipParameters(std::string field, std::string spw, std::string array, std::string feed, std::string scan,
            std::string antenna, std::string uvrange, std::string timerange,std::string correlation,
            std::string intent, std::string observation, std::string datacolumn,
       	    casacore::Vector<double> clipminmax, bool clipoutside, bool channelavg, casac::variant chanbin, bool timeavg,
            std::string timebin, bool clipzeros, bool apply);

	// Parse parameters for quack
	bool parseQuackParameters(std::string field, std::string spw, std::string array, std::string feed, std::string scan,
            std::string antenna, std::string uvrange, std::string timerange,std::string correlation,
            std::string intent, std::string observation, std::string quackmode, double quackinterval,
       	    bool quackincrement, bool apply);

	// Parse parameters for elevation
	bool parseElevationParameters(std::string field, std::string spw, std::string array, std::string feed,
			std::string scan, std::string antenna, std::string uvrange, std::string timerange, std::string correlation,
            std::string intent, std::string observation, double lowerlimit, double upperlimit,
       	    bool apply);

	// Parse parameters for tfcrop
	bool parseTfcropParameters(std::string field, std::string spw, std::string array, std::string feed,
			std::string scan, std::string antenna, std::string uvrange, std::string timerange, std::string correlation,
            std::string intent, std::string observation, double ntime, bool combinescans,
            std::string datacolumn, double timecutoff, double freqcutoff, std::string timefit,
            std::string freqfit, int maxnpieces, std::string flagdimension, std::string usewindowstats,
       	    int halfwin, bool extendflags, bool apply, bool channelavg, casac::variant chanbin, bool timeavg,
            std::string timebin);

	// Parse parameters for the 'antint' mode (antenna integrations)
	bool parseAntIntParameters(std::string field, std::string spw,
				   std::string array, std::string feed,
				   std::string scan, std::string antenna,
				   std::string uvrange, std::string timerange,
				   std::string correlation, std::string intent,
				   std::string observation,
				   std::string antint_ref_antenna,
				   double minchanfrac,
				   bool verbose, bool apply);

	// Parse parameters for extend
	bool parseExtendParameters(std::string field="", std::string spw="", std::string array="", std::string feed="",
			std::string scan="", std::string antenna="", std::string uvrange="", std::string timerange="", std::string correlation="",
            std::string intent="", std::string observation="", double ntime=0.0, bool combinescans=false,
       	    bool extendpols=true, double growtime=50.0, double growfreq=50.0, bool growaround=false,
       	    bool flagneartime=false, bool flagnearfreq=false, bool apply=true);

	// Parse parameters for summary
	bool parseSummaryParameters(std::string field, std::string spw, std::string array, std::string feed,
			std::string scan, std::string antenna, std::string uvrange, std::string timerange, std::string correlation,
            std::string intent, std::string observation, bool spwchan, bool spwcorr, bool basecnt, bool fieldcnt,
            std::string name);

private:

	AgentFlagger(const AgentFlagger &) {};

	AgentFlagger& operator=(const AgentFlagger &)  {return *this;};

	// Maximum between two numbers
	void getMax(double value);

	// Check if mode is valid against a list of known modes
	bool isModeValid(std::string mode);

	bool validateDataColumn(std::string datacol);

	// Sink used to store history
	casacore::LogSink logSink_p;

	// Debug message flag
	static const bool dbg;

	// Store the temporary maximum value
	double max_p;
};


} //# NAMESPACE CASA - END

#endif

