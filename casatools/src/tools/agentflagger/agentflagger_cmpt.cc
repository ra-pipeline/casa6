/***
 * Framework independent implementation file for flag...
 *
 * Implement the flag component here.
 *
 * // TODO: WRITE YOUR DESCRIPTION HERE!
 *
 * @author
 * @version
 ***/

#include <string>
#include <iostream>
#include "agentflagger_cmpt.h"

#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/Exceptions/Error.h>
#include <flagging/Flagging/AgentFlagger.h>
#include <casacore/casa/Containers/RecordInterface.h>
#include <casacore/casa/Containers/Record.h>
#include <sstream>
#include <unistd.h>
#include <stdcasa/StdCasa/CasacSupport.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/measures/Measures/MeasIERS.h>


using namespace std;
using namespace casacore;
using namespace casa;

using namespace casacore;
namespace casac {

agentflagger::agentflagger(): logger_p(new LogIO(LogOrigin("agentflagger","",WHERE)))
{
	try
	{
		agentflagger_p = new AgentFlagger();

	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}

}

agentflagger::~agentflagger()
{
	try
	{
		done();

	} catch (AipsError x) {
	    Table::relinquishAutoLocks(true);
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}

    try { Table::relinquishAutoLocks(true); } catch (AipsError x) { }
    try { MeasIERS::closeTables(); } catch (AipsError x) { }

}

bool
agentflagger::done()
{
	try
	{
		if (agentflagger_p) {
			delete agentflagger_p;
			agentflagger_p = NULL;
		}

		return true;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}

}

bool
agentflagger::open(const std::string& msname, const double ntime)
{
	try
	{
		if ( !agentflagger_p ) {
			agentflagger_p = new AgentFlagger();
		}
		if (agentflagger_p) {
			return agentflagger_p->open(msname, ntime);
		}

		return false;
	} catch(AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}

}


bool
agentflagger::selectdata(
		const ::casac::record& selconfig,
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation)
{

	try {

		if (agentflagger_p) {

			if (! selconfig.empty()) {
                            std::unique_ptr<Record> config(toRecord(selconfig));
                            // Select based on the record
                            return agentflagger_p->selectData(*config);
			}
			else {

				// Select based on the parameters
				return agentflagger_p->selectData(
						std::string(field),std::string(spw),std::string(array),
						std::string(feed),std::string(scan),std::string(antenna),
						std::string(uvrange),std::string(timerange),std::string(correlation),
						std::string(intent), std::string(observation));
			}
		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}


bool
agentflagger::parseagentparameters(const ::casac::record& aparams)
{
	try
	{

            std::unique_ptr<Record> agent_params(toRecord(aparams));

            if(agentflagger_p){
                return agentflagger_p->parseAgentParameters(*agent_params);
            }

            return false;
	} catch(AipsError x) {
            *logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
            RETHROW(x);
	}
}

bool
agentflagger::init()
{
	try
	{
		if(agentflagger_p){
			return agentflagger_p->initAgents();
		}

		return false;
	} catch(AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

::casac::record*
 agentflagger::run(bool writeflags, bool sequential)
{
	casac::record *rstat(0);
	try
	{
		if(agentflagger_p){
			rstat =  fromRecord(agentflagger_p->run(writeflags, sequential));
		}
		else{
			rstat = fromRecord(Record());
		}

		return rstat;
	} catch(AipsError x){
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}


/*
 * Methods to deal with flag backup
 */
std::vector<std::string>
agentflagger::getflagversionlist(const bool printflags)
{
	try
	{
		std::vector<std::string> result;

		if(agentflagger_p)
		{
			Vector<std::string> versionlist(0);
			agentflagger_p->getFlagVersionList(versionlist);
			for(unsigned int i = 0; i < versionlist.nelements(); i++) {
				if (printflags) *logger_p << versionlist[i] << LogIO::POST;
				result.push_back(versionlist[i]);
			}

		}
		return result;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::printflagselection()
{
	try
	{
		if(agentflagger_p)
		{
			return agentflagger_p->printFlagSelections();
		}
		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::saveflagversion(const std::string& versionname, const std::string& comment,
		const std::string& merge)
{
	try
	{
		if(agentflagger_p)
		{
			return agentflagger_p->saveFlagVersion(std::string(versionname), std::string(comment),std::string(merge));
		}
		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::restoreflagversion(const std::vector<std::string>& versionname,
		const std::string& merge)
{
    try
    {
        if(agentflagger_p)
        {
                Vector<std::string> verlist;
        	verlist.resize(0);
        	verlist = toVectorString(versionname);
            return agentflagger_p->restoreFlagVersion(verlist, std::string(merge));
        }
        return false;
    } catch (AipsError x) {
            *logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
            RETHROW(x);
    }
}

bool
agentflagger::deleteflagversion(const std::vector<std::string>& versionname)
{
    try
    {
        if(agentflagger_p)
        {
                Vector<std::string> verlist;
        	verlist.resize(0);
        	verlist = toVectorString(versionname);
            return agentflagger_p->deleteFlagVersion(verlist);
        }
        return false;
    } catch (AipsError x) {
            *logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
            RETHROW(x);
    }
}


bool
agentflagger::parsemanualparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const bool autocorr,
		const bool apply)
{

	try {

		if (agentflagger_p) {

			// Parse the manual parameters
			return agentflagger_p->parseManualParameters(
					std::string(field),std::string(spw),std::string(array),
					std::string(feed),std::string(scan),std::string(antenna),
					std::string(uvrange),std::string(timerange),std::string(correlation),
					std::string(intent), std::string(observation), bool(autocorr), bool(apply));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::parseclipparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const std::string& datacolumn,
		const std::vector<double>& clipminmax,
		const bool clipoutside,
		const bool channelavg,
		const casac::variant& chanbin,
		const bool timeavg,
		const std::string& timebin,
		const bool clipzeros,
		const bool apply)
{

	try {

		if (agentflagger_p) {

			// Parse the clip parameters
			return agentflagger_p->parseClipParameters(
					std::string(field),std::string(spw),std::string(array),
					std::string(feed),std::string(scan),std::string(antenna),
					std::string(uvrange),std::string(timerange),std::string(correlation),
					std::string(intent), std::string(observation),
					std::string(datacolumn), Vector<double>(clipminmax), bool(clipoutside),
					bool(channelavg), casac::variant(chanbin),bool(timeavg), std::string(timebin),
					bool(clipzeros), bool(apply));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::parsequackparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const std::string& quackmode,
		const double quackinterval,
		const bool quackincrement,
		const bool apply)
{

	try {

		if (agentflagger_p) {

			// Parse the quack parameters
			return agentflagger_p->parseQuackParameters(
					std::string(field),std::string(spw),std::string(array),
					std::string(feed),std::string(scan),std::string(antenna),
					std::string(uvrange),std::string(timerange),std::string(correlation),
					std::string(intent), std::string(observation), std::string(quackmode),
					quackinterval, bool(quackincrement), bool(apply));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

// TODO: wrapper here for parseAntInt?

bool
agentflagger::parseelevationparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const double lowerlimit,
		const double upperlimit,
		const bool apply)
{

	try {

		if (agentflagger_p) {

			// Parse the elevation parameters
			return agentflagger_p->parseElevationParameters(
					std::string(field),std::string(spw),std::string(array),
					std::string(feed),std::string(scan),std::string(antenna),
					std::string(uvrange),std::string(timerange),std::string(correlation),
					std::string(intent), std::string(observation), lowerlimit,
					upperlimit, bool(apply));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::parsetfcropparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const double ntime,
		const bool combinescans,
		const std::string& datacolumn,
		const double timecutoff,
		const double freqcutoff,
		const std::string& timefit,
		const std::string& freqfit,
		const long maxnpieces,
		const std::string& flagdimension,
		const std::string& usewindowstats,
		const long halfwin,
		const bool extendflags,
		const bool apply,
		const bool channelavg,
		const casac::variant& chanbin,
		const bool timeavg,
		const std::string& timebin)
{

	try {

		if (agentflagger_p) {

			// Parse the tfcrop parameters
			return agentflagger_p->parseTfcropParameters(
					std::string(field),std::string(spw),std::string(array),
					std::string(feed),std::string(scan),std::string(antenna),
					std::string(uvrange),std::string(timerange),std::string(correlation),
					std::string(intent), std::string(observation), ntime, bool(combinescans),
                            std::string(datacolumn), timecutoff,
                            freqcutoff, std::string(timefit), std::string(freqfit), maxnpieces,
                            std::string(flagdimension), std::string(usewindowstats), halfwin,
		       	    bool(extendflags), bool(apply),
                            bool(channelavg), casac::variant(chanbin),bool(timeavg), std::string(timebin));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::parseextendparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const double ntime,
		const bool combinescans,
		const bool extendpols,
		const double growtime,
		const double growfreq,
		const bool growaround,
		const bool flagneartime,
		const bool flagnearfreq,
		const bool apply)
{

	try {

		if (agentflagger_p) {

			// Parse the extend parameters
			return agentflagger_p->parseExtendParameters(
					std::string(field),std::string(spw),std::string(array),
					std::string(feed),std::string(scan),std::string(antenna),
					std::string(uvrange),std::string(timerange),std::string(correlation),
					std::string(intent), std::string(observation), ntime, bool(combinescans),
					bool(extendpols), growtime, growfreq, bool(growaround),
					bool(flagneartime), bool(flagnearfreq), bool(apply));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}

bool
agentflagger::parseantintparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const std::string& antint_ref_antenna,
		const double minchanfrac,
		const bool verbose,
		const bool apply)
{

	try {

		if (agentflagger_p) {

			// Parse the 'antint' parameters
			return agentflagger_p->parseAntIntParameters(
					std::string(field), std::string(spw), std::string(array),
					std::string(feed), std::string(scan), std::string(antenna),
					std::string(uvrange), std::string(timerange),
					std::string(correlation),
					std::string(intent), std::string(observation),
					std::string(antint_ref_antenna),
					minchanfrac, bool(verbose), bool(apply));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}


bool
agentflagger::parsesummaryparameters(
		const std::string& field,
		const std::string& spw,
		const std::string& array,
		const std::string& feed,
		const std::string& scan,
		const std::string& antenna,
		const std::string& uvrange,
		const std::string& timerange,
		const std::string& correlation,
		const std::string& intent,
		const std::string& observation,
		const bool spwchan,
		const bool spwcorr,
		const bool basecnt,
		const bool fieldcnt,
		const std::string& name)
{

	try {

		if (agentflagger_p) {

			// Parse the summary parameters
			return agentflagger_p->parseSummaryParameters(
					std::string(field),std::string(spw),std::string(array),
					std::string(feed),std::string(scan),std::string(antenna),
					std::string(uvrange),std::string(timerange),std::string(correlation),
					std::string(intent), std::string(observation), bool(spwchan),
					bool(spwcorr), bool(basecnt), bool(fieldcnt), std::string(name));

		}

		return false;
	} catch (AipsError x) {
		*logger_p << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		RETHROW(x);
	}
}






} // casac namespace

