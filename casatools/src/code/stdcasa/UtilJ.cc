#include <string>
#include <sstream>
/*
 * Utilj.cc
 *
 *  Created on: Nov 4, 2010
 *      Author: jjacobs
 */

#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <errno.h>

#include <casacore/casa/aips.h>
#include <casacore/casa/aipstype.h>
#include <casacore/casa/BasicSL/String.h>
#include <memory>
#include <sys/time.h>
#include <execinfo.h>
#include <algorithm>
#include <math.h>
#include <fstream>
#include <unistd.h>
#include <sys/time.h>
#include <sys/resource.h>

using std::max;
using std::min;

using namespace casacore;
using namespace std;

#include "UtilJ.h"

using namespace casacore;
namespace casa {

namespace utilj {

// Leave a tag to allow manual verification of build setting

#if defined (CASA_THREAD_NEUTRAL)
      std::string CasaThreadNeutral = "CasaThreadNeutral:YES";
#else
      std::string CasaThreadNeutral = "CasaThreadNeutral:NO";
#endif // defined (CASA_THREAD_NEUTRAL)

std::string
formatV (const std::string & formatString, va_list vaList)
{
	char buffer [4096];
	int nPrinted = vsnprintf (buffer, sizeof (buffer), formatString.c_str(), vaList);

	if (nPrinted >= (int) sizeof (buffer) - 1){
		buffer [sizeof (buffer) - 2] = '|'; // mark as truncated
	}

	return buffer;
}

/*String
format (const char * formatString, ...)
{

	// Return a String object created using the printf-like format string
	// and the provided arguments.  If the text is truncated because the
	// internal buffer is too small, the last character will be a pipe "|".

	va_list vaList;

	va_start (vaList, formatString);

	String result = formatV (formatString, vaList);

	va_end (vaList);

	return result;
}*/


bool
getEnv (const std::string & name, const bool & defaultValue)
{
	char * value = getenv (name.c_str());

	if (value == NULL){
		return defaultValue;
	}
	else{
		std::string stringValue = value;
		casacore::ToLowerCaseInPlace(stringValue);
		bool truthValue = true;

		if (stringValue == "false" ||
			stringValue == "f" ||
			stringValue == "0" ||
			stringValue == "no"){

			truthValue = false;
		}

		return truthValue;
	}
}

int
getEnv (const std::string & name, const int & defaultValue)
{
	char * value = getenv (name.c_str());

	if (value == NULL){
		return defaultValue;
	}
	else{

		char * next;
		long longValue = strtol (value, & next, 10);

		// If all of the value characters weren't consumed, assume
		// an error occurred and use the default value.

		if (* next != '\0')
			longValue = defaultValue;

		return longValue;
	}
}


std::string
getTimestamp ()
{
	// Get a possibly decent resolution time value

	struct timeval now;
	gettimeofday (& now, NULL);

	// Convert from UTC to local time

	struct tm localNow = * localtime (& now.tv_sec);

	// Output the seconds portion of the time in the format
	// hh:mm:ss

	char buffer [128];
	strftime (buffer, sizeof(buffer), "%X", & localNow);

	// Add on the higher resolution portion (if any) of the time
	// as milliseconds

	char buffer2 [128];

	snprintf (buffer2, sizeof(buffer2), "%s.%03d", buffer, (int) now.tv_usec/1000);

	// Return the final result in the format "hh:mm:ss.ttt"

	return buffer2;
}

bool
isEnvDefined (const std::string & name)
{
	char * value = getenv (name.c_str());

	return value != NULL;
}

void
printBacktrace (ostream & os, const std::string & prefix)
{
    void * stack [512];
    int nUsed = backtrace (stack, 512);
    char ** trace = backtrace_symbols (stack, nUsed);
    if (! prefix.empty()){
        os << prefix << endl;
    }
    os << "*** Stack trace (use c++filt to demangle):" << endl;
    for (int i = 0; i < nUsed; i++){
        os << trace[i] << endl;
    }
    os.flush();
    delete trace;
}

AipsError
repackageAipsError (AipsError & error, const std::string & message, const std::string & file, int line, const std::string & func)
{
    std::ostringstream os;

    AipsError tmp (message, file, line);
    os << func << ": " << tmp.what() << "\n   " << error.what();

    return AipsError (os.str());
}

long
round (double d)
{
    double sign = (d < 0) ? -1.0 : 1.0;

    d += 0.5 * sign;

    long result = (long) d;

    return result;
}


void
sleepMs (int milliseconds)
{
    struct timespec t, tRemaining;
    t.tv_sec = milliseconds / 1000;
    t.tv_nsec = (milliseconds - t.tv_sec) * 1000000;

    // Because nanosleep can be interrupted by a signal, it is necessary
    // to continue the wait if errno is EINTR.  When interrupted, nanosleep
    // copies the amount of time remaining in the wait into tRemaining; so
    // the remainder of one interation becomes the wait value proper on the
    // next iteration.

    bool done;
    do {
        done = nanosleep (& t, & tRemaining) == 0 || errno != EINTR;
        t = tRemaining;
    } while (! done);

}

vector<std::string>
split (const std::string & string, const std::string & splitter, bool ignoreConsecutiveSplitters)
{
    vector<std::string> result;

    int start = 0;

    while (true){

        int matchStart = string.find (splitter, start);

        if (matchStart == (int) std::string::npos){

            // No match: put rest of string into the result

            std::string text = string.substr (start);

            if (! text.empty()){

                result.push_back (string.substr (start));
            }

            break;
        }

        std::string text = string.substr (start, matchStart - start);

        if (! (text.empty() &&  ignoreConsecutiveSplitters)){

            // If the text is nonempty or we're not ignored consecutive
            // occurrences of splitters, then push text onto the result.

            result.push_back (text);
        }

        start = matchStart + splitter.length();
    }

    return result;
}

void
toStdError (const std::string & m, const std::string & prefix)
{
    cerr << prefix << m << endl;
    cerr.flush();
}


void
throwIf (bool condition, const std::string & message, const std::string & file, int line, const std::string & func)
{

	// If the condition is met then throw an AipsError

	if (condition) {
	    std::string m = func + ": " + message;
	    AipsErrorTrace e (m.c_str(), file.c_str(), line);

#       if defined (NDEBUG)
	        toStdError (e.what());
#       endif

	    throw e;
	}
}

void
throwIfError (int errorCode, const std::string & prefix, const std::string & file, int line, const std::string & func)
{
	// If the provided error code is not equal to success (0) then
	// throw an AipsError using the provided suffix and then details
	// of the error.

	if (errorCode != 0) {
		AipsErrorTrace e (casacore::FormatString ("%s: %s (errno=%d):%s", func.c_str(), prefix.c_str(),
		                                  errorCode, strerror (errorCode)), file.c_str(), line);

#       if defined (NDEBUG)
	        toStdError (e.what());
#       endif

	    throw e;
	}
}

DeltaThreadTimes
ThreadTimes::operator- (const ThreadTimes & tEarlier) const
{
    return DeltaThreadTimes (this->elapsed() - tEarlier.elapsed(),
                             this->cpu() - tEarlier.cpu());
}

DeltaThreadTimes &
DeltaThreadTimes::operator+= (const DeltaThreadTimes & other)
{
    cpu_p += other.cpu();
    elapsed_p += other.elapsed();
    n_p += 1;

    if (doStats_p){
        cpuSsq_p += other.cpu() * other.cpu();
        cpuMin_p = min (cpuMin_p, other.cpu());
        cpuMax_p = max (cpuMax_p, other.cpu());
        elapsedSsq_p += other.elapsed() * other.elapsed();
        elapsedMin_p = min (elapsedMin_p, other.elapsed());
        elapsedMax_p = max (elapsedMax_p, other.elapsed());
    }

    return * this;
}


std::string
DeltaThreadTimes::formatAverage (const std::string & floatFormat,
                           double scale,
                           const std::string & units) const // to convert to ms
{
    std::string realFormat = casacore::FormatString ("(el=%s,cp=%s,%%4.1f%%%%) %s",
                                        floatFormat.c_str(), floatFormat.c_str(), units.c_str());
    int n = n_p != 0 ? n_p : 1;
    double c = cpu_p / n * scale;
    double e = elapsed_p / n * scale;
    double p = c / e * 100;

    std::string result = casacore::FormatString (realFormat.c_str(), e, c, p);

    return result;
}

std::string
DeltaThreadTimes::formatStats (const std::string & floatFormat,
                         double scale,
                         const std::string & units) const  // to convert to ms
{
    std::string realFormat = casacore::FormatString ("(el=%s {%s-%s,%s}, cp=%s {%s-%s,%s}, %%4.1f%%%%) %s",
                                         floatFormat.c_str(),
                                         floatFormat.c_str(),
                                         floatFormat.c_str(),
                                         floatFormat.c_str(),
                                         floatFormat.c_str(),
                                         floatFormat.c_str(),
                                         floatFormat.c_str(),
                                         floatFormat.c_str(),
                                         units.c_str());
    int n = n_p != 0 ? n_p : 1;
    double c = cpu_p / n * scale;
    double cS = sqrt (cpuSsq_p / n_p - c * c);
    double e = elapsed_p / n * scale;
    double eS = sqrt (elapsedSsq_p / n_p - e * e);
    double p = c / e * 100;

    std::string result = casacore::FormatString (realFormat.c_str(), e, elapsedMin_p, elapsedMax_p, eS,
                                    c, cpuMin_p, cpuMax_p, cS, p);

    return result;
}

AipsErrorTrace::AipsErrorTrace ( const std::string &msg, const std::string &filename, unsigned int lineNumber,
                                 Category c)
: AipsError (msg, filename, lineNumber, c)
{
    void * stack [512];
    int n = backtrace (stack, 512);
    char ** trace = backtrace_symbols (stack, n);

    message += "\nStack trace (use c++filt to demangle):\n";
    for (int i = 0; i < n; i++){
        message += trace[i] + std::string ("\n");
    }
    free (trace);
}



MemoryStatistics::MemoryStatistics ()
{
    char buffer [128];

    pid_t pid = getpid ();

    sprintf (buffer, "/proc/%d/statm", pid);

    filename_p = buffer;

    pageSize_p = getpagesize ();

    bytesPerMb_p = 1024 * 1024.0;
}

double
MemoryStatistics::getVmInMB() const
{
    return getVmInBytes () / bytesPerMb_p;
}

int64_t
MemoryStatistics::getVmInBytes() const
{
    return vmPages_p * pageSize_p;
}

double
MemoryStatistics::getRssInMB() const
{
    return getRssInBytes () / bytesPerMb_p;
}

int64_t
MemoryStatistics::getRssInBytes() const
{
    return rssPages_p * pageSize_p;
}


void
MemoryStatistics::update ()
{
    ifstream is (filename_p.c_str());

    is >> vmPages_p >> rssPages_p;

    is.close ();
}

IoStatistics::IoStatistics ()
{
    int pid = getpid();
    std::ostringstream os;

    statFile_p = casacore::FormatString ("/proc/%d/io", pid);

    capture ();
}

IoStatistics
IoStatistics::operator- (const IoStatistics & other) const
{
    IoStatistics result;
    result.nBytesRead_p = nBytesRead_p - other.nBytesRead_p;
    result.nBytesWritten_p = nBytesWritten_p - other.nBytesWritten_p;
    result.nReads_p = nReads_p - other.nReads_p;
    result.nWrites_p = nWrites_p - other.nWrites_p;

    return result;
}

IoStatistics
IoStatistics::operator+ (const IoStatistics & other) const
{
    IoStatistics result;

    result.nBytesRead_p = nBytesRead_p + other.nBytesRead_p;
    result.nBytesWritten_p = nBytesWritten_p + other.nBytesWritten_p;
    result.nReads_p = nReads_p + other.nReads_p;
    result.nWrites_p = nWrites_p + other.nWrites_p;

    return result;
}

IoStatistics
IoStatistics::operator* (double f) const
{
    IoStatistics result;

    result.nBytesRead_p = nBytesRead_p * f;
    result.nBytesWritten_p = nBytesWritten_p * f;
    result.nReads_p = nReads_p * f;
    result.nWrites_p = nWrites_p * f;

    return result;
}

IoStatistics
IoStatistics::operator/ (const IoStatistics & other) const
{
    IoStatistics result;

    result.nBytesRead_p = nBytesRead_p / other.nBytesRead_p;
    result.nBytesWritten_p = nBytesWritten_p / other.nBytesWritten_p;
    result.nReads_p = nReads_p / other.nReads_p;
    result.nWrites_p = nWrites_p / other.nWrites_p;

    return result;
}


void
IoStatistics::capture ()
{
    ifstream is (statFile_p.c_str());

    ThrowIf (! is.good(), casacore::FormatString ("Failed to open %s file", statFile_p.c_str()));

    std::string tag;

    is >> tag;
    ThrowIf (tag != "rchar:",
             casacore::FormatString ("Expected 'rchar:', got '%s'", tag.c_str()));
    is >> nBytesRead_p;

    is >> tag;
    ThrowIf (tag != "wchar:",
             casacore::FormatString ("Expected 'wchar:', got '%s'", tag.c_str()));
    is >> nBytesWritten_p;


    is >> tag;
    ThrowIf (tag != "syscr:",
             casacore::FormatString ("Expected 'syscr:', got '%s'", tag.c_str()));
    is >> nReads_p;


    is >> tag;
    ThrowIf (tag != "syscw:",
             casacore::FormatString ("Expected 'syscw:', got '%s'", tag.c_str()));
    is >> nWrites_p;

    is.close();
}

double
IoStatistics::getBytesRead () const
{
    return nBytesRead_p;
}

double
IoStatistics::getBytesWritten () const
{
    return nBytesWritten_p;
}

double
IoStatistics::getNReads () const
{
    return nReads_p;
}

double
IoStatistics::getNWrites () const
{
    return nWrites_p;
}

std::string
IoStatistics::report (float scale, const std::string & scaleTag) const
{
    IoStatistics t = (* this) * scale;

    return casacore::FormatString ("read: %.3f %sB, %.3f %sOps; write: %.3f %sB, %.3f %sOps",
                           t.nBytesRead_p, scaleTag.c_str(), t.nReads_p, scaleTag.c_str(),
                           t.nBytesWritten_p, scaleTag.c_str(), t.nWrites_p, scaleTag.c_str());


}
} // end namespace utilj

using namespace casacore;
} // end namespace casa
