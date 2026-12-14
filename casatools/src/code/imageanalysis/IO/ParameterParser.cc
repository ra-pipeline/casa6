//# ParameterParser.h
//# Copyright (C) 2007
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This program is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by the Free
//# Software Foundation; either version 2 of the License, or (at your option)
//# any later version.
//#
//# This program is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
//# more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with this program; if not, write to the Free Software Foundation, Inc.,
//# 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA

#include <string>
#include <imageanalysis/IO/ParameterParser.h>

#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Utilities/Regex.h>
#include <casacore/casa/Utilities/Sort.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/casa/IO/ArrayIO.h>

using namespace casacore;
namespace casa {

vector<unsigned int> ParameterParser::consolidateAndOrderRanges(
    unsigned int& nSelected, const vector<unsigned int>& ranges
) {
    unsigned int arrSize = ranges.size()/2;
    unsigned int arrMin[arrSize];
    unsigned int arrMax[arrSize];
    for (unsigned int i=0; i<arrSize; i++) {
        arrMin[i] = ranges[2*i];
        arrMax[i] = ranges[2*i + 1];
    }    
    Sort sort;
    sort.sortKey (arrMin, TpUInt);
    sort.sortKey (arrMax, TpUInt, 0, Sort::Descending);
    Vector<unsigned int> inxvec;
    vector<unsigned int> consol(0);
    sort.sort(inxvec, arrSize);
    for (unsigned int i=0; i<arrSize; i++) {
        unsigned int idx = inxvec(i);
        unsigned int size = consol.size();
        unsigned int min = arrMin[idx];
        unsigned int max = arrMax[idx];
        unsigned int lastMax = (i == 0) ? 0 : consol[size-1];
        if (i==0) {
            // consol.resize(2, true);
            // consol[0] = min;
            // consol[1] = max;
            consol.push_back(min);
            consol.push_back(max);
        }
        else if ( 
            // overlaps previous range, so extend
            (min < lastMax && max > lastMax)
            // or contiguous with previous range, so extend
            || min == lastMax + 1
        ) {
            // overwriting the end value, so do not resize
            consol[size-1] = max; 
        }

        else if (min > lastMax + 1) { 
            // non overlap of and not contiguous with previous range,
            // so create new end point pair
            consol.push_back(min);
            consol.push_back(max);
        }
    }    
    nSelected = 0; 
    for (unsigned int i=0; i<consol.size()/2; i++) {
        nSelected += consol[2*i + 1] - consol[2*i] + 1; 
    }    
    return consol;
}
    
std::vector<unsigned int> ParameterParser::spectralRangesFromChans(
	unsigned int& nSelectedChannels, const std::string& specification,  const unsigned int nChannels
) {
	// First split on commas
	Vector<std::string> parts = stringToVector(specification, std::regex("[,;]"));
	static const Regex regexuInt("^[0-9]+$");
	static const Regex regexRange("^[0-9]+[ \n\t\r\v\f]*~[ \n\t\r\v\f]*[0-9]+$");
	static const Regex regexLT("^<.*$");
	static const Regex regexLTEq("^<=.*$");
	static const Regex regexGT("^>.*$");
	static const Regex regexGTEq("^>=.*$");
	vector<unsigned int> ranges(0);

	for (unsigned int i=0; i<parts.size(); i++) {
		casacore::TrimInPlace(parts[i]);
		unsigned int min = 0;
		unsigned int max = 0;
		if (casacore::RegexMatches(parts[i], regexuInt)) {
			// just one channel
			min = casacore::StringToInt(parts[i]);
			max = min;
		}
		else if(casacore::RegexMatches(parts[i], regexRange)) {
			// a range of channels
			Vector<std::string> values = stringToVector(parts[i], '~');
			ThrowIf(
				values.size() != 2,
				"Incorrect specification for channel range " + parts[i]
			);
			casacore::TrimInPlace(values[0]);
			casacore::TrimInPlace(values[1]);
			for(unsigned int j=0; j < 2; j++) {
				ThrowIf(
					! casacore::RegexMatches(values[j], regexuInt),
					"For channel specification " + values[j]
					+ " is not a non-negative integer in "
					+ parts[i]
				);
			}
			min = casacore::StringToInt(values[0]);
			max = casacore::StringToInt(values[1]);
		}
		else if (casacore::RegexMatches(parts[i], regexLT)) {
			std::string maxs = casacore::RegexMatches(parts[i], regexLTEq) ? parts[i].substr(2) : parts[i].substr(1);
			casacore::TrimInPlace(maxs);
			ThrowIf(
				! casacore::RegexMatches(maxs, regexuInt),
				"In channel specification, " + maxs
					+ " is not a non-negative integer in " + parts[i]
			);
			min = 0;
			max = casacore::StringToInt(maxs);
			if (! casacore::RegexMatches(parts[i], regexLTEq)) {
				ThrowIf(
					max == 0,
					"In channel specification, max channel cannot "
					"be less than zero in " + parts[i]
				);
				max--;
			}
		}
		else if (casacore::RegexMatches(parts[i], regexGT)) {
			std::string mins = casacore::RegexMatches(parts[i], regexGTEq)
	         	? parts[i].substr(2)
	         	: parts[i].substr(1);
			casacore::TrimInPlace(mins);
			ThrowIf(
				! casacore::RegexMatches(mins, regexuInt),
				"In channel specification, " + mins
					+ " is not an integer in " + parts[i]
			);
			max = nChannels - 1;
			min = casacore::StringToInt(mins);
			if(! casacore::RegexMatches(parts[i], regexGTEq)) {
				min++;
			}
			ThrowIf(
				min > nChannels - 1,
				"Min channel cannot be greater than the (zero-based) number of channels ("
				+ casacore::ValueToString(nChannels - 1) + ") in the image"
			);
		}
		else {
			ThrowCc(
				"Invalid channel specification in " + parts[i]
			    + " of spec " + specification
			);
		}
		ThrowIf(
			min > max,
			"Min channel " + std::string(casacore::ValueToString(min)) + " cannot be greater than max channel "
			+ std::string(casacore::ValueToString(max)) + " in " + parts[i]
		);
		ThrowIf(
			max >= nChannels,
			"Zero-based max channel " + std::string(casacore::ValueToString(max))
			+ " must be less than the total number of channels ("
			+ std::string(casacore::ValueToString(nChannels)) + ") in the channel specification " + parts[i]
		);
		ranges.push_back(min);
		ranges.push_back(max);
	}
	vector<unsigned int> consolidatedRanges = consolidateAndOrderRanges(nSelectedChannels, ranges);
	return consolidatedRanges;
}

std::vector<std::string> ParameterParser::stokesFromString(
	std::string& specification
) {
	casacore::TrimInPlace(specification);
	casacore::LTrimInPlace(specification, '[');
	casacore::RTrimInPlace(specification, ']');
	casacore::ToUpperCaseInPlace(specification);

	Vector<std::string> parts = stringToVector(specification, std::regex("[,;]"));
	Vector<std::string> polNames = Stokes::allNames(false);
	unsigned int nNames = polNames.size();
	Vector<unsigned int> nameLengths(nNames);
	for (unsigned int i=0; i<nNames; ++i) {
		nameLengths[i] = polNames[i].length();
	}
	unsigned int *lengthData = nameLengths.data();

	Vector<unsigned int> idx(nNames);
	Sort sorter;
	sorter.sortKey(lengthData, TpUInt, 0, Sort::Descending);
	sorter.sort(idx, nNames);

	Vector<std::string> sortedNames(nNames);
	for (unsigned int i=0; i<nNames; i++) {
		sortedNames[i] = polNames[idx[i]];
		casacore::ToUpperCaseInPlace(sortedNames[i]);
	}
	vector<std::string> myStokes;
	for (unsigned int i=0; i<parts.size(); i++) {
		std::string part = parts[i];
		casacore::TrimInPlace(part);
		Vector<std::string>::iterator iter = sortedNames.begin();
		vector<int> stokes;
		while (iter != sortedNames.end() && ! part.empty()) {
			if (part.starts_with(*iter)) {
				myStokes.push_back(*iter);
				// consume the string
				part = part.substr(iter->length());
				if (! part.empty()) {
					// reset the iterator to start over at the beginning of the list for
					// the next specified polarization
					iter = sortedNames.begin();
				}
			}
			else {
				++iter;
			}
		}
		ThrowIf(
			! part.empty(),
			"(Sub)String " + part + " in stokes specification part " + parts[i]
			    + " does not match a known polarization."
		);
	}
	return myStokes;
}


}
