//# MSContinuumSubtractor.cc:  Subtract continuum from spectral line data
//# Copyright (C) 2004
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
//#

#include <string>
#include <spectrallines/Splatalogue/SplatalogueTable.h>

#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/tables/TaQL/ExprNode.h>

#include <casacore/tables/Tables/ScaColDesc.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <iomanip>

#include <iostream>
using namespace std;

using namespace casacore;
namespace casa {

const std::string SplatalogueTable::SPECIES = "SPECIES";
const std::string SplatalogueTable::RECOMMENDED = "RECOMMENDED";
const std::string SplatalogueTable::CHEMICAL_NAME = "CHEMICAL_NAME";
const std::string SplatalogueTable::FREQUENCY = "FREQUENCY";
const std::string SplatalogueTable::QUANTUM_NUMBERS = "QUANTUM_NUMBERS";
const std::string SplatalogueTable::INTENSITY = "INTENSITY";
const std::string SplatalogueTable::SMU2 = "SMU2";
const std::string SplatalogueTable::LOGA = "LOGA";
const std::string SplatalogueTable::EL = "EL";
const std::string SplatalogueTable::EU = "EU";
const std::string SplatalogueTable::LINELIST = "LINELIST";
const std::string SplatalogueTable::ISSPLAT = "isSplat";

const std::string SplatalogueTable::RECORD_VALUE = "value";
const std::string SplatalogueTable::RECORD_UNIT = "unit";
const std::string SplatalogueTable::RECORD_SPECIES = "species";
const std::string SplatalogueTable::RECORD_RECOMMENDED = "recommended";
const std::string SplatalogueTable::RECORD_CHEMNAME = "chemname";
const std::string SplatalogueTable::RECORD_FREQUENCY = "freq";
const std::string SplatalogueTable::RECORD_QNS = "qns";
const std::string SplatalogueTable::RECORD_INTENSITY = "intensity";
const std::string SplatalogueTable::RECORD_SMU2 = "smu2";
const std::string SplatalogueTable::RECORD_LOGA = "loga";
const std::string SplatalogueTable::RECORD_EL = "el";
const std::string SplatalogueTable::RECORD_EU = "eu";
const std::string SplatalogueTable::RECORD_LINE_LIST = "linelist";

SplatalogueTable::SplatalogueTable(
	SetupNewTable& snt, unsigned int nrow,
	const std::string& freqUnit, const std::string& smu2Unit,
	const std::string& elUnit, const std::string& euUnit
) : Table(snt, nrow), _freqUnit(freqUnit), _smu2Unit(smu2Unit),
	 _elUnit(elUnit), _euUnit(euUnit) {
	_construct(true);
}

SplatalogueTable::SplatalogueTable(
	const std::string& tablename
) : Table(tablename) {
	_construct(false);
}

SplatalogueTable::SplatalogueTable(
	const Table& table
) : Table(table) {
	_construct(false);
}

std::string SplatalogueTable::getFrequencyUnit() const {
	return _freqUnit;
}

std::string SplatalogueTable::list() const {
	ScalarColumn<std::string> species(*this, SPECIES);
	ScalarColumn<bool> recommended(*this, RECOMMENDED);
	ScalarColumn<std::string> chemName(*this, CHEMICAL_NAME);
	ScalarColumn<double> freq(*this, FREQUENCY);
	ScalarColumn<std::string> qns(*this, QUANTUM_NUMBERS);
	ScalarColumn<float> intensity(*this, INTENSITY);
	ScalarColumn<float> smu2(*this, SMU2);
	ScalarColumn<float> logA(*this, LOGA);
	ScalarColumn<float> el(*this, EL);
	ScalarColumn<float> eu(*this, EU);
	ScalarColumn<std::string> linelist(*this, LINELIST);

	char cspecies[15], crec[11], cchemName[21], cfreq[12], cqns[21],
		cintensity[10], csmu2[10], clogA[10], cel[10], ceu[10],
		clinelist[11];
	ostringstream os;
	std::string rec;
	os << SPECIES << "       " << RECOMMENDED << "        "
		<< CHEMICAL_NAME << "   " << FREQUENCY << "     "
		<< QUANTUM_NUMBERS << "  " << INTENSITY << "      "
		<< SMU2 << "      " << LOGA << "        "
		<< EL  << "        " << EU << "  " << LINELIST << endl;
    for (unsigned int i=0; i<nrow(); i++) {
        sprintf(cspecies, "%-14.14s", species.asString(i).c_str());
    	rec = recommended.asBool(i) ? "*" : " ";
        sprintf(crec, "%10.10s", rec.c_str());
        sprintf(cchemName, "%-20.20s", chemName.asString(i).c_str());
    	sprintf(cfreq, "%11.6f", freq.asdouble(i));
        sprintf(cqns, "%-20.20s", qns.asString(i).c_str());
    	sprintf(cintensity, "%9.5f", intensity.asfloat(i));
    	sprintf(csmu2, "%9.5f", smu2.asfloat(i));
    	sprintf(clogA, "%9.5f", logA.asfloat(i));
    	sprintf(cel, "%9.5f", el.asfloat(i));
    	sprintf(ceu, "%9.5f", eu.asfloat(i));
        sprintf(clinelist, "%-10.10s", linelist.asString(i).c_str());

    	os << cspecies << " " << crec << " " << cchemName
    		<< " " << cfreq << " " << cqns << " " << cintensity
    		<< " " << csmu2 << " " << clogA << " " << cel
    		<< " " << ceu << "  " << clinelist << endl;
	}
	return os.str();
}

namespace {
template <typename T>
class Kluge {

// The latest casacore mode changed the signature to the TableExprNode::getColumnTYPE
// methods.  Since SplatalogueTable::toRecord is the only code that is using them,
// I've installed a very limited kluge to fix this issue.  FYI: The casacore mod changed
// the casacore mode now requires an array of row numbers rather than defaulting to all
// rows(?).  jjacobs 12/17/12


public:

typedef Array<T> (TableExprNode::* Extractor) (const RowNumbers& rownrs) const;

static Array<T>
extract (const TableExprNode & col, Extractor extractor)
{
  Vector<rownr_t> rownrs (col.nrow());
  indgen (rownrs);

  return ((& col) ->* extractor) (RowNumbers(rownrs));

}

};
}

Record SplatalogueTable::toRecord() const {

	Array<std::string> species = Kluge<std::string>::extract (col(SPECIES), & TableExprNode::getColumnString);
	Array<bool> recommended = Kluge<bool>::extract (col(RECOMMENDED), & TableExprNode::getColumnBool);
	Array<std::string> chemName = Kluge<std::string>::extract (col(CHEMICAL_NAME), & TableExprNode::getColumnString);
	Array<double> freq = Kluge<double>::extract (col(FREQUENCY), & TableExprNode::getColumnDouble);
	Array<std::string> qns = Kluge<std::string>::extract (col(QUANTUM_NUMBERS), & TableExprNode::getColumnString);
	Array<float> intensity = Kluge<float>::extract (col(INTENSITY), & TableExprNode::getColumnFloat);
	Array<float> smu2 = Kluge<float>::extract (col(SMU2), & TableExprNode::getColumnFloat);
	Array<float> loga = Kluge<float>::extract (col(LOGA), & TableExprNode::getColumnFloat);
	Array<float> el = Kluge<float>::extract (col(EL), & TableExprNode::getColumnFloat);
	Array<float> eu = Kluge<float>::extract (col(EU), & TableExprNode::getColumnFloat);
	Array<std::string> linelist = Kluge<std::string>::extract (col(LINELIST), & TableExprNode::getColumnString);

//	Array<String> species = col(SPECIES).getColumnString();
//	Array<Bool> recommended = col(RECOMMENDED).getColumnBool();
//	Array<String> chemName = col(CHEMICAL_NAME).getColumnString();
//	Array<Double> freq = col(FREQUENCY).getColumnDouble();
//	Array<String> qns = col(QUANTUM_NUMBERS).getColumnString();
//	Array<Float> intensity = col(INTENSITY).getColumnFloat();
//	Array<Float> smu2 = col(SMU2).getColumnFloat();
//	Array<Float> loga = col(LOGA).getColumnFloat();
//	Array<Float> el = col(EL).getColumnFloat();
//	Array<Float> eu = col(EU).getColumnFloat();
//	Array<String> linelist = col(LINELIST).getColumnString();

	IPosition idx = IPosition(1, 0);
	Record rec;
	Record qFreq;
	qFreq.define(RECORD_VALUE, 0.0);
	qFreq.define(RECORD_UNIT, _freqUnit);
	Record qSmu2;
	qSmu2.define(RECORD_VALUE, 0.0f);

	qSmu2.define(RECORD_UNIT, _smu2Unit);
	Record qel = qSmu2;
	qel.define(RECORD_UNIT, _elUnit);
	Record qeu = qSmu2;
	qeu.define(RECORD_UNIT, _euUnit);
	for (unsigned int i=0; i<species.size(); i++) {
		idx[0] = i;
		Record line;
		line.define(RECORD_SPECIES, species(idx));
		line.define(RECORD_RECOMMENDED, recommended(idx));
		line.define(RECORD_CHEMNAME, chemName(idx));
		qFreq.define(RECORD_VALUE, freq(idx));
		line.defineRecord(RECORD_FREQUENCY, qFreq);
		line.define(RECORD_QNS, qns(idx));
		line.define(RECORD_INTENSITY, intensity(idx));
		qSmu2.define(RECORD_VALUE, smu2(idx));
		line.defineRecord(RECORD_SMU2, qSmu2);
		line.define(RECORD_LOGA, loga(idx));
		qel.define(RECORD_VALUE, el(idx));
		line.defineRecord(RECORD_EL, qel);
		qeu.define(RECORD_VALUE, eu(idx));
		line.defineRecord(RECORD_EU, qeu);
		line.define(RECORD_LINE_LIST, linelist(idx));
		rec.defineRecord("*" + std::string(casacore::ValueToString(i)), line);
	}
	return rec;
}

void SplatalogueTable::_construct(const bool setup) {
	if (
		! setup
		&& (
			! keywordSet().isDefined(ISSPLAT)
			|| ! keywordSet().asBool(ISSPLAT)
		)
	) {
		throw AipsError("Table is not a splatalogue table");
	}
	Vector<std::string> colNames = tableDesc().columnNames();
	Vector<std::string> reqColNames(11);
	if (colNames.size() != reqColNames.size()) {
		throw AipsError("Table does not have the required number of columns to be a Splatalogue table");
	}

	reqColNames[0] = SPECIES;
	reqColNames[1] = RECOMMENDED;
	reqColNames[2] = CHEMICAL_NAME;
	reqColNames[3] = FREQUENCY;
	reqColNames[4] = QUANTUM_NUMBERS;
	reqColNames[5] = INTENSITY;
	reqColNames[6] = SMU2;
	reqColNames[7] = LOGA;
	reqColNames[8] = EL;
	reqColNames[9] = EU;
	reqColNames[10] = LINELIST;
	for (
		Vector<std::string>::const_iterator riter=reqColNames.begin();
			riter!=reqColNames.end(); riter++
	) {
		bool found = false;
		for (
			Vector<std::string>::const_iterator iter=colNames.begin();
				iter!=colNames.end(); iter++
			) {
			if (*iter == *riter) {
				found = true;
				break;
			}
		}
		if (! found) {
			throw AipsError("Column " + *riter + " does not exist in the input table.");
		}
	}
	// TODO also check column data types
	if (setup) {
		bool writable = isWritable();
		if (! writable) {
			reopenRW();
		}
		_addKeywords();
	}
	else {
		ScalarColumn<double> freq(*this, FREQUENCY);
		_freqUnit = freq.keywordSet().asString("Unit");
		ScalarColumn<float> smu2(*this, SMU2);
		_smu2Unit = smu2.keywordSet().asString("Unit");
		if (_smu2Unit.empty()) {
			_smu2Unit = "Debye2";
		}
		ScalarColumn<float> el(*this, EL);
		_elUnit = el.keywordSet().asString("Unit");
		if (_elUnit.empty()) {
			_elUnit = "K";
		}
		ScalarColumn<float> eu(*this, EU);
		_euUnit = eu.keywordSet().asString("Unit");
		if (_euUnit.empty()) {
			_euUnit = "K";
		}
	}
}


void SplatalogueTable::_addKeywords() {
	if (_freqUnit.empty()) {
		_freqUnit = "GHz";
	}
	ScalarColumn<double> freq(*this, FREQUENCY);
	freq.rwKeywordSet().define("Unit", _freqUnit);
	ScalarColumn<float> smu2(*this, SMU2);
	smu2.rwKeywordSet().define("Unit", _smu2Unit);
	ScalarColumn<float> el(*this, EL);
	el.rwKeywordSet().define("Unit", _elUnit);
	ScalarColumn<float> eu(*this, EU);
	eu.rwKeywordSet().define("Unit", _euUnit);
	rwKeywordSet().define(ISSPLAT, true);
	Time now;
	MVTime mv(now);
	mv.setFormat(MVTime::YMD, 3);
	std::string timeString = mv.string();
	timeString = timeString.substr(0, timeString.size() - 1);
	// These are required by the standard measures loading code.
	rwKeywordSet().define("VS_CREATE", timeString);
	rwKeywordSet().define("VS_DATE", timeString);
	rwKeywordSet().define("VS_VERSION", timeString);
	rwKeywordSet().define("VS_TYPE", "List of spectral lines in Splatalogue format");
	tableInfo().setType("IERS");
}

} //# NAMESPACE CASA - END

