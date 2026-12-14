//# MSContinuumSubtractor.h: Fit & subtract continuum from spectral line data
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
#ifndef SPLAT_SPLATALOGUETABLE_H
#define SPLAT_SPLATALOGUETABLE_H

#include <string>

#include <casacore/casa/aips.h>

#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/tables/Tables/Table.h>

namespace casa {

// <summary>Representation of a Splatalogue casacore::Table</summary>
// <use visibility=export>
// 
// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>
// 

// <etymology>
// Splatalogue Table
// </etymology>
//
// <synopsis>
// A table containing Splatalogue fields and metadata which holds Splatalogue data.
// </synopsis>
//
// <example>
// <srcBlock>

// </srcBlock>
// </example>
//
// <motivation>
//
// </motivation>
//
// <todo asof="">
// </todo>
 
class SplatalogueTable : public casacore::Table {
public:

	const static std::string SPECIES;
	const static std::string RECOMMENDED;
	const static std::string CHEMICAL_NAME;
	const static std::string FREQUENCY;
	const static std::string QUANTUM_NUMBERS;
	const static std::string INTENSITY;
	const static std::string SMU2;
	const static std::string LOGA;
	const static std::string EL;
	const static std::string EU;
	const static std::string LINELIST;
	const static std::string ISSPLAT;

	const static std::string RECORD_VALUE;
	const static std::string RECORD_UNIT;
	const static std::string RECORD_SPECIES;
	const static std::string RECORD_RECOMMENDED;
	const static std::string RECORD_CHEMNAME;
	const static std::string RECORD_FREQUENCY;
	const static std::string RECORD_QNS;
	const static std::string RECORD_INTENSITY;
	const static std::string RECORD_SMU2;
	const static std::string RECORD_LOGA;
	const static std::string RECORD_EL;
	const static std::string RECORD_EU;
	const static std::string RECORD_LINE_LIST;

	SplatalogueTable(
		casacore::SetupNewTable& snt, unsigned int nrow,
		const std::string& freqUnit, const std::string& smu2Unit,
		const std::string& elUnit, const std::string& euUnit
	);

	// open an existing splatalogue table. Checks are done to ensure the table
	// is indeed a SplatalogueTable and not just a generic table. If

	SplatalogueTable(const std::string& tablename);

	// copy semantics. Tests are done to insure the input table is a splatalogue table.
	SplatalogueTable(const casacore::Table& table);

	std::string getFrequencyUnit() const;

	// Pretty print table contents to a String.
	std::string list() const;

	casacore::Record toRecord() const;

private:
	std::string _freqUnit, _smu2Unit, _elUnit, _euUnit;

	SplatalogueTable();
	//void _defineTable(const casacore::String& tablename, const casacore::uInt nrow);
	void _construct(const bool setup);

	void _addKeywords();


};


} //# NAMESPACE CASA - END

#endif
