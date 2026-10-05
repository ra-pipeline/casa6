//# AspMatrixCleaner.h: Minor Cycle for Asp deconvolution
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//#
//# $Id: AspMatrixCleaner.h Genie H. 2020-04-06 <mhsieh@nrao.edu $

#ifndef SYNTHESIS_CLEANCOMPONENTTABLE_H
#define SYNTHESIS_CLEANCOMPONENTTABLE_H
#include <synthesis/MeasurementEquations/CleanComponent.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <vector>
namespace casa {
class CleanComponentTable {
public:
  CleanComponentTable(const casacore::String& path, const casacore::String& algorithm,
                      const casacore::IPosition& shape,
                      const casacore::CoordinateSystem& coordinates);
  void append(const std::vector<CleanComponent>& components, casacore::Int channel,
              casacore::Int polarization);
private:
  casacore::Table table_;
  casacore::String algorithm_;
  casacore::IPosition shape_;
};
}
#endif
