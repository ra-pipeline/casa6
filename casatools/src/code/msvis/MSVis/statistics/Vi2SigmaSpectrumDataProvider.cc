// -*- mode: c++ -*-
//# SPDX-License-Identifier: GPL-2.0-or-later
//# Copyright (C) 2026 CASA project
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
//# You should have received a copy of the GNU General Public License
//# along with this program; if not, write to the Free Software
//# Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
//#
//# Correspondence concerning CASA should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//
// Data provider for sigma spectrum column.
//
#include <msvis/MSVis/statistics/Vi2SigmaSpectrumDataProvider.h>
#include <msvis/MSVis/VisBufferComponents2.h>

using namespace casacore;
namespace casa {

Vi2SigmaSpectrumDataProvider::Vi2SigmaSpectrumDataProvider(
	vi::VisibilityIterator2 *vi2,
	const std::set<MSMainEnums::PredefinedColumns> &mergedColumns,
	bool omit_flagged_data)
	: Vi2DataProvider(
		vi2,
		mergedColumns,
		vi::VisBufferComponent2::SigmaSpectrum,
		omit_flagged_data,
		false) {}

const Cube<float>&
Vi2SigmaSpectrumDataProvider::dataArray() {
	return vi2->getVisBuffer()->sigmaSpectrum();
}

using namespace casacore;
} // namespace casa
