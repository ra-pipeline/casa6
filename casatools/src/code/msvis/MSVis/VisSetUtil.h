//# VisSetUtil.h: Definitions for casacore::Stokes Image utilities
//# Copyright (C) 1996,1997,1998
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#ifndef MSVIS_VISSETUTIL_H
#define MSVIS_VISSETUTIL_H

#include <string>

#include <casacore/casa/aips.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <msvis/MSVis/VisibilityIterator.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  class VisSet;

// <summary> 
// Utilities for operating on VisSets.
// </summary>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
// </prerequisite>
//
// <etymology>
// </etymology>
//
// <synopsis> 
// </synopsis> 
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// </motivation>
//
// <todo asof="">
// </todo>


class VisSetUtil {
  
public:
  // Calculate sensitivity
  static void Sensitivity(VisSet &vs, casacore::Matrix<double>& mssFreqSel,casacore::Matrix<int>& mssChanSel,
			  casacore::Quantity& pointsourcesens, double& relativesens,
			  double& sumwt,
			  double& effectiveBandwidth,
			  double& effectiveIntegration,
			  int& nBaselines,
			  casacore::Vector<casacore::Vector<int> >& nData,
			  casacore::Vector<casacore::Vector<double> >& sumwtChan,
			  casacore::Vector<casacore::Vector<double> >& sumwtsqChan,
			  casacore::Vector<casacore::Vector<double> >& sumInverseVarianceChan);
  static void Sensitivity(ROVisibilityIterator &vi, 
			  casacore::Matrix<double>& mssFreqSel,
			  casacore::Matrix<int>& mssChanSel,
			  casacore::Quantity& pointsourcesens, 
			  double& relativesens,
			  double& sumwt,
			  double& effectiveBandwidth,
			  double& effectiveIntegration,
			  int& nBaselines,
			  casacore::Vector<casacore::Vector<int> >& nData,
			  casacore::Vector<casacore::Vector<double> >& sumwtChan,
			  casacore::Vector<casacore::Vector<double> >& sumwtsqChan,
			  casacore::Vector<casacore::Vector<double> >& sumInverseVarianceChan);
  // Hanning smoothing of spectral channels
  static void HanningSmooth(VisSet &vs, const std::string& dataCol="corrected",
			    const bool& doFlagAndWeight=true);
  static void HanningSmooth(VisibilityIterator &vi, const std::string& dataCol="corrected",
			    const bool& doFlagAndWeight=true);
  // Subtract/add model from/to corrected visibility data
  static void UVSub(VisSet &vs, bool reverse=false);
  static void UVSub(VisibilityIterator &vs, bool reverse=false);


  // Add and (optionally) initialize scratch columns
  static void addScrCols(casacore::MeasurementSet& ms, bool addModel, bool addCorr, 
			 bool init, bool compress);

  // Initialize scr cols
  static void initScrCols(casacore::MeasurementSet& ms, bool initModel, bool initCorr);
  static void initScrCols(VisibilityIterator& ms, bool initModel, bool initCorr);

  // Remove OTF model keywords
  static void remOTFModel(casacore::MeasurementSet& ms);

  // Remove physical scrcols
  static void remScrCols(casacore::MeasurementSet& ms, bool remModel, bool remCorr);

   // Remove an existing cal set (a CORRECTED_DATA and MODEL_DATA 
  // column set and, optionally, any associated compression columns)
  //if removeModel=true...any model for OTF model vis saved in the header is removed
  static void removeCalSet(casacore::MeasurementSet& ms, bool removeModel=false);

};

} //# NAMESPACE CASA - END

#endif


