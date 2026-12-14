//# MSTransformRegridder.h: This file contains the interface definition of the MSTransformRegridder class.
//#
//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)
//#  Copyright (C) Associated Universities, Inc. Washington DC, USA 2011, All rights reserved.
//#  Copyright (C) European Southern Observatory, 2011, All rights reserved.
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

#ifndef MSTransformRegridder_H_
#define MSTransformRegridder_H_

#include <string>

// Logging
#include <casacore/casa/Logging/LogIO.h>

// casacore::Coordinate systems
#include <casacore/measures/Measures/MeasTable.h>

// casacore::MS handling
#include <casacore/ms/MeasurementSets.h>

// To use ostringstream
#include <iomanip>

// Enable record conversions
#include <casacore/casa/Quanta/QuantumHolder.h>


namespace casa { //# NAMESPACE CASA - BEGIN

//  MSTransformRegridder definition
class MSTransformRegridder
{

public:

	MSTransformRegridder();
	~MSTransformRegridder();

	// Make one spectral window from all SPWs given by the SPW Ids vector
	static bool combineSpws(	casacore::LogIO& os,
								std::string msName,
								const casacore::Vector<int>& spwids, // casacore::Vector<casacore::Int>(1,-1) means: use all SPWs
								casacore::Vector<double>& newCHAN_FREQ, // Will return the grid of the resulting SPW
								casacore::Vector<double>& newCHAN_WIDTH,
								std::vector<std::vector<int> >& averageWhichChan,
								std::vector<std::vector<int> >& averageWhichSPW,
								std::vector<std::vector<double> >& averageChanFrac,
								bool verbose = false);

	// Make one spectral window from all SPWs given by the SPW Ids vector
	static bool combineSpwsCore(	casacore::LogIO& os,
									casacore::MeasurementSet& ms_p,
									const casacore::Vector<int>& spwids, // casacore::Vector<casacore::Int>(1,-1) means: use all SPWs
									casacore::Vector<double>& newCHAN_FREQ, // Will return the grid of the resulting SPW
									casacore::Vector<double>& newCHAN_WIDTH,
									std::vector<std::vector<int> >& averageWhichChan,
									std::vector<std::vector<int> >& averageWhichSPW,
									std::vector<std::vector<double> >& averageChanFrac,
									bool verbose = false);

	// A wrapper for regridChanBounds() which takes the user interface type re-gridding parameters
	// The ready-made grid is returned in newCHAN_FREQ and newCHAN_WIDTH
	static bool calcChanFreqs(	casacore::LogIO& os,
								// Output
								casacore::Vector<double>& newCHAN_FREQ,
								casacore::Vector<double>& newCHAN_WIDTH,
								double& weightScale,
								// casacore::Input (original grid)
								const casacore::Vector<double>& oldCHAN_FREQ,
								const casacore::Vector<double>& oldCHAN_WIDTH,
								// Re-gridding parameters
								const casacore::MDirection  phaseCenter,
								const casacore::MFrequency::Types theOldRefFrame,
								const casacore::MEpoch theObsTime,
								const casacore::MPosition mObsPos,
								const std::string& mode,
								const int nchan,
								const std::string& start,
								const std::string& width,
								const std::string& restfreq,
								const std::string& outframe,
								const std::string& veltype,
								const bool verbose=false,
								// Additional radial velocity shift to apply, used e.g. when outframe=="SOURCE"
								const casacore::MRadialVelocity mRV=casacore::MRadialVelocity() );

	  // Helper function for handling the re-gridding parameter user input
	  static bool convertGridPars(casacore::LogIO& os,
                                                          const std::string& mode,
				      	  	  	  const int nchan,
                                                          const std::string& start,
                                                          const std::string& width,
                                                          const std::string& interp,
                                                          const std::string& restfreq,
                                                          const std::string& outframe,
                                                          const std::string& veltype,
                                                          std::string& t_mode,
                                                          std::string& t_outframe,
                                                          std::string& t_regridQuantity,
				      	  	  	  double& t_restfreq,
                                                          std::string& t_regridInterpMeth,
				      	  	  	  double& t_cstart,
				      	  	  	  double& t_bandwidth,
				      	  	  	  double& t_cwidth,
				      	  	  	  bool& t_centerIsStart,
				      	  	  	  bool& t_startIsEnd,
				      	  	  	  int& t_nchan,
				      	  	  	  int& t_width,
				      	  	  	  int& t_start);

	  // Calculate the final new channel boundaries from the re-regridding parameters and
	  // the old channel boundaries (already transformed to the desired reference frame).
	  // Returns false if input parameters were invalid and no useful boundaries could be created
	  static bool regridChanBounds(casacore::Vector<double>& newChanLoBound,
				       	   	   	   casacore::Vector<double>& newChanHiBound,
				       	   	   	   const double regridCenter,
				       	   	   	   const double regridBandwidth,
				       	   	   	   const double regridChanWidth,
				       	   	   	   const double regridVeloRestfrq,
                                                           const std::string regridQuant,
				       	   	   	   const casacore::Vector<double>& transNewXin,
				       	   	   	   const casacore::Vector<double>& transCHAN_WIDTH,
                                                           std::string& message, // message to the user, especially in case of error
				       	   	   	   const bool centerIsStart=false, // if true, the parameter regridCenter specifies the start
				       	   	   	   const bool startIsEnd=false, // if true, and centerIsStart is true, regridCenter specifies the upper end in frequency
				       	   	   	   const int nchan=0, // if != 0 : used instead of regridBandwidth, -1 means use all channels
				       	   	   	   const int width=0, // if >0 and regridQuant=="freq": used instead of regridChanWidth
				       	   	   	   const int start=-1); // if >=0 and regridQuant=="freq": used instead of regridCenter

	  // The following inline convenience methods for regridSpw bypass the whole CASA measure system
	  // because when they are used, they can assume that the frame stays the same and the units are OK
	  static long double vrad(const long double freq, const long double rest){ return (casacore::C::c * (1. - freq/rest)); };
	  static long double vopt(const long double freq, const long double rest){ return (casacore::C::c *(rest/freq - 1.)); };
	  static long double lambda(const long double freq){ return (casacore::C::c/freq); };
	  static long double freq_from_vrad(const long double vrad, const long double rest){ return (rest * (1. - vrad/casacore::C::c)); };
	  static long double freq_from_vopt(const long double vopt, const long double rest){ return (rest / (1. + vopt/casacore::C::c)); };
	  static long double freq_from_lambda(const long double lambda){ return (casacore::C::c/lambda); };
};

} //# NAMESPACE CASA - END

#endif /* MSTransformRegridder_H_ */
