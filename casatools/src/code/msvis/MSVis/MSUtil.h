//# MSUtil.h: Definitions for casacore::MS utilities
//# Copyright (C) 2011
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

#ifndef MSVIS_MSUTIL_H
#define MSVIS_MSUTIL_H
#include <casacore/casa/aips.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/measures/Measures/MDirection.h>
namespace casa { //# NAMESPACE CASA - BEGIN

  class MSUtil{

  public:
    //Empty Constructor if needed
    MSUtil();
    //This method gives you the channels (and spws) that will cover the 
    //freq range provided in the frame the user stated. 
    //The conversion from the data frame will be done properly for finding this
    //spw, start, nchan will be resized appropriately
    static void getSpwInFreqRange(casacore::Vector<int>& spw, casacore::Vector<int>& start,
				  casacore::Vector<int>& nchan,
				  const casacore::MeasurementSet& ms, 
				  const double freqStart,
				  const double freqEnd,
				  const double freqStep,
				  const casacore::MFrequency::Types freqframe=casacore::MFrequency::LSRK, 
				  const int fieldId=0);
    
    //A version of the above for all the fields in the MS
    static void getSpwInFreqRangeAllFields(casacore::Vector<int>& spw, casacore::Vector<int>& start,
			  casacore::Vector<int>& nchan,
			  const casacore::MeasurementSet& ms,
			  const double freqStart,
			  const double freqEnd,
			  const double freqStep,
			  const casacore::MFrequency::Types freqframe=casacore::MFrequency::LSRK);
	//Get the channel range in a spw  and a given frequency range in given frame
     static void getChannelRangeFromFreqRange(int& start,
				  int& nchan,
				  const casacore::MeasurementSet& ms,
				  const int spw,
				  const double freqStart,
				  const double freqEnd,
				  const double freqStep,
			    const casacore::MFrequency::Types freqframe= casacore::MFrequency::LSRK);
     //Get SPW selection in MS that match freqs  in SOURCE frame for a moving source defined by ephemeris table or TRACKFIELD or DE-200 source name
     static void getSpwInSourceFreqRange(
		 casacore::Vector<int>& spw,
		 casacore::Vector<int>& start,
		 casacore::Vector<int>& nchan,
		 const casacore::MeasurementSet& ms, 
		 const double freqStart,
		 const double freqEnd,
		 const double freqStep,
		 const casacore::String& ephemtabOrSourceName,
		 const int fieldId);
     
    // The following wil provide the range of frequency convered in the frame requested by the spw, channel selection 
 
     static bool getFreqRangeInSpw( double& freqStart,
			      double& freqEnd, 
			      const casacore::Vector<int>& spw, 
			      const casacore::Vector<int>& start,
			      const casacore::Vector<int>& nchan,
			      const casacore::MeasurementSet& ms, 
			      const casacore::MFrequency::Types freqframe=casacore::MFrequency::LSRK,
				   const int fieldId=0, const bool edge=true );
     ///This version does not use a fieldid but uses the ones in the ms
     static bool getFreqRangeInSpw( double& freqStart,
			      double& freqEnd, 
			      const casacore::Vector<int>& spw, 
			      const casacore::Vector<int>& start,
			      const casacore::Vector<int>& nchan,
			      const casacore::MeasurementSet& ms, 
			      const casacore::MFrequency::Types freqframe=casacore::MFrequency::LSRK,
			       const bool edge=true );
     
     //if useFieldInMS=True fieldids are ignored
     static bool getFreqRangeInSpw( double& freqStart,
			      double& freqEnd, 
			      const casacore::Vector<int>& spw, 
			      const casacore::Vector<int>& start,
			      const casacore::Vector<int>& nchan,
			      const casacore::MeasurementSet& ms, 
			      const casacore::MFrequency::Types freqframe,
					      const casacore::Vector<int>& fieldId, const bool edge=true, const bool useFieldsInMS=false );
     
     //This version gets the range of frequency in SOURCE frame for an ephem source
     //either trackDIr should be a known planet or ephemPath should not be an
     //empty string. Also return a systemic velocity w.r.t TOPO  at the closest time in
     // the ms of the reference epoch provided
     static  bool getFreqRangeAndRefFreqShift( double& freqStart,
							 double& freqEnd,
							 casacore::Quantity& sysvel,
							 const casacore::MEpoch& refEp,
							 const casacore::Vector<int>& spw,
							 const casacore::Vector<int>& start,
							 const casacore::Vector<int>& nchan,
							 const casacore::MeasurementSet& ms, 
						      
						       const casacore::String& ephemPath=casacore::String(""),
						       const casacore::MDirection& trackDir=casacore::MDirection(casacore::MDirection::APP),
						       const bool fromEdge=true);
     
    //Return all the selected SPW types selected in the selected casacore::MS if the input ms
    //is a reference MS. Else it will return all the types in the  SPW table
    static casacore::Vector<casacore::String> getSpectralFrames(casacore::Vector<casacore::MFrequency::Types>& types, const casacore::MeasurementSet& ms);

    static void getIndexCombination(const casacore::MSColumns& mscol, casacore::Matrix<int>& retval);
  private:
    static void rejectConsecutive(const casacore::Vector<double>& t, casacore::Vector<double>& retval, casacore::Vector<int>& indx);
    static void setupSourceObsVelSystem(const casacore::String& ephemTable, const casacore::MeasurementSet& ms,   const int& fieldid, casacore::MDoppler& toSource, casacore::MDoppler& toObs, casacore::MeasFrame& mFrame);
    
  };
} //# NAMESPACE CASA - END
#endif
