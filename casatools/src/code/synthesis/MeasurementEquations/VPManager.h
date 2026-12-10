//# VPManager functionality sits here; 
//# Copyright (C) 1996-2011
//# Associated Universities, Inc. Washington DC, USA.
//# Copyright by ESO (in the framework of the ALMA collaboration)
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
//#
//# $Id$

#ifndef SYNTHESIS_VPMANAGER_H
#define SYNTHESIS_VPMANAGER_H

#include <map>
#include <mutex>
#include <synthesis/MeasurementEquations/AntennaResponses.h>

namespace casacore{

  class Record;
}

namespace casa {
  //Forward declarations

  class VPManager
    {
      
    public: 
      // no need of enums here use the one from PBMathInterface
      //      enum Type{NONE, COMMONPB, AIRY, GAUSS, POLY, IPOLY, COSPOLY,
      //		NUMERIC, IMAGE, ZERNIKE, MAX=ZERNIKE};

      // this is a SINGLETON class
      static VPManager* Instance();

      void reset(bool verbose=false);

      bool saveastable(const casacore::String& tablename);

      bool loadfromtable(const casacore::String& tablename);

      bool summarizevps(const bool verbose);


      bool setcannedpb(const casacore::String& tel, 
		       const casacore::String& other, 
		       const bool dopb,
		       const casacore::String& commonpb,
		       const bool dosquint, 
		       const casacore::Quantity& paincrement, 
		       const bool usesymmetricbeam,
		       casacore::Record& rec);

      bool setpbairy(const casacore::String& telescope, const casacore::String& othertelescope, 
		     const bool dopb, const casacore::Quantity& dishdiam, 
		     const casacore::Quantity& blockagediam, 
		     const casacore::Quantity& maxrad, 
		     const casacore::Quantity& reffreq, 
		     casacore::MDirection& squintdir, 
		     const casacore::Quantity& squintreffreq, const bool dosquint, 
		     const casacore::Quantity& paincrement, 
		     const bool usesymmetricbeam,
		     casacore::Record& rec);

      bool setpbcospoly(const casacore::String& telescope, const casacore::String& othertelescope,
			const bool dopb, const casacore::Vector<double>& coeff,
			const casacore::Vector<double>& scale,
			const casacore::Quantity& maxrad,
			const casacore::Quantity& reffreq,
			const casacore::String& isthispb,
			casacore::MDirection& squintdir,
			const casacore::Quantity& squintreffreq, const bool dosquint,
			const casacore::Quantity& paincrement,
			const bool usesymmetricbeam,
			casacore::Record& rec);

      bool setpbgauss(const casacore::String& tel, const casacore::String& other, const bool dopb,
		      const casacore::Quantity& halfwidth, const casacore::Quantity maxrad, 
		      const casacore::Quantity& reffreq, const casacore::String& isthispb, 
		      casacore::MDirection& squintdir, const casacore::Quantity& squintreffreq,
		      const bool dosquint, const casacore::Quantity& paincrement, 
		      const bool usesymmetricbeam, casacore::Record& rec);

      
     

      bool setpbinvpoly(const casacore::String& telescope, const casacore::String& othertelescope,
			const bool dopb, const casacore::Vector<double>& coeff,
			const casacore::Quantity& maxrad,
			const casacore::Quantity& reffreq,
			const casacore::String& isthispb,
			casacore::MDirection& squintdir,
			const casacore::Quantity& squintreffreq, const bool dosquint,
			const casacore::Quantity& paincrement,
			const bool usesymmetricbeam,
			casacore::Record& rec);

      bool setpbinvpoly(const casacore::String& telescope, const casacore::String& othertelescope,
			const bool dopb, const casacore::Matrix<double>& coeff,
			const casacore::Vector<double>& freqs,
			const casacore::Quantity& maxrad,
			const casacore::Quantity& reffreq,
			const casacore::String& isthispb,
			casacore::MDirection& squintdir,
			const casacore::Quantity& squintreffreq, const bool dosquint,
			const casacore::Quantity& paincrement,
			const bool usesymmetricbeam,
			casacore::Record& rec);

      bool setpbnumeric(const casacore::String& telescope, const casacore::String& othertelescope,
			const bool dopb, const casacore::Vector<double>& vect,
			const casacore::Quantity& maxrad,
			const casacore::Quantity& reffreq,
			const casacore::String& isthispb,
			casacore::MDirection& squintdir,
			const casacore::Quantity& squintreffreq, const bool dosquint,
			const casacore::Quantity& paincrement,
			const bool usesymmetricbeam,
			casacore::Record &rec);

      ///antnames => Antenna names for which this PB image applies. "*" is for all 
      bool setpbimage(const casacore::String& telescope, const casacore::String& othertelescope, 
		      const bool dopb, const casacore::String& realimage, 
		      const casacore::String& imagimage, const casacore::String& compleximage, const casacore::Vector<casacore::String>& antnames,  casacore::Record& rec);
      ///////Returns the image beam that the vpmananger has in state
      ////// antnames contains the antenna names for which each element of the image beams apply
      bool imagepbinfo(casacore::Vector<casacore::Vector<casacore::String> >& antnames, casacore::Vector<casacore::Record>& imagebeams);

      bool setpbpoly(const casacore::String& telescope, const casacore::String& othertelescope,
		     const bool dopb, const casacore::Vector<double>& coeff,
		     const casacore::Quantity& maxrad,
		     const casacore::Quantity& reffreq,
		     const casacore::String& isthispb,
		     casacore::MDirection& squintdir,
		     const casacore::Quantity& squintreffreq, const bool dosquint,
		     const casacore::Quantity& paincrement,
		     const bool usesymmetricbeam,
		     casacore::Record &rec);
      

      bool setpbantresptable(const casacore::String& telescope, const casacore::String& othertelescope,
			     const bool dopb, const casacore::String& tablepath);
                            // no record filled, need to access via getvp()

      // set the default voltage pattern for the given telescope
      bool setuserdefault(const int vplistfield,
			  const casacore::String& telescope,
			  const casacore::String& antennatype="");

      bool getuserdefault(int& vplistfield,
			  const casacore::String& telescope,
			  const casacore::String& antennatype="");

      bool getanttypes(casacore::Vector<casacore::String>& anttypes,
		       const casacore::String& telescope,
		       const casacore::MEpoch& obstime,
		       const casacore::MFrequency& freq, 
		       const casacore::MDirection& obsdirection); // default: Zenith
			      
      // return number of voltage patterns satisfying the given constraints
      int numvps(const casacore::String& telescope,
		 const casacore::MEpoch& obstime,
		 const casacore::MFrequency& freq, 
		 const casacore::MDirection& obsdirection=casacore::MDirection(casacore::Quantity( 0., "deg"), // default is the Zenith
							   casacore::Quantity(90., "deg"), 
							   casacore::MDirection::AZEL)
		 ); 


      // get the voltage pattern satisfying the given constraints
      bool getvp(casacore::Record &rec,
		 const casacore::String& telescope,
		 const casacore::MEpoch& obstime,
		 const casacore::MFrequency& freq, 
		 const casacore::String& antennatype="", 
		 const casacore::MDirection& obsdirection=casacore::MDirection(casacore::Quantity( 0., "deg"), // default is the Zenith
							   casacore::Quantity(90., "deg"), 
							   casacore::MDirection::AZEL)
		 ); 

      // get a general voltage pattern for the given telescope and ant type if available
      bool getvp(casacore::Record &rec,
		 const casacore::String& telescope,
		 const casacore::String& antennatype=""
		 ); 

      // get a set of all necessary beams and their properties for a given antenna list
      bool getvps(casacore::Vector<casacore::Record> & unique_out_rec_list, // the list of unique beam records
		  casacore::Vector<casacore::Vector<unsigned int> >& beam_index, // indices to the above vectors in sync with AntennaNames
		  const casacore::String& telescope,
		  const casacore::Vector<casacore::MEpoch>& inpTimeRange, // only elements 0 and 1 are used; if 1 is not present it is assumed to be inf
		  const casacore::Vector<casacore::MFrequency>& inpFreqRange, // must contain at least one element; beams will be provided for each element 
		  const casacore::Vector<casacore::String>& AntennaNames, // characters 0 and 1 are used for ALMA to determine the antenna type
		  const casacore::MDirection& obsdirection=casacore::MDirection(casacore::Quantity( 0., "deg"), // default is the Zenith
							    casacore::Quantity(90., "deg"), 
							    casacore::MDirection::AZEL)
		  );

      bool vpRecIsIdentical(const casacore::Record& rec0, const casacore::Record& rec1);

    protected:
      VPManager(bool verbose=false);

    private:
      static VPManager* instance_p;

      static std::recursive_mutex mutex_p;

      casacore::Record vplist_p; 
      std::map<casacore::String, int > vplistdefaults_p; 
      AntennaResponses aR_p; 

      inline casacore::String antennaDescription(const casacore::String& telescope,
				       const casacore::String& antennatype){
	if(antennatype.empty()) return telescope;
	return telescope + " " + antennatype;
      };

      inline casacore::String telFromAntDesc(const casacore::String& antDesc){
	casacore::String tempstr = antDesc;
	if(casacore::StringContains(tempstr, " ")) return std::string(casacore::GetStringUpToExcluding(tempstr, " "));
	return tempstr;
      };

      inline casacore::String antTypeFromAntDesc(const casacore::String& antDesc){
	casacore::String tempstr = antDesc;
	if(casacore::StringContains(tempstr, " ")) return std::string(casacore::GetStringAfter(tempstr, " "));
	tempstr = "";
	return tempstr;
      };

    };

} //# NAMESPACE CASA - END
#endif
