//# ImagerMultiMS.h: Imager functionality sits here; 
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
//#
//# $Id$


#ifndef SYNTHESIS_IMAGERMULTIMS_H
#define SYNTHESIS_IMAGERMULTIMS_H

#include <string>

#include <synthesis/MeasurementEquations/Imager.h>

namespace casa {

  class ImagerMultiMS : public Imager
    {

    public: 
      // Default constructor with no ms                                        

      ImagerMultiMS();
      //Copy the sub ms to memory useful when imaging only 
      //a few channels 
      virtual bool setDataToMemory(const std::string& msname, const std::string& mode,
				   const casacore::Vector<int>& nchan, 
				   const casacore::Vector<int>& start,
				   const casacore::Vector<int>& step,
				   const casacore::Vector<int>& spectralwindowids,
				   const casacore::Vector<int>& fieldids,
				   const std::string& msSelect,
				   const std::string& timerng,
				   const std::string& fieldnames,
				   const casacore::Vector<int>& antIndex,
				   const std::string& antnames,
				   const std::string& spwstring,
				   const std::string& uvdist,
				   const std::string& scan,
                                   const std::string& intent="",
                                   const std::string& obs="");  // select by obs ID
      // Set the data selection on for each ms seperately
      virtual  bool setDataPerMS(const std::string& msname, const std::string& mode,
				 const casacore::Vector<int>& nchan, 
				 const casacore::Vector<int>& start,
				 const casacore::Vector<int>& step,
				 const casacore::Vector<int>& spectralwindowids,
				 const casacore::Vector<int>& fieldids,
				 const std::string& msSelect="",
				 const std::string& timerng="",
				 const std::string& fieldnames="",
				 const casacore::Vector<int>& antIndex=casacore::Vector<int>(),
				 const std::string& antnames="",
				 const std::string& spwstring="",
				 const std::string& uvdist="",
                                 const std::string& scan="",
                                 const std::string& intent="",
                                 const std::string& obs="",
                                 const bool useModel=false,
				 const bool msreadonly=false);


       // Set image construction parameters
      virtual bool setimage(const int nx, const int ny,
		const casacore::Quantity& cellx, const casacore::Quantity& celly,
		const std::string& stokes,
                bool doShift,
		const casacore::MDirection& phaseCenter, 
                const casacore::Quantity& shiftx, const casacore::Quantity& shifty,
		const std::string& mode, const int nchan,
                const int start, const int step,
		const casacore::MRadialVelocity& mStart, const casacore::MRadialVelocity& mStep,
		const casacore::Vector<int>& spectralwindowids, const int fieldid,
		const int facets, const casacore::Quantity& distance);
  

      bool selectDataChannel();
      
      // Lock the ms and its subtables
      virtual bool lock();
      
      // Unlock the ms and its subtables
      virtual bool unlock();

      //open sub tables
      virtual bool openSubTables();
      
      // @copydoc Imager::mapExtent()
      virtual bool mapExtent(const std::string &referenceFrame, const std::string &movingSource,
              const std::string &pointingColumn, casacore::Vector<double> &center, casacore::Vector<double> &blc,
              casacore::Vector<double> &trc, casacore::Vector<double> &extent);

    protected:
      
      casacore::Block<casacore::Vector<int> > blockNChan_p;
      casacore::Block<casacore::Vector<int> > blockStart_p;
      casacore::Block<casacore::Vector<int> > blockStep_p;
      casacore::Block<casacore::Vector<int> > blockSpw_p;
      casacore::Block<casacore::MeasurementSet> blockMSSel_p;
      bool setDataOnThisMS(casacore::MeasurementSet& ms, const std::string& mode="none",
			   const casacore::Vector<int>& nchan=casacore::Vector<int>(0), 
			   const casacore::Vector<int>& start=casacore::Vector<int>(1,0),
			   const casacore::Vector<int>& step=casacore::Vector<int>(1,1),
			   const casacore::Vector<int>& spectralwindowids=casacore::Vector<int>(0),
			   const casacore::Vector<int>& fieldids=casacore::Vector<int>(0),
			   const std::string& msSelect="",
			   const std::string& timerng="",
			   const std::string& fieldnames="",
			   const casacore::Vector<int>& antIndex=casacore::Vector<int>(),
			   const std::string& antnames="",
			   const std::string& spwstring="",
			   const std::string& uvdist="",
			   const std::string& scan="",
                           const std::string& intent="",
                           const std::string& obs="");
      bool dataSet_p;

      
    };
  
} //# NAMESPACE CASA - END


#endif


