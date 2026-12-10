#include <memory>
/*
 * MSUVBin.h: This file contains the interface definition of the MSUVBin class.
//#
//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)

 //# Copyright (C) 2014
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU  General Public License as published by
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

//#        Postal address:
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#

 *  Created on: Feb 3, 2014
 *      Author: kgolap
 */

#ifndef MSTRANSFORM_MSUVBIN_H
#define MSTRANSFORM_MSUVBIN_H
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisBufferUtil.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisBufferUtil.h>
namespace casa { //# NAMESPACE CASA - BEGIN


class MSUVBin {
public:
	MSUVBin();
	//npol should be only 1, 2 (parallel hands)  or 4
	MSUVBin(const casacore::MDirection& phaseCenter, const int nx,
		const int ny, const int nchan, const int npol, casacore::Quantity cellx, casacore::Quantity celly, casacore::Quantity freqStart, casacore::Quantity freqStep, float memFraction=0.5, bool dow=false, bool doflag=false);
	//Constructor to bin into an existing gridded ms
	MSUVBin (casacore::MeasurementSet& ms);
	//The following can be called multiple times to setup multiple input MS
	virtual bool selectData(const casacore::String& msname, const casacore::String& spw = "", const casacore::String& field = "",
			const casacore::String& baseline = "", const casacore::String& scan = "",
			const casacore::String& uvrange = "", const casacore::String& taql = "",
			const casacore::String& subarray = "", const casacore::String& correlation = "",
			const casacore::String& intent = "", const casacore::String& obs = "");
	//void setInputMS(const casacore::MeasurementSet& ms);
	//void setInputMS(const casacore::Block<const casacore::MeasurementSet*> mssPtr);
	void setOutputMS(const casacore::String& msname);
	//forceDiskUsage is to avoid using in memory gridding even if there is
	bool fillOutputMS();
	virtual ~MSUVBin();
	//Helper function for creating casacore::MDirection from a string
	static bool String2MDirection(const casacore::String& theString,
					            casacore::MDirection& theMeas, const casacore::String msname="");

private:
	static int sepCommaEmptyToVectorStrings(casacore::Vector<casacore::String>& retStr,
			  const casacore::String& str);
	bool fillSmallOutputMS();
	bool fillNewBigOutputMS();
	bool fillBigOutputMS();
	int recoverGridInfo(const casacore::String& msname);
	void storeGridInfo();
	void createOutputMS(const int nrrows);
	int makeUVW(const double reffreq, casacore::Vector<double>& incr, casacore::Vector<int>& cent, casacore::Matrix<double>&uvw);
	void locateuvw(casacore::Matrix<int>& locuv, const casacore::Vector<double>& increment,
			const casacore::Vector<int>& center, const casacore::Matrix<double>& uvw);
	void gridData(const vi::VisBuffer2& vb, casacore::Cube<casacore::Complex>& grid,
			casacore::Matrix<float>& wght, casacore::Cube<float>& wghtSpec,
			casacore::Cube<bool>& flag, casacore::Vector<bool>& rowFlag, casacore::Matrix<double>& uvw, casacore::Vector<int>& ant1,
			casacore::Vector<int>& ant2, casacore::Vector<double>& time, const casacore::Matrix<int>& locuv);
	void gridData(const vi::VisBuffer2& vb, casacore::Cube<casacore::Complex>& grid,
			casacore::Matrix<float>& wght, casacore::Cube<float>& wghtSpec,
			casacore::Cube<bool>& flag, casacore::Vector<bool>& rowFlag, casacore::Matrix<double>& uvw, casacore::Vector<int>& ant1,
			casacore::Vector<int>& ant2, casacore::Vector<double>& time, const int startchan, const int endchan);
	void gridDataConv(const vi::VisBuffer2& vb, casacore::Cube<casacore::Complex>& grid,
		       casacore::Matrix<float>& /*wght*/, casacore::Cube<casacore::Complex>& wghtSpec,
		       casacore::Cube<bool>& flag, casacore::Vector<bool>& rowFlag, casacore::Matrix<double>& uvw, casacore::Vector<int>& ant1,
		       casacore::Vector<int>& ant2, casacore::Vector<double>& timeCen, const int startchan, const int endchan, 
		       const casacore::Cube<casacore::Complex>& convFunc, const casacore::Vector<int>& convSupport, const double wScale, const int convSampling);
	void gridDataConvThr(const vi::VisBuffer2& vb, casacore::Cube<casacore::Complex>& grid,
			     casacore::Cube<casacore::Complex>& wghtSpec,
		       casacore::Cube<bool>& flag, casacore::Vector<bool>& rowFlag, casacore::Matrix<double>& uvw, casacore::Vector<int>& ant1,
		       casacore::Vector<int>& ant2, casacore::Vector<double>& timeCen, const int startchan, const int endchan, 
		       const casacore::Cube<casacore::Complex>& convFunc, const casacore::Vector<int>& convSupport, const double wScale, const int convSampling);
	void inplaceGridData(const vi::VisBuffer2& vb);
	void inplaceLargeBW(const vi::VisBuffer2& vb);
	void inplaceSmallBW(const vi::VisBuffer2& vb);
	void makeCoordsys();
	void weightSync();
	void multiThrLoop(const int outchan, const vi::VisBuffer2& vb, double refFreq,  
			 casacore::Vector<float> scale, bool hasCorrected,bool needRot, 
			 const casacore::Vector<double>& phasor, const casacore::Vector<double>& visFreq, 
			 const double& fracbw,  
			 casacore::Complex*& grid, casacore::Complex*& wghtSpec, bool*& flag, 
			 bool*& rowFlag, double*& uvw, int*& ant1,
			  int*& ant2, double*& timeCen, double*& sumWeight, double*& numvis, 
			  const int startchan, 
			 const int endchan, const casacore::Cube<casacore::Complex>& convFunc, const casacore::Vector<int>& convSupport, const double wScale, const int convSampling );
	void locateFlagFromGrid(vi::VisBuffer2& vb, casacore::Cube<bool>& datFlag,
				casacore::Cube<float>& wghtSpec,
				casacore::Cube<bool>& flag, casacore::Vector<bool>& rowFlag, casacore::Matrix<double>& uvw, casacore::Vector<int>& ant1,
				casacore::Vector<int>& ant2, casacore::Vector<double>& timeCen, const int startchan, const int endchan);
	// returns a false if either no channel map or pol map onto grid
	bool datadescMap(const vi::VisBuffer2& vb, double& fracbw);
	bool datadescMap(const VisBuffer& vb);
	bool saveData(const casacore::Cube<casacore::Complex>& grid, const casacore::Cube<bool>&flag, const casacore::Vector<bool>& rowFlag,
					const casacore::Cube<float>&wghtSpec, const casacore::Matrix<float>& wght,
					const casacore::Matrix<double>& uvw, const casacore::Vector<int>& ant1,
					const casacore::Vector<int>& ant2, const casacore::Vector<double>& time);

	bool saveData(const casacore::Cube<casacore::Complex>& grid, const casacore::Cube<bool>&flag, const casacore::Vector<bool>& rowFlag,
					const casacore::Cube<float>&wghtSpec,
					const casacore::Matrix<double>& uvw, const casacore::Vector<int>& ant1,
		      const casacore::Vector<int>& ant2, const casacore::Vector<double>& time, const int startchan, const int endchan, 	const casacore::Cube<float>& imagwghtSpec=casacore::Cube<float>());
	void fillSubTables();
	void fillFieldTable();
	void copySubtable(const casacore::String& tabName, const casacore::Table& inTab,
	                    const bool noRows=false);
	void fillDDTables();
	void setTileCache();
	void makeSFConv(casacore::Cube<casacore::Complex>&convFunc, 
			casacore::Vector<int>& convSupport, double& wScale, int& convSampling, 
			int& convSize);
  void makeWConv(vi::VisibilityIterator2& iter,casacore::Cube<casacore::Complex>& convFunc, 
		       casacore::Vector<int>& convSupport,
			double& wScale, int& convSampling, int& convSize );
  //Check if input values are matching to what is stored in existant grid
  bool checkOutputGridParams();
	casacore::CoordinateSystem csys_p;
	int nx_p, ny_p, nchan_p, npol_p;
	double freqStart_p, freqStep_p;
	casacore::Vector<int> chanMap_p, polMap_p;
	casacore::Vector<casacore::Vector<int> > chanMapRev_p;
	casacore::MDirection phaseCenter_p;
	casacore::Vector<double> deltas_p;
	casacore::Vector<int> whichStokes_p;
	bool existOut_p;
	casacore::String outMSName_p;
	std::shared_ptr<casacore::MeasurementSet> outMsPtr_p;
  //This has to be as it is because of vi2 constructor where this is used
	casacore::Block<const casacore::MeasurementSet *> mss_p;
	VisBufferUtil vbutil_p;
	float memFraction_p;
	bool doW_p, doFlag_p;
	casacore::Matrix<double> numVis_p;
	casacore::Matrix<double> sumWeight_p;

}; // end class MSUVBin
} //# NAMESPACE CASA - END
#endif /* MSTRANSFORM_MSUVBIN_H */
