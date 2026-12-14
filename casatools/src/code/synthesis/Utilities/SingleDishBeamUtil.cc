#include <string>
#include <algorithm>
#include <cstddef>
#include <memory>
#include <cassert>
#include <memory>
#include <iostream>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Logging.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/TableMeasures/ScalarMeasColumn.h>
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/tables/TaQL/ExprNode.h>

#include <synthesis/Utilities/PointingDirectionCalculator.h>
#include <synthesis/Utilities/SingleDishBeamUtil.h>

using namespace std;
using namespace casacore;

#define _ORIGIN LogOrigin("SingleDishBeamUtil", __func__, WHERE)

namespace casa { //# NAMESPACE CASA - BEGIN

SingleDishBeamUtil::SingleDishBeamUtil(const MeasurementSet &ms,
				       const std::string &referenceFrame,
				       const std::string &movingSource,
				       const std::string &pointingColumn,
				       const std::string &antenna)
       : referenceFrame_(referenceFrame), movingSource_(movingSource),
	 pointingColumn_(pointingColumn), antSel_(antenna)
{
  ms_.reset(new MeasurementSet(ms));
  directionUnit_ = Unit("rad");
}

bool SingleDishBeamUtil::getMapPointings(Matrix<double> &pointingList) {
    try {
        PointingDirectionCalculator calc(*ms_);

        calc.setDirectionColumn(pointingColumn_);
	calc.selectData(antSel_);
        calc.setFrame(referenceFrame_);
        MDirection::Types refType = MDirection::J2000; // any non planet value
        bool status = false;
        status = MDirection::getType(refType, movingSource_);
        bool doMovingSourceCorrection = (status == true &&
                MDirection::N_Types < refType &&
                refType < MDirection::N_Planets);
        if (doMovingSourceCorrection) {
            calc.setMovingSource(movingSource_);
        }
        calc.setDirectionListMatrixShape(PointingDirectionCalculator::COLUMN_MAJOR);

        pointingList = calc.getDirection();
	directionUnit_ = Unit("rad");
        Vector<double> longitude = pointingList.column(0);
        Vector<double> latitude = pointingList.column(1);

	if (longitude.size() < 2) return true; // no need for boundary check.

        // Diagnose if longitude values are divided by periodic boundary surface
        // (+-pi or 0, 2pi)
        // In this case, mean of longitude should be around 0 (+-pi) or pi (0,2pi)
        // and stddev of longitude array be around pi.
        double longitudeMean = mean(longitude);
        double longitudeStddev = stddev(longitude);
        if (longitudeStddev > 2.0 / 3.0 * M_PI) {
            // likely to be the case
            if (abs(longitudeMean) < 0.5 * M_PI) {
                // periodic boundary surface would be +-pi
                for (size_t i = 0; i < longitude.nelements(); ++i) {
                    if (longitude[i] < 0.0) {
                        longitude[i] += (2.0*M_PI);
                    }
                }
            }
            else if (abs(longitudeMean - M_PI) < 0.5 * M_PI ) {
                // periodic boundary surface would be 0,2pi
                for (size_t i = 0; i < longitude.nelements(); ++i) {
                    if (longitude[i] < M_PI) {
                        longitude[i] += (2.0*M_PI);
                    }
                }
            }
        }
    }
    catch (AipsError &e) {
        LogIO os(LogOrigin("Imager", "getMapPointings", WHERE));
        os << LogIO::SEVERE << "Failed due to the rror \"" << e.getMesg() << "\"" << LogIO::POST;
        return false;
    }
    catch (...) {
        LogIO os(LogOrigin("Imager", "getMapPointings", WHERE));
        os << LogIO::SEVERE << "Failed due to unknown error" << LogIO::POST;
        throw;
        return false;
    }
    return true;
}

  bool SingleDishBeamUtil::getPointingSamplingRaster(Quantum<Vector<double>> &sampling, Quantity &positionAngle) {
    LogIO os(_ORIGIN);
    os << "calculating sampling interval assuming raster scan." << LogIO::POST;
    try {
      Vector<double> samplingVal(2, 0.0);
      // Get time sorted pointing (sort by ANTENNA, TIME)
      Matrix<double> pointingList;
      ThrowIf (!getMapPointings(pointingList), "Failed to get map pointings");
      os << "got " << pointingList.column(0).size() << " pointings of " << antSel_  << LogIO::POST;
      // Get timestamps
      Block<std::string> sortColumns(2);
      sortColumns[0] = "ANTENNA1";
      sortColumns[1] = "TIME";
      MSSelection thisSelection;
      thisSelection.setAntennaExpr(antSel_);
      TableExprNode exprNode = thisSelection.getTEN(&(*ms_));
      if (exprNode.isNull()) {
	throw(AipsError("Invalid antenna selection"));
      }
      MeasurementSet tmp = (*ms_)(exprNode);
      std::shared_ptr<MeasurementSet> sortedMS (new MeasurementSet(tmp.sort(sortColumns)));
      AlwaysAssert(sortedMS->nrow() == pointingList.column(0).size(), AipsError);
      ScalarMeasColumn<MEpoch> timeColumn_;
      timeColumn_.attach(*sortedMS, "TIME");
      // Get time and pointings of unique time stamp per antenna
      Vector<unsigned int> uniqueAntTimeIdx(sortedMS->nrow());
      Vector<double> uniqueAntTimes(sortedMS->nrow());
      double currentTime = timeColumn_.convert(0, MEpoch::UTC).get("s").getValue();
      unsigned int itime = 0;
      // Initial time stamp
      uniqueAntTimeIdx(itime) = 0;
      uniqueAntTimes(itime) = currentTime;
      ++itime;
      for (unsigned int i = 1; i < sortedMS->nrow(); ++i) {
	double nextTime = timeColumn_.convert(i, MEpoch::UTC).get("s").getValue();
	if (abs(nextTime-currentTime) > 1.e-14*currentTime) {
	  uniqueAntTimeIdx(itime) = i;
	  uniqueAntTimes(itime) = nextTime;
	  ++itime;
	}
	currentTime = nextTime;
      }
      if (itime != uniqueAntTimeIdx.size()) {
	uniqueAntTimeIdx.resize(itime, true);
	uniqueAntTimes.resize(itime, true); 
      }
      os << LogIO::DEBUG1 << uniqueAntTimeIdx.size() << " unique time stamps"  << LogIO::POST;
      if (uniqueAntTimes.size() == 1) {
	samplingVal = 0.0;
	sampling = Quantum< Vector<double> >(samplingVal, directionUnit_);
	positionAngle = Quantity(0.0, "rad");
	os << LogIO::NORMAL
	   << "Got only one pointing. exiting without calculating sampling interval."
	   << LogIO::POST;
	return true;
      }
      Vector<double> longitude(uniqueAntTimes.size());
      Vector<double> latitude(longitude.size());
      {
	Vector<double> all_longitude = pointingList.column(0); // time sorted pointing list
	Vector<double> all_latitude = pointingList.column(1);
	for (uint i = 0; i < uniqueAntTimeIdx.size(); ++i) {
	  longitude(i) = all_longitude[uniqueAntTimeIdx[i]];
	  latitude(i) = all_latitude[uniqueAntTimeIdx[i]];
	}
      }
      // calculate pointing interval assuming RASTER
      Vector<double> delta_lon(longitude.size()-1);
      Vector<double> delta_lat(delta_lon.size());
      double min_lat, max_lat;
      minMax(min_lat, max_lat, latitude);
      double center_lat = 0.5*(min_lat+max_lat);
      for (size_t i=0; i < delta_lon.size(); ++i) {
	double dlon = (longitude[i+1]-longitude[i])*cos(center_lat);
	delta_lon[i] = abs(dlon) > 1.e-8 ? dlon : 1.e-8;
	delta_lat[i] = latitude[i+1]-latitude[i];
      }
      {	// sampling interval along scan row
	Vector<double> delta2(delta_lon.size());
	delta2 = square(delta_lon) + square(delta_lat);
	samplingVal(0) = sqrt(median(delta2));
	os << LogIO::DEBUG1 << "sampling interval along scan: " << samplingVal(0)
	   << " " << directionUnit_.getName() << LogIO::POST;
      }
      { // position angle
	Vector<double> delta_tan(delta_lon.size());
	delta_tan = delta_lat/delta_lon;
	double positionAngleVal = atan(median(delta_tan));
	positionAngleVal = std::isfinite(positionAngleVal) ? positionAngleVal: 0.5*M_PI;
	positionAngle = Quantity(positionAngleVal, "rad");
	os << LogIO::DEBUG1 << "position angle of scan direction: " << positionAngle << LogIO::POST;
      }
      { // sampling interval orthogonal to scan row
	vector<unsigned int> gap_idx(0);
	unsigned int numAntGap = 0;
	os << LogIO::DEBUG1 << "start analysing raster pattern by time gap " << LogIO::POST;
	{// detect raster gap by time interval
	  Vector<double> deltaTime(uniqueAntTimes.size()-1);
	  Vector<double> positiveTimeGap(deltaTime.size());
	  unsigned int itime = 0;
	  for (unsigned int i = 0; i < deltaTime.size(); ++i) {
	    deltaTime[i] = uniqueAntTimes[i+1] - uniqueAntTimes[i];
	    if (deltaTime[i] > 0.0) {
	      positiveTimeGap[itime] = deltaTime[i];
	      ++itime;
	    }
	  }
	  positiveTimeGap.resize(itime, true);
	  double medianInterval5 = double(5)*median(positiveTimeGap);
	  os << LogIO::DEBUG1 << "Gap interval threshold = " << medianInterval5  << LogIO::POST;
	  for (unsigned int i = 0; i < deltaTime.size(); ++i) {
	    if (deltaTime[i] > medianInterval5) {// raster row gap
	      gap_idx.push_back(i);
	    } else if (deltaTime[i] < 0.0 || i == deltaTime.size()-1) { // antenna gap
	      gap_idx.push_back(i);
	      ++numAntGap;
	    }
	  }
	}
	if (gap_idx.size()==numAntGap) {// no gap detected.
	  os << LogIO::NORMAL << "No time gap found in scans. The scan pattern may not be RASTER. Median sampling interval will be returned." << LogIO::POST;
	  samplingVal(1) = 0.0;
	  sampling = Quantum< Vector<double> >(samplingVal, directionUnit_);
	  os << "sampling interval: " << sampling << ", pa: " << positionAngle  << LogIO::POST;
	  return true;
	}
	os << LogIO::DEBUG1 << gap_idx.size() << " raster rows detected" << LogIO::POST;
	//os << LogIO::DEBUGGING << "gap idx = " << Vector<uInt>(gap_idx) << LogIO::POST;
	// a unit vector of orthogonal direction
	Vector<double> orth_vec(2);
	orth_vec(0) = cos(positionAngle.getValue("rad")+0.5*M_PI);
	orth_vec(1) = sin(positionAngle.getValue("rad")+0.5*M_PI);
	os << LogIO::DEBUG1 << "orthogonal vector = " << orth_vec << LogIO::POST;
	// median lon, lat in each raster row
	Vector<double> typical_lon(gap_idx.size());
	Vector<double> typical_lat(gap_idx.size());
	for (unsigned int i = 0; i < gap_idx.size(); ++i) {
	  unsigned int start_idx, num_dump;
	  if (i==0) start_idx = 0;
	  else start_idx = gap_idx[i-1] + 1;
	  num_dump = gap_idx[i]-start_idx + 1;
	  typical_lon(i) = median(longitude(Slice(start_idx, num_dump)));
	  typical_lat(i) = median(latitude(Slice(start_idx, num_dump)));
	}
	os << LogIO::DEBUG1 << "Typical longitude of scan row (first 10 at max) = "
	   << typical_lon(Slice(0, std::min<std::size_t>(typical_lon.size(), 10))) << LogIO::POST;
	os << LogIO::DEBUG1 << "Typical latitude of scan row (first 10 at max) = "
	   << typical_lat(Slice(0, std::min<std::size_t>(typical_lat.size(), 10))) << LogIO::POST;
	Vector<double> orth_dist(typical_lon.size()-1);
	for (unsigned int i = 0; i < typical_lon.size()-1; ++i) {
	  double delta_row_lon, delta_row_lat;
	  delta_row_lon = typical_lon(i) - typical_lon(i+1);
	  delta_row_lat = typical_lat(i) - typical_lat(i+1);
	  // product of orthogonal vector and row gap vector
	  orth_dist(i) = abs(delta_row_lon*orth_vec(0) + 
			     delta_row_lat*orth_vec(1));
	}
	samplingVal(1) = median(orth_dist);
	os << LogIO::DEBUG1 << "sampling interval between scan row: " << samplingVal(1)
	   << " " << directionUnit_.getName() << LogIO::POST;
      }
      sampling = Quantum<Vector<double>>(samplingVal, directionUnit_);
    }
    catch (AipsError &e) {
        os << LogIO::SEVERE << "Failed due to the rror \"" << e.getMesg() << "\"" << LogIO::POST;
        return false;
    }
    catch (...) {
        os << LogIO::SEVERE << "Failed due to unknown error" << LogIO::POST;
        throw;
        return false;
    }
    os << LogIO::NORMAL << "sampling interval: " << sampling
       << ", pa: " << positionAngle  << LogIO::POST;
    return true;
}

} //# NAMESPACE CASA - END
