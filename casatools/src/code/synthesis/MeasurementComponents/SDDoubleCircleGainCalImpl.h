/*
 * SDDoubleCircleGainCal.h
 *
 *  Created on: May 31, 2016
 *      Author: nakazato
 */

#ifndef SYNTHESIS_MEASUREMENTCOMPONENTS_SDDOUBLECIRCLEGAINCALIMPL_H_
#define SYNTHESIS_MEASUREMENTCOMPONENTS_SDDOUBLECIRCLEGAINCALIMPL_H_

#include <map>
#include <list>

#include <casacore/casa/aipstype.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/Containers/Block.h>

namespace casa { // namespace casa START

class TimeRangeKey {
public:
  struct Less {
    bool operator()(TimeRangeKey const &a, TimeRangeKey const &b) const {
      for (size_t i = 0; i < 3; ++i) {
        if (a.meta_[i] != b.meta_[i]) {
          return a.meta_[i] < b.meta_[i];
        }
      }
      // a.meta_ == b.meta_
      return false;
    }
  };
  TimeRangeKey(int const field_id, int const antenna_id,
  int const feed_id) :
      meta_(3) {
    meta_[0] = field_id;
    meta_[1] = antenna_id;
    meta_[2] = feed_id;
  }
  ~TimeRangeKey() = default;
private:
  casacore::Block<int> meta_;
  TimeRangeKey() = delete;
};

typedef std::pair<double, double> TimeRange;
typedef std::list<TimeRange> TimeRangeList;

class TimeRangeListTool {
public:
  static bool InRange(TimeRange const &timerange, double const current_time) {
    auto const time_from = timerange.first * (1.0 - DBL_EPSILON);
    auto const time_to = timerange.second * (1.0 + DBL_EPSILON);
    return time_from < current_time && current_time < time_to;
  }

  static bool InRange(TimeRangeList const &timerange_list, double const current_time) {
    for (auto iter = timerange_list.begin(); iter != timerange_list.end(); ++iter) {
      if (InRange(*iter, current_time)) {
        return true;
      }
    }
    return false;
  }
};

class SDDoubleCircleGainCalImpl {
public:
  SDDoubleCircleGainCalImpl();
  virtual ~SDDoubleCircleGainCalImpl();

  // getter
  // get size of the central region in radian
  double getCentralRegion() const {
    return central_region_;
  }
  bool isSmoothingActive() const {
    return do_smooth_;
  }
  // get smoothing size
  int getSmoothingSize() const {
    return smooth_size_;
  }
  // get observing frequency in Hz
  double getObservingFrequency() const {
    return observing_frequency_;
  }
  // get antenna diameter in meter
  double getAntennaDiameter() const {
    return antenna_diameter_;
  }

  // primvary beam size in radian
  double getPrimaryBeamSize() const;

  // default smoothing size
  int getDefaultSmoothingSize() const;

  // get radius of the central region in radian
  double getRadius();

  // get effective smoothing size
  int getEffectiveSmoothingSize();

  // setter
  // set radius of the central region in radian
  void setCentralRegion(double value) {
    central_region_ = value;
  }

  // activate smoothing and set smoothing size
  void setSmoothing(int size) {
    do_smooth_ = true;
    smooth_size_ = size;
  }

  // deactivate smoothing
  void unsetSmoothing() {
    do_smooth_ = false;
    smooth_size_ = -1;
  }

  // set observing frequency in Hz
  void setObservingFrequency(double value) {
    observing_frequency_ = value;
  }

  // set antenna diameter in meter
  void setAntennaDiameter(double value) {
    antenna_diameter_ = value;
  }

  // gain calibration
  // based on Stephen White's IDL script
  void calibrate(casacore::Cube<float> const &data,
  casacore::Vector<double> const &time,
  casacore::Matrix<double> const &direction,
  casacore::Vector<double> &gain_time,
  casacore::Cube<float> &gain);
  // subspecies that take into account flag (false: valid, true: invalid)
  void calibrate(casacore::Cube<float> const &data,
  casacore::Cube<bool> const &flag,
  casacore::Vector<double> const &time,
  casacore::Matrix<double> const &direction,
  casacore::Vector<double> &gain_time,
  casacore::Cube<float> &gain,
  casacore::Cube<bool> &gain_flag);

  // gain calibration implementation
  void doCalibrate(casacore::Vector<double> &gain_time,
  casacore::Cube<float> &gain,
  casacore::Cube<bool> &gain_flag);

  // find time range that observed central region
  bool findTimeRange(casacore::Vector<double> const &time,
  casacore::Vector<double> const &interval,
  casacore::Matrix<double> const &direction,
      TimeRangeList &timerange);

  // apply gain factor
//  void apply(casacore::Vector<casacore::Double> const &gain_time,
//      casacore::Cube<casacore::Float> const &gain,
//      casacore::Vector<casacore::Double> const &time,
//      casacore::Cube<casacore::Float> &data);

private:
  // radius of the central region [rad]
  double central_region_;

  // flag for smoothing
  bool do_smooth_;

  // smoothing size
  int smooth_size_;

  // parameter for primary beam size determination
  // observing frequency [Hz]
  double observing_frequency_;

  // antenna diameter [m]
  double antenna_diameter_;

  // logger
  casacore::LogIO logger_;

  // find data within radius
  void findDataWithinRadius(double const radius,
  casacore::Vector<double> const &time,
  casacore::Cube<float> const &data,
  casacore::Matrix<double> const &direction,
  casacore::Vector<double> &gain_time,
  casacore::Cube<float> &gain);
  void findDataWithinRadius(double const radius,
  casacore::Vector<double> const &time,
  casacore::Cube<float> const &data,
  casacore::Cube<bool> const &flag,
  casacore::Matrix<double> const &direction,
  casacore::Vector<double> &gain_time,
  casacore::Cube<float> &gain,
  casacore::Cube<bool> &gain_flag);
};

} // namespace casa END

#endif /* SYNTHESIS_MEASUREMENTCOMPONENTS_SDDOUBLECIRCLEGAINCALIMPL_H_ */
