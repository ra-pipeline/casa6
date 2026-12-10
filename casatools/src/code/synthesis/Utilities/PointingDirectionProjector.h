#ifndef _SYNTHESYS_POINTING_DIRECTION_PROJECTOR_H_
#define _SYNTHESYS_POINTING_DIRECTION_PROJECTOR_H_

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Logging/LogIO.h>

namespace casa {
// Partially projection code from ASAP GenericEdgeDetector
class Projector {
public:
  Projector();
  virtual ~Projector() {
  }
  void setDirection(const casacore::Matrix<double> &dir);
  void setReferenceCoordinate(double const lat, double const lon);
  void setReferencePixel(double const refx, double const refy);
  void unsetReferenceCoordinate();
  void unsetReferencePixel();
  bool isReferenceCoordinateSet() const {return user_defined_center_;}
  bool isReferencePixelSet() const {return user_defined_pcenter_;}
  void getUserDefinedReferenceCoordinate(double &lat, double &lon) {
    lat = cenx_user_;
    lon = ceny_user_;
  }
  void getUserDefinedReferencePixel(double &refx, double &refy) {
    refx = pcenx_user_;
    refy = pceny_user_;
  }
  virtual const casacore::Matrix<double>& project() = 0;
protected:
  // From asap/src/MathUtils
  void rotateRA(casacore::Vector<double> &v);
  // casacore::Input data
  casacore::Matrix<double> dir_;

  // logging
  casacore::LogIO os_;

private:
  // private attributes
  double cenx_user_;
  double ceny_user_;
  bool user_defined_center_;
  double pcenx_user_;
  double pceny_user_;
  bool user_defined_pcenter_;
};

class OrthographicProjector: public Projector {
public:
  OrthographicProjector(float pixel_scale = 0.5);
  virtual ~OrthographicProjector();
  const casacore::Matrix<double>& project();
  const casacore::Vector<double>& p_center() const {
    return p_center_;
  }
  const casacore::Vector<double>& p_size() const {
    return p_size_;
  }
  double pixel_size() const {
    return dy_;
  }

private:
  void scale_and_center();
  // options
  float pixel_scale_;
  // pixel info
  double cenx_;
  double ceny_;
  double pcenx_;
  double pceny_;
  unsigned int nx_;
  unsigned int ny_;
  double dx_;
  double dy_;

  // storage for projection
  casacore::Matrix<double> pdir_;

  // projection parameters computed from input directions
  casacore::Vector<double> p_center_;
  casacore::Vector<double> p_size_;
};

} // end of namespace casa

#endif /* _SYNTHESYS_POINTING_DIRECTION_PROJECTOR_H_ */
