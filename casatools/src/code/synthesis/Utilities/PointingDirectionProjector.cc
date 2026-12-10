#include <synthesis/Utilities/PointingDirectionProjector.h>

#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

using namespace casacore;
using namespace casacore;

using namespace casacore;
namespace casa {
Projector::Projector() :
    user_defined_center_(false), user_defined_pcenter_(false) {
}

void Projector::setDirection(const Matrix<double> &dir) {
  dir_.reference(dir.copy());
  Vector<double> ra(dir_.row(0));
  rotateRA(ra);
}

void Projector::setReferenceCoordinate(double const lat, double const lon) {
  cenx_user_ = lat;
  ceny_user_ = lon;
  user_defined_center_ = true;
}
void Projector::setReferencePixel(double const refx, double const refy) {
  pcenx_user_ = refx;
  pceny_user_ = refy;
  user_defined_pcenter_ = true;
}

void Projector::unsetReferenceCoordinate() {
  user_defined_center_ = false;
}
void Projector::unsetReferencePixel() {
  user_defined_pcenter_ = false;
}

void Projector::rotateRA(Vector<double> &v) {
  unsigned int len = v.nelements();
  Vector<double> work(len);

  for (unsigned int i = 0; i < len; i++) {
    work[i] = fmod(v[i], (2.0*M_PI));
    if (work[i] < 0.0) {
      work[i] += (2.0*M_PI);
    }
  }

  Vector<unsigned int> quad(len);
  Vector<unsigned int> nquad(4, 0);
  for (unsigned int i = 0; i < len; i++) {
    unsigned int q = static_cast<unsigned int>(work[i] / M_PI_2);
    nquad[q]++;
    quad[i] = q;
  }

  Vector<bool> rot(4, false);
  if (nquad[0] > 0 && nquad[3] > 0 && (nquad[1] == 0 || nquad[2] == 0)) {
    //cout << "need rotation" << endl ;
    rot[3] = true;
    rot[2] = (nquad[1] == 0 && nquad[2] > 0);
  }

  for (unsigned int i = 0; i < len; i++) {
    if (rot[quad[i]]) {
      v[i] = work[i] - (2.0*M_PI);
    } else {
      v[i] = work[i];
    }
  }
}

OrthographicProjector::~OrthographicProjector() {
  // Do nothing
}

OrthographicProjector::OrthographicProjector(float pixel_scale) :
    Projector(), pixel_scale_(pixel_scale), p_center_(2, 0.0), p_size_(2, 0.0)

{
}

const Matrix<double>& OrthographicProjector::project() {
  scale_and_center();
  // using DirectionCoordinate
  Matrix<double> identity(2, 2, double(0.0));
  identity.diagonal() = 1.0;
  DirectionCoordinate coord(MDirection::J2000, Projection(Projection::SIN),
      cenx_, ceny_, dx_, dy_, identity, pcenx_, pceny_);

  pdir_ = Matrix<double>(dir_.shape());
  double* pdir_p = pdir_.data();
  size_t len = dir_.ncolumn();
  bool b;
  double *dir_p = dir_.getStorage(b);
  double *wdir_p = dir_p;
  Vector<double> world;
  Vector<double> pixel;
  IPosition vshape(1, 2);
  for (unsigned int i = 0; i < len; i++) {
    world.takeStorage(vshape, wdir_p, SHARE);
    pixel.takeStorage(vshape, pdir_p, SHARE);
    coord.toPixel(pixel, world);
    pdir_p += 2;
    wdir_p += 2;
  }
  dir_.putStorage(dir_p, b);
  return pdir_;
}

void OrthographicProjector::scale_and_center() {
  os_.origin(LogOrigin("OrthographicProjector", "scale_and_center", WHERE));

  double xmax, xmin, ymax, ymin;
  minMax( xmin, xmax, dir_.row( 0 ) );
  minMax( ymin, ymax, dir_.row( 1 ) );
  double wx = ( xmax - xmin ) * 1.1;
  double wy = ( ymax - ymin ) * 1.1;

  if (isReferenceCoordinateSet()) {
    getUserDefinedReferenceCoordinate(cenx_, ceny_);
  } else {
    cenx_ = 0.5 * ( xmin + xmax );
    ceny_ = 0.5 * ( ymin + ymax );
  }
  double decCorr = cos( ceny_ );

  // Renaud: uInt len = time_.nelements() ;
      unsigned int len = dir_.ncolumn();
      Matrix<double> dd = dir_.copy();
      for ( unsigned int i = len-1; i > 0; i-- ) {
        //dd(0,i) = ( dd(0,i) - dd(0,i-1) ) * decCorr ;
        dd(0,i) = ( dd(0,i) - dd(0,i-1) ) * cos( 0.5*(dd(1,i-1)+dd(1,i)) );
        dd(1,i) = dd(1,i) - dd(1,i-1);
      }
      Vector<double> dr( len-1 );
      bool b;
      const double *dir_p = dd.getStorage( b );
      const double *x_p = dir_p + 2;
      const double *y_p = dir_p + 3;
      for ( unsigned int i = 0; i < len-1; i++ ) {
        dr[i] = sqrt( (*x_p) * (*x_p) + (*y_p) * (*y_p) );
        x_p += 2;
        y_p += 2;
      }
      dir_.freeStorage( dir_p, b );
      double med = median( dr, false, true, true );
      dy_ = med * pixel_scale_;
      dx_ = dy_ / decCorr;

      double nxTemp = ceil(wx / dx_);
      double nyTemp = ceil(wy / dy_);

      os_ << LogIO::DEBUGGING
      << "len = " << len
      << "range x = (" << xmin << "," << xmax << ")" << endl
      << "range y = (" << ymin << "," << ymax << ")" << endl
      << "direction center = (" << cenx_ << "," << ceny_ << ")" << endl
      << "declination correction: cos(dir_center.y)=" << decCorr << endl
      << "median separation between pointings: " << med << endl
      << "dx=" << dx_ << ", dy=" << dy_ << endl
      << "wx=" << wx << ", wy=" << wy << endl
      << "nxTemp=" << nxTemp << ", nyTemp=" << nyTemp << LogIO::POST;

      if (nxTemp > (double)UINT_MAX || nyTemp > (double)UINT_MAX) {
        throw AipsError("Error in setup: Too large number of pixels.");
      }
      nx_ = static_cast<unsigned int>( nxTemp );
      ny_ = static_cast<unsigned int>( nyTemp );

      // Renaud debug
      p_size_[0] = nxTemp;
      p_size_[1] = nyTemp;

      if (isReferencePixelSet()) {
        getUserDefinedReferencePixel(pcenx_, pceny_);
      } else {
        pcenx_ = 0.5 * double( nx_ - 1 );
        pceny_ = 0.5 * double( ny_ - 1 );
      }

      // Renaud debug
      p_center_[0] = pcenx_;
      p_center_[1] = pceny_;

      os_ << LogIO::DEBUGGING
      << "pixel center = (" << pcenx_ << "," << pceny_ << ")" << endl
      << "nx=" << nx_ << ", ny=" << ny_
      << "n_pointings=" << len << " must be < n_pixels=" << nx_ * ny_ << LogIO::POST ;
}

}
