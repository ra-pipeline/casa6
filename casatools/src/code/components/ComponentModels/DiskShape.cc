//# DiskShape.cc:
//# Copyright (C) 1998,1999,2000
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
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id: DiskShape.cc 21130 2011-10-18 07:39:05Z gervandiepen $

#include <string>
#include <components/ComponentModels/DiskShape.h>
#include <components/ComponentModels/Flux.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/VectorIter.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/measures/Measures/MCDirection.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MeasConvert.h>
#include <casacore/measures/Measures/MeasRef.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Quanta/MVDirection.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/BasicSL/String.h>
#include <cmath>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

DiskShape::DiskShape()
  :TwoSidedShape(),
   _majorAxis(Quantity(1,"'").getValue("rad")),
   _minorAxis(Quantity(1,"'").getValue("rad")),
   _pa(Quantity(0,"deg").getValue("rad")),
   _recipArea(1.0/_area())
{
  DebugAssert(ok(), AipsError);
}

DiskShape::DiskShape(const MDirection& direction, 
             const Quantum<double>& majorAxis,
             const Quantum<double>& minorAxis,
             const Quantum<double>& positionAngle)
  :TwoSidedShape(direction, majorAxis.getFullUnit(),
         minorAxis.getFullUnit(), positionAngle.getFullUnit()),
   _majorAxis(majorAxis.getValue("rad")),
   _minorAxis(minorAxis.getValue("rad")),
   _pa(positionAngle.getValue("rad")),
   _recipArea(1.0/_area())
{
  DebugAssert(ok(), AipsError);
}

DiskShape::DiskShape(const MDirection& direction,
             const Quantum<double>& width,
             const double axialRatio,
             const Quantum<double>& positionAngle) 
  :TwoSidedShape(direction, width.getFullUnit(),
         width.getFullUnit(), positionAngle.getFullUnit()),
   _majorAxis(width.getValue("rad")),
   _minorAxis(_majorAxis*axialRatio),
   _pa(positionAngle.getValue("rad")),
   _recipArea(1.0/_area())
{
  DebugAssert(ok(), AipsError);
}

DiskShape::DiskShape(const DiskShape& other) 
  :TwoSidedShape(other),
   _majorAxis(other._majorAxis),
   _minorAxis(other._minorAxis),
   _pa(other._pa),
   _recipArea(other._recipArea)
{
  DebugAssert(ok(), AipsError);
}

DiskShape::~DiskShape() {
  DebugAssert(ok(), AipsError);
}

DiskShape& DiskShape::operator=(const DiskShape& other) {
  if (this != &other) {
    TwoSidedShape::operator=(other);
    _majorAxis = other._majorAxis;
    _minorAxis = other._minorAxis;
    _pa = other._pa;
    _recipArea = other._recipArea;
  }
  DebugAssert(ok(), AipsError);
  return *this;
}

ComponentType::Shape DiskShape::type() const {
  DebugAssert(ok(), AipsError);
  return ComponentType::DISK;
}

void DiskShape::setWidthInRad(const double majorAxis,
                  const double minorAxis, 
                  const double positionAngle) {
  static const double epsilon = 1.0e-17;
  _majorAxis = majorAxis;
  _minorAxis = minorAxis;
  _minorAxis = std::abs(majorAxis-minorAxis) < epsilon ? majorAxis : minorAxis;
  _pa = positionAngle;
  AlwaysAssert(_majorAxis > 0 && _minorAxis > 0 && _majorAxis >=_minorAxis,
            AipsError);
  _recipArea = 1.0/_area();
  DebugAssert(ok(), AipsError);
}

double DiskShape::majorAxisInRad() const {
  DebugAssert(ok(), AipsError);
  return _majorAxis;
}

double DiskShape::minorAxisInRad() const {
  DebugAssert(ok(), AipsError);
  return _minorAxis;
}

double DiskShape::positionAngleInRad() const {
  DebugAssert(ok(), AipsError);
  return _pa;
}

double DiskShape::sample(const MDirection& direction, 
             const MVAngle& pixelLatSize,
             const MVAngle& pixelLongSize) const {
  DebugAssert(ok(), AipsError);
  const MDirection& compDir(refDirection());
  const MDirection::Ref& compDirFrame(compDir.getRef());
  const MDirection::MVType* compDirValue = &(compDir.getValue());
  bool deleteValue = false;
  // Convert direction to the same frame as the reference direction
  if (ComponentShape::differentRefs(direction.getRef(), compDirFrame)) {
    compDirValue = new MDirection::MVType
      (MDirection::Convert(compDir, direction.getRef())().getValue());
    deleteValue = true;
  }
  double retVal = _calcSample(*compDirValue, direction.getValue(),
                 _majorAxis/2.0, _minorAxis/2.0, 
                 _recipArea*pixelLatSize.radian()*
                 pixelLongSize.radian());
  if (deleteValue) delete compDirValue;
  return retVal;
}

void DiskShape::sample(Vector<double>& scale, 
               const Vector<MVDirection>& directions, 
               const MDirection::Ref& refFrame,
               const MVAngle& pixelLatSize,
               const MVAngle& pixelLongSize) const {
  DebugAssert(ok(), AipsError);
  const unsigned int nSamples = directions.nelements();
  DebugAssert(scale.nelements() == nSamples, AipsError);

  const MDirection& compDir(refDirection());
  const MDirection::Ref& compDirFrame(compDir.getRef());
  const MDirection::MVType* compDirValue = &(compDir.getValue());
  bool deleteValue = false;
  // Convert direction to the same frame as the reference direction
  if (refFrame != compDirFrame) {
    compDirValue = new MDirection::MVType
      (MDirection::Convert(compDir, refFrame)().getValue());
    deleteValue = true;
  }
  const double majRad = _majorAxis/2.0; 
  const double minRad = _minorAxis/2.0; 
  const double pixValue = _recipArea * 
    pixelLatSize.radian() * pixelLongSize.radian();
  for (unsigned int i = 0; i < nSamples; i++) {
    scale(i) = _calcSample(*compDirValue, directions(i), 
              majRad, minRad, pixValue);
  }
  if (deleteValue) delete compDirValue;
}

DComplex DiskShape::visibility(const Vector<double>& uvw,
                   const double& frequency) const {
  DebugAssert(uvw.nelements() == 3, AipsError);
  DebugAssert(frequency > 0, AipsError);
  DebugAssert(ok(), AipsError);
  double u = uvw(0);
  double v = uvw(1);
  if (near(u + v, 0.0)) return DComplex(1.0, 0.0);
  if (!nearAbs(_pa, 0.0)) {
    _rotateVis(u, v, cos(_pa), sin(_pa));
  }
  return DComplex(_calcVis(u, v, M_PI * frequency/C::c), 0.0);
}

void DiskShape::visibility(Matrix<DComplex>& scale,
               const Matrix<double>& uvw,
               const Vector<double>& frequency) const {

  scale.resize(uvw.ncolumn(), frequency.nelements());

  VectorIterator<DComplex> iter(scale, 0);
  for ( unsigned int k =0 ; k < frequency.nelements() ; ++k){
    visibility(iter.vector(), uvw, frequency(k));
    iter.next(); 
  }
}

void DiskShape::visibility(Vector<DComplex>& scale,
               const Matrix<double>& uvw,
               const double& frequency) const {
  DebugAssert(ok(), AipsError);
  const unsigned int nSamples = scale.nelements();
  DebugAssert(uvw.ncolumn() == nSamples, AipsError);
  DebugAssert(uvw.nrow() == 3, AipsError);
  DebugAssert(frequency > 0, AipsError);
  
  bool doRotation = false;
  double cpa = 1.0, spa = 0.0;
  if (!nearAbs(_pa, 0.0)) {
    doRotation = true;
    cpa = cos(_pa);
    spa = sin(_pa);
  }

  const double factor = M_PI * frequency/C::c;
  double u, v;
  for (unsigned int i = 0; i < nSamples; i++) {
    u = uvw(0, i);
    v = uvw(1, i);
    // DComplex& thisVis = scale(i);
    ///    thisVis.imag() = 0.0;
    if (near(u + v, 0.0)) {
      ///      thisVis.real() = 1.0; // avoids dividing by zero in _calcVis(...)
      scale[i] = DComplex(1.0, 0.0); // avoids dividing by zero
      // in _calcVis(...)
    } else {
      if (doRotation) _rotateVis(u, v, cpa, spa);
      ///      thisVis.real() = _calcVis(u, v, factor);
      scale[i] = DComplex(_calcVis(u, v, factor), 0.0);
    }
  }
}

ComponentShape* DiskShape::clone() const {
  DebugAssert(ok(), AipsError);
  ComponentShape* tmpPtr = new DiskShape(*this);
  AlwaysAssert(tmpPtr != 0, AipsError);
  return tmpPtr;
}

bool DiskShape::ok() const {
  // The LogIO class is only constructed if an error is detected for
  // performance reasons. Both function static and file static variables
  // where considered and rejected for this purpose.
  if (!TwoSidedShape::ok()) return false; 
  if (_majorAxis <= 0) {
    LogIO logErr(LogOrigin("DiskCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The major axis width is zero or negative"
           << LogIO::POST;
    return false;
  }
  if (_minorAxis <= 0) {
    LogIO logErr(LogOrigin("DiskCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The minor axis width is zero or negative"
           << LogIO::POST;
    return false;
  }
  if (_minorAxis > _majorAxis) {
    LogIO logErr(LogOrigin("DiskCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The minor axis width is larger than "
       << "the major axis width"
           << LogIO::POST;
    return false;
  }
  if (!near(_recipArea, 1.0/_area(), 2*DBL_EPSILON)) {
    LogIO logErr(LogOrigin("DiskCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The disk shape does not have"
       << " unit area"
           << LogIO::POST;
    return false;
  }
  return true;
}

const ComponentShape* DiskShape::getPtr() const {
    return this;
}

double DiskShape::_calcVis(double u, double v, const double factor) const {
  u *= _minorAxis;
  v *= _majorAxis;
  const double r = hypot(u, v) * factor;
  return 2.0 * j1(r)/r;
}

void DiskShape::_rotateVis(double& u, double& v, 
              const double cpa, const double spa) {
  const double utemp = u;
  u = u * cpa - v * spa;
  v = utemp * spa + v * cpa;
}

double DiskShape::_area() const {
    return M_PI_4 * _majorAxis * _minorAxis; 
}

double DiskShape::_calcSample(const MDirection::MVType& compDirValue, 
                 const MDirection::MVType& dirVal, 
                 const double majRad, const double minRad, 
                 const double pixValue) const {
  const double separation = compDirValue.separation(dirVal);
  if (separation <= majRad) {
    const double pa = compDirValue.positionAngle(dirVal) - _pa;
    const double x = abs(separation*cos(pa));
    const double y = abs(separation*sin(pa));
    if ((x <= majRad) && 
    (y <= minRad) && 
    (y <= minRad * sqrt(1 - square(x/majRad)))) {
      return pixValue;
    }
  }
  return 0.0;
}

std::string DiskShape::sizeToString() const {
    return TwoSidedShape::sizeToString(
        Quantity(_majorAxis, "rad"),
        Quantity(_minorAxis, "rad"),
        Quantity(_pa, "rad"),
        false
    );
}

} 

