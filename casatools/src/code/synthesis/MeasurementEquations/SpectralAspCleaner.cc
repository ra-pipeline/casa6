//# AspMatrixCleaner.h: Minor Cycle for Asp deconvolution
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
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id: AspMatrixCleaner.h Genie H. 2020-04-06 <mhsieh@nrao.edu $

#include <synthesis/MeasurementEquations/SpectralAspCleaner.h>
#include <synthesis/MeasurementEquations/lbfgs/optimization.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <algorithm>
#include <cmath>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <memory>
#include <limits>

using namespace casacore;
namespace casa {
namespace {
Matrix<Float> convolve(const Matrix<Float>& pixels, const Matrix<Complex>& psf) {
  FFTServer<Float,Complex> fft(pixels.shape());
  Matrix<Complex> ft;
  fft.fft0(ft, pixels);
  ft *= psf;
  Matrix<Float> result(pixels.shape());
  fft.fft0(result, ft, false);
  return result;
}

// Same Gaussian convention as AspMatrixCleaner::makeScaleImage (1-D prefactor).
// Optimize log(sigma) so every trial width is positive. No moving truncation box.
void kernel(Matrix<Float>& k, Matrix<Float>& derivative,
            const IPosition& center, double logSigma) {
  const double sigma = std::exp(logSigma);
  if (!std::isfinite(sigma) || sigma <= 0)
    throw AipsError("spectralasp: invalid trial Gaussian width");
  const double norm = 1/(std::sqrt(2*std::acos(-1.))*sigma);
  for (Int y=0; y<k.ncolumn(); ++y) for (Int x=0; x<k.nrow(); ++x) {
    const double dx=(x-center[0])/sigma, dy=(y-center[1])/sigma;
    const double r2=dx*dx+dy*dy;
    const double v=norm*std::exp(-0.5*r2);
    k(x,y)=v;
    derivative(x,y)=v*(r2-1); // dK/dlog(sigma)
  }
}
struct Objective {
  Matrix<Float> data, mask;
  Matrix<Complex> psf;
  std::vector<IPosition> centers;
  Matrix<Float> model(const alglib::real_1d_array& p) const {
    Matrix<Float> result(data.shape()), k(data.shape()), dk(data.shape());
    result=0;
    for (size_t j=0; j<centers.size(); ++j) {
      kernel(k,dk,centers[j],p[2*j+1]);
      result += Float(p[2*j])*k;
    }
    return result;
  }
};
void objective(const alglib::real_1d_array& p, double& value,
               alglib::real_1d_array& gradient, void* context) {
  auto& obj=*static_cast<Objective*>(context);
  Matrix<Float> residual(obj.data-convolve(obj.model(p),obj.psf));
  value=0;
  for (size_t i=0; i<residual.nelements(); ++i) {
    const double r=residual.data()[i];
    if (obj.mask.data()[i]>0) value+=r*r;
    else residual.data()[i]=0;
  }
  Matrix<Float> k(obj.data.shape()), dk(obj.data.shape());
  for (size_t j=0; j<obj.centers.size(); ++j) {
    kernel(k,dk,obj.centers[j],p[2*j+1]);
    const auto beam=convolve(k,obj.psf), dbeam=convolve(dk,obj.psf);
    double da=0, ds=0;
    for (size_t i=0; i<residual.nelements(); ++i) {
      da-=2*double(residual.data()[i])*beam.data()[i];
      ds-=2*double(residual.data()[i])*p[2*j]*dbeam.data()[i];
    }
    gradient[2*j]=da;
    gradient[2*j+1]=ds;
  }
}
}

void SpectralAspCleaner::configure(const Matrix<Float>& psf,
                                   const Matrix<Float>& residual,
                                   const Matrix<Float>& mask,
                                   const CoordinateSystem& coordinates, Int channel, Int polarization) {
  if (psf.shape()!=residual.shape() || mask.shape()!=residual.shape())
    throw AipsError("spectralasp: PSF, residual and mask shapes differ");
  if (channel!=channel_ || polarization!=polarization_) {
    parameters_.clear(); centers_.clear();
    channel_=channel; polarization_=polarization;
  }
  coordinates_=coordinates;
  residual_=residual.copy();
  mask_=mask.copy();
  // Move the image reference pixel to Fourier origin, including odd dimensions.
  Matrix<Float> shifted(psf.shape());
  for (Int y=0; y<psf.ncolumn(); ++y) for (Int x=0; x<psf.nrow(); ++x)
    shifted(x,y)=psf((x+psf.nrow()/2)%psf.nrow(),(y+psf.ncolumn()/2)%psf.ncolumn());
  FFTServer<Float,Complex> fft(psf.shape());
  psfFT_.resize();
  fft.fft0(psfFT_,shifted);
}

Int SpectralAspCleaner::MFaspclean(Matrix<Float>& model, Int maxIterations) {
  if (maxIterations<=0) return 0;
  if (model.shape()!=residual_.shape()) throw AipsError("spectralasp: model shape mismatch");
  if (parameters_.empty()) {
    if (componentTable_.empty() || !Table::isReadable(componentTable_))
      throw AipsError("spectralasp: componenttable must name a readable CASA component table");
    Table table(componentTable_,Table::Old); // Read-only: never modify the seed table.
    const auto& keywords=table.keywordSet();
    if (!keywords.isDefined("FORMAT_VERSION") || keywords.dataType("FORMAT_VERSION")!=TpInt ||
        keywords.asInt("FORMAT_VERSION")!=1)
      throw AipsError("spectralasp: component table requires FORMAT_VERSION=1");
    if (!keywords.isDefined("PIXEL_ORIGIN") || keywords.dataType("PIXEL_ORIGIN")!=TpInt ||
        keywords.asInt("PIXEL_ORIGIN")!=0)
      throw AipsError("spectralasp: component table requires PIXEL_ORIGIN=0");
    if (!keywords.isDefined("AMPLITUDE_NORMALIZATION") ||
        keywords.dataType("AMPLITUDE_NORMALIZATION")!=TpString ||
        keywords.asString("AMPLITUDE_NORMALIZATION")!="ASP_GAUSSIAN_1D")
      throw AipsError("spectralasp: AMPLITUDE_NORMALIZATION must be ASP_GAUSSIAN_1D");
    if (!keywords.isDefined("IMAGE_SHAPE") || keywords.dataType("IMAGE_SHAPE")!=TpArrayInt)
      throw AipsError("spectralasp: component table requires IMAGE_SHAPE=[nx,ny]");
    const Vector<Int> shape(keywords.asArrayInt("IMAGE_SHAPE"));
    if (shape.size()!=2 || shape[0]!=model.nrow() || shape[1]!=model.ncolumn())
      throw AipsError("spectralasp: component table IMAGE_SHAPE does not match image");
    if (!keywords.isDefined("COORDINATE_SYSTEM") || keywords.dataType("COORDINATE_SYSTEM")!=TpRecord)
      throw AipsError("spectralasp: component table requires a COORDINATE_SYSTEM record");
    Record saved;
    saved.defineRecord("coordsys",keywords.asRecord("COORDINATE_SYSTEM"));
    std::unique_ptr<CoordinateSystem> coords(CoordinateSystem::restore(saved,"coordsys"));
    if (!coords || coords->findCoordinate(Coordinate::DIRECTION)<0 ||
        coordinates_.findCoordinate(Coordinate::DIRECTION)<0 ||
        !coords->directionCoordinate().near(coordinates_.directionCoordinate(),1.e-10))
      throw AipsError("spectralasp: component table direction coordinates do not match image");
    for (const auto name:{"AMPLITUDE","SIGMA_PIX","X_PIX","Y_PIX"}) {
      if (!table.tableDesc().isColumn(name) || !table.tableDesc().columnDesc(name).isScalar())
        throw AipsError(String("spectralasp: missing scalar column ")+name);
      const auto type=table.tableDesc().columnDesc(name).dataType();
      const bool position=String(name)=="X_PIX" || String(name)=="Y_PIX";
      if (position ? type!=TpInt : (type!=TpFloat && type!=TpDouble))
        throw AipsError(String("spectralasp: invalid column type for ")+name);
    }
    TableColumn amps(table,"AMPLITUDE"), widths(table,"SIGMA_PIX");
    TableColumn xs(table,"X_PIX"), ys(table,"Y_PIX");
    const bool planeColumns=table.tableDesc().isColumn("CHANNEL_INDEX");
    if (planeColumns!=table.tableDesc().isColumn("POLARIZATION_INDEX"))
      throw AipsError("spectralasp: both component plane-index columns are required");
    std::unique_ptr<TableColumn> channels,polarizations;
    if (planeColumns) {
      for (const auto name:{"CHANNEL_INDEX","POLARIZATION_INDEX"})
        if (!table.tableDesc().columnDesc(name).isScalar() || table.tableDesc().columnDesc(name).dataType()!=TpInt)
          throw AipsError("spectralasp: plane-index columns must be scalar int32");
      channels.reset(new TableColumn(table,"CHANNEL_INDEX"));
      polarizations.reset(new TableColumn(table,"POLARIZATION_INDEX"));
    }
    std::vector<double> pars;
    std::vector<IPosition> centers;
    for (rownr_t j=0; j<table.nrow(); ++j) {
      if (planeColumns) {
        if (!channels->isDefined(j) || !polarizations->isDefined(j) ||
            channels->asInt(j)<0 || polarizations->asInt(j)<0)
          throw AipsError("spectralasp: invalid component plane index");
        if (channels->asInt(j)!=channel_ || polarizations->asInt(j)!=polarization_) continue;
      }
      if (!amps.isDefined(j) || !widths.isDefined(j) || !xs.isDefined(j) || !ys.isDefined(j))
        throw AipsError("spectralasp: undefined component table value");
      const double amp=amps.asdouble(j), width=widths.asdouble(j);
      const Int x=xs.asInt(j), y=ys.asInt(j);
      if (!std::isfinite(amp) || !std::isfinite(width) || width<0 ||
          x<0 || y<0 || x>=model.nrow() || y>=model.ncolumn())
        throw AipsError("spectralasp: invalid amplitude, width or pixel position");
      pars.push_back(amp);
      pars.push_back(std::log(width>0 ? width : 1.0)); // Preserve zero-width seed convention.
      centers.emplace_back(2,x,y);
    }
    parameters_=pars;
    centers_=centers;
  }
  if (parameters_.empty()) return 0; // No components exported for this plane.
  for (const auto& center:centers_)
    if (center[0]>=model.nrow() || center[1]>=model.ncolumn())
      throw AipsError("spectralasp: component position outside current plane");
  // Fit the total model. Restore its predicted signal before fitting, then replace
  // it; repeated minor cycles must not add the same supplied components again.
  Objective obj{Matrix<Float>(residual_+convolve(model,psfFT_)),mask_,psfFT_,centers_};
  alglib::real_1d_array p, scale;
  p.setlength(parameters_.size()); scale.setlength(parameters_.size());
  for (size_t i=0; i<parameters_.size(); ++i) {
    p[i]=parameters_[i];
    scale[i]=i%2 ? 1.0 : std::max(1.0,std::abs(p[i]));
  }
  alglib::minlbfgsstate state;
  alglib::minlbfgsreport report;
  alglib::minlbfgscreate(std::min(size_t(5),parameters_.size()),p,state);
  alglib::minlbfgssetcond(state,1.e-6,1.e-8,1.e-6,maxIterations);
  alglib::minlbfgssetscale(state,scale);
  alglib::minlbfgssetprecscale(state);
  alglib::minlbfgssetstpmax(state,1.0);
  try {
    alglib::minlbfgsoptimize(state,objective,nullptr,&obj);
    alglib::minlbfgsresults(state,p,report);
  } catch (const alglib::ap_error& error) {
    throw AipsError(String("spectralasp optimizer: ")+String(error.msg));
  }
  if (report.terminationtype<0) throw AipsError("spectralasp: optimization failed");
  Matrix<Float> fitted=obj.model(p);
  Matrix<Float> residual(obj.data-convolve(fitted,psfFT_));
  for (size_t i=0; i<fitted.nelements(); ++i)
    if (!std::isfinite(fitted.data()[i]) || !std::isfinite(residual.data()[i]))
      throw AipsError("spectralasp: nonfinite fitted image");
  model=fitted;
  residual_=residual;
  for (size_t i=0; i<parameters_.size(); ++i) parameters_[i]=p[i];
  LogIO os;
  os << "SpectralAsp fit: " << Int(centers_.size()) << " fixed-position components, "
     << report.iterationscount << " optimizer iterations, termination="
     << report.terminationtype << LogIO::POST;
  // An already stationary fit still consumes one minor-cycle step for iterbot.
  return std::max(Int(1),Int(report.iterationscount));
}

Float SpectralAspCleaner::getterPeakResidual() const {
  Float peak=0;
  for (size_t i=0; i<residual_.nelements(); ++i)
    if (mask_.data()[i]>0) peak=std::max(peak,std::abs(residual_.data()[i]));
  return peak;
}
}
