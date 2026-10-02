//# SpectralAspCleaner.cc: Fixed-component amplitude fitting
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

#include <synthesis/MeasurementEquations/SpectralAspCleaner.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <algorithm>
#include <cmath>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <memory>
#include <limits>
#include <map>
#include <tuple>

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

}

void SpectralAspCleaner::configure(const Matrix<Float>& psf,
                                   const Matrix<Float>& residual,
                                   const Matrix<Float>& mask,
                                   const CoordinateSystem& coordinates, Int channel, Int polarization) {
  if (psf.shape()!=residual.shape() || mask.shape()!=residual.shape())
    throw AipsError("spectralasp: PSF, residual and mask shapes differ");
  if (channel!=channel_ || polarization!=polarization_) {
    // Even when adjacent fine channels share one coarse seed bin, they are
    // separate fits. Reload the seeds instead of carrying fitted amplitudes
    // from the previous fine channel into the next one.
    amplitudes_.clear(); widths_.clear(); centers_.clear();
    channel_=channel; polarization_=polarization;
  }
  // A new plane or major cycle may have a different PSF or mask. Keep the
  // cache within this initialization only; subsequent takeOneStep calls reuse it.
  responseColumns_.clear(); fitPixels_.clear();
  gaussianTemplates_.clear(); componentTemplate_.clear();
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
  if (amplitudes_.empty()) {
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
    // Backward compatibility: tables without full-cube metadata select rows
    // by channel index, as before. Tables without plane columns use all rows.
    // FULL_IMAGE_SHAPE describes the source image [x,y,Stokes,channel]; it is
    // needed to check coverage even if some source channels have no components.
    Int seedChannel=channel_;
    Int seedChannelCount=-1;
    if (planeColumns && keywords.isDefined("FULL_IMAGE_SHAPE")) {
      if (keywords.dataType("FULL_IMAGE_SHAPE")!=TpArrayInt)
        throw AipsError("spectralasp: invalid FULL_IMAGE_SHAPE");
      const Vector<Int> fullShape(keywords.asArrayInt("FULL_IMAGE_SHAPE"));
      if (fullShape.size()!=4 || fullShape[3]<=0)
        throw AipsError("spectralasp: FULL_IMAGE_SHAPE must describe a four-axis image");
      seedChannelCount=fullShape[3];
      // Single-channel/MFS tables retain their index-based convention. For
      // cubes, choose the source bin containing this image plane's frequency.
      // configure() receives the sliced plane coordinates, so pixel zero is
      // the current fine channel, not channel_ in the original full cube.
      if (seedChannelCount>1) {
        if (coords->findCoordinate(Coordinate::SPECTRAL)<0 ||
            coordinates_.findCoordinate(Coordinate::SPECTRAL)<0)
          throw AipsError("spectralasp: cube component mapping requires spectral coordinates");
        auto source=coords->spectralCoordinate();
        auto target=coordinates_.spectralCoordinate();
        // Compare physical frequencies in the same frame and units. Converting
        // Hz/GHz is sufficient here; we deliberately reject a frame mismatch
        // (e.g. LSRK versus TOPO) rather than silently assign the wrong seed bin.
        if (source.frequencySystem(True)!=target.frequencySystem(True))
          throw AipsError("spectralasp: component and image spectral frames must match");
        Vector<String> hz(1); hz[0]="Hz";
        if (!source.setWorldAxisUnits(hz) || !target.setWorldAxisUnits(hz))
          throw AipsError("spectralasp: cannot convert spectral coordinates to Hz");
        Double frequency, sourcePixel;
        // Source pixel k denotes a bin center, with edges k-0.5 and k+0.5.
        // Choose the nearest center in source-pixel space, using half-open bins
        // [k-0.5,k+0.5). Reject uncovered target centers instead of clamping them
        // to the first/last bin. This also works for decreasing frequency axes.
        if (!target.toWorld(frequency,0.0) || !source.toPixel(sourcePixel,frequency) ||
            !std::isfinite(sourcePixel) || sourcePixel < -0.5 ||
            sourcePixel >= seedChannelCount-0.5)
          throw AipsError("spectralasp: image channel lies outside the component cube");
        // Example (radio velocity, same frame): fine centers 550,552,...,748
        // km/s and coarse centers 559,579,...,739 km/s have matching bin edges.
        // Fine channels 0..9 map to coarse 0, 10..19 to coarse 1, etc. The
        // coordinate mapping supplies this grouping without hard-coding ten.
        seedChannel=Int(std::floor(sourcePixel+0.5));
        LogIO os;
        os << "SpectralAsp seed mapping: image channel " << channel_
           << " -> component channel " << seedChannel << LogIO::POST;
      }
    }
    std::vector<double> amplitudes, seedWidths;
    std::vector<IPosition> centers;
    // Merge only exactly identical effective Gaussian widths and positions.
    // Width zero already means a one-pixel Gaussian in this table convention.
    // Keep zero-sum atoms: a subsequent fit may give them a nonzero amplitude.
    std::map<std::tuple<Int,Int,double>,size_t> seedIndex;
    size_t selectedRows=0;
    // Reuse the selected coarse rows as initial guesses, not as a shared fitted
    // model. Do not divide their amplitudes by the number of fine channels:
    // these are per-channel brightness seeds, not flux integrated over a bin.
    // Each fine plane optimizes its own amplitudes, with widths and positions
    // fixed. The source table stays read-only and its rows are not duplicated.
    for (rownr_t j=0; j<table.nrow(); ++j) {
      if (planeColumns) {
        if (!channels->isDefined(j) || !polarizations->isDefined(j) ||
            channels->asInt(j)<0 || polarizations->asInt(j)<0 ||
            (seedChannelCount>0 && channels->asInt(j)>=seedChannelCount))
          throw AipsError("spectralasp: invalid component plane index");
        if (channels->asInt(j)!=seedChannel || polarizations->asInt(j)!=polarization_) continue;
      }
      if (!amps.isDefined(j) || !widths.isDefined(j) || !xs.isDefined(j) || !ys.isDefined(j))
        throw AipsError("spectralasp: undefined component table value");
      const double amp=amps.asdouble(j), width=widths.asdouble(j);
      const Int x=xs.asInt(j), y=ys.asInt(j);
      if (!std::isfinite(amp) || !std::isfinite(width) || width<0 ||
          x<0 || y<0 || x>=model.nrow() || y>=model.ncolumn())
        throw AipsError("spectralasp: invalid amplitude, width or pixel position");
      ++selectedRows;
      const double effectiveWidth=width>0 ? width : 1.0;
      const auto entry=seedIndex.emplace(std::make_tuple(x,y,effectiveWidth),centers.size());
      if (entry.second) {
        amplitudes.push_back(amp);
        seedWidths.push_back(effectiveWidth);
        centers.emplace_back(2,x,y);
      } else {
        amplitudes[entry.first->second]+=amp;
      }
    }
    for (size_t j=0;j<centers.size();++j)
      if (!std::isfinite(amplitudes[j]))
        throw AipsError("spectralasp: nonfinite merged component amplitude");
    LogIO os;
    os << "SpectralAsp seed merge: " << Int(selectedRows) << " rows -> "
       << Int(centers.size()) << " distinct Gaussians" << LogIO::POST;
    amplitudes_=amplitudes;
    widths_=seedWidths;
    centers_=centers;
  }
  if (amplitudes_.empty()) return 0; // No components exported for this plane.
  for (const auto& center:centers_)
    if (center[0]>=model.nrow() || center[1]>=model.ncolumn())
      throw AipsError("spectralasp: component position outside current plane");
  return fitAmplitudes(model,maxIterations);
}

// Fixed-scale MS-CLEAN exports are Gaussian seeds under the existing table
// convention. With their widths and positions fixed, the model is linear in
// amplitudes: min_a ||B a - d||^2, B[:,j] = mask * (PSF * Gaussian_j).
// Cache B once. Storing only mask pixels bounds memory and avoids doing FFTs or
// Gaussian generation during each linear iteration. Do not form B^T B: CGLS
// avoids that dense matrix and tolerates duplicate/dependent component columns.
Int SpectralAspCleaner::fitAmplitudes(Matrix<Float>& model, Int maxIterations) {
  const size_t n=centers_.size();
  if (responseColumns_.empty()) {
    for (size_t i=0;i<mask_.nelements();++i)
      if (mask_.data()[i]>0) fitPixels_.push_back(i);
    const Int nx=model.nrow(), ny=model.ncolumn();
    const IPosition origin(2,nx/2,ny/2);
    std::map<double,std::vector<size_t>> byWidth;
    for (size_t j=0;j<n;++j) byWidth[widths_[j]].push_back(j);
    responseColumns_.resize(n);
    componentTemplate_.resize(n);
    Matrix<Float> k(model.shape()), periodicPsf;
    size_t correctedComponents=0;
    for (const auto& group:byWidth) {
      const double sigma=group.first;
      const double norm=1/(std::sqrt(2*std::acos(-1.))*sigma);
      // Generate the Gaussian once per width, without width derivatives.
      // Store nonzero Float samples at every possible relative pixel offset.
      // Using -(N-1)..N-1 (rather than only a centered N-pixel image) preserves
      // broad Gaussian tails even for components near the image boundary.
      // No numerical support threshold is imposed: only exact Float zeros go.
      const size_t templateIndex=gaussianTemplates_.size();
      gaussianTemplates_.emplace_back();
      auto& pixels=gaussianTemplates_.back();
      k=0;
      for (Int y=1-ny;y<ny;++y) for (Int x=1-nx;x<nx;++x) {
        const double dx=x/sigma, dy=y/sigma;
        const Float value=norm*std::exp(-0.5*(dx*dx+dy*dy));
        if (!std::isfinite(value)) throw AipsError("spectralasp: nonfinite Gaussian template");
        if (value==0) continue;
        pixels.push_back({x,y,value});
        const Int tx=x+origin[0], ty=y+origin[1];
        if (tx>=0 && tx<nx && ty>=0 && ty<ny) k(tx,ty)=value;
      }
      // Exactly ONE Gaussian-PSF convolution per width, not per component.
      // Integer translations of this template supply all component responses.
      const auto response=convolve(k,psfFT_);
      std::vector<IPosition> support;
      for (Int y=0;y<ny;++y) for (Int x=0;x<nx;++x) {
        if (!std::isfinite(k(x,y))) throw AipsError("spectralasp: nonfinite Gaussian template");
        if (k(x,y)!=0) support.emplace_back(2,x,y);
      }
      for (const auto j:group.second) {
        componentTemplate_[j]=templateIndex;
        const Int cx=centers_[j][0], cy=centers_[j][1];
        auto& column=responseColumns_[j];
        column.resize(fitPixels_.size());
        for (size_t i=0;i<fitPixels_.size();++i) {
          const Int x=fitPixels_[i]%nx, y=fitPixels_[i]/nx;
          column[i]=response((x-cx+origin[0]+nx)%nx,(y-cy+origin[1]+ny)%ny);
        }
        // FFT translations wrap the template at the image boundary, whereas
        // the model clips each positioned Gaussian at that boundary. Subtract
        // PSF responses of the wrapped excess pixels to retain EXACTLY the
        // same finite-image Gaussian basis (up to float/FFT rounding).
        // Interior atoms have no excess. Only nonzero Float support is checked;
        // there is no arbitrary tail cutoff or width rounding here.
        std::vector<double> correction;
        for (const auto& pixel:support) {
          const Int x=(pixel[0]+cx-origin[0]+nx)%nx;
          const Int y=(pixel[1]+cy-origin[1]+ny)%ny;
          if (x-cx==pixel[0]-origin[0] && y-cy==pixel[1]-origin[1]) continue;
          const double dx=(x-cx)/sigma, dy=(y-cy)/sigma;
          const Float actual=norm*std::exp(-0.5*(dx*dx+dy*dy));
          const double excess=double(k(pixel[0],pixel[1]))-actual;
          if (excess==0) continue;
          if (correction.empty()) {
            correction.resize(fitPixels_.size(),0.0);
            ++correctedComponents;
          }
          if (periodicPsf.nelements()==0) {
            periodicPsf.resize(model.shape());
            FFTServer<Float,Complex> fft(model.shape());
            auto transfer=psfFT_.copy();
            fft.fft0(periodicPsf,transfer,false);
          }
          // This direct boundary correction uses no additional Gaussian FFTs.
          // Very broad, heavily clipped atoms can make it expensive; the usual
          // compact MS-CLEAN components well inside the image avoid this path.
          for (size_t i=0;i<fitPixels_.size();++i) {
            const Int ox=fitPixels_[i]%nx, oy=fitPixels_[i]/nx;
            correction[i]+=excess*periodicPsf((ox-x+nx)%nx,(oy-y+ny)%ny);
          }
        }
        for (size_t i=0;i<correction.size();++i) column[i]-=correction[i];
      }
    }
    LogIO os;
    os << "SpectralAsp amplitude cache: " << Int(n) << " components, "
       << Int(fitPixels_.size()) << " mask pixels, "
       << Double(n)*fitPixels_.size()*sizeof(Float)/(1024.*1024.) << " MiB; "
       << Int(byWidth.size()) << " width convolutions, " << Int(correctedComponents)
       << " boundary corrections"
       << LogIO::POST;
  }
  // Fit the TOTAL model. Existing model signal
  // is restored to the residual, and the fitted model replaces it at the end.
  const Matrix<Float> data(residual_+convolve(model,psfFT_));
  const size_t m=fitPixels_.size();
  auto multiply=[&](const std::vector<double>& a) {
    std::vector<double> result(m,0.0);
    for (size_t j=0;j<n;++j) {
      const auto& column=responseColumns_[j];
      for (size_t i=0;i<m;++i) result[i]+=a[j]*column[i];
    }
    return result;
  };
  auto transposeMultiply=[&](const std::vector<double>& r) {
    std::vector<double> result(n,0.0);
    for (size_t j=0;j<n;++j) {
      const auto& column=responseColumns_[j];
      for (size_t i=0;i<m;++i) result[j]+=r[i]*column[i];
    }
    return result;
  };
  auto norm2=[](const std::vector<double>& v) {
    double sum=0; for (const auto value:v) sum+=value*value; return sum;
  };
  std::vector<double> amplitudes(amplitudes_);
  auto predicted=multiply(amplitudes);
  std::vector<double> residual(m);
  for (size_t i=0;i<m;++i) residual[i]=data.data()[fitPixels_[i]]-predicted[i];
  auto gradient=transposeMultiply(residual);
  auto direction=gradient;
  double gamma=norm2(gradient);
  const double target=std::max(1.e-24,1.e-12*gamma); // squared gradient tolerance
  Int iterations=0;
  String reason="gradient tolerance";
  while (gamma>target && iterations<maxIterations) {
    const auto response=multiply(direction);
    const double denominator=norm2(response);
    if (!std::isfinite(gamma) || !std::isfinite(denominator))
      throw AipsError("spectralasp: nonfinite linear least-squares iteration");
    if (denominator<=std::numeric_limits<double>::min()) {
      reason="zero search response"; break;
    }
    const double alpha=gamma/denominator;
    for (size_t j=0;j<n;++j) amplitudes[j]+=alpha*direction[j];
    for (size_t i=0;i<m;++i) residual[i]-=alpha*response[i];
    auto nextGradient=transposeMultiply(residual);
    const double nextGamma=norm2(nextGradient);
    const double beta=nextGamma/gamma;
    for (size_t j=0;j<n;++j) direction[j]=nextGradient[j]+beta*direction[j];
    gamma=nextGamma;
    ++iterations;
  }
  if (iterations==maxIterations && gamma>target) reason="iteration limit";
  // Only amplitudes change. Retain every width and position exactly.
  Matrix<Float> fitted(model.shape());
  fitted=0;
  const Int nx=model.nrow(), ny=model.ncolumn();
  for (size_t j=0;j<n;++j) {
    const Float amplitude=amplitudes[j];
    if (!std::isfinite(amplitude))
      throw AipsError("spectralasp: nonfinite fitted amplitude");
    if (amplitude==0) continue;
    // Stamp the shared, unconvolved template into the model. There are no
    // exponentials, width derivatives or full-plane temporary arrays here.
    // Clip offsets at the image boundary; never wrap the physical Gaussian.
    const Int cx=centers_[j][0], cy=centers_[j][1];
    for (const auto& pixel:gaussianTemplates_[componentTemplate_[j]]) {
      const Int x=cx+pixel.dx, y=cy+pixel.dy;
      if (x>=0 && x<nx && y>=0 && y<ny)
        fitted.data()[size_t(y)*nx+x]+=amplitude*pixel.value;
    }
  }
  Matrix<Float> updatedResidual(data-convolve(fitted,psfFT_));
  for (size_t i=0;i<fitted.nelements();++i)
    if (!std::isfinite(fitted.data()[i]) || !std::isfinite(updatedResidual.data()[i]))
      throw AipsError("spectralasp: nonfinite linear fitted image");
  model=fitted;
  residual_=updatedResidual;
  amplitudes_=amplitudes;
  LogIO os;
  os << "SpectralAsp amplitude fit: " << Int(n) << " fixed-position, fixed-width components, "
     << iterations << " CGLS iterations, stop=" << reason << LogIO::POST;
  return std::max(1,iterations);
}

Float SpectralAspCleaner::getterPeakResidual() const {
  Float peak=0;
  for (size_t i=0; i<residual_.nelements(); ++i)
    if (mask_.data()[i]>0) peak=std::max(peak,std::abs(residual_.data()[i]));
  return peak;
}
}
