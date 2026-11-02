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
#include <synthesis/MeasurementEquations/SpectralComponentTableMapper.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <algorithm>
#include <cmath>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <memory>
#include <limits>
#include <map>
#include <tuple>
#include <utility>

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
    fixedAmplitudes_.clear(); fixedWidths_.clear(); fixedCenters_.clear();
    channel_=channel; polarization_=polarization;
  }
  // A new plane or major cycle may have a different PSF or mask. Keep the
  // cache within this initialization only; subsequent takeOneStep calls reuse it.
  responseColumns_.clear(); fitPixels_.clear();
  gaussianTemplates_.clear(); componentTemplate_.clear();
  fixedComponentTemplate_.clear();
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
    auto mapping=SpectralComponentTableMapper::openAndMap(componentTable_,
        model.nrow(),model.ncolumn(),coordinates_,channel_,false,
        "spectralasp");
    const Table& table=mapping.table; // Read-only: never modify the seed table.
    const auto& keywords=table.keywordSet();
    if (!keywords.isDefined("AMPLITUDE_NORMALIZATION") ||
        keywords.dataType("AMPLITUDE_NORMALIZATION")!=TpString ||
        keywords.asString("AMPLITUDE_NORMALIZATION")!="ASP_GAUSSIAN_1D")
      throw AipsError("spectralasp: AMPLITUDE_NORMALIZATION must be ASP_GAUSSIAN_1D");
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
    const bool planeColumns=mapping.hasPlaneColumns;
    std::unique_ptr<TableColumn> channels,polarizations;
    if (planeColumns) {
      channels.reset(new TableColumn(table,"CHANNEL_INDEX"));
      polarizations.reset(new TableColumn(table,"POLARIZATION_INDEX"));
    }
    // Backward compatibility: tables without full-cube metadata select rows
    // by channel index, as before. Tables without plane columns use all rows.
    // FULL_IMAGE_SHAPE describes the source image [x,y,Stokes,channel]; it is
    // needed to check coverage even if some source channels have no components.
    const Int seedChannel=mapping.seedChannel;
    const Int seedChannelCount=mapping.seedChannelCount;
    if (seedChannelCount>1) {
      LogIO os;
      os << "SpectralAsp seed mapping: image channel " << channel_
         << " -> component channel " << seedChannel << LogIO::POST;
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
    if (maximumActive_<Int(amplitudes_.size())) {
      std::vector<size_t> order(amplitudes_.size());
      for (size_t j=0;j<order.size();++j) order[j]=j;
      std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b) {
        return std::abs(amplitudes_[a])>std::abs(amplitudes_[b]);
      });
      std::vector<double> activeAmplitudes,activeWidths;
      std::vector<IPosition> activeCenters;
      activeAmplitudes.reserve(maximumActive_);
      activeWidths.reserve(maximumActive_);
      activeCenters.reserve(maximumActive_);
      for (size_t rank=0;rank<order.size();++rank) {
        const size_t j=order[rank];
        if (Int(rank)<maximumActive_) {
          activeAmplitudes.push_back(amplitudes_[j]);
          activeWidths.push_back(widths_[j]);
          activeCenters.push_back(centers_[j]);
        } else {
          fixedAmplitudes_.push_back(amplitudes_[j]);
          fixedWidths_.push_back(widths_[j]);
          fixedCenters_.push_back(centers_[j]);
        }
      }
      amplitudes_=std::move(activeAmplitudes);
      widths_=std::move(activeWidths);
      centers_=std::move(activeCenters);
      LogIO selectionLog;
      selectionLog << "SpectralAsp active-set selection: "
          << Int(amplitudes_.size()) << " fitted Gaussians and "
          << Int(fixedAmplitudes_.size()) << " preserved fixed Gaussians"
          << LogIO::POST;
    }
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
    std::map<double,std::vector<size_t>> fixedByWidth;
    for (size_t j=0;j<fixedCenters_.size();++j)
      fixedByWidth[fixedWidths_[j]].push_back(j);
    responseColumns_.resize(n);
    componentTemplate_.resize(n);
    fixedComponentTemplate_.resize(fixedCenters_.size());
    Matrix<Float> k(model.shape()), periodicPsf;
    size_t correctedComponents=0;
    std::map<double,Bool> allWidths;
    for (const auto& group:byWidth) allWidths[group.first]=true;
    for (const auto& group:fixedByWidth) allWidths[group.first]=true;
    for (const auto& widthEntry:allWidths) {
      const double sigma=widthEntry.first;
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
      const auto fixedGroup=fixedByWidth.find(sigma);
      if (fixedGroup!=fixedByWidth.end()) for (const auto j:fixedGroup->second)
        fixedComponentTemplate_[j]=templateIndex;
      const auto activeGroup=byWidth.find(sigma);
      // Fixed-only widths are rendered into one fixed model and convolved once
      // below. Only fitted widths need individual Gaussian-PSF responses.
      if (activeGroup==byWidth.end()) continue;
      // Exactly ONE Gaussian-PSF convolution per active width, not per component.
      // Integer translations of this template supply all component responses.
      const auto response=convolve(k,psfFT_);
      std::vector<IPosition> support;
      for (Int y=0;y<ny;++y) for (Int x=0;x<nx;++x) {
        if (!std::isfinite(k(x,y))) throw AipsError("spectralasp: nonfinite Gaussian template");
        if (k(x,y)!=0) support.emplace_back(2,x,y);
      }
      for (const auto j:activeGroup->second) {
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
        struct ExcessPixel { Int x, y; double value; };
        std::vector<ExcessPixel> excessPixels;
        for (const auto& pixel:support) {
          const Int x=(pixel[0]+cx-origin[0]+nx)%nx;
          const Int y=(pixel[1]+cy-origin[1]+ny)%ny;
          if (x-cx==pixel[0]-origin[0] && y-cy==pixel[1]-origin[1]) continue;
          const double dx=(x-cx)/sigma, dy=(y-cy)/sigma;
          const Float actual=norm*std::exp(-0.5*(dx*dx+dy*dy));
          const double excess=double(k(pixel[0],pixel[1]))-actual;
          if (excess==0) continue;
          excessPixels.push_back({x,y,excess});
        }
        if (!excessPixels.empty()) {
          ++correctedComponents;
          // A few wrapped taps are cheapest as shifted PSFs. For broad atoms
          // near an edge, one sparse-image FFT avoids the former
          // O(excess_pixels * mask_pixels) correction.
          const size_t directLimit = model.nelements()<=256u*256u ? 20u : 10u;
          if (excessPixels.size()<=directLimit) {
            if (periodicPsf.nelements()==0) {
              periodicPsf.resize(model.shape());
              FFTServer<Float,Complex> fft(model.shape());
              auto transfer=psfFT_.copy();
              fft.fft0(periodicPsf,transfer,false);
            }
            for (size_t i=0;i<fitPixels_.size();++i) {
              const Int ox=fitPixels_[i]%nx, oy=fitPixels_[i]/nx;
              double correction=0.0;
              for (const auto& excess:excessPixels)
                correction+=excess.value*periodicPsf(
                    (ox-excess.x+nx)%nx,(oy-excess.y+ny)%ny);
              column[i]-=correction;
            }
          } else {
            Matrix<Float> wrappedExcess(model.shape(),0.0f);
            for (const auto& excess:excessPixels)
              wrappedExcess(excess.x,excess.y)+=Float(excess.value);
            const auto correction=convolve(wrappedExcess,psfFT_);
            for (size_t i=0;i<fitPixels_.size();++i)
              column[i]-=correction.data()[fitPixels_[i]];
          }
        }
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
  Bool modelIsZero=true;
  for (auto value=model.begin();value!=model.end();++value) {
    if (*value!=0.0f) { modelIsZero=false; break; }
  }
  const Matrix<Float> data=modelIsZero
      ? residual_.copy() : residual_+convolve(model,psfFT_);
  auto stamp=[&](Matrix<Float>& target,
                 const std::vector<double>& componentAmplitudes,
                 const std::vector<IPosition>& componentCenters,
                 const std::vector<size_t>& templates) {
    const Int nx=target.nrow(),ny=target.ncolumn();
    for (size_t j=0;j<componentCenters.size();++j) {
      const Float amplitude=componentAmplitudes[j];
      if (!std::isfinite(amplitude))
        throw AipsError("spectralasp: nonfinite component amplitude");
      if (amplitude==0) continue;
      const Int cx=componentCenters[j][0],cy=componentCenters[j][1];
      for (const auto& pixel:gaussianTemplates_[templates[j]]) {
        const Int x=cx+pixel.dx,y=cy+pixel.dy;
        if (x>=0 && x<nx && y>=0 && y<ny)
          target.data()[size_t(y)*nx+x]+=amplitude*pixel.value;
      }
    }
  };
  Matrix<Float> fixedModel(model.shape(),0.0f);
  stamp(fixedModel,fixedAmplitudes_,fixedCenters_,fixedComponentTemplate_);
  const Matrix<Float> fixedResponse=fixedAmplitudes_.empty()
      ? Matrix<Float>(model.shape(),0.0f) : convolve(fixedModel,psfFT_);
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
  for (size_t i=0;i<m;++i)
    residual[i]=data.data()[fitPixels_[i]]
        -fixedResponse.data()[fitPixels_[i]]-predicted[i];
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
  stamp(fitted,amplitudes,centers_,componentTemplate_);
  fitted+=fixedModel;
  Matrix<Float> updatedResidual(data-convolve(fitted,psfFT_));
  for (size_t i=0;i<fitted.nelements();++i)
    if (!std::isfinite(fitted.data()[i]) || !std::isfinite(updatedResidual.data()[i]))
      throw AipsError("spectralasp: nonfinite linear fitted image");
  model=fitted;
  residual_=updatedResidual;
  amplitudes_=amplitudes;
  LogIO os;
  os << "SpectralAsp amplitude fit: " << Int(n)
     << " active and " << Int(fixedAmplitudes_.size())
     << " preserved fixed-position, fixed-width components, "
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
