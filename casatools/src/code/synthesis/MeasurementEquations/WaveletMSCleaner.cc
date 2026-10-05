//# Copyright (C) 1997-2010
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
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id:  $

#include <synthesis/MeasurementEquations/WaveletMSCleaner.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Logging/LogIO.h>
#include <cmath>
#include <algorithm>

using namespace casacore;

namespace casa {
namespace {
// CASA's uncentered FFT inverse/flip leaves odd axes one pixel low.
void centerOddAxes(Matrix<Float>& image)
{
  const Int nx=image.nrow(),ny=image.ncolumn();
  if(nx%2==0 && ny%2==0) return;
  Matrix<Float> raw(image.copy());
  for(Int y=0;y<ny;++y) for(Int x=0;x<nx;++x)
    image(x,y)=raw((x+nx-nx%2)%nx,(y+ny-ny%2)%ny);
}
// Sample a Gaussian out to five sigma and normalize on the actual pixel grid.
// Symmetric clipping also avoids an unmatched endpoint on even-sized images.
void makeGaussian(Matrix<Float>& kernel, Float sigma)
{
  AlwaysAssert(std::isfinite(sigma) && sigma >= 0, AipsError);
  kernel = 0.0f;
  const Int cx = kernel.nrow()/2, cy = kernel.ncolumn()/2;
  const Double radius = 5.0 * sigma;
  const Int rx = static_cast<Int>(std::min(std::ceil(radius), Double((kernel.nrow()-1)/2)));
  const Int ry = static_cast<Int>(std::min(std::ceil(radius), Double((kernel.ncolumn()-1)/2)));
  Double volume = 0.0;
  for (Int y=-ry; y<=ry; ++y) {
    for (Int x=-rx; x<=rx; ++x) {
      const Double r2 = Double(x)*x + Double(y)*y;
      if (r2 <= radius*radius) {
        // The center is one for every width, including the zero-width limit.
        const Float value = r2==0 ? 1.0 : std::exp(-0.5*r2/(Double(sigma)*sigma));
        kernel(cx+x, cy+y) = value;
        volume += value;
      }
    }
  }
  for (auto& value : kernel) value = value / volume;
}
}

WaveletMSCleaner::WaveletMSCleaner() : MatrixCleaner()
{
  itsCleanType = CleanEnums::MULTISCALE;
}
WaveletMSCleaner::~WaveletMSCleaner() = default;

void WaveletMSCleaner::makeScaleDiff(Matrix<Float>& kernel,
                                    const Float& sigma1, const Float& sigma2)
{
  AlwaysAssert(std::isfinite(sigma1) && std::isfinite(sigma2)
               && sigma1 >= 0 && sigma2 >= sigma1, AipsError);
  makeGaussian(kernel, sigma2);
  if (sigma1 != sigma2) {
    Matrix<Float> narrow(kernel.shape());
    makeGaussian(narrow, sigma1);
    // Preserve LibRA's wide-minus-narrow sign. Never divide a DoG by its sum.
    kernel -= narrow;
    // Remove only floating-point roundoff in the zero-DC constraint.
    Double dc = 0.0;
    for (const auto value : kernel) dc += value;
    kernel(kernel.nrow()/2, kernel.ncolumn()/2) -= dc;
  }
}

void WaveletMSCleaner::recordComponent(Int scale, Float amplitude,
                                      const IPosition& position) const
{
  LogIO os;
  os << "WAVELET_COMPONENT family=" << waveletType
     << " iteration=" << itsIteration << " scale_index=" << scale
     << " scale=" << itsScaleSizes[scale]
     << " next_scale=" << itsScaleSizes[std::min(scale+1,itsNscales-1)]
     << " amplitude=" << amplitude << " x=" << position[0]
     << " y=" << position[1] << LogIO::POST;
}

void WaveletMSCleaner::recordCleanComponent(Float amplitude, Float scale,
    const IPosition& position, const Matrix<Float>& kernel, const IPosition& lower,
    const IPosition& upper, const IPosition& kernelLower)
{
  if (!recordComponents_ || amplitude==0) return;
  Int index=0;
  while (index<itsNscales && itsScaleSizes[index]!=scale) ++index;
  AlwaysAssert(index<itsNscales, AipsError);
  CleanComponent component{amplitude,scale,0.0,0.0,position};
  double volume=0.0;
  if (periodicComponents()) {
    for (const auto value:kernel) volume+=value;
  } else {
    for (Int y=lower[1];y<=upper[1];++y)
      for (Int x=lower[0];x<=upper[0];++x)
        volume+=kernel(x-lower[0]+kernelLower[0],y-lower[1]+kernelLower[1]);
  }
  component.flux=amplitude*volume;
  component.family=waveletType;
  component.nextScale=itsScaleSizes[std::min(index+1,itsNscales-1)];
  component.lowPass=index==itsNscales-1;
  component.lower=lower;
  component.upper=upper;
  components_.push_back(component);
}

void WaveletMSCleaner::setWaveletType(const String& type)
{
  if (type!="dog" && type!="dob" && type!="meyer")
    throw AipsError("wavelettype must be dog, dob, or meyer");
  waveletType=type;
  itsScalesValid=false;
}

void WaveletMSCleaner::makeWavelet(Matrix<Float>& kernel, Float scale, Float next)
{
  makeKernel(kernel, waveletType, scale, next);
}

void WaveletMSCleaner::makeKernel(Matrix<Float>& kernel, const String& waveletType,
                                  Float scale, Float next)
{
  if (waveletType!="dog" && waveletType!="dob" && waveletType!="meyer")
    throw AipsError("Unknown wavelet kernel family");
  if (waveletType=="dog") {
    makeScaleDiff(kernel, scale, next);
    return;
  }
  AlwaysAssert(std::isfinite(scale) && std::isfinite(next) && scale>=0 && next>=scale, AipsError);
  // Mueller & Lobanov (2023), Eq. 13--15: the inverse transform of a
  // unit disk of radius 1/s is J1(2*pi*r/s)/(s*r), with limit pi/s^2.
  // Sampling the disk directly avoids truncating Bessel tails and retains
  // exact disjoint Fourier support for adjacent positive DoB bands.
  // Meyer: cosine low-pass H_s(f), transition f*s in [1/3,2/3].
  // -sqrt(H_s^2-H_next^2) gives centered radial Meyer bands for dyadic
  // scales and a squared-partition generalization for arbitrary boundaries.
  const Double pi=std::acos(-1.0);
  auto lowpass = [&](Double f, Double s) -> Double {
    if (waveletType=="dob") return f*s<=1 ? 1 : 0;
    const Double t=3*f*s-1;
    if(t<=0) return 1;
    if(t>=1) return 0;
    const Double nu=t*t*t*t*(35+t*(-84+t*(70-20*t)));
    return std::cos(pi*0.5*nu);
  };
  const Int nx=kernel.nrow(), ny=kernel.ncolumn();
  Matrix<Float> delta(kernel.shape());delta=0;delta(nx/2,ny/2)=1;
  FFTServer<Float,Complex> fft(kernel.shape());
  Matrix<Complex> spectrum;
  fft.fft0(spectrum,delta); // Retain exactly the phase of a centered atom.
  Double energy=0;
  for(Int y=0;y<Int(spectrum.ncolumn());++y) {
    const Double fy=Double(y<=ny/2 ? y : y-ny)/ny;
    for(Int x=0;x<Int(spectrum.nrow());++x) {
      const Double f=std::hypot(Double(x)/nx,fy);
      const Double hi=lowpass(f,scale), lo=lowpass(f,next);
      const Double value=scale==next ? hi :
          (waveletType=="dob" ? lo-hi : -std::sqrt(std::max(0.0,hi*hi-lo*lo)));
      spectrum(x,y)*=value;
      energy+=value*value;
    }
  }
  if (!(energy>0)) throw AipsError("wavelet scale band has no Fourier samples; change scales or image size");
  fft.fft0(kernel,spectrum,false);
}

Bool WaveletMSCleaner::setscales(const Vector<Float>& scales)
{
  AlwaysAssert(!itsDirty.null(), AipsError);
  defineScales(scales);
  // Use the same PSF normalization and cross terms for both setup routes.
  makePsfScales();
  makeDirtyScales();
  if (!itsMask.null()) makeScaleMasks();
  return true;
}

void WaveletMSCleaner::makePsfScales()
{
  if (itsNscales < 1) throw AipsError("Scales have to be set");
  if (itsXfr.null()) throw AipsError("Psf is not defined");
  destroyScales();
  itsScales.resize(itsNscales, true);
  itsScaleXfrs.resize(itsNscales, true);
  itsPsfConvScales.resize((itsNscales+1)*(itsNscales+1), true);
  FFTServer<Float,Complex> fft(psfShape_p);
  for (Int scale=0; scale<itsNscales; ++scale) {
    itsScales[scale] = Matrix<Float>(psfShape_p);
    const Int next = std::min(scale+1, itsNscales-1);
    makeWavelet(itsScales[scale], itsScaleSizes[scale], itsScaleSizes[next]);
    itsScaleXfrs[scale].resize();
    fft.fft0(itsScaleXfrs[scale], itsScales[scale]);
  }
  // fft0 retains the image-center phase. Remove one copy when composing
  // centered kernels, including on odd-sized axes.
  Matrix<Float> delta(psfShape_p); delta=0;
  delta(psfShape_p[0]/2,psfShape_p[1]/2)=1;
  Matrix<Complex> centerPhase;
  fft.fft0(centerPhase, delta);
  selectionNorms.resize(itsNscales);
  analysisXfrs.resize(itsNscales);
  for (Int scale=0; scale<itsNscales; ++scale) {
    // Eq. 19, Mueller & Lobanov (2023): ||B*Phi||_2 ||Phi||_2.
    Matrix<Complex> work((*itsXfr)*itsScaleXfrs[scale]);
    Matrix<Float> dirtyKernel(psfShape_p);
    fft.fft0(dirtyKernel, work, false);
    fft.flip(dirtyKernel, false, false);
    Double cleanEnergy=0, dirtyEnergy=0;
    for (const auto v : itsScales[scale]) cleanEnergy += Double(v)*v;
    for (const auto v : dirtyKernel) dirtyEnergy += Double(v)*v;
    selectionNorms[scale] = std::sqrt(cleanEnergy*dirtyEnergy);
    // Use the adjoint for correlation; identical to convolution for the
    // symmetric dirty beam assumed in the paper, also valid for asymmetric PSFs.
    analysisXfrs[scale].resize();
    analysisXfrs[scale] = conj((*itsXfr)*itsScaleXfrs[scale]/centerPhase/centerPhase)*centerPhase;
  }
  for (Int scale=0; scale<itsNscales; ++scale) {
    // Self-response for coefficient fitting: (B*Phi)^T * (B*Phi).
    Matrix<Complex> work((*itsXfr)*analysisXfrs[scale]*itsScaleXfrs[scale]);
    itsPsfConvScales[scale] = Matrix<Float>(psfShape_p);
    fft.fft0(itsPsfConvScales[scale], work, false);
    fft.flip(itsPsfConvScales[scale], false, false);
    for (Int other=scale; other<itsNscales; ++other) {
      // Cross responses used to update all filtered residuals after subtraction.
      work = (*itsXfr)*analysisXfrs[scale]*itsScaleXfrs[other];
      itsPsfConvScales[index(scale,other)] = Matrix<Float>(psfShape_p);
      fft.fft0(itsPsfConvScales[index(scale,other)], work, false);
      if (periodicComponents()) {
        // Three centered FFT factors put the peak one pixel low on odd axes.
        centerOddAxes(itsPsfConvScales[index(scale,other)]);
      }
    }
  }
  itsScalesValid = true;
}

void WaveletMSCleaner::makeDirtyScales()
{
  if (!itsScalesValid || itsNscales<1 || itsDirty.null()) return;
  AlwaysAssert(itsDirty->shape()==psfShape_p, AipsError);
  FFTServer<Float,Complex> fft(psfShape_p);
  Matrix<Complex> dirtyFT;
  fft.fft0(dirtyFT, *itsDirty);
  itsDirtyConvScales.resize(itsNscales, true);
  for (Int scale=0; scale<itsNscales; ++scale) {
    Matrix<Complex> work(dirtyFT*analysisXfrs[scale]);
    itsDirtyConvScales[scale]=Matrix<Float>(psfShape_p);
    fft.fft0(itsDirtyConvScales[scale], work, false);
    fft.flip(itsDirtyConvScales[scale], false, false);
    if (periodicComponents()) centerOddAxes(itsDirtyConvScales[scale]);
  }
}

Float WaveletMSCleaner::selectionScore(Int scale, Float peak, Float,
                                       Float, Float) const
{
  if (!(selectionNorms[scale]>0)) return 0;
  const Float multiplier = itsScaleWeights.nelements()==0 ? 1 : itsScaleWeights[scale];
  return multiplier * std::abs(peak) / selectionNorms[scale];
}

Float WaveletMSCleaner::componentAmplitude(Int, Float, Float pixel,
                                           Float response, Float) const
{
  return response>0 ? pixel/response : 0;
}

Bool WaveletMSCleaner::makeScaleMasks()
{
  AlwaysAssert(itsScalesValid, AipsError);
  destroyMasks();
  if (itsMask.null() || noClean_p) return false;
  AlwaysAssert(itsMask->shape() == psfShape_p, AipsError);
  FFTServer<Float,Complex> fft(psfShape_p);
  Matrix<Complex> maskFT;
  fft.fft0(maskFT, *itsMask);
  itsScaleMasks.resize(itsNscales, true);
  const Int nx = psfShape_p[0], ny = psfShape_p[1];
  const Int cx = nx/2, cy = ny/2;
  for (Int scale=0; scale<itsNscales; ++scale) {
    // Mask coverage must use nonnegative weights, not a zero-mean wavelet.
    Matrix<Float> support(abs(itsScales[scale]));
    const Float volume = sum(support);
    AlwaysAssert(volume > 0, AipsError);
    support /= volume;
    Int rx=0, ry=0;
    for (Int y=0; y<ny; ++y) {
      for (Int x=0; x<nx; ++x) {
        if (support(x,y) > 0) {
          rx = std::max(rx, std::abs(x-cx));
          ry = std::max(ry, std::abs(y-cy));
        }
      }
    }
    Matrix<Complex> supportFT;
    fft.fft0(supportFT, support);
    Matrix<Complex> work(maskFT*supportFT);
    itsScaleMasks[scale] = Matrix<Float>(psfShape_p);
    fft.fft0(itsScaleMasks[scale], work, false);
    fft.flip(itsScaleMasks[scale], false, false);
    if (periodicComponents()) centerOddAxes(itsScaleMasks[scale]);
    for (Int y=0; y<ny; ++y) {
      for (Int x=0; x<nx; ++x) {
        Float& coverage = itsScaleMasks[scale](x,y);
        // Exclude circular FFT wraparound and centers outside the user's mask.
        if ((!periodicComponents() && (x<rx || x>=nx-rx || y<ry || y>=ny-ry)) || (*itsMask)(x,y)<=0) {
          coverage = 0;
        } else if (itsMaskThreshold > 0) {
          coverage = ((*itsMask)(x,y)>itsMaskThreshold
                      && coverage>itsMaskThreshold) ? 1.0f : 0.0f;
        } else {
          coverage = std::max(0.0f, coverage);
        }
      }
    }
  }
  return true;
}
} // namespace casa
