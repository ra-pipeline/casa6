//# StdAspObjFunc.cc: casacore-free objective function for Asp CLEAN
//# Copyright (C) 2026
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
//# Correspondence concerning CASA should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#
//# Faithful port of casacore objfunc_alglib() on the STL primitives (StdFFT).

#include <synthesis/ImagerObjects/stdcleaner/StdAspObjFunc.h>

#include <synthesis/ImagerObjects/stdcleaner/StdFFT.h>

#include <algorithm>
#include <cmath>
#include <cstddef>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace casa {
namespace stdcleaner {

StdParamAspObj::StdParamAspObj(const float* dirty, const float* psf, int nxin,
                               int nyin, const std::vector<std::array<int, 2>>& centers)
    : nx(nxin), ny(nyin), ncx(rfftWidth(nxin)), aspLen(static_cast<unsigned>(centers.size())),
      center_(centers) {
  const std::size_t nimg = static_cast<std::size_t>(nx) * ny;
  const std::size_t nspec = static_cast<std::size_t>(ny) * ncx;
  dirty_.assign(dirty, dirty + nimg);
  psfFT_.assign(nspec, std::complex<float>(0.0f, 0.0f));
  forwardR2C(psf, psfFT_.data(), nx, ny);
  newResidual_.assign(nimg, 0.0f);
  aspConvPsf_.assign(nimg, 0.0f);
  dAspConvPsf_.assign(nimg, 0.0f);
  asp_.assign(nimg, 0.0f);
  dAsp_.assign(nimg, 0.0f);
  work_.assign(nspec, std::complex<float>(0.0f, 0.0f));
}

void objfuncAspStd(const alglib::real_1d_array& x, double& func,
                   alglib::real_1d_array& grad, void* ptr) {
  StdParamAspObj* p = static_cast<StdParamAspObj*>(ptr);
  const int nx = p->nx, ny = p->ny;
  const std::size_t nspec = static_cast<std::size_t>(ny) * p->ncx;

  func = 0;
  double amp = 1;
  int minX = nx - 1, maxX = 0, minY = ny - 1, maxY = 0;

  for (unsigned int k = 0; k < p->aspLen; ++k) {
    amp = x[2 * k];
    double scale = x[2 * k + 1];
    if (std::isnan(amp) || scale < 0.4) {
      scale = (scale = std::fabs(scale)) < 0.4 ? 0 : scale;
      if (scale <= 0) return;
    }

    std::fill(p->asp_.begin(), p->asp_.end(), 0.0f);
    std::fill(p->dAsp_.begin(), p->dAsp_.end(), 0.0f);

    const double sigma5 = 5 * scale / 2;
    const int cx = p->center_[k][0], cy = p->center_[k][1];
    const int minI = std::max(0, static_cast<int>(cx - sigma5));
    const int maxI = std::min(nx - 1, static_cast<int>(cx + sigma5));
    const int minJ = std::max(0, static_cast<int>(cy - sigma5));
    const int maxJ = std::min(ny - 1, static_cast<int>(cy + sigma5));
    minX = std::min(minX, minI);
    maxX = std::max(maxX, maxI);
    minY = std::min(minY, minJ);
    maxY = std::max(maxY, maxJ);

    const double s2 = scale * scale;
    const double as = std::fabs(scale);
    for (int j = minJ; j <= maxJ; ++j)
      for (int i = minI; i <= maxI; ++i) {
        const double di = i - cx, dj = j - cy;
        const double r2 = di * di + dj * dj;
        const float a = static_cast<float>((1.0 / (std::sqrt(2 * M_PI) * as)) *
                                           std::exp(-r2 * 0.5 / s2));
        p->asp_[static_cast<std::size_t>(j) * nx + i] = a;
        p->dAsp_[static_cast<std::size_t>(j) * nx + i] =
            static_cast<float>(a * ((r2 / s2 - 1) / as));
      }

    // AspConvPsf = flip(ifft0(fft0(Asp) * psfFT))
    forwardR2C(p->asp_.data(), p->work_.data(), nx, ny);
    for (std::size_t m = 0; m < nspec; ++m) p->work_[m] *= p->psfFT_[m];
    backwardC2R(p->work_.data(), p->aspConvPsf_.data(), nx, ny);
    flipQuadrants(p->aspConvPsf_.data(), nx, ny);

    // dAspConvPsf = flip(ifft0(fft0(dAsp) * psfFT))
    forwardR2C(p->dAsp_.data(), p->work_.data(), nx, ny);
    for (std::size_t m = 0; m < nspec; ++m) p->work_[m] *= p->psfFT_[m];
    backwardC2R(p->work_.data(), p->dAspConvPsf_.data(), nx, ny);
    flipQuadrants(p->dAspConvPsf_.data(), nx, ny);
  }

  double dA = 0.0, dS = 0.0;
  for (int j = minY; j < maxY; ++j)
    for (int i = minX; i < maxX; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * nx + i;
      p->newResidual_[idx] = p->dirty_[idx] - static_cast<float>(amp) * p->aspConvPsf_[idx];
      func += static_cast<double>(p->newResidual_[idx]) * p->newResidual_[idx];
      dA += (-2.0) * p->newResidual_[idx] * p->aspConvPsf_[idx];
      dS += (-2.0) * amp * p->newResidual_[idx] * p->dAspConvPsf_[idx];
    }

  grad[0] = dA;
  grad[1] = dS;
}

}  // namespace stdcleaner
}  // namespace casa
