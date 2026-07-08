//# StdAspObjFunc.h: casacore-free objective function for Asp (adaptive-scale) CLEAN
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
//# ---------------------------------------------------------------------------
//# casacore-free port of casacore synthesis::ParamAlglibObj / objfunc_alglib
//# (objfunc_alglib.h): the LBFGS objective used by Asp CLEAN to fit an adaptive
//# Gaussian scale (amplitude, width) to the residual.  The ALGLIB optimizer
//# itself is reused unchanged (lbfgs/); only the casacore Matrix/FFTServer usage
//# is replaced by std::vector + StdFFT.  Row-major (ny, nx).

#ifndef SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDASPOBJFUNC_H
#define SYNTHESIS_IMAGEROBJECTS_STDCLEANER_STDASPOBJFUNC_H

#include <array>
#include <complex>
#include <vector>

#include <synthesis/MeasurementEquations/lbfgs/optimization.h>  // alglib::real_1d_array

namespace casa {
namespace stdcleaner {

// State + scratch buffers for the Asp objective.  Holds the (fixed) dirty image
// and PSF transform, the Aspen centre(s), and the working residual updated on
// each objective evaluation.  All row-major (ny, nx).
class StdParamAspObj {
 public:
  StdParamAspObj(const float* dirty, const float* psf, int nx, int ny,
                 const std::vector<std::array<int, 2>>& centers);

  int nx = 0, ny = 0, ncx = 0;
  unsigned int aspLen = 0;
  std::vector<float> dirty_;                   // itsMatDirty
  std::vector<std::complex<float>> psfFT_;     // itsPsfFT (forwardR2C of psf)
  std::vector<std::array<int, 2>> center_;     // Aspen centres

  // scratch (sized nx*ny / spectrum)
  std::vector<float> newResidual_, aspConvPsf_, dAspConvPsf_, asp_, dAsp_;
  std::vector<std::complex<float>> work_;

  const std::vector<float>& residual() const { return newResidual_; }
};

// ALGLIB minlbfgs objective callback (same signature as objfunc_alglib): given
// x = [amp0, scale0, amp1, scale1, ...], returns func = sum(residual^2) and its
// gradient w.r.t. the last Aspen's amplitude (grad[0]) and scale (grad[1]).
// `ptr` must point at a StdParamAspObj.
void objfuncAspStd(const alglib::real_1d_array& x, double& func,
                   alglib::real_1d_array& grad, void* ptr);

}  // namespace stdcleaner
}  // namespace casa

#endif
