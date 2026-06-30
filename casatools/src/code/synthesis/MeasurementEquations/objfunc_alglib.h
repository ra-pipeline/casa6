//# objfunc_alglib.h: ALGLIB L-BFGS objective for Asp scale refinement — STL port.
//#
//# Casacore-free rewrite of the ParamAlglibObj + objfunc_alglib pair. ALGLIB
//# itself (vendored in-tree under lbfgs/, not casacore) is kept; only the
//# casacore Matrix/FFTServer usage is replaced by asp::Array2D + AspFFT.
//#
//# Objective: for the current (amp, scale) of each Aspen, build a Gaussian Asp
//# (and its scale-derivative dAsp), convolve with the PSF transfer function,
//# form residual = dirty - amp*(Asp*PSF), and accumulate func = sum(res^2) and
//# the (dAmp, dScale) gradient over the Aspen's bounding box.

#ifndef SYNTHESIS_OBJFUNCALGLIB_H
#define SYNTHESIS_OBJFUNCALGLIB_H

#include <synthesis/MeasurementEquations/AspArray.h>
#include <synthesis/MeasurementEquations/AspFFT.h>

#include <synthesis/MeasurementEquations/lbfgs/optimization.h>  // ALGLIB (vendored)

#include <cmath>
#include <complex>
#include <vector>

namespace casa { //# NAMESPACE CASA - BEGIN

// Parameter bundle handed to the ALGLIB callback via void*.
class ParamAlglibObj {
public:
  ParamAlglibObj(const asp::Array2D<float>& dirty,
                 const asp::Array2D<std::complex<float>>& psfFT,
                 const std::vector<asp::Pos2>& positionOptimum)
      : nX(int(dirty.nx())), nY(int(dirty.ny())),
        AspLen((unsigned)positionOptimum.size()),
        itsMatDirty(dirty), itsPsfFT(psfFT), center(positionOptimum) {}

  const asp::Array2D<float>& getterDirty() const { return itsMatDirty; }
  const asp::Array2D<std::complex<float>>& getterPsfFT() const { return itsPsfFT; }
  const std::vector<asp::Pos2>& getterCenter() const { return center; }
  unsigned int getterAspLen() const { return AspLen; }
  int getterNX() const { return nX; }
  int getterNY() const { return nY; }

private:
  int nX, nY;
  unsigned int AspLen;
  asp::Array2D<float> itsMatDirty;
  asp::Array2D<std::complex<float>> itsPsfFT;   // half-complex (ny, nx/2+1)
  std::vector<asp::Pos2> center;
};

inline void objfunc_alglib(const alglib::real_1d_array& x, double& func,
                           alglib::real_1d_array& grad, void* ptr) {
  ParamAlglibObj* MyP = reinterpret_cast<ParamAlglibObj*>(ptr);

  const asp::Array2D<float>& dirty = MyP->getterDirty();
  const asp::Array2D<std::complex<float>>& psfFT = MyP->getterPsfFT();
  const std::vector<asp::Pos2>& center = MyP->getterCenter();
  const unsigned int AspLen = MyP->getterAspLen();
  const int nX = MyP->getterNX(), nY = MyP->getterNY();
  const std::size_t cx = asp::r2cColumns((std::size_t)nX);
  const std::size_t ncplx = cx * (std::size_t)nY;

  func = 0;
  double amp = 1;
  int minX = nX - 1, maxX = 0, minY = nY - 1, maxY = 0;

  asp::Array2D<float> Asp((std::size_t)nY, (std::size_t)nX);
  asp::Array2D<float> dAsp((std::size_t)nY, (std::size_t)nX);
  asp::Array2D<float> AspConvPsf((std::size_t)nY, (std::size_t)nX);
  asp::Array2D<float> dAspConvPsf((std::size_t)nY, (std::size_t)nX);
  asp::Array2D<std::complex<float>> AspFT((std::size_t)nY, cx);
  asp::Array2D<std::complex<float>> dAspFT((std::size_t)nY, cx);
  asp::Array2D<std::complex<float>> cWork((std::size_t)nY, cx);

  // Build amp*(Asp*PSF) and amp*(dAsp*PSF) over each Aspen's support.
  for (unsigned int k = 0; k < AspLen; ++k) {
    amp = x[2 * k];
    double scale = x[2 * k + 1];
    if (std::isnan(amp) || scale < 0.4) {
      scale = (scale = std::fabs(scale)) < 0.4 ? 0 : scale;
      if (scale <= 0) return;
    }
    Asp.setZero();
    dAsp.setZero();

    const double sigma5 = 5 * scale / 2;
    const int cxk = int(center[k].x), cyk = int(center[k].y);
    const int minI = std::max(0, int(cxk - sigma5));
    const int maxI = std::min(nX - 1, int(cxk + sigma5));
    const int minJ = std::max(0, int(cyk - sigma5));
    const int maxJ = std::min(nY - 1, int(cyk + sigma5));
    minX = std::min(minX, minI); maxX = std::max(maxX, maxI);
    minY = std::min(minY, minJ); maxY = std::max(maxY, maxJ);

    const double s2 = scale * scale;
    const double norm = 1.0 / (std::sqrt(2 * M_PI) * std::fabs(scale));
    for (int j = minJ; j <= maxJ; ++j)
      for (int i = minI; i <= maxI; ++i) {
        const double r2 = std::pow(i - cxk, 2) + std::pow(j - cyk, 2);
        const double a = norm * std::exp(-r2 * 0.5 / s2);
        Asp((std::size_t)j, (std::size_t)i) = float(a);
        dAsp((std::size_t)j, (std::size_t)i) =
            float(a * ((r2 / s2 - 1) / std::fabs(scale)));
      }

    asp::forwardR2C(Asp.data(), AspFT.data(), (std::size_t)nX, (std::size_t)nY);
    asp::multiply(AspFT.data(), psfFT.data(), cWork.data(), ncplx);
    asp::inverseC2R(cWork.data(), AspConvPsf.data(), (std::size_t)nX, (std::size_t)nY);
    asp::flipUnflip2D(AspConvPsf.data(), (std::size_t)nX, (std::size_t)nY);

    asp::forwardR2C(dAsp.data(), dAspFT.data(), (std::size_t)nX, (std::size_t)nY);
    asp::multiply(dAspFT.data(), psfFT.data(), cWork.data(), ncplx);
    asp::inverseC2R(cWork.data(), dAspConvPsf.data(), (std::size_t)nX, (std::size_t)nY);
    asp::flipUnflip2D(dAspConvPsf.data(), (std::size_t)nX, (std::size_t)nY);
  }

  double dA = 0.0, dS = 0.0;
  for (int j = minY; j < maxY; ++j)
    for (int i = minX; i < maxX; ++i) {
      const double nr = double(dirty((std::size_t)j, (std::size_t)i)) -
                        amp * double(AspConvPsf((std::size_t)j, (std::size_t)i));
      func += nr * nr;
      dA += (-2) * nr * double(AspConvPsf((std::size_t)j, (std::size_t)i));
      dS += (-2) * amp * nr * double(dAspConvPsf((std::size_t)j, (std::size_t)i));
    }

  grad[0] = dA;
  grad[1] = dS;
}

} //# NAMESPACE CASA - END

#endif  // SYNTHESIS_OBJFUNCALGLIB_H
