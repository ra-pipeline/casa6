//# objfunc_alglib_stl.h: Casacore-free ALGLIB objective function for Asp optimization
//#
//# Phase 5 STL port of objfunc_alglib.h — used by AspMatrixCleanerSTL::getActiveSetAspen.

#ifndef SYNTHESIS_OBJFUNCALGLIB_STL_H
#define SYNTHESIS_OBJFUNCALGLIB_STL_H

#include <synthesis/MeasurementEquations/Mat2D.h>
#include <synthesis/MeasurementEquations/FFTW2D.h>

#include "lbfgs/optimization.h"

#include <cmath>
#include <vector>
#include <array>
#include <cstddef>

#ifndef isnan
#define isnan(x) std::isnan(x)
#endif

namespace casa {

class ParamAlglibObjSTL
{
public:
    ParamAlglibObjSTL(const FMat& dirty,
                      const CFMat& psfFT,
                      const std::vector<std::array<int,2>>& positionOptimum)
        : itsMatDirty(dirty),
          itsPsfFT(psfFT),
          center(positionOptimum),
          nX(dirty.nx()),
          nY(dirty.ny()),
          AspLen(static_cast<unsigned int>(positionOptimum.size())),
          newResidual(nX, nY),
          AspConvPsf(nX, nY),
          dAspConvPsf(nX, nY),
          Asp(nX, nY),
          dAsp(nX, nY)
    {}

    const FMat&  getterDirty()  const { return itsMatDirty; }
    const CFMat& getterPsfFT()  const { return itsPsfFT; }
    const std::vector<std::array<int,2>>& getterCenter() const { return center; }
    unsigned int getterAspLen() const { return AspLen; }
    int getterNX() const { return nX; }
    int getterNY() const { return nY; }
    FMat  getterRes() const { return newResidual; }
    void  setterRes(const FMat& res) { newResidual = res; }
    FMat  getterAspConvPsf() const { return AspConvPsf; }
    void  setterAspConvPsf(const FMat& m) { AspConvPsf = m; }
    FMat  getterDAspConvPsf() const { return dAspConvPsf; }
    FMat  getterAsp() const { return Asp; }
    void  setterAsp(const FMat& m) { Asp = m; }
    FMat  getterDAsp() const { return dAsp; }

private:
    int nX, nY;
    unsigned int AspLen;
    FMat itsMatDirty;
    CFMat itsPsfFT;
    std::vector<std::array<int,2>> center;
    FMat newResidual;
    FMat AspConvPsf;
    FMat dAspConvPsf;
    FMat Asp;
    FMat dAsp;
};

inline void objfunc_alglib_stl(const alglib::real_1d_array& x,
                                double& func,
                                alglib::real_1d_array& grad,
                                void* ptr)
{
    ParamAlglibObjSTL* MyP = static_cast<ParamAlglibObjSTL*>(ptr);

    const FMat& itsMatDirty = MyP->getterDirty();
    const CFMat& itsPsfFT   = MyP->getterPsfFT();
    const std::vector<std::array<int,2>>& center = MyP->getterCenter();
    const unsigned int AspLen = MyP->getterAspLen();
    const int nX = MyP->getterNX();
    const int nY = MyP->getterNY();
    FMat newResidual = MyP->getterRes();
    FMat AspConvPsf    = MyP->getterAspConvPsf();
    FMat Asp           = MyP->getterAsp();
    FMat dAspConvPsf   = MyP->getterDAspConvPsf();
    FMat dAsp          = MyP->getterDAsp();

    FFTW2D fft(nX, nY);

    func = 0.0;
    double amp = 1.0;

    int minX = nX - 1, maxX = 0;
    int minY = nY - 1, maxY = 0;

    for (unsigned int k = 0; k < AspLen; ++k)
    {
        amp = x[2*k];
        double scale = x[2*k+1];

        if (isnan(amp) || scale < 0.4)
        {
            scale = (scale = std::fabs(scale)) < 0.4 ? 0.0 : scale;
            if (scale <= 0.0)
                return;
        }

        Asp.fill(0.0f);
        dAsp.fill(0.0f);

        const double sigma5 = 5.0 * scale / 2.0;
        const int minI = std::max(0, static_cast<int>(center[k][0] - sigma5));
        const int maxI = std::min(nX-1, static_cast<int>(center[k][0] + sigma5));
        const int minJ = std::max(0, static_cast<int>(center[k][1] - sigma5));
        const int maxJ = std::min(nY-1, static_cast<int>(center[k][1] + sigma5));

        minX = std::min(minX, minI);
        maxX = std::max(maxX, maxI);
        minY = std::min(minY, minJ);
        maxY = std::max(maxY, maxJ);

        for (int j = minJ; j <= maxJ; ++j)
            for (int i = minI; i <= maxI; ++i)
            {
                const double dx = i - center[k][0];
                const double dy = j - center[k][1];
                const double invSigma = 1.0 / (std::sqrt(2.0 * M_PI) * std::fabs(scale));
                const double g = invSigma * std::exp(-(dx*dx + dy*dy) * 0.5 / (scale*scale));
                Asp(i,j)  = static_cast<float>(g);
                dAsp(i,j) = static_cast<float>(g * ((dx*dx + dy*dy) / (scale*scale) - 1.0) / std::fabs(scale));
            }

        CFMat AspFT, cWork;
        fft.fft0(AspFT, Asp);
        cWork = complexMultiply(AspFT, itsPsfFT);
        fft.fft0(AspConvPsf, cWork);
        FFTW2D::flip(AspConvPsf, false, false);

        CFMat dAspFT, dcWork;
        fft.fft0(dAspFT, dAsp);
        dcWork = complexMultiply(dAspFT, itsPsfFT);
        fft.fft0(dAspConvPsf, dcWork);
        FFTW2D::flip(dAspConvPsf, false, false);
    }

    double dA = 0.0, dS = 0.0;
    for (int j = minY; j < maxY; ++j)
        for (int i = minX; i < maxX; ++i)
        {
            newResidual(i,j) = itsMatDirty(i,j) - static_cast<float>(amp) * AspConvPsf(i,j);
            func += std::pow(static_cast<double>(newResidual(i,j)), 2);
            dA += (-2.0) * newResidual(i,j) * AspConvPsf(i,j);
            dS += (-2.0) * amp * newResidual(i,j) * dAspConvPsf(i,j);
        }

    grad[0] = dA;
    grad[1] = dS;
}

} // namespace casa

#endif // SYNTHESIS_OBJFUNCALGLIB_STL_H
