#ifndef SYNTHESIS_OBJFUNCALGLIBLOG_H
#define SYNTHESIS_OBJFUNCALGLIBLOG_H

#include <ms/MeasurementSets/MeasurementSet.h>
#include <casa/Arrays/Matrix.h>
#include <casa/Arrays/IPosition.h>
#include <images/Images/ImageInterface.h>
#include <images/Images/PagedImage.h>
#include <images/Images/TempImage.h>

#include <scimath/Mathematics/FFTServer.h>
#include <scimath/Functionals/Gaussian2D.h>

#include "lbfgs/optimization.h"

#ifndef isnan
#define isnan(x) std::isnan(x)
#endif

namespace casa { //# NAMESPACE CASA - BEGIN

class ParamAlglibObj
{
private:
  int nX;
  int nY;
  unsigned int AspLen;
  casacore::Matrix<casacore::Float> itsMatDirty;
  casacore::Matrix<casacore::Complex> itsPsfFT;
  std::vector<casacore::IPosition> center;
  casacore::Matrix<casacore::Float> newResidual;
  casacore::Matrix<casacore::Float> AspConvPsf;
  casacore::Matrix<casacore::Float> dAspConvPsf;
  casacore::Matrix<casacore::Float> Asp;
  casacore::Matrix<casacore::Float> dAsp;
  casacore::Float scale;

public:
  casacore::FFTServer<casacore::Float,casacore::Complex> fft;

  ParamAlglibObj(const casacore::Matrix<casacore::Float>& dirty,
    const casacore::Matrix<casacore::Complex>& psf,
    const std::vector<casacore::IPosition>& positionOptimum,
    const casacore::FFTServer<casacore::Float,casacore::Complex>& fftin,
    const casacore::Float scalein) :
    itsMatDirty(dirty),
    itsPsfFT(psf),
    center(positionOptimum),
    fft(fftin),
    scale(scalein)
  {
    nX = itsMatDirty.shape()(0);
    nY = itsMatDirty.shape()(1);
    AspLen = center.size();
    newResidual.resize(nX, nY);
    AspConvPsf.resize(nX, nY);
    dAspConvPsf.resize(nX, nY);
    Asp.resize(nX, nY);
    dAsp.resize(nX, nY);
  }

  ~ParamAlglibObj() = default;

  casacore::Matrix<casacore::Float>  getterDirty() { return itsMatDirty; }
  casacore::Matrix<casacore::Complex> getterPsfFT() { return itsPsfFT; }
  std::vector<casacore::IPosition> getterCenter() {return center;}
  unsigned int getterAspLen() { return AspLen; }
  int getterNX() { return nX; }
  int getterNY() { return nY; }
  casacore::Matrix<casacore::Float>  getterRes() { return newResidual; }
  void setterRes(const casacore::Matrix<casacore::Float>& res) { newResidual = res; }
  casacore::Matrix<casacore::Float>  getterAspConvPsf() { return AspConvPsf; }
  void setterAspConvPsf(const casacore::Matrix<casacore::Float>& m) { AspConvPsf = m; }
  casacore::Matrix<casacore::Float>  getterDAspConvPsf() { return dAspConvPsf; }
  casacore::Matrix<casacore::Float>  getterAsp() { return Asp; }
  void setterAsp(const casacore::Matrix<casacore::Float>& m) { Asp = m; }
  casacore::Matrix<casacore::Float>  getterDAsp() { return dAsp; }
  casacore::Float getterScale() { return scale; }
};

void objfunc_alglib(const alglib::real_1d_array &x, double &func, alglib::real_1d_array &grad, void *ptr) 
{
    // retrieve params for GSL bfgs optimization
    casa::ParamAlglibObj *MyP = (casa::ParamAlglibObj *) ptr; //re-cast back to ParamAlglibObj to retrieve images

    casacore::Matrix<casacore::Float> itsMatDirty(MyP->getterDirty());
    casacore::Matrix<casacore::Complex> itsPsfFT(MyP->getterPsfFT());
    std::vector<casacore::IPosition> center = MyP->getterCenter();
    const unsigned int AspLen = MyP->getterAspLen();
    const int nX = MyP->getterNX();
    const int nY = MyP->getterNY();
    casacore::Matrix<casacore::Float> newResidual(MyP->getterRes());
    casacore::Matrix<casacore::Float> AspConvPsf(MyP->getterAspConvPsf());
    casacore::Matrix<casacore::Float> Asp(MyP->getterAsp());
    casacore::Matrix<casacore::Float> dAspConvPsf(MyP->getterDAspConvPsf());
    casacore::Matrix<casacore::Float> dAsp(MyP->getterDAsp());
    casacore::Float scale = MyP->getterScale();

    func = 0;
    double amp = 1;

    double a = 0;
    double b = 0;
    double c = 1.0;

    const int refi = nX/2;
    const int refj = nY/2;

    int minX = nX - 1;
    int maxX = 0;
    int minY = nY - 1;
    int maxY = 0;

    // First, get the amp * AspenConvPsf for each Aspen to update the residual
    for (unsigned int k = 0; k < AspLen; k ++)
    {
        a = x[2*k];
        b = x[2*k+1];
        c = x[2*k+2];
        std::cout << "In f: a/b/c: " << a << " " << b << " " << c << std::endl;

      if (isnan(a) || isnan(b) || isnan(c) || c == 0.0) // GSL scale < 0
      {
        std::cout << "nan? " << a << " " << b << " " << c << std::endl;
        return;
      }

      // generate a gaussian for each Asp in the Aspen set
      // x[0]: a,       x[1]: b
      // x[2]: c
      //casacore::Matrix<casacore::Float> Asp(nX, nY);
      Asp = 0.0;
      dAsp = 0.0;

      const double sigma5 = 5 * scale / 2;
      const int minI = std::max(0, (int)(center[k][0] - sigma5));
      const int maxI = std::min(nX-1, (int)(center[k][0] + sigma5));
      const int minJ = std::max(0, (int)(center[k][1] - sigma5));
      const int maxJ = std::min(nY-1, (int)(center[k][1] + sigma5));

      if (minI < minX)
        minX = minI;
      if (maxI > maxX)
        maxX = maxI;
      if (minJ < minY)
        minY = minJ;
      if (maxJ > maxY)
        maxY = maxJ;

      /*for (int j = minJ; j <= maxJ; j++)
      {
        for (int i = minI; i <= maxI; i++)
        {
          const int px = i;
          const int py = j;

          Asp(i,j) = (1.0/(sqrt(2*M_PI)*fabs(scale)))*exp(-(pow(i-center[k][0],2) + pow(j-center[k][1],2))*0.5/pow(scale,2));
          dAsp(i,j)= Asp(i,j) * (((pow(i-center[k][0],2) + pow(j-center[k][1],2)) / pow(scale,2) - 1) / fabs(scale)); // verified by python
        }
      }

      casacore::Matrix<casacore::Complex> AspFT;
      MyP->fft.fft0(AspFT, Asp);
      casacore::Matrix<casacore::Complex> cWork;
      cWork = AspFT * itsPsfFT;
      MyP->fft.fft0(AspConvPsf, cWork, false);
      MyP->fft.flip(AspConvPsf, false, false); //need this

      // gradient. 0: amplitude; 1: scale
      // returns the gradient evaluated on x
      casacore::Matrix<casacore::Complex> dAspFT;

      //auto start = std::chrono::high_resolution_clock::now();
      MyP->fft.fft0(dAspFT, dAsp);
      //auto stop = std::chrono::high_resolution_clock::now();
      //auto duration = std::chrono::duration_cast<std::chrono::microseconds>(stop - start) ;
      //std::cout << "BFGS fft0 runtime " << duration.count() << " us" << std::endl;

      casacore::Matrix<casacore::Complex> dcWork;
      dcWork = dAspFT * itsPsfFT;
      MyP->fft.fft0(dAspConvPsf, dcWork, false);
      MyP->fft.flip(dAspConvPsf, false, false); //need this
    */
    } // end get amp * AspenConvPsf


    // reset grad to 0. This is important to get the correct optimization.
    double dA = 0.0;
    double dB = 0.0;
    double dC = 0.0;

    // Update the residual using the current residual image and the latest Aspen.
    // Sanjay used, Res = OrigDirty - active-set aspen * Psf, in 2004, instead.
    // Both works but the current approach is simpler and performs well too.
    for (int j = minY; j < maxY; ++j)
    {
      for(int i = minX; i < maxX; ++i)
      {
        newResidual(i, j) = log(itsMatDirty(i, j)) - (a + b*(i+j) + c*(pow(i,2)+pow(j,2)));
        func = func + double(pow(newResidual(i, j), 2));

        // derivatives of A
        dA += double(2 * ((-1) * log(itsMatDirty(i, j)) + a + b*(i+j) + c*(pow(i,2)+pow(j,2))));
        // derivative of B
        dB += double(2 * ((-1 * log(itsMatDirty(i, j)) *(i+j)) + b*(pow(i,2)+pow(j,2)) + (a+c*(pow(i,2)+pow(j,2)))*(i+j) ));
        // derivative of C
        dC += double(2 * ((-1 * log(itsMatDirty(i, j))*(pow(i,2)+pow(j,2))) + c*(pow(i,4)+pow(j,4)) + (a+b*(i+j))*(pow(i,2)+pow(j,2)) ));
      }
    }
    //std::cout << "after f " << func << std::endl;

    grad[0] = dA;
    grad[1] = dB; 
    grad[2] = dC;
}



} // end namespace casa

#endif // SYNTHESIS_OBJFUNCALGLIBLOG_H
