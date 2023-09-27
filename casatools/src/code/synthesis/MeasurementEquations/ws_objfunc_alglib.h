#ifndef SYNTHESIS_OBJFUNCALGLIB_H
#define SYNTHESIS_OBJFUNCALGLIB_H

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>

#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/scimath/Functionals/Gaussian2D.h>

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
  casacore::Matrix<casacore::Float> dAspConvPsf;
  casacore::Matrix<casacore::Float> dAspdAmp;
  casacore::Matrix<casacore::Float> dAspdMamp;
  casacore::Matrix<casacore::Float> dAsp;
  casacore::Matrix<casacore::Float> dAspdMwidth;
  casacore::Matrix<casacore::Float> dAspdMpower;
  casacore::Matrix<casacore::Float> dAspdMwidthConvPsf;
  casacore::Matrix<casacore::Float> dAspdMpowerConvPsf;
  casacore::Matrix<casacore::Float> dAspdAmpConvPsf;
  casacore::Matrix<casacore::Float> dAspdMampConvPsf;
  casacore::Matrix<casacore::Float> mscale;
  casacore::Matrix<casacore::Float> gscale;
      

public:
  casacore::FFTServer<casacore::Float,casacore::Complex> fft;

  ParamAlglibObj(const casacore::Matrix<casacore::Float>& dirty,
    const casacore::Matrix<casacore::Complex>& psf,
    const std::vector<casacore::IPosition>& positionOptimum,
    const casacore::FFTServer<casacore::Float,casacore::Complex>& fftin) :
    itsMatDirty(dirty),
    itsPsfFT(psf),
    center(positionOptimum),
    fft(fftin)
  {
    nX = itsMatDirty.shape()(0);
    nY = itsMatDirty.shape()(1);
    AspLen = center.size();
    newResidual.resize(nX, nY);
    dAspdAmpConvPsf.resize(nX, nY);
    dAspConvPsf.resize(nX, nY);
    dAspdAmp.resize(nX, nY);
    dAspdMamp.resize(nX, nY);
    dAsp.resize(nX, nY);
    dAspdMwidth.resize(nX, nY);
    dAspdMpower.resize(nX, nY);
    dAspdMwidthConvPsf.resize(nX, nY);
    dAspdMpowerConvPsf.resize(nX, nY);
    dAspdMampConvPsf.resize(nX,nY);
    mscale.resize(nX, nY);
    gscale.resize(nX, nY);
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
  casacore::Matrix<casacore::Float>  getterDAspDAmpConvPsf() { return dAspdAmpConvPsf; }
  void setterDAspDAmpConvPsf(const casacore::Matrix<casacore::Float>& m) { dAspdAmpConvPsf = m; }
  casacore::Matrix<casacore::Float>  getterDAspConvPsf() { return dAspConvPsf; }
  casacore::Matrix<casacore::Float>  getterDAspDAmp() { return dAspdAmp; }
  void setterDAspDAmp(const casacore::Matrix<casacore::Float>& m) { dAspdAmp = m; }
  casacore::Matrix<casacore::Float>  getterDAsp() { return dAsp; }
  casacore::Matrix<casacore::Float>  getterDAspDMwidth() { return dAspdMwidth; }
  casacore::Matrix<casacore::Float>  getterDAspDMpower() { return dAspdMpower; }
  casacore::Matrix<casacore::Float>  getterDAspDMwidthConvPsf() { return dAspdMwidthConvPsf; }
  casacore::Matrix<casacore::Float>  getterDAspDMpowerConvPsf() { return dAspdMpowerConvPsf; }
  casacore::Matrix<casacore::Float>  getterMscale() { return mscale; }
  void setterMscale(const casacore::Matrix<casacore::Float>& m) { mscale = m; }
  casacore::Matrix<casacore::Float>  getterGscale() { return gscale; }
  void setterGscale(const casacore::Matrix<casacore::Float>& m) { gscale = m; }
  casacore::Matrix<casacore::Float>  getterDAspDMamp() { return dAspdMamp; }
  void setterDAspDMamp(const casacore::Matrix<casacore::Float>& m) { dAspdMamp = m; }
  casacore::Matrix<casacore::Float>  getterDAspDMampConvPsf() { return dAspdMampConvPsf; }
  void setterDAspDMampConvPsf(const casacore::Matrix<casacore::Float>& m) { dAspdMampConvPsf = m; }
};

void ws_objfunc_alglib(const alglib::real_1d_array &x, double &func, alglib::real_1d_array &grad, void *ptr) 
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
    casacore::Matrix<casacore::Float> dAspdAmpConvPsf(MyP->getterDAspDAmpConvPsf());
    casacore::Matrix<casacore::Float> dAspdAmp(MyP->getterDAspDAmp());
    casacore::Matrix<casacore::Float> dAspConvPsf(MyP->getterDAspConvPsf());
    casacore::Matrix<casacore::Float> dAsp(MyP->getterDAsp());
    casacore::Matrix<casacore::Float> dAspdMwidth(MyP->getterDAspDMwidth());
    casacore::Matrix<casacore::Float> dAspdMpower(MyP->getterDAspDMpower());
    casacore::Matrix<casacore::Float> dAspdMwidthConvPsf(MyP->getterDAspDMwidthConvPsf());
    casacore::Matrix<casacore::Float> dAspdMpowerConvPsf(MyP->getterDAspDMpowerConvPsf());
    casacore::Matrix<casacore::Float> mscale(MyP->getterMscale());
    casacore::Matrix<casacore::Float> gscale(MyP->getterGscale());
    casacore::Matrix<casacore::Float> dAspdMampConvPsf(MyP->getterDAspDMampConvPsf());
    casacore::Matrix<casacore::Float> dAspdMamp(MyP->getterDAspDMamp());

    func = 0;
    double amp = 1;
    double mamp = 1;

    const int refi = nX/2;
    const int refj = nY/2;

    int minX = nX - 1;
    int maxX = 0;
    int minY = nY - 1;
    int maxY = 0;

    // First, get the amp * AspenConvPsf for each Aspen to update the residual
    for (unsigned int k = 0; k < AspLen; k ++)
    {
        amp = x[2*k];
        double scale = x[2*k+1];
        double mwidth = x[2*k+2];
        double mpower = x[2*k+3];
        double mamp = x[2*k+4];
        //std::cout << "f: amp " << amp << " scale " << scale << std::endl;

      if (isnan(amp) || scale < 0.4 || mwidth < 0.4 || isnan(mamp)) // GSL scale < 0
      {
        //std::cout << "nan? " << amp << " neg scale? " << scale << std::endl;
        // If scale is small (<0.4), make it 0 scale to utilize Hogbom and save time
        scale = (scale = fabs(scale)) < 0.4 ? 0 : scale;
        mwidth = (mwidth = fabs(mwidth)) < 0.4 ? 0 : mwidth;
        //std::cout << "reset neg scale to " << scale << std::endl;

        if (scale <= 0 || mwidth <= 0)
          return;
      }

      // generate a gaussian for each Asp in the Aspen set
      // x[0]: Amplitude0,       x[1]: scale0
      // x[2]: mwidth0,       x[3]: mpower0
      // x[2k]: Amplitude(k), x[2k+1]: scale(k+1)
      // x[2k+2]: mwidth(k)       x[2k+3]: mpower(k)
      //casacore::Matrix<casacore::Float> Asp(nX, nY);
      dAspdAmp = 0.0;
      dAsp = 0.0;
      dAspdMwidth = 0.0;
      dAspdMpower = 0.0;
      mscale = 0.0;
      gscale = 0.0;
      dAspdMamp = 0.0;

      const double sigma5 = 5 * std::max((int)scale, (int)mwidth) / 2;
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

      

       for (int j = minJ; j <= maxJ; j++)
      {
        for (int i = minI; i <= maxI; i++)
        {
          gscale(i,j) = (1.0/(sqrt(2*M_PI)*fabs(scale)))*exp(-(pow(i-center[k][0],2) + pow(j-center[k][1],2))*0.5/pow(scale,2));
          mscale(i,j) = pow(1.0 + ((pow(i-center[k][0],2) + pow(j-center[k][1],2))/pow(mwidth,2)), -mpower);
        }
      }

      casacore::Float volume = sum(mscale);
      mscale /= volume;


      for (int j = minJ; j <= maxJ; j++)
      {
        for (int i = minI; i <= maxI; i++)
        {

          // dAsp/ dAmp
          dAspdAmp(i,j) = gscale(i,j);

          // dAsp/dScale
          dAsp(i,j)= amp * gscale(i,j) * (((pow(i-center[k][0],2) + pow(j-center[k][1],2)) / pow(scale,2) - 1) / fabs(scale)); // verified by python
        
          //dAsp/dMamp
          dAspdMamp(i,j) = mscale(i,j);          

          //dAsp/dMwidth
          dAspdMwidth(i,j) = mamp * (1/volume) * 2 * mpower * ((pow(i-center[k][0],2) + pow(j-center[k][1],2)) / pow(mwidth,3)) * pow(1 + ((pow(i-center[k][0],2) + pow(j-center[k][1],2)) / pow(mwidth,2)),-mpower - 1);

          //dAsp/dMpower
          dAspdMpower(i,j) = mamp * (1/volume) * (-1) * pow(1 + ((pow(i-center[k][0],2) + pow(j-center[k][1],2)) / pow(mwidth,2)),-mpower) * log(1 + ((pow(i-center[k][0],2) + pow(j-center[k][1],2)) / pow(mwidth,2)));
        }
      }

      casacore::Matrix<casacore::Complex> dAspdAmpFT;
      MyP->fft.fft0(dAspdAmpFT, dAspdAmp);
      casacore::Matrix<casacore::Complex> cWork;
      cWork = dAspdAmpFT * itsPsfFT;
      MyP->fft.fft0(dAspdAmpConvPsf, cWork, false);
      MyP->fft.flip(dAspdAmpConvPsf, false, false); //need this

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


      casacore::Matrix<casacore::Complex> dAspdMwidthFT;
      MyP->fft.fft0(dAspdMwidthFT, dAspdMwidth);
      casacore::Matrix<casacore::Complex> dcWork1;
      dcWork1 = dAspdMwidthFT * itsPsfFT;
      MyP->fft.fft0(dAspdMwidthConvPsf, dcWork1, false);
      MyP->fft.flip(dAspdMwidthConvPsf, false, false); //need this


      casacore::Matrix<casacore::Complex> dAspdMpowerFT;
      MyP->fft.fft0(dAspdMpowerFT, dAspdMpower);
      casacore::Matrix<casacore::Complex> dcWork2;
      dcWork2 = dAspdMpowerFT * itsPsfFT;
      MyP->fft.fft0(dAspdMpowerConvPsf, dcWork2, false);
      MyP->fft.flip(dAspdMpowerConvPsf, false, false); //need this


      casacore::Matrix<casacore::Complex> dAspdMampFT;
      MyP->fft.fft0(dAspdMampFT, dAspdMamp);
      casacore::Matrix<casacore::Complex> cWork3;
      cWork3 = dAspdMampFT * itsPsfFT;
      MyP->fft.fft0(dAspdMampConvPsf, cWork3, false);
      MyP->fft.flip(dAspdMampConvPsf, false, false); //need this
    } // end get amp * AspenConvPsf

    // reset grad to 0. This is important to get the correct optimization.
    double dA = 0.0;
    double dS = 0.0;
    double dW = 0.0;
    double dP = 0.0;
    double dAM = 0.0;

    // Update the residual using the current residual image and the latest Aspen.
    // Sanjay used, Res = OrigDirty - active-set aspen * Psf, in 2004, instead.
    // Both works but the current approach is simpler and performs well too.
    for (int j = minY; j < maxY; ++j)
    {
      for(int i = minX; i < maxX; ++i)
      {
        // residual -= Aspen * psf
        newResidual(i, j) = itsMatDirty(i, j) - ((amp * dAspdAmpConvPsf(i,j)) + (mamp * dAspdMampConvPsf(i,j)));
        func = func + double(pow(newResidual(i, j), 2));

        // derivatives of Gaussian amplitude
        //dA += double((-2) * newResidual(i,j) * AspConvPsf(i,j));
        dA += double((-2) * newResidual(i,j) * dAspdAmpConvPsf(i,j));
        // derivative of gaussian scale
        dS += double((-2) * /*amp **/ newResidual(i,j) * dAspConvPsf(i,j));
        // derivative of moffat width
        dW += double((-2) * /*amp **/ newResidual(i,j) * dAspdMwidthConvPsf(i,j));
        // derivative of moffat power
        dP += double((-2) * /*amp **/ newResidual(i,j) * dAspdMpowerConvPsf(i,j));
        // derivatives of Moffat amplitude
        dAM += double((-2) * /*amp **/ newResidual(i,j) * dAspdMampConvPsf(i,j));
      }
    }
    //std::cout << "after f " << func << std::endl;

    grad[0] = dA;
    grad[1] = dS; 
    grad[2] = dW;
    grad[3] = dP;
    grad[4] = dAM; 
}



} // end namespace casa

#endif // SYNTHESIS_OBJFUNCALGLIB_H
