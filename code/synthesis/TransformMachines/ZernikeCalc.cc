//# ZernikeCalc.cc: Implementation for ZernikeCalc
//# Copyright (C) 1996,1997,1998,1999,2000,2002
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#include <casa/math.h>
#include <math.h>
//#include <images/Images/TempImage.h>
//#include <imageanalysis/ImageAnalysis/AntennaResponses.h>
//#include <tables/Tables/TableProxy.h>
//#include <casa/Exceptions.h>
//#include <casa/Containers/ValueHolder.h>
//#include <casa/Arrays/Array.h>
//#include <synthesis/TransformMachines/SynthesisError.h>
//#include <synthesis/TransformMachines/ZernikeCalc.h>
//#include <casa/OS/Timer.h>
//#include <casa/System/AppState.h>
//#include <casa/OS/Directory.h>
#include <synthesis/TransformMachines/ZernikeCalc.h>
#include <casacore/scimath/Mathematics/Combinatorics.h>

using namespace std;
using namespace casacore;
namespace casa {

   ZernikeCalc* ZernikeCalc::instance_p = 0;

   ZernikeCalc* ZernikeCalc::Instance(){
      if(instance_p==0){
         instance_p = new ZernikeCalc();
      }
      return instance_p;
   }


   inline double fastPow(double a, double b) {
      union {
         double d;
         int x[2];
      } u = { a };
      u.x[1] = (int)(b * (u.x[1] - 1072632447) + 1072632447);
      u.x[0] = 0;
      return u.d;
   }


   Int ZernikeCalc::rcoeff(const int m, const int n, const Vector<float> *xCoords,
         const Vector<float> *yCoords, int xSize, int ySize,
         Vector<double> *R)
   {
      cout << "rcoeff " << endl;
      int totpt = xSize * ySize;

      Vector<double> rho(totpt);

      fill(R->begin(), R->end(), 0);

      if (abs(n-m) % 2) {
         return 0;
      }

      Combinatorics *cm;
      cm = new Combinatorics;

      for (int ii = 0; ii < xSize; ii++) {
         for(int jj = 0; jj < ySize; jj++) {
            int index = ii*ySize + jj;
            rho[index] = sqrt((*xCoords)[index]*(*xCoords)[index] +\
                  (*yCoords)[index]*(*yCoords)[index]);

         }
      }

      // Scale such that limits are -1 -> 1
      double maxr = *max_element(rho.begin(), rho.end());

      for (int ii = 0; ii < xSize; ii++) {
         for(int jj = 0; jj < ySize; jj++) {
            int index = ii*ySize + jj;
            rho[index] /= maxr;
         }
      }


      double runTime = 0;
      Timer tim;
      tim.mark();
      runTime += tim.user();
      int lim = (int)((n-m)/2) + 1;
      double num = 0, den = 0, num2 = 0;

      Int Nth=1;
#ifdef _OPENMP
      Nth=max(omp_get_max_threads()-2,1);
#endif
      //#pragma omp parallel default(none) private(ii) firstprivate(jj,index,ll,num,den) num_threads(Nth)
#pragma omp parallel for schedule(dynamic)
      for(int ll = 0; ll < lim; ll++) {
         den = boost::math::factorial<double>(ll) * boost::math::factorial<double>(((n+m)/2)-ll) * boost::math::factorial<double>(((n-m)/2)-ll);
         num2 = fastPow(-1.0,ll) * boost::math::factorial<double>(n-ll); // num2 here is to reduce the compute within the i-j loop below

         for (int ii = 0; ii < xSize; ii++) {
            for(int jj = 0; jj < ySize; jj++) {
               int index = ii*ySize + jj;
               num = fastPow(rho[index], n-(2*ll)) * num2;
               (*R)[index] += num/den;
            }
         }
      }

      runTime += tim.user();
      // cout << "Runtime " << runTime;

      delete cm;

      return 0;
   }



   Int ZernikeCalc::zernikeTerm(int m, int n, const Vector<float> *xCoords,
         const Vector<float> *yCoords, int xSize, int ySize, Vector<double> *zTerm)
   {
      cout << "zernikeTerm " << endl;

      int totpt = xSize * ySize;
      Vector<double> phi(totpt);
      Vector<double> R(totpt);

      fill(R.begin(), R.end(), 0);

      if ((n-m) % 2 != 0)
         return 0;


      for (int ii = 0; ii < xSize; ii++) {
         for(int jj = 0; jj < ySize; jj++) {
            int index = ii*ySize + jj;
            phi[index] = atan2((*yCoords)[index], (*xCoords)[index]);
         }
      }

      int fac = 1;
      if (n % 2 == 0) {
         if (n != 0) {
            fac = -1;
         }
      }

      int nm = m < 1 ? -m : m;
      rcoeff(nm, n, xCoords, yCoords, xSize, ySize, &R);

      for (int ii = 0; ii < xSize; ii++) {
         for(int jj = 0; jj < ySize; jj++) {
            int index = ii*ySize + jj;

            if (m > 0){
               (*zTerm)[index] = fac * R[index] * cos((double)m*phi[index]);
            }
            else if (m < 0){
               (*zTerm)[index] = fac * R[index] * sin(-(double)m*phi[index]);
            }
            else {
               (*zTerm)[index] = fac * R[index];
            }
         }
      }

      return 0;
   }


   Int ZernikeCalc::fillAperture(Vector<double> ampR, Vector<double> ampI,
         Vector<int> m, Vector<int> n, const Vector<float> *xCoords,
         const Vector<float> *yCoords, int xSize, int ySize, Array<Complex> *aperture,
         IPosition shape)
   {
      cout << "Entered fillAperture" << endl;

      int totpt = xSize * ySize;
      Timer tim;
      double runTime = 0;
      Vector<double> zTerm(totpt);
      cout<<"Aperture shape in fillAperture before resize: " << aperture->shape()<<endl;
      aperture->resize(shape);
      cout<<"Aperture shape in fillAperture after resize: " << aperture->shape()<<endl;
      if ((ampR.size() != m.size()) && (m.size() != n.size())) {
         throw length_error("amp, m, and n vectors should be identical length");
      }

      IPosition idx(4,0,0,0,0);

      //int Nth
      //#ifdef _OPENMP
      //Nth=max(omp_get_max_threads()-2,1);
      //#endif
      //#if GCC44x
      //#pragma omp parallel default(none) firstprivate(idx, tt)  private(ii) shared(aperture, zTerm) num_threads(Nth)
      //#else
      //#pragma omp parallel default(none) firstprivate(Ex, Ey, nx, ny, localWhichPoln)  private(i,j) shared(ap, a, p, L0) num_threads(Nth)
      //#endif
      for(uint tt = 0; tt < ampR.size(); tt++) 
	{
	 
	 tim.mark();
         cout << "Entered amp loop " << endl;

         fill(zTerm.begin(), zTerm.end(), 0);

         if ((ampR[tt] == 0) && (ampI[tt] == 0))
            continue;

         zernikeTerm(m[tt], n[tt], xCoords, yCoords, xSize, ySize, &zTerm);
         Complex az;
         #pragma omp parallel for

         for(int ii=0; ii < shape(3); ii++) 
	   {

            for(int ij=0; ij < shape(2); ij++) 
	      {


               for(int ik=0; ik < shape(1); ik++) 
		 {

                  for(int il=0; il < shape(0); il++) 
		    {

		      int idx2d = ik*shape(0) + il;
		      // cout << il << " " << ik << " " << ij << " " << ii << " " << idx2d << " " << tt << endl;
		      az = Complex(ampR[tt]*zTerm[idx2d], ampI[tt]*zTerm[idx2d]);
		      // (*aperture)[il][ik][ij][ii] =  (*aperture)[il][ik][ij][ii]  + az;
		      (*aperture)[ii][ij][ik][il] =  (*aperture)[ii][ij][ik][il]  + az;

		    }
		 }


	      }
	   }
 	 runTime += tim.real();
	 cerr<< "RunTime per plane in realtime is : "<<runTime << endl;
      }

      return 0;
   }


   Int ZernikeCalc::computePixelValues(int nx, int ny,
         Vector<float> *xCoords, Vector<float> *yCoords)
   {
      float dx, dy;

      // 2 is the total interval across which the Zernike is defined,
      // i.e., from (-1, 1).
      dx = 2./nx;
      dy = 2./ny;

      // This effectively replicates numpy.meshgrid
      for(int xx = 0; xx < nx; xx++) {
         for(int yy = 0; yy < ny; yy++){
            int index = xx*ny + yy;

            (*xCoords)[index] = -1 + xx*dx;
            (*yCoords)[index] = -1 + yy*dy;
         }
      }

      return 0;
   }


   /* buildApertureZ contructs the aperture image within ApertureCalcParams,
    * i.e., ap->aperture. The meat of the computation sits within
    * calculateApertureZ, which reads from a text file that contains the Zernike
    * powers as a function of frequency and polarization, and fills the
    * appropriate plane in ap->aperture
    */

   Int ZernikeCalc::buildApertureZ(ApertureCalcParams *ap) {
      int nx, ny, os, totpt;
      double freq;
      os = ap->oversamp;
      nx = ap->nx;//*os;
      ny = ap->ny;//*os;
      freq = ap->freq;

      totpt = nx*ny;

      float deltax, deltay;
      Vector<float> xCoords(totpt);
      Vector<float> yCoords(totpt);

      computePixelValues(nx, ny, &xCoords, &yCoords);

      FILE *fptr;
      fptr = fopen("~/casa/casa/VLA_Lband_ant12_LL_zcoeffs.csv", "r");

      calculateApertureZ(ap, nx, ny, &xCoords, &yCoords, fptr);

      //      fclose(fptr);

      return 0;

   }


   Int ZernikeCalc::readCoeffsFile(FILE *fptr, int pol, float freq, Vector<float> &mVal, Vector<float> &nVal,
         Vector<float> &ampReal, Vector<float> &ampImag)
   {
      rewind(fptr);
      // Count number of lines which are relevant
      int nline = 0;

      //while()

      return 0;
   }


   Int ZernikeCalc::calculateApertureZ(ApertureCalcParams *ap, int nx, int ny, const Vector<float> *xCoords,
         const Vector<float> *yCoords, FILE *fptr)
   {
      int totpt = nx*ny;

      /* Write function to sum individual Zernike surfaces with the
       * appropriate amplitudes */

      Vector<double> ampR(1);
      Vector<double> ampI(1);
      Vector<int> n (1);
      Vector<int> m (1);

      fill(ampR.begin(), ampR.end(), 1);
      fill(ampI.begin(), ampI.end(), 1);

      n[0] = 3;
      //n[1] = 1;
      //n[2] = 1;
      //n[3] = 2;
      //n[4] = 2;
      //n[5] = 2;

      m[0] = 1;
      //m[1] = -1;
      //m[2] = 1;
      //m[3] = -2;
      //m[4] = 0;
      //m[5] = 2;

      //m[0] = -2;
      //m[1] = -1;
      //m[2] = 1;

      Vector<double> zSurfReal(totpt);
      Vector<double> zSurfImag(totpt);

      IPosition shape(ap->aperture->shape());
      Array<Complex> tmpImg(shape);
      fillAperture(ampR, ampI, m, n, xCoords, yCoords, nx, ny, &tmpImg, shape);

      ap->aperture->put(tmpImg);

      cout << "Done" << endl;

      return 0;
   }
};
