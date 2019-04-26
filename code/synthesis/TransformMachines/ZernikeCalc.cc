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
      // XXX TODO convert R to a 2D vector of vectors to be consistent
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

            if (sqrt(fastPow((ii -xSize/2),2)+ fastPow((jj-ySize/2.),2)) > xSize/2.) {
              rho[index] = 0;
              continue;
            }

            rho[index] /= maxr;

         }
      }


      int lim = (int)((n-m)/2) + 1;
      double num = 0, den = 0, num2 = 0;

      Int Nth=1;
#ifdef _OPENMP
      Nth=max(omp_get_max_threads()-2,1);
#endif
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

      delete cm;

      return 0;
   }



   Int ZernikeCalc::zernikeTerm(Vector<int> *m, Vector<int> *n, Vector<double> *ampR, Vector<double> *ampI,
         const Vector<float> *xCoords, const Vector<float> *yCoords, int xSize, int ySize,
         Vector< Vector<Complex> > *zTerm)
   {
      cout << "zernikeTerm " << endl;

      int totpt = xSize * ySize;
      Vector<double> phi(totpt);
      Vector<double> R(totpt);

      fill(R.begin(), R.end(), 0);

      for (int ii = 0; ii < xSize; ii++) {
         for(int jj = 0; jj < ySize; jj++) {
            int index = ii*ySize + jj;
            phi[index] = atan2((*yCoords)[index], (*xCoords)[index]);
            (*zTerm)[ii][jj] = 0;
         }
      }

      for(int tt = 0; tt < ampR->size(); tt++) {
         if (((*n)[tt]-(*m)[tt]) % 2 != 0)
            return 0;

         int fac = 1;
         if ((*n)[tt] % 2 == 0) {
            if ((*n)[tt] != 0) {
               fac = -1;
            }
         }

         int nm = (*m)[tt] < 1 ? -(*m)[tt] : (*m)[tt];
         rcoeff(nm, (*n)[tt], xCoords, yCoords, xSize, ySize, &R);

         double tmpzern;

#pragma omp parallel for
         for (int ii = 0; ii < xSize; ii++) {
            for(int jj = 0; jj < ySize; jj++) {
               int index = ii*ySize + jj;
               if (R[index] == 0)
                  continue;

               if ((*m)[tt] > 0){
                  tmpzern = fac * R[index] * cos((*m)[tt]*phi[index]);
                  //(*zTerm)[ii][jj] = fac * R[index] * cos((double)m*phi[index]);
               }
               else if ((*m)[tt] < 0){
                  tmpzern = fac * R[index] * sin(-(*m)[tt]*phi[index]);
                  //(*zTerm)[ii][jj] = fac * R[index] * sin(-(double)m*phi[index]);
               }
               else {
                  tmpzern = fac * R[index];
                  //(*zTerm)[ii][jj] = fac * R[index];
               }

               (*zTerm)[ii][jj] += Complex((*ampR)[tt]*tmpzern, (*ampI)[tt]*tmpzern);
            }
         }
      }

      return 0;
   }


   Int ZernikeCalc::fillAperture(Vector<double> *ampR, Vector<double> *ampI,
         Vector<int> *m, Vector<int> *n, const Vector<float> *xCoords,
         const Vector<float> *yCoords, ApertureCalcParams *ap)
   {

      IPosition shape(ap->aperture->shape());
      Array<Complex> tmpImg(shape);
      ap->aperture->get(&tmpImg);

      int xSize = ap->nx;
      int ySize = ap->ny;

      cout << "fillAperture xSize " << xSize << " ySize " << ySize << endl;
      cout << "ap oversamp " << ap->oversamp << endl;
      cout << "ap dx " << ap->dx << " ap dy " << ap->dy << endl;
      cout << "ap nx " << ap->nx << " ap ny " << ap->ny << endl;

      Timer tim;
      Vector< Vector<Complex> > zTerm(ap->nx, Vector<Complex>(ap->ny,0));

      if ((ampR->size() != m->size()) && (m->size() != n->size())) {
         throw length_error("amp, m, and n vectors should be identical length");
      }

      tim.mark();
      zernikeTerm(m, n, ampR, ampI, xCoords, yCoords, xSize, ySize, &zTerm);
      cout << "Time taken to generate zernike surface " << tim.real() << endl;

      // Trim the size of zTerm to be the smallest bounding box around the
      // aperture
      xSize = round((ap->nx * ap->dx * ap->oversamp) / VLA_L0.antDia);
      ySize = round((ap->ny * ap->dy * ap->oversamp) / VLA_L0.antDia);
      cout << "xSize : "<<xSize << " ySize : "<<ySize <<endl;
      tim.mark();
#pragma omp parallel for schedule(dynamic)
      for(int ii=0; ii < shape(3); ii++) {
         for(int ij=0; ij < shape(2); ij++) {

            for(int ik=(ap->ny-ySize)/2; ik < (ap->ny + ySize)/2; ik++) {
#pragma omp simd
               for(int il=(ap->nx-xSize)/2; il < (ap->nx + xSize)/2; il++) {
                 // cout << "ik " << ik << " il " << il << endl;
                 // cout << "tmpimg shape " << tmpImg.shape()  << endl;
                 // cout << "zterm shape " << zTerm.shape()  << endl;

                  tmpImg[ii][ij][ik][il] =  tmpImg[ii][ij][ik][il]  + zTerm[ik][il];

                  //cout << "tmpImg " << tmpImg[ii][ij][ik][il] << endl;
               }
            }
         }
      }

      cout << "Time taken to fill aperture " << tim.real() << endl;

      ap->aperture->put(tmpImg);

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


   Int ZernikeCalc::calculateApertureZ(ApertureCalcParams *ap, int nx, int ny, const Vector<float> *xCoords,
				       const Vector<float> *yCoords, FILE *fptr, int inStokes)
   {
      int totpt = nx*ny;

      /* Write function to sum individual Zernike surfaces with the
       * appropriate amplitudes */
      int size = sizeof(VLA_R0.ampR)/sizeof(VLA_R0.ampR[0]);
      Vector<double> ampR(size);
      Vector<double> ampI(size);
      Vector<int> m(size);
      Vector<int> n(size);

      if (inStokes == Stokes::RR) 
	{
          // The VLA_?? struct has arrays, convert to vectors since rest of the code
	  // expects vectors. Each vector is small so this is cheap
	  int size = sizeof(VLA_R0.ampR)/sizeof(VLA_R0.ampR[0]);

#pragma omp simd
	  for(int ii = 0; ii < size; ii++) {
	    ampR[ii] = VLA_R0.ampR[ii];
	    ampI[ii] = VLA_R0.ampI[ii];
	    m[ii] = VLA_R0.m[ii];
	    n[ii] = VLA_R0.n[ii];
	  }

	}

      else if (inStokes == Stokes::LL) 
	{
          // The VLA_?? struct has arrays, convert to vectors since rest of the code
	  // expects vectors. Each vector is small so this is cheap
	  int size = sizeof(VLA_L0.ampR)/sizeof(VLA_L0.ampR[0]);

#pragma omp simd
	  for(int ii = 0; ii < size; ii++) {
	    ampR[ii] = VLA_L0.ampR[ii];
	    ampI[ii] = VLA_L0.ampI[ii];
	    m[ii] = VLA_L0.m[ii];
	    n[ii] = VLA_L0.n[ii];
	  }

	}

      //Vector<double> ampR(VLA_L0.ampR, VLA_L0.ampR + size);
      //Vector<double> ampI(VLA_L0.ampI, VLA_L0.ampI + size);
      //Vector<double> m(VLA_L0.m, VLA_L0.m + size);
      //Vector<double> n(VLA_L0.n, VLA_L0.n + size);

      //Vector<double> ampR(begin(VLA_L0.ampR), end(VLA_L0.ampR));
      //Vector<double> ampI(begin(VLA_L0.ampI), end(VLA_L0.ampI));
      //Vector<int> m(begin(VLA_L0.m), end(VLA_L0.m));
      //Vector<int> n(begin(VLA_L0.n), end(VLA_L0.n));

      fillAperture(&ampR, &ampI, &m, &n, xCoords, yCoords, ap);


      return 0;
   }

   /* buildApertureZ contructs the aperture image within ApertureCalcParams,
    * i.e., ap->aperture. The meat of the computation sits within
    * calculateApertureZ, which reads from a text file that contains the Zernike
    * powers as a function of frequency and polarization, and fills the
    * appropriate plane in ap->aperture
    */

  Int ZernikeCalc::buildApertureZ(ApertureCalcParams *ap, int inStokes) {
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

      calculateApertureZ(ap, nx, ny, &xCoords, &yCoords, fptr, inStokes);

      //      fclose(fptr);

      return 0;

   }


};
