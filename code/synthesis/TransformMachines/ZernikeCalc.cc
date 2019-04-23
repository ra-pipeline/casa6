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



   Vector<double> ZernikeCalc::rcoeff(int m, int n, const Vector<float> &xcoords,
               const Vector<float> &ycoords, int xsize, int ysize)
   {
      int totpt = xsize * ysize;

      Vector<double> rho(totpt);
      Vector<double> R(totpt);

      fill(R.begin(), R.end(), 0);

      if (abs(n-m) % 2) {
         return R;
      }

      Combinatorics *cm;
      cm = new Combinatorics;

      for (int ii = 0; ii < xsize; ii++) {
         for(int jj = 0; jj < ysize; jj++) {
            int index = ii*ysize + jj;
            rho[index] = sqrt(xcoords[index]*xcoords[index] +\
                  ycoords[index]*ycoords[index]);

         }
      }

      // Scale such that limits are -1 -> 1
      double maxr = *max_element(rho.begin(), rho.end());

      for (int ii = 0; ii < xsize; ii++) {
         for(int jj = 0; jj < ysize; jj++) {
            int index = ii*ysize + jj;
            rho[index] /= maxr;
         }
      }


      int lim = (int)((n-m)/2) + 1;
      for (int ii = 0; ii < xsize; ii++) {
         for(int jj = 0; jj < ysize; jj++) {
            int index = ii*ysize + jj;

            for(int ll = 0; ll < lim; ll++) {
               double num = pow(rho[index], n-(2*ll)) * pow(-1.0,ll) * cm->factorial(n-ll);
               double den = cm->factorial(ll) * cm->factorial((int)((n+m)/2)-ll) * cm->factorial((int)((n-m)/2)-ll);

               R[index] += num/den;
            }
         }
      }

      delete cm;
      return R;
   }



   Vector<double> ZernikeCalc::ZernikeTerm(int m, int n, const Vector<float> &xcoords,
         const Vector<float> &ycoords, int xsize, int ysize)
   {
      int totpt = xsize * ysize;
      Vector<double> phi(totpt);
      Vector<double> R(totpt);

      fill(R.begin(), R.end(), 0);

      if ((n-m) % 2 != 0)
         return R;


      for (int ii = 0; ii < xsize; ii++) {
         for(int jj = 0; jj < ysize; jj++) {
            int index = ii*ysize + jj;
            phi[index] = atan2(ycoords[index], xcoords[index]);
         }
      }

      int fac = 1;
      if (n % 2 == 0) {
         if (n != 0) {
            fac = -1;
         }
      }

      Vector<double> zernike(totpt);

      int nm = m < 1 ? -m : m;
      R = rcoeff(nm, n, xcoords, ycoords, xsize, ysize);

      for (int ii = 0; ii < xsize; ii++) {
         for(int jj = 0; jj < ysize; jj++) {
            int index = ii*ysize + jj;

            if (m > 0){
               zernike[index] = (double)fac * R[index] * cos((double)m*phi[index]);
            }
            else if (m < 0){
               zernike[index] = (double)fac * R[index] * sin(-(double)m*phi[index]);
            }
            else {
               zernike[index] = (double)fac * R[index];
            }
         }
      }

      return zernike;
   }


   Vector<double> ZernikeCalc::ZernikeSurf(Vector<double> amp, Vector<int> m,
         Vector<int> n, const Vector<float> &xcoords, const Vector<float>
         &ycoords, int xsize, int ysize)
   {
      int totpt = xsize * ysize;
      Vector<double> surf(totpt);
      Vector<double> zernike_term(totpt);
      fill(surf.begin(), surf.end(), 0);

      if ((amp.size() != m.size()) && (m.size() != n.size())) {
         throw length_error("amp, m, and n vectors should be identical length");
      }

      for(uint ii = 0; ii < amp.size(); ii++) {
         fill(zernike_term.begin(), zernike_term.end(), 0);

         if (amp[ii] == 0)
            continue;

         zernike_term = ZernikeTerm(m[ii], n[ii], xcoords, ycoords, xsize, ysize);

         for(int tt = 0; tt < totpt; tt++){
            surf[tt] += amp[ii] * zernike_term[tt];
         }
      }

      return surf;
   }


   Int ZernikeCalc::calculateApertureZ(ApertureCalcParams *ap) {
      cerr << "In calculateApertureZ" << endl;
      int nx, ny, os, totpt;
      double freq;
      os = ap->oversamp;
      nx = ap->nx*os;
      ny = ap->ny*os;
      freq = ap->freq;

      totpt = nx*ny;

      float deltax, deltay;
      Vector<float> xcoords(totpt);
      Vector<float> ycoords(totpt);

      // 2 is the total interval across which the Zernike is defined,
      // i.e., from (-1, 1).
      deltax = 2./nx;
      deltay = 2./ny;

      // This effectively replicates numpy.meshgrid
      for(int xx = 0; xx < nx; xx++) {
         for(int yy = 0; yy < ny; yy++){
            int index = xx*ny + yy;

            xcoords[index] = -1 + xx*deltax;
            ycoords[index] = -1 + yy*deltay;
         }
      }

      /* Write function to sum individual Zernike surfaces with the
       * appropriate amplitudes */

      Vector<double> amp(1);
      Vector<int> n (1);
      Vector<int> m (1);

      for(int ii = 0; ii < amp.size(); ii++)
         amp[ii] = 1;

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

      Vector<double> zernike_surf(totpt);
      zernike_surf = ZernikeSurf(amp, m, n, xcoords, ycoords, nx, ny);

      cout << "Done" << endl;

      //exit(0);

      IPosition shape(ap->aperture->shape());

      //Array<Complex> tmpimg(shape);

      //ap->aperture->get(tmpimg);


      return 0;
   }
};
