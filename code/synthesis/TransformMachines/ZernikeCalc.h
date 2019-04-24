//# ZernikeCalc.h: Definition for ZernikeCalc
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

#ifndef SYNTHESIS_ZERNIKECALC_H
#define SYNTHESIS_ZERNIKECALC_H

#include <synthesis/TransformMachines/BeamCalc.h>
#include <casa/OS/Timer.h>
#include <boost/math/special_functions/factorials.hpp>

using namespace std;
using namespace casacore;
namespace casa{

   class ZernikeCalc : public BeamCalc
   {
      public:

         // This is a SINGLETON class
         static ZernikeCalc* Instance();

         ~ZernikeCalc() {}
         ZernikeCalc() {}

         //Int calculateApertureZ(ApertureCalcParams *ap);
         Int calculateApertureZ(ApertureCalcParams *ap, int nx, int ny, const Vector<float> *xCoords,
                                                            const Vector<float> *yCoords, FILE *fptr);
         Int buildApertureZ(ApertureCalcParams *ap);


         Int fillAperture(Vector<double> ampR, Vector<double> ampI,
                              Vector<int> m, Vector<int> n, const Vector<float> *xCoords,
                              const Vector<float> *yCoords, int xSize, int ySize, Array<Complex> *aperture,
                              IPosition shape);

      private:
         Int rcoeff(const int m, const int n, const Vector<float> *xCoords,
                           const Vector<float> *yCoords, int xSize, int ySize, Vector<double> *R);

         Int zernikeTerm(int m, int n, const Vector<float> *xCoords,
                              const Vector<float> *yCoords, int xSize, int ySize, Vector<double> *zTerm);

         Int computePixelValues(int nx, int ny, Vector<float> *xCoords, Vector<float> *yCoords);
         Int readCoeffsFile(FILE *fptr, int pol, float freq, Vector<float> &mVal, Vector<float> &nVal,
                                                            Vector<float> &ampReal, Vector<float> &ampImag);

         static ZernikeCalc* instance_p;
   };
};

#endif
