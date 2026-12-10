//# WTerm.cc: implementation of WTerm
//# Copyright (C) 2007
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
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$
#include <synthesis/TransformMachines2/WTerm.h>
#include <synthesis/TransformMachines/SynthesisMath.h>
#ifdef _OPENMP
#include <omp.h>
#endif


using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN
  using namespace refim;
  void WTerm::applySky(Matrix<Complex>& screen, 
		       const Vector<double>& sampling,
		       const double wValue,
		       const int inner)
  {
    int convSize = screen.shape()(0);
    double twoPiW=2.0*M_PI*double(wValue);
#ifdef _OPENMP
    int Nth=max(omp_get_max_threads()-2,1);
#endif

    if (!isNoOp())
      {
	for (int iy=-inner/2;iy<inner/2;iy++) 
	  {
	    double m=sampling(1)*double(iy);
	    double msq=m*m;
#ifdef _OPENMP
//#pragma omp parallel default(none) firstprivate(msq,iy) shared(screen, sampling, twoPiW,convSize) num_threads(Nth)
#pragma omp parallel firstprivate(msq,iy) shared(twoPiW,convSize) num_threads(Nth)
#endif
    {
#ifdef _OPENMP
#pragma omp for
#endif
	    for (int ix=-inner/2;ix<inner/2;ix++) 
	      {
		double l=sampling(0)*double(ix);
		double rsq=l*l+msq;
		if(rsq<1.0) 
		  {
		    double phase=twoPiW*(sqrt(1.0-rsq)-1.0), sp, cp;
		    SINCOS(phase, sp, cp);
		    screen(ix+convSize/2,iy+convSize/2)*=Complex(cp, sp);
		  }
	      }
    }
	  }
      }
  }

  void WTerm::applySky(Matrix<Complex>& screen, 
		       const int wPixel, 
		       const Vector<double>& sampling,
		       const double wScale,
		       const int inner)
  {
    //UNUSED: Int convSize = screen.shape()(0);
    if(wPixel>0) 
      {
	double wValue=(wPixel*wPixel)/wScale;
	applySky(screen, sampling, wValue, inner);
      }
  }
};
