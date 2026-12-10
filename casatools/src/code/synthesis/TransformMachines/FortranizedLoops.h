// -*- C++ -*-
//# FortranizedLoops.h: Forward decleration of FORTRAN functions
//# with the gridding/de-gridding inner loops.
//# Copyright (C) 1997,1998,1999,2000,2001,2002,2003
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
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$
namespace casa{
  extern "C" 
  {
    void faccumulatetogrid_(casacore::Complex *grid, casacore::Complex *CF, 
			    casacore::Complex *nvalue, double *wVal, 
			    int *scaledSupport, float *scaledSampling,
			    double *off, int *convOrigin, int *cfShape, int *loc,
			    int *igrdpos, double *sinDPA, double *cosDPA,
			    int *finitePointingOffset,
			    int *doPSFOnly,
			    casacore::Complex *norm,
			    casacore::Complex *phaseGrad,
			    int *imNX, int *imNY, int *imNP, int *imNC,
			    int *cfNX, int *cfNY, int *cfNP, int *cfNC,
			    int *phNX, int *phNY);
    void dfaccumulatetogrid_(casacore::DComplex *grid, casacore::Complex *CF, 
			    casacore::Complex *nvalue, double *wVal, 
			    int *scaledSupport, float *scaledSampling,
			    double *off, int *convOrigin, int *cfShape, int *loc,
			    int *igrdpos, double *sinDPA, double *cosDPA,
			    int *finitePointingOffset,
			    int *doPSFOnly,
			    casacore::Complex *norm,
			    casacore::Complex *phaseGrad,
			    int *imNX, int *imNY, int *imNP, int *imNC,
			    int *cfNX, int *cfNY, int *cfNP, int *cfNC,
			    int *phNX, int *phNY);
    void faccumulatefromgrid_(casacore::Complex *nvalue,casacore::Complex *norm,
			      const casacore::Complex *grid, casacore::Complex *CF, 
			      double *wVal, 
			      int *scaledSupport, float *scaledSampling,
			      double *off, int *convOrigin, int *cfShape, int *loc,
			      int *igrdpos, double *sinDPA, double *cosDPA,
			      int *finitePointingOffset,
			      casacore::Complex *phaseGrad,
			      casacore::Complex *phasor,
			      int *imNX, int *imNY, int *imNP, int *imNC,
			      int *cfNX, int *cfNY, int *cfNP, int *cfNC,
			      int *phNX, int *phNY);
  };
}
