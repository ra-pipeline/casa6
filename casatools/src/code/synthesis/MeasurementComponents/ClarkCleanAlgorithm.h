//# ClarkCleanAlgorithm.h: parallel Clark CLEAN algorithm
//# Copyright (C) 1996,1997,1998,1999,2000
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

#ifndef SYNTHESIS_CLARKCLEANALGORITHM_H
#define SYNTHESIS_CLARKCLEANALGORITHM_H

#include <string>

//# Includes
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/lattices/Lattices/PagedArray.h>
#include <synthesis/Parallel/Algorithm.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class ClarkCleanAlgorithm : public Algorithm {
 public:
  // Default constructor and destructor
  ClarkCleanAlgorithm();
  ~ClarkCleanAlgorithm();

  // Get the input data and parameters from the controller
  void get();

  // Return the results to the controller
  void put();

  // Return the name of the algorithm
  std::string &name();

 private:
  // Local copies of the data and input parameters
  casacore::PagedArray<float> *model_sl_p;
  casacore::Array<float>      residual_sl;
  casacore::Array<float>      psf_sf;
  casacore::Array<float>      mask;
  float        gain;
  float        threshold;
  int          numberIterations;
  int          chan;
  int          nchan;
  std::string       myName;
  int cache_p;

  // Do the Clark CLEAN on the assigned data
  void task();
};


} //# NAMESPACE CASA - END

#endif






