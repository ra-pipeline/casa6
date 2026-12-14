//# PTransport.h: Base class for parallel data transport models
//# Copyright (C) 1998,1999,2000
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
//#
//# $Id$

#ifndef SYNTHESIS_PTRANSPORT_H
#define SYNTHESIS_PTRANSPORT_H

#include <string>

//# Includes
#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Containers/Block.h>

namespace casacore{

class Record;

}

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary>
// Interface / Base class for parallel data transport models
// </summary>

// <use visibility=local>   or   <use visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> SomeClass
//   <li> SomeOtherClass
//   <li> some concept
// </prerequisite>
//
// <etymology>
// </etymology>
//
// <synopsis>
// </synopsis>
//
// <example>
// </example>
//
// <motivation>
// </motivation>
//
//
//# <todo asof="yyyy/mm/dd">
//#   <li> add this feature
//#   <li> fix this bug
//#   <li> start discussion of this possible extension
//# </todo>


class PTransport {
 public:
  // Default constructor and destructor
  PTransport() : numprocs(0), myCpu(0), aWorker(0), aTag(0) {};
  virtual ~PTransport() {}

  // Return the number of processes
  int numThreads() {return numprocs;};

  // Return the current process rank
  int cpu() {return myCpu;}

  // Set the properties of the current connection including
  // source/destination and message tag.
  int connect(int i) {aWorker=i; return i;}
  void connectAnySource() {aWorker=anySource(); return;};
  void connectToController() {aWorker=controllerRank(); return;};
  void setTag(int tag) {aTag=tag; return;};
  void setAnyTag() {aTag=anyTag(); return;};
  
  // Status functions for worker/controller designation
  bool isController() {return (cpu()==controllerRank());};
  bool isWorker() {return (cpu()!=controllerRank());};
  
  // Default source and message tag values
  virtual int anyTag() = 0;
  virtual int anySource() = 0;
  
  // Define the rank of the controller process
  virtual int controllerRank() = 0;
  
  // Get and put functions on the parallel data transport layer
  virtual int put(const casacore::Array<float> &) = 0;
  virtual int put(const casacore::Array<double> &) = 0;
  virtual int put(const casacore::Array<casacore::Complex> &) = 0;
  virtual int put(const casacore::Array<casacore::DComplex> &) = 0;
  virtual int put(const casacore::Array<int> &) = 0;
  virtual int put(const float &) = 0;
  virtual int put(const double &) = 0;
  virtual int put(const casacore::Complex &) = 0;
  virtual int put(const casacore::DComplex &) = 0;
  virtual int put(const int &) = 0;
  virtual int put(const std::string &) = 0;
  virtual int put(const bool &) = 0;
  virtual int put(const casacore::Record &) = 0;

  virtual int get(casacore::Array<float> &) = 0;
  virtual int get(casacore::Array<double> &) = 0;
  virtual int get(casacore::Array<casacore::Complex> &) = 0;
  virtual int get(casacore::Array<casacore::DComplex> &) = 0;
  virtual int get(casacore::Array<int> &) = 0;
  virtual int get(float &) = 0;
  virtual int get(double &) = 0;
  virtual int get(casacore::Complex &) = 0;
  virtual int get(casacore::DComplex &) = 0;
  virtual int get(int &) = 0;
  virtual int get(std::string &) = 0;
  virtual int get(bool &) = 0;
  virtual int get(casacore::Record &) = 0;
  //check if MPI layer has been finalized
  virtual bool isFinalized()=0;
 protected: 
  // Number of processes
  int numprocs;
  
  // Rank of current process
  int myCpu;
   
  // Current source or destination process
  int aWorker;

  // Current message tag
  int aTag;

  bool debug_p = false;
};

} //# NAMESPACE CASA - END

#endif


