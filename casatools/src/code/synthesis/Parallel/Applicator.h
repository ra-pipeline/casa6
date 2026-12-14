//# Applicator.h: interface to parallelization infrastructure
//# Copyright (C) 1999,2000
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

#ifndef SYNTHESIS_APPLICATOR_H
#define SYNTHESIS_APPLICATOR_H

#include <string>

//# Includes

#include <map>
#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/lattices/Lattices/Lattice.h>
#include <casacore/casa/Containers/Record.h>
#include <synthesis/Parallel/PTransport.h>

namespace casa { //# NAMESPACE CASA - BEGIN

//# Forward Declarations
class Algorithm;

// <summary>
// Class which provides an interface to the parallelization infrastructure
// </summary>

// <use visibility=local>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> Algorithm
//   <li> PTransport
// </prerequisite>
//
// <etymology>
// Applies or controls the execution of parallelized algorithms.
// </etymology>
//
// <synopsis>
// The Applicator class provides the interface to parallel communication.
// It holds the parallel transport layer, and controls the execution of
// parallelized algorithms.
// </synopsis>
//
// <example>
// </example>
//
// <motivation>
// To provide a simple programming interface to parallelization, and
// to encapsulate the transport layer and parallel process control.
// </motivation>
//
//# <thrown>
//#    <li>
//#    <li>
//# </thrown>
//
//# <todo asof="1999/12/21">
//#   <li> Document
//# </todo>


class Applicator {
 public:
  // Enum to define the process status table
  enum Status {FREE, ASSIGNED};

  // Recognized signals
  enum Signals {STOP = 0, DONE = -1};

  // Default constructor, and destructor
  Applicator();
  ~Applicator();

  // Initialization (includes parallel transport initialization)
  void init(int argc, char *argv[]);
  void initThreads(int argc, char *argv[]);
  void initThreads();
  // release workers from loop
  void destroyThreads();
  // tells you if initThreads(argc,  argv) version has been called already
  // MPI does not like more than 1 call to MPI_Init or MPI_InitThread
  bool initialized();
  // define an Algorithm if we need too; takes ownership of the alg pointer
  void defineAlgorithm(Algorithm *);

  // Status functions to indicate whether this Applicator is
  // executing as a controller or worker process
  bool isController();
  bool isWorker();

  // true if executing serially
  bool isSerial() {return serial;};

  // Return the number of processes
  int numProcs() {return nProcs;};

  // Assign the next free worker process to a specified Algorithm
  bool nextAvailProcess(Algorithm &a, int &rank);

  // Return the rank of the next process to complete the specified Algorithm
  int nextProcessDone(Algorithm &a, bool &allDone);

  // Signal that a worker process is done
  void done();

  // Execute an algorithm directly
  void apply(Algorithm &a);

  // Put and get methods to be executed on the parallel transport layer
  int put(const casacore::Array<float> &an) {return comm->put(an);};
  int put(const casacore::Array<double> &an) {return comm->put(an);};
  int put(const casacore::Array<int> &an) {return comm->put(an);};
  int put(const casacore::Array<casacore::Complex> &an) {return comm->put(an);};
  int put(const casacore::Array<casacore::DComplex> &an) {return comm->put(an);};
  int put(const float &n) {return comm->put(n);};
  int put(const casacore::Complex &n) {return comm->put(n);};
  int put(const casacore::DComplex &n) {return comm->put(n);};
  int put(const double &n) {return comm->put(n);};
  int put(const int &n) {return comm->put(n);};
  int put(const bool &b) {return comm->put(b);};
  int put(const std::string &s) {return comm->put(s);};
  int put(const casacore::Record &r) {return comm->put(r);};

  int get(casacore::Array<float> &an) {return comm->get(an);};
  int get(casacore::Array<double> &an) {return comm->get(an);};
  int get(casacore::Array<casacore::Complex> &an) {return comm->get(an);};
  int get(casacore::Array<casacore::DComplex> &an) {return comm->get(an);};
  int get(casacore::Array<int> &an) {return comm->get(an);};
  int get(float &n) {return comm->get(n);};
  int get(double &n) {return comm->get(n);};
  int get(casacore::Complex &n) {return comm->get(n);};
  int get(casacore::DComplex &n) {return comm->get(n);};
  int get(int &n) {return comm->get(n);};
  int get(bool &b) {return comm->get(b);};
  int get(std::string &s) {return comm->get(s);};
  int get(casacore::Record &r) {return comm->get(r);};

 private:
  // Pointer to the parallel transport
  PTransport *comm;

  // casacore::Map of known algorithm names and id.'s
  std::map<std::string, int> algorithmIds;
  std::map<int, Algorithm*> knownAlgorithms;

  // ID for the last Algorithm defined.
  int LastID;

  // true if no more processes are free
  bool usedAllThreads;

  // true if executing in serial
  bool serial;

  // Number of processes
  int nProcs;

  // Process status list
  casacore::Vector<int> procStatus;

  // Executed by worker process waiting for an assigned task
  void loop();

  // Fill algorithm map
  void defineAlgorithms();

  // Utility functions for the current list of processes, and their status
  void setupProcStatus();
  int findFreeProc(bool &lastOne);

  bool debug_p = false;
  bool initialized_p;
  int donesig_p; //have to keep in context in serial case
};


} //# NAMESPACE CASA - END

#endif




