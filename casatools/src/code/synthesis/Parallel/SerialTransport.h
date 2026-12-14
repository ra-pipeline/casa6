//# SerialTransport.h: simple/default transport model implemented as a simple queue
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

#ifndef SYNTHESIS_SERIALTRANSPORT_H
#define SYNTHESIS_SERIALTRANSPORT_H

#include <string>

#include <synthesis/Parallel/PTransport.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary>
// Serial casacore::Data Transport Model
// </summary>

// <use visibility=local>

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

// SerialTransport is your basic no-op.  We're just passing the pointers
// to avoid unnecessary data copying.

class SerialTransport : public PTransport {
 public:
  // Default constructor and destructor
  SerialTransport();
  virtual ~SerialTransport(){}

  // Default source and message tag values
  virtual int anyTag() {return -1;};
  virtual int anySource() {return -1;};
  
  // Define the rank of the controller process
  virtual int controllerRank() {return 0;};

  // Get and put functions on the data transport layer
  virtual int put(const casacore::Array<float> &);
  virtual int put(const casacore::Array<double> &);
  virtual int put(const casacore::Array<casacore::Complex> &);
  virtual int put(const casacore::Array<casacore::DComplex> &);
  virtual int put(const casacore::Array<int> &);
  virtual int put(const float &);
  virtual int put(const double &);
  virtual int put(const casacore::Complex &);
  virtual int put(const casacore::DComplex &);
  virtual int put(const int &);
  virtual int put(const std::string &);
  virtual int put(const bool &);
  virtual int put(const casacore::Record &);

  virtual int get(casacore::Array<float> &);
  virtual int get(casacore::Array<double> &);
  virtual int get(casacore::Array<casacore::Complex> &);
  virtual int get(casacore::Array<casacore::DComplex> &);
  virtual int get(casacore::Array<int> &);
  virtual int get(float &);
  virtual int get(double &);
  virtual int get(casacore::Complex &);
  virtual int get(casacore::DComplex &);
  virtual int get(int &);
  virtual int get(std::string &);
  virtual int get(bool &);
  virtual int get(casacore::Record &);
  ///IsFinalized is just a dummy here as no finalization is needed
  virtual bool isFinalized(){ return true; };
 private:
  unsigned int inQue;
  unsigned int outQue;
  unsigned int lastInQue;
  casacore::Block<void *> _data;
  
  int add2Queue(void *);
  void *getFromQueue();
};

} //# NAMESPACE CASA - END

#endif
