//# ClassFileName.cc:  this defines ClassName, which ...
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
//# $Id$

//# Includes

#include <string>
#include <synthesis/Parallel/SerialTransport.h>
#include <casacore/casa/Containers/Record.h>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

  // OK this is all pretty straight forward.  Just assign the pointers.  
  // On the gets check it's nonzero first.  Probably should throw an 
  // exception.

SerialTransport::SerialTransport(): PTransport(), inQue(0), outQue(0), lastInQue(0)
{
    if (debug_p) {
        cerr << "constructing SerialTransport" << std::endl;
    }
    _data.resize(20);
}

int SerialTransport::add2Queue(void *item){
   if (debug_p) {
       cerr << ">add2Queue: " << item << ", " << inQue << ", " << outQue << ", " <<
           lastInQue << ", " << _data.nelements() << "\n";
   }

   _data[inQue] = item;
   ++inQue;
   // This was here from ancient times. It looks wrong. Applicator/algorithm for example
   // won't work at all.
   // outQue = 0;  // eh? only strict put... get sequence supported?

   if(inQue >= _data.nelements())
      _data.resize(inQue*2, false, true);
   lastInQue = inQue;


   return(0);
}
void *SerialTransport::getFromQueue(){
   void *ptr2data(nullptr);
   if (debug_p) {
       cerr << ">getFromQueue: " << _data[outQue] << ", " << inQue << ", " <<
           outQue << ", " << lastInQue << "\n";
   }
   if(outQue < lastInQue){
      ptr2data = _data[outQue];
      ++outQue;
   }
   else {
       cerr << "**** inconsistency in SerialTransport::getFromQueue" << std::endl;
   }
   return(ptr2data);
}

int SerialTransport::put(const Array<int> &af){
  //cerr << "put array " << Vector<Int>(af) << endl;
   return add2Queue((void *)&af);
}
int SerialTransport::put(const Array<float> &af){
   return add2Queue((void *)&af);
}
int SerialTransport::put(const Array<double> &af){
   return add2Queue((void *)&af);
}

int SerialTransport::put(const Array<Complex> &af){
   return add2Queue((void *)&af);
}

int SerialTransport::put(const Array<DComplex> &af){
   return add2Queue((void *)&af);
}


int SerialTransport::put(const float &f){
   return add2Queue((void *)&f);
}
int SerialTransport::put(const DComplex &f){
   return add2Queue((void *)&f);
}
int SerialTransport::put(const Complex &f){
   return add2Queue((void *)&f);
}

int SerialTransport::put(const double &d){
   return add2Queue((void *)&d);
}
int SerialTransport::put(const int &i){
   return add2Queue((void *)&i);
}
int SerialTransport::put(const std::string &s){
   return add2Queue((void *)&s);
}
int SerialTransport::put(const bool &b){
   return add2Queue((void *)&b);
}
int SerialTransport::put(const Record &r){
   return add2Queue((void *)&r);
}


int SerialTransport::get(Array<float> &af){
   int r_status(1);
   af = *((Array<float> *)getFromQueue());
   
   return(r_status);
}

int SerialTransport::get(Array<double> &af){
   int r_status(1);
   af = *((Array<double> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Array<Complex> &af){
   int r_status(1);
   af = *((Array<Complex> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Array<DComplex> &af){
   int r_status(1);
   af = *((Array<DComplex> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Array<int> &af){
   int r_status(1);
   af = *((Array<int> *)getFromQueue());
   //cerr << "get array " << Vector<Int>(af) << endl;
   return(r_status);
}

int SerialTransport::get(Complex &f){
   int r_status(1);
   f = *((Complex *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(DComplex &f){
   int r_status(1);
   f = *((DComplex *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(float &f){
   int r_status(1);
   f = *((float *)getFromQueue());
   return(r_status);
}
int SerialTransport::get(double &d){
   int r_status(1);
   d = *((double *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(int &i){
   int r_status(0);
   i = *((int *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(std::string &s){
   int r_status(1);
   std::string * val = (std::string *)getFromQueue();
   if (val)
       s = *val;
   return(r_status);
}

int SerialTransport::get(Record &r){
   int r_status(1);
   r = *((Record *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(bool &b){
   int r_status(1);
   b = *((bool *)getFromQueue());
   return(r_status);
}

} //# NAMESPACE CASA - END

