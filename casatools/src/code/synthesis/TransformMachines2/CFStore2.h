// -*- C++ -*-
//# CFStore2.h: Definition of the CFStore2 class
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
#ifndef SYNTHESIS_TRANSFORM2_CFSTORE2_H
#define SYNTHESIS_TRANSFORM2_CFSTORE2_H

#include <string>
#include <synthesis/TransformMachines2/CFDefs.h>
#include <synthesis/TransformMachines2/CFBuffer.h>
#include <synthesis/TransformMachines/CFCell.h>
#include <synthesis/TransformMachines2/VBStore.h>
#include <synthesis/TransformMachines/SynthesisError.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <memory>
#include <casacore/images/Images/ImageInterface.h>
#include <msvis/MSVis/VisBuffer2.h>
namespace casa { //# NAMESPACE CASA - BEGIN
  using namespace vi;
  namespace refim{
  using namespace CFDefs;
  //typedef casacore::Cube<std::shared_ptr<CFCell > > VBRow2CFMapType;
  typedef casacore::Vector<std::shared_ptr<CFBuffer > > VBRow2CFBMapType;
  class CFStore2
  {
  public:
    CFStore2():storage_p(), pa_p(),lazyFillOn_p(false),  mosPointingPos_p(0), currentSPWID_p(-1), cfCacheDir_p("") {};

    // CFStore2(CFBuffer<casacore::Complex> *dataPtr, casacore::Quantity PA, casacore::Int mosPointing):
    //   storage_p(), pa_p(PA), mosPointingPos_p(mosPointing)
    // {storage_p = new CFBuffer<casacore::Complex>(*dataPtr);};

    virtual ~CFStore2() {};

    CFStore2& operator=(const CFStore2& other);
    //-------------------------------------------------------------------------
    void show(const char *Mesg=NULL,ostream &os=cerr, const bool verbose=false);
    //-------------------------------------------------------------------------
    void makePersistent(const char *dir,const char *name="", const char *qualifier="");
    //-------------------------------------------------------------------------
    // This version saves only those pixels of CFStore that correspond
    // to [PA,(Ant1,Ant2)] co-ordiantes ([PA, BaselineType]
    // co-ordinate).
    void makePersistent(const char *dir,
			const char *cfName,
			const char *qualifier,
			const casacore::Quantity &pa, const casacore::Quantity& dPA,
			const int& ant1, const int& ant2);
    //-------------------------------------------------------------------------
    void primeTheCFB();
    //-------------------------------------------------------------------------
    void initMaps(const VisBuffer2& vb, const casacore::Matrix<double>& freqSelection, 
		  const double& imRefFreq);
    //-------------------------------------------------------------------------
    void initPolMaps(PolMapType& polMap, PolMapType& conjPolMap);
    //-------------------------------------------------------------------------
    bool null() {return (storage_p.size() == 0);};
    //-------------------------------------------------------------------------
    double memUsage();
    //-------------------------------------------------------------------------
   void clear();
    //-------------------------------------------------------------------------

    void set(const CFStore2& other)
    {
      pa_p.assign(other.pa_p);
      ant1_p.assign(other.ant1_p);
      ant2_p.assign(other.ant2_p);
    }
    //-------------------------------------------------------------------------
    void setCFBuffer(CFBuffer *dataPtr, casacore::Quantity pa, 
		     const int& ant1, const int& ant2);
    //-------------------------------------------------------------------------
    std::shared_ptr<CFBuffer>& getCFBuffer(const casacore::Quantity& pa,
				      const casacore::Quantity& paTol, 
				      const int& ant1, const int& ant2);
    //-------------------------------------------------------------------------
    void setCFCacheDir(const std::string& dir);
    std::string getCFCacheDir() {return cfCacheDir_p;};
    void setLazyFill(const bool& val) {lazyFillOn_p=val;}
    bool isLazyFillOn() {return lazyFillOn_p;}
    void invokeGC(const int& spwID);
    //-------------------------------------------------------------------------

    // Get CFBuffer by directly indexing in the list of CFBuffers
    std::shared_ptr<CFBuffer>& getCFBuffer(const int& paNdx, const int& antNdx);
    CFBuffer& operator()(const int& paNdx, const int& antNdx) {return *storage_p(paNdx, antNdx);}
    void getParams(casacore::Quantity& pa, 
		   int& ant1, int& ant2, 
		   const int& paNdx, const int& antNdx);
    //-------------------------------------------------------------------------
    //
    // Generate a map for the given frequency and Mueller element list
    // to the index in the internal list of CFs.  This can be used in
    // tight loops to get get direct access to the required CF.
    //
    /*
    void makeVBRow2CFMap(VBRow2CFMapType& vbRow2CFMap,
			 const VisBuffer2& vb, 
			 const casacore::Quantity& paTol,
			 const casacore::Vector<casacore::Int>& dataChan2ImChanMap,
			 const casacore::Vector<casacore::Int>& dataPol2ImPolMap);
    */
    //-------------------------------------------------------------------------
    casacore::Vector<int> resize(const casacore::Quantity& pa, const casacore::Quantity& paTol, 
		       const int& ant1,const int& ant2, bool retainValues=true);
    // void rememberATerm(std::shared_ptr<ATerm>& aTerm) {theATermUsed_p = aTerm;}

    // casacore::Int mapAntIDToAntType(const casacore::Int& ant) {return theATermUsed_p->mapAntIDToAntType(ant);};
    casacore::Matrix<std::shared_ptr<CFBuffer> >& getStorage() {return storage_p;}
    casacore::Vector<int>& getAnt1List() {return ant1_p;};
    casacore::Vector<int>& getAnt2List() {return ant2_p;};
    casacore::Vector<casacore::Quantity> getPAList() {return pa_p;};
    casacore::IPosition getShape() {return storage_p.shape();}


  protected:

    casacore::Matrix<std::shared_ptr<CFBuffer > > storage_p;
    casacore::Vector<int> ant1_p, ant2_p;
    casacore::Vector<casacore::Quantity> pa_p;
    bool lazyFillOn_p;
    int mosPointingPos_p, currentSPWID_p;
    std::string cfCacheDir_p;

    virtual void getIndex(const casacore::Quantity& pa, 
			  const casacore::Quantity& paTol, 
			  const int& ant1, const int& ant2,
			  int& paNdx, int& antNdx)
    {
      paNdx  = paHashFunction(pa,paTol);
      antNdx = antHashFunction(ant1,ant2);
    }

    // virtual casacore::Int wHashFunction(const casacore::Double& wValue)
    // {
    //   casacore::Int ndx=-1;
    //   for(casacore::uInt i=0;i<wValue_p.nelements(); i++)
    // 	if (wValue_p[i] == wValue)
    // 	  {ndx=i;break;}
    //   return ndx;
    // }
    virtual int antHashFunction(const int& ant1, const int& ant2)
    {
      int ndx=-1;
      for (unsigned int i=0;i<ant1_p.nelements(); i++)
	if ((ant1_p[i]==ant1) && (ant2_p[i]==ant2))
	  {ndx=i;break;}
      return ndx;
    };

    virtual int paHashFunction(const casacore::Quantity& pa,const casacore::Quantity& paTol)
    {
      // for (casacore::uInt i=0; i<pa_p.nelements(); i++)
      // 	if ( pa_p[i] == pa)
      // 	  {ndx=i;break;}
      return nearestPA(pa, paTol);
    }

    virtual int nearestPA(const casacore::Quantity& pa, const casacore::Quantity& paTol);
  };
} //# NAMESPACE CASA - END
}
#endif
