// -*- C++ -*-
//# VBStore.h: Definition of the VBStore class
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
#ifndef SYNTHESIS_TRANSFORM2_VBSTORE_H
#define SYNTHESIS_TRANSFORM2_VBSTORE_H
#include <synthesis/TransformMachines2/Utils.h>
#include <synthesis/TransformMachines2/CFBuffer.h>

namespace casa { //# NAMESPACE CASA - BEGIN
  namespace refim{
  class VBStore
  {
  public:
    VBStore():dopsf_p(false) {};
    ~VBStore() {};
    inline int nRow()              {return nRow_p;};
    inline int beginRow()          {return beginRow_p;}
    inline int endRow()            {return endRow_p;}
    inline int spwID()             {return spwID_p;}
    inline bool dopsf()            {return dopsf_p;}
    inline bool useCorrected()     {return useCorrected_p;};
    casacore::Matrix<double>& uvw()          {return uvw_p;};
    casacore::Vector<bool>& rowFlag()        {return rowFlag_p;};
    casacore::Cube<bool>& flagCube()         {return flagCube_p;};
    casacore::Matrix<float>& imagingWeight() {return imagingWeight_p;};
    casacore::Cube<casacore::Complex>& visCube()       {return visCube_p;};
    casacore::Vector<double>& freq()         {return freq_p;};
    casacore::Cube<casacore::Complex>& modelCube()     {return modelCube_p;};
    casacore::Cube<casacore::Complex>& correctedCube() {return correctedCube_p;};
    casacore::Quantity pa()                  {return paQuant_p;}
    const VisBuffer2& vb()          {return *vb_p;}
    double imRefFreq()             {return imRefFreq_p;}

    void reference(const VBStore& other)
    {
      nRow_p=other.nRow_p;  beginRow_p=other.beginRow_p; endRow_p=other.endRow_p;
      dopsf_p = other.dopsf_p;
      useCorrected_p = other.useCorrected_p;

      uvw_p.reference(other.uvw_p);
      rowFlag_p.reference(other.rowFlag_p);
      flagCube_p.reference(other.flagCube_p);
      imagingWeight_p.reference(other.imagingWeight_p);
      freq_p.reference(other.freq_p);
      // if (useCorrected_p) correctedCube_p.reference(other.correctedCube_p);
      // else visCube_p.reference(other.visCube_p);
      // if (useCorrected_p) 
      // 	{
      // 	  correctedCube_p.reference(other.correctedCube_p);
      // 	  visCube_p.reference(other.correctedCube_p);
      // 	}
      // else visCube_p.reference(other.visCube_p);
      correctedCube_p.reference(other.correctedCube_p);
      visCube_p.reference(other.visCube_p);
      modelCube_p.reference(other.modelCube_p);

      // uvw_p.assign(other.uvw_p);
      // rowFlag_p.assign(other.rowFlag_p);
      // flagCube_p.assign(other.flagCube_p);
      // imagingWeight_p.assign(other.imagingWeight_p);
      // freq_p.assign(other.freq_p);
      // visCube_p.assign(other.visCube_p);
      // modelCube_p.assign(other.modelCube_p);
      // correctedCube_p.assign(other.correctedCube_p);
    }

    int nRow_p, beginRow_p, endRow_p, spwID_p, startChan_p, endChan_p,nDataChan_p, nDataPol_p;
    int nWPlanes_p;
    casacore::Matrix<double> uvw_p;
    casacore::Vector<bool> rowFlag_p;
    casacore::Cube<bool> flagCube_p;
    casacore::Matrix<float> imagingWeight_p;
    casacore::Cube<casacore::Complex> visCube_p, modelCube_p, correctedCube_p;
    casacore::Vector<double> freq_p;
    bool dopsf_p,useCorrected_p, conjBeams_p;
    casacore::Vector<int> corrType_p;
    casacore::Quantity paQuant_p;
    casacore::Vector<int> antenna1_p, antenna2_p;
    const VisBuffer2 *vb_p;
    double imRefFreq_p;
    CFBStruct cfBSt_p;
    bool accumCFs_p, wbAWP_p;
    casacore::Matrix<unsigned int> BLCXi, BLCYi, TRCXi, TRCYi;
    int  ftmType_p;
  };
  }
} //# NAMESPACE CASA - END
#endif
