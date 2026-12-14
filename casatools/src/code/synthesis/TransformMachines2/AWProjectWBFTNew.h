#include <memory>
//# AWProjectWBFTNew.h: Definition for AWProjectWBFTNew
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
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#ifndef SYNTHESIS_TRANSFORM2_AWPROJECTWBFTNEW_H
#define SYNTHESIS_TRANSFORM2_AWPROJECTWBFTNEW_H

#include <string>
#define DELTAPA 1.0
#define MAGICPAVALUE -999.0


#include <synthesis/TransformMachines2/AWProjectWBFT.h>

namespace casa { //# NAMESPACE CASA - BEGIN
  
  namespace refim {
  class AWProjectWBFTNew : public AWProjectWBFT {

  public:
    AWProjectWBFTNew(int nFacets, long cachesize,
		     std::shared_ptr<CFCache>& cfcache,
		     std::shared_ptr<ConvolutionFunction>& cf,
		     std::shared_ptr<VisibilityResamplerBase>& visResampler,
		     bool applyPointingOffset=true,
		     vector<float> pointingOffsetSigDev = {10,10},
		     bool doPBCorr=true,
		     int tilesize=16, 
		     float paSteps=5.0, 
		     float pbLimit=5e-4,
		     bool usezero=false,
		     bool conjBeams_p=true,
		     bool doublePrecGrid=false):
    AWProjectWBFT(nFacets, cachesize, cfcache, cf, visResampler, applyPointingOffset, pointingOffsetSigDev,
		    doPBCorr, tilesize, paSteps, pbLimit, usezero, conjBeams_p, doublePrecGrid){}

    // Construct from a casacore::Record containing the AWProjectWBFT state
    AWProjectWBFTNew(const casacore::RecordInterface& stateRec):AWProjectWBFT(stateRec){};
    
    // Copy constructor
    //AWProjectWBFTNew(const AWProjectWBFTNew &other):AWProjectWBFT() {operator=(other);};

    virtual std::string name() const {return "AWProjectWBFTNew";};
    
    ~AWProjectWBFTNew(){};

    FTMachine* cloneFTM();

    virtual bool useWeightImage()    {return true;};
    virtual void setDryRun(bool val) {isDryRun=val;};

  protected:
    void ftWeightImage(casacore::Lattice<casacore::Complex>& wtImage, 
		       const casacore::Matrix<float>& sumWt,
		       const bool& doFFTNorm);

  private:

  };
} //# NAMESPACE CASA - END
};
#endif
