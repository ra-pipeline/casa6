
//# AWConvFuncHolder.h: Definition for a holder class for conv functions for mosaic with squint and wproject
//# Copyright (C) 2018-2019
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 3 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
//# License for more details.
//#
//# https://www.gnu.org/licenses/
//#
//# You should have received a copy of the GNU  General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Queries concerning CASA should be submitted at
//#        https://help.nrao.edu
//#
//#        Postal address: CASA Project Manager 
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#

#ifndef SYNTHESIS_TRANSFORM2_AWCONVFUNCHOLDER_H
#define SYNTHESIS_TRANSFORM2_AWCONVFUNCHOLDER_H

#include <string>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <synthesis/TransformMachines2/AWConvFunc.h>
#include <msvis/MSVis/VisBufferUtil.h>
namespace casa{ //# namespace casa
namespace refim{ //#	 namespace for refactored imaging code with vi2/vb2
class AWConvFuncHolder{
  public:
  AWConvFuncHolder(const casacore::CoordinateSystem& csys, const int nx, const int ny, 
                   const bool dosquint=false, const double paInc=2*M_PI, const std::string& obs="EVLA", const int& oversamp=4);
  AWConvFuncHolder(const AWConvFuncHolder& other);
  AWConvFuncHolder& operator=(const AWConvFuncHolder& other);
  bool loadConvFromFile();
  bool saveConvToFile(const std::string& filename);
  //paMAxRange is the maximum -ve and +ve value that pa range 
  bool addConvFunc(const casacore::Vector<double>& freqs, const casacore::Vector<double>& wVals,  const double& paMaxRange);
  //Get the convFunctions and indexing from a given vb
  casacore::Array<casacore::Complex>& getConvFunc();
  casacore::Array<casacore::Complex>& getWeightConvFunc();
  casacore::Vector<int> getConvSizes();
  casacore::Vector<int> getConvSupports();
  casacore::Vector<Stokes::StokesTypes> getPolVals(){return polVals_p;};
  casacore::Vector<double> getFreqVals(){return freqVals_p;};
  casacore::Vector<double> getWVals(){return wVals_p;};
  casacore::Vector<double> getPAVals() { return paVals_p; };
  

  // For the HPG gridder we have to get some specialized version as it cannot load all frequencies and all
  // w-vals in one go. So do it by spw in the vb
  // call reset first then call to get the conv funcs and indices
  void resetHPGConvFuncs(const vi::VisBuffer2& vb);
  casacore::Array<casacore::Complex>& getConvFuncHPG();
  casacore::Array<casacore::Complex>& getWeightConvFuncHPG();
  casacore::Vector<double> getFreqValsHPG() { return freqValsHPG_p; };
  casacore::Vector<double> getWValsHPG() { return wValsHPG_p; };
  int getOverSampling() { return oversamp_p; };
  //Rowmap will return the indices to match along the 5th axis of convFunc, polmap is for the 3rd axis, and chanmap is for the 4th axis.
  //Rowmap will map combination of pa, antennapair and w to give the 5th index that matches 
  //Rowmap will be the same nrow as vb.nrows , polmap will gave the same length of vb.ncorrelations and chanmap will be the length of vb.nchannelscasacore::Vector<casacore::Int>& rowMap

  void getConvIndices(casacore::Vector<int> &polMap,
                      casacore::Vector<int> &chanMap,
                      casacore::Vector<int> &rowMap,
                      const vi::VisBuffer2 &vb,
                      const casacore::Matrix<double> &rotuvw,
                      const casacore::Vector<double> &freqs,
                      const bool predictMode=false,
                      const bool ispsf=false);


  
  //This version is for HPG gridder only;  which uses subsets of the convfuncs
  void getConvIndicesHPG( casacore::Vector<int>& polMap, casacore::Vector<int>& chanMap, casacore::Vector<int>& rowMap, const vi::VisBuffer2& vb, const casacore::Matrix<double>& rotuvw);
  //Function gives pointing direction w.r.t image center  in phase shift: used in putting a phase gradient in the UV domain
  // Will be using for now only 1st row.
  Vector<double> getPointingPhaseShift(const vi::VisBuffer2& vb, const bool usepointing=false);

 
  // This function will return a subset of the convFuncs, i.e those used in this
  // vb 
  void getConvFuncs(casacore::Vector<int> &polMap,
                    casacore::Vector<int> &chanMap,
                    casacore::Vector<int> &rowMap,
                    casacore::Array<casacore::Complex>& convFunc,
                    casacore::Array<casacore::Complex>& wgtConvFunc,
                    const vi::VisBuffer2 &vb,
                    const casacore::Matrix<double> &rotuvw,
                    const casacore::Vector<double>& interpFreqs,
                    const bool predictMode=false,
                    const bool ispsf=false);

  //help AWConvFunc decide if single field or not
  void setSingleField(const bool isSingleField = false){
    isSingleField_p = isSingleField;
  };

private:
  void appendConvFuncs(const casacore::Array<casacore::Complex> &awConv,
                       const casacore::Array<casacore::Complex> &aWwtConv,
                       const casacore::Matrix<int> &awsupport,
                       const casacore::Vector<double> &newfreqs,
                       const double paval,
                       const int startrow=0);

  double painc_p;
  bool dosquint_p;
  casacore::Array<casacore::Complex> convFunc_p;
  casacore::Array<casacore::Complex> wgtConvFunc_p;
  casacore::Vector<Stokes::StokesTypes> polVals_p;
  casacore::Vector<double> freqVals_p;
  casacore::Vector<double> wVals_p;
  casacore::Vector<double> paVals_p;
  casacore::Vector<std::pair<int, int> > antpairVals_p;
  /// The following are for HPG gridder which is a subset of convfuncs per spw
  casacore::Array<casacore::Complex> convFuncHPG_p;
  casacore::Array<casacore::Complex> wgtConvFuncHPG_p;
  casacore::Vector<double> freqValsHPG_p;
  casacore::Vector<double> wValsHPG_p;
  ///These 3 vectors will be the same length as the 5th axis pf convFunc
  // they will point to the index of wvals or paval or antpair vetcor value for which the convfunc is
  casacore::Vector<int> rowAxisWVals_p;
  casacore::Vector<int> rowAxisPAVals_p;
  casacore::Vector<int > rowAxisAntennaPair_p;
  casacore::Vector<int> convSizes_p;
  casacore::Vector<int> convSupport_p;
  // HPG versions
  casacore::Vector<int> convSizesHPG_p;
  casacore::Vector<int> convSupportHPG_p;
  //Image parameters that the convfunc will map to (for now the direction
  //increment is what matters for the csys_p
  casacore::CoordinateSystem outcsys_p;
  casacore::CoordinateSystem calcCsys_p;
  int nx_p;
  int ny_p;
  int calcNpix_p;
  int oversamp_p;
  std::shared_ptr<EVLAAperture> aterm_p;
  std::shared_ptr<VisBufferUtil> vbutil_p;
  bool isSingleField_p;
};
  
   }//# end namespace refim
} // end namespace casa


#endif








