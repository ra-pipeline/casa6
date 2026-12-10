#include <memory>
//# BriggsCubeWeight.h: Definition for Briggs weighting for cubes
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

#ifndef SYNTHESIS_TRANSFORM2_BRIGGSCUBEWEIGHTOR_H
#define SYNTHESIS_TRANSFORM2_BRIGGSCUBEWEIGHTOR_H

#include <map>
#include <set>
#include <synthesis/TransformMachines2/GridFT.h>
#include <casacore/scimath/Mathematics/InterpolateArray1D.h>

namespace casacore{
  class RecordInterface;
}
namespace casa{ //# namespace casa

 namespace vi{ class VisBuffer2;
                  class VisibilityIterator2;
  }
namespace refim{ //#	 namespace for refactored imaging code with vi2/vb2
class BriggsCubeWeightor{
  public:

   BriggsCubeWeightor();
   BriggsCubeWeightor(vi::VisibilityIterator2& vi, const casacore::String& rmode,
		       const casacore::Quantity& noise, const double robust,
		       const casacore::ImageInterface<casacore::Complex>& templateimage,
                      const casacore::RecordInterface& inrec, const double& fracBW,
		       const int superUniformBox=0,
		      const bool multiField=false);
   //This constructor will require that init be called at a later stage
   BriggsCubeWeightor(const casacore::String& rmode,
		       const casacore::Quantity& noise,
		      const double robust, const double& fracBW, const
		      int superUniformBox=0,
		      const bool multiField=false);
    
    void weightUniform(casacore::Matrix<float>& imweight, const vi::VisBuffer2& vb);
    //initialize
    // inRec is a record interface from FTMachine that is used to set the state of the weight gridder ftmachines
    //contains frame info etc.
    void init(vi::VisibilityIterator2& vi,const casacore::ImageInterface<casacore::Complex>& templateimage, const casacore::RecordInterface& inRec);
    casacore::String initImgWeightCol(vi::VisibilityIterator2& vi,const casacore::ImageInterface<casacore::Complex>& templateimage, const casacore::RecordInterface& inRec);
	
  private:
    void initializeFTMachine(const unsigned int index, const casacore::ImageInterface<casacore::Complex>& templateimage, const casacore::RecordInterface& inrec);
    void cube2Matrix(const casacore::Cube<bool>& fcube, casacore::Matrix<bool>& fMat);

    casacore::String makeScratchImagingWeightTable(std::shared_ptr<casacore::Table>& weightTable, const casacore::String& postfix);
	void getWeightUniform(const casacore::Array<float>& wgtDensity, casacore::Matrix<float>& imweight, const vi::VisBuffer2& vb);
	void readWeightColumn(casacore::Matrix<float>& imweight, const vi::VisBuffer2& vb);
  void fillImgWeightCol(vi::VisibilityIterator2& vi, const casacore::Record&  inRec, const int msid, const int obsid, std::vector<pair<int, int> >& fieldsToUse, const unsigned int swingpad, const casacore::IPosition& origShp, casacore::CoordinateSystem cs);
  int estimateSwingChanPad(vi::VisibilityIterator2& vi, const int msid, const int obsid, const casacore::CoordinateSystem& cs, const int imNChan, const casacore::String& ephemtab="");
  bool compareframe(const casacore::MFrequency::Types frame,
                              const vi::VisBuffer2& vb);
  casacore::Block<
      std::shared_ptr<casacore::ImageInterface<float>>>
      grids_p;

  casacore::Block<std::shared_ptr<refim::GridFT>> ft_p;
  std::map<casacore::String, int> multiFieldMap_p;
  std::map<int, std::set<int>> msObsMap_p;
  casacore::Block<casacore::Vector<float>> f2_p, d2_p;
  float uscale_p, vscale_p;
  int uorigin_p, vorigin_p;
  int nx_p, ny_p;
  casacore::String rmode_p;
  casacore::Quantity noise_p;
  double robust_p;
  int superUniformBox_p;
  bool multiField_p;
  bool initialized_p;
  double refFreq_p;
  casacore::InterpolateArray1D<double,
                               casacore::Complex>::InterpolationMethod
      freqInterpMethod_p;
  bool freqFrameValid_p;
  VisImagingWeight visWgt_p;

  double fracBW_p;
  std::shared_ptr<casacore::Table> wgtTab_p;
  std::map<std::pair<unsigned int, casacore::rownr_t>, casacore::rownr_t>
      vbrowms2wgtrow_p;
  casacore::String imWgtColName_p;
 };
   }//# end namespace refim
} // end namespace casa


#endif


