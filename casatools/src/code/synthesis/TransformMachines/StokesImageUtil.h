//# StokesImageUtil.h: Definitions for casacore::Stokes Image utilities
//# Copyright (C) 1996,1997,1998,1999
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

#ifndef SYNTHESIS_STOKESIMAGEUTIL_H
#define SYNTHESIS_STOKESIMAGEUTIL_H

#include <string>

#include <array>

#include <casacore/casa/aips.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary> 
// </summary>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
// </prerequisite>
//
// <etymology>
// </etymology>
//
// <synopsis> 
// </synopsis> 
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// </motivation>
//
// <todo asof="">
// </todo>


class StokesImageUtil {
  
public:
 
  enum PolRep {
    CIRCULAR=0,
    LINEAR,
    UNKNOWN=-1
  };

  static const std::string & toString(PolRep polRep) {
      static const std::array<const std::string,3> polRepName {"CIRCULAR", "LINEAR", "UNKOWN"};
      switch(polRep) {
      case PolRep::CIRCULAR:
      case PolRep::LINEAR:
          return polRepName[polRep];
          break;
      default:
          return polRepName.back();
      }
  }
  // Make a Gaussian PSF
  //<group>
  static void MakeGaussianPSF(casacore::ImageInterface<float>& psf, casacore::Vector<float>& beam,
			      bool norm=false);
  static void MakeGaussianPSF(casacore::ImageInterface<float>& psf,
			      casacore::Quantity& bmaj, casacore::Quantity& bmin, casacore::Quantity& bpa,
			      bool norm=false);
  //</group>
  
  // Fit a Gaussian PSF
  //<group>
      static bool FitGaussianPSF(casacore::ImageInterface<float>& psf, casacore::Vector<float>& beam, float psfcutoff = 0.35);
  static bool FitGaussianPSF(casacore::ImageInterface<float>& psf, casacore::GaussianBeam& beam, float psfcutoff = 0.35);
  static bool FitGaussianPSF(casacore::ImageInterface<float>& psf, casacore::ImageBeamSet& beam, float psfcutoff = 0.35);
  static void FindNpoints(int& npoints , casacore::IPosition& blc,  casacore::IPosition& trc, int nrow, float amin,  int px, int py, casacore::Vector<double>& deltas, casacore::Matrix<double>& x , casacore::Vector<double>& y, casacore::Vector<double>& sigma, casacore::Matrix<float>& lpsf);
    static  void ResamplePSF(casacore::Matrix<float>& psf, int& oversampling, casacore::Matrix<float>& resampledPsf,std::string& InterpMethod);
  //</group>
  // Locat peak of PSF return pos, peak and first plane that satisfies
  // peak >0.9
  static void locatePeakPSF(casacore::ImageInterface<float>& psf, int& xpos, int& ypos, 
			    float& amp, casacore::Matrix<float>& psfplane);
  ////make the psf of each plane have peak 1.0 (i.e peak in the inner 1/8 of each plane)
  /// you are on your own if the peak outside that zone :(
  /// It returns the maximum of the peak value found
  static float normalizePSF(casacore::ImageInterface<float>& psf);

  // Convolve a casacore::Stokes Image in place
  //<group>
  static void Convolve(casacore::ImageInterface<float>& image,
		       casacore::ImageInterface<float>& psf);
  static void Convolve(casacore::ImageInterface<float>& image, float bmaj,
		       float bmin, float bpa, bool normalizeVolume=false);
  static void Convolve(casacore::ImageInterface<float>& image,
		       casacore::GaussianBeam& beam,
		       bool normalizeVolume=false);
  static void Convolve(casacore::ImageInterface<float>& image,
		       casacore::ImageBeamSet& beams,
		       bool normalizeVolume=false);
  //</group>
  
  
  // Zero selected planes of a casacore::Stokes image
  static void Zero(casacore::ImageInterface<float>& image, casacore::Vector<bool>& mask);

  // Mask mask iif(image > threshhold), where threshhold is in image's units.
  static void MaskFrom(casacore::ImageInterface<float>& mask,
		       casacore::ImageInterface<float>& image,
		       const double threshhold);

  // This version uses threshold.get("Jy").getValue().
  static void MaskFrom(casacore::ImageInterface<float>& mask,
		       casacore::ImageInterface<float>& image,
		       const casacore::Quantity& threshold);
  

  // Zero pixels where casacore::Stokes I < some value
  static void MaskOnStokesI(casacore::ImageInterface<float>& image, const casacore::Quantity& threshold);

  // Make a box mask
  static void BoxMask(casacore::ImageInterface<float>& mask, const casacore::IPosition& blc,
		      const casacore::IPosition& trc, const float value);

  // Constrain a casacore::Stokes Image
  static void Constrain(casacore::ImageInterface<float>& image);
  
  // Convert from casacore::Stokes Image to "correlation" image.
  static void From(casacore::ImageInterface<casacore::Complex>& out,
		   const casacore::ImageInterface<float>& in);
  
  // Convert to casacore::Stokes Image from "correlation" image.
  static void To(casacore::ImageInterface<float>& out, casacore::ImageInterface<casacore::Complex>& in);

  // Direct copy from casacore::Float to casacore::Complex with 
  static void directCFromR(casacore::ImageInterface<casacore::Complex>& out,
		   const casacore::ImageInterface<float>& in);
  
  // Direct copy To Float...
  static void directCToR(casacore::ImageInterface<float>& out, casacore::ImageInterface<casacore::Complex>& in);

  
  // Convert to casacore::Stokes PSF
  static void ToStokesPSF(casacore::ImageInterface<float>& out, casacore::ImageInterface<casacore::Complex>& in);

  static void ToStokesSumWt(casacore::Matrix<float> sumwtStokes, casacore::Matrix<float> sumwtCorr, const casacore::CoordinateSystem& outcoord, const casacore::CoordinateSystem& incoord);
  
  static void ToStokesSumWt(casacore::Matrix<float> sumwtStokes, casacore::Matrix<float> sumwtCorr);
  
  // Find the mapping from pixel on the casacore::Stokes Axis to I,Q,U,V
  static int StokesPolMap(casacore::Vector<int>& map, const casacore::CoordinateSystem& coord);
  
  // Find the mapping from pixel on the casacore::Stokes Axis to either XX,XY,YX,YY
  // of LL, LR, RL, RR. Return type as well: Linear:1, Circular 0
  static int CStokesPolMap(casacore::Vector<int>& map, StokesImageUtil::PolRep& polframe,
			   const casacore::CoordinateSystem& coord);
  
  // Find all mappings from coordinate to axis number
  static bool StokesMap(casacore::Vector<int>& map, const casacore::CoordinateSystem& coord);
  
  //Create a casacore::CoordinateSystem from a casacore::MeasurementSet and other info
  static casacore::CoordinateSystem StokesCoordFromMS(const casacore::IPosition& shape,
					    casacore::Vector<double>& deltas,
					    casacore::MeasurementSet& ms);
  
  // Create a casacore::CoordinateSystem from a casacore::MeasurementSet and other info
  static casacore::CoordinateSystem StokesCoordFromMS(const casacore::IPosition& shape,
					    casacore::Vector<double>& deltas,
					    casacore::MeasurementSet& ms,
					    casacore::Vector<int>& whichStokes,
					    bool doCStokes=false,
					    int fieldID=0, int SPWID=0,
					    int feedID=0);
  
  // Create a casacore::CoordinateSystem 
  static casacore::CoordinateSystem CStokesCoord(//const casacore::IPosition& shape,
				       const casacore::CoordinateSystem& coord, 
				       casacore::Vector<int>& whichStokes,
				       StokesImageUtil::PolRep  polRep=StokesImageUtil::CIRCULAR);
  /*
  static CoordinateSystem
  CStokesCoordFromImage(const casacore::ImageInterface<casacore::Complex>& image,
			casacore::Vector<casacore::Int>& whichStokes,
			SkyModel::PolRep polRep);
  */
  // Change the stokes representation (but not the data!)
  static void changeCStokesRep(casacore::ImageInterface<casacore::Complex>& image,
			       StokesImageUtil::PolRep polRep);

  static void changeLabelsStokesToCorrStokes(casacore::StokesCoordinate &stokesCoord, 
					                             StokesImageUtil::PolRep polRep,
                                                                     casacore::Vector<int>&whichStokes);

  // check to see if Image coordinates have the standard order:
  // Direction, casacore::Stokes, Spectral.  Returns false if this is not
  // the order, or if any are missing
  // <group>
  static bool standardImageCoordinates(const casacore::CoordinateSystem& coords);
  static bool standardImageCoordinates(const casacore::ImageInterface<casacore::Complex>& image);
  static bool standardImageCoordinates(const casacore::ImageInterface<float>& image);
  // </group>

};

} //# NAMESPACE CASA - END

#endif


