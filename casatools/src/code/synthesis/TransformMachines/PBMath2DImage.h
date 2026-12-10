//# PBMath2DImage.h: Definitions of 2-D Image PBMath objects
//# Copyright (C) 1996,1997,1998,2000,2003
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

#ifndef SYNTHESIS_PBMATH2DIMAGE_H
#define SYNTHESIS_PBMATH2DIMAGE_H

#include <casacore/casa/aips.h>
#include <synthesis/TransformMachines/PBMath2D.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/measures/Measures.h>

namespace casacore{

template<class T> class TempImage;
}

namespace casa { //# NAMESPACE CASA - BEGIN

//#forward

typedef casacore::SquareMatrix<casacore::Complex,2> mjJones2;
typedef casacore::SquareMatrix<casacore::Complex,4> mjJones4;
typedef casacore::SquareMatrix<float,2> mjJones2F;

// <summary> 2-D Image Primary Beam Model </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
// <li> <linkto class="PBMathInterface">PBMathInterface</linkto> class
// <li> <linkto class="PBMath2D">PBMath2D</linkto> class
// </prerequisite>
//
// <etymology>
//  PBMath2DImage: derived from  PBMath2D, implements PB and VP from sampled 2D VP
// </etymology>
//
// <synopsis> 
// See PBMath2D for a general synopsis of the 2D PB types.
// 
// The user supplies a vector which is a numerical representation
// of a voltage [attern (hey, if you have a PB, just take the square
// root, and look out for sidelobes which could be negative).
// The first element in the vector needs to be 1.0, the center of the
// voltage pattern.  The last element of the vector is the value of the
// VP at the maximumRadius.  The maximumRadius and the reference frequency at
// which the tabulated VP is intended are also required for construction.
// The PBMath2DImage constructor proceeds by performing SINC interpolation
// on the input vector to generate the highly oversampled lookup vector.
// 
// </synopsis> 
//
//
// <example>
// <srcblock>

//    numPB.applyPB( im1, im2, pointingDir);
// </srcblock>
// </example>
//
// <motivation>
// All of the 2-D PB types have everything in common except for the
// details of their parameterization.  This lightweight class
// deals with those differences: construction, filling the PBArray
// from construction parameters, and flushing to disk.
// The Image type is very handy: someone can take a sample
// illumination pattern, FT, and take a slice of the resulting voltage
// pattern and construct a  VP from that slice.
// </motivation>
//
// <todo asof="98/10/21">
// <li> constructor from a casacore::MS beam subtable
// <li> flush to casacore::MS beam subtable
// </todo>

 
class PBMath2DImage : public PBMath2D {
public:

  PBMath2DImage();

  // Instantiation from arguments; only an image is needed
  PBMath2DImage(casacore::ImageInterface<float>& reJonesImage);
  PBMath2DImage(casacore::ImageInterface<float>& reJonesImage,
		casacore::ImageInterface<float>& imJonesImage);

  PBMath2DImage(const casacore::ImageInterface<casacore::Complex>& jonesImage);

  // Copy constructor
  // PBMath2DGImage(const PBMath2DImage& other);

  // Assignment operator, by reference
  PBMath2DImage& operator=(const PBMath2DImage& other);

  //destructor
 ~PBMath2DImage();  

  // Get the type of PB this is
  PBMathInterface::PBClass whichPBClass() { return PBMathInterface::IMAGE; }  
  
  // Summarize the construction data for this primary beam
  void summary(int nValues=0);

protected:

  virtual casacore::ImageInterface<casacore::Complex>& apply(const casacore::ImageInterface<casacore::Complex>& in,
				 casacore::ImageInterface<casacore::Complex>& out,
				 const casacore::MDirection& sp,
				 const casacore::Quantity parAngle,	      
				 const BeamSquint::SquintType doSquint,
				 bool inverse,
				 bool conjugate,
				 int ipower,  // ie, 1=VP, 2=PB, 4=PB^2
				 float cutoff,
				 bool forward); 

  virtual casacore::ImageInterface<float>& apply(const casacore::ImageInterface<float>& in,
			       casacore::ImageInterface<float>& out,
			       const casacore::MDirection& sp,
			       const casacore::Quantity parAngle,	      
			       const BeamSquint::SquintType doSquint,
			       float cutoff, int ipower);

  virtual SkyComponent& apply(SkyComponent& in,
		      SkyComponent& out,
		      const casacore::MDirection& sp,
		      const casacore::Quantity frequency,	      
		      const casacore::Quantity parAngle,	      
		      const BeamSquint::SquintType doSquint,
		      bool inverse,
		      bool conjugate,
		      int ipower,  // ie, 1=VP, 2=PB, 4=PB^2
		      float cutoff,
		      bool forward); 

  virtual int support(const casacore::CoordinateSystem& cs);



private:    

  // Check for congruency
  void checkJonesCongruent(casacore::ImageInterface<float>& reJones,
			   casacore::ImageInterface<float>& imJones);
  void checkImageCongruent(casacore::ImageInterface<float>& image);


  // Update the Jones Matrix
  void updateJones(const casacore::CoordinateSystem& coords,
		   const casacore::IPosition& shape,
		   const casacore::MDirection& pc,
		   const casacore::Quantity& paAngle);

  // casacore::Complex to Complex
  void applyJones(const casacore::Array<float>* reJones,
		  const casacore::Array<float>* imJones,
		  const casacore::Array<casacore::Complex>& in,
		  casacore::Array<casacore::Complex>& out,
		  casacore::Vector<int>& polmap,
		  bool inverse,
		  bool conjugate,
		  int ipower,  // ie, 1=VP, 2=PB
		  float cutoff,
		  bool circular=true,
		  bool forward=true);

 void applyJonesFast(const float*& reJones,
			  const float*& imJones,
			  const casacore::Array<casacore::Complex>& in,
			  casacore::Array<casacore::Complex>& out,
			  casacore::Vector<int>& polmap,
			  bool /*inverse*/,
			  bool /*conjugate*/,
			  int ipower,  // ie, 1=VP, 2=PB
			  float /*cutoff*/,
			  bool circular,
		     bool forward);
 void applyJonesFastX(const float*& reJones,
			  const float*& imJones,
			  const casacore::Complex*& in,
			  casacore::Complex*& outstor,
			  const int*& polmap,
			  bool /*inverse*/,
			  bool /*conjugate*/,
			  int ipower,  // ie, 1=VP, 2=PB
			  float /*cutoff*/,
		      bool circular,
		      bool forward,
		      const int ix, const int nx, const int ny, const int npol);


  // casacore::Float to Float
  void applyJones(const casacore::Array<float>* reJones,
		  const casacore::Array<float>* imJones,
		  const casacore::Array<float>& in,
		  casacore::Array<float>& out,
		  casacore::Vector<int>& polmap,
		  float cutoff,
		  bool circular=true);


  casacore::TempImage<float>* reJonesImage_p;
  casacore::TempImage<float>* reRegridJonesImage_p;
  casacore::TempImage<float>* imJonesImage_p;
  casacore::TempImage<float>* imRegridJonesImage_p;

  casacore::Vector<double>* incrementsReJones_p;
  casacore::Vector<double>* incrementsImJones_p;

  casacore::Vector<double>* referencePixelReJones_p;
  casacore::Vector<double>* referencePixelImJones_p;

  float pa_p;
};


} //# NAMESPACE CASA - END

#endif
