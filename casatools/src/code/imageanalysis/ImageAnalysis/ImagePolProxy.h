//# ImagePolProxy.h: a casa namespace class for imagepol tool
//# Copyright (C) 2007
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
//# $Id: ImagePolProxy.h 20299 2008-04-03 05:56:44Z gervandiepen $

#ifndef IMAGES_IMAGEPOL_H
#define IMAGES_IMAGEPOL_H

#include <imageanalysis/ImageAnalysis/ImagePolarimetry.h>

namespace casacore{

class LogIO;
class String;
class Record;
class Normal;
template<class T> class ImageInterface;
}

namespace casa {

//# Forward declarations

// Implementation of the image polarimetry functionality
// available from casapy.

class ImagePol
{

 public:
  // "imagepol" constructors 
  ImagePol();
  ImagePol(casacore::ImageInterface<float>& im);
  virtual ~ImagePol();

  // Make test image
  bool imagepoltestimage(const casacore::String& outFile = "imagepol.iquv",
			 const casacore::Vector<double>& rm = casacore::Vector<double>(1, 0.0),
			 bool rmDefault = true,
			 double pa0 = 0.0, double sigma = 0.01,
			 int nx = 32, int ny = 32, int nf = 32,
			 double f0 = 1.4e9, double df = 128.0e6);

  bool open(casacore::ImageInterface<float>& im);
  bool open(const casacore::String& infile);

  // Depolarization ratio
  // The image containing the delpolratio is in the returnrec 
  // Can be recovered using casacore::ImageInterface::fromRecord
  bool depolratio(casacore::ImageInterface<float>*& rtnim, const casacore::String& infile, 
		  bool debias = false,
		  double clip = 10.0, double sigma = -1, 
		  const casacore::String& oufile="");  

  //casacore::Complex linear polarization image is stored in outfile
  bool complexlinpol(const casacore::String& outfile);


  // Summary
  void summary() const;

  // sigma
  float sigma(float clip = 10.0) const;

  // casacore::Stokes I
  bool stokesI(casacore::ImageInterface<float>*& rtnim, const casacore::String& outfile="");
  float sigmaStokesI(float clip = 10.0) const;

  // casacore::Stokes Q
  bool stokesQ(casacore::ImageInterface<float>*& rtnim, const casacore::String& outfile="");
  float sigmaStokesQ(float clip = 10.0) const;

  // casacore::Stokes U
  bool stokesU(casacore::ImageInterface<float>*& rtnim, const casacore::String& outfile="");
  float sigmaStokesU(float clip = 10.0) const;

  // casacore::Stokes V
  bool stokesV(casacore::ImageInterface<float>*& rtnim, const casacore::String& outfile="");
  float sigmaStokesV(float clip = 10.0) const;
  float sigmaLinPolInt(float clip = 10.0, float sigma = -1) const;

  // Total polarized intensity.
  float sigmaTotPolInt(float clip = 10.0, float sigma = -1) const;

  // casacore::Complex linear polarization
  void complexLinearPolarization (const casacore::String& outfile);

  // casacore::Complex linear polarization
  void complexFractionalLinearPolarization (const casacore::String& outfile);

  // Linearly polarized position angle
  bool sigmaLinPolPosAng(casacore::ImageInterface<float>*& rtnim, float clip = 10.0,
			 float sigma = -1, const casacore::String& outfile = "");

  // Fractional linearly polarized intensity
  bool fracLinPol(casacore::ImageInterface<float>*& rtnim, bool debias = false,
		  float clip = 10.0,
		  float sigma = -1, const casacore::String& outfile = "");
  bool sigmaFracLinPol(casacore::ImageInterface<float>*& rtnim, float clip = 10.0,
		       float sigma = -1, const casacore::String& outfile = "");

  // Fractional total polarized intensity
  bool fracTotPol(casacore::ImageInterface<float>*& rtnim, bool debias = false,
		  float clip = 10.0,
		  float sigma = -1, const casacore::String& outfile = "");
  bool sigmaFracTotPol(casacore::ImageInterface<float>*& rtnim, float clip = 10.0,
		       float sigma = -1, const casacore::String& outfile = "");

  // Depolarization ratio
  bool depolarizationRatio (casacore::ImageInterface<float>*& rtnim, 
			    const casacore::String& infile,
			    bool debias = false, float clip = 10.0,
			    float sigma = -1, const casacore::String& outfile = "");
  bool sigmaDepolarizationRatio (casacore::ImageInterface<float>*& rtnim,
				 const casacore::String& infile,
				 bool debias = false, float clip = 10.0,
				 float sigma = -1, const casacore::String& outfile = "");

  // Find Rotation casacore::Measure from Fourier method
  void fourierRotationMeasure(const casacore::String& outfile = "",
			      const casacore::String& outfileAmp = "",
			      const casacore::String& outfilePA = "",
			      const casacore::String& outfileReal = "",
			      const casacore::String& outfileImag = "",
			      bool zeroZeroLag = false);

  // Find Rotation casacore::Measure from traditional method
  void rotationMeasure(const casacore::String& outRM = "", const casacore::String& outRMErr = "",
		       const casacore::String& outPA0 = "", const casacore::String& outPA0Err = "",
		       const casacore::String& outNTurns = "",
		       const casacore::String& outChiSq = "",
		       int axis = -1, float varQU = -1, float rmFg = 0.0,
		       float rmMax = 0.0, float maxPaErr = 1e30/*,
		       const casacore::String& plotter = "",
		       casacore::Int nx = 5, casacore::Int ny = 5*/);

  // Make a complex image
  void makeComplex (const casacore::String& complex, const casacore::String& real = "",
		    const casacore::String& imag = "", const casacore::String& amp = "",
		    const casacore::String& phase = "");

  SPCIIF getImage() const { return itsImPol->imageInterface(); }

 private:
  casacore::LogIO *itsLog;
  ImagePolarimetry *itsImPol;
  
  bool copyImage(casacore::ImageInterface<float>*& out, const casacore::ImageInterface<float>&in, 
	    const casacore::String& outfile="", bool overwrite=true);
  // Copy miscellaneous (MiscInfo, casacore::ImageInfo, history, units)
  void copyMiscellaneous (casacore::ImageInterface<casacore::Complex>& out,
			  const casacore::ImageInterface<float>& in);
  void copyMiscellaneous (casacore::ImageInterface<float>& out,
			 const casacore::ImageInterface<float>& in);
  void fiddleStokesCoordinate(casacore::ImageInterface<float>& ie,
			      casacore::Stokes::StokesTypes type);
  void fiddleStokesCoordinate(casacore::ImageInterface<casacore::Complex>& ie,
			      casacore::Stokes::StokesTypes type);
  // Make a casacore::PagedImage or casacore::TempImage output
bool _makeImage (
    casacore::ImageInterface<casacore::Complex>*& out, 
    const casacore::String& outfile, const casacore::CoordinateSystem& cSys,
    const casacore::IPosition& shape, bool isMasked=false,
    bool tempAllowed=true
);

// This version of _makeImage should be preferred since it wraps the output
// pointer in a smart pointer
SPIIC _makeImage ( 
    const casacore::String& outfile, const casacore::CoordinateSystem& cSys,
    const casacore::IPosition& shape, bool isMasked=false,
    bool tempAllowed=true
);

  bool makeImage (casacore::ImageInterface<float>*& out, 
		  const casacore::String& outfile, const casacore::CoordinateSystem& cSys,
		  const casacore::IPosition& shape, bool isMasked=false,
		  bool tempAllowed=true);
  // Make an IQUV image with some dummy RM data
  bool  makeIQUVImage (casacore::ImageInterface<float>*& pImOut, const casacore::String& outfile, 
		       double sigma, 
                       double pa0, const casacore::Vector<float>& rm, 
		       const casacore::IPosition& shape,
                       double f0, double dF);
  // Fill IQUV image with casacore::Stokes values from RM data
  bool fillIQUV (casacore::ImageInterface<float>& im, unsigned int stokesAxis,
		 unsigned int spectralAxis, const casacore::Vector<float>& rm, 
		 float pa0);
  // Add noise to Array
  void addNoise (casacore::Array<float>& slice, casacore::Normal& noiseGen);
  // Centre reference pixelin image
  void centreRefPix (casacore::CoordinateSystem& cSys, const casacore::IPosition& shape);
  // Make and define a mask
  bool makeMask(casacore::ImageInterface<float>& out, bool init=false);
  bool makeMask(casacore::ImageInterface<casacore::Complex>& out, bool init=false);
  // What casacore::Stokes type?  Exception if more than one.
  casacore::Stokes::StokesTypes stokesType(const casacore::CoordinateSystem& cSys);


};

} // casa namespace

#endif
