//# tImageFFT.cc: test ImageFFT class
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2003,2004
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
//# $Id: tImageFFT.cc 20567 2009-04-09 23:12:39Z gervandiepen $
// 
//
#include <string>
#include <casacore/tables/Tables/TableUtil.h>
#include <casa/aips.h>
#include <casa/Arrays/MaskArrLogi.h>
#include <casa/Arrays/ArrayMath.h>
#include <scimath/Mathematics/FFTServer.h>
#include <casa/BasicMath/Math.h>
#include <casa/Exceptions/Error.h>
#include <casa/Inputs/Input.h>
#include <casa/Logging.h>
#include <casa/BasicSL/String.h>
#include <casa/OS/EnvVar.h>
#include <imageanalysis/ImageAnalysis/ImageFFT.h>
#include <images/Regions/ImageRegion.h>
#include <images/Images/PagedImage.h>
#include <lattices/LRegions/LCPagedMask.h>

#include <casa/iostream.h>

#include <casa/namespace.h>

using namespace casa;

void checkNumbers (const ImageInterface<float>& rIn,
                   const ImageInterface<float>& rOut,
                   const ImageInterface<float>& iOut,
                   const ImageInterface<float>& aOut,
                   const ImageInterface<float>& pOut,
                   const ImageInterface<Complex>& cOut);

void checkNumbers (const ImageInterface<float>& rIn,
                   const ImageInterface<float>& rOut,
                   const ImageInterface<float>& iOut,
                   const ImageInterface<float>& aOut,
                   const ImageInterface<float>& pOut,
                   const ImageInterface<Complex>& cOut,
                   const Vector<bool>& axes);

void makeMask(ImageInterface<float>& out);
void makeMask(ImageInterface<Complex>& out);

int main (int argc, const char* argv[])
{
try {

   Input inputs(1);
   inputs.version ("$Revision: 20567 $");

   std::string casapath = EnvironmentVariable::get("CASAPATH");
   if (casapath.empty()) {
       cerr << "CASAPATH env variable not defined. Can't find fixtures. Did you source the casainit.(c)sh file?" << endl;
       return 1;
   }

   std::string *parts = new std::string[2];
   split(casapath, parts, 2, std::string(" "));
   std::string datadir = parts[0] + "/data/regression/unittest/imageanalysis/ImageAnalysis/";
   delete [] parts;



// Get inputs

   std::string name = datadir + "test_image.im";
   inputs.create("in", name, "Input file name");
   inputs.create("axes", "-10", "axes");
   inputs.readArguments(argc, argv);

   const std::string in = inputs.getString("in");
   const Block<int> axes = inputs.getIntArray("axes");
   LogOrigin lor("tImageFFT", "main()", WHERE);
   LogIO os(lor);
 

// Check image name and get image data type. 

   if (in.empty()) {
      os << LogIO::NORMAL << "You must specify the image file name" << LogIO::POST;
      return 1;
   }
//
   DataType imageType = imagePixelType(in);
   if (imageType==TpFloat) {
      os << LogIO::NORMAL << "Create images" << LogIO::POST;

// Make images

      PagedImage<float> inImage(in, true);
//
      {
        IPosition outShape(inImage.shape());
        PagedImage<float> outReal(outShape, inImage.coordinates(), "tImageFFT_tmp_real.img");
        if (inImage.isMasked()) makeMask(outReal);
        PagedImage<float> outImag(outShape, inImage.coordinates(), "tImageFFT_tmp_imag.img");
        if (inImage.isMasked()) makeMask(outImag);
        PagedImage<float> outAmp(outShape, inImage.coordinates(), "tImageFFT_tmp_amp.img");
        if (inImage.isMasked()) makeMask(outAmp);
        PagedImage<float> outPhase(outShape, inImage.coordinates(), "tImageFFT_tmp_phase.img");
        if (inImage.isMasked()) makeMask(outPhase);
        PagedImage<Complex> outComplex(outShape, inImage.coordinates(), "tImageFFT_tmp_complex.img");
        if (inImage.isMasked()) makeMask(outComplex);

// FFT the sky only

        {
           os << LogIO::NORMAL << "FFT the sky" << LogIO::POST;
           ImageFFT<float> fft;
           fft.fftsky(inImage);
           Array<float> rArray0 = inImage.get();
//
           os << LogIO::NORMAL << "Get FFT and check values" << LogIO::POST;
           fft.getReal(outReal);
           fft.getImaginary(outImag);
           fft.getAmplitude(outAmp);
           fft.getPhase(outPhase);
           fft.getComplex(outComplex);
//
           checkNumbers(inImage, outReal, outImag, outAmp, outPhase, 
                        outComplex);

// Copy constructor

           os << LogIO::NORMAL << "Copy constructor, get FFT and check values" << LogIO::POST;
           ImageFFT<float> fft2(fft);
           fft2.getReal(outReal);
           fft2.getImaginary(outImag);
           fft2.getAmplitude(outAmp);
           fft2.getPhase(outPhase);
           fft2.getComplex(outComplex);
//
           checkNumbers(inImage, outReal, outImag, outAmp, outPhase, 
                        outComplex);

// Assignment operator

           os << LogIO::NORMAL << "Assignment operator, get FFT and check values" << LogIO::POST;
           ImageFFT<float> fft3;
           fft3 = fft2;
           fft3.getReal(outReal);
           fft3.getImaginary(outImag);
           fft3.getAmplitude(outAmp);
           fft3.getPhase(outPhase);
           fft3.getComplex(outComplex);
//
           checkNumbers(inImage, outReal, outImag, outAmp, outPhase, 
                        outComplex);
        }


// Multi dimensional FFT.  

        {
           os << LogIO::NORMAL << "FFT all dimensions" << LogIO::POST;
           IPosition outShape(inImage.shape());
           PagedImage<float> outReal2(outShape, inImage.coordinates(), "tImageFFT_tmp_real2.img");
           if (inImage.isMasked()) makeMask(outReal2);
           PagedImage<float> outImag2(outShape, inImage.coordinates(), "tImageFFT_tmp_imag2.img");
           if (inImage.isMasked()) makeMask(outImag2);
           PagedImage<float> outAmp2(outShape, inImage.coordinates(), "tImageFFT_tmp_amp2.img");
           if (inImage.isMasked()) makeMask(outAmp2);
           PagedImage<float> outPhase2(outShape, inImage.coordinates(), "tImageFFT_tmp_phase2.img");
           if (inImage.isMasked()) makeMask(outPhase2);
           PagedImage<Complex> outComplex2(outShape, inImage.coordinates(), "tImageFFT_tmp_complex2.img");
           if (inImage.isMasked()) makeMask(outComplex2);
//
           Vector<bool> which(inImage.ndim(), true);
           if (axes.nelements()==1 && axes[0]==-10) {
              ;
           } else {
              for (unsigned int i=0; i<inImage.ndim(); i++) {
                 bool found = false;
                 for (unsigned int j=0; j<axes.nelements(); j++) {
                   if (axes[j]==int(i)) found = true;
                 }
                 which(i) = found;
              }
           }
//
           ImageFFT<float> fft;
           fft.fft(inImage, which);
           fft.getReal(outReal2);
           fft.getImaginary(outImag2);
           fft.getAmplitude(outAmp2);
           fft.getPhase(outPhase2);
           fft.getComplex(outComplex2);
//
           checkNumbers (inImage, outReal2, outImag2, outAmp2, outPhase2, 
                         outComplex2, which);
        }
      }

// Delete output files

      TableUtil::deleteTable(std::string("tImageFFT_tmp_real.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_imag.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_amp.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_phase.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_complex.img"), true);
//
      TableUtil::deleteTable(std::string("tImageFFT_tmp_real2.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_imag2.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_amp2.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_phase2.img"), true);
      TableUtil::deleteTable(std::string("tImageFFT_tmp_complex2.img"), true);
   } else {
      os << LogIO::NORMAL << "images of type " << int(imageType)
	 << " not yet supported" << LogIO::POST;
      return 1;
   }
}

  catch (AipsError x) {
     cerr << "aipserror: error " << x.getMesg() << endl;
     return 1;
  } 

  return 0;
}



void checkNumbers (const ImageInterface<float>& rIn,
                   const ImageInterface<float>& rOut,
                   const ImageInterface<float>& iOut,
                   const ImageInterface<float>& aOut,
                   const ImageInterface<float>& pOut,
                   const ImageInterface<Complex>& cOut)
//
// Make tests on first plane of image only as ImageFFT
// only FFTs the sky plane whereas FFTServer does a
// multi-dimensional FFT
//
{
// Fill a complex array with the real input
// image.  Replace masked values by zero
      
      IPosition blc(rIn.ndim(),0);
      IPosition shape(rIn.shape());
      for (unsigned int i=0; i<rIn.ndim(); i++) {
         if (i>1) shape(i) = 1;
      }
      Array<float> r0 = rIn.getSlice(blc, shape, true);
      Array<bool> m0 = rIn.getMaskSlice(blc, shape, true);
      if (rIn.isMasked()) {
         bool deleteIt1, deleteIt2;
         float* pP = r0.getStorage(deleteIt1);
         const bool*  pM = m0.getStorage(deleteIt2);
         for (int i=0; i<r0.shape().product(); i++) {
            if (!pM[i]) pP[i] = 0.0;
         }
         r0.putStorage(pP, deleteIt1);
         m0.freeStorage(pM, deleteIt2);
      }
//
      Array<Complex> c(r0.shape());
      convertArray(c, r0);

// Make FFT server and FFT

      FFTServer<float,Complex> fftServer(c.shape(),FFTEnums::COMPLEX);
      fftServer.fft(c, true);

// Check numbers

      AlwaysAssert(allNear(rOut.getSlice(blc,shape,true), real(c), 1e-6), AipsError);
      AlwaysAssert(allNear(iOut.getSlice(blc,shape,true), imag(c), 1e-6), AipsError);
      AlwaysAssert(allNear(aOut.getSlice(blc,shape,true), amplitude(c), 1e-6), AipsError);
      AlwaysAssert(allNear(pOut.getSlice(blc,shape,true), phase(c), 1e-6), AipsError);
      AlwaysAssert(allNear(cOut.getSlice(blc,shape,true), c, 1e-6), AipsError);
}


void checkNumbers (const ImageInterface<float>& rIn,
                   const ImageInterface<float>& rOut,
                   const ImageInterface<float>& iOut,
                   const ImageInterface<float>& aOut,
                   const ImageInterface<float>& pOut,
                   const ImageInterface<Complex>& cOut,
                   const Vector<bool>& axes)
{

// Can only check if all axes transformed

   for (unsigned int i=0; i<axes.nelements(); i++) {
      if (!axes(i)) return;
   }
      
 
// Fill a complex array with the real input
// image.  Replace masked values by zero
      
      Array<float> r0 = rIn.get();
      Array<bool> m0 = rIn.getMask();
      if (rIn.isMasked()) {
         bool deleteIt1, deleteIt2;
         float* pP = r0.getStorage(deleteIt1);
         const bool*  pM = m0.getStorage(deleteIt2);
         for (int i=0; i<r0.shape().product(); i++) {
            if (!pM[i]) pP[i] = 0.0;
         }
         r0.putStorage(pP, deleteIt1);
         m0.freeStorage(pM, deleteIt2);
      }
//
      Array<Complex> c(r0.shape());
      convertArray(c, r0);

// Make FFT server and FFT

      FFTServer<float,Complex> fftServer(c.shape(),FFTEnums::COMPLEX);
      fftServer.fft(c, true);

// Check numbers

      AlwaysAssert(allNear(rOut.get(), real(c), 1e-6), AipsError);
      AlwaysAssert(allNear(iOut.get(), imag(c), 1e-6), AipsError);
      AlwaysAssert(allNear(aOut.get(), amplitude(c), 1e-6), AipsError);
      AlwaysAssert(allNear(pOut.get(), phase(c), 1e-6), AipsError);
      AlwaysAssert(allNear(cOut.get(), c, 1e-6), AipsError);
}



void makeMask(ImageInterface<float>& out)
{
   out.makeMask ("mask0", true, true);
}

void makeMask(ImageInterface<Complex>& out)
{
   out.makeMask ("mask0", true, true);
}
