//# tCasaImageOpener.cc: This program tests the CasaImageOpener class
//# Copyright (C) 2015
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This program is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by the Free
//# Software Foundation; either version 2 of the License, or (at your option)
//# any later version.
//#
//# This program is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
//# more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with this program; if not, write to the Free Software Foundation, Inc.,
//# 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$
#include <string>
#include <casa/iostream.h>
#include <casa/aips.h>
#include <coordinates/Coordinates/CoordinateUtil.h>
#include <images/Images/ImageConcat.h>
#include <images/Images/PagedImage.h>
#include <images/Images/TempImage.h>
#include <images/Images/ImageOpener.h>
#include <casa/OS/Directory.h>

using namespace std;
using namespace casacore;

bool copyImages(const std::string& dirname, Vector<std::string>& images){
  
  {
    File elfil(dirname);
    if(elfil.exists()){
      std::string command = "rm -rf "+dirname;
      system(command.c_str());

    }
  }
  Directory eldir(dirname);
  eldir.create();
  std::string rootdir=eldir.path().absoluteName();
  for (unsigned int k=0; k< images.nelements(); ++k){
    Path elpath(images[k]);
    std::string newimage=rootdir+"/"+elpath.baseName();
    system(std::string("cp -rf "+images[k]+ " "+ newimage).c_str());
    
  }

  return true;

}

bool testImage(const std::string& image){
  LatticeBase * latt=nullptr;
  latt=ImageOpener::openImage(image);
  AlwaysAssertExit(latt);
  DataType dtype = TpOther;
  dtype=latt->dataType();
  AlwaysAssertExit(dtype==TpFloat);
  AlwaysAssertExit((latt->shape()[3])==2);

  return true;
}
int main() {
  try {

// Make some Arrays

    IPosition shape(4,5,10, 1,1);
    Array<float> a1(shape);
    Array<float> a2(shape);
      int i, j;
      for (i=0; i<shape(0); i++) {
	for (j=0; j<shape(1); j++) {
	  a1(IPosition(4,i,j,0,0)) = i + j;
	  a2(IPosition(4,i,j,0,0)) = -i - j;
        }
      }

// Make some PagedImages and give them a mask
      {
	PagedImage<float> im1(shape, CoordinateUtil::defaultCoords4D(),
			      "tImageConcat_tmp1.img");
	PagedImage<float> im2(shape, CoordinateUtil::defaultCoords4D(),
			      "tImageConcat_tmp2.img");
	im1.makeMask("mask0", true, true, true, true); 
	im2.makeMask("mask0", true, true, true, false);
	im1.put(a1); 
	im2.put(a2);

	// Make a MaskedLattice as well
	
	ArrayLattice<float> al1(a1);
	SubLattice<float> ml1(al1);
	
//
      {
	cout << "Axis 0, PagedImages (masks)" << endl;
	
	// Concatenate along Spectral axis

	ImageConcat<float> lc (3, true);
	lc.setImage(im1, true);
	lc.setImage(im2, true);
	
	// Find output shape

	lc.save("virtualConcat1.image");
	
	// Make output
	IPosition outShape=lc.shape();
	PagedImage<float> ml3(outShape, CoordinateUtil::defaultCoords4D(),
			      "tImageConcat_tmp3.img");
	ml3.makeMask("mask0", true, true, true, true);
	
	// Copy to output
	
	ml3.copyData(lc);
	ml3.pixelMask().put(lc.getMask());
      }
      }
      Vector<std::string> images(3);
      images[0]="tImageConcat_tmp1.img";
      images[1]="tImageConcat_tmp2.img";
      images[2]="virtualConcat1.image";
      copyImages("virtualConcat2.image", images);
      AlwaysAssertExit(ImageOpener::imageType("virtualConcat1.image")==ImageOpener::IMAGECONCAT);
      testImage("virtualConcat1.image");
      AlwaysAssertExit(ImageOpener::imageType("virtualConcat2.image")==ImageOpener::IMAGECONCAT);
      testImage("virtualConcat2.image");
      AlwaysAssertExit(ImageOpener::imageType("tImageConcat_tmp3.img")==ImageOpener::AIPSPP);
      testImage("tImageConcat_tmp3.img");
       
      // 

         

      

  }
  catch(const AipsError& x) {
    cerr << x.getMesg() << endl;
    return 1;
  } 
  cout << "OK" << endl;
  return 0;
}
