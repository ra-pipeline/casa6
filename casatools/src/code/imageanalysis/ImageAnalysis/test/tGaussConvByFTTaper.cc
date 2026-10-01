//# tGaussConvByFTTaper.cc:  this tests Image2DConvolver::convByMultiplyGaussInFT
//# Copyright (C) 2016
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU  General Public
//# License for more details.
//#
//# You should have received a copy of the GNU  General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$


#include <casacore/casa/aips.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/ImageConcat.h>
#include <casacore/casa/namespace.h>
#include <casacore/scimath/Mathematics/FFTPack.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>
#include <imageanalysis/ImageAnalysis/Image2DConvolver.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace casa;
int main(int argc, char **argv)
{
 
  try{ 
    

 Matrix<Double> xform(2,2);
   xform = 0.0;
   xform.diagonal() = 1.0;
   DirectionCoordinate dc(MDirection::J2000, Projection::SIN, Quantity(20.0,"deg"), Quantity(20.0, "deg"),
                          Quantity(0.5, "arcsec"), Quantity(0.5,"arcsec"),
                          xform, 50.0, 50.0, 999.0, 
                          999.0);
   Vector<Int> whichStokes(1, Stokes::I);
   StokesCoordinate stc(whichStokes);
   SpectralCoordinate spc(MFrequency::LSRK, 1.5e9, 1e6, 0.0 , 1.420405752E9);
   CoordinateSystem cs;
   cs.addCoordinate(dc); cs.addCoordinate(stc); cs.addCoordinate(spc);
   Int x=1000; Int y=1000;
   std::shared_ptr<ImageInterface<Float> > im(new PagedImage<Float>(IPosition(4,x,y,1,1), cs, "gulu0.image"));
   im->set(0.0);
   im->putAt(Float(3.0),IPosition(4,x/100*20,y/100*80,0,0));
   im->putAt (4.0,IPosition(4,x/100*60,y/100*70,0,0));
   im->putAt(1.0,IPosition(4,x/100*10,y/100*10,0,0));
   im->putAt(2.0,IPosition(4,x/100*75,y/100*25,0,0));
   im->setUnits("Jy/pixel");
   static_cast<PagedImage<Float> &>(*im).table().markForDelete();
   Record dummyRec=Record();
    //String convimname("temp_convim");
    Image2DConvolver<Float> convolver(im, &dummyRec, String(""), String("doodoo.image"), True);
   Quantity bmaj(5,"arcsec");
    Quantity bmin(2,"arcsec");
    Quantity bpa(30, "deg");
    std::shared_ptr<ImageInterface<Float> > im2=convolver.convByMultiplyGaussInFT(bmaj, bmin, bpa);
    //std::shared_ptr<ImageInterface<Float> > im2(new PagedImage<Float>( "doodoo.image"));
   static_cast<PagedImage<Float> &>(*im2).table().markForDelete();
  
     Image2DConvolver<Float> convolver2(im2, &dummyRec, String(""), String("doodoo2.image"), True);
     bmaj=Quantity(7,"arcsec");
    bmin=Quantity(2,"arcsec");
    bpa=Quantity(90, "deg");
     std::shared_ptr<ImageInterface<Float> > im3=convolver2.convByMultiplyGaussInFT(bmaj, bmin, bpa);
     double beamArea1=im2->imageInfo().getBeamAreaInPixels(0,0,dc);
     double beamArea2=im3->imageInfo().getBeamAreaInPixels(0,0,dc);
      static_cast<PagedImage<Float> &>(*im3).table().markForDelete();
     Float totFlux1=sum(im2->get())/beamArea1;
     Float totFlux2=sum(im3->get())/beamArea2;
     ThrowIf(std::abs(totFlux1 - 10.0) <= std::numeric_limits<Float>::epsilon(), "flux after first convolution is not conserved");
     ThrowIf(std::abs(totFlux2 - 10.0) <= std::numeric_limits<Float>::epsilon(), "flux after second convolution is not conserved");
     
   }catch( AipsError e ){
    cout << "Exception ocurred." << endl;
    cout << e.getMesg() << endl;
    cout << "Fail" << endl;
    return -1;
  }
  cout << "OK"<< endl;
  return 0;

};
