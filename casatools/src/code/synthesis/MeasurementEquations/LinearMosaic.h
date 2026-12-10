/*
 * LinearMosaic.h  Linear mosaicing code
//# Copyright (C) 2015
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

 *
 *
 *  Created on: Feb 24, 2015
 *      Author: kgolap
 */

#ifndef SYNTHESIS_LINEARMOSAIC_H
#define SYNTHESIS_LINEARMOSAIC_H

#include <casacore/casa/Arrays/ArrayFwd.h>
#include <memory>
namespace casacore{

  template<class T> class ImageInterface;
  class CoordinateSystem;
}

namespace casa { //# NAMESPACE CASA - BEGIN
  //Forward declaration
  // <summary> Class that contains functions needed for feathering</summary>

  class LinearMosaic{

  public:
	  LinearMosaic();
	  LinearMosaic(const casacore::String outim, const casacore::String outwgt, const casacore::MDirection& imcen, const int nx, const int ny,
			  const casacore::Quantity cellx=casacore::Quantity(0.0, "arcsec"), const casacore::Quantity celly=casacore::Quantity(0.0, "arcsec"), const int linmostype=2);
	  //casacore::Coordinate System of output image along with the different pointing images and weight images
	  // linmostype 1 or 2.. ie. mosaic in PB or PB^2
	  LinearMosaic(const casacore::String outim, const casacore::String outwgt, const casacore::MDirection& imcen, const int nx, const int ny,
                                  casacore::Vector<std::shared_ptr<casacore::ImageInterface<float> > >& ims,
                                  casacore::Vector<std::shared_ptr<casacore::ImageInterface<float> > >& wgtims, const int linmostype=2);
	  bool makeMosaic(casacore::ImageInterface<float>& outim, casacore::ImageInterface<float>& outwgt,
			  casacore::Vector<std::shared_ptr<casacore::ImageInterface<float> > >& ims,
			  casacore::Vector<std::shared_ptr<casacore::ImageInterface<float> > >& wgtims);
	  bool makeMosaic(casacore::Vector<std::shared_ptr<casacore::ImageInterface<float> > >& ims,
                           casacore::Vector<std::shared_ptr<casacore::ImageInterface<float> > >& wgtims);

	  // outim is weighted 0: flux correct, 1: flat noise, 2: noise optimal
	  void setOutImages(casacore::ImageInterface<float>& outim, casacore::ImageInterface<float>& outwgt, const int imageWeightType=1, const int weightType=2);
	  // Disk based image of the above
	  void setlinmostype(const int linmostype);
	  void saultWeightImage(const casacore::String& outimname, const float& fracPeakWgt);
	  void setOutImages(const casacore::String& outim, const casacore::String& outwgt, const int imageWeightType=1, const int weightType=2);
  private:
	  bool addOnToImage(casacore::ImageInterface<float>& outim, casacore::ImageInterface<float>& outwgt, const casacore::ImageInterface<float>& inIm,
			  const casacore::ImageInterface<float>& inWgt, bool unWeightOutImage=true);
	  void makeEmptyImage(const casacore::String imagename, const casacore::CoordinateSystem& cs, const casacore::MDirection& imcen, const int nx, const int ny, const int npol, const int nchan);
	  void createOutImages(const casacore::CoordinateSystem& cs, const int npol, const int nchan );
	  std::shared_ptr<casacore::ImageInterface<float> > outImage_p, outWgt_p;
	  casacore::String outImName_p, outWgtName_p;
	  int nx_p, ny_p;
	  casacore::MDirection imcen_p;
	  casacore::Quantity cellx_p, celly_p;

	  int imageWeightType_p, weightType_p;
	  int linmosType_p;
};



} //# NAMESPACE CASA - END



#endif /* SYNTHESISLINEARMOSAIC_H */
