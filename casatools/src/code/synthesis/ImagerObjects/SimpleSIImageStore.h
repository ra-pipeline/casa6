/*
 * SimpleSIImageStore is an implementation without much checking the caller must make sure pointers exist before using them
 * Copyright (C) 2019  Associated Universities, Inc. Washington DC, USA.
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 * 
 * 
 * Queries concerning CASA should be submitted at
 *        https://help.nrao.edu
 *
 *         Postal address: CASA Project Manager 
 *         National Radio Astronomy Observatory
 *         520 Edgemont Road
 *         Charlottesville, VA 22903-2475 USA
 */

#ifndef SYNTHESIS_SIMPLESIIMAGESTORE_H
#define SYNTHESIS_SIMPLESIIMAGESTORE_H
#include <stdcasa/CasaSTL/CasaImagerTypes.h>

#include <synthesis/ImagerObjects/SIImageStore.h>
/**
 * 
 */
namespace casa{//# NAMESPACE CASA - BEGIN

class SimpleSIImageStore : public SIImageStore
{
public:
	
	SimpleSIImageStore(stl::String &imageName,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &modelim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &residim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &psfim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &weightim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &restoredim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &maskim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &sumwtim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &gridwtim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &pbim,
	       const stl::CountedPtr<stl::ImageInterface<stl::Float> > &restoredpbcorim,
                    const stl::CountedPtr<stl::ImageInterface<stl::Float> > &tempworkimage=nullptr,       
		   const stl::Bool useweightimage=false);
	
	virtual stl::String getType(){return "SimpleSIImageStore";};
	
	virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > psf(stl::uInt term=0);
	virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > residual(stl::uInt term=0);
    virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > weight(stl::uInt term=0);
    virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > model(stl::uInt term=0);
//    virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > image(stl::uInt term=0);
    virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > mask(stl::uInt term=0);
    virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > pb(stl::uInt term=0);
  virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > tempworkimage(stl::uInt term=0);
    virtual stl::CountedPtr<stl::ImageInterface<stl::Complex> > forwardGrid(stl::uInt term=0);
    virtual stl::CountedPtr<stl::ImageInterface<stl::Complex> > backwardGrid(stl::uInt term=0);
    
    virtual stl::CountedPtr<stl::ImageInterface<stl::Float> > sumwt(stl::uInt term=0);
	
	

  virtual stl::Bool hasSensitivity(){return (bool) itsWeight;}
  virtual stl::Bool hasPB(){return (bool) itsPB;}

  virtual stl::Bool hasMask(){return (bool) itsMask; }
  virtual stl::Bool hasModel() {return (bool) itsModel;}
  virtual stl::Bool hasPsf() {return (bool) itsPsf;}
  virtual stl::Bool hasResidual() {return (bool) itsResidual;}
  //hasResidualImage is not overloaded 
  virtual stl::Bool hasResidualImage() {return false;}
  virtual stl::Bool hasSumWt() {return (bool) itsSumWt;}
  ///So far no need for overloading this
  //virtual stl::Bool hasRestored() {return doesImageExist(itsImageName+imageExts(IMAGE));}
  virtual stl::CountedPtr<SIImageStore> getSubImageStore(const stl::Int facet=0, const stl::Int nfacets=1, 
						    const stl::Int chan=0, const stl::Int nchanchunks=1, 
						    const stl::Int pol=0, const stl::Int npolchunks=1);
  virtual stl::Bool releaseLocks();

private:
  stl::CountedPtr<stl::ImageInterface<stl::Float> > itsPsf, itsModel, itsResidual, itsWeight, itsImage, itsSumWt, itsImagePBcor, itsPB, itsTempWorkIm;
  	stl::CountedPtr<stl::ImageInterface<stl::Complex> > itsForwardGrid, itsBackwardGrid;


	
};
}//# NAMESPACE CASA - END
#endif // SIMPLESIIMAGESTORE_H