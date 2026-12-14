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

#include <string>

#include <synthesis/ImagerObjects/SIImageStore.h>
/**
 * 
 */
namespace casa{//# NAMESPACE CASA - BEGIN

class SimpleSIImageStore : public SIImageStore
{
public:
	
	SimpleSIImageStore(std::string &imageName,
	       const std::shared_ptr<casacore::ImageInterface<float> > &modelim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &residim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &psfim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &weightim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &restoredim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &maskim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &sumwtim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &gridwtim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &pbim,
	       const std::shared_ptr<casacore::ImageInterface<float> > &restoredpbcorim,
                    const std::shared_ptr<casacore::ImageInterface<float> > &tempworkimage=nullptr,       
		   const bool useweightimage=false);
	
	virtual std::string getType(){return "SimpleSIImageStore";};
	
	virtual std::shared_ptr<casacore::ImageInterface<float> > psf(unsigned int term=0);
	virtual std::shared_ptr<casacore::ImageInterface<float> > residual(unsigned int term=0);
    virtual std::shared_ptr<casacore::ImageInterface<float> > weight(unsigned int term=0);
    virtual std::shared_ptr<casacore::ImageInterface<float> > model(unsigned int term=0);
//    virtual std::shared_ptr<casacore::ImageInterface<casacore::Float> > image(casacore::uInt term=0);
    virtual std::shared_ptr<casacore::ImageInterface<float> > mask(unsigned int term=0);
    virtual std::shared_ptr<casacore::ImageInterface<float> > pb(unsigned int term=0);
  virtual std::shared_ptr<casacore::ImageInterface<float> > tempworkimage(unsigned int term=0);
    virtual std::shared_ptr<casacore::ImageInterface<casacore::Complex> > forwardGrid(unsigned int term=0);
    virtual std::shared_ptr<casacore::ImageInterface<casacore::Complex> > backwardGrid(unsigned int term=0);
    
    virtual std::shared_ptr<casacore::ImageInterface<float> > sumwt(unsigned int term=0);
	
	

  virtual bool hasSensitivity(){return (bool) itsWeight;}
  virtual bool hasPB(){return (bool) itsPB;}

  virtual bool hasMask(){return (bool) itsMask; }
  virtual bool hasModel() {return (bool) itsModel;}
  virtual bool hasPsf() {return (bool) itsPsf;}
  virtual bool hasResidual() {return (bool) itsResidual;}
  //hasResidualImage is not overloaded 
  virtual bool hasResidualImage() {return false;}
  virtual bool hasSumWt() {return (bool) itsSumWt;}
  ///So far no need for overloading this
  //virtual casacore::Bool hasRestored() {return doesImageExist(itsImageName+imageExts(IMAGE));}
  virtual std::shared_ptr<SIImageStore> getSubImageStore(const int facet=0, const int nfacets=1, 
						    const int chan=0, const int nchanchunks=1, 
						    const int pol=0, const int npolchunks=1);
  virtual bool releaseLocks();

private:
  std::shared_ptr<casacore::ImageInterface<float> > itsPsf, itsModel, itsResidual, itsWeight, itsImage, itsSumWt, itsImagePBcor, itsPB, itsTempWorkIm;
  	std::shared_ptr<casacore::ImageInterface<casacore::Complex> > itsForwardGrid, itsBackwardGrid;


	
};
}//# NAMESPACE CASA - END
#endif // SIMPLESIIMAGESTORE_H
