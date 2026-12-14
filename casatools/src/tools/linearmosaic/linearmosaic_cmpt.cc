#include <string>
#include <memory>
/***
 * Framework independent implementation file for linearmosaic...
 *
 *   Implemention of the linearmosaic component
 *    linearmosaic.xml.
 * 
 *
 * @author Kumar Golap
 * @version $Id$
 ***/

#include <iostream>
#include <linearmosaic_cmpt.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <synthesis/MeasurementEquations/LinearMosaic.h>
#include <synthesis/MeasurementEquations/Imager.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Utilities/Assert.h>

#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Containers/Record.h>


using namespace std;
using namespace casacore;
using namespace casa;

using namespace casacore;
namespace casac {

linearmosaic::linearmosaic() 
 
{
  // Default constructor
  itsLog = new casacore::LogIO();
  itsMos = new casa::LinearMosaic();
}

linearmosaic::~linearmosaic()
{
  delete itsMos;
  itsMos=NULL;
  delete itsLog;
  itsLog=NULL;
}


bool 
linearmosaic::defineoutputimage(const long nx,
		      const long ny, 
		      const ::casac::variant& cellx,
		      const ::casac::variant& celly,
		      const ::casac::variant& imagecenter,
		      const std::string& outputimage, const std::string& outputweight) {

  bool rstat(false);
  try {
    if(itsMos) delete itsMos;
    itsMos=NULL;
    casacore::MDirection imcen;
    if(!casaMDirection(imagecenter, imcen)){
    	    throw(AipsError("Could not interprete phasecenter parameter"));
    }
    int nX, nY;
    nX=nx;
    nY=ny;
    if(nY < 1)
    nY=nx;
    casacore::Quantity cellX=casaQuantity(cellx);
    casacore::Quantity cellY=casaQuantity(celly);
    itsMos=new LinearMosaic(outputimage, outputweight, imcen, nX, nY,
    			  cellX, cellY);
    rstat = true;
  } catch  (AipsError x) {

    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;
}
//-------------------------------------------------------------------------
bool linearmosaic::setoutputimage(const  std::string& outputimage, const  std::string& outputweight,  long  imageweight, long weighttype){
	 bool rstat(false);
	  try {
		  	  itsMos->setOutImages(outputimage, outputweight, imageweight, weighttype);

		  	  rstat = true;
		  } catch  (AipsError x) {

		    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		    RETHROW(x);
		  }
		  return rstat;

}
///---------------------------------------------------------------------------
bool linearmosaic::setlinmostype(const  std::string& linmostype){
	 bool rstat(false);
	  try {
		  	  int mostype=2;
                          if(std::string(linmostype)==std::string("pbweight"))
		  		  mostype=1;
		  	  itsMos->setlinmostype(mostype);

		  	  rstat = true;
		  } catch  (AipsError x) {

		    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
		    RETHROW(x);
		  }
		  return rstat;

}

  // ---------------------------------------------------------------------
  bool linearmosaic::makemosaic(const casac::variant& inimages,  const casac::variant& inweightimages, const long imagewgttype, const long wgttype){

 bool rstat(true);
  try {

	  casacore::Vector<std::string> images, weightimages;
	  images=toVectorString(toVectorString(inimages, "images"));
	  weightimages=toVectorString(toVectorString(inweightimages, "weightimages"));

	  if(images.nelements() != weightimages.nelements())
		  throw(AipsError("number of images and weightimages not equal"));
	  Vector<std::shared_ptr<ImageInterface<float> > > im(images.nelements()), wgt(images.nelements());
	  for (unsigned int k=0; k < images.nelements(); ++k){

          if(wgttype==1){
                  wgt[k]=std::make_shared<casacore::PagedImage<float>>(weightimages[k]);
          }
          else if(wgttype==2){
        	  PagedImage<float>tmp(weightimages[k]);
                  wgt[k]=std::make_shared<casacore::TempImage<float>>(tmp.shape(), tmp.coordinates());
        	  wgt[k]->copyData((LatticeExpr<float>)(sqrt(abs(tmp))));
		  if(tmp.getDefaultMask() != "")
		    casa::Imager::copyMask(*wgt[k], tmp,  tmp.getDefaultMask());
          }
	  if(imagewgttype==1)
	    im[k]=std::make_shared<casacore::PagedImage<float>>(images[k]);
	  else if(imagewgttype==0){
	    PagedImage<float>tmp(images[k]);
	    im[k]=std::make_shared<casacore::TempImage<float>>(tmp.shape(), tmp.coordinates());
	    im[k]->copyData((LatticeExpr<float>)(tmp*(*wgt[k])));
	    if(tmp.getDefaultMask() != "")
	      casa::Imager::copyMask(*im[k], tmp,  tmp.getDefaultMask());
	  }
	  else if(imagewgttype==2){
	    PagedImage<float>tmp(images[k]);
	    im[k]=std::make_shared<casacore::TempImage<float>>(tmp.shape(), tmp.coordinates());
	    im[k]->copyData((LatticeExpr<float>)(iif(*(wgt[k]) > (0.0),
						     (tmp/(*wgt[k])), 0)));
	    if(tmp.getDefaultMask() != "")
	      casa::Imager::copyMask(*im[k], tmp,  tmp.getDefaultMask());
	  }
	  else
	    throw(AipsError("image is weighted in an unknown fashion"));
	  //rstat=rstat && itsMos->makeMosaic(im, wgt);
	  }
	  rstat=rstat && itsMos->makeMosaic(im, wgt);
    
  } catch  (AipsError x) {

    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
    RETHROW(x);
  }
  return rstat;

  }
  bool linearmosaic::saultweightimage(const  std::string& outputimage,double fracpeak){
	  bool rstat(false);
	 	  try {
	 		  	  itsMos->saultWeightImage(outputimage, float(fracpeak));

	 		  	  rstat = true;
	 		  } catch  (AipsError x) {

	 		    *itsLog << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
	 		    RETHROW(x);
	 		  }
	 		  return rstat;

  }


//

//----------------------------------------------------------------------------

} // casac namespace
