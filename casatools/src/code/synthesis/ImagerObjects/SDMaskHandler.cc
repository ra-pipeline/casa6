//# SDMaskHandler.cc: Implementation of SDMaskHandler classes
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//# $Id$
#include <string>
#include <stack>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/OS/HostInfo.h>
#include <components/ComponentModels/SkyComponent.h>
#include <components/ComponentModels/ComponentList.h>
#include <casacore/images/Images/ImageRegrid.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/images/Regions/RegionManager.h>
#include <casacore/images/Regions/RegionHandler.h>
#include <casacore/images/Regions/WCBox.h>
#include <casacore/images/Regions/WCUnion.h>
#include <imageanalysis/ImageAnalysis/CasaImageBeamSet.h>
#include <imageanalysis/ImageAnalysis/ImageDecomposer.h>
#include <imageanalysis/ImageAnalysis/ImageStatsCalculator.h>
#include <imageanalysis/ImageAnalysis/Image2DConvolver.h>
#include <imageanalysis/ImageAnalysis/ImageRegridder.h>
#include <casacore/casa/OS/File.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/Lattices/TiledLineStepper.h>
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/lattices/Lattices/LatticeUtilities.h>
#include <casacore/lattices/LRegions/LCEllipsoid.h>
#include <casacore/lattices/LRegions/LCUnion.h>
#include <casacore/lattices/LRegions/LCExtension.h>
#include <casacore/lattices/LRegions/LCPagedMask.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/OS/Directory.h>
#include <casacore/tables/Tables/TableLock.h>

#include <sstream>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>

#include <imageanalysis/Annotations/RegionTextList.h>
#include <synthesis/ImagerObjects/SDMaskHandler.h>


using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

  SDMaskHandler::SDMaskHandler()
  {
    itsMax = DBL_MAX;
    itsRms = DBL_MAX;
    itsSidelobeLevel = 0.0;
    //itsPBMaskLevel = 0.0;
    //itsTooLongForFname=false;
#ifdef NAME_MAX
   itsNAME_MAX = NAME_MAX;
#else
   itsNAME_MAX = 255;
#endif

itsTooLongForFname = false;

  }


  SDMaskHandler::~SDMaskHandler()
  {
  }
  
  void SDMaskHandler::resetMask(std::shared_ptr<SIImageStore> imstore)
  {
    imstore->mask()->set(1.0);
    imstore->mask()->unlock();
  }

/***
  void SDMaskHandler::fillMask(std::shared_ptr<SIImageStore> imstore, Vector<String> maskStrings)
  {
      String maskString;
      if (maskStrings.nelements()) {
        for (uInt imsk = 0; imsk < maskStrings.nelements(); imsk++) {
          maskString = maskStrings[imsk];
          fillMask(imstore, maskString);
        }
      }
      else {
        fillMask(imstore, String(""));
      }
  }
***/

  void SDMaskHandler::fillMask(std::shared_ptr<SIImageStore> imstore, Vector<std::string> maskStrings)
  {
    LogIO os( LogOrigin("SDMaskHandler","fillMask",WHERE) );
    std::string maskString;
    try {
      TempImage<float> tempAllMaskImage(imstore->mask()->shape(), imstore->mask()->coordinates(), memoryToUse());
      tempAllMaskImage.set(0.0);
      if (maskStrings.nelements()) {
        //working temp mask image
        TempImage<float> tempMaskImage(imstore->mask()->shape(), imstore->mask()->coordinates(), memoryToUse());
        copyMask(*(imstore->mask()), tempMaskImage);
        for (unsigned int imsk = 0; imsk < maskStrings.nelements(); imsk++) {
          maskString = maskStrings[imsk];
          bool isTable(false);
          bool isCasaImage(false);
          // test
          Path testPath(maskString);
          if (testPath.baseName()==maskString) {
              if (int(maskString.length()) > itsNAME_MAX) 
                  // the string is too long if it is file name or could be region text
                  itsTooLongForFname=true;
          }
          if (maskString!="") {
            if(!itsTooLongForFname)
              isTable = Table::isReadable(maskString); 
            if (!isTable) {
              try {
                if (ImageOpener::imageType(maskString)==ImageOpener::IMAGECONCAT) isCasaImage=true;
                //os <<"IT'S A CONCATImage"<<LogIO::POST;
              } 
              catch (AipsError &x) {
                os <<"cannot find imageType... "<<LogIO::POST;
              }
            }
            else {
              Table imtab = Table(maskString, Table::Old);
              Vector<std::string> colnames = imtab.tableDesc().columnNames();
              if ( colnames[0]=="map" ) isCasaImage=true;
            }  
            if (isCasaImage) {
	      std::shared_ptr<ImageInterface<float> > inmaskptr;
              LatticeBase* latt =ImageOpener::openImage(maskString);
              inmaskptr.reset(dynamic_cast<ImageInterface<float>* >(latt));
              IPosition inShape = inmaskptr->shape();
              IPosition outShape = imstore->mask()->shape();
              int specAxis = CoordinateUtil::findSpectralAxis(inmaskptr->coordinates());
              int inNchan = (specAxis==-1? 1: inShape(specAxis) );
              int outSpecAxis = CoordinateUtil::findSpectralAxis(imstore->mask()->coordinates());
              Vector <Stokes::StokesTypes> inWhichPols, outWhichPols;
              int stokesAxis = CoordinateUtil::findStokesAxis(inWhichPols, inmaskptr->coordinates());
              int inNstokes = (stokesAxis==-1? 1: inShape(stokesAxis) );
              int outStokesAxis = CoordinateUtil::findStokesAxis(outWhichPols, imstore->mask()->coordinates());
              if (inNchan == 1 && outShape(outSpecAxis)>1) {
                os << "Extending mask image: " << maskString << LogIO::POST;
                expandMask(*inmaskptr, tempMaskImage);
              }
              else if(inNstokes == 1 && outShape(outStokesAxis) > 1 ) {
                os << "Extending mask image along Stokes axis: " << maskString << LogIO::POST;
                expandMask(*inmaskptr, tempMaskImage);
              }
              else {
                os << "Copying mask image: " << maskString << LogIO::POST;
                copyMask(*inmaskptr, tempMaskImage);
              }
            }// end of readable table
            else {
              //
              std::unique_ptr<Record> myrec(nullptr);
              try {
                if (!itsTooLongForFname) {
                  myrec.reset(RegionManager::readImageFile(maskString,std::string("temprgrec")));
                  if (myrec!=0) {
                    bool ret(false);
                    Matrix<Quantity> dummyqmat;
                    Matrix<float> dummyfmat;
                    ret=SDMaskHandler::regionToImageMask(tempMaskImage, myrec.get(), dummyqmat, dummyfmat);
                    if (!ret) cout<<"regionToImageMask failed..."<<endl;
                      os << "Reading region record mask: " << maskString << LogIO::POST;
                  }
                }
                else {
                    // skip to check the mask as a direct region text input
                    throw(AipsError("Too long for filename. Try the string as a direct region text"));
                }
              }
              catch (AipsError &x) {
                try {
                  ImageRegion* imageRegion=0;
                  os << LogIO::NORMAL3<< "Reading text mask: " << maskString << LogIO::POST;
                  SDMaskHandler::regionTextToImageRegion(maskString, tempMaskImage, imageRegion);
                  if (imageRegion!=0)
                    SDMaskHandler::regionToMask(tempMaskImage,*imageRegion, float(1.0));
                }
                catch (AipsError &x) {
                  os << LogIO::WARN << maskString << "is invalid mask. Skipping this mask..." << LogIO::POST;
                }
              }
            }// end of region string
          }// end of non-emtpy maskstring
         
          LatticeExpr<float> addedmask( tempMaskImage + tempAllMaskImage ); 
          tempAllMaskImage.copyData( LatticeExpr<float>( iif(addedmask > 0.0, 1.0, 0.0) ) );
        }
        imstore->mask()->copyData(tempAllMaskImage);
        imstore->mask()->unlock();
      }
    } catch( AipsError &x )
      {
	throw(AipsError("Error in constructing "+ imstore->getName() +".mask from " + maskString + " : " + x.getMesg()));
      }
  }


  
  void SDMaskHandler::fillMask(std::shared_ptr<SIImageStore> imstore, std::string maskString)
  {

    try {
      
      //// imstore->mask() will return a pointer to an ImageInterface (allocation happens on first access). 
      
      //    cout << "Call makeMask here to fill in " << imstore->mask()->name() << " from " << maskString <<  ". For now, set mask to 1 inside a central box" << endl;
      
      //interpret maskString 
      if (maskString !="") {
        bool isTable(false);
        Path testPath(maskString);
        if (testPath.baseName() == maskString) { 
            if (int(maskString.length()) > itsNAME_MAX)  
                itsTooLongForFname=true;
        }
        if (!itsTooLongForFname) 
          isTable = Table::isReadable(maskString);
	//if (!itsTooLongForFname && Table::isReadable(maskString) ) {
	if ( isTable ) {
	  Table imtab = Table(maskString, Table::Old);
	  Vector<std::string> colnames = imtab.tableDesc().columnNames();
	  if ( colnames[0]=="map" ) {
	    
	    // looks like a CASA image ... probably should check coord exists in the keyword also...
	    //          cout << "copy this input mask...."<<endl;
	    PagedImage<float> inmask(maskString); 
	    IPosition inShape = inmask.shape();
	    IPosition outShape = imstore->mask()->shape();
	    int specAxis = CoordinateUtil::findSpectralAxis(inmask.coordinates());
	    int outSpecAxis = CoordinateUtil::findSpectralAxis(imstore->mask()->coordinates());
	    if (inShape(specAxis) == 1 && outShape(outSpecAxis)>1) {
	      expandMask(inmask, *(imstore->mask()));
	    }
	    else {
	      copyMask(inmask, *(imstore->mask()));
	    }
	  }// end of ''map''
	}// end of readable table
	else {
	  ImageRegion* imageRegion=0;
	  SDMaskHandler::regionTextToImageRegion(maskString, *(imstore->mask()), imageRegion);
	  if (imageRegion!=0)
	    SDMaskHandler::regionToMask(*(imstore->mask()),*imageRegion, float(1.0));
	}// end of region string
      }
      else { 
	/////// Temporary code to set a mask in the inner quarter.
	/////// This is only for testing... should go when 'maskString' can be used to fill it in properly. 
	IPosition imshp = imstore->mask()->shape();
	AlwaysAssert( imshp.nelements() >=2 , AipsError );
	
	Slicer themask;
	IPosition blc(imshp.nelements(), 0);
	IPosition trc = imshp-1;
	IPosition inc(imshp.nelements(), 1);
	
	blc(0)=int(imshp[0]*0.25);
	blc(1)=int(imshp[1]*0.25);
	trc(0)=int(imshp[0]*0.75);
	trc(1)=int(imshp[1]*0.75);
	
	LCBox::verify(blc, trc, inc, imshp);
	Slicer imslice(blc, trc, inc, Slicer::endIsLast);
	
	std::shared_ptr<ImageInterface<float> >  referenceImage( new SubImage<float>(*(imstore->mask()), imslice, true) );
	referenceImage->set(1.0);
      }

      imstore->mask()->unlock();
   
    } catch( AipsError &x )
      {
	throw(AipsError("Error in constructing "+ imstore->getName() +".mask from " + maskString + " : " + x.getMesg()));
      }
  }
  
  //void SDMaskHandler::makeMask()
   std::shared_ptr<ImageInterface<float> > SDMaskHandler::makeMask(const std::string& maskName, const Quantity threshold,
   //void SDMaskHandler::makeMask(const String& maskName, const Quantity threshold,
                               ImageInterface<float>& tempim)
   //                             ImageInterface<Float>& tempim,
   //                           ImageInterface<Float> *newMaskImage)
  {
    LogIO os( LogOrigin("SDMaskHandler","makeMask",WHERE) );
    //
    // create mask from a threshold... Imager::mask()...
    //default handling?
    std::string maskFileName(maskName);
    if ( maskFileName=="" ) { 
      maskFileName = tempim.name() + ".mask";
    }
    if (!cloneImShape(tempim, maskFileName)) {
      throw(AipsError("Cannot make a mask from "+tempim.name()));
    }
    PagedImage<float> *newMaskImage = new PagedImage<float>(maskFileName, TableLock::AutoNoReadLocking);
    //newMaskImage = PagedImage<Float>(maskFileName, TableLock::AutoNoReadLocking);
    //PagedImage<Float>(maskFileName, TableLock::AutoNoReadLocking);
    StokesImageUtil::MaskFrom(*newMaskImage, tempim, threshold);
    return std::shared_ptr<ImageInterface<float> >(newMaskImage);
  }

  //Bool SDMaskHandler::regionToImageMask(const String& maskName, Record* regionRec, Matrix<Quantity>& blctrcs,
  bool SDMaskHandler::regionToImageMask(ImageInterface<float>& maskImage, const Record* regionRec, const Matrix<Quantity>& blctrcs,
            const Matrix<float>& circles, const float& value) {

    LogIO os(LogOrigin("imager", "regionToImageMask", WHERE));

    try {
      //PagedImage<Float> tempmask(TiledShape(maskImage->shape(),
      //                                    maskImage->niceCursorShape()), maskImage->coordinates(), tempfname);
      std::shared_ptr<ImageInterface<float> > tempmask;
      tempmask.reset( new TempImage<float>(TiledShape(maskImage.shape(),maskImage.niceCursorShape()), maskImage.coordinates(), memoryToUse() ) );
      //tempmask = new PagedImage<Float>(maskImage.shape(), maskImage.coordinates(),"__tmp_rgmask");
      tempmask->copyData(maskImage);

      CoordinateSystem cSys=tempmask->coordinates();
      //maskImage.table().markForDelete();
      ImageRegion *boxregions=0;
      ImageRegion *circleregions=0;
      RegionManager regMan;
      regMan.setcoordsys(cSys);
      if (blctrcs.nelements()!=0){
        boxRegionToImageRegion(*tempmask, blctrcs, boxregions);
      }
      if (circles.nelements()!=0) {
        circleRegionToImageRegion(*tempmask, circles, circleregions);
      } 
      ImageRegion* recordRegion=0;
      if(regionRec !=0){
      //if(regionRec.nfields() !=0){
        recordRegionToImageRegion(regionRec, recordRegion);
      }
   
      ImageRegion *unionReg=0;
      if(boxregions!=0 && recordRegion!=0){
        unionReg=regMan.doUnion(*boxregions, *recordRegion);
        delete boxregions; boxregions=0;
        delete recordRegion; recordRegion=0;
      }
      else if(boxregions !=0){
        unionReg=boxregions;
      }
      else if(recordRegion !=0){
        unionReg=recordRegion;
      } 

      if(unionReg !=0){
        regionToMask(*tempmask, *unionReg, value);
        delete unionReg; unionReg=0;
      }
      //As i can't unionize LCRegions and WCRegions;  do circles seperately
      if(circleregions !=0){
        regionToMask(*tempmask, *circleregions, value);
        delete circleregions;
        circleregions=0;
      }
      //maskImage.table().unmarkForDelete();
      maskImage.copyData(*tempmask); 
    }
    catch (AipsError& x) {
      os << "Error in regionToMaskImage() : " << x.getMesg() << LogIO::EXCEPTION;
    }
    return true;
  }

  bool SDMaskHandler::regionToMask(ImageInterface<float>& maskImage, ImageRegion& imageregion, const float& value) 
  {
    SubImage<float> partToMask(maskImage, imageregion, true);
    LatticeRegion latReg=imageregion.toLatticeRegion(maskImage.coordinates(), maskImage.shape());
    ArrayLattice<bool> pixmask(latReg.get());
    LatticeExpr<float> myexpr(iif(pixmask, value, partToMask) );
    partToMask.copyData(myexpr);
    return true;
  }

  void SDMaskHandler::boxRegionToImageRegion(const ImageInterface<float>& maskImage, const Matrix<Quantity>& blctrcs, ImageRegion*& boxImageRegions)
  {
    if(blctrcs.shape()(1) != 4)
      throw(AipsError("Need a list of 4 elements to define a box"));

    CoordinateSystem cSys=maskImage.coordinates();
    RegionManager regMan;
    regMan.setcoordsys(cSys);
    Vector<Quantum<double> > blc(2);
    Vector<Quantum<double> > trc(2);
    int nrow=blctrcs.shape()(0);
    Vector<int> absRel(2, RegionType::Abs);
    Block<const WCRegion *> lesbox(nrow);
    for (int k=0; k < nrow; ++k){
      blc(0) = blctrcs(k,0);
      blc(1) = blctrcs(k,1);
      trc(0) = blctrcs(k,2);
      trc(1) = blctrcs(k,3);
      lesbox[k]= new WCBox (blc, trc, cSys, absRel);
    }
    boxImageRegions=regMan.doUnion(lesbox);
    if (boxImageRegions!=0) {
    }
    for (int k=0; k < nrow; ++k){
      delete lesbox[k];
    }
  }

  void SDMaskHandler::circleRegionToImageRegion(const ImageInterface<float>& maskImage, const Matrix<float>& circles, 
                                         ImageRegion*& circleImageRegions)
  {
    if(circles.shape()(1) != 3)
      throw(AipsError("Need a list of 3 elements to define a circle"));

    CoordinateSystem cSys=maskImage.coordinates();
    RegionManager regMan;
    regMan.setcoordsys(cSys);
    int nrow=circles.shape()(0);
    Vector<float> cent(2);
    cent(0)=circles(0,1); cent(1)=circles(0,2);
    float radius=circles(0,0);
    IPosition xyshape(2,maskImage.shape()(0),maskImage.shape()(1));
    LCEllipsoid *circ= new LCEllipsoid(cent, radius, xyshape);
    //Tell LCUnion to delete the pointers
    LCUnion *elunion= new LCUnion(true, circ);
    //now lets do the remainder
    for (int k=1; k < nrow; ++k){
      cent(0)=circles(k,1); cent(1)=circles(k,2);
      radius=circles(k,0);
      circ= new LCEllipsoid(cent, radius, xyshape);
      elunion=new LCUnion(true, elunion, circ);
    }
    //now lets extend that to the whole image
    IPosition trc(2);
    trc(0)=maskImage.shape()(2)-1;
    trc(1)=maskImage.shape()(3)-1;
    LCBox lbox(IPosition(2,0,0), trc,
               IPosition(2,maskImage.shape()(2),maskImage.shape()(3)) );
    LCExtension linter(*elunion, IPosition(2,2,3),lbox);
    circleImageRegions=new ImageRegion(linter);
    delete elunion;
  }
 
  void SDMaskHandler::recordRegionToImageRegion(const Record* imageRegRec, ImageRegion*& imageRegion )
  //void SDMaskHandler::recordRegionToImageRegion(Record& imageRegRec, ImageRegion*& imageRegion ) 
  {
    if(imageRegRec !=0){
      TableRecord rec1;
      rec1.assign(*imageRegRec);
      imageRegion=ImageRegion::fromRecord(rec1,"");
    }
  }


  void SDMaskHandler::regionTextToImageRegion(const std::string& text, const ImageInterface<float>& regionImage,
                                            ImageRegion*& imageRegion)
  {
    LogIO os( LogOrigin("SDMaskHandler", "regionTextToImageRegion",WHERE) );

     try {
       IPosition imshape = regionImage.shape();
       CoordinateSystem csys = regionImage.coordinates();
       File fname; 
       int maxFileName;
       bool skipfnamecheck(false);
       #ifdef NAME_MAX
         maxFileName=NAME_MAX;
       #else
         maxFileName=255;
       #endif

       Path testPath(text);
       if (testPath.baseName() == text) {
           if (int(text.length()) > maxFileName) 
              // could be direct region text 
              skipfnamecheck=true;
       }
       fname=text; 
       Record* imageRegRec=0;
       Record myrec;

       //Record imageRegRec;
       if (!skipfnamecheck && fname.exists() && fname.isRegular()) {
         RegionTextList  CRTFList(text, csys, imshape);
         myrec = CRTFList.regionAsRecord();
       }
       else { // direct text input....
         Regex rx (Regex::fromPattern("*\\[*\\]*"));
         if (casacore::RegexMatches(text, rx)) {
           RegionTextList CRTFList(csys, text, imshape);
           myrec = CRTFList.regionAsRecord();
           //cerr<<"myrec.nfields()="<<myrec.nfields()<<endl;
         }
         else {
           throw(AipsError("Input mask, '"+text+"' does not exist if it is inteded as a mask file name."+
                 "Or invalid CRTF syntax if it is intended as a direct region specification."));
         }
       }
       imageRegRec = new Record();
       imageRegRec->assign(myrec);
       recordRegionToImageRegion(imageRegRec, imageRegion);
       delete imageRegRec;
     }
     catch (AipsError& x) {
       os << LogIO::SEVERE << "Exception: "<< x.getMesg() << LogIO::POST;
     }  
  }

  void SDMaskHandler::copyAllMasks(const Vector< std::shared_ptr<ImageInterface<float> > > inImageMasks, ImageInterface<float>& outImageMask)
  {
     LogIO os( LogOrigin("SDMaskHandler", "copyAllMasks", WHERE) );

     TempImage<float> tempoutmask(outImageMask.shape(), outImageMask.coordinates(), memoryToUse());
     
     for (unsigned int i = 0; i < inImageMasks.nelements(); i++) {
       copyMask(*inImageMasks(i), tempoutmask);
        outImageMask.copyData( (LatticeExpr<float>)(tempoutmask+outImageMask) );
     }
  }

  void SDMaskHandler::copyMask(const ImageInterface<float>& inImageMask, ImageInterface<float>& outImageMask) 
  {
    LogIO os( LogOrigin("SDMaskHandler", "copyMask", WHERE) );
  
    //output mask coords
    IPosition outshape = outImageMask.shape();
    CoordinateSystem outcsys = outImageMask.coordinates();
    DirectionCoordinate outDirCsys = outcsys.directionCoordinate();
    SpectralCoordinate outSpecCsys = outcsys.spectralCoordinate();
     
    // do regrid   
    IPosition axes(3,0,1,2);
    IPosition inshape = inImageMask.shape();
    CoordinateSystem incsys = inImageMask.coordinates(); 
    DirectionCoordinate inDirCsys = incsys.directionCoordinate();
    SpectralCoordinate inSpecCsys = incsys.spectralCoordinate();
    //Check the conversion layer consistentcy between input and output.
    //Change the frame of the convesion layer in incsys to that of outcsys if different.
    if (inSpecCsys.frequencySystem(true)!=outSpecCsys.frequencySystem(true)) {
      incsys.setSpectralConversion(MFrequency::showType(outSpecCsys.frequencySystem(true)));
    }

    Vector<int> dirAxes = CoordinateUtil::findDirectionAxes(incsys);
    axes(0) = dirAxes(0); 
    axes(1) = dirAxes(1);
    axes(2) = CoordinateUtil::findSpectralAxis(incsys);

    //const String outfilename = outImageMask.name()+"_"+casacore::String(casacore::ValueToString(HostInfo::processID()));

    try {
      // Since regrid along the spectral axis does not seem to work
      // properly, replacing with ImageRegridder 
      //ImageRegrid<Float> imregrid;
      //imregrid.showDebugInfo(1);
      //imregrid.regrid(outImageMask, Interpolate2D::LINEAR, axes, inImageMask); 
      //
      TempImage<float>* inImageMaskptr = new TempImage<float>(inshape,incsys,memoryToUse());
      ArrayLattice<bool> inimmask(inImageMask.getMask());
      inImageMaskptr->copyData((LatticeExpr<float>)(inImageMask * iif(inimmask,1.0,0.0)) );
      //
      SPCIIF tempim(inImageMaskptr);
      SPCIIF templateim(new TempImage<float>(outshape,outcsys, memoryToUse()));
      Record* dummyrec = 0;
      //ImageRegridder regridder(tempim, outfilename, templateim, axes, dummyrec, "", true, outshape);
      //TTDEBUG
      ImageRegridder<float> regridder(tempim, "", templateim, axes, dummyrec, "", true, outshape);
      regridder.setMethod(Interpolate2D::LINEAR);
      SPIIF retim = regridder.regrid();
      //outImageMask.copyData( (LatticeExpr<Float>) iif(*retim > 0.1, 1.0, 0.0)  );
      ArrayLattice<bool> retimmask(retim->getMask());
      //LatticeExpr<Float> withmask( (*retim) * iif(retimmask,1.0,0.0) );
      //outImageMask.copyData( withmask );
      outImageMask.copyData( (LatticeExpr<float>)((*retim) * iif(retimmask,1.0,0.0))  );
      //LatticeUtilities::copyDataAndMask(os, outImageMask, *retim );
    //} catch (AipsError &x) {
//	throw(AipsError("Image regrid error : "+ x.getMesg()));
 //     }
    } catch (AipsError &x) {
        os<<LogIO::WARN <<x.getMesg()<<LogIO::POST;
        os<<LogIO::WARN <<" Cannot regrid the input mask to output mask, it will be empty."<<LogIO::POST;
        outImageMask.set(0);
    } 

    // no longer needed (output file in regrid is now set to "" so no need of this clean-up)
    //try
    //  {
	// delete the outfilename image on disk
    //	Directory dd(outfilename);
    //	dd.removeRecursive();
    //  }
    //catch (AipsError &x) {
      //      throw(AipsError("Cannot delete temporary mask image : "+ x.getMesg()));
    //  os << LogIO::WARN << "Cannot  delete temporary mask image : " << x.getMesg() << LogIO::POST;
    //}
    
  } 

  void SDMaskHandler::expandMask(const ImageInterface<float>& inImageMask, ImageInterface<float>& outImageMask)
  {
    LogIO os( LogOrigin("SDMaskHandler", "expandMask", WHERE) );

    // expand mask with input range (in spectral axis and stokes?) ... to output range on outimage
    // currently expand a continuum mask to a cube mask in channels (to all channels) 
    // or continuum Stokes I mask to multi-Stokes mask
    // or continuum with multi-Stokes mask to cube with multi-Stokes mask
    IPosition inShape = inImageMask.shape();
    CoordinateSystem inCsys = inImageMask.coordinates();
    Vector<int> dirAxes = CoordinateUtil::findDirectionAxes(inCsys);
    int inSpecAxis = CoordinateUtil::findSpectralAxis(inCsys);
    int inNchan; 
    if (inSpecAxis==-1) {
      inNchan=1;
    }
    else {
      inNchan = inShape(inSpecAxis); 
    }
      
    Vector<Stokes::StokesTypes> inWhichPols;
    int inStokesAxis = CoordinateUtil::findStokesAxis(inWhichPols,inCsys);
    int inNpol; 
    if (inStokesAxis==-1) {
      inNpol=1;
    }
    else {
      inNpol = inShape(inStokesAxis); 
    }
    
    //
    IPosition outShape = outImageMask.shape();
    CoordinateSystem outCsys = outImageMask.coordinates();
    Vector<int> outDirAxes = CoordinateUtil::findDirectionAxes(outCsys);
    int outSpecAxis = CoordinateUtil::findSpectralAxis(outCsys);
    int outNchan = outShape(outSpecAxis);
    Vector<Stokes::StokesTypes> outWhichPols;
    int outStokesAxis = CoordinateUtil::findStokesAxis(outWhichPols,outCsys);
    int outNpol = outShape(outStokesAxis);

    IPosition start(4,0,0,0,0);
    IPosition length(4,outShape(outDirAxes(0)), outShape(outDirAxes(1)),1,1);
    //Slicer sl(start, length); 
    
    int stokesInc = 1;
    // for fixing removed degenerate axis
    bool addSpecAxis = (inSpecAxis == -1? true: false);
    // Do expansion for input mask with single channel (continuum)
    if (inNchan==1 ) {
      if (inNpol == 1 ) { 
        stokesInc = 1;
      }
      else if (inShape(inStokesAxis)==outShape(outStokesAxis)) {
        stokesInc = inShape(inStokesAxis);
      }
      else {
        throw(AipsError("Cannot extend the input mask of "+std::string(casacore::ValueToString(inNpol))+
              " Stokes planes to the output mask of "+std::string(casacore::ValueToString(outNpol))+
              " Stokes planes. Please modify the input mask to make it a Stokes I mask or a mask with the same number of Stokes planes as the output.") );
      }

      length(outStokesAxis) = stokesInc;

      // I stokes cont -> cube: regrid ra.dec on the input single plane 
      // I stokes cont -> cont multi-stokes: regrid ra.dec on the input 
      // I stokes cont ->  cube multi-stokes: regid ra.dec on input 

      Slicer sl(start, length);
      // make a subImage for regridding output       
      SubImage<float> chanMask(outImageMask, sl, true);
      ImageRegrid<float> imregrid;
      TempImage<float> tempInImageMask(chanMask.shape(), chanMask.coordinates(),memoryToUse());
      std::unique_ptr<ImageInterface<float> > outmaskim_ptr;
      if ( chanMask.shape().nelements() >  inImageMask.shape().nelements() ) {
        std::string stokesStr;
        if (inNpol==1) {
          stokesStr="I";
        }
        else {
          stokesStr="";
          //for (uInt ipol=0; ipol < inWhichPols.nelements(); ipol++) {
          //  stokesStr+=Stokes::name(inWhichPols(ipol));
          //}
        }  
        //os<<"Adding degenerate axes: addSpecAxis="<<addSpecAxis<<" stokes="<<stokesStr<<LogIO::POST;
        casacore::ImageUtilities::addDegenerateAxes(os, outmaskim_ptr, inImageMask,"",false, addSpecAxis, stokesStr, false, false, true); 
        tempInImageMask.copyData(*outmaskim_ptr);
      }
      else {
        tempInImageMask.copyData(inImageMask);
      }

      try {
        imregrid.regrid(chanMask, Interpolate2D::LINEAR, dirAxes, tempInImageMask);
      } catch (AipsError& x) {
        os<<LogIO::WARN<<"Regridding of the input mask image failed: "<<x.getMesg()<<LogIO::POST;
      }
      // extract input mask (first stokes plane) 
      Array<float> inMaskData;
      IPosition end2(4,outShape(outDirAxes(0)), outShape(outDirAxes(1)), 1, 1);
      if ( inNpol==outNpol ) {
        end2(outStokesAxis) = inNpol;
      } 
      chanMask.doGetSlice(inMaskData, Slicer(start,end2));
      IPosition stride(4,1,1,1,1);
      //
      // continuum output mask case
      if (outNchan==1) { 
        //No copying over channels, just do copying over all Stokes if input mask is a single Stokes
        if (inNpol == 1 && outNpol > 1) {
          for (int ipol = 0; ipol < outNpol; ipol++) {
            start(outStokesAxis) = ipol;
            os<<"Copying input mask to Stokes plane="<<ipol<<LogIO::POST;
            outImageMask.putSlice(inMaskData,start,stride);
          }
        }
      }
      else {  // for cube 
        for (int ich = 0; ich < outNchan; ich++) {
          start(outSpecAxis) = ich;
          IPosition inStart(4,0,0,0,0);
          if (inNpol == 1 && outNpol > 1) {
            // extend to other Stokes 
            for (int ipol = 0; ipol < outNpol; ipol++) {
              os<<"Copying input mask to Stokes plane="<<ipol<<LogIO::POST;
              start(outStokesAxis) = ipol;
              outImageMask.putSlice(inMaskData,start,stride);
            }
          }
          else {
            // copy Stokes plane as is (but expand it to all channels)
            stride(outStokesAxis) = stokesInc; 
            if (inNpol == outNpol) {
              for (int ipol = 0; ipol < outNpol; ipol++) {
                // need to slice mask from each stokes plane
                inMaskData.resize();
                inStart(outStokesAxis) = ipol;
                start(outStokesAxis) = ipol;
                end2(outStokesAxis) = 1;
                stride(outStokesAxis) = 1;
                chanMask.doGetSlice(inMaskData, Slicer(inStart,end2));
                outImageMask.putSlice(inMaskData,start,stride); 
              }

            }
            else {
              outImageMask.putSlice(inMaskData,start,stride); 
            }
          }
        } //for loop
      } // else
    }
    // Stokes I (a single Stokes plane mask with cube)
    else if (inNpol == 1) {
      if (inNpol != 1 ) {
        if (inShape(inStokesAxis)==outShape(outStokesAxis)) {
          stokesInc = inShape(inStokesAxis);
        }
        else {
          throw(AipsError("Cannot extend the input mask of "+std::string(casacore::ValueToString(inNpol))+
              " Stokes planes to the output mask of "+std::string(casacore::ValueToString(outNpol))+
              " Stokes planes. Please modify the input mask to make it a Stokes I mask or a mask with the same number of Stokes planes as the output.") );
        }
      }
      length(outStokesAxis) = stokesInc;
      length(outSpecAxis) = outNchan;
      Slicer slStokes(start, length);
      // make a subImage for regridding output (all channels)    
      SubImage<float> stokesMask(outImageMask, slStokes, true);
      ImageRegrid<float> imregrid2;
      TempImage<float> tempInStokesImageMask(stokesMask.shape(), stokesMask.coordinates(),memoryToUse());
      std::unique_ptr<ImageInterface<float> > outstokesmaskim_ptr;
      Vector<Stokes::StokesTypes> outWhichPols;
      if ( stokesMask.shape().nelements() >  inImageMask.shape().nelements() ) {
        casacore::ImageUtilities::addDegenerateAxes(os, outstokesmaskim_ptr, inImageMask,"",false, addSpecAxis, "I", false, false, true); 
        Vector<int> outWorldOrder(4);
        Vector<int> outPixelOrder(4);
        outWorldOrder(0)=0;
        outWorldOrder(1)=1;
        outWorldOrder(2)=3;
        outWorldOrder(3)=2;
        outPixelOrder(0)=0;
        outPixelOrder(1)=1;
        outPixelOrder(2)=3;
        outPixelOrder(3)=2;
        CoordinateSystem modcsys=tempInStokesImageMask.coordinates();
        IPosition inMaskShape = inImageMask.shape();
        Array<float> inData = outstokesmaskim_ptr->get();
        IPosition newAxisOrder(4,0,1,3,2);
        Array<float> reorderedData = reorderArray(inData, newAxisOrder);
        IPosition newShape=reorderedData.shape();
        //os<< "reoderedData shape="<<reorderedData.shape()<<LogIO::POST;
        TempImage<float> modTempInStokesMask(TiledShape(newShape), modcsys);
        modTempInStokesMask.put(reorderedData);
        
        if (compareSpectralCoordinate(inImageMask,tempInStokesImageMask) ) {
          tempInStokesImageMask.copyData(modTempInStokesMask);
        }
      }
      else {
        if (compareSpectralCoordinate(inImageMask,tempInStokesImageMask) ) {
          tempInStokesImageMask.copyData(inImageMask);
        }
         
      }
      try {
        imregrid2.regrid(stokesMask, Interpolate2D::LINEAR, dirAxes, tempInStokesImageMask);
      } catch (AipsError& x) {
        os<<LogIO::WARN<<"Regridding of the input mask image failed: "<<x.getMesg()<<LogIO::POST;
      }
      os <<"Slicing data..."<<LogIO::POST;
      Array<float> inMaskData2;
      IPosition end3(4,outShape(outDirAxes(0)), outShape(outDirAxes(1)), 1, 1);
      end3(outStokesAxis) = inNpol;
      end3(outSpecAxis) = inNchan;
      stokesMask.doGetSlice(inMaskData2,slStokes);    
      IPosition stride(4,1,1,1,1);
      IPosition inStart2(4,0,0,0,0);
      for (int ipol = 0; ipol < outNpol; ipol++) {
        // need to slice mask from each stokes plane
        inMaskData2.resize();
        inStart2(outStokesAxis) = 0;
        start(outStokesAxis) = ipol;
        end3(outStokesAxis) = 1;
        stride(outStokesAxis) = 1;
        stride(outSpecAxis) = 1; // assume here inNchan == outNchan
        stokesMask.doGetSlice(inMaskData2, Slicer(inStart2,end3));
        outImageMask.putSlice(inMaskData2,start); 
      }
            
    }
    else {
      throw(AipsError("Input mask,"+inImageMask.name()+" does not conform with the number of channels in output mask"));
    }
  }

  bool SDMaskHandler::compareSpectralCoordinate(const ImageInterface<float>& inImage, const ImageInterface<float>& outImage)
  { 
    LogIO os( LogOrigin("SDMaskHandler", "checkSpectralCoord",WHERE) );
    
    SpectralCoordinate outSpecCoord = outImage.coordinates().spectralCoordinate();
    IPosition inshape = inImage.shape();
    IPosition outshape = outImage.shape();
    CoordinateSystem incys = inImage.coordinates();
    CoordinateSystem outcsys = outImage.coordinates();
    int inSpecAxis = CoordinateUtil::findSpectralAxis(incys);
    int outSpecAxis = CoordinateUtil::findSpectralAxis(outcsys);
    bool nchanMatch(true);
    if (inSpecAxis != -1 and outSpecAxis != -1 ) 
      nchanMatch = inshape(inSpecAxis) == outshape(outSpecAxis)? true: false;
    if (!nchanMatch) {
      if (!outSpecCoord.near(inImage.coordinates().spectralCoordinate())) {
        throw(AipsError("Cannot extend the input mask. Spectral coordiante and the number of channels of the input mask does not match with those of the output mask. Use a single channel mask or a mask that matches the spectral coordiante of the output. "));
      } 
      else {
        throw(AipsError("Cannot extend the input mask. The number of the channels in Input mask,"+inImage.name()+"does not match with that of the output mask. Use a single channel mask or a mask that matches the spectral coordiante of the output. "));
      }
      return false;
    } 
    else {
      if (!outSpecCoord.near(inImage.coordinates().spectralCoordinate())) {
        throw(AipsError("Cannot extend the input mask. Spectral coordiante of Input mask,"+inImage.name()+"does not match with that of the output mask. Use a single channel mask or a mask that matches the spectral coordiante of the output. "));
        return false;
      }
    } 
    return true;
  }


  // was Imager::clone()...
  //static Bool cloneImShape(const ImageInterface<Float>& inImage, ImageInterface<Float>& outImage)
  bool SDMaskHandler::cloneImShape(const ImageInterface<float>& inImage, const std::string& outImageName)
  { 
    LogIO os( LogOrigin("SDMaskHandler", "cloneImShape",WHERE) );
    
    try {
      PagedImage<float> newImage(TiledShape(inImage.shape(),
                                          inImage.niceCursorShape()), inImage.coordinates(),
    //                           outImage.name());
                               outImageName);
      newImage.set(0.0);
      newImage.table().flush(true, true);
    } catch (AipsError& x) {
      os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
      return false;
    }
    return true;
  }


  int SDMaskHandler::makeInteractiveMask(std::shared_ptr<SIImageStore>& imstore,
					 int& niter, int& cycleniter, 
					 std::string& threshold, std::string& cyclethreshold)
  {
    int ret;
    // Int niter=1000, ncycles=100;
    // String thresh="0.001mJy";
    std::string imageName = imstore->getName()+".residual"+(imstore->getNTaylorTerms()>1?".tt0":"");
    std::string maskName = imstore->getName() + ".mask";
    imstore->mask()->unlock();
    cout << "Before interaction : niter : " << niter << " cycleniter : " << cycleniter << " thresh : " << threshold << "  cyclethresh : " << cyclethreshold << endl;
    //    ret = interactiveMasker_p->interactivemask(imageName, maskName,
    //                                            niter, ncycles, threshold);
    return ret;
  }

  void SDMaskHandler::makeAutoMask(std::shared_ptr<SIImageStore> imstore)
  {
    LogIO os( LogOrigin("SDMaskHandler","makeAutoMask",WHERE) );

    Array<float> localres;
    // Modification to be able to work with a cube (TT 2014-12-09)
    //imstore->residual()->get( localres , true );
    imstore->residual()->get( localres );

    Array<float> localmask;
    //imstore->mask()->get( localmask , true );
    imstore->mask()->get( localmask );
   
    int specAxis = CoordinateUtil::findSpectralAxis(imstore->mask()->coordinates());
    IPosition maskShape = localmask.shape();
    int ndim = maskShape.nelements();
    IPosition pos(ndim,0);
    IPosition blc(ndim,0);
    IPosition trc(ndim,0);
    trc[0] = maskShape[0]-1; 
    trc[1] = maskShape[1]-1;
    // added per channel mask setting
    for (pos[specAxis] = 0; pos[specAxis]<localmask.shape()[specAxis]; pos[specAxis]++) 
      { 
        IPosition posMaxAbs( localmask.shape().nelements(), 0);
        blc[specAxis]=pos[specAxis];
        trc[specAxis]=pos[specAxis];
        float maxAbs=0.0;
        float minVal;
        IPosition posmin(localmask.shape().nelements(), 0);
        //minMax(minVal, maxAbs, posmin, posMaxAbs, localres);
        minMax(minVal, maxAbs, posmin, posMaxAbs, localres(blc,trc));

    //    cout << "Max position : " << posMaxAbs << endl;

        int dist=5;
     
        //IPosition pos(2,0,0); // Deal with the input shapes properly......
        for (pos[0]=posMaxAbs[0]-dist; pos[0]<posMaxAbs[0]+dist; pos[0]++)
          {
	    for (pos[1]=posMaxAbs[1]-dist; pos[1]<posMaxAbs[1]+dist; pos[1]++)
	      {
	        if( pos[0]>0 && pos[0]<localmask.shape()[0] && pos[1]>0 && pos[1]<localmask.shape()[1] )
	          {
		    localmask( pos ) = 1.0;
	          }
	      }
          }
      } // over channels
    //cout << "Sum of mask : " << sum(localmask) << endl;
    float summask = sum(localmask);
    if( summask==0.0 ) { localmask=1.0; summask = sum(localmask); }
    os << LogIO::NORMAL1 << "Make Autobox mask with " << summask << " available pixels " << LogIO::POST;

    imstore->mask()->put( localmask );

    //    imstore->mask()->get( localmask , true );
    //    cout << "Sum of imstore mask : " << sum( localmask ) << endl;

  }

  void SDMaskHandler::autoMask(std::shared_ptr<SIImageStore> imstore, 
                               ImageInterface<float>& posmask,
                               const int iterdone,
                               Vector<bool>& chanflag,
                               Record& robuststatsrec,
                               const std::string& alg,
                               const std::string& threshold,
                               const float& fracofpeak, 
                               const std::string& resolution,
                               const float& resbybeam,
                               const int nmask,
                               const bool autoadjust,
                               // new params for the multithreshold alg.
                               const float& sidelobethreshold,
                               const float& noisethreshold, 
                               const float& lownoisethreshold,
                               const float& negativethreshold,
                               const float& cutthreshold,
                               const float& smoothfactor,
                               const float& minbeamfrac, 
                               const int growiterations,
                               const bool dogrowprune,
                               const float& minpercentchange,
                               const bool verbose, 
                               const bool fastnoise,
                               const bool isthresholdreached,
                               float pblimit)
  {
    LogIO os( LogOrigin("SDMaskHandler","autoMask",WHERE) );

    //currently supported alg:
    //  onebox: a box around a max (box size +/-5pix around max position)
    //  thresh: threshold based auto masking (uses threshold or fracofpeak, and resolution)
    //      
    // create a working copy of residual image (including pixel masks) 
    os << LogIO::NORMAL2 <<"algorithm:"<<alg<<LogIO::POST;

    // Compute per-image budget for autoMaskByMultiThreshold so that disk-spill
    // triggers when simultaneous allocations would exceed the configured limit.
    // Gridding footprint is estimated with the standard GridFT fudge factor of 8;
    // N_CONCURRENT_AMT is the empirically measured peak concurrency (~14 planes).
    IPosition amtImShape = imstore->residual()->shape();
    double amtPlaneMB = double(amtImShape(0)) * double(amtImShape(1)) * sizeof(float)
                        / (1024.0 * 1024.0);
    double amtConfiguredMB = AppRC::getMemoryAvailable() / 1e6;
    double amtGriddingMB   = 8.0 * amtPlaneMB * double(amtImShape(2)) * double(amtImShape(3));
    double amtRemainingMB  = amtConfiguredMB - amtGriddingMB;
    const double N_CONCURRENT_AMT = 14.0;
    double perImageBudgetMB = (amtRemainingMB > 0.0 ? amtRemainingMB : amtConfiguredMB)
                              / N_CONCURRENT_AMT;
    os << LogIO::NORMAL << "auto-multithresh per-image memory budget: " << perImageBudgetMB
       << " MB (configured=" << amtConfiguredMB << " MB, gridding est="
       << amtGriddingMB << " MB)" << LogIO::POST;

    TempImage<float>* tempres = new TempImage<float>(imstore->residual()->shape(), imstore->residual()->coordinates(), memoryToUse()); 
    //Array<Float> maskdata;
    //Array<Float> psfdata;
    {
      Array<float> resdata;
      imstore->residual()->get(resdata);
      tempres->put(resdata);
      tempres->setImageInfo(imstore->residual()->imageInfo());
      tempres->attachMask(ArrayLattice<bool> (imstore->residual()->getMask()));
    }

    TempImage<float>* tempmask = new TempImage<float>(imstore->mask()->shape(), imstore->mask()->coordinates(), memoryToUse());
    // get current mask and apply pbmask
    {
      Array<float> maskdata;
      imstore->mask()->get(maskdata);
      std::string maskname = imstore->getName()+".mask";
      tempmask->put(maskdata);
      //For debug
      //PagedImage<Float> tempmaskInit(tempmask->shape(), tempmask->coordinates(), "tempMaskInit"+casacore::String(casacore::ValueToString(iterdone)));
      //tempmaskInit.copyData(*tempmask);

      // 
    
      if (pblimit>0.0 && imstore->hasPB()) {
        //Determine if there is mask and set pixel mask to True for the mask to check by ntrue 
        LatticeExpr<bool> pixmask( iif(*tempmask > 0.0, true, false));
        TempImage<float>* dummy = new TempImage<float>(tempres->shape(), tempres->coordinates(), memoryToUse());
        dummy->attachMask(pixmask);
        LatticeExpr<float> themask;
        if (!ntrue(dummy->getMask())) { // initial zero mask
          //os<<"INITIAL Zero Mask ...."<<LogIO::POST;
          //themask = LatticeExpr<Float>( iif( (*(imstore->pb())) > pblimit , 1.0 , 0.0 ));
          themask = LatticeExpr<float>( *tempmask);
        }
        else {
          //os<<"INITIAL NON-Zero Mask ...."<<LogIO::POST;
          themask = LatticeExpr<float>( iif( (*(imstore->pb())) > pblimit, *(imstore->mask()), 0.0));
        } 
        // attache pixmask to temp res image to be used in stats etc
        tempres->attachMask(LatticeExpr<bool> ( iif(*(imstore->pb()) > pblimit, true, false)));
        imstore->mask()->copyData( themask );
        imstore->mask()->get(maskdata);
        tempmask->put(maskdata);
        delete dummy;
      }
    } 
    //for debug
    //String tempresname="initialRes_"+casacore::String(casacore::ValueToString(iterdone))+".im";
    //PagedImage<Float> initialRes(tempres->shape(), tempres->coordinates(), tempresname);
    //initialRes.copyData(*tempres);
     
    // Not use this way for now. Got an issue on removing pixel mask from *.mask image
    // retrieve pixelmask (i.e.  pb mask)
    //LatticeExpr<Bool> pixmasyyk;
    //if (imstore->mask()->hasPixelMask()) {
    //  pixmask = LatticeExpr<Bool> (imstore->mask()->pixelMask()); 
      //
      // create pixel mask (set to True for the previous selected region(s) to exclude the region from the stats/masking )
      //LatticeExpr<Bool> prevmask( iif(*tempmask > 0.0 || pixmask, True, False) );
    //  TempImage<Float>* dummy = new TempImage<Float>(tempres->shape(), tempres->coordinates());
    //  dummy->attachMask(pixmask);
      //if (ntrue(dummy->getMask())) tempres->attachMask(pixmask);
    //  if (ntrue(dummy->getMask())) {
        //tempmask->removeMask();
    //  }
    //  else {
    //    os<<LogIO::DEBUG1<<"No pixel mask"<<LogIO::POST;
    //  }  
    //  delete dummy; dummy=0;
    //}
    //
    //input 
    Quantity qthresh(0,"");
    Quantity qreso(0,"");
    Quantity::read(qreso,resolution);
    float sigma = 0.0;
    // if fracofpeak (fraction of a peak) is specified, use it to set a threshold
    if ( fracofpeak != 0.0 ) {
      if (fracofpeak > 1.0 )
         throw(AipsError("Fracofpeak must be < 1.0"));
      sigma = 0.0;
    }
    else if(Quantity::read(qthresh,threshold) ) {
      // evaluate threshold input 
      //cerr<<"qthresh="<<qthresh.get().getValue()<<" unit="<<qthresh.getUnit()<<endl;
      if (qthresh.getUnit()!="") {
        // use qthresh and set sigma =0.0 to ignore
        sigma = 0.0;
      }
      else {
        sigma = casacore::StringToFloat(threshold);
        if (sigma==0.0) {
            // default case: threshold, fracofpeak unset => use default (3sigma)
            sigma = 3.0;
        }
      }
    }
    else {
      if (!sigma) {
        throw(AipsError("Unrecognized automask threshold="+threshold));
      }
    }
       
    //TempImage<Float>* resforstats = new TempImage<Float>(imstore->residual()->shape(), imstore->residual()->coordinates()); 
    //Array<Float> resdata2;
    //imstore->residual()->get(resdata2);
    //resforstats->put(resdata2);
    //resforstats->setImageInfo(imstore->residual()->imageInfo());
    //LatticeExpr<Bool> prevmask( iif(*tempmask > 0.0 , True, False) );
    //resforstats->attachMask(prevmask);
    //std::shared_ptr<casacore::ImageInterface<float> > tempres_ptr(resforstats);
    /**
    std::shared_ptr<casacore::ImageInterface<float> > tempres_ptr(tempres);
    //cerr<<" tempres->hasPixelMask? "<<tempres->hasPixelMask()<<endl;
    ImageStatsCalculator imcalc( tempres_ptr, 0, "", False); 
    Vector<Int> axes(2);
    axes[0] = 0;
    axes[1] = 1;
    imcalc.setAxes(axes);
    // for now just for new autobox alg.
    if (alg.contains("newauto") ) {
       imcalc.setRobust(true);
    }
    Record thestats = imcalc.statistics();
    ***/

    Record*  region_ptr=0;
    std::string LELmask("");
    // note: tempres is res image with pblimit applied
    bool robust(false); // robust is false by default (turn it on for 'multithresh') 
    bool doAnnulus(false); // turn off stats on an annulus
    if (casacore::StringContains(alg, "multithresh") ) {
       robust=true;
       // define an annulus 
       float outerRadius=0.0;
       float innerRadius=1.0;
       if (imstore->hasPB()) {
          LatticeExpr<bool> blat;
          //use pb based annulus for statistics
          if (doAnnulus) {
              outerRadius = 0.2;
              innerRadius = 0.3; 
              blat=LatticeExpr<bool> (iif(( *imstore->pb() < innerRadius && *imstore->pb() > outerRadius) , true, false) );
          }
          else {
              blat=LatticeExpr<bool> ((*imstore->pb()).pixelMask());
          }
          TempImage<float>* testres = new TempImage<float>(imstore->residual()->shape(), imstore->residual()->coordinates(), memoryToUse()); 
          testres->set(1.0);
          testres->attachMask(blat);
              
          if (ntrue(testres->getMask()) > 0 ) {
              const std::string pbname = imstore->getName()+".pb";
              if (doAnnulus) { 
                  LELmask=pbname+"<"+casacore::ValueToString(innerRadius)+" && "+pbname+">"+casacore::ValueToString(outerRadius);
              }
          }
          delete testres; testres=0;
       }
    }

    //use new noise calc.
    //Bool useoldstats(False);
 
    // at this point tempres has pbmask applied
    LatticeExpr<bool> pbmask(tempres->pixelMask());

    Record thestats = calcImageStatistics(*tempres, LELmask, region_ptr, robust);
    Array<double> maxs, mins, rmss, mads;
    thestats.get(RecordFieldId("max"), maxs);
    thestats.get(RecordFieldId("rms"), rmss);

    Record thenewstats; 
    if (!(iterdone==0 && robuststatsrec.nfields()) ) { // this is an indirect way to check if initial stats by nsigma threshold is already run.
    if (fastnoise) { // use a faster but less robust noise determination
      thenewstats = thestats;
      os<< LogIO::DEBUG1 << " *** Using classic image statistics ***"<<LogIO::POST;
      os<< LogIO::DEBUG1 << "All rms's on the input image -- rms.nelements()="<<rmss.nelements()<<" rms="<<rmss<<LogIO::POST;
      //os<< LogIO::DEBUG1 << "All max's on the input image -- max.nelements()="<<maxs.nelements()<<" max="<<maxs<<LogIO::POST;
      if (casacore::StringContains(alg, "multithresh")) {
        thestats.get(RecordFieldId("medabsdevmed"), mads);
        os<< LogIO::DEBUG1 << "All MAD's on the input image -- mad.nelements()="<<mads.nelements()<<" mad="<<mads<<LogIO::POST;
      }
    }
    else {
    // Revised version of calcRobustImageStatistics  (previous one- rename to calcRobustImageStatisticsOld)
    //Record thenewstats = calcRobustImageStatistics(*tempres, *tempmask, pbmask, LELmask, region_ptr, robust, chanflag);
      try{
	thenewstats = calcRobustImageStatistics(*tempres, *tempmask, pbmask, LELmask, region_ptr, robust, chanflag);
      }
      catch( AipsError &x )
      {
	//now that there are part images that are masked...should just not proceed rather than throw an exception
	if(casacore::StringContains(x.getMesg(), "zero element data"))
	  return;
	else
	  throw(x);
      }
      Array<double> newmaxs, newmins, newrmss, newmads;
      thenewstats.get(RecordFieldId("max"), newmaxs);
      thenewstats.get(RecordFieldId("rms"), newrmss);
      os<< LogIO::DEBUG1 << "*** Using the new image statistics *** "<<LogIO::POST;
      os<< LogIO::DEBUG1 << "All NEW rms's on the input image -- rms.nelements()="<<newrmss.nelements()<<" rms="<<newrmss<<LogIO::POST;
      //os<< LogIO::DEBUG1 << "All NEW max's on the input image -- max.nelements()="<<newmaxs.nelements()<<" max="<<newmaxs<<LogIO::POST;
      if (casacore::StringContains(alg, "multithresh")) {
         thenewstats.get(RecordFieldId("medabsdevmed"), newmads);
         os<< LogIO::DEBUG1 << "All NEW MAD's on the input image -- mad.nelements()="<<newmads.nelements()<<" mad="<<newmads<<LogIO::POST;
      }
    }
    os<<LogIO::NORMAL3<<" set the stats to what is calculated here" <<LogIO::POST;
    robuststatsrec=thenewstats;
    } 
    else {
      thenewstats=robuststatsrec; // use existing
    }
    //os<<" current robuststatsrec nfields="<<robuststatsrec.nfields()<<LogIO::POST;
    

    os<<LogIO::NORMAL <<"SidelobeLevel = "<<imstore->getPSFSidelobeLevel()<<LogIO::POST;
    itsSidelobeLevel = imstore->getPSFSidelobeLevel();
    //os<< "mask algortihm ="<<alg<< LogIO::POST;
    if (alg==std::string("") || alg==std::string("onebox")) {
      //cerr<<" calling makeAutoMask(), simple 1 cleanbox around the max"<<endl;
      makeAutoMask(imstore);
    }
    else if (alg==std::string("thresh")) {
      autoMaskByThreshold(*tempmask, *tempres, *imstore->psf(), qreso, resbybeam, qthresh, fracofpeak, 
                          thestats, sigma, nmask, autoadjust);
    }
    else if (alg==std::string("thresh2")) {
      autoMaskByThreshold2(*tempmask, *tempres, *imstore->psf(), qreso, resbybeam, qthresh, fracofpeak, thestats, sigma, nmask);
    }
    else if (alg==std::string("multithresh")) {
      autoMaskByMultiThreshold(*tempmask, posmask, *tempres, *imstore->psf(), thestats, thenewstats, iterdone, chanflag, minpercentchange, itsSidelobeLevel, sidelobethreshold, noisethreshold, lownoisethreshold, negativethreshold, cutthreshold, smoothfactor, minbeamfrac, growiterations, dogrowprune, verbose, isthresholdreached, perImageBudgetMB);
    }

    // this did not work (it won't physically remove the mask from the image 
    /***
    if (imstore->mask()->hasPixelMask()) {
      imstore.get()->mask()->removeRegion(fname, RegionHandler::Any, False);
      cerr<<"imstore->mask()->name()="<<imstore->mask()->name()<<endl;
      cerr<<" mask: "<<fname<<" exist on disk? ="<<File(fname).isDirectory()<<endl;
    }
    ***/
    {
      Array<float> updatedMaskData;
      tempmask->get(updatedMaskData);
      imstore->mask()->put(updatedMaskData);
    }
    //tempmask->get(maskdata);
    //imstore->mask()->put(maskdata);
    delete tempmask; tempmask=0;
    //delete temppsf; temppsf=0;
    delete tempres; tempres=0;
  }

  Record SDMaskHandler::calcImageStatistics(ImageInterface<float>& res, std::string& LELmask,  Record* regionPtr, const bool robust )
  { 
    LogIO os( LogOrigin("SDMaskHandler","calcImageStatistics",WHERE) );
    TempImage<float>* tempres = new TempImage<float>(res.shape(), res.coordinates(), memoryToUse()); 
    Array<float> resdata;
    //
    
    res.get(resdata);
    tempres->put(resdata);
    // if input image (res) has a pixel mask, make sure to honor it so the region is exclude from statistics
    if (res.hasPixelMask()) {
      tempres->attachMask(res.pixelMask());
    }
      
    tempres->setImageInfo(res.imageInfo());
    std::shared_ptr<casacore::ImageInterface<float> > tempres_ptr(tempres);
    
    // 2nd arg is regionRecord, 3rd is LELmask expression and those will be AND 
    // to define a region to be get statistics
    //ImageStatsCalculator imcalc( tempres_ptr, 0, "", False); 
    //String lelstring = pbname+">0.92 && "+pbname+"<0.98";
    //cerr<<"lelstring = "<<lelstring<<endl;
    //cerr<<"LELMask="<<LELmask<<endl;
    ImageStatsCalculator<float> imcalc( tempres_ptr, regionPtr, LELmask, false); 
    Vector<int> axes(2);
    axes[0] = 0;
    axes[1] = 1;
    imcalc.setAxes(axes);
    imcalc.setRobust(robust);
    Record thestats = imcalc.statistics();

    //cerr<<"thestats="<<thestats<<endl;
    //Array<Double> max, min, rms, mad;
    //thestats.get(RecordFieldId("max"), max);
    return thestats;
  }

  // robust image statistics for better noise estimation
  Record SDMaskHandler::calcRobustImageStatisticsOld(ImageInterface<float>& res, ImageInterface<float>&  prevmask , LatticeExpr<bool>& pbmask, std::string& LELmask,  Record* regionPtr, const bool robust, Vector<bool>& chanflag )
  { 
    LogIO os( LogOrigin("SDMaskHandler","calcRobustImageStatisticsOld",WHERE) );

    //Bool debugStats(true);

    Array<float> wholemaskdata;
    IPosition maskshp = prevmask.shape();
    IPosition maskstart(4,0);
    IPosition masklength(4,maskshp(0),maskshp(1), 1, 1);
    Slicer masksl(maskstart, masklength);
    prevmask.doGetSlice(wholemaskdata,masksl); // single plane
    float npixwholemask = sum(wholemaskdata); 
    bool fullmask(false);
    if (npixwholemask == (float) maskshp(0) * (float) maskshp(1) ) {
       fullmask=true;
       os<<LogIO::DEBUG1 <<"Appears to be fully masked! npix for the whole mask ="<<npixwholemask<<LogIO::POST;
     }
    //TempImage<Float>* tempres = new TempImage<Float>(res.shape(), res.coordinates(), memoryToUse()); 
    //Array<Float> resdata;
    
    //res.get(resdata);
    //tempres->put(resdata);
    // if input image (res) has a pixel mask, make sure to honor it so the region is exclude from statistics
    //if (res.hasPixelMask()) {
    //  tempres->attachMask(res.pixelMask());
    //}
    if (nfalse(pbmask.getMask())) {
      os<<LogIO::DEBUG1<<"has pbmask"<<LogIO::POST;
    }
   
    //check Stokes and spectral axes
    //IPosition shp = tempres->shape();
    IPosition shp = res.shape();
    //Int specaxis = CoordinateUtil::findSpectralAxis(tempres->coordinates());
    int specaxis = CoordinateUtil::findSpectralAxis(res.coordinates());
    unsigned int nchan = shp(specaxis);
    Vector<Stokes::StokesTypes> whichPols;
    //Int stokesaxis = CoordinateUtil::findStokesAxis(whichPols, tempres->coordinates());
    int stokesaxis = CoordinateUtil::findStokesAxis(whichPols, res.coordinates());
    unsigned int nStokes= shp(stokesaxis);
    unsigned int iaxis2;
    unsigned int iaxis3;
   
    //TempImage<Bool> pbmaskim(shp, tempres->coordinates(), memoryToUse());
    TempImage<bool> pbmaskim(shp, res.coordinates(), memoryToUse());
    pbmaskim.copyData(pbmask);
 
    //check dimensions of tempres, prevmask, pbmask 
    if (prevmask.shape()!=shp) {
      throw(AipsError("Mismatch in shapes of the previous mask and residual image"));
    }
    else if (pbmask.shape()!=shp) {
      throw(AipsError("Mismatch in shapes of pbmask and residual image"));
    }

    //for stats storage
    IPosition statshape(2, shp(2), shp(3));
    Array<double> outMins(statshape);
    Array<double> outMaxs(statshape);
    Array<double> outRmss(statshape);
    Array<double> outMads(statshape);
    Array<double> outMdns(statshape);

    for (unsigned int istokes = 0; istokes < nStokes; istokes++) {
      std::vector<double> mins, maxs, rmss, mads, mdns;
      for (unsigned int ichan = 0; ichan < nchan; ichan++ ) {
        if (stokesaxis==3) {
          iaxis2 = ichan;
          iaxis3 = istokes;
        }
        else {
          iaxis2 = istokes;
          iaxis3 = ichan;
        } 
        if (chanflag.nelements()==0 || !chanflag(ichan)) { // get new stats
        // check if mask is empty (evaulated as the whole input mask )
        Array<float> maskdata; 
        //IPosition maskshape = prevmask.shape();
        //Int naxis = maskshape.size();
        //IPosition blc(naxis,0);
        //IPosition trc=maskshape-1;
        //Slicer sl(blc,trc,Slicer::endIsLast);
        IPosition start(4, 0, 0, iaxis2, iaxis3);
        IPosition length(4, shp(0),shp(1), 1, 1);
        Slicer sl(start, length);
        //os<<"slicer for subimage start="<<start<<" length="<<length<<LogIO::POST;
        // create subimage (slice) of tempres
        AxesSpecifier aspec(false);
        SubImage<float>* subRes = new SubImage<float>(res, sl, aspec, true);
        TempImage<float>* tempSubRes = new TempImage<float>(subRes->shape(), subRes->coordinates(), memoryToUse());
        tempSubRes->copyData(*subRes);
        SubImage<float>* subprevmask = new SubImage<float>(prevmask, sl, aspec, true);
        SubImage<bool>* subpbmask = new SubImage<bool>(pbmaskim, sl, aspec, true);

        prevmask.doGetSlice(maskdata,sl); // single plane
        float nmaskpix = sum(maskdata);
        Array<bool> booldata;
        pbmask.doGetSlice(booldata,sl); // single plane pbmask
        //os<<"valid pix ntrue(booldata)="<<ntrue(booldata)<<LogIO::POST;

        if (nmaskpix==0 ) {
          if (ntrue(booldata)) {
            os<<LogIO::DEBUG1<<"No existing mask but apply pbmask..."<<LogIO::POST;
             tempSubRes->attachMask(*subpbmask);
             //os<<"ntrue tempres pixelmask=="<<ntrue(tempres->getMask())<<LogIO::POST;
          }
        }
        else if (!fullmask) {
          os<<LogIO::DEBUG1<<"Do the image statitistics in a region outside the mask..."<<LogIO::POST;
          LatticeExpr<bool> outsideMaskReg;
          //if (res.hasPixelMask()) {
          if (nfalse(booldata)) {
            //LatticeExpr<Bool> pbmask(iif(res.pixelMask());
            outsideMaskReg = LatticeExpr<bool> (iif(*subprevmask == 1.0 || !*subpbmask, false, true));
            // for debug
            //if (debugStats) {
            //  PagedImage<Float> pbmaskSave(res.shape(), res.coordinates(), "pbmasksaved.im");
            //  LatticeExpr<Float> temppbmasksave(iif(subpbmask, 1.0, 0.0));
            //  pbmaskSave.copyData(temppbmasksave);
            //}
          }
          else {
            outsideMaskReg = LatticeExpr<bool> (iif(*subprevmask == 1.0, false, true));
            //LatticeExpr<Bool> outsideMaskReg(iif((*subprevmask == 1.0 || !*subpbmask, False, True));
          }
          //tempres->attachMask(outsideMaskReg);
          tempSubRes->attachMask(outsideMaskReg);
        }
    
        //DEBUG
        //if(debugStats) {
        //  PagedImage<Float> temptempIm(res.shape(), res.coordinates(), "temptempmask.im");
        //  temptempIm.copyData(prevmask);
        //  PagedImage<Float> temptempResIm(res.shape(), res.coordinates(), "temptempres.im");
        //  temptempResIm.copyData(*tempres);
        //  temptempResIm.makeMask("maskcopy",True, True);
        //  if (tempres->hasPixelMask()) {
        //    temptempResIm.pixelMask().put((tempres->pixelMask()).get());
        //  }
        //} //for debug

        std::shared_ptr<casacore::ImageInterface<float> > tempres_ptr(tempSubRes);
    
        // 2nd arg is regionRecord, 3rd is LELmask expression and those will be AND 
        // to define a region to be get statistics
        //ImageStatsCalculator imcalc( tempres_ptr, 0, "", False); 
        ImageStatsCalculator<float> imcalc( tempres_ptr, regionPtr, LELmask, true); 
        Vector<int> axes(2);
        axes[0] = 0;
        axes[1] = 1;
        imcalc.setAxes(axes);

        // for an empty (= no mask) mask, use Chauvenet algorithm with maxiter=5 and zscore=-1
        if (nmaskpix==0.0 || fullmask ) {
          os<<"Using Chauvenet algorithm for image statistics"<<LogIO::POST;
          imcalc.configureChauvenet(double(-1.0), int(5));
        }
        imcalc.setRobust(robust);
        Record thestats = imcalc.statistics();

        Array<double> arrmins, arrmaxs, arrrmss, arrmads, arrmdns;  
    
        // repack 
        thestats.get(RecordFieldId("min"), arrmins);
        thestats.get(RecordFieldId("max"), arrmaxs);
        thestats.get(RecordFieldId("rms"), arrrmss);
        //robust = True only 
        if (robust) { 
          thestats.get(RecordFieldId("medabsdevmed"), arrmads);
          thestats.get(RecordFieldId("median"), arrmdns);
        }
        if (arrmaxs.nelements()==0 ){
          throw(AipsError("No image statisitics is returned. Possible the whole image is masked."));
        }
        IPosition zeroindx(arrmins.ndim(), 0);

        mins.push_back(arrmins(zeroindx));
        maxs.push_back(arrmaxs(zeroindx));
        rmss.push_back(arrrmss(zeroindx));
        if (robust) { 
          mads.push_back(arrmads(zeroindx));
          mdns.push_back(arrmdns(zeroindx));
        }
        //os<<"deleting tempSubRes"<<LogIO::POST;
        //delete tempSubRes; tempSubRes=0;
        delete subRes; subRes=0;
        delete subprevmask; subprevmask=0;
        delete subpbmask; subpbmask=0;

        }// if-ichanflag end
        else {
          mins.push_back(double(0.0));
          maxs.push_back(double(0.0));
          rmss.push_back(double(0.0));
          if (robust) { 
            mads.push_back(double(0.0));
            mdns.push_back(double(0.0));
          }
        } 
      } // chan-for-loop end
      //os<<" rms vector for stokes="<<istokes<<" : "<<rmss<<LogIO::POST;
      //os<<"outMins.shape="<<outMins.shape()<<LogIO::POST;
        
      IPosition start(2, istokes, 0);
      IPosition length(2, 1, nchan); // slicer per Stokes
      //Slicer sl(blc, trc,Slicer::endIsLast );
      Slicer slstokes(start, length);
      //cerr<<"set outMin slstokes="<<slstokes<<" to the mins vector"<<endl;
      Vector<double> minvec(mins);
      Vector<double> maxvec(maxs);
      Vector<double> rmsvec(rmss);
      //os<<"stl vector rmss"<<rmss<<LogIO::POST;
      //os<<"rmsvec.shape="<<rmsvec.shape()<<" rmsvec="<<rmsvec<<LogIO::POST;
      Matrix<double> minmat(minvec);
      Matrix<double> maxmat(maxvec);
      //Matrix<Double> rmsmat((Vector<Double>) rmss);
      Matrix<double> rmsmat(rmsvec);
      //os<<"Intial shape of rmsmat="<<rmsmat.shape()<<LogIO::POST;
      //os<<"Intial content of rmsmat="<<rmsmat<<LogIO::POST;
      // copyValues do not work if there is a degerate axis in front
      minmat.resize(IPosition(2, nchan, 1),true);
      maxmat.resize(IPosition(2, nchan, 1),true);
      rmsmat.resize(IPosition(2, nchan, 1),true);
      Array<double> minarr = transpose(minmat);
      Array<double> maxarr = transpose(maxmat);
      Array<double> rmsarr = transpose(rmsmat);
      if (robust) {
        Vector<double> madvec(mads);
        Vector<double> mdnvec(mdns);
        Matrix<double> madmat(madvec);
        Matrix<double> mdnmat(mdnvec);
        madmat.resize(IPosition(2, nchan, 1),true);
        mdnmat.resize(IPosition(2, nchan, 1),true);
        Array<double> madarr = transpose(madmat);
        Array<double> mdnarr = transpose(mdnmat);
        outMads(slstokes) = madarr;
        outMdns(slstokes) = mdnarr;
        //os<<"madarr="<<madarr<<LogIO::POST;
        //os<<"mdnarr="<<mdnarr<<LogIO::POST;
      }
      //os<<"rmsarr="<<rmsarr<<LogIO::POST;
      outMins(slstokes) = minarr;
      outMaxs(slstokes) = maxarr;
      outRmss(slstokes) = rmsarr;
      //cerr<<"Done setting outMin sltokes="<<slstokes<<" to the mins vector"<<endl;
    } // stokes-for-loop end

    Record theOutStatRec;
    if (shp(2) == 1) { //Single Stokes plane
      // remove degenerate axis 
      theOutStatRec.define("min", outMins.nonDegenerate(IPosition(1,1)));
      theOutStatRec.define("max", outMaxs.nonDegenerate(IPosition(1,1)));
      theOutStatRec.define("rms", outRmss.nonDegenerate(IPosition(1,1)));
      if (robust) {
        theOutStatRec.define("medabsdevmed", outMads.nonDegenerate(IPosition(1,1)));
        theOutStatRec.define("median", outMdns.nonDegenerate(IPosition(1,1)));
      }
    }
    else if(shp(3) == 1) { //Single channel plane
      theOutStatRec.define("min", outMins.nonDegenerate(IPosition(1,0)));
      theOutStatRec.define("max", outMaxs.nonDegenerate(IPosition(1,0)));
      theOutStatRec.define("rms", outRmss.nonDegenerate(IPosition(1,0)));
      if (robust) {
        theOutStatRec.define("medabsdevmed", outMads.nonDegenerate(IPosition(1,0)));
        theOutStatRec.define("median", outMdns.nonDegenerate(IPosition(1,0)));
      }
    }
    else {
      theOutStatRec.define("min", outMins);
      theOutStatRec.define("max", outMaxs);
      theOutStatRec.define("rms", outRmss);
      if (robust) {
        theOutStatRec.define("medabsdevmed", outMads);
        theOutStatRec.define("median", outMdns);
      }
    }
    return theOutStatRec;
  }

  // robust image statistics for better noise estimation - revised for making it faster 
  // Modified version to do stats all at once
  Record SDMaskHandler::calcRobustImageStatistics(ImageInterface<float>& res, ImageInterface<float>&  prevmask , LatticeExpr<bool>& pbmask, std::string& LELmask,  Record* regionPtr, const bool robust, Vector<bool>& chanflag )
  { 
    LogIO os( LogOrigin("SDMaskHandler","calcRobustImageStatistics",WHERE) );

    //Bool debugStats(true);

    Array<float> wholemaskdata;
    IPosition maskshp = prevmask.shape();
    IPosition maskstart(4,0);
    IPosition masklength(4,maskshp(0),maskshp(1), 1, 1);
    Slicer masksl(maskstart, masklength);
    prevmask.doGetSlice(wholemaskdata,masksl); // single plane
    float npixwholemask = sum(wholemaskdata); 
    bool fullmask(false);

    if (npixwholemask == (float) maskshp(0) * (float) maskshp(1) ) {
       fullmask=true;
       os<<LogIO::DEBUG1 <<"Appears to be fully masked! npix for the whole mask ="<<npixwholemask<<LogIO::POST;
    }
    
    //res.get(resdata);
    //tempres->put(resdata);
    // if input image (res) has a pixel mask, make sure to honor it so the region is exclude from statistics
    //if (res.hasPixelMask()) {
    //  tempres->attachMask(res.pixelMask());
    //}
    if (nfalse(pbmask.getMask())) {
      os<<LogIO::DEBUG1<<"has pbmask..."<<LogIO::POST;
      os<<LogIO::DEBUG1<<"-> nfalse(pbmask)="<<nfalse(pbmask.getMask())<<LogIO::POST;
    }
   
    // do stats on a whole cube at once for each algrithms
    //check Stokes and spectral axes
    IPosition shp = res.shape();
    int specaxis = CoordinateUtil::findSpectralAxis(res.coordinates());
    unsigned int nchan = shp(specaxis);
    Vector<Stokes::StokesTypes> whichPols;
    int stokesaxis = CoordinateUtil::findStokesAxis(whichPols, res.coordinates());
    unsigned int nStokes= shp(stokesaxis);
    unsigned int iaxis2;
    unsigned int iaxis3;
   
    //TempImage<Bool> pbmaskim(shp, tempres->coordinates(), memoryToUse());
    //TempImage<Bool> pbmaskim(shp, res.coordinates(), memoryToUse());
    //pbmaskim.copyData(pbmask);
 
    //check dimensions of tempres, prevmask, pbmask 
    if (prevmask.shape()!=shp) {
      throw(AipsError("Mismatch in shapes of the previous mask and residual image"));
    }
    else if (pbmask.shape()!=shp) {
      throw(AipsError("Mismatch in shapes of pbmask and residual image"));
    }

    //for stats storage
    IPosition statshape(2, shp(2), shp(3));
    Array<double> outMins(statshape);
    Array<double> outMaxs(statshape);
    Array<double> outRmss(statshape);
    Array<double> outMads(statshape);
    Array<double> outMdns(statshape);

    //do stats for each algortims all at once.
    // 2nd arg is regionRecord, 3rd is LELmask expression and those will be AND 
    // to define a region to be get statistics
    //ImageStatsCalculator imcalc( tempres_ptr, 0, "", False); 
    // Chauvenet over a full image  
    // for an empty (= no mask) mask, use Chauvenet algorithm with maxiter=5 and zscore=-1
    TempImage<float>* tempRes = new TempImage<float>(res.shape(), res.coordinates(), memoryToUse());
    tempRes->copyData(res);
    tempRes->attachMask(pbmask);
    std::shared_ptr<casacore::ImageInterface<float> > tempres_ptr(tempRes);
    ImageStatsCalculator<float> imcalc( tempres_ptr, regionPtr, LELmask, false); 
    Vector<int> axes(2);
    axes[0] = 0;
    axes[1] = 1;
    imcalc.setAxes(axes);
    os<<LogIO::DEBUG1<<"Using Chauvenet algorithm for image statistics for a whole cube"<<LogIO::POST;
    imcalc.configureChauvenet(double(-1.0), int(5));
    imcalc.setRobust(robust);
    Record thestatsNoMask = imcalc.statistics();

    // do stats outside the mask
    //tempres_ptr.reset();
    Record thestatsWithMask;
    if(!fullmask) {
      TempImage<float>* tempRes2 = new TempImage<float>(res.shape(), res.coordinates(), memoryToUse());
      tempRes2->copyData(res);
      os<<LogIO::DEBUG1<<"Do the image statitistics in a region outside the mask..."<<LogIO::POST;
      LatticeExpr<bool> outsideMaskReg;
      outsideMaskReg = LatticeExpr<bool> (iif(prevmask == 1.0 || !pbmask, false, true));
      // need this case? for no existance of pb mask? 
      //outsideMaskReg = LatticeExpr<Bool> (iif(prevmask == 1.0, False, True));
      tempRes2->attachMask(outsideMaskReg);
      std::shared_ptr<casacore::ImageInterface<float> > tempres_ptr2(tempRes2);
      ImageStatsCalculator<float> imcalc2( tempres_ptr2, regionPtr, LELmask, false);
      imcalc2.setAxes(axes);
      imcalc2.setRobust(robust);
      thestatsWithMask = imcalc2.statistics(); 
    }

    Array<double> arrminsNoMask, arrmaxsNoMask, arrrmssNoMask, arrmadsNoMask, arrmdnsNoMask;  
    Array<double> arrmins, arrmaxs, arrrmss, arrmads, arrmdns;  
    thestatsNoMask.get(RecordFieldId("min"), arrminsNoMask);
    thestatsNoMask.get(RecordFieldId("max"), arrmaxsNoMask);
    thestatsNoMask.get(RecordFieldId("rms"), arrrmssNoMask);
    IPosition statsind(arrmins.ndim(), 0);
    //robust = True only 
    if (robust) { 
      thestatsNoMask.get(RecordFieldId("medabsdevmed"), arrmadsNoMask);
      thestatsNoMask.get(RecordFieldId("median"), arrmdnsNoMask);
    } 
    if (!fullmask) { // with Mask stats 
      thestatsWithMask.get(RecordFieldId("min"), arrmins);
      thestatsWithMask.get(RecordFieldId("max"), arrmaxs);
      thestatsWithMask.get(RecordFieldId("rms"), arrrmss);
      if (robust) {
        thestatsWithMask.get(RecordFieldId("medabsdevmed"), arrmads);
        thestatsWithMask.get(RecordFieldId("median"), arrmdns);
      }
    }

    for (unsigned int istokes = 0; istokes < nStokes; istokes++) {
      std::vector<double> mins, maxs, rmss, mads, mdns;
      for (unsigned int ichan = 0; ichan < nchan; ichan++ ) {
        if (stokesaxis==3) {
          iaxis2 = ichan;
          iaxis3 = istokes;
          statsind(0) = iaxis2;
          if (nStokes>1) {
            statsind(1) = iaxis3;
          }
        }
        else {
          iaxis2 = istokes;
          iaxis3 = ichan;
          if (nStokes>1) {
            statsind(0) = iaxis2;
            statsind(1) = iaxis3;
          }
          else { // Stokes axis is degenerate
            statsind(0) = iaxis3;
          } 
        }
        
        if (chanflag.nelements()==0 || !chanflag(ichan)) { // get new stats
        // check if mask is empty (evaulated as the whole input mask )
        Array<float> maskdata; 
        IPosition start(4, 0, 0, iaxis2, iaxis3);
        IPosition length(4, shp(0),shp(1), 1, 1);
        Slicer sl(start, length);
        //os<<"slicer for subimage start="<<start<<" length="<<length<<LogIO::POST;
        // create subimage (slice) of tempres
        //AxesSpecifier aspec(False);
        //SubImage<Float>* subprevmask = new SubImage<Float>(prevmask, sl, aspec, True);
        
        // get chan mask data to evaulate no mask 
        prevmask.doGetSlice(maskdata,sl); // single plane
        float nmaskpix = sum(maskdata);
        Array<bool> booldata;

    
        double min, max, rms, mad, mdn;
        // for an empty (= no mask) mask, use Chauvenet algorithm with maxiter=5 and zscore=-1
        if (nmaskpix==0.0 || fullmask ) {
          os<<"[C"<<ichan<<"] Using Chauvenet algorithm for the image statistics "<<LogIO::POST;
          if(arrminsNoMask.nelements()==0 || arrmaxsNoMask.nelements() ==0 || arrrmssNoMask.nelements() ==0){
            throw(AipsError("No image statistics possible on zero element data"));
          }
          min = arrminsNoMask(statsind);
          max = arrmaxsNoMask(statsind);
          rms = arrrmssNoMask(statsind);
          if (robust) {
              if(arrmadsNoMask.nelements()==0 || arrmdnsNoMask.nelements() ==0 || arrrmssNoMask.nelements() ==0)               
                throw(AipsError("No robust image statistics possible on zero element data"));
             mad = arrmadsNoMask(statsind);
             mdn = arrmdnsNoMask(statsind);
          }
        }
        else {
          //os<<"[C"<<ichan<<"] Using the image statitistics in a region outside the mask"<<LogIO::POST;
          // If the outside-mask region is empty (e.g. mask covers the whole PB),
          // fall back to the whole-cube Chauvenet stats.
          if (arrmins.nelements()==0 || arrmaxs.nelements()==0 || arrrmss.nelements()==0) {
            if (arrminsNoMask.nelements()==0 || arrmaxsNoMask.nelements()==0 || arrrmssNoMask.nelements()==0) {
              throw(AipsError("No image statistics possible on zero element data"));
            }
            min = arrminsNoMask(statsind);
            max = arrmaxsNoMask(statsind);
            rms = arrrmssNoMask(statsind);
            if (robust) {
              if (arrmadsNoMask.nelements()==0 || arrmdnsNoMask.nelements()==0) {
                throw(AipsError("No robust image statistics possible on zero element data"));
              }
              mad = arrmadsNoMask(statsind);
              mdn = arrmdnsNoMask(statsind);
            }
          }
          else {
            min = arrmins(statsind);
            max = arrmaxs(statsind);
            rms = arrrmss(statsind);
            if (robust) { 
               mad = arrmads(statsind);
               mdn = arrmdns(statsind);
            }
          }
        }

    
        // repack 
        //if (arrmaxs.nelements()==0 ){
        //  throw(AipsError("No image statisitics is returned. Possible the whole image is masked."));
        //}

        mins.push_back(min);
        maxs.push_back(max);
        rmss.push_back(rms);
        if (robust) { 
          mads.push_back(mad);
          mdns.push_back(mdn);
        }
        }// if-ichanflag end
        else {
          mins.push_back(double(0.0));
          maxs.push_back(double(0.0));
          rmss.push_back(double(0.0));
          if (robust) { 
            mads.push_back(double(0.0));
            mdns.push_back(double(0.0));
          }
        } 
      } // chan-for-loop end
      //os<<" rms vector for stokes="<<istokes<<" : "<<rmss<<LogIO::POST;
      //os<<"outMins.shape="<<outMins.shape()<<LogIO::POST;
        
      IPosition start(2, istokes, 0);
      IPosition length(2, 1, nchan); // slicer per Stokes
      //Slicer sl(blc, trc,Slicer::endIsLast );
      Slicer slstokes(start, length);
      //cerr<<"set outMin slstokes="<<slstokes<<" to the mins vector"<<endl;
      Vector<double> minvec(mins);
      Vector<double> maxvec(maxs);
      Vector<double> rmsvec(rmss);
      //os<<"stl vector rmss"<<rmss<<LogIO::POST;
      //os<<"rmsvec.shape="<<rmsvec.shape()<<" rmsvec="<<rmsvec<<LogIO::POST;
      Matrix<double> minmat(minvec);
      Matrix<double> maxmat(maxvec);
      //Matrix<Double> rmsmat((Vector<Double>) rmss);
      Matrix<double> rmsmat(rmsvec);
      //os<<"Intial shape of rmsmat="<<rmsmat.shape()<<LogIO::POST;
      //os<<"Intial content of rmsmat="<<rmsmat<<LogIO::POST;
      // copyValues do not work if there is a degerate axis in front
      minmat.resize(IPosition(2, nchan, 1),true);
      maxmat.resize(IPosition(2, nchan, 1),true);
      rmsmat.resize(IPosition(2, nchan, 1),true);
      Array<double> minarr = transpose(minmat);
      Array<double> maxarr = transpose(maxmat);
      Array<double> rmsarr = transpose(rmsmat);
      if (robust) {
        Vector<double> madvec(mads);
        Vector<double> mdnvec(mdns);
        Matrix<double> madmat(madvec);
        Matrix<double> mdnmat(mdnvec);
        madmat.resize(IPosition(2, nchan, 1),true);
        mdnmat.resize(IPosition(2, nchan, 1),true);
        Array<double> madarr = transpose(madmat);
        Array<double> mdnarr = transpose(mdnmat);
        outMads(slstokes) = madarr;
        outMdns(slstokes) = mdnarr;
        //os<<"madarr="<<madarr<<LogIO::POST;
        //os<<"mdnarr="<<mdnarr<<LogIO::POST;
      }
      outMins(slstokes) = minarr;
      outMaxs(slstokes) = maxarr;
      outRmss(slstokes) = rmsarr;
    } // stokes-for-loop end

    Record theOutStatRec;
    if (shp(2) == 1) { //Single Stokes plane
      // remove degenerate axis 
      //os<<"Stokes axis has a single Stokes"<<LogIO::POST;
      theOutStatRec.define("min", outMins.nonDegenerate(IPosition(1,1)));
      theOutStatRec.define("max", outMaxs.nonDegenerate(IPosition(1,1)));
      theOutStatRec.define("rms", outRmss.nonDegenerate(IPosition(1,1)));
      if (robust) {
        theOutStatRec.define("medabsdevmed", outMads.nonDegenerate(IPosition(1,1)));
        theOutStatRec.define("median", outMdns.nonDegenerate(IPosition(1,1)));
      }
    }
    else if(shp(3) == 1) { //Single channel plane
      theOutStatRec.define("min", outMins.nonDegenerate(IPosition(1,0)));
      theOutStatRec.define("max", outMaxs.nonDegenerate(IPosition(1,0)));
      theOutStatRec.define("rms", outRmss.nonDegenerate(IPosition(1,0)));
      if (robust) {
        theOutStatRec.define("medabsdevmed", outMads.nonDegenerate(IPosition(1,0)));
        theOutStatRec.define("median", outMdns.nonDegenerate(IPosition(1,0)));
      }
    }
    else {
      theOutStatRec.define("min", outMins);
      theOutStatRec.define("max", outMaxs);
      theOutStatRec.define("rms", outRmss);
      if (robust) {
        theOutStatRec.define("medabsdevmed", outMads);
        theOutStatRec.define("median", outMdns);
      }
    }
    
    return theOutStatRec;
  }

  void SDMaskHandler::autoMaskByThreshold(ImageInterface<float>& mask,
                                          const ImageInterface<float>& res, 
                                          const ImageInterface<float>& psf, 
                                          const Quantity& resolution,
                                          const float& resbybeam,
                                          const Quantity& qthresh, 
                                          const float& fracofpeak,
                                          const Record& stats, 
                                          const float& sigma, 
                                          const int nmask,
                                          const bool autoadjust) 
  {
    LogIO os( LogOrigin("SDMaskHandler","autoMaskByThreshold",WHERE) );
    Array<double> rms, max;
    double rmsthresh, minrmsval, maxrmsval, minmaxval, maxmaxval;
    IPosition minrmspos, maxrmspos, minmaxpos, maxmaxpos;
    int npix;
    //for debug set to True to save intermediate mask images on disk
    bool debug(false);

    //automask stage selecitons
    bool dobin(true);
    bool doregrid(true);
    bool doconvolve(true);

    // taking account for beam or input resolution
    TempImage<float> tempmask(mask.shape(), mask.coordinates(), memoryToUse());
    IPosition shp = mask.shape();
    CoordinateSystem incsys = res.coordinates();
    Vector<double> incVal = incsys.increment(); 
    Vector<std::string> incUnit = incsys.worldAxisUnits();
    Quantity qinc(incVal[0],incUnit[0]);
    if (resolution.get().getValue() ) {
      //npix = 2*Int(abs( resolution/(qinc.convert(resolution),qinc) ).getValue() );
      npix = int(abs( resolution/(qinc.convert(resolution),qinc) ).getValue() );
      os << LogIO::NORMAL2 << "Use the input resolution:"<<resolution<<" fo binning "<< LogIO::POST;
      os << LogIO::DEBUG1 << "inc = "<<qinc.getValue(resolution.getUnit())<<LogIO::POST;
    }
    else {
      //use beam from residual or psf
      ImageInfo resInfo = res.imageInfo();
      ImageInfo psfInfo = psf.imageInfo();
      GaussianBeam beam;
      if (resInfo.hasBeam() || psfInfo.hasBeam()) {
        if (resInfo.hasSingleBeam()) {
          beam = resInfo.restoringBeam();  
        }
        else if (resInfo.hasMultipleBeams()) {
          beam = CasaImageBeamSet(resInfo.getBeamSet()).getCommonBeam(); 
        }
        else if (psfInfo.hasSingleBeam()) {
          beam = psfInfo.restoringBeam();  
        }
        else {
          beam = CasaImageBeamSet(psfInfo.getBeamSet()).getCommonBeam(); 
        }
        Quantity bmaj = beam.getMajor();
        Quantity bmin = beam.getMinor();
        if (resbybeam > 0.0 ) {
          //npix = 2*Int( Double(resbybeam) * abs( (bmaj/(qinc.convert(bmaj),qinc)).get().getValue() ) );
          npix = int( double(resbybeam) * abs( (bmaj/(qinc.convert(bmaj),qinc)).get().getValue() ) );
          os << LogIO::NORMAL2 << "Use "<< resbybeam <<" x  beam size(maj)="<< double(resbybeam)*bmaj <<" for binning."<< LogIO::POST;
        }
        else {
          //npix = 2*Int( abs( (bmaj/(qinc.convert(bmaj),qinc)).get().getValue() ) );
          npix = int( abs( (bmaj/(qinc.convert(bmaj),qinc)).get().getValue() ) );
          os << LogIO::NORMAL2 << "Use a beam size(maj):"<<bmaj<<" for binning."<< LogIO::POST;
        } 
      }
      else {
         throw(AipsError("No restoring beam(s) in the input image/psf or resolution is given"));
      }
    }
    os << LogIO::DEBUG1 << "Acutal bin size used: npix="<<npix<< LogIO::POST;
    if (npix==0) {
      os << "Resolution too small. No binning (nbin=1)  is applied input image to evaluate the threshold." << LogIO::POST;
      npix=1;
    }

    // Determine threshold from input image stats
    stats.get(RecordFieldId("max"), max);
    stats.get(RecordFieldId("rms"), rms);
    minMax(minmaxval,maxmaxval,minmaxpos, maxmaxpos, max);
    minMax(minrmsval,maxrmsval,minrmspos, maxrmspos, rms); 
    os << LogIO::DEBUG1 <<"stats on the image: max="<<maxmaxval<<" rms="<<maxrmsval<<endl;
    if (fracofpeak) {
      rmsthresh = maxmaxval * fracofpeak; 
      //os << LogIO::NORMAL <<"Threshold by fraction of the peak(="<<fracofpeak<<") * max: "<<rmsthresh<< LogIO::POST;
      os << LogIO::DEBUG1 <<"max at "<<maxmaxpos<<", dynamic range = "<<maxmaxval/rms(maxmaxpos) << LogIO::POST;
    }
    else if (sigma) {
      //cerr<<"minval="<<minval<<" maxval="<<maxval<<endl;
      rmsthresh = maxrmsval * sigma;
      //os << LogIO::NORMAL <<"Threshold by sigma(="<<sigma<<")* rms (="<<maxrmsval<<") :"<<rmsthresh<< LogIO::POST;
      os << LogIO::DEBUG1 <<"max rms at "<<maxrmspos<<", dynamic range = "<<max(maxrmspos)/maxrmsval << LogIO::POST;
    }      
    else {
      rmsthresh = qthresh.getValue(Unit("Jy"));
      if ( rmsthresh==0.0 ) 
        { throw(AipsError("Threshold for automask is not set"));}
    }
    //os << LogIO::NORMAL2 <<" thresh="<<rmsthresh<<LogIO::POST;


    TempImage<float>* tempIm2 = new TempImage<float>(res.shape(), res.coordinates(), memoryToUse());
    TempImage<float>* tempIm = new TempImage<float>(res.shape(), res.coordinates(), memoryToUse());
    tempIm->copyData(res);    

    SPCIIF tempIm2_ptr(tempIm2);
    SPIIF tempIm3_ptr(tempIm);
    SPIIF tempIm_ptr;
    //
    //binning stage
    if (dobin) {
      tempIm_ptr =  makeMaskFromBinnedImage(res, npix, npix, fracofpeak, sigma, nmask, autoadjust, rmsthresh);
      //for debugging: save the mask at this stage
      if (debug) {
        PagedImage<float> tempBinIm(TiledShape(tempIm_ptr.get()->shape()), tempIm_ptr.get()->coordinates(), "binnedThresh.Im");
        tempBinIm.copyData(*(tempIm_ptr.get()));
      }
    }
    if (doregrid) {
      //regrid
      os << LogIO::DEBUG1 <<" now regridding..."<<LogIO::POST;
      IPosition axes(3,0, 1, 2);
      Vector<int> dirAxes = CoordinateUtil::findDirectionAxes(incsys);
      axes(0) = dirAxes(0);
      axes(1) = dirAxes(1);
      axes(2) = CoordinateUtil::findSpectralAxis(incsys);
      Record* dummyrec = 0;
      SPCIIF inmask_ptr(tempIm_ptr);
      ImageRegridder<float> regridder(inmask_ptr, "", tempIm2_ptr, axes, dummyrec, "", true, shp);
      regridder.setMethod(Interpolate2D::LINEAR);
      tempIm_ptr = regridder.regrid();
      //for debugging: save the mask at this stage
      if (debug) {
        PagedImage<float> tempGridded(TiledShape(tempIm_ptr.get()->shape()), tempIm_ptr.get()->coordinates(), "binAndGridded.Im");
        tempGridded.copyData(*(tempIm_ptr.get()));
      }
    }
    else {
      tempIm_ptr = tempIm3_ptr;
    }
    if (doconvolve) {
    //
      SPIIF outmask = convolveMask(*(tempIm_ptr.get()), npix, npix);
      tempIm_ptr = outmask;
      //
      //for debugging: save the mask at this stage
      if (debug) { 
        PagedImage<float> tempconvIm(TiledShape(tempIm_ptr.get()->shape()), tempIm_ptr.get()->coordinates(),"convolved.Im");
        tempconvIm.copyData(*(tempIm_ptr.get()));
      }
      //os<<"done convolving the mask "<<LogIO::POST;
    }

    //os <<"Final thresholding with rmsthresh/afactor="<< rmsthresh/afactor <<LogIO::POST;
    //LatticeExpr<Float> themask( iif( *(tempIm_ptr.get()) > rmsthresh/afactor, 1.0, 0.0 ));
    // previous 1/0 mask (regridded), max pix value should be <1.0, take arbitary cut off at 0.1
    LatticeExpr<float> themask( iif( *(tempIm_ptr.get()) > 0.1, 1.0, 0.0 ));
    if (res.hasPixelMask()) {
      LatticeExpr<bool>  pixmask(res.pixelMask()); 
      mask.copyData( (LatticeExpr<float>)( iif((mask + themask) > 0.0 && pixmask, 1.0, 0.0  ) ) );
      os <<LogIO::DEBUG1 <<"add previous mask, pbmask and the new mask.."<<LogIO::POST;
    }
    else {
      //for debug
      /***
      PagedImage<Float> tempthemask(TiledShape(tempIm_ptr.get()->shape()), tempIm_ptr.get()->coordinates(),"tempthemask.Im");
      tempthemask.copyData(themask);
      ***/

      //os <<"Lattice themask is created..."<<LogIO::POST;
      //LatticeExpr<Float> themask( iif( tempconvim > rmsthresh/afactor, 1.0, 0.0 ));
      mask.copyData( (LatticeExpr<float>)( iif((mask + themask) > 0.0, 1.0, 0.0  ) ) );
      os <<LogIO::DEBUG1 <<"add previous mask and the new mask.."<<LogIO::POST;
    }
  }

  void SDMaskHandler::autoMaskByThreshold2(ImageInterface<float>& mask,
                                          const ImageInterface<float>& res, 
                                          const ImageInterface<float>& psf, 
                                          const Quantity& resolution,
                                          const float& resbybeam,
                                          const Quantity& qthresh, 
                                          const float& fracofpeak,
                                          const Record& stats, 
                                          const float& sigma, 
                                          const int nmask) 
  {
    LogIO os( LogOrigin("SDMaskHandler","autoMaskByThreshold2",WHERE) );
    Array<double> rms, max;
    double rmsthresh, minrmsval, maxrmsval, minmaxval, maxmaxval;
    IPosition minrmspos, maxrmspos, minmaxpos, maxmaxpos;
    int npix;
    int beampix;

    //for debug set to True to save intermediate mask images on disk
    //Bool debug(False);

    // taking account for beam or input resolution
    TempImage<float> tempmask(mask.shape(), mask.coordinates(), memoryToUse());
    IPosition shp = mask.shape();
    CoordinateSystem incsys = res.coordinates();
    Vector<double> incVal = incsys.increment(); 
    Vector<std::string> incUnit = incsys.worldAxisUnits();
    Quantity qinc(incVal[0],incUnit[0]);
    if (resolution.get().getValue() ) {
      npix = int(abs( resolution/(qinc.convert(resolution),qinc) ).getValue() );
      beampix = int( M_PI * npix * npix /(4.*M_LN2)); 
      os << LogIO::NORMAL2 << "Use the input resolution:"<<resolution<<" for pruning "<< LogIO::POST;
      os << LogIO::DEBUG1 << "inc = "<<qinc.getValue(resolution.getUnit())<<LogIO::POST;
    }
    else {
      //use beam from residual or psf
      ImageInfo resInfo = res.imageInfo();
      ImageInfo psfInfo = psf.imageInfo();
      GaussianBeam beam;
      int npixmin;
      if (resInfo.hasBeam() || psfInfo.hasBeam()) {
        if (resInfo.hasSingleBeam()) {
          beam = resInfo.restoringBeam();  
        }
        else if (resInfo.hasMultipleBeams()) {
          beam = CasaImageBeamSet(resInfo.getBeamSet()).getCommonBeam(); 
        }
        else if (psfInfo.hasSingleBeam()) {
          beam = psfInfo.restoringBeam();  
        }
        else {
          beam = CasaImageBeamSet(psfInfo.getBeamSet()).getCommonBeam(); 
        }
        Quantity bmaj = beam.getMajor();
        Quantity bmin = beam.getMinor();
        if (resbybeam > 0.0 ) {
          npix = int( double(resbybeam) * abs( (bmaj/(qinc.convert(bmaj),qinc)).get().getValue() ) );
          npixmin = int( double(resbybeam) * abs( (bmin/(qinc.convert(bmin),qinc)).get().getValue() ) );
          beampix = int(M_PI * npix * npixmin / (4. * M_LN2));
          
          os << LogIO::NORMAL2 << "Use "<< resbybeam <<" x  beam size(maj)="<< double(resbybeam)*bmaj <<" for pruning."<< LogIO::POST;
        }
        else {
          npix = int( abs( (bmaj/(qinc.convert(bmaj),qinc)).get().getValue() ) );
          npixmin = int(  abs( (bmin/(qinc.convert(bmin),qinc)).get().getValue() ) );
          beampix = int(M_PI * npix * npixmin / (4. * M_LN2));
          os << LogIO::NORMAL2 << "Use a beam size(maj):"<<bmaj<<" for pruning."<< LogIO::POST;
        } 
      }
      else {
         throw(AipsError("No restoring beam(s) in the input image/psf or resolution is given"));
      }
    }
    os << LogIO::DEBUG1 << "Acutal bin size used: npix="<<npix<< LogIO::POST;

    // Determine threshold from input image stats
    stats.get(RecordFieldId("max"), max);
    stats.get(RecordFieldId("rms"), rms);
    minMax(minmaxval,maxmaxval,minmaxpos, maxmaxpos, max);
    minMax(minrmsval,maxrmsval,minrmspos, maxrmspos, rms); 
    os << LogIO::DEBUG1 <<"stats on the image: max="<<maxmaxval<<" rms="<<maxrmsval<<endl;
    if (fracofpeak) {
      rmsthresh = maxmaxval * fracofpeak; 
      os << LogIO::NORMAL <<"Threshold by fraction of the peak(="<<fracofpeak<<") * max: "<<rmsthresh<< LogIO::POST;
      os << LogIO::DEBUG1 <<"max at "<<maxmaxpos<<", dynamic range = "<<maxmaxval/rms(maxmaxpos) << LogIO::POST;
    }
    else if (sigma) {
      //cerr<<"minval="<<minval<<" maxval="<<maxval<<endl;
      rmsthresh = maxrmsval * sigma;
      os << LogIO::NORMAL <<"Threshold by sigma(="<<sigma<<")* rms (="<<maxrmsval<<") :"<<rmsthresh<< LogIO::POST;
      os << LogIO::DEBUG1 <<"max rms at "<<maxrmspos<<", dynamic range = "<<max(maxrmspos)/maxrmsval << LogIO::POST;
    }      
    else {
      rmsthresh = qthresh.getValue(Unit("Jy"));
      if ( rmsthresh==0.0 ) 
        { throw(AipsError("Threshold for automask is not set"));}
    }
    os << LogIO::NORMAL2 <<" thresh="<<rmsthresh<<LogIO::POST;

    std::shared_ptr<ImageInterface<float> > tempIm_ptr = pruneRegions(res, rmsthresh, nmask, beampix);
    LatticeExpr<float> themask( iif( *(tempIm_ptr.get()) > rmsthresh, 1.0, 0.0 ));

    //for debug
    /***
    PagedImage<Float> tempthemask(TiledShape(tempIm_ptr.get()->shape()), tempIm_ptr.get()->coordinates(),"tempthemask.Im");
    tempthemask.copyData(themask);
    ***/
    if (res.hasPixelMask()) {
      LatticeExpr<bool>  pixmask(res.pixelMask()); 
      mask.copyData( (LatticeExpr<float>)( iif((mask + themask) > 0.0 && pixmask, 1.0, 0.0  ) ) );
      mask.clearCache();
      mask.unlock();
      mask.tempClose();
      os <<LogIO::DEBUG1 <<"Add previous mask, pbmask and the new mask.."<<LogIO::POST;
    }
    else {
      //os <<"Lattice themask is created..."<<LogIO::POST;
      //LatticeExpr<Float> themask( iif( tempconvim > rmsthresh/afactor, 1.0, 0.0 ));
      mask.copyData( (LatticeExpr<float>)( iif((mask + themask) > 0.0, 1.0, 0.0  ) ) );
      os <<LogIO::DEBUG1 <<"Add previous mask and the new mask.."<<LogIO::POST;
    }
  }//end of makeAutoMaskByThreshold2

  // *** auto-multithresh  ***
  // for implemtation of Amanda's algorithm
  void SDMaskHandler::autoMaskByMultiThreshold(ImageInterface<float>& mask,
                                          ImageInterface<float>& posmask,
                                          const ImageInterface<float>& res, 
                                          const ImageInterface<float>& psf, 
                                          const Record& stats, 
                                          const Record& robuststats, 
                                          const int iterdone,
                                          Vector<bool>& chanFlag,
                                          const float& minPercentChange,
                                          const float& sidelobeLevel,
                                          const float& sidelobeThresholdFactor,
                                          const float& noiseThresholdFactor,
                                          const float& lowNoiseThresholdFactor,
                                          const float& negativeThresholdFactor,
                                          const float& cutThreshold,
                                          const float& smoothFactor,
                                          const float& minBeamFrac, 
                                          const int growIterations,
                                          const bool doGrowPrune,
                                          const bool verbose,
                                          const bool isthresholdreached,
                                          double perImageBudgetMB)
  {
    LogIO os( LogOrigin("SDMaskHandler","autoMaskByMultiThreshold",WHERE) );
    // Use caller-supplied per-image budget when available; fall back to memoryToUse().
    double budgetMB = (perImageBudgetMB > 0.0) ? perImageBudgetMB : memoryToUse();
    Array<double> rmss, maxs, mins, mads, mdns;
    Array<double> resRmss;
    IPosition minrmspos, maxrmspos, minmaxpos, maxmaxpos, minmadpos, maxmadpos;
    int nxpix, nypix;

    // % min mask pixel change (to trigger new automask creation per chan plane) to a fractional change 
    float fracChange = minPercentChange/100.0;

    //store summary info
    Record summaryRec;
    summaryRec.define("sidelobelevel",sidelobeLevel); 

    //for debug set to True to save intermediate mask images on disk
    bool debug(false); // create additional temp masks for debugging
    bool debug2(false); // debug2 saves masks before/after prune and binary dilation
    
    //set true to use calcImageStatistics2 and thresholds adjusted for the location (median)
    //Bool newstats(True); // turn on new stats definition of threshold calc.

    //Timer
    Timer timer;

    //debug
    if (debug2) {
      PagedImage<float> tempcurinmask(mask.shape(), mask.coordinates(), "currrent-in-mask-"+std::string(casacore::ValueToString(iterdone))+".im");
      tempcurinmask.copyData(mask);
    }
      
    // set up a container for a full cube negative mask
    //if (negativeThresholdFactor > 0) {
    TempImage<float> thenegmask(mask.shape(), mask.coordinates(), budgetMB);
    thenegmask.set(0);  
    //}
    // taking account for beam or input resolution
    //IPosition shp = mask.shape();
    CoordinateSystem incsys = res.coordinates();
    Vector<double> incVal = incsys.increment(); 
    Vector<std::string> incUnit = incsys.worldAxisUnits();
    Quantity qinc(incVal[0],incUnit[0]);
    //use beam from residual or psf
    ImageInfo resInfo = res.imageInfo();
    ImageInfo psfInfo = psf.imageInfo();

    GaussianBeam beam, modbeam; // modbeam for smooth
    double pruneSize; 
    if (resInfo.hasBeam() || psfInfo.hasBeam()) {
      if (resInfo.hasSingleBeam()) {
        beam = resInfo.restoringBeam();  
      }
      else if (resInfo.hasMultipleBeams()) {
        beam = CasaImageBeamSet(resInfo.getBeamSet()).getCommonBeam(); 
      }
      else if (psfInfo.hasSingleBeam()) {
        beam = psfInfo.restoringBeam();  
      }
      else {
        beam = CasaImageBeamSet(psfInfo.getBeamSet()).getCommonBeam(); 
      }
      // check
      if(std::isinf( beam.getMajor(Unit("arcsec"))) || std::isinf( beam.getMinor(Unit("arcsec"))) ){
        throw(AipsError("A bad common beam, which is used to set smoothing and pruning sizes for automask. At least one of the axes of the beam is infinite."));
      }
      Quantity bmaj = beam.getMajor();
      Quantity bmin = beam.getMinor();
      //for pruning for now
      // minBeamFrac * beamarea 
      double beamfrac=1.0;
      if (minBeamFrac > 0.0) {
          beamfrac = (double) minBeamFrac; 
      }
      double beampix = pixelBeamArea(beam, incsys);
      pruneSize = beamfrac * beampix;
      //beam in pixels
      nxpix = int( double(smoothFactor) * abs( (bmaj/(qinc.convert(bmaj),qinc)).get().getValue() ) );
      nypix = int( double(smoothFactor) * abs( (bmin/(qinc.convert(bmin),qinc)).get().getValue() ) );
      modbeam.setMajorMinor(double(smoothFactor) * bmaj, double(smoothFactor) * bmin);
      modbeam.setPA(beam.getPA());
      
      os<<LogIO::DEBUG1<<"beam in pixels: B_maj="<<nxpix<<" B_min="<<nypix<<" beam area="<<beampix<<LogIO::POST;
      os<<LogIO::NORMAL <<"prune size="<<pruneSize<<"(minbeamfrac="<<minBeamFrac<<" * beampix="<<beampix<<")"<<LogIO::POST;
      summaryRec.define("pruneregionsize",pruneSize);
    }
    else {
      throw(AipsError("No restoring beam(s) in the input image/psf"));
    }


    //One time parameter checks 
    if (!iterdone) {
        if (cutThreshold >=0.2) {
            os<<LogIO::WARN<<"Faint regions may not be included in the final mask. Consider decreasing cutthreshold."<<LogIO::POST;
        }
    }

    // Determine threshold from input image stats
    stats.get(RecordFieldId("max"), maxs);
    stats.get(RecordFieldId("min"), mins);
    // robuststats may contains only robustrms and medians if it is filled by calcRobustRMS
    if (robuststats.isDefined("rms")) {
      robuststats.get(RecordFieldId("rms"), rmss);
      robuststats.get(RecordFieldId("medabsdevmed"), mads);
      resRmss = mads * 1.4826;
      os<<LogIO::DEBUG1<<" rms from MAD (mads*1.4826)= "<<resRmss<<LogIO::POST;
    }
    else if (robuststats.isDefined("robustrms") ) {
      robuststats.get(RecordFieldId("robustrms"),resRmss); // already converted from MAD to rms  
      os<<LogIO::DEBUG1<<" robustrms from MAD (mads*1.4826)= "<<resRmss<<LogIO::POST;
    }
    os<<LogIO::DEBUG1<<"get mdns"<<LogIO::POST;
    robuststats.get(RecordFieldId("median"), mdns);
    
    //check for pbmask
    IPosition imshp=res.shape();
    IPosition imstart(4, 0, 0, 0, 0);
    IPosition imlength(4, imshp(0),imshp(1), imshp(2), imshp(3));

    float sidelobeThreshold;
    float noiseThreshold;
    float lowNoiseThreshold;
    float negativeThreshold;
    //
    //determine shape, nchan, npol from residual image
    CoordinateSystem imcoord = res.coordinates(); 
    int specAxis = CoordinateUtil::findSpectralAxis(imcoord);
    Vector <Stokes::StokesTypes> whichPols;
    int polAxis = CoordinateUtil::findStokesAxis(whichPols, imcoord);
    int nchan = -1;
    int npol = -1;
    if (specAxis != -1) {
      nchan = imshp(specAxis);
    }
    if (polAxis != -1 ) {
      npol = imshp(polAxis);
    }  
    //Int specAxis = CoordinateUtil::findSpectralAxis(res.coordinates());
    // here, now chindx really means index to extract per-plane
    //
    IPosition statshp = mdns.shape();
    IPosition chindx = statshp;
    int poldim = (npol == -1? 1:npol); 
    int chandim = (nchan == -1? 1:nchan); 
    Matrix<float> maskThreshold(poldim, chandim);
    Matrix<float> lowMaskThreshold(poldim, chandim);
    Matrix<float> negativeMaskThreshold(poldim, chandim);
    Matrix<std::string> ThresholdType(poldim, chandim);
    Matrix<bool> pruned(poldim, chandim);

    //for (uInt ich=0; ich < mads.nelements(); ich++) {
    for (unsigned int ich=0; ich < (unsigned int)nchan; ich++) {
    // for loop for Stokes as well?
      for (unsigned int ipol=0; ipol < (unsigned int)npol; ipol++) {
        if (nchan!=-1) {
          if(npol==-1 || npol==1) {
            chindx(0) = ich;
          }
          else {
            chindx(0) = ipol;
            chindx(1) = ich;
          }
        }
        else { // pol only
          chindx(0) = ipol;
        }
      
        // turn on a new definition for new stats --- remove old one once tested
      //if (newstats) {
      //  os<<LogIO::DEBUG1<<"Using the new statistics ..."<<LogIO::POST;
      //  sidelobeThreshold = (Float)mdns(chindx) + sidelobeLevel * sidelobeThresholdFactor * (Float)maxs(chindx); 
      //}
      //else {
      //  sidelobeThreshold = sidelobeLevel * sidelobeThresholdFactor * (Float)maxs(chindx); 
      //} 

      // turn on a new definition for new stats --- remove old one once tested
      //if (newstats) {
      //  noiseThreshold = (Float)mdns(chindx) + noiseThresholdFactor * (Float)resRmss(chindx);
      //  lowNoiseThreshold = (Float)mdns(chindx) + lowNoiseThresholdFactor * (Float)resRmss(chindx); 
      //  negativeThreshold = (Float)mdns(chindx) + negativeThresholdFactor * (Float)resRmss(chindx);
      //}
      //else { 
      //  noiseThreshold = noiseThresholdFactor * (Float)resRmss(chindx);
      //  lowNoiseThreshold = lowNoiseThresholdFactor * (Float)resRmss(chindx); 
      //  negativeThreshold = negativeThresholdFactor * (Float)resRmss(chindx);
      //}
      
        // include location (=median)  for both fastnoise=true and false
        double absmax = max(abs(maxs(chindx)), abs(mins(chindx)));
        // start with no offset 
        sidelobeThreshold = sidelobeLevel * sidelobeThresholdFactor * (float)absmax; 
        noiseThreshold = noiseThresholdFactor * (float)resRmss(chindx);
        lowNoiseThreshold = lowNoiseThresholdFactor * (float)resRmss(chindx); 
        negativeThreshold = negativeThresholdFactor * (float)resRmss(chindx);
        //negativeMaskThreshold(ich) = (-1.0)*max(sidelobeThreshold, negativeThreshold) + (Float)mdns(chindx);
        negativeMaskThreshold(ipol, ich) = (-1.0)*max(sidelobeThreshold, negativeThreshold) + (float)mdns(chindx);
        // add the offset
        sidelobeThreshold += (float)mdns(chindx); 
        noiseThreshold += (float)mdns(chindx);
        lowNoiseThreshold += (float)mdns(chindx); 
        negativeThreshold += (float)mdns(chindx);
        //maskThreshold(ich) = max(sidelobeThreshold, noiseThreshold);
        maskThreshold(ipol, ich) = max(sidelobeThreshold, noiseThreshold);
        //lowMaskThreshold(ich) = max(sidelobeThreshold, lowNoiseThreshold);
        lowMaskThreshold(ipol, ich) = max(sidelobeThreshold, lowNoiseThreshold);
        //ThresholdType(ich) = (maskThreshold(ich) == sidelobeThreshold? "sidelobe": "noise");
        ThresholdType(ipol, ich) = (maskThreshold(ipol, ich) == sidelobeThreshold? "sidelobe": "noise");

        os << LogIO::DEBUG1 <<" sidelobeTreshold="<<sidelobeThreshold<<" noiseThreshold="<<noiseThreshold<<" lowNoiseThreshold="<<lowNoiseThreshold<<LogIO::POST;
        os << LogIO::DEBUG1 <<" negativeThreshold(abs)="<<negativeThreshold<<", all thresholds include  location ="<<(float)mdns(chindx)<<LogIO::POST;
        //os << LogIO::DEBUG1 <<" Using "<<ThresholdType(ich)<<" threshold for chan "<<casacore::ValueToString(ich)<<" threshold="<<maskThreshold(ich)<<LogIO::POST;
        os << LogIO::DEBUG1 <<" Using "<<ThresholdType(ipol, ich)<<" threshold for pol "<<casacore::ValueToString(ipol)<<",  chan "<< casacore::ValueToString(ich)<<" threshold="<<maskThreshold(ipol, ich)<<LogIO::POST;
      } // for-ipol
    } // for-ich


    //main per plane loop start here
    IPosition planeshp(imshp.nelements(), 1);
    planeshp(0) = imshp(0); 
    planeshp(1) = imshp(1); 
   
    // store in matrix instead of vector to support full pols 
    Matrix<unsigned int> nreg(poldim, chandim,0);
    Matrix<unsigned int> npruned(poldim, chandim, 0);
    Vector<float> dummysizes;
    Matrix<unsigned int> ngrowreg(poldim, chandim, 0);
    Matrix<unsigned int> ngrowpruned(poldim, chandim, 0);
    Matrix<float> negmaskpixs(poldim, chandim ,0);
    Matrix<bool> allPruned(poldim, chandim, false);
    // for timing info storage
    Vector<double> timeInitThresh(3,0.0);
    Vector<double> timePrune(3,0.0);
    Vector<double> timeSmooth(3,0.0);
    Vector<double> timeGrow(3,0.0);
    Vector<double> timePruneGrow(3,0.0);
    Vector<double> timeSmoothGrow(3,0.0);
    Vector<double> timeNegThresh(3,0.0);

    bool perplanetiming(true);

    for (unsigned int ich=0; ich < (unsigned int)nchan; ich++) {
      if (npol==1) {
        os << LogIO::NORMAL<< "*** Start auto-multithresh processing for Channel "<<ich<<"***"<<LogIO::POST;
      }
      for (unsigned int ipol=0; ipol < (unsigned int)npol; ipol++ ) {  
        if (npol!=1) {
          os << LogIO::NORMAL<< "*** Start auto-multithresh processing for Channel "<<ich<<", Polarization "<<ipol<<"***"<<LogIO::POST;
        }
        // channel skip check
        if (chanFlag(ich)) {
          os << LogIO::NORMAL<<" Skip this channel "<<LogIO::POST;
        }
        else {
          // Below corresponds to createThresholdMask in Amanda's Python code.
            IPosition start(planeshp.nelements(),0);
            if (specAxis != -1) {
              start(specAxis)=ich;
            }
            if (polAxis != -1) {
              start(polAxis)=ipol; 
            } 

            IPosition length(planeshp.nelements(), planeshp(0), planeshp(1), 1, 1);
            Slicer sl(start, length);
            AxesSpecifier aspec(true); // keep degenerate axes
            SubImage<float> planeResImage(res, sl, aspec, true);    
            TempImage<float> planeTempMask(planeResImage.shape(), planeResImage.coordinates(), budgetMB);
            planeTempMask.set(0); // initialize
            //SubImage<Float> subprevmask(prevmask, sl, true, aspec, true);
            // working copy of per-plane previous total mask to be modified. Started with en empty mask. 
            // For an un-touched version of per-plane previous mask, subMask is created at the grow mask step.
            TempImage<float> subprevmask(planeshp, planeResImage.coordinates(), budgetMB);
            subprevmask.set(0);
            SubImage<float> subposmask(posmask, sl, true, aspec, true);
            //Vector<Bool> allPruned(nchan);
            // sigle element vectors for input
            Vector<bool> chanFlag1elem(1);
            chanFlag1elem(0) = chanFlag(ich);
            Vector<float> maskThreshold1elem(1);
            maskThreshold1elem(0) = maskThreshold(ipol,ich);
            Vector<float> lowMaskThreshold1elem(1);
            lowMaskThreshold1elem(0) = lowMaskThreshold(ipol,ich);
            Vector<float> negativeMaskThreshold1elem(1);
            negativeMaskThreshold1elem(0) = negativeMaskThreshold(ipol,ich);

            // *** Pruning *** 
            if (minBeamFrac > 0.0 ) {
              // do pruning...
              //os<<LogIO::NORMAL<<"Pruning the current mask"<<LogIO::POST;
              os << LogIO::NORMAL3 << "Start thresholding: create an initial mask by threshold" << LogIO::POST;
              timer.mark();
              // make temp mask image consist of the original pix value and below the threshold is set to 0 
              //TempImage<Float> maskedRes(res.shape(), res.coordinates(), memoryToUse());
              // single plane
              TempImage<float> maskedRes(planeshp, planeResImage.coordinates(), budgetMB);
              maskedRes.set(0);
              //makeMaskByPerChanThreshold(res, chanFlag, maskedRes, maskThreshold, dummysizes); 
              makeMaskByPerChanThreshold(planeResImage, chanFlag1elem, maskedRes, maskThreshold1elem, dummysizes); 
              timeInitThresh(0)+=timer.real(); timeInitThresh(1)+=timer.user(); timeInitThresh(2)+=timer.system();
              if (perplanetiming) {
                os << LogIO::NORMAL3 << "End thresholding: time to create the initial threshold mask:  real "<< timer.real() 
                   << "s ( user " << timer.user() <<"s, system "<< timer.system() << "s)" << LogIO::POST;
              }
              //if (res.hasPixelMask()) {
              if (planeResImage.hasPixelMask()) {
                //os << LogIO::DEBUG1 <<" HAS MASK....ich="<<ich<<LogIO::POST;
                ArrayLattice<bool> pixmasklat(planeResImage.getMask()); 
                maskedRes.copyData( (LatticeExpr<float>)( iif(pixmasklat, maskedRes, 0.0 ) ) );
                //for debug
                //Array<Float> testdata;
                //maskedRes.get(testdata);
                //os<<" current total of pix values="<<sum(testdata)<<LogIO::POST;
              }
              //TODO MOVE THIS SECTION outside the for-loop -DONE 
              //this section need to be move to the end of automask outside of the main chan loop
              //Vector<Bool> allPruned(nchan);
              //if (!iterdone) noMaskCheck(maskedRes, ThresholdType(ipol,ich));
              if (debug2) {
                os<<LogIO::DEBUG2<<"Saving intermediate masks for this cycle: with name tmp****-"<<iterdone<<".im"<<LogIO::POST;
                std::string tmpfname1="tmpInitThresh-ch"+std::string(casacore::ValueToString(ich))+"pol"+std::string(casacore::ValueToString(ipol))+"iter"+std::string(casacore::ValueToString(iterdone))+".im";
                PagedImage<float> savedPreMask(planeResImage.shape(),planeResImage.coordinates(),tmpfname1);
                savedPreMask.copyData(maskedRes);
              }

              os << LogIO::NORMAL3 << "Start pruning: the initial threshold mask" << LogIO::POST;
              timer.mark();
              //std::shared_ptr<ImageInterface<Float> > tempIm_ptr = pruneRegions2(maskedRes, tempthresh,  -1, pruneSize);
              //temporary storage for single plane results
              Vector<unsigned int> nreg1elem, npruned1elem;
              Vector<bool> allPruned1elem(1);
              std::shared_ptr<ImageInterface<float> > tempIm_ptr = YAPruneRegions(maskedRes, chanFlag1elem, allPruned1elem, nreg1elem, npruned1elem, pruneSize, false);
              nreg(ipol,ich) = nreg1elem(0);
              npruned(ipol, ich) = npruned1elem(0);
              allPruned(ipol, ich) = allPruned1elem(0);
              //tempmask.copyData(*(tempIm_ptr.get()));
              planeTempMask.copyData(*(tempIm_ptr.get()));
              // now this timing for single plane... need to accumlate and report it later????
              timePrune(0)+=timer.real(); timePrune(1)+=timer.user(); timePrune(2)+=timer.system();
              if (perplanetiming) {
                os << LogIO::NORMAL3 << "End pruning: time to prune the initial threshold mask: real " 
                   << timer.real()<< "s (user " << timer.user() <<"s, system "<< timer.system() << "s)" << LogIO::POST;
              }
            
              //if (debug2) {
              //  String tmpfname2="tmpAfterPrune-"+casacore::String(casacore::ValueToString(iterdone))+".im";
              //  PagedImage<Float> savedPrunedPreThreshMask(res.shape(),res.coordinates(),tmpfname2);
              //  savedPrunedPreThreshMask.copyData(*(tempIm_ptr.get()));
              //}
              //themask = LatticeExpr<Float> ( iif( *(tempIm_ptr.get()) > maskThreshold, 1.0, 0.0 ));
              // Need this?
              //makeMaskByPerChanThreshold(*(tempIm_ptr.get()), tempmask, maskThreshold, dummysizes); 
              //if (debug) {
              //  PagedImage<Float> savedPostPrunedMask(res.shape(),res.coordinates(),"tmp-postPruningPostThreshMask.im");
              //  savedPostPrunedMask.copyData(tempmask);
              //}
            }
            else { // ***** No pruning case ******
              os << LogIO::NORMAL3 << "Start thresholding: create an initial threshold mask" << LogIO::POST;
              timer.mark();
              //tempmask.set(0);
              planeTempMask.set(0);
              //makeMaskByPerChanThreshold(res, chanFlag, tempmask, maskThreshold, dummysizes); 
              makeMaskByPerChanThreshold(planeResImage, chanFlag1elem, planeTempMask, maskThreshold1elem, dummysizes);
              if (debug2) {
                std::string tmpnopruneinitmask="tmpInitThreshNoprune-ch"+std::string(casacore::ValueToString(ich))+"pol"+std::string(casacore::ValueToString(ipol))+"iter"+std::string(casacore::ValueToString(iterdone))+".im";
                 PagedImage<float> savedThreshmask(planeResImage.shape(), planeResImage.coordinates(), tmpnopruneinitmask);
                 savedThreshmask.copyData(planeTempMask);
              }

              //if (!iterdone) noMaskCheck(tempmask, ThresholdType);
              timePrune(0)+=timer.real(); timePrune(1)+=timer.user(); timePrune(2)+=timer.system();
              if (perplanetiming) {
                os << LogIO::NORMAL3 << "End trehsholding: time to create the initial threshold mask: real "
                   << timer.real()<<"s (user " << timer.user() <<"s, system "<< timer.system() << "s)" << LogIO::POST;
              }
              //tempmask.copyData(themask);
            } // DONE PRUNING STAGE 

            // ***** SMOOTHING *******
            
            os << LogIO::NORMAL3 << "Start smoothing: the initial threshold mask" << LogIO::POST;
            timer.mark();
            SPIIF outmask = convolveMask(planeTempMask, modbeam );
            
            if (debug2 ) {
                std::string tmpfname3="tmp-postSmoothMask-"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"iter"+casacore::ValueToString(iterdone)+".im";
                PagedImage<float> savedSmoothedMask(planeResImage.shape(),planeResImage.coordinates(),tmpfname3);
                savedSmoothedMask.copyData(*(outmask.get()));
            }


            //clean up (appy cutThreshold to convolved mask image)
            std::string lelmask("");
            //use standard stats
            Record  smmaskstats = calcImageStatistics(*outmask, lelmask, 0, false);
            Array<double> smmaskmaxs;
            smmaskstats.get(RecordFieldId("max"),smmaskmaxs);
            Vector<float> cutThresholdValue(1);

            //if (npol<=1) {
            //  chindx(0) = 0;
            //}
            //else {
            //  chindx(1) = 0;
            //}
            //  cutThresholdValue(ich) = cutThreshold * smmaskmaxs(chindx);
            cutThresholdValue(0) = cutThreshold * smmaskmaxs(IPosition(1,0));
            //os<<LogIO::DEBUG1<<" cutThreshVal("<<ich<<")="<<cutThresholdValue(ich)<<LogIO::POST;
          
            //TempImage<Float> thenewmask(res.shape(),res.coordinates(), memoryToUse());
            //thenewmask.set(0);
            TempImage<float> thenewmask(planeshp,planeResImage.coordinates(), budgetMB);
            thenewmask.set(0);
            //makeMaskByPerChanThreshold(*outmask, chanFlag, thenewmask, cutThresholdValue, dummysizes); 
            makeMaskByPerChanThreshold(*outmask, chanFlag1elem, thenewmask, cutThresholdValue, dummysizes); 
            // Per-plane timing
            timeSmooth(0) += timer.real(); timeSmooth(1) += timer.user(); timeSmooth(2) += timer.system(); 
            if (perplanetiming) {
            os << LogIO::NORMAL3 << "End smoothing: time to create the smoothed initial threshold mask: real "<< timer.real()
               <<"s (user " << timer.user() <<"s, system "<< timer.system() << "s)" <<  LogIO::POST;
            }

          /***
          if (!iterdone) {
            if (!isEmptyMask(*(outmask.get())) && isEmptyMask(thenewmask)) os<<LogIO::WARN<<"Removed all regions based by cutthreshold applied to the smoothed mask."<<LogIO::POST;
          }
          ***/
          if (debug2 ) {
              std::string tmpnewmask="tmp-AfterSmooth-"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"iter"+casacore::ValueToString(iterdone)+".im";
              PagedImage<float> savedthenewmask(planeResImage.shape(), planeResImage.coordinates(), tmpnewmask);
              savedthenewmask.copyData(thenewmask);
          }

            // ***** GROW STAGE *****
            //
            // take stats on the current mask for setting flags for grow mask : if max < 1 for any spectral plane it will grow the previous mask
            //
            //  Mod: 2017.07.26: modified get stats for prev mask, if channel contains no mask in prev mask it will set flag to skip the channel 
            //Record maskstats = calcImageStatistics(thenewmask, thenewmask, lelmask, 0, false);
            //
            SubImage<float>  subMask(mask,sl, true, aspec, true);
            if(debug2) {
              std::string tmpsubmaskName = "tmp-submask-"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"iter"+casacore::ValueToString(iterdone)+".im";
              PagedImage<float> tmpsubmask(planeResImage.shape(), planeResImage.coordinates(), tmpsubmaskName);
              tmpsubmask.copyData(subMask);
            }
            //Record  maskstats = calcImageStatistics(mask, lelmask, 0, false);
            // per-plane stats now
            Record  maskstats = calcImageStatistics(subMask, lelmask, 0, false);
            Array<double> maskmaxs;
            maskstats.get(RecordFieldId("max"),maskmaxs);
            IPosition arrshape = maskmaxs.shape();
            unsigned int naxis=arrshape.size();
            IPosition indx(naxis,0);
            //os<<LogIO::NORMAL<<"arrshape="<<arrshape<<" indx="<<indx<<LogIO::POST;
            //os<<LogIO::NORMAL<<"statshp="<<statshp<<LogIO::POST;
            // ignoring corr for now and assume first axis is channel
            Array<bool> dogrow(arrshape);
            dogrow.set(false);
            for (unsigned int i=0; i < arrshape(0); i++) {
              indx(0) = i;
              if (maskmaxs(indx) == 1.0 && !chanFlag1elem(0)) {
                dogrow(indx) = true;
              }
              //For debug
              //if (chanFlag(i)) {
              //  os<<LogIO::NORMAL<<"For dogrow: skipping channel: "<<i<<" chanFlag(i)="<<chanFlag(i)<<" dogrow("<< indx << ")=" <<dogrow(indx)<<LogIO::POST;
              //}
              // set dogrow true for all chans (contraintMask should be able to handle skipping channels )
              //  dogrow(indx) = true;
            }   

            if (iterdone && growIterations>0) { // enter to acutal grow process
              //per-plane timing
              os << LogIO::NORMAL3 << "Start grow mask: growing the previous mask " << LogIO::POST;
              timer.mark();
              //call growMask
              // corresponds to calcThresholdMask with lowNoiseThreshold...
              //TempImage<Float> constraintMaskImage(res.shape(), res.coordinates(), memoryToUse()); 
              // per-plane constraint mask image
              TempImage<float> constraintMaskImage(planeshp, planeResImage.coordinates(), budgetMB); 
              constraintMaskImage.set(0);
              // constrainMask is 1/0 mask
              //makeMaskByPerChanThreshold(res, chanFlag, constraintMaskImage, lowMaskThreshold, dummysizes);
              makeMaskByPerChanThreshold(planeResImage, chanFlag1elem, constraintMaskImage, lowMaskThreshold1elem, dummysizes);
              if(debug2 && ipol==0 && ich==0) {
                os<< LogIO::NORMAL3<<"saving constraint mask " << LogIO::POST;
                PagedImage<float> beforepruneconstIm(planeResImage.shape(), planeResImage.coordinates(),"tmpConstraint-"+casacore::ValueToString(iterdone)+".im");
                beforepruneconstIm.copyData(constraintMaskImage);
              }

              // 2017.05.05: should done after multiply by binary dilation 
              //
              // prune the constraintImage
              //if (minBeamFrac > 0.0 ) {
              //  //Double thethresh=0.1;
              // os<<LogIO::NORMAL << "Pruning the constraint mask "<<LogIO::POST;
              // //std::shared_ptr<ImageInterface<Float> > tempPrunedMask_ptr = pruneRegions2(constraintMaskImage, thethresh,  -1, pruneSize);
              //  Vector<Bool> dummy(0);
              //  std::shared_ptr<ImageInterface<Float> > tempPrunedMask_ptr = YAPruneRegions(constraintMaskImage, dummy, pruneSize);
              //  constraintMaskImage.copyData( *(tempPrunedMask_ptr.get()) );
              //}
              //if(debug2) {
              //  PagedImage<Float> afterpruneconstIm(res.shape(), res.coordinates(),"tmpAfterPruneConstraint-"+casacore::String(casacore::ValueToString(iterdone))+".im");
              //  afterpruneconstIm.copyData(constraintMaskImage);
              //}

              // for mask in binaryDilation, translate it to T/F (if T it will grow the mask region (NOTE currently binary dilation 
              // does opposite T/F interpretation NEED to CHANGE)
              //TempImage<Bool> constraintMask(res.shape(),res.coordinates(), memoryToUse());
              //constraintMask.copyData( LatticeExpr<Bool> (iif(constraintMaskImage > 0, true, false)) );
              TempImage<bool> constraintMask(planeshp, planeResImage.coordinates(), budgetMB);
              constraintMask.copyData( LatticeExpr<bool> (iif(constraintMaskImage > 0, true, false)) );
              // simple structure element for binary dilation
              IPosition axislen(2, 3, 3);
              Array<float> se(axislen);
              se.set(0);
              se(IPosition(2,1,0))=1.0;
              se(IPosition(2,0,1))=1.0;
              se(IPosition(2,1,1))=1.0;
              se(IPosition(2,2,1))=1.0;
              se(IPosition(2,1,2))=1.0;
              if(debug2 && ich==0 && ipol == 0) {
                std::string tmpbeforeBD="tmp-BeforeBD-"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"iter"+casacore::ValueToString(iterdone)+".im";
                PagedImage<float> beforeBinaryDilationIm(planeResImage.shape(), planeResImage.coordinates(),tmpbeforeBD);
                //`beforeBinaryDilationIm.copyData(constraintMaskImage);
                beforeBinaryDilationIm.copyData(subMask);
              }
              // CHECK THIS works for a single plane but 4 dim image 
				
              subprevmask.set(0);
              binaryDilation(subMask, se, growIterations, constraintMask, dogrow, subprevmask); 
              if(debug2) {
                PagedImage<float> afterBinaryDilationIm(planeResImage.shape(), planeResImage.coordinates(),"tmpAfterBinaryDilation-"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"iter"+casacore::ValueToString(iterdone)+".im");
                afterBinaryDilationIm.copyData(subprevmask);
              }
              // multiply binary dilated mask by constraintmask
              //prevmask.copyData( LatticeExpr<Float> (constraintMaskImage*prevmask));
              subprevmask.copyData( LatticeExpr<float> (constraintMaskImage*subprevmask));
              if(debug2) {
                PagedImage<float> beforepruneconstIm(planeResImage.shape(), planeResImage.coordinates(),"tmpBeforePruneGrowMask-"+casacore::ValueToString(ich)+"ipol"+casacore::ValueToString(ipol)+"iter"+casacore::ValueToString(iterdone)+".im");
                beforepruneconstIm.copyData(subprevmask);
              }
              timeGrow(0) += timer.real(); timeGrow(1) += timer.user(); timeGrow(2) += timer.system(); 
              if (perplanetiming) {
                os << LogIO::NORMAL3 << "End grow mask: time to grow the previous mask: real " 
                 << timer.real() <<"s (user "<< timer.user() << "s, system " << timer.system() << "s)" << LogIO::POST;
              }

              // **** pruning on grow mask ****
                            
              if (minBeamFrac > 0.0 && doGrowPrune) {
                //os<<LogIO::NORMAL << "Pruning the growed previous mask "<<LogIO::POST;
                os << LogIO::NORMAL3 << "Start pruning: on the grow mask "<< LogIO::POST;
                timer.mark();
                Vector<bool> dummy(0);
                Vector<unsigned int> ngrowreg1elem, ngrowpruned1elem;
                //std::shared_ptr<ImageInterface<Float> > tempPrunedMask_ptr = YAPruneRegions(prevmask, chanFlag, dummy, ngrowreg, ngrowpruned, pruneSize);
             
                std::shared_ptr<ImageInterface<float> > tempPrunedMask_ptr = YAPruneRegions(subprevmask, chanFlag1elem, dummy, ngrowreg1elem, ngrowpruned1elem, pruneSize, false);
                ngrowreg(ipol,ich) = ngrowreg1elem(0);
                ngrowpruned(ipol,ich) = ngrowpruned1elem(0);
                //prevmask.copyData( *(tempPrunedMask_ptr.get()) );
                subprevmask.copyData( *(tempPrunedMask_ptr.get()) );
                timePruneGrow(0) += timer.real(); timePruneGrow(1) += timer.user(); timePruneGrow(2) += timer.system();
                if (perplanetiming) {
                  os << LogIO::NORMAL3 << "End pruning: time to prune the grow mask: real " 
                    << timer.real() <<"s (user "<< timer.user() << "s, system "<< timer.system() << "s)" << LogIO::POST;
                }
                if(debug2) {
                  std::string tmpafterprunegrowname="tmpAfterPruneGrowMask-"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"iter"+casacore::ValueToString(iterdone)+".im";
                  PagedImage<float> afterpruneconstIm(planeResImage.shape(), planeResImage.coordinates(),tmpafterprunegrowname);
                  afterpruneconstIm.copyData(subprevmask);
               }
              }

              // ***** smoothing on grow mask *****
                         
              os << LogIO::NORMAL3 << "Start smoothing: the grow mask " << LogIO::POST;
              timer.mark();
              ///SPIIF outprevmask = convolveMask( prevmask, modbeam);
              SPIIF outprevmask = convolveMask( subprevmask, modbeam);
              //if (debug) {
              //  PagedImage<Float> postSmoothGrowedMask(res.shape(), res.coordinates(),"tmpPostSmoothGrowMask-"+casacore::String(casacore::ValueToString(iterdone))+".im");
              //  postSmoothGrowedMask.copyData(*outprevmask);
              //}
              //prevmask.copyData( LatticeExpr<Float> (iif( *(outprevmask.get()) > cutThreshold, 1.0, 0.0 )) );
              // single plane
              Record constmaskstats = calcImageStatistics(*outprevmask, lelmask, 0, false);
              Array<double> constmaskmaxs;
              constmaskstats.get(RecordFieldId("max"),constmaskmaxs);
              //Vector<Float> constCutThresholdValue(nchan);
              Vector<float> constCutThresholdValue(1);
              // stats on a single plane now, so no need of chindx
              //if (npol <=1) {
              //  chindx(0) = 0;
              //}
              //else {
              //  chindx(1) = 0;
              //}
              //constCutThresholdValue(0) = cutThreshold * constmaskmaxs(chindx);
              constCutThresholdValue(0) = cutThreshold * constmaskmaxs(IPosition(1,0));
              //prevmask.set(0);
              subprevmask.set(0);
              //makeMaskByPerChanThreshold(*outprevmask, chanFlag, prevmask, constCutThresholdValue, dummysizes); 
              makeMaskByPerChanThreshold(*outprevmask, chanFlag1elem, subprevmask, constCutThresholdValue, dummysizes); 
              //if (debug) {
              //  PagedImage<Float> smoothedGrowedMask(res.shape(), res.coordinates(),"tmpSmoothedGrowMask-"+casacore::String(casacore::ValueToString(iterdone))+".im");
              //  smoothedGrowedMask.copyData(prevmask);
              //}
              timeSmoothGrow(0) +=  timer.real(); timeSmoothGrow(1) += timer.user(); timeSmoothGrow(2) += timer.system(); 
              if (perplanetiming) {
                os << LogIO::NORMAL3 << "End smoothing: time to create the smoothed grow mask: real " 
                  << timer.real() <<"s (user "<< timer.user() << "s, system " << timer.system() << "s)" << LogIO::POST;
              }
            } //end - GROW (iterdone && dogrowiteration)
          
            // ****** save positive (emission) mask only ******
            
            // temporary save negative mask from the previous one
            //TempImage<Float> prevnegmask(res.shape(), res.coordinates(), memoryToUse());
            //prevnegmask.copyData( (LatticeExpr<Float>)( iif( (mask - posmask ) > 0.0, 1.0, 0.0 ) ) );

            //
            if (debug2 ) {
              std::string beforesumSPmaskname= "beforesumSPmask-ch"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"-iter"+casacore::ValueToString(iterdone)+".im";
              PagedImage<float> tempsubposmask(TiledShape(subposmask.shape()), subposmask.coordinates(), beforesumSPmaskname);
              tempsubposmask.copyData(subposmask);
              std::string beforesumSPrevmaskname = "beforesumSPrevmask-ch"+casacore::ValueToString(ich)+"pol"+casacore::ValueToString(ipol)+"-iter"+casacore::ValueToString(iterdone)+".im";
              PagedImage<float> tempsubprevmask(TiledShape(subposmask.shape()), subposmask.coordinates(), beforesumSPrevmaskname);
              tempsubprevmask.copyData(subprevmask);
            } 



            if (planeResImage.hasPixelMask()) {
              //LatticeExpr<Bool>  pixmask(res.pixelMask()); 
              LatticeExpr<bool>  pixmask(planeResImage.pixelMask()); 
              // add all positive masks (previous one, grow mask, current thresh mask)
              // mask = untouched prev mask, prevmask=modified prev mask by the grow func, thenewmask=mask by thresh on current residual 
              //posmask.copyData( (LatticeExpr<Float>)( iif((posmask + prevmask + thenewmask ) > 0.0 && pixmask, 1.0, 0.0  ) ) );
              subposmask.copyData( (LatticeExpr<float>)( iif((subposmask + subprevmask + thenewmask ) > 0.0 && pixmask, 1.0, 0.0  ) ) );
              os <<LogIO::DEBUG1 <<"Add positive previous mask, pbmask and the new mask for this plane"<<LogIO::POST;
            }
            else {
              //posmask.copyData( (LatticeExpr<Float>)( iif((posmask + prevmask + thenewmask ) > 0.0, 1.0, 0.0  ) ) );
              subposmask.copyData( (LatticeExpr<float>)( iif((subposmask + subprevmask + thenewmask ) > 0.0, 1.0, 0.0  ) ) );
              os <<LogIO::DEBUG1 <<"Add positive previous mask and the new mask.."<<LogIO::POST;
            }

            // **** NEGATIVE MASK creation *****
            
            //TempImage<Float> thenegmask(res.shape(),res.coordinates(), memoryToUse());
            TempImage<float> subnegmask(planeshp, planeResImage.coordinates(), budgetMB);
            subnegmask.set(0);
            //Vector<Float> negmaskpixs;
            Vector<float> negmaskpixs1elem;
            if (negativeThresholdFactor > 0) { 
              os << LogIO::NORMAL3 << "Start thresholding: create a negative mask" << LogIO::POST;
              timer.mark();
              //os<<LogIO::NORMAL<<"Creating a mask for negative features. "<<LogIO::POST;
              //TempImage<Float> negativeMaskImage(res.shape(), res.coordinates(), memoryToUse()); 
              TempImage<float> negativeSubMaskImage(planeshp, planeResImage.coordinates(), budgetMB); 
              negativeSubMaskImage.set(0);
              //makeMaskByPerChanThreshold(res, chanFlag, negativeMaskImage , negativeMaskThreshold, dummysizes);
              makeMaskByPerChanThreshold(planeResImage, chanFlag1elem, negativeSubMaskImage, negativeMaskThreshold1elem, dummysizes);
              // SPIIF negmask = convolveMask( negativeMaskImage, modbeam);
              SPIIF negmask = convolveMask( negativeSubMaskImage, modbeam);
              // determine the cutthreshold value for negative mask
              Record negmaskstats = calcImageStatistics(*negmask, lelmask, 0, false);
              Array<double> negmaskmaxs;
              negmaskstats.get(RecordFieldId("max"),negmaskmaxs);
              //Vector<Float> negCutThresholdValue(nchan);
              Vector<float> negCutThresholdValue(1);
              // 1 dim stats now, so no need of chindx
              //if (npol <= 1) {
              //  chindx(0) = 0;
              //}
              //else {
              //  chindx(1) = 0;
              //}
              negCutThresholdValue(0) = cutThreshold * negmaskmaxs(IPosition(1,0));
              //makeMaskByPerChanThreshold(*negmask, chanFlag, thenegmask, negCutThresholdValue, negmaskpixs); 
              makeMaskByPerChanThreshold(*negmask, chanFlag1elem, subnegmask, negCutThresholdValue, negmaskpixs1elem); 
              negmaskpixs(ipol,ich) = negmaskpixs1elem(0);
              if (isEmptyMask(subnegmask) ){
                os<<"No negative region was found by auotmask."<<LogIO::POST;
              }
              //if (debug) {
              //  PagedImage<Float> temppresmoothnegmask(TiledShape(negativeMaskImage.shape()), negativeMaskImage.coordinates(),"tmpPreSmoNegMask.im");
              // temppresmoothnegmask.copyData(negativeMaskImage); 
              //PagedImage<Float> tempnegmask(TiledShape(thenegmask.shape()), thenegmask.coordinates(),"tmpNegMask.im");
              // tempnegmask.copyData(thenegmask);
              // PagedImage<Float> tempsmonegmask(TiledShape(thenegmask.shape()), thenegmask.coordinates(),"tmpSmoNegMask.im");
              // tempsmonegmask.copyData(*negmask);
              //}
              timeNegThresh(0) += timer.real(); timeNegThresh(1) += timer.user(); timeNegThresh(2) += timer.system(); 
              if (perplanetiming) {
                os << LogIO::NORMAL3 << "End thresholding: time to create the negative mask: real " 
                 << timer.real() <<"s (user " << timer.user() << "s, system " << timer.system() << "s)" << LogIO::POST;
              }
            }
             
            // store per plane masks to full cube mask images
            // subMask to mask, posmask, thenegmask
            Array<float> maskdata, posmaskdata, negmaskdata;
            // all images are single planes
            IPosition stride(4,1,1,1,1);
            IPosition plstart(4,0,0,0,0); 
            Slicer plsl(plstart, length); 
            subMask.doGetSlice(maskdata, plsl); 
            subposmask.doGetSlice(posmaskdata, plsl); 
            subnegmask.getSlice(negmaskdata, plsl); 
            // put to full mask images 
            mask.putSlice(maskdata,start,stride);
            posmask.putSlice(posmaskdata,start,stride);
            thenegmask.putSlice(negmaskdata,start,stride);
            if (debug2) {
              PagedImage<float> tempfinalmask(TiledShape(mask.shape()), mask.coordinates(), "tmpfinalmask"+casacore::ValueToString(iterdone)+".im");
              tempfinalmask.copyData(mask);
            }
        } // if not chanFlag=True
      } // ipol iter
    } // the main per plane for-loop end  for-ich

    //print tot. timing for each step
    if (npol*nchan > 1) {
      os << LogIO::NORMAL << "*** Timing summary for whole planes ***" << LogIO::POST;
      os << LogIO::NORMAL << "Total time to create the initial threshold mask:  real "<< timeInitThresh(0) 
         << "s ( user " << timeInitThresh(1) <<"s, system "<< timeInitThresh(2) << "s)" << LogIO::POST;
      os << LogIO::NORMAL << "Total time to prune the initial threshold mask: real " 
	 << timePrune(0)<< "s (user " << timePrune(1) <<"s, system "<< timePrune(2) << "s)" << LogIO::POST;
      os << LogIO::NORMAL << "Total time to create the smoothed initial threshold mask: real "<< timeSmooth(0)
         <<"s (user " << timeSmooth(1)<<"s, system "<< timeSmooth(2) << "s)" <<  LogIO::POST;
      os << LogIO::NORMAL << "Total time to grow the previous mask: real " 
	 << timeGrow(0) <<"s (user "<< timeGrow(1) << "s, system " << timeGrow(2) << "s)" << LogIO::POST;
      os << LogIO::NORMAL << "Total time to prune the grow mask: real " 
	 << timePruneGrow(0) <<"s (user "<< timePruneGrow(1) << "s, system "<< timePruneGrow(2) << "s)" << LogIO::POST;
      os << LogIO::NORMAL << "Total time to create the smoothed grow mask: real " 
	 << timeSmoothGrow(0) <<"s (user "<< timeSmoothGrow(1) << "s, system " << timeSmoothGrow(2) << "s)" << LogIO::POST;
    }
    
    if (!iterdone) noMaskCheck(posmask, ThresholdType);
    // "Allpruned check here"
    int nAllPruned=ntrue(allPruned);
    // pruning is done only on positive mask
    if(!iterdone && isEmptyMask(posmask) && nAllPruned) {
      os<<LogIO::WARN<<nAllPruned<<" of "<<nchan<<" channels had all regions removed by pruning."
        <<" Try decreasing minbeamfrac to remove fewer regions"<<LogIO::POST;
    }

    //for debug
    /***
    PagedImage<Float> tempthemask(TiledShape(tempIm_ptr.get()->shape()), tempIm_ptr.get()->coordinates(),"tempthemask.Im");
    tempthemask.copyData(themask);
    ***/

    // In the initial iteration, if no mask is created (all spectral planes) by automask it will fall back to full clean mask
    /***
    if (!iterdone) {
      Array<Float> maskdata; 
      IPosition maskshape = thenewmask.shape();
      Int naxis = maskshape.size();
      IPosition blc(naxis,0);
      IPosition trc=maskshape-1;
      Slicer sl(blc,trc,Slicer::endIsLast);
      thenewmask.doGetSlice(maskdata,sl);
      if (sum(maskdata)==0.0) {
         mask.set(1);
         //os<<LogIO::WARN<<"No mask was created by automask, set a clean mask to the entire image."<<LogIO::POST;
         os<<LogIO::WARN<<"No mask was created by automask."<<LogIO::POST;
      }
    }
    ***/
    if (debug) {
        //saved prev unmodified mask
        PagedImage<float> tmpUntouchedPrevMask(res.shape(), res.coordinates(),"tmpUnmodPrevMask"+casacore::ValueToString(iterdone)+".im");
        tmpUntouchedPrevMask.copyData(mask);

    }
    // make a copy of unmodified previous mask 
    TempImage<float> unmodifiedprevmask(res.shape(),res.coordinates(), budgetMB);
    unmodifiedprevmask.copyData(mask);
     
    if (res.hasPixelMask()) {
      LatticeExpr<bool>  pixmask(res.pixelMask()); 
      //mask.copyData( (LatticeExpr<Float>)( iif((mask + thenewmask) > 0.0 && pixmask, 1.0, 0.0  ) ) );
      // add all masks (previous one, grow mask, current thresh mask)
      // mask = untouched prev mask, prevmask=modified prev mask by the grow func, thenewmask=mask by thresh on current residual 
      //mask.copyData( (LatticeExpr<Float>)( iif((mask+prevmask + thenewmask + thenegmask) > 0.0 && pixmask, 1.0, 0.0  ) ) );
      if(debug) {
         PagedImage<float> savedUnmod(res.shape(), res.coordinates(), "savedUmmod"+casacore::ValueToString(iterdone)+".im");
         savedUnmod.copyData(mask);
         PagedImage<float> savedPosmask(res.shape(), res.coordinates(), "savedPosmask"+casacore::ValueToString(iterdone)+".im");
         savedPosmask.copyData(posmask);
         PagedImage<float> savedNegmask(res.shape(), res.coordinates(), "savedNegmask"+casacore::ValueToString(iterdone)+".im");
         savedPosmask.copyData(thenegmask);
      }   
      mask.copyData( (LatticeExpr<float>)( iif((mask + posmask + thenegmask ) > 0.0 && pixmask, 1.0, 0.0  ) ) );

      mask.clearCache();
      mask.unlock();
      mask.tempClose();
      os <<LogIO::DEBUG1 <<"Add previous mask, pbmask and the new mask.."<<LogIO::POST;
    }
    else {
      //os <<"Lattice themask is created..."<<LogIO::POST;
      //LatticeExpr<Float> themask( iif( tempconvim > rmsthresh/afactor, 1.0, 0.0 ));

      //mask.copyData( (LatticeExpr<Float>)( iif((mask + prevmask + thenewmask + thenegmask ) > 0.0, 1.0, 0.0  ) ) );
      mask.copyData( (LatticeExpr<float>)( iif((mask + posmask + thenegmask ) > 0.0, 1.0, 0.0  ) ) );

      os <<LogIO::DEBUG1 <<"Add previous mask and the new mask.."<<LogIO::POST;
    }
    // test the curent final mask with the previous mask 
    Vector<bool> zeroChanMask;
    skipChannels(fracChange,unmodifiedprevmask, mask, ThresholdType, isthresholdreached, chanFlag, zeroChanMask);

    if (verbose) 
      printAutomaskSummary(resRmss, maxs, mins, mdns,  maskThreshold, ThresholdType, chanFlag, zeroChanMask, nreg, npruned, ngrowreg, ngrowpruned, negmaskpixs, summaryRec);
  }//end of autoMaskByMultiThreshold

  bool SDMaskHandler::isEmptyMask(ImageInterface<float>& mask) 
  {
      Array<float> maskdata;
      IPosition maskshape = mask.shape();
      int naxis = maskshape.size();
      IPosition blc(naxis,0);
      IPosition trc=maskshape-1;
      Slicer sl(blc,trc,Slicer::endIsLast);
      mask.doGetSlice(maskdata,sl);
      return (sum(maskdata)==0.0);
      
  }
 
  //void SDMaskHandler::noMaskCheck(ImageInterface<Float>& mask, Vector<String>& thresholdType)
  void SDMaskHandler::noMaskCheck(ImageInterface<float>& mask, Matrix<std::string>& thresholdType)
  {
      // checkType and thresholdType will determine the exact messages to print out in the log
      LogIO os( LogOrigin("SDMaskHandler","autoMaskByMultiThreshold",WHERE) );
      // for waring messsages
      /***
      Array<Float> maskdata;
      IPosition maskshape = mask.shape();
      Int naxis = maskshape.size();
      IPosition blc(naxis,0);
      IPosition trc=maskshape-1;
      Slicer sl(blc,trc,Slicer::endIsLast);
      mask.doGetSlice(maskdata,sl);
      ***/
      //if (sum(maskdata)==0.0) {
      if (isEmptyMask(mask)) {
         os << LogIO::WARN <<"No regions found by automasking" <<LogIO::POST;
         // checktype
         //Int nThresholdType = thresholdType.nelements();
         int nrow = thresholdType.nrow();
         int ncol = thresholdType.ncolumn();
         //Int nThresholdType = thresholdType.nelements();
         int nThresholdType = nrow*ncol; 
         int nsidelobethresh=0;
         int nnoisethresh=0;
         if (nThresholdType>1 ) {
            //for (uInt j=0; j<(uInt) nThresholdType; j++) {
            for (unsigned int j=0; j<(unsigned int) ncol; j++) {
             for (unsigned int i=0; i<(unsigned int) nrow; i++) {
                if (thresholdType(i,j)=="sidelobe") {
                   nsidelobethresh++;
                }
                if (thresholdType(i,j)=="noise") {
                   nnoisethresh++;
                }
              }
            }
            if (nsidelobethresh) {
                os << LogIO::WARN <<nsidelobethresh<<" of "<<nThresholdType
                   <<" channels used the sidelobe threshold to mask, but no emission was found."
                   <<" Try decreasing your sidelobethreshold parameter if you want to capture emission in these channels."<< LogIO::POST;
            }
            if (nnoisethresh) {
               os << LogIO::WARN <<nnoisethresh<<" of "<<nThresholdType<<" channels used the noise threshold to mask, but no emission was found."
                  << " Try decreasing your noisethreshold parameter if you want to capture emission in these channels."<< LogIO::POST;
            }
         }
         else {

            os << LogIO::WARN << "Used "<<thresholdType(0,0)<<" threshold to mask, but no emission was found."
               << "Try decreasing your "<<thresholdType(0,0)<<"threshold parameter if you want to capture emission in these channels."<< LogIO::POST;
         }
      }
  }

  void SDMaskHandler::skipChannels(const float& fracChange, 
                                  ImageInterface<float>& prevmask, 
                                  ImageInterface<float>& curmask, 
                                  //const Vector<String>& thresholdtype,
                                  const Matrix<std::string>& thresholdtype,
                                  const bool isthresholdreached,
                                  Vector<bool>& chanFlag,
                                  Vector<bool>& zeroChanMask)
  {
    LogIO os( LogOrigin("SDMaskHandler","skipChannels",WHERE) );
    // debug
    os<<LogIO::DEBUG1<<"Inside skipChannels...."<<LogIO::POST;
    IPosition shp = curmask.shape();
    int naxis = shp.size();
    CoordinateSystem csys = curmask.coordinates();
    int specaxis = CoordinateUtil::findSpectralAxis(csys); 
    int nchan = shp(specaxis);
    // Assumption here is skipChannels applied to stokes I only to keep track which channels 
    // to skip for new automasking
    IPosition blc(naxis,0);
    IPosition trc=shp-1;
    zeroChanMask.resize(nchan);
    os<<LogIO::DEBUG1<<"Inside skipChannels....after zeroChanMask init"<<LogIO::POST;
    for (int ichan=0; ichan<nchan; ichan++) {
      blc(specaxis)=ichan;
      trc(specaxis)=ichan;
      Slicer sl(blc,trc,Slicer::endIsLast);
      Array<float> curmaskdata;
      curmask.doGetSlice(curmaskdata,sl);
      float curmaskpix = sum(curmaskdata);
      // sepearately store zero channel mask info maybe combined in future to streamline
      if (curmaskpix==0) {
         zeroChanMask(ichan) = true; 
      }
      else {
         zeroChanMask(ichan) = false;
      }

      //if (thresholdtype(ichan).contains("noise") && isthresholdreached && !chanFlag(ichan)) {
      if (casacore::StringContains(thresholdtype(0, ichan), "noise") && !chanFlag(ichan)) {
        Array<float> prevmaskdata;
        prevmask.doGetSlice(prevmaskdata,sl);
        float prevmaskpix = sum(prevmaskdata);
	//cerr<<"prevmaskpix="<<prevmaskpix<<" curemaskpix="<<curmaskpix<<endl;
	//cerr<<"fracChnage="<<fracChange<<endl;
	float diffpix = abs(curmaskpix-prevmaskpix);
        // stopmask is true if one of the followings is satified
        // 1) if current mask is zero (curmaskpix==0.0)
        // 2) if cyclethreshold==threshold (i.e. isthresholdreached=True) and diffpix is zero or 
        //    less than user-specified fractinal change
	//if ( curmaskpix==0.0 || (diffpix == 0.0 && prevmaskpix!=0.0) || diffpix < fracChange*prevmaskpix) {
	//if ( curmaskpix==0.0 || (isthresholdreached && ((diffpix == 0.0 && prevmaskpix!=0.0) || diffpix < fracChange*prevmaskpix)) ) {
	if ( curmaskpix==0.0 || 
             (fracChange >=0.0 && isthresholdreached && ( diffpix == 0.0 || diffpix < fracChange*prevmaskpix) ) ) {
	  chanFlag(ichan) = true;
	  os<<LogIO::NORMAL<<"Stopping masking for chan="<<ichan<<LogIO::POST;
	}       
      }
    } // for loop end
  }

  std::shared_ptr<ImageInterface<float> >  SDMaskHandler::makeMaskFromBinnedImage(const ImageInterface<float>& image, 
                                                                             const int nx, 
                                                                             const int ny,  
                                                                             const float& fracofpeak,
                                                                             const float& sigma, 
                                                                             const int nmask,
                                                                             const bool autoadjust,
                                                                             double thresh)
  {
    bool debug(false);
    bool firstrun(false);
    LogIO os( LogOrigin("SDMaskHandler","makeMaskfromBinnedImage",WHERE) );
    RebinImage<float> tempRebinnedIm( image, IPosition(4,nx, ny,1,1) );
    // for debug
    if (debug) {
      PagedImage<float> copyRebinnedIm(TiledShape(tempRebinnedIm.shape()), tempRebinnedIm.coordinates(), "binned.Im");
      copyRebinnedIm.copyData(tempRebinnedIm);
    }

    // modified threshold
    // original algortihm
    //thresh = 3.0*thresh / sqrt(npix);
    // modified by bin size only
    //thresh = thresh / sqrt(nx);

    //stats on the binned image (the info not used for mask criteria yet)
    Array<double> rmses, maxes, mins;
    // vars to store min,max values of extrema and rms in all planes
    double minRmsVal, maxRmsVal, minMaxVal, maxMaxVal, minMinVal, maxMinVal;
    IPosition minRmsPos, maxRmsPos, minMaxPos, maxMaxPos, minMinPos, maxMinPos;
    TempImage<float>* tempImForStat = new TempImage<float>(tempRebinnedIm.shape(), tempRebinnedIm.coordinates(), memoryToUse() );
    tempImForStat->copyData(tempRebinnedIm);
    std::shared_ptr<casacore::ImageInterface<float> > temprebin_ptr(tempImForStat);
    //os<<" temprebin_ptr.get()->hasPixelMask()="<<temprebin_ptr.get()->hasPixelMask()<<LogIO::POST;
    ImageStatsCalculator<float> imcalc( temprebin_ptr, 0, "", false);
    Vector<int> stataxes(2);
    stataxes[0] = 0;
    stataxes[1] = 1;
    imcalc.setAxes(stataxes);
    Record imstats = imcalc.statistics();
    imstats.get(RecordFieldId("rms"),rmses);
    imstats.get(RecordFieldId("max"),maxes);
    imstats.get(RecordFieldId("min"),mins);
    minMax(minRmsVal,maxRmsVal,minRmsPos, maxRmsPos,rmses);
    minMax(minMaxVal,maxMaxVal,minMaxPos, maxMaxPos,maxes);
    minMax(minMinVal,maxMinVal,minMinPos, maxMinPos,mins);
    

    //os << LogIO::NORMAL <<"Statistics on binned image: max="<<maxMaxVal<<" rms="<<maxRmsVal<<LogIO::POST;
    os << LogIO::NORMAL <<"Statistics on binned image: Peak (max)="<<maxMaxVal<<"@"<<maxMaxPos
                        <<"rms (max) ="<<maxRmsVal<<"@"<<maxRmsPos<<LogIO::POST;
    //os << LogIO::NORMAL <<"Statistics on binned image: min of Max="<<minMaxVal<<"@"<<minMaxPos<<LogIO::POST;
    //os << LogIO::NORMAL <<"Statistics on binned image: min of rms="<<minRmsVal<<"@"<<minRmsPos<<LogIO::POST;

    TempImage<float>* tempMask = new TempImage<float> (tempRebinnedIm.shape(), tempRebinnedIm.coordinates(), memoryToUse() );


    //Double dr =  maxMaxVal/rmses(maxMaxPos);
    
    // save only the first time
    if (itsMax==DBL_MAX) { 
        itsMax = maxMaxVal;
        firstrun = true;
    }
    else {
        firstrun = false;
    }

    float adjFact = 0.0;

    //Float fracDiffMax = (itsMax - maxMaxVal)/itsMax;
    float fracDiffRms = (itsRms - maxRmsVal)/itsRms;
    //os<<"fractional changes in max:"<<fracDiffMax<<" in rms:"<<fracDiffRms<<LogIO::POST;
    os<<LogIO::DEBUG1<<"fractional changes in rms from previous one:"<<fracDiffRms<<LogIO::POST;
    if (autoadjust) {
      //os <<"autoAdjust is on "<<LogIO::POST;
      // automatically adjust threshold for the initial round and when fractional rms change is
      // is less than 10%
      if (fracDiffRms < 0.1 ) {
        adjFact = (float) int(log(1.0/abs(fracDiffRms))-1.0);
      }
     // else if (dr < 10.0) {
     //   os<<LogIO::DEBUG1<<"dynamic range:max/rms = "<<dr<<LogIO::POST;
     //   adjFact = sigma!=0 && sigma <= 3.0? 2: 0;
     // }
      else if (firstrun) {
        adjFact = 3;
      }
    }
    if (fracofpeak) {
      thresh = fracofpeak * maxMaxVal;
      double prevthresh = thresh;
      if (adjFact >0.0 ) {
        thresh = max((adjFact + 3) * maxRmsVal,thresh);
        if (firstrun) {
          // adjustment at 1st iteration cycle, if threshold is too big, make cutoff at 50% peak 
          if (thresh < itsMax) {
            if (prevthresh != thresh) {
              os << LogIO::NORMAL <<"first iteration automatically adjusted thresh="<<thresh<<"( "<<" * (adj fact.="<<adjFact+3<<") * rms )"<<LogIO::POST;
            }
          }
          else {
            thresh=prevthresh;
          }
        } 
        else {
          if (prevthresh != thresh) {
            os << LogIO::NORMAL <<"thresh="<<thresh<<" ( adj fact.="<<adjFact+3<<") * rms )"<<LogIO::POST;
          }
        }
      }
      // if sidelobe level is set and if it is larger than the current thresh use that value
      //thresh = max( itsSidelobeLevel*itsMax, thresh );
      if (adjFact != 0.0) {
      }
      else {
        os << LogIO::NORMAL <<"thresh="<<thresh<<" ( "<<fracofpeak<<"* max peak )"<<LogIO::POST;
      }
    } 
    else if (sigma) {
      thresh = (sigma + adjFact)* maxRmsVal;
      // if sidelobe level is set and if it is larger than the current thresh use that value
      //thresh = max( itsSidelobeLevel*itsMax, thresh);
      if (firstrun && adjFact != 0.0) {
        if (thresh < itsMax) { 
          os << LogIO::NORMAL <<"first iteration automatically adjusted thresh="<<thresh
             <<" ( "<<sigma<<"+adjustment factor:"<<adjFact<<")* rms )"<<LogIO::POST;
        }
        else {
          thresh = 0.5*itsMax;
          os << LogIO::NORMAL <<"first iteration automatically adjusted thresh="<<thresh
             <<" (0.5*peak )"<<LogIO::POST;
        }
      } 
      if (adjFact != 0.0) {
        os << LogIO::NORMAL <<"thresh="<<thresh<<" ( "<<sigma<<"+adjustment factor:"<<adjFact<<")* rms )"<<LogIO::POST;
      }
      else {
        os << LogIO::NORMAL <<"thresh="<<thresh<<" ( "<<sigma<<"* rms )"<<LogIO::POST;
      }
    }


    itsRms = maxRmsVal;

    if (thresh > maxMaxVal) {
      os << LogIO::WARN <<" The threshold value,"<<thresh<<" for making a mask is greater than max value in the image. No new mask will be added by automask."<< LogIO::POST;
      tempMask->set(0.0);
    }
    else {
    
      // apply threshold to rebinned image to generate a temp image mask
      // first run pruning by limiting n masks (npix=1 as it is already binned)
      std::shared_ptr<ImageInterface<float> > dummyim = pruneRegions(tempRebinnedIm, thresh, nmask, 1);

      os << LogIO::DEBUG1<<" threshold applied ="<<thresh<<LogIO::POST;
      //cerr<<"dummyim shape="<<dummyim.get()->shape()<<endl;
      //cerr<<"temprebinned shape="<<tempRebinnedIm.shape()<<endl;
      //
      //LatticeExpr<Float> tempthresh( iif( abs(tempRebinnedIm) > thresh, 1.0, 0.0) );
      LatticeExpr<float> tempthresh( iif( abs( *(dummyim.get()) ) > thresh, 1.0, 0.0) );
      //os << LogIO::DEBUG1<<" copying the threshold image....."<<LogIO::POST;
      tempMask->copyData(tempthresh);
    }
    return std::shared_ptr<ImageInterface<float> >(tempMask);
  }

  std::shared_ptr<ImageInterface<float> > SDMaskHandler::convolveMask(const ImageInterface<float>& inmask, const GaussianBeam& beam)
  {
    LogIO os( LogOrigin("SDMaskHandler","convolveMask",WHERE) );
    TempImage<float>* tempIm = new TempImage<float>(inmask.shape(), inmask.coordinates(), memoryToUse() );
    tempIm->copyData(inmask);
    std::shared_ptr<casacore::ImageInterface<float> > tempIm2_ptr(tempIm);
    //DEBUG will be removed 

    Vector<Quantity> convbeam(3);
    convbeam[0] = beam.getMajor();
    convbeam[1] = beam.getMinor();
    convbeam[2] = beam.getPA();
    os << LogIO::DEBUG1<<"convolve with a gaussian: bmaj="<<convbeam[0]<<"bmin="<<convbeam[1]<<" pa="<<convbeam[2]<<LogIO::POST;
    Record dammyRec=Record();
    //String convimname("temp_convim");
    Image2DConvolver<float> convolver(tempIm2_ptr, &dammyRec, std::string(""), std::string(""), true);
    convolver.setKernel("GAUSSIAN", convbeam[0], convbeam[1], convbeam[2]);
    convolver.setAxes(std::make_pair(0,1));
    convolver.setScale(double(-1.0));
    convolver.setSuppressWarnings(true);
    auto outmask = convolver.convolve();
    return outmask;
  } 

  std::shared_ptr<ImageInterface<float> > SDMaskHandler::convolveMask(const ImageInterface<float>& inmask, int nxpix, int nypix)
  {
    LogIO os( LogOrigin("SDMaskHandler","convolveMask",WHERE) );
    TempImage<float>* tempIm = new TempImage<float>(inmask.shape(), inmask.coordinates(), memoryToUse() );
    tempIm->copyData(inmask);
    std::shared_ptr<casacore::ImageInterface<float> > tempIm2_ptr(tempIm);
    //DEBUG will be removed 
    os << LogIO::DEBUG1<<"convolve with "<<nxpix<<" pix x "<<nypix<<" pix gaussian"<<LogIO::POST;

    Vector<Quantity> convbeam(3);
    convbeam[0] = Quantity(nxpix, "pix");
    convbeam[1] = Quantity(nypix, "pix");
    convbeam[2] = Quantity(0.0, "deg");
    Record dammyRec=Record();
    //String convimname("temp_convim");
    Image2DConvolver<float> convolver(tempIm2_ptr, &dammyRec, std::string(""), std::string(""), true);
    convolver.setKernel("GAUSSIAN", convbeam[0], convbeam[1], convbeam[2]);
    convolver.setAxes(std::make_pair(0,1));
    convolver.setScale(double(-1.0));
    convolver.setSuppressWarnings(true);
    auto outmask = convolver.convolve();
    return outmask;
  } 

  std::shared_ptr<casacore::ImageInterface<float> >  SDMaskHandler::pruneRegions(const ImageInterface<float>& image, double& thresh, int nmask, int npix)
  {
    LogIO os( LogOrigin("SDMaskHandler", "pruneRegions",WHERE) );
    bool debug(false);

    IPosition fullimShape=image.shape();
    TempImage<float>* fullIm = new TempImage<float>(TiledShape(fullimShape, image.niceCursorShape()), image.coordinates(), memoryToUse());

    if (nmask==0 && npix==0 ) {
      //No-op
      os<<LogIO::DEBUG1<<"Skip pruning of mask regions"<<LogIO::POST;
      fullIm->copyData(image);
      return std::shared_ptr<ImageInterface<float> >(fullIm);
    }  
    os <<LogIO::DEBUG1<< "pruneRegions with nmask="<<nmask<<", size="<<npix<<" is applied"<<LogIO::POST;
    
    IPosition shp = image.shape();
    //cerr<<"shp = "<<shp<<endl;
    IPosition blc(4,0);
    IPosition trc = shp-1; 
    Slicer sl(blc,trc,Slicer::endIsLast);
    AxesSpecifier aspec(false);
    // decomposer can only work for 2 and 3-dim images so need
    // some checks the case for stokes axis > 1
    // following works if stokes axis dim = 1
    SubImage<float>* subIm = new SubImage<float>(image, sl, aspec, true); 
    RegionManager regMan;
    CoordinateSystem cSys=subIm->coordinates(); 
    regMan.setcoordsys(cSys);
    //String strReg = "box[["+casacore::String(casacore::ValueToString(blc[0]))+"pix,"+casacore::String(casacore::ValueToString(blc[1]))+"pix], ["+casacore::String(casacore::ValueToString(shp[0]))+"pix,"+casacore::String(casacore::ValueToString(shp[1]))+"pix]]";
    //cerr<<"strReg="<<strReg<<endl;
    //RegionTextList CRTFList(cSys, strReg, shp);
    //Record regRec = CRTFList.regionAsRecord();
    //std::shared_ptr<casacore::SubImage<Float> > subIm = SubImageFactory<Float>::createSubImageRW(image, regRec, "", &os, aspec, False, False);

    //cerr <<" subIm.shape="<<subIm->shape()<<endl;
    IPosition subimShape=subIm->shape();
    unsigned int ndim = subimShape.nelements();
    //std::shared_ptr<casacore::ImageInterface<float> > tempIm_ptr(subIm);
    TempImage<float>* tempIm = new TempImage<float> (TiledShape(subIm->shape(), subIm->niceCursorShape()), subIm->coordinates(), memoryToUse() );
    // to search for both positive and negative components
    tempIm->copyData(LatticeExpr<float> (abs(*subIm)));
    os << LogIO::NORMAL2 <<"Finding regions by ImageDecomposer..."<<LogIO::POST;
    //use ImageDecomposer
    Matrix<Quantity> blctrcs;
    ImageDecomposer<float> id(*tempIm);
    id.setDeblend(true);
    os << LogIO::DEBUG1<< "Deblend threshold="<<thresh<<LogIO::POST;
    id.setDeblendOptions(thresh, 3, 1, 2); //nContour=3
    //id.setDeblendOptions(thresh, 3, 1, 1); //nContour=3, naxis=1
    id.setFit(false);
    os << LogIO::DEBUG1<<"Now calling decomposeImage()..."<<LogIO::POST;
    id.decomposeImage();
    if (debug) 
      id.printComponents();
    unsigned int nRegion = id.numRegions();
    os << "Found " << nRegion <<" regions"<<LogIO::POST;
    Block<IPosition> blcs(nRegion);
    Block<IPosition> trcs(nRegion);
    id.boundRegions(blcs, trcs);
    //os << "Get comp list.."<<LogIO::POST;
    Matrix<float> clmat=id.componentList();
    //os << "Get peaks.."<<LogIO::POST;
    Vector<float> peaks = clmat.column(0);
    //cerr<<"peaks="<<peaks<<endl;
    os << LogIO::DEBUG1<< "Sorting by peak fluxes..."<<LogIO::POST;
    // sort 
    Vector<unsigned int> sortedindx;
    Sort sorter;
    //cerr<<"Setup sortKey..."<<endl;
    sorter.sortKey(peaks.data(),TpFloat,0, Sort::Descending);
    //cerr<<"do sort..."<<endl;
    sorter.sort(sortedindx, peaks.nelements());
    //os << "Sorting py peak flux DONE..."<<LogIO::POST;
    os<< LogIO::DEBUG1<<"sortedindx="<<sortedindx<<LogIO::POST;    
    // FOR DEBUGGING
    for (unsigned int j = 0; j < blcs.nelements(); j++) {
      os<<" j="<<j<<" blcs="<<blcs[j]<<" trcs="<<trcs[j]<<LogIO::POST;
    }
    Vector<int> absRel(ndim, RegionType::Abs);
    Block<const WCRegion *> wbox;
    unsigned int iSubComp=0;
    unsigned int removeByNMask=0;
    unsigned int removeBySize=0;
    for (unsigned int icomp=0; icomp < sortedindx.nelements(); icomp++) {
      bool removeit(false);
      Vector<Quantum<double> > qblc(ndim);
      Vector<Quantum<double> > qtrc(ndim);      
      Vector<double> wblc(ndim);
      Vector<double> wtrc(ndim);
      Vector<double> pblc(ndim);
      Vector<double> ptrc(ndim);
      // pixel blcs and trcs
      for (unsigned int i=0; i < ndim; i++) {
        pblc[i] = (double) blcs[sortedindx[icomp]][i]; 
        ptrc[i] = (double) trcs[sortedindx[icomp]][i];
      }
      // get blcs and trcs in world coord.
      cSys.toWorld(wblc,pblc);
      cSys.toWorld(wtrc,ptrc);
      for (unsigned int i=0; i < ndim; i++) {
        qblc[i] = Quantum<double>(wblc[i], cSys.worldAxisUnits()(cSys.pixelAxisToWorldAxis(i)));
        qtrc[i] = Quantum<double>(wtrc[i], cSys.worldAxisUnits()(cSys.pixelAxisToWorldAxis(i)));
      }

      if (npix > 0) {
        //npix = area 
        //os<<"pruning regions by size < "<<npix<<LogIO::POST;
        int xboxdim = ptrc[0] - pblc[0];
        int yboxdim = ptrc[1] - pblc[1];
        //if (( xboxdim < npix || yboxdim < npix ) && xboxdim*yboxdim < npix*npix ) {
        if ( xboxdim*yboxdim < npix ) {
          removeit = true;
          removeBySize++;
        }
      }
      if (nmask > 0 && icomp >= (unsigned int)nmask ) {
        removeit=true; 
        removeByNMask++;
      }
      
      if (removeit) {
        wbox.resize(iSubComp+1);
        wbox[iSubComp]= new WCBox (qblc, qtrc, cSys, absRel);
        iSubComp++;
        os << LogIO::DEBUG1<<"*** Removed region: "<<icomp<<" pblc="<<pblc<<" ptrc="<<ptrc<<LogIO::POST;
      }
      else {
        os << LogIO::DEBUG1<<"Saved region: "<<icomp<<" pblc="<<pblc<<" ptrc="<<ptrc<<LogIO::POST;
      }
    } // for icomp  

    //cerr<<"iSubComp="<<iSubComp<<endl;
    //cerr<<"wbox.nelements="<<wbox.nelements()<<endl;
    if (iSubComp>0) {
      ImageRegion* boxImageRegion=regMan.doUnion(wbox);
      //cerr<<"regionToMask ..."<<endl;
      tempIm->copyData(*subIm);
      regionToMask(*tempIm,*boxImageRegion, float(0.0)); 
      //cerr<<"Done regionToMask..."<<endl;
      os <<"pruneRegions removed "<<iSubComp<<" regions from the mask image"<<LogIO::POST;
      os <<"  (reasons: "<< removeBySize<<" by size "<<", "<<removeByNMask<<" by nmask)" <<LogIO::POST;
      for (unsigned int k=0; k < wbox.nelements(); k++) {
        delete wbox[k];
      }
    }
    else {
      os <<"No regions are removed by pruning" << LogIO::POST;
    }
    // Debug
    if (debug) {
      PagedImage<float> debugPrunedIm(tempIm->shape(),tempIm->coordinates(),"prunedSub.Im");
      debugPrunedIm.copyData(*tempIm);
    }
    //
    // Inserting pruned result image to the input image
    Array<float> subimData;
    //IPosition fullimShape=image.shape();
    //TempImage<Float>* fullIm = new TempImage<Float>(TiledShape(fullimShape, image.niceCursorShape()), image.coordinates());
    fullIm->set(0);
    IPosition start(fullimShape.nelements(),0);
    IPosition stride(fullimShape.nelements(),1);
    if (ndim ==3) {
      IPosition substart(3,0);
      IPosition subshape(3,subimShape(0),subimShape(1),1);
      IPosition substride(3,1,1,1);
      unsigned int nchan=subimShape(2);
      //cerr<<"shape tempIm ="<<tempIm->shape()<<endl;
      //cerr<<"shape fullIm ="<<fullIm->shape()<<endl;
      for (unsigned int ich=0; ich < nchan; ich++) {
        substart(2) = ich;
        //tempIm->getSlice(subimData,Slicer(substart,subend),True);
        tempIm->getSlice(subimData,substart,subshape,substride,true);
        start(3) = ich;
        fullIm->putSlice(subimData,start,stride);  
      }
    }
    else if (ndim==2) {
      subimData = tempIm->get();
      //cerr<<"subimData shape="<<subimData.shape()<<endl;
      //cerr<<"shape tempIm ="<<tempIm->shape()<<endl;
      fullIm->putSlice(subimData,start,stride);
      //cerr<<"shape fullIm ="<<fullIm->shape()<<endl;
    }
    delete subIm; subIm=0;
    delete tempIm; tempIm=0;
    return std::shared_ptr<ImageInterface<float> >(fullIm);
  }
 
   
  std::shared_ptr<casacore::ImageInterface<float> >  SDMaskHandler::pruneRegions2(const ImageInterface<float>& image, double& thresh, int nmask, double prunesize)
  {
    LogIO os( LogOrigin("SDMaskHandler", "pruneRegions2",WHERE) );
    bool debug(false);

    IPosition fullimShape=image.shape();
    TempImage<float>* fullIm = new TempImage<float>(TiledShape(fullimShape, image.niceCursorShape()), image.coordinates(), memoryToUse());
    fullIm->set(0);

    if (nmask==0 && prunesize==0.0 ) {
      //No-op
      os<<LogIO::DEBUG1<<"Skip pruning of mask regions"<<LogIO::POST;
      fullIm->copyData(image);
      return std::shared_ptr<ImageInterface<float> >(fullIm);
    }
    os <<LogIO::NORMAL<< "pruneRegions with nmask="<<nmask<<", size="<<prunesize<<" is applied"<<LogIO::POST;

    IPosition shp = image.shape();
    IPosition trc = shp-1;
    int specaxis = CoordinateUtil::findSpectralAxis(image.coordinates());
    unsigned int nchan = shp(specaxis); 
    // do a single channel plane at time
    for (unsigned int ich = 0; ich < nchan; ich++) { 
      IPosition start(4, 0, 0, 0,ich);
      IPosition length(4, shp(0),shp(1),shp(2),1);
      Slicer sl(start, length);
      //cerr<<"slicer sl ="<<sl<<endl;
      AxesSpecifier aspec(false);
      // decomposer can only work for 2 and 3-dim images so need
      // some checks the case for stokes axis > 1
      // following works if stokes axis dim = 1
      SubImage<float>* subIm = new SubImage<float>(image, sl, aspec, true);
      RegionManager regMan;
      CoordinateSystem cSys=subIm->coordinates();
      regMan.setcoordsys(cSys);
      IPosition subimShape=subIm->shape();
      unsigned int ndim = subimShape.nelements();
      TempImage<float>* tempIm = new TempImage<float> (TiledShape(subIm->shape(), subIm->niceCursorShape()), subIm->coordinates(), memoryToUse() );
      // to search for both positive and negative components
      tempIm->copyData(LatticeExpr<float> (abs(*subIm)));
      //use ImageDecomposer
      Matrix<Quantity> blctrcs;
      ImageDecomposer<float> id(*tempIm);
      id.setDeblend(true);
      os << LogIO::DEBUG1<< "Deblend threshold="<<thresh<<LogIO::POST;
      id.setDeblendOptions(thresh, 3, 1, 2); //nContour=3
      id.setFit(false);
      os << LogIO::DEBUG1<<"Now calling decomposeImage()..."<<LogIO::POST;
      id.decomposeImage();
      if (debug)
        id.printComponents();
      unsigned int nRegion = id.numRegions();
      os << "Found " << nRegion <<" regions for channel plane "<<ich<<LogIO::POST;
      if (nRegion) {
      Block<IPosition> blcs(nRegion);
      Block<IPosition> trcs(nRegion);
      id.boundRegions(blcs, trcs);
      //os << "Get comp list.."<<LogIO::POST;
      Matrix<float> clmat=id.componentList();
      //os << "Get peaks.."<<LogIO::POST;
      Vector<float> peaks = clmat.column(0);
      //cerr<<"peaks="<<peaks<<endl;
      os << LogIO::DEBUG1<< "Sorting by peak fluxes..."<<LogIO::POST;
      // sort
      Vector<unsigned int> sortedindx;
      Sort sorter;
      sorter.sortKey(peaks.data(),TpFloat,0, Sort::Descending);
      sorter.sort(sortedindx, peaks.nelements());
      //os << "Sorting py peak flux DONE..."<<LogIO::POST;
      os<< LogIO::DEBUG1<<"sortedindx="<<sortedindx<<LogIO::POST;
      // FOR DEBUGGING
      if (debug) {
        for (unsigned int j = 0; j < blcs.nelements(); j++) {
          os<<" j="<<j<<" blcs="<<blcs[j]<<" trcs="<<trcs[j]<<LogIO::POST;
        }
      }
      Vector<int> absRel(ndim, RegionType::Abs);
      Block<const WCRegion *> wbox;
      unsigned int iSubComp=0;
      unsigned int removeByNMask=0;
      unsigned int removeBySize=0;
      for (unsigned int icomp=0; icomp < sortedindx.nelements(); icomp++) {
        bool removeit(false);
        if (debug) {
          cerr<<"sortedindx="<<sortedindx[icomp]<<" comp="<<clmat.row(sortedindx[icomp])<<endl;
        }
        Vector<Quantum<double> > qblc(ndim);
        Vector<Quantum<double> > qtrc(ndim);
        Vector<double> wblc(ndim);
        Vector<double> wtrc(ndim);
        Vector<double> pblc(ndim);
        Vector<double> ptrc(ndim);
        // pixel blcs and trcs
        for (unsigned int i=0; i < ndim; i++) {
          pblc[i] = (double) blcs[sortedindx[icomp]][i];
          ptrc[i] = (double) trcs[sortedindx[icomp]][i];
        }
        // get blcs and trcs in world coord.
        cSys.toWorld(wblc,pblc);
        cSys.toWorld(wtrc,ptrc);
        if (debug) {
          cerr<<"cSys.workdAxisUnits=="<<cSys.worldAxisUnits()<<endl;
          cerr<<"cSys increment = "<<cSys.increment()<<endl;
        }
        for (unsigned int i=0; i < ndim; i++) {
          qblc[i] = Quantum<double>(wblc[i], cSys.worldAxisUnits()(cSys.pixelAxisToWorldAxis(i)));
          qtrc[i] = Quantum<double>(wtrc[i], cSys.worldAxisUnits()(cSys.pixelAxisToWorldAxis(i)));
        }
        if (prunesize > 0.0) {
          //npix = area
          int xboxdim = ptrc[0] - pblc[0] +1;
          int yboxdim = ptrc[1] - pblc[1] +1;
          // get size from component : these seem to be in deg
          double ax1 = clmat.row(sortedindx[icomp])[3];
          double ax2 = ax1*clmat.row(sortedindx[icomp])[4];
          Quantity qax1(ax1,"deg");
          Quantity qax2(ax2,"deg");
          Vector<double> incVal = cSys.increment();
          Vector<std::string> incUnit = cSys.worldAxisUnits();
          Quantity qinc1(incVal[0],incUnit[0]);
          Quantity qinc2(incVal[1],incUnit[1]);
          double pixAreaInRad = abs(qinc1.get(Unit("rad")).getValue() * qinc2.get(Unit("rad")).getValue());
          double regionInSR = M_PI * qax1.get(Unit("rad")).getValue()  * qax2.get(Unit("rad")).getValue() / (4. * M_LN2);
          double regpix = regionInSR/pixAreaInRad;
          //Double axpix1 = ceil(abs(qax1/(qinc1.convert(qax1),qinc1)).get().getValue()); 
          //Double axpix2 = ceil(abs(qax2/(qinc2.convert(qax2),qinc2)).get().getValue()); 
          //Int regpix = Int(M_PI * axpix1 * axpix2 /(4. * M_LN2)); 
          if (debug) {
            cerr<<"regpix="<<regpix<<" prunesize="<<prunesize<<" xboxdim="<<xboxdim<<" yboxdim="<<yboxdim<<endl;
          }
          // regpix seems to be a bit too small ..., try pruning by blc, trc ...
          if ( xboxdim*yboxdim < int(ceil(prunesize)) ) {
          //if ( regpix < prunesize ) {
            removeit = true;
            removeBySize++;
          }
        }
        if (nmask > 0 && icomp >= (unsigned int)nmask ) {
          removeit=true;
          removeByNMask++;
        }

        if (removeit) {
          wbox.resize(iSubComp+1);
          wbox[iSubComp]= new WCBox (qblc, qtrc, cSys, absRel);
          iSubComp++;
          os << LogIO::DEBUG1<<"*** Removed region: "<<icomp<<" pblc="<<pblc<<" ptrc="<<ptrc<<LogIO::POST;
        }
        else {
          os << LogIO::DEBUG1<<"Saved region: "<<icomp<<" pblc="<<pblc<<" ptrc="<<ptrc<<LogIO::POST;
        }
      } // for icomp

      //cerr<<"iSubComp="<<iSubComp<<endl;
      //cerr<<"wbox.nelements="<<wbox.nelements()<<endl;
      if (iSubComp>0) {
        ImageRegion* boxImageRegion=regMan.doUnion(wbox);
        //cerr<<"regionToMask ..."<<endl;
        tempIm->copyData(*subIm);
        regionToMask(*tempIm,*boxImageRegion, float(0.0));
        //cerr<<"Done regionToMask..."<<endl;
        os <<"pruneRegions removed "<<iSubComp<<" regions from the mask image"<<LogIO::POST;
        os <<"  (reasons: "<< removeBySize<<" by size "<<", "<<removeByNMask<<" by nmask)" <<LogIO::POST;
        for (unsigned int k=0; k < wbox.nelements(); k++) {
          delete wbox[k];
        }
      }
      else {
        os <<"No regions are removed by pruning" << LogIO::POST;
      }
      // Debug
      if (debug) {
        PagedImage<float> debugPrunedIm(tempIm->shape(),tempIm->coordinates(),"tmp-prunedSub.im");
        debugPrunedIm.copyData(*tempIm);
      }
      //
      // Inserting pruned result image to the input image
      Array<float> subimData;
      //IPosition fullimShape=image.shape();
      //TempImage<Float>* fullIm = new TempImage<Float>(TiledShape(fullimShape, image.niceCursorShape()), image.coordinates());

      //IPosition start(fullimShape.nelements(),0);
      //IPosition stride(fullimShape.nelements(),1);
      //IPosition substart(3,0);
      //IPosition subshape(3,subimShape(0),subimShape(1),1);
      //IPosition substride(3,1,1,1);
      //tempIm->getSlice(subimData,Slicer(substart,subend),True);
      tempIm->getSlice(subimData,IPosition(2,0), tempIm->shape(), IPosition(2,1,1));
      fullIm->putSlice(subimData,start,IPosition(4,1,1,1,1));
      delete tempIm; tempIm=0;
      delete subIm; subIm=0;
      }// if(nRegion) end 
    }
    return std::shared_ptr<ImageInterface<float> >(fullIm);
  }

  //yet another pruneRegions - using connect component labelling with depth first search alogirthm ..
  /*std::shared_ptr<casacore::ImageInterface<Float> >  SDMaskHandler::YAPruneRegions(const ImageInterface<Float>& image, Vector<Bool>& chanflag, Vector<Bool>& allpruned, Vector<uInt>& nreg, Vector<uInt>& npruned, Double prunesize, Bool showchanlabel)
  {
    LogIO os( LogOrigin("SDMaskHandler", "YAPruneRegions",WHERE) );
    Timer timer;
    Bool debug(False);
    Bool recordPruned(False);
    if (allpruned.nelements()>0) {
       recordPruned=True;
       allpruned.set(False);
    }
   
    IPosition fullimShape=image.shape();
    TempImage<Float>* fullIm = new TempImage<Float>(TiledShape(fullimShape, image.niceCursorShape()), image.coordinates(), memoryToUse());
    fullIm->set(0);

    if (prunesize==0.0 ) {
      //No-op
      os<<LogIO::DEBUG1<<"Skip pruning of mask regions"<<LogIO::POST;
      fullIm->copyData(image);
      return std::shared_ptr<ImageInterface<Float> >(fullIm);
    }
    os <<LogIO::DEBUG1<< "pruneRegions with size="<<prunesize<<" is applied"<<LogIO::POST;

    IPosition shp = image.shape();
    Int specaxis = CoordinateUtil::findSpectralAxis(image.coordinates());
    uInt nchan = shp(specaxis);
    nreg.resize(nchan);
    npruned.resize(nchan);
    // do a single channel plane at time
    //  - assumes standard CASA image axis ordering (ra,dec,stokes,chan)
    for (uInt ich = 0; ich < nchan; ich++) {
      if (!chanflag(ich)) {
	IPosition start(4, 0, 0, 0,ich);
	IPosition length(4, shp(0),shp(1),shp(2),1);
	Slicer sl(start, length);
	//cerr<<"ich="<<ich<<" slicer sl ="<<sl<<endl;
	AxesSpecifier aspec(False);
	// following works if stokes axis dim = 1
	SubImage<Float>* subIm = new SubImage<Float>(image, sl, aspec, True);

	IPosition subimShape=subIm->shape();
	TempImage<Float>* tempIm = new TempImage<Float> (TiledShape(subIm->shape(), subIm->niceCursorShape()), subIm->coordinates(), memoryToUse() );
	// to search for both positive and negative components
	tempIm->copyData(LatticeExpr<Float> (abs(*subIm)));

	TempImage<Float>* blobMap = new TempImage<Float> (TiledShape(subIm->shape(), subIm->niceCursorShape()), subIm->coordinates(), memoryToUse() );
	blobMap->set(0);

	// connected componet labelling
	os<<LogIO::DEBUG1<<"Calling labelRegions..."<<LogIO::POST;
	Array<Float> tempImarr;
	tempIm->get(tempImarr);
	Float sumMaskVal=sum(tempImarr);
	uInt removeBySize=0;
	uInt nBlob=0; 
	os<<LogIO::DEBUG1<<" total pix of 1s="<< sumMaskVal <<LogIO::POST;
	if ( sumMaskVal !=0.0 ) {
	  timer.mark();
	  labelRegions(*tempIm, *blobMap);
	  os<< LogIO::DEBUG1 << "Processing time for labelRegions: real "<< timer.real()<< "s ; user "<< timer.user() <<"s"<< LogIO::POST;
	  Array<Float> tempblobarr;
	  blobMap->get(tempblobarr);
	  os<<LogIO::DEBUG1<<" total pix of 1s="<< sum(tempblobarr) <<LogIO::POST;
	  os<<LogIO::DEBUG1<<"Calling findBlobSize..."<<LogIO::POST;
	  // get blobsizes (the vector contains each labeled region size (label # = ith element+1)
	  //timer.mark();
	  Vector<Float> blobsizes = findBlobSize(*blobMap);
	  //cerr<<"blobsizes="<<blobsizes<<endl;
	  //use ImageDecomposer
	  // book keeping of no of  removed components`
	  //cerr<<"blobsizes.nelements()="<<blobsizes.nelements()<<endl; 
	  //removing operations
	  nBlob = blobsizes.nelements();
	  if (blobsizes.nelements()) {
	    if (prunesize > 0.0) {
	      for (uInt icomp = 0; icomp < blobsizes.nelements(); ++icomp) {
		if ( blobsizes[icomp] < prunesize ) {
		  Float blobid = Float(icomp+1);
		  removeBySize++;
		  tempIm->copyData( (LatticeExpr<Float>)( iif(*blobMap == blobid, 0.0, *tempIm  ) ) );
		}
	      }//for-loop
	    }
	  }
	} // if-sumMaskVal!=0
	// log reporting ...
        String chanlabel("");
        if (showchanlabel) {
	   chanlabel = "[C"+casacore::String(casacore::ValueToString(ich))+"]";
        }
	if (removeBySize>0) {
	  os <<LogIO::DEBUG1<<chanlabel<<" pruneRegions removed "<<removeBySize<<" regions (out of "<<nBlob<<" ) from the mask image. "<<LogIO::POST;
	  if (recordPruned) {
	    if (removeBySize==nBlob) allpruned(ich) = True;
	  } 
	}
	else {
	  if (sumMaskVal!=0.0) {
	    os <<LogIO::NORMAL<<chanlabel<<" No regions are removed in pruning process." << LogIO::POST;
	  }
	  else {
	    os <<LogIO::NORMAL<<chanlabel<<" No regions are found in this plane."<< LogIO::POST;
	  }
	}
        nreg[ich] = nBlob;
        npruned[ich] = removeBySize;
	// Debug
	if (debug) {
	  PagedImage<Float> tempBlobMap(blobMap->shape(), blobMap->coordinates(), "tmp-Blob.map");
	  tempBlobMap.copyData(*blobMap);
	}
	Array<Float> subimData;
	tempIm->getSlice(subimData,IPosition(2,0), tempIm->shape(), IPosition(2,1,1));
	fullIm->putSlice(subimData,start,IPosition(4,1,1,1,1));
	delete tempIm; tempIm=0;
	delete subIm; subIm=0;
	delete blobMap; blobMap=0;
      } // if-skipmask
      else {
        nreg[ich] = 0;
        npruned[ich] = 0;
        if (showchanlabel) {
          os<<LogIO::DEBUG1<<"Skipping chan "<<ich<<" from pruning"<<LogIO::POST;
        }
        else {
          os<<LogIO::DEBUG1<<"Skipping this plane from pruning"<<LogIO::POST;
        }
           
      }
    } 
    return std::shared_ptr<ImageInterface<Float> >(fullIm);
  }*/
  
std::shared_ptr<casacore::ImageInterface<float> > SDMaskHandler::YAPruneRegions(const ImageInterface<float>& image, Vector<bool>& chanflag, Vector<bool>& allpruned, Vector<unsigned int>& nreg, Vector<unsigned int>& npruned, double prunesize, bool showchanlabel)
{
    LogIO os(LogOrigin("SDMaskHandler", "YAPruneRegions", WHERE));
    Timer timer;

    const bool debug(false);

    bool recordPruned(false);
    if (allpruned.nelements() > 0) {
        recordPruned = true;
        allpruned.set(false);
    }

    IPosition fullimShape = image.shape();

    TempImage<float>* fullIm = new TempImage<float>(
        TiledShape(fullimShape, image.niceCursorShape()),
        image.coordinates(),
        memoryToUse()
    );
    fullIm->set(0.0f);

    if (prunesize == 0.0) {
        os << LogIO::DEBUG1
           << "Skip pruning of mask regions"
           << LogIO::POST;

        fullIm->copyData(image);
        return std::shared_ptr<ImageInterface<float> >(fullIm);
    }

    os << LogIO::DEBUG1
       << "pruneRegions with size=" << prunesize
       << " is applied"
       << LogIO::POST;

    IPosition shp = image.shape();
    int specaxis = CoordinateUtil::findSpectralAxis(image.coordinates());
    unsigned int nchan = shp(specaxis);

    nreg.resize(nchan);
    npruned.resize(nchan);

    for (unsigned int ich = 0; ich < nchan; ++ich) {
        if (chanflag(ich)) {
            nreg[ich] = 0;
            npruned[ich] = 0;

            if (showchanlabel) {
                os << LogIO::DEBUG1
                   << "Skipping chan " << ich
                   << " from pruning"
                   << LogIO::POST;
            } else {
                os << LogIO::DEBUG1
                   << "Skipping this plane from pruning"
                   << LogIO::POST;
            }

            continue;
        }

        IPosition start(4, 0, 0, 0, ich);
        IPosition length(4, shp(0), shp(1), shp(2), 1);
        Slicer sl(start, length);

        AxesSpecifier aspec(false);
        SubImage<float>* subIm = new SubImage<float>(image, sl, aspec, true);

        TempImage<float>* tempIm = new TempImage<float>(
            TiledShape(subIm->shape(), subIm->niceCursorShape()),
            subIm->coordinates(),
            memoryToUse()
        );

        // Preserve original behavior: search/prune both positive and negative regions.
        tempIm->copyData(LatticeExpr<float>(abs(*subIm)));

        Array<float> tempImarr;
        tempIm->get(tempImarr);

        const float sumMaskVal = sum(tempImarr);

        unsigned int removeBySize = 0;
        unsigned int nBlob = 0;

        os << LogIO::DEBUG1
           << " total pix of 1s=" << sumMaskVal
           << LogIO::POST;

        if (sumMaskVal != 0.0f) {
            os << LogIO::DEBUG1
               << "Calling pruneSmallRegionsInArray."
               << LogIO::POST;

            timer.mark();

            pruneSmallRegionsInArray(
                tempImarr,
                prunesize,
                nBlob,
                removeBySize
            );

            os << LogIO::DEBUG1
               << "Processing time for pruneSmallRegionsInArray: real "
               << timer.real() << "s ; user " << timer.user() << "s"
               << LogIO::POST;

            tempIm->put(tempImarr);
        }

        std::string chanlabel("");
        if (showchanlabel) {
            chanlabel = "[C" + casacore::ValueToString(ich) + "]";
        }

        if (removeBySize > 0) {
            os << LogIO::DEBUG1
               << chanlabel
               << " pruneRegions removed "
               << removeBySize
               << " regions (out of " << nBlob
               << " ) from the mask image. "
               << LogIO::POST;

            if (recordPruned && removeBySize == nBlob) {
                allpruned(ich) = true;
            }
        } else {
            if (sumMaskVal != 0.0f) {
                os << LogIO::NORMAL
                   << chanlabel
                   << " No regions are removed in pruning process."
                   << LogIO::POST;
            } else {
                os << LogIO::NORMAL
                   << chanlabel
                   << " No regions are found in this plane."
                   << LogIO::POST;
            }
        }

        nreg[ich] = nBlob;
        npruned[ich] = removeBySize;

        if (debug) {
            PagedImage<float> debugPrunedIm(
                tempIm->shape(),
                tempIm->coordinates(),
                "tmp-prunedSub.im"
            );
            debugPrunedIm.copyData(*tempIm);
        }

        Array<float> subimData;
        tempIm->getSlice(
            subimData,
            IPosition(2, 0),
            tempIm->shape(),
            IPosition(2, 1, 1)
        );

        fullIm->putSlice(
            subimData,
            start,
            IPosition(4, 1, 1, 1, 1)
        );

        delete tempIm;
        tempIm = 0;

        delete subIm;
        subIm = 0;
    }

    return std::shared_ptr<ImageInterface<float> >(fullIm);
}

void SDMaskHandler::pruneSmallRegionsInArray(Array<float>& maskarr,const double prunesize,unsigned int& nreg,unsigned int& npruned)
{
    nreg = 0;
    npruned = 0;

    if (prunesize <= 0.0) {
        return;
    }

    IPosition shp = maskarr.shape();

    const int nx = shp(0);
    const int ny = shp(1);
    const unsigned int nPix = maskarr.nelements();

    bool deleteMask = false;
    float* maskptr = maskarr.getStorage(deleteMask);

    std::vector<int> labels(nPix, 0);
    std::vector<unsigned int> blobsizes;

    std::stack<unsigned int> mystack;

    for (int y = 0; y < ny; ++y) {
        const unsigned int rowOffset = nx * y;

        for (int x = 0; x < nx; ++x) {
            const unsigned int start = rowOffset + x;

            if (labels[start] != 0 || maskptr[start] == 0.0f) {
                continue;
            }

            ++nreg;
            blobsizes.push_back(0);

            mystack.push(start);

            while (!mystack.empty()) {
                const unsigned int idx = mystack.top();
                mystack.pop();

                if (labels[idx] != 0 || maskptr[idx] == 0.0f) {
                    continue;
                }

                labels[idx] = int(nreg);
                ++blobsizes[nreg - 1];

                const int ix = idx % nx;
                const int iy = idx / nx;

                if (ix > 0) {
                    const unsigned int nidx = idx - 1;
                    if (labels[nidx] == 0 && maskptr[nidx] != 0.0f) {
                        mystack.push(nidx);
                    }
                }

                if (ix < nx - 1) {
                    const unsigned int nidx = idx + 1;
                    if (labels[nidx] == 0 && maskptr[nidx] != 0.0f) {
                        mystack.push(nidx);
                    }
                }

                if (iy > 0) {
                    const unsigned int nidx = idx - nx;
                    if (labels[nidx] == 0 && maskptr[nidx] != 0.0f) {
                        mystack.push(nidx);
                    }
                }

                if (iy < ny - 1) {
                    const unsigned int nidx = idx + nx;
                    if (labels[nidx] == 0 && maskptr[nidx] != 0.0f) {
                        mystack.push(nidx);
                    }
                }
            }
        }
    }

    if (nreg > 0) {
        std::vector<bool> removeRegion(nreg, false);

        for (unsigned int i = 0; i < nreg; ++i) {
            if (blobsizes[i] < prunesize) {
                removeRegion[i] = true;
                ++npruned;
            }
        }

        if (npruned > 0) {
            for (unsigned int idx = 0; idx < nPix; ++idx) {
                const int label = labels[idx];

                if (label > 0 && removeRegion[label - 1]) {
                    maskptr[idx] = 0.0f;
                }
            }
        }
    }

    maskarr.putStorage(maskptr, deleteMask);
}

  float SDMaskHandler::pixelBeamArea(const GaussianBeam& beam, const CoordinateSystem& csys) 
  {

      Quantity bmaj = beam.getMajor();
      Quantity bmin = beam.getMinor();
      Vector<double> incVal = csys.increment();
      Vector<std::string> incUnit = csys.worldAxisUnits();
      Quantity qinc1(incVal[0],incUnit[0]);
      Quantity qinc2(incVal[1],incUnit[1]);
      // should in rad but make sure...
      double pixArea = abs(qinc1.get(Unit("rad")).getValue() * qinc2.get(Unit("rad")).getValue()); 
      double solidAngle = M_PI * bmaj.get(Unit("rad")).getValue() * bmin.get(Unit("rad")).getValue()/(4.* M_LN2);
      return (float) solidAngle/pixArea;

  }

  void SDMaskHandler::makePBMask(std::shared_ptr<SIImageStore> imstore, float pblimit, bool combinemask)
  {
    LogIO os( LogOrigin("SDMaskHandler","makePBMask",WHERE) );

    if( imstore->hasPB() ) // Projection algorithms will have this.
      {
        LatticeExpr<float> themask;
        if (combinemask && imstore->hasMask()) { 
          os<<"MAKE combined PB mask"<<LogIO::POST;
	  themask = LatticeExpr<float> ( iif( (*(imstore->pb())) > pblimit, *(imstore->mask()), 0.0 ) );
        }
        else {
          os<<"MAKE PB mask"<<LogIO::POST;
	  themask = LatticeExpr<float> ( iif( (*(imstore->pb())) > pblimit , 1.0, 0.0 ) );
        }
	imstore->mask()->copyData( themask );
      }
    else // Calculate it here...
      {
	// Get antenna diameter
	// Get frequency
	// Assuming a Gaussian, construct a circle region at pblimit.

	// But for now...
	throw(AipsError("Need PB/Sensitivity/Weight image before a PB-based mask can be made for "+imstore->getName())); 

      }
    // Also add option to just use the vpmanager or whatever centralized PB repository there will be (sometime in the distant future...).

  }// end of makePBMask

  //apply per channel plane threshold
  void SDMaskHandler::makeMaskByPerChanThreshold(const ImageInterface<float>& image, Vector<bool>& chanflag, ImageInterface<float>& mask, Vector<float>& thresholds, Vector<float>& masksizes)
  {
    IPosition imshape = image.shape();

    CoordinateSystem imcsys = image.coordinates();
    Vector<int> diraxes = CoordinateUtil::findDirectionAxes(imcsys);
    int specaxis = CoordinateUtil::findSpectralAxis(imcsys);
    unsigned int nchan = imshape (specaxis);
    masksizes.resize(nchan); 
    if (nchan != thresholds.nelements()) {
      throw(AipsError("Mismatch in the number of threshold values and the number of chan planes."));
    }
    for (unsigned int ich=0; ich < nchan; ich++) {
      if (!chanflag(ich)) {
        IPosition start(4, 0, 0, 0,ich);
        IPosition length(4, imshape(diraxes(0)),imshape(diraxes(1)),imshape(2),1);
        Slicer sl(start, length);

        // make a subImage for  a channel slice      
        AxesSpecifier aspec(false);
        SubImage<float> chanImage(image, sl, aspec, true);
        TempImage<float>* tempChanImage = new TempImage<float> (chanImage.shape(), chanImage.coordinates(), memoryToUse() );
        Array<float> chanImageArr;
        LatticeExpr<float> chanMask;
        if (thresholds(ich) < 0) {
          //LatticeExpr<Float> chanMask(iif(chanImage < thresholds(ich),1.0, 0.0)); 
          chanMask = LatticeExpr<float> (iif(chanImage < thresholds(ich),1.0, 0.0)); 
        }
        else {
          //LatticeExpr<Float> chanMask(iif(chanImage > thresholds(ich),1.0, 0.0)); 
          chanMask = LatticeExpr<float> (iif(chanImage > thresholds(ich),1.0, 0.0)); 
        }
        tempChanImage->copyData(chanMask);
        //tempChanImage->getSlice(chanImageArr, IPosition(4,0), chanImage.shape(),IPosition(4,1,1,1,1));
        tempChanImage->getSlice(chanImageArr, IPosition(2,0), chanImage.shape(),IPosition(2,1,1));
        mask.putSlice(chanImageArr,start,IPosition(4,1,1,1,1)); 
        masksizes[ich]=sum(chanImageArr);
        delete tempChanImage; tempChanImage=0;
      }
      else {
        masksizes[ich]=0;
      //  cerr<<"makeMaskByPerChanThresh: skipping chan="<<ich<<endl;
      }
    } // loop over chans
  }
  
 /* void SDMaskHandler::makeMaskByPerChanThreshold(const ImageInterface<Float>& image,Vector<Bool>& chanflag,ImageInterface<Float>& mask,Vector<Float>& thresholds,Vector<Float>& masksizes)
  {
    IPosition imshape = image.shape();

    CoordinateSystem imcsys = image.coordinates();
    Vector<Int> diraxes = CoordinateUtil::findDirectionAxes(imcsys);
    Int specaxis = CoordinateUtil::findSpectralAxis(imcsys);

    uInt nchan = imshape(specaxis);
    masksizes.resize(nchan);

    if (nchan != thresholds.nelements()) {
        throw(AipsError("Mismatch in the number of threshold values and the number of chan planes."));
    }

    IPosition stride(imshape.nelements(), 1);

    for (uInt ich = 0; ich < nchan; ++ich) {
        if (chanflag(ich)) {
            masksizes[ich] = 0.0;
            continue;
        }

        IPosition start(imshape.nelements(), 0);
        IPosition length = imshape;

        start(specaxis) = ich;
        length(specaxis) = 1;

        Slicer sl(start, length, stride);

        AxesSpecifier aspec(False);
        SubImage<Float> chanImage(image, sl, aspec, true);

        Array<Float> data = chanImage.get();
        Array<Float> out(data.shape());

        const Float threshold = thresholds(ich);
        Float count = 0.0;

        Bool deleteIn = false;
        Bool deleteOut = false;

        const Float* inptr = data.getStorage(deleteIn);
        Float* outptr = out.getStorage(deleteOut);

        const uInt n = data.nelements();
		
        if (threshold < 0.0) {
            for (uInt i = 0; i < n; ++i) {
                const Float m = inptr[i] < threshold ? 1.0f : 0.0f;
                outptr[i] = m;
                count += m;
            }
        } else {
            for (uInt i = 0; i < n; ++i) {
                const Float m = inptr[i] > threshold ? 1.0f : 0.0f;
                outptr[i] = m;
                count += m;
            }
        }

        data.freeStorage(inptr, deleteIn);
        out.putStorage(outptr, deleteOut);
		
        mask.putSlice(out, start, stride);
        masksizes[ich] = count;
    }
  }*/


/*  void SDMaskHandler::binaryDilationCore(Lattice<Float>& inlattice,
                      Array<Float>& structure,
                      Lattice<Bool>& mask,
                      Array<Bool>& chanmask,
                      Lattice<Float>& outlattice)
  {
    LogIO os( LogOrigin("SDMaskHandler", "binaryDilation", WHERE) );
    //
    //IPosition cursorShape=inlattice.niceCursorShape();
    IPosition inshape = inlattice.shape();
    Int nx = inshape(0);
    Int ny = inshape(1);
    // assume here 3x3 structure elements (connectivity of either 1 or 2)
    IPosition seshape = structure.shape();
    Int se_nx =seshape(0); 
    Int se_ny =seshape(1); 

    if (mask.shape()!=inshape) {
      throw(AipsError("Incompartible mask shape. Need to be the same as the input image."));
    } 
    // assume the origin of structure element is the center  se(1,1)
    IPosition cursorShape(4, nx, ny, 1, 1);
    IPosition axisPath(4, 0, 1, 3, 2);
    //cerr<<"cursorShape="<<cursorShape<<endl;
    //cerr<<"structure="<<structure<<endl;
    LatticeStepper tls(inlattice.shape(), cursorShape, axisPath); 
    RO_LatticeIterator<Float> li(inlattice, tls);
    RO_LatticeIterator<Bool> mi(mask, tls);
    LatticeIterator<Float> oli(outlattice,tls);
    Int ich;
    IPosition ipch(chanmask.shape().size(),0);

    // for debug
    //Array<Float> initarr=inlattice.get();
    //cerr<<"initarr sum pix="<<sum(initarr)<<endl;
    
    for (li.reset(), mi.reset(), oli.reset(), ich=0; !li.atEnd(); li++, mi++, oli++, ich++) {
      //Array<Float> planeImage(li.cursor());
      Array<Float> inMask(li.cursor());
      //cerr<<"sum of inMask="<<sum(inMask)<<endl;
      Array<Float> planeImage(inMask.shape());
      planeImage.set(0);
      planeImage=inMask;
      //cerr<<"sum of planeImage before grow ="<<sum(planeImage)<<endl;
      Array<Bool> planeMask(mi.cursor());
      ipch(0)=ich;
      // if masks are true do binary dilation...
      if (ntrue(planeMask)>0 && chanmask(ipch)) {
      //cerr<<"planeImage.shape()="<<planeImage.shape()<<endl;
      for (Int i=0; i < nx; i++) {
        for (Int j=0; j < ny; j++) {
          if (planeImage(IPosition(4,i,j,0,0))==1.0 && planeMask(IPosition(4,i,j,0,0)) ) {
            //cerr<<"if planeImage ==1 i="<<i<<" j="<<j<<endl;
            // Set the value for se(1,1)
            planeImage(IPosition(4,i,j,0,0)) = 2.0;
            for (Int ise=0; ise < se_nx; ise++) {
              for (Int jse = 0; jse < se_ny; jse++) {
                Int relx_se = ise - 1;
                Int rely_se = jse - 1;
                if (structure(IPosition(2,ise,jse)) && !(ise==1.0 && jse==1.0)) {
                  //cerr<<"structure("<<ise<<","<<jse<<")="<<structure(IPosition(2,ise,jse))<<endl; 
                  if ((i + relx_se) >= 0 && (i + relx_se) < nx &&
                      (j + rely_se) >= 0 && (j + rely_se) < ny) {
                    if (planeImage(IPosition(4,i+relx_se,j+rely_se,0,0))==0 ) {
                      // set to 2.0 to make distinction with the orignal 1.0 pixels
                      planeImage(IPosition(4, i+relx_se, j+rely_se,0,0))=2.0;
                      //cerr<<" i+relx_se="<<i+relx_se<<" j+rely_se="<<j+rely_se<<endl;
                    }                   
                  }
                } // if(se(ise,jse)
              } // if planeImage(i,j)=1.0
            } // S.E. col loop
          } // S.E. row loop
        } // image col loop
      } //inage row loop


      for (Int ii=0; ii < nx; ii++) {
        for (Int jj=0; jj < ny; jj++) {
          if (planeImage(IPosition(4,ii,jj,0,0))==2) 
            planeImage(IPosition(4,ii,jj,0,0))=1;
        }
      }
      } // if ntrure() ...
      oli.woCursor() = planeImage;
    }
    //For debug
    //Array<Float> afterinarr=inlattice.get();
    //cerr<<"afaterinarr sum pix ="<<sum(afterinarr)<<endl;
    //Array<Float> outarr = outlattice.get();
    //cerr<<"outlattice sum pix ="<<sum(outarr)<<endl;
  }*/
  

bool SDMaskHandler::binaryDilationCore(
    Lattice<float>& inlattice,
    Array<float>& structure,
    Lattice<bool>& mask,
    Array<bool>& chanmask,
    Lattice<float>& outlattice)
{
    LogIO os(LogOrigin("SDMaskHandler", "binaryDilationCore", WHERE));

    IPosition inshape = inlattice.shape();

    const int nx = inshape(0);
    const int ny = inshape(1);

    if (mask.shape() != inshape) {
        throw(AipsError("Incompatible mask shape. Need to be the same as the input image."));
    }

    IPosition seshape = structure.shape();
    const int se_nx = seshape(0);
    const int se_ny = seshape(1);

    const int se_cx = se_nx / 2;
    const int se_cy = se_ny / 2;

    // Precompute active structure-element offsets.
    std::vector<std::pair<int, int> > offsets;

    for (int ise = 0; ise < se_nx; ++ise) {
        for (int jse = 0; jse < se_ny; ++jse) {
            if (ise == se_cx && jse == se_cy) {
                continue;
            }

            if (structure(IPosition(2, ise, jse)) != 0.0f) {
                offsets.push_back(
                    std::make_pair(ise - se_cx, jse - se_cy)
                );
            }
        }
    }

    IPosition cursorShape(4, nx, ny, 1, 1);
    IPosition axisPath(4, 0, 1, 3, 2);

    LatticeStepper tls(inlattice.shape(), cursorShape, axisPath);

    RO_LatticeIterator<float> li(inlattice, tls);
    RO_LatticeIterator<bool> mi(mask, tls);
    LatticeIterator<float> oli(outlattice, tls);

    bool changed = false;

    IPosition ipch(chanmask.shape().size(), 0);

    int ich = 0;

    for (li.reset(), mi.reset(), oli.reset(), ich = 0;
         !li.atEnd();
         ++li, ++mi, ++oli, ++ich)
    {
        ipch(0) = ich;

        // Always copy input plane to output plane.
        // We modify planeImage in memory and write it once at the end.
        Array<float> planeImage = li.cursor().copy();

        if (!chanmask(ipch)) {
            oli.woCursor() = planeImage;
            continue;
        }

        Array<bool> planeMask = mi.cursor();

        bool deleteImage = false;
        bool deleteMask = false;

        float* pix = planeImage.getStorage(deleteImage);
        const bool* mptr = planeMask.getStorage(deleteMask);

        const unsigned int nPix = planeImage.nelements();

        // Assumes CASA/casacore storage order with axis 0 fastest:
        // index = i + nx*j for shape [nx, ny, 1, 1].
        for (int j = 0; j < ny; ++j) {
            const unsigned int rowOffset = nx * j;

            for (int i = 0; i < nx; ++i) {
                const unsigned int idx = rowOffset + i;

                if (pix[idx] == 1.0f && mptr[idx]) {
                    // Mark original active pixel as already processed.
                    pix[idx] = 2.0f;

                    for (unsigned int k = 0; k < offsets.size(); ++k) {
                        const int ii = i + offsets[k].first;
                        const int jj = j + offsets[k].second;

                        if (ii < 0 || ii >= nx || jj < 0 || jj >= ny) {
                            continue;
                        }

                        const unsigned int nidx = nx * jj + ii;

                        if (pix[nidx] == 0.0f) {
                            pix[nidx] = 2.0f;
                            changed = true;
                        }
                    }
                }
            }
        }

        // Convert temporary value 2 back to binary 1.
        for (unsigned int idx = 0; idx < nPix; ++idx) {
            if (pix[idx] == 2.0f) {
                pix[idx] = 1.0f;
            }
        }

        planeImage.putStorage(pix, deleteImage);
        planeMask.freeStorage(mptr, deleteMask);

        oli.woCursor() = planeImage;
    }

    return changed;
}  
  

  /*void SDMaskHandler::binaryDilation(ImageInterface<Float>& inImage,
                      Array<Float>& structure,
                      Int niteration,
                      Lattice<Bool>& mask,
                      Array<Bool>& chanmask,
                      ImageInterface<Float>& outImage)
  {
      LogIO os( LogOrigin("SDMaskHandler", "binaryDilation", WHERE) );
      ArrayLattice<Float> templattice(inImage.shape());
      templattice.copyData(inImage);
      TempImage<Float> diffTempImage(outImage.shape(), outImage.coordinates(), memoryToUse());
      diffTempImage.set(1);
      // initial grow mask
      binaryDilationCore(inImage,structure,mask,chanmask,outImage);
      LatticeExpr<Float> diffIm0( abs(templattice - outImage ) );

      // if the initial grow does not change mask (i.e. diffIm0 = 0)
      // then it won't enter the while loop below. 
      diffTempImage.copyData(diffIm0);
      Int iter = 1;
      while (iter < niteration && !isEmptyMask(diffTempImage)) {
        templattice.copyData(outImage);
        binaryDilationCore(templattice,structure,mask,chanmask,outImage); 
        LatticeExpr<Float> diffIm( abs(templattice - outImage ) );
        diffTempImage.copyData(diffIm);
 //       
//        if (isEmptyMask(diffTempImage)) { 
//          cerr<<"current iter"<<iter<<" diffim is 0 "<<endl;
//        }
//        else {
//          cerr<<"current iter"<<iter<<endl;
//        } 
//        
        iter++;
      }
      os<<"grow iter done="<<iter<<LogIO::POST;
  }*/
  
void SDMaskHandler::binaryDilation(
    ImageInterface<float>& inImage,
    Array<float>& structure,
    int niteration,
    Lattice<bool>& mask,
    Array<bool>& chanmask,
    ImageInterface<float>& outImage)
{
    LogIO os(LogOrigin("SDMaskHandler", "binaryDilation", WHERE));

    bool changed = binaryDilationCore(
        inImage, structure, mask, chanmask, outImage
    );

    int iter = 1;

    while (iter < niteration && changed) {
        changed = binaryDilationCore(
            outImage, structure, mask, chanmask, outImage
        );
        ++iter;
    }

    os << "grow iter done=" << iter << LogIO::POST;
}

 
  void SDMaskHandler::autoMaskWithinPB(std::shared_ptr<SIImageStore> imstore, 
                                       ImageInterface<float>& posmask,
                                       const int iterdone,
                                       Vector<bool>& chanflag,
                                       Record& robuststatsrec,
                                       const std::string& alg,
                                       const std::string& threshold,
                                       const float& fracofpeak, 
                                       const std::string& resolution,
                                       const float& resbybeam, 
                                       const int nmask,
                                       const bool autoadjust,
                                       const float& sidelobethreshold,
                                       const float& noisethreshold, 
                                       const float& lownoisethreshold,
                                       const float& negativethreshold,
                                       const float& cutthreshold, 
                                       const float& smoothfactor,
                                       const float& minbeamfrac,
                                       const int growiterations,
                                       const bool dogrowprune,
                                       const float& minpercentchange,
                                       const bool verbose,
                                       const bool fastnoise,
                                       const bool isthresholdreached,
                                       float pblimit)
  { 
    LogIO os( LogOrigin("SDMaskHandler","autoMaskWithinPB",WHERE) );
    //Bool debug(False);

    os <<LogIO::DEBUG1<<"Calling autoMaskWithinPB .."<<LogIO::POST;
    // changed to do automask ater pb mask is generated so automask do stats within pb mask
    autoMask( imstore, posmask, iterdone, chanflag, robuststatsrec, alg, threshold, fracofpeak, resolution, resbybeam, nmask, autoadjust, 
              sidelobethreshold, noisethreshold, lownoisethreshold, negativethreshold, cutthreshold, smoothfactor, 
              minbeamfrac, growiterations, dogrowprune, minpercentchange, verbose, fastnoise, isthresholdreached, pblimit);

    if( imstore->hasPB() )
      {
        LatticeExpr<float> themask( iif( (*(imstore->pb())) > pblimit , (*(imstore->mask())), 0.0 ) );
	imstore->mask()->copyData( themask );

        /**** 
        // apply pb mask as pixel mask for now. This will be converted to 1/0 image later
        LatticeExpr<Bool> mask( iif(*(imstore->pb()) > pblimit, True, False));
        os <<"calling MakeMask, hasPixelMask? "<<imstore->mask()->hasPixelMask()<<LogIO::POST;
        os <<"calling MakeMask, hasRegion mask0? "<<imstore->mask()->hasRegion("mask0")<<LogIO::POST;
        os <<"defaultMask "<<imstore->mask()->getDefaultMask()<<LogIO::POST;
        //ImageRegion outreg=imstore->mask()->makeMask("mask0", False, True);
        ImageRegion outreg=imstore.get()->mask()->makeMask("mask0", True, True);
        LCRegion& outmask=outreg.asMask();
        outmask.copyData(mask);
        os <<"Before defineRegion"<<LogIO::POST;
        imstore.get()->mask()->defineRegion("mask0", outreg, RegionHandler::Masks, True);
        os <<"setDefMask"<<LogIO::POST;
        imstore.get()->mask()->setDefaultMask("mask0");
        imstore.get()->releaseImage(imstore.get()->mask());
        if (debug) {
	  cerr<<"Make a copy"<<endl;
          PagedImage<Float> temppb(imstore->mask()->shape(), imstore->mask()->coordinates(),"tempPB.Im");
          temppb.copyData(*(imstore->mask()));
          temppb.defineRegion("mask0", outreg, RegionHandler::Masks, True);
          temppb.setDefaultMask("mask0");
        }
        ***/
        
      }
    //autoMask( imstore, alg, threshold, fracofpeak, resolution, resbybeam, nmask);

    // else... same options as makePBMask (put it into a helper function)
  }// end of autoMaskWithinPB

  void SDMaskHandler::printAutomaskSummary (const Array<double>& rmss, 
                                            const Array<double>& maxs, 
                                            const Array<double>& mins, 
                                            const Array<double>& mdns, 
                                            //const Vector<Float>& maskthreshold, 
                                            const Matrix<float>& maskthreshold, 
                                            //const Vector<String>& thresholdtype, 
                                            const Matrix<std::string>& thresholdtype,
                                            //const Vector<Bool>& chanflag, 
                                            const Vector<bool>& chanflag, 
                                            //const Vector<Bool>& /* zeroChanMask */,
                                            const Matrix<bool>& /* zeroChanMask */,
                                            //const Vector<uInt>& nreg, 
                                            const Matrix<unsigned int>& nreg, 
                                            //const Vector<uInt>& npruned,
                                            const Matrix<unsigned int>& npruned,
                                            //const Vector<uInt>& ngrowreg,
                                            const Matrix<unsigned int>& ngrowreg,
                                            //const Vector<uInt>& ngrowpruned,
                                            const Matrix<unsigned int>& ngrowpruned,
                                            //const Vector<Float>& negmaskpixs, 
                                            const Matrix<float>& negmaskpixs, 
                                            const Record& miscSummaryInfo) 

  {
    LogIO os( LogOrigin("SDMaskHandler","printAutomaskSummary",WHERE) );
   
    // miscSummaryInfo currently contains sidelobe level and pruneregionsize
    // but these won't be printed out here now (these are printed out in the beginning). 
    // or alll the arguments maybe packed into record...
    float sidelobelevel;
    miscSummaryInfo.get("sidelobelevel", sidelobelevel); 
    float prunesize;
    miscSummaryInfo.get("pruneregionsize", prunesize);

    os << LogIO::NORMAL <<"========== automask summary ==========" << LogIO::POST;  
    os << LogIO::NORMAL <<"chan masking? median   RMS"<<"         "
                        <<"peak   thresh_type   thresh_value   "
                        <<"N_reg N_pruned N_grow N_grow_pruned N_neg_pix"<<LogIO::POST;

    //use maskthreshold shape to find npol and nchan. Maskthreshold(npol, nchan)
    int npol = maskthreshold.nrow();
    int nchan = maskthreshold.ncolumn(); 
    os << LogIO::DEBUG1 << "npol="<<npol<< " nchan="<<nchan<<LogIO::POST;
    IPosition statshp = rmss.shape();
    // Note: stats record collapse the axis with 1
    os<<LogIO::DEBUG1 <<"rmss shape="<< casacore::ValueToString(statshp) <<LogIO::POST;
    // For the historical reason it is called chanidx but it is an index for a single plane stats
    IPosition chanidx = statshp;
    //uInt ndim = rmss.ndim();

    //Int nchan = maskthreshold.nelements(); 
    for (unsigned int ich = 0; ich < (unsigned int) nchan; ich++) {
      if (chanidx.nelements()==1 ) {
          chanidx(0) = ich;
        }
      else if(chanidx.nelements()==2) {
          // to include stats in all stokes in a single line
          chanidx(1) = ich;
	  chanidx(0) =0;
      }
        Vector<double> peaks(npol);
        for (unsigned int ipol = 0; ipol < (unsigned int) npol; ipol++) {
        //Double peak = abs(maxs(chanidx))> abs( mins(chanidx))? maxs(chanidx): mins(chanidx);
          if (npol!=1) {
            chanidx(0) = ipol;
          }
          peaks(ipol) = abs(maxs(chanidx))> abs( mins(chanidx))? maxs(chanidx): mins(chanidx);
          //os << LogIO::DEBUG1 << "chanidx="<<chanidx<< " peaks("<<ipol<<")="<<peaks(ipol)<<LogIO::POST;
          
        }
        std::string peakStr = npol==1? casacore::ValueToString(peaks(0)):casacore::ValueToString(peaks);
        // only tested for single pol (normally stokes I)
        std::string domasking = chanflag(ich)==0? "T":"F";
        //String domasking = zeroChanMask[ich]==1? "F":"T";
        std::string mdnsStr, rmssStr, maskthresholdStr;
        std::string Nreg, Npruned, Ngrowreg, NgrowPruned, Nnegpix;
        std::string NAstr("--");
      
        //if masking is skipped median, rms, thresholdvalue are
        //set to ---
        if (domasking=="F") {
          mdnsStr=NAstr;
          rmssStr=NAstr;
          maskthresholdStr=NAstr;
        }
        else {
          //mdnsStr=casacore::ValueToString(mdns(chanidx));
          //rmssStr=casacore::ValueToString(rmss(chanidx));
          //maskthresholdStr=casacore::ValueToString(maskthreshold[ich]);
          //reset pol axis of chanidx
          IPosition trc = chanidx;
          if (npol > 1) {
            chanidx(0)=0;
            trc(0)=npol-1;
          }

          os<<LogIO::DEBUG1<<" mdns.shape="<<mdns.shape()<<"chanidx="<<chanidx<<" trc="<<trc<<LogIO::POST;
          if (chanidx.nelements()==1) {
            if (nchan==1) {
              mdnsStr=casacore::ValueToString(mdns);
              rmssStr=casacore::ValueToString(rmss);
            }
            else {
              mdnsStr=casacore::ValueToString(mdns(chanidx));
              rmssStr=casacore::ValueToString(rmss(chanidx));
            } 
          }
          else {
            Matrix<double> mdnsChan=mdns(chanidx, trc);
            Matrix<double> rmssChan=rmss(chanidx, trc);
            //mdnsStr=casacore::ValueToString(mdns(chanidx,trc));
            //rmssStr=casacore::ValueToString(rmss(chanidx,trc));
            mdnsStr=casacore::ValueToString(mdnsChan.column(0));
            rmssStr=casacore::ValueToString(rmssChan.column(0));
          }
          Vector<float> maskthreshvec = maskthreshold.column(ich); 
          if (maskthreshvec.nelements()==1) {
            maskthresholdStr=casacore::ValueToString(maskthreshvec(0));
          }
          else {
            maskthresholdStr=casacore::ValueToString(maskthreshvec);
          }
        }

      if (!nreg.nelements()) {
        Nreg = NAstr;
      }
      else {
        //Nreg = casacore::ValueToString(nreg[ich]);
        Vector<unsigned int> nregvec = nreg.column(ich);  
        if (nregvec.nelements()==1) {
          Nreg = casacore::ValueToString(nregvec(0));
        }
        else {
          Nreg = casacore::ValueToString(nregvec);
        }
      }
      if (!npruned.nelements()) {
        Npruned = NAstr;
      }
      else {
        //Npruned = casacore::ValueToString(npruned[ich]);
        Vector<unsigned int> nprunedvec = npruned.column(ich);  
        if (nprunedvec.nelements()==1) {
          Npruned = casacore::ValueToString(nprunedvec(0));
        }
        else {
          Npruned = casacore::ValueToString(nprunedvec);
        }
      }
      if (!ngrowreg.nelements()) {
        Ngrowreg = NAstr;
      }
      else {
        //Ngrowreg = casacore::ValueToString(ngrowreg[ich]);
        Vector<unsigned int> ngrowregvec = ngrowreg.column(ich);
        if (ngrowregvec.nelements()==1) {
          Ngrowreg = casacore::ValueToString(ngrowregvec(0));
        }
        else {
          Ngrowreg = casacore::ValueToString(ngrowreg.column(ich));
        }
      }
      if (!ngrowpruned.nelements()) {
        NgrowPruned = NAstr;
      }
      else {
        //NgrowPruned = casacore::ValueToString(ngrowpruned[ich]);
        Vector<unsigned int> ngrowprunedvec=ngrowpruned.column(ich);
        if (ngrowprunedvec.nelements()==1) {
          NgrowPruned = casacore::ValueToString(ngrowprunedvec(0));
        }
        else {
          NgrowPruned = casacore::ValueToString(ngrowprunedvec);
        }
      }
      if (!negmaskpixs.nelements()) {
        Nnegpix = NAstr;
      }
      else {
        //Nnegpix = casacore::ValueToString(negmaskpixs[ich]);
        Vector<float> negmaskpixsvec=negmaskpixs.column(ich);
        if (negmaskpixsvec.nelements()==1) {
          Nnegpix = casacore::ValueToString(negmaskpixsvec(0));
        }
        else {
          Nnegpix = casacore::ValueToString(negmaskpixsvec);
        }
      }
      Vector<std::string> threshtypevec=thresholdtype.column(ich);
      std::string threshtypeStr;
      if (threshtypevec.nelements()==1) {
        threshtypeStr=threshtypevec(0); 
      }
      else {
        threshtypeStr=casacore::ValueToString(threshtypevec);
      }
 
      os << LogIO::NORMAL << "[C" << ich << "] " 
                          << domasking << "        " 
                          //<< mdns(chanidx) << "  "
                          //<< rmss(chanidx) << "  " 
                          << mdnsStr << "  "
                          << rmssStr << "  " 
                          << peakStr << "  " 
                          << threshtypeStr << "  " 
                          //<< maskthreshold[ich] << "        "
                          << maskthresholdStr << "        "
                          << Nreg << "  " 
                          << Npruned << "  "
                          << Ngrowreg << "  "
                          << NgrowPruned << "  "
                          << Nnegpix 
                          << LogIO::POST;
    }
    os << LogIO::NORMAL <<"========== END of automask summary ==========" << LogIO::POST;  
  }

  void SDMaskHandler::setPBMaskLevel (const float pbmasklevel) {
    itsPBMaskLevel = pbmasklevel;
  } 
  
  float SDMaskHandler::getPBMaskLevel() {
    return itsPBMaskLevel;
  }
     
} //# NAMESPACE CASA - END
