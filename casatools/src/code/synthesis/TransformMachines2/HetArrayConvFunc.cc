#include <string>
#include <cstdint>
#include <memory>
//# HetArrayConvFunc.cc: Implementation for HetArrayConvFunc
//# Copyright (C) 2008-2016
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/measures/Measures/MeasTable.h>
#include <casacore/scimath/Mathematics/MathFunc.h>
#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/CompositeNumber.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Images/TempImage.h>
#include <imageanalysis/Utilities/SpectralImageUtil.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/Lattices/SubLattice.h>
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/Lattices/LatticeConcat.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>


#include <casacore/ms/MeasurementSets/MSColumns.h>

#include <msvis/MSVis/VisBuffer2.h>

#include <synthesis/TransformMachines2/Utils.h>
#include <synthesis/TransformMachines/PBMath1DAiry.h>
#include <synthesis/TransformMachines/PBMath1DNumeric.h>
#include <synthesis/TransformMachines/PBMath2DImage.h>
#include <synthesis/TransformMachines/PBMath.h>
#include <synthesis/TransformMachines2/HetArrayConvFunc.h>
#include <synthesis/MeasurementEquations/VPManager.h>

#include <casacore/casa/OS/Timer.h>
#include <iomanip>


using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

namespace refim {

using namespace casacore;
using namespace casa;
using namespace casacore;
using namespace casa::refim;


  HetArrayConvFunc::HetArrayConvFunc() : convFunctionMap_p(0), nDefined_p(0),msId_p(-1), actualConvIndex_p(-1), vpTable_p("")
{
    calcFluxScale_p=true;
    init(PBMathInterface::AIRY);
}

HetArrayConvFunc::HetArrayConvFunc(const PBMathInterface::PBClass typeToUse, const std::string vpTable):
    convFunctionMap_p(0), nDefined_p(0), msId_p(-1), actualConvIndex_p(-1), vpTable_p(vpTable)
{
    calcFluxScale_p=true;
    init(typeToUse);

}

HetArrayConvFunc::HetArrayConvFunc(const RecordInterface& rec, bool calcFluxneeded):convFunctionMap_p(0), nDefined_p(0), msId_p(-1), actualConvIndex_p(-1) {
    std::string err;
    fromRecord(err, rec, calcFluxneeded);
}

HetArrayConvFunc::~HetArrayConvFunc() {
    //
}

void HetArrayConvFunc::init(const PBMathInterface::PBClass typeTouse) {
    doneMainConv_p=false;
    filledFluxScale_p=false;
    pbClass_p=typeTouse;
}



void HetArrayConvFunc::findAntennaSizes(const vi::VisBuffer2& vb) {

      if(msId_p != vb.msId()) {
        msId_p=vb.msId();
        //MSColumns mscol(vb.ms());
        const MSAntennaColumns& ac=vb.subtableColumns().antenna();
        antIndexToDiamIndex_p.resize(ac.nrow());
        antIndexToDiamIndex_p.set(-1);
        int diamIndex=antDiam2IndexMap_p.size( );
        Vector<double> dishDiam=ac.dishDiameter().getColumn();
        Vector<std::string>dishName=ac.name().getColumn();
        std::string telescop=vb.subtableColumns().observation().telescopeName()(0);
        PBMath::CommonPB whichPB;
        if(pbClass_p==PBMathInterface::COMMONPB) {
            std::string band;
            std::string commonPBName;
            // This frequency is ONLY required to determine which PB model to use:
            // The VLA, the ATNF, and WSRT have frequency - dependent PB models
            Quantity freq( vb.subtableColumns().spectralWindow().refFrequency()(0), "Hz");


            PBMath::whichCommonPBtoUse( telescop, freq, band, whichPB, commonPBName );
            //Revert to using AIRY for unknown common telescope
            if(whichPB==PBMath::UNKNOWN)
                pbClass_p=PBMathInterface::AIRY;

        }
        if(pbClass_p== PBMathInterface::AIRY) {
	  LogIO os;
	os << LogOrigin("HetArrConvFunc", "findAntennaSizes")  << LogIO::NORMAL;
            ////////We'll be using dish diameter as key
            for (unsigned int k=0; k < dishDiam.nelements(); ++k) {
                if( (diamIndex !=0) && antDiam2IndexMap_p.find(casacore::ValueToString(dishDiam(k))) != antDiam2IndexMap_p.end( ) ) {
                    antIndexToDiamIndex_p(k)=antDiam2IndexMap_p[casacore::ValueToString(dishDiam(k))];
                }
                else {
                    if(dishDiam[k] > 0.0) { //there may be stations with no dish on
                        antDiam2IndexMap_p.insert(std::pair<std::string, int>(casacore::ValueToString(dishDiam(k)), diamIndex));
                        antIndexToDiamIndex_p(k)=diamIndex;
                        antMath_p.resize(diamIndex+1);
                        if(pbClass_p== PBMathInterface::AIRY) {
			  //ALMA ratio of blockage to dish
                            Quantity qdiam= Quantity (dishDiam(k),"m");	
                            Quantity blockDiam= Quantity(dishDiam(k)/12.0*.75, "m");
			    Quantity support=Quantity(150, "arcsec");
                            ///For ALMA 12m dish it is effectively 10.7 m according to Todd Hunter
                            ///@ 2011-12-06
                            if((vb.subtableColumns().observation().telescopeName()(0) =="ALMA") || (vb.subtableColumns().observation().telescopeName()(0) =="ACA")){
			      Quantity fov(max(nx_p*dc_p.increment()(0), ny_p*dc_p.increment()(1)), dc_p.worldAxisUnits()(0));
			      if((abs(dishDiam[k] - 12.0) < 0.5)) {
				qdiam= Quantity(10.7, "m");
				blockDiam= Quantity(0.75, "m");
				support=Quantity(max(150.0, fov.getValue("arcsec")/5.0), "arcsec");
                                
			      }
			      else{
                                //2017 the ACA dishes are best represented by 6.25m:
                               
				qdiam= Quantity(6.25,"m");
				blockDiam = Quantity(0.75,"m");
				support=Quantity(max(300.0,fov.getValue("arcsec")/3.0) , "arcsec");
			      }
			    }
			     os << "Overriding PB with Airy of diam,blockage="<<qdiam<<","<<blockDiam<<" starting with antenna "<<k<<LogIO::POST; 
			    
			
		    

			antMath_p[diamIndex].reset(new PBMath1DAiry(qdiam, blockDiam,
							  support,
							  Quantity(100.0,"GHz")));
			}

		

                        //////Will no longer support this
                        /*else if(pbClass_p== PBMathInterface::IMAGE){
                          //Get the image name by calling code for the antenna name and array name
                          //For now hard wired to ALMA as this part of the code will not be accessed for non-ALMA
                          //see Imager::setMosaicFTMachine
                          // When ready to generalize then code that calls with telescope name, antenna name
                          //(via vb.msColumns) and/or diameter and frequency via vb.frequency (indexing will need to
                          //be upgraded to account for frequency too) should be done to return the
                          //right voltage pattern image.
                          String vpImageName="";
                          if (abs(dishDiam[k]-7.0) < 1.0)
                        Aipsrc::find(vpImageName, "alma.vp.7m", "");
                          else
                        Aipsrc::find(vpImageName, "alma.vp.12m", "") ;
                          //cerr << "first vpImagename " << vpImageName  << endl;
                          if(vpImageName==""){
                        String beamPath;
                        if(!MeasTable::AntennaResponsesPath(beamPath, "ALMA")){
                          throw(AipsError("Alma beam images requested cannot be found "));
                        }
                        else{
                          beamPath=beamPath.before(String("AntennaResponses"));
                          vpImageName= (abs(dishDiam[k]-7.0) < 1.0) ? beamPath
                            +String("/ALMA_AIRY_7M.VP") :
                            beamPath+String("/ALMA_AIRY_12M.VP");
                        }


                          }
                          //cerr << "Using the image VPs " << vpImageName << endl;
                          if(Table::isReadable(vpImageName))
                        antMath_p[diamIndex]=new PBMath2DImage(PagedImage<Complex>(vpImageName));
                          else
                        throw(AipsError(String("Cannot find voltage pattern image ") + vpImageName));
                        }
                        else{

                          throw(AipsError("Do not  deal with non airy dishes or images of VP yet "));
                        }
                        */
                        ++diamIndex;
	    
		    }

		}
	    }

	}
        else if(pbClass_p== PBMathInterface::IMAGE) {

            VPManager *vpman=VPManager::Instance();
            if(vpTable_p != std::string(""))
                vpman->loadfromtable(vpTable_p);
            ///else it is already loaded in the static object
            Vector<Record> recs;
            Vector<Vector<std::string> > antnames;

            if(vpman->imagepbinfo(antnames, recs)) {
                Vector<bool> dishDefined(dishName.nelements(), false);
                int nbeams=antnames.nelements();
                ///will be keying on file image file name here
                for (unsigned int k=0; k < dishDiam.nelements(); ++k) {
                    std::string key;
                    bool beamDone=false;
                    int recordToUse=0;
                    for (int j =0; j < nbeams; ++j) {
                        key=recs[j].isDefined("realimage") ? recs[j].asString("realimage") : recs[j].asString("compleximage");
                        if(antnames[j][0]=="*" || anyEQ(dishName[k], antnames[j])) {
                            dishDefined[k]=true;
                            recordToUse=j;

                            if((diamIndex !=0) && antDiam2IndexMap_p.find(key) != antDiam2IndexMap_p.end( )) {
                                antIndexToDiamIndex_p(k)=antDiam2IndexMap_p[key];
                                beamDone=true;
                            }
                        }
                    }
                    if(!beamDone && dishDefined[k]) {
                        key=recs[recordToUse].isDefined("realimage") ? recs[recordToUse].asString("realimage") : recs[recordToUse].asString("compleximage");
                        antDiam2IndexMap_p.insert(std::pair<std::string, int>(key, diamIndex));
                        antIndexToDiamIndex_p(k)=diamIndex;
                        antMath_p.resize(diamIndex+1);
                        if(recs[recordToUse].isDefined("realimage") && recs[recordToUse].isDefined("imagimage")) {
			  //PagedImage<Float> realim(recs[recordToUse].asString("realimage"));
			  // PagedImage<Float> imagim(recs[recordToUse].asString("imagim"));
                          //  antMath_p[diamIndex]=new PBMath2DImage(realim, imagim);

                          if(!Table::isReadable(recs[recordToUse].asString("realimage")))
			    throw(AipsError("real part of VP "+recs[recordToUse].asString("realimage")+ " is not readable"));
                          PagedImage<float> realim(recs[recordToUse].asString("realimage"));
                          std::shared_ptr<ImageInterface<float> >imagim;
                          if(recs[recordToUse].asString("imagimage").size()==0){
                            imagim.reset(new TempImage<float>(realim.shape(), realim.coordinates()));
                            imagim->set(0.0);
                          }
                          else{
                            if(!Table::isReadable(recs[recordToUse].asString("imagimage")))
			      throw(AipsError("Imaginary part of VP "+recs[recordToUse].asString("imagimage")+ " is not readable"));
                            imagim.reset(new PagedImage<float> (recs[recordToUse].asString("imagimage")));
                          }
                            antMath_p[diamIndex].reset(new PBMath2DImage(realim, *imagim));

                        }
                        else {
			  //antMath_p[diamIndex]=new PBMath2DImage(PagedImage<Complex>(recs[recordToUse].asString("compleximage")));
			  
			   if(!Table::isReadable(recs[recordToUse].asString("compleximage")))
			     throw(AipsError("complex image of VP "+recs[recordToUse].asString("compleximage")+ " is not readable"));
			   antMath_p[diamIndex].reset(new PBMath2DImage(PagedImage<Complex>(recs[recordToUse].asString("compleximage"))));
			 
                        }
                        ++diamIndex;
                    }
                }
                if(!allTrue(dishDefined)) {
                    //cerr << "dishDefined " << dishDefined << endl;
                    throw(AipsError("Some Antennas in the MS did not have a VP defined"));
                }
            }
            else {
                throw(AipsError("Mosaic does not support non-image voltage patterns yet"));
            }

            //Get rid of the static class
            vpman->reset();
        }
	else if(vpTable_p != std::string("")){
	  ////When we get vpmanager to give beams on antenna name we
	  //should change this key to antenna name and loop over all antenna names
      if((diamIndex !=0) && antDiam2IndexMap_p.find(telescop+"_"+std::string(casacore::ValueToString(dishDiam(0)))) != antDiam2IndexMap_p.end( ) ) {
	    antIndexToDiamIndex_p.set(antDiam2IndexMap_p[telescop+"_"+std::string(casacore::ValueToString(dishDiam(0)))]);
	  }
	  else{
		 antDiam2IndexMap_p.insert(std::pair<std::string, int>(telescop+"_"+std::string(casacore::ValueToString(dishDiam(0))), diamIndex));
		 antIndexToDiamIndex_p.set(diamIndex);
	     VPManager *vpman=VPManager::Instance();
	     vpman->loadfromtable(vpTable_p);
	     Record rec;
	     vpman->getvp(rec, telescop);
	     antMath_p.resize(diamIndex+1);
	     antMath_p[diamIndex].reset(PBMath::pbMathInterfaceFromRecord(rec));
	     vpman->reset();
	  }
	  
	}
        else if(pbClass_p==PBMathInterface::COMMONPB) {
            //cerr << "Doing the commonPB thing" << endl;
            ///Have to use telescop part as string as in multims case different
            //telescopes may have same dish size but different commonpb
            // VLA and EVLA for e.g.
            if((diamIndex !=0) && antDiam2IndexMap_p.find(telescop+"_"+std::string(casacore::ValueToString(dishDiam(0)))) != antDiam2IndexMap_p.end( )) {
                antIndexToDiamIndex_p.set(antDiam2IndexMap_p[telescop+"_"+std::string(casacore::ValueToString(dishDiam(0)))]);
            }
            else {
                antDiam2IndexMap_p.insert(std::pair<std::string, int>(telescop+"_"+std::string(casacore::ValueToString(dishDiam(0))), diamIndex));
                antIndexToDiamIndex_p.set(diamIndex);
                antMath_p.resize(diamIndex+1);
                antMath_p[diamIndex].reset(PBMath::pbMathInterfaceForCommonPB(whichPB, true));
            }
        }
        else {

            throw(AipsError("Mosaic  supports image based or Airy voltage patterns or known common pb   for now"));

        }

        //cerr << "antIndexTodiamIndex " << antIndexToDiamIndex_p << endl;
    }





}

void  HetArrayConvFunc::reset() {
    doneMainConv_p=false;
    convFunctions_p.resize(0, true);
    convWeights_p.resize(0, true);
    convSizes_p.resize(0, true);
    convSupportBlock_p.resize(0, true);
    convFunctionMap_p.resize(0);
    vbConvIndex_p.clear();
    ft_p=FFT2D(true);
}



void HetArrayConvFunc::findConvFunction(const ImageInterface<Complex>& iimage,
                                        const vi::VisBuffer2& vb,
                                        const int& convSamp, const Vector<double>& visFreq,
                                        Array<Complex>& convFunc,
                                        Array<Complex>& weightConvFunc,
                                        Vector<int>& convsize,
                                        Vector<int>& convSupport,
                                        Vector<int>& convFuncPolMap,
                                        Vector<int>& convFuncChanMap,
                                        Vector<int>& convFuncRowMap, bool getConjConvFunc,
					const MVDirection& extraShift, const bool useExtraShift)
{

    storeImageParams(iimage,vb);
    convFuncChanMap.resize(vb.nChannels());
    Vector<double> beamFreqs;
    findUsefulChannels(convFuncChanMap, beamFreqs, vb, visFreq);
    int nBeamChans=beamFreqs.nelements();
    /////For now not doing beam rotation or squints but to be enabled easily
    convFuncPolMap.resize(vb.nCorrelations());
    int nBeamPols=1;
    convFuncPolMap.set(0);
    findAntennaSizes(vb);
    unsigned int ndish=antMath_p.nelements();
    if(ndish==0)
        throw(AipsError("Don't have dishsize"));
    int ndishpair;
    if(ndish==1)
        ndishpair=1;
    else
        ndishpair=factorial(ndish)/factorial(ndish-2)/2 + ndish;

    convFunc.resize();
    weightConvFunc.resize();
    convFuncRowMap.resize();
    convsize.resize();
    convSupport.resize();

    int isCached=checkPBOfField(vb, convFuncRowMap, extraShift, useExtraShift);
    //cout << "isCached " << isCached <<  endl;
    if(isCached==1 && (convFuncRowMap.shape()[0]==(ssize_t)vb.nRows())) {
        /*convFunc.reference(convFunc_p);
        weightConvFunc.reference(weightConvFunc_p);
        convsize=*convSizes_p[actualConvIndex_p];
        convSupport=convSupport_p;
         return;
        */
    }
    else if(isCached ==2) {
        convFunc.resize();
        weightConvFunc.resize();
        convsize.resize();
        convSupport.resize();
        convFuncRowMap.resize();
        return;

    }
    /////TESTOO elkey
    std::string elkey=casacore::ValueToString(vb.msId())+"_"+casacore::ValueToString(vb.spectralWindows()[0])+"_"+casacore::ValueToString(visFreq.nelements());

    /////////////////
    actualConvIndex_p=convIndex(vb, visFreq.nelements());
    //cerr << "actual conv index " << actualConvIndex_p << " doneMainconv " << doneMainConv_p << endl;
    if(doneMainConv_p.shape()[0] < (actualConvIndex_p+1)) {
        //cerr << "resizing DONEMAIN " <<   doneMainConv_p.shape()[0] << endl;
        doneMainConv_p.resize(actualConvIndex_p+1, true);
        doneMainConv_p[actualConvIndex_p]=false;
        convFunctions_p.resize(actualConvIndex_p+1);
        convFunctions_p[actualConvIndex_p]=nullptr;
    }
    ///// In multi ms mode ndishpair may change when meeting a new ms
    //// redo the calculation then
    if(msId_p != vb.msId())//doneMainConv_p[actualConvIndex_p] && ((convSupport_p.nelements() != uInt(ndishpair)) || convFunctions_p[actualConvIndex_p]->shape()[3] != nBeamChans))
    {
        doneMainConv_p[actualConvIndex_p]=false;
        //cerr << "invalidating doneMainConv " <<  convFunctions_p[actualConvIndex_p]->shape()[3] << " =? " << nBeamChans << " convsupp " << convSupport_p.nelements() << endl;
    }

    ////Trap for cases when the selection seem to have changed
    if(doneMainConv_p[actualConvIndex_p]){
      if(nBeamChans > (*convFunctions_p[actualConvIndex_p]).shape()[3])
	doneMainConv_p[actualConvIndex_p]=false;
      
    }



    
    // Get the coordinate system
    CoordinateSystem coords(iimage.coordinates());
    int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
    AlwaysAssert(directionIndex>=0, AipsError);
    // Set up the convolution function.
    int nx=nx_p;
    int ny=ny_p;
    int support=max(nx_p, ny_p)/10;
    int convSampling=1;
    if(!doneMainConv_p[actualConvIndex_p]) {
        for (unsigned int ii=0; ii < ndish; ++ii) {
            support=max((antMath_p[ii])->support(coords), support);
        }
	
        support=int(min(float(support), max(float(nx_p), float(ny_p)))*2.0)/2;
        convSize_p=support*convSampling;
        // Make this a nice composite number, to speed up FFTs
        CompositeNumber cn(static_cast<unsigned int>(convSize_p*2.0));
        convSize_p  = cn.nextLargerEven(int(convSize_p));
        convSize_p=(convSize_p/16)*16;  // need it to be divisible by 8 in places
	
    }


    DirectionCoordinate dc=dc_p;
    //where in the image in pixels is this pointing
    Vector<double> pixFieldDir(2);
    if(doneMainConv_p.shape()[0] < (actualConvIndex_p+1)) {
        //cerr << "resizing DONEMAIN " <<   doneMainConv_p.shape()[0] << endl;
        doneMainConv_p.resize(actualConvIndex_p+1, true);
        doneMainConv_p[actualConvIndex_p]=false;
    }
    //no need to call toPix here as its been done already above in checkOFPB
    //thus the values are still current.
    pixFieldDir=thePix_p;
    //toPix(pixFieldDir, vb);
    MDirection fieldDir=direction1_p;
    //shift from center
    pixFieldDir(0)=pixFieldDir(0)- double(nx / 2);
    pixFieldDir(1)=pixFieldDir(1)- double(ny / 2);
    //phase gradient per pixel to apply
    pixFieldDir(0)=-pixFieldDir(0)*2.0*M_PI/double(nx)/double(convSamp);
    pixFieldDir(1)=-pixFieldDir(1)*2.0*M_PI/double(ny)/double(convSamp);

  
    if(!doneMainConv_p[actualConvIndex_p]) {
      //cerr << "doneMainConv_p " << actualConvIndex_p << endl;

        Vector<double> sampling;
	
        sampling = dc.increment();
	sampling*=double(convSampling);
	sampling(0)*=double(nx)/double(convSize_p);
	sampling(1)*=double(ny)/double(convSize_p);
        dc.setIncrement(sampling);

        Vector<double> unitVec(2);
        unitVec=convSize_p/2;
        dc.setReferencePixel(unitVec);
        //make sure we are using the same units
        fieldDir.set(dc.worldAxisUnits()(0));
        dc.setReferenceValue(fieldDir.getAngle().getValue());
        coords.replaceCoordinate(dc, directionIndex);
	int spind=coords.findCoordinate(Coordinate::SPECTRAL);
        SpectralCoordinate spCoord=coords.spectralCoordinate(spind);
        spCoord.setReferencePixel(Vector<double>(1,0.0));
        spCoord.setReferenceValue(Vector<double>(1, beamFreqs(0)));
        if(beamFreqs.nelements() >1)
	  spCoord.setIncrement(Vector<double>(1, beamFreqs(1)-beamFreqs(0)));
	//cerr << "spcoord " ;
	//spCoord.print(std::cerr);
        coords.replaceCoordinate(spCoord, spind);
	CoordinateSystem conjCoord=coords;
	double centerFreq=SpectralImageUtil::worldFreq(csys_p, 0.0);
	SpectralCoordinate conjSpCoord=spCoord;
		//cerr << "centreFreq " << centerFreq << " beamFreqs " << beamFreqs(0) << "  " << beamFreqs(1) << endl;
	conjSpCoord.setReferenceValue(Vector<double>(1,SynthesisUtils::conjFreq(beamFreqs[0], centerFreq)));
	///Increment should go in the reverse direction
	////Do a tabular spectral coordinate for more than 1 channel 
	if(beamFreqs.nelements() >1){
	  Vector<double> conjFreqs(beamFreqs.nelements());
	  for (unsigned int kk=0; kk< beamFreqs.nelements(); ++kk){
	    //conjFreqs[kk]=sqrt(2*centerFreq*centerFreq-beamFreqs(kk)*beamFreqs(kk));
	    conjFreqs[kk]=SynthesisUtils::conjFreq(beamFreqs[kk], centerFreq);
	  }
	  conjSpCoord=SpectralCoordinate(spCoord.frequencySystem(), conjFreqs, spCoord.restFrequency());
	  //conjSpCoord.setIncrement(Vector<Double>(1, beamFreqs(0)-beamFreqs(1)));
	}
	conjCoord.replaceCoordinate(conjSpCoord, spind);
        IPosition pbShape(4, convSize_p, convSize_p, 1, nBeamChans);
        //TempImage<Complex> twoDPB(pbShape, coords);
	
	
        TempLattice<Complex> convFuncTemp(TiledShape(IPosition(5, convSize_p/4, convSize_p/4, nBeamPols, nBeamChans, ndishpair), IPosition(5, convSize_p/4, convSize_p/4, 1, 1, 1)), 0);
        TempLattice<Complex> weightConvFuncTemp(TiledShape(IPosition(5, convSize_p/4, convSize_p/4, nBeamPols, nBeamChans, ndishpair), IPosition(5, convSize_p/4, convSize_p/4, 1, 1, 1)), 0);
        //convFunc_p.resize(IPosition(5, convSize_p, convSize_p, nBeamPols, nBeamChans, ndishpair));

        // convFunc_p=0.0;
        //weightConvFunc_p.resize(IPosition(5, convSize_p, convSize_p, nBeamPols, nBeamChans, ndishpair));
        //weightConvFunc_p=0.0;
        IPosition begin(5, 0, 0, 0, 0, 0);
        IPosition end(5, convFuncTemp.shape()[0]-1,  convFuncTemp.shape()[1]-1, nBeamPols-1, nBeamChans-1, 0);
        //FFTServer<Float, Complex> fft(IPosition(2, convSize_p, convSize_p));
        //TempImage<Complex> pBScreen(TiledShape(pbShape, IPosition(4, convSize_p, convSize_p, 1, 1)), coords, 0);
        //TempImage<Complex> pB2Screen(TiledShape(pbShape, IPosition(4, convSize_p, convSize_p, 1, 1)), coords, 0);
        long memtot=HostInfo::memoryFree();
        double memtobeused= double(memtot)*1024.0;
        if(memtot <= 2000000)
            memtobeused=0.0;
        TempImage<Complex> pBScreen(TiledShape(pbShape), coords, memtobeused/2.2);
		
        TempImage<Complex> pB2Screen(TiledShape(pbShape), ((nchan_p==1) && getConjConvFunc) ?conjCoord : coords  , memtobeused/2.2);
        IPosition start(4, 0, 0, 0, 0);
        convSupport_p.resize(ndishpair);
	//////////////////
	/*Double wtime0=0.0;
	Double wtime1=0.0;
	Double wtime2=0.0;
	wtime0=omp_get_wtime()
	*/;
	//////////////
        for (unsigned int k=0; k < ndish; ++k) {

            for (unsigned int j =k ; j < ndish; ++j) {
                //Timer tim;
                //Matrix<Complex> screen(convSize_p, convSize_p);
                //screen=1.0;
                //pBScreen.putSlice(screen, start);
                //cerr << "k " << k << " shape " << pBScreen.shape() <<  " direction1 " << direction1_p << " direction2 " << direction2_p << endl;

                //pBScreen.set(Complex(1.0, 0.0));
                //one antenna
		antMath_p[k]->setBandOrFeedName(bandName_p);
		antMath_p[j]->setBandOrFeedName(bandName_p);
                IPosition blcin(4, 0, 0, 0, 0);
                IPosition trcin(4, convSize_p-1, convSize_p-1, 0, 0);
                for (int kk=0; kk < nBeamChans; ++kk) {
                    blcin[3]=kk;
                    trcin[3]=kk;
      		    //wtime0=omp_get_wtime();
                    Slicer slin(blcin, trcin, Slicer::endIsLast);
                    SubImage<Complex> subim(pBScreen, slin, true);
                    subim.set(Complex(1.0, 0.0));
                    (antMath_p[k])->applyVP(subim, subim, direction1_p);

                    //Then the other
                    (antMath_p[j])->applyVP(subim, subim, direction2_p);
                    //tim.show("After Apply ");
                    //tim.mark();
                    //pB2Screen.set(Complex(1.0,0.0));
                    SubImage<Complex> subim2(pB2Screen, slin, true);
					subim2.set(Complex(1.0,0.0));
                    
					if(nchan_p >1 || !getConjConvFunc){
						//one antenna
						(antMath_p[k])->applyPB(subim2, subim2, direction1_p);
						//Then the other
						(antMath_p[j])->applyPB(subim2, subim2, direction2_p);
					}
					else{
						//direct frequency PB
						//cerr << "orig coords " << subim.coordinates().toWorld(IPosition(4,0,0,0,0)) << " conj coords " <<  subim2.coordinates().toWorld(IPosition(4,0,0,0,0)) << endl;
						//cerr << "incr " << subim.coordinates().increment() << "   " << subim2.coordinates().increment() << endl;
						subim2.copyData(subim);
						//Now do the conjugate freq multiplication
						(antMath_p[k])->applyVP(subim2, subim2, direction1_p);

						//Then the other
						(antMath_p[j])->applyVP(subim2, subim2, direction2_p);
						
						/*
						//one antenna
						(antMath_p[k])->applyPB(subim2, subim2, direction1_p);
						//Then the other
						(antMath_p[j])->applyPB(subim2, subim2, direction2_p);
						*/
					}
                    //tim.show("After Apply2 ");
                    //tim.mark();
					//wtime1+=omp_get_wtime()-wtime0;
                    //subim.copyData((LatticeExpr<Complex>) (iif(abs(subim)> 5e-2, subim, 0)));
                    //subim2.copyData((LatticeExpr<Complex>) (iif(abs(subim2)> 25e-4, subim2, 0)));

					//wtime0=omp_get_wtime();

                    //make sure fft2d plan shape is the same or else recalculate it
                    auto [ftx, fty] = ft_p.getShape();
                    if(ftx >0 && fty >0 && (ftx != subim.shape()(0)) && (fty != subim.shape()(1))){
                      ft_p = FFT2D(true);
                    }

                    ft_p.c2cFFTInDouble(subim);
                    ft_p.c2cFFTInDouble(subim2);
					//ft_p.c2cFFT(subim);
					//ft_p.c2cFFT(subim2);
					//wtime2+=omp_get_wtime()-wtime0;
                    //  tim.show("after ffts ");


                }
		//cerr << "Apply " << wtime1 << "  fft " << wtime2 << endl;
                /*
                if(nBeamChans >1){
                  Slicer slin(blcin, trcin, Slicer::endIsLast);
                  SubImage<Complex> origPB(pBScreen, slin, false);
                  IPosition elshape= origPB.shape();
                  Matrix<Complex> i1=origPB.get(true);
                  SubImage<Complex> origPB2(pB2Screen, slin, false);
                  Matrix<Complex> i2=origPB2.get(true);
                  Int cenX=i1.shape()(0)/2;
                  Int cenY=i1.shape()(1)/2;

                  for (Int kk=0; kk < (nBeamChans-1); ++kk){
                    Double fratio=beamFreqs(kk)/beamFreqs(nBeamChans-1);
                    cerr << "fratio " << fratio << endl;
                    blcin[3]=kk;
                    trcin[3]=kk;
                    //Slicer slout(blcin, trcin, Slicer::endIsLast);
                    Matrix<Complex> o1(i1.shape(), Complex(0.0));
                    Matrix<Complex> o2(i2.shape(), Complex(0.0));
                    for (Int yy=0;  yy < i1.shape()(1); ++yy){
                      //Int nyy= (Double(yy-cenY)*fratio) + cenY;
                      Double nyy= (Double(yy-cenY)/fratio) + cenY;
                      Double cyy=ceil(nyy);
                      Double fyy= floor(nyy);
                      Int iy=nyy > fyy+0.5 ? cyy : fyy;
                      if(cyy <2*cenY && fyy >=0.0)
                 for(Int xx=0; xx < i1.shape()(0); ++ xx){
                   //Int nxx= Int(Double(xx-cenX)*fratio) + cenX;
                   Double nxx= Int(Double(xx-cenX)/fratio) + cenX;
                    Double cxx=ceil(nxx);
                    Double fxx= floor(nxx);
                    Int ix=nxx > fxx+0.5 ? cxx : fxx ;
                   if(cxx < 2*cenX && fxx >=0.0 ){
                     //Double dist=sqrt((nxx-cxx)*(nxx-cxx)+(nyy-cyy)*(nyy-cyy))/sqrt(2.0);
                     //o1(xx, yy)=float(1-dist)*i1(fxx, fyy)+ dist*i1(cxx,cyy);
                     o1(xx, yy)=i1( ix, iy);
                     //o2(xx, yy)=i2(nxx, nyy);
                     //o2(xx, yy)=float(1-dist)*i2(fxx, fyy)+ dist*i2(cxx,cyy);
                     o2(xx, yy)=i2(ix, iy);
                   }
                 }
                    }
                    pBScreen.putSlice(o1.reform(elshape), blcin);
                    pB2Screen.putSlice(o2.reform(elshape), blcin);
                  }

                }
                */

                //tim.show("after apply+apply2+masking+fft ");
                //tim.mark();
                //LatticeFFT::cfft2d(pBScreen);
                //LatticeFFT::cfft2d(pB2Screen);

                //Matrix<Complex> lala=pBScreen.get(true);
                //fft.fft0(lala, true);
                //fft.flip(lala, false, false);
                // pBScreen.put(lala.reform(IPosition(4, convSize_p, convSize_p, 1, 1)));
                //lala=pB2Screen.get(true);
                //fft.fft0(lala, true);
                //fft.flip(lala, false, false);
                //pB2Screen.put(lala.reform(IPosition(4, convSize_p, convSize_p, 1, 1)));

                //////////*****************
                /*if(0){
                  ostringstream os1;
                  os1 << "PB_field_" << Int(thePix_p[0]) << "_" << Int(thePix_p[1]) << "_antpair_" << k <<"_"<<j ;
                  PagedImage<Float> thisScreen(pbShape, coords, String(os1));
                  LatticeExpr<Float> le(abs(pBScreen));
                  thisScreen.copyData(le);
                  }*/
                ////////*****************/

                //tim.show("after FFT ");
                //tim.mark();
                int plane=0;
                for (unsigned int jj=0; jj < k; ++jj)
                    plane=plane+ndish-jj-1;
                plane=plane+j;
                begin[4]=plane;
                end[4]=plane;
                Slicer slplane(begin, end, Slicer::endIsLast);
                //cerr <<  "SHAPES " << convFunc_p(begin, end).shape() << "  " << pBScreen.get(false).shape() << " begin and end " << begin << "    " << end << endl;
                //convFunc_p(begin, end).copyMatchingPart(pBScreen.get(false));
                //weightConvFunc_p(begin, end).copyMatchingPart(pB2Screen.get(false));
                IPosition blcQ(4, pbShape(0)/8*3, pbShape(1)/8*3, 0, 0);
                IPosition trcQ(4,  blcQ[0]+ pbShape(0)/4-1, blcQ[1]+pbShape(1)/4-1 , nBeamPols-1, nBeamChans-1);

                //cerr << "blcQ " << blcQ << " trcQ " << trcQ << " pbShape " << pbShape << endl;
                Slicer slQ(blcQ, trcQ, Slicer::endIsLast);
                {
                    SubImage<Complex>  pBSSub(pBScreen, slQ, false);
                    SubLattice<Complex> cFTempSub(convFuncTemp,  slplane, true);
                    LatticeConcat<Complex> lc(4);
                    lc.setLattice(pBSSub);
                    //cerr << "SHAPES " << cFTempSub.shape() << "   " <<  lc.shape() << endl;
                    cFTempSub.copyData(lc);
                    //cFTempSub.copyData(pBScreen);
                }
                {
                    SubImage<Complex>  pB2SSub(pB2Screen, slQ, false);
                    SubLattice<Complex> cFTempSub2(weightConvFuncTemp,  slplane, true);
                    LatticeConcat<Complex> lc(4);
                    lc.setLattice(pB2SSub);
                    cFTempSub2.copyData(lc);
                    // cFTempSub2.copyData(pB2Screen);
                    //weightConvFuncTemp.putSlice(pB2Screen.get(false), begin);

                }
                //	  supportAndNormalize(plane, convSampling);
                supportAndNormalizeLatt( plane, convSampling, convFuncTemp,  weightConvFuncTemp);



                // tim.show("After search of support ");
            }

        }


        doneMainConv_p[actualConvIndex_p]=true;
	convFunctions_p.resize(actualConvIndex_p+1);
	convWeights_p.resize(actualConvIndex_p+1);
	convSupportBlock_p.resize(actualConvIndex_p+1);
	//Using conjugate change support to be larger of either
	if((nchan_p == 1) && getConjConvFunc) {
	  int conjsupp=conjSupport(beamFreqs) ;
	  if(conjsupp > max(convSupport_p)){
	    convSupport_p=conjsupp;
	  }

	}
        convFunctions_p[actualConvIndex_p].reset(new Array<Complex>());
        convWeights_p[actualConvIndex_p].reset(new Array<Complex>());
        convSupportBlock_p[actualConvIndex_p].reset(new Vector<int>());
        int newConvSize=2*(max(convSupport_p)+2)*convSampling;
        int newRealConvSize=newConvSize* int(double(convSamp)/double(convSampling));
        int lattSize=convFuncTemp.shape()(0);
        (*convSupportBlock_p[actualConvIndex_p])=convSupport_p;
        LogIO os(LogOrigin("HetArrConvFunc", "findConvFunction", WHERE));
        os << "convolution function support: " << convSupport_p<< "ELKEY " << elkey  << " actualConvInd "<< actualConvIndex_p <<  " pointer " << this << LogIO::POST;

        if(newConvSize < lattSize) {
            IPosition blc(5, (lattSize/2)-(newConvSize/2),
                          (lattSize/2)-(newConvSize/2),0,0,0);
            IPosition trc(5, (lattSize/2)+(newConvSize/2-1),
                          (lattSize/2)+(newConvSize/2-1), nBeamPols-1, nBeamChans-1,ndishpair-1);
            IPosition shp(5, newConvSize, newConvSize, nBeamPols, nBeamChans, ndishpair);

            convFunctions_p[actualConvIndex_p].reset(new Array<Complex>(IPosition(5, newRealConvSize, newRealConvSize, nBeamPols, nBeamChans, ndishpair )));
            convWeights_p[actualConvIndex_p].reset(new Array<Complex>(IPosition(5, newRealConvSize, newRealConvSize, nBeamPols, nBeamChans, ndishpair )));
            (*convFunctions_p[actualConvIndex_p])=resample(convFuncTemp.getSlice(blc,shp),double(convSamp)/double(convSampling));
            convSize_p=newRealConvSize;
            (*convWeights_p[actualConvIndex_p])=resample(weightConvFuncTemp.getSlice(blc, shp),double(convSamp)/double(convSampling));
	    //cerr << "nchan " << nchan_p << " getconj " << getConjConvFunc << endl;
       
        }
        else {
            newRealConvSize=lattSize* int(double(convSamp)/double(convSampling));
            convFunctions_p[actualConvIndex_p].reset(new Array<Complex>(IPosition(5, newRealConvSize, newRealConvSize, nBeamPols, nBeamChans, ndishpair )));
            convWeights_p[actualConvIndex_p].reset(new Array<Complex>(IPosition(5, newRealConvSize, newRealConvSize, nBeamPols, nBeamChans, ndishpair )));

            (*convFunctions_p[actualConvIndex_p])=resample(convFuncTemp.get(),  double(convSamp)/double(convSampling));
            (*convWeights_p[actualConvIndex_p])=resample(weightConvFuncTemp.get(),  double(convSamp)/double(convSampling));
            convSize_p=newRealConvSize;
        }


	if((nchan_p == 1) && getConjConvFunc) {
	  fillConjConvFunc(beamFreqs);
	  /////////////////////////TESTOOO
	  /*PagedImage<Complex> SCREEN2(TiledShape(convFunctions_p[actualConvIndex_p]->shape()), TMP, "CONJU"+casacore::String(casacore::ValueToString(actualConvIndex_p)));
	  SCREEN2.put(*convFunctionsConjFreq_p[actualConvIndex_p]  );
	  */
	  ////////////////////////
	}

        convFunc_p.resize();
        weightConvFunc_p.resize();

    }
    else {
        convSize_p=max(*convSizes_p[actualConvIndex_p]);
        convSupport_p.resize();
        convSupport_p=*convSupportBlock_p[actualConvIndex_p];
    }
    /*
    rowMap.resize(vb.nRow());
    for (Int k=0; k < vb.nRow(); ++k){
      //plane of convfunc that match this pair of antennas
      rowMap(k)=antIndexToDiamIndex_p(vb.antenna1()(k))*ndish+
    antIndexToDiamIndex_p(vb.antenna2()(k));

    }
    */
    ////////////////TESTOOO
    //		 CoordinateSystem TMP = coords;
    //	  CoordinateUtil::addLinearAxes(TMP, Vector<String>(1,"gulu"), IPosition(1,nBeamChans)); 
    //	  PagedImage<Complex> SCREEN(TiledShape(convFunctions_p[actualConvIndex_p]->shape()), TMP, "NONCONJUVI2"+casacore::String(casacore::ValueToString(actualConvIndex_p)));
    //	  SCREEN.put(*convFunctions_p[actualConvIndex_p]  );
    //	   PagedImage<Complex> SCREEN3(TiledShape(convWeights_p[actualConvIndex_p]->shape()), TMP, "FTWEIGHTVI2"+casacore::String(casacore::ValueToString(actualConvIndex_p)));
    //	  SCREEN3.put(*convWeights_p[actualConvIndex_p]  );
	
    /////////////////

    makerowmap(vb, convFuncRowMap);
    ///need to deal with only the maximum of different baselines available in this
    ///vb
    ndishpair=max(convFuncRowMap)+1;

    //convSupportBlock_p.resize(actualConvIndex_p+1);
    convSizes_p.resize(actualConvIndex_p+1);
    //convSupportBlock_p[actualConvIndex_p]=new Vector<Int>(ndishpair);
    //(*convSupportBlock_p[actualConvIndex_p])=convSupport_p;
    convSizes_p[actualConvIndex_p].reset(new Vector<int> (ndishpair));

    /*    convFunctions_p[actualConvIndex_p]->resize(convSize_p, convSize_p, ndishpair);
    *(convFunctions_p[actualConvIndex_p])=convSave_p;
    convWeights_p[actualConvIndex_p]->resize(convSize_p, convSize_p, ndishpair);
    *(convWeights_p[actualConvIndex_p])=weightSave_p;
    */

    convFunc_p.resize();
	if((nchan_p == 1) && getConjConvFunc) {
	  // cerr << this << " recovering " << actualConvIndex_p <<  "   " <<convFunctionsConjFreq_p.size() << endl;
	  if(int(convFunctionsConjFreq_p.size()) <= actualConvIndex_p){
	    fillConjConvFunc(beamFreqs);
	    
	  }
		convFunc_p=(*convFunctionsConjFreq_p[actualConvIndex_p]);
	}
	else{
		
		convFunc_p=(*convFunctions_p[actualConvIndex_p]);
	}
	
    weightConvFunc_p.resize();
    weightConvFunc_p=(*convWeights_p[actualConvIndex_p]);


    // cerr << "convfunc shapes " <<  convFunc_p.shape() <<  "   " << weightConvFunc_p.shape() << "  " << convSize_p << " pol " << nBeamPols << "  chan " << nBeamChans << " ndishpair " << ndishpair << endl;
     /////Due to a bug in buildCoordSysCore...sometimes an image bigger
    ///than the spw selection chosen  is made
     if(nBeamChans > convFunc_p.shape()[3])
       nBeamChans = convFunc_p.shape()[3];
    //convSupport_p.resize();
    //convSupport_p=(*convSupportBlock_p[actualConvIndex_p]);
    bool delc;
    bool delw;
    double dirX=pixFieldDir(0);
    double dirY=pixFieldDir(1);
    Complex *convstor=convFunc_p.getStorage(delc);
    Complex *weightstor=weightConvFunc_p.getStorage(delw);
    int elconvsize=convSize_p;

    #pragma omp parallel default(none) firstprivate(convstor, weightstor, dirX, dirY, elconvsize, ndishpair, nBeamChans, nBeamPols)
    {
      
        #pragma omp for
        for(int iy=0; iy<elconvsize; ++iy) {
            applyGradientToYLine(iy,  convstor, weightstor, dirX, dirY, elconvsize, ndishpair, nBeamChans, nBeamPols);

        }
    }///End of pragma

    convFunc_p.putStorage(convstor, delc);
    weightConvFunc_p.putStorage(weightstor, delw);



    //For now all have the same size convsize;
    convSizes_p[actualConvIndex_p]->set(convSize_p);

    //We have to get the references right now
    //    convFunc_p.resize();
    //convFunc_p.reference(*convFunctions_p[actualConvIndex_p]);
    //weightConvFunc_p.resize();
    //weightConvFunc_p.reference(*convWeights_p[actualConvIndex_p]);

    convFunc.reference(convFunc_p);
    weightConvFunc.reference(weightConvFunc_p);
    convsize=*convSizes_p[actualConvIndex_p];
    convSupport=convSupport_p;


}
  void HetArrayConvFunc::rephaseConvFunc(const ImageInterface<Complex>& iimage, 
					const vi::VisBuffer2& vb,const int& convSampling,Array<Complex>& convFunc, 
					 Array<Complex>& weightConvFunc, const vector<int>& polmap, const vector<int>& chanmap, const vector<int>& rowmap, const MVDirection& extraShift, const bool useExtraShift){
    storeImageParams(iimage,vb);
     toPix(vb, extraShift, useExtraShift);
     Vector<int> dummy;
     int isOnImage = checkPBOfField(vb, dummy, extraShift, useExtraShift);
     if (isOnImage == 2) {
       convFunc.resize();
       weightConvFunc.resize();
       return;
     }

     Vector<double> pixFieldDir(2);
     pixFieldDir = thePix_p;
     pixFieldDir(0)=pixFieldDir(0)- double(nx_p / 2);
    pixFieldDir(1)=pixFieldDir(1)- double(ny_p / 2);
    pixFieldDir(0)=-pixFieldDir(0)*2.0*M_PI/double(nx_p)/double(convSampling);
    pixFieldDir(1) = -pixFieldDir(1) * 2.0 * M_PI / double(ny_p) / double(convSampling);
    //cerr << std::setprecision(12) << "fid " << vb.fieldId()(0) << " POINT Shift " << pixFieldDir << endl;
    int nconvrow = convFunc.shape()(4);
    int nconvchan=convFunc.shape()(3);
    int nconvpol=convFunc.shape()(2);
    int convsize=convFunc.shape()(0);
    bool delc;
    bool delw;
    double dirX=pixFieldDir(0);
    double dirY=pixFieldDir(1);
    Complex *convstor=convFunc.getStorage(delc);
    Complex *weightstor=weightConvFunc.getStorage(delw);
    //Vector<Int> pmap(polmap);
    //Vector<Int> cmap(chanmap);
    //Vector<Int> rmap(rowmap);
#pragma omp parallel default(none) firstprivate(convstor, weightstor, dirX, dirY, convsize, nconvrow, nconvchan, nconvpol) shared(polmap, chanmap, rowmap)
    {
      
        #pragma omp for
        for(int iy=0; iy<convsize; ++iy) {
	  applyGradientToYLine(iy,  convstor, weightstor, dirX, dirY, convsize, nconvrow, nconvchan, nconvpol, polmap, chanmap, rowmap);

        }
    }///End of pragma
    convFunc.putStorage(convstor, delc);
    weightConvFunc.putStorage(weightstor, delw);
    
  }

typedef unsigned long long ooLong;

void HetArrayConvFunc::applyGradientToYLine(const int iy, Complex*& convFunctions, Complex*& convWeights, const double pixXdir, const double pixYdir, int convSize, const int ndishpair, const int nChan, const int nPol) {
    double cy, sy;

    SINCOS(double(iy-convSize/2)*pixYdir, sy, cy);
    Complex phy(cy,sy) ;
    for (int ix=0; ix<convSize; ix++) {
        double cx, sx;
        SINCOS(double(ix-convSize/2)*pixXdir, sx, cx);
        Complex phx(cx,sx) ;
        for (int ipol=0; ipol< nPol; ++ipol) {
            //Int poloffset=ipol*nChan*ndishpair*convSize*convSize;
            for (int ichan=0; ichan < nChan; ++ichan) {
                //Int chanoffset=ichan*ndishpair*convSize*convSize;
                for(int iz=0; iz <ndishpair; ++iz) {
                    ooLong index=((ooLong(iz*nChan+ichan)*nPol+ipol)*ooLong(convSize)+ooLong(iy))*ooLong(convSize)+ooLong(ix);
                    convFunctions[index]= convFunctions[index]*phx*phy;
                    convWeights[index]= convWeights[index]*phx*phy;
                }
            }
        }

    }
}
void HetArrayConvFunc::applyGradientToYLine(const int iy, Complex*& convFunctions, Complex*& convWeights, const double pixXdir, const double pixYdir, int convSize, const int ndishpair, const int nChan, const int nPol, const vector<int>& polmap, const vector<int>& chanmap, const vector<int>& rowmap ) {
    double cy, sy;

    SINCOS(double(iy-convSize/2)*pixYdir, sy, cy);
    Complex phy(cy,sy) ;
    for (int ix=0; ix<convSize; ix++) {
        double cx, sx;
        SINCOS(double(ix-convSize/2)*pixXdir, sx, cx);
        Complex phx(cx,sx) ;
        for (uint p=0; p< polmap.size(); ++p) {
        //for (uint p=0; p < nPol; ++p) {
            int ipol=polmap[p];
            //Int ipol=p;
            for (uint c=0; c < chanmap.size(); ++c) {
            //for (uint c=0; c < nChan; ++c) {
                int ichan=chanmap[c];
                //Int ichan=c;
                for (uint z=0; z < rowmap.size(); ++z) {
                //for (uint z=0; z < ndishpair; ++z) {
                    int iz=rowmap[z];
                    //Int iz=z;
                    ooLong index=((ooLong(iz*nChan+ichan)*nPol+ipol)*ooLong(convSize)+ooLong(iy))*ooLong(convSize)+ooLong(ix);
                    convFunctions[index]= convFunctions[index]*phx*phy;
                    convWeights[index]= convWeights[index]*phx*phy;
                }
            }
        }

    }
}

int  HetArrayConvFunc::conjSupport(const casacore::Vector<double>& freqs){
  double centerFreq=SpectralImageUtil::worldFreq(csys_p, 0.0);
  double maxRatio=-1.0;
  for (int k=0; k < freqs.shape()[0]; ++k) {
    //Double conjFreq=(centerFreq-freqs[k])+centerFreq;
    double conjFreq=SynthesisUtils::conjFreq(freqs[k], centerFreq);
    if(maxRatio < conjFreq/freqs[k] )
      maxRatio=conjFreq/freqs[k];
  }
  return  int(max(convSupport_p)*sqrt(maxRatio)/2.0)*2;
}
void HetArrayConvFunc::fillConjConvFunc(const Vector<double>& freqs) {
    //cerr << "Actualconv index " << actualConvIndex_p << endl;
    convFunctionsConjFreq_p.resize(actualConvIndex_p+1);
    double centerFreq=SpectralImageUtil::worldFreq(csys_p, 0.0);
    IPosition shp=convFunctions_p[actualConvIndex_p]->shape();
    convFunctionsConjFreq_p[actualConvIndex_p].reset(new Array<Complex>(shp, Complex(0.0)));
    //cerr << "convsize " << convSize_p << " convsupport " << convSupport_p << endl;
    /*
    Double maxRatio=-1.0;
    for (Int k=0; k < freqs.shape()[0]; ++k) {
      Double conjFreq=(centerFreq-freqs[k])+centerFreq;
      if(maxRatio < conjFreq/freqs[k] )
	maxRatio=conjFreq/freqs[k];
    }
    */
    IPosition blc(5,0,0,0,0,0);
    IPosition trc=shp-1;
    /*
    IPosition trcOut=trc;
    IPosition trcOut(0)= Int(shp(0)*maxRatio/2.0)*2-1;
    IPosition trcOut(1)= Int(shp(1)*maxRatio/2.0)*2-1;
    */
    for (int k=0; k < freqs.shape()[0]; ++k) {
      //Double conjFreq=(centerFreq-freqs[k])+centerFreq;
      double conjFreq=SynthesisUtils::conjFreq(freqs[k], centerFreq);
        blc[3]=k;
        trc[3]=k;
        //cerr << "blc " << blc << " trc "<< trc << " ratio " << conjFreq/freqs[k] << endl; 
        //Matrix<Complex> convSlice((*convFunctions_p[actualConvIndex_p])(blc, trc).reform(IPosition(2, shp[0], shp[1])));
        Array<Complex> convSlice((*convFunctions_p[actualConvIndex_p])(blc, trc));
	//Array<Complex> weightSlice((*convWeights_p[actualConvIndex_p])(blc,trc));
        Array<Complex> conjFreqSlice(resample(convSlice, conjFreq/freqs[k]));
	double ratio1= double(int(double(convSlice.shape()(0))*conjFreq/freqs[k]/2.0)*2)/double(convSlice.shape()(0));
	double ratio2= double(int(double(convSlice.shape()(1))*conjFreq/freqs[k]/2.0)*2)/double(convSlice.shape()(1));
	//cerr << "resample shape " << conjFreqSlice.shape()  << " ratio " << ratio1*ratio2 << " trc " << trc << endl; 
        Array<Complex> conjSlice=(*convFunctionsConjFreq_p[actualConvIndex_p])(blc, trc);
        if(conjFreq > freqs[k]) {
            IPosition end=shp-1;
            IPosition beg(5,0,0,0,0,0);
            beg(0)=(conjFreqSlice.shape()(0)-shp(0))/2;
            beg(1)=(conjFreqSlice.shape()(1)-shp(1))/2;
			end(0)=beg(0)+shp(0)-1;
			end(1)=beg(1)+shp(1)-1;
            end[3]=0;
            conjSlice=conjFreqSlice(beg, end);
        }
        else {
            IPosition end=conjFreqSlice.shape()-1;
            end[3]=0;
            IPosition beg(5,0,0,0,0,0);
            beg(0)=(shp(0)-conjFreqSlice.shape()(0))/2;
            beg(1)=(shp(1)-conjFreqSlice.shape()(1))/2;
			end(0)+=beg(0);
			end(1)+=beg(1);
            conjSlice(beg, end)=conjFreqSlice;
        }
	//cerr << "SUMS " << sum(real(convSlice)) << "   new " << sum(real(conjSlice))/ratio1/ratio2 << endl; //" weight " << sum(real(weightSlice))/ratio1/ratio2<< endl;
	Complex renorm( 1.0/(ratio1*ratio2),0.0);
	conjSlice=conjSlice*renorm;
	//weightSlice=weightSlice*Complex(1.0/(ratio1*ratio2),0.0);

    }
   

}
bool HetArrayConvFunc::toRecord(RecordInterface& rec) {

    try {
        rec.define("name", "HetArrayConvFunc");
        int numConv=convFunctions_p.nelements();
        rec.define("ndefined", numConv);
        //rec.define("convfunctionmap", convFunctionMap_p);
        std::map<std::string, int>::iterator it=vbConvIndex_p.begin();
        for (std::int64_t k=0; k < numConv; ++k) {
            rec.define("convfunctions"+std::string(casacore::ValueToString(k)), *(convFunctions_p[k]));
            rec.define("convweights"+std::string(casacore::ValueToString(k)), *(convWeights_p[k]));
            rec.define("convsizes"+std::string(casacore::ValueToString(k)), *(convSizes_p[k]));
            rec.define("convsupportblock"+std::string(casacore::ValueToString(k)), *(convSupportBlock_p[k]));
            rec.define("key"+casacore::ValueToString(k), it->first);
            rec.define("val"+casacore::ValueToString(k), it->second);
            it++;
        }
        rec.define("actualconvindex",  actualConvIndex_p);
        rec.define("donemainconv", doneMainConv_p);
        rec.define("vptable", vpTable_p);
        rec.define("pbclass", int(pbClass_p));

    }
    catch(AipsError& x) {
        return false;
    }
    return true;

}

bool HetArrayConvFunc::fromRecord(std::string& err, const RecordInterface& rec, bool calcfluxscale) {
    //Force pbmath stuff and saved image stuff
    nchan_p=0;
    msId_p=-1;
    try {
        if(!rec.isDefined("name") || rec.asString("name") != "HetArrayConvFunc") {
            throw(AipsError("Wrong record to recover HetArray from"));
        }
        nDefined_p=rec.asInt("ndefined");
        //rec.get("convfunctionmap", convFunctionMap_p);
        convFunctions_p.resize(nDefined_p, true, false);
        convSupportBlock_p.resize(nDefined_p, true, false);
        convWeights_p.resize(nDefined_p, true, false);
        convSizes_p.resize(nDefined_p, true, false);
        vbConvIndex_p.erase(vbConvIndex_p.begin(), vbConvIndex_p.end());
        for (std::int64_t k=0; k < nDefined_p; ++k) {
            convFunctions_p[k].reset(new Array<Complex>());
            convWeights_p[k].reset(new Array<Complex>());
            convSizes_p[k].reset(new Vector<int>());
            convSupportBlock_p[k].reset(new Vector<int>());
            rec.get("convfunctions"+std::string(casacore::ValueToString(k)), *(convFunctions_p[k]));
            rec.get("convweights"+std::string(casacore::ValueToString(k)), *(convWeights_p[k]));
            rec.get("convsizes"+std::string(casacore::ValueToString(k)), *(convSizes_p[k]));
            rec.get("convsupportblock"+std::string(casacore::ValueToString(k)), *(convSupportBlock_p[k]));
            std::string key;
            int val;
            rec.get("key"+casacore::ValueToString(k), key);
            rec.get("val"+casacore::ValueToString(k), val);
            vbConvIndex_p[key]=val;
        }
        //Now that we are calculating all phase gradients on the fly ..
        ///we should clean up some and get rid of the cached variables

        convSize_p= nDefined_p > 0 ? (*(convSizes_p[0]))[0] : 0;
        //convSave_p.resize();
        //rec.get("convsave", convSave_p);
        //weightSave_p.resize();
        //rec.get("weightsave", weightSave_p);
        rec.get("vptable", vpTable_p);
        rec.get("donemainconv", doneMainConv_p);
        //convSupport_p.resize();
        //rec.get("convsupport", convSupport_p);
        pbClass_p=static_cast<PBMathInterface::PBClass>(rec.asInt("pbclass"));
        calcFluxScale_p=calcfluxscale;
    }
    catch(AipsError& x) {
        err=x.getMesg();
        return false;
    }

    return true;
}


void HetArrayConvFunc::supportAndNormalize(int plane, int convSampling) {

    LogIO os;
    os << LogOrigin("HetArrConvFunc", "suppAndNorm")  << LogIO::NORMAL;
    // Locate support
    int convSupport=-1;
    IPosition begin(5, 0, 0, 0, 0, plane);
    IPosition end(5, convFunc_p.shape()[0]-1,  convFunc_p.shape()[1]-1, 0, 0, plane);
    Matrix<Complex> convPlane(convFunc_p(begin, end).reform(IPosition(2,convFunc_p.shape()[0], convFunc_p.shape()[1]))) ;
    float maxAbsConvFunc=max(amplitude(convPlane));
    float minAbsConvFunc=min(amplitude(convPlane));
    bool found=false;
    int trial=0;
    for (trial=convSize_p/2-2; trial>0; trial--) {
        //Searching down a diagonal
        if(abs(convPlane(convSize_p/2-trial,convSize_p/2-trial)) >  (1.0e-2*maxAbsConvFunc) ) {
            found=true;
            trial=int(sqrt(2.0*float(trial*trial)));
	   
            break;
        }
    }
    if(!found) {
        if((maxAbsConvFunc-minAbsConvFunc) > (1.0e-2*maxAbsConvFunc))
            found=true;
        // if it drops by more than 2 magnitudes per pixel
        trial=( (10*convSampling) < convSize_p) ? 5*convSampling : (convSize_p/2 - 4*convSampling);
    }


    if(found) {
        if(trial < 5*convSampling)
            trial= ( (10*convSampling) < convSize_p) ? 5*convSampling : (convSize_p/2 - 4*convSampling);
        convSupport=int(0.5+float(trial)/float(convSampling))+1;
        //support is really over the edge
        if( (convSupport*convSampling) >= convSize_p/2) {
            convSupport=convSize_p/2/convSampling-1;
        }
    }
    else {
        /*
        os << "Convolution function is misbehaved - support seems to be zero\n"
           << "Reasons can be: \nThe image definition not covering one or more of the pointings selected \n"
           << "Or no unflagged data in a given pointing"

           << LogIO::EXCEPTION;
        */
        //OTF may have flagged stuff ...
        convSupport=0;
    }
    //cerr << "trial " << trial << " convSupport " << convSupport << " convSize " << convSize_p << endl;
    convSupport_p(plane)=convSupport;
    double pbSum=0.0;
    /*
    Double pbSum1=0.0;

    for (Int iy=-convSupport;iy<=convSupport;iy++) {
      for (Int ix=-convSupport;ix<=convSupport;ix++) {
        Complex val=convFunc_p.xyPlane(plane)(ix*convSampling+convSize_p/2,
    					  iy*convSampling+convSize_p/2);

        pbSum1+=sqrt(real(val)*real(val)+ imag(val)*imag(val));
      }
    }

    */
    if(convSupport >0) {
        IPosition blc(2, -convSupport*convSampling+convSize_p/2, -convSupport*convSampling+convSize_p/2);
        IPosition trc(2, convSupport*convSampling+convSize_p/2, convSupport*convSampling+convSize_p/2);
        for (int chan=0; chan < convFunc_p.shape()[3]; ++chan) {
            begin[3]=chan;
            end[3]=chan;
            convPlane.resize();
            convPlane.reference(convFunc_p(begin, end).reform(IPosition(2,convFunc_p.shape()[0], convFunc_p.shape()[1])));
            pbSum=real(sum(convPlane(blc,trc)))/double(convSampling)/double(convSampling);
            if(pbSum>0.0) {
                (convPlane)=convPlane*Complex(1.0/pbSum,0.0);
                convPlane.resize();
                convPlane.reference(weightConvFunc_p(begin, end).reform(IPosition(2,convFunc_p.shape()[0], convFunc_p.shape()[1])));
		 
                (convPlane) =(convPlane)*Complex(1.0/pbSum,0.0);
            }
            else {
                os << "Convolution function integral is not positive"
                   << LogIO::EXCEPTION;
            }
        }
    }
    else {
        //no valid convolution for this pointing
        for (int chan=0; chan < convFunc_p.shape()[3]; ++chan) {
            begin[3]=chan;
            end[3]=chan;
            convFunc_p(begin, end).set(Complex(0.0));
            weightConvFunc_p(begin, end).set(Complex(0.0));
            //convFunc_p.xyPlane(plane).set(0.0);
            //weightConvFunc_p.xyPlane(plane).set(0.0);
        }
    }

}

void HetArrayConvFunc::supportAndNormalizeLatt(int plane, int convSampling, TempLattice<Complex>& convFuncLat,
        TempLattice<Complex>& weightConvFuncLat) {

    LogIO os;
    os << LogOrigin("HetArrConvFunc", "suppAndNorm")  << LogIO::NORMAL;
    // Locate support
    int convSupport=-1;
    ///Use largest channel as highest freq thus largest conv func
    IPosition begin(5, 0, 0, 0, convFuncLat.shape()(3)-1, plane);
    IPosition shape(5, convFuncLat.shape()[0],  convFuncLat.shape()[1], 1, 1, 1);
    //Int convSize=convSize_p;
    int convSize=shape(0);
    ///use FT weightconvlat as it is wider
    Matrix<Complex> convPlane=weightConvFuncLat.getSlice(begin, shape, true);
    float maxAbsConvFunc, minAbsConvFunc;
    IPosition minpos, maxpos;
    minMax(minAbsConvFunc, maxAbsConvFunc, minpos, maxpos, amplitude(convPlane));
     bool found=false;
    int trial=0;
    float cutlevel=2.5e-2;
    //numeric needs a larger ft
    for (unsigned int k=0; k < antMath_p.nelements() ; ++k){
      if((antMath_p[k]->whichPBClass()) == PBMathInterface::NUMERIC)
	cutlevel=5e-3;
    }

    for (trial=0; trial< (convSize-max(maxpos.asVector())-2); ++trial) {
      ///largest along either axis
      //cerr << "rat1 " << abs(convPlane(maxpos[0]-trial,maxpos[1]))/maxAbsConvFunc << " rat2 " << abs(convPlane(maxpos[0],maxpos[1]-trial))/maxAbsConvFunc << endl;
      if((abs(convPlane(maxpos[0]-trial, maxpos[1])) <  (cutlevel*maxAbsConvFunc)) &&(abs(convPlane(maxpos[0],maxpos[1]-trial)) <  (cutlevel*maxAbsConvFunc)) )
	{

            found=true;
            //trial=Int(sqrt(2.0*Float(trial*trial)));
	    
            break;
        }
    }
    if(!found) {
      if((maxAbsConvFunc-minAbsConvFunc) > (cutlevel*maxAbsConvFunc))
            found=true;
        // if it drops by more than 2 magnitudes per pixel
        //trial=( (10*convSampling) < convSize) ? 5*convSampling : (convSize/2 - 4*convSampling);
      trial=convSize/2 - 4*convSampling;
    }

    if(found) {
        if(trial < 5*convSampling)
            trial= ( (10*convSampling) < convSize) ? 5*convSampling : (convSize/2 - 4*convSampling);
        convSupport=(int(0.5+float(trial)/float(convSampling)))+1 ;
	//cerr << "convsupp " << convSupport << endl;
        //support is really over the edge
        if( (convSupport*convSampling) >= convSize/2) {
            convSupport=convSize/2/convSampling-1;
        }
    }
    else {
        /*
        os << "Convolution function is misbehaved - support seems to be zero\n"
           << "Reasons can be: \nThe image definition not covering one or more of the pointings selected \n"
           << "Or no unflagged data in a given pointing"

           << LogIO::EXCEPTION;
        */
        //OTF may have flagged stuff ...
        convSupport=0;
    }
    convSupport_p(plane)=convSupport;
    double pbSum=0.0;
    /*
    Double pbSum1=0.0;

    for (Int iy=-convSupport;iy<=convSupport;iy++) {
      for (Int ix=-convSupport;ix<=convSupport;ix++) {
        Complex val=convFunc_p.xyPlane(plane)(ix*convSampling+convSize_p/2,
    					  iy*convSampling+convSize_p/2);

        pbSum1+=sqrt(real(val)*real(val)+ imag(val)*imag(val));
      }
    }

    */
    //cerr << "convSize_p " << convSize_p <<  " convSize " << convSize << endl;
    if(convSupport >0) {
        IPosition blc(2, -convSupport*convSampling+convSize/2, -convSupport*convSampling+convSize/2);
        IPosition trc(2, convSupport*convSampling+convSize/2, convSupport*convSampling+convSize/2);
        for (int chan=0; chan < convFuncLat.shape()[3]; ++chan) {
            begin[3]=chan;
            //end[3]=chan;
            convPlane.resize();
            convPlane=convFuncLat.getSlice(begin, shape, true);
            pbSum=real(sum(convPlane(blc,trc)))/double(convSampling)/double(convSampling);
            if(pbSum>0.0) {
                (convPlane)=convPlane*Complex(1.0/pbSum,0.0);
                convFuncLat.putSlice(convPlane, begin);
                convPlane.resize();
                convPlane=weightConvFuncLat.getSlice(begin, shape, true);
		double pbSum1=0.0;
		pbSum1=real(sum(convPlane(blc,trc)))/double(convSampling)/double(convSampling);
                (convPlane) =(convPlane)*Complex(1.0/pbSum1,0.0);
                weightConvFuncLat.putSlice(convPlane, begin);
            }
            else {
                os << "Convolution function integral is not positive"
                   << LogIO::EXCEPTION;
            }
        }
    }
    else {
        //no valid convolution for this pointing
        for (int chan=0; chan < convFuncLat.shape()[3]; ++chan) {
            begin[3]=chan;
            //end[3]=chan;
            convPlane.resize(shape[0], shape[1]);
            convPlane.set(Complex(0.0));
            convFuncLat.putSlice(convPlane, begin);
            weightConvFuncLat.putSlice(convPlane, begin);
            //convFunc_p.xyPlane(plane).set(0.0);
            //weightConvFunc_p.xyPlane(plane).set(0.0);
        }
    }

}

int HetArrayConvFunc::factorial(int n) {
    int fact=1;
    for (int k=1; k<=n; ++k)
        fact *=k;
    return fact;
}


int HetArrayConvFunc::checkPBOfField(const vi::VisBuffer2& vb,
                                     Vector<int>& /*rowMap*/, const MVDirection& extraShift, const bool useExtraShift) {

  toPix(vb, extraShift, useExtraShift);
    Vector<int> pixdepoint(2);
    convertArray(pixdepoint, thePix_p);
    if((pixdepoint(0) < 0) ||  pixdepoint(0) >= nx_p || pixdepoint(1) < 0 ||
            pixdepoint(1) >=ny_p) {
        //cout << "in pix de point off " << pixdepoint << endl;
        return 2;
    }
    std::string pointingid=casacore::ValueToString(pixdepoint(0))+"_"+casacore::ValueToString(pixdepoint(1));
    std::string msid=vb.msName(true);

   
    if(convFunctionMap_p.nelements() == 0) {
        convFunctionMap_p.resize(nx_p*ny_p);
        convFunctionMap_p.set(-1);
        convFunctionMap_p[pixdepoint[1]*nx_p+pixdepoint[0]]=0;
        nDefined_p=1;
        actualConvIndex_p=0;
        return -1;
    }

    if(convFunctionMap_p[pixdepoint[1]*nx_p+pixdepoint[0]] <0) {
        actualConvIndex_p=nDefined_p;
        convFunctionMap_p[pixdepoint[1]*nx_p+pixdepoint[0]]=nDefined_p;
        // ++nDefined_p;
        nDefined_p=1;
        return -1;
    }
    else {
        actualConvIndex_p=0;
        return -1;
    }

    return 1;


}

void HetArrayConvFunc::makerowmap(const vi::VisBuffer2& vb,
                                  Vector<int>& rowMap) {

    unsigned int ndish=antMath_p.nelements();
    rowMap.resize(vb.nRows());
    for (rownr_t k=0; k < vb.nRows(); ++k) {
        int index1=antIndexToDiamIndex_p(vb.antenna1()(k));
        int index2=antIndexToDiamIndex_p(vb.antenna2()(k));
        if(index2 < index1) {
            index1=index2;
            index2=antIndexToDiamIndex_p(vb.antenna1()(k));
        }
        int plane=0;
        for (int jj=0; jj < index1; ++jj)
            plane=plane+ndish-jj-1;
        plane=plane+index2;
        //plane of convfunc that match this pair of antennas
        rowMap(k)=plane;

    }

}

Array<Complex> HetArrayConvFunc::resample(const Array<Complex>& inarray, const double factor) {

    double nx=double(inarray.shape()(0));
    double ny=double(inarray.shape()(1));
    IPosition shp=inarray.shape();
    shp(0)=int(nx*factor/2.0)*2;
    shp(1)=int(ny*factor/2.0)*2;
    int newNx=shp(0);
    int newNy=shp(1);
    
    Array<Complex> out(shp, Complex(0.0));
   // cerr << "SHP " << shp << endl;
    
   IPosition incursor=IPosition(inarray.shape().nelements(),1);
    incursor[0]=nx;
    incursor[1]=ny;
    IPosition outcursor=IPosition(inarray.shape().nelements(),1);
    outcursor[0]=shp[0];
    outcursor[1]=shp[1];
    ArrayIterator<Complex> inIt(inarray, IPosition(2,0,1), true);
    ArrayIterator<Complex> outIt(out, IPosition(2,0,1),true);
    inIt.origin();
    outIt.origin();
    //for (zzz=0; zzz< shp.(4); ++zzz){
    //  for(yyy=0; yyy< shp.(3); ++yyy){
    // for(xxx=0; xxx< shp.(2); ++xxx){
    while(!inIt.pastEnd()) {
       // cerr << "Iter shape " << inIt.array().shape() << endl;
        Matrix<Complex> inmat;
        inmat=inIt.array();    
        //Matrix<Float> leReal=real(Matrix<Complex>(inIt.array()));
        //Matrix<Float> leImag=imag(Matrix<Complex>(inIt.array()));
        Matrix<float> leReal=real(inmat);
        Matrix<float> leImag=imag(inmat);
        bool leRealCopy, leImagCopy;
        float *realptr=leReal.getStorage(leRealCopy);
        float *imagptr=leImag.getStorage(leImagCopy);
        bool isCopy;
        Matrix<Complex> outMat(outIt.array());
        Complex *intPtr=outMat.getStorage(isCopy);
        float realval, imagval;
#ifdef _OPENMP
        omp_set_nested(0);
#endif
        #pragma omp parallel for default(none) private(realval, imagval) firstprivate(intPtr, realptr, imagptr, nx, ny, newNx, newNy) shared(leReal, leImag)

        for (int k =0; k < newNy; ++k) {
            double y =double(k)/double(newNy)*double(ny);

            for (int j=0; j < newNx; ++j) {
                //      Interpolate2D interp(Interpolate2D::LANCZOS);
                double x=double(j)/double(newNx)*double(nx);
                //interp.interp(realval, where, leReal);
                realval=interpLanczos(x , y, nx, ny,
                                      realptr);
                imagval=interpLanczos(x , y, nx, ny,
                                      imagptr);
                //interp.interp(imagval, where, leImag);
                intPtr[k*int(newNx)+j]=Complex(realval, imagval);
            }

        }
        outMat.putStorage(intPtr, isCopy);
        leReal.putStorage(realptr, leRealCopy);
        leImag.putStorage(imagptr, leImagCopy);
        inIt.next();
        outIt.next();
    }
    return out;
}
Matrix <Complex> HetArrayConvFunc::resample2(const Matrix<Complex>& inarray, const double factor) {

    double nx=double(inarray.shape()(0));
    double ny=double(inarray.shape()(1));
    IPosition shp=inarray.shape();
    shp(0)=int(nx*factor/2.0)*2;
    shp(1)=int(ny*factor/2.0)*2;

    
    Matrix<Complex> outMat(shp, Complex(0.0));
    
    
   
     {
        //cerr << "Iter shape " << inarray.shape() << endl;
        
        Matrix<float> leReal=real(inarray);
        Matrix<float> leImag=imag(inarray);
        bool leRealCopy, leImagCopy;
        float *realptr=leReal.getStorage(leRealCopy);
        float *imagptr=leImag.getStorage(leImagCopy);
        bool isCopy;
        Complex *intPtr=outMat.getStorage(isCopy);
        float realval, imagval;
#ifdef _OPENMP
//        omp_set_nested(0);
#endif
 //       #pragma omp parallel for default(none) private(realval, imagval) firstprivate(intPtr, realptr, imagptr, nx, ny) shared(leReal, leImag)

        for (int k =0; k < shp(1); ++k) {
            double y =double(k)/double(shp(1))*double(ny);

            for (int j=0; j < int(nx*factor); ++j) {
                //      Interpolate2D interp(Interpolate2D::LANCZOS);
                double x=double(j)/double(factor);
                //interp.interp(realval, where, leReal);
                realval=interpLanczos(x , y, nx, ny,
                                      realptr);
                imagval=interpLanczos(x , y, nx, ny,
                                      imagptr);
                //interp.interp(imagval, where, leImag);
                intPtr[k*int(nx*factor)+j]=Complex(realval, imagval);
            }

        }
        outMat.putStorage(intPtr, isCopy);
        leReal.putStorage(realptr, leRealCopy);
        leImag.putStorage(imagptr, leImagCopy);
        
     
    }
    return outMat;
}
float HetArrayConvFunc::sinc(const float x)  {
    if (x == 0) {
        return 1;
    }
    return sin(M_PI * x) / (M_PI * x);
}
float HetArrayConvFunc::interpLanczos( const double& x , const double& y, const double& nx, const double& ny,   const float* data, const float a) {
    double floorx = floor(x);
    double floory = floor(y);
    float result=0.0;
    if (floorx < a || floorx >= nx - a || floory < a || floory >= ny - a) {
        result = 0;
        return result;
    }
    for (float i = floorx - a + 1; i <= floorx + a; ++i) {
        for (float j = floory - a + 1; j <= floory + a; ++j) {
            result += float(double(data[int(j*nx+i)]) * sinc(x - i)*sinc((x-i)/ a) * sinc(y - j)*sinc((y-j)/ a));
        }
    }
    return result;
}

ImageInterface<float>&  HetArrayConvFunc::getFluxScaleImage() {
  if(!calcFluxScale_p)
    throw(AipsError("Programmer Error: flux image cannot be retrieved"));
  if(!filledFluxScale_p) {
    //The best flux image for a heterogenous array is the weighted coverage
    fluxScale_p=TempImage<float>(IPosition(4, nx_p, ny_p, npol_p, nchan_p), csys_p);
    fluxScale_p.copyData(*(convWeightImage_p));
    IPosition blc(4,nx_p, ny_p, npol_p, nchan_p);
    IPosition trc(4, ny_p, ny_p, npol_p, nchan_p);
    blc(0)=0;
    blc(1)=0;
    trc(0)=nx_p-1;
    trc(1)=ny_p-1;

    for (int j=0; j < npol_p; ++j) {
      for (int k=0; k < nchan_p ; ++k) {

        blc(2)=j;
        trc(2)=j;
        blc(3)=k;
        trc(3)=k;
        Slicer sl(blc, trc, Slicer::endIsLast);
        SubImage<float> fscalesub(fluxScale_p, sl, true);
        float planeMax;
        LatticeExprNode LEN = max( fscalesub );
        planeMax =  LEN.getFloat();
        if(planeMax !=0) {
          fscalesub.copyData( (LatticeExpr<float>) (fscalesub/planeMax));

        }
      }
    }
    filledFluxScale_p=true;
  }


  return fluxScale_p;

}

void HetArrayConvFunc::sliceFluxScale(int npol) {
    IPosition fshp=fluxScale_p.shape();
    if (fshp(2)>npol) {
        npol_p=npol;
        // use first npol planes...
        IPosition blc(4,0,0,0,0);
        IPosition trc(4,fluxScale_p.shape()(0)-1, fluxScale_p.shape()(1)-1,npol-1,fluxScale_p.shape()(3)-1);
        Slicer sl=Slicer(blc, trc, Slicer::endIsLast);
        //writeable if possible
        SubImage<float> fluxScaleSub = SubImage<float> (fluxScale_p, sl, true);
        SubImage<float> convWeightImageSub = SubImage<float> (*convWeightImage_p, sl, true);
        fluxScale_p = TempImage<float>(fluxScaleSub.shape(),fluxScaleSub.coordinates());
        convWeightImage_p.reset(new TempImage<float> (convWeightImageSub.shape(),convWeightImageSub.coordinates()));
        LatticeExpr<float> le(fluxScaleSub);
        fluxScale_p.copyData(le);
        LatticeExpr<float> le2(convWeightImageSub);
        convWeightImage_p->copyData(le2);
    }
}
} // namespace refim end
} //# NAMESPACE CASA - END




