#include <string>
#include <sstream>
/*
 * MSUVBin.cc implementation of gridding MSs to a gridded MS
//#
//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)

//# Copyright (C) 2014-2015
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 3 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
//# License for more details.
//#
//# You should have received a copy of the GNU  General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#

//#        Postal address:
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
 *
 *  Created on: Feb 4, 2014
 *      Author: kgolap
 */

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/OS/HostInfo.h>

#include <casacore/casa/System/ProgressMeter.h>
#include <casacore/casa/Quanta/QuantumHolder.h>
#include <casacore/casa/Utilities/CompositeNumber.h>
#include <casacore/measures/Measures/MeasTable.h>
#include <casacore/ms/MeasurementSets/MSPolColumns.h>
#include <casacore/ms/MeasurementSets/MSPolarization.h>
#include <mstransform/MSTransform/MSUVBin.h>
#include <mstransform/MSTransform/MSTransformDataHandler.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <msvis/MSVis/MSUtil.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisBuffer2Adapter.h>
#include <imageanalysis/Utilities/SpectralImageUtil.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <fftw3.h>
#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <wcslib/wcsconfig.h>  /** HAVE_SINCOS **/
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#if HAVE_SINCOS
#define SINCOS(a,s,c) sincos(a,&s,&c)
#else
#define SINCOS(a,s,c)                   \
     s = sin(a);                        \
     c = cos(a)
#endif


typedef unsigned long long ooLong;

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

  MSUVBin::MSUVBin():nx_p(0), ny_p(0), nchan_p(0), npol_p(0),existOut_p(false),numVis_p(), sumWeight_p(){
	outMsPtr_p=NULL;
	outMSName_p="OutMS.ms";
	memFraction_p=0.5;
}
MSUVBin::MSUVBin(const MDirection& phaseCenter,
		 const int nx, const int ny, const int nchan, const int npol, Quantity cellx, Quantity celly, Quantity freqStart, Quantity freqStep, float memFraction, bool dow, bool doflag):
		existOut_p(false)

{
	phaseCenter_p=phaseCenter;
	nx_p=nx;
	ny_p=ny;
	nchan_p=nchan;
	npol_p=npol;
	numVis_p.resize(npol, nchan);
	sumWeight_p.resize(npol, nchan);
	numVis_p.set(0);
	sumWeight_p.set(0);
	deltas_p.resize(2);
	deltas_p[0]=cellx.getValue("rad");
	deltas_p[1]=celly.getValue("rad");
	freqStart_p=freqStart.getValue("Hz");
	freqStep_p=freqStep.getValue("Hz");
	outMsPtr_p=NULL;
	outMSName_p="OutMS.ms";
	memFraction_p=memFraction;
	doW_p=dow;
	doFlag_p=doflag;

}

MSUVBin::~MSUVBin(){
  //close the measurementsets
  for (unsigned int k=0; k < mss_p.nelements(); ++k){
    (const_cast<MeasurementSet *>(mss_p[k]))->unlock();
    *(const_cast<MeasurementSet *>(mss_p[k]))=MeasurementSet();
  }
}
bool MSUVBin::selectData(const std::string& msname, const std::string& spw, const std::string& field,
		const std::string& baseline, const std::string& scan,
		const std::string& uvrange, const std::string& taql,
		const std::string& subarray, const std::string& correlation,const std::string& intent, const std::string& obs){

	Vector<int> fakestep = Vector<int> (1, 1);

	MSTransformDataHandler mshandler(msname, doFlag_p ? Table::Update: Table::Old);
	//No very well documented what the step is supposed to do
	//using the default value here
	if(mshandler.setmsselect(spw, field, baseline, scan, uvrange,
			taql, fakestep, subarray, correlation, intent, obs)){
		mss_p.resize(mss_p.nelements()+1);
		mshandler.makeSelection();
		// have to make a copy here as the selected ms pointer of mshandler
		// dies with mshandler
		mss_p[mss_p.nelements()-1]=new MeasurementSet(*mshandler.getSelectedInputMS());
	}
	else
		return false;

	//	cerr << "num of ms" << mss_p.nelements() << " ms0 " << (mss_p[0])->tableName() << " nrows " << (mss_p[0])->nrow() << endl;
	return true;
}

void MSUVBin::setOutputMS(const std::string& msname){
	outMSName_p=msname;
        checkOutputGridParams();
}


void MSUVBin::createOutputMS(const int nrrow){
	if(Table::isReadable(outMSName_p)){
		int oldnrows=recoverGridInfo(outMSName_p);
		if(oldnrows != nrrow)
			throw(AipsError("Number of grid points requested "+ casacore::ValueToString(nrrow)+ " does not match "+casacore::ValueToString(oldnrows)+ " in outputms"));
		existOut_p=true;
		return;
	}
	if(mss_p.nelements()==0)
		throw(AipsError("no ms selected for input yet"));
	Vector<int> tileShape(3);
	tileShape[0]=4; tileShape[1]=200; tileShape[2]=500;
        auto wtSpec = MSColumns(*mss_p[0]).weightSpectrum();
        //auto createdWeightSpectrumCols = !wtSpec.isNull() && wtSpec.isDefined(0);
        outMsPtr_p.reset(MSTransformDataHandler::setupMS(outMSName_p, nchan_p, npol_p,
                                                     Vector<MS::PredefinedColumns>(1, MS::DATA),
                                                     true, tileShape));
	outMsPtr_p->addRow(nrrow, true);
	//cerr << "mss Info " << mss_p[0]->tableName() << "  " << mss_p[0]->nrow() <<endl;
	MSTransformDataHandler::addOptionalColumns(mss_p[0]->spectralWindow(),
					outMsPtr_p->spectralWindow());
	///Setup pointing why this is not done in setupMS
	{
	  SetupNewTable pointingSetup(outMsPtr_p->pointingTableName(),
				      MSPointing::requiredTableDesc(), Table::New);
	  // POINTING can be large, set some sensible defaults for storageMgrs
	  IncrementalStMan ismPointing ("ISMPointing");
	  StandardStMan ssmPointing("SSMPointing", 32768);
	  pointingSetup.bindAll(ismPointing, true);
	  pointingSetup.bindColumn(MSPointing::columnName(MSPointing::DIRECTION),
		                           ssmPointing);
	  pointingSetup.bindColumn(MSPointing::columnName(MSPointing::TARGET),
				   ssmPointing);
	  pointingSetup.bindColumn(MSPointing::columnName(MSPointing::TIME),
				   ssmPointing);
	  outMsPtr_p->rwKeywordSet().defineTable(MS::keywordName(MS::POINTING),
						 Table(pointingSetup));
	  outMsPtr_p->initRefs();
	}
	TableCopy::copySubTables(outMsPtr_p->pointing(), (mss_p[0])->pointing());
	if(doW_p){
	  TiledShapeStMan tiledStMan("TiledImagWgtSpectrum", tileShape);
	  outMsPtr_p->addColumn(ArrayColumnDesc<float>("IMAGINARY_WEIGHT_SPECTRUM",2),  tiledStMan);
	  ArrayColumn<float> imagWgtSpecCol(*outMsPtr_p, "IMAGINARY_WEIGHT_SPECTRUM");
	  imagWgtSpecCol.fillColumn(Matrix<float>(npol_p, nchan_p, 0.0));
	}
	MSColumns msc(*outMsPtr_p);
	msc.data().fillColumn(Matrix<Complex>(npol_p, nchan_p, Complex(0.0)));
	msc.flagRow().fillColumn(true);
	msc.flag().fillColumn(Matrix<bool>(npol_p, nchan_p, true));
	msc.weight().fillColumn(Vector<float>(npol_p, 0.0));
	msc.sigma().fillColumn(Vector<float>(npol_p, 0.0));
	msc.weightSpectrum().fillColumn(Matrix<float>(npol_p, nchan_p, 0.0));
	msc.antenna1().fillColumn(0);
	msc.antenna2().fillColumn(0);
	//change array id for every 2000 rows
	Vector<int> arrayID(nrrow,0);
	int blk=2000;
	int naid=nrrow/blk;
	IPosition blc(1,0);
	IPosition trc(1,0);
	for (int k=0; k < naid; ++k){
	  blc[0]=k*blk;
	  trc[0]= (k < (naid-1)) ? (k+1)*blk-1 : (k+1)*blk+nrrow%blk-1;
	  arrayID(blc, trc)=k;
	}
	//cerr << "MINMAX array ID " << min(arrayID) << "  " << max(arrayID) << endl;
	msc.arrayId().putColumn(arrayID);
        // Note: we suspect this flush with sync=true (fsync!) can be removed (it is
        // commented out in other functions in this same file. See CAS-11946.
	outMsPtr_p->flush(true);

	existOut_p=false;

}
bool MSUVBin::checkOutputGridParams(){
  //Table does not exist nothing to check
  if(!Table::isReadable(outMSName_p))
    return true;
  MeasurementSet theGridMS(outMSName_p, Table::Old);
  if(!theGridMS.keywordSet().isDefined("MSUVBIN")){
		throw(AipsError("The ms "+outMSName_p+" was not made with the UV binner"));
	}
  Record rec=theGridMS.keywordSet().asRecord("MSUVBIN");
  int nx, ny, nchan, npol;
  rec.get("nx", nx);
  rec.get("ny", ny);
  rec.get("nchan", nchan);
  rec.get("npol", npol);
  if(!doFlag_p){
    if(nx != nx_p || ny != ny_p || nchan != nchan_p || npol != npol_p){
      LogIO os(LogOrigin("MSUVBin", "checkGridParams", WHERE));
      os << LogIO::SEVERE << "Output is a binned ms of "<< nx << " by " << ny << " with "<< npol << " pol and "<< nchan << " channels where as user has given [" << nx_p << ", " << ny_p << ", " << npol_p << ", " << nchan_p << "]"  << LogIO::POST;
      return false;
    }
  }
  CoordinateSystem *tempCoordsys;
  tempCoordsys=CoordinateSystem::restore(rec, "csys");
  if(tempCoordsys==NULL)
    throw(AipsError("could recover grid info from ms"));
  
  Vector<double> pixelPhaseCenter(2);
  pixelPhaseCenter(0) = double( nx / 2 );
  pixelPhaseCenter(1) = double( ny / 2 );
  MDirection phcen;
  (tempCoordsys->directionCoordinate(0)).toWorld(phcen, pixelPhaseCenter);
  if(!doFlag_p && ((phaseCenter_p.getRefPtr()->getType()) != ((phcen.getRefPtr())->getType()))){
    throw(AipsError("Requested output frame is not the same as what was used with existant "+outMSName_p));
  }
  MVDirection mvphcen=phcen.getValue();
  double sep=mvphcen.separation(phaseCenter_p.getValue());
  if(!doFlag_p && (sep > 2.0*(tempCoordsys->directionCoordinate(0)).increment()(0)))
    {
      std::ostringstream oss;
      oss << "stored is " << phcen.toString();
      oss << " user requested " <<phaseCenter_p.toString();
      throw(AipsError("phasecentre requested is not the same as stored in "+outMSName_p+ "  " +std::string(oss.str())));
    }
  if(!doFlag_p){
    //check pixel size
    DirectionCoordinate dc=tempCoordsys->directionCoordinate(0);
    dc.setWorldAxisUnits(Vector<std::string>(2, "rad"));
    Vector<double> incr=dc.increment();
    if(deltas_p[0] != incr[0] || deltas_p[1] != incr[1]){
       std::ostringstream oss;
       oss << "stored is [" << incr[0] << ", "<< incr[1]<< "] radians" ;
       oss << " user requested [" <<  deltas_p[0] << ", "<< deltas_p[1]<< "] radians" ;
      throw(AipsError("increment in image domain requested is not the same as stored in "+outMSName_p+ "  " +std::string(oss.str())));
    }

  }
      
  // When transferring flags we don't care about the input params we take
  // what is stored
  if(doFlag_p){
    nx_p=nx;
    ny_p=ny;
    nchan_p=nchan;
    npol_p=npol;
    csys_p=*tempCoordsys;
    phaseCenter_p=phcen;
  }
        
  delete tempCoordsys;
  return true;

}
int MSUVBin::recoverGridInfo(const std::string& msname){
	outMsPtr_p=std::make_shared<MeasurementSet>(msname, Table::Update);
	if(!outMsPtr_p->keywordSet().isDefined("MSUVBIN")){
		throw(AipsError("The ms "+msname+" was not made with the UV binner"));
	}
	Record rec=outMsPtr_p->keywordSet().asRecord("MSUVBIN");
	rec.get("nx", nx_p);
	rec.get("ny", ny_p);
	rec.get("nchan", nchan_p);
	rec.get("npol", npol_p);
	LogIO os(LogOrigin("MSUVBin", "recoverInfo", WHERE));
	os << "Output is a binned ms of "<< nx_p << " by " << ny_p << " with "<< npol_p << " pol and "<< nchan_p << " channel " << endl;
	CoordinateSystem *tempCoordsys;
	tempCoordsys=CoordinateSystem::restore(rec, "csys");
	if(tempCoordsys==NULL)
		throw(AipsError("could recover grid info from ms"));
	csys_p=*tempCoordsys;
	delete tempCoordsys;
	numVis_p.resize();
	rec.get("numvis", numVis_p);
	sumWeight_p.resize();
	rec.get("sumweight", sumWeight_p);
	return outMsPtr_p->nrow();
	

}

void MSUVBin::storeGridInfo(){
  //cerr << "numVis " << numVis_p << endl;
  //cerr << "sumWgt " << sumWeight_p << endl;
  if(existOut_p){
    outMsPtr_p->rwKeywordSet().asrwRecord("MSUVBIN").define("numvis", numVis_p);
    outMsPtr_p->rwKeywordSet().asrwRecord("MSUVBIN").define("sumweight", sumWeight_p);
    return;
  }
	Record rec;
	rec.define("nx", nx_p);
	rec.define("ny", ny_p);
	rec.define("nchan", nchan_p);
	rec.define("npol", npol_p);
	rec.define("numvis", numVis_p);
	rec.define("sumweight", sumWeight_p);
	csys_p.save(rec, "csys");
	outMsPtr_p->rwKeywordSet().defineRecord("MSUVBIN", rec);


}
void MSUVBin::setTileCache()
{
	if(outMsPtr_p->tableType() ==Table::Memory){
		return;
	}
	const ColumnDescSet & cds = outMsPtr_p->tableDesc ().columnDescSet ();

	//uInt startrow = 0;

	Vector<std::string> columns (6);
	columns (0) = MS::columnName (MS::DATA);            // complex
	columns (1) = MS::columnName (MS::FLAG);            // boolean
	columns (2) = MS::columnName (MS::WEIGHT_SPECTRUM); // float
	columns (3) = MS::columnName (MS::WEIGHT);          // float
	columns (4) = MS::columnName (MS::SIGMA);           // float
	columns (5) = MS::columnName (MS::UVW);             // double

	for (unsigned int k = 0; k < columns.nelements (); ++k) {

		if (! cds.isDefined (columns (k)))
		{
			continue;
		}

		try {
			//////////////////
			//////Temporary fix for virtual ms of multiple real ms's ...miracle of statics
			//////setting the cache size of hypercube at row 0 of each ms.
			///will not work if each subms of a virtual ms has multi hypecube being
			///accessed.

			{
				bool usesTiles=false;
				std::string dataManType = RODataManAccessor (*outMsPtr_p, columns[k], true).dataManagerType ();
				//cerr << "column " << columns[k] << " dataman "<< dataManType << endl;
				usesTiles = casacore::StringContains(dataManType, "Tiled");
				if(usesTiles){
					ROTiledStManAccessor tacc (*outMsPtr_p, columns[k], true);
					tacc.clearCaches (); //One tile only for now ...seems to work faster





					/// If some bucketSize is 0...there is trouble in setting cache
					/// but if slicer is used it gushes anyways if one does not set cache
					/// need to fix the 0 bucket size in the filler anyways...then this is not needed


					tacc.setCacheSize (0, 1);


				}
			}
		}
		catch (AipsError x) {
			//  cerr << "Data man type " << dataManType << "  " << dataManType.contains ("Tiled") << "  && " << (!String (cdesc.dataManagerGroup ()).empty ()) << endl;
			//  cerr << "Failed to set settilecache due to " << x.getMesg () << " column " << columns[k]  <<endl;
			//It failed so leave the caching as is
			continue;
	    }
	}

}

bool MSUVBin::fillOutputMS(){
  //  Double imagevol=Double(nx_p)*Double(ny_p)*Double(npol_p)*Double(nchan_p)*12.0/1e6; //in MB
  // Double memoryMB=Double(HostInfo::memoryFree())/1024.0 ;
  bool retval;
  retval= fillNewBigOutputMS();
  return retval;
}

bool MSUVBin::fillNewBigOutputMS(){
	if(mss_p.nelements()==0)
		throw(AipsError("No valid input MSs defined"));
	Vector<double> incr;
	Vector<int> cent;
	Matrix<double> uvw;
        double numOfFlagsBefore=0;
        double numOfFlagsAfter=0;
	//need to build or recover csys at this stage
	makeCoordsys();
	double reffreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
	int nrrows=makeUVW(reffreq, incr, cent, uvw);
	Vector<bool> rowFlag(nrrows);
	Vector<int> ant1(nrrows);
	Vector<int> ant2(nrrows);
	Vector<double> timeCen(nrrows);
	Matrix<float> wght(npol_p, nrrows);
	createOutputMS(nrrows);
	setTileCache();
	MSColumns msc(*outMsPtr_p);
	vi::VisibilityIterator2 iter(mss_p, vi::SortColumns(), doFlag_p);
	vi::VisBuffer2* vb=iter.getVisBuffer();
	iter.originChunks();
	iter.origin();
	if(existOut_p){
		msc.weight().getColumn(wght);
		msc.flagRow().getColumn(rowFlag);
		msc.antenna1().getColumn(ant1);
		msc.antenna2().getColumn(ant2);
		msc.time().getColumn(timeCen);
		msc.uvw().getColumn(uvw);
		
	}
	else{
		wght.set(0.0);
		rowFlag.set(true);
		timeCen.set(vb->time()(0));
	}
	////////////////////////////////////////////////
	Cube<Complex> convFunc;
	Vector<int> convSupport;
	double wScale;
	int convSampling, convSize;
	if(doW_p){
	  makeWConv(iter, convFunc, convSupport, wScale, convSampling, convSize);
	  //makeSFConv(convFunc, convSupport, wScale, convSampling, convSize);
	  // cerr << "convSupport0 " << convFunc.shape() << "   " << convSupport << endl;
	}
	/////////////////////////////////////////////////
	int usableNchan=int(double(HostInfo::memoryFree())*memFraction_p*1024.0/double(npol_p)/double(nx_p*ny_p)/(doW_p ? 16.0: 12.0));
	if(usableNchan < nchan_p)
	  cerr << "Maximum nchan per pass " << min(usableNchan, nchan_p) << endl;
	int npass=nchan_p%usableNchan==0 ? nchan_p/usableNchan : nchan_p/usableNchan+1;
	if(npass >1)
	  cerr << "Due to lack of memory will be doing  " << npass << " passes through data"<< endl;
	for (int pass=0; pass < npass; ++pass){
		int startchan=pass*usableNchan;
		int endchan=pass==nchan_p/usableNchan ? nchan_p%usableNchan+ startchan-1 : (pass+1)*usableNchan -1 ;

		Cube<Complex> grid(npol_p, endchan-startchan+1, nrrows);
		//cerr << "shape " << grid.shape() << endl;
		Cube<Complex> wghtSpec;
		Cube<float> realWghtSpec(npol_p, endchan-startchan+1, nrrows);
		Cube<float> imagWghtSpec;
		Cube<bool> flag(npol_p, endchan-startchan+1, nrrows);
		//Matrix<Int> locuv;


		iter.originChunks();
		iter.origin();
		vbutil_p=VisBufferUtil(*vb);
		if(existOut_p){
			//recover the previous data for summing
			Slicer elslice(IPosition(2, 0, startchan), IPosition(2,npol_p, endchan-startchan+1));
			msc.data().getColumn(elslice, grid);
			msc.weightSpectrum().getColumn(elslice, realWghtSpec);
			msc.flag().getColumn(elslice, flag);
			wghtSpec.resize(realWghtSpec.shape());
			setReal(wghtSpec, realWghtSpec);
			if(outMsPtr_p->tableDesc().columnDescSet().isDefined("IMAGINARY_WEIGHT_SPECTRUM")){
			   ArrayColumn<float> imagWgtSpecCol(*outMsPtr_p, "IMAGINARY_WEIGHT_SPECTRUM");
			   imagWghtSpec.resize(realWghtSpec.shape());
			   imagWgtSpecCol.getColumn(elslice, imagWghtSpec);
			   setImag(wghtSpec, imagWghtSpec);
			}
			if(doW_p){
			  imagWghtSpec.resize();
			  realWghtSpec.resize();
			}
			//multiply the data with weight here
			{
			  for (int iz=0; iz< grid.shape()(2); ++iz){
			    for(int iy=0; iy < grid.shape()(1); ++iy){
			      for(int ix=0; ix < grid.shape()(0); ++ix){
				grid(ix,iy,iz)= grid(ix,iy,iz)*wghtSpec(ix,iy,iz);
			      }
			    }
			  }
			}
			if(!doW_p)
			  wghtSpec.resize();
			

		}
		else{
			grid.set(Complex(0));
			if(doW_p){
			  wghtSpec.resize(realWghtSpec.shape());
			  wghtSpec.set(0);
			  realWghtSpec.resize();
			}
			realWghtSpec.set(0);
			flag.set(true);
		       
			//cerr << "Zeroing  grid " << grid.shape() << endl;
			//outMsPtr_p->addRow(nrrows, true);
		}
		if(npass > 1)
		  cerr <<"Pass " << pass ;
		ProgressMeter pm(1.0, double(nrrows),"Gridding data",
                         "", "", "", true);
		double rowsDone=0.0;
		//cerr << "Before: Num of flagged model " << ntrue(uvw.row(2) ==(-666.0)) << endl;
                
     for (iter.originChunks(); iter.moreChunks(); iter.nextChunk()){
	for(iter.origin(); iter.more(); iter.next()){
	  if(doFlag_p){
            numOfFlagsBefore += ntrue(vb->flagCube());
	    //cerr << " before " << ntrue(vb->flagCube()) << endl;
	    Cube<bool> datFlag=vb->flagCube();
	    locateFlagFromGrid(*vb, datFlag,
				 realWghtSpec,
				flag, rowFlag, uvw, ant1,
			       ant2, timeCen, startchan, endchan);
	    //cerr << " after " << ntrue(datFlag) << endl;
            numOfFlagsAfter += ntrue(datFlag);
	    iter.writeFlag(datFlag);

	  }
	  else{
	    if(doW_p){
	      //gridDataConv(*vb, grid, wght, wghtSpec,flag, rowFlag, uvw,
	      //		 ant1,ant2,timeCen, startchan, endchan, convFunc, convSupport, wScale, convSampling);
	      gridDataConvThr(*vb, grid, wghtSpec,flag, rowFlag, uvw,
			      ant1,ant2,timeCen, startchan, endchan, convFunc, convSupport, wScale, convSampling);
	      
	    }
	    else{
	    gridData(*vb, grid, wght, realWghtSpec,flag, rowFlag, uvw,
	             ant1,ant2,timeCen, startchan, endchan);
	    }
	    
	    
	  }
	  rowsDone+=double(vb->nRows());
	  
	  
	  
	  pm.update(rowsDone);
     
	  
	}

     }
  
       imagWghtSpec.resize();
       if(doW_p){
	  realWghtSpec.resize(wghtSpec.shape());
	  realWghtSpec=real(wghtSpec);
	  imagWghtSpec.resize(wghtSpec.shape());
	  imagWghtSpec=imag(wghtSpec);
       }
       else{
	 wghtSpec.resize(realWghtSpec.shape());
	 wghtSpec.set(0.0);
	 setReal(wghtSpec, realWghtSpec);
       }

     //Weight Correct the data
       {
	 for (int iz=0; iz< grid.shape()(2); ++iz){
	   /*	   Float medweight= 0.0;
	   if(max(abs(wghtSpec.xyPlane(iz))) > 0.0){
	       medweight=median(wghtSpec.xyPlane(iz));
	       medweight
	   }
	   */
	 /* if(max(wghtSpec.xyPlane(iz)) > 0.0)
	   cerr << iz << " median " << median(wghtSpec.xyPlane(iz)) << " min " << min(wghtSpec.xyPlane(iz)) << " max " << max(wghtSpec.xyPlane(iz)) << endl;
	 */
	   
	 for(int iy=0; iy < grid.shape()(1); ++iy){
	   for(int ix=0; ix < grid.shape()(0); ++ix){
	     if(!flag(ix,iy,iz) &&  wghtSpec(ix,iy, iz) > 0.0){
	       grid(ix,iy, iz)=grid(ix,iy,iz)/wghtSpec(ix,iy,iz);
	     }
	     else{
	       grid(ix,iy,iz)=0.0;
	       wghtSpec(ix,iy,iz)=0.0;
	     }
	 
	     //grid(ix,iy,iz)= (!flag(ix,iy,iz) && fabs(wghtSpec(ix,iy, iz)) > 1e-3*medweight) ? grid(ix,iy,iz)/wghtSpec(ix,iy,iz): Complex(0);
	   }
	 }
	   
	  
	 } // iz
       }
       
       //cerr << "After: Num of flagged model " << ntrue(uvw.row(2) ==(-666.0)) << endl;
       saveData(grid, flag, rowFlag, realWghtSpec, uvw, ant1, ant2, timeCen, startchan, endchan, imagWghtSpec);
	}
        if(doFlag_p){
          LogIO os(LogOrigin("MSUVBin", "TransferFlags", WHERE));
          os  << "Number of flags before transfer " << numOfFlagsBefore << "\n";
          os << "Number of flags after transfer " << numOfFlagsAfter   << LogIO::POST;
}
	storeGridInfo();
	return true;
}

bool MSUVBin::fillSmallOutputMS(){
	if(mss_p.nelements()==0)
		throw(AipsError("No valid input MSs defined"));
	Vector<double> incr;
	Vector<int> cent;
	Matrix<double> uvw;
	//need to build or recover csys at this stage
	makeCoordsys();
	double reffreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
	int nrrows=makeUVW(reffreq, incr, cent, uvw);
	Cube<Complex> grid(npol_p, nchan_p, nrrows);
	Matrix<float> wght(npol_p, nrrows);
	Cube<float> wghtSpec(npol_p, nchan_p, nrrows);
	Cube<bool> flag(npol_p, nchan_p, nrrows);
	Vector<bool> rowFlag(nrrows);
	Vector<int> ant1(nrrows);
	Vector<int> ant2(nrrows);
	Vector<double> timeCen(nrrows);
	createOutputMS(nrrows);
	Matrix<int> locuv;
	vi::VisibilityIterator2 iter(mss_p, vi::SortColumns(), false);
	vi::VisBuffer2* vb=iter.getVisBuffer();
	
	iter.originChunks();
	iter.origin();
	vbutil_p=VisBufferUtil(*vb);
	if(existOut_p){
        //recover the previous data for summing

		MSColumns msc(*outMsPtr_p);
		msc.data().getColumn(grid);
		msc.weightSpectrum().getColumn(wghtSpec);
		msc.weight().getColumn(wght);
		msc.flag().getColumn(flag);
		msc.flagRow().getColumn(rowFlag);
		msc.antenna1().getColumn(ant1);
		msc.antenna2().getColumn(ant2);
		msc.time().getColumn(timeCen);
		msc.uvw().getColumn(uvw);
	}
	else{
		grid.set(Complex(0));
		wght.set(0);
		wghtSpec.set(0);
		flag.set(true);
		rowFlag.set(true);
		//cerr << "SETTING time to val" << vb->time()(0) << endl;
		timeCen.set(vb->time()(0));
		//outMsPtr_p->addRow(nrrows, true);
	}
	ProgressMeter pm(1.0, double(nrrows),"Gridding data",
                         "", "", "", true);
	double rowsDone=0.0;
	for (iter.originChunks(); iter.moreChunks(); iter.nextChunk()){
	  for(iter.origin(); iter.more(); iter.next()){
	    locateuvw(locuv, incr, cent, vb->uvw());
	    gridData(*vb, grid, wght, wghtSpec,flag, rowFlag, uvw,
		     ant1,ant2,timeCen, locuv);
	    rowsDone+=double(vb->nRows());
	    pm.update(rowsDone);
	  }
		      
	}

	saveData(grid, flag, rowFlag, wghtSpec, wght, uvw, ant1, ant2, timeCen);
	storeGridInfo();
	return true;
}

bool MSUVBin::fillBigOutputMS(){

	if(mss_p.nelements()==0)
			throw(AipsError("No valid input MSs defined"));
	Vector<double> incr;
	Vector<int> cent;
	Matrix<double> uvw;
	//need to build or recover csys at this stage
	makeCoordsys();
	double reffreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
	int nrrows=makeUVW(reffreq, incr, cent, uvw);
	createOutputMS(nrrows);
	if(!existOut_p)
	  MSColumns(*outMsPtr_p).uvw().putColumn(uvw);
	nrrows=0;
	for (unsigned int k=0; k < mss_p.nelements() ; ++k)
	  nrrows+=(mss_p[k])->nrow();
	
	vi::VisibilityIterator2 iter(mss_p, vi::SortColumns(), false);
	vi::VisBuffer2* vb=iter.getVisBuffer();
	iter.originChunks();
	iter.origin();
	vbutil_p=VisBufferUtil(*vb);
	Matrix<int> locuv;
	
	ProgressMeter pm(1.0, double(nrrows),"Gridding data",
                         "", "", "", true);
	double rowsDone=0.0;
	for (iter.originChunks(); iter.moreChunks(); iter.nextChunk()){
				for(iter.origin(); iter.more(); iter.next()){
	
				  //locateuvw(locuv, incr, cent, vb->uvw());
				  inplaceGridData(*vb);
					//
					//gridData(*vb, grid, wght, wghtSpec,flag, rowFlag, uvw,
					//		ant1,ant2,timeCen, locuv);
				  rowsDone+=double(vb->nRows());
				  pm.update(rowsDone);
				}
	}
	
	if(!existOut_p){
		fillSubTables();
	}
	////Need to do the weight calculation here from spectral weight.
	weightSync();
	storeGridInfo();
	return true;
}

int MSUVBin::makeUVW(const double reffreq, Vector<double>& increment,
		Vector<int>& center, Matrix<double>& uvw){
		Vector<int> shp(2);
		shp(0)=nx_p; shp(1)=ny_p;
		int directionIndex=csys_p.findCoordinate(Coordinate::DIRECTION);
		DirectionCoordinate thedir=csys_p.directionCoordinate(directionIndex);
		Coordinate *ftcoord=thedir.makeFourierCoordinate(Vector<bool>(2, true), shp);
		increment=ftcoord->increment();
		increment *= C::c/reffreq;
		//Vector<Float> scale(2);
		//scale(0)=1.0/(nx_p*thedir.increment()(0));
		//scale(1)=1.0/(ny_p*thedir.increment()(1));
		center.resize(2);
		center(0)=nx_p/2;
		center(1)=ny_p/2;		
		Vector<int> npix(2);
		npix(0)=nx_p;
		npix(1)=ny_p;
		uvw.resize(3, nx_p*ny_p);
		uvw.set(-666.0);
		Vector<double> px(2);
		Vector<double> wld(2);
		double lambd=C::c/reffreq;
		int counter=0;
	    for (int k=0; k < ny_p;++k ){
	    	px(1)=double(k);
	    	//px(1)=Double(k-ny_p/2)*C::c/reffreq*scale(1);
	    	for(int j=0; j < nx_p; ++j){
	    		//px(0)=Double(j-nx_p/2)*C::c/reffreq*scale(0);
	    		//uvw(0, k*nx_p+j)=px(0);
	    		//uvw(1, k*nx_p+j)=px(1);
	    		//wld(0)=Double(j);
	    		//wld(1)=Double(k);
	    		px(0)=double(j);
	    		if(ftcoord->toWorld(wld, px)){
	    			//cerr << "wld " << wld*C::c/reffreq << " px " << uvw(0,k*nx_p+j) << ", "<< uvw(1, k*nx_p+j) << endl;
	    			uvw(0, k*nx_p+j)=wld(0)*lambd;
	    			uvw(1, k*nx_p+j)=wld(1)*lambd;
	    			++counter;
	    		}
	    	}
	    }
		return counter;
}
void MSUVBin::makeCoordsys(){

	//if outMS already has the coordsys..it is recovered
	if(existOut_p)
		return;
	//
	Matrix<double> xform(2,2);
	xform=0.0;xform.diagonal()=1.0;
	MVAngle ra=phaseCenter_p.getAngle("rad").getValue()(0);
	ra(0.0);
	MVAngle dec=phaseCenter_p.getAngle("rad").getValue()(1);

	DirectionCoordinate myRaDec(MDirection::Types(phaseCenter_p.getRefPtr()->getType()),
			Projection::SIN,
			ra.radian(), dec.radian(),
			deltas_p(0), deltas_p(1),
			xform,
		      double(nx_p)/2.0, double(ny_p)/2.0);

	//Now to the spectral part
	//LSRK frame unless REST
	MFrequency::Types outFreqFrame=MFrequency::LSRK;
	Vector<MFrequency::Types> typesInData;
	MSUtil::getSpectralFrames(typesInData, *(mss_p[0]));
	if(anyEQ(typesInData, MFrequency::REST))
		outFreqFrame=MFrequency::REST;
	//make freqstart the centre of channel
	freqStart_p=freqStart_p+freqStep_p/2.0;
	SpectralCoordinate mySpectral(outFreqFrame, freqStart_p, freqStep_p, 0.0);
	MSColumns msc(*mss_p[0]);
	int ddId=msc.dataDescId()(0);
	int firstPolId=msc.dataDescription().polarizationId()(ddId);
	int polType = Vector<int>(msc.polarization().corrType()(firstPolId))(0);
	bool isCircular=true;
	if (polType>=Stokes::XX && polType<=Stokes::YY)
		isCircular=false;

	if(isCircular){
		if(npol_p==4){
			whichStokes_p.resize(4);

			whichStokes_p(0)=Stokes::RR; whichStokes_p(1)=Stokes::RL;
			      whichStokes_p(2)=Stokes::LR; whichStokes_p(3)=Stokes::LL;
		}
		else if(npol_p==2){
			whichStokes_p.resize(2);
			whichStokes_p(0)=Stokes::RR; whichStokes_p(1)=Stokes::LL;
		}
		else if(npol_p==1){
			whichStokes_p.resize(1);
			whichStokes_p(0)=Stokes::RR;
		}
	}
	else{
		if(npol_p==4){
			whichStokes_p.resize(4);
			whichStokes_p(0)=Stokes::XX; whichStokes_p(1)=Stokes::XY;
			whichStokes_p(2)=Stokes::YX; whichStokes_p(3)=Stokes::YY;
		}
		else if(npol_p==2){
			whichStokes_p.resize(2);
			whichStokes_p(0)=Stokes::XX; whichStokes_p(1)=Stokes::YY;
		}
		else if(npol_p==1){
			whichStokes_p.resize(1);
			whichStokes_p(0)=Stokes::XX;
		}
	}
	StokesCoordinate myStokes(whichStokes_p);
	csys_p=CoordinateSystem();
	csys_p.addCoordinate(myRaDec);
	csys_p.addCoordinate(myStokes);
	csys_p.addCoordinate(mySpectral);
	ObsInfo obsinf;
	obsinf.setObsDate(msc.timeMeas()(0));
	obsinf.setTelescope(msc.observation().telescopeName()(0));
	obsinf.setPointingCenter(phaseCenter_p.getValue());
	csys_p.setObsInfo(obsinf);
}

void MSUVBin::locateuvw(Matrix<int>& locuv, const Vector<double>& increment,
		const Vector<int>& center, const Matrix<double>& uvw){
	locuv.resize(2, uvw.shape()(1));
	for (int k=0; k <uvw.shape()(1); ++k){
		for(int j=0; j < 2; ++j)
			locuv(j,k)=int(double(center(j))+uvw(j,k)/increment(j)+0.5);
	}


}
  bool MSUVBin::datadescMap(const vi::VisBuffer2& vb, double& fracbw){
	polMap_p.resize(vb.nCorrelations());
	polMap_p.set(-1);
	//Should ultimately find the real polarization in case it is a  non common MS
	if(npol_p==4){
		if( polMap_p.nelements()==4)
			indgen(polMap_p);
		if(polMap_p.nelements()==2){
			polMap_p(0)=0;
			polMap_p(1)=3;
		}
		//This case sounds bad
		if(polMap_p.nelements()==1)
			polMap_p(0)=0;
	}
	if(npol_p==2){
		if( polMap_p.nelements()==4){
			polMap_p(0)=0;
			polMap_p(3)=1;
		}
		if(polMap_p.nelements()==2)
			indgen(polMap_p);
		//again a bad case ...not resolving this here
		if(polMap_p.nelements()==1)
			polMap_p(0)=0;
	}
	else if(npol_p==1){
		polMap_p(0)=0;
		if(polMap_p.nelements()==2)
		  polMap_p(1)=0;
		if(polMap_p.nelements()==4)
		  polMap_p(3)=0;
	}
	////Now to chanmap
	fracbw=0.0;
	Vector<double> f(1);
	Vector<double> c(1,0.0);
	SpectralCoordinate spec=csys_p.spectralCoordinate(2);
	Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
	//Vector<Double> visFreq;
	//vbutil_p.convertFrequency(visFreq, vb, MFrequency::LSRK);
	chanMap_p.resize(visFreq.nelements());
	chanMapRev_p.resize(nchan_p);
	for (int chan=0; chan < nchan_p; ++chan){
	  chanMapRev_p[chan].resize();
	}
	chanMap_p.set(-1);
	for (int chan=0; chan < vb.nChannels(); ++chan){
		f[0]=visFreq[chan];
	
		if(spec.toPixel(c,f)){
		  
		  int pixel=int(floor(c(0)+0.5));  // round to chan freq at chan center
		  //cout << " pixel " << pixel << " " << c  << " f " << f << " chan " << chan << endl;
			if(pixel > -1 && pixel< nchan_p){
				chanMap_p(chan)=pixel;
				chanMapRev_p[pixel].resize(chanMapRev_p[pixel].nelements()+1, true);
				chanMapRev_p[pixel][chanMapRev_p[pixel].nelements()-1]=chan;
				c[0]=pixel;
				spec.toWorld(f, c);
				//cout << " pixel " << pixel << " chan " << chan << endl;
				if((abs(visFreq[chan]-f[0])/f[0]) > fracbw)
				  fracbw=(abs(visFreq[chan]-f[0])/f[0]);
			}
		}
	}

	///////////////////////
	//cout << "spw" << vb.spectralWindows()(0) << "  rowid " << vb.rowIds()(0) << " max " << max(chanMap_p) << " sum "<< ntrue(chanMap_p > -1) << endl;
	/*if( ntrue(chanMap_p > -1) > 0){
	  for (uInt k=0; k < visFreq.nelements() ; ++k){
	    if(chanMap_p(k) > -1){
	      cerr << "  " <<k<< "  "<<  visFreq[k] << " =  "  << chanMap_p[k];
	    }
	  }
	  cerr <<endl;
	  cerr << "*************************************" << endl;

	}
	*/
	////////////////////////////////////
	//cerr << "spw " << vb.spectralWindows() << " fracbw " << fracbw << endl;
	if(allLT(chanMap_p ,0)  ||  allLT(polMap_p , 0))
	  return false;

	return true;
}

  void MSUVBin::weightSync(){
    MSColumns msc(*outMsPtr_p);
    Matrix<float> wght(npol_p, outMsPtr_p->nrow());
    Matrix<float> wghtSpec;
    for (unsigned int row=0; row < outMsPtr_p->nrow(); ++row){
      for (unsigned int pol=0; pol < wght.shape()(0); ++pol){
	
	wghtSpec=msc.weightSpectrum().get(row);
//cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
	    wght(pol,row)=median(wghtSpec.row(pol));
	     //cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
      }
    }
    msc.weight().putColumn(wght);	
    Matrix<float> sigma(wght.shape());
    for (unsigned int k=0; k<wght.shape()[1]; ++k)
      for (unsigned int j=0; j<wght.shape()[0]; ++j)
	sigma(j,k)=wght(j,k)>0.0 ? 1/sqrt(wght(j,k)) :0.0;
    msc.sigma().putColumn(sigma);


  }

void MSUVBin::inplaceGridData(const vi::VisBuffer2& vb){
	//we need polmap and chanmap;
        // no point of proceeding if nothing maps in this vb
  double fracbw;
  if(!datadescMap(vb, fracbw)) return;
  //cerr << "fracbw " << fracbw << endl; 

  if(fracbw >0.05)
    inplaceLargeBW(vb);
  else
    inplaceSmallBW(vb);



		
}

  void MSUVBin::inplaceLargeBW(const vi::VisBuffer2& vb){
	//Dang i thought the new vb will return Data or FloatData if correctedData was
	//not there
	bool hasCorrected=!(MSMainColumns(vb.ms()).correctedData().isNull());
	int nrows=vb.nRows();
	//	Cube<Complex> grid(npol_p, nchan_p, nrows);
	//	Matrix<Float> wght(npol_p,nrows);
	//	Cube<Float> wghtSpec(npol_p,nchan_p,nrows);
	//	Cube<Bool> flag(npol_p, nchan_p,nrows);
	//	Vector<Bool> rowFlag(nrows);
	//	Matrix<Double> uvw(3, nrows);
	//	Vector<Int> ant1(nrows);
	//	Vector<Int> ant2(nrows);
	//	Vector<Double> timeCen(nrows);
	//	Vector<uInt> rowids(nrows);
	//cerr << outMsPtr_p.null() << endl;
	MSColumns msc(*outMsPtr_p);
	SpectralCoordinate spec=csys_p.spectralCoordinate(2);
	DirectionCoordinate thedir=csys_p.directionCoordinate(0);
	Vector<float> scale(2);
	scale(0)=fabs(nx_p*thedir.increment()(0))/C::c;
	scale(1)=fabs(ny_p*thedir.increment()(1))/C::c;
	///Index
	Vector<int> rowToIndex(nx_p*ny_p, -1);
	Matrix<int> locu(vb.nChannels(), nrows, -1);
	Matrix<int> locv(vb.nChannels(), nrows, -1);
	Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
	Vector<double> phasor;
	Matrix<double> eluvw;
	bool needRot=vbutil_p.rotateUVW(vb, phaseCenter_p, eluvw, phasor);
	int numUniq=0;
	for (int k=0; k <nrows; ++k){
	  for(int chan=0; chan < vb.nChannels(); ++chan ){
	    if(chanMap_p(chan) >=0){
	      locv(chan, k)=int(double(ny_p)/2.0+eluvw(1,k)*visFreq(chan)*scale(1)+0.5);
	      locu(chan, k)=int(double(nx_p)/2.0+eluvw(0,k)*visFreq(chan)*scale(0)+0.5);
	      int newrow=locv(chan, k)*nx_p+locu(chan, k);
	      if(rowToIndex[newrow] <0){ 
		rowToIndex[newrow]=numUniq;
		++numUniq;
	      }
	    }
	  }
	}
	//cerr << "numrows " << vb.nRows() << " nuniq " << numUniq << endl;
	Cube<Complex> grid(npol_p, nchan_p, numUniq);
	Matrix<float> wght(npol_p,numUniq);
	Cube<float> wghtSpec(npol_p,nchan_p,numUniq);
	Cube<bool> flag(npol_p, nchan_p,numUniq);
	Vector<bool> rowFlag(numUniq);
	Matrix<double> uvw(3, numUniq);
	Vector<int> ant1(numUniq);
	Vector<int> ant2(numUniq);
	Vector<double> timeCen(numUniq);
	Vector<unsigned int> rowids(numUniq);
	Vector<bool> rowvisited(numUniq, false);
	
	Vector<double> invLambda=visFreq/C::c;
	Vector<double> phasmult(vb.nChannels(),0.0);
	for (int k=0; k < nrows; ++k){ 
	  if(needRot)
	    phasmult=phasor(k)*invLambda;
	 for(int chan=0; chan < vb.nChannels(); ++chan ){
	   if(chanMap_p(chan) >=0){ 
	     //Have to reject uvws out of range.
	     if(locu(chan,k) > -1 && locu(chan, k) < nx_p && locv(chan,k)> -1 && locv(chan,k) < ny_p){
	       int newrow=locv(chan,k)*nx_p+locu(chan,k);
		int actrow=rowToIndex[newrow];
		rowids[actrow]=static_cast<unsigned int>(newrow);
		if(!rowvisited[actrow]){
		  rowvisited[actrow]=true;
		  rowFlag[actrow]=msc.flagRow()(newrow);
		  wghtSpec[actrow]=msc.weightSpectrum().get(newrow);
		  flag[actrow]=msc.flag().get(newrow);
		  uvw[actrow]=msc.uvw().get(newrow);
		  ant1[actrow]=msc.antenna1()(newrow);
		  ant2[actrow]=msc.antenna2()(newrow);
		  timeCen[actrow]=msc.time()(newrow);
		  grid[actrow]=msc.data().get(newrow);
		}
		if(rowFlag[actrow] && !(vb.flagRow()(k))){
		  //	  cerr << newrow << " rowFlag " << rowFlag[actrow] <<" rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,actrow) << endl;
		  rowFlag[actrow]=false;
		  uvw(2,actrow)=eluvw(2,k);
		  //	  cerr << newrow << " rowFlag " << rowFlag[actrow] <<" rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,actrow) << endl;
		  ant1[actrow]=vb.antenna1()(k);
		  ant2[actrow]=vb.antenna2()(k);
		  timeCen[actrow]=vb.time()(k);		  
		}
		for(int pol=0; pol < vb.nCorrelations(); ++pol){
		  if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) && (vb.weight()(pol,k)>0.0)){		    
		    Complex toB=hasCorrected ? vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k):
		      vb.visCube()(pol,chan,k)*vb.weight()(pol,k);
		    if(needRot){
		      double s, c;
		      SINCOS(phasmult(chan), s, c);
		      Complex elphas(c, s);
		      toB *= elphas;
		    }
			grid(polMap_p(pol),chanMap_p(chan),actrow)
			  = (grid(polMap_p(pol),chanMap_p(chan),actrow)*wghtSpec(polMap_p(pol),chanMap_p(chan),actrow)
			     + toB)/(vb.weight()(pol,k)+wghtSpec(polMap_p(pol),chanMap_p(chan),actrow));
			flag(polMap_p(pol),chanMap_p(chan),actrow)=false;
			//cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
			//wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
			wghtSpec(polMap_p(pol),chanMap_p(chan),actrow) += vb.weight()(pol,k);
		  }
		}
	     }
	   }
	   //This should go for later
	   /*for (Int pol=0; pol < wght.shape()(0); ++pol){
	     //cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
	     wght(pol,actrow)=median(wghtSpec.xyPlane(actrow).row(pol));
	     //cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
	     }*/
	 }
	}
	//now lets put back the stuff
	//cerr << "rowids " << rowids << endl;
	RefRows elrow(rowids);
	msc.flagRow().putColumnCells(elrow, rowFlag);
	//reference row
	//Matrix<Complex>matdata(grid.xyPlane(k));
	msc.data().putColumnCells(elrow, grid);
	//Matrix<Float> matwgt(wghtSpec.xyPlane(k));
	msc.weightSpectrum().putColumnCells(elrow, wghtSpec);
	//Matrix<Bool> matflag(flag.xyPlane(k));
	msc.flag().putColumnCells(elrow, flag);
	//Vector<Double> vecuvw(uvw.column(k));
	msc.uvw().putColumnCells(elrow, uvw);
	//cerr << "ant1 " << ant1 << endl;
	msc.antenna1().putColumnCells(elrow, ant1);
	msc.antenna2().putColumnCells(elrow, ant2);
	msc.time().putColumnCells(elrow, timeCen);
	//outMsPtr_p->flush(true);
	///////


  }

  void MSUVBin::inplaceSmallBW(const vi::VisBuffer2& vb){
	//Dang i thought the new vb will return Data or FloatData if correctedData was
	//not there
	bool hasCorrected=!(MSMainColumns(vb.ms()).correctedData().isNull());
	int nrows=vb.nRows();
	MSColumns msc(*outMsPtr_p);
	SpectralCoordinate spec=csys_p.spectralCoordinate(2);
	double refFreq;
	spec.toWorld(refFreq, double(nchan_p)/2.0);
	DirectionCoordinate thedir=csys_p.directionCoordinate(0);
	Vector<float> scale(2);
	scale(0)=(nx_p*thedir.increment()(0))/C::c;
	scale(1)=(ny_p*thedir.increment()(1))/C::c;
	///Index
	Vector<int> rowToIndex(nx_p*ny_p, -1);
	Vector<int> locu(nrows, -1);
	Vector<int> locv(nrows, -1);
	Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
	int numUniq=0;
	Vector<double> phasor;
	Matrix<double> eluvw;
	eluvw=vb.uvw();
	bool needRot=vbutil_p.rotateUVW(vb, phaseCenter_p, eluvw, phasor);
	//cerr << "SHAPES " << eluvw.shape() << "    " << vb.uvw().shape() << endl;
	for (int k=0; k <nrows; ++k){
	  locv(k)=int(double(ny_p)/2.0+eluvw(1,k)*refFreq*scale(1)+0.5);
	  locu(k)=int(double(nx_p)/2.0+eluvw(0,k)*refFreq*scale(0)+0.5);
	  //cerr << "locu " << locu(k) << " locv " << locv(k) <<  " eluvw " << eluvw(0,k) << "  uvw " << vb.uvw()(0,k) << endl;
	  if(locu(k) > -1 && locu(k) < nx_p && locv(k)> -1 && locv(k) < ny_p){
		int newrow=locv(k)*nx_p+locu(k);
		if(rowToIndex[newrow] <0){ 
		  rowToIndex[newrow]=numUniq;
		  ++numUniq;
		}
	      }
	    
	}
  
	//cerr << "numrows " << vb.nRows() << " nuniq " << numUniq << endl;
	Cube<Complex> grid(npol_p, nchan_p, numUniq);
	Matrix<float> wght(npol_p,numUniq);
	Cube<float> wghtSpec(npol_p,nchan_p,numUniq);
	Cube<bool> flag(npol_p, nchan_p,numUniq);
	Vector<bool> rowFlag(numUniq);
	Matrix<double> uvw(3, numUniq);
	Vector<int> ant1(numUniq);
	Vector<int> ant2(numUniq);
	Vector<double> timeCen(numUniq);
	Vector<unsigned int> rowids(numUniq);
	Vector<bool> rowvisited(numUniq, false);
	
	Vector<double> invLambda=visFreq/C::c;
	for (int k=0; k < nrows; ++k){
	  
	  if(locu(k) > -1 && locu(k) < nx_p && locv(k)> -1 && locv(k) < ny_p){
	    int newrow=locv(k)*nx_p+locu(k);
	    int actrow=rowToIndex[newrow];
	    rowids[actrow]=static_cast<unsigned int>(newrow);
	    if(!rowvisited[actrow]){
	      rowvisited[actrow]=true;
	      rowFlag[actrow]=msc.flagRow()(newrow);
	      wghtSpec[actrow]=msc.weightSpectrum().get(newrow);
	      flag[actrow]=msc.flag().get(newrow);
	      uvw[actrow]=msc.uvw().get(newrow);
	      ant1[actrow]=msc.antenna1()(newrow);
	      ant2[actrow]=msc.antenna2()(newrow);
	      timeCen[actrow]=msc.time()(newrow);
	      grid[actrow]=msc.data().get(newrow);
	    }
	    if(rowFlag[actrow] && !(vb.flagRow()(k))){
		  //	  cerr << newrow << " rowFlag " << rowFlag[actrow] <<" rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,actrow) << endl;
	      rowFlag[actrow]=false;
	      uvw(2,actrow)=eluvw(2,k);
	      //	  cerr << newrow << " rowFlag " << rowFlag[actrow] <<" rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,actrow) << endl;
	      ant1[actrow]=vb.antenna1()(k);
	      ant2[actrow]=vb.antenna2()(k);
	      timeCen[actrow]=vb.time()(k);		  
	    }
	    Complex elphas(1.0, 0.0);
	    for(int chan=0; chan < vb.nChannels(); ++chan ){
	     
	      if(chanMap_p(chan) >=0){ 
		if(needRot){
		  double phasmult=phasor(k)*invLambda(chan);
		  double s, c;
		  SINCOS(phasmult, s, c);
		  elphas=Complex(c, s);
		}
		 
		for(int pol=0; pol < vb.nCorrelations(); ++pol){
		  if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) && (vb.weight()(pol,k)>0.0)){
		    Complex toB=hasCorrected ? vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k):
		      vb.visCube()(pol,chan,k)*vb.weight()(pol,k);
		    if(needRot)
		      toB *= elphas;
		    grid(polMap_p(pol),chanMap_p(chan),actrow)
			  = (grid(polMap_p(pol),chanMap_p(chan),actrow)*wghtSpec(polMap_p(pol),chanMap_p(chan),actrow)
			     + toB)/(vb.weight()(pol,k)+wghtSpec(polMap_p(pol),chanMap_p(chan),actrow));
		    flag(polMap_p(pol),chanMap_p(chan),actrow)=false;
			//cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
			//wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
		    wghtSpec(polMap_p(pol),chanMap_p(chan),actrow) += vb.weight()(pol,k);
		  }
		}
	     }
	   }
	   //This should go for later
	   /*for (Int pol=0; pol < wght.shape()(0); ++pol){
	     //cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
	     wght(pol,actrow)=median(wghtSpec.xyPlane(actrow).row(pol));
	     //cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
	     }*/
	  }
	}
	//now lets put back the stuff
	RefRows elrow(rowids);
	//cerr << "ROWIDS " << rowids << endl;
	msc.flagRow().putColumnCells(elrow, rowFlag);
	//reference row
	//Matrix<Complex>matdata(grid.xyPlane(k));
	msc.data().putColumnCells(elrow, grid);
	//Matrix<Float> matwgt(wghtSpec.xyPlane(k));
	msc.weightSpectrum().putColumnCells(elrow, wghtSpec);
	//Matrix<Bool> matflag(flag.xyPlane(k));
	msc.flag().putColumnCells(elrow, flag);
	//Vector<Double> vecuvw(uvw.column(k));
	msc.uvw().putColumnCells(elrow, uvw);
	//cerr << "ant1 " << ant1 << endl;
	msc.antenna1().putColumnCells(elrow, ant1);
	msc.antenna2().putColumnCells(elrow, ant2);
	msc.time().putColumnCells(elrow, timeCen);
	//outMsPtr_p->flush(true);
	///////


  }



void MSUVBin::gridData(const vi::VisBuffer2& vb, Cube<Complex>& grid,
		Matrix<float>& /*wght*/, Cube<float>& wghtSpec,
		Cube<bool>& flag, Vector<bool>& rowFlag, Matrix<double>& uvw, Vector<int>& ant1,
		Vector<int>& ant2, Vector<double>& timeCen, const Matrix<int>& /*locuv*/){
	//all pixel that are touched the flag and flag Row shall be unset and the w be assigned
		//later we'll deal with multiple w for the same uv
		//we need polmap and chanmap;
  
  double fracbw;
  if(!datadescMap(vb, fracbw)) return;
  //cerr << "fracbw " << fracbw << endl;
    SpectralCoordinate spec=csys_p.spectralCoordinate(2);
    DirectionCoordinate thedir=csys_p.directionCoordinate(0);
    double refFreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
    //Double refFreq=SpectralImageUtil::worldFreq(csys_p, Double(0));
    Vector<float> scale(2);
    scale(0)=fabs(nx_p*thedir.increment()(0))/C::c;
    scale(1)=fabs(ny_p*thedir.increment()(1))/C::c;
    //Dang i thought the new vb will return Data or FloatData if correctedData was
	    //not there
	    bool hasCorrected=!(MSMainColumns(vb.ms()).correctedData().isNull());
		//locateuvw(locuv, vb.uvw());
	    Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
		for (rownr_t k=0; k < vb.nRows(); ++k){
		  if(!vb.flagRow()[k]){
		  int locu, locv;
		  {
		    locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*refFreq*scale(1)+0.5);
		    locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*refFreq*scale(0)+0.5);

		  }
		  //cerr << "fracbw " << fracbw << " pixel u " << Double(locu-nx_p/2)/refFreq/scale(0) << " data u" << vb.uvw()(0,k) <<
		//		  " pixel v "<< Double(locv-ny_p/2)/refFreq/scale(1) << " data v "<< vb.uvw()(1,k) << endl;
		    //Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
		    //Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
		    //Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
		    //Double phaseCorr=((newU-vb.uvw()(0,k))+(newV-vb.uvw()(1,k)))*2.0*M_PI*refFreq/C::c;
		    //cerr << "fracbw " << fracbw << " pixel u " << Double(locu-nx_p/2)/refFreq/scale(0) << " data u" << vb.uvw()(0,k) <<
		    //				  " pixel v "<< Double(locv-ny_p/2)/refFreq/scale(1) << " data v "<< vb.uvw()(1,k) << " phase " << phaseCorr << endl;
		  for(int chan=0; chan < vb.nChannels(); ++chan ){
		    if(chanMap_p(chan) >=0){
		      //Double outChanFreq;
		      //spec.toWorld(outChanFreq, Double(chanMap_p(chan)));
		      if(fracbw > 0.05)
		      {
		    	  locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*visFreq(chan)*scale(1)+0.5);
		    	  locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*visFreq(chan)*scale(0)+0.5);
		      }
		      if(locv < ny_p && locu < nx_p){ 
				  int newrow=locv*nx_p+locu;
				  if(rowFlag(newrow) && !(vb.flagRow()(k))){
				    rowFlag(newrow)=false;
				    /////TEST
				    //uvw(0,newrow)=vb.uvw()(0,k);
				    //uvw(1,newrow)=vb.uvw()(1,k);
				    /////
				    uvw(2,newrow)=vb.uvw()(2,k);
				    //cerr << newrow << " rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,newrow) << endl;
				    ant1(newrow)=vb.antenna1()(k);
				    ant2(newrow)=vb.antenna2()(k);
				    timeCen(newrow)=vb.time()(k);

				  }
				  for(int pol=0; pol < vb.nCorrelations(); ++pol){
				    if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) && (vb.weight()(pol,k)>0.0)){
				  //  Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
				 //   Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
				 //   Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
				      Complex toB=hasCorrected ? vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k):
					vb.visCube()(pol,chan,k)*vb.weight()(pol,k);
				    //  Double s, c;
				    //SINCOS(phaseCorr, s, c);
				    //  toB=toB*Complex(c,s);
				      grid(polMap_p(pol),chanMap_p(chan), newrow)
					= (grid(polMap_p(pol),chanMap_p(chan), newrow)*wghtSpec(polMap_p(pol),chanMap_p(chan),newrow)
					   + toB)/(vb.weight()(pol,k)+wghtSpec(polMap_p(pol),chanMap_p(chan),newrow));
				      flag(polMap_p(pol),chanMap_p(chan), newrow)=false;
				      //cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
				      //wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
				      wghtSpec(polMap_p(pol),chanMap_p(chan), newrow) += vb.weight()(pol,k);
				    }
				    ///We should do that at the end totally
				    //wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				  }
		      }//locu && locv
		    }
		  }
			//sum wgtspec along channels for weight
			/*for (Int pol=0; pol < wght.shape()(0); ++pol){
				//cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
				wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				//cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
			}
			*/
		  }
		}




}

  void MSUVBin::gridData(const vi::VisBuffer2& vb, Cube<Complex>& grid,
		Matrix<float>& /*wght*/, Cube<float>& wghtSpec,
		Cube<bool>& flag, Vector<bool>& rowFlag, Matrix<double>& uvw, Vector<int>& ant1,
		Vector<int>& ant2, Vector<double>& timeCen, const int startchan, const int endchan){
	//all pixel that are touched the flag and flag Row shall be unset and the w be assigned
		//later we'll deal with multiple w for the same uv
		//we need polmap and chanmap;

  double fracbw;
  if(!datadescMap(vb, fracbw)) return;
  //cerr << "fracbw " << fracbw << endl;
    SpectralCoordinate spec=csys_p.spectralCoordinate(2);
    DirectionCoordinate thedir=csys_p.directionCoordinate(0);
    double refFreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
    //Double refFreq=SpectralImageUtil::worldFreq(csys_p, Double(0));
    Vector<float> scale(2);
    scale(0)=fabs(double(nx_p)*thedir.increment()(0))/C::c;
    scale(1)=fabs(double(ny_p)*thedir.increment()(1))/C::c;
    //cerr << "dir incr "<< thedir.increment() << " nx ny " << nx_p << " " << ny_p << endl; 
    //cerr << "SCALE " << scale << " fracbw " << fracbw << endl;

    //cerr << "chanmap " << chanMap_p << " pol map " <<polMap_p << " weight " << wghtSpec.shape() << endl;
    //Dang i thought the new vb will return Data or FloatData if correctedData was
	    //not there
	    bool hasCorrected=!(MSMainColumns(vb.ms()).correctedData().isNull());
		//locateuvw(locuv, vb.uvw());
	    Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
		for (rownr_t k=0; k < vb.nRows(); ++k){
		  if(!vb.flagRow()[k]){
		  int locu, locv;
		  {
		    locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*refFreq*scale(1)+0.5);
		    locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*refFreq*scale(0)+0.5);

		  }
		  //cerr << "fracbw " << fracbw << " pixel u " << Double(locu-nx_p/2)/refFreq/scale(0) << " data u" << vb.uvw()(0,k) <<
		//		  " pixel v "<< Double(locv-ny_p/2)/refFreq/scale(1) << " data v "<< vb.uvw()(1,k) << endl;
		    //Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
		    //Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
		    //Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
		    //Double phaseCorr=((newU-vb.uvw()(0,k))+(newV-vb.uvw()(1,k)))*2.0*M_PI*refFreq/C::c;
		    //cerr << "fracbw " << fracbw << " pixel u " << Double(locu-nx_p/2)/refFreq/scale(0) << " data u" << vb.uvw()(0,k) <<
		    //				  " pixel v "<< Double(locv-ny_p/2)/refFreq/scale(1) << " data v "<< vb.uvw()(1,k) << " phase " << phaseCorr << endl;
		  for(int chan=0; chan < vb.nChannels(); ++chan ){
		    if(chanMap_p(chan) >=startchan && chanMap_p(chan) <=endchan){
		      //Double outChanFreq;
		      //spec.toWorld(outChanFreq, Double(chanMap_p(chan)));
		      if(fracbw > 0.05)
		      {
		    	  locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*visFreq(chan)*scale(1)+0.5);
		    	  locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*visFreq(chan)*scale(0)+0.5);
		      }
		      if(locv < ny_p && locu < nx_p && locv >=0 && locu >=0){
				  int newrow=locv*nx_p+locu;
				  if(rowFlag(newrow) && !(vb.flagRow()(k))){
				    rowFlag(newrow)=false;
				    /////TEST
				    //uvw(0,newrow)=vb.uvw()(0,k);
				    //uvw(1,newrow)=vb.uvw()(1,k);
				    /////
				    uvw(2,newrow)=vb.uvw()(2,k);
				    //cerr << newrow << " rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,newrow) << endl;
				    ant1(newrow)=vb.antenna1()(k);
				    ant2(newrow)=vb.antenna2()(k);
				    timeCen(newrow)=vb.time()(k);

				  }
				  for(int pol=0; pol < vb.nCorrelations(); ++pol){
				    if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) && (vb.weight()(pol,k)>0.0)){
				  //  Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
				 //   Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
				 //   Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
				      Complex toB=hasCorrected ? vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k):
					vb.visCube()(pol,chan,k)*vb.weight()(pol,k);
				    //  Double s, c;
				    //SINCOS(phaseCorr, s, c);
				    //  toB=toB*Complex(c,s);
				      grid(polMap_p(pol),chanMap_p(chan)-startchan, newrow)
					= (grid(polMap_p(pol),chanMap_p(chan)-startchan, newrow)
					   + toB); ///(vb.weight()(pol,k)+wghtSpec(polMap_p(pol),chanMap_p(chan)-startchan,newrow));
				      flag(polMap_p(pol),chanMap_p(chan)-startchan, newrow)=false;
				      //cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
				      //wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
				      wghtSpec(polMap_p(pol),chanMap_p(chan)-startchan, newrow) += vb.weight()(pol,k);
				    }
				    ///We should do that at the end totally
				    //wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				  }
		      }//locu && locv
		    }
		  }
			//sum wgtspec along channels for weight
			/*for (Int pol=0; pol < wght.shape()(0); ++pol){
				//cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
				wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				//cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
			}
			*/
		  }
		}




}
void MSUVBin::gridDataConv(const vi::VisBuffer2& vb, Cube<Complex>& grid,
		Matrix<float>& /*wght*/, Cube<Complex>& wghtSpec,
		Cube<bool>& flag, Vector<bool>& rowFlag, Matrix<double>& uvw, Vector<int>& ant1,
			 Vector<int>& ant2, Vector<double>& timeCen, const int startchan, const int endchan, const Cube<Complex>& convFunc, const Vector<int>& convSupport, const double wScale, const int convSampling){
  //all pixel that are touched the flag and flag Row shall be unset and the w be assigned
  //later we'll deal with multiple w for the same uv
  //we need polmap and chanmap;
  
  double fracbw;
  if(!datadescMap(vb, fracbw)) return;
  //cerr << "fracbw " << fracbw << endl;
  SpectralCoordinate spec=csys_p.spectralCoordinate(2);
  DirectionCoordinate thedir=csys_p.directionCoordinate(0);
  double refFreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
  //Double refFreq=SpectralImageUtil::worldFreq(csys_p, Double(0));
  Vector<float> scale(2);
  scale(0)=fabs(double(nx_p)*thedir.increment()(0))/C::c;
  scale(1)=fabs(double(ny_p)*thedir.increment()(1))/C::c;
  //Dang i thought the new vb will return Data or FloatData if correctedData was
  //not there
  bool hasCorrected=!(MSMainColumns(vb.ms()).correctedData().isNull());
  //locateuvw(locu v, vb.uvw());
  Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
  //cerr << "support " << convSupport << endl;
  Vector<double> phasor;
  Matrix<double> eluvw;
  eluvw=vb.uvw();
  bool needRot=vbutil_p.rotateUVW(vb, phaseCenter_p, eluvw, phasor);
  Vector<double> invLambda=visFreq/C::c;
  for (rownr_t k=0; k < vb.nRows(); ++k){
    if(!vb.flagRow()[k]){
      int locu, locv, locw,supp, offu, offv;
      {
	locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*refFreq*scale(1)+0.5);
	locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*refFreq*scale(0)+0.5);
	offv=int ((double(locv)-(double(ny_p)/2.0+vb.uvw()(1,k)*refFreq*scale(1)))*double(convSampling)+0.5);
	offu=int ((double(locu)-(double(nx_p)/2.0+vb.uvw()(0,k)*refFreq*scale(0)))*double(convSampling)+0.5);
	locw=int(sqrt(fabs(wScale*vb.uvw()(2,k)*refFreq/C::c))+0.5);
	//cerr << "locw " << locw << "   " << " offs " << offu << "  " << offv << endl;
	supp=locw < convSupport.shape()[0] ? convSupport(locw) :convSupport(convSupport.nelements()-1) ;
	//////////////////
	//supp=10;
	/////////////////
      }
		  //cerr << "fracbw " << fracbw << " pixel u " << Double(locu-nx_p/2)/refFreq/scale(0) << " data u" << vb.uvw()(0,k) <<
		//		  " pixel v "<< Double(locv-ny_p/2)/refFreq/scale(1) << " data v "<< vb.uvw()(1,k) << endl;
		    //Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
		    //Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
		    //Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
		    //Double phaseCorr=((newU-vb.uvw()(0,k))+(newV-vb.uvw()(1,k)))*2.0*M_PI*refFreq/C::c;
		    //cerr << "fracbw " << fracbw << " pixel u " << Double(locu-nx_p/2)/refFreq/scale(0) << " data u" << vb.uvw()(0,k) <<
		    //				  " pixel v "<< Double(locv-ny_p/2)/refFreq/scale(1) << " data v "<< vb.uvw()(1,k) << " phase " << phaseCorr << endl;
		  Vector<int> newrow((2*supp+1)*(2*supp+1), -1);
		  if(locv < ny_p && locu < nx_p){
		    for (int yy=0; yy<  int(2*supp+1); ++yy){
		      int newlocv=locv+ yy-supp;
		      if(newlocv >0 && newlocv < ny_p){
			for (int xx=0; xx<  int(2*supp+1); ++xx){
			  int newlocu=locu+xx-supp;
			  if(newlocu < nx_p && newlocu >0){
			    newrow(yy*(2*supp+1)+xx)=newlocv*nx_p+newlocu;
			  }			  
			}
		      }
		    }
		  }
		  Complex elphas(1.0, 0.0);
		  for(int chan=0; chan < vb.nChannels(); ++chan ){
		    if(chanMap_p(chan) >=startchan && chanMap_p(chan) <=endchan){
		      //Double outChanFreq;
		      //spec.toWorld(outChanFreq, Double(chanMap_p(chan)));
		      if(needRot){
			double phasmult=phasor(k)*invLambda(chan);
			double s, c;
			SINCOS(phasmult, s, c);
			elphas=Complex(c, s);
		      }
		      if(fracbw > 0.05)
		      {
		    	  locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*visFreq(chan)*scale(1)+0.5);
		    	  locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*visFreq(chan)*scale(0)+0.5);
		      }
		      if(locv < ny_p && locu < nx_p){
			for (int yy=0; yy< int(2*supp+1); ++yy){
			  int locy=abs((yy-supp)*convSampling+offv);
			  //cerr << "y " << yy << " locy " << locy ;
			  for (int xx=0; xx< int(2*supp+1); ++xx){
			    int locx=abs((xx-supp)*convSampling+offu);
			    //cerr << " x " << xx << " locx " << locx << endl;
			    int jj=yy*(2*supp+1)+xx;
			    if(newrow[jj] >-1){
			      Complex cwt=convFunc(locx, locy, locw);
			      ////////////////TEST
			      //cwt=Complex(1.0, 0.0);
			      ///////////////////////////////////
			      if(vb.uvw()(2,k) > 0.0)
				      cwt=conj(cwt);
			      if(rowFlag(newrow[jj]) && !(vb.flagRow()(k))){
				rowFlag(newrow[jj])=false;
				/////TEST
				//uvw(0,newrow)=vb.uvw()(0,k);
				//uvw(1,newrow)=vb.uvw()(1,k);
				/////
				uvw(2,newrow[jj])=0;
				    //cerr << newrow << " rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,newrow) << endl;
				ant1(newrow[jj])=vb.antenna1()(k);
				ant2(newrow[jj])=vb.antenna2()(k);
				timeCen(newrow[jj])=vb.time()(k);

			      }
			      int lechan=chanMap_p(chan)-startchan;
			      for(int pol=0; pol < vb.nCorrelations(); ++pol){
				if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) && (vb.weight()(pol,k)>0.0) && (fabs(cwt) > 0.0)){
				  //  Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
				  //   Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
				  //   Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
				  Complex toB=hasCorrected ? 
				    vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k)*cwt: 
				    vb.visCube()(pol,chan,k)*vb.weight()(pol,k)*cwt;
				  //Complex dat=hasCorrected ? vb.visCubeCorrected()(pol,chan,k) :
				      //				      vb.visCube()(pol,chan,k);
				  if(needRot)
				    toB *=elphas;
				    //  Double s, c;
				    //SINCOS(phaseCorr, s, c);
				    //  toB=toB*Complex(c,s);
				  //Float elwgt=vb.weight()(pol,k)* fabs(real(cwt));
				  //////////////TESTING
				  Complex elwgt=vb.weight()(pol,k)* cwt;
				  //Complex elwgt=real(dat) !=0.0 ? real(toB)/real(dat): 0.0;
				  ///////////////////////////
				  grid(polMap_p(pol),lechan, newrow[jj])
				    = (grid(polMap_p(pol),lechan, newrow[jj])/*wghtSpec(polMap_p(pol),lechan,newrow[jj])*/
				       + toB);///(elwgt+wghtSpec(polMap_p(pol),lechan,newrow[jj]));
				      flag(polMap_p(pol), lechan, newrow[jj])=false;
				      //cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
				      //wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
				      //  if(  wghtSpec(polMap_p(pol),lechan, newrow[jj])  > 10)
				      //if(newrow[jj]==2149026)
				      //	cerr <<xx << " : " << yy << " : "  <<jj <<" spec " << wghtSpec(polMap_p(pol),lechan, newrow[jj])  << " elwgt " << elwgt <<  " chan " <<chan << " : " <<  lechan << " pol " << pol <<   " newrow " << newrow[jj] << " vbrow " << vb.rowIds()(k) << " uv " << uvw(0, newrow[jj]) << " " << uvw(1, newrow[jj]) << " " << vb.uvw()(0,k) << "  " << vb.uvw()(1,k) <<endl;
				      wghtSpec(polMap_p(pol),lechan, newrow[jj]) += elwgt;
				    }
				    ///We should do that at the end totally
				    //wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				  }
			  }//if(newrow)
			}
			}
		      }//locu && locv
		    }
		  }
			//sum wgtspec along channels for weight
			/*for (Int pol=0; pol < wght.shape()(0); ++pol){
				//cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
				wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				//cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
			}
			*/
		  }
		}




}
void MSUVBin::gridDataConvThr(const vi::VisBuffer2& vb, Cube<Complex>& grid,
			      Cube<Complex>& wghtSpec,
		Cube<bool>& flag, Vector<bool>& rowFlag, Matrix<double>& uvw, Vector<int>& ant1,
			 Vector<int>& ant2, Vector<double>& timeCen, const int startchan, const int endchan, const Cube<Complex>& convFunc, const Vector<int>& convSupport, const double wScale, const int convSampling){
  //all pixel that are touched the flag and flag Row shall be unset and the w be assigned
  //later we'll deal with multiple w for the same uv
  //we need polmap and chanmap;
  
  double fracbw;
  if(!datadescMap(vb, fracbw)) return;
  //cerr << "fracbw " << fracbw << endl;
  SpectralCoordinate spec=csys_p.spectralCoordinate(2);
  DirectionCoordinate thedir=csys_p.directionCoordinate(0);
  double refFreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
  //Double refFreq=SpectralImageUtil::worldFreq(csys_p, Double(0));
  Vector<float> scale(2);
  scale(0)=fabs(double(nx_p)*thedir.increment()(0))/C::c;
  scale(1)=fabs(double(ny_p)*thedir.increment()(1))/C::c;
  //Dang i thought the new vb will return Data or FloatData if correctedData was
  //not there
  bool hasCorrected=!(MSMainColumns(vb.ms()).correctedData().isNull());
  Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
  //cerr << "support " << convSupport << endl;
  Vector<double> phasor;
  Matrix<double> eluvw;
  eluvw=vb.uvw();
  bool needRot=vbutil_p.rotateUVW(vb, phaseCenter_p, eluvw, phasor);
  bool gridCopy, weightCopy, flagCopy, rowFlagCopy, uvwCopy, ant1Copy, ant2Copy, timeCenCopy, sumWeightCopy, numVisCopy;
  Complex * gridStor=grid.getStorage(gridCopy);
  Complex * wghtSpecStor=wghtSpec.getStorage(weightCopy);
  bool * flagStor=flag.getStorage(flagCopy);
  bool * rowFlagStor=rowFlag.getStorage(rowFlagCopy);
  double * uvwStor=uvw.getStorage(uvwCopy);
  int* ant1Stor=ant1.getStorage(ant1Copy);
  int* ant2Stor=ant2.getStorage(ant2Copy);
  double* timeCenStor= timeCen.getStorage(timeCenCopy);
  double* sumweightStor=sumWeight_p.getStorage(sumWeightCopy);
  double* numvisStor=numVis_p.getStorage(numVisCopy);
  //  Vector<Double> invLambda=visFreq/C::c;
  
  //Fill the caches in the master thread
  //// these are thread unsafe...unless already cached
  vb.flagRow(); vb.uvw(); vb.antenna1(); vb.antenna2(); vb.time();
  vb.nRows(); vb.nCorrelations();
  if(hasCorrected)  
    vb.visCubeCorrected();
  else
    vb.visCube();
  vb.flagCube();
  vb.weight();
  ///////////////////////////
  int nth=1;
#ifdef _OPENMP
  nth=min(nchan_p, omp_get_max_threads());
  omp_set_dynamic(0);
#endif
#pragma omp parallel for firstprivate(refFreq, scale, hasCorrected, needRot, fracbw, gridStor, wghtSpecStor, flagStor, rowFlagStor, uvwStor, ant1Stor, ant2Stor, timeCenStor, sumweightStor, numvisStor ) shared(phasor, visFreq) num_threads(nth) schedule(dynamic, 1)

  for(int outchan=0; outchan < nchan_p; ++outchan){
    //cerr << "outchan " << outchan << "  " << chanMapRev_p[outchan] << endl;
   
    multiThrLoop(outchan, vb, refFreq, scale, hasCorrected, needRot, phasor, visFreq, 
		 fracbw, gridStor, wghtSpecStor, flagStor, rowFlagStor, uvwStor, ant1Stor, 
		 ant2Stor, timeCenStor, sumweightStor, numvisStor, startchan, endchan, convFunc, convSupport, wScale, 
		 convSampling); 

    /*for(uInt nel=0; nel < chanMapRev_p[outchan].nelements(); ++nel ){
      Int chan=chanMapRev_p[outchan][nel];
      for (Int k=0; k < vb.nRows(); ++k){
	if(!vb.flagRow()[k]){
	  Int locu, locv, locw,supp, offu, offv;
	  {
	    locv=Int(Double(ny_p)/2.0+vb.uvw()(1,k)*refFreq*scale(1)+0.5);
	    locu=Int(Double(nx_p)/2.0+vb.uvw()(0,k)*refFreq*scale(0)+0.5);
	    offv=Int ((Double(locv)-(Double(ny_p)/2.0+vb.uvw()(1,k)*refFreq*scale(1)))*Double(convSampling)+0.5);
	    offu=Int ((Double(locu)-(Double(nx_p)/2.0+vb.uvw()(0,k)*refFreq*scale(0)))*Double(convSampling)+0.5);
	    locw=Int(sqrt(fabs(wScale*vb.uvw()(2,k)*refFreq/C::c))+0.5);
	    supp=locw < convSupport.shape()[0] ? convSupport(locw) :conSupport(convSupport.nelements()-1) ;
	  }
		
	  Vector<Int> newrow((2*supp+1)*(2*supp+1), -1);
	  if(locv < ny_p && locu < nx_p){
	    for (Int yy=0; yy<  Int(2*supp+1); ++yy){
	      Int newlocv=locv+ yy-supp;
	      if(newlocv >0 && newlocv < ny_p){
		for (Int xx=0; xx<  Int(2*supp+1); ++xx){
		  Int newlocu=locu+xx-supp;
		  if(newlocu < nx_p && newlocu >0){
		    newrow(yy*(2*supp+1)+xx)=newlocv*nx_p+newlocu;
			  }			  
		}
	      }
	    }
	  }
		  Complex elphas(1.0, 0.0);
		  
		  if(chanMap_p(chan) >=startchan && chanMap_p(chan) <=endchan){
		    if(needRot){
		      Double phasmult=phasor(k)*invLambda(chan);
		      Double s, c;
		      SINCOS(phasmult, s, c);
		      elphas=Complex(c, s);
		    }
		    if(fracbw > 0.05)
		      {
			locv=Int(Double(ny_p)/2.0+vb.uvw()(1,k)*visFreq(chan)*scale(1)+0.5);
			locu=Int(Double(nx_p)/2.0+vb.uvw()(0,k)*visFreq(chan)*scale(0)+0.5);
		      }
		    if(locv < ny_p && locu < nx_p){
		      for (Int yy=0; yy< Int(2*supp+1); ++yy){
			Int locy=abs((yy-supp)*convSampling+offv);
			
			for (Int xx=0; xx< Int(2*supp+1); ++xx){
			  Int locx=abs((xx-supp)*convSampling+offu);
			  
			  Int jj=yy*(2*supp+1)+xx;
			  if(newrow[jj] >-1){
			    Complex cwt=convFunc(locx, locy, locw);
			    if(vb.uvw()(2,k) > 0.0)
			      cwt=conj(cwt);
			    if(rowFlag(newrow[jj]) && !(vb.flagRow()(k))){
			      rowFlag(newrow[jj])=false;
			      uvw(2,newrow[jj])=0;
			      ant1(newrow[jj])=vb.antenna1()(k);
			      ant2(newrow[jj])=vb.antenna2()(k);
			      timeCen(newrow[jj])=vb.time()(k);
			      
			    }
			    Int lechan=chanMap_p(chan)-startchan;
			    for(Int pol=0; pol < vb.nCorrelations(); ++pol){
			      if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) && (vb.weight()(pol,k)>0.0) && (fabs(cwt) > 0.0)){
				//  Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
				//   Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
				//   Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
				Complex toB=hasCorrected ? vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k)*cwt:
				  vb.visCube()(pol,chan,k)*vb.weight()(pol,k)*cwt;
				if(needRot)
				  toB *=elphas;
				//  Double s, c;
				//SINCOS(phaseCorr, s, c);
				//  toB=toB*Complex(c,s);
				//Float elwgt=vb.weight()(pol,k)* fabs(real(cwt));
				//////////////TESTING
				Float elwgt=vb.weight()(pol,k)* real(cwt);
				///////////////////////////
				grid(polMap_p(pol),lechan, newrow[jj])
				  = (grid(polMap_p(pol),lechan, newrow[jj])// *wghtSpec(polMap_p(pol),lechan,newrow[jj])
				     + toB); ///(elwgt+wghtSpec(polMap_p(pol),lechan,newrow[jj]));
				flag(polMap_p(pol), lechan, newrow[jj])=false;
				//cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
				//wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
				wghtSpec(polMap_p(pol),lechan, newrow[jj]) += elwgt;
			      }
			      ///We should do that at the end totally
				    //wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
			    }
			  }//if(newrow)
			}
		      }
		    }//locu && locv
		  }
	}
      }
			//sum wgtspec along channels for weight
    }
  */
  }
  grid.putStorage(gridStor, gridCopy);
  wghtSpec.putStorage(wghtSpecStor, weightCopy);
  flag.putStorage(flagStor, flagCopy);
  rowFlag.putStorage(rowFlagStor, rowFlagCopy);
  uvw.putStorage(uvwStor,uvwCopy);
  ant1.putStorage(ant1Stor,ant1Copy);
  ant2.putStorage(ant2Stor, ant2Copy);
  timeCen.putStorage(timeCenStor, timeCenCopy);
  sumWeight_p.putStorage(sumweightStor, sumWeightCopy);
  numVis_p.putStorage(numvisStor, numVisCopy);


}

void MSUVBin::multiThrLoop(const int outchan, const vi::VisBuffer2& vb, double refFreq, Vector<float> scale, bool hasCorrected, bool needRot, const Vector<double>& phasor, const Vector<double>& visFreq, const double& fracbw, Complex*& grid,
			     Complex*& wghtSpec,
			  bool*& flag, bool*& rowFlag, double*& uvw, 
			   int*& ant1, int*& ant2, double*& timeCen, double*& sumWeight, double*& numVis,
			  const int startchan, const int endchan, 
		       const Cube<Complex>& convFunc, const Vector<int>& convSupport, const double wScale, const int convSampling ){

   for(unsigned int nel=0; nel < chanMapRev_p[outchan].nelements(); ++nel ){
      int chan=chanMapRev_p[outchan][nel];
      double invLambda=visFreq[chan]/C::c;
      for (rownr_t k=0; k < vb.nRows(); ++k){
	if(!vb.flagRow()[k]){
	  int locu, locv, locw,supp, offu, offv;
	  {
	    double centx=double(nx_p)/2.0;
	    double centy=double(ny_p)/2.0;
	    locv=int(centy+vb.uvw()(1,k)*refFreq*scale(1)+0.5);
	    locu=int(centx+vb.uvw()(0,k)*refFreq*scale(0)+0.5);
	    offv=int ((double(locv)-(centy+vb.uvw()(1,k)*refFreq*scale(1)))*double(convSampling)+0.5);
	    offu=int ((double(locu)-(centx+vb.uvw()(0,k)*refFreq*scale(0)))*double(convSampling)+0.5);
	    locw=int(sqrt(fabs(wScale*vb.uvw()(2,k)*refFreq/C::c))+0.5);
	    supp=locw < convSupport.shape()[0] ? convSupport(locw) :convSupport(convSupport.nelements()-1) ;
	  }
		
	  Vector<int> newrow((2*supp+1)*(2*supp+1), -1);
	  if(locv < ny_p && locu < nx_p){
	    for (int yy=0; yy<  int(2*supp+1); ++yy){
	      int newlocv=locv+ yy-supp;
	      if(newlocv >0 && newlocv < ny_p){
		for (int xx=0; xx<  int(2*supp+1); ++xx){
		  int newlocu=locu+xx-supp;
		  if(newlocu < nx_p && newlocu >0){
		    newrow(yy*(2*supp+1)+xx)=newlocv*nx_p+newlocu;
		  }			  
		}
	      }
	    }
	  }
	  Complex elphas(1.0, 0.0);
	  
	  if(chanMap_p(chan) >=startchan && chanMap_p(chan) <=endchan){
	    if(needRot){
	      double phasmult=phasor(k)*invLambda;
	      double s, c;
	      SINCOS(phasmult, s, c);
	      elphas=Complex(c, s);
	    }
	    if(fracbw > 0.05)
	      {
		locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*visFreq(chan)*scale(1)+0.5);
		locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*visFreq(chan)*scale(0)+0.5);
	      }
	    if(locv < ny_p && locu < nx_p){
	      for (int yy=0; yy< int(2*supp+1); ++yy){
		int locy=abs((yy-supp)*convSampling+offv);
		
		for (int xx=0; xx< int(2*supp+1); ++xx){
		  int locx=abs((xx-supp)*convSampling+offu);
		  
		  int jj=yy*(2*supp+1)+xx;
		  ////////TEST
		  //Int CENTER=2*supp*(supp+1);
		  //jj=CENTER;
		  /////////////////End TEST
		  if(newrow[jj] >-1){
		    Complex cwt=convFunc(locx, locy, locw);
		    //Float fracconv=fabs(cwt)/fabs(convFunc(0,0,locw));
		    /////TEST
		    //cwt=1.0;
		    //////
		    if(vb.uvw()(2,k) > 0.0)
		      cwt=conj(cwt);
		    //if(rowFlag[newrow[jj]] && !(vb.flagRow()(k))){
		    if(!(vb.flagRow()(k))){
		      rowFlag[newrow[jj]]=false;
		      if(yy==supp and xx==supp){
			uvw[2+newrow[jj]*3]=0;
			for(int pol=0; pol < vb.nCorrelations(); ++pol){
			  numVis[npol_p*chanMap_p(chan)+polMap_p(pol)] += 1.0;
			  sumWeight[npol_p*chanMap_p(chan)+polMap_p(pol)] += vb.weight()(pol,k) ;
			}
		      }
		      /*else{
			if(uvw[2+newrow[jj]*3] !=0)
			uvw[2+newrow[jj]*3]=-666;
			}*/
		      ant1[newrow[jj]]=vb.antenna1()(k);
		      ant2[newrow[jj]]=vb.antenna2()(k);
		      timeCen[newrow[jj]]=vb.time()(k);
		      
		    }
			    int lechan=chanMap_p(chan)-startchan;
			    for(int pol=0; pol < vb.nCorrelations(); ++pol){
			      if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) /*&& (vb.weight()(pol,k)>0.0) && fabs(cwt) > 0.0//// (fracconv > 5e-2)*/){
				//  Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
				//   Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
				//   Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
				Complex toB=hasCorrected ? 
				  vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k)*cwt :
				  vb.visCube()(pol,chan,k)*vb.weight()(pol,k)*cwt;
				if(needRot)
				  toB *=elphas;
				//  Double s, c;
				//SINCOS(phaseCorr, s, c);
				//  toB=toB*Complex(c,s);
				//Float elwgt=vb.weight()(pol,k)* fabs(real(cwt));
				//////////////TESTING
				Complex elwgt=vb.weight()(pol,k)* (cwt);
				///////////////////////////
			       ooLong cubindx=ooLong(newrow[jj])*ooLong(npol_p)*ooLong(endchan-startchan+1)+ooLong(lechan*npol_p)+ooLong(polMap_p(pol));
			       /* if(newrow[jj]==2023010 && outchan==0){
				 cerr << jj << " newrow[jj] " << newrow[jj] << " polMap_p(pol) " <<polMap_p(pol) << " cubindex " << cubindx << endl;
				 cerr << "uvw " << vb.uvw().column(k) << " weight " << vb.weight()(pol,k) << " elwgt " << elwgt << " cwt " << cwt << endl;
				 cerr << "revmap " << chanMapRev_p[outchan].nelements() << " support " << supp << " locu locv " << locu << " " <<locv << endl;
				 }*/ 
				grid[cubindx]
				  = (grid[cubindx]// *wghtSpec(polMap_p(pol),lechan,newrow[jj])
				     + toB); ///(elwgt+wghtSpec(polMap_p(pol),lechan,newrow[jj]));
				flag[cubindx]=false;
				//cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
				//wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
				wghtSpec[cubindx] += elwgt;
				//wghtSpec[cubindx] +=vb.weight()(pol,k)/(4*supp*supp);
			      }
			      ///We should do that at the end totally
				    //wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
			    }
			  }//if(newrow)
			}
		      }
		    }//locu && locv
		  }
	}
      }
			//sum wgtspec along channels for weight
			/*for (Int pol=0; pol < wght.shape()(0); ++pol){
				//cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
				wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				//cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
			}
			*/
    }

}


  void MSUVBin::locateFlagFromGrid(vi::VisBuffer2& vb, Cube<bool>& datFlag,
		Cube<float>& wghtSpec,
		Cube<bool>& flag, Vector<bool>& rowFlag, Matrix<double>& uvw, Vector<int>& ant1,
		Vector<int>& ant2, Vector<double>& timeCen, const int startchan, const int endchan){
	//all pixel that are touched the flag and flag Row shall be unset and the w be assigned
		//later we'll deal with multiple w for the same uv
		//we need polmap and chanmap;

  double fracbw;
  if(!datadescMap(vb, fracbw)) return;
  //cerr << "fracbw " << fracbw << endl;
    SpectralCoordinate spec=csys_p.spectralCoordinate(2);
    DirectionCoordinate thedir=csys_p.directionCoordinate(0);
    double refFreq=SpectralImageUtil::worldFreq(csys_p, double(nchan_p/2));
    //Double refFreq=SpectralImageUtil::worldFreq(csys_p, Double(0));
    Vector<float> scale(2);
    scale(0)=fabs(nx_p*thedir.increment()(0))/C::c;
    scale(1)=fabs(ny_p*thedir.increment()(1))/C::c;
    //Dang i thought the new vb will return Data or FloatData if correctedData was
	    //not there
	    //Bool hasCorrected=!(MSMainColumns(vb.ms()).correctedData().isNull());
		//locateuvw(locuv, vb.uvw());
	    Vector<double> visFreq=vb.getFrequencies(0, MFrequency::LSRK);
		for (rownr_t k=0; k < vb.nRows(); ++k){
		  if(!vb.flagRow()[k]){
		  int locu, locv;
		  {
		    locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*refFreq*scale(1)+0.5);
		    locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*refFreq*scale(0)+0.5);

		  }
	
		  for(int chan=0; chan < vb.nChannels(); ++chan ){
		    if(chanMap_p(chan) >=startchan && chanMap_p(chan) <=endchan){
		      //Double outChanFreq;
		      //spec.toWorld(outChanFreq, Double(chanMap_p(chan)));
		      if(fracbw > 0.05)
		      {
		    	  locv=int(double(ny_p)/2.0+vb.uvw()(1,k)*visFreq(chan)*scale(1)+0.5);
		    	  locu=int(double(nx_p)/2.0+vb.uvw()(0,k)*visFreq(chan)*scale(0)+0.5);
		      }
		      if(locv < ny_p && locu < nx_p && locv >=0 && locu >=0){
				  int newrow=locv*nx_p+locu;
				  if(rowFlag(newrow) && !(vb.flagRow()(k))){
				    rowFlag(newrow)=false;
				    /////TEST
				    //uvw(0,newrow)=vb.uvw()(0,k);
				    //uvw(1,newrow)=vb.uvw()(1,k);
				    /////
				    uvw(2,newrow)=vb.uvw()(2,k);
				    //cerr << newrow << " rowids " << vb.rowIds()[k]  << " uvw2 " << uvw(2 ,newrow) << endl;
				    ant1(newrow)=vb.antenna1()(k);
				    ant2(newrow)=vb.antenna2()(k);
				    timeCen(newrow)=vb.time()(k);

				  }
				  for(int pol=0; pol < vb.nCorrelations(); ++pol){
				    if((!vb.flagCube()(pol,chan, k)) && (polMap_p(pol)>=0) && (vb.weight()(pol,k)>0.0)){
				  //  Double newU=	Double(locu-nx_p/2)/refFreq/scale(0);
				 //   Double newV= Double(locv-ny_p/2)/refFreq/scale(1);
				 //   Double phaseCorr=((newU/vb.uvw()(0,k)-1)+(newV/vb.uvw()(1,k)-1))*vb.uvw()(2,k)*2.0*M_PI*refFreq/C::c;
				      // Complex toB=hasCorrected ? vb.visCubeCorrected()(pol,chan,k)*vb.weight()(pol,k):
				      //	vb.visCube()(pol,chan,k)*vb.weight()(pol,k);
				    //  Double s, c;
				    //SINCOS(phaseCorr, s, c);
				    //  toB=toB*Complex(c,s);
				    //  grid(polMap_p(pol),chanMap_p(chan)-startchan, newrow)
				      //	= (grid(polMap_p(pol),chanMap_p(chan)-startchan, newrow)
				      //   + toB); ///(vb.weight()(pol,k)+wghtSpec(polMap_p(pol),chanMap_p(chan)-startchan,newrow));
				      if(flag(polMap_p(pol),chanMap_p(chan)-startchan, newrow) || wghtSpec(polMap_p(pol),chanMap_p(chan)-startchan, newrow)==0.0) {
					datFlag(pol,chan,k)=true;

				      }
				      //cerr << "weights " << max(vb.weight()) << "  spec " << max(vb.weightSpectrum()) << endl;
				      //wghtSpec(polMap_p(pol),chanMap_p(chan), newrow)+=vb.weightSpectrum()(pol, chan, k);
				      //wghtSpec(polMap_p(pol),chanMap_p(chan)-startchan, newrow) += vb.weight()(pol,k);
				    }
				    ///We should do that at the end totally
				    //wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				  }
		      }//locu && locv
		    }
		  }
			//sum wgtspec along channels for weight
			/*for (Int pol=0; pol < wght.shape()(0); ++pol){
				//cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
				wght(pol,newrow)=median(wghtSpec.xyPlane(newrow).row(pol));
				//cerr << "pol " << pol << " newrow "<< newrow << " weight "<< wght(pol, newrow) << endl;
			}
			*/
		  }
		}




}
bool MSUVBin::saveData(const Cube<Complex>& grid, const Cube<bool>&flag, const Vector<bool>& rowFlag,
				const Cube<float>&wghtSpec,
				const Matrix<double>& uvw, const Vector<int>& ant1,
		       const Vector<int>& ant2, const Vector<double>& timeCen, const int startchan, const int endchan, const Cube<float>& imagWghtSpec){
	bool retval=true;
	MSColumns msc(*outMsPtr_p);
	if(!existOut_p && startchan==0){
		fillSubTables();
		//	msc.uvw().putColumn(uvw);

	}
	msc.uvw().putColumn(uvw);
	Slicer elslice(IPosition(2, 0, startchan), IPosition(2,npol_p, endchan-startchan+1));
	//lets put ny_p slices
	int nchan=endchan-startchan+1;
	Slice polslice(0,npol_p);
	Slice chanslice(0,nchan);
	for (int k=0; k <ny_p; ++k){
		//Slicer rowslice(IPosition(1, k*nx_p), IPosition(1,nx_p));
		RefRows rowslice(k*nx_p, (k+1)*nx_p-1);
		msc.data().putColumnCells(rowslice, elslice, grid(polslice, chanslice, Slice(k*nx_p, nx_p)));
		//msc.data().putColumnRange(rowslice, elslice, grid(polslice, chanslice, Slice(k*nx_p, nx_p)));
		msc.weightSpectrum().putColumnCells(rowslice, elslice, wghtSpec(polslice,chanslice, Slice(k*nx_p, nx_p)));
		//msc.weightSpectrum().putColumnRange(rowslice, elslice, wghtSpec(polslice,chanslice, Slice(k*nx_p, nx_p)));
		//////msc.weight().putColumn(wght);
		msc.flag().putColumnCells(rowslice, elslice,flag(polslice, chanslice, Slice(k*nx_p,nx_p)));
		//msc.flag().putColumnRange(rowslice, elslice,flag(polslice, chanslice, Slice(k*nx_p,nx_p)));
	}
	if(doW_p){
	  ArrayColumn<float> imagWgtSpecCol(*outMsPtr_p, "IMAGINARY_WEIGHT_SPECTRUM");
	  for (int k=0; k <ny_p; ++k){
	    RefRows rowslice(k*nx_p, (k+1)*nx_p-1);
	    imagWgtSpecCol.putColumnCells(rowslice, elslice, imagWghtSpec(polslice,chanslice, Slice(k*nx_p, nx_p)));
	  }
	}
	if(endchan==nchan_p-1){
		msc.flagRow().putColumn(rowFlag);
		msc.antenna1().putColumn(ant1);
		msc.antenna2().putColumn(ant2);
		Cube<float> spectralweight;
		msc.weightSpectrum().getColumn(spectralweight);
		Matrix<float> weight(npol_p, wghtSpec.shape()[2]);
		for (int row=0; row < wghtSpec.shape()[2]; ++row){
				for (int pol=0; pol < npol_p; ++pol){
				//cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
				  weight(pol,row)=min(spectralweight.xyPlane(row).row(pol));
				  //weight(pol,row)=1.0;
	    //if(!rowFlag(row))
	    //  cerr << "pol " << pol << " row "<< row << " median  "<< weight(pol, row) << " min-max " << (min(wghtSpec.xyPlane(row).row(pol))+max(wghtSpec.xyPlane(row).row(pol)))/2.0 << " mean " << mean(wghtSpec.xyPlane(row).row(pol)) << endl;
			}
		}

		msc.weight().putColumn(weight);
		Matrix<float> sigma(weight.shape());
		for (unsigned int k=0; k<weight.shape()[1]; ++k)
			for (unsigned int j=0; j<weight.shape()[0]; ++j)
				sigma(j,k)=weight(j,k)>0.0 ? 1/sqrt(weight(j,k)) :0.0;
		msc.sigma().putColumn(sigma);

		msc.time().putColumn(timeCen);
		msc.timeCentroid().putColumn(timeCen);
	}
	return retval;


}
bool MSUVBin::saveData(const Cube<Complex>& grid, const Cube<bool>&flag, const Vector<bool>& rowFlag,
				const Cube<float>&wghtSpec, const Matrix<float>& /*wght*/,
				const Matrix<double>& uvw, const Vector<int>& ant1,
				const Vector<int>& ant2, const Vector<double>& timeCen){
	bool retval=true;
	MSColumns msc(*outMsPtr_p);
	if(!existOut_p){
		fillSubTables();
		msc.uvw().putColumn(uvw);

	}


	msc.data().putColumn(grid);
	msc.weightSpectrum().putColumn(wghtSpec);
	//msc.weight().putColumn(wght);
	msc.flag().putColumn(flag);
	msc.flagRow().putColumn(rowFlag);
	msc.antenna1().putColumn(ant1);
	msc.antenna2().putColumn(ant2);
	Matrix<float> weight(npol_p, wghtSpec.shape()[2]);
	for (int row=0; row < wghtSpec.shape()[2]; ++row){
	  for (int pol=0; pol < npol_p; ++pol){
	    //cerr << "shape min max "<< median(wghtSpec.xyPlane(newrow).row(pol)) << " " << min(wghtSpec.xyPlane(newrow).row(pol)) << "  "<< max(wghtSpec.xyPlane(newrow).row(pol)) << endl;
	    weight(pol,row)=max(wghtSpec.xyPlane(row).row(pol));
	    //if(!rowFlag(row))
	    //  cerr << "pol " << pol << " row "<< row << " median  "<< weight(pol, row) << " min-max " << (min(wghtSpec.xyPlane(row).row(pol))+max(wghtSpec.xyPlane(row).row(pol)))/2.0 << " mean " << mean(wghtSpec.xyPlane(row).row(pol)) << endl;
	  }
	}
	msc.weight().putColumn(weight);
	Matrix<float> sigma(weight.shape());
	for (unsigned int k=0; k<weight.shape()[1]; ++k)
		for (unsigned int j=0; j<weight.shape()[0]; ++j)
			sigma(j,k)=weight(j,k)>0.0 ? 1/sqrt(weight(j,k)) :0.0;
	msc.sigma().putColumn(sigma);
	msc.time().putColumn(timeCen);
	msc.timeCentroid().putColumn(timeCen);

	return retval;


}
void MSUVBin::fillSubTables(){
	fillFieldTable();
	copySubtable("SPECTRAL_WINDOW", mss_p[0]->spectralWindow(), true);
	copySubtable("POLARIZATION", mss_p[0]->polarization(), true);
	copySubtable("DATA_DESCRIPTION", mss_p[0]->dataDescription(), true);
	copySubtable("FEED", mss_p[0]->feed(), false);
	copySubtable("OBSERVATION", mss_p[0]->observation(), false);
	copySubtable("ANTENNA", mss_p[0]->antenna(), false);
	fillDDTables();

}
void MSUVBin::fillDDTables(){
	{
		MSPolarizationColumns mspol(outMsPtr_p->polarization());

		if(outMsPtr_p->polarization().nrow()==0)
			outMsPtr_p->polarization().addRow();
		mspol.numCorr().put(0, npol_p);
		mspol.corrType().put(0,whichStokes_p);
		Matrix<int> corrProd(2,npol_p);
		corrProd.set(0);
		if(npol_p==2){
			corrProd(0,1)=1;
			corrProd(1,1)=1;
		}
		if(npol_p==4){
			corrProd(0,1)=0;
			corrProd(1,1)=1;
			corrProd(0,2)=1;
			corrProd(1,2)=0;
			corrProd(0,3)=1;
			corrProd(1,3)=1;
		}
		mspol.corrProduct().put(0,corrProd);
		mspol.flagRow().put(0,false);
	}
	///Now with Spectral window
	{
		MSSpWindowColumns msSpW(outMsPtr_p->spectralWindow());
		if(outMsPtr_p->spectralWindow().nrow()==0){
			MSTransformDataHandler::addOptionalColumns(mss_p[0]->spectralWindow(),
					outMsPtr_p->spectralWindow());
			outMsPtr_p->spectralWindow().addRow();
		}
		msSpW.name().put(0,"none");
		msSpW.ifConvChain().put(0,0);
		msSpW.numChan().put(0,nchan_p);
		SpectralCoordinate spec=csys_p.spectralCoordinate(2);
		double refFreq;
		spec.toWorld(refFreq,0.0);
		double chanBandWidth=spec.increment()[0];
		Vector<double> chanFreq(nchan_p),resolution(nchan_p);
		for (int i=0; i < nchan_p; ++i) {
		    spec.toWorld(chanFreq[i], double(i));
		}
		resolution=chanBandWidth;
		msSpW.chanFreq().put(0,chanFreq);
		msSpW.chanWidth().put(0,resolution);
		msSpW.effectiveBW().put(0,resolution);
		msSpW.refFrequency().put(0,refFreq);
		msSpW.resolution().put(0,resolution);
		msSpW.totalBandwidth().put(0,abs(nchan_p*chanBandWidth));
		msSpW.netSideband().put(0,1);
		msSpW.freqGroup().put(0,0);
		msSpW.freqGroupName().put(0,"none");
		msSpW.flagRow().put(0,false);
		msSpW.measFreqRef().put(0,MFrequency::LSRK);
	}
	//Now the DD
	{
		MSDataDescColumns msDD(outMsPtr_p->dataDescription());
		if(outMsPtr_p->dataDescription().nrow()==0)
			outMsPtr_p->dataDescription().addRow();
		msDD.spectralWindowId().put(0,0);
		msDD.polarizationId().put(0,0);
		msDD.flagRow().put(0,false);
	}
	MSColumns(*outMsPtr_p).dataDescId().fillColumn(0);


}
void MSUVBin::copySubtable(const std::string& tabName, const Table& inTab,const bool norows)
{
	//outMsPtr_p->closeSubTables();
	std::string outName(outMsPtr_p->tableName() + '/' + tabName);

	if (PlainTable::tableCache()(outName)){
	  //cerr << "cpy subtable "<< outName << endl;
		Table outTab(outName, Table::Update);
		if(norows){
			Vector<rownr_t> rownums=outTab.rowNumbers();
			outTab.removeRow(rownums);
		}
		else{
			TableCopy::copySubTables(outTab, inTab);
			TableCopy::copyInfo(outTab, inTab);
			//cerr << "ROWS "<< inTab.nrow() << " " << outTab.nrow() << endl;
			TableCopy::copyRows(outTab, inTab);
			/*outTab=Table();
			cerr << "copying " << tabName << endl;
			inTab.copy(outName, Table::New);
			*/
		}
	}
	else{
		inTab.deepCopy(outName, Table::New, false, Table::AipsrcEndian, norows);
	}
	Table outTab(outName, Table::Update);
	outMsPtr_p->rwKeywordSet().defineTable(tabName, outTab);
	outMsPtr_p->initRefs();

	return;
}

void MSUVBin::fillFieldTable() {
    MSFieldColumns msField(outMsPtr_p->field());

    if(outMsPtr_p->field().nrow()==0)
    	outMsPtr_p->field().addRow();

    msField.sourceId().put(0, 0);
    msField.code().put(0, "");
    std::string sourceName="MSUVBIN";
    int fieldId=MSColumns(*mss_p[0]).fieldId()(0);

    sourceName=MSFieldColumns((mss_p[0])->field()).name()(fieldId);
    msField.name().put(0, sourceName);
    int numPoly = 0;

    //
    Vector<MDirection> radecMeas(1);
    radecMeas(0)=phaseCenter_p;

    double obsTime=MSColumns(*mss_p[0]).time()(0);
    msField.time().put(0, obsTime);
    msField.numPoly().put(0, numPoly);
    msField.delayDirMeasCol().put(0, radecMeas);
    msField.phaseDirMeasCol().put(0, radecMeas);
    msField.referenceDirMeasCol().put(0, radecMeas);
    msField.flagRow().put(0, false);
    MSColumns(*outMsPtr_p).fieldId().fillColumn(0);
}

bool MSUVBin::String2MDirection(const std::string& theString,
		    MDirection& theMeas, const std::string msname){

  std::istringstream istr(theString);
  int fieldid;
  istr >> fieldid;
  if(!istr.fail() && msname != ""){
	  //We'll interprete string as a field id of ms
	  MeasurementSet thems(msname);
	  theMeas=MSFieldColumns(thems.field()).phaseDirMeas(fieldid);
	  return true;
  }


  QuantumHolder qh;
  std::string error;

  Vector<std::string> str;
  //In case of compound strings with commas or empty space
  sepCommaEmptyToVectorStrings(str, theString);

  if(str.nelements()==3){
	  qh.fromString(error, str[1]);
	  casacore::Quantity val1=qh.asQuantity();
      qh.fromString(error, str[2]);
      casacore::Quantity val2=qh.asQuantity();
      MDirection::Types tp;
      if(!MDirection::getType(tp, str[0])){
          std::ostringstream oss;
    	  oss << "Could not understand Direction frame...defaulting to J2000 " ;
    	  cerr << oss.str() << endl;
    	  tp=MDirection::J2000;
      }
      theMeas=MDirection(val1,val2,  tp);
      return true;
  }
  else if(str.nelements()==2){
	  qh.fromString(error, str[0]);
      casacore::Quantity val1=qh.asQuantity();
      qh.fromString(error, str[1]);
      casacore::Quantity val2=qh.asQuantity();
      theMeas=MDirection(val1, val2);
      return true;
 }
  else if(str.nelements()==1){
      //Must be a string like sun, moon, jupiter
	  casacore::Quantity val1(0.0, "deg");
      casacore::Quantity val2(90.0, "deg");
      theMeas=MDirection(val1, val2);
      MDirection::Types ref;
      int numAll;
      int numExtra;
      const unsigned int *dum;
      const std::string *allTypes=MDirection::allMyTypes(numAll, numExtra, dum);
      //if it is SUN moon etc
      if(MDirection::getType(ref,str[0])){

    	  theMeas=MDirection(val1, val2, ref);
    	  return true;
      }
      if(MeasTable::Source(theMeas, str[0])){
    	  return true;
      }
      if(!MDirection::getType(ref, str[0])){
          Vector<std::string> all(numExtra);
    	  for(int k =0; k < numExtra; ++k){
    		  all[k]=*(allTypes+numAll-k-1);
    	  }
          std::ostringstream oss;
    	  oss << "Could not understand Direction string " <<str[0] << "\n"  ;
    	  oss << "Valid ones are " << all;
    	  cerr << oss.str() <<  " or one of the valid known sources in the data repos" << endl;
    	  theMeas=MDirection(val1, val2);
    	  return false;
      }

  }




  ///If i am here i don't know how to interprete this


  return false;
}


void MSUVBin::makeSFConv(Cube<Complex>& convFunc, Vector<int>& convSupport, double& wScale, int& convSampling, int& convSize){
  Vector<double> uvOffset(2);
  uvOffset(0)=double(nx_p)/2.0;
  uvOffset(1)=double(ny_p)/2.0;
  Vector<double> uvScale(2);
  //cerr << "increments " << csys_p.increment() << endl;
  uvScale(0)=fabs(nx_p*csys_p.increment()(0));
  uvScale(1)=fabs(ny_p*csys_p.increment()(1));
  /////no w 
  wScale=0.0;
  
  ConvolveGridder<double, Complex>
    gridder(IPosition(2, nx_p, ny_p), uvScale, uvOffset, "SF");
  convSupport.resize(1);
  convSupport=gridder.cSupport()(0);
  convSize=convSupport(0);
  convSampling=gridder.cSampling();
  //cerr << " support " << gridder.cSupport() <<  "  sampling " << convSampling << endl;
  
  Vector<double> cfunc1D=gridder.cFunction();

  //cerr << "convFunc " << cfunc1D << endl;
  convFunc.resize(convSampling*convSupport(0), convSampling*convSupport(0), 1);
  convFunc.set(Complex(0.0));
  for (int k=0; k <  convSampling*convSupport(0); ++k){
    for (int j=0; j <  convSampling*convSupport(0); ++j){
      convFunc(j, k,0)=Complex(cfunc1D(k)*cfunc1D(j));
    }
  }
  
}

void MSUVBin::makeWConv(vi::VisibilityIterator2& iter, Cube<Complex>& convFunc, Vector<int>& convSupport,
			double& wScale, int& convSampling, int& convSize){
  ///////Let's find  ... the maximum w
  vi::VisBuffer2 *vb=iter.getVisBuffer();
  double maxW=0.0;
  double minW=1e99;
  double nval=0;
  double rmsW=0.0;
  for (iter.originChunks(); iter.moreChunks(); iter.nextChunk()) {
    for (iter.origin(); iter.more(); iter.next()) {
      maxW=max(maxW, max(abs(vb->uvw().row(2)*max(vb->getFrequencies(0))))/C::c);
	minW=min(minW, min(abs(vb->uvw().row(2)*min(vb->getFrequencies(0))))/C::c);
	///////////some shenanigans as some compilers is confusing * operator for vector
	Vector<double> elw;
	elw=vb->uvw().row(2);
	elw*=vb->uvw().row(2);
	//////////////////////////////////////////////////
	rmsW+=sum(elw);

	nval+=double(vb->nRows());
      }
    }
    rmsW=sqrt(rmsW/double(nval))*max(vb->getFrequencies(0))/C::c;
    double maxUVW=rmsW < 0.5*(minW+maxW) ? 1.05*maxW: (rmsW /(0.5*((minW)+maxW))*1.05*maxW) ;
    //Int wConvSize=Int(maxUVW*fabs(sin(fabs(csys_p.increment()(0))*max(nx_p, ny_p)/2.0)));
    //////////TEST
    int wConvSize=2*int(maxUVW*fabs(sin(fabs(csys_p.increment()(0))*max(nx_p, ny_p)/2.0)));
    /////////////////
    wScale=double((wConvSize-1)*(wConvSize-1))/maxUVW;
    if(wConvSize <2) 
      ThrowCc("Should not be using wprojection");
    int maxMemoryMB=HostInfo::memoryTotal(true)/1024;
    double maxConvSizeConsidered=sqrt(double(maxMemoryMB)/8.0*1024.0*1024.0/double(wConvSize));
    CompositeNumber cn(int(maxConvSizeConsidered/2.0)*2);
    //cerr << "max ConvSize considered " << maxConvSizeConsidered << endl;
    convSampling=10;
    convSize=max(nx_p, ny_p);
    convSize=min(convSize,(int)cn.nearestEven(int(maxConvSizeConsidered/2.0)*2));
    int maxConvSize=convSize; 
    CoordinateSystem coords=csys_p;
    DirectionCoordinate dc=coords.directionCoordinate(0);
    Vector<double> sampling;
    sampling = dc.increment();
    sampling*=double(convSampling);
    sampling[0]*=double(cn.nextLargerEven(int(float(nx_p)-0.5)))/double(convSize);
    sampling[1]*=double(cn.nextLargerEven(int(float(ny_p)-0.5)))/double(convSize);
    dc.setIncrement(sampling);
     Vector<double> unitVec(2);
  unitVec=convSize/2;
  dc.setReferencePixel(unitVec);
  
  // Set the reference value to that of the image center for sure.
  {
    // dc.setReferenceValue(mTangent_p.getAngle().getValue());
    MDirection wcenter;  
    Vector<double> pcenter(2);
    pcenter(0) = nx_p/2;
    pcenter(1) = ny_p/2;    
    coords.directionCoordinate(0).toWorld( wcenter, pcenter );
    dc.setReferenceValue(wcenter.getAngle().getValue());
  }
  coords.replaceCoordinate(dc, 0);
  IPosition pbShape(4, convSize, convSize, 1, 1);
  TempImage<Complex> twoDPB(pbShape, coords);
  convFunc.resize(); // break any reference 
  convFunc.resize(convSize/2-1, convSize/2-1, wConvSize);
  convFunc.set(0.0);
  bool convFuncStor=false;
  Complex *convFuncPtr=convFunc.getStorage(convFuncStor);
  IPosition start(4, 0, 0, 0, 0);
  IPosition pbSlice(4, convSize, convSize, 1, 1);
  Vector<Complex> maxes(wConvSize);
  bool maxdel;
  Complex* maxptr=maxes.getStorage(maxdel);
  int inner=convSize/convSampling;
  //cerr << "inner " << inner << endl;
  Matrix<Complex> corr(inner, inner);
  
  Vector<double> uvOffset(2);
  uvOffset(0)=double(nx_p)/2.0;
  uvOffset(1)=double(ny_p)/2.0;
  Vector<double> uvScale(2);
  Vector<Complex> correction(inner);
  //cerr << "increments " << csys_p.increment() << endl;
  uvScale(0)=fabs(nx_p*csys_p.increment()(0));
  uvScale(1)=fabs(ny_p*csys_p.increment()(1));
 
  
   ConvolveGridder<double, Complex>
   
   ggridder(IPosition(2, inner, inner), uvScale, uvOffset, "SF");
  /////////////////////////////////////////////////////////
  /////////////Testing
  /*correction.resize(2*inner);
  uvScale *=2.0;
  uvOffset *=2.0;
   ConvolveGridder<Double, Complex>
     ggridder(IPosition(2, 2*inner, 2*inner), uvScale, uvOffset, "SF");
   for (Int iy=-inner/2;iy<inner/2;iy++) {
     
     ggridder.correctX1D(correction, iy+inner);
     corr.row(iy+inner/2)=correction(Slice(inner/2, inner));
   }
  */
  /////////////////////////////////
   //////////////////////////////////////////
   
  for (int iy=-inner/2;iy<inner/2;iy++) {
     
     ggridder.correctX1D(correction, iy+inner/2);
     corr.row(iy+inner/2)=correction;
   }
   
   
   bool cpcor;
   Complex *cor=corr.getStorage(cpcor);
  double s1=sampling(1);
  double s0=sampling(0);
  ///////////
  // Planning is NOT thread safe in FFTW, so the plan is made once here,
  // outside the OpenMP loop. fftwf_execute_dft() on distinct arrays IS
  // thread safe, so every thread shares this single plan.
  // FFTW_UNALIGNED: casacore storage has no SIMD alignment guarantee and
  // new-array execute needs the same alignment as at plan time.
  // The 2-D transform is square, so column-major vs row-major is irrelevant.
  fftwf_plan fftPlan=0;
  {
    Matrix<Complex> planBuf(convSize, convSize);
    bool planCopy;
    Complex *planPtr=planBuf.getStorage(planCopy);
    fftwf_complex *fp=reinterpret_cast<fftwf_complex*>(planPtr);
    fftPlan=fftwf_plan_dft_2d(convSize, convSize, fp, fp,
                              FFTW_FORWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);
    planBuf.putStorage(planPtr, planCopy);
  }
  if(fftPlan==0)
    throw(AipsError("MSUVBin::makeWConv: could not create FFTW plan"));
  // release the plan on every exit path (including exceptions)
  struct PlanGuard {
    fftwf_plan p;
    ~PlanGuard(){ if(p) fftwf_destroy_plan(p); }
  } planGuard={fftPlan};
   //////////
#ifdef _OPENMP
   omp_set_nested(0);
#endif
   //////openmp like to share reference param ...making a copy to reduce shared objects
   int cpConvSize=convSize;
   int cpWConvSize=wConvSize;
   double cpWscale=wScale;
   int cpConvSamp=convSampling;
  
   ///////////////
  
  convSupport.resize(wConvSize);
  convSupport=-1;
  Vector<int> pcsupp;
  pcsupp=convSupport;
  bool delsupstor;
  int* suppstor=pcsupp.getStorage(delsupstor);
  ////////////

   //Float max0=1.0;
#pragma omp parallel for default(none) firstprivate(cpWConvSize, cpConvSize, convFuncPtr, s0, s1, fftPlan, maxptr, cpWscale,inner, cor, maxConvSize, cpConvSamp, suppstor )

  for (int iw=0; iw< cpWConvSize;iw++) {
    // First the w term
    Matrix<Complex> screen(cpConvSize, cpConvSize);
    Matrix<Complex> screen2(cpConvSize, cpConvSize);
    screen=0.0;
    screen2=0.0;
    bool cpscr;
    bool cpscr2;
    Complex *scr=screen.getStorage(cpscr);
    Complex *scr2=screen2.getStorage(cpscr2);
    double twoPiW=2.0*M_PI*double(iw*iw)/cpWscale;
    for (int iy=-inner/2;iy<inner/2;iy++) {
      double m=s1*double(iy);
      double msq=m*m;
      //////Int offset= (iy+convSize/2)*convSize;
      ///FFT origin at [0,0]: negative indices wrap to the end
      ooLong offset= (iy>-1 ? iy : ooLong(iy+cpConvSize))*ooLong(cpConvSize);
      for (int ix=-inner/2;ix<inner/2;ix++) {
	//////	  Int ind=offset+ix+convSize/2;
	///FFT origin at [0,0]: negative indices wrap to the end
	ooLong ind=offset+(ix > -1 ? ooLong(ix) : ooLong(ix+cpConvSize));
	double l=s0*double(ix);
	double rsq=l*l+msq;
	if(rsq<1.0) {
	  double phase=twoPiW*(sqrt(1.0-rsq)-1.0);
	  double cval, sval;
	  SINCOS(phase, sval, cval);
	  
	  Complex comval(cval, sval);
	  scr2[ind]=(cor[ooLong(ix+inner/2)+ ooLong((iy+inner/2))*ooLong(inner)])*comval;
	  scr[ind]=comval;
	  
	}
      }
      
    }
    // Now FFT and get the result back
    // In-place forward 2-D FFT, unnormalised, exp(-i...) as cfft2f was.
    // Thread safe: shared plan is only read; each thread uses its own
    // screen buffers. No work array needed.
    fftwf_complex *fscr=reinterpret_cast<fftwf_complex*>(scr);
    fftwf_complex *fscr2=reinterpret_cast<fftwf_complex*>(scr2);
    fftwf_execute_dft(fftPlan, fscr, fscr);
    fftwf_execute_dft(fftPlan, fscr2, fscr2);
    screen.putStorage(scr, cpscr);
    screen2.putStorage(scr2, cpscr2);
    ooLong offset=static_cast<unsigned int>(iw*(cpConvSize/2-1)*(cpConvSize/2-1));
    maxptr[iw]=screen(0,0);
    for (unsigned int y=0; y< static_cast<unsigned int>(cpConvSize/2)-1; ++y){
      for (unsigned int x=0; x< static_cast<unsigned int>(cpConvSize/2)-1; ++x){
	convFuncPtr[offset+ooLong(y*(cpConvSize/2-1))+ooLong(x)] = screen(x,y);
      }
    } 
    /*    Bool found=false; 
    Int trial=0;
     for (trial=0; trial<cpConvSize/2-2;++trial) {
      // if((abs(convFunc(trial,0,iw))>1e-3)||(abs(convFunc(0,trial,iw))>1e-3) ) {
       if((abs(screen(trial,0))<1e-3)||(abs(screen(0,trial))<1e-3) ) {
	//cout <<"iw " << iw << " x " << abs(convFunc(trial,0,iw)) << " y " 
	//   <<abs(convFunc(0,trial,iw)) << endl; 
	found=true;
	break;
      }
      }
     if(found) {
      suppstor[iw]=Int(0.5+Float(trial)/Float(cpConvSamp))+1;
      if(suppstor[iw]*cpConvSamp*2 >= maxConvSize){
	suppstor[iw]=cpConvSize/2/cpConvSamp-1;
      }
     }
    */
  }
   
  
#ifdef _OPENMP
  omp_set_nested(0);
#endif

  /* convFunc.putStorage(convFuncPtr, convFuncStor);
  maxes.putStorage(maxptr, maxdel);
  Complex maxconv=max(abs(maxes));
  convFunc=convFunc/real(maxconv);
  convFuncPtr=convFunc.getStorage(convFuncStor);
  */
  
#pragma omp parallel for default(none) firstprivate(suppstor, cpConvSize, cpWConvSize, cpConvSamp, convFuncPtr, maxConvSize, maxes)  
  for (int iw=0;iw<cpWConvSize;iw++) {
    bool found=false;
    int trial=0;
    ooLong ploffset=ooLong(cpConvSize/2-1)*ooLong(cpConvSize/2-1)*ooLong(iw);
    ////////////////  
    //  for (trial=cpConvSize/2-2;trial>0;trial--) {
    //  // if((abs(convFunc(trial,0,iw))>1e-3)||(abs(convFunc(0,trial,iw))>1e-3) ) {
//	     if((abs(convFuncPtr[trial+ploffset])>1e-2)||(abs(convFuncPtr[trial*(cpConvSize/2-1)+ploffset])>1e-2) ) {
//	//cout <<"iw " << iw << " x " << abs(convFunc(trial,0,iw)) << " y " 
//	//   <<abs(convFunc(0,trial,iw)) << endl; 
//	found=true;
//	break;
 //     }
 //     }
  ///////////////////////
        
    for (trial=0; trial<cpConvSize/2-2;++trial) {
    //for (trial=cpConvSize/2-2;trial>0;trial--) {
    // if((abs(convFunc(trial,0,iw))>1e-3)||(abs(convFunc(0,trial,iw))>1e-3) ) {
     if((abs(convFuncPtr[ooLong(trial)+ploffset])/abs(maxes[0])< 1e-3)||(abs(convFuncPtr[ooLong(trial*(cpConvSize/2-1))+ploffset])/abs(maxes[0]) < 1e-3) ) {
      //if((abs(convFuncPtr[ooLong(trial)+ploffset]) < 1e-3)||(abs(convFuncPtr[ooLong(trial*(cpConvSize/2-1))+ploffset]) < 1e-3) ) {
      //if(abs(convFuncPtr[ooLong(trial)+ploffset])*abs(convFuncPtr[ooLong(trial*(cpConvSize/2-1))+ploffset]) < 1e-3){
      ///diagonal
      //if(abs(convFuncPtr[ooLong((Double(trial)/sqrt(2.0))*(cpConvSize/2-1))+ploffset+ooLong((Double(trial)/sqrt(2.0)))]) < 1e-4){
	//cout <<"iw " << iw << " x " << abs(convFunc(trial,0,iw)) << " y " 
	//   <<abs(convFunc(0,trial,iw)) << endl; 
	found=true;
	break;
      }
      }
      
    if(found) {
      suppstor[iw]=int(0.5+float(trial)/float(cpConvSamp))+1;
    }
    else{
      suppstor[iw]=int(0.5+float(cpConvSize/2-2)/float(cpConvSamp))+1;
    }
      if(suppstor[iw]*cpConvSamp*2 >= maxConvSize){
	suppstor[iw]=cpConvSize/2/cpConvSamp-1;
      
    }
  }
  


  convFunc.putStorage(convFuncPtr, convFuncStor);
  /*  maxes.putStorage(maxptr, maxdel);
  Complex maxconv=max(abs(maxes));
  convFunc=convFunc/real(maxconv);
  */
  pcsupp.putStorage(suppstor, delsupstor);
  convSupport=pcsupp;
  ////////////TESTING

  //cerr<< " convsupp " << convSupport << endl;

  //convSupport.set(0);
  /////////////////


  // Normalize such that plane 0 sums to 1 (when jumping in
  // steps of convSampling)
  Complex pbSum=0.0;
  int iz=0;
  //for (Int iz=0; iz< convSupport.shape()[0]; ++iz){
    pbSum=0.0;

  for (int iy=-convSupport(iz);iy<=convSupport(iz);iy++) {
    for (int ix=-convSupport(iz);ix<=convSupport(iz);ix++) {
      pbSum+=real(convFunc(abs(ix)*cpConvSamp,abs(iy)*cpConvSamp,iz));
    }
  }
  //convFunc.xyPlane(iz) = convFunc.xyPlane(iz)/Complex(pbSum);
  // }
  //cerr << "pbSum " << pbSum << endl;
   for (int iz2=0; iz2< convSupport.shape()[0]; ++iz2){
     convFunc.xyPlane(iz2)= convFunc.xyPlane(iz2)/pbSum;

   }
   int newConvSize=2*(max(convSupport)+2)*convSampling;
  
  if(newConvSize < convSize){
    IPosition blc(3, 0,0,0);
    IPosition trc(3, (newConvSize/2-2),
		  (newConvSize/2-2),
		  convSupport.shape()(0)-1);
   
    Cube<Complex> newConvFunc=convFunc(blc,trc);
    convFunc.resize();
    convFunc=newConvFunc;
    // convFunctions_p[actualConvIndex_p]->assign(Cube<Complex>(convFunc(blc,trc)));
    convSize=newConvSize;
    //cerr << "new convsize " << convSize << endl;
  }


  //////////////////////TESTING
  //convFunc*=Complex(1.0/5.4, 0.0);

  ////////////////////////////
  //// if(pbSum>0.0) {
  ////  convFunc*=Complex(1.0/pbSum,0.0);
  //// }
  ///  else {
  ///  cerr << "Convolution function integral is not positive"
  ///	 << endl;
  /// } 
  /////////////TEST
  
  /* Int maxConvSupp=max(convSupport)+1;
   for (Int iw=1;iw<cpWConvSize; ++iw) {
     Float maxplane=max(amplitude(convFunc.xyPlane(iw)));
     for (Int iy=0; iy< maxConvSupp*cpConvSamp; ++iy){
       for  (Int ix=0; ix< maxConvSupp*cpConvSamp; ++ix){
	 convFunc(ix, iy, iw) /=maxplane;
     }
   }
   }
  */
   /////////////////////////
  /////Write out the SF correction image
  /*String corrim=outMSName_p+String("/WprojCorrection.image");
  Path elpath(corrim);
  cerr << "Saving the correction image " << elpath.absoluteName() << "\nIt should be used to restore images to a flat noise state " << endl;
  if(!Table::isReadable(corrim)){
    ConvolveGridder<Double, Float>elgridder(IPosition(2, nx_p, ny_p),
					      uvScale, uvOffset,
					      "SF");
    CoordinateSystem newcoord=csys_p;
    StokesCoordinate st(Vector<Int>(1, Stokes::I));
    newcoord.replaceCoordinate(st, 1);
    PagedImage<Float> thisScreen(IPosition(4, nx_p, ny_p, 1, 1), newcoord, corrim);
    thisScreen.set(0.0);
    Vector<Float> correction(nx_p);
    correction=1.0;

    Int npixCorr= max(nx_p,ny_p);
    Vector<Float> sincConv(npixCorr);
    for (Int ix=0;ix<npixCorr;ix++) {
      Float x=M_PI*Float(ix-npixCorr/2)/(Float(npixCorr)*Float(convSampling));
      if(ix==npixCorr/2) {
	sincConv(ix)=1.0;
      }
      else {
	sincConv(ix)=sin(x)/x;
      }
    }
    IPosition cursorShape(4, nx_p, 1, 1, 1);
    IPosition axisPath(4, 0, 1, 2, 3);
    LatticeStepper lsx(thisScreen.shape(), cursorShape, axisPath);
    LatticeIterator<Float> lix(thisScreen, lsx);
    for(lix.reset();!lix.atEnd();lix++) {
      Int iy=lix.position()(1);
      elgridder.correctX1D(correction, iy);
    
      for (Int ix=0;ix<nx_p; ++ix) {
	//correction(ix)=sincConv(ix)*sincConv(iy);
	correction(ix)*=sincConv(ix)*sincConv(iy);
      }
      lix.rwVectorCursor()=correction;
    }
  }

  */
  // Write out FT of screen as an image
  /*  if(1) {
      CoordinateSystem ftCoords(coords);
      Int directionIndex=ftCoords.findCoordinate(Coordinate::DIRECTION);
      AlwaysAssert(directionIndex>=0, AipsError);
      dc=coords.directionCoordinate(directionIndex);
      Vector<Bool> axes(2); axes(0)=true;axes(1)=true;
      Vector<Int> shape(2); shape(0)=convSize;shape(1)=convSize;
      Coordinate* ftdc=dc.makeFourierCoordinate(axes,shape);
      ftCoords.replaceCoordinate(*ftdc, directionIndex);
      delete ftdc; ftdc=0;
      ostringstream name;
      name << "FTScreen" ;
      if(Table::canDeleteTable(name)) Table::deleteTable(name);
      PagedImage<Complex> thisScreen(IPosition(4, convFunc.shape()(0), convFunc.shape()(1), 1, convFunc.shape()(2)), ftCoords, name);
      thisScreen.put(convFunc.reform(IPosition(4, convFunc.shape()(0), convFunc.shape()(1), 1, convFunc.shape()(2))));
      if(Table::canDeleteTable("CORR2")) Table::deleteTable("CORR2");
       PagedImage<Complex> thisScreen2(IPosition(4, corr.shape()(0), corr.shape()(1), 1, 1), ftCoords, "CORR2");
       thisScreen2.put(corr.reform(IPosition(4, corr.shape()(0), corr.shape()(1), 1, 1)));

      //LatticeExpr<Float> le(real(twoDPB));
      //thisScreen.copyData(le);
      //thisScreen.put(real(screen));
    }
  */

  
}

int MSUVBin::sepCommaEmptyToVectorStrings(Vector<std::string>& lesStrings,
				 const std::string& str){

    std::string oneStr=str;
    int nsep=0;
    // decide if its comma seperated or empty space seperated
    std::string sep;
    if((nsep=casacore::SubStringCount(oneStr, ",")) > 0){
      sep=",";
    }
    else {
      nsep=casacore::SubStringCount(oneStr, " ");
      sep=" ";
    }
    if(nsep == 0){
      lesStrings.resize(1);
      lesStrings=oneStr;
      nsep=1;
    }
    else{
      std::string *splitstrings = new std::string[nsep+1];
      nsep=split(oneStr, splitstrings, nsep+1, sep);
      lesStrings.resize(nsep);
      int index=0;
      for (int k=0; k < nsep; ++k){
	if((std::string(splitstrings[k]) == std::string(""))
	   || (std::string(splitstrings[k]) == std::string(" "))){
	  lesStrings.resize(lesStrings.nelements()-1, true);
	}
	else{
	  lesStrings[index]=splitstrings[k];
	  ++index;
	}
      }
      delete [] splitstrings;
    }

    return nsep;

}



} //# NAMESPACE CASA - END

