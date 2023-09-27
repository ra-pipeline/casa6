//# SDAlgorithmWSClean.cc: Implementation of SDAlgorithmAAspClean classes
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
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/OS/HostInfo.h>
#include <synthesis/ImagerObjects/SDAlgorithmWSClean.h>

#include <components/ComponentModels/SkyComponent.h>
#include <components/ComponentModels/ComponentList.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/casa/OS/File.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/Lattices/TiledLineStepper.h>
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <synthesis/TransformMachines/StokesImageUtil.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/OS/Directory.h>
#include <casacore/tables/Tables/TableLock.h>

#include<synthesis/ImagerObjects/SIMinorCycleController.h>

#include <casacore/casa/sstream.h>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>

#include <casacore/casa/System/Choice.h>
#include <msvis/MSVis/StokesVector.h>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

  SDAlgorithmWSClean::SDAlgorithmWSClean(Int largestScale, Int stoppointmode):
    SDAlgorithmBase(),
    itsMatPsf(), itsMatResidual(), itsMatModel(),
    itsCleaner(),
    itsStopPointMode(stoppointmode),
    //itsMCsetup(true),
    //itsFusedThreshold(fusedThreshold), // need to revisit if WSClean needs fusedthrehold
    //itsPrevPsfWidth(0),
    //itsIsSingle(isSingle),
    itsUserLargestScale(largestScale)
  {
    itsAlgorithmName = String("wildscale");
  }

  SDAlgorithmWSClean::~SDAlgorithmWSClean()
  {

  }

  void SDAlgorithmWSClean::initializeDeconvolver()
  {
    LogIO os(LogOrigin("SDAlgorithmWSClean", "initializeDeconvolver", WHERE));
    AlwaysAssert((bool)itsImages, AipsError);

    itsImages->residual()->get( itsMatResidual, true );
    itsImages->model()->get( itsMatModel, true );
    itsImages->psf()->get( itsMatPsf, true );
    itsImages->mask()->get( itsMatMask, true );

    // Parts to be repeated at each minor cycle start....
      Matrix<Float> tempMat(itsMatPsf);
      itsCleaner.setPsf(tempMat);
      
    // read psf Aspen (Moffat+Gaussian) parameter values to set up the initial scales
    // This is like the "getPSFGaussianWidth" before but provides 
    // width and beta from the Moffat+Gaussian fit
    // only needs to be done once at the beginning of the minor cycle
    
    itsCleaner.readPsfAspen(tempMat);
    
    // don't need this. Keep it for development
    const Float width = itsCleaner.getPsfGaussianWidth(*(itsImages->psf()));
    
      //if user does not provide the largest scale, we calculate it internally.
      itsCleaner.setUserLargestScale(itsUserLargestScale);
     // itsScale, itsScaleXfrs are set here
      itsCleaner.setInitScaleXfrs();


      itsCleaner.stopPointMode( itsStopPointMode );
      itsCleaner.ignoreCenterBox( true ); // Clean full image

      itsCleaner.setFusedThreshold(itsFusedThreshold);


    itsCleaner.setInitScaleMasks(itsMatMask);
    itsCleaner.setwscontrol(0, 0, 0, Quantity(0.0, "%"));/// Needs to come before the rest

    Matrix<Float> tempMat1;
    tempMat1.reference(itsMatResidual);
    itsCleaner.setDirty( tempMat1 );

    // InitScaleXfrs and InitScaleMasks should already be set
    itsScaleSizes.clear();
    itsScaleSizes = itsCleaner.getActiveSetAspen();
    itsScaleSizes.push_back(0.0); // put 0 scale
    itsCleaner.defineAspScales(itsScaleSizes);

  }


  void SDAlgorithmWSClean::takeOneStep( Float loopgain,
					  Int cycleNiter,
					  Float cycleThreshold,
					  Float &peakresidual,
					  Float &modelflux,
					  Int &iterdone)
  {
    LogIO os( LogOrigin("SDAlgorithmWSClean","takeOneStep", WHERE) );

    Quantity thresh(cycleThreshold, "Jy");
    itsCleaner.setwscontrol(cycleNiter, loopgain, thresh, Quantity(0.0, "%"));
    Matrix<Float> tempModel;
    tempModel.reference( itsMatModel );
    //save the previous model
    Matrix<Float> prevModel;
    prevModel = itsMatModel;

    //cout << "WSALMS,  matrix shape : " << tempModel.shape() << " array shape : " << itsMatModel.shape() << endl;

    // retval
    //  1 = converged
    //  0 = not converged but behaving normally
    // -1 = not converged and stopped on cleaning consecutive smallest scale
    // -2 = not converged and either large scale hit negative or diverging
    // -3 = clean is diverging rather than converging
    itsCleaner.startingIteration( 0 );
    Int retval = itsCleaner.wsclean( tempModel );
    iterdone = itsCleaner.numberIterations();

    if( retval==-1 ) {os << LogIO::WARN << "WSClean minor cycle stopped on cleaning consecutive smallest scale" << LogIO::POST; }
    if( retval==-2 ) {os << LogIO::WARN << "WSClean minor cycle stopped at large scale negative or diverging" << LogIO::POST;}
    if( retval==-3 ) {os << LogIO::WARN << "WSClean minor cycle stopped because it is diverging" << LogIO::POST; }

    // update residual - this is critical
    itsMatResidual = itsCleaner.getterResidual();
    
    // debug
    /*Matrix<Float> tempMat1;
    tempMat1.reference(itsMatResidual);
    cout << "itsMatResidual(1181,1165)" << tempMat1(1181,1665) << endl;
    cout << "itsMatModel(1181,1165)" << tempModel(1181,1665) << endl;
    cout << "writing out residual image within the minor cycle" << endl;
    itsCleaner.writeMatrixToDisk("myresidual", tempMat1);
    cout << "writing out model image within the minor cycle" << endl;
    itsCleaner.writeMatrixToDisk("mymodel", tempModel);*/


    peakresidual = itsCleaner.getterPeakResidual();
    //cout << "SDAlg: peakres " << peakresidual << endl;
    modelflux = sum( itsMatModel );
    cout << "modelflux " << modelflux << endl;
  }

  void SDAlgorithmWSClean::finalizeDeconvolver()
  {
    (itsImages->residual())->put( itsMatResidual );
    (itsImages->model())->put( itsMatModel );
  }

} //# NAMESPACE CASA - END
