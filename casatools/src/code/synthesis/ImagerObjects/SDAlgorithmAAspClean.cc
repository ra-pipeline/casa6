//# SDAlgorithmAAspClean.cc: Implementation of SDAlgorithmAAspClean classes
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

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/OS/HostInfo.h>
#include <synthesis/ImagerObjects/SDAlgorithmAAspClean.h>
#include <synthesis/MeasurementEquations/ComponentRelaxationMatrixCleaner.h>

#include <components/ComponentModels/SkyComponent.h>
#include <components/ComponentModels/ComponentList.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/PagedImage.h>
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
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/OS/Directory.h>
#include <casacore/tables/Tables/TableLock.h>
#include <casacore/tables/Tables/TableUtil.h>

#include<synthesis/ImagerObjects/SIMinorCycleController.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>

#include <casacore/casa/System/Choice.h>
#include <msvis/MSVis/StokesVector.h>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

  namespace {
    Double residualSquaredNorm(const Array<Float>& residual)
    {
      Double norm = 0.0;
      for (auto value = residual.begin(); value != residual.end(); ++value)
        norm += Double(*value) * Double(*value);
      return norm;
    }
  }

  SDAlgorithmAAspClean::SDAlgorithmAAspClean(Float fusedThreshold, bool isSingle,
      Int largestScale, Int stoppointmode, bool componentRelaxation,
      Float relaxConstraintRadius, Int relaxMaxComponents, Int relaxMaxIter,
      Bool relaxPositive, Int relaxBlockIter, Int relaxWalkSteps,
      Float relaxWalkRadius, Float relaxWalkCooling,
      Float relaxMovedFraction, Int relaxSeed, const String& relaxObjective,
      Bool relaxSuperresolve, Bool relaxFixedFlux,
      Float relaxAmplitudeReg, Float relaxPositionReg,
      Float relaxMinImprovement, Float relaxMaxPeakRatio,
      Float relaxMaxRoughnessRatio, Int relaxBacktrackSteps,
      Float relaxBacktrackFactor, Float relaxRapidProgressRatio,
      Float relaxStalledProgressRatio, Int relaxRmsNormalizationIter):
    SDAlgorithmBase(),
    itsMatPsf(), itsMatResidual(), itsMatModel(),
    itsCleaner(componentRelaxation
        ? std::unique_ptr<AspMatrixCleaner>(new ComponentRelaxationMatrixCleaner())
        : std::unique_ptr<AspMatrixCleaner>(new AspMatrixCleaner())),
    itsStopPointMode(stoppointmode),
    itsFusedThreshold(fusedThreshold),
    itsUserLargestScale(largestScale),
    itsMCsetup(true),
    itsPrevPsfWidth(0),
    itsIsSingle(isSingle),
    itsComponentRelaxation(componentRelaxation),
    itsRelaxSuperresolve(relaxSuperresolve),
    itsCumulativeRelaxationRmsRatio(1.0),
    itsSuperresolutionBeamFactor(1.0),
    itsRelaxationTraceCycle(0),
    itsHasPendingRelaxationTrace(false),
    itsPendingPostMinorResidualNorm(0.0)
  {
    itsAlgorithmName = componentRelaxation
        ? String("component-relaxation") : String("asp");
    if (componentRelaxation) {
      ComponentRelaxationMatrixCleaner* relaxationCleaner =
          static_cast<ComponentRelaxationMatrixCleaner*>(itsCleaner.get());
      relaxationCleaner->setAdaptiveRelaxationStart(
          true, relaxRapidProgressRatio, relaxStalledProgressRatio,
          relaxRmsNormalizationIter);
      relaxationCleaner->setRelaxationControl(
              relaxConstraintRadius, relaxMaxComponents, relaxMaxIter,
              relaxPositive, relaxBlockIter, relaxWalkSteps,
              relaxWalkRadius, relaxWalkCooling, relaxMovedFraction,
              relaxSeed, relaxObjective, relaxFixedFlux,
              relaxAmplitudeReg, relaxPositionReg, relaxMinImprovement,
              relaxMaxPeakRatio, relaxMaxRoughnessRatio,
              relaxBacktrackSteps, relaxBacktrackFactor);
    }
  }

  SDAlgorithmAAspClean::~SDAlgorithmAAspClean()
  {

  }

  void SDAlgorithmAAspClean::initializeDeconvolver()
  {
    LogIO os(LogOrigin("SDAlgorithmAAspClean", "initializeDeconvolver", WHERE));
    AlwaysAssert((bool)itsImages, AipsError);

    itsImages->residual()->get( itsMatResidual, true );
    if (itsComponentRelaxation && itsHasPendingRelaxationTrace) {
      const Double recomputedNorm = residualSquaredNorm(itsMatResidual);
      const Double epsilon = std::numeric_limits<Double>::epsilon();
      os << LogIO::NORMAL << "RELAX_RMS_MAJOR cycle="
         << itsRelaxationTraceCycle
         << " post_minor_residual_norm="
         << itsPendingPostMinorResidualNorm
         << " recomputed_residual_norm=" << recomputedNorm
         << " recomputed_rms_ratio=" << std::sqrt(recomputedNorm
              / std::max(itsPendingPostMinorResidualNorm, epsilon))
         << LogIO::POST;
      itsHasPendingRelaxationTrace = false;
    }
    itsImages->model()->get( itsMatModel, true );
    itsImages->psf()->get( itsMatPsf, true );
    itsImages->mask()->get( itsMatMask, true );

    // Initialize the AspMatrixCleaner.
    // If it's single channel, this only needs to be computed once.
    // Otherwise, it needs to be called repeatedly at each minor cycle start to
    // get psf for each channel
    if (itsMCsetup)
    {
      Matrix<Float> tempMat(itsMatPsf);
      itsCleaner->setPsf(tempMat);
      // Initial scales are unchanged and only need to be
      // computed when psf width is updated
      const Float width = itsCleaner->getPsfGaussianWidth(*(itsImages->psf()));
      //if user does not provide the largest scale, we calculate it internally.
      itsCleaner->setUserLargestScale(itsUserLargestScale);
      // we do not use the shortest baseline approach below b/c of reasons in CAS-940 dated around Jan 2022
      // itsCleaner.getLargestScaleSize(*(itsImages->psf()));

      if (itsPrevPsfWidth != width)
      {
        itsPrevPsfWidth = width;
        itsCleaner->setInitScaleXfrs(width);
      }

      itsCleaner->stopPointMode( itsStopPointMode );
      itsCleaner->ignoreCenterBox( true ); // Clean full image
      // If it's single channel, we do not do the expensive set up repeatedly
      if (itsIsSingle)
        itsMCsetup = false;
      // Not used. Kept for unit test
      //Matrix<Float> tempMat1(itsMatResidual);
      //itsCleaner.setOrigDirty( tempMat1 );


      itsCleaner->setFusedThreshold(itsFusedThreshold);
    }

    // Parts to be repeated at each minor cycle start....
    itsCleaner->setInitScaleMasks(itsMatMask);
    itsCleaner->setaspcontrol(0, 0, 0, Quantity(0.0, "%"));/// Needs to come before the rest

    Matrix<Float> tempMat1;
    tempMat1.reference(itsMatResidual);
    itsCleaner->setDirty( tempMat1 );
    // InitScaleXfrs and InitScaleMasks should already be set
    itsScaleSizes.clear();
    itsScaleSizes = itsCleaner->getActiveSetAspen();
    itsScaleSizes.push_back(0.0); // put 0 scale
    itsCleaner->defineAspScales(itsScaleSizes);
  }


  void SDAlgorithmAAspClean::takeOneStep( Float loopgain,
					  Int cycleNiter,
					  Float cycleThreshold,
					  Float &peakresidual,
					  Float &modelflux,
					  Int &iterdone)
  {
    LogIO os( LogOrigin("SDAlgorithmAAspClean","takeOneStep", WHERE) );

    const Double minorStartResidualNorm = itsComponentRelaxation
        ? residualSquaredNorm(itsMatResidual) : 0.0;

    Quantity thresh(cycleThreshold, "Jy");
    itsCleaner->setaspcontrol(cycleNiter, loopgain, thresh, Quantity(0.0, "%"));
    Matrix<Float> tempModel;
    tempModel.reference( itsMatModel );
    //save the previous model
    Matrix<Float> prevModel;
    prevModel = itsMatModel;

    //cout << "AAspALMS,  matrix shape : " << tempModel.shape() << " array shape : " << itsMatModel.shape() << endl;

    // retval
    //  1 = converged
    //  0 = not converged but behaving normally
    // -1 = not converged and stopped on cleaning consecutive smallest scale
    // -2 = not converged and either large scale hit negative or diverging
    // -3 = clean is diverging rather than converging
    itsCleaner->startingIteration( 0 );
    Int retval = itsCleaner->aspclean( tempModel );
    iterdone = itsCleaner->numberIterations();

    if (itsComponentRelaxation) {
      const ComponentRelaxationMatrixCleaner* relaxationCleaner =
          static_cast<const ComponentRelaxationMatrixCleaner*>(itsCleaner.get());
      if (relaxationCleaner->lastRelaxationAccepted()
          && relaxationCleaner->lastInitialResidualNorm() > 0.0
          && relaxationCleaner->lastFinalResidualNorm() >= 0.0) {
        const Double rmsRatio = std::sqrt(
            relaxationCleaner->lastFinalResidualNorm()
            / relaxationCleaner->lastInitialResidualNorm());
        itsCumulativeRelaxationRmsRatio *= rmsRatio;
        const Double unconstrainedFactor =
            std::sqrt(itsCumulativeRelaxationRmsRatio);
        itsSuperresolutionBeamFactor = std::max(
            0.5, std::min(1.0, unconstrainedFactor));
        os << LogIO::NORMAL << "Accepted relaxation RMS ratio " << rmsRatio
           << "; cumulative RMS ratio "
           << itsCumulativeRelaxationRmsRatio
           << "; unconstrained restoring-beam factor "
           << unconstrainedFactor << "; superresolved factor "
           << itsSuperresolutionBeamFactor
           << (itsSuperresolutionBeamFactor != unconstrainedFactor
                   ? " (clamped)" : "")
           << LogIO::POST;
      }
    }

    if( retval==-1 ) {os << LogIO::WARN << "AspClean minor cycle stopped on cleaning consecutive smallest scale" << LogIO::POST; }
    if( retval==-2 ) {os << LogIO::WARN << "AspClean minor cycle stopped at large scale negative or diverging" << LogIO::POST;}
    if( retval==-3 ) {os << LogIO::WARN << "AspClean minor cycle stopped because it is diverging" << LogIO::POST; }

    // update residual - this is critical
    itsMatResidual = itsCleaner->getterResidual();

    if (itsComponentRelaxation) {
      ++itsRelaxationTraceCycle;
      const ComponentRelaxationMatrixCleaner* relaxationCleaner =
          static_cast<const ComponentRelaxationMatrixCleaner*>(itsCleaner.get());
      const Double postMinorResidualNorm = residualSquaredNorm(itsMatResidual);
      const Double epsilon = std::numeric_limits<Double>::epsilon();
      os << LogIO::NORMAL << "RELAX_RMS_MINOR cycle="
         << itsRelaxationTraceCycle
         << " start_residual_norm=" << minorStartResidualNorm
         << " post_hogbom_residual_norm="
         << relaxationCleaner->lastInitialResidualNorm()
         << " post_minor_residual_norm=" << postMinorResidualNorm
         << " hogbom_rms_ratio=" << std::sqrt(
              relaxationCleaner->lastInitialResidualNorm()
              / std::max(minorStartResidualNorm, epsilon))
         << " relaxation_rms_ratio=" << std::sqrt(
              postMinorResidualNorm
              / std::max(relaxationCleaner->lastInitialResidualNorm(), epsilon))
         << " relaxation_accepted="
         << relaxationCleaner->lastRelaxationAccepted()
         << LogIO::POST;
      itsPendingPostMinorResidualNorm = postMinorResidualNorm;
      itsHasPendingRelaxationTrace = true;
    }

    peakresidual = itsCleaner->getterPeakResidual();
    //cout << "SDAlg: peakres " << peakresidual << endl;
    modelflux = sum( itsMatModel );
  }

  void SDAlgorithmAAspClean::finalizeDeconvolver()
  {
    (itsImages->residual())->put( itsMatResidual );
    (itsImages->model())->put( itsMatModel );
  }

  void SDAlgorithmAAspClean::restore(std::shared_ptr<SIImageStore> imagestore)
  {
    SDAlgorithmBase::restore(imagestore);
    if (!itsComponentRelaxation || !itsRelaxSuperresolve
        || !imagestore->hasResidualImage())
      return;

    LogIO os(LogOrigin("SDAlgorithmAAspClean", "restore", WHERE));
    const std::shared_ptr<ImageInterface<Float> > nominalImage =
        imagestore->image();
    const GaussianBeam nominalBeam =
        nominalImage->imageInfo().restoringBeam();
    if (nominalBeam.isNull()) {
      os << LogIO::WARN << "Cannot write the superresolved image because the "
         << "nominal restored image has no restoring beam" << LogIO::POST;
      return;
    }

    GaussianBeam superresolvedBeam(
        Quantity(itsSuperresolutionBeamFactor
                     * nominalBeam.getMajor(Unit("arcsec")), "arcsec"),
        Quantity(itsSuperresolutionBeamFactor
                     * nominalBeam.getMinor(Unit("arcsec")), "arcsec"),
        nominalBeam.getPA());
    const Float modelBrightnessScale = Float(
        nominalBeam.getArea("arcsec2")
        / superresolvedBeam.getArea("arcsec2"));
    const String outputName =
        imagestore->getName() + String(".superresolved.image");
    const String cleanBeamName =
        imagestore->getName() + String(".superresolved.clean_beam");
    if (TableUtil::canDeleteTable(outputName, true))
      TableUtil::deleteTable(outputName);
    if (TableUtil::canDeleteTable(cleanBeamName, true))
      TableUtil::deleteTable(cleanBeamName);

    PagedImage<Float> superresolvedImage(
        imagestore->model()->shape(), imagestore->model()->coordinates(),
        outputName);
    superresolvedImage.setUnits(nominalImage->units());
    superresolvedImage.setMiscInfo(nominalImage->miscInfo());
    superresolvedImage.copyData(
        LatticeExpr<Float>(*(imagestore->model())));
    StokesImageUtil::Convolve(superresolvedImage, superresolvedBeam);
    superresolvedImage.copyData(LatticeExpr<Float>(
        modelBrightnessScale * superresolvedImage
        + *(imagestore->residual())));

    // Pixel values in both terms now use Jy per nominal clean beam.  Retain
    // that beam in the image metadata even though the model term was
    // convolved with the smaller superresolution beam.
    superresolvedImage.setImageInfo(nominalImage->imageInfo());
    superresolvedImage.flush();

    // Preserve the actual peak-normalized convolution kernel as a separate
    // CASA image so that the superresolution scale is explicit and available
    // to downstream tools without overloading the restored-image beam unit.
    PagedImage<Float> cleanBeamImage(
        imagestore->model()->shape(), imagestore->model()->coordinates(),
        cleanBeamName);
    cleanBeamImage.setUnits(Unit(""));
    cleanBeamImage.setMiscInfo(nominalImage->miscInfo());
    Vector<Float> cleanBeamParameters(3);
    cleanBeamParameters(0) =
        superresolvedBeam.getMajor().getValue("arcsec") * C::arcsec;
    cleanBeamParameters(1) =
        superresolvedBeam.getMinor().getValue("arcsec") * C::arcsec;
    cleanBeamParameters(2) =
        (superresolvedBeam.getPA().getValue("deg") + 90.0) * C::degree;
    StokesImageUtil::MakeGaussianPSF(
        cleanBeamImage, cleanBeamParameters, false);
    ImageInfo cleanBeamInfo = nominalImage->imageInfo();
    cleanBeamInfo.removeRestoringBeam();
    cleanBeamInfo.setRestoringBeam(superresolvedBeam);
    cleanBeamImage.setImageInfo(cleanBeamInfo);
    cleanBeamImage.flush();

    os << LogIO::NORMAL << "Wrote superresolved image " << outputName
       << " in Jy per nominal clean beam after convolving its model term "
       << "with the superresolution beam "
       << superresolvedBeam.getMajor(Unit("arcsec")) << " x "
       << superresolvedBeam.getMinor(Unit("arcsec")) << " arcsec at "
       << superresolvedBeam.getPA(Unit("deg")) << " deg (factor "
       << itsSuperresolutionBeamFactor << ", model brightness scale "
       << modelBrightnessScale << "); wrote the peak-normalized kernel to "
       << cleanBeamName << " and retained the nominal "
       << imagestore->getName() << ".image" << LogIO::POST;
  }

} //# NAMESPACE CASA - END
