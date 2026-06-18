//# SDAlgorithmAAspClean.cc: Implementation of SDAlgorithmAAspClean classes

#include <synthesis/ImagerObjects/SDAlgorithmAAspClean.h>
#include <synthesis/ImagerObjects/SIMinorCycleController.h>
#include <synthesis/ImagerObjects/SIImageStoreAdapter.h>
#include <synthesis/ImagerObjects/DeconvLogger.h>
#include <synthesis/MeasurementEquations/Mat2DConvert.h>

#include <numeric>
#include <stdexcept>

namespace casa { //# NAMESPACE CASA - BEGIN

  static float sumPlane(const ImagePlane& plane)
  {
    return std::accumulate(plane.data.begin(), plane.data.end(), 0.0f);
  }

  SDAlgorithmAAspClean::SDAlgorithmAAspClean(float fusedThreshold, bool isSingle,
                                               int largestScale, int stoppointmode):
    SDAlgorithmBase(),
    itsMatPsf(), itsMatResidual(), itsMatModel(),
    itsCleaner(),
    itsStopPointMode(stoppointmode),
    itsMCsetup(true),
    itsFusedThreshold(fusedThreshold),
    itsPrevPsfWidth(0.0f),
    itsIsSingle(isSingle),
    itsUserLargestScale(largestScale)
  {
    itsAlgorithmName = "asp";
  }

  SDAlgorithmAAspClean::~SDAlgorithmAAspClean()
  {
  }

  void SDAlgorithmAAspClean::initializeDeconvolver()
  {
    if (!itsImages)
      throw std::runtime_error("SDAlgorithmAAspClean::initializeDeconvolver: itsImages is null");

    SIImageStoreAdapter imageIO(itsImages);
    itsMatResidual = imageIO.readResidual();
    itsMatModel    = imageIO.readModel();
    itsMatPsf      = imageIO.readPsf();
    itsMatMask     = imageIO.readMask();

    if (itsMCsetup)
    {
      itsCleaner.setPsf(toFMat(itsMatPsf));

      const float width = itsCleaner.getPsfGaussianWidth(
          toFMat(itsMatPsf), imageIO.pixelScaleArcsec());
      itsCleaner.setUserLargestScale(itsUserLargestScale);

      if (itsPrevPsfWidth != width)
      {
        itsPrevPsfWidth = width;
        itsCleaner.setInitScaleXfrs(width);
      }

      itsCleaner.stopPointMode(itsStopPointMode);
      itsCleaner.ignoreCenterBox(true);
      if (itsIsSingle)
        itsMCsetup = false;

      itsCleaner.setFusedThreshold(itsFusedThreshold);
    }

    itsCleaner.setInitScaleMasks(toFMat(itsMatMask));
    itsCleaner.setaspcontrol(0, 0, 0.0f, 0.0f);

    itsCleaner.setDirty(toFMat(itsMatResidual));

    itsScaleSizes = itsCleaner.getActiveSetAspen();
    itsScaleSizes.push_back(0.0f);
    itsCleaner.defineAspScales(itsScaleSizes);
  }

  void SDAlgorithmAAspClean::takeOneStep( float loopgain,
                                          int cycleNiter,
                                          float cycleThreshold,
                                          float &peakresidual,
                                          float &modelflux,
                                          int &iterdone)
  {
    itsCleaner.setaspcontrol(cycleNiter, loopgain,
                             static_cast<float>(cycleThreshold), 0.0f);

    FMat tempModel = toFMat(itsMatModel);

    itsCleaner.startingIteration(0);
    int retval = itsCleaner.aspclean(tempModel);
    iterdone = itsCleaner.numberIterations();

    itsMatModel = toImagePlane(tempModel);

    static const std::string kOrigin = "SDAlgorithmAAspClean::takeOneStep";
    if (retval == -1) deconv_log::warn(kOrigin, "AspClean minor cycle stopped on cleaning consecutive smallest scale");
    if (retval == -2) deconv_log::warn(kOrigin, "AspClean minor cycle stopped at large scale negative or diverging");
    if (retval == -3) deconv_log::warn(kOrigin, "AspClean minor cycle stopped because it is diverging");

    itsMatResidual = toImagePlane(itsCleaner.getterResidual());

    peakresidual = itsCleaner.getterPeakResidual();
    modelflux = sumPlane(itsMatModel);
  }

  void SDAlgorithmAAspClean::finalizeDeconvolver()
  {
    SIImageStoreAdapter imageIO(itsImages);
    imageIO.writeResidual(itsMatResidual);
    imageIO.writeModel(itsMatModel);
  }

} //# NAMESPACE CASA - END
