//# SDAlgorithmAAspCleanCASA.cc: CASA-imager integration for the ASP deconvolver.
//# casacore<->STL boundary; delegates to the casacore-free SDAlgorithmAAspClean.

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/scimath/Mathematics/GaussianBeam.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Logging/LogIO.h>

#include <synthesis/ImagerObjects/SDAlgorithmAAspCleanCASA.h>
#include <synthesis/ImagerObjects/SDAlgorithmAAspClean.h>  // full def of the driver
#include <synthesis/TransformMachines/StokesImageUtil.h>

#include <algorithm>
#include <memory>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

namespace {
// casacore 2D Array<Float> (column-major [nx,ny]) <-> asp::Array2D<float>
// (row-major (ny,nx)); byte-identical, flat copy.
asp::Array2D<float> toA2D(const Array<Float>& a) {
  const IPosition sh = a.shape();
  const std::size_t nx = sh(0), ny = sh(1);
  asp::Array2D<float> out(ny, nx);
  Bool del = false;
  const Float* p = a.getStorage(del);
  std::copy(p, p + nx * ny, out.data());
  a.freeStorage(p, del);
  return out;
}
void fromA2D(const asp::Array2D<float>& m, Array<Float>& a) {
  Bool del = false;
  Float* p = a.getStorage(del);
  std::copy(m.data(), m.data() + m.size(), p);
  a.putStorage(p, del);
}
}  // namespace

SDAlgorithmAAspCleanCASA::SDAlgorithmAAspCleanCASA(Float fusedThreshold, bool isSingle,
                                                   Int largestScale, Int stoppointmode)
    : SDAlgorithmBase(),
      itsMatPsf(), itsMatResidual(), itsMatModel(), itsMatMask(),
      itsDriver(std::make_unique<SDAlgorithmAAspClean>(
          float(fusedThreshold), isSingle, int(largestScale), int(stoppointmode))) {
  itsAlgorithmName = String("asp");
}

//# dtor defined here, where SDAlgorithmAAspClean is a complete type.
SDAlgorithmAAspCleanCASA::~SDAlgorithmAAspCleanCASA() {}

float SDAlgorithmAAspCleanCASA::getPsfGaussianWidth(ImageInterface<Float>& psf) {
  LogIO os(LogOrigin("SDAlgorithmAAspCleanCASA", "getPsfGaussianWidth", WHERE));
  GaussianBeam beam;
  try {
    StokesImageUtil::FitGaussianPSF(psf, beam);
  } catch (AipsError& x) {
    os << "Error in fitting a Gaussian to the PSF : " << x.getMesg() << LogIO::POST;
    throw(AipsError("Error in fitting a Gaussian to the PSF" + x.getMesg()));
  }
  CoordinateSystem cs = psf.coordinates();
  Vector<String> unitas = cs.worldAxisUnits();
  unitas(0) = "arcsec";
  unitas(1) = "arcsec";
  cs.setWorldAxisUnits(unitas);
  const auto xpixels = beam.getMajor("arcsec") / abs(cs.increment()(0));
  const auto ypixels = beam.getMinor("arcsec") / abs(cs.increment()(1));
  const float width = float(ceil((xpixels + ypixels) / 2));
  os << "PSF width: " << width << " pixels." << LogIO::POST;
  return width;
}

void SDAlgorithmAAspCleanCASA::initializeDeconvolver() {
  LogIO os(LogOrigin("SDAlgorithmAAspCleanCASA", "initializeDeconvolver", WHERE));
  AlwaysAssert((bool)itsImages, AipsError);

  itsImages->residual()->get(itsMatResidual, true);
  itsImages->model()->get(itsMatModel, true);
  itsImages->psf()->get(itsMatPsf, true);
  itsImages->mask()->get(itsMatMask, true);

  const float width = getPsfGaussianWidth(*(itsImages->psf()));
  itsDriver->initializeDeconvolver(toA2D(itsMatResidual), toA2D(itsMatPsf),
                                   toA2D(itsMatMask), width);
}

void SDAlgorithmAAspCleanCASA::takeOneStep(Float loopgain, Int cycleNiter,
                                           Float cycleThreshold, Float& peakresidual,
                                           Float& modelflux, Int& iterdone) {
  LogIO os(LogOrigin("SDAlgorithmAAspCleanCASA", "takeOneStep", WHERE));

  asp::Array2D<float> model = toA2D(itsMatModel);
  float peak = 0.0f, flux = 0.0f;
  int iters = 0;
  const int retval = itsDriver->takeOneStep(float(loopgain), int(cycleNiter),
                                            float(cycleThreshold), model, peak, flux, iters);
  fromA2D(model, itsMatModel);
  fromA2D(itsDriver->getResidual(), itsMatResidual);

  peakresidual = peak;
  modelflux = flux;
  iterdone = iters;

  if (retval == -1)
    os << LogIO::WARN << "AspClean minor cycle stopped on cleaning consecutive smallest scale" << LogIO::POST;
  if (retval == -2)
    os << LogIO::WARN << "AspClean minor cycle stopped at large scale negative or diverging" << LogIO::POST;
  if (retval == -3)
    os << LogIO::WARN << "AspClean minor cycle stopped because it is diverging" << LogIO::POST;
}

void SDAlgorithmAAspCleanCASA::finalizeDeconvolver() {
  (itsImages->residual())->put(itsMatResidual);
  (itsImages->model())->put(itsMatModel);
}

} //# NAMESPACE CASA - END
