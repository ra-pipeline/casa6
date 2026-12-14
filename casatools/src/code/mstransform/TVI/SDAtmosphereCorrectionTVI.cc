//# SDAtmosphereCorrectionTVI.h: This file contains the implementation of the SDAtmosphereCorrectionTVI class.
//#
//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)
//#  Copyright (C) Associated Universities, Inc. Washington DC, USA 2011, All rights reserved.
//#  Copyright (C) European Southern Observatory, 2011, All rights reserved.
//#
//#  This library is free software; you can redistribute it and/or
//#  modify it under the terms of the GNU Lesser General Public
//#  License as published by the Free software Foundation; either
//#  version 2.1 of the License, or (at your option) any later version.
//#
//#  This library is distributed in the hope that it will be useful,
//#  but WITHOUT ANY WARRANTY, without even the implied warranty of
//#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
//#  Lesser General Public License for more details.
//#
//#  You should have received a copy of the GNU Lesser General Public
//#  License along with this library; if not, write to the Free Software
//#  Foundation, Inc., 59 Temple Place, Suite 330, Boston,
//#  MA 02111-1307  USA
//# $Id: $
#include <string>
#include <mstransform/TVI/SDAtmosphereCorrectionTVI.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <limits>
#include <vector>

#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Arrays/ArrayIter.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/casa/Utilities/Sort.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/casa/Utilities/BinarySearch.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/scimath/Functionals/Interpolate1D.h>
#include <casacore/scimath/Functionals/ScalarSampledFunctional.h>
#include <casacore/ms/MeasurementSets/MSDataDescColumns.h>
#include <casacore/ms/MeasurementSets/MSSpWindowColumns.h>
#include <casacore/ms/MeasurementSets/MSPolColumns.h>
#include <casacore/ms/MSOper/MSMetaData.h>
#include <casacore/tables/TaQL/ExprNode.h>

#include <msvis/MSVis/VisBufferComponents2.h>
#include <msvis/MSVis/VisibilityIteratorImpl2.h>

#include <mstransform/TVI/UtilsTVI.h>

using namespace casacore;

namespace {

// for TDM spw: resolve 1 channel into 5 subchannels for ATM model
constexpr unsigned int kNumResolveTDM = 5u;

constexpr float kNoCache = -1.0f;
constexpr int kInvalidIndex = -1;
constexpr double kValueUnset = std::numeric_limits<double>::quiet_NaN();
inline bool isValueUnset(double const v) {return std::isnan(v);}

class ScopeGuard {
  public:
    explicit ScopeGuard(std::function<void()> f) : func_(f) {}
    ScopeGuard(ScopeGuard const &s) = delete;
    void operator=(ScopeGuard const &s) = delete;
    ~ScopeGuard() {
      func_();
    }
  private:
    std::function<void()> func_;
};

inline std::string timeToString(double timeInSec) {
  return MVTime(Quantity(timeInSec, "s")).string(MVTime::FITS);
}

inline void sortTime(Vector<double> &timeData, Vector<unsigned int> &indexVector) {
  bool b = false;
  double const *p = timeData.getStorage(b);
  ScopeGuard guard([&]() {
    timeData.freeStorage(p, b);
  });
  Sort sort(p, timeData.nelements());
  sort.sort(indexVector, timeData.nelements());
}

inline unsigned int makeUnique(Vector<double> const &data, Vector<unsigned int> const &sortIndex, Vector<unsigned int> &uniqueIndex) {
  uniqueIndex.resize(data.nelements());
  assert(data.nelements() == sortIndex.nelements());
  unsigned int n = 0;
  uniqueIndex[n++] = sortIndex[0];
  double prev = data[sortIndex[0]];
  for (unsigned int i = 0; i < data.nelements(); ++i) {
    unsigned int j = sortIndex[i];
    double current = data[j];
    if (current != prev) {
      uniqueIndex[n++] = j;
    }
    prev = current;
  }
  uniqueIndex.resize(n, true);
  return n;
}

inline Vector<double> getMedianDataPerTime(unsigned int const n, Vector<unsigned int> const &uniqueVector,
  Vector<unsigned int> const &indexVector, Vector<double> const &data) {
  Vector<double> out(n);
  bool const sorted = false;
  bool const takeEvenMean = true;
  bool const inPlace = true;
  assert(n > 0);
  for (unsigned int i = 0; i < n; ++i) {
    unsigned int const iStart = uniqueVector[i];
    unsigned int const iEnd = (i < n - 1) ? uniqueVector[i + 1] : indexVector.nelements();
    unsigned int const nElem = iEnd - iStart;
    Vector<double> tmp(nElem);
    for (unsigned int j = 0; j < nElem; ++j) {
      tmp[j] = data[indexVector[j + iStart]];
    }
    out[i] = median(tmp, sorted, takeEvenMean, inPlace);
  }
  return out;
}

inline std::pair<int, int> findNearestIndex(Vector<double> const &data, double const target) {
  bool found = false;
  // data is sorted in ascending order
  Vector<double> diff(data.nelements());
  for (unsigned int i = 0; i < diff.nelements(); ++i) {
    diff[i] = data[i] - data[0];
  }
  int index = binarySearch(found, data, target, data.nelements());
  int prev = kInvalidIndex;
  int next = kInvalidIndex;
  if (found) {
    prev = index;
    next = index;
  } else if (index >= 0) {
    prev = index - 1;
    next = index;
  } else {
    throw AipsError("error in findNearest");
  }
  return std::make_pair(prev, next);
}

// implementation of np.convolve(mode='same')
// CAS-14343/PIPEREQ-279 implementation has been tweaked to mitigate the boundary effect
inline Vector<double> convolve1DTriangle(Vector<double> const &in) {
  constexpr unsigned int kNumKernel = 3u;
  // normalized symmetric kernel
  // we don't need to invert it for convolution operation
  constexpr double kKernelTriangle[] = {0.25, 0.5, 0.25};
  unsigned int const n = in.nelements();
  assert(n >= kNumKernel);
  Vector<double> out(n, 0.0);
  // CAS-14343/PIPEREQ-279
  // Output array, out, is normalized with the sum of kernel to mitigate
  // boundary effect. Since kernel is normalized, where sum(kKernelTriangle) is 1,
  // explicit normalization is necessary only for edge channels.
  out[0] = (kKernelTriangle[0] * in[1] + kKernelTriangle[1] * in[0])
    / (kKernelTriangle[0] + kKernelTriangle[1]);
  for (unsigned int i = 1; i < n - 1; ++i) {
    out[i] = kKernelTriangle[0] * (in[i - 1] + in[i + 1]) + kKernelTriangle[1] * in[i];
  }
  out[n - 1] = (kKernelTriangle[0] * in[n - 2] + kKernelTriangle[1] * in[n - 1])
    / (kKernelTriangle[0] + kKernelTriangle[1]);
  return out;
}

inline Vector<double> convolve1DHanning(Vector<double> const &in) {
  // normalized spectral response for Hanning window, FWHM=10
  constexpr unsigned int kNumKernel = 29u;
  constexpr unsigned int kIndexKernelCenter = kNumKernel / 2u;
  // normalized symmetric kernel
  // we don't need to invert it for convolution operation
  constexpr double kKernelHanning[] = {
    -0.00098041, -0.00202866, -0.00265951, -0.00222265,
    0.00000000, 0.00465696, 0.01217214, 0.02260546, 0.03556241,
    0.05017949, 0.06519771, 0.07911911, 0.09042184, 0.09779662,
    0.10035898, 0.09779662, 0.09042184, 0.07911911, 0.06519771,
    0.05017949, 0.03556241, 0.02260546, 0.01217214, 0.00465696,
    0.00000000, -0.00222265, -0.00265951, -0.00202866, -0.00098041
  };
  unsigned int const n = in.nelements();
  assert(n >= kNumKernel);
  std::unique_ptr<double[]> out(new double[n]);
  bool b;
  double const *in_p = in.getStorage(b);
  // CAS-14343/PIPEREQ-279
  // Output array, out, is normalized with the sum of kernel to mitigate
  // boundary effect. Since kernel is normalized, where sum(kKernelHanning) is 1,
  // explicit normalization is necessary only for edge channels.
  for (unsigned int i = 0u; i < kIndexKernelCenter; ++i) {
    out[i] = 0.0;
    double normalizer = 0.0;
    for (unsigned int j = 0u; j < kIndexKernelCenter + i + 1; ++j) {
      unsigned int k = kIndexKernelCenter - i + j;
      out[i] += in_p[j] * kKernelHanning[k];
      normalizer += kKernelHanning[k];
    }
    out[i] /= normalizer;
  }
  for (unsigned int i = kIndexKernelCenter; i < n - kIndexKernelCenter; ++i) {
    out[i] = 0.0;
    for (unsigned int k = 0u; k < kNumKernel; ++k) {
      unsigned int j = i - kIndexKernelCenter + k;
      out[i] += in_p[j] * kKernelHanning[k];
    }
  }
  for (unsigned int i = n - kIndexKernelCenter; i < n; ++i) {
    out[i] = 0.0;
    double normalizer = 0.0;
    for (unsigned int j = i - kIndexKernelCenter; j < n; ++j) {
      unsigned int k = j - (i - kIndexKernelCenter);
      out[i] += in_p[j] * kKernelHanning[k];
      normalizer += kKernelHanning[k];
    }
    out[i] /= normalizer;
  }
  in.freeStorage(in_p, b);
  return Vector<double>(IPosition(1, n), out.release(), TAKE_OVER);
}

inline Vector<double> getTrjSkySpec(atm::SkyStatus *skyStatus, unsigned int const nchan) {
  // TODO: OMP parallelization
  Vector<double> trj(nchan);
  for (unsigned int i = 0; i < nchan; ++i) {
    trj[i] = skyStatus->getTrjSky(i).get(atm::Temperature::UnitKelvin);
  }
  return trj;
}

inline Vector<double> getTauSpec(atm::SkyStatus *skyStatus, unsigned int const nchan, double const airMass) {
  // TODO: OMP parallelization
  Vector<double> tau(nchan);
  for(unsigned int i = 0; i < nchan; ++i) {
    tau[i] = (skyStatus->getDryOpacity(i).get(atm::Opacity::UnitNeper) +
              skyStatus->getWetOpacity(i).get(atm::Opacity::UnitNeper))
             * airMass;
  }
  return tau;
}

inline Vector<double> getCorrectionFactor(
  Vector<double> const &tSkyOn, Vector<double> const &tSkyOff, Vector<double> const &tauOff) {
  Vector<double> factor(tSkyOn.nelements());
  // TODO: OMP/SIMD parallelization
  for (size_t i = 0; i < tSkyOn.nelements(); ++i) {
    factor[i] = (tSkyOn[i] - tSkyOff[i]) * std::exp(tauOff[i]);
  }
  return factor;
}

// TODO: add target_clones attribute?
template<class T>
inline void transformData(
  std::vector<Vector<double> > const &correctionFactorList,
  std::vector<int> const &indexForCorrection,
  Cube<T> &inout,
  int const numThreads
) {
  IPosition const shape = inout.shape();
  assert(shape[2] == static_cast<int>(indexForCorrection.size()));
  bool b1;
  T *p = inout.getStorage(b1);
  // TODO: optimize condition for multi-threading
  #pragma omp parallel for num_threads(numThreads) if(numThreads > 1 && shape[2] > 10 && shape[1] > 500)
  for (ssize_t ir = 0; ir < shape[2]; ++ir) {
    int const index = indexForCorrection[ir];
    if (index >= 0) {
      Vector<double> const &correctionFactor = correctionFactorList[index];
      bool b2;
      double const *cp = correctionFactor.getStorage(b2);
      ssize_t const offset = shape[0] * shape[1] * ir;
      for (ssize_t ic = 0; ic < shape[1]; ++ic) {
        ssize_t idx = offset + shape[0] * ic;
        for (ssize_t ip = 0; ip < shape[0]; ++ip) {
          p[idx + ip] = p[idx + ip] - cp[ic];
        }
      }
      correctionFactor.freeStorage(cp, b2);
    }
  }
  inout.putStorage(p, b1);
}

bool isCloseDouble(double const a, double const b) {
  constexpr double kToleranceDouble = std::numeric_limits<double>::epsilon();
  double const relativeDiff = (abs(a) < kToleranceDouble) ? abs(b - a) : abs((b - a) / a);
  return relativeDiff < kToleranceDouble;
}

inline Vector<int> getScienceSpw(MeasurementSet const &ms) {
  MSMetaData msmd(&ms, kNoCache);
  std::set<unsigned int> fdmSpws = msmd.getFDMSpw();
  std::set<unsigned int> tdmSpws = msmd.getTDMSpw();
  std::set<unsigned int> onSourceSpws = msmd.getSpwsForIntent("OBSERVE_TARGET#ON_SOURCE");
  std::set<unsigned int> fdmTdmSpws;
  std::set_union(fdmSpws.begin(), fdmSpws.end(),
                 tdmSpws.begin(), tdmSpws.end(),
                 std::inserter(fdmTdmSpws, fdmTdmSpws.end()));
  std::vector<int> ss;
  std::set_intersection(onSourceSpws.begin(), onSourceSpws.end(),
                        fdmTdmSpws.begin(), fdmTdmSpws.end(),
                        std::back_inserter(ss));
  return Vector<int>(ss);
}

} // anonymous namespace

namespace casa { //# NAMESPACE CASA - BEGIN

namespace vi { //# NAMESPACE VI - BEGIN
//////////
// SDAtmosphereCorrectionTVI
/////////
SDAtmosphereCorrectionTVI::SDAtmosphereCorrectionTVI(ViImplementation2 *inputVII,
  Record const &configuration) :
    TransformingVi2(inputVII),
    processSpwList_(),
    gainFactorList_(),
    userPressureValue_(kValueUnset),
    userTemperatureValue_(kValueUnset),
    userRelHumidityValue_(kValueUnset),
    userPwvValue_(kValueUnset),
    configuration_(configuration),
    offSourceTime_(),
    elevationInterpolator_(),
    pwvData_(),
    atmTime_(),
    atmTemperatureData_(),
    atmPressureData_(),
    atmRelHumidityData_(),
    isTdmSpw_(),
    doSmooth_(),
    nchanPerSpw_(),
    currentSpwId_(kInvalidIndex),
    transformSubchunk_(false),
    atmType_(2),
    atmSkyStatusPerSpw_(),
    correctionFactorList_(),
    indexForCorrection_(),
    numThreads_(1)
{

  // Initialize attached VisBuffer
  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
  setVisBuffer(createAttachedVisBuffer(VbRekeyable));

  // set numThreads_
#ifdef _OPENMP
  // TODO: optimize number of threads
  // setup number of threads for OpenMP
  if (configuration.isDefined("nthreads")) {
    numThreads_ = configuration.asInt("nthreads");
  }

  if (numThreads_ <= 0) {
    constexpr int kNumThreads = 8;
    int const numProcessors = omp_get_num_procs();
    numThreads_ = min(kNumThreads, numProcessors);
  }
  os << "Setting numThreads_ to " << numThreads_ << LogIO::POST;
#endif
}

void SDAtmosphereCorrectionTVI::origin() {
  TransformingVi2::origin();

  // Synchronize own VisBuffer
  configureNewSubchunk();

  // compute all correction factors for subchunk at once
  updateCorrectionFactorInAdvance();
}

void SDAtmosphereCorrectionTVI::next() {
  TransformingVi2::next();

  // Synchronize own VisBuffer
  configureNewSubchunk();

  // compute all correction factors for subchunk at once
  updateCorrectionFactorInAdvance();
}

void SDAtmosphereCorrectionTVI::initializeChunk() {
  // setup some cache values
  currentSpwId_ = dataDescriptionSubtablecols().spectralWindowId().get(dataDescriptionId());

  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
  auto const subchunkId = getSubchunkId();
  os << "Process chunk " << subchunkId.first << "-" << subchunkId.second
     << " SPW " << currentSpwId_ << LogIO::POST;
}

void SDAtmosphereCorrectionTVI::originChunks(bool forceRewind) {
  TransformingVi2::originChunks(forceRewind);

  // initialization
  initializeAtmosphereCorrection(configuration_);

  initializeChunk();

  // initialize Atmosphere Transmission Model
  initializeAtmosphereModel(configuration_);
}

void SDAtmosphereCorrectionTVI::nextChunk() {
  TransformingVi2::nextChunk();

  initializeChunk();
}

void SDAtmosphereCorrectionTVI::visibilityCorrected(Cube<Complex> & vis) const {
  if (getVii()->existsColumn(VisBufferComponent2::VisibilityCorrected)) {
    getVii()->visibilityCorrected(vis);
    if (transformSubchunk_) {
      transformData(correctionFactorList_, indexForCorrection_, vis, numThreads_);
    }
  } else {
    vis.resize();
  }
}

void SDAtmosphereCorrectionTVI::visibilityModel(Cube<Complex> & vis) const {
  if (getVii()->existsColumn(VisBufferComponent2::VisibilityModel)) {
    getVii()->visibilityModel(vis);
    if (transformSubchunk_) {
      transformData(correctionFactorList_, indexForCorrection_, vis, numThreads_);
    }
  } else {
    vis.resize();
  }
}

void SDAtmosphereCorrectionTVI::visibilityObserved(Cube<Complex> & vis) const {
  if (getVii()->existsColumn(VisBufferComponent2::VisibilityObserved)) {
    getVii()->visibilityObserved(vis);
    if (transformSubchunk_) {
      transformData(correctionFactorList_, indexForCorrection_, vis, numThreads_);
    }
  } else {
    vis.resize();
  }
}

void SDAtmosphereCorrectionTVI::floatData(casacore::Cube<float> & fcube) const {
  if (getVii()->existsColumn(VisBufferComponent2::FloatData)) {
    getVii()->floatData(fcube);
    if (transformSubchunk_) {
      transformData(correctionFactorList_, indexForCorrection_, fcube, numThreads_);
    }
  } else {
    fcube.resize();
  }
}

void SDAtmosphereCorrectionTVI::initializeAtmosphereCorrection(Record const &configuration)
{
  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));

  // processing spws
  if (!configuration.isDefined("processspw")) {
    os << "ERROR in configuration: processing spw list (processspw) must be given."
       << LogIO::EXCEPTION;
  }
  processSpwList_ = configuration.asArrayInt("processspw");
  GenSort<int>::sort(processSpwList_, Sort::Ascending, Sort::NoDuplicates);
  os << "processspw (input) = " << processSpwList_ << LogIO::POST;

  // gain factor
  if (!configuration.isDefined("gainfactor")) {
    os << "ERROR in configuration: gain factor list (gainfactor) must be given."
       << LogIO::EXCEPTION;
  }
  gainFactorList_ = configuration.asArrayDouble("gainfactor");
  os << "gainfactor = " << gainFactorList_ << LogIO::POST;

  // refefence antenna ID
  if (!configuration.isDefined("refant")) {
    os << "ERROR in configuration: reference antenna (refant) must be given."
       << LogIO::EXCEPTION;
  }
  int const referenceAntenna = configuration.asInt("refant");
  os << "reference antenna ID = " << referenceAntenna << LogIO::POST;

  // raw MS name must be given
  if (!configuration.isDefined("inputms")) {
    os << "ERROR in configuration: raw MS name (inputms) must be given."
       << LogIO::EXCEPTION;

  }
  std::string const rawMs = configuration.asString("inputms");
  os << "input MS = \"" << rawMs << "\"" << LogIO::POST;

  Vector<SpwId> scienceSpws = getScienceSpw(MeasurementSet(rawMs));

  // udpate processSpwList_: exclude non-science spws
  std::vector<SpwId> updated;
  std::copy_if(processSpwList_.begin(), processSpwList_.end(),
    std::back_inserter(updated),
    [&](SpwId x) -> bool {return anyEQ(scienceSpws, x);}
  );
  processSpwList_.assign(Vector<SpwId>(updated));

  auto const nameColumn = spectralWindowSubtablecols().name();
  auto const nchanColumn = spectralWindowSubtablecols().numChan();

  // number of channels per baseband
  std::map<int, unsigned int> nchanPerBB;
  std::map<SpwId, int> spwBBMap;
  for (auto i = scienceSpws.begin(); i != scienceSpws.end(); ++i) {
    SpwId const spw = *i;
    std::string const name = nameColumn(spw);
    int nchan = nchanColumn(spw);
    auto const pos = name.find("#BB_");
    auto const pos2 = name.find("#", pos + 1);
    if (pos != std::string::npos && pos + 4 < name.size()) {
      int bb = casacore::StringToInt(name.substr(pos + 4, pos2 - pos - 4));
      // cout << "SPW " << spw << ": name \"" << name
      //      << "\" substr " << name.substr(pos + 4, pos2 - pos - 4)
      //      << " pos " << pos + 4 << " pos2 " << pos2
      //      << " bb " << bb << endl;
      spwBBMap[spw] = bb;
      auto j = nchanPerBB.find(bb);
      if (j == nchanPerBB.end()) {
        nchanPerBB[bb] = nchan;
      } else {
        nchanPerBB[bb] += nchan;
      }
    }
  }

  for (auto i = processSpwList_.begin(); i != processSpwList_.end(); ++i) {
    SpwId const spw = *i;

    // number of channels for processing spw
    nchanPerSpw_[spw] = nchanColumn(spw);

    // number of total channels for baseband associated with processing spw
    auto j = spwBBMap.find(spw);
    auto const baseband = (j == spwBBMap.end()) ? 999u : j->second;
    auto const nchanBB = (j == spwBBMap.end()) ? 0u : nchanPerBB[baseband];

    // check if spw is TDM
    isTdmSpw_[spw] = (nchanBB == 128u || nchanBB == 256u);

    // smoothing control
    int const polId = dataDescriptionSubtablecols().polarizationId().get(dataDescriptionId());
    int const numPol = polarizationSubtablecols().numCorr().get(polId);
    unsigned int numChanPol = nchanBB * numPol;
    doSmooth_[spw] = (numChanPol == 256u || numChanPol == 8192u);
    if (isTdmSpw_[spw]) {
      os << "Spw " << spw << " seems to be TDM-like. "
         << "More accurate Hanning smoothing is applied.  istdm=True" << LogIO::POST;
    }
    os << "Spw " << spw << " in BB_" << baseband << " "
       << "(total Nchan within BB is " << numChanPol << ", "
       << " sp avg likely " << ((doSmooth_[spw]) ? "not " : " ") << "applied). "
       << "dosmooth=" << ((doSmooth_[spw]) ? "True" : "False") << LogIO::POST;
  }

  // notification on non-processing spw
  MSMetaData msmd(&ms(), kNoCache);
  std::set<unsigned int> allSpwIds = msmd.getSpwIDs();
  std::set<unsigned int> nonProcessingSpws;
  std::set<unsigned int> sortedProcessSpwList(processSpwList_.begin(), processSpwList_.end());
  std::set_difference(allSpwIds.begin(), allSpwIds.end(),
                      sortedProcessSpwList.begin(), sortedProcessSpwList.end(),
                      std::inserter(nonProcessingSpws, nonProcessingSpws.begin()));
  if (nonProcessingSpws.size() > 0) {
    os << LogIO::WARN << "SPW"
       << ((nonProcessingSpws.size() == 1u) ? " " : "s ");
    for (auto i = nonProcessingSpws.begin(); i != nonProcessingSpws.end(); ++i) {
      os << *i << " ";
    }
    os << ((nonProcessingSpws.size() == 1u) ? "is" : "are")
       << " output but not corrected" << LogIO::POST;
  }

  // read MAIN table (OFF_SOURCE time)
  readMain(rawMs);

  // read POINTING table
  readPointing(rawMs, referenceAntenna);

  // read ASDM_CALWVR and ASDM_CALATMOSPHERE tables
  readAsdmAsIsTables(rawMs);

}

void SDAtmosphereCorrectionTVI::initializeAtmosphereModel(Record const &configuration) {
  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));

  // AtmProfile

  // for tentative default ATM data
  Vector<double> timeData;
  time(timeData);
  int currentAtmTimeIndex = 0;
  os << "atmTime_ size " << atmTime_.size() << LogIO::POST;
  for (unsigned int i = 0; i < atmTime_.size(); ++i) {
    os.output() << std::setprecision(16);
    os << " atmTime_[" << i << "] = " << atmTime_[i] << " (current Time " << timeData[0] << ")" << LogIO::POST;
  }

  std::pair<int, int> pair = findNearestIndex(atmTime_, timeData[0]);
  currentAtmTimeIndex = (0 <= pair.first) ? pair.first : pair.second;
  if (currentAtmTimeIndex < 0 || atmTime_.size() <= static_cast<unsigned int>(currentAtmTimeIndex)) {
    os << "Failed to obtain valid time index for atmosphere measurement."
       << LogIO::EXCEPTION;
  }

  // altitude
  if (!configuration.isDefined("siteAltitude")) {
    os << "ERROR in configuration: site altitude (in metre) must be given."
       << LogIO::EXCEPTION;
  }
  atm::Length altitude(configuration.asDouble("siteAltitude"), atm::Length::UnitMeter);
  os << "site altitude = " << altitude.get() << LogIO::POST;

  // pressure (mbar)
  double defaultPressureValue = kValueUnset;
  if (configuration.isDefined("pressure")) {
    userPressureValue_ = configuration.asDouble("pressure");
    defaultPressureValue = userPressureValue_;
    os << "user pressure = " << userPressureValue_ << LogIO::POST;
  } else {
    userPressureValue_ = kValueUnset;
    if (atmPressureData_.nelements() > 0) {
      defaultPressureValue = atmPressureData_[currentAtmTimeIndex];
    }
    os << "default pressure value = " << defaultPressureValue << LogIO::POST;
  }

  if (isValueUnset(defaultPressureValue)) {
    os << "ERROR in configuration: No useful pressure value exists."
       << LogIO::EXCEPTION;
  }

  atm::Pressure defaultPressure(defaultPressureValue, atm::Pressure::UnitMilliBar);

  // temperature (K)
  double defaultTemperatureValue = kValueUnset;
  if (configuration.isDefined("temperature")) {
    userTemperatureValue_ = configuration.asDouble("temperature");
    defaultTemperatureValue = userTemperatureValue_;
    os << "user temperature = " << userTemperatureValue_ << LogIO::POST;
  } else {
    userTemperatureValue_ = kValueUnset;
    if (atmTemperatureData_.nelements() > 0) {
      defaultTemperatureValue = atmTemperatureData_[currentAtmTimeIndex];
    }
    os << "default temperature value = " << defaultTemperatureValue << LogIO::POST;
  }

  if (isValueUnset(defaultTemperatureValue)) {
    os << "ERROR in configuration: No useful temperature value exists."
       << LogIO::EXCEPTION;
  }

  atm::Temperature defaultTemperature(defaultTemperatureValue, atm::Temperature::UnitKelvin);

  // lapse rate (K/km)
  double tropoLapseRate = (configuration.isDefined("lapseRate")) ?
    configuration.asDouble("lapseRate") : -5.6;
  os << "temperature lapse rate = " << tropoLapseRate << LogIO::POST;

  // relative humidity
  double defaultRelHumidityValue = kValueUnset;
  if (configuration.isDefined("humidity")) {
    userRelHumidityValue_ = configuration.asDouble("humidity");
    defaultRelHumidityValue = userRelHumidityValue_;
    os << "user humidity = " << userRelHumidityValue_ << LogIO::POST;
  } else {
    userRelHumidityValue_ = kValueUnset;
    if (atmRelHumidityData_.nelements() > 0) {
      defaultRelHumidityValue = atmRelHumidityData_[currentAtmTimeIndex];
    }
    os << "default humidity value = " << defaultRelHumidityValue << LogIO::POST;
  }

  if (isValueUnset(defaultRelHumidityValue)) {
    os << "ERROR in configuration: No useful humidity value exists."
       << LogIO::EXCEPTION;
  }

  atm::Humidity defaultRelHumidity(defaultRelHumidityValue, atm::Humidity::UnitPercent);

  // PWV (mm)
  double defaultPwvValue = kValueUnset;
  if (configuration.isDefined("pwv")) {
    userPwvValue_ = configuration.asDouble("pwv");
    defaultPwvValue = userPwvValue_;
    os << "user pwv = " << userPwvValue_ << LogIO::POST;
  } else {
    userPwvValue_ = kValueUnset;
    if (pwvData_.nelements() > 0) {
      defaultPwvValue = pwvData_[currentAtmTimeIndex];
    }
    os << "default pwv value = " << defaultPwvValue << LogIO::POST;
  }

  if (isValueUnset(defaultPwvValue)) {
    os << "ERROR in configuration: No useful pwv value exists."
       << LogIO::EXCEPTION;
  }

  // scale height (km)
  double scaleHeightValue = (configuration.isDefined("scaleHeight")) ?
    configuration.asDouble("scaleHeight") : 2.0;
  atm::Length wvScaleHeight(scaleHeightValue, atm::Length::UnitKiloMeter);
  os << "scale height = " << wvScaleHeight.get() << LogIO::POST;

  // pressure step (mbar)
  double pressureStepValue = (configuration.isDefined("pressureStep")) ?
    configuration.asDouble("pressureStep") : 10.0;
  atm::Pressure pressureStep(pressureStepValue, atm::Pressure::UnitMilliBar);
  os << "pressure step = " << pressureStep.get(atm::Pressure::UnitMilliBar) << LogIO::POST;

  // pressure step factor
  double pressureStepFactor = (configuration.isDefined("pressureStepFactor")) ?
    configuration.asDouble("pressureStepFactor") : 1.2;
  os << "pressure step factor = " << pressureStepFactor << LogIO::POST;

  // maximum altitude (km)
  double maxAltitude = (configuration.isDefined("maxAltitude")) ?
    configuration.asDouble("maxAltitude") : 120.0;
  atm::Length topAtmProfile(maxAltitude, atm::Length::UnitKiloMeter);
  os << "max ATM altitude = " << topAtmProfile.get() << LogIO::POST;

  // ATM type
  atmType_ = (configuration.isDefined("atmType")) ?
    configuration.asuInt("atmType") : 2;
  os << "ATM type = " << atmType_ << LogIO::POST;

  // layerBoundaries and layerTemperatures
  std::vector<atm::Length> layerBoundaries;
  std::vector<atm::Temperature> layerTemperatures;
  if (configuration.isDefined("layerBoundaries") &&
      configuration.isDefined("layerTemperatures")) {
    Vector<double> lB = configuration.asArrayDouble("layerBoundaries");
    Vector<double> lT = configuration.asArrayDouble("layerTemperatures");
    std::transform(lB.begin(), lB.end(), std::back_inserter(layerBoundaries),
      [](double x) {return atm::Length(x, atm::Length::UnitMeter);});
    std::transform(lT.begin(), lT.end(), std::back_inserter(layerTemperatures),
      [](double x) {return atm::Temperature(x, atm::Temperature::UnitKelvin);});
    if (layerBoundaries.size() != layerTemperatures.size()) {
      os << "ERROR: list length of layerboundaries and layertemperature should be the same." << LogIO::EXCEPTION;
    }
  }
  os << "user-defined layer:" << endl;
  if (layerBoundaries.size() > 0) {
    for (size_t i = 0; i < layerBoundaries.size(); ++i) {
      os << "  Height " << layerBoundaries[i].get(atm::Length::UnitMeter)
         << " Temperature " << layerTemperatures[i].get(atm::Temperature::UnitKelvin)
         << endl;
    }
    os << LogIO::POST;
  } else {
    os << "NONE" << LogIO::POST;
  }

  os << LogIO::DEBUGGING << "creating ATMProfile start " << LogIO::POST;
  atm::AtmProfile atmProfile(
    altitude,
    defaultPressure,
    defaultTemperature,
    tropoLapseRate,
    defaultRelHumidity,
    wvScaleHeight,
    pressureStep,
    pressureStepFactor,
    topAtmProfile,
    atmType_,
    layerBoundaries,
    layerTemperatures
  );
  os << LogIO::DEBUGGING << "creating ATMProfile end " << LogIO::POST;


  // disable threshold so that any subtle changes in
  // temperature/pressure/humidity/pwv cause to udpate
  // the model
  os << LogIO::DEBUGGING << "disabling thresholds start " << LogIO::POST;
  atmProfile.setBasicAtmosphericParameterThresholds(
    atm::Length(0.0, atm::Length::UnitMeter),
    atm::Pressure(0.0, atm::Pressure::UnitMilliBar),
    atm::Temperature(0.0, atm::Temperature::UnitKelvin),
    0.0,
    atm::Humidity(0.0, atm::Humidity::UnitPercent),
    atm::Length(0.0, atm::Length::UnitMeter)
  );
  os << LogIO::DEBUGGING << "disabling thresholds end " << LogIO::POST;

  std::map<SpwId, Vector<double> > channelFreqsPerSpw;
  std::map<SpwId, Vector<double> > channelWidthsPerSpw;
  for (auto i = processSpwList_.begin(); i != processSpwList_.end(); ++i) {
    SpwId const spw = *i;
    channelFreqsPerSpw[spw] = spectralWindowSubtablecols().chanFreq().get(spw);
    channelWidthsPerSpw[spw] = spectralWindowSubtablecols().chanWidth().get(spw);
  }

  int const numThreads = min(numThreads_, static_cast<int>(processSpwList_.size()));
  #pragma omp parallel for num_threads(numThreads) if(numThreads > 1)
  for (unsigned int i = 0; i < processSpwList_.size(); ++i) {
    SpwId const spw = processSpwList_[i];
    #pragma omp critical (logging)
    {
      os << "creating SkyStatus for spw " << spw << LogIO::POST;
    }
    Vector<double> cf = channelFreqsPerSpw[spw];
    Vector<double> cw = channelWidthsPerSpw[spw];
    unsigned int nchan = cf.nelements();

    unsigned int refChan = (nchan - 1) / 2;
    double centerFreq = cf[refChan];
    double chanSep = (nchan == 1u) ? cw[0] : (cf[nchan - 1] - cf[0]) / static_cast<double>(nchan - 1);
    if (isTdmSpw_[spw]) {
      // configure 5x finer spectral grid than native one
      // align frequency for channel 0
      chanSep /= static_cast<double>(kNumResolveTDM);
      nchan *= kNumResolveTDM;
      refChan = refChan * kNumResolveTDM + (kNumResolveTDM - 1) / 2u;
      centerFreq += static_cast<double>(((kNumResolveTDM - 1) / 2u)) * chanSep;
    }

    // SpectralGrid
    #pragma omp critical (logging)
    {
      os.output() << std::setprecision(16);
      os << "SpectralGrid for spw " << spw << ": nchan " << nchan
         << " refchan " << refChan << " center freq "
         << centerFreq << " chan sep " << chanSep << LogIO::POST;
    }
    atm::SpectralGrid spectralGrid(nchan, refChan, centerFreq, chanSep);

    // SkyStatus
    #pragma omp critical (logging)
    {
      os << "initializing SkyStatus for " << spw << LogIO::POST;
    }
    atm::RefractiveIndexProfile profile(spectralGrid, atmProfile);
    atmSkyStatusPerSpw_[spw].reset(new atm::SkyStatus(profile));
    atmSkyStatusPerSpw_[spw]->setUserWH2O(atm::Length(defaultPwvValue, atm::Length::UnitMilliMeter));
  }
  os << "DONE Initializing SkyStatus" << LogIO::POST;

}

bool SDAtmosphereCorrectionTVI::updateSkyStatus(atm::SkyStatus &skyStatus, int atmTimeIndex) {
  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
  // os << "updateSkyStatus for SPW " << currentSpwId_ << LogIO::POST;

  bool isSkyStatusOutdated = false;
  double currentTemperatureValue = userTemperatureValue_;
  if (isValueUnset(currentTemperatureValue)) {
    double const val = atmTemperatureData_[atmTimeIndex];
    double const val2 = skyStatus.getGroundTemperature().get(atm::Temperature::UnitKelvin);
    if (!isCloseDouble(val, val2)) {
      isSkyStatusOutdated = true;
    }
    currentTemperatureValue = val;
  }

  double currentPressureValue = userPressureValue_;
  if (isValueUnset(currentPressureValue)) {
    double const val = atmPressureData_[atmTimeIndex];
    double const val2 = skyStatus.getGroundPressure().get(atm::Pressure::UnitMilliBar);
    if (!isCloseDouble(val, val2)) {
      isSkyStatusOutdated = true;
    }
    currentPressureValue = val;
  }

  double currentRelHumidityValue = userRelHumidityValue_;
  if (isValueUnset(currentRelHumidityValue)) {
    double const val = atmRelHumidityData_[atmTimeIndex];
    double const val2 = skyStatus.getRelativeHumidity().get(atm::Humidity::UnitPercent);
    if (!isCloseDouble(val, val2)) {
      isSkyStatusOutdated = true;
    }
    currentRelHumidityValue = val;
  }

  if (isSkyStatusOutdated) {
    // os << "updating SkyStatus for SPW " << currentSpwId_ << LogIO::POST;
    skyStatus.setBasicAtmosphericParameters(
      skyStatus.getAltitude(),
      atm::Pressure(currentPressureValue, atm::Pressure::UnitMilliBar),
      atm::Temperature(currentTemperatureValue, atm::Temperature::UnitKelvin),
      skyStatus.getTropoLapseRate(),
      atm::Humidity(currentRelHumidityValue, atm::Humidity::UnitPercent),
      skyStatus.getWvScaleHeight()
    );
  }

  // PYTHON IMPLEMENTATION
  // share time information with CalAtmosphere table
  bool isPwvOutdated = false;
  if (isValueUnset(userPwvValue_)) {
    double const val = pwvData_[atmTimeIndex];
    double const val2 = skyStatus.getUserWH2O().get(atm::Length::UnitMilliMeter);
    if (!isCloseDouble(val, val2)) {
      // cout << "PWV is different " << val << " vs " << val2 << endl;
      // os.output() << std::setprecision(16);
      // os << "PWV val = " << val << " val2 = " << val2 << LogIO::POST;
      isPwvOutdated = true;
      // os << "updating PWV value for SPW " << currentSpwId_ << LogIO::POST;
      skyStatus.setUserWH2O(atm::Length(val, atm::Length::UnitMilliMeter));
    }
  }

  // cout << "time " << currentTime_
  //      << " Temperature " << atmTemperatureData_[atmTimeIndex] << "K "
  //      << " Pressure " << atmPressureData_[atmTimeIndex] << "mbar "
  //      << " Humidity " << atmRelHumidityData_[atmTimeIndex] << "%" << endl;

  // os << "DONE updateSkyStatus for SPW " << currentSpwId_ << LogIO::POST;

    return (isSkyStatusOutdated || isPwvOutdated);
}

Vector<double> SDAtmosphereCorrectionTVI::updateCorrectionFactor(atm::SkyStatus &p, double const currentTime) {
  // #pragma omp critical (logging)
  // {
  //   cout << std::setprecision(16)
  //        << "time " << currentTime << " thread " << omp_get_thread_num() << endl;
  // }
  // LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));

  // find OFF_SOURCE time stamps that brackets current time stamp
  std::pair<int, int> nearestIndex = findNearestIndex(offSourceTime_, currentTime);
  int const i0 = nearestIndex.first;
  int const i1 = nearestIndex.second;
  double const offSourceTimePrev =
    (0 <= i0 && static_cast<unsigned int>(i0) < offSourceTime_.size()) ?
    offSourceTime_[i0] : kValueUnset;
  double const offSourceTimeNext =
    (0 <= i1 && static_cast<unsigned int>(i1) < offSourceTime_.size()) ?
    offSourceTime_[i1] : kValueUnset;
  // cout << "nearest: " << std::setprecision(16) << offSourceTimePrev << "~" << offSourceTimeNext << endl;

  // elevation
  double const elevationOn = elevationInterpolator_(currentTime);

  // cout << "interpolated elevation" << endl;
  double elevationOff = kValueUnset;
  if (isValueUnset(offSourceTimePrev) && isValueUnset(offSourceTimeNext)) {
    #pragma omp critical
    {
      LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
      os << "No valid OFF_SOURCE observaton." << LogIO::EXCEPTION;
    }
  } else if (isValueUnset(offSourceTimePrev)) {
    elevationOff = elevationInterpolator_(offSourceTimeNext);
  } else if (isValueUnset(offSourceTimeNext)) {
    elevationOff = elevationInterpolator_(offSourceTimePrev);
  } else {
    double const elevationOffPrev = elevationInterpolator_(offSourceTimePrev);
    // cout << "prev: " << elevationOffPrev << endl;
    double const elevationOffNext = elevationInterpolator_(offSourceTimeNext);
    // cout << "next: " << elevationOffNext << endl;
    elevationOff =
      ((offSourceTimeNext - currentTime) * elevationOffPrev +
       (currentTime - offSourceTimePrev) * elevationOffNext) /
      (offSourceTimeNext - offSourceTimePrev);
  }
  // cout << "ON: " << elevationOn << endl;
  // cout << "OFF: " << elevationOffPrev << endl;
  // cout << "time " << std::setprecision(16) << currentTime << " elON " << elevationOn << " elOFF " << elevationOff << endl;

  // opacity
  unsigned int const nchan = p.getNumChan();
  double const airMassOn = 1.0 / cos(M_PI_2 - elevationOn);
  p.setAirMass(airMassOn);
  Vector<double> trjSkySpecOn = getTrjSkySpec(&p, nchan);
  double const airMassOff = 1.0 / cos(M_PI_2 - elevationOff);
  p.setAirMass(airMassOff);
  Vector<double> trjSkySpecOff = getTrjSkySpec(&p, nchan);
  Vector<double> tauSpecOff = getTauSpec(&p, nchan, airMassOff);
  Vector<double> correctionFactor = getCorrectionFactor(trjSkySpecOn, trjSkySpecOff, tauSpecOff);

  // constexpr size_t ic = 0;
  // cout << std::setprecision(16)
  //      << "time = " << currentTime
  //      << " TrjON = " << trjSkySpecOn[ic]
  //      << " TrjOFF = " << trjSkySpecOff[ic]
  //      << " tauOFF = " << tauSpecOff[ic]
  //      << " factor = " << correctionFactor[ic] << " (without gain factor)"
  //      << endl;

  // current spw
  Vector<double> returnValue;
  if (isTdmSpw_[currentSpwId_]) {
    // cout << "SPW " << currentSpwId_ << " is TDM " << endl;
    Vector<double> smoothedCorrectionFactor = convolve1DHanning(correctionFactor);
    // atm frequency grid is 5x finer than native frequency grid
    unsigned int const nativeNumChan = nchanPerSpw_[currentSpwId_];
    returnValue.resize(nativeNumChan);
    for (unsigned int i = 0; i < nativeNumChan; ++i) {
      returnValue[i] = smoothedCorrectionFactor[i * kNumResolveTDM];
    }
  } else if (doSmooth_[currentSpwId_]) {
    returnValue = convolve1DTriangle(correctionFactor);
  } else {
    returnValue.reference(correctionFactor);
  }

  // apply gain factor
  returnValue *= gainFactorList_[currentSpwId_];

  return returnValue;
}

void SDAtmosphereCorrectionTVI::updateCorrectionFactorInAdvance() {
  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));

  // no transform by default
  transformSubchunk_ = false;

  if (allNE(processSpwList_, currentSpwId_)) {
    os << LogIO::DEBUGGING << "SPW " << currentSpwId_ << " is not in the processing SPW list" << LogIO::POST;
    return;
  }

  auto const subchunkId = getSubchunkId();
  os << LogIO::DEBUGGING << "Updating correction factor for SPW " << currentSpwId_
     << " subchunk " << subchunkId.first << "-" << subchunkId.second << LogIO::POST;

  Vector<double> timeData;
  Vector<unsigned int> indexVector;
  Vector<unsigned int> uniqueIndex;
  time(timeData);
  sortTime(timeData, indexVector);
  makeUnique(timeData, indexVector, uniqueIndex);
  Vector<int> stateIdData;
  stateId(stateIdData);
  std::vector<double> timeListForCorrection;
  timeListForCorrection.reserve(uniqueIndex.size());
  os << LogIO::DEBUGGING
     << "Number of subchunk rows is " << timeData.size() << LogIO::POST;
  os << LogIO::DEBUGGING
     << "There are " << uniqueIndex.size()
     << " unique timestamps in the current subchunk" << LogIO::POST;
  for (unsigned int i = 0; i < uniqueIndex.size(); ++i) {
    unsigned int j = uniqueIndex[i];
    int const sid = stateIdData[j];
    static std::string const startstr("OBSERVE_TARGET#ON_SOURCE");
    std::string s = stateSubtablecols().obsMode().get(sid);
    bool isOnSource = s.starts_with(startstr);
    bool isPrecedingAtmDataExists = (atmTime_[0] <= timeData[j]);
    if (isOnSource && isPrecedingAtmDataExists) {
      os.output() << std::setprecision(16);
      os << LogIO::DEBUGGING << "adding " << timeData[j] << LogIO::POST;
      timeListForCorrection.push_back(timeData[j]);
    }
  }
  os << LogIO::DEBUGGING
     << "There are " << timeListForCorrection.size() << " ON_SOURCE "
     << "timestamps in the current subchunk" << LogIO::POST;

  if (timeListForCorrection.size() == 0) {
    return;
  }

  correctionFactorList_.resize(timeListForCorrection.size());

  std::map<int, std::vector<unsigned int> > groupByAtmTimeIndex;
  for (unsigned int i = 0; i < timeListForCorrection.size(); ++i) {
    double const currentTime = timeListForCorrection[i];
    std::pair<int, int> pair = findNearestIndex(atmTime_, currentTime);
    int const currentAtmTimeIndex = pair.first;
    if (currentAtmTimeIndex < 0 || atmTime_.nelements() <= static_cast<unsigned int>(currentAtmTimeIndex)) {
      os << "Internal Error: wrong ON_SOURCE time." << LogIO::EXCEPTION;
    }
    groupByAtmTimeIndex[currentAtmTimeIndex].push_back(i);
  }

  atm::SkyStatus &skyStatus = *(atmSkyStatusPerSpw_[currentSpwId_].get());
  for (auto iter = groupByAtmTimeIndex.begin(); iter != groupByAtmTimeIndex.end(); ++iter) {
    int const atmTimeIndex = iter->first;
    std::vector<unsigned int> timeIndexList = iter->second;
    bool const isSkyStatusUpdated = updateSkyStatus(skyStatus, atmTimeIndex);
    if (isSkyStatusUpdated) {
    os << "Initializing ATM profile. SPW " << currentSpwId_
       << " Data timestamp " << timeToString(timeListForCorrection[timeIndexList[0]])
       << " weather data timestamp " << timeToString(atmTime_[atmTimeIndex])
       << LogIO::POST;
    }
    atm::SkyStatus ss(skyStatus);
    int const numThreads = min(numThreads_, static_cast<int>(timeIndexList.size()));
    #pragma omp parallel for firstprivate(ss) num_threads(numThreads) if(numThreads > 1)
    for (unsigned int i = 0; i < timeIndexList.size(); ++i) {
      double const t = timeListForCorrection[timeIndexList[i]];
      Vector<double> correctionFactor = updateCorrectionFactor(ss, t);
      correctionFactorList_[timeIndexList[i]].assign(correctionFactor);
      // #pragma omp critical (logging)
      // {
      //   os << "THREAD " << omp_get_thread_num() << ": ";
      //   os.output() << std::setprecision(16);
      //   os << "time " << t << " index " << i
      //      << " correctionFactor[0] " << correctionFactor[0] << LogIO::POST;
      // }
    }
  }

  indexForCorrection_.resize(timeData.size());
  for (unsigned int i = 0; i < timeData.size(); ++i) {
    double const t = timeData[i];
    auto const pos = std::find(timeListForCorrection.begin(), timeListForCorrection.end(), t);
    if (pos == timeListForCorrection.end()) {
      indexForCorrection_[i] = kInvalidIndex;
    } else {
      indexForCorrection_[i] = std::distance(timeListForCorrection.begin(), pos);
    }
    // os << "time " << t << " index for correction " << indexForCorrection_[i] << LogIO::POST;
  }

  // turn on transformation if any rows require correction
  if (std::any_of(indexForCorrection_.begin(), indexForCorrection_.end(),
                  [](int x) {return x != kInvalidIndex;})) {
    transformSubchunk_ = true;
  }
}

void SDAtmosphereCorrectionTVI::readMain(std::string const &msName) {
  MeasurementSet msObj(msName);
  MSMetaData meta(&msObj, kNoCache);
  std::set<double> timeOffSourceSet = meta.getTimesForIntent("OBSERVE_TARGET#OFF_SOURCE");
  std::vector<double> timeOffSource(timeOffSourceSet.begin(), timeOffSourceSet.end());
  size_t numBoundaries = 0;
  Vector<unsigned int> idx1(timeOffSource.size());
  double cache = timeOffSource[0];
  idx1[numBoundaries++] = 0;
  for (unsigned int i = 0; i < timeOffSource.size(); ++i) {
    double diff = timeOffSource[i] - cache;
    // PYTHON IMPLEMENTATION
    // threshold (1s) is taken from original script by T. Sawada
    if (diff > 1.0) {
      idx1[numBoundaries++] = i;
    }
    cache = timeOffSource[i];
  }
  Vector<unsigned int> idx2(numBoundaries);
  for (unsigned int i = 0; i < numBoundaries - 1; ++i) {
    idx2[i] = idx1[i + 1] - 1;
  }
  idx2[numBoundaries - 1] = timeOffSource.size() - 1;
  offSourceTime_.resize(numBoundaries);
  for (size_t i = 0; i < numBoundaries; ++i) {
    offSourceTime_[i] = (timeOffSource[idx1[i]] + timeOffSource[idx2[i]]) / 2.0;
  }
  Vector<double> tmp(numBoundaries);
  for (auto i = 0u; i < numBoundaries; ++i) {
    tmp[i] = offSourceTime_[i] - offSourceTime_[0];
  }
}

void SDAtmosphereCorrectionTVI::readPointing(std::string const &msName, int const referenceAntenna) {
  MeasurementSet const ms(msName);
  unsigned int numAntennas = ms.antenna().nrow();
  if (referenceAntenna < 0 || numAntennas <= static_cast<unsigned int>(referenceAntenna)) {
    LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
    os << "ERROR: reference antenna " << referenceAntenna << " is invalid." << LogIO::EXCEPTION;
  }

  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
  Table const pointingTable = ms.pointing();
  Table selected = pointingTable(pointingTable.col("ANTENNA_ID") == referenceAntenna);
  Vector<double> const elevationTime = ScalarColumn<double>(selected, "TIME").getColumn();
  ArrayColumn<double> directionColumn(selected, "DIRECTION");
  auto const columnKeywords = directionColumn.keywordSet();
  std::string const directionRef = columnKeywords.asRecord("MEASINFO").asString("Ref");
  if (!directionRef.starts_with("AZEL")) {
    LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
    os << "Direction reference " << directionRef << " is not supported. "
       << "Reference should be AZEL-like." << LogIO::EXCEPTION;
  }
  Array<double> directionArray = directionColumn.getColumn();
  Array<double> elevationArray = Cube<double>(directionArray).yzPlane(1);
  Vector<double> const elevationData(elevationArray);
  elevationInterpolator_ = Interpolate1D<double, double>(
    ScalarSampledFunctional<double>(elevationTime),
    ScalarSampledFunctional<double>(elevationData), true, true);
  elevationInterpolator_.setMethod(Interpolate1D<double, double>::linear);
  // os.output() << std::setprecision(16);
  // os << "elevationTime = " << elevationTime << LogIO::POST;
  // os << "elevationData = " << elevationData << LogIO::POST;
}

void SDAtmosphereCorrectionTVI::readAsdmAsIsTables(std::string const &msName) {
  Vector<double> pwvTimeLocal;
  Vector<double> atmTimeLocal;
  Vector<double> pwvDataLocal;
  Vector<double> atmTemperatureDataLocal;
  Vector<double> atmPressureDataLocal;
  Vector<double> atmRelHumidityDataLocal;

  File const calWvrTableName(msName + "/ASDM_CALWVR");
  LogIO os(LogOrigin("SDAtmosphereCorrectionTVI", __func__, WHERE));
  os << "CALWVR table \"" << calWvrTableName.path().absoluteName() << "\"" << LogIO::POST;
  if (calWvrTableName.exists()) {
    Table const calWvrTable(calWvrTableName.path().absoluteName());
    pwvTimeLocal.reference(ScalarColumn<double>(calWvrTable, "startValidTime").getColumn());
    pwvDataLocal.reference(ScalarColumn<double>(calWvrTable, "water").getColumn());
  }

  File const calAtmosphereTableName(msName + "/ASDM_CALATMOSPHERE");
  os << "CALATMOSPHERE table \"" << calAtmosphereTableName.path().absoluteName() << "\"" << LogIO::POST;
  if (calAtmosphereTableName.exists()) {
    Table const calAtmosphereTable(calAtmosphereTableName.path().absoluteName());
    atmTimeLocal.reference(ScalarColumn<double>(calAtmosphereTable, "startValidTime").getColumn());
    atmTemperatureDataLocal.reference(ScalarColumn<double>(calAtmosphereTable, "groundTemperature").getColumn());
    atmPressureDataLocal.reference(ScalarColumn<double>(calAtmosphereTable, "groundPressure").getColumn());
    atmRelHumidityDataLocal.reference(ScalarColumn<double>(calAtmosphereTable, "groundRelHumidity").getColumn());
  }

  if (atmTimeLocal.nelements() > 0) {
    Vector<unsigned int> uniqueVector;
    Vector<unsigned int> indexVector;
    sortTime(atmTimeLocal, indexVector);
    unsigned int n = makeUnique(atmTimeLocal, indexVector, uniqueVector);
    atmTime_.resize(n);
    for (unsigned int i = 0; i < n; ++i) {
      atmTime_[i] = atmTimeLocal[indexVector[uniqueVector[i]]];
    }
    atmTemperatureData_ = getMedianDataPerTime(n, uniqueVector, indexVector, atmTemperatureDataLocal);
    // Pa -> mbar (=hPa)
    atmPressureData_ = getMedianDataPerTime(n, uniqueVector, indexVector, atmPressureDataLocal) / 100.0;
    atmRelHumidityData_ = getMedianDataPerTime(n, uniqueVector, indexVector, atmRelHumidityDataLocal);

    // PYTHON IMPLEMENTATION
    // use time stamp in CALATMOSPHERE table
    std::vector<unsigned int> ivec;
    std::vector<unsigned int> uvec;
    for (unsigned int i = 0; i < n; ++i) {
      Vector<double> diff = abs(pwvTimeLocal - atmTime_[i]);
      double minDiff = min(diff);
      uvec.push_back(ivec.size());
      for (unsigned int j = 0; j < pwvTimeLocal.nelements(); ++j) {
        if (diff[j] == minDiff) {
          ivec.push_back(j);
        }
      }
    }
    Vector<unsigned int> indexVectorPwv(ivec);
    Vector<unsigned int> uniqueVectorPwv(uvec);
    os << LogIO::DEBUGGING << "ivec = " << indexVectorPwv << LogIO::POST;
    os << LogIO::DEBUGGING << "uvec = " << uniqueVectorPwv << LogIO::POST;
    // m -> mm
    pwvData_ = getMedianDataPerTime(n, uniqueVectorPwv, indexVectorPwv, pwvDataLocal) * 1000.0;
  }

  if (atmTime_.nelements() == 0) {
    os << "No Atmosphere measurements. Unable to apply offline ATM correction."
       << LogIO::EXCEPTION;
  } else {
    for (unsigned int i = 0; i < atmTime_.nelements(); ++i) {
      os << "PWV = " << pwvData_[i] << "mm, "
         << "T = " << atmTemperatureData_[i] << "K, "
         << "P = " << atmPressureData_[i] << "hPa, "
         << "H = " << atmRelHumidityData_[i] << "% "
         << "at " << timeToString(atmTime_[i]) << LogIO::POST;
    }
  }
}

//////////
// SDAtmosphereCorrectionTVIFactory
/////////
SDAtmosphereCorrectionVi2Factory::SDAtmosphereCorrectionVi2Factory(Record const &configuration,
    ViImplementation2 *inputVII) :
    ViFactory(),
    inputVII_p(inputVII),
    configuration_p(configuration) {
}

SDAtmosphereCorrectionVi2Factory::SDAtmosphereCorrectionVi2Factory(Record const &configuration,
    MeasurementSet const *ms, SortColumns const sortColumns,
    double timeInterval, bool isWritable) :
    ViFactory(),
    inputVII_p(nullptr),
    configuration_p(configuration) {
  inputVII_p = new VisibilityIteratorImpl2(Block<MeasurementSet const *>(1, ms),
      sortColumns, timeInterval, isWritable);
}

ViImplementation2 * SDAtmosphereCorrectionVi2Factory::createVi() const {
  if (inputVII_p->getNMs() != 1) {
    throw AipsError("ERROR: Multiple or zero MS inputs are given. SDAtmosphereCorrectionTVI works with only one MS.");
  }
  return new SDAtmosphereCorrectionTVI(inputVII_p, configuration_p);
}

SDAtmosphereCorrectionTVILayerFactory::SDAtmosphereCorrectionTVILayerFactory(
    Record const &configuration) :
    ViiLayerFactory(),
    configuration_p(configuration) {
}

ViImplementation2*
SDAtmosphereCorrectionTVILayerFactory::createInstance(ViImplementation2* vii0) const {
  // Make the SDAtmosphereCorrectionTVI, using supplied ViImplementation2, and return it
  SDAtmosphereCorrectionVi2Factory factory(configuration_p, vii0);
  ViImplementation2 *vii = nullptr;
  try {
    vii = factory.createVi();
  } catch (...) {
    if (vii0) {
      delete vii0;
    }
    throw;
  }
  return vii;
}
} // # NAMESPACE VI - END
} // #NAMESPACE CASA - END
