#include <string>
#include <memory>
#include <msvis/MSVis/TransformingVi2.h>

#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/measures/Measures/MPosition.h>
#include <stdcasa/UtilJ.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <msvis/MSVis/VisBuffer2.h>

//#include <casa/Arrays/Cube.h>
//#include <casa/Arrays/Matrix.h>
//#include <casa/Arrays/Slicer.h>
//#include <casa/BasicSL/String.h>
//#include <casa/Containers/Stack.h>
//#include <casa/Quanta/MVDoppler.h>
//#include <casa/aips.h>
//#include <measures/Measures/MCDoppler.h>
//#include <measures/Measures/MDoppler.h>
//#include <measures/Measures/MeasConvert.h>
//#include <measures/Measures/Stokes.h>
//#include <ms/MSOper/MSDerivedValues.h>
//#include <ms/MeasurementSets/MSIter.h>
//#include <ms/MeasurementSets/MSColumns.h>
//#include <ms/MeasurementSets/MeasurementSet.h>
//#include <scimath/Mathematics/RigidVector.h>
//#include <scimath/Mathematics/SquareMatrix.h>
//#include <msvis/MSVis/StokesVector.h>
//#include <msvis/MSVis/VisBufferComponents2.h>
//#include <msvis/MSVis/VisImagingWeight.h>
//#include <msvis/MSVis/VisibilityIterator2.h>
//#include <tables/Tables/ArrayColumn.h>
//#include <tables/Tables/ScalarColumn.h>

#define Tvi2NotImplemented() {Throw ("Not implemented.");}

using namespace casacore;
using namespace casa::utilj;

using namespace casacore;
namespace casa {

namespace vi {

TransformingVi2::TransformingVi2 (ViImplementation2 * inputVi)
: inputVii_p (inputVi),
  vb_p (0)
{}

TransformingVi2::~TransformingVi2 ()
{
    delete inputVii_p;
    delete vb_p;
}

void
TransformingVi2::next ()
{
     getVii()->next ();
}

bool
TransformingVi2::allBeamOffsetsZero ()  const
{
    return getVii()->allBeamOffsetsZero ();
}

void
TransformingVi2::antenna1 (Vector<int> & ant1)  const
{
     getVii()->antenna1 (ant1);
}

void
TransformingVi2::antenna2 (Vector<int> & ant2)  const
{
     getVii()->antenna2 (ant2);
}

const Vector<std::string> &
TransformingVi2::antennaMounts ()  const
{
    return getVii()->antennaMounts ();
}

void
TransformingVi2::arrayIds (Vector<int>& ids)  const
{
    return getVii()->arrayIds (ids);
}

const Vector<MDirection> &
TransformingVi2::azel (double time)  const
{
    return getVii()->azel (time);
}

MDirection
TransformingVi2::azel0 (double time)  const
{
    return getVii()->azel0 (time);
}

void
TransformingVi2::configureNewSubchunk (){

    configureNewSubchunk (msId(), // always the first MS
                          msName(),
                          isNewMs(),
                          isNewArrayId (),
                          isNewFieldId (),
                          isNewSpectralWindow (),
                          getSubchunkId (),
                          nRowsPerShape(),
                          nChannelsPerShape(),
                          nCorrelationsPerShape(),
                          getCorrelations(),
                          getCorrelationTypesDefined(),
                          getCorrelationTypesSelected(),
                          getWeightScaling());
}

void
TransformingVi2::configureNewSubchunk (int msId, const std::string & msName, bool isNewMs,
                                       bool isNewArrayId, bool isNewFieldId,
                                       bool isNewSpectralWindow, const Subchunk & subchunk,
                                       const casacore::Vector<casacore::rownr_t>& nRowsPerShape,
                                       const casacore::Vector<int>& nChannelsPerShape,
                                       const casacore::Vector<int>& nCorrelationsPerShape,
                                       const Vector<int> & correlations,
                                       const Vector<Stokes::StokesTypes> & correlationsDefined,
                                       const Vector<Stokes::StokesTypes> & correlationsSelected,
                                       std::shared_ptr<WeightScaling> weightScaling)
{
    getVisBuffer()->configureNewSubchunk (msId, // always the first MS
                                          msName,
                                          isNewMs,
                                          isNewArrayId,
                                          isNewFieldId,
                                          isNewSpectralWindow,
                                          subchunk,
                                          nRowsPerShape,
                                          nChannelsPerShape,
                                          nCorrelationsPerShape,
                                          correlations,
                                          correlationsDefined,
                                          correlationsSelected,
                                          weightScaling);
}



void
TransformingVi2::corrType (Vector<int> & corrTypes)  const
{
     getVii()->corrType (corrTypes);
}

int
TransformingVi2::dataDescriptionId ()  const
{
    return getVii()->dataDescriptionId ();
}

void
TransformingVi2::dataDescriptionIds(Vector<int>& ddIds) const
{
    getVii()->dataDescriptionIds (ddIds);
}

bool
TransformingVi2::existsColumn (VisBufferComponent2 id)  const
{
    return getVii()->existsColumn (id);
}

void
TransformingVi2::exposure (Vector<double> & expo)  const
{
     getVii()->exposure (expo);
}

void
TransformingVi2::feed1 (Vector<int> & fd1)  const
{
     getVii()->feed1 (fd1);
}

void
TransformingVi2::feed2 (Vector<int> & fd2)  const
{
     getVii()->feed2 (fd2);
}

const Vector<float> &
TransformingVi2::feed_pa (double time)  const
{
    return getVii()->feed_pa (time);
}

void
TransformingVi2::fieldIds (Vector<int>& ids)  const
{
    return getVii()->fieldIds (ids);
}

std::string
TransformingVi2::fieldName ()  const
{
    return getVii()->fieldName ();
}

void
TransformingVi2::flag (Cube<bool> & flags)  const
{
     getVii()->flag (flags);
}

void
TransformingVi2::flag (Vector<Cube<bool>> & flags)  const
{
     getVii()->flag (flags);
}

void
TransformingVi2::flag (Matrix<bool> & flags)  const
{
     getVii()->flag (flags);
}

void
TransformingVi2::flagCategory (Array<bool> & flagCategories)  const
{
     getVii()->flagCategory (flagCategories);
}

bool
TransformingVi2::flagCategoryExists ()  const
{
    return getVii()->flagCategoryExists ();
}

void
TransformingVi2::flagRow (Vector<bool> & rowflags)  const
{
     getVii()->flagRow (rowflags);
}

void
TransformingVi2::floatData (Cube<float> & fcube)  const
{
     getVii()->floatData (fcube);
}

void
TransformingVi2::floatData (Vector<Cube<float>> & fcube)  const
{
     getVii()->floatData (fcube);
}

const Cube<RigidVector<double, 2> > &
TransformingVi2::getBeamOffsets ()  const
{
    return getVii()->getBeamOffsets ();
}

Vector<int>
TransformingVi2::getChannels (double time, int frameOfReference,
                              int spectralWindowId, int msId)  const
{
    return getVii()->getChannels (time, frameOfReference,
                                  spectralWindowId, msId);
}

Vector<int>
TransformingVi2::getCorrelations () const
{
    return getVii()->getCorrelations();
}

Vector<Stokes::StokesTypes>
TransformingVi2::getCorrelationTypesDefined () const
{
    return getVii()->getCorrelationTypesDefined();
}

Vector<Stokes::StokesTypes>
TransformingVi2::getCorrelationTypesSelected () const
{
    return getVii()->getCorrelationTypesSelected();
}

MEpoch
TransformingVi2::getEpoch ()  const
{
    return getVii()->getEpoch ();
}

Vector<double>
TransformingVi2::getFrequencies (double time, int frameOfReference,
                                 int spectralWindowId, int msId)  const
{
    return getVii()->getFrequencies (time, frameOfReference,
                                     spectralWindowId, msId);
}

Vector<double>
TransformingVi2::getChanWidths (double time, int frameOfReference,
                                   int spectralWindowId, int msId)  const
{
    return getVii()->getChanWidths (time, frameOfReference,
                                       spectralWindowId, msId);
}

const VisImagingWeight &
TransformingVi2::getImagingWeightGenerator ()  const
{
    return getVii()->getImagingWeightGenerator ();
}

double
TransformingVi2::getInterval ()  const
{
    return getVii()->getInterval ();
}

int
TransformingVi2::getNMs () const
{
    return getVii()->getNMs ();
}

MFrequency::Types
TransformingVi2::getObservatoryFrequencyType ()  const
{
    return getVii()->getObservatoryFrequencyType ();
}

MPosition
TransformingVi2::getObservatoryPosition ()  const
{
    return getVii()->getObservatoryPosition ();
}

std::pair<bool, casacore::MDirection> 
TransformingVi2::getPointingAngle (int antenna, double time) const
{
    return getVii()->getPointingAngle (antenna, time);
}

Vector<float>
TransformingVi2::getReceptor0Angle ()
{
    return getVii()->getReceptor0Angle ();
}

int
TransformingVi2::getReportingFrameOfReference ()  const
{
    return getVii()->getReportingFrameOfReference ();
}

void
TransformingVi2::getRowIds (Vector<rownr_t> & rowids)  const
{
     getVii()->getRowIds (rowids);
}

const SortColumns &
TransformingVi2::getSortColumns ()  const
{
    return getVii()->getSortColumns ();
}

const SpectralWindowChannels &
TransformingVi2::getSpectralWindowChannels (int msId, int spectralWindowId)  const
{
    return getVii()->getSpectralWindowChannels (msId, spectralWindowId);
}

Subchunk
TransformingVi2::getSubchunkId ()  const
{
    return getVii()->getSubchunkId ();
}

ViImplementation2 *
TransformingVi2::getVii () const
{
    Assert (inputVii_p != 0);

    return inputVii_p;
}

double
TransformingVi2::hourang (double time)  const
{
    return getVii()->hourang (time);
}

bool
TransformingVi2::isNewArrayId ()  const
{
    return getVii()->isNewArrayId ();
}

bool
TransformingVi2::isNewFieldId ()  const
{
    return getVii()->isNewFieldId ();
}

bool
TransformingVi2::isNewMs ()  const
{
    return getVii()->isNewMs ();
}

bool
TransformingVi2::isNewSpectralWindow ()  const
{
    return getVii()->isNewSpectralWindow ();
}

bool
TransformingVi2::isWritable ()  const
{
    return getVii()->isWritable ();
}

void
TransformingVi2::jonesC (Vector<SquareMatrix<Complex, 2> > & cjones)  const
{
     getVii()->jonesC (cjones);
}

bool
TransformingVi2::more ()  const
{
    return getVii()->more ();
}

bool
TransformingVi2::moreChunks ()  const
{
    return getVii()->moreChunks ();
}

void
TransformingVi2::result(casacore::Record &res) const
{
    return getVii()->result(res);
}

const MeasurementSet &
TransformingVi2::ms ()  const
{
    return getVii()->ms ();
}

int
TransformingVi2::msId ()  const
{
    return getVii()->msId ();
}

std::string TransformingVi2::msName () const
{
    return getVii()->msName ();
}

int
TransformingVi2::nAntennas ()  const
{
    return getVii()->nAntennas ();
}

int
TransformingVi2::nDataDescriptionIds ()  const
{
    return getVii()->nDataDescriptionIds ();
}

int
TransformingVi2::nPolarizationIds ()  const
{
    return getVii()->nPolarizationIds ();
}

rownr_t
TransformingVi2::nRows ()  const
{
    return getVii()->nRows ();
}

rownr_t
TransformingVi2::nShapes ()  const
{
    return getVii()->nShapes ();
}

const casacore::Vector<casacore::rownr_t>&
TransformingVi2::nRowsPerShape () const
{
    return getVii()->nRowsPerShape ();
}

const casacore::Vector<int>&
TransformingVi2::nChannelsPerShape () const
{
    return getVii()->nChannelsPerShape ();
}

const casacore::Vector<int>&
TransformingVi2::nCorrelationsPerShape () const
{
    return getVii()->nCorrelationsPerShape ();
}

rownr_t
TransformingVi2::nRowsInChunk ()  const
{
    return getVii()->nRowsInChunk ();
}

rownr_t
TransformingVi2::nRowsViWillSweep ()  const
{
    return getVii()->nRowsViWillSweep ();
}

int
TransformingVi2::nSpectralWindows ()  const
{
    return getVii()->nSpectralWindows ();
}

int TransformingVi2::nTimes() const {
    return getVii()->nTimes();
}

void
TransformingVi2::nextChunk ()
{
     getVii()->nextChunk ();
}

void
TransformingVi2::observationId (Vector<int> & obsids)  const
{
     getVii()->observationId (obsids);
}

void
TransformingVi2::origin ()
{
     getVii()->origin ();
}

void
TransformingVi2::originChunks (bool forceRewind)
{
     getVii()->originChunks (forceRewind);
}

const Vector<float> &
TransformingVi2::parang (double time)  const
{
    return getVii()->parang (time);
}

const float &
TransformingVi2::parang0 (double time)  const
{
    return getVii()->parang0 (time);
}

const MDirection &
TransformingVi2::phaseCenter ()  const
{
    return getVii()->phaseCenter ();
}

int
TransformingVi2::polFrame ()  const
{
    return getVii()->polFrame ();
}

int
TransformingVi2::polarizationId ()  const
{
    return getVii()->polarizationId ();
}

void
TransformingVi2::processorId (Vector<int> & procids)  const
{
     getVii()->processorId (procids);
}

const Cube<double> &
TransformingVi2::receptorAngles ()  const
{
    return getVii()->receptorAngles ();
}

void
TransformingVi2::scan (Vector<int> & scans)  const
{
     getVii()->scan (scans);
}

void
TransformingVi2::setFrequencySelections (const FrequencySelections & selection)
{
     getVii()->setFrequencySelections (selection);
}

void
TransformingVi2::setInterval (double timeInterval)
{
     getVii()->setInterval (timeInterval);
}

void
TransformingVi2::setReportingFrameOfReference (int frame)
{
     getVii()->setReportingFrameOfReference (frame);
}

void
TransformingVi2::setRowBlocking (rownr_t nRows)
{
     getVii()->setRowBlocking (nRows);
}

rownr_t
TransformingVi2::getRowBlocking () const
{
     return getVii()->getRowBlocking ();
}

void
TransformingVi2::setVisBuffer (VisBuffer2 * vb)
{
    ThrowIf (vb_p != 0, "A VisBuffer is already associated with this VI");

    vb_p = vb;
}

void
TransformingVi2::sigma (Matrix<float> & sig)  const
{
     getVii()->sigma (sig);
}

void
TransformingVi2::sigma (Vector<Matrix<float>> & sig)  const
{
     getVii()->sigma (sig);
}

void
TransformingVi2::slurp ()  const
{
     getVii()->slurp ();
}

std::string
TransformingVi2::sourceName ()  const
{
    return getVii()->sourceName ();
}

void
TransformingVi2::spectralWindows (Vector<int> & spws) const
{
    getVii()->spectralWindows (spws);
}

void
TransformingVi2::polarizationIds (Vector<int> & spws) const
{
    getVii()->polarizationIds (spws);
}

void
TransformingVi2::stateId (Vector<int> & stateids)  const
{
     getVii()->stateId (stateids);
}

const vi::SubtableColumns &
TransformingVi2::subtableColumns ()  const
{
    return getVii()->subtableColumns ();
}

void
TransformingVi2::time (Vector<double> & t)  const
{
     getVii()->time (t);
}

void
TransformingVi2::timeCentroid (Vector<double> & t)  const
{
     getVii()->timeCentroid (t);
}

void
TransformingVi2::timeInterval (Vector<double> & ti)  const
{
     getVii()->timeInterval (ti);
}

void
TransformingVi2::useImagingWeight (const VisImagingWeight & imWgt)
{
     getVii()->useImagingWeight (imWgt);
}

void
TransformingVi2::uvw (Matrix<double> & uvwmat)  const
{
    getVii()->uvw (uvwmat);
}

void
TransformingVi2::visibilityCorrected (Cube<Complex> & vis)  const
{
    getVii()->visibilityCorrected (vis);
}

void
TransformingVi2::visibilityCorrected (Vector<Cube<Complex>> & vis) const
{
    getVii()->visibilityCorrected (vis);
}

void
TransformingVi2::visibilityModel (Cube<Complex> & vis)  const
{
    getVii()->visibilityModel (vis);
}

void
TransformingVi2::visibilityModel (casacore::Vector<casacore::Cube<casacore::Complex>> & vis) const
{
    getVii()->visibilityModel (vis);
}

void
TransformingVi2::visibilityObserved (Cube<Complex> & vis)  const
{
    getVii()->visibilityObserved (vis);
}

void
TransformingVi2::visibilityObserved (casacore::Vector<casacore::Cube<casacore::Complex>> & vis) const
{
    getVii()->visibilityObserved (vis);
}

IPosition
TransformingVi2::visibilityShape ()  const
{
    return getVii()->visibilityShape ();
}

void
TransformingVi2::weight (Matrix<float> & wt)  const
{
     getVii()->weight (wt);
}

void
TransformingVi2::weight (Vector<Matrix<float>> & wt)  const
{
     getVii()->weight (wt);
}

void
TransformingVi2::weightSpectrum (Cube<float> & wtsp)  const
{
     getVii()->weightSpectrum (wtsp);
}

void
TransformingVi2::weightSpectrum (Vector<Cube<float>> & wtsp)  const
{
     getVii()->weightSpectrum (wtsp);
}

void
TransformingVi2::sigmaSpectrum (Cube<float> & sigsp)  const
{
     getVii()->sigmaSpectrum (sigsp);
}

void
TransformingVi2::sigmaSpectrum (Vector<Cube<float>> & sigsp)  const
{
     getVii()->sigmaSpectrum (sigsp);
}

bool
TransformingVi2::weightSpectrumExists ()  const
{
    return getVii()->weightSpectrumExists ();
}

bool
TransformingVi2::sigmaSpectrumExists ()  const
{
    return getVii()->sigmaSpectrumExists ();
}

void
TransformingVi2::writeBackChanges (VisBuffer2 * /*vb*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeFlag (const Matrix<bool> & /*flag*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeFlag (const Cube<bool> & /*flag*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeFlagCategory (const Array<bool>& /*fc*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeFlagRow (const Vector<bool> & /*rowflags*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeModel (const RecordInterface& /*rec*/, bool /*iscomponentlist*/,
                            bool /*incremental*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeSigma (const Matrix<float> & /*sig*/)
{
    Tvi2NotImplemented ();
}

//void
//TransformingVi2::writeSigmaMat (const Matrix<Float> & /*sigmat*/)
//{
//    Tvi2NotImplemented ();
//}

//void
//TransformingVi2::writeVisCorrected (const Matrix<CStokesVector> & /*visibilityStokes*/)
//{
//    Tvi2NotImplemented ();
//}

void
TransformingVi2::writeVisCorrected (const Cube<Complex> & /*vis*/)
{
    Tvi2NotImplemented ();
}

//void
//TransformingVi2::writeVisModel (const Matrix<CStokesVector> & /*visibilityStokes*/)
//{
//    Tvi2NotImplemented ();
//}

void
TransformingVi2::writeVisModel (const Cube<Complex> & /*vis*/)
{
    Tvi2NotImplemented ();
}

//void
//TransformingVi2::writeVisObserved (const Matrix<CStokesVector> & /*visibilityStokes*/)
//{
//    Tvi2NotImplemented ();
//}

void
TransformingVi2::writeVisObserved (const Cube<Complex> & /*vis*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeWeight (const Matrix<float> & /*wt*/)
{
    Tvi2NotImplemented ();
}

//void
//TransformingVi2::writeWeightMat (const Matrix<Float> & /*wtmat*/)
//{
//    Tvi2NotImplemented ();
//}

void
TransformingVi2::writeWeightSpectrum (const Cube<float> & /*wtsp*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::writeSigmaSpectrum (const Cube<float> & /*wtsp*/)
{
    Tvi2NotImplemented ();
}

void
TransformingVi2::setWeightScaling (std::shared_ptr <WeightScaling> weightScaling)
{
    getVii()->setWeightScaling(weightScaling);
}

bool
TransformingVi2::hasWeightScaling () const
{
    return getVii()->hasWeightScaling();
}

std::shared_ptr<WeightScaling>
TransformingVi2::getWeightScaling () const
{
    return getVii()->getWeightScaling();
}

// -----------------------------------------------------------------------
// Utility method to calculate FLAG_ROW from flag cube with the applicable convention
// -----------------------------------------------------------------------
void TransformingVi2::calculateFlagRowFromFlagCube (const Cube<bool> &flagCube, Vector<bool> &flagRow)
{
	// Get original shape
	IPosition shape = flagCube.shape();
	size_t nCorr = shape(0);
	size_t nChan = shape(1);
	size_t nRows = shape(2);

	// Reshape flag cube to match the input shape
	flagRow.resize(nRows,false);
	flagRow = false;

	bool rowFlagValue = false;
	for (size_t row_i =0;row_i<nRows;row_i++)
	{
		rowFlagValue = true;
		for (size_t chan_i =0;chan_i<nChan;chan_i++)
		{
			if (rowFlagValue)
			{
				for (size_t corr_i =0;corr_i<nCorr;corr_i++)
				{
					if (not flagCube(corr_i,chan_i,row_i))
					{
						rowFlagValue = false;
						break;
					}
				}
			}
			else
			{
				break;
			}
		}
		flagRow(row_i) = rowFlagValue;
	}

	return;
}

//**********************************************************************
// Methods to access the subtables.
//**********************************************************************

const casacore::MSAntennaColumns& TransformingVi2::antennaSubtablecols() const
{
    return getVii()->antennaSubtablecols();
}

const casacore::MSDataDescColumns& TransformingVi2::dataDescriptionSubtablecols() const
{
    return getVii()->dataDescriptionSubtablecols();
}

const casacore::MSFeedColumns& TransformingVi2::feedSubtablecols() const
{
    return getVii()->feedSubtablecols();
}

const casacore::MSFieldColumns& TransformingVi2::fieldSubtablecols() const
{
    return getVii()->fieldSubtablecols();
}

const casacore::MSFlagCmdColumns& TransformingVi2::flagCmdSubtablecols() const
{
    return getVii()->flagCmdSubtablecols();
}

const casacore::MSHistoryColumns& TransformingVi2::historySubtablecols() const
{
    return getVii()->historySubtablecols();
}

const casacore::MSObservationColumns& TransformingVi2::observationSubtablecols() const
{
    return getVii()->observationSubtablecols();
}

const casacore::MSPointingColumns& TransformingVi2::pointingSubtablecols() const
{
    return getVii()->pointingSubtablecols();
}

const casacore::MSPolarizationColumns& TransformingVi2::polarizationSubtablecols() const
{
    return getVii()->polarizationSubtablecols();
}

const casacore::MSProcessorColumns& TransformingVi2::processorSubtablecols() const
{
    return getVii()->processorSubtablecols();
}

const casacore::MSSpWindowColumns& TransformingVi2::spectralWindowSubtablecols() const
{
    return getVii()->spectralWindowSubtablecols();
}

const casacore::MSStateColumns& TransformingVi2::stateSubtablecols() const
{
    return getVii()->stateSubtablecols();
}

const casacore::MSDopplerColumns& TransformingVi2::dopplerSubtablecols() const
{
    return getVii()->dopplerSubtablecols();
}

const casacore::MSFreqOffsetColumns& TransformingVi2::freqOffsetSubtablecols() const
{
    return getVii()->freqOffsetSubtablecols();
}

const casacore::MSSourceColumns& TransformingVi2::sourceSubtablecols() const
{
    return getVii()->sourceSubtablecols();
}

const casacore::MSSysCalColumns& TransformingVi2::sysCalSubtablecols() const
{
    return getVii()->sysCalSubtablecols();
}

const casacore::MSWeatherColumns& TransformingVi2::weatherSubtablecols() const
{
    return getVii()->weatherSubtablecols();
}


} // end namespace vi

using namespace casacore;
} // end namespace casa
