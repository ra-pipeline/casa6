#include <string>
#include "VisibilityIterator.h"
#include "VisibilityIteratorImpl.h"
#include "VisibilityIteratorImplAsync.h"
#include <stdcasa/UtilJ.h>
#include <casacore/casa/System/AipsrcValue.h>

//#include <measures/Measures/MDoppler.h>
//#include <measures/Measures/MRadialVelocity.h>


#define CheckImplementationPointerR() Assert (readImpl_p != NULL);
#define CheckImplementationPointerW() Assert (writeImpl_p != NULL);

using namespace casacore;
namespace casa {

namespace asyncio {

PrefetchColumns
PrefetchColumns::prefetchColumnsAll ()
{
    // Create the set of all columns

    PrefetchColumns pc;

    for (int i = 0; i < VisBufferComponents::N_VisBufferComponents; ++ i){
        pc.insert ((VisBufferComponents::EnumType) i);
    }

    return pc;
}

PrefetchColumns
PrefetchColumns::prefetchAllColumnsExcept (int firstColumn, ...)
{
    // Build a set of Prefetch columns named except.
    // The last arg must be either negative or
    // greater than or equal to N_PrefetchColumnIds

    va_list vaList;

    va_start (vaList, firstColumn);

    int id = firstColumn;
    PrefetchColumns except;

    while (id >= 0 && id < VisBufferComponents::N_VisBufferComponents){
        except.insert ((VisBufferComponents::EnumType)id);
        id = va_arg (vaList, int);
    }

    va_end (vaList);

    // Get the set of all columns and then subtract off the
    // caller specified columns.  Return the result

    PrefetchColumns allColumns = prefetchColumnsAll();
    PrefetchColumns result;

    set_difference (allColumns.begin(), allColumns.end(),
                    except.begin(), except.end(),
                    inserter (result, result.begin()));

    return result;

}

std::string
PrefetchColumns::columnName (int id)
{
    assert (id >= 0 && id < VisBufferComponents::N_VisBufferComponents);

    // This method is called only occasionally for debuggin so at this time a
    // brute-force implmentation is acceptable.

    map<int,std::string> names;

    names [VisBufferComponents::Ant1] = "Ant1";
    names [VisBufferComponents::Ant2] = "Ant2";
    names [VisBufferComponents::ArrayId] = "ArrayId";
    names [VisBufferComponents::Channel] = "Channel";
    names [VisBufferComponents::Cjones] = "Cjones";
    names [VisBufferComponents::CorrType] = "CorrType";
    names [VisBufferComponents::Corrected] = "Corrected";
    names [VisBufferComponents::CorrectedCube] = "CorrectedCube";
    names [VisBufferComponents::Direction1] = "Direction1";
    names [VisBufferComponents::Direction2] = "Direction2";
    names [VisBufferComponents::Exposure] = "Exposure";
    names [VisBufferComponents::Feed1] = "Feed1";
    names [VisBufferComponents::Feed1_pa] = "Feed1_pa";
    names [VisBufferComponents::Feed2] = "Feed2";
    names [VisBufferComponents::Feed2_pa] = "Feed2_pa";
    names [VisBufferComponents::FieldId] = "FieldId";
    names [VisBufferComponents::Flag] = "Flag";
    names [VisBufferComponents::FlagCategory] = "FlagCategory";
    names [VisBufferComponents::FlagCube] = "FlagCube";
    names [VisBufferComponents::FlagRow] = "FlagRow";
    names [VisBufferComponents::Freq] = "Freq";
    names [VisBufferComponents::ImagingWeight] = "ImagingWeight";
    names [VisBufferComponents::Model] = "Model";
    names [VisBufferComponents::ModelCube] = "ModelCube";
    names [VisBufferComponents::NChannel] = "NChannel";
    names [VisBufferComponents::NCorr] = "NCorr";
    names [VisBufferComponents::NRow] = "NRow";
    names [VisBufferComponents::ObservationId] = "ObservationId";
    names [VisBufferComponents::Observed] = "Observed";
    names [VisBufferComponents::ObservedCube] = "ObservedCube";
    names [VisBufferComponents::PhaseCenter] = "PhaseCenter";
    names [VisBufferComponents::PolFrame] = "PolFrame";
    names [VisBufferComponents::ProcessorId] = "ProcessorId";
    names [VisBufferComponents::Scan] = "Scan";
    names [VisBufferComponents::Sigma] = "Sigma";
    names [VisBufferComponents::SigmaMat] = "SigmaMat";
    names [VisBufferComponents::SpW] = "SpW";
    names [VisBufferComponents::StateId] = "StateId";
    names [VisBufferComponents::Time] = "Time";
    names [VisBufferComponents::TimeCentroid] = "TimeCentroid";
    names [VisBufferComponents::TimeInterval] = "TimeInterval";
    names [VisBufferComponents::Weight] = "Weight";
    names [VisBufferComponents::WeightMat] = "WeightMat";
    names [VisBufferComponents::WeightSpectrum] = "WeightSpectrum";
    names [VisBufferComponents::Uvw] = "Uvw";
    names [VisBufferComponents::UvwMat] = "UvwMat";

    return names [id];
}


PrefetchColumns
PrefetchColumns::prefetchColumns (int firstColumn, ...)
{
    // Returns a set of Prefetch columns.  The last arg must be either negative or
    // greater than or equal to N_PrefetchColumnIds

    va_list vaList;

    va_start (vaList, firstColumn);

    int id = firstColumn;
    PrefetchColumns pc;

    while (id >= 0 && id < VisBufferComponents::N_VisBufferComponents){
        pc.insert ((VisBufferComponents::EnumType) id);
        id = va_arg (vaList, int);
    }

    va_end (vaList);

    return pc;
}
};


ROVisibilityIterator::ROVisibilityIterator ()
: readImpl_p (NULL)
{}

ROVisibilityIterator::ROVisibilityIterator (const MeasurementSet& ms,
                                            const Block<int>& sortColumns,
                                            double timeInterval,
                                            const Factory & factory)
{
    construct (NULL, Block<MeasurementSet> (1, ms), sortColumns, true,
               timeInterval, false, factory);
}

ROVisibilityIterator::ROVisibilityIterator (const MeasurementSet& ms,
                                            const Block<int>& sortColumns,
                                            const bool addDefaultSortCols,
                                            double timeInterval)
{
    construct (NULL, Block<MeasurementSet> (1, ms), sortColumns, addDefaultSortCols,
               timeInterval, false, Factory ());
}


ROVisibilityIterator::ROVisibilityIterator (const Block<MeasurementSet>& mss,
                                            const Block<int>& sortColumns,
                                            double timeInterval)
{
    construct (NULL, mss, sortColumns, true, timeInterval, false, Factory ());
}

ROVisibilityIterator::ROVisibilityIterator (const Block<MeasurementSet>& mss,
                                            const Block<int>& sortColumns,
                                            const bool addDefaultSortCols,
                                            double timeInterval)
{
    construct (NULL, mss, sortColumns, addDefaultSortCols, timeInterval, false, Factory());
}

ROVisibilityIterator::ROVisibilityIterator(const asyncio::PrefetchColumns * prefetchColumns,
                                           const MeasurementSet& ms,
                                           const Block<int>& sortColumns,
                                           const bool addDefaultSortCols,
                                           double timeInterval)
{
    construct (prefetchColumns, Block<MeasurementSet> (1, ms), sortColumns, addDefaultSortCols,
               timeInterval, false, Factory ());
}

ROVisibilityIterator::ROVisibilityIterator (const asyncio::PrefetchColumns * prefetchColumns,
                                            const Block<MeasurementSet>& mss,
                                            const Block<int>& sortColumns,
                                            const bool addDefaultSortCols,
                                            double timeInterval)
{
    construct (prefetchColumns, mss, sortColumns, addDefaultSortCols, timeInterval, false, Factory());
}




ROVisibilityIterator::ROVisibilityIterator (const asyncio::PrefetchColumns * prefetchColumns,
                                            const Block<MeasurementSet>& mss,
                                            const Block<int>& sortColumns,
                                            const bool addDefaultSortCols,
                                            double timeInterval,
                                            bool writable)
{
    construct (prefetchColumns, mss, sortColumns, addDefaultSortCols, timeInterval, writable, Factory());
}


ROVisibilityIterator::ROVisibilityIterator (const asyncio::PrefetchColumns * prefetchColumns,
                                            const ROVisibilityIterator & other)
{
    // For potentially creating an asynchronous ROVI from a synchronous one

    bool createAsAsynchronous = prefetchColumns != NULL && isAsynchronousIoEnabled ();

    if (createAsAsynchronous){

        bool writable = dynamic_cast <const VisibilityIterator *> (& other) != NULL;

        readImpl_p = new ViReadImplAsync (* prefetchColumns, * other.readImpl_p, writable);
    }
    else{
        readImpl_p = new VisibilityIteratorReadImpl (* other.readImpl_p, this);
    }
}

ROVisibilityIterator::ROVisibilityIterator (const ROVisibilityIterator & other)
{
    if (other.readImpl_p == NULL){
        readImpl_p = NULL;
    }
    else {
        readImpl_p = other.readImpl_p -> clone(this);
    }
}


ROVisibilityIterator::~ROVisibilityIterator ()
{
    delete readImpl_p;
}

void
ROVisibilityIterator::construct (const asyncio::PrefetchColumns * prefetchColumns,
                                 const Block<MeasurementSet>& mss,
                                 const Block<int>& sortColumns,
                                 const bool addDefaultSortCols,
                                 double timeInterval,
                                 bool writable,
                                 const Factory & factory)
{
    readImpl_p = factory (prefetchColumns, mss, sortColumns, addDefaultSortCols, timeInterval);

    if (readImpl_p == NULL) {

        // Factory didn't create the read implementation so decide whether to create a
        // synchronous or asynchronous read implementation.

        bool createAsAsynchronous = prefetchColumns != NULL && isAsynchronousIoEnabled ();

        if (createAsAsynchronous){
            readImpl_p = new ViReadImplAsync (mss, * prefetchColumns, sortColumns,
                                              addDefaultSortCols, timeInterval, writable);
        }
        else{
            readImpl_p = new VisibilityIteratorReadImpl (this, mss, sortColumns,
                                                         addDefaultSortCols, timeInterval);
        }
    }

    if (! writable){
        readImpl_p->originChunks();
    }
}

ROVisibilityIterator &
ROVisibilityIterator::operator= (const ROVisibilityIterator &other)
{
    // Kill off the current read implementation

    if (readImpl_p != NULL){
        delete readImpl_p;
        readImpl_p = NULL;
    }

    // If the other's read implementation is not null then
    // put a clone of it into this object's read implementation.

    if (other.readImpl_p != NULL){

        readImpl_p = other.readImpl_p->clone (this);
    }
    return * this;
}

ROVisibilityIterator &
ROVisibilityIterator::operator++ (int)
{
    advance ();

    return * this;
}

ROVisibilityIterator &
ROVisibilityIterator::operator++ ()
{
    advance ();

    return * this;
}

void
ROVisibilityIterator::advance ()
{
    CheckImplementationPointerR ();
    readImpl_p->advance ();
}

bool
ROVisibilityIterator::allBeamOffsetsZero () const
{
    CheckImplementationPointerR ();
    return readImpl_p->allBeamOffsetsZero ();
}

void
ROVisibilityIterator::allSelectedSpectralWindows (Vector<int>& spws, Vector<int>& nvischan)
{
    CheckImplementationPointerR ();
    readImpl_p->allSelectedSpectralWindows (spws, nvischan);
}

Vector<int>&
ROVisibilityIterator::antenna1 (Vector<int>& ant1) const
{
    CheckImplementationPointerR ();
    return readImpl_p->antenna1 (ant1);
}

Vector<int>&
ROVisibilityIterator::antenna2 (Vector<int>& ant2) const
{
    CheckImplementationPointerR ();
    return readImpl_p->antenna2 (ant2);
}

const Vector<std::string>&
ROVisibilityIterator::antennaMounts () const
{
    CheckImplementationPointerR ();
    return readImpl_p->antennaMounts ();
}

const Block<int>& ROVisibilityIterator::getSortColumns() const
{
  CheckImplementationPointerR();
  return readImpl_p->getSortColumns();
}

const MeasurementSet &
ROVisibilityIterator::getMeasurementSet () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getMeasurementSet ();
}


const MeasurementSet&
ROVisibilityIterator::ms () const
{
    CheckImplementationPointerR ();
    return readImpl_p->ms ();
}

int
ROVisibilityIterator::arrayId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->arrayId ();
}


void
ROVisibilityIterator::attachColumns (const Table &t)
{
    CheckImplementationPointerR ();
    readImpl_p->attachColumns (t);
}

const Table
ROVisibilityIterator::attachTable () const
{
    CheckImplementationPointerR ();
    return readImpl_p->attachTable ();
}

void
ROVisibilityIterator::attachVisBuffer (VisBuffer& vb)
{
    CheckImplementationPointerR ();
    readImpl_p->attachVisBuffer (vb);
}

Vector<MDirection>
ROVisibilityIterator::azel (double time) const
{
    CheckImplementationPointerR ();
    return readImpl_p->azel (time);
}

MDirection
ROVisibilityIterator::azel0 (double time) const
{
    CheckImplementationPointerR ();
    return readImpl_p->azel0 (time);
}

void
ROVisibilityIterator::azelCalculate (double time, MSDerivedValues & msd, Vector<MDirection> & azel,
                                     int nAnt, const MEpoch & mEpoch0)
{
    VisibilityIteratorReadImpl::azelCalculate (time, msd, azel, nAnt, mEpoch0);
}

void
ROVisibilityIterator::azel0Calculate (double time, MSDerivedValues & msd,
		                      MDirection & azel0, const MEpoch & mEpoch0)
{
    VisibilityIteratorReadImpl::azel0Calculate (time, msd, azel0, mEpoch0);
}

Vector<int>&
ROVisibilityIterator::channel (Vector<int>& chan) const
{
    CheckImplementationPointerR ();
    return readImpl_p->channel (chan);
}

int
ROVisibilityIterator::channelGroupSize () const
{
    CheckImplementationPointerR ();
    return readImpl_p->channelGroupSize ();
}

int
ROVisibilityIterator::channelIndex () const
{
    CheckImplementationPointerR ();
    return readImpl_p->channelIndex ();
}

Vector<SquareMatrix<Complex,2> >&
ROVisibilityIterator::CJones (Vector<SquareMatrix<Complex,2> >& cjones) const
{
    CheckImplementationPointerR ();
    return readImpl_p->CJones (cjones);
}


Vector<int>&
ROVisibilityIterator::corrType (Vector<int>& corrTypes) const
{
    CheckImplementationPointerR ();
    return readImpl_p->corrType (corrTypes);
}

int
ROVisibilityIterator::dataDescriptionId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->dataDescriptionId ();
}

void
ROVisibilityIterator::detachVisBuffer (VisBuffer& vb)
{
    CheckImplementationPointerR ();
    readImpl_p->detachVisBuffer (vb);
}

void
ROVisibilityIterator::doChannelSelection ()
{
    CheckImplementationPointerR ();
    readImpl_p->doChannelSelection ();
}

bool
ROVisibilityIterator::existsColumn (VisBufferComponents::EnumType id) const
{
    CheckImplementationPointerR ();

    return readImpl_p->existsColumn (id);
}

bool ROVisibilityIterator::existsFlagCategory() const
{
  CheckImplementationPointerR ();
  return readImpl_p->existsFlagCategory();
}

bool
ROVisibilityIterator::existsWeightSpectrum () const
{
    CheckImplementationPointerR ();
    return readImpl_p->existsWeightSpectrum ();
}

Vector<double>&
ROVisibilityIterator::exposure (Vector<double>& expo) const
{
    CheckImplementationPointerR ();
    return readImpl_p->exposure (expo);
}

Vector<float>
ROVisibilityIterator::feed_paCalculate(double time, MSDerivedValues & msd,
  									    int nAntennas, const MEpoch & mEpoch0,
									    const Vector<float> & receptor0Angle)
{
    return VisibilityIteratorReadImpl::feed_paCalculate (time, msd, nAntennas, mEpoch0, receptor0Angle);
}



Vector<int>&
ROVisibilityIterator::feed1 (Vector<int>& fd1) const
{
    CheckImplementationPointerR ();
    return readImpl_p->feed1 (fd1);
}

Vector<int>&
ROVisibilityIterator::feed2 (Vector<int>& fd2) const
{
    CheckImplementationPointerR ();
    return readImpl_p->feed2 (fd2);
}

Vector<float>
ROVisibilityIterator::feed_pa (double time) const
{
    CheckImplementationPointerR ();
    return readImpl_p->feed_pa (time);
}

int
ROVisibilityIterator::fieldId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->fieldId ();
}

std::string
ROVisibilityIterator::fieldName () const
{
    CheckImplementationPointerR ();
    return readImpl_p->fieldName ();
}

Cube<bool>&
ROVisibilityIterator::flag (Cube<bool>& flags) const
{
    CheckImplementationPointerR ();
    return readImpl_p->flag (flags);
}

Matrix<bool>&
ROVisibilityIterator::flag (Matrix<bool>& flags) const
{
    CheckImplementationPointerR ();
    return readImpl_p->flag (flags);
}

Array<bool>&
ROVisibilityIterator::flagCategory (Array<bool>& flagCategories) const
{
    CheckImplementationPointerR ();
    return readImpl_p->flagCategory (flagCategories);
}

Vector<bool>&
ROVisibilityIterator::flagRow (Vector<bool>& rowflags) const
{
    CheckImplementationPointerR ();
    return readImpl_p->flagRow (rowflags);
}

Cube<float>&
ROVisibilityIterator::floatData (Cube<float>& fcube) const
{
    CheckImplementationPointerR ();
    return readImpl_p->floatData (fcube);
}

Vector<double>&
ROVisibilityIterator::frequency (Vector<double>& freq) const
{
    CheckImplementationPointerR ();
    return readImpl_p->frequency (freq);
}

const Cube<RigidVector<double, 2> >&
ROVisibilityIterator::getBeamOffsets () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getBeamOffsets ();
}

//ArrayColumn
//<Double> &
//ROVisibilityIterator::getChannelFrequency () const
//{
//    CheckImplementationPointerR ();
//    return readImpl_p->getChannelFrequency ();
//}
//
//Block<Int>
//ROVisibilityIterator::getChannelGroupNumber () const
//{
//    CheckImplementationPointerR ();
//    return readImpl_p->getChannelGroupNumber ();
//}
//
//Block<Int>
//ROVisibilityIterator::getChannelIncrement () const
//{
//    CheckImplementationPointerR ();
//    return readImpl_p->getChannelIncrement ();
//}

void
ROVisibilityIterator::getChannelSelection (Block< Vector<int> >& blockNGroup,
                                           Block< Vector<int> >& blockStart,
                                           Block< Vector<int> >& blockWidth,
                                           Block< Vector<int> >& blockIncr,
                                           Block< Vector<int> >& blockSpw)
{
    CheckImplementationPointerR ();
    readImpl_p->getChannelSelection (blockNGroup, blockStart, blockWidth, blockIncr, blockSpw);
}

//Block<Int>
//ROVisibilityIterator::getChannelStart () const
//{
//    CheckImplementationPointerR ();
//    return readImpl_p->getChannelStart ();
//}
//
//Block<Int>
//ROVisibilityIterator::getChannelWidth () const
//{
//    CheckImplementationPointerR ();
//    return readImpl_p->getChannelWidth ();
//}

void
ROVisibilityIterator::getCol (const ScalarColumn<bool> &column, Vector<bool> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, array, resize);
}

void
ROVisibilityIterator::getCol (const ScalarColumn<int> &column, Vector<int> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, array, resize);
}

void
ROVisibilityIterator::getCol (const ScalarColumn<double> &column, Vector<double> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, array, resize);
}

void
ROVisibilityIterator::getCol (const ArrayColumn<bool> &column, Array<bool> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, array, resize);
}

void
ROVisibilityIterator::getCol (const ArrayColumn<float> &column, Array<float> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, array, resize);
}

void
ROVisibilityIterator::getCol (const ArrayColumn<double> &column, Array<double> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, array, resize);
}

void
ROVisibilityIterator::getCol (const ArrayColumn<Complex> &column, Array<Complex> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, array, resize);
}

void
ROVisibilityIterator::getCol (const ArrayColumn<bool> &column, const Slicer &slicer, Array<bool> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, slicer, array, resize);
}

void
ROVisibilityIterator::getCol (const ArrayColumn<float> &column, const Slicer &slicer, Array<float> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, slicer, array, resize);
}

void
ROVisibilityIterator::getCol (const ArrayColumn<Complex> &column, const Slicer &slicer, Array<Complex> &array, bool resize ) const
{
    CheckImplementationPointerR ();
    readImpl_p->getCol (column, slicer, array, resize);
}

void
ROVisibilityIterator::getDataColumn (DataColumn whichOne, const Slicer& slicer,
                                     Cube<Complex>& data) const
{
    CheckImplementationPointerR ();
    readImpl_p->getDataColumn (whichOne, slicer, data);
}

void
ROVisibilityIterator::getDataColumn (DataColumn whichOne, Cube<Complex>& data) const
{
    CheckImplementationPointerR ();
    readImpl_p->getDataColumn (whichOne, data);
}

int
ROVisibilityIterator::getDataDescriptionId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getDataDescriptionId ();
}

void
ROVisibilityIterator::getFloatDataColumn (const Slicer& slicer, Cube<float>& data) const
{
    CheckImplementationPointerR ();
    readImpl_p->getFloatDataColumn (slicer, data);
}

void
ROVisibilityIterator::getFloatDataColumn (Cube<float>& data) const
{
    CheckImplementationPointerR ();
    readImpl_p->getFloatDataColumn (data);
}

//void
//ROVisibilityIterator::getInterpolatedFloatDataFlagWeight () const
//{
//    CheckImplementationPointerR ();
//    readImpl_p->getInterpolatedFloatDataFlagWeight ();
//}

//void
//ROVisibilityIterator::getInterpolatedVisFlagWeight (DataColumn whichOne) const
//{
//    CheckImplementationPointerR ();
//    readImpl_p->getInterpolatedVisFlagWeight (whichOne);
//}

void
ROVisibilityIterator::getLsrInfo (Block<int> & channelGroupNumber,
                                  Block<int> & channelIncrement,
                                  Block<int> & channelStart,
                                  Block<int> & channelWidth,
                                  MPosition & observatoryPositon,
                                  MDirection & phaseCenter,
                                  bool & velocitySelection) const
{
    CheckImplementationPointerR ();
    readImpl_p->getLsrInfo (channelGroupNumber, channelIncrement, channelStart, channelWidth, observatoryPositon, phaseCenter, velocitySelection);
}

MEpoch
ROVisibilityIterator::getEpoch () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getEpoch ();
}

const MSDerivedValues &
ROVisibilityIterator::getMSD () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getMSD ();
}

int
ROVisibilityIterator::getMeasurementSetId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getMeasurementSetId ();
}

vector<MeasurementSet>
ROVisibilityIterator::getMeasurementSets () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getMeasurementSets ();
}

int
ROVisibilityIterator::getNAntennas () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getNAntennas ();
}

//MFrequency::Types
//ROVisibilityIterator::getObservatoryFrequencyType () const
//{
//    CheckImplementationPointerR ();
//    return readImpl_p->getObservatoryFrequencyType ();
//}

//MPosition
//ROVisibilityIterator::getObservatoryPosition () const
//{
//    CheckImplementationPointerR ();
//
//    return readImpl_p->getObservatoryPosition ();
//}

//MDirection
//ROVisibilityIterator::getPhaseCenter () const
//{
//    CheckImplementationPointerR ();
//
//    return readImpl_p->getPhaseCenter ();
//}

VisibilityIteratorReadImpl *
ROVisibilityIterator::getReadImpl () const
{
    return readImpl_p;
}

void
ROVisibilityIterator::getSpwInFreqRange (Block<Vector<int> >& spw,
                                         Block<Vector<int> >& start,
                                         Block<Vector<int> >& nchan,
                                         double freqStart,
                                         double freqEnd,
                                         double freqStep,
                                         MFrequency::Types freqFrame)
{
    CheckImplementationPointerR ();
    readImpl_p->getSpwInFreqRange (spw, start, nchan, freqStart, freqEnd, freqStep, freqFrame);
}

void ROVisibilityIterator::getFreqInSpwRange(double& freqStart, double& freqEnd, MFrequency::Types freqframe){
  CheckImplementationPointerR ();
  readImpl_p->getFreqInSpwRange(freqStart, freqEnd, freqframe);
}


SubChunkPair
ROVisibilityIterator::getSubchunkId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getSubchunkId ();
}

void
ROVisibilityIterator::getTopoFreqs ()
{
    CheckImplementationPointerR ();
    readImpl_p->getTopoFreqs ();
}

void
ROVisibilityIterator::getTopoFreqs (Vector<double> & lsrFreq, Vector<double> & selFreq)
{
    CheckImplementationPointerR ();
    readImpl_p->getTopoFreqs (lsrFreq, selFreq);
}

VisBuffer *
ROVisibilityIterator::getVisBuffer ()
{
    CheckImplementationPointerR ();
    return readImpl_p->getVisBuffer ();
}

double
ROVisibilityIterator::hourang (double time) const
{
    CheckImplementationPointerR ();
    return readImpl_p->hourang (time);
}

double
ROVisibilityIterator::hourangCalculate (double time, MSDerivedValues & msd, const MEpoch & mEpoch0)
{
    return VisibilityIteratorReadImpl::hourangCalculate (time, msd, mEpoch0);
}

//Matrix<Float>&
//ROVisibilityIterator::imagingWeight (Matrix<Float>& wt) const
//{
//    CheckImplementationPointerR ();
//    return readImpl_p->imagingWeight (wt);
//}

const VisImagingWeight &
ROVisibilityIterator::getImagingWeightGenerator () const
{
    CheckImplementationPointerR ();
    return readImpl_p->getImagingWeightGenerator ();
}


//Bool
//ROVisibilityIterator::isAsyncEnabled () const
//{
//    CheckImplementationPointerR ();
//
//    return readImpl_p->isAsyncEnabled ();
//}


bool
ROVisibilityIterator::isAsynchronous () const
{
    bool isAsync = readImpl_p != NULL && dynamic_cast<const ViReadImplAsync *> (readImpl_p) != NULL;

    return isAsync;
}


bool
ROVisibilityIterator::isAsynchronousIoEnabled()
{
    // Determines whether asynchronous I/O is enabled by looking for the
    // expected AipsRc value.  If not found then async i/o is disabled.

    bool isEnabled;
    AipsrcValue<bool>::find (isEnabled, getAsyncRcBase () + ".enabled", false);

    return isEnabled;
}

bool
ROVisibilityIterator::isInSelectedSPW (const int& spw)
{
    CheckImplementationPointerR ();
    return readImpl_p->isInSelectedSPW (spw);
}

bool
ROVisibilityIterator::isWritable () const
{
    CheckImplementationPointerR ();
    return readImpl_p->isWritable ();
}

Vector<double>&
ROVisibilityIterator::lsrFrequency (Vector<double>& freq) const
{
    CheckImplementationPointerR ();
    return readImpl_p->lsrFrequency (freq);
}

void
ROVisibilityIterator::lsrFrequency (const int& spw, Vector<double>& freq, bool& convert, const bool ignoreconv)
{
    CheckImplementationPointerR ();
    readImpl_p->lsrFrequency (spw, freq, convert, ignoreconv);
}

void
ROVisibilityIterator::lsrFrequency (const int& spw,
                            Vector<double>& freq,
                            bool & convert,
                            const Block<int> & chanStart,
                            const Block<int> & chanWidth,
                            const Block<int> & chanInc,
                            const Block<int> & numChanGroup,
                            const ArrayColumn <double> & chanFreqs,
                            const ScalarColumn<int> & obsMFreqTypes,
                            const MEpoch & ep,
                            const MPosition & obsPos,
                            const MDirection & dir)
{
    VisibilityIteratorReadImpl::lsrFrequency (spw, freq, convert, chanStart, chanWidth, chanInc,
                                              numChanGroup, chanFreqs, obsMFreqTypes, ep, obsPos, dir);
}


bool
ROVisibilityIterator::more () const
{
    CheckImplementationPointerR ();
    return readImpl_p->more ();
}

bool
ROVisibilityIterator::moreChunks () const
{
    CheckImplementationPointerR ();
    return readImpl_p->moreChunks ();
}

const MSColumns &
ROVisibilityIterator::msColumns () const
{
    CheckImplementationPointerR ();
    return readImpl_p->msColumns ();
}

int
ROVisibilityIterator::msId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->msId ();
}

int
ROVisibilityIterator::nCorr () const
{
    CheckImplementationPointerR ();
    return readImpl_p->nCorr ();
}

int
ROVisibilityIterator::nRow () const
{
    CheckImplementationPointerR ();
    return readImpl_p->nRow ();
}

int
ROVisibilityIterator::nRowChunk () const
{
    CheckImplementationPointerR ();
    return readImpl_p->nRowChunk ();
}

int
ROVisibilityIterator::nSubInterval () const
{
    CheckImplementationPointerR ();
    return readImpl_p->nSubInterval ();
}

bool
ROVisibilityIterator::newArrayId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->newArrayId ();
}

bool
ROVisibilityIterator::newFieldId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->newFieldId ();
}

bool
ROVisibilityIterator::newMS () const
{
    CheckImplementationPointerR ();
    return readImpl_p->newMS ();
}

bool
ROVisibilityIterator::newSpectralWindow () const
{
    CheckImplementationPointerR ();
    return readImpl_p->newSpectralWindow ();
}

ROVisibilityIterator&
ROVisibilityIterator::nextChunk ()
{
    CheckImplementationPointerR ();
    readImpl_p->nextChunk ();

    return * this;
}

int
ROVisibilityIterator::numberAnt ()
{
    CheckImplementationPointerR ();
    return readImpl_p->numberAnt ();
}

int
ROVisibilityIterator::numberCoh ()
{
    CheckImplementationPointerR ();
    return readImpl_p->numberCoh ();
}

int
ROVisibilityIterator::numberDDId ()
{
    CheckImplementationPointerR ();
    return readImpl_p->numberDDId ();
}

int
ROVisibilityIterator::numberPol ()
{
    CheckImplementationPointerR ();
    return readImpl_p->numberPol ();
}

int
ROVisibilityIterator::numberSpw ()
{
    CheckImplementationPointerR ();
    return readImpl_p->numberSpw ();
}

Vector<int>&
ROVisibilityIterator::observationId (Vector<int>& obsids) const
{
    CheckImplementationPointerR ();
    return readImpl_p->observationId (obsids);
}

void
ROVisibilityIterator::origin ()
{
    CheckImplementationPointerR ();
    readImpl_p->origin ();
}

void
ROVisibilityIterator::originChunks ()
{
    CheckImplementationPointerR ();
    readImpl_p->originChunks ();
}

void
ROVisibilityIterator::originChunks (bool forceRewind)
{
    CheckImplementationPointerR ();
    readImpl_p->originChunks (forceRewind);
}

Vector<float>
ROVisibilityIterator::parang (double time) const
{
    CheckImplementationPointerR ();
    return readImpl_p->parang (time);
}

const float&
ROVisibilityIterator::parang0 (double time) const
{
    CheckImplementationPointerR ();
    return readImpl_p->parang0 (time);
}


float
ROVisibilityIterator::parang0Calculate (double time, MSDerivedValues & msd, const MEpoch & epoch0)
{
    return VisibilityIteratorReadImpl::parang0Calculate (time, msd, epoch0);
}

Vector<float>
ROVisibilityIterator::parangCalculate (double time, MSDerivedValues & msd,
                                       int nAntennas, const MEpoch mEpoch0)
{
    return VisibilityIteratorReadImpl::parangCalculate (time, msd, nAntennas, mEpoch0);
}

const MDirection&
ROVisibilityIterator::phaseCenter () const
{
    CheckImplementationPointerR ();
    return readImpl_p->phaseCenter ();
}
const MDirection
ROVisibilityIterator::phaseCenter (const int fieldid, const double time) const
{
    CheckImplementationPointerR ();
    return readImpl_p->phaseCenter (fieldid, time);
}
int
ROVisibilityIterator::polFrame () const
{
    CheckImplementationPointerR ();
    return readImpl_p->polFrame ();
}

int
ROVisibilityIterator::polarizationId () const
{
    CheckImplementationPointerR ();
    return readImpl_p->polarizationId ();
}

Vector<int>&
ROVisibilityIterator::processorId (Vector<int>& procids) const
{
    CheckImplementationPointerR ();
    return readImpl_p->processorId (procids);
}

const Cube<double>&
ROVisibilityIterator::receptorAngles () const
{
    CheckImplementationPointerR ();
    return readImpl_p->receptorAngles ();
}

Vector<float>
ROVisibilityIterator::getReceptor0Angle ()
{
    CheckImplementationPointerR ();
    return readImpl_p->getReceptor0Angle();
}

//Vector<uInt> getRowIds ();

Vector<rownr_t>&
ROVisibilityIterator::rowIds (Vector<rownr_t>& rowids) const
{
    CheckImplementationPointerR ();
    return readImpl_p->rowIds (rowids);
}

Vector<rownr_t>
ROVisibilityIterator::getRowIds() const
{
    CheckImplementationPointerR();
    return readImpl_p->getRowIds();
}

Vector<int>&
ROVisibilityIterator::scan (Vector<int>& scans) const
{
    CheckImplementationPointerR ();
    return readImpl_p->scan (scans);
}

ROVisibilityIterator&
ROVisibilityIterator::selectChannel (int nGroup, 
                                     int start,
                                     int width,
                                     int increment,
                                     int spectralWindow)
{
    CheckImplementationPointerR ();
    readImpl_p->selectChannel (nGroup, start, width, increment, spectralWindow);
    readImpl_p->originChunks ();

    return * this;
}

ROVisibilityIterator&
ROVisibilityIterator::selectChannel (Block< Vector<int> >& blockNGroup,
                                     Block< Vector<int> >& blockStart,
                                     Block< Vector<int> >& blockWidth,
                                     Block< Vector<int> >& blockIncr,
                                     Block< Vector<int> >& blockSpw)
{
    CheckImplementationPointerR ();
    readImpl_p->selectChannel (blockNGroup, blockStart, blockWidth, blockIncr, blockSpw);

    return * this;
}

ROVisibilityIterator&
ROVisibilityIterator::selectVelocity (int nChan,
                                      const MVRadialVelocity& vStart,
                                      const MVRadialVelocity& vInc,
                                      MRadialVelocity::Types rvType,
                                      MDoppler::Types dType,
                                      bool precise)
{
    CheckImplementationPointerR ();

    readImpl_p->selectVelocity (nChan, vStart, vInc, rvType, dType, precise);

    return * this;
}

void
ROVisibilityIterator::setAsyncEnabled (bool enable)
{
    CheckImplementationPointerR ();
    readImpl_p->setAsyncEnabled (enable);
}

double ROVisibilityIterator::getInterval() const
{
    CheckImplementationPointerR ();
    return readImpl_p->getInterval();
}

void
ROVisibilityIterator::setInterval (double timeInterval)
{
    CheckImplementationPointerR ();
    readImpl_p->setInterval (timeInterval);
}

void
ROVisibilityIterator::setRowBlocking (int nRows) // for use by Async I/O *ONLY
{
    CheckImplementationPointerR ();
    readImpl_p->setRowBlocking (nRows);
}

void
ROVisibilityIterator::setSelTable ()
{
    CheckImplementationPointerR ();
    readImpl_p->setSelTable ();
}

void
ROVisibilityIterator::setState ()
{
    CheckImplementationPointerR ();
    readImpl_p->setState ();
}

void
ROVisibilityIterator::setTileCache ()
{
    CheckImplementationPointerR ();
    readImpl_p->setTileCache ();
}

Vector<float>&
ROVisibilityIterator::sigma (Vector<float>& sig) const
{
    CheckImplementationPointerR ();
    return readImpl_p->sigma (sig);
}

Matrix<float>&
ROVisibilityIterator::sigmaMat (Matrix<float>& sigmat) const
{
    CheckImplementationPointerR ();
    return readImpl_p->sigmaMat (sigmat);
}

void
ROVisibilityIterator::slicesToMatrices (Vector<Matrix<int> >& matv,
                                        const Vector<Vector<Slice> >& slicesv,
                                        const Vector<int>& widthsv) const
{
    CheckImplementationPointerR ();
    readImpl_p->slicesToMatrices (matv, slicesv, widthsv);
}

void
ROVisibilityIterator::slurp () const
{
    CheckImplementationPointerR ();
    readImpl_p->slurp ();
}

std::string
ROVisibilityIterator::sourceName () const
{
    CheckImplementationPointerR ();
    return readImpl_p->sourceName ();
}

int
ROVisibilityIterator::spectralWindow () const
{
    CheckImplementationPointerR ();
    return readImpl_p->spectralWindow ();
}

Vector<int>&
ROVisibilityIterator::stateId (Vector<int>& stateids) const
{
    CheckImplementationPointerR ();
    return readImpl_p->stateId (stateids);
}

Vector<double>&
ROVisibilityIterator::time (Vector<double>& t) const
{
    CheckImplementationPointerR ();
    return readImpl_p->time (t);
}

Vector<double>&
ROVisibilityIterator::timeCentroid (Vector<double>& t) const
{
    CheckImplementationPointerR ();
    return readImpl_p->timeCentroid (t);
}

Vector<double>&
ROVisibilityIterator::timeInterval (Vector<double>& ti) const
{
    CheckImplementationPointerR ();
    return readImpl_p->timeInterval (ti);
}

void
ROVisibilityIterator::updateSlicer ()
{
    CheckImplementationPointerR ();
    readImpl_p->updateSlicer ();
}

void
ROVisibilityIterator::update_rowIds () const
{
    CheckImplementationPointerR ();
    readImpl_p->update_rowIds ();
}

void
ROVisibilityIterator::useImagingWeight (const VisImagingWeight& imWgt)
{
    CheckImplementationPointerR ();
    readImpl_p->useImagingWeight (imWgt);
}

Vector<RigidVector<double, 3> >&
ROVisibilityIterator::uvw (Vector<RigidVector<double, 3> >& uvwvec) const
{
    CheckImplementationPointerR ();
    return readImpl_p->uvw (uvwvec);
}

Matrix<double>&
ROVisibilityIterator::uvwMat (Matrix<double>& uvwmat) const
{
    CheckImplementationPointerR ();
    return readImpl_p->uvwMat (uvwmat);
}

ROVisibilityIterator&
ROVisibilityIterator::velInterpolation (const std::string& type)
{
    CheckImplementationPointerR ();

    readImpl_p->velInterpolation (type);

    return * this;
}

Cube<Complex>&
ROVisibilityIterator::visibility (Cube<Complex>& vis,
                                  DataColumn whichOne) const
{
    CheckImplementationPointerR ();
    return readImpl_p->visibility (vis, whichOne);
}

Matrix<CStokesVector>&
ROVisibilityIterator::visibility (Matrix<CStokesVector>& vis,
                                  DataColumn whichOne) const
{
    CheckImplementationPointerR ();
    return readImpl_p->visibility (vis, whichOne);
}

IPosition
ROVisibilityIterator::visibilityShape () const
{
    CheckImplementationPointerR ();
    return readImpl_p->visibilityShape ();
}

Vector<float>&
ROVisibilityIterator::weight (Vector<float>& wt) const
{
    CheckImplementationPointerR ();
    return readImpl_p->weight (wt);
}

Matrix<float>&
ROVisibilityIterator::weightMat (Matrix<float>& wtmat) const
{
    CheckImplementationPointerR ();
    return readImpl_p->weightMat (wtmat);
}

Cube<float>&
ROVisibilityIterator::weightSpectrum (Cube<float>& wtsp) const
{
    CheckImplementationPointerR ();
    return readImpl_p->weightSpectrum (wtsp);
}



VisibilityIterator::VisibilityIterator ()
: ROVisibilityIterator (),
  writeImpl_p (NULL)
{}

VisibilityIterator::VisibilityIterator (MeasurementSet & ms,
                                        const Block<int>& sortColumns,
                                        double timeInterval)
: ROVisibilityIterator (NULL, Block<MeasurementSet> (1, ms), sortColumns,
                        true, timeInterval, true)

{
    construct ();
}

VisibilityIterator::VisibilityIterator (MeasurementSet & ms,
                                        const Block<int>& sortColumns,
                                        const bool addDefaultSortCols,
                                        double timeInterval)
: ROVisibilityIterator (NULL, Block<MeasurementSet> (1, ms), sortColumns,
                        addDefaultSortCols, timeInterval, true)
{
    construct ();
}

VisibilityIterator::VisibilityIterator (const Block<MeasurementSet>& mss,
                                        const Block<int>& sortColumns,
                                        double timeInterval)
: ROVisibilityIterator (NULL, mss, sortColumns, true, timeInterval, true)
{
    construct ();
}

VisibilityIterator::VisibilityIterator (const Block<MeasurementSet>& mss,
                                        const Block<int>& sortColumns,
                                        const bool addDefaultSortCols,
                                        double timeInterval)
: ROVisibilityIterator (NULL, mss, sortColumns, addDefaultSortCols, timeInterval, true)
{
    construct ();
}

VisibilityIterator::VisibilityIterator (const asyncio::PrefetchColumns * prefetchColumns,
                                        MeasurementSet & ms,
                                        const Block<int>& sortColumns,
                                        const bool addDefaultSortCols,
                                        double timeInterval)
: ROVisibilityIterator (prefetchColumns, Block<MeasurementSet> (1, ms), sortColumns,
                        addDefaultSortCols, timeInterval, true)
{
    construct ();
}


VisibilityIterator::VisibilityIterator (const asyncio::PrefetchColumns * prefetchColumns,
                                        const Block<MeasurementSet>& mss,
                                        const Block<int>& sortColumns,
                                        const bool addDefaultSortCols,
                                        double timeInterval)
: ROVisibilityIterator (prefetchColumns, mss, sortColumns,
                        addDefaultSortCols, timeInterval, true)
{
    construct ();
}


VisibilityIterator::VisibilityIterator (const VisibilityIterator & other)
: ROVisibilityIterator (other)
{
    if (other.writeImpl_p == NULL){
        writeImpl_p = NULL;
    }
    else{
        writeImpl_p = other.writeImpl_p->clone(this);
    }
}

VisibilityIterator::VisibilityIterator (const asyncio::PrefetchColumns * prefetchColumns,
                                        const VisibilityIterator & other)
: ROVisibilityIterator (prefetchColumns, other)
{
    bool createAsAsynchronous = prefetchColumns != NULL && isAsynchronousIoEnabled ();

    if (createAsAsynchronous){
        writeImpl_p = new ViWriteImplAsync (* prefetchColumns, * other.writeImpl_p, this);
    }
    else{
        writeImpl_p = other.writeImpl_p -> clone(this);
    }
}


VisibilityIterator::~VisibilityIterator ()
{
    delete writeImpl_p;
}

VisibilityIterator &
VisibilityIterator::operator= (const VisibilityIterator & other)
{
    // Let the superclass handle its part of the assignment

    ROVisibilityIterator::operator= (other);

    // Kill off the current write implementation

    if (writeImpl_p != NULL){
        delete writeImpl_p;
        writeImpl_p = NULL;
    }

    // If the other's read implementation is not null then
    // put a clone of it into this object's read implementation.

    if (other.writeImpl_p != NULL){

        writeImpl_p = other.writeImpl_p->clone (this);
    }
    return * this;
}

VisibilityIterator &
VisibilityIterator::operator++ (int)
{
    advance ();

    return * this;
}

VisibilityIterator &
VisibilityIterator::operator++ ()
{
    advance();

    return * this;
}

void
VisibilityIterator::attachColumns (const Table &t)
{
    CheckImplementationPointerW ();

    writeImpl_p->attachColumns (t);
}

void
VisibilityIterator::construct ()
{
    if (isAsynchronous ()){
        writeImpl_p = new ViWriteImplAsync (this);
    }
    else{
        writeImpl_p = new VisibilityIteratorWriteImpl (this);
    }

    /////////////////  readImpl_p->originChunks();
}

VisibilityIteratorWriteImpl *
VisibilityIterator::getWriteImpl () const
{
    return writeImpl_p;
}

bool
VisibilityIterator::isWritable () const
{
    return true;
}

void
VisibilityIterator::setFlag (const Matrix<bool>& flag)
{
    CheckImplementationPointerW ();
    writeImpl_p->setFlag (flag);
}

void
VisibilityIterator::setFlag (const Cube<bool>& flag)
{
    CheckImplementationPointerW ();
    writeImpl_p->setFlag (flag);
}
void
VisibilityIterator::setFlagCategory(const Array<bool>& flagCategory)
{
    CheckImplementationPointerW ();
    writeImpl_p->setFlagCategory (flagCategory);
}

void
VisibilityIterator::setFlagRow (const Vector<bool>& rowflags)
{
    CheckImplementationPointerW ();
    writeImpl_p->setFlagRow (rowflags);
}

void
VisibilityIterator::setSigma (const Vector<float>& sig)
{
    CheckImplementationPointerW ();
    writeImpl_p->setSigma (sig);
}

void
VisibilityIterator::setSigmaMat (const Matrix<float>& sigmat)
{
    CheckImplementationPointerW ();
    writeImpl_p->setSigmaMat (sigmat);
}

void
VisibilityIterator::setVis (const Matrix<CStokesVector>& vis, DataColumn whichOne)
{
    CheckImplementationPointerW ();
    writeImpl_p->setVis (vis, whichOne);
}

void
VisibilityIterator::setVis (const Cube<Complex>& vis, DataColumn whichOne)
{
    CheckImplementationPointerW ();
    writeImpl_p->setVis (vis, whichOne);
}

void
VisibilityIterator::setVisAndFlag (const Cube<Complex>& vis, const Cube<bool>& flag,
                                   DataColumn whichOne)
{
    CheckImplementationPointerW ();
    writeImpl_p->setVisAndFlag (vis, flag, whichOne);
}

void
VisibilityIterator::setWeight (const Vector<float>& wt)
{
    CheckImplementationPointerW ();
    writeImpl_p->setWeight (wt);
}

void
VisibilityIterator::setWeightMat (const Matrix<float>& wtmat)
{
    CheckImplementationPointerW ();
    writeImpl_p->setWeightMat (wtmat);
}

void
VisibilityIterator::setWeightSpectrum (const Cube<float>& wtsp)
{
    CheckImplementationPointerW ();
    writeImpl_p->setWeightSpectrum (wtsp);
}

void VisibilityIterator::putModel(const RecordInterface& rec, bool iscomponentlist, bool incremental){
  CheckImplementationPointerW ();
  writeImpl_p->putModel(rec, iscomponentlist, incremental);
  
}



void VisibilityIterator::writeBack (VisBuffer * vb)
{
    CheckImplementationPointerW ();
    writeImpl_p->writeBack (vb);
}

using namespace casacore;
} // end namespace casa
