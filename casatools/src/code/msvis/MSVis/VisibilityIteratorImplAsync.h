/*
 * VisibilityIteratorAsync.h
 *
 *  Created on: Nov 1, 2010
 *      Author: jjacobs
 */

#if ! defined (VisibilityIteratorAsync_H_)
#define VisibilityIteratorAsync_H_

#include <stack>
#include <set>

#include <msvis/MSVis/VisibilityIteratorImpl.h>
#include <msvis/MSVis/AsynchronousInterface.h>
#include <stdcasa/UtilJ.h>

#define NotImplementedROVIA throw utilj::AipsErrorTrace (casacore::String ("Method not legal in ROVIA: ") + __PRETTY_FUNCTION__, __FILE__, __LINE__)
#define NotPrefetched throw utilj::AipsErrorTrace (casacore::String ("Column not prefetched for async I/O: ") + __PRETTY_FUNCTION__, __FILE__, __LINE__)

namespace casa {


class VisBufferAsync;
class VisBufferAsyncWrapper;

namespace asyncio {

class AsynchronousInterface;
class VlaDatum;
class VlaData;
class VLAT;

} // end namespace asyncio

class ViReadImplAsync : public VisibilityIteratorReadImpl {
    // This needs to be changed back to ROVisibilityIterator at some point
    // after feasibility testing

    friend class Rovia_Test;
    friend class ROVisIterator;
    friend class VisIterator;
    friend class ViWriteImplAsync;

public:

    typedef casa::asyncio::PrefetchColumns PrefetchColumns;

//    static VisibilityIteratorReadImpl *
//    create (const ROVisibilityIterator &,
//            const PrefetchColumns & prefetchColumns,
//            casacore::Int nReadAheadBuffers = -1);

    ViReadImplAsync (const casacore::Block<casacore::MeasurementSet> & mss,
                     const PrefetchColumns & prefetchColumns,
                     const casacore::Block<int> & sortColumns,
                     const bool addDefaultSortCols,
                     double timeInterval,
                     bool writable);

    ViReadImplAsync (const PrefetchColumns & prefetchColumns,
                     const VisibilityIteratorReadImpl & other,
                     bool writable);


    ~ViReadImplAsync ();

    VisibilityIteratorReadImpl * clone () const;

    void attachVisBuffer (VisBuffer & vb);
    void detachVisBuffer (VisBuffer & vb);
    void getChannelSelection(casacore::Block< casacore::Vector<int> >& ,
                             casacore::Block< casacore::Vector<int> >& ,
                             casacore::Block< casacore::Vector<int> >& ,
                             casacore::Block< casacore::Vector<int> >& ,
                             casacore::Block< casacore::Vector<int> >& );
    PrefetchColumns getPrefetchColumns () const;
    VisBuffer * getVisBuffer ();


//    casacore::Int getDataDescriptionId () const;
//    const casacore::MeasurementSet & getMeasurementSet();
//    const casacore::Int getMeasurementSetId ();
//    casacore::Int getNAntennas () const;
    casacore::MEpoch getEpoch () const;
//    casacore::Vector<casacore::Float> getReceptor0Angle ();

    /////void linkWithRovi (VisibilityIteratorReadImpl * rovi);

    bool more () const;
    bool moreChunks () const;
    ViReadImplAsync & nextChunk ();
    void origin ();
    void originChunks ();
    virtual void advance ();

    void setPrefetchColumns (const PrefetchColumns & prefetchColumns);

    VisibilityIteratorReadImpl& selectChannel(int nGroup=1,
                                        int start=0,
                                        int width=0,
                                        int increment=1,
                                        int spectralWindow=-1);

    VisibilityIteratorReadImpl& selectChannel(const casacore::Block< casacore::Vector<int> >& blockNGroup,
                                        const casacore::Block< casacore::Vector<int> >& blockStart,
                                        const casacore::Block< casacore::Vector<int> >& blockWidth,
                                        const casacore::Block< casacore::Vector<int> >& blockIncr,
                                        const casacore::Block< casacore::Vector<int> >& blockSpw);


    VisibilityIteratorReadImpl&
    selectVelocity(int ,
                   const casacore::MVRadialVelocity& ,
                   const casacore::MVRadialVelocity& ,
                   casacore::MRadialVelocity::Types ,
                   casacore::MDoppler::Types , bool );
    void setInterval(double timeInterval);
    void setRowBlocking(int nRow);

    // These functions generate a list of the IDs (from PrefetchColumnIDs enum)
    // of the columns to prefetch.  For the variable arg calls, terminate with a
    // -1.

    static int getDefaultNBuffers ();

    // The functions below make no sense (at first glance) for asynchronous operation and are implemented
    // to throw an casacore::AipsError if called.  ROVIA is designed to have all the data accessed through the
    // associated VisBufferAsync.  Any method which tries to access data through the ROVIA makes no
    // sense.  Also anything that tries to change the characteristics of underlying ROVI is not currently
    // permitted.  During integration some methods may be found to be more important to the use of ROVIA
    // and a way may be found to implement them in ROVIA.

    bool allBeamOffsetsZero() const; // { NotPrefetched; }
    void allSelectedSpectralWindows(casacore::Vector<int>& , casacore::Vector<int>& ) { NotPrefetched; }
    casacore::Vector<int>& antenna1(casacore::Vector<int>& ) const { NotPrefetched; }
    casacore::Vector<int>& antenna2(casacore::Vector<int>& ) const { NotPrefetched; }
    const casacore::Vector<casacore::String>& antennaMounts() const; // { NotPrefetched; }
    casacore::Vector<casacore::MDirection> azel(double ) const { NotImplementedROVIA; }
    casacore::MDirection azel0(double ) const { NotImplementedROVIA; }
    casacore::Vector<int>& channel(casacore::Vector<int>& ) const { NotPrefetched; }
    int channelGroupSize() const { NotImplementedROVIA; }
    int channelIndex() const { NotImplementedROVIA; }
    casacore::Vector<casacore::SquareMatrix<casacore::Complex,2> >& CJones(casacore::Vector<casacore::SquareMatrix<casacore::Complex,2> >& ) const { NotPrefetched; }
    casacore::Vector<int>& corrType(casacore::Vector<int>& ) const { NotPrefetched; }
    int dataDescriptionId() const { NotPrefetched; }
    bool existsWeightSpectrum() const { NotImplementedROVIA; }
    casacore::Vector<double>& exposure(casacore::Vector<double>& /*expo*/) const { NotPrefetched; }
    casacore::Vector<int>& feed1(casacore::Vector<int>& ) const { NotPrefetched; }
    casacore::Vector<int>& feed2(casacore::Vector<int>& ) const { NotPrefetched; }
    //casacore::Vector<casacore::Float> feed_pa(casacore::Double ) const { NotImplementedROVIA; }
    int fieldId() const { NotPrefetched; }
    casacore::Array<bool>& flagCategory(casacore::Array<bool>& /*flagCategories*/) const { NotPrefetched; }
    casacore::Cube<float>& floatData(casacore::Cube<float>& /*fcube*/) const { NotPrefetched; }
    void getFloatDataColumn (casacore::Cube<float>& /*data*/) const { NotImplementedROVIA; }
    void getFloatDataColumn(const casacore::Slicer& /*slicer*/, casacore::Cube<float>& /*data*/) const { NotImplementedROVIA; }
    void getInterpolatedFloatDataFlagWeight() const { NotImplementedROVIA; }
    void getInterpolatedVisFlagWeight(DataColumn /*whichOne*/) const { NotImplementedROVIA; }
    int arrayId() const { NotPrefetched; }
    casacore::String fieldName() const { NotImplementedROVIA; }
    casacore::String sourceName() const { NotImplementedROVIA; }
    casacore::Cube<bool>& flag(casacore::Cube<bool>& ) const { NotPrefetched; }
    casacore::Matrix<bool>& flag(casacore::Matrix<bool>& ) const { NotPrefetched; }
    casacore::Vector<bool>& flagRow(casacore::Vector<bool>& ) const { NotPrefetched; }
    casacore::Vector<double>& frequency(casacore::Vector<double>& ) const { NotPrefetched; }
    const casacore::Cube<casacore::RigidVector<double, 2> >& getBeamOffsets() const;// { NotImplementedROVIA; }
    int getDataDescriptionId () const { NotPrefetched; }
    casacore::MEpoch getMEpoch () const { NotImplementedROVIA; }
    const casacore::MeasurementSet & getMeasurementSet() const { NotImplementedROVIA; }
    int getMeasurementSetId() const { NotImplementedROVIA; }
    int getNAntennas () const { NotImplementedROVIA; }
    casacore::Vector<float> getReceptor0Angle () { NotImplementedROVIA; }
    casacore::Vector<unsigned int> getRowIds () const { NotImplementedROVIA; }
    double hourang(double ) const { NotImplementedROVIA; }
    casacore::Vector<double>& lsrFrequency(casacore::Vector<double>& ) const { NotImplementedROVIA; }
    void lsrFrequency(const int& , casacore::Vector<double>& , bool& ) { NotImplementedROVIA; }
    const casacore::MeasurementSet& ms() const  { NotImplementedROVIA; }
    const casacore::MSColumns& msColumns() const;
    int msId() const;
    int nCorr() const { NotPrefetched; }
    int nRow() const { NotPrefetched; }
    int nRowChunk() const;
    int nSubInterval() const { NotImplementedROVIA; }
    bool newArrayId() const { NotImplementedROVIA; }
    bool newFieldId() const { NotImplementedROVIA; }
    bool newMS() const   { return msIter_p.more();}
    bool newSpectralWindow() const { NotImplementedROVIA; }
    int numberCoh() { NotPrefetched; }
    int numberDDId() { NotPrefetched; }
    int numberPol() { NotPrefetched; }
    int numberSpw();
    casacore::Vector<int>& observationId(casacore::Vector<int>& /*obsIDs*/) const { NotPrefetched; }
    casacore::Vector<float> parang(double ) const { NotImplementedROVIA; }
    const float& parang0(double ) const { NotImplementedROVIA; }
    const casacore::MDirection& phaseCenter() const { NotPrefetched; }
    int polFrame() const  { NotPrefetched; }
    casacore::Vector<int>& processorId(casacore::Vector<int>& /*procIDs*/) const { NotPrefetched; }
    int polarizationId() const { NotPrefetched; }
    const casacore::Cube<double>& receptorAngles() const; // { NotImplementedROVIA; }
    casacore::Vector<casacore::rownr_t>& rowIds(casacore::Vector<casacore::rownr_t>& ) const { NotImplementedROVIA; }
    casacore::Vector<int>& scan(casacore::Vector<int>& ) const { NotPrefetched; }
    casacore::Vector<float>& sigma(casacore::Vector<float>& ) const { NotPrefetched; }
    casacore::Matrix<float>& sigmaMat(casacore::Matrix<float>& ) const { NotPrefetched; }
    void slurp() const { NotImplementedROVIA; }
    int spectralWindow() const { NotPrefetched; }
    casacore::Vector<int>& stateId(casacore::Vector<int>& /*stateIds*/) const { NotPrefetched; }
    casacore::Vector<double>& time(casacore::Vector<double>& ) const { NotPrefetched; }
    casacore::Vector<double>& timeCentroid(casacore::Vector<double>& /*t*/) const { NotPrefetched; }
    casacore::Vector<double>& timeInterval(casacore::Vector<double>& ) const { NotPrefetched; }
    casacore::Vector<casacore::RigidVector<double,3> >& uvw(casacore::Vector<casacore::RigidVector<double,3> >& ) const { NotPrefetched; }
    casacore::Matrix<double>& uvwMat(casacore::Matrix<double>& ) const { NotPrefetched; }
    VisibilityIteratorReadImpl& velInterpolation(const casacore::String& ) { NotImplementedROVIA; }
    casacore::Cube<casacore::Complex>& visibility(casacore::Cube<casacore::Complex>& , DataColumn ) const { NotPrefetched; }
    casacore::Matrix<CStokesVector>& visibility(casacore::Matrix<CStokesVector>& , DataColumn ) const { NotPrefetched; }
    casacore::IPosition visibilityShape() const { NotImplementedROVIA; }
    casacore::Vector<float>& weight(casacore::Vector<float>& ) const { NotPrefetched; }
    casacore::Matrix<float>& weightMat(casacore::Matrix<float>& ) const { NotPrefetched; }
    casacore::Cube<float>& weightSpectrum(casacore::Cube<float>& ) const { NotPrefetched; }

    static casacore::String prefetchColumnName (int id); // for debug only

protected:

    // Use the factory method "create" instead of calling the constructor
    // directly.  This allows disabling the feature.

//    ViReadImplAsync (const casacore::MeasurementSet & ms,
//                     const PrefetchColumns & prefetchColumns,
//                     const casacore::Block<casacore::Int> & sortColumns,
//                     casacore::Double timeInterval=0,
//                     casacore::Int nReadAheadBuffers = 2);
//    ViReadImplAsync (const casacore::MeasurementSet & ms,
//                     const PrefetchColumns & prefetchColumns,
//                     const casacore::Block<casacore::Int> & sortColumns,
//                     const casacore::Bool addDefaultSortCols,
//                     casacore::Double timeInterval=0,
//                     casacore::Int nReadAheadBuffers = 2);
//
//    // Same as previous constructor, but with multiple MSs to iterate over.
//
//    ViReadImplAsync (const casacore::Block<casacore::MeasurementSet> & mss,
//                     const PrefetchColumns & prefetchColumns,
//                     const casacore::Block<casacore::Int> & sortColumns,
//                     casacore::Double timeInterval=0,
//                     casacore::Int nReadAheadBuffers = 2);


    ViReadImplAsync (const ROVisibilityIterator & rovi,
                     const PrefetchColumns & prefetchColumns,
                     int nReadAheadBuffers = -1);

    PrefetchColumns augmentPrefetchColumns (const PrefetchColumns & prefetchColumnsBase);
    void construct(const casacore::Block<casacore::MeasurementSet> & mss,
                   const PrefetchColumns & prefetchColumns,
                   const casacore::Block<int> & sortColumns,
                   const bool addDefaultSortCols,
                   double timeInterval,
                   bool writable);


    void fillVisBuffer();
    const casacore::MeasurementSet & getMs() const;
    void readComplete ();
    void saveMss (const casacore::Block<casacore::MeasurementSet> & mss);
    void saveMss (const casacore::MeasurementSet & ms);
    //void startVlat ();

private:

    asyncio::AsynchronousInterface * interface_p; // [own]
    int                              msId_p;
    PrefetchColumns                  prefetchColumns_p;
    std::stack<VisBufferAsyncWrapper *>   vbaWrapperStack_p;
    VisBufferAsync *                 visBufferAsync_p;
    asyncio::VlaData *               vlaData_p; // [use]
    asyncio::VLAT *                  vlat_p; // [use]

    void dumpPrefetchColumns () const;
    void updateMsd ();

    ViReadImplAsync (const ViReadImplAsync & MSI);
    ViReadImplAsync & operator=(const ViReadImplAsync &MSI);

}; // end class ViReadImplAsync

namespace asyncio {
    class WriteData;
} // end namespace asyncio

class ViWriteImplAsync : public VisibilityIteratorWriteImpl {

public:

    typedef casa::asyncio::PrefetchColumns PrefetchColumns;

    ViWriteImplAsync (VisibilityIterator * vi);
    ViWriteImplAsync (const PrefetchColumns & prefetchColumns,
                      const VisibilityIteratorWriteImpl & other,
                      VisibilityIterator * vi);

    ~ViWriteImplAsync ();

    VisibilityIteratorWriteImpl * clone () const;

    void putModel(const casacore::RecordInterface& rec, bool iscomponentlist=true, bool incremental=false);


    // Set/modify the flags in the data.
    // This will flag all channels in the original data that contributed to
    // the output channel in the case of channel averaging.
    // All polarizations have the same flag value.
    void setFlag(const casacore::Matrix<bool>& flag);
    // Set/modify the flags in the data.
    // This sets the flags as found in the casacore::MS, casacore::Cube(npol,nchan,nrow),
    // where nrow is the number of rows in the current iteration (given by
    // nRow()).
    void setFlag(const casacore::Cube<bool>& flag);

    void setFlagCategory (const casacore::Array<bool> & flagCategory);

    // Set/modify the flag row column; dimension casacore::Vector(nrow)
    void setFlagRow(const casacore::Vector<bool>& rowflags);
    // Set/modify the visibilities.
    // This is possibly only for a 'reference' casacore::MS which has a new DATA column.
    // The first axis of the matrix should equal the selected number of channels
    // in the original MS.
    // If the casacore::MS does not contain all polarizations, only the parallel
    // hand polarizations are used.
    void setVis(const casacore::Matrix<CStokesVector>& vis, DataColumn whichOne);
    // Set/modify the visibilities
    // This sets the data as found in the casacore::MS, casacore::Cube(npol,nchan,nrow).
    void setVis(const casacore::Cube<casacore::Complex>& vis, DataColumn whichOne);
    // Set the visibility and flags, and interpolate from velocities if needed
    void setVisAndFlag(const casacore::Cube<casacore::Complex>& vis, const casacore::Cube<bool>& flag,
                       DataColumn whichOne);
    // Set/modify the weights
    void setWeight(const casacore::Vector<float>& wt);
    // Set/modify the weightMat
    void setWeightMat(const casacore::Matrix<float>& wtmat);
    // Set/modify the weightSpectrum
    void setWeightSpectrum(const casacore::Cube<float>& wtsp);
    // Set/modify the Sigma
    void setSigma(const casacore::Vector<float>& sig);
    // Set/modify the ncorr x nrow SigmaMat.
    void setSigmaMat(const casacore::Matrix<float>& sigmat);

protected:

    ViReadImplAsync * getReadImpl();
    void queueWriteData (const asyncio::WriteData & data);

private:


}; // end class ViWriteImplAsync


typedef ViReadImplAsync ROVIA;

} // end namespace casa

#endif // ViReadImplAsync
