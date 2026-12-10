/*
 * VisibilityBufferAsync.h
 *
 *  Created on: Nov 3, 2010
 *      Author: jjacobs
 */

#ifndef VISIBILITYBUFFERASYNC_H_
#define VISIBILITYBUFFERASYNC_H_

#include <msvis/MSVis/VisBuffer.h>

namespace casa {

class ROVisibilityIteratorAsync;

namespace asyncio {
    class VlaDatum;
    class VLAT;
}

class VisBufferAsync : public VisBuffer {

    friend class Rovia_Test;
    friend class ViReadImplAsync;
    friend class VisBufferAsyncWrapper;
    friend class VisBufferAutoPtr;
    friend class asyncio::VlaDatum;
    friend class asyncio::VLAT;

public:

    //VisBufferAsync (const VisBuffer& vb);

    ~VisBufferAsync ();

    VisBufferAsync & operator= (const VisBufferAsync & other);

    virtual void allSelectedSpectralWindows(casacore::Vector<int>& spws, casacore::Vector<int>& nvischan);
    virtual VisBufferAsync & assign (const VisBuffer & vb, bool copy);
    virtual casacore::Vector<casacore::MDirection> azel(double time) const;
    virtual casacore::MDirection azel0(double time) const;
    virtual VisBuffer * clone () const;
    //virtual casacore::Int dataDescriptionId() const;
    virtual void detachFromVisIter ();
    virtual casacore::Vector<float> feed_pa(double time) const;
    virtual double hourang(double time) const;
    virtual void invalidate (); // This one is booby-trapped right now
    virtual void invalidateAsync (); // Use this one in async code
//    virtual casacore::Vector<casacore::Double> & lsrFrequency ();
//    virtual const casacore::Vector<casacore::Double> & lsrFrequency () const;
    virtual void lsrFrequency(const int& spw, casacore::Vector<double>& freq, bool& convert) const;
    virtual const casacore::MSColumns& msColumns() const;
    int msId () const;
    virtual bool newArrayId () const;
    virtual bool newFieldId () const;
    bool newMS() const;
    virtual bool newSpectralWindow () const;
    int nRowChunk() const{
      return nRowChunk_p;
    }

    int numberAnt () const;
    int numberCoh () const;
    virtual casacore::Vector<float> parang(double time) const;
    virtual float parang0(double time) const;
    virtual int polarizationId() const;
    virtual casacore::Vector<casacore::rownr_t>& rowIds(){throw(casacore::AipsError("rowIds() not implemented for VBA."));}
    virtual const casacore::Vector<casacore::rownr_t>& rowIds() const {throw(casacore::AipsError("rowIds() const not implemented for VBA."));}
    virtual void setCorrectedVisCube(casacore::Complex c);
    virtual void setCorrectedVisCube (const casacore::Cube<casacore::Complex> & vis);
    virtual void setModelVisCube(casacore::Complex c);
    virtual void setModelVisCube (const casacore::Cube<casacore::Complex> & vis);
    virtual void setModelVisCube (const casacore::Vector<float> & stokes);
    virtual void setVisCube(casacore::Complex c);
    virtual void setVisCube (const casacore::Cube<casacore::Complex>& vis);

protected:

    // The constructors are not public because creation should be performed
    // by a factory object (e.g., VisBufferAutoPtr).  The use of a factory
    // makes it possible to fine tune at run time whether a VisBuffer or a
    // VisBufferAsync is created.

    VisBufferAsync ();
    VisBufferAsync (const VisBufferAsync & other);
    VisBufferAsync (ROVisibilityIterator & iter);

    void attachToVisIter(ROVisibilityIterator & iter);
    void checkVisIter (const char * func, const char * file, int line, const char * extra = "") const;
    void clear ();
    void construct ();
    virtual void copyAsyncValues (const VisBufferAsync & other);
    virtual void copyCache (const VisBuffer & other, bool force);
    template<typename T> void copyVector (const casacore::Vector<T> & from, casacore::Vector<T> & to);
    casacore::Vector<casacore::MDirection>& fillDirection1();
    casacore::Vector<casacore::MDirection>& fillDirection2();
    void fillFrom (const VisBufferAsync & other);
    casacore::MDirection & fillPhaseCenter();
    bool getAllBeamOffsetsZero () const;
    const casacore::Vector <casacore::String> & getAntennaMounts () const;
    const casacore::Cube <casacore::RigidVector <double, 2> > & getBeamOffsets () const;
    const casacore::MeasurementSet & getMs () const;
    int getNSpw () const;
    casacore::MDirection getPhaseCenter () const;
    const casacore::Cube <double> & getReceptorAngles () const;
    void setAngleInfo (bool allBeamOffsetsZero,
                       const casacore::Vector<casacore::String> antennaMounts,
                       casacore::Cube<casacore::RigidVector<double, 2> > beamOffsets,
                       const casacore::Cube<double> & receptorAngles);
    void initializeScalars ();
    /////void setDataDescriptionId (casacore::Int id);
    void setFilling (bool isFilling);
    void setLsrInfo (const casacore::Block <int> & channelGroupNumber,
                     const casacore::Block <int> & channelIncrement,
                     const casacore::Block <int> & channelStart,
                     const casacore::Block <int> & channelWidth,
                     const casacore::MPosition & observatoryPosition,
                     const casacore::MDirection & phaseCenter,
                     bool velocitySelection);
    void setMeasurementSet (const casacore::MeasurementSet & ms);
    void setMeasurementSetId (int id, bool isNew);
    void setMEpoch (const casacore::MEpoch & mEpoch);
    void setMSD (const casacore::MSDerivedValues & msd);
    void setNAntennas (int);
    void setNCoh (int);
    void setNSpw (int);
    void setNewEntityFlags (bool newArrayId, bool newFieldId, bool newSpectralWindow);
    void setPolarizationId (int);
    void setNRowChunk (int);
    void setReceptor0Angle (const casacore::Vector<float> & receptor0Angle);
    void setRowIds (const casacore::Vector<casacore::rownr_t> & rowIds);
    void setSelectedNVisibilityChannels (const casacore::Vector<int> & nVisibilityChannels);
    void setSelectedSpectralWindows (const casacore::Vector<int> & spectralWindows);
    void setTopoFreqs (const casacore::Vector<double> & lsrFreq, const casacore::Vector<double> & selFreq_p);
    void setVisibilityShape (const casacore::IPosition & pvisibilityShape);
    void updateCoordInfo (const VisBuffer *, const bool dirDependent=true);

    static casacore::MDirection unsharedCopyDirection (const casacore::MDirection & direction);
    static void unsharedCopyDirectionVector (casacore::Vector<casacore::MDirection> & direction);
    static casacore::MEpoch unsharedCopyEpoch (const casacore::MEpoch & mEpoch);
    static casacore::MPosition unsharedCopyPosition (const casacore::MPosition & position);

private:

    bool fillAllBeamOffsetsZero ();
    casacore::Vector <casacore::String> fillAntennaMounts ();
    casacore::Cube <casacore::RigidVector <double, 2> > fillBeamOffsets ();
    casacore::Cube <double> fillReceptorAngles ();

    bool                           allBeamOffsetsZero_p;
    casacore::Vector<casacore::String>                 antennaMounts_p;
    mutable casacore::Vector<casacore::MDirection>     azelCached_p;      // mutable because it is a cached value
    mutable double                 azelCachedTime_p;  // mutable because it is a cached value
    casacore::Cube<casacore::RigidVector<double, 2> >  beamOffsets_p;
    casacore::Block<int>                     channelGroupNumber_p;
    casacore::Block<int>                     channelIncrement_p;
    casacore::Block<int>                     channelStart_p;
    casacore::Block<int>                     channelWidth_p;
    //casacore::Int                            dataDescriptionId_p;
    mutable casacore::Vector<float>          feedpaCached_p;      // mutable because it is a cached value
    mutable double                 feedpaCachedTime_p;  // mutable because it is a cached value
    bool                           isFilling_p;
    casacore::Vector<double>                 lsrFrequency_p; // calculated by getTopoFreqs if velSelection_p
    casacore::MEpoch                         mEpoch_p;
    const casacore::MeasurementSet *         measurementSet_p;  // [use]
    mutable casacore::MSColumns *          msColumns_p; // [own]
    casacore::MSDerivedValues *              msd_p; // [own]
    int                            nAntennas_p;
    int                            nCoh_p;
    bool                           newArrayId_p;
    bool                           newFieldId_p;
    bool                           newSpectralWindow_p;
    int                            nRowChunk_p;
    int                            nSpw_p;
    //const casacore::ScalarColumn<casacore::Int> *    obsMFreqTypes_p; // [use]
    casacore::MPosition                      observatoryPosition_p;
    mutable casacore::Vector<float>          parangCached_p;      // mutable because it is a cached value
    mutable double                 parangCachedTime_p;  // mutable because it is a cached value
    int                            polarizationId_p;
    casacore::Vector<float>                  receptor0Angle_p;
    casacore::Cube<double>                   receptorAngles_p;
    casacore::Vector<double>                 selFreq_p;
    casacore::Vector<int>                    selectedNVisibilityChannels_p;
    casacore::Vector<int>                    selectedSpectralWindows_p;
    bool                           velSelection_p;
    casacore::IPosition                      visibilityShape_p;
};


template<typename T>
void VisBufferAsync::copyVector (const casacore::Vector<T> & from, casacore::Vector<T> & to)
{
    // Make an independent copy of the vector.
    // N.B.: the independence is only at the top casacore::Vector level
    //       so any deep dependence is not undone

    casacore::Vector<T> tmp = from;
    to = tmp.copy();
}


} // end namespace casa


#endif /* VISIBILITYBUFFERASYNC_H_ */
