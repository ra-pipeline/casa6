/*
 * Vbi2MsRow.h
 *
 *  Created on: Aug 22, 2013
 *      Author: jjacobs
 */

#ifndef VBI2MSROW_H_
#define VBI2MSROW_H_

#include <casacore/casa/Arrays/Array.h>
#include <msvis/MSVis/MsRows.h>

// Forward Decls

namespace casa {

namespace vi {

class VisBufferImpl2;

}

}

namespace casa {

namespace ms {

class CachedArrayBase {

public:

    CachedArrayBase () : cached_p (false) {}
    virtual ~CachedArrayBase () {}

    void clearCache () { cached_p = false;}

protected:

    bool isCached () const { return cached_p;}
    void setCached () { cached_p = true;}

private:

    bool cached_p;
};

template <typename T>
class CachedPlane : public CachedArrayBase {

public:

typedef const casacore::Cube<T> & (casa::vi::VisBufferImpl2::* Accessor) () const;

CachedPlane (Accessor accessor) : accessor_p (accessor) {}

casacore::Matrix<T> &
getCachedPlane (casa::vi::VisBufferImpl2 * vb, int row)
{
    if (! isCached()){

        //cache_p.reference ((vb ->* accessor_p)().xyPlane (row)); // replace with something more efficient
        referenceMatrix (cache_p, (vb ->* accessor_p)(), row);
        setCached ();
    }

    return cache_p;
}

private:

    static void
    referenceMatrix (casacore::Matrix<T> & cache, const casacore::Cube<T> & src, int row)
    {
        casacore::IPosition shape = src.shape ();
        shape.resize (2);

        // This is a bit sleazy but it seems to be helpful to performance.
        // Assumes contiguously stored cube.

        T * storage = const_cast <T *> (& src (casacore::IPosition (3, 0, 0, row)));

        cache.takeStorage (shape, storage, casacore::SHARE);
    }

    Accessor accessor_p;
    casacore::Matrix<T> cache_p;
};

template <typename T>
class CachedColumn : public CachedArrayBase {

public:

typedef const casacore::Matrix<T> & (casa::vi::VisBufferImpl2::* Accessor) () const;

CachedColumn (Accessor accessor) : accessor_p (accessor) {}

casacore::Vector<T> &
getCachedColumn (casa::vi::VisBufferImpl2 * vb, int row)
{
    if (! isCached()){

        referenceVector (cache_p, (vb ->* accessor_p)(), row);
        setCached ();
    }

    return cache_p;
}

private:

    static void
    referenceVector (casacore::Vector<T> & cache, const casacore::Matrix<T> & src, int row)
    {
        casacore::IPosition shape = src.shape ();
        shape.resize (1);

        // This is a bit sleazy but it seems to be helpful to performance.
        // Assumes contiguously stored cube.

        T * storage = const_cast <T *> (& src (casacore::IPosition (2, 0, row)));

        cache.takeStorage (shape, storage, casacore::SHARE);
    }

    Accessor accessor_p;
    casacore::Vector<T> cache_p;
};


class Vbi2MsRow : public MsRow {

public:

    // Constructors

    // Constructor for read-only access.
    // Attempt to write will throw exception.

    Vbi2MsRow (casacore::rownr_t row, const vi::VisBufferImpl2 * vb);

    // Constructor for read/write access

    Vbi2MsRow (casacore::rownr_t row, vi::VisBufferImpl2 * vb);

    virtual ~Vbi2MsRow () {}

    void changeRow (casacore::rownr_t row);
    void copy (Vbi2MsRow * other,
               const VisBufferComponents2 & componentsToCopy);

    int antenna1 () const;
    int antenna2 () const;
    int arrayId () const;
    int correlationType () const;
    int dataDescriptionId () const;
    int feed1 () const;
    int feed2 () const;
    int fieldId () const;
    int observationId () const;
    int rowId () const;
    int processorId () const;
    int scanNumber () const;
    int stateId () const;
    double exposure () const;
    double interval () const;
    int spectralWindow () const;
    double time () const;
    double timeCentroid () const;

    void setAntenna1 (int);
    void setAntenna2 (int);
    void setArrayId (int);
    void setCorrelationType (int);
    void setDataDescriptionId (int);
    void setFeed1 (int);
    void setFeed2 (int);
    void setFieldId (int);
    void setObservationId (int);
    void setProcessorId (int);
    void setRowId (int);
    void setScanNumber (int);
    void setStateId (int);
    void setExposure (double);
    void setInterval (double);
    void setSpectralWindow (int);
    void setTime (double);
    void setTimeCentroid (double);

    const casacore::Vector<double> uvw () const;
    const double & uvw (int i) const;
    void setUvw (const casacore::Vector<double> &);
    void setUvw (int i, const casacore::Vector<double> &);

    const casacore::Complex & corrected (int correlation, int channel) const;
    const casacore::Matrix<casacore::Complex> & corrected () const;
    casacore::Matrix<casacore::Complex> & correctedMutable ();
    void setCorrected (int correlation, int channel, const casacore::Complex & value);
    void setCorrected (const casacore::Matrix<casacore::Complex> & value);

    const casacore::Complex & model (int correlation, int channel) const;
    const casacore::Matrix<casacore::Complex> & model () const;
    casacore::Matrix<casacore::Complex> & modelMutable ();
    void setModel(int correlation, int channel, const casacore::Complex & value);
    void setModel (const casacore::Matrix<casacore::Complex> & value);

    const casacore::Complex & observed (int correlation, int channel) const;
    const casacore::Matrix<casacore::Complex> & observed () const;
    casacore::Matrix<casacore::Complex> & observedMutable ();
    void setObserved (int correlation, int channel, const casacore::Complex & value);
    void setObserved (const casacore::Matrix<casacore::Complex> & value);

    const float & singleDishData (int correlation, int channel) const;
    const casacore::Matrix<float> singleDishData () const;
    casacore::Matrix<float> singleDishDataMutable ();
    void setSingleDishData (int correlation, int channel, const float & value);
    void setSingleDishData (const casacore::Matrix<float> & value);

    float sigma (int correlation) const;
    const casacore::Vector<float> & sigma () const;
    casacore::Vector<float> & sigmaMutable () const;
    void setSigma (int correlation, float value);
    void setSigma (const casacore::Vector<float> & value);
    float weight (int correlation) const;
    const casacore::Vector<float> & weight () const;
    casacore::Vector<float> & weightMutable () const;
    void setWeight (int correlation, float value);
    void setWeight (const casacore::Vector<float> & value);
    float weightSpectrum (int correlation, int channel) const;
    void setWeightSpectrum (int correlation, int channel, float value);
    void setWeightSpectrum (const casacore::Matrix<float> & value);
    const casacore::Matrix<float> & weightSpectrum () const;
    casacore::Matrix<float> & weightSpectrumMutable () const;
    float sigmaSpectrum (int correlation, int channel) const;
    const casacore::Matrix<float> & sigmaSpectrum () const;
    casacore::Matrix<float> & sigmaSpectrumMutable () const;
    void setSigmaSpectrum (int correlation, int channel, float value);
    void setSigmaSpectrum (const casacore::Matrix<float> & value);

    bool isRowFlagged () const;
    const casacore::Matrix<bool> & flags () const;
    void setFlags (const casacore::Matrix<bool> & flags);
    bool isFlagged (int correlation, int channel) const;

    void setRowFlag (bool isFlagged);
    void setFlags (bool isFlagged, int correlation, int channel);

protected:

    template <typename T>
    void addToCachedArrays (T & cachedArray)
    {
        arrayCaches_p.push_back (& cachedArray);
    }

    void clearArrayCaches();
    casacore::Matrix<bool> & flagsMutable ();
    vi::VisBufferImpl2 * getVbi () const;

private:

    void configureArrayCaches(); // called in ctor so do not override

    mutable CachedPlane<casacore::Complex> correctedCache_p;
    mutable CachedPlane<bool> flagCache_p;
    mutable CachedPlane<casacore::Complex> modelCache_p;
    mutable CachedPlane<casacore::Complex> observedCache_p;
    mutable CachedColumn<float> sigmaCache_p;
    mutable CachedPlane<float> sigmaSpectrumCache_p;
    mutable CachedColumn<float> weightCache_p;
    mutable CachedPlane<float> weightSpectrumCache_p;

    std::vector<CachedArrayBase *> arrayCaches_p;

template <typename T, typename U>
void
copyIf (bool copyThis, Vbi2MsRow * other,
                   void (Vbi2MsRow::* setter) (T),
                   U (Vbi2MsRow::* getter) () const);

    vi::VisBufferImpl2 * vbi2_p;

};

}

} // end namespace casa


#endif /* VBI2MSROW_H_ */
