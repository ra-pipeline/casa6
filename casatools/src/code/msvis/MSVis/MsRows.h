/*
 * MsRows.h
 *
 *  Created on: Feb 20, 2013
 *      Author: jjacobs
 */

#if ! defined (MsVis_MsRows_H)
#define MsVis_MsRows_H

#include <msvis/MSVis/VisBuffer2.h>
#include <vector>

namespace casa {

namespace vi{

    class VisBuffer2;
}

namespace ms {

//class MsRowAttributes {
//
//public:
//
//    MsRowAttributes (casacore::Int row, VisBuffer2 * vb)
//    : row_p (row), vb_p (vb)
//    {}
//
//    casacore::Int antenna1 () const;
//    casacore::Int antenna2 () const;
//    casacore::Int array () const;
//    casacore::Int dataDescriptionId () const;
//    casacore::Int feed1 () const;
//    casacore::Int feed2 () const;
//    casacore::Int field () const;
//    casacore::Int observation () const;
//    casacore::Int processorId () const;
//    casacore::Int scan () const;
//    casacore::Int state () const;
//
//private:
//};
//
//class MsRowCoordinates {
//
//public:
//
//    MsRowCoordinates (casacore::Int row, VisBuffer2 * vb)
//    : row_p (row), vb_p (vb)
//    {}
//
//    casacore::Double exposure () const;
//    casacore::Int fieldId () const;
//    casacore::Double interval () const;
//    casacore::Double time () const {
//        return vb_p->time() (row_p);
//    }
//    casacore::Double timeCentroid () const;
//    const casacore::Vector<casacore::Double> & uvw () const;
//
//private:
//
//    casacore::Int row_p;
//    vi::VisBuffer2 * vb_p;
//
//};
//
//class MsRowData {
//
//public:
//
//    MsRowData (casacore::Int row, VisBuffer2 * vb)
//    : row_p (row), vb_p (vb)
//    {}
//
//    const casacore::Complex & corrected (casacore::Int correlation, casacore::Int channel) const;
//    const casacore::Complex & model (casacore::Int correlation, casacore::Int channel) const;
//    const casacore::Complex & observed (casacore::Int correlation, casacore::Int channel) const
//    {
//       return vb_p->visCube () (correlation, channel, row_p);
//    }
//    const casacore::Float sigma () const;
//    const casacore::Float weight () const;
//    const casacore::Float weightSpectrum (casacore::Int correlation, casacore::Int channel) const;
//
//private:
//
//    casacore::Int row_p;
//    const vi::VisBuffer2 * vb_p;
//
//};
//
//class MsRowFlagging {
//
//public:
//
//    MsRowFlagging (casacore::Int row, VisBuffer2 * vb)
//    : row_p (row), vb_p (vb)
//    {}
//
//    casacore::Bool isFlagged () const;
//    casacore::Bool isFlagged (casacore::Int correlation, casacore::Int channel) const;
//
//    void setFlag (casacore::Bool isFlagged);
//    void setFlag (casacore::Bool isFlagged, casacore::Int correlation, casacore::Int channel);
//
//private:
//
//    casacore::Int row_p;
//    vi::VisBuffer2 * vb_p;
//};
//
//class MsRow {
//
//public:
//
//    const MsRowAttributes & attributes () const;
//    const MsRowCoordinates & coordinates () const;
//    const MsRowData & data () const;
//    const MsRowFlagging & flagging () const;
//
//protected:
//
//private:
//
//    int row_p;
//};

class MsRow {

public:

    // Constructors

    // Constructor for read-only access.
    // Attempt to write will throw exception.

    MsRow (casacore::rownr_t row, const vi::VisBuffer2 * vb);

    // Constructor for read/write access

    MsRow (casacore::rownr_t row, vi::VisBuffer2 * vb);

    virtual ~MsRow () {}

    virtual void changeRow (casacore::rownr_t row) { row_p = row;}

    virtual int antenna1 () const = 0;
    virtual int antenna2 () const = 0;
    virtual int arrayId () const = 0;
    virtual int correlationType () const = 0;
    virtual int dataDescriptionId () const = 0;
    virtual int feed1 () const = 0;
    virtual int feed2 () const = 0;
    virtual int fieldId () const = 0;
    virtual int observationId () const = 0;
    virtual int processorId () const = 0;
    virtual int scanNumber () const = 0;
    virtual int stateId () const = 0;
    virtual double exposure () const = 0;
    virtual double interval () const = 0;
    virtual int rowId () const = 0;
    virtual int spectralWindow () const = 0;
    virtual double time () const = 0;
    virtual double timeCentroid () const = 0;

    virtual void setAntenna1 (int) = 0;
    virtual void setAntenna2 (int) = 0;
    virtual void setArrayId (int) = 0;
    virtual void setCorrelationType (int) = 0;
    virtual void setDataDescriptionId (int) = 0;
    virtual void setFeed1 (int) = 0;
    virtual void setFeed2 (int) = 0;
    virtual void setFieldId (int) = 0;
    virtual void setObservationId (int) = 0;
    virtual void setProcessorId (int) = 0;
    virtual void setScanNumber (int) = 0;
    virtual void setStateId (int) = 0;
    virtual void setExposure (double) = 0;
    virtual void setInterval (double) = 0;
    virtual void setRowId (int) = 0;
    virtual void setSigma (int correlation, float value) = 0;
    virtual void setSigma (const casacore::Vector<float> &  value) = 0;
    virtual void setTime (double) = 0;
    virtual void setTimeCentroid (double) = 0;
    virtual void setWeight (int correlation, float value) = 0;
    virtual void setWeight (const casacore::Vector<float> & value) = 0;

    virtual const casacore::Vector<double> uvw () const = 0;
    virtual void setUvw (const casacore::Vector<double> &) = 0;

    virtual const casacore::Complex & corrected (int correlation, int channel) const = 0;
    virtual const casacore::Matrix<casacore::Complex> & corrected () const = 0;
    virtual void setCorrected (int correlation, int channel, const casacore::Complex & value) = 0;
    virtual void setCorrected (const casacore::Matrix<casacore::Complex> & value) = 0;

    virtual const casacore::Complex & model (int correlation, int channel) const = 0;
    virtual const casacore::Matrix<casacore::Complex> & model () const = 0;
    virtual void setModel(int correlation, int channel, const casacore::Complex & value) = 0;
    virtual void setModel (const casacore::Matrix<casacore::Complex> & value) = 0;

    virtual const casacore::Complex & observed (int correlation, int channel) const = 0;
    virtual const casacore::Matrix<casacore::Complex> & observed () const = 0;
    virtual void setObserved (int correlation, int channel, const casacore::Complex & value) = 0;
    virtual void setObserved (const casacore::Matrix<casacore::Complex> & value) = 0;

    virtual const float & singleDishData (int correlation, int channel) const = 0;
    virtual const casacore::Matrix<float> singleDishData () const = 0;
    virtual void setSingleDishData (int correlation, int channel, const float & value) = 0;
    virtual void setSingleDishData (const casacore::Matrix<float> & value) = 0;

    virtual float sigma (int correlation) const = 0;
    virtual const casacore::Vector<float> & sigma () const = 0;
    virtual float weight (int correlation) const = 0;
    virtual const casacore::Vector<float> & weight () const = 0;
    virtual float weightSpectrum (int correlation, int channel) const = 0;
    virtual const casacore::Matrix<float> & weightSpectrum () const = 0;
    virtual float sigmaSpectrum (int correlation, int channel) const = 0;
    virtual const casacore::Matrix<float> & sigmaSpectrum () const = 0;

    virtual bool isRowFlagged () const = 0;
    virtual const casacore::Matrix<bool> & flags () const = 0;
    virtual void setFlags (const casacore::Matrix<bool> &) = 0;
    virtual bool isFlagged (int correlation, int channel) const = 0;

    virtual void setRowFlag (bool isFlagged) = 0;
    virtual void setFlags (bool isFlagged, int correlation, int channel) = 0;

protected:

    bool isWritable () const;
    unsigned int row () const;
    vi::VisBuffer2 * vb () const;

private:

    MsRow (const MsRow & other); // no copying

    const bool isWritable_p;
    int row_p;
    vi::VisBuffer2 * vb_p; // [use]
};

class MsRows {

public:

    typedef std::vector<MsRow *> Rows;
    typedef Rows::const_iterator const_iterator;
    typedef Rows::iterator iterator;

    MsRows (vi::VisBuffer2 * vb);

    MsRow & operator() (int i);
    const MsRow & operator() (int i) const;

    const_iterator begin () const;
    iterator begin ();
    const_iterator end () const;
    iterator end ();
    MsRow & row (int row);
    const MsRow & row (int row) const;
    size_t size () const;

protected:

private:

    Rows rows_p;
    vi::VisBuffer2 * visBuffer_p; // [use]
};

// MsRows rows;
// casacore::Double t = rows(i).time();
// casacore::Double t = vb.time()(i)

} // end namespace ms

} // end namespace casa

#endif // ! defined (MsVis_MsRows_H)
