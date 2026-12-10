//# VisBuffer.h: buffer for iterating through casacore::MS in large blocks
//# Copyright (C) 1996,1997,1998,1999,2000,2002,2003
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
//# $Id: VisBuffer.h,v 19.14 2006/02/28 04:48:58 mvoronko Exp $

#ifndef VISBUFFER_ASYNC_WRAPPER_H
#define VISBUFFER_ASYNC_WRAPPER_H

#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <msvis/MSVis/StokesVector.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisBufferAsync.h>
#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/MSCalEnums.h>

namespace casa { //# NAMESPACE CASA - BEGIN

//#forward

//<summary>VisBuffers encapulsate one chunk of visibility data for processing.</summary>
//
// <use visibility=export>
//
// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="VisSet">VisSet</linkto>
//   <li> <linkto class="VisibilityIterator">VisibilityIterator</linkto>
// </prerequisite>
//
// <etymology>
// VisBuffer is a buffer for visibility data
// </etymology>
//
//<synopsis>
// This class contains 'one iteration' of the
// <linkto class="VisibilityIterator">VisibilityIterator</linkto>
// It is a modifiable
// buffer of values to which calibration and averaging can be applied.
// This allows processing of the data in larger blocks, avoiding some
// overheads for processing per visibility point or spectrum.
//
// See <linkto module="MeasurementEquations">MeasurementEquations</linkto>
// for more details on how the VisBuffer is to be used.
//</synopsis>

//<todo>
// <li> reconcile vis/visCube usage: visCube, flagCube and weightMatrix
// are currently only correct when this VisBuffer got them from a
// VisIter, operations like -=, freqAverage() are only done for
// visibility() and flag().
//</todo>
class VisBufferAsyncWrapper : public VisBufferAsync {

    friend class ViReadImplAsync;

public:
    // Create empty VisBuffer you can assign to or attach.
    VisBufferAsyncWrapper();
//    // Construct VisBuffer for a particular VisibilityIterator
//    // The buffer will remain synchronized with the iterator.
    VisBufferAsyncWrapper (ROVisibilityIterator & iter);
//
//    // Copy construct, looses synchronization with iterator: only use buffer for
//    // current iteration (or reattach).
    VisBufferAsyncWrapper (const VisBufferAsync & vb);

    // Destructor (detaches from VisIter)
    virtual ~VisBufferAsyncWrapper();

    // Assignment, loses synchronization with iterator: only use buffer for
    // current iteration (or reattach)

    virtual VisBufferAsyncWrapper & operator=(const VisBufferAsyncWrapper & vb);

    // Assignment, optionally without copying the data across; with copy=true
    // this is identical to normal assignment operator

    virtual VisBufferAsyncWrapper & assign(const VisBuffer & vb, bool copy = true);

    // subtraction: return the difference of the visibilities, flags of
    // this and other are or-ed. An exception is thrown if the number of
    // rows or channels differs, but no further checks are done.
    VisBufferAsyncWrapper & operator-=(const VisBuffer & vb);

    // Attach to a VisIter. Detaches itself first if already attached
    // to a VisIter. Will remain synchronized with iterator.
    virtual void attachToVisIter(ROVisibilityIterator & iter);
    void attachToVisIterAsync (ROVisibilityIterator & iter);
    virtual VisBuffer * clone ();
    virtual void detachFromVisIter ();

    // Invalidate the cache
    virtual void invalidate();

    // <group>
    // Access functions
    //
    virtual int & nCorr();
    int nCorr() const;

    int & nChannel();
    int nChannel() const;

    casacore::Vector<int>& channel();
    const casacore::Vector<int>& channel() const;

    bool newArrayId () const;
    bool newFieldId () const;
    bool newSpectralWindow () const;

    int & nRow();
    int nRow() const;

    casacore::Vector<int>& antenna1();
    const casacore::Vector<int>& antenna1() const;

    casacore::Vector<int>& antenna2();
    const casacore::Vector<int>& antenna2() const;

    casacore::Vector<int>& feed1();
    const casacore::Vector<int>& feed1() const;

    casacore::Vector<int>& feed2();
    const casacore::Vector<int>& feed2() const;

    // feed1_pa() and feed2_pa() return an array of parallactic angles
    // (each corresponds to the first receptor of the feed) one for each
    // row in the current buffer. In contrast, feed_pa() calculates
    // the angles for each antenna. These methods are implemented for
    // VisBuffer only to benefit from caching of the feed and antenna IDs.
    casacore::Vector<float>& feed1_pa();
    const casacore::Vector<float>& feed1_pa() const;

    casacore::Vector<float>& feed2_pa();
    const casacore::Vector<float>& feed2_pa() const;

    casacore::Vector<casacore::SquareMatrix<casacore::Complex, 2> >& CJones();
    const casacore::Vector<casacore::SquareMatrix<casacore::Complex, 2> >& CJones() const;

    // Note that feed_pa is a function instead of a cached value
    virtual casacore::Vector<float> feed_pa(double time) const;

    // direction1() and direction2() return arrays of directions where
    // the first and the second antenna/feed are pointed to. One value for
    // each row in the current buffer.
    casacore::Vector<casacore::MDirection>& direction1();
    const casacore::Vector<casacore::MDirection>& direction1()  const;

    casacore::Vector<casacore::MDirection>& direction2();
    const casacore::Vector<casacore::MDirection>& direction2()  const;


    // NOMINAL parallactic angle (feed p.a. offset NOT included)
    virtual float parang0(double time) const;
    virtual casacore::Vector<float> parang(double time) const;

    // Note that azel is a function instead of a cached value
    virtual casacore::MDirection azel0(double time) const;
    casacore::Vector<double>& azel0Vec(double time, casacore::Vector<double>& azelVec) const;
    virtual casacore::Vector<casacore::MDirection> azel(double time) const;
    casacore::Matrix<double>& azelMat(double time, casacore::Matrix<double>& azelMat) const;

    // Hour angle for specified time
    virtual double hourang(double time) const;

    int fieldId() const;

    int arrayId() const;

    int polarizationId() const;

    // Return flag for each channel & row
    casacore::Matrix<bool>& flag();
    const casacore::Matrix<bool>& flag() const;

    // Return flag for each polarization, channel and row
    casacore::Cube<bool>& flagCube();
    const casacore::Cube<bool>& flagCube() const;

    casacore::Vector<bool>& flagRow();
    const casacore::Vector<bool>& flagRow() const;

    // Return flags for each polarization, channel, category, and row.
    casacore::Array<bool>& flagCategory();
    const casacore::Array<bool>& flagCategory() const;

    casacore::Vector<int>& scan();
    const casacore::Vector<int>& scan() const;

    // scalar version for convenience, when scan known constant for
    // entire iteration/buffer.
    int scan0();

    casacore::Vector<int>& processorId();
    const casacore::Vector<int>& processorId() const;

    casacore::Vector<int>& observationId();
    const casacore::Vector<int>& observationId() const;

    casacore::Vector<int>& stateId();
    const casacore::Vector<int>& stateId() const;

    // Gets SPECTRAL_WINDOW/CHAN_FREQ (in Hz, acc. to the casacore::MS def'n v.2).
    casacore::Vector<double>& frequency();
    const casacore::Vector<double>& frequency() const;

//    casacore::Vector<casacore::Double>& lsrFrequency();
//    const casacore::Vector<casacore::Double>& lsrFrequency() const;


    //the following method is to convert the observed frequencies
    // This conversion may not be accurate for some frame
    // conversion like topo to lsr except if the spw is in the actual buffer

    virtual void lsrFrequency(const int & spw, casacore::Vector<double>& freq, bool & convert) const;

    virtual int numberCoh () const;

    casacore::MDirection & phaseCenter();
    casacore::MDirection phaseCenter() const;

    int polFrame() const;

    casacore::Vector<int>& corrType();
    const casacore::Vector<int>& corrType() const;

    casacore::Vector<float>& sigma();
    const casacore::Vector<float>& sigma() const;

    casacore::Matrix<float>& sigmaMat();
    const casacore::Matrix<float>& sigmaMat() const;

    int & spectralWindow();
    int spectralWindow() const;
    virtual int dataDescriptionId() const;
    casacore::Vector<double>& time();
    const casacore::Vector<double>& time() const;

    casacore::Vector<double>& timeCentroid();
    const casacore::Vector<double>& timeCentroid() const;

    casacore::Vector<double>& timeInterval();
    const casacore::Vector<double>& timeInterval() const;

    casacore::Vector<double>& exposure();
    const casacore::Vector<double>& exposure() const;

    casacore::Vector<casacore::RigidVector<double, 3> >& uvw();
    const casacore::Vector<casacore::RigidVector<double, 3> >& uvw() const;

    casacore::Matrix<double>& uvwMat();
    const casacore::Matrix<double>& uvwMat() const;

    casacore::Matrix<CStokesVector>& visibility();
    const casacore::Matrix<CStokesVector>& visibility() const;

    casacore::Matrix<CStokesVector>& modelVisibility();
    const casacore::Matrix<CStokesVector>& modelVisibility() const;

    casacore::Matrix<CStokesVector>& correctedVisibility();
    const casacore::Matrix<CStokesVector>& correctedVisibility() const;

    casacore::Cube<casacore::Complex>& visCube();
    const casacore::Cube<casacore::Complex>& visCube() const;

    casacore::Cube<casacore::Complex>& modelVisCube();

    casacore::Cube<casacore::Complex>& modelVisCube(const bool & matchVisCubeShape);

    const casacore::Cube<casacore::Complex>& modelVisCube() const;

    casacore::Cube<casacore::Complex>& correctedVisCube();
    const casacore::Cube<casacore::Complex>& correctedVisCube() const;

    // Return visCube(), modelVisCube(), or correctedVisCube(),
    // according to whichcol.  They throw an exception if whichcol is
    // unsupported, but note the encouraged default.
    // TODO: Optionally return DATA if whichcol is unavailable.
    casacore::Cube<casacore::Complex>& dataCube(const casacore::MS::PredefinedColumns whichcol=casacore::MS::DATA);
    const casacore::Cube<casacore::Complex>& dataCube(const casacore::MS::PredefinedColumns
                                  whichcol=casacore::MS::DATA) const;

    casacore::Cube<float>& floatDataCube();
    const casacore::Cube<float>& floatDataCube() const;

    // Returns the weights for each row averaged over the parallel hand correlations.
    casacore::Vector<float>& weight();
    const casacore::Vector<float>& weight() const;

    // Returns the nPol_p x curNumRow_p weight matrix.
    casacore::Matrix<float>& weightMat();
    const casacore::Matrix<float>& weightMat() const;

    // Is a valid WEIGHT_SPECTRUM available?
    bool existsWeightSpectrum() const;

    casacore::Cube<float>& weightSpectrum();
    const casacore::Cube<float>& weightSpectrum() const;

    const casacore::Matrix<float>& imagingWeight() const;
    casacore::Matrix<float> & imagingWeight ();

    casacore::Cube<float>& weightCube();
    //</group>

    //<group>
    // Utility functions to provide coordinate or column ranges of the
    // data in the VisBuffer. Flagging is applied before computing the ranges.
    //
    // Generic accessor to column ranges of integer type, as specified by
    // enumerations defined in class MSCalEnums. Throws an exception
    // if the enum is not for a recognized integer column.
    casacore::Vector<int> vecIntRange(const MSCalEnums::colDef & calEnum) const;

    // Antenna id. range (includes both ANTENNA1 and ANTENNA2 columns)
    casacore::Vector<int> antIdRange() const;

    // casacore::Time range
    bool timeRange(casacore::MEpoch & rTime, casacore::MVEpoch & rTimeEP, casacore::MVEpoch & rInterval) const;

    // Return the row Ids from the original ms. If the ms used is a subset of
    // another ms then rowIds() return the row ids of the original ms.
    virtual casacore::Vector<casacore::rownr_t>& rowIds();

    virtual const casacore::Vector<casacore::rownr_t>& rowIds() const;;

    //</group>

    // Frequency average the buffer (visibility() column only)
    void freqAverage();

    // Frequency average the buffer (visCube and [if present] modelVisCube)
    void freqAveCubes();

    // Average channel axis according to chanavebounds, for whichever of DATA,
    // MODEL_DATA, CORRECTED_DATA, FLOAT_DATA, FLAG, and WEIGHT_SPECTRUM are
    // present.  It will only treat the first 5 as present if they have already
    // been loaded into the buffer!
    void channelAve(const casacore::Matrix<int>& chanavebounds);

    // Average channel axis by factor.
    template<class T> void chanAveVisCube(casacore::Cube<T>& data, int nChanOut);

    // Accumulate channel axis by factor, without applying WEIGHT_SPECTRUM even
    // if it is present.
    // It is primarily intended for averaging WEIGHT_SPECTRUM itself.
    template<class T> void chanAccCube(casacore::Cube<T>& data, int nChanOut);

    // This defaults to no conceptual side effects, but usually it is more
    // efficient to let it leave weightSpectrum() in a channel averaged state.
    // restoreWeightSpectrum has no effect if !existsWeightSpectrum().
    void chanAveFlagCube(casacore::Cube<bool>& flagcube, const int nChanOut,
                         const bool restoreWeightSpectrum = true);

    // Form casacore::Stokes parameters from correlations
    //  (these are preliminary versions)
    void formStokes();
    void formStokesWeightandFlag();
    void formStokes(casacore::Cube<casacore::Complex>& vis);
    void formStokes(casacore::Cube<float>& fcube);    // Will throw up if asked to do all 4.

    // casacore::Sort/unsort the correlations, if necessary
    //  (Rudimentary handling of non-canonically sorted correlations--use with care!)
    void sortCorr();
    void unSortCorr();

    // Normalize the visCube by the modelVisCube
    //   (and optionally also divide visCube_p by its normalized amp)
    void normalize(const bool & phaseOnly = false);

    // Fill weightMat according to sigma column
    void resetWeightMat();

    // Rotate visibility phase for phase center offsets
    void phaseCenterShift(double dx, double dy);

    // Update coordinate info - useful for copied VisBuffers that need
    // to retain some state for later reference.
    // Presently this fills antenna, array, field and spectralWindow ids, time,
    // frequency and number of rows. Add more as needed.
    virtual void updateCoordInfo(const VisBuffer * vb = NULL);

    // Set the visibility to a constant, note that this only changes the buffer,
    // no values are written back to tables from here.
    virtual void setVisCube(casacore::Complex c);
    virtual void setModelVisCube(casacore::Complex c);
    virtual void setCorrectedVisCube(casacore::Complex c);

    // Set the visibility, note that this only changes the buffer,
    // no values are written back to tables from here.
    void setVisCube(const casacore::Cube<casacore::Complex>& vis);
    void setModelVisCube(const casacore::Cube<casacore::Complex>& vis);
    void setCorrectedVisCube(const casacore::Cube<casacore::Complex>& vis);

    // Like the above, but for FLOAT_DATA, keeping it as real floats.
    void setFloatDataCube(const casacore::Cube<float>& fcube);

    // Set model according to a casacore::Stokes vector
    void setModelVisCube(const casacore::Vector<float>& stokes);

    // Reference external model visibilities
    void refModelVis(const casacore::Matrix<CStokesVector>& mvis);

    // Remove scratch cols data from vb
    void removeScratchCols();

    // Access the current casacore::MSColumns object via VisIter
    virtual const casacore::MSColumns & msColumns() const;

    virtual  int numberAnt () const;



    // Get all selected spectral windows not just the one in the actual buffer
    virtual void allSelectedSpectralWindows(casacore::Vector<int>& spws, casacore::Vector<int>& nvischan);

    void allSelectedSpectralWindows(casacore::Vector<int>& spws, casacore::Vector<int>& nvischan) const;

    // Return the actual msid, useful if using multiple ms to monitor which
    // ms in the  list is being dealt with
    virtual int msId() const;

    //checked if the ms has changed since the last chunk processed
    virtual bool newMS() const;

    void wrap (VisBufferAsync * vba);

protected:

    virtual bool checkMSId();
    virtual void checkVisIter (const char * func, const char * file, int line) const;
    void copyCache (const VisBuffer & other, bool force);
    const VisImagingWeight & getImagingWeightGenerator () const;
    int getOldMsId () const;
    ROVisibilityIterator * getVisibilityIterator () const;
    VisBufferAsync * releaseVba ();

    // Create cache status accessors which relay the request to the wrapped
    // VBA.

#undef CacheStatus
#define CacheStatus(item)\
bool item ## OK () const\
{\
    if (wrappedVba_p == NULL){\
        throw casacore::AipsError ("VisBufferAsyncWrapper: No attached VBA", __FILE__, __LINE__);\
    }\
    return wrappedVba_p->item ## OK_p;\
}

    CacheStatus (antenna1);
    CacheStatus (antenna2);
    CacheStatus (arrayId);
    CacheStatus (channel);
    CacheStatus (cjones);
    CacheStatus (correctedVisCube);
    CacheStatus (correctedVisibility);
    CacheStatus (corrType);
    CacheStatus (dataDescriptionId);
    CacheStatus (direction1);
    CacheStatus (direction2);
    CacheStatus (exposure);
    CacheStatus (feed1_pa);
    CacheStatus (feed1);
    CacheStatus (feed2_pa);
    CacheStatus (feed2);
    CacheStatus (fieldId);
    CacheStatus (flagCategory);
    CacheStatus (flagCube);
    CacheStatus (flag);
    CacheStatus (flagRow);
    CacheStatus (floatDataCube);
    CacheStatus (frequency);
    CacheStatus (imagingWeight);
    CacheStatus (modelVisCube);
    CacheStatus (modelVisibility);
    CacheStatus (ms);
    CacheStatus (nChannel);
    CacheStatus (nCorr);
    CacheStatus (nRow);
    CacheStatus (observationId);
    CacheStatus (phaseCenter);
    CacheStatus (polFrame);
    CacheStatus (processorId);
    CacheStatus (rowIds);
    CacheStatus (scan);
    CacheStatus (sigmaMat);
    CacheStatus (sigma);
    CacheStatus (spectralWindow);
    CacheStatus (stateId);
    CacheStatus (timeCentroid);
    CacheStatus (timeInterval);
    CacheStatus (time);
    CacheStatus (uvwMat);
    CacheStatus (uvw);
    CacheStatus (visCube);
    CacheStatus (visibility);
    CacheStatus (weightMat);
    CacheStatus (weight);
    CacheStatus (weightSpectrum);

private:

    VisBufferAsync * wrappedVba_p;
    ROVisibilityIterator * wrappedVisIterAsync_p;

    // validate the cache
    void validate();
    void attachWrappedVb (ROVisibilityIterator * iter);

    void setAllCacheStatuses (bool status);


    bool nonCanonCorr(); // Are correlations in non-canonical order?

    // Filter index arrays for unique elements
    casacore::Vector<int> unique(const casacore::Vector<int>& indices) const;

    // +-------------------------------------------------+
    // | Cache Declarations (fillers, statuses and data) |
    // +-------------------------------------------------+
    //
    // Preferred naming convention:
    //
    // T thing () --- returns the value of thing (public method)
    // T fillThing () --- fills thing cache variable and sets thingOK_p to true (private)
    // casacore::Bool thingOK_p --- true if the value of thing is currently cached  (private)
    // T thing_p --- holds cached value of thing (if thingOK_p is true)  (private)
    //
    // Example: casacore::Vector<casacore::Int>& feed1(); casacore::Vector<casacore::Int>& fillFeed1();
    //          casacore::Bool feed1OK_P; casacore::Vector<casacore::Int> feed1_p;

    // Cache filling routines in alphabetical order
    //
    // The first line in a fill routine should be the macro CheckVisIter.  This
    // will cause an casacore::AipsError to be throw when there is no visibilty iterator
    // associated with the VisBuffer.  This is especially important because the
    // fillers may be called on a VisBufferAsync in two contexts: filling
    // where there will be a VI attached and in normal use where there is no VI
    // attached.  The filler must also set the cache status variable to true during
    // its execution.

    casacore::Vector<int>& fillAnt1();
    casacore::Vector<int>& fillAnt2();
    int & fillArrayId();
    //casacore::Matrix<casacore::Int>& fillChanAveBounds();
    casacore::Vector<int>& fillChannel();
    casacore::Vector<casacore::SquareMatrix<casacore::Complex, 2> >& fillCjones();
    casacore::Vector<int>& fillCorrType();
    virtual casacore::Vector<casacore::MDirection>& fillDirection1();
    virtual casacore::Vector<casacore::MDirection>& fillDirection2();
    casacore::Vector<double>& fillExposure();
    casacore::Vector<int>& fillFeed1();
    casacore::Vector<float>& fillFeed1_pa();
    casacore::Vector<int>& fillFeed2();
    casacore::Vector<float>& fillFeed2_pa();
    int & fillFieldId();
    casacore::Matrix<bool>& fillFlag();
    casacore::Array<bool>& fillFlagCategory();
    casacore::Cube<bool>& fillFlagCube();
    casacore::Vector<bool> & fillFlagRow();
    casacore::Cube<float>& fillFloatDataCube();
    casacore::Vector<double>& fillFreq();         // Puts SPECTRAL_WINDOW/CHAN_FREQ in frequency_p.
    //casacore::Matrix<casacore::Float>& fillImagingWeight();
    //casacore::Vector<casacore::Double>& fillLSRFreq();
    int & fillnChannel();
    int & fillnCorr();
    int & fillnRow();
    casacore::Vector<int> & fillObservationId();
    virtual casacore::MDirection & fillPhaseCenter();
    int & fillPolFrame();
    casacore::Vector<int> & fillProcessorId();
    casacore::Vector<int> & fillScan();
    casacore::Vector<float>& fillSigma();
    casacore::Matrix<float>& fillSigmaMat();
    int & fillSpW();
    casacore::Vector<int> & fillStateId();
    casacore::Vector<double>& fillTime();
    casacore::Vector<double>& fillTimeCentroid();
    casacore::Vector<double>& fillTimeInterval();
    casacore::Vector<casacore::RigidVector<double, 3> >& filluvw();
    casacore::Matrix<double>& filluvwMat();
    casacore::Matrix<CStokesVector>& fillVis(VisibilityIterator::DataColumn whichOne);
    casacore::Cube<casacore::Complex>& fillVisCube(VisibilityIterator::DataColumn whichOne);
    casacore::Vector<float>& fillWeight();
    casacore::Matrix<float>& fillWeightMat();
    casacore::Cube<float>& fillWeightSpectrum();

};

} //# NAMESPACE CASA - END

#endif
