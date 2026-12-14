#if ! defined (Msvis_AveragingTvi2_H_121211_1236)
#define Msvis_AveragingTvi2_H_121211_1236

#include <string>
#include <casacore/casa/aips.h>
#include <msvis/MSVis/TransformingVi2.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <msvis/MSVis/AveragingVi2Factory.h>

namespace casa {

namespace ms {

class MsRow;

};

namespace vi {

class AveragingOptions;

namespace avg {

class MsRowAvg;
class VbAvg;

}

class AveragingTvi2 : public TransformingVi2 {

public:

    AveragingTvi2 (ViImplementation2 * inputVii,
                   const AveragingParameters & averagingParameters);
    ~AveragingTvi2 ();

    // Report the the ViImplementation type
    virtual std::string ViiType() const { return std::string("TimeAve( ")+getVii()->ViiType()+" )"; };

    /////////////////////////////////////////////////////////////////////////
    //
    // Chunk/Subchunk structure in the AveragingTvi2
    //
    // The averaging interval, in seconds, is specified at construction time.
    // The interval (i.e., the size of the chunk in time) is also specified
    // at creation time; the interval must be an integer multiple of the
    // averaging interval.
    //
    // The input VI's setting must be compatible with those of the
    // AveragingTvi2.  This means that the chunk size of the input VI must
    // have the same duration as the averaging VI.  Although the input VI
    // and the averaging VI have the same duration, the averaging VI will
    // have fewer subchunks since N input subchunks will be averaged down
    // to create a single output subchunk.
    //
    // The input VI will also define the averaging boundaries by its
    // definition of a chunk.  For example, if the input VI allows data with
    // different scans to be in the same chunk, then they will potentially
    // be averaged together.
    //
    // The input VI must use the data description ID as a sort column so that
    // a chunk will only contain data from a single DDID setting.

    void originChunks (bool forceRewind = false);
    void nextChunk ();
    bool moreChunks () const;

    void origin ();
    void next ();
    bool more () const;

    void writeFlag (const casacore::Cube<bool> & flag);
    void writeFlagRow (const casacore::Vector<bool> & rowflags);

    virtual void visibilityCorrected(casacore::Cube<casacore::Complex>& vis) const;
    virtual void visibilityModel(casacore::Cube<casacore::Complex>& vis) const;
    virtual void visibilityObserved(casacore::Cube<casacore::Complex>& vis) const;
    virtual void floatData(casacore::Cube<float>& fcube) const;
    virtual void flag(casacore::Cube<bool>& flags) const;
    virtual void flagRow(casacore::Vector<bool>& rowflags) const;
    virtual void weight(casacore::Matrix<float>& wtmat) const;
    virtual void sigma(casacore::Matrix<float>& sigmat) const;
    virtual void weightSpectrum (casacore::Cube<float> & wtsp) const;
    virtual void sigmaSpectrum (casacore::Cube<float> & sigsp) const;
    virtual bool weightSpectrumExists () const;
    virtual bool sigmaSpectrumExists () const;
    virtual void exposure (casacore::Vector<double> & expo) const;
    virtual void getRowIds (casacore::Vector<casacore::rownr_t> & rowids) const;
    virtual void time (casacore::Vector<double> & t) const;
    virtual void timeInterval (casacore::Vector<double> & ti) const;
    virtual void timeCentroid (casacore::Vector<double> & t) const;
    virtual void antenna1 (casacore::Vector<int> & ant1) const;
    virtual void antenna2 (casacore::Vector<int> & ant2) const;
    virtual void uvw (casacore::Matrix<double> & uvwmat) const;

    static float weightToSigma (float weight);
    static inline float sigmaToWeight (float sigma)
    {
        return sigma > FLT_MIN ? 1.0 / (sigma * sigma) : 0.0; // bad sample
    }


    static casacore::Vector<float> average (const casacore::Matrix<float> &data, const casacore::Matrix<bool> &flags);
    static casacore::Matrix<float> average (const casacore::Cube<float> &data, const casacore::Cube<bool> &flags);

protected:

    void advanceInputVii ();
    int determineDdidToUse () const;
    bool inputExceedsTimeDistance (ms::MsRow * rowInput, avg::MsRowAvg * rowAveraged);
    bool inputExceedsUvwDistance (ms::MsRow * rowInput, avg::MsRowAvg * rowAveraged);
    void produceSubchunk ();
    void processInputSubchunk (const VisBuffer2 *);
    // casacore::Bool reachedAveragingBoundary();
    void captureIterationInfo (const VisBuffer2 * vb2);
    bool subchunksReady () const;
    void validateInputVi (ViImplementation2 *);

private:

    const double averagingInterval_p; // averaging interval in seconds
    AveragingOptions averagingOptions_p;
    AveragingParameters averagingParameters_p;
    int ddidLastUsed_p; // ddId last used to produce a subchunk.
    bool inputViiAdvanced_p; // true if input VII was advanced but data not used
    bool more_p;
    Subchunk subchunk_p;
    bool subchunkExists_p;
    avg::VbAvg * vbAvg_p;
    WeightScaling * weightScaling_p;
    // Bookkeeping required by writeFlag() and writeFlagRow()
    int startBuffer_p;
    int endBuffer_p;
};

} // end namespace vi

} // end namespace casa

#endif // ! defined (Msvis_AveragingTvi2_H_121211_1236)
