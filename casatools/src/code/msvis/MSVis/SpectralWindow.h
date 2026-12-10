/*
 * SpectralWindow.h
 *
 *  Created on: Feb 15, 2013
 *      Author: jjacobs
 */

#ifndef MSVIS_SPECTRALWINDOW_H_
#define MSVIS_SPECTRALWINDOW_H_

#include <casacore/casa/aipstype.h>
#include <casacore/casa/BasicSL.h>
#include <vector>

namespace casacore{

template<typename T> class ArrayColumn;
class MeasurementSet;
}

namespace casa {

namespace ms {

  //#warning "Needs battery of low-level tests; also needs write functionality"

class SpectralChannel {

public:

    SpectralChannel (double frequency, double width,
                     double effectiveBandwidth, double resolution)
    : effectiveBandwidth_p (effectiveBandwidth),
      frequency_p (frequency),
      resolution_p (resolution),
      width_p (width)
    {}

    double effectiveBandwidth () const;
    double frequency () const;
    double resolution () const;
    double width () const;

private:

    double effectiveBandwidth_p;
    double frequency_p;
    double resolution_p;
    double width_p;

};

class SpectralWindow {

public:

    typedef std::vector<SpectralChannel> Channels;
    typedef Channels::const_iterator const_iterator;

    SpectralWindow (const casacore::MSSpWindowColumns & columns, int spectralWindowId);

    const_iterator begin () const;
    bool empty () const;
    const_iterator end () const;
    const SpectralChannel & get (int i) const;

    int id () const;
    bool isFlagged () const;
    int frequencyGroup () const;
    casacore::String frequencyGroupName () const;
    int frequencyMeasureReference () const;
    int ifConversionChain () const;
    casacore::String name () const;
    int nChannels () const;
    int netSideband () const;
    double totalBandwidth () const;
    double referenceFrequency () const;

protected:

    void fillArrays(const casacore::MSSpWindowColumns & columns);
    casacore::Vector<double> getArray (const casacore::ArrayColumn<double> & arrayColumn);
    void fillScalars (const casacore::MSSpWindowColumns & columns);
    template<typename T>
    T getScalar (const casacore::ScalarColumn<T> & column);

private:

    Channels channels_p;
    bool flagged_p;
    int frequencyGroup_p;
    casacore::String frequencyGroupName_p;
    int frequencyMeasureReference_p;
    int id_p;
    int ifConversionChain_p;
    casacore::String name_p;
    int nChannels_p;
    int netSideband_p;
    double totalBandwidth_p;
    double referenceFrequency_p;
};

class SpectralWindows {

public:

    typedef std::vector<SpectralWindow> Windows;
    typedef Windows::const_iterator const_iterator;

    SpectralWindows (const casacore::MeasurementSet * ms);

    const_iterator begin () const;
    bool empty () const;
    const_iterator end () const;
    const SpectralWindow & get (int id) const;
    size_t size () const;

protected:

private:

    Windows windows_p;
};

} // end namespace vi

} // end namespace casa

#endif /* SPECTRALWINDOW_H_ */
