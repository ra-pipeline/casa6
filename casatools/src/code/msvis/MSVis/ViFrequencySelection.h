//# ViFrequencySelection.h: Step through the MeasurementEquation by visibility
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//# $Id: ViFrequencySelection.h,v 19.14 2006/02/28 04:48:58 mvoronko Exp $

#if ! defined (MSVIS_ViFrequencySelection_H_121116_1101)
#define MSVIS_ViFrequencySelection_H_121116_1101

#include <casacore/casa/aips.h>
#include <casacore/casa/BasicSL.h>
#include <casacore/casa/Arrays/Slicer.h>
#include <casacore/measures/Measures/MFrequency.h>

#include <memory>
#include <set>
#include <vector>

using std::set;
using std::vector;

namespace casacore{

class MeasurementSet;
class MSSelection;
}

namespace casa { //# NAMESPACE CASA - BEGIN


namespace vi {

///////////////////////////////////////////////////////////////////
//
//  FrequencySelection class
//
// A frequency selection is a way to select the channels of interest from the
// data in a single MeasurementSet.  The user will provide one or more selections
// for the casacore::MS; each selection effectively specify the desired channel data in a
// specified spectral window.  If the user uses the FrequencySelectionChannel
// class then the selection simply selects a range of channels.  The other derived
// class is FrequencySelectionReferential which specifies a range of frequencies
// in a specified frame of reference (e.g., LSRK).  Unlike the other first method,
// the frame-related selection will not necessarily select the same channels across
// the entire MS.
//
// The frame of reference will either be one defined in the casacore::MFrequency::Types enum
// or one of the special "frames" defined in this class.

class FrequencySelection {

public:

    typedef enum {Unknown = -11, ByChannel = -10} SpecialFrames;

    virtual ~FrequencySelection (){}

    void addCorrelationSlices (const casacore::Vector <casacore::Vector <casacore::Slice> > & slices);
    virtual FrequencySelection * clone () const = 0;
    virtual bool empty () const = 0;
    void filterByWindow (int windowId = -1) const;
    casacore::Vector <casacore::Slice> getCorrelationSlices (int polarizationId) const;
    int getFrameOfReference () const;
    virtual set<int> getSelectedWindows () const = 0;
    virtual casacore::String toString () const = 0;

    static casacore::String frameName (int referenceFrame);

//**********************************************************************
// Internal methods below this line
//**********************************************************************

protected:

    FrequencySelection (int referenceFrame)
    : filterWindowId_p (-1),
      referenceFrame_p (referenceFrame) {}
    int filterWindow() const;

private:

    casacore::Vector <casacore::Vector <casacore::Slice> > correlationSlices_p; // outer index is polarization id
    mutable int filterWindowId_p;
    int referenceFrame_p;
};

///////////////////////////////////////////////////////////////////
//
// FrequencySelectionUsingFrame class
//
// Selects sets of channels from a single MS.  The selection is created
// by specifying a sequence of frame-related frequencies in a single MS.
// By adding multiple selections, the user can select any arbitrary collecton
// of channels.  The frequencies are related to the specified frame of reference
// and the actual selected can be a function of time as the telescope moves through
// space.

class FrequencySelectionUsingFrame : public FrequencySelection {

public:

    class Element {
    public:

        Element (int spectralWindow = -1, double beginFrequency = 0,
                 double endFrequency = 0, double increment = 0)
        : beginFrequency_p (beginFrequency),
          endFrequency_p (endFrequency),
          increment_p (increment),
          spectralWindow_p (spectralWindow)
          {}

        double getBeginFrequency () const;
        double getEndFrequency () const;
		std::pair<int, int> getChannelRange (const casacore::MeasurementSet * ms) const;
        int getSpectralWindow () const;

    private:

        friend class FrequencySelectionUsingFrame;

        double beginFrequency_p;
        double endFrequency_p;
        double increment_p;
        int spectralWindow_p;
    };

    typedef std::vector<Element> Elements;
    typedef Elements::const_iterator const_iterator;

    FrequencySelectionUsingFrame (casacore::MFrequency::Types frameOfReference);

    void add (int spectralWindow, double bottomFrequency, double topFrequency);
    //void add (casacore::Int spectralWindow, double bottomFrequency, double topFrequency, double increment);
    const_iterator begin () const;
    FrequencySelection * clone () const;
    bool empty () const;
    const_iterator end () const;
    set<int> getSelectedWindows () const;
    casacore::String toString () const;
    ///This will return a map where the key is the spw and the pair is the pair (nchan, start) for that spw
	std::map<int, std::pair<int, int>  > getChannelRange (const casacore::MeasurementSet& ms) const;
        
private:

    Elements elements_p;
    mutable Elements filtered_p;
};

class SpectralWindowChannels;

///////////////////////////////////////////////////////////////////
//
// FrequencySelectionUsingChannels class
//
// Selects sets of channels from a single MS.  The selection is created
// by specifying a sequence of channels in a single MS.  By adding multiple
// selections, the user can select any arbitrary collecton of channels.
//
// The order of the "add" operations are unimportant.
//
// Imaging finds it convenient to double specify the frequency ranges, first
// using an MSSelection object and later with a series of frequency ranges.
// The intent is that only channels which match up with both criteria should
// be a part of the VisBuffer.  To accomplish this, first create a selection
// using a FrequencySelectionUsingChannels object (using method "add" with
// either an MSSelection or a channel range).  When that is complete build
// up a FrequencySelectionUsingFrequency object to represent the various
// frequency ranges desired.  Then use FrequencySelectionUsingChannels::refine
// passing in the FrequencySelectionUsingFrame object created before.  The
// refinement process will remove any of the originalchannels which are not
// within the specified frequency bands.  The refinement operation is delayed
// until the first time selection is actually used (usually after a call to
// VisibilityIterator2::origin.

class FrequencySelectionUsingChannels : public FrequencySelection {

public:

    class Element {
    public:

        Element (int spectralWindow = -1, int firstChannel = -1, int nChannels = -1, int increment = 1)
        : firstChannel_p (firstChannel),
          increment_p (increment),
          nChannels_p (nChannels),
          spectralWindow_p (spectralWindow)
        {}

        casacore::Slice getSlice () const { return casacore::Slice (firstChannel_p, nChannels_p, increment_p);}

        int firstChannel_p;
        int increment_p;
        int nChannels_p;
        int spectralWindow_p;
    };

    typedef std::vector<Element> Elements;
    typedef Elements::const_iterator const_iterator;

    FrequencySelectionUsingChannels () : FrequencySelection (ByChannel){}
    FrequencySelectionUsingChannels (const FrequencySelectionUsingChannels & other);

    void add (int spectralWindow, int firstChannel, int nChannels,
              int increment = 1);
    void add (const casacore::MSSelection & msSelection, const casacore::MeasurementSet * ms);
    void applyRefinement (std::function <casacore::Slice (int, double, double)>) const;
    const_iterator begin () const;
    FrequencySelection * clone () const;
    bool empty () const;
    const_iterator end () const;
    int getNChannels (int spectralWindowId) const;
    set<int> getSelectedWindows () const;
    void refine (const FrequencySelectionUsingFrame & frequencySelection);
    bool refinementNeeded () const;
    size_t size () const;
    casacore::String toString () const;

//**********************************************************************
// Internal methods below this line
//**********************************************************************

private:

    mutable Elements elements_p;
    mutable Elements filtered_p;
    mutable std::unique_ptr<FrequencySelectionUsingFrame> refinements_p;

//    std::pair<int, int> getChannelRange (const SpectralWindowChannels & spwChannels,
//                                         double beginFrequency, double endFrequency);

    void refineSelection (FrequencySelectionUsingChannels::Element & originalElement,
                          int firstRefiningChannel, int lastRefiningChannel) const;


};


///////////////////////////////////////////////////////////////////
//
//    FrequencySelections class
//
//    A FrequenceSelections object is a collection of FrequencySelection objects.
//    It is intended to allow the user to provide a frequency selection per
//    casacore::MS when the VisibilityIterator is sweeping multiple MSs.  All selections
//    included in the collection must have the same frame of reference; an
//    exception will be thrown when attempting to add a frame with a different
//    frame of reference.

class FrequencySelections {
public:


    FrequencySelections ();
    FrequencySelections (const FrequencySelections & other);
    ~FrequencySelections ();

    void add (const FrequencySelection & selection);
    FrequencySelections * clone () const;
    void filterToSpectralWindow (int spectralWindowId);
    const FrequencySelection & get (int msIndex) const;
    int getFrameOfReference () const;
    bool isSpectralWindowSelected (int msIndex, int spectralWindowId) const;
    int size () const;

//**********************************************************************
// Internal methods below this line
//**********************************************************************


private:

    typedef std::set<std::pair<int, int> > SelectedWindows; // pair=(msIndex,spwId)

    const FrequencySelectionUsingChannels defaultSelection_p;
    mutable int filterWindow_p;
    SelectedWindows selectedWindows_p;

    typedef std::vector<FrequencySelection *> Selections;
    Selections selections_p;
};



} // end namespace vi

} //# NAMESPACE CASA - END

#endif // ! defined (MSVIS_ViFrequencySelection_H_121116_1101)

