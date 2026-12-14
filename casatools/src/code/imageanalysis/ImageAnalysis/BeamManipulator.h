#ifndef IMAGES_BEAMMANIPULATOR_H
#define IMAGES_BEAMMANIPULATOR_H

#include <string>

#include <imageanalysis/ImageTypedefs.h>

#include <casacore/casa/Quanta/Quantum.h>

namespace casa {

template <class T> class BeamManipulator {
	// <summary>
	// Manipulate beams associated with images.
	// </summary>

	// <reviewed reviewer="" date="" tests="" demos="">
	// </reviewed>

	// <prerequisite>
	// </prerequisite>

	// <etymology>
	// Manipulates beams.
	// </etymology>

	// <synopsis>
	// Manipulate beams associated with images.
	// </synopsis>

public:

	BeamManipulator() = delete;
	
	BeamManipulator(SPIIT image);

	BeamManipulator operator=(const BeamManipulator& other) = delete;
	
	~BeamManipulator() {}

	// remove all existing beam(s)
	void remove();

	// rotate all the beams counterclockwise by the specified angle
    // prependMsgs get added to the history before the before/after beam info
    void rotate(
        const Quantity& angle
    );

    void rotate(
        const Quantity& angle, const std::vector<std::string>& prependMsgs
    );

	void set(
		const casacore::Quantity& major, const casacore::Quantity& minor,
		const casacore::Quantity& pa, const casacore::Record& rec,
	    int channel, int polarization
	);

	// set all beams in one go
	void set(const casacore::ImageBeamSet& beamSet);

	void setVerbose(bool v);

private:
	SPIIT _image;
	std::shared_ptr<casacore::LogIO> _log;

    void _setUnitIfNecessary(
        casacore::Quantity& q, const std::string& label,
        const casacore::ImageInfo& info, int channel, int polarization
    );

};
}

#ifndef AIPS_NO_TEMPLATE_SRC
#include <imageanalysis/ImageAnalysis/BeamManipulator.tcc>
#endif

#endif
