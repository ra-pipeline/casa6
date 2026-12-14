#include <string>
#include <imageanalysis/ImageAnalysis/PixelValueManipulatorData.h>

#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Exceptions/Error.h>

using namespace casacore;
namespace casa {
PixelValueManipulatorData::SpectralType PixelValueManipulatorData::spectralType(
	const std::string& specString
) {

	std::string spec = specString;
	casacore::ToLowerCaseInPlace(spec);
	static const std::string def = "default";
	static const std::string optical = "optical velocity";
	static const std::string radio = "radio velocity";
	static const std::string wave = "wavelength";
	static const std::string air = "air wavelength";
	static const std::string rel = "relativistic velocity";
	static const std::string beta = "beta";
	ThrowIf (
		spec == "r",
		"Ambiguous, could be either radio or relativistic"
	);
	if (spec.empty() || def.starts_with(spec)) {
		return DEFAULT;
	}
	else if (optical.starts_with(spec)) {
		return OPTICAL_VELOCITY;
	}
	else if (radio.starts_with(spec)) {
		return RADIO_VELOCITY;
	}
	else if (rel.starts_with(spec) || beta.starts_with(spec)) {
		return RELATIVISTIC;
	}
	else if (wave.starts_with(spec)) {
		return WAVELENGTH;
	}
	else if (air.starts_with(spec)) {
		return AIR_WAVELENGTH;
	}
	else {
		ThrowCc(specString + "does not identify a spectral type");
	}
}

}
