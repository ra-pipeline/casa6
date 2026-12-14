#ifndef IMAGEANALYSIS_IMAGEMASKHANDLER_H
#define IMAGEANALYSIS_IMAGEMASKHANDLER_H

#include <string>

#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Containers/Block.h>
#include <imageanalysis/ImageTypedefs.h>

// #include <lattices/Lattices/LatticeExprNode.h>

#include <set>

namespace casacore {
class ImageRegion;
class LatticeExprNode;
template <class T> class  MaskedLattice;
}

namespace casa {

template <class T> class ImageMaskHandler {

    // <summary>
    // Perform various image mask operations
    // </summary>

    // <reviewed reviewer="" date="" tests="" demos="">
    // </reviewed>

    // <prerequisite>
    // </prerequisite>

    // <etymology>
    // </etymology>

    // <synopsis>
    // </synopsis>

public:
	ImageMaskHandler(SPIIT);

    ~ImageMaskHandler();

    // set default mask. Empty string means unset default mask.
    void set(const std::string& name);

    // return the default mask name
    std::string defaultMask() const;

    // delete specified masks
    void deleteMasks(const std::set<std::string>& masks);

    // rename a mask
    void rename(const std::string& oldName, const std::string& newName);

    // get all mask names
    casacore::Vector<std::string> get() const;

    // copy mask
    void copy(const std::string& currentName, const std::string& newName);

    void calcmask(
        const std::string& mask, casacore::Record& regions,
		const std::string& name, bool asdefault=true
    );

    // copy the mask from the specified lattice to the image's (default) mask. The mask
    // and the image must have the same shape.
    template <class U> void copy(const casacore::MaskedLattice<U>& mask);

private:
    const SPIIT _image;

    void _calcmask(
    	const casacore::LatticeExprNode& node,
		const std::string& name, const bool makedefault
    );

    // Make a block of regions from a Record
    static void _makeRegionBlock(
        casacore::Block<const casacore::ImageRegion*>& regions,
        const casacore::Record& Regions
    );
};

}

#ifndef AIPS_NO_TEMPLATE_SRC
#include <imageanalysis/ImageAnalysis/ImageMaskHandler.tcc>
#endif

#endif
