// Regression checks for the LibRA autocorrelation CLEAN port (CAS-14781).
#include <synthesis/MeasurementEquations/AutoCleaner.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <cmath>
#include <iostream>

using namespace casacore;
using namespace casa;

void runClean(Int nx, Int ny, Bool hogbom, Bool automaticMask) {
    Matrix<Float> psf(nx, ny, 0.0f), dirty(nx, ny, 0.0f), model(nx, ny, 0.0f);
    psf(nx/2, ny/2) = 1.0f;
    for (Int x=0; x<nx; ++x)
        for (Int y=0; y<ny; ++y)
            dirty(x,y) = std::exp(-0.2f*((x-nx/2)*(x-nx/2)+(y-ny/2)*(y-ny/2)));
    const auto original = dirty.copy();
    AutoCleaner cleaner;
    cleaner.ignoreCenterBox(true);
    cleaner.setPsf(psf);
    cleaner.setscales();
    cleaner.setDirty(dirty);
    cleaner.setAutoControl(0.01, 20, 0.1, 0.1, hogbom, 1.0, 1.0,
                           automaticMask ? 0 : 4, automaticMask ? 0 : 4);
    if (!hogbom) {
        cleaner.initializeCorrProducts();
        cleaner.approximateBasisFunction();
        AlwaysAssertExit(max(abs(cleaner.cmap)) > 0);
    }
    cleaner.setcontrol(CleanEnums::MULTISCALE, 5, 0.1, Quantity(0.0, "Jy"));
    cleaner.startingIteration(0);
    cleaner.clean(model);
    AlwaysAssertExit(cleaner.numberIterations() == 5);
    AlwaysAssertExit(sum(model) > 0);
    AlwaysAssertExit(max(abs(cleaner.residual())) < max(abs(original)));
    for (const auto value: cleaner.residual()) AlwaysAssertExit(std::isfinite(value));
    if (!hogbom) {
        cleaner.setDirty(cleaner.residual());
        cleaner.reinitializeCorrProducts();
        cleaner.clean(model);
        for (const auto value: cleaner.residual()) AlwaysAssertExit(std::isfinite(value));
    }
}

void checkStopping() {
    Matrix<Float> psf(33,33,0.0f), dirty(33,33,0.0f), model(33,33,0.0f);
    psf(16,16)=1;
    dirty(16,16)=1;
    AutoCleaner cleaner;
    cleaner.ignoreCenterBox(true);
    cleaner.setPsf(psf);
    cleaner.setscales();
    cleaner.setDirty(dirty);
    cleaner.setAutoControl(0.01, 20, 0.1, 0.1, true, 1, 1, 0, 0);
    cleaner.setcontrol(CleanEnums::MULTISCALE, 10, 0.1, Quantity(2, "Jy"));
    cleaner.clean(model);
    AlwaysAssertExit(cleaner.numberIterations() == 0 && sum(model) == 0);
    Matrix<Float> mask(33,33,0.0f);
    cleaner.setMask(mask);
    cleaner.setcontrol(CleanEnums::MULTISCALE, 10, 0.1, Quantity(0, "Jy"));
    cleaner.clean(model);
    AlwaysAssertExit(cleaner.numberIterations() == 0 && sum(model) == 0);
}

int main() {
    try {
        checkStopping();
        runClean(33, 33, false, false);
        runClean(33, 25, false, true); // no negative autocorrelation sidelobe
        runClean(32, 24, true, true);
        std::cout << "Autocorrelation CLEAN regression checks passed" << std::endl;
        return 0;
    } catch (const AipsError& error) {
        std::cerr << error.getMesg() << std::endl;
        return 1;
    }
}
