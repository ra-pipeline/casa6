// CASA integration checks for autocorrelation CLEAN (CAS-14781).
#include <synthesis/ImagerObjects/SDAlgorithmAutoClean.h>
#include <synthesis/ImagerObjects/SIImageStore.h>
#include <synthesis/ImagerObjects/SynthesisUtilMethods.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Utilities/Assert.h>
#include <iostream>
#include <casacore/casa/OS/Directory.h>
#include <cmath>

using namespace casa;
using namespace casacore;

class TestAutoClean : public SDAlgorithmAutoClean {
public:
    TestAutoClean(): SDAlgorithmAutoClean(0.01, 20, 0.1, 0.1, false, 1, 1, 4, 4) {}
    void run(std::shared_ptr<SIImageStore> images) {
        itsImages = images;
        initializeDeconvolver();
        Float peak=0, flux=0;
        Int count=0;
        takeOneStep(0.1, 5, 0, peak, flux, count);
        AlwaysAssertExit(count == 5 && flux > 0 && std::isfinite(peak));
        finalizeDeconvolver();
    }
};

struct TestDirectory {
    Directory directory{File::newUniqueName(".", "tAutoClean-")};
    TestDirectory() { directory.create(); }
    ~TestDirectory() { directory.removeRecursive(); }
};

int main() {
    try {
        TestDirectory workspace;
        const String imageName = workspace.directory.path().absoluteName() + "/autoclean";
        SynthesisParamsDeconv params;
        Record input;
        input.define("imagename", imageName);
        input.define("deconvolver", "autocorrelation");
        input.define("autothreshold", Double(0.02)); // Python floats become Double
        input.define("autoymask", 3); // independent of autoxmask
        params.fromRecord(input);
        AlwaysAssertExit(params.autoThreshold == Float(0.02) && params.autoYMask == 3);
        SynthesisParamsDeconv restored;
        restored.fromRecord(params.toRecord());
        AlwaysAssertExit(restored.autoYMask == 3 && restored.autoMaxiter == 100);
        Bool invalid=false;
        input.define("autogain", Double(-1));
        try { restored.fromRecord(input); } catch (const AipsError&) { invalid=true; }
        AlwaysAssertExit(invalid);

        // Each plane has independent products, which survive updates to other planes.
        auto store = std::make_shared<SIImageStore>(imageName, CoordinateUtil::defaultCoords4D(),
            IPosition(4,33,25,1,2), "", Record(), false, false);
        store->psf()->set(0);
        store->residual()->set(0);
        store->model()->set(0);
        store->mask()->set(1);
        for (Int chan=0; chan<2; ++chan) {
            auto plane = store->getSubImageStore(0,1,chan,2,0,1);
            Matrix<Float> psf(33,25,0.0f), dirty(33,25,0.0f);
            psf(16,12)=1;
            for (Int x=0; x<33; ++x)
                for (Int y=0; y<25; ++y)
                    dirty(x,y)=(chan+1)*std::exp(-0.2f*((x-16)*(x-16)+(y-12)*(y-12)));
            plane->psf()->put(psf.reform(plane->psf()->shape()));
            plane->residual()->put(dirty.reform(plane->residual()->shape()));
            TestAutoClean cleaner;
            cleaner.run(plane);
        }
        auto plane0 = store->getSubImageStore(0,1,0,2,0,1);
        Matrix<Float> before(33,25), after(33,25);
        plane0->loadmatrix(before, imageName+".cmap");
        auto plane1 = store->getSubImageStore(0,1,1,2,0,1);
        TestAutoClean cleaner;
        cleaner.run(plane1); // reuse cache on a second minor cycle
        plane0->loadmatrix(after, imageName+".cmap");
        AlwaysAssertExit(max(abs(before-after)) == 0);
        AlwaysAssertExit(max(abs(before)) > 0);
        std::cout << "Autocorrelation CLEAN integration checks passed" << std::endl;
        return 0;
    } catch (const AipsError& error) {
        std::cerr << error.getMesg() << std::endl;
        return 1;
    }
}
