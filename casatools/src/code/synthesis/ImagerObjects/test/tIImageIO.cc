//# tIImageIO.cc: Tests for the IImageIO interface and ImagePlane struct
//#
//# Tests the casacore-free image I/O boundary introduced in Phase 2.
//# Uses an in-memory stub that implements IImageIO directly (no SIImageStore
//# required), so the test is completely casacore-free.
//#
//# These tests must pass both BEFORE and AFTER the refactoring phases.

#include <synthesis/ImagerObjects/IImageIO.h>

#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Exceptions/Error.h>

#include <cmath>
#include <iostream>
#include <vector>

using namespace casacore;
using namespace casa;

// ---------------------------------------------------------------------------
// InMemoryImageIO: a trivial IImageIO implementation that holds arrays
// in std::vector<float>.  No casacore involvement beyond the test harness.
// ---------------------------------------------------------------------------
class InMemoryImageIO : public IImageIO {
public:
    InMemoryImageIO(size_t nx, size_t ny)
        : itsNx(nx), itsNy(ny)
        , itsResidual(nx, ny)
        , itsModel(nx, ny)
        , itsPsf(nx, ny)
        , itsMask(nx, ny, 1.0f)   // mask = all ones
        , itsPixelScale(1.0f)
    {}

    ImagePlane readResidual() override { return itsResidual; }
    ImagePlane readModel()    override { return itsModel; }
    ImagePlane readPsf()      override { return itsPsf; }
    ImagePlane readMask()     override { return itsMask; }

    void writeResidual(const ImagePlane& p) override { itsResidual = p; }
    void writeModel(const ImagePlane& p)    override { itsModel = p; }

    float pixelScaleArcsec() const override { return itsPixelScale; }

    // Test helpers
    void setPixelScale(float ps) { itsPixelScale = ps; }
    const ImagePlane& residual() const { return itsResidual; }
    const ImagePlane& model()    const { return itsModel; }

private:
    size_t itsNx, itsNy;
    ImagePlane itsResidual, itsModel, itsPsf, itsMask;
    float itsPixelScale;
};

static ImagePlane makeFilledPlane(size_t nx, size_t ny, float val) {
    ImagePlane p(nx, ny);
    for (auto& x : p.data) x = val;
    return p;
}

// ---------------------------------------------------------------------------
// Test 1: ImagePlane construction and element access
// ---------------------------------------------------------------------------
static void test_image_plane_basic()
{
    std::cout << "test_image_plane_basic ... ";

    const size_t NX = 8, NY = 16;
    ImagePlane p(NX, NY);
    AlwaysAssert(p.nx() == NX, AipsError);
    AlwaysAssert(p.ny() == NY, AipsError);
    AlwaysAssert(p.size() == NX * NY, AipsError);
    AlwaysAssert(p.data.size() == NX * NY, AipsError);

    p(3, 7) = 42.0f;
    AlwaysAssert(p(3, 7) == 42.0f, AipsError);

    // default fill is zero
    AlwaysAssert(p(0, 0) == 0.0f, AipsError);

    std::cout << "PASS\n";
}

// ---------------------------------------------------------------------------
// Test 2: IImageIO read/write round-trip through InMemoryImageIO
// ---------------------------------------------------------------------------
static void test_image_io_roundtrip()
{
    std::cout << "test_image_io_roundtrip ... ";

    const size_t NX = 32, NY = 32;
    InMemoryImageIO io(NX, NY);

    // Write a known residual
    ImagePlane resIn = makeFilledPlane(NX, NY, 1.5f);
    resIn(NX/2, NY/2) = 5.0f;
    io.writeResidual(resIn);

    // Write a known model
    ImagePlane modIn = makeFilledPlane(NX, NY, 0.0f);
    modIn(NX/2, NY/2) = 1.0f;
    io.writeModel(modIn);

    // Read back
    ImagePlane resOut = io.readResidual();
    ImagePlane modOut = io.readModel();

    AlwaysAssert(resOut.nx() == NX, AipsError);
    AlwaysAssert(resOut.ny() == NY, AipsError);
    AlwaysAssert(std::abs(resOut(NX/2, NY/2) - 5.0f) < 1e-6f, AipsError);
    AlwaysAssert(std::abs(resOut(0, 0) - 1.5f) < 1e-6f, AipsError);

    AlwaysAssert(std::abs(modOut(NX/2, NY/2) - 1.0f) < 1e-6f, AipsError);
    AlwaysAssert(modOut(0, 0) == 0.0f, AipsError);

    std::cout << "PASS\n";
}

// ---------------------------------------------------------------------------
// Test 3: mask defaults to all ones
// ---------------------------------------------------------------------------
static void test_mask_default()
{
    std::cout << "test_mask_default ... ";

    InMemoryImageIO io(16, 16);
    ImagePlane mask = io.readMask();

    for (float v : mask.data)
        AlwaysAssert(v == 1.0f, AipsError);

    std::cout << "PASS\n";
}

// ---------------------------------------------------------------------------
// Test 4: pixelScaleArcsec getter
// ---------------------------------------------------------------------------
static void test_pixel_scale()
{
    std::cout << "test_pixel_scale ... ";

    InMemoryImageIO io(8, 8);
    io.setPixelScale(0.5f);
    AlwaysAssert(io.pixelScaleArcsec() == 0.5f, AipsError);

    std::cout << "PASS\n";
}

// ---------------------------------------------------------------------------
// Test 5: ImagePlane default constructor produces empty plane
// ---------------------------------------------------------------------------
static void test_default_constructor()
{
    std::cout << "test_default_constructor ... ";

    ImagePlane p;
    AlwaysAssert(p.nx() == 0, AipsError);
    AlwaysAssert(p.ny() == 0, AipsError);
    AlwaysAssert(p.data.empty(), AipsError);

    std::cout << "PASS\n";
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------
int main(int /*argc*/, char** /*argv*/)
{
    try {
        test_image_plane_basic();
        test_image_io_roundtrip();
        test_mask_default();
        test_pixel_scale();
        test_default_constructor();

        std::cout << "\ntIImageIO: all tests PASSED\n";
        return 0;
    }
    catch (const AipsError& e) {
        std::cerr << "FAILED: AipsError: " << e.getMesg() << "\n";
        return 1;
    }
    catch (const std::exception& e) {
        std::cerr << "FAILED: std::exception: " << e.what() << "\n";
        return 1;
    }
}
