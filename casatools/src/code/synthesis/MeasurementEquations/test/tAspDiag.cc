// Minimal diagnostic: does vector<FMat> stress corrupt AspMatrixCleanerSTL::itsMask?
#include <synthesis/MeasurementEquations/AspMatrixCleanerSTL.h>
#include <iostream>

struct DiagCleaner : casa::AspMatrixCleanerSTL {
    bool maskIsNull() const { return itsMask == nullptr; }
    void* maskAddr() const { return (void*)itsMask.get(); }
};

static void check(const char* label, DiagCleaner& c) {
    std::cout << label << ": itsMask null=" << c.maskIsNull()
              << " ptr=" << c.maskAddr() << "\n";
}

int main() {
    const int N = 128;
    casa::FMat psf(N, N, 0.0f);
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i)
            psf(i,j) = std::exp(-((i-N/2.0f)*(i-N/2.0f)+(j-N/2.0f)*(j-N/2.0f))/(2*3*3));

    DiagCleaner c;
    check("after construct", c);
    c.setPsf(psf);
    check("after setPsf", c);
    c.setInitScaleXfrs(3.0f);
    check("after setInitScaleXfrs", c);

    casa::FMat mask(N, N, 1.0f);
    bool ok = c.setInitScaleMasks(mask);
    check("after setInitScaleMasks", c);
    std::cout << "setInitScaleMasks returned " << ok << "\n";
    return 0;
}
