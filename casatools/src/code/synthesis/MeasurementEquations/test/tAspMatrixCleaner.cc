//# tAspMatrixCleaner.cc : STL-only (casacore-free) regression test for the
//# Adaptive Scale Pixel helper layer used by the ported AspMatrixCleaner.
//# Auto-registered as a CTest target when placed under
//# synthesis/MeasurementEquations/test/ (flag it C++23 in CMakeLists.txt).
//#
//# This is the PERMANENT unit test: it exercises only the STL/mdspan code
//# (AspFFT / AspArray / AspScales), with self-contained analytic checks — no
//# casacore. (The before/after-vs-casacore equivalence drivers live separately
//# under asp-migration/ and are not part of the shipped test suite.)

#include <synthesis/MeasurementEquations/AspArray.h>
#include <synthesis/MeasurementEquations/AspFFT.h>
#include <synthesis/MeasurementEquations/AspScales.h>

#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

namespace asp = casa::asp;

static int g_fail = 0;
static void check(const char* what, bool ok, double detail = 0.0) {
  std::printf("  [%-22s] %s (%.3e)\n", what, ok ? "OK" : "FAIL", detail);
  if (!ok) ++g_fail;
}

// FFT forward->inverse round trip must reproduce the input (the 1/N is on the
// inverse), for even and odd shapes.
static void testRoundTrip(std::size_t nx, std::size_t ny) {
  const std::size_t cx = asp::r2cColumns(nx);
  std::vector<float> in(nx * ny), out(nx * ny);
  std::vector<std::complex<float>> ft(cx * ny);
  for (std::size_t k = 0; k < nx * ny; ++k)
    in[k] = std::sin(0.3f * k) + 0.5f * std::cos(0.07f * k);
  asp::forwardR2C(in.data(), ft.data(), nx, ny);
  asp::inverseC2R(ft.data(), out.data(), nx, ny);
  double md = 0.0, mref = 0.0;
  for (std::size_t k = 0; k < nx * ny; ++k) {
    md = std::max(md, std::abs(double(in[k]) - double(out[k])));
    mref = std::max(mref, std::abs(double(in[k])));
  }
  char buf[48];
  std::snprintf(buf, sizeof(buf), "fft round-trip %zux%zu", nx, ny);
  check(buf, md / mref < 1e-5, md / mref);
}

// flipUnflip2D twice over EVEN dimensions is the identity (symmetric half-swap).
static void testFlipInvolutionEven() {
  const std::size_t nx = 8, ny = 6;
  std::vector<float> a(nx * ny), b;
  for (std::size_t k = 0; k < nx * ny; ++k) a[k] = float(k * 7 % 13) - 6.0f;
  b = a;
  asp::flipUnflip2D(b.data(), nx, ny);
  asp::flipUnflip2D(b.data(), nx, ny);
  double md = 0.0;
  for (std::size_t k = 0; k < nx * ny; ++k) md = std::max(md, std::abs(double(a[k] - b[k])));
  check("flip involution (even)", md == 0.0, md);
}

int main() {
  std::printf("tAspMatrixCleaner (STL-only helper regression)\n");

  for (auto s : {std::pair<std::size_t, std::size_t>{8, 8}, {7, 5}, {16, 12}, {9, 4}})
    testRoundTrip(s.first, s.second);
  testFlipInvolutionEven();

  // AspArray: minMax / minMaxMasked on known data
  {
    asp::Array2D<float> a(3, 4);  // (ny=3, nx=4)
    for (std::size_t y = 0; y < 3; ++y)
      for (std::size_t x = 0; x < 4; ++x) a(y, x) = float(int(x) - int(y));  // range -2..3
    float mn, mx; asp::Pos2 pmn, pmx;
    asp::minMax(mn, mx, pmn, pmx, a);
    check("minMax value", mn == -2.0f && mx == 3.0f, double(mx));
    check("minMax pos", pmx.x == 3 && pmx.y == 0 && pmn.x == 0 && pmn.y == 2);
  }

  // AspArray: regionAxpy aliasing add
  {
    asp::Array2D<float> dst(4, 4), src(4, 4);
    for (std::size_t k = 0; k < 16; ++k) { dst.data()[k] = 1.0f; src.data()[k] = 2.0f; }
    asp::regionAxpy(dst, asp::Box{1, 1, 2, 2}, 3.0f, src, asp::Box{0, 0, 1, 1});
    check("regionAxpy interior", dst(1, 1) == 7.0f && dst(2, 2) == 7.0f && dst(0, 0) == 1.0f,
          double(dst(1, 1)));
  }

  // AspScales: centered Gaussian has its peak at the center and positive sum
  {
    asp::Array2D<float> g(32, 32);
    asp::makeInitScaleImage(g, 4.0f);
    float mn, mx; asp::Pos2 pmn, pmx;
    asp::minMax(mn, mx, pmn, pmx, g);
    check("gauss peak centered", pmx.x == 16 && pmx.y == 16 && asp::sum(g) > 0.0f, double(asp::sum(g)));
    asp::Array2D<float> d(16, 16);
    asp::makeInitScaleImage(d, 0.0f);  // scale 0 -> unit delta at center
    check("scale0 delta", d(8, 8) == 1.0f && std::abs(asp::sum(d) - 1.0f) < 1e-6,
          double(asp::sum(d)));
  }

  std::printf("\n%s (%d failure%s)\n", g_fail == 0 ? "ALL PASS" : "FAILED",
              g_fail, g_fail == 1 ? "" : "s");
  return g_fail == 0 ? 0 : 1;
}
