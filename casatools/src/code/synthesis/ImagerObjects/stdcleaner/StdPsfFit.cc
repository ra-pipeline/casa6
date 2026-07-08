//# StdPsfFit.cc: casacore-free 2-D Gaussian fit of a PSF main lobe
//# Copyright (C) 2026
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
//# Correspondence concerning CASA should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#
//# Faithful, casacore-free reproduction of StokesImageUtil::FitGaussianPSF and
//# AspMatrixCleaner::getPsfGaussianWidth.  See StdPsfFit.h for the derivation
//# of why fitting directly in pixel units reproduces the casacore pixel width.

#include <synthesis/ImagerObjects/stdcleaner/StdPsfFit.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace casa {
namespace stdcleaner {

namespace {

// ---------------------------------------------------------------------------
// A small row-major image view used by the fit helpers.  data[y*nx + x].
struct Img {
  const float* d;
  int nx;
  int ny;
  float at(int x, int y) const { return d[static_cast<std::size_t>(y) * nx + x]; }
};

// Locate the PSF peak (max value) and its position, mirroring
// StokesImageUtil::locatePeakPSF for a single plane.
void locatePeak(const Img& im, int& px, int& py, float& amp) {
  px = 0;
  py = 0;
  amp = im.at(0, 0);
  for (int y = 0; y < im.ny; ++y)
    for (int x = 0; x < im.nx; ++x) {
      const float v = im.at(x, y);
      if (v > amp) {
        amp = v;
        px = x;
        py = y;
      }
    }
}

// One selected fit sample: position (in the fit's coordinate units) and value.
struct Sample {
  double x;
  double y;
  double val;
};

// Faithful port of StokesImageUtil::FindNpoints: walk outward from (px,py)
// collecting the main-lobe samples above amin (never crossing a sidelobe),
// and record the bounding box (blc,trc) in pixel indices.  `delta` scales the
// recorded sample positions (casacore uses the coordinate increment; we use
// pixel units, or 1/oversampling for the resampled pass).  iflip/jflip are
// kept as running variables exactly as in casacore, so the (occasionally
// asymmetric near an edge) point set matches bit-for-bit.
void findNpoints(const Img& im, int nrow, float amin, int px, int py,
                 double deltaX, double deltaY, std::vector<Sample>& out,
                 int blc[2], int trc[2]) {
  out.clear();
  const long maxnpoints = static_cast<long>(2 * nrow + 1) * (2 * nrow + 1);
  blc[0] = im.nx - 1;
  blc[1] = im.ny - 1;
  trc[0] = 0;
  trc[1] = 0;

  int iflip = 1;
  int jflip = 1;
  bool overflow = false;
  for (int jlo = 0; jlo < 2 && !overflow; ++jlo) {
    jflip *= -1;
    for (int j = jlo; j <= nrow && !overflow; ++j) {
      const int jrow = py + j * jflip;
      for (int ilo = 0; ilo < 2 && !overflow; ++ilo) {
        iflip *= -1;
        if (jrow > (im.ny - 1) || jrow < 0) break;
        bool inlobe = im.at(px, jrow) > amin;
        for (int i = ilo; i <= nrow; ++i) {
          if (static_cast<long>(out.size()) < maxnpoints) {
            const int irow = px + i * iflip;
            if (irow > (im.nx - 1) || irow < 0) break;
            if (inlobe && im.at(irow, jrow) < amin) break;
            if (im.at(irow, jrow) > amin) {
              inlobe = true;
              Sample s;
              s.x = (irow - px) * std::fabs(deltaX);
              s.y = (jrow - py) * std::fabs(deltaY);
              s.val = im.at(irow, jrow);
              out.push_back(s);
              if (blc[0] > irow) blc[0] = irow;
              if (blc[1] > jrow) blc[1] = jrow;
              if (trc[0] < irow) trc[0] = irow;
              if (trc[1] < jrow) trc[1] = jrow;
              if (static_cast<long>(out.size()) > (maxnpoints - 1)) {
                inlobe = false;
                overflow = true;
                break;
              }
            }
          }
        }
      }
    }
  }

  // Ensure the box is square (as casacore does).
  if (blc[0] > blc[1])
    blc[0] = blc[1];
  else
    blc[1] = blc[0];
  if (trc[0] > trc[1])
    trc[1] = trc[0];
  else
    trc[0] = trc[1];
}

// --- Bicubic interpolation, ported from casacore Interpolate2D ------------
// win is a row-major (wnx x wny) window; win[y*wnx + x].
double interpLinearWin(const std::vector<double>& win, int wnx, int wny,
                       double wx, double wy) {
  int i = static_cast<int>(wx);  // truncates toward zero for wx>=0
  int j = static_cast<int>(wy);
  const int si = wnx - 1;
  const int sj = wny - 1;
  if (i == si) --i;
  if (j == sj) --j;
  if (i < 0 || j < 0 || i >= si || j >= sj) {
    // clamp (should not happen given resample range, but stay defined)
    i = std::max(0, std::min(i, si - 1));
    j = std::max(0, std::min(j, sj - 1));
  }
  const double TT = wx - i;
  const double UU = wy - j;
  auto at = [&](int x, int y) { return win[static_cast<std::size_t>(y) * wnx + x]; };
  return (1.0 - TT) * (1.0 - UU) * at(i, j) + TT * (1.0 - UU) * at(i + 1, j) +
         TT * UU * at(i + 1, j + 1) + (1.0 - TT) * UU * at(i, j + 1);
}

// Numerical Recipes 3.6 bicubic coefficient table (casacore Interpolate2D::bcucof).
void bcucof(double c[4][4], const double y[4], const double y1[4],
            const double y2[4], const double y12[4]) {
  static const double wt[16][16] = {
      {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
      {0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0},
      {-3, 0, 0, 3, 0, 0, 0, 0, -2, 0, 0, -1, 0, 0, 0, 0},
      {2, 0, 0, -2, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0},
      {0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0},
      {0, 0, 0, 0, -3, 0, 0, 3, 0, 0, 0, 0, -2, 0, 0, -1},
      {0, 0, 0, 0, 2, 0, 0, -2, 0, 0, 0, 0, 1, 0, 0, 1},
      {-3, 3, 0, 0, -2, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
      {0, 0, 0, 0, 0, 0, 0, 0, -3, 3, 0, 0, -2, -1, 0, 0},
      {9, -9, 9, -9, 6, 3, -3, -6, 6, -6, -3, 3, 4, 2, 1, 2},
      {-6, 6, -6, 6, -4, -2, 2, 4, -3, 3, 3, -3, -2, -1, -1, -2},
      {2, -2, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
      {0, 0, 0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 1, 1, 0, 0},
      {-6, 6, -6, 6, -3, -3, 3, 3, -4, 4, 2, -2, -2, -2, -1, -1},
      {4, -4, 4, -4, 2, 2, -2, -2, 2, -2, -2, 2, 1, 1, 1, 1}};
  double X[16], CL[16];
  for (int i = 0; i < 4; ++i) {
    X[i] = y[i];
    X[i + 4] = y1[i];
    X[i + 8] = y2[i];
    X[i + 12] = y12[i];
  }
  for (int i = 0; i < 16; ++i) {
    CL[i] = 0.0;
    for (int k = 0; k < 16; ++k) CL[i] += wt[i][k] * X[k];
  }
  for (int i = 0, l = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) c[i][j] = CL[l++];
}

double interpCubicWin(const std::vector<double>& win, int wnx, int wny,
                      double wx, double wy) {
  const int i = static_cast<int>(wx);
  const int j = static_cast<int>(wy);
  if (i <= 0 || i >= wnx - 2 || j <= 0 || j >= wny - 2)
    return interpLinearWin(win, wnx, wny, wx, wy);

  auto at = [&](int x, int y) { return win[static_cast<std::size_t>(y) * wnx + x]; };
  const double TT = wx - i;
  const double UU = wy - j;
  double Y[4], Y1[4], Y2[4], Y12[4], C[4][4];

  Y[0] = at(i, j);
  Y[1] = at(i + 1, j);
  Y[2] = at(i + 1, j + 1);
  Y[3] = at(i, j + 1);

  Y1[0] = at(i + 1, j) - at(i - 1, j);
  Y1[1] = at(i + 2, j) - at(i, j);
  Y1[2] = at(i + 2, j + 1) - at(i, j + 1);
  Y1[3] = at(i + 1, j + 1) - at(i - 1, j + 1);

  Y2[0] = at(i, j + 1) - at(i, j - 1);
  Y2[1] = at(i + 1, j + 1) - at(i + 1, j - 1);
  Y2[2] = at(i + 1, j + 2) - at(i + 1, j);
  Y2[3] = at(i, j + 2) - at(i, j);

  Y12[0] = at(i + 1, j + 1) + at(i - 1, j - 1) - at(i - 1, j + 1) - at(i + 1, j - 1);
  Y12[1] = at(i + 2, j + 1) + at(i, j - 1) - at(i, j + 1) - at(i + 2, j - 1);
  Y12[2] = at(i + 2, j + 2) + at(i, j) - at(i, j + 2) - at(i + 2, j);
  Y12[3] = at(i + 1, j + 2) + at(i - 1, j) - at(i - 1, j + 2) - at(i + 1, j);
  for (int k = 0; k < 4; ++k) {
    Y1[k] /= 2.0;
    Y2[k] /= 2.0;
    Y12[k] /= 4.0;
  }

  bcucof(C, Y, Y1, Y2, Y12);
  double result = 0.0;
  for (int k = 3; k >= 0; --k)
    result = TT * result + ((C[k][3] * UU + C[k][2]) * UU + C[k][1]) * UU + C[k][0];
  return result;
}

// --- Gaussian2D model (casacore Gaussian2D2 form) + LM fit -----------------
// Fixed height=1, centre=(0,0); free parameters p = {ywidth, ratio, pa}.
struct GaussModel {
  static double fwhm2int() { return 1.0 / std::sqrt(std::log(16.0)); }

  // Evaluate value and (optionally) the 3 derivatives at (X,Y).
  static double eval(double X, double Y, const double p[3], double* dwy,
                     double* dratio, double* dpa) {
    const double c = fwhm2int();
    const double wy = p[0];
    const double ratio = p[1];
    const double pa = p[2];
    const double Cpa = std::cos(pa);
    const double Spa = std::sin(pa);
    const double xnorm = X * Cpa + Y * Spa;
    const double ynorm = -X * Spa + Y * Cpa;
    const double wx = wy * ratio;
    const double xw = wx * c;
    const double yw = wy * c;
    const double xwidth2 = xw * xw;
    const double ywidth2 = yw * yw;
    const double expo = std::exp(-(xnorm * xnorm / xwidth2 + ynorm * ynorm / ywidth2));
    const double val = expo;  // height = 1
    if (dwy) {
      const double x2w = 2.0 * xnorm / xwidth2;
      const double y2w = 2.0 * ynorm / ywidth2;
      const double x2w2 = x2w * xnorm;
      const double y2w2 = y2w * ynorm;
      const double dev = expo;  // height * expo
      *dwy = dev * ((x2w2 + y2w2) / wy);
      *dratio = dev * x2w2 * wy / wx;  // = dev*x2w2/ratio
      *dpa = -dev * (x2w * ynorm - y2w * xnorm);
    }
    return val;
  }
};

// Solve a 3x3 system A x = b in place (partial pivoting).  Returns false if
// the matrix is effectively singular.
bool solve3x3(double A[3][3], const double b[3], double x[3]) {
  double M[3][4];
  for (int r = 0; r < 3; ++r) {
    for (int col = 0; col < 3; ++col) M[r][col] = A[r][col];
    M[r][3] = b[r];
  }
  for (int col = 0; col < 3; ++col) {
    int piv = col;
    for (int r = col + 1; r < 3; ++r)
      if (std::fabs(M[r][col]) > std::fabs(M[piv][col])) piv = r;
    if (std::fabs(M[piv][col]) < 1e-300) return false;
    if (piv != col)
      for (int k = 0; k < 4; ++k) std::swap(M[col][k], M[piv][k]);
    for (int r = 0; r < 3; ++r) {
      if (r == col) continue;
      const double f = M[r][col] / M[col][col];
      for (int k = col; k < 4; ++k) M[r][k] -= f * M[col][k];
    }
  }
  for (int r = 0; r < 3; ++r) x[r] = M[r][3] / M[r][r];
  return true;
}

double chiSquare(const std::vector<Sample>& pts, const double p[3]) {
  double chi2 = 0.0;
  for (const Sample& s : pts) {
    const double r = GaussModel::eval(s.x, s.y, p, nullptr, nullptr, nullptr) - s.val;
    chi2 += r * r;
  }
  return chi2;
}

// Levenberg-Marquardt fit of {ywidth, ratio, pa}.  Mirrors casacore's use of
// NonLinearFitLM (converges to the same least-squares minimum for a main-lobe
// Gaussian).  Returns true on convergence.
bool lmFit(const std::vector<Sample>& pts, double p[3]) {
  if (pts.size() < 4) return false;
  double lambda = 1e-3;
  double chi2 = chiSquare(pts, p);
  const int maxIter = 400;
  for (int iter = 0; iter < maxIter; ++iter) {
    double JtJ[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    double Jtr[3] = {0, 0, 0};
    for (const Sample& s : pts) {
      double g[3];
      const double val = GaussModel::eval(s.x, s.y, p, &g[0], &g[1], &g[2]);
      const double r = val - s.val;
      for (int a = 0; a < 3; ++a) {
        Jtr[a] += g[a] * r;
        for (int b = 0; b < 3; ++b) JtJ[a][b] += g[a] * g[b];
      }
    }

    bool stepTaken = false;
    for (int tries = 0; tries < 40; ++tries) {
      double A[3][3];
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) A[a][b] = JtJ[a][b];
      for (int a = 0; a < 3; ++a) A[a][a] += lambda * JtJ[a][a] + 1e-30;
      double dp[3];
      double rhs[3] = {-Jtr[0], -Jtr[1], -Jtr[2]};
      if (!solve3x3(A, rhs, dp)) {
        lambda *= 10.0;
        continue;
      }
      double pn[3] = {p[0] + dp[0], p[1] + dp[1], p[2] + dp[2]};
      const double chi2n = chiSquare(pts, pn);
      if (chi2n < chi2) {
        const double rel = (chi2 > 0.0) ? (chi2 - chi2n) / chi2 : 0.0;
        for (int a = 0; a < 3; ++a) p[a] = pn[a];
        chi2 = chi2n;
        lambda = std::max(lambda * 0.1, 1e-12);
        stepTaken = true;
        if (rel < 1e-10) return true;  // converged
        break;
      }
      lambda *= 10.0;
      if (lambda > 1e12) return iter > 0;  // stuck: converged iff we moved before
    }
    // No downhill step this iteration: converged only if we already moved off
    // the init params (otherwise let the caller fall back, as casacore does).
    if (!stepTaken) return iter > 0;
  }
  return true;  // hit iteration cap near the minimum
}

}  // namespace

PsfGaussianFit fitPsfGaussian(const float* psf, int nx, int ny, float psfcutoff) {
  PsfGaussianFit result;
  if (!psf || nx < 4 || ny < 4) return result;
  const Img im{psf, nx, ny};

  int px = 0, py = 0;
  float bamp = 0.0f;
  locatePeak(im, px, py, bamp);
  if (!(bamp > 1e-7f)) return result;  // "psf peak is zero"

  // Normalise a working copy by the peak (lpsf/=bamp).
  std::vector<float> lpsf(static_cast<std::size_t>(nx) * ny);
  for (std::size_t k = 0; k < lpsf.size(); ++k) lpsf[k] = psf[k] / bamp;
  const Img lim{lpsf.data(), nx, ny};

  const int npix = 20;         // nrow for the first pass
  const int expand_pixel = 5;
  const int target_npoints = 3001;

  double amin = psfcutoff;
  bool converged = false;
  double p[3] = {0.0, 0.0, 0.0};
  int kounter = 0;
  while (amin > 0.009 && !converged && kounter < 50) {
    ++kounter;

    // First point selection on the raw (normalised) PSF -> bounding box.
    std::vector<Sample> pts0;
    int blc[2], trc[2];
    findNpoints(lim, npix, static_cast<float>(amin), px, py, 1.0, 1.0, pts0, blc, trc);

    blc[0] -= expand_pixel;
    blc[1] -= expand_pixel;
    trc[0] += expand_pixel;
    trc[1] += expand_pixel;
    if (blc[0] < 0) blc[0] = 0;
    if (blc[1] < 0) blc[1] = 0;
    if (trc[0] >= nx) trc[0] = nx - 1;
    if (trc[1] >= ny) trc[1] = ny - 1;

    const int wnx = trc[0] - blc[0] + 1;
    const int wny = trc[1] - blc[1] + 1;
    if (wnx < 2 || wny < 2) {
      amin /= 1.5;
      continue;
    }

    // Extract the window (as double) for bicubic resampling.
    std::vector<double> win(static_cast<std::size_t>(wnx) * wny);
    for (int y = 0; y < wny; ++y)
      for (int x = 0; x < wnx; ++x)
        win[static_cast<std::size_t>(y) * wnx + x] = lpsf[static_cast<std::size_t>(blc[1] + y) * nx + (blc[0] + x)];

    // Match casacore exactly: integer division inside the sqrt.
    int oversampling = static_cast<int>(std::sqrt(target_npoints / (wnx * wny)));
    if (oversampling == 0) oversampling = 1;

    const int nxRe = wnx * oversampling - oversampling + 1;
    const int nyRe = wny * oversampling - oversampling + 1;
    std::vector<float> resampled(static_cast<std::size_t>(nxRe) * nyRe);
    for (int i = 0; i < nxRe; ++i)
      for (int j = 0; j < nyRe; ++j) {
        const double posx = static_cast<double>(i) / oversampling;
        const double posy = static_cast<double>(j) / oversampling;
        resampled[static_cast<std::size_t>(j) * nxRe + i] =
            static_cast<float>(interpCubicWin(win, wnx, wny, posx, posy));
      }

    // Normalise the resampled window by its max and find the peak position.
    const Img rim{resampled.data(), nxRe, nyRe};
    int mpx = 0, mpy = 0;
    float rmax = resampled[0];
    for (int y = 0; y < nyRe; ++y)
      for (int x = 0; x < nxRe; ++x) {
        const float v = resampled[static_cast<std::size_t>(y) * nxRe + x];
        if (v > rmax) {
          rmax = v;
          mpx = x;
          mpy = y;
        }
      }
    if (rmax > 0.0f)
      for (std::size_t k = 0; k < resampled.size(); ++k) resampled[k] /= rmax;

    const double resDelta = 1.0 / oversampling;
    int minLen;
    if ((trc[0] - blc[0]) > (trc[1] - blc[1]))
      minLen = trc[1] - blc[1] + 1;
    else
      minLen = trc[0] - blc[0] + 1;
    const int nrowRe = (oversampling * minLen - 1) / 2;

    std::vector<Sample> pts;
    int rblc[2], rtrc[2];
    findNpoints(rim, nrowRe, static_cast<float>(amin), mpx, mpy, resDelta, resDelta, pts,
                rblc, rtrc);

    // LM fit of the Gaussian2D form (fixed height/centre).
    p[0] = 2.5;  // ywidth init = 2.5 * |delta| (delta = 1 pixel)
    p[1] = 0.5;  // axial ratio init
    p[2] = 1.0;  // position angle init (rad)
    converged = lmFit(pts, p);
    if (!converged) amin /= 1.5;
  }

  if (!converged) return result;  // caller falls back

  // Reproduce the beam extraction: major/minor FWHM (pixels) = |ywidth| and
  // |ywidth*ratio| in some order.  The average is invariant to the order.
  const double wy = std::fabs(p[0]);
  const double ratio = std::fabs(p[1]);
  result.majorPix = std::max(wy, wy * ratio);
  result.minorPix = std::min(wy, wy * ratio);
  result.paDeg = p[2] * 180.0 / M_PI;
  result.converged = true;
  return result;
}

float fitPsfGaussianWidth(const float* psf, int nx, int ny, float psfcutoff) {
  const PsfGaussianFit fit = fitPsfGaussian(psf, nx, ny, psfcutoff);
  if (!fit.converged) {
    // Casacore's non-convergence fallback sets both axes to 2.5 pixels.
    return static_cast<float>(std::ceil(2.5));
  }
  return static_cast<float>(std::ceil((fit.majorPix + fit.minorPix) / 2.0));
}

}  // namespace stdcleaner
}  // namespace casa
