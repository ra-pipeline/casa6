//# Copyright (C) 1995,1997,1998,1999,2000,2001,2002,2003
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

#include <string>
#include <components/ComponentModels/GaussianDeconvolver.h>
#include <imageanalysis/ImageAnalysis/CasaImageBeamSet.h>

using namespace casacore;
namespace casa {

CasaImageBeamSet::CasaImageBeamSet() : ImageBeamSet() {}

CasaImageBeamSet::CasaImageBeamSet(const Matrix<GaussianBeam>& beams)
	: ImageBeamSet(beams) {}

CasaImageBeamSet::CasaImageBeamSet(const GaussianBeam& beam)
	: ImageBeamSet(beam) {}

CasaImageBeamSet::CasaImageBeamSet(
	unsigned int nchan, unsigned int nstokes, const GaussianBeam& beam
) : ImageBeamSet(nchan, nstokes, beam) {}

CasaImageBeamSet::CasaImageBeamSet(const CasaImageBeamSet& other)
	: ImageBeamSet(other) {}

CasaImageBeamSet::CasaImageBeamSet(const ImageBeamSet& other)
	: ImageBeamSet(other) {}

CasaImageBeamSet::~CasaImageBeamSet() {}

CasaImageBeamSet& CasaImageBeamSet::operator=(const CasaImageBeamSet& other) {
	ImageBeamSet::operator=(other);
	return *this;
}


const std::string& CasaImageBeamSet::className() {
	static const std::string c = "CasaImageBeamSet";
	return c;
}

GaussianBeam CasaImageBeamSet::getCommonBeam() const {
	if (empty()) {
		throw AipsError("This beam set is empty.");
	}
	const Matrix<GaussianBeam> beams = getBeams();
	if (allTrue(beams == GaussianBeam::NULL_BEAM)) {
		throw AipsError("All beams are null.");
	}
	if (allTrue(beams == beams(IPosition(2, 0)))) {
		return beams(IPosition(2, 0));
	}
	BeamIter end = beams.end();
	bool largestBeamWorks = true;
	GaussianBeam junk;
	GaussianBeam problemBeam;
	GaussianBeam maxBeam = getMaxAreaBeam();
	//Double myMajor = maxBeam.getMajor("arcsec");
	// Double myMinor = maxBeam.getMinor("arcsec");

	for (
		BeamIter iBeam = beams.begin();
		iBeam != end; iBeam++
	) {
		if (*iBeam != maxBeam && !iBeam->isNull()) {
			//myMajor = max(myMajor, iBeam->getMajor("arcsec"));
			//myMinor = max(myMinor, iBeam->getMinor("arcsec"));
			try {
				if (GaussianDeconvolver::deconvolve(junk, maxBeam, *iBeam)) {
					largestBeamWorks = false;
					problemBeam = *iBeam;
				}
			}
			catch (const AipsError& x) {
				largestBeamWorks = false;
				problemBeam = *iBeam;
			}
		}
	}
	if (largestBeamWorks) {
		return maxBeam;
	}

	// transformation 1, rotate so one of the ellipses' major axis lies
	// along the x axis. Ellipse A is _maxBeam, ellipse B is problemBeam,
	// ellipse C is our wanted ellipse

	double tB1 = problemBeam.getPA("rad", true) - maxBeam.getPA("rad", true);

	if (abs(tB1) == M_PI / 2) {
		bool maxHasMajor = maxBeam.getMajor("arcsec")
				>= problemBeam.getMajor("arcsec");
		// handle the situation of right angles explicitly because things blow up otherwise
		Quantity major =
				maxHasMajor ? maxBeam.getMajor() : problemBeam.getMajor();
		Quantity minor =
				maxHasMajor ? problemBeam.getMajor() : maxBeam.getMajor();
		Quantity pa =
				maxHasMajor ? maxBeam.getPA(true) : problemBeam.getPA(true);
		return GaussianBeam(major, minor, pa);
	}

	double aA1 = maxBeam.getMajor("arcsec");
	double bA1 = maxBeam.getMinor("arcsec");
	double aB1 = problemBeam.getMajor("arcsec");
	double bB1 = problemBeam.getMinor("arcsec");

	// transformation 2: Squeeze along the x axis and stretch along y axis so
	// ellipse A becomes a circle, preserving its area
	double aA2 = sqrt(aA1 * bA1);
	double bA2 = aA2;
	double p = aA2 / aA1;
	double q = bA2 / bA1;

	// ellipse B's parameters after transformation 2
	double aB2, bB2, tB2;

	_transformEllipseByScaling(aB2, bB2, tB2, aB1, bB1, tB1, p, q);

	// Now the enclosing transformed ellipse, C, has semi-major axis equal to aB2,
	// minor axis is aA2 == bA2, and the pa is tB2
	double aC2 = aB2;
	double bC2 = aA2;
	double tC2 = tB2;

	// Now reverse the transformations, first transforming ellipse C by shrinking the coordinate
	// system of transformation 2 yaxis and expanding its xaxis to return to transformation 1.

	double aC1, bC1, tC1;
	_transformEllipseByScaling(aC1, bC1, tC1, aC2, bC2, tC2, 1 / p, 1 / q);

	// now rotate by _maxBeam.getPA() to get the untransformed enclosing ellipse

	double aC = aC1;
	double bC = bC1;
	double tC = tC1 + maxBeam.getPA("rad", true);

	// confirm that we can indeed convolve both beams with the enclosing ellipse
	GaussianBeam newMaxBeam = GaussianBeam(Quantity(aC, "arcsec"),
			Quantity(bC, "arcsec"), Quantity(tC, "rad"));
	// CAS-14719 : Bail out rather than spin if the enclosing beam has become
	// non-finite.  Scaling an infinite aC/bC by 1.001 leaves it infinite, so
	// the GaussianBeam built in the catch handler throws again, from inside
	// the handler, which terminates the run rather than recovering.  A
	// bounded number of retries is also enough: a genuine containment
	// failure is fixed by a percent or two, not by unbounded growth.
	bool ok = false;
	int nretry = 0;
	bool gaveUp = false;
	while (!ok) {
		try {
			if (GaussianDeconvolver::deconvolve(junk, newMaxBeam, maxBeam)) {
				throw AipsError();
			}
			if (GaussianDeconvolver::deconvolve(junk, newMaxBeam, problemBeam)) {
				throw AipsError();
			}
			ok = true;
		}
		catch (const AipsError& x) {
			// deconvolution issues, increase the enclosing beam size slightly
			if (nretry >= 1000) {
				gaveUp = true;
				ok = true;
				break;
			}
			++nretry;
			aC *= 1.001;
			bC *= 1.001;
			// aC/bC are finite here, so this construction cannot throw; the
			// check keeps that true if a future change alters the arithmetic
			if (!(aC > 0.0) || !(bC > 0.0)) {
				gaveUp = true;
				ok = true;
				break;
			}
			newMaxBeam = GaussianBeam(Quantity(aC, "arcsec"),
					Quantity(bC, "arcsec"), Quantity(tC, "rad"));
		}
	}
	if (gaveUp) {
		// The enclosing beam could not be confirmed.  Returning maxBeam keeps
		// the caller's masks usable instead of failing the whole minor cycle;
		// maxBeam is in the beam set by construction, so it is a safe choice.
		LogIO os(LogOrigin("CasaImageBeamSet", "getCommonBeam", WHERE));
		os << LogIO::WARN
				<< "Could not build an enclosing beam for the common beam after "
				<< nretry << " attempts; using the maximum-area beam instead."
				<< LogIO::POST;
		return maxBeam;
	}
	// create a new beam set to run this method on, replacing _maxBeam with ellipse C

	CasaImageBeamSet newBeamSet(*this);
	Array<GaussianBeam> newBeams = beams.copy();
	newBeams(getMaxAreaBeamPosition()) = newMaxBeam;
	newBeamSet.setBeams(newBeams);

	return newBeamSet.getCommonBeam();
}

void CasaImageBeamSet::_transformEllipseByScaling(
	double& transformedMajor,
	double& transformedMinor, double& transformedPA, double major,
	double minor, double pa, double xScaleFactor, double yScaleFactor
) {
	double mycos = cos(pa);
	double mysin = sin(pa);
	double cos2 = mycos * mycos;
	double sin2 = mysin * mysin;
	double major2 = major * major;
	double minor2 = minor * minor;
	double a = cos2 / (major2) + sin2 / (minor2);
	double b = -2 * mycos * mysin * (1 / (major2) - 1 / (minor2));
	double c = sin2 / (major2) + cos2 / (minor2);

	double xs = xScaleFactor * xScaleFactor;
	double ys = yScaleFactor * yScaleFactor;

	double r = a / xs;
	double s = b * b / (4 * xs * ys);
	double t = c / ys;

	double u = r - t;
	double u2 = u * u;

	double f1 = u2 + 4 * s;
	// CAS-14719 : u == 0 means the scaled ellipse is circular, i.e. the two
	// scaled diagonal terms r and t are equal.  That is a perfectly ordinary
	// geometry, but j1/j2 below divide by 2*j1-1 = |u|/sqrt(f1), which is then
	// exactly zero, so a well-posed 0/0 is evaluated as a floating-point
	// division and yields inf/NaN.  A GaussianBeam built from that value
	// makes setMajorMinor throw, which is what kills an automask run.
	//
	// Take the analytic limit instead.  k1 and k2 are the roots
	// (r+t)/2 +- sqrt(f1)/2, so as u -> 0 they tend to
	// (r+t)/2 +- sqrt(s), and j1, j2 tend to 1/2.  The threshold is a
	// relative one because r and t are of order 1/a^2; it sits far below any
	// resolvable difference in the beams, where 2*j1-1 is 1e-8 or larger.
	double j1 = 0.5, j2 = 0.5;
	double k1, k2;
	bool degenerate = !(f1 > 0.0) || (abs(u) < 1e-14 * (abs(r) + abs(t)));
	if (degenerate) {
		k1 = 0.5 * (r + t) + sqrt(s);
		k2 = 0.5 * (r + t) - sqrt(s);
	}
	else {
		double f2 = sqrt(f1) * abs(u);

		j1 = (f2 + f1) / f1 / 2;
		j2 = (-f2 + f1) / f1 / 2;

		double denom1 = 2 * j1 - 1;
		double denom2 = 2 * j2 - 1;
		if (denom1 == 0.0 || denom2 == 0.0) {
			k1 = 0.5 * (r + t) + sqrt(s);
			k2 = 0.5 * (r + t) - sqrt(s);
		}
		else {
			k1 = (j1 * r + j1 * t - t) / denom1;
			k2 = (j2 * r + j2 * t - t) / denom2;
		}
	}

	if (!(k1 > 0.0) || !(k2 > 0.0)) {
		// Zero or negative area, so not an ellipse at all.  Fall back to the
		// unrotated circle that matches r, so the caller still gets a valid
		// beam.  Only reachable if the input ellipse was already degenerate.
		double kc = 0.5 * (r + t);
		if (!(kc > 0.0)) {
			kc = 1.0 / (major * minor);
		}
		k1 = k2 = kc;
		j1 = j2 = 1.0;
	}

	double c1 = sqrt(1 / k1);
	double c2 = sqrt(1 / k2);

	if (c1 == c2) {
		// The transformed ellipse is a circle.  Note that the semi-axis is
		// c1, not sqrt(k1): k1 is the inverse square of the semi-axis.  The
		// old sqrt(k1) agreed with c1 only when k1 happened to be 1, and was
		// otherwise wrong by a factor of k1.  This branch is now reachable,
		// because the u == 0 case above no longer divides by zero.
		transformedMajor = c1;
		transformedMinor = c1;
		transformedPA = 0;
	} else if (c1 > c2) {
		// c1 is the major axis and so j1 is the solution for the corresponding pa
		// of the transformed ellipse
		transformedMajor = c1;
		transformedMinor = c2;
		transformedPA = (pa >= 0 ? 1 : -1) * acos(sqrt(j1));
	} else {
		// c2 is the major axis and so j2 is the solution for the corresponding pa
		// of the transformed ellipse
		transformedMajor = c2;
		transformedMinor = c1;
		transformedPA = (pa >= 0 ? 1 : -1) * acos(sqrt(j2));
	}
}

}
