//# ZernikeCalc.cc: Implementation for ZernikeCalc
//# Copyright (C) 1996,1997,1998,1999,2000,2002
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#include <casa/math.h>
#include <math.h>
#include <images/Images/TempImage.h>
#include <synthesis/TransformMachines/ZernikeCalc.h>
#include <casacore/scimath/Mathematics/Combinatorics.h>
#include <synthesis/TransformMachines2/Utils.h>
#include <sys/stat.h>


using namespace std;
using namespace casacore;
namespace casa {

	ZernikeCalc* ZernikeCalc::instance_p = 0;

	ZernikeCalc* ZernikeCalc::Instance(){
		if(instance_p==0){
			instance_p = new ZernikeCalc();
		}
		return instance_p;
	}


	Int ZernikeCalc::rcoeff(int m, int n, Vector< Vector<float> > *xCoords,
									Vector< Vector<float> > *yCoords, int xSize, int ySize,
									Vector< Vector<double> > *R)
	{
		// Vector< Vector<double> > rho(xSize, Vector<double>(ySize, 0));
		Vector< Vector <double> > rho(xSize);
		for (int ii=0; ii<xSize; ii++){
			rho[ii].resize(ySize);
			for (int jj=0; jj<ySize; jj++)
				rho[ii][jj]=0;
		}

		if (abs(n-m) % 2) {
			return 0;
		}

		// int cx, cy;
		// cx = xSize/2;
		// cy = ySize/2;

		for (int ii = 0; ii < xSize; ii++) {
			for(int jj = 0; jj < ySize; jj++) {
				rho[ii][jj] = sqrt(pow((*xCoords)[ii][jj],2) + pow((*yCoords)[ii][jj], 2));
			}
		}

		// for (int ii = 0; ii < xSize; ii++) {
		//   for(int jj = 0; jj < ySize; jj++) {
		//      if (sqrt(pow((ii-cx),2)+ pow((jj-cy),2)) > cx) {
		//         rho[ii][jj] = 0;
		//      }
		//   }
		// }

		int lim = (int)((n-m)/2) + 1;
		double num = 0, den = 0, num2 = 0;

		for(int ll = 0; ll < lim; ll++) {
			den = boost::math::factorial<double>(ll) * boost::math::factorial<double>((n+m)/2-ll) * boost::math::factorial<double>((n-m)/2-ll);
			num2 = pow(-1.0, (double)ll) * boost::math::factorial<double>(n-ll);
			//den = boost::math::factorial<double>(ll) * boost::math::factorial<double>(((n+m)/2)-ll) * \
			//	boost::math::factorial<double>(((n-m)/2)-ll);
			//num2 = pow(-1.0,(double)ll) * boost::math::factorial<double>(n-ll); // num2 here is to reduce the compute within the i-j loop below
			for (int ii = 0; ii < xSize; ii++) {
				for(int jj = 0; jj < ySize; jj++) {
					num = pow(rho[ii][jj], (double)(n-(2*ll))) * num2;
					(*R)[ii][jj] += num/den;
				}
			}
		}

		return 0;
	}




	Int ZernikeCalc::zernikeTerm(Vector<int> *m, Vector<int> *n, Vector<double> *ampR, Vector<double> *ampI,
										  Vector< Vector<float> > *xCoords, Vector< Vector<float> > *yCoords, int xSize, int ySize,
										  Vector< Vector<Complex> > *zTerm)
	{

		Vector<Vector<double>> phi;
		// Use terms with N < 3 to identify aperture cutoff
		Vector<Vector<double>> lowOrderZern;
		phi.resize(xSize);
		lowOrderZern.resize(xSize);

		for (int ii = 0; ii < xSize; ii++) {
			phi[ii].resize(ySize);
			lowOrderZern[ii].resize(ySize);
			for(int jj = 0; jj < ySize; jj++) {
				phi[ii][jj] = atan2((*yCoords)[ii][jj], (*xCoords)[ii][jj]);
				(*zTerm)[ii][jj] = 0;
				lowOrderZern[ii][jj] = 0;
			}
		}

		uint nZern = ampR->size();

		double maxR = 0, maxI = 0;
		for (uint tt = 0; tt < nZern; tt++) {
			if ((*ampR)[tt] > maxR)
				maxR = (*ampR)[tt];

			if ((*ampI)[tt] > maxI)
				maxI = (*ampI)[tt];
		}

		for (uint tt = 0; tt < nZern; tt++) {
			(*ampR)[tt] /= maxR;
			(*ampI)[tt] /= maxI;
		}

		for(uint tt = 0; tt < nZern; tt++) {

			Vector<Vector<double>> R;
			R.resize(xSize);
			for (int ii = 0; ii < xSize; ii++){
				R[ii].resize(ySize);
				for (int jj =0; jj < ySize; jj++)
					R[ii][jj]=0;
			}

			if (((*n)[tt]-(*m)[tt]) % 2 != 0)
				continue;

			int fac = 1;
			if ((*n)[tt] % 2 == 0) {
				if ((*n)[tt] != 0) {
					fac = -1;
				}
			}

			int M;
			if ((*m)[tt] < 0) {
				M = -(*m)[tt];
			}
			else {
				M = (*m)[tt];
			}

			rcoeff(M, (*n)[tt], xCoords, yCoords, xSize, ySize, &R);

			double tmpzern;

			for (int ii = 0; ii < xSize; ii++) {
				for(int jj = 0; jj < ySize; jj++) {
					if (R[ii][jj] == 0)
						continue;

					if ((*m)[tt] > 0){
						tmpzern = fac * R[ii][jj] * cos((*m)[tt]*phi[ii][jj]);
					}
					else if ((*m)[tt] < 0){
						tmpzern = fac * R[ii][jj] * sin(-(*m)[tt]*phi[ii][jj]);
					}
					else {
						tmpzern = fac * R[ii][jj];
					}

					(*zTerm)[ii][jj] += Complex((*ampR)[tt]*tmpzern, (*ampI)[tt]*tmpzern);

					if (((*m)[tt] == 0) and ((*n)[tt] <= 3)) {
						lowOrderZern[ii][jj] += sqrt(pow((*ampR)[tt]*tmpzern, 2) + pow((*ampI)[tt]*tmpzern,2));
					}

					//if (sqrt(pow((ii-cx),2)+ pow((jj-cy),2)) >= 0.60*cx) { // the 0.60 is an scaling fix this
					//	(*zTerm)[ii][jj] = Complex(0,0);
					//}
				}
			}
		}

		// Find the natural null in the aperture and trim there
		nullAperture(&lowOrderZern, xSize, ySize, zTerm);

		return 0;
	}


	Int ZernikeCalc::nullAperture(Vector< Vector<double> > *lowOrderZern, int xSize, int ySize, Vector< Vector<Complex> > *zTerm)
	{
		// Calculate first radius where value drops below 6% of peak and null after that

		int cx = xSize/2;
		int cy = ySize/2;

		int minRadX = 0;
		float diff = 1e6; // Find point closest to zero and null from there
		int minRad = 0;

		/*
		Vector<double> diffs;
		diffs.resize(xSize-1);
		fill(diffs.begin(), diffs.end(), 0);

		// Find the location on either side of the centre where the slope turns over
		//for(int ii = 0; ii < xSize; ii++){
		//	diffs[ii].resize(ySize);
		//}

		for(int ii = 1; ii < xSize-1; ii++){
			diffs[ii-1] = fabs((*lowOrderZern)[ii][cy] - (*lowOrderZern)[ii-1][cy]);
			cout << diffs[ii-1] << endl;
			//for(int jj = 1; jj < ySize; jj++){
			//	diffs[ii][jj] = (*lowOrderZern)[ii][jj] - (*lowOrderZern)[ii-1][jj-1];
			//}
		}
		*/


		for(int ii = 1; ii < cx; ii++) {
			double abs1 = fabs((*lowOrderZern)[cx-ii][cy]);
			double abs2 = fabs((*lowOrderZern)[cx-(ii-1)][cy]);

			//cout << "Abs1 " << abs1 << " Abs2 " << abs2 << endl;
			//cout << "ii " << ii << endl;

			if (abs2 < abs1){
				minRad = ii-1;
				break;
			}
				
			abs1 = fabs((*lowOrderZern)[cx+ii][cy]);
			abs2 = fabs((*lowOrderZern)[cx+(ii-1)][cy]);

			//cout << "Abs1 " << abs1 << " Abs2 " << abs2 << endl;
			//cout << "ii " << ii << endl;

			if (abs2 < abs1){
				minRad = ii-1;
				break;
			}
		}

		//for(int ii = 0; ii < cx; ii++) {
		//	double diffneg = fabs((*lowOrderZern)[cx-ii][cy]);
		//	double diffpos = fabs((*lowOrderZern)[cx+ii][cy]);

		//	if(((diffneg <= diff) and (diffneg != 0)) or ((diffpos <= diff) and (diffpos != 0))){
		//		diff = min(diffneg, diffpos);
		//		minRadX = ii;
		//	}
		//}

		// Although the pixels along X and Y don't have any phase-blowups,
		// typically the pixels along the circumference at a radius of minRad
		// do have bad phases, so reduce minRad by one to get these as well.
		//minRad = minRadX;

		cout << "xSize " << xSize << endl;
		cout << "ySize " << ySize << endl;
		cout << "minRad " << minRad << endl;

		for(int ii = 0; ii < xSize; ii++){
			for(int jj = 0; jj < ySize; jj++) {
				if (sqrt((pow((ii-cx),2)+pow((jj-cy),2))) >= minRad)
					(*zTerm)[ii][jj] = 0;
			}
		}

		return minRad;
	}



	Int ZernikeCalc::fillAperture(Vector<double> *ampR, Vector<double> *ampI,
											Vector<int> *m, Vector<int> *n, Vector< Vector<float> > *xCoords,
											Vector< Vector<float> > *yCoords, const int xSize, const int ySize,
											ApertureCalcParams *ap)
	{

		IPosition shape(ap->aperture->shape());
		Array<Complex> tmpImg(shape);
		ap->aperture->get(&tmpImg);

		Vector< Vector <Complex> > zTerm;
		zTerm.resize(xSize);
		for (int ii = 0; ii<xSize; ii++){
			zTerm[ii].resize(ySize);
			for (int jj = 0; jj<ySize; jj++)
				zTerm[ii][jj]=0;
		}


		if ((ampR->size() != m->size()) && (m->size() != n->size())) {
			throw length_error("amp, m, and n vectors should be identical length");
		}

		zernikeTerm(m, n, ampR, ampI, xCoords, yCoords, xSize, ySize, &zTerm);

		// Null aperture and get normalized, fractional radius of nulling
		// to scale ap->dx and ap->dy
		//nullAperture(m, n, ampR, ampI, xCoords, yCoords, xSize, ySize, &zTerm);

		for(int ii=0; ii < shape(3); ii++) {
			for(int ij=0; ij < shape(2); ij++) {
				for(int ik=(ap->ny-ySize)/2; ik < (ap->ny + ySize)/2; ik++) {
					for(int il=(ap->nx-xSize)/2; il < (ap->nx + xSize)/2; il++) {
						int zk = ik - (ap->ny-ySize)/2;
						int zl = il - (ap->nx-xSize)/2;

						tmpImg[ii][ij][ik][il] =  tmpImg[ii][ij][ik][il]  + zTerm[zk][zl];
					}
				}
			}
		}
		
		//ap->dx /= 0.7;
		//ap->dy /= 0.7;

		ap->aperture->put(tmpImg);

		return 0;
	}


	Int ZernikeCalc::computePixelValuesZ(int nx, int ny,
													 Vector< Vector<float> > *xCoords, Vector< Vector<float> > *yCoords)
	{
		float dx, dy;

		// 2 is the total interval across which the Zernike is defined,
		// i.e., from (-1, 1).
		dx = 2./nx;
		dy = 2./ny;

		// This effectively replicates numpy.meshgrid
		for(int xx = 0; xx < nx; xx++) {
			for(int yy = 0; yy < ny; yy++){

				(*xCoords)[xx][yy] = -1 + xx*dx;
				(*yCoords)[xx][yy] = -1 + yy*dy;
			}
		}

		return 0;
	}


	Int ZernikeCalc::readCoeffsFile(ApertureCalcParams *ap, string filename, Vector<double> *ampR, Vector<double> *ampI, Vector<int>
											  *m, Vector<int> *n, int inStokes)
	{
		ifstream ifs(filename);
		string inpline;
		int nterm = 0;
		int stokes;
		float minval, closestFreq, inpFreq;

		// Rewind file
		ifs.clear();
		ifs.seekg(0);

		// Assume that any line starting with '#' is part of the "header" of the text file.
		// Count number of terms in file which are closest to the input frequency

		// Find the coeffs with the closest frequency to the input freq
		minval = 1e9; // Some large number
		while(getline(ifs, inpline)) {
			if (inpline[0] == '#')
				continue;

			sscanf(inpline.c_str(), "%*d, %f, %*d, %*d, %*f, %*f", &inpFreq);
			if(abs(inpFreq - 1E3*ap->freq) < minval) {
				minval = abs(inpFreq - 1E3*ap->freq);
				closestFreq = inpFreq;
			}
		}

		// Rewind file
		ifs.clear();
		ifs.seekg(0);

		while(getline(ifs, inpline)) {
			if (inpline[0] == '#')
				continue;

			//sscanf(inpline.c_str(), "%d, %*d, %*d, %*d, %*d, %*f, %*f", &stokes);
			sscanf(inpline.c_str(), "%d, %f, %*d, %*d, %*f, %*f", &stokes, &inpFreq);
			if ((stokes == inStokes) and (inpFreq == closestFreq))
				nterm ++;
		}

		ampR->resize(nterm);
		ampI->resize(nterm);
		m->resize(nterm);
		n->resize(nterm);

		fill(ampR->begin(), ampR->end(), 0);
		fill(ampI->begin(), ampI->end(), 0);
		fill(m->begin(), m->end(), 0);
		fill(n->begin(), n->end(), 0);

		// Rewind file
		ifs.clear();
		ifs.seekg(0);

		int idx = 0;

		while(getline(ifs, inpline)) {
			if (inpline[0] == '#')
				continue;

			// Only read in for the specified Stokes value
			sscanf(inpline.c_str(), "%d, %f, %*d, %*d, %*f, %*f", &stokes, &inpFreq);
			
			if ((stokes == inStokes) and (inpFreq == closestFreq)) {
				sscanf(inpline.c_str(), "%*d, %*f, %d, %d, %lf, %lf", &(*m)[idx], &(*n)[idx], &(*ampR)[idx], &(*ampI)[idx]);
				idx++;
			}
		}

		return nterm;
	}

	Int ZernikeCalc::calculateApertureZ(ApertureCalcParams *ap, Vector< Vector<float> > *xCoords,
											Vector< Vector<float> > *yCoords, const int xSize, const int ySize, string filename, int inStokes)
	{
		/* Write function to sum individual Zernike surfaces with the
		 * appropriate amplitudes */


		Vector<double> ampR;
		Vector<double> ampI;
		Vector<int> m;
		Vector<int> n;

		readCoeffsFile(ap, filename, &ampR, &ampI, &m, &n, inStokes);
		fillAperture(&ampR, &ampI, &m, &n, xCoords, yCoords, xSize, ySize, ap);

		return 0;
	}


	/* buildApertureZ contructs the aperture image within ApertureCalcParams,
	 * i.e., ap->aperture. The meat of the computation sits within
	 * calculateApertureZ, which reads from a text file that contains the Zernike
	 * powers as a function of frequency and polarization, and fills the
	 * appropriate plane in ap->aperture
	 */

	Int ZernikeCalc::buildApertureZ(ApertureCalcParams *ap, int inStokes) {

		string telescope_name;
		char const *name = getenv("TNAME");
		if (name != NULL){
			telescope_name.assign(name);
		}

		ap->telescopeName = telescope_name;

		float dx = ap->dx;
		float dy = ap->dy;
		
		int xSize, ySize;

		string filename, PATH;

		//string PATH=refim::SynthesisUtils::getenv("CASAPATH", NULL);
		char const *tmp = getenv("CASAPATH");

		if (tmp == NULL) {
			throw AipsError("$CASAPATH not defined");
		}
		else {
			PATH.assign(tmp);
		}

		filename.append(PATH);

		// Trim the size of zTerm to be the smallest bounding box around the
		// aperture
		if ((ap->telescopeName == "EVLA") || (ap->telescopeName == "VLA")){
			//filename.append("/VLA_Lband_ant12_zcoeffs.csv");
			filename.append("/EVLA_LBand_ant11_broadband_zcoeffs_averaged.csv");
			xSize = floor(VLA_L0.antDia/dx);
			ySize = floor(VLA_L0.antDia/dy);
		}
		else if (ap->telescopeName == "MeerKAT"){
			filename.append("/MeerKAT_1040MHz_zernike_power.csv");
			xSize = floor(MeerKAT_X0.antDia/dx);
			ySize = floor(MeerKAT_X0.antDia/dy);
		}
		else {
			string errmsg;
			errmsg = "Unknown telescope name " + ap->telescopeName;
			throw AipsError(errmsg);
		}

		Vector< Vector<float> > xCoords;
		Vector< Vector<float> > yCoords;

		xCoords.resize(xSize);
		yCoords.resize(xSize);

		for(int i=0;i<xSize;i++)
		{
			xCoords[i].resize(ySize);
			yCoords[i].resize(ySize);
		}

		computePixelValuesZ(xSize, ySize, &xCoords, &yCoords);      
		
		// Complain if zernike coeff file doesn't exist
		struct stat buffer;
		if (stat(filename.c_str(), &buffer)){
			//if (!boost::filesystem::exists(boost::filesystem::path(filename))) {
			char *buff = new char(1000);
			snprintf(buff, sizeof(buff), "File %s does not exist.\n", filename);
			throw(AipsError(buff));
			delete(buff);
		}

		calculateApertureZ(ap, &xCoords, &yCoords, xSize, ySize, filename, inStokes);

		// 0.60 is a magic number for scaling based on PB size
		//ap->dx *= 0.60;
		//ap->dy *= 0.60;

		return 0;
	}
};
