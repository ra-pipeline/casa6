//# ZernikeCalc2.cc: Implementation for ZernikeCalc2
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
#include <synthesis/TransformMachines2/ZernikeCalc.h>
// #include <synthesis/TransformMachines/ZernikeCalc.h> // required only for extern definition.
#include <synthesis/TransformMachines2/Utils.h>
#include <sys/stat.h>


using namespace std;
using namespace casacore;
namespace casa {

  string ZernikeCalc2::checkCsvExistence(string telescopeName) {
    // First check in CWD, then in the "default" CASA path

    string casaPath = getenv("CASAPATH");
    string cwdPath = getenv("PWD");

    string fileName;
    string csvName;

    fileName.clear();
    csvName.clear();

    if ((telescopeName == "EVLA") || (telescopeName == "VLA"))
      csvName.append("/EVLA_avg_zcoeffs_SBand_lookup.csv");
    else if (telescopeName == "MeerKAT")
      csvName.append("/MeerKAT_avg_zcoeffs_LBand_lookup.csv");

    // First check if it's in CWD
    fileName.append(cwdPath);
    fileName.append(csvName);
    struct stat buffer;

    if(stat(fileName.c_str(), &buffer) == 0){
      return fileName;
    }
    else {
      // Else check in default location
      fileName.clear();
      fileName.append(casaPath);
      fileName.append(csvName);

      struct stat buffer;
      if(stat(fileName.c_str(), &buffer) == 0) {
	return fileName;
      }
      else {
	// Else complain
	string errmsg;
	errmsg = "CSV file " + csvName + " does not exist.";
	throw AipsError(errmsg);
      }
    }
  }

  int ZernikeCalc2::readCoeffsFileLookup(ApertureCalcParams& ap, string filename, Vector<Vector<double>>& ampR,
                                        Vector<Vector<double>>& ampI, Vector<Vector<int>>& index)
  {
    ifstream ifs(filename);
    string inpline;
    Vector<int> nterm(4);
    int stokes, fac;
    float minval, closestFreq, inpFreq;

    fill(nterm.begin(), nterm.end(), 0);

    // Rewind file
    ifs.clear();
    ifs.seekg(0);
    string telescope_name = "EVLA";
    string name = refim::SynthesisUtils::getenv("TNAME",telescope_name);
    if (name != ""){
      telescope_name = name;
    }

    ap.telescopeName = telescope_name;

    if ((ap.telescopeName == "EVLA") || (ap.telescopeName == "VLA"))
      fac = 5;
    else if (ap.telescopeName == "MeerKAT")
      fac = 9;
    else {
      string errmsg;
      errmsg = "Unknown telescope name " + ap.telescopeName;
      throw AipsError(errmsg);
    }

    // Assume that any line starting with '#' is part of the "header" of the text file.
    // Count number of terms in file which are closest to the input frequency

    // Find the coeffs with the closest frequency to the input freq
    minval = 1e9; // Some large number
    while(getline(ifs, inpline)) {
      if (inpline[0] == '#')
        continue;

      sscanf(inpline.c_str(), "%*d, %f, %*d, %*f, %*f", &inpFreq);
      if(abs(inpFreq - 1E3*ap.freq) < minval) {
        minval = abs(inpFreq - 1E3*ap.freq);
        closestFreq = inpFreq;
      }
    }

    cout << "Requested freq " << ap.freq << endl;
    cout << "Closest freq " << closestFreq << endl;

    // Rewind file
    ifs.clear();
    ifs.seekg(0);

    while(getline(ifs, inpline)) {
      if (inpline[0] == '#')
        continue;

      //sscanf(inpline.c_str(), "%d, %*d, %*d, %*d, %*d, %*f, %*f", &stokes);
      sscanf(inpline.c_str(), "%d, %f, %*d, %*f, %*f", &stokes, &inpFreq);
      // fac will always be the lowest allowed stokes for the antenna, so either RR or XX.
      if (inpFreq == closestFreq){
        nterm[stokes-fac] ++;
      }
    }

    ampR.resize(4);
    ampI.resize(4);
    index.resize(4);

    for(int ss = 0; ss < 4; ss++) {
      ampR[ss].resize(nterm[ss]);
      ampI[ss].resize(nterm[ss]);
      index[ss].resize(nterm[ss]);

      fill(ampR[ss].begin(), ampR[ss].end(), 0);
      fill(ampI[ss].begin(), ampI[ss].end(), 0);
      fill(index[ss].begin(), index[ss].end(), 0);
    }

    // Rewind file
    ifs.clear();
    ifs.seekg(0);

    Vector<int> idx(4);
    int ss=0;

    fill(idx.begin(), idx.end(), 0);

    while(getline(ifs, inpline)) {
      if (inpline[0] == '#')
        continue;

      // Only read in for the specified Stokes value
      sscanf(inpline.c_str(), "%d, %f, %*d, %*f, %*f", &stokes, &inpFreq);

      ss = stokes - fac;

      if (inpFreq == closestFreq) {
        sscanf(inpline.c_str(), "%*d, %*f, %d, %lf, %lf", &(index[ss][idx[ss]]), &(ampR[ss][idx[ss]]), &(ampI[ss][idx[ss]]));
        idx[ss]++;
      }
    }

    return 0;
  }


  int ZernikeCalc2::fillAperture(Vector<Vector<double>>& ampR, Vector<Vector<double>>& ampI,
				Vector<Vector<int>>& index, Vector< Vector<float> >& xCoords,
				Vector< Vector<float> >& yCoords, const int xSize, const int ySize,
				ApertureCalcParams& ap)
  {

    IPosition shape(ap.aperture->shape());

    Array<Complex> tmpImg(shape);
    ap.aperture->get(tmpImg);

    Vector<Vector<Vector<Complex>>> zTerm;
    Vector<Vector<Double>> zReal;
    Vector<Vector<Double>> zImag;

    zTerm.resize(4);
    for(int ss = 0; ss < 4; ss++) {
      zTerm[ss].resize(xSize);
      for (int ii = 0; ii < xSize; ii++){
	zTerm[ss][ii].resize(ySize);
	fill(zTerm[ss][ii].begin(), zTerm[ss][ii].end(), 0);
      }
    }

    zReal.resize(xSize);
    zImag.resize(xSize);
    for(int ii = 0; ii < xSize; ii++){
      zReal[ii].resize(ySize);
      zImag[ii].resize(ySize);

      fill(zReal[ii].begin(), zReal[ii].end(), 0);
      fill(zImag[ii].begin(), zImag[ii].end(), 0);
    }


    for(int ii = 0; ii < shape(3); ii++) {
      for(int jj = 0; jj < shape(2); jj++) {
	for(int kk = 0; kk < shape(1); kk++) {
	  fill(tmpImg[ii][jj][kk].begin(), tmpImg[ii][jj][kk].end(), 0);
	}
      }
    }


    for(int ss = 0; ss < 4; ss++) {
      if ((ampR[ss].size() != index[ss].size()) && (ampI[ss].size() != index[ss].size())) {
	throw length_error("ampR, ampI, and index vectors should be identical length");
      }

      zReal = ZPC_p->zernikeSurface(ampR[ss], xCoords, yCoords, ySize, xSize, zReal);
      zImag = ZPC_p->zernikeSurface(ampI[ss], xCoords, yCoords, ySize, xSize, zImag);

      for (int ii = 0; ii < xSize; ii++){
	for(int jj = 0; jj < ySize; jj++) {
	  zTerm[ss][ii][jj] = Complex(zReal[ii][jj], zImag[ii][jj]);
	}
      }

      for(int ii = 0; ii < xSize; ii++){
	fill(zReal[ii].begin(), zReal[ii].end(), 0);
	fill(zImag[ii].begin(), zImag[ii].end(), 0);
      }
    }

    for(int ii = 0; ii < shape(3); ii++) {
      for(int ij=0; ij < shape(2); ij++) {
	for(int ik=(ap.ny-xSize)/2; ik < (ap.ny + xSize)/2; ik++) {
	  for(int il=(ap.nx-ySize)/2; il < (ap.nx + ySize)/2; il++) {
	    int zk = ik - (ap.nx-xSize)/2;
	    int zl = il - (ap.ny-ySize)/2;

	    //tmpImg[ii][ij][ik][il] =  tmpImg[ii][ij][ik][il]  + zTerm[zl][zk];
	    tmpImg[ii][ij][ik][il] =  tmpImg[ii][ij][ik][il]  + zTerm[ii][zk][zl];
		  
	  }
	}
      }
    }
	
    ap.aperture->put(tmpImg);

    return 0;
  }


  int ZernikeCalc2::computePixelValues(int nx, int ny,
				      Vector< Vector<float> >& xCoords, Vector< Vector<float> >& yCoords, float posang)
  {
    float dx, dy;

    // 2 is the total interval across which the Zernike is defined,
    // i.e., from (-1, 1).
    dx = 2./nx;
    dy = 2./ny;

    // This effectively replicates numpy.meshgrid
    
    for(int xx = 0; xx < nx-1; xx++) {
      for(int yy = 0; yy < ny; yy++){

        xCoords[xx][yy] = -1 + xx*dx;
      }
    }

    for(int xx = 0; xx < nx; xx++) {
      for(int yy = 0; yy < ny-1; yy++){
        yCoords[xx][yy] = -1 + yy*dy;
      }
    }


    
    // Coeffs are modelled in numpy but generated in CASA. This causes a rotation of pi/2 which
    // needs to be taken out before doing the PA rotate.
    posang += M_PI;

    
    cerr << "Position Angle of ZC CF is : "<< posang*180/3.14 << " degrees  or " << posang << " radians"<<endl;
    if(posang != 0)
      {
	double c = cos(posang);
	double s = sin(posang);
	for(int ii = 0; ii < nx; ii++) {
	  for(int jj = 0; jj < ny; jj++){

	    float x = xCoords[ii][jj];
	    float y = yCoords[ii][jj];
	    xCoords[ii][jj] = x*c - y*s;
	    yCoords[ii][jj] = x*s + y*c;
	  }
	}

      }      

    return 0;
  }



  /* buildApertureZ contructs the aperture image within ApertureCalcParams,
   * i.e., ap.aperture. The meat of the computation sits within
   * calculateApertureZ, which reads from a text file that contains the Zernike
   * powers as a function of frequency and polarization, and fills the
   * appropriate plane in ap.aperture
   */


  int ZernikeCalc2::buildAperture(ApertureCalcParams& ap) {

    string telescope_name = "EVLA";
    string name = refim::SynthesisUtils::getenv("TNAME",telescope_name);

    if (name != ""){
      telescope_name = name;
    }
    ap.telescopeName = telescope_name;

    int xSize, ySize;
    string filename;

    filename = checkCsvExistence(ap.telescopeName);

    float dx;
    float dy;

    double lambda = 299792458/(ap.freq * 1e9);
    double dxl = ap.dx/lambda; // get dx in lambda

    // Trim the size of zTerm to be the smallest bounding box around the
    // aperture
    if ((ap.telescopeName == "EVLA") || (ap.telescopeName == "VLA")){
      // Each pixel from holograhy is 1.166' over a 128x128 grid
      // Therefore in UV space each pixel is 23.0337 lambda
      // double dx_ratio = (46.899/ap.oversamp)/dxl; // Each pixel should be oversampled for S-band put this in the struct
      //double dx_ratio = (39.1989/ap.oversamp)/dxl; // L-Band version of the previous case

      //double dx_ratio=1;

      //cout << "Old ap.dx " << ap.dx << " " << ap.dy << endl;

      //ap.dx = ap.dx * dx_ratio;
      //ap.dy = ap.dy * dx_ratio;

      //cout << "New ap.dx " << ap.dx << " " << ap.dy << endl;

      /*  From the EVLA apertures, the default scaling of ratio=0.9 as defined in ZernikeCalc.h
       *  leaves behind a near-linear lambda dependence. The coefficients for that linear dependence are as follows
       *  m = 113.3065
       *  c = -10.8519
       *  y = mx + c
       *
       *  Here x is lambda, expressed in m. We use this equation to scale the effective aperture size as a function of lambda.
       */

      dx = ap.dx;
      dy = ap.dy;

      double m = 113.3065;
      double c =  -10.8519;
      double lambda_scaling = m*lambda + c;
      lambda_scaling /= 100.; // Convert from percentage to fraction
      cerr << "lambda scaling " << lambda_scaling << endl;

      //filename.append("/EVLA_avg_zcoeffs_SBand_lookup.csv");
      xSize = floor(VLA_dia/dx - (VLA_dia * lambda_scaling)/dx);
      ySize = floor(VLA_dia/dy - (VLA_dia * lambda_scaling)/dx);
    }
    else if (ap.telescopeName == "MeerKAT"){
      // Each pixel from holograhy is 4.651' over a 128x128 grid
      // Therefore in UV space each pixel is 5.7746 lambda

      // double dx_ratio = (5.7746/ap.oversamp)/dxl; // Each pixel should be oversampled

      //cout << "Old ap.dx " << ap.dx << " " << ap.dy << endl;

      dx = ap.dx;
      dy = ap.dy;

      //cout << "New ap.dx " << ap.dx << " " << ap.dy << endl;

      //filename.append("/MeerKAT_avg_zcoeffs_LBand_lookup.csv");
      xSize = floor(MeerKAT_dia/dx);
      ySize = floor(MeerKAT_dia/dy);
    }
    else {
      string errmsg;
      errmsg = "Unknown telescope name " + ap.telescopeName;
      throw AipsError(errmsg);
    }

    Vector< Vector<float> > xCoords;
    Vector< Vector<float> > yCoords;

    xCoords.resize(xSize);
    yCoords.resize(xSize);

    for(int ii=0; ii < xSize; ii++) {
        xCoords[ii].resize(ySize);
        yCoords[ii].resize(ySize);
    }

    computePixelValues(xSize, ySize, xCoords, yCoords, ap.pa);

    // Complain if zernike coeff file doesn't exist
    //struct stat buffer;
    //if (stat(filename.c_str(), &buffer)){
    //  //if (!boost::filesystem::exists(boost::filesystem::path(filename))) {
    //  char *buff = new char(1000);
    //  snprintf(buff, sizeof(buff), "File %s does not exist.\n", filename);
    //  throw(AipsError(buff));
    //  delete(buff);
    //}

    Vector<Vector<double>> ampR;
    Vector<Vector<double>> ampI;
    //Vector<int> m;
    //Vector<int> n;
    Vector<Vector<int>> index;

    readCoeffsFileLookup(ap, filename, ampR, ampI, index);
    fillAperture(ampR, ampI, index, xCoords, yCoords, xSize, ySize, ap);

    //calculateApertureZ(ap, &xCoords, &yCoords, xSize, ySize, filename, inStokes);

    return 0;
  }


  //int ZernikeCalc2::buildAperture(ApertureCalcParams& ap) {

  //  string telescope_name = "EVLA";
  //  string name = refim::SynthesisUtils::getenv("TNAME",telescope_name);
  //  if (name != ""){
  //    telescope_name = name;
  //  }

  //  ap.telescopeName = telescope_name;

  //  float dx = ap.dx;
  //  float dy = ap.dy;
  //      	
  //  int xSize, ySize;

  //  string filename, PATH;

  //  //string PATH=refim::SynthesisUtils::getenv("CASAPATH", NULL);
  //  char const *tmp = getenv("CASAPATH");

  //  if (tmp == NULL) {
  //    throw AipsError("$CASAPATH not defined");
  //  }
  //  else {
  //    PATH.assign(tmp);
  //  }

  //  filename.append(PATH);

  //  // Trim the size of zTerm to be the smallest bounding box around the
  //  // aperture
  //  if ((ap.telescopeName == "EVLA") || (ap.telescopeName == "VLA")){
  //    filename.append("/EVLA_avg_zcoeffs_SBand_lookup.csv");
  //    xSize = floor(VLA_L0.antDia/dx);
  //    ySize = floor(VLA_L0.antDia/dy);
  //  }
  //  else if (ap.telescopeName == "MeerKAT"){
  //    filename.append("/MeerKAT_avg_zcoeffs_LBand_lookup.csv");
  //    xSize = floor(MeerKAT_X0.antDia/dx);
  //    ySize = floor(MeerKAT_X0.antDia/dy);
  //  }
  //  else {
  //    string errmsg;
  //    errmsg = "Unknown telescope name " + ap.telescopeName;
  //    throw AipsError(errmsg);
  //  }

  //  Vector< Vector<float> > xCoords;
  //  Vector< Vector<float> > yCoords;

  //  xCoords.resize(xSize);
  //  yCoords.resize(xSize);

  //  for(int i=0;i<xSize;i++)
  //    {
  //      xCoords[i].resize(ySize);
  //      yCoords[i].resize(ySize);
  //    }

  //  computePixelValues(xSize, ySize, xCoords, yCoords, ap.pa);      
  //      	
  //  // Complain if zernike coeff file doesn't exist
  //  struct stat buffer;
  //  if (stat(filename.c_str(), &buffer)){
  //    //if (!boost::filesystem::exists(boost::filesystem::path(filename))) {
  //    char *buff = new char(1000);
  //    snprintf(buff, sizeof(buff), "File %s does not exist.\n", filename);
  //    throw(AipsError(buff));
  //    delete(buff);
  //  }


  //  Vector<Vector<double>> ampR;
  //  Vector<Vector<double>> ampI;
  //  //Vector<int> m;
  //  //Vector<int> n;
  //  Vector<Vector<int>> index;

  //  readCoeffsFileLookup(ap, filename, ampR, ampI, index);
  //  fillAperture(ampR, ampI, index, xCoords, yCoords, xSize, ySize, ap);

  //  //calculateApertureZ(ap, &xCoords, &yCoords, xSize, ySize, filename, inStokes);

  //  return 0;
  //}
}
