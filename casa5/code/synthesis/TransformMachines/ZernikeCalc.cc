//# ZernikeCalc.cc: Implementation for ZernikeCalc
//# Copyright (C) 1996,1997,1998,1999,2000,2002
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU Library General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it  useful, but WITHOUT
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
//#include <casacore/scimath/Mathematics/Combinatorics.h>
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

  Int ZernikeCalc::readCoeffsFileLookup(ApertureCalcParams *ap, string filename, Vector<Vector<double>> *ampR,
                                        Vector<Vector<double>> *ampI, Vector<Vector<int>> *index)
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

    ap->telescopeName = telescope_name;

    if ((ap->telescopeName == "EVLA") || (ap->telescopeName == "VLA"))
      fac = 5;
    else if (ap->telescopeName == "MeerKAT")
      fac = 9;
    else {
      string errmsg;
      errmsg = "Unknown telescope name " + ap->telescopeName;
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
      if(abs(inpFreq - 1E3*ap->freq) < minval) {
        minval = abs(inpFreq - 1E3*ap->freq);
        closestFreq = inpFreq;
      }
    }

    cout << "Requested freq " << ap->freq << endl;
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

    ampR->resize(4);
    ampI->resize(4);
    index->resize(4);

    for(int ss = 0; ss < 4; ss++) {
      (*ampR)[ss].resize(nterm[ss]);
      (*ampI)[ss].resize(nterm[ss]);
      (*index)[ss].resize(nterm[ss]);

      fill((*ampR)[ss].begin(), (*ampR)[ss].end(), 0);
      fill((*ampI)[ss].begin(), (*ampI)[ss].end(), 0);
      fill((*index)[ss].begin(), (*index)[ss].end(), 0);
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
        sscanf(inpline.c_str(), "%*d, %*f, %d, %lf, %lf", &((*index)[ss][idx[ss]]), &((*ampR)[ss][idx[ss]]), &((*ampI)[ss][idx[ss]]));
        idx[ss]++;
      }
    }

    return 0;
  }


  double ZernikeCalc::powl(double base, int exp)
  {
    /* Fast power function */

    if (exp == 0)
      return 1;
    else if (exp == 1)
      return base;
    else if ((exp & 1) != 0)
      return base * powl(base*base, floor(exp/2));
    else
      return pow(base*base, floor(exp/2));
  }


  Int ZernikeCalc::zernikeTermLookup(Vector<double> *amp, Vector<Vector<float>> *xCoords, Vector<Vector<float>> *yCoords,
                                     int xSize, int ySize, Vector<Vector<Double>> *surface)
  {

    Vector<double> z(67);
    fill(z.begin(), z.end(), 0);

    Vector<double> c(67);
    fill(c.begin(), c.end(), 0);

    // Copy input ampR and ampI into cR and cI. In case all 64 terms are not required.
    copy((*amp).begin(), (*amp).end(), c.begin());

    // summon cthulhu
    for(int ii = 0; ii < xSize; ii++) {
      for(int jj = 0; jj < ySize; jj++) {
        float x = (*xCoords)[ii][jj];
        float y = (*yCoords)[ii][jj];

        double Z1  = c[0];
        double Z2  = c[1] * x;
        double Z3  = c[2] * y;
        double Z4  = c[3] * 2 * x * y;
        double Z5  = c[4] * (2*powl(x,2) + 2*powl(y,2) - 1);
        double Z6  = c[5] * (-1*powl(x,2) + powl(y,2));
        double Z7  = c[6] * (-1*powl(x,3) + 3*x*powl(y,2));
        double Z8  = c[7] * (-2*x + 3*powl(x,3) + 3*x*powl(y,2));
        double Z9  = c[8] * (-2*y + 3*powl(y,3) + 3*powl(x,2)*y);
        double Z10 = c[9] * (powl(y,3) - 3*powl(x,2)*y);
        double Z11 = c[10] * (-4*powl(x,3)*y + 4*x*powl(y,3));
        double Z12 = c[11] * (-6*x*y + 8*powl(x,3)*y + 8*x*powl(y,3));
        double Z13 = c[12] * (1-6*powl(x,2) -6*powl(y,2) + 6*powl(x,4) + 12*(powl(x,2)*powl(y,2)) + 6*powl(y,4));
        double Z14 = c[13] * (3*powl(x,2) - 3*powl(y,2) - 4*powl(x,4) + 4*powl(y,4));
        double Z15 = c[14] * (powl(x,4) - 6*powl(x,2)*powl(y,2) + powl(y,4));
        double Z16 = c[15] * (powl(x,5)-10*powl(x,3)*powl(y,2) + 5*x*powl(y,4));
        double Z17 = c[16] * (4*powl(x,3) - 12*x*(powl(y,2)) -5*powl(x,5) + 10*(powl(x,3))*(powl(y,2)) + 15*x*powl(y,4));
        double Z18 = c[17] * (3*x - 12*powl(x,3) - 12*x*(powl(y,2)) + 10*powl(x,5) + 20*(powl(x,3))*(powl(y,2)) + 10*x*(powl(y,4))); //m= -1  n = 5
        double Z19 = c[18] * (3*y - 12*powl(y,3) - 12*y*(powl(x,2)) + 10*powl(y,5) + 20*(powl(y,3))*(powl(x,2)) + 10*y*(powl(x,4))); //m = 1  n = 5
        double Z20 = c[19] * (-4*powl(y,3) + 12*y*(powl(x,2)) + 5*powl(y,5) - 10*(powl(y,3))*(powl(x,2)) - 15*y*powl(x,4)); //m = 3   n = 5
        double Z21 =  c[20] * (powl(y,5)-10*(powl(y,3))*powl(x,2) + 5*y*(powl(x,4))); //m = 5 n = 5
        double Z22 =  c[21] * (6*(powl(x,5))*y - 20*(powl(x,3))*(powl(y,3)) + 6*x*(powl(y,5))); //m = -6 n = 6
        double Z23 =  c[22] * (20*(powl(x,3))*y - 20*x*(powl(y,3)) - 24*(powl(x,5))*y + 24*x*(powl(y,5))); //m = -4   n = 6
        double Z24 =  c[23] * (12*x*y + 40*(powl(x,3))*y - 40*x*(powl(y,3)) + 30*(powl(x,5))*y + 60*(powl(x,3))*(powl(y,3)) - 30*x*(powl(y,5))); //m = -2   n = 6
        double Z25 =  c[24] * (-1 + 12*(powl(x,2)) + 12*(powl(y,2)) - 30*(powl(x,4)) - 60*(powl(x,2))*(powl(y,2)) - 30*(powl(y,4)) + 20*(powl(x,6)) + 60*(powl(x,4))*powl(y,2) + 60 *(powl(x,2))*(powl(y,4)) + 20*(powl(y,6))); //m = 0   n = 6
        double Z26 =  c[25] * (-6*(powl(x,2)) + 6*(powl(y,2)) + 20*(powl(x,4)) - 20*(powl(y,4)) - 15*(powl(x,6)) - 15*(powl(x,4))*(powl(y,2)) + 15*(powl(x,2))*(powl(y,4)) + 15*(powl(y,6))); //m = 2   n = 6
        double Z27 =  c[26] * (-5*(powl(x,4)) + 30*(powl(x,2))*(powl(y,2)) - 5*(powl(y,4)) + 6*(powl(x,6)) - 30*(powl(x,4))*powl(y,2) - 30*(powl(x,2))*(powl(y,4)) + 6*(powl(y,6))); //m = 4    n = 6
        double Z28 =  c[27] * (-1*(powl(x,6)) + 15*(powl(x,4))*(powl(y,2)) - 15*(powl(x,2))*(powl(y,4)) + powl(y,6)); //m = 6   n = 6
        double Z29 =  c[28] * (-1*(powl(x,7)) + 21*(powl(x,5))*(powl(y,2)) - 35*(powl(x,3))*(powl(y,4)) + 7*x*(powl(y,6))); //m = -7    n = 7
        double Z30 =  c[29] * (-6*(powl(x,5)) + 60*(powl(x,3))*(powl(y,2)) - 30*x*(powl(y,4)) + 7*powl(x,7) - 63*(powl(x,5))*(powl(y,2)) - 35*(powl(x,3))*(powl(y,4)) + 35*x*(powl(y,6))) ; //m = -5    n = 7
        double Z31 =  c[30] * (-10*(powl(x,3)) + 30*x*(powl(y,2)) + 30*powl(x,5) - 60*(powl(x,3))*(powl(y,2)) - 90*x*(powl(y,4)) - 21*powl(x,7) + 21*(powl(x,5))*(powl(y,2)) + 105*(powl(x,3))*(powl(y,4)) + 63*x*(powl(y,6))); //m =-3       n = 7
        double Z32 =  c[31] * (-4*x + 30*powl(x,3) + 30*x*(powl(y,2)) - 60*(powl(x,5)) - 120*(powl(x,3))*(powl(y,2)) - 60*x*(powl(y,4)) + 35*powl(x,7) + 105*(powl(x,5))*(powl(y,2)) + 105*(powl(x,3))*(powl(y,4)) + 35*x*(powl(y,6))); //m = -1  n = 7
        double Z33 =  c[32] * (-4*y + 30*powl(y,3) + 30*y*(powl(x,2)) - 60*(powl(y,5)) - 120*(powl(y,3))*(powl(x,2)) - 60*y*(powl(x,4)) + 35*powl(y,7) + 105*(powl(y,5))*(powl(x,2)) + 105*(powl(y,3))*(powl(x,4)) + 35*y*(powl(x,6))); //m = 1   n = 7
        double Z34 =  c[33] * (10*(powl(y,3)) - 30*y*(powl(x,2)) - 30*powl(y,5) + 60*(powl(y,3))*(powl(x,2)) + 90*y*(powl(x,4)) + 21*powl(y,7) - 21*(powl(y,5))*(powl(x,2)) - 105*(powl(y,3))*(powl(x,4)) - 63*y*(powl(x,6))); //m =3     n = 7
        double Z35 =  c[34] * (-6*(powl(y,5)) + 60*(powl(y,3))*(powl(x,2)) - 30*y*(powl(x,4)) + 7*powl(y,7) - 63*(powl(y,5))*(powl(x,2)) - 35*(powl(y,3))*(powl(x,4)) + 35*y*(powl(x,6))); //m = 5  n = 7
        double Z36 =  c[35] * (powl(y,7) - 21*(powl(y,5))*(powl(x,2)) + 35*(powl(y,3))*(powl(x,4)) - 7*y*(powl(x,6))); //m = 7  n = 7
        double Z37 =  c[36] * (-8*(powl(x,7))*y + 56*(powl(x,5))*(powl(y,3)) - 56*(powl(x,3))*(powl(y,5)) + 8*x*(powl(y,7))); //m = -8  n = 8
        double Z38 =  c[37] * (-42*(powl(x,5))*y + 140*(powl(x,3))*(powl(y,3)) - 42*x*(powl(y,5)) + 48*(powl(x,7))*y - 112*(powl(x,5))*(powl(y,3)) - 112*(powl(x,3))*(powl(y,5)) + 48*x*(powl(y,7))); //m = -6  n = 8
        double Z39 =  c[38] * (-60*(powl(x,3))*y + 60*x*(powl(y,3)) + 168*(powl(x,5))*y -168*x*(powl(y,5)) - 112*(powl(x,7))*y - 112*(powl(x,5))*(powl(y,3)) + 112*(powl(x,3))*(powl(y,5)) + 112*x*(powl(y,7))); //m = -4   n = 8
        double Z40 =  c[39] * (-20*x*y + 120*(powl(x,3))*y + 120*x*(powl(y,3)) - 210*(powl(x,5))*y - 420*(powl(x,3))*(powl(y,3)) - 210*x*(powl(y,5)) - 112*(powl(x,7))*y + 336*(powl(x,5))*(powl(y,3)) + 336*(powl(x,3))*(powl(y,5)) + 112*x*(powl(y,7))); //m = -2   n = 8
        double Z41 =  c[40] * (1 - 20*powl(x,2) - 20*powl(y,2) + 90*powl(x,4) + 180*(powl(x,2))*(powl(y,2)) + 90*powl(y,4) - 140*powl(x,6) - 420*(powl(x,4))*(powl(y,2)) - 420*(powl(x,2))*(powl(y,4)) - 140*(powl(y,6)) + 70*powl(x,8) + 280*(powl(x,6))*(powl(y,2)) + 420*(powl(x,4))*(powl(y,4)) + 280*(powl(x,2))*(powl(y,6)) + 70*powl(y,8)); //m = 0    n = 8
        double Z42 =  c[41] * (10*powl(x,2) - 10*powl(y,2) - 60*powl(x,4) + 105*(powl(x,4))*(powl(y,2)) - 105*(powl(x,2))*(powl(y,4)) + 60*powl(y,4) + 105*powl(x,6) - 105*powl(y,6) - 56*powl(x,8) - 112*(powl(x,6))*(powl(y,2)) + 112*(powl(x,2))*(powl(y,6)) + 56*powl(y,8)); //m = 2  n = 8
        double Z43 =  c[42] * (15*powl(x,4) - 90*(powl(x,2))*(powl(y,2)) + 15*powl(y,4) - 42*powl(x,6) + 210*(powl(x,4))*(powl(y,2)) + 210*(powl(x,2))*(powl(y,4)) - 42*powl(y,6) + 28*powl(x,8) - 112*(powl(x,6))*(powl(y,2)) - 280*(powl(x,4))*(powl(y,4)) - 112*(powl(x,2))*(powl(y,6)) + 28*powl(y,8)); //m = 4     n = 8
        double Z44 =  c[43] * (7*powl(x,6) - 105*(powl(x,4))*(powl(y,2)) + 105*(powl(x,2))*(powl(y,4)) - 7*powl(y,6) - 8*powl(x,8) + 112*(powl(x,6))*(powl(y,2)) - 112*(powl(x,2))*(powl(y,6)) + 8*powl(y,8)); //m = 6    n = 8
        double Z45 =  c[44] * (powl(x,8) - 28*(powl(x,6))*(powl(y,2)) + 70*(powl(x,4))*(powl(y,4)) - 28*(powl(x,2))*(powl(y,6)) + powl(y,8)); //m = 8     n = 9
        double Z46 =  c[45] * (powl(x,9) - 36*(powl(x,7))*(powl(y,2)) + 126*(powl(x,5))*(powl(y,4)) - 84*(powl(x,3))*(powl(y,6)) + 9*x*(powl(y,8))); //m = -9     n = 9
        double Z47 =  c[46] * (8*powl(x,7) - 168*(powl(x,5))*(powl(y,2)) + 280*(powl(x,3))*(powl(y,4)) - 56 *x*(powl(y,6)) - 9*powl(x,9) + 180*(powl(x,7))*(powl(y,2)) - 126*(powl(x,5))*(powl(y,4)) - 252*(powl(x,3))*(powl(y,6)) + 63*x*(powl(y,8))); //m = -7    n = 9
        double Z48 =  c[47] * (21*powl(x,5) - 210*(powl(x,3))*(powl(y,2)) + 105*x*(powl(y,4)) - 56*powl(x,7) + 504*(powl(x,5))*(powl(y,2)) + 280*(powl(x,3))*(powl(y,4)) - 280*x*(powl(y,6)) + 36*powl(x,9) - 288*(powl(x,7))*(powl(y,2)) - 504*(powl(x,5))*(powl(y,4)) + 180*x*(powl(y,8))); //m = -5    n = 9
        double Z49 =  c[48] * (20*powl(x,3) - 60*x*(powl(y,2)) - 105*powl(x,5) + 210*(powl(x,3))*(powl(y,2)) + 315*x*(powl(y,4)) + 168*powl(x,7) - 168*(powl(x,5))*(powl(y,2)) - 840*(powl(x,3))*(powl(y,4)) - 504*x*(powl(y,6)) - 84*powl(x,9) + 504*(powl(x,5))*(powl(y,4)) + 672*(powl(x,3))*(powl(y,6)) + 252*x*(powl(y,8))); //m = -3  n = 9
        double Z50 =  c[49] * (5*x - 60*powl(x,3) - 60*x*(powl(y,2)) + 210*powl(x,5) + 420*(powl(x,3))*(powl(y,2)) + 210*x*(powl(y,4)) - 280*powl(x,7) - 840*(powl(x,5))*(powl(y,2)) - 840*(powl(x,3))*(powl(y,4)) - 280*x*(powl(y,6)) + 126*powl(x,9) + 504*(powl(x,7))*(powl(y,2)) + 756*(powl(x,5))*(powl(y,4)) + 504*(powl(x,3))*(powl(y,6)) + 126*x*(powl(y,8))); //m = -1   n = 9
        double Z51 =  c[50] * (5*y - 60*powl(y,3) - 60*y*(powl(x,2)) + 210*powl(y,5) + 420*(powl(y,3))*(powl(x,2)) + 210*y*(powl(x,4)) - 280*powl(y,7) - 840*(powl(y,5))*(powl(x,2)) - 840*(powl(y,3))*(powl(x,4)) - 280*y*(powl(x,6)) + 126*powl(y,9) + 504*(powl(y,7))*(powl(x,2)) + 756*(powl(y,5))*(powl(x,4)) + 504*(powl(y,3))*(powl(x,6)) + 126*y*(powl(x,8))); //m = -1   n = 9
        double Z52 =  c[51] * (-20*powl(y,3) + 60*y*(powl(x,2)) + 105*powl(y,5) - 210*(powl(y,3))*(powl(x,2)) - 315*y*(powl(x,4)) - 168*powl(y,7) + 168*(powl(y,5))*(powl(x,2)) + 840*(powl(y,3))*(powl(x,4)) + 504*y*(powl(x,6)) + 84*powl(y,9) - 504*(powl(y,5))*(powl(x,4)) - 672*(powl(y,3))*(powl(x,6)) - 252*y*(powl(x,8))); //m = 3  n = 9
        double Z53 =  c[52] * (21*powl(y,5) - 210*(powl(y,3))*(powl(x,2)) + 105*y*(powl(x,4)) - 56*powl(y,7) + 504*(powl(y,5))*(powl(x,2)) + 280*(powl(y,3))*(powl(x,4)) - 280*y*(powl(x,6)) + 36*powl(y,9) - 288*(powl(y,7))*(powl(x,2)) - 504*(powl(y,5))*(powl(x,4)) + 180*y*(powl(x,8))); //m = 5     n = 9
        double Z54 =  c[53] *(-8*powl(y,7) + 168*(powl(y,5))*(powl(x,2)) - 280*(powl(y,3))*(powl(x,4)) + 56 *y*(powl(x,6)) + 9*powl(y,9) - 180*(powl(y,7))*(powl(x,2)) + 126*(powl(y,5))*(powl(x,4)) - 252*(powl(y,3))*(powl(x,6)) - 63*y*(powl(x,8))); //m = 7     n = 9
        double Z55 =  c[54] *(powl(y,9) - 36*(powl(y,7))*(powl(x,2)) + 126*(powl(y,5))*(powl(x,4)) - 84*(powl(y,3))*(powl(x,6)) + 9*y*(powl(x,8))); //m = 9       n = 9
        double Z56 =  c[55] *(10*(powl(x,9))*y - 120*(powl(x,7))*(powl(y,3)) + 252*(powl(x,5))*(powl(y,5)) - 120*(powl(x,3))*(powl(y,7)) + 10*x*(powl(y,9))); //m = -10   n = 10
        double Z57 =  c[56] *(72*(powl(x,7))*y - 504*(powl(x,5))*(powl(y,3)) + 504*(powl(x,3))*(powl(y,5)) - 72*x*(powl(y,7)) - 80*(powl(x,9))*y + 480*(powl(x,7))*(powl(y,3)) - 480*(powl(x,3))*(powl(y,7)) + 80*x*(powl(y,9))); //m = -8    n = 10
        double Z58 =  c[57] *(270*(powl(x,9))*y - 360*(powl(x,7))*(powl(y,3)) - 1260*(powl(x,5))*(powl(y,5)) - 360*(powl(x,3))*(powl(y,7)) + 270*x*(powl(y,9)) - 432*(powl(x,7))*y + 1008*(powl(x,5))*(powl(y,3)) + 1008*(powl(x,3))*(powl(y,5)) - 432*x*(powl(y,7)) + 168*(powl(x,5))*y - 560*(powl(x,3))*(powl(y,3)) + 168*x*(powl(y,5))); //m = -6   n = 10
        double Z59 =  c[58] *(140*(powl(x,3))*y - 140*x*(powl(y,3)) - 672*(powl(x,5))*y + 672*x*(powl(y,5)) + 1008*(powl(x,7))*y + 1008*(powl(x,5))*(powl(y,3)) - 1008*(powl(x,3))*(powl(y,5)) - 1008*x*(powl(y,7)) - 480*(powl(x,9))*y - 960*(powl(x,7))*(powl(y,3)) + 960*(powl(x,3))*(powl(y,7)) + 480 *x*(powl(y,9))); //m = -4   n = 10
        double Z60 =  c[59] *(30*x*y - 280*(powl(x,3))*y - 280*x*(powl(y,3)) + 840*(powl(x,5))*y + 1680*(powl(x,3))*(powl(y,3)) +840*x*(powl(y,5)) - 1008*(powl(x,7))*y - 3024*(powl(x,5))*(powl(y,3)) - 3024*(powl(x,3))*(powl(y,5)) - 1008*x*(powl(y,7)) + 420*(powl(x,9))*y + 1680*(powl(x,7))*(powl(y,3)) + 2520*(powl(x,5))*(powl(y,5)) + 1680*(powl(x,3))*(powl(y,7)) + 420*x*(powl(y,9)) ); //m = -2   n = 10
        double Z61 =  c[60] * (-1 + 30*powl(x,2) + 30*powl(y,2) - 210*powl(x,4) - 420*(powl(x,2))*(powl(y,2)) - 210*powl(y,4) + 560*powl(x,6) + 1680*(powl(x,4))*(powl(y,2)) + 1680*(powl(x,2))*(powl(y,4)) + 560*powl(y,6) - 630*powl(x,8) - 2520*(powl(x,6))*(powl(y,2)) - 3780*(powl(x,4))*(powl(y,4)) - 2520*(powl(x,2))*(powl(y,6)) - 630*powl(y,8) + 252*powl(x,10) + 1260*(powl(x,8))*(powl(y,2)) + 2520*(powl(x,6))*(powl(y,4)) + 2520*(powl(x,4))*(powl(y,6)) + 1260*(powl(x,2))*(powl(y,8)) + 252*powl(y,10)); //m = 0    n = 10
        double Z62 =  c[61] * (-15*powl(x,2) + 15*powl(y,2) + 140*powl(x,4) - 140*powl(y,4) - 420*powl(x,6) - 420*(powl(x,4))*(powl(y,2)) + 420*(powl(x,2))*(powl(y,4)) + 420*powl(y,6) + 504*powl(x,8) + 1008*(powl(x,6))*(powl(y,2)) - 1008*(powl(x,2))*(powl(y,6)) - 504*powl(y,8) - 210*powl(x,10) - 630*(powl(x,8))*(powl(y,2)) - 420*(powl(x,6))*(powl(y,4)) + 420*(powl(x,4))*(powl(y,6)) + 630*(powl(x,2))*(powl(y,8)) + 210*powl(y,10)); // m = 2  n = 10
        double Z63 =  c[62] *(-35*powl(x,4) + 210*(powl(x,2))*(powl(y,2)) - 35*powl(y,4) + 168*powl(x,6) - 840*(powl(x,4))*(powl(y,2)) - 840*(powl(x,2))*(powl(y,4)) + 168*powl(y,6) - 252*powl(x,8) + 1008*(powl(x,6))*(powl(y,2)) + 2520*(powl(x,4))*(powl(y,4)) + 1008*(powl(x,2))*(powl(y,6)) - 252*(powl(y,8)) + 120*powl(x,10) - 360*(powl(x,8))*(powl(y,2)) - 1680*(powl(x,6))*(powl(y,4)) - 1680*(powl(x,4))*(powl(y,6)) - 360*(powl(x,2))*(powl(y,8)) + 120*powl(y,10)); //m = 4     n = 10
        double Z64 =  c[63] *(-28*powl(x,6) + 420*(powl(x,4))*(powl(y,2)) - 420*(powl(x,2))*(powl(y,4)) + 28*powl(y,6) + 72*powl(x,8) - 1008*(powl(x,6))*(powl(y,2)) + 1008*(powl(x,2))*(powl(y,6)) - 72*powl(y,8) - 45*powl(x,10) + 585*(powl(x,8))*(powl(y,2)) + 630*(powl(x,6))*(powl(y,4)) - 630*(powl(x,4))*(powl(y,6)) - 585*(powl(x,2))*(powl(y,8)) + 45*powl(y,10)); //m = 6    n = 10
        double Z65 =  c[64] *(-9*powl(x,8) + 252*(powl(x,6))*(powl(y,2)) - 630*(powl(x,4))*(powl(y,4)) + 252*(powl(x,2))*(powl(y,6)) - 9*powl(y,8) + 10*powl(x,10) - 270*(powl(x,8))*(powl(y,2)) + 420*(powl(x,6))*(powl(y,4)) + 420*(powl(x,4))*(powl(y,6)) - 270*(powl(x,2))*(powl(y,8)) + 10*powl(y,10)); //m = 8    n = 10
        double Z66 =  c[65] *(-1*powl(x,10) + 45*(powl(x,8))*(powl(y,2)) - 210*(powl(x,6))*(powl(y,4)) + 210*(powl(x,4))*(powl(y,6)) - 45*(powl(x,2))*(powl(y,8)) + powl(y,10)); //m = 10   n = 10

        double ZW =    Z1 + Z2 +  Z3+  Z4+  Z5+  Z6+  Z7+  Z8+  Z9+  Z10+ Z11+ Z12+ Z13+ Z14+ Z15+ Z16+ Z17+ Z18+ Z19+       Z20+ Z21+ Z22+ Z23+ Z24+ Z25+ Z26+ Z27+ Z28+ Z29+       Z30+ Z31+ Z32+ Z33+ Z34+ Z35+ Z36+ Z37+ Z38+ Z39+       Z40+ Z41+ Z42+ Z43+ Z44+ Z45+ Z46+ Z47+ Z48+ Z49+       Z50+ Z51+ Z52+ Z53+ Z54+ Z55+ Z56+ Z57+ Z58+ Z59+       Z60+ Z61+ Z62+ Z63+ Z64+ Z65+ Z66;

        (*surface)[ii][jj] = ZW;
      }
    }

    // Find the natural null in the aperture and trim there
    //nullAperture(&lowOrderZern, xSize, ySize, zTerm);

    nullAperture(surface, xSize, ySize);

    return 0;
  }


  Int ZernikeCalc::nullAperture(Vector<Vector<Double>> *surface, int xSize, int ySize)
  {
    int cx = xSize/2;
    int cy = ySize/2;
    int rad = 0;


    for(int ii = 0; ii < xSize; ii++){
      for(int jj = 0; jj < ySize; jj++) {
        if (sqrt((pow((ii-cx),2)+pow((jj-cy),2))) >= cx)
          (*surface)[ii][jj] = 0;
      }
    }

    double maxval = -1;
    for(int ii = 0; ii < xSize; ii++){
      for(int jj = 0; jj < ySize; jj++) {
        if (fabs((*surface)[ii][jj]) > maxval) {
          maxval = fabs((*surface)[ii][jj]);
        }
      }
    }

    // I think this part of the code can be disabled safely.
    // The improvements we made to mdeling the apertures, i.e., calculating the
    // cutoffs for the apertures during the modeling stage by looking for the
    // radius where the first null appears in the real part
    // along with making sure the pixel scales match between holography and
    // ap->aperture means that the generated apertures are identical in scale
    // and shape to what we model. Therefore we only have to trim out the unit
    // circle and forget about hunting for a threshold since we already did that
    // during the initial modeling.
    // -- Krishna

    // Define as fraction of maximum
    //double threshold = maxval * 1e-3;

    //for(uint rr = xSize-1; rr > (int)xSize/2; rr--) {
    //  rad = traversePerimeter(threshold, rr, surface, xSize, ySize);
    //  if (rad > 0)
    //    break;
    //}
    //if (rad <= 0) {
    //   cout << "maxval " << maxval << endl;
    //   cout << "threshold " << threshold << endl;
    //   //throw AipsError("Nulling radius is zero. No nulling done");
    //}

    //for(int ii = 0; ii < xSize; ii++){
    //  for(int jj = 0; jj < ySize; jj++) {
    //    if (sqrt((pow((ii-cx),2)+pow((jj-cy),2))) >= rad)
    //      (*surface)[ii][jj] = 0;
    //  }
    //}
  }



  // Adapted from AWConvFunc::archPeak() - find the trimming radius of the aperture.
  float ZernikeCalc::traversePerimeter(const double threshold, double R, Vector<Vector<double>> *surface,
                                       int xSize, int ySize)
  {

    int nx = (*surface).size();
    int ny = (*surface)[0].size();

    float dx = xSize/nx;
    float dy = ySize/ny;

    int cx = xSize/2;
    int cy = ySize/2;

    int nsteps = 2.*M_PI * R / dx;
    int perim[2];

    vector<double> vals;

    float threshR = -1;

    vals.resize(nsteps+1);

    // Traverse perimeter
    for(int ii = 0; ii < nsteps; ii++) {
      perim[0] = cx + R*sin(2.*M_PI*ii*dx/R);
      perim[1] = cy + R*cos(2.*M_PI*ii*dy/R);

      if ((perim[0] < xSize) && (perim[1] < ySize) && (perim[0] > 0) && (perim[1] > 0)) {
        vals[ii] = (*surface)[perim[0]][perim[1]];
      }
    }

    for(auto vv : vals){
      if(fabs(vv) > threshold) {
        threshR = R;
        break;
      }
    }
    return threshR;
  }


  Int ZernikeCalc::fillAperture(Vector<Vector<double>> *ampR, Vector<Vector<double>> *ampI,
                                Vector<Vector<int>> *index, Vector< Vector<float> > *xCoords,
                                Vector< Vector<float> > *yCoords, const int xSize, const int ySize,
                                ApertureCalcParams *ap)
  {

    IPosition shape(ap->aperture->shape());

    Array<Complex> tmpImg(shape);
    ap->aperture->get(&tmpImg);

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
      //if ((ampR->size() != m->size()) && (m->size() != n->size())) {
      if (((*ampR)[ss].size() != (*index)[ss].size()) && ((*ampI)[ss].size() != (*index)[ss].size())) {
        throw length_error("ampR, ampI, and index vectors should be identical length");
      }

      zernikeTermLookup(&(*ampR)[ss], xCoords, yCoords, xSize, ySize, &zReal);
      zernikeTermLookup(&(*ampI)[ss], xCoords, yCoords, xSize, ySize, &zImag);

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
        for(int ik=(ap->ny-ySize)/2+1; ik < (ap->ny + ySize)/2+1; ik++) {
          for(int il=(ap->nx-xSize)/2+2; il < (ap->nx + xSize)/2+2; il++) {
            int zk = ik - (ap->ny-ySize)/2 - 1;
            int zl = il - (ap->nx-xSize)/2 - 2;

            //tmpImg[ii][ij][ik][il] =  tmpImg[ii][ij][ik][il]  + zTerm[zl][zk];
            tmpImg[ii][ij][ik][il] =  tmpImg[ii][ij][ik][il]  + zTerm[ii][zk][zl];
          }
        }
      }
    }

    // Null aperture and get normalized, fractional radius of nulling
    // to scale ap->dx and ap->dy
    //nullAperture(m, n, ampR, ampI, xCoords, yCoords, ySize, xSize, &zTerm);

    ap->aperture->put(tmpImg);

    return 0;
  }


  Int ZernikeCalc::computePixelValuesZ(int nx, int ny,
                                       Vector< Vector<float> > *xCoords, Vector< Vector<float> > *yCoords, float posang)
  {
    float dx, dy;

    // 2 is the total interval across which the Zernike is defined,
    // i.e., from (-1, 1).
    // But only n-1 steps between (-1, 1) since the last element
    // should always be 1.
    dx = 2./(nx-1);
    dy = 2./(ny-1);

    for(int xx = 0; xx < nx-1; xx++) {
      for(int yy = 0; yy < ny; yy++){

        (*xCoords)[xx][yy] = -1 + xx*dx;
      }
    }

    for(int xx = 0; xx < nx; xx++) {
      for(int yy = 0; yy < ny-1; yy++){
        (*yCoords)[xx][yy] = -1 + yy*dy;
      }
    }

    //// This effectively replicates numpy.meshgrid
    //for(int xx = 0; xx < nx-1; xx++) {
    //  for(int yy = 0; yy < ny-1; yy++){

    //    (*xCoords)[xx][yy] = -1 + xx*dx;
    //    (*yCoords)[xx][yy] = -1 + yy*dy;
    //  }
    //}

    // Last element should be 1
    for(int xx = 0; xx < nx; xx++) {
      (*yCoords)[xx][ny-1] = 1;
    }

    for(int yy = 0; yy < ny; yy++) {
      (*xCoords)[nx-1][yy] = 1;
    }

    // Coeffs are modelled in numpy but generated in CASA. This causes a rotation of pi/2 which
    // needs to be taken out before doing the PA rotate.
    posang += M_PI/2.;

    cerr << "Position Angle of ZC CF is : "<< posang*180/3.14 << " degrees  or " << posang << " radians"<<endl;
    if(posang != 0) {
      double c = cos(posang);
      double s = sin(posang);
      for(int ii = 0; ii < nx; ii++) {
        for(int jj = 0; jj < ny; jj++){

          float x = (*xCoords)[ii][jj];
          float y = (*yCoords)[ii][jj];
          (*xCoords)[ii][jj] = x*c - y*s;
          (*yCoords)[ii][jj] = x*s + y*c;
        }
      }
    }

    return 0;
  }



  //Int ZernikeCalc::calculateApertureZ(ApertureCalcParams *ap, Vector< Vector<float> > *xCoords,
  //										Vector< Vector<float> > *yCoords, const int xSize, const int ySize, string filename, int inStokes)
  //{
  //	/* Write function to sum individual Zernike surfaces with the
  //	 * appropriate amplitudes */

  //	return 0;
  //}


  /* buildApertureZ contructs the aperture image within ApertureCalcParams,
   * i.e., ap->aperture. The meat of the computation sits within
   * calculateApertureZ, which reads from a text file that contains the Zernike
   * powers as a function of frequency and polarization, and fills the
   * appropriate plane in ap->aperture
   */
   string ZernikeCalc::checkCsvExistence(string telescopeName) {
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

  Int ZernikeCalc::buildApertureZ(ApertureCalcParams *ap) {


    string telescope_name = "EVLA";
    string name = refim::SynthesisUtils::getenv("TNAME",telescope_name);

    if (name != ""){
      telescope_name = name;
    }
    ap->telescopeName = telescope_name;

    int xSize, ySize;
    string filename;

    filename = checkCsvExistence(ap->telescopeName);

    float dx;
    float dy;

    double lambda = 299792458/(ap->freq * 1e9);
    double dxl = ap->dx/lambda; // get dx in lambda

    // Trim the size of zTerm to be the smallest bounding box around the
    // aperture
    if ((ap->telescopeName == "EVLA") || (ap->telescopeName == "VLA")){
      // Each pixel from holograhy is 1.166' over a 128x128 grid
      // Therefore in UV space each pixel is 23.0337 lambda
      double dx_ratio = (23.0337/ap->oversamp)/dxl; // Each pixel should be oversampled

      cout << "Old ap->dx " << ap->dx << " " << ap->dy << endl;

      ap->dx = ap->dx * dx_ratio;
      ap->dy = ap->dy * dx_ratio;

      cout << "New ap->dx " << ap->dx << " " << ap->dy << endl;

      dx = ap->dx;
      dy = ap->dy;

      //filename.append("/EVLA_avg_zcoeffs_SBand_lookup.csv");
      xSize = floor(VLA_L0.antDia/dx);
      ySize = floor(VLA_L0.antDia/dy);
    }
    else if (ap->telescopeName == "MeerKAT"){
      // Each pixel from holograhy is 4.651' over a 128x128 grid
      // Therefore in UV space each pixel is 5.7746 lambda

      double dx_ratio = (5.7746/ap->oversamp)/dxl; // Each pixel should be oversampled

      cout << "Old ap->dx " << ap->dx << " " << ap->dy << endl;

      dx = ap->dx;
      dy = ap->dy;

      cout << "New ap->dx " << ap->dx << " " << ap->dy << endl;

      //filename.append("/MeerKAT_avg_zcoeffs_LBand_lookup.csv");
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

    for(int ii=0; ii < xSize; ii++) {
        xCoords[ii].resize(ySize);
        yCoords[ii].resize(ySize);
    }

    computePixelValuesZ(xSize, ySize, &xCoords, &yCoords, ap->pa);

    // Complain if zernike coeff file doesn't exist
    struct stat buffer;
    if (stat(filename.c_str(), &buffer)){
      //if (!boost::filesystem::exists(boost::filesystem::path(filename))) {
      char *buff = new char(1000);
      snprintf(buff, sizeof(buff), "File %s does not exist.\n", filename);
      throw(AipsError(buff));
      delete(buff);
    }


    Vector<Vector<double>> ampR;
    Vector<Vector<double>> ampI;
    //Vector<int> m;
    //Vector<int> n;
    Vector<Vector<int>> index;

    readCoeffsFileLookup(ap, filename, &ampR, &ampI, &index);
    fillAperture(&ampR, &ampI, &index, &xCoords, &yCoords, xSize, ySize, ap);

    //calculateApertureZ(ap, &xCoords, &yCoords, xSize, ySize, filename, inStokes);

    return 0;
  }


  /*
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


    cout << "Requested freq " << ap->freq << endl;
    cout << "Closest freq " << closestFreq << endl;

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

    //for (uint tt = 0; tt < nZern; tt++) {
    //	(*ampR)[tt] /= maxR;
    //	(*ampI)[tt] /= maxI;
    //}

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

    if (((*m)[tt] == 0) and ((*n)[tt] <= 2)) {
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
  */


  //Int ZernikeCalc::nullAperture(Vector< Vector<double> > *lowOrderZern, int xSize, int ySize, Vector< Vector<Complex> > *zTerm)
  //{
  //	// Calculate first radius where value drops below 6% of peak and null after that

  //	int cx = xSize/2;
  //	int cy = ySize/2;

  //	int minRad = 0;

  //	/*
  //	Vector<double> diffs;
  //	diffs.resize(xSize-1);
  //	fill(diffs.begin(), diffs.end(), 0);

  //	// Find the location on either side of the centre where the slope turns over
  //	//for(int ii = 0; ii < xSize; ii++){
  //	//	diffs[ii].resize(ySize);
  //	//}

  //	for(int ii = 1; ii < xSize-1; ii++){
  //		diffs[ii-1] = fabs((*lowOrderZern)[ii][cy] - (*lowOrderZern)[ii-1][cy]);
  //		cout << diffs[ii-1] << endl;
  //		//for(int jj = 1; jj < ySize; jj++){
  //		//	diffs[ii][jj] = (*lowOrderZern)[ii][jj] - (*lowOrderZern)[ii-1][jj-1];
  //		//}
  //	}
  //	*/


  //	for(int ii = 1; ii < cx; ii++) {
  //		double abs1 = (*lowOrderZern)[cx-ii][cy];
  //		double abs2 = (*lowOrderZern)[cx-(ii-1)][cy];

  //		if (abs2 < abs1){
  //			minRad = ii-1;
  //			break;
  //		}
  //
  //		abs1 = (*lowOrderZern)[cx+ii][cy];
  //		abs2 = (*lowOrderZern)[cx+(ii-1)][cy];

  //		if (abs2 < abs1){
  //			minRad = ii-1;
  //			break;
  //		}
  //	}

  //	//for(int ii = 0; ii < cx; ii++) {
  //	//	double diffneg = fabs((*lowOrderZern)[cx-ii][cy]);
  //	//	double diffpos = fabs((*lowOrderZern)[cx+ii][cy]);

  //	//	if(((diffneg <= diff) and (diffneg != 0)) or ((diffpos <= diff) and (diffpos != 0))){
  //	//		diff = min(diffneg, diffpos);
  //	//		minRadX = ii;
  //	//	}
  //	//}

  //	// Although the pixels along X and Y don't have any phase-blowups,
  //	// typically the pixels along the circumference at a radius of minRad
  //	// do have bad phases, so reduce minRad by one to get these as well.
  //	//minRad = minRadX;

  //	for(int ii = 0; ii < xSize; ii++){
  //		for(int jj = 0; jj < ySize; jj++) {
  //			if (sqrt((pow((ii-cx),2)+pow((jj-cy),2))) >= minRad)
  //				(*zTerm)[ii][jj] = 0;
  //		}
  //	}

  //	return minRad;
  //}




};
