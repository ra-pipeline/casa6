//# ZernikeCalc2.h: Definition for ZernikeCalc2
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

#ifndef SYNTHESIS_ZERNIKECALC2_H
#define SYNTHESIS_ZERNIKECALC2_H


#include <casacore/casa/OS/Timer.h>
#include <synthesis/TransformMachines2/ZernikePolyCalc.h>
#include <synthesis/TransformMachines/BeamCalc.h>
#include <casacore/measures/Measures/Stokes.h>

using namespace std;
using namespace casacore;
namespace casa{

  // XXX TODO: Convert n, m, ampR, ampI to vectors to be dynamically sized
  // given user initialization list

  // typedef struct {
  //   int pol; // polarization enumerated type is a temporary fix
  //   int spw; // 0...N
  //   int antType; // Index to distinguish antenna types for hetero array
  //   float bandNumber; // To traverse an enum of the bands to be setup later.
  //   float freq; // In Hz
  //   float antDia; // In metres

  // } ZernikeCalcCoeffs2;

  // extern ZernikeCalcCoeffs2 VLA;
  // extern ZernikeCalcCoeffs2 MeerKAT_Y0;

  // typedef struct 
  // {
  //   casacore::Int oversamp;			/* average this many points per cell */
  //   casacore::TempImage<casacore::Complex> *aperture;	/* Jones planes [Nx,Ny,NStokes,NFreq]*/
  //   casacore::Double x0, y0;			/* center of cell 0, 0, meters */
  //   casacore::Double dx, dy;			/* increment in meters */
  //   casacore::Int nx, ny;			/* calculation plane size in cells */
  //   /* last cell is at coordinates:
  //      X = x0 + (nx-1)*dx
  //      Y = y0 + (ny-1)*dy
  //   */
  //   casacore::Double pa;			/* Parallactic angle, radians */
  //   casacore::Double freq;			/* GHz */
  //   casacore::Int band;
  //   string telescopeName;
  // } ApertureCalcParams;

  // enum VLAZernCalcBandCode{
  // 			   ZernCalc_VLA_L = 0,
  // 			   ZernCalc_VLA_C,
  // 			   ZernCalc_VLA_X,
  // 			   ZernCalc_VLA_U,
  // 			   ZernCalc_VLA_K,
  // 			   ZernCalc_VLA_Q,
  // 			   ZernCalc_VLA_4,
    
  // 			   VLAZernCalc_NumBandCodes	/* this line last */
  // };

  // enum EVLAZernCalcBandCode{
  // 			    ZernCalc_EVLA_L = 0,
  // 			    ZernCalc_EVLA_S,
  // 			    ZernCalc_EVLA_C,
  // 			    ZernCalc_EVLA_X,
  // 			    ZernCalc_EVLA_U,
  // 			    ZernCalc_EVLA_K,
  // 			    ZernCalc_EVLA_A,
  // 			    ZernCalc_EVLA_Q,
  // 			    ZernCalc_EVLA_4,
    
  // 			    EVLAZernCalc_NumBandCodes	/* this line last */
  // };


  // enum ALMAZernCalcBandCode{
  // 			    ZernCalc_ALMA_1 = 0,
  // 			    ZernCalc_ALMA_2,
  // 			    ZernCalc_ALMA_3,
  // 			    ZernCalc_ALMA_4,
  // 			    ZernCalc_ALMA_5,
  // 			    ZernCalc_ALMA_6,
  // 			    ZernCalc_ALMA_7,
  // 			    ZernCalc_ALMA_8,
  // 			    ZernCalc_ALMA_9,
  // 			    ZernCalc_ALMA_10,
    
  // 			    ALMAZernCalc_NumBandCodes	/* this line last */
  // };

  // enum UGMRTZernCalcBandCode{
  // 			     ZernCalc_UGMRT_1 = 0,
  // 			     ZernCalc_UGMRT_2,
  // 			     ZernCalc_UGMRT_3,
  // 			     ZernCalc_UGMRT_4,
  // 			     ZernCalc_UGMRT_5,
    
  // 			     UGMRTZernCalc_NumBandCodes	/* this line last */
  // };

  // enum MeerKATZernCalcBandCode{
  // 			       ZernCalc_MeerKAT_L=0,
  // 			       ZernCalc_MeerKAT_UHF,

  // 			       MeerKATZernCalc_NumBandCodes
  // };
  
  // extern casacore::Double VLABandMinFreqDefaults[VLAZernCalc_NumBandCodes];
  // extern casacore::Double VLABandMaxFreqDefaults[VLAZernCalc_NumBandCodes];

  // extern casacore::Double EVLABandMinFreqDefaults[EVLAZernCalc_NumBandCodes];
  // extern casacore::Double EVLABandMaxFreqDefaults[EVLAZernCalc_NumBandCodes];

  // extern casacore::Double ALMABandMinFreqDefaults[ALMAZernCalc_NumBandCodes];
  // extern casacore::Double ALMABandMaxFreqDefaults[ALMAZernCalc_NumBandCodes];

  // extern casacore::Double UGMRTBandMinFreqDefaults[UGMRTZernCalc_NumBandCodes];
  // extern casacore::Double UGMRTBandMaxFreqDefaults[UGMRTZernCalc_NumBandCodes];

  // extern casacore::Double MeerKATBandMinFreqDefaults[MeerKATZernCalc_NumBandCodes];
  // extern casacore::Double MeerKATBandMaxFreqDefaults[MeerKATZernCalc_NumBandCodes];

// The purpose of the class ReadCSV is to read the CSV file for a given band. It is easier
// to perform numerical operations inside as a function of per-band and look for nearest freq inside
// the readcoeffsfile function

  
  class ReadCoeffCSV
  {
  public:
    ReadCoeffCSV(string fileName):fileName(), stokesVal(0), zIdx(0), nearestFreq(0), coeffReal(0), coeffImag(0) 
      {
        ifstream fptr;
      
        fptr.open(fileName, ios::in);
        if(!fptr.is_open()){
          string errmsg;
          errmsg = "Coefficient file not found for the telescope" ;
          throw AipsError(errmsg);
        }
        else{
          stokesVal.resize(0);
          nearestFreq.resize(0);
          zIdx.resize(0);
          coeffReal.resize(0);
          coeffImag.resize(0);
          string line;
          std::getline(fptr,line); // This is to skip the first value of the coeff file.
          while(std::getline(fptr, line))
          {
            vector<string> row;
            row.resize(0);
            stringstream s(line);
            char delim = ',';
            string word;
            while(getline(s,word,delim))
            {
              row.push_back(word);
            }
            stokesVal.push_back(std::stoi(row.at(0)));
            nearestFreq.push_back(std::stof(row.at(1)));
            zIdx.push_back(std::stoi(row.at(2)));
            coeffReal.push_back(std::stof(row.at(3)));
            coeffImag.push_back(std::stof(row.at(4)));
          }
	
        }
     
    };
    ~ReadCoeffCSV(){};
    string fileName;
    vector<int> stokesVal, zIdx;
    vector<float> nearestFreq, coeffReal, coeffImag;

  };
  
  class ZernikeCalc2 
  {
  public:

    ZernikeCalc2():ap(),ZPC_p()
    {
      ZPC_p = new ZernikePolyCalc;
    };
    ~ZernikeCalc2() {}

    ZernikeCalc2& operator=(const ZernikeCalc2& other);
    int buildAperture(casa::ApertureCalcParams& ap);

  private:

    int fillAperture(Vector<Vector<double>>& ampR, Vector<Vector<double>>& ampI,
		     Vector<Vector<int>>& index, Vector< Vector<float> >& xCoords,
		     Vector< Vector<float> >& yCoords, const int xSize, const int ySize,
		     ApertureCalcParams& ap);

    
    int calculateAperture(ApertureCalcParams& ap, Vector< Vector<float> >& xCoords,
			  Vector< Vector<float> >& yCoords, const int xSize, const int ySize, string filename);
    int computePixelValues(int nx, int ny, Vector< Vector<float> >& xCoords, Vector< Vector<float> >& yCoords, float posang);
    int readCoeffsFile(ApertureCalcParams& ap, string filename, Vector<double>& ampR, Vector<double>& ampI, Vector<int>& m,
		       Vector<int>& n, int inStokes);

    int readCoeffsFileLookup(ApertureCalcParams& ap, string filename, Vector<Vector<double>>& ampR, Vector<Vector<double>>& ampI,
			     Vector<Vector<int>>& index, Vector<Vector<double>> &eta);
    string checkCsvExistence(string telescopeName);
    // int nullAperture(Vector< Vector<double> >& lowOrderZern, int xSize, int ySize, Vector< Vector<complex> >& zTerm);


    casa::ApertureCalcParams ap;
    casacore::CountedPtr< ZernikePolyCalc > ZPC_p;
    //const double ratio = 0.9; // Magic number
    const double VLA_dia = 25.0;
    const double MeerKAT_dia = 13.5;
    
  };
};

#endif
