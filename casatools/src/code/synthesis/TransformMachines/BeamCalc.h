//# VLAIlluminationConvFunc.h: Definition for VLAIlluminationConvFunc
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
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#ifndef SYNTHESIS_BEAMCALC_H
#define SYNTHESIS_BEAMCALC_H

//#include <casa/complex.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Exceptions.h>
#include <casacore/casa/Logging/LogIO.h>

namespace casa
{

#define MAXGEOM 2000

  typedef struct 	/* all dimensions in meters, GHz */
  {
    char name[16];	/* name of antenna, e.g., VLA */
    char bandName[16];
    double sub_h;	/* subreflector vertex height above primary vertex */
    double feedpos[3];	/* position of feed */
    double subangle;	/* angle subtended by the subreflector */
    double legwidth;	/* strut width */
    double legfoot;		/* distance from optic axis of leg foot */
    double legapex;		/* hight of leg intersection */
    double Rhole;		/* radius of central hole */
    double Rant;		/* antenna radius */
    double reffreq;		/* a reference frequency */
    double taperpoly[5];	/* polynomial expanded about reffreq */
    int ntaperpoly;		/* number of terms in polynomial */
    
    double astigm_0;     /* astigmatism: coefficient of Zernike Polyn. Z6 a.k.a. 0-90 */
    double astigm_45;    /* astigmatism: coefficient of Zernike Polyn. Z5 a.k.a. 45-135 */

    /* to be added later
       casacore::Double focus;
       casacore::Double dfeedpos[3];
       casacore::Double dsub_z;
    */
  } BeamCalcGeometry;
  
  typedef struct 
  {
    int oversamp;			/* average this many points per cell */
    casacore::ImageInterface<casacore::Complex> *aperture=nullptr;	/* Jones planes [Nx,Ny,NStokes,NFreq]*/
    std::shared_ptr<casacore::ImageInterface<casacore::Complex> > apertureptr;
    double x0, y0;			/* center of cell 0, 0, meters */
    double dx, dy;			/* increment in meters */
    int nx, ny;			/* calculation plane size in cells */
    /* last cell is at coordinates:
       X = x0 + (nx-1)*dx
       Y = y0 + (ny-1)*dy
    */
    double pa;			/* Parallactic angle, radians */
    double freq;			/* GHz */
    int band;
  } ApertureCalcParams;

  /*
   * calcAntenna parameters
   */
  typedef struct
  {
    double sub_h;               /* height of subreflector (on axis) */
    double feed[3];             /* position of the feed */
    double feeddir[3];          /* unit vector pointing along feed */
    double pfeeddir[3];         /* same as above after pathology applied */
    double radius;              /* antenna radius (m) */
    double K;
    double deltar;
    double zedge;               /* height at the edge of the dish */
    double bestparabola;        /* best fit parabola quadratic coef */
    double ftaper;              /* taper of feed */
    double thmax;               /* maximum angle of feed */
    double fa2pi;
    double legwidth;
    double legfoot, legfootz;
    double legapex;
    double legthick;
    double hole_radius;
    double freq, lambda;
    double astigm_0;     /* astigmatism: coefficient of Zernike Polyn. Z6 a.k.a. 0-90 */
    double astigm_45;    /* astigmatism: coefficient of Zernike Polyn. Z5 a.k.a. 45-135 */
    double dir[3];
    double hhat[3], vhat[3];   /* unit vectors orthogonal to dir */
    double z[MAXGEOM];
    double m[MAXGEOM];
    double k[3];
    int ngeom;
    char name[16];
    int gridsize;
  } calcAntenna;
  
  typedef struct
  {
    double subrot[3][3];        /* 3x3 matrix rotating x,y,z or nx,ny,nz */
    double feedrot[3][3];       /* 3x3 matrix rotating x,y,z or nx,ny,nz */
    double subshift[3];         /* 3 length vector */
    double feedshift[3];        /* 3 length vector */
    double subrotpoint[3];      /* 3 vector describing point to rotate sub. */
    double az_offset;           /* azimuth pointing offset (radians) */
    double el_offset;           /* elevation pointing offset (radians) */
    double phase_offset;        /* DC offset in phase (radians) */
    double focus;               /* meters out of focus toward subreflector */
  } Pathology;
  
  typedef struct
  {
    double aper[6];             /* aperture x, y, z, nx, ny, nz */
    double dish[6];             /* dish x, y, z, nx, ny, nz */
    double sub[6];              /* subreflector x, y, z, nx, ny, nz */
    double feed[3];             /* feed x, y, z */
  } Ray;

  enum VLABeamCalcBandCode{
    BeamCalc_VLA_L = 0,
    BeamCalc_VLA_C,
    BeamCalc_VLA_X,
    BeamCalc_VLA_U,
    BeamCalc_VLA_K,
    BeamCalc_VLA_Q,
    BeamCalc_VLA_4,
    
    VLABeamCalc_NumBandCodes	/* this line last */
  };

  enum EVLABeamCalcBandCode{
    BeamCalc_EVLA_L = 0,
    BeamCalc_EVLA_S,
    BeamCalc_EVLA_C,
    BeamCalc_EVLA_X,
    BeamCalc_EVLA_U,
    BeamCalc_EVLA_K,
    BeamCalc_EVLA_A,
    BeamCalc_EVLA_Q,
    BeamCalc_EVLA_4,
    
    EVLABeamCalc_NumBandCodes	/* this line last */
  };


  enum ALMABeamCalcBandCode{
    BeamCalc_ALMA_1 = 0,
    BeamCalc_ALMA_2,
    BeamCalc_ALMA_3,
    BeamCalc_ALMA_4,
    BeamCalc_ALMA_5,
    BeamCalc_ALMA_6,
    BeamCalc_ALMA_7,
    BeamCalc_ALMA_8,
    BeamCalc_ALMA_9,
    BeamCalc_ALMA_10,
    
    ALMABeamCalc_NumBandCodes	/* this line last */
  };

  extern double VLABandMinFreqDefaults[VLABeamCalc_NumBandCodes];
  extern double VLABandMaxFreqDefaults[VLABeamCalc_NumBandCodes];
  extern BeamCalcGeometry VLABeamCalcGeometryDefaults[VLABeamCalc_NumBandCodes];
  extern double EVLABandMinFreqDefaults[EVLABeamCalc_NumBandCodes];
  extern double EVLABandMaxFreqDefaults[EVLABeamCalc_NumBandCodes];
  extern BeamCalcGeometry EVLABeamCalcGeometryDefaults[EVLABeamCalc_NumBandCodes];
  extern double ALMABandMinFreqDefaults[ALMABeamCalc_NumBandCodes];
  extern double ALMABandMaxFreqDefaults[ALMABeamCalc_NumBandCodes];
  extern BeamCalcGeometry ALMABeamCalcGeometryDefaults[ALMABeamCalc_NumBandCodes];

  class BeamCalc
  {
  public:

    // This is a SINGLETON class
    static BeamCalc* Instance( const casacore::String repopath="");

    void setBeamCalcGeometries(const casacore::String& obsName, // (the observatory name, e.g. "ALMA" or "ACA")
			       const casacore::String& antennaType = "STANDARD",
			       const casacore::MEpoch& obsTime = casacore::MEpoch(casacore::Quantity(50000., "d")),
			       const casacore::String& otherAntRayPath=""); // override the AntennaResponses casacore::Table in Observatories

    int getBandID(const double freq, // in Hz 
			    const casacore::String& obsname,
			    const casacore::String& bandName,
			    const casacore::String& antennaType="STANDARD",
			    const casacore::MEpoch& obsTime = casacore::MEpoch(casacore::Quantity(50000., "d")),
			    const casacore::String& otherAntRayPath=""); // override the AntennaResponses casacore::Table in Observatories 

    int calculateAperture(ApertureCalcParams *ap);
    int calculateAperture(ApertureCalcParams *ap, const int& whichStokes);
    int calculateApertureLinPol(ApertureCalcParams *ap, const int& whichStokes);

  protected:
    BeamCalc(const casacore::String repopath="");
    
  private:

  void computePixelValues(const ApertureCalcParams *ap, const calcAntenna *a, const Pathology *p,
			  const double &L0, casacore::Complex *Er, casacore::Complex *El, 
			  const int &i, const int &j);
  void computePixelValues(const ApertureCalcParams *ap, 
			  const calcAntenna *a, const Pathology *p,
			  const double &L0,
			  casacore::Complex *Er, casacore::Complex *El,
			  const int &i, const int &j,
			  const int& whichStokes);
  void computePixelValuesLinPol(const ApertureCalcParams *ap, 
				const calcAntenna *a, const Pathology *p,
				const double &L0,
				casacore::Complex *Ex, casacore::Complex *Ey,
				const int &i, const int &j,
				const int& whichStokes);
    //normalizes a "vector" of 3 Doubles in the vector sense
    inline void norm3(double *v)
    {
      double s;
      s = sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
      v[0] /= s;
      v[1] /= s;
      v[2] /= s;
    }

    calcAntenna *newAntenna(double sub_h, double feed_x, double feed_y, double feed_z,
			    double ftaper, double thmax, const char *geomfile);

    void deleteAntenna(calcAntenna *a);

    void Antennasetfreq(calcAntenna *a, double freq);

    void Antennasetdir(calcAntenna *a, const double *dir);

    // sets feeddir after pathology is considered 
    void alignfeed(calcAntenna *a, const Pathology *p);

    void getfeedbasis(const calcAntenna *a, double B[3][3]);

    void Efield(const calcAntenna *a, const casacore::Complex *pol, casacore::Complex *E);

    int Antennasetfeedpattern(calcAntenna *a, const char *filename, double scale);

    calcAntenna *newAntennafromApertureCalcParams(ApertureCalcParams *ap);

    int dishvalue(const calcAntenna *a, double r, double *z, double *m);

    int astigdishvalue(const calcAntenna *a, double x, double y, double *z, double *m); 

    // Returns position of subreflector piece (x, y, z) and
    // its normal (u, v, w)
    int subfromdish(const calcAntenna *a, double x, double y, double *subpoint);

    int dishfromsub(const calcAntenna *a, double x, double y, double *dishpoint);

    void printAntenna(const calcAntenna *a);

    Ray* newRay(const double *sub);

    void deleteRay(Ray *ray);

    Pathology* newPathology();

    Pathology* newPathologyfromApertureCalcParams(ApertureCalcParams *ap);

    void deletePathology(Pathology *P);

    void normvec(const double *a, const double *b, double *c);

    double dAdOmega(const calcAntenna *a, const Ray *ray1, const Ray *ray2,
		    const Ray *ray3, const Pathology *p);

    double dOmega(const calcAntenna *a, const Ray *ray1, const Ray *ray2,
		  const Ray *ray3, const Pathology *p);

    double Raylen(const Ray *ray);

    void Pathologize(double *sub, const Pathology *p);

    void applyPathology(Pathology *P, calcAntenna *a);

    void intersectdish(const calcAntenna *a, const double *sub, const double *unitdir,
		       double *dish, int niter);

    void intersectaperture(const calcAntenna *a, const double *dish, 
			   const double *unitdir, double *aper);

    double feedfunc(const calcAntenna *a, double theta);

    double feedgain(const calcAntenna *a, const Ray *ray, const Pathology *p);

    Ray* trace(const calcAntenna *a, double x, double y, const Pathology *p);

    void tracepol(casacore::Complex *E0, const Ray *ray, casacore::Complex *E1);

    int legplanewaveblock(const calcAntenna *a, double x, double y);

    int legplanewaveblock2(const calcAntenna *a, const Ray *ray);

    int legsphericalwaveblock(const calcAntenna *a, const Ray *ray);

    void copyBeamCalcGeometry(BeamCalcGeometry* to, BeamCalcGeometry* from);

    static BeamCalc* instance_p;

    casacore::String obsName_p;
    casacore::String antType_p;
    casacore::MEpoch obsTime_p;
    unsigned int BeamCalc_NumBandCodes_p;
    casacore::Vector<BeamCalcGeometry> BeamCalcGeometries_p;
    casacore::Vector<double> bandMinFreq_p; // in Hz
    casacore::Vector<double> bandMaxFreq_p; // in Hz
    casacore::String antRespPath_p;
    casacore::String repoPath_p;

    static const double METER_INCH;
    static const double INCH_METER;
    static const double NS_METER;
    static const double METER_NS;
    static const double DEG_RAD;
    static const double RAD_DEG;

  };
  
};

#endif
