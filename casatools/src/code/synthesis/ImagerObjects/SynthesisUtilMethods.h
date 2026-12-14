//# SynthesisUtilMethods.h: Imager functionality sits here; 
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//#
//# $Id$

#ifndef SYNTHESIS_SYNTHESISUTILS_H
#define SYNTHESIS_SYNTHESISUTILS_H

#include <string>

#include <casacore/casa/aips.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/casa/Quanta/QuantumHolder.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/measures/Measures/MFrequency.h>
#include <casacore/casa/Utilities/DataType.h>
#include <stdcasa/StdCasa/CasacSupport.h>
#include <casacore/coordinates/Coordinates/Projection.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/scimath/Mathematics/GaussianBeam.h>

#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/VisibilityIterator2.h>
//#include <synthesis/ImagerObjects/TmpSwitch.h>

namespace casa { //# NAMESPACE CASA - BEGIN

  class SynthesisParams;
  class SynthesisParamsImage;
  class SynthesisParamsSelect;
  
  class SynthesisUtilMethods
  {
  public:
    enum VBSTATES {NOVALIDROWS=-1};
    // Default constructor

    SynthesisUtilMethods();
    ~SynthesisUtilMethods();
    
    // All functions here are stand-alone, self-contained methods.
    
    
    // Partitioning syntax for Selection parameters
    //
    // casacore::Input casacore::Record (example) :
    //  { 'ms0' : { 'msname':xxx1, 'spw':yyy } ,
    //     'ms1' : { 'msname':xxx2, 'spw':yyy } }
    //
    //  Output casacore::Record (example for partitioning on spw) : 
    //  { '0' : { 'ms0' : { 'msname':xxx1, 'spw':yyy1 } ,
    //              'ms1' : { 'msname':xxx2, 'spw':yyy1 }    }
    //    '1' : { 'ms0' : { 'msname':xxx1, 'spw':yyy2 } ,
    //               'ms1' : { 'msname':xxx2, 'spw':yyy2 }   }   }
    
    // casacore::Data partitioning rules for CONTINUUM imaging
    casacore::Record continuumDataPartition(casacore::Record &selpars, const int npart);
    
    // casacore::Data partitioning rules for CUBE imaging
    //uniform contiguous partition in frequency step
    // Note that the spw selection will have a "-1"
    //if there is no overlap in the data selection provided and 
    // frequency range provided
    static casacore::Record cubeDataPartition(const casacore::Record &selpars, const int npart, const double freqBeg, const double freqEnd, const casacore::MFrequency::Types eltype=casacore::MFrequency::LSRK);

    // freqBeg and freqEnd are frequency range  of the sub image cubes defined in frame set here
    // number of partions is obviously the length of freqBeg and freqEnd 
    // Use this for non uniform width of imge frequencies
    static casacore::Record cubeDataPartition(const casacore::Record& selpars, const casacore::Vector<double>& freqBeg, const casacore::Vector<double>& freqEnd, const casacore::MFrequency::Types frame=casacore::MFrequency::LSRK);
    
    //casacore::CoordinateSystem and number of channels of original cube is passed in 
    //Output record is the ms's and data selection for each part.
    // also the casacore::Vector of outCsys and outnChan are the  coordinatesystems
    // and nchannel of the sub cube for each part.
    // The image is divided  in n part along spectral channel
    //now if one of the sub cube has no match the  the spw selection will have a "-1"
    //for that part. The caller will have to deal with that for load balancing etc..
    //  Output casacore::Record (example for partitioning on spw) : 
    //  { '0' : { 'ms0' : { 'msname':xxx1, 'spw': '0:5~10' } ,
    //              'ms1' : { 'msname':xxx2, 'spw':'0:20~25' },   
    //                 'nchan': 6, 
    //                 'coordsys': { A record of the coordinatesystem of subcube 0}}
    //    '1' : { 'ms0' : { 'msname':xxx1, 'spw':'0:9~14' } ,
    //               'ms1' : { 'msname':xxx2, 'spw':'0:24~29' },
    //               'nchan':6, 
    //                'coordsys': { A record of the coordinatesystem of subcube 1} }
    //   }
    // the coordsys keyed record can be use in casacore::CoordinateSystem:;restore to reconstrucr
    // it is the same as the parameter outCsys
    static casacore::Record cubeDataImagePartition(const casacore::Record & selpars, const casacore::CoordinateSystem&
				    incsys, const int npart, const int nchannel, 
				    casacore::Vector<casacore::CoordinateSystem>& outCsys,
				    casacore::Vector<int>& outnChan);

    // Image cube partitioning rules for CUBE imaging
    casacore::Record cubeImagePartition(casacore::Record &impars, int npart);
    
    // Validate the supplied VB.  This currently only checks for the
    // existence of at least one non-flagged row and returns the index
    // of the first non-flagged row found. Otherwise returns
    // SynthesisUtilMethods::NOVALIDROWS. This static method is called
    // in the vis-iter loops to block invalid VBs from flowing down
    // the pipes.
    static int validate(const VisBuffer& vb);
    static int validate(const vi::VisBuffer2& vb);


    static int getOptimumSize(const int npix);

    static bool fitPsfBeam(const std::string& imagename="", const int nterms=1, const float psfcutoff=0.35);

    ///The following 4 functions are for mtmfs via cube.
    //convert from/to cube to/from Taylor term images
    static bool taylorCoeffsToCube(const std::string& cubename="",const std::string& mtname="",  const int nterms=1, const std::string& reffreq="");
    static bool cubeToTaylorSum(const std::string& cubename="",const std::string& mtname="",  const int nterms=1, const std::string& reffreq="", const int imtype=0, const float pblimit=0.2);
    ///convert from/to cube pb to reference freq pb on the images
    static bool removeFreqDepPB(const std::string& cubename="", const std::string& mtname="", const float pblimit=0.2);
    static bool applyFreqDepPB(const std::string& cubename="", const std::string& mtname="", const float pblimit=0.2);

    static void getResource(std::string label="", std::string fname="");
    
    // return comprehensible direction string from given MDirection object
    static std::string asComprehensibleDirectionString(casacore::MDirection const &direction);

    // Advise the chanselection needed for the frequency range or
    // give the frequency range for a give spwselection
    // You need to specify the field_id for which this calculation is 
    // being done. 
    // getFreqRange=true then the freqrange in the frame and spwselection  you choose is 
    // returned in freqStart and freqEnd.
    bool adviseChanSel(double& freqStart,
				 double& freqEnd, 
				 const double& freqStep,
				 const casacore::MFrequency::Types& freqframe,
				 casacore::Vector<int>& spw,
				 casacore::Vector<int>& start,
				 casacore::Vector<int>& nchan,
				 const std::string& msname="",
				 const std::string& ephemtab="",
				 const int fieldid=0,
				 const bool getFreqRange=false, 
				 const std::string spwselection="");



    static casacore::Record fillWeightRecord(const std::string& type="natural",
	      const std::string& rmode="norm",
	      const casacore::Quantity& noise=casacore::Quantity(0.0, "Jy"), 
	      const double robust=0.0,
	      const casacore::Quantity& fieldofview=casacore::Quantity(0.0, "arcsec"),
	      const int npixels=0, 
	      const bool multiField=false,
	      const bool useCubeBriggs=false,
	      const std::string& filtertype=std::string("Gaussian"),
	      const casacore::Quantity& filterbmaj=casacore::Quantity(0.0,"deg"),
	      const casacore::Quantity& filterbmin=casacore::Quantity(0.0,"deg"),
	      const casacore::Quantity& filterbpa=casacore::Quantity(0.0,"deg"), const double& fracBW=0.0);
    static void getFromWeightRecord( std::string& type,std::string& rmode,
                                casacore::Quantity& noise,double& robust,
                                casacore::Quantity& fieldofview, int& npixels,
                                bool& multiField,bool& useCubeBriggs,
                                 std::string& filtertype,
                                 casacore::Quantity& filterbmaj,
                                 casacore::Quantity& filterbmin,
                                 casacore::Quantity& filterbpa, double& fracBW, const casacore::Record& inrec);
    

  protected:
    static std::string mergeSpwSel(const casacore::Vector<int>& fspw, const casacore::Vector<int>& fstart, const casacore::Vector<int>& fnchan, const casacore::Matrix<int>& spwsel);

    static casacore::Vector<unsigned int> primeFactors(unsigned int n, bool douniq=true);
    
  private:
    static std::string makeResourceFilename(int pid);

    static std::string g_hostname;
    static std::string g_startTimestamp;
    static const std::string g_enableOptMemProfile;

    static int parseProcStatusLine(const std::string &str);    
    
  };

  class SynthesisParams
  {
  public:
    SynthesisParams(){};
    virtual ~SynthesisParams(){};
    ///As there is no state to copy
    virtual SynthesisParams& operator= (const SynthesisParams& /*other*/){ return *this;};
    virtual void fromRecord(const casacore::Record &inrec)=0;
    virtual void setDefaults()=0;
    virtual std::string verify()const =0 ;
    virtual casacore::Record toRecord() const =0;
  protected:
    // All return strings are error messages. Null if valid.
    std::string readVal(const casacore::Record &rec, std::string id, std::string& val) const ;
    std::string readVal(const casacore::Record &rec, std::string id, int& val) const ;
    std::string readVal(const casacore::Record &rec, std::string id, float& val) const;
    std::string readVal(const casacore::Record &rec, std::string id, bool& val) const ;
    std::string readVal(const casacore::Record &rec, std::string id, casacore::Vector<int>& val) const;
    std::string readVal(const casacore::Record &rec, std::string id, casacore::Vector<float>& val) const ;
    std::string readVal(const casacore::Record &rec, std::string id, casacore::Vector<std::string>& val) const ;
    std::string stringToQuantity(std::string instr, casacore::Quantity& qa) const;
    std::string stringToMDirection(std::string instr, casacore::MDirection& md) const ;
    std::string readVal(const casacore::Record &rec, std::string id, casacore::Quantity& val) const;
    std::string readVal(const casacore::Record &rec, std::string id, casacore::MDirection& val) const ;
    // Others..
    std::string MDirectionToString(casacore::MDirection val) const;
    std::string QuantityToString(casacore::Quantity val) const;
    std::string recordQMToString(const casacore::Record &rec) const ;
  };

  class SynthesisParamsSelect : public SynthesisParams
{
public:

  SynthesisParamsSelect();
  SynthesisParamsSelect(const SynthesisParamsSelect& other);
  ~SynthesisParamsSelect();

  //copy semantics
  virtual SynthesisParamsSelect& operator=(const SynthesisParamsSelect& other);
  void fromRecord(const casacore::Record &inrec);
  void setDefaults();
  std::string verify() const;
  casacore::Record toRecord() const;

  std::string msname, spw, freqbeg, freqend;
  casacore::MFrequency::Types freqframe;
  std::string field, antenna, timestr, scan, obs, state, uvdist,taql,intent;
  bool usescratch,readonly,incrmodel;

  std::string datacolumn;

};


 
  class SynthesisParamsImage: public SynthesisParams {
  public:

    SynthesisParamsImage();
    ~SynthesisParamsImage();

    void fromRecord(const casacore::Record &inrec) override;
    void fromRecord(const casacore::Record &inrec, const bool isSingledish); 
    void setDefaults();

    //need to explicitly declare an = operator if private variables contains arrays
    SynthesisParamsImage& operator=(const SynthesisParamsImage& other);
  
    std::string verify() const override;
    std::string verify(const bool isSingledish) const;
    casacore::Record toRecord()const ;

  
  // Generate casacore::Coordinate System 
  casacore::CoordinateSystem buildCoordinateSystem(ROVisibilityIterator* rvi);

    casacore::CoordinateSystem buildCoordinateSystem(vi::VisibilityIterator2& vi2,
               const std::map<int, std::map<int,
               casacore::Vector<int> > >& chansel,
               casacore::Block<const casacore::MeasurementSet *> mss);

 
    casacore::CoordinateSystem buildCoordinateSystemCore(casacore::MeasurementSet& msobj, 
               casacore::Vector<int> spwids, int fld, 
               double freqmin, double freqmax, 
               double datafstart, double datafend);

    casacore::Vector<int> decideNPolPlanes(const std::string& stokes) const;
    casacore::IPosition shp() const;
    bool getImFreq(casacore::Vector<double>& ChanFreq, casacore::Vector<double>& ChanWidth, 
               double& refPix, std::string& specmode,
               const casacore::MEpoch& obsEpoch, const casacore::MPosition& obsPosition,
               const casacore::Vector<double>& dataChanFreqs,
               const casacore::Vector<double>& dataFreqRes,
               const casacore::MFrequency::Types& dataFrame,
               const casacore::Quantity& qrestfreq, 
               const double& freqmin, const double& freqmax,
               const casacore::MDirection& phaseCenter);
    double getCubeImageStartFreq();
    std::string findSpecMode(const std::string& mode) const;
    std::string MDopToVelString(casacore::Record &rec);
    casacore::Record getcsys() const;
    // check consistency of image parameters when csys record exists and update 
    // accordingly based on csys record 
    casacore::Record updateParams(const casacore::Record &impar);
    //get the moving source direction in frame requested
    casacore::MDirection getMovingSourceDir(const casacore::MeasurementSet& ms,
               const casacore::MEpoch& refEp, const casacore::MPosition& refpos,
               const casacore::MDirection::Types outframe);
  
    // Sky coordinates
    std::string imageName, stokes;
    casacore::Vector<std::string> startModel;
    casacore::Vector<int> imsize;
    casacore::Vector<casacore::Quantity> cellsize;
    casacore::Projection projection;
    bool useNCP;
    casacore::MDirection phaseCenter;
    int phaseCenterFieldId;
    casacore::MPosition obslocation;
  
    // Stokes info
    bool pseudoi;

    // Spectral coordinates ( TT : Add other params here  )
    int nchan, nTaylorTerms, chanStart, chanStep;
    casacore::Quantity freqStart, freqStep, refFreq, velStart, velStep;
    casacore::MFrequency::Types freqFrame;
    casacore::MFrequency mFreqStart, mFreqStep;
    casacore::MRadialVelocity mVelStart, mVelStep;
    casacore::Vector<casacore::Quantity> restFreq;
    std::string start, step, frame, veltype, mode, reffreq, sysvel, sysvelframe;
    casacore::Quantity sysvelvalue;
  
    // private variable to store ref frame defined in casacore::Quantity or casacore::Measure 
    // in start or step parameters and veltype from measure (e.g. casacore::MDoppler)
    std::string qmframe, mveltype;
    std::string tststr;
    // for holding quantity or measure records
    casacore::Record startRecord, stepRecord, reffreqRecord, sysvelRecord, restfreqRecord;
    // optional coordsys record
    casacore::Record csysRecord, csys;
    casacore::Vector<int> imshape;

    //freqframe coversion?
    bool freqFrameValid;

    bool overwrite;

    std::string deconvolver;
    //moving source
    // Moving phase center ? 
    casacore::Quantity distance;
    casacore::MDirection trackDir;
    bool trackSource;
    std::string movingSource;
  };


  class SynthesisParamsGrid: public SynthesisParams
{
public:

  SynthesisParamsGrid();
  ~SynthesisParamsGrid();

  void fromRecord(const casacore::Record &inrec);
  void setDefaults();
  std::string verify() const;
  casacore::Record toRecord() const;

  std::string imageName;

  // FTMachine setup
  std::string gridder, ftmachine, convFunc, vpTable;
  int wprojplanes;
  bool useDoublePrec, useAutoCorr; 
  float padding;

  // Facets for gridding.
  int facets;

  // casacore::Cube chunks for gridding
  int chanchunks;

  // Spectral axis interpolation
  std::string interpolation;

  // Moving phase center ? 
  casacore::Quantity distance;
  casacore::MDirection trackDir;
  bool trackSource;
  std::string movingSource;
  
  // For wb-aprojection ftm.
  bool aTermOn, psTermOn,mTermOn,wbAWP,usePointing, doPBCorr, conjBeams;
  std::string cfCache;
  float computePAStep, rotatePAStep;

  // CAS-12220: PSF mode for PB-aware gridders (mosaic/awproject) —
  // "pbweighted" (default, current PB-baked PSF) or "flat" (PB-free PSF via
  // the flat-kernel gridding path; keeps the PB/weights PB-aware).
  std::string psfMode;

  // For single-dish imaging
  std::string pointingDirCol;
  std::string convertFirst;
  float skyPosThreshold;
  casacore::Vector<float> pointingOffsetSigDev;
  /* std::vector<float> pointingOffsetSigDev; */
  int convSupport;
  casacore::Quantity truncateSize;
  casacore::Quantity gwidth;
  casacore::Quantity jwidth;
  float minWeight;
  bool clipMinMax;

  // Mapper Type.
  std::string mType;

};


  class SynthesisParamsDeconv: public SynthesisParams
{
public:

  SynthesisParamsDeconv();
  ~SynthesisParamsDeconv();

  void fromRecord(const casacore::Record &inrec);
  void setDefaults();
  std::string verify() const;
  casacore::Record toRecord() const;

  std::string imageName, algorithm;
  casacore::Vector<std::string> startModel;
  int deconvolverId; // maybe remove ? It's only to tag summary info.
  int nTaylorTerms; 
  casacore::Vector<float> scales;
  float scalebias;
  std::string maskString;
  std::string maskType;
  casacore::Vector<std::string> maskList;
  std::string autoMaskAlgorithm;
  float pbMask;
  std::string maskThreshold;
  std::string maskResolution;
  float fracOfPeak;
  float maskResByBeam;
  float sidelobeThreshold;
  float noiseThreshold;
  float lowNoiseThreshold;
  float negativeThreshold;
  float smoothFactor;
  float minBeamFrac;
  float cutThreshold;
  int growIterations;
  bool doGrowPrune;
  float minPercentChange;
  bool verbose;
  bool fastnoise;
  float nsigma;
  int nMask;
  bool autoAdjust;
  float fusedThreshold;
  std::string specmode;
  int largestscale;
  // task deconvolve needs to tell siimagestore that we don't need to check for the sumwt image
  bool noRequireSumwt = false;

  // return dictionary size control
  bool fullsummary;
 
  bool interactive;

  casacore::GaussianBeam restoringbeam;
  std::string usebeam;

  };


} //# NAMESPACE CASA - END

#endif
