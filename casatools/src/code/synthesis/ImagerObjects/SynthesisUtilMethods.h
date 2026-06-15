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
#include <stdcasa/CasaSTL/CasaImagerTypes.h>

#include <stdcasa/StdCasa/CasacSupport.h>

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
    // casacore::Input stl::Record (example) :
    //  { 'ms0' : { 'msname':xxx1, 'spw':yyy } ,
    //     'ms1' : { 'msname':xxx2, 'spw':yyy } }
    //
    //  Output stl::Record (example for partitioning on spw) : 
    //  { '0' : { 'ms0' : { 'msname':xxx1, 'spw':yyy1 } ,
    //              'ms1' : { 'msname':xxx2, 'spw':yyy1 }    }
    //    '1' : { 'ms0' : { 'msname':xxx1, 'spw':yyy2 } ,
    //               'ms1' : { 'msname':xxx2, 'spw':yyy2 }   }   }
    
    // casacore::Data partitioning rules for CONTINUUM imaging
    stl::Record continuumDataPartition(stl::Record &selpars, const stl::Int npart);
    
    // casacore::Data partitioning rules for CUBE imaging
    //uniform contiguous partition in frequency step
    // Note that the spw selection will have a "-1"
    //if there is no overlap in the data selection provided and 
    // frequency range provided
    static stl::Record cubeDataPartition(const stl::Record &selpars, const stl::Int npart, const stl::Double freqBeg, const stl::Double freqEnd, const stl::MFrequency::Types eltype=stl::MFrequency::LSRK);

    // freqBeg and freqEnd are frequency range  of the sub image cubes defined in frame set here
    // number of partions is obviously the length of freqBeg and freqEnd 
    // Use this for non uniform width of imge frequencies
    static stl::Record cubeDataPartition(const stl::Record& selpars, const stl::Vector<stl::Double>& freqBeg, const stl::Vector<stl::Double>& freqEnd, const stl::MFrequency::Types frame=stl::MFrequency::LSRK);
    
    //stl::CoordinateSystem and number of channels of original cube is passed in 
    //Output record is the ms's and data selection for each part.
    // also the stl::Vector of outCsys and outnChan are the  coordinatesystems
    // and nchannel of the sub cube for each part.
    // The image is divided  in n part along spectral channel
    //now if one of the sub cube has no match the  the spw selection will have a "-1"
    //for that part. The caller will have to deal with that for load balancing etc..
    //  Output stl::Record (example for partitioning on spw) : 
    //  { '0' : { 'ms0' : { 'msname':xxx1, 'spw': '0:5~10' } ,
    //              'ms1' : { 'msname':xxx2, 'spw':'0:20~25' },   
    //                 'nchan': 6, 
    //                 'coordsys': { A record of the coordinatesystem of subcube 0}}
    //    '1' : { 'ms0' : { 'msname':xxx1, 'spw':'0:9~14' } ,
    //               'ms1' : { 'msname':xxx2, 'spw':'0:24~29' },
    //               'nchan':6, 
    //                'coordsys': { A record of the coordinatesystem of subcube 1} }
    //   }
    // the coordsys keyed record can be use in stl::CoordinateSystem:;restore to reconstrucr
    // it is the same as the parameter outCsys
    static stl::Record cubeDataImagePartition(const stl::Record & selpars, const stl::CoordinateSystem&
				    incsys, const stl::Int npart, const stl::Int nchannel, 
				    stl::Vector<stl::CoordinateSystem>& outCsys,
				    stl::Vector<stl::Int>& outnChan);

    // Image cube partitioning rules for CUBE imaging
    stl::Record cubeImagePartition(stl::Record &impars, stl::Int npart);
    
    // Validate the supplied VB.  This currently only checks for the
    // existence of at least one non-flagged row and returns the index
    // of the first non-flagged row found. Otherwise returns
    // SynthesisUtilMethods::NOVALIDROWS. This static method is called
    // in the vis-iter loops to block invalid VBs from flowing down
    // the pipes.
    static stl::Int validate(const VisBuffer& vb);
    static stl::Int validate(const vi::VisBuffer2& vb);


    static stl::Int getOptimumSize(const stl::Int npix);

    static stl::Bool fitPsfBeam(const stl::String& imagename="", const stl::Int nterms=1, const stl::Float psfcutoff=0.35);

    ///The following 4 functions are for mtmfs via cube.
    //convert from/to cube to/from Taylor term images
    static stl::Bool taylorCoeffsToCube(const stl::String& cubename="",const stl::String& mtname="",  const stl::Int nterms=1, const stl::String& reffreq="");
    static stl::Bool cubeToTaylorSum(const stl::String& cubename="",const stl::String& mtname="",  const stl::Int nterms=1, const stl::String& reffreq="", const stl::Int imtype=0, const stl::Float pblimit=0.2);
    ///convert from/to cube pb to reference freq pb on the images
    static stl::Bool removeFreqDepPB(const stl::String& cubename="", const stl::String& mtname="", const stl::Float pblimit=0.2);
    static stl::Bool applyFreqDepPB(const stl::String& cubename="", const stl::String& mtname="", const stl::Float pblimit=0.2);

    static void getResource(stl::String label="", stl::String fname="");
    
    // return comprehensible direction string from given MDirection object
    static stl::String asComprehensibleDirectionString(stl::MDirection const &direction);

    // Advise the chanselection needed for the frequency range or
    // give the frequency range for a give spwselection
    // You need to specify the field_id for which this calculation is 
    // being done. 
    // getFreqRange=true then the freqrange in the frame and spwselection  you choose is 
    // returned in freqStart and freqEnd.
    stl::Bool adviseChanSel(stl::Double& freqStart,
				 stl::Double& freqEnd, 
				 const stl::Double& freqStep,
				 const stl::MFrequency::Types& freqframe,
				 stl::Vector<stl::Int>& spw,
				 stl::Vector<stl::Int>& start,
				 stl::Vector<stl::Int>& nchan,
				 const stl::String& msname="",
				 const stl::String& ephemtab="",
				 const stl::Int fieldid=0,
				 const stl::Bool getFreqRange=false, 
				 const stl::String spwselection="");



    static stl::Record fillWeightRecord(const stl::String& type="natural", 
	      const stl::String& rmode="norm",
	      const stl::Quantity& noise=stl::Quantity(0.0, "Jy"), 
	      const stl::Double robust=0.0,
	      const stl::Quantity& fieldofview=stl::Quantity(0.0, "arcsec"),
	      const stl::Int npixels=0, 
	      const stl::Bool multiField=false,
	      const stl::Bool useCubeBriggs=false,
	      const stl::String& filtertype=stl::String("Gaussian"),
	      const stl::Quantity& filterbmaj=stl::Quantity(0.0,"deg"),
	      const stl::Quantity& filterbmin=stl::Quantity(0.0,"deg"),
	      const stl::Quantity& filterbpa=stl::Quantity(0.0,"deg"), const stl::Double& fracBW=0.0);
    static void getFromWeightRecord( stl::String& type,stl::String& rmode,
                                stl::Quantity& noise,stl::Double& robust,
                                stl::Quantity& fieldofview, stl::Int& npixels,
                                stl::Bool& multiField,stl::Bool& useCubeBriggs,
                                 stl::String& filtertype,
                                 stl::Quantity& filterbmaj,
                                 stl::Quantity& filterbmin,
                                 stl::Quantity& filterbpa, stl::Double& fracBW, const stl::Record& inrec);
    

  protected:
    static stl::String mergeSpwSel(const stl::Vector<stl::Int>& fspw, const stl::Vector<stl::Int>& fstart, const stl::Vector<stl::Int>& fnchan, const stl::Matrix<stl::Int>& spwsel);

    static stl::Vector<stl::uInt> primeFactors(stl::uInt n, stl::Bool douniq=true);
    
  private:
    static stl::String makeResourceFilename(int pid);

    static stl::String g_hostname;
    static stl::String g_startTimestamp;
    static const stl::String g_enableOptMemProfile;

    static stl::Int parseProcStatusLine(const std::string &str);    
    
  };

  class SynthesisParams
  {
  public:
    SynthesisParams(){};
    virtual ~SynthesisParams(){};
    ///As there is no state to copy
    virtual SynthesisParams& operator= (const SynthesisParams& /*other*/){ return *this;};
    virtual void fromRecord(const stl::Record &inrec)=0;
    virtual void setDefaults()=0;
    virtual stl::String verify()const =0 ;
    virtual stl::Record toRecord() const =0;
  protected:
    // All return strings are error messages. Null if valid.
    stl::String readVal(const stl::Record &rec, stl::String id, stl::String& val) const ;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::Int& val) const ;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::Float& val) const;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::Bool& val) const ;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::Vector<stl::Int>& val) const;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::Vector<stl::Float>& val) const ;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::Vector<stl::String>& val) const ;
    stl::String stringToQuantity(stl::String instr, stl::Quantity& qa) const;
    stl::String stringToMDirection(stl::String instr, stl::MDirection& md) const ;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::Quantity& val) const;
    stl::String readVal(const stl::Record &rec, stl::String id, stl::MDirection& val) const ;
    // Others..
    stl::String MDirectionToString(stl::MDirection val) const;
    stl::String QuantityToString(stl::Quantity val) const;
    stl::String recordQMToString(const stl::Record &rec) const ;
  };

  class SynthesisParamsSelect : public SynthesisParams
{
public:

  SynthesisParamsSelect();
  SynthesisParamsSelect(const SynthesisParamsSelect& other);
  ~SynthesisParamsSelect();

  //copy semantics
  virtual SynthesisParamsSelect& operator=(const SynthesisParamsSelect& other);
  void fromRecord(const stl::Record &inrec);
  void setDefaults();
  stl::String verify() const;
  stl::Record toRecord() const;

  stl::String msname, spw, freqbeg, freqend;
  stl::MFrequency::Types freqframe;
  stl::String field, antenna, timestr, scan, obs, state, uvdist,taql,intent;
  stl::Bool usescratch,readonly,incrmodel;

  stl::String datacolumn;

};


 
  class SynthesisParamsImage: public SynthesisParams {
  public:

    SynthesisParamsImage();
    ~SynthesisParamsImage();

    void fromRecord(const stl::Record &inrec) override;
    void fromRecord(const stl::Record &inrec, const stl::Bool isSingledish); 
    void setDefaults();

    //need to explicitly declare an = operator if private variables contains arrays
    SynthesisParamsImage& operator=(const SynthesisParamsImage& other);
  
    stl::String verify() const override;
    stl::String verify(const stl::Bool isSingledish) const;
    stl::Record toRecord()const ;

  
  // Generate casacore::Coordinate System 
  stl::CoordinateSystem buildCoordinateSystem(ROVisibilityIterator* rvi);

    stl::CoordinateSystem buildCoordinateSystem(vi::VisibilityIterator2& vi2,
               const std::map<stl::Int, std::map<stl::Int,
               stl::Vector<stl::Int> > >& chansel,
               stl::Block<const stl::MeasurementSet *> mss);

 
    stl::CoordinateSystem buildCoordinateSystemCore(stl::MeasurementSet& msobj, 
               stl::Vector<stl::Int> spwids, stl::Int fld, 
               stl::Double freqmin, stl::Double freqmax, 
               stl::Double datafstart, stl::Double datafend);

    stl::Vector<stl::Int> decideNPolPlanes(const stl::String& stokes) const;
    stl::IPosition shp() const;
    stl::Bool getImFreq(stl::Vector<stl::Double>& ChanFreq, stl::Vector<stl::Double>& ChanWidth, 
               stl::Double& refPix, stl::String& specmode,
               const stl::MEpoch& obsEpoch, const stl::MPosition& obsPosition,
               const stl::Vector<stl::Double>& dataChanFreqs,
               const stl::Vector<stl::Double>& dataFreqRes,
               const stl::MFrequency::Types& dataFrame,
               const stl::Quantity& qrestfreq, 
               const stl::Double& freqmin, const stl::Double& freqmax,
               const stl::MDirection& phaseCenter);
    stl::Double getCubeImageStartFreq();
    stl::String findSpecMode(const stl::String& mode) const;
    stl::String MDopToVelString(stl::Record &rec);
    stl::Record getcsys() const;
    // check consistency of image parameters when csys record exists and update 
    // accordingly based on csys record 
    stl::Record updateParams(const stl::Record &impar);
    //get the moving source direction in frame requested
    stl::MDirection getMovingSourceDir(const stl::MeasurementSet& ms,
               const stl::MEpoch& refEp, const stl::MPosition& refpos,
               const stl::MDirection::Types outframe);
  
    // Sky coordinates
    stl::String imageName, stokes;
    stl::Vector<stl::String> startModel;
    stl::Vector<stl::Int> imsize;
    stl::Vector<stl::Quantity> cellsize;
    stl::Projection projection;
    stl::Bool useNCP;
    stl::MDirection phaseCenter;
    stl::Int phaseCenterFieldId;
    stl::MPosition obslocation;
  
    // Stokes info
    stl::Bool pseudoi;

    // Spectral coordinates ( TT : Add other params here  )
    stl::Int nchan, nTaylorTerms, chanStart, chanStep;
    stl::Quantity freqStart, freqStep, refFreq, velStart, velStep;
    stl::MFrequency::Types freqFrame;
    stl::MFrequency mFreqStart, mFreqStep;
    stl::MRadialVelocity mVelStart, mVelStep;
    stl::Vector<stl::Quantity> restFreq;
    stl::String start, step, frame, veltype, mode, reffreq, sysvel, sysvelframe;
    stl::Quantity sysvelvalue;
  
    // private variable to store ref frame defined in stl::Quantity or casacore::Measure 
    // in start or step parameters and veltype from measure (e.g. casacore::MDoppler)
    stl::String qmframe, mveltype;
    stl::String tststr;
    // for holding quantity or measure records
    stl::Record startRecord, stepRecord, reffreqRecord, sysvelRecord, restfreqRecord;
    // optional coordsys record
    stl::Record csysRecord, csys;
    stl::Vector<stl::Int> imshape;

    //freqframe coversion?
    stl::Bool freqFrameValid;

    stl::Bool overwrite;

    stl::String deconvolver;
    //moving source
    // Moving phase center ? 
    stl::Quantity distance;
    stl::MDirection trackDir;
    stl::Bool trackSource;
    stl::String movingSource;
  };


  class SynthesisParamsGrid: public SynthesisParams
{
public:

  SynthesisParamsGrid();
  ~SynthesisParamsGrid();

  void fromRecord(const stl::Record &inrec);
  void setDefaults();
  stl::String verify() const;
  stl::Record toRecord() const;

  stl::String imageName;

  // FTMachine setup
  stl::String gridder, ftmachine, convFunc, vpTable;
  stl::Int wprojplanes;
  stl::Bool useDoublePrec, useAutoCorr; 
  stl::Float padding;

  // Facets for gridding.
  stl::Int facets;

  // casacore::Cube chunks for gridding
  stl::Int chanchunks;

  // Spectral axis interpolation
  stl::String interpolation;

  // Moving phase center ? 
  stl::Quantity distance;
  stl::MDirection trackDir;
  stl::Bool trackSource;
  stl::String movingSource;
  
  // For wb-aprojection ftm.
  stl::Bool aTermOn, psTermOn,mTermOn,wbAWP,usePointing, doPBCorr, conjBeams;
  stl::String cfCache;
  stl::Float computePAStep, rotatePAStep;

  // For single-dish imaging
  stl::String pointingDirCol;
  stl::String convertFirst;
  stl::Float skyPosThreshold;
  stl::Vector<stl::Float> pointingOffsetSigDev;
  /* std::vector<float> pointingOffsetSigDev; */
  stl::Int convSupport;
  stl::Quantity truncateSize;
  stl::Quantity gwidth;
  stl::Quantity jwidth;
  stl::Float minWeight;
  stl::Bool clipMinMax;

  // Mapper Type.
  stl::String mType;

};


  class SynthesisParamsDeconv: public SynthesisParams
{
public:

  SynthesisParamsDeconv();
  ~SynthesisParamsDeconv();

  void fromRecord(const stl::Record &inrec);
  void setDefaults();
  stl::String verify() const;
  stl::Record toRecord() const;

  stl::String imageName, algorithm;
  stl::Vector<stl::String> startModel;
  stl::Int deconvolverId; // maybe remove ? It's only to tag summary info.
  stl::Int nTaylorTerms; 
  stl::Vector<stl::Float> scales;
  stl::Float scalebias;
  stl::String maskString;
  stl::String maskType;
  stl::Vector<stl::String> maskList;
  stl::String autoMaskAlgorithm;
  stl::Float pbMask;
  stl::String maskThreshold;
  stl::String maskResolution;
  stl::Float fracOfPeak;
  stl::Float maskResByBeam;
  stl::Float sidelobeThreshold;
  stl::Float noiseThreshold;
  stl::Float lowNoiseThreshold;
  stl::Float negativeThreshold;
  stl::Float smoothFactor;
  stl::Float minBeamFrac;
  stl::Float cutThreshold;
  stl::Int growIterations;
  stl::Bool doGrowPrune;
  stl::Float minPercentChange;
  stl::Bool verbose;
  stl::Bool fastnoise;
  stl::Float nsigma;
  int nMask;
  bool autoAdjust;
  stl::Float fusedThreshold;
  stl::String specmode;
  stl::Int largestscale;
  // task deconvolve needs to tell siimagestore that we don't need to check for the sumwt image
  stl::Bool noRequireSumwt = stl::False;

  // return dictionary size control
  stl::Bool fullsummary;
 
  stl::Bool interactive;

  stl::GaussianBeam restoringbeam;
  stl::String usebeam;

  };


} //# NAMESPACE CASA - END

#endif