//# Calibrater.h: High-level calibrator object; controls calibration overall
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
//# $Id: Calibrater.h,v 19.16 2006/02/14 19:46:23 gmoellen Exp $

#ifndef SYNTHESIS_CALIBRATER_H
#define SYNTHESIS_CALIBRATER_H

#include <string>

#include <casacore/casa/aips.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/measures/Measures/MRadialVelocity.h>
#include <synthesis/MeasurementEquations/VisEquation.h>
#include <synthesis/MeasurementComponents/VisCal.h>
#include <synthesis/MeasurementComponents/SolvableVisCal.h>
#include <synthesis/MeasurementComponents/VisCalGlobals.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/ms/MeasurementSets/MSHistoryHandler.h>
#include <casacore/ms/MSSel/MSSelection.h>
#include <msvis/MSVis/VisibilityProcessing.h>
#include <msvis/MSVis/ViFrequencySelection.h>
#include <msvis/MSVis/SimpleSimVi2.h>


namespace casa { //# NAMESPACE CASA - BEGIN

// <summary>Controls the solution of calibration components (Jones Matrices)</summary>

// Forward declarations
class MSMetaInfoForCal;

class Calibrater 
{

 public:
  // Default constructor
  Calibrater();


  // Simple MS-only ctor
  Calibrater(std::string msname);

  // Simple simulated-data Calibrater
  Calibrater(const vi::SimpleSimVi2Parameters& ssvp);

  // Destructor
  virtual ~Calibrater();

  // Calibrater factories
  static Calibrater* factory(bool old=true);
  static Calibrater* factory(std::string msname,bool old=true);
  
  // Set uv-data selection via MSSelection
  virtual void selectvis(const std::string& time="",
			 const std::string& spw="",
			 const std::string& scan="",
			 const std::string& field="",
			 const std::string& intent="",
			 const std::string& obsIDs="",
			 const std::string& baseline="",
			 const std::string& uvrange="",
			 const std::string& chanmode="none",
			 const int& nchan=1,
			 const int& start=0, 
			 const int& step=1,
			 const casacore::MRadialVelocity& mStart=casacore::MRadialVelocity(),
			 const casacore::MRadialVelocity& mStep=casacore::MRadialVelocity(),
			 const std::string& msSelect="");

  // Set up to apply calibration (using casacore::MSSelection syntax)
  bool setapply (const std::string& type,
		 const double& t,
		 const std::string& table,
		 const std::string& spw,
		 const std::string& field,
		 const std::string& interp,
		 const bool& calwt,
		 const casacore::Vector<int>& spwmap,
		 const casacore::Vector<double>& opacity);

  virtual bool setapply (const std::string& type,
				   const casacore::Record& applypar);

  // Set up apply-able calibration via a Cal Library
  virtual bool setcallib(casacore::Record /*callib*/) { throw(casacore::AipsError("Calibrater::setcallib not implemented")); };
  virtual bool setcallib2(casacore::Record callib, const casacore::MeasurementSet* ms=0);
  bool validatecallib(casacore::Record callib);

  bool setmodel(const std::string& modelImage);
  bool setModel(const casacore::Vector<double>& stokes);

  // Arrange to solve (using casacore::MSSelection syntax)
  bool setsolve (const std::string& type,
		 const std::string& solint,
		 const std::string& table,
		 const bool append,
		 const double preavg, 
		 const std::string& apmode="AP",
		 const int minblperant=4,
		 const std::string& refant="",
		 const std::string& refantmode="flex",
		 const bool solnorm=false,
		 const std::string& normtype="mean",
		 const float minsnr=0.0f,
		 const std::string& combine="",
		 const int fillgaps=0,
		 const std::string& cfcache="",
		 const double painc=360.0,
                 const int fitorder=0,
                 const float fraction=0.1,
                 const int numedge=-1,
                 const std::string& radius="",
                 const bool smooth=true,
                 const bool zerorates=false,
       const bool globalsolve=true,
       const int niter=100,
       const std::string& corrcomb="none",
       const casacore::Vector<double>& delaywindow=casacore::Vector<double>(), 
       const casacore::Vector<double>& ratewindow=casacore::Vector<double>(),
       const casacore::Vector<bool>& paramactive=casacore::Vector<bool>(),
       const bool concatspws=true,
		 const std::string& solmode="",
		 const casacore::Vector<double>& rmsthresh=casacore::Vector<double>(),
     const bool reportclosure=true,
     const int numbins=20,
     const float closurethreshold=2.5
);

  // Arrange to solve for BPOLY (using casacore::MSSelection syntax)
  bool setsolvebandpoly(const std::string& table,
			const bool& append,
			const std::string& solint,
			const std::string& combine,
			const casacore::Vector<int>& degree,
			const bool& visnorm,
			const bool& solnorm,
			const int& maskcenter,
			const float& maskedge,
			const std::string& refant);

  // Arrange to solve for GSPLINE (using casacore::MSSelection syntax)
  bool setsolvegainspline(const std::string& table,
			  const bool& append,
			  const std::string& mode,
			  const double& splinetime,
			  const double& preavg,
			  const int& numpoint,
			  const double& phasewrap,
			  const std::string& refant);

  virtual bool setsolve (const std::string& type,
				   const casacore::Record& solvepar);

  // Unset all (default) or one apply calibration component
  bool unsetapply(const int& which=-1);
  // TBD:   casacore::Bool unsetapply(const casacore::String& type);  // by type?

  // Unset the solved-for calibration component
  bool unsetsolve();

  // Set corrDepFlags toggle
  bool setCorrDepFlags(const bool& corrDepFlags = false);

  bool setCorrcomb(const std::string& corrcomb = "none");
  
  // Reset the VisCal lists in the Calibrator object
  bool reset(const bool& apply=true, 
		       const bool& solve=true);

  // Apply all setapply'd calibration components to DATA and
  //  deposit in the CORRECTED_DATA column
  virtual bool correct(std::string /* mode="calflag"*/)  { throw(casacore::AipsError("Calibrater::correct not implemented")); };
  bool correct2(std::string mode="calflag");

  // Apply all setapply'd calibration components to MODEL_DATA and
  //  deposit in the MODEL_DATA column
  virtual bool corrupt() { return this->corrupt2(); };
  bool corrupt2();

  // Initialize sigma/weight, and possibly weight_spectrum
  bool initWeights(std::string wtmode, bool dowtsp=false);
  bool initWeights(bool doBT=true, bool dowtsp=false);
  virtual bool initWeightsWithTsys(std::string wtmode, bool dowtsp=false, std::string tsystable="",
					     std::string gainfield="", std::string interp="linear",
					     casacore::Vector<int> spwmap=casacore::Vector<int>());

  // Solve for a given calibration component
  virtual bool solve();

  // Modelfit
  virtual casacore::Vector<double> modelfit(const int& /*iter*/,
						      const std::string& /*stype*/,
						      const casacore::Vector<double>& /*par*/,
						      const casacore::Vector<bool>& /*vary*/,
						      const std::string& /*file*/)  { throw(casacore::AipsError("Calibrater::modelfit not implemented")); };

  // Fluxscale (using casacore::MSSelection syntax for fields)
  void fluxscale(const std::string& infile,
		 const std::string& outfile,
		 const std::string& refFields,
		 const casacore::Vector<int>& refSpwMap,
		 const std::string& tranFields,
		 const bool& append,
                 const float& inGainThres,
                 const std::string& antSel,
                 const std::string& timerangeSel,
                 const std::string& scanSel,
		 SolvableVisCal::fluxScaleStruct& oFluxScaleFactor,
		 casacore::Vector<int>& tranidx,
		 const std::string& oListFile,
                 const bool& incremental,
                 const int& fitorder,
                 const bool& display);

  // Fluxscale (via field indices)
  virtual void fluxscale(const std::string& infile,
			 const std::string& outfile,
			 const casacore::Vector<int>& refField, 
			 const casacore::Vector<int>& refSpwMap,
			 const casacore::Vector<int>& tranField,
			 const bool& append,
			 const float& inGainThres,
			 const std::string& antSel,
			 const std::string& timerangeSel,
			 const std::string& scanSel,
			 SolvableVisCal::fluxScaleStruct& oFluxScaleFactor,
			 const std::string& oListFile,
			 const bool& incremental,
			 const int& fitorder,
			 const bool& display);

  // Accumulate (using casacore::MSSelection syntax)
  virtual void accumulate(const std::string& /*intab*/,
			  const std::string& /*incrtab*/,
			  const std::string& /*outtab*/,
			  const std::string& /*fields*/,
			  const std::string& /*calFields*/,
			  const std::string& /*interp="linear"*/,
			  const double& /*t=-1.0*/,
			  const casacore::Vector<int>& /*spwmap=casacore::Vector<casacore::Int>(1,-1)*/)  { throw(casacore::AipsError("Calibrater::accumulate not implemented")); };

  // Generate cal table from specified values
  virtual void specifycal(const std::string& type,
			  const std::string& caltable,
			  const std::string& time,
			  const std::string& spw,
			  const std::string& antenna,
			  const std::string& pol,
			  const casacore::Vector<double>& parameter,
			  const std::string& infile,
			  const bool& uniform);

  // casacore::Smooth  calibration (using casacore::MSSelection syntax
  virtual bool smooth(const std::string& infile,
				std::string& outfile,
				const std::string& smoothtype,
				const double& smoothtime,
				const std::string& fields,
        const bool ratesmooth);


  // Apply new reference antenna to calibration
  virtual bool reRefant(const std::string& infile,
				  std::string& outfile,
				  const std::string& refantmode,
				  const std::string& refant);


  // casacore::List a calibration table
  virtual bool listCal(const std::string& infile,
				 const std::string& field,
				 const std::string& antenna,
				 const std::string& spw,
				 const std::string& listfile="",
				 const int& pagerows=50);

  // Initialize the calibrator object from an input MeasurementSet.
  // Optional compression of the calibration columns (MODEL_DATA,
  // and CORRECTED_DATA) is supported.
  //if addScratch=true, optionally one can just add CORRECTED_DATA by
  //setting addModel to false
  virtual bool initialize(casacore::MeasurementSet& inputMS, 
				    bool compress=true,
				    bool addScratch=true, bool addModel=true);

  // Re-initialize the calibration scratch columns
  virtual bool initCalSet(const int& /*calSet*/)  { throw(casacore::AipsError("Calibrater::initCalSet not implemented")); };;

  // Display the state in a dictionary
  casacore::Record returndict();
  // Get all selected spws
  casacore::Vector<int> getSelectedSpws();
  // Get all selected intents
  casacore::Vector<std::string> getSelectedIntents();
  // Get all apply tables
  casacore::Vector<std::string> getApplyTables();
  // Get solve table
  casacore::Vector<std::string> getSolveTable();
  // Get parameters from visibility iterator
  bool getIteratorSelection(casacore::Vector<int>*,
    casacore::Vector<int>*, casacore::Vector<int>*,
    casacore::Vector<int>*);
  // Convert set to casa vector
  casacore::Vector<int> convertSetToVector(const set<int>);
  // Report apply/solve state
  bool state();
  bool applystate();
  bool solvestate();

  casacore::Record& getActRec() {return actRec_;};


  // Handle caltable backward compatibility
  static bool updateCalTable(const std::string& caltable);

  // Return access to the VisEquation
  VisEquation* ve() { return ve_p; };
 
  // Returns true if calibrator object is in a valid state
  virtual bool ok();
 
 protected:

  bool cleanup();

  // Log functions and variables
  casacore::LogIO sink_p;
  casacore::LogIO& logSink();

  // Method to update casacore::MS HISTORY Table
  void writeHistory(casacore::LogIO& os, 
		    bool cliCommand=false);

  // casacore::Time functions and variables
  std::string timerString();
  casacore::Timer timer_p;

  // Select on channel using MSSelection
  virtual void selectChannel(const std::string& spw);

  // Interpret refant index
  casacore::Vector<int> getRefantIdxList(const std::string& refant);
  
  casacore::Vector<int> getAntIdx(const std::string& antenna);

  // Interpret field indices (casacore::MSSelection)
  casacore::Vector<int> getFieldIdx(const std::string& fields);

  // Interpret spw indices (casacore::MSSelection)
  casacore::Vector<int> getSpwIdx(const std::string& spws);

  // Interpret spw indices (casacore::MSSelection)
  casacore::Matrix<int> getChanIdx(const std::string& spws);
  
  // Query apply types to see if we need to calibrate the weights
  bool calWt();

  // Given a (supplied) list of uncalibrated spws, determines and returns if there were
  // any, and if so sends them as a warning message to the logger.
  bool summarize_uncalspws(const casacore::Vector<bool>& uncalspw, const std::string& origin,
			   bool strictflag=false);

  // Create a VisSet for raw phase transfer if needed
  void getRawPhaseVisSet(casacore::Vector<int>& spwid); 

  // The standard solving mechanism (VI2/SDB version)
  virtual bool genericGatherAndSolve();

  // casacore::Input casacore::MeasurementSet and derived selected MeasurementSet
  std::string msname_p;
  casacore::MeasurementSet* ms_p;
  casacore::MeasurementSet* mssel_p;
  casacore::MeasurementSet* msselRaw_p;

  // casacore::MSSelection object
  casacore::MSSelection* mss_p;
  std::shared_ptr<vi::FrequencySelections> frequencySelections_p;

  // Meta-info server for calibration
  MSMetaInfoForCal* msmc_p;

  // VisEquation derived from the input MeasurementSet
  VisEquation* ve_p;

  // VisCals for applying and solving:
  casacore::Block<VisCal*> vc_p;
  SolvableVisCal* svc_p;

  // casacore::MeasurementSet selection parameters
  std::string dataMode_p;
  int dataNchan_p, dataStart_p, dataStep_p;
  casacore::MRadialVelocity mDataStart_p, mDataStep_p;

  //Spline phase wrapping helper params
  double phasewrap_p;
  int splinepoint_p;

  //Used to update the casacore::MS HISTORY Table
  int histLockCounter_p;
  casacore::MSHistoryHandler *hist_p;
  casacore::Table historytab_p;

  bool usingCalLibrary_;

  // Toggle for correlation-dependent flags
  //  (if false, when one correlation is flagged, all will be treated as flagged, per-antenna, per-channel)
  //  (CASA tradition is false; use cases where some antennas may only have one polarization, e.g., VLBI need true)
  bool corrDepFlags_;
 
  std::string corrcomb_;

 
  // Activity record
  casacore::Record actRec_;
  // Results record
  casacore::Record resRec_;
  // Normalization record
  casacore::Record normRec_;
  // Closure histogram
  casacore::Record histRec_;

 private:
  // Copy constructor and assignment operator are forbidden
  Calibrater(const Calibrater&);
  Calibrater& operator=(const Calibrater&);

  // Simulated-data/testing context info
  const bool simdata_p;
  const vi::SimpleSimVi2Parameters ssvp_p;

  // configuration for calibration dependent data filter
  casacore::Record calFilterConfig_p;
  void setCalFilterConfiguration(std::string const &type,
      casacore::Record const &config);

  void fillClosureHistogram(const SolveDataBuffer& sdb, casacore::Vector<float> histogram);
  void closureStatsPerChunk(SDBList& sdbs, double& total_rms, double& total_srms, int& num_rms, float& closure_threshold, casacore::Vector<float>& closure_hist);
  void reportClosureStatistics(const casacore::Vector<float>& histogram, const float& closure_threshold, const float& rms, const float& srms);

};

// CalCounting objects

class CalCounts {
    
  public:
    // Constructor
    CalCounts();
    
    // Destructor
    virtual ~CalCounts();
    
    // initialize the shapes
    void initCounts(int NSpw, int NAnt, int NPol);
    
    // Methods for incrementing counts, initializing structure, and converting to record
    void addAntennaCounts(int spw, int NAnt, int NPol, std::map<int, std::map<std::string, casacore::Vector<int>>>);
    
    void updateRefants(int, int, std::map<int, std::map<int, int>>);
    
    void logRecordInfo(int NSpw, int NAnt, int NPol);
    
    casacore::Vector<int> antMapVal(int spw, int ant, std::string);
    
    casacore::Vector<int> spwMapVal(int spw, std::string gate);
    
    casacore::Vector<int> totalMapVal(std::string);
    
    casacore::Record makeRecord(int, int);
    
  private:
    
    // Log functions and variables
    casacore::LogIO sink_p;
    casacore::LogIO& logSink();
    
    CalCounts(const CalCounts&) {};
    
    int nSpw, nAnt, nPol;
    
    // Map by spw of maps by ant
    //       SPW                     ANT                     KEY               COUNT
    std::map<int, std::map<int, std::map<std::string, casacore::Vector<int>>>> antennaMap_;
    
    // Map of keys for each spw
    std::map<int, std::map<std::string, casacore::Vector<int>>> spwMap_;
    // Map of the whole ms
    std::map<std::string, casacore::Vector<int>> totalMap_;
    
};

// Preserve old-fashioned Calibrater here:

class OldCalibrater : public Calibrater 
{

 public:
  // Default constructor
  OldCalibrater();


  // Simple casacore::MS-only ctor
  OldCalibrater(std::string msname);

  // Destructor
  virtual ~OldCalibrater();


  // Set uv-data selection via MSSelection
  virtual void selectvis(const std::string& time="",
			 const std::string& spw="",
			 const std::string& scan="",
			 const std::string& field="",
			 const std::string& intent="",
			 const std::string& obsIDs="",
			 const std::string& baseline="",
			 const std::string& uvrange="",
			 const std::string& chanmode="none",
			 const int& nchan=1,
			 const int& start=0, 
			 const int& step=1,
			 const casacore::MRadialVelocity& mStart=casacore::MRadialVelocity(),
			 const casacore::MRadialVelocity& mStep=casacore::MRadialVelocity(),
			 const std::string& msSelect="");

  // Uses *vs_p to ctor VisCals
  using Calibrater::setapply;
  virtual bool setapply (const std::string& type,
				   const casacore::Record& applypar);


  // Set up apply-able calibration via a Cal Library
  virtual bool setcallib(casacore::Record callib);
  virtual bool setcallib2(casacore::Record callib, const casacore::MeasurementSet* ms=0);

  // Uses *vs_p to ctor the SolvableVisCal
  virtual bool setsolve (const std::string& type,
				   const casacore::Record& solvepar);
  
  // Apply all setapply'd calibration components to DATA and
  //  deposit in the CORRECTED_DATA column
  virtual bool correct(std::string mode="calflag");

  // Apply all setapply'd calibration components to MODEL_DATA and
  //  deposit in the MODEL_DATA column
  virtual bool corrupt();

  // Initialize sigma/weight, and possibly weight_spectrum
  // Tsys-specific version (SD)
  virtual bool initWeightsWithTsys(std::string wtmode, bool dowtsp=false, std::string tsystable="",
					     std::string gainfield="", std::string interp="linear",
					     casacore::Vector<int> spwmap=casacore::Vector<int>());


  // Solve for a given calibration component
  virtual bool solve();


  // Modelfit
  virtual casacore::Vector<double> modelfit(const int& iter,
						      const std::string& stype,
						      const casacore::Vector<double>& par,
						      const casacore::Vector<bool>& vary,
						      const std::string& file);

  // Fluxscale (via field indices)
  //  NB: uses *vs_p to make SVCs
  virtual void fluxscale(const std::string& infile,
			 const std::string& outfile,
			 const casacore::Vector<int>& refField, 
			 const casacore::Vector<int>& refSpwMap,
			 const casacore::Vector<int>& tranField,
			 const bool& append,
			 const float& inGainThres,
			 const std::string& antSel,
			 const std::string& timerangeSel,
			 const std::string& scanSel,
			 SolvableVisCal::fluxScaleStruct& oFluxScaleFactor,
			 const std::string& oListFile,
			 const bool& incremental,
			 const int& fitorder,
			 const bool& display);

  // Accumulate (using casacore::MSSelection syntax)
  virtual void accumulate(const std::string& intab,
			  const std::string& incrtab,
			  const std::string& outtab,
			  const std::string& fields,
			  const std::string& calFields,
			  const std::string& interp="linear",
			  const double& t=-1.0,
			  const casacore::Vector<int>& spwmap=casacore::Vector<int>(1,-1));

  // Generate cal table from specified values
  //  NB: creates VCs with *vs_p
  virtual void specifycal(const std::string& type,
			  const std::string& caltable,
			  const std::string& time,
			  const std::string& spw,
			  const std::string& antenna,
			  const std::string& pol,
			  const casacore::Vector<double>& parameter,
			  const std::string& infile,
			  const bool& uniform);

  // casacore::Smooth  calibration (using casacore::MSSelection syntax
  // NB: uses *vs_p to create SVC
  virtual bool smooth(const std::string& infile,
				std::string& outfile,
				const std::string& smoothtype,
				const double& smoothtime,
				const std::string& fields,
        const bool ratesmooth);

  // casacore::List a calibration table
  virtual bool listCal(const std::string& infile,
				 const std::string& field,
				 const std::string& antenna,
				 const std::string& spw,
				 const std::string& listfile="",
				 const int& pagerows=50);


  // Initialize the calibrator object from an input MeasurementSet.
  // Optional compression of the calibration columns (MODEL_DATA,
  // and CORRECTED_DATA) is supported.
  //if addScratch=true, optionally one can just add CORRECTED_DATA by
  //setting addModel to false
  virtual bool initialize(casacore::MeasurementSet& inputMS, 
				    bool compress=true,
				    bool addScratch=true, 
				    bool addModel=true);

  // Re-initialize the calibration scratch columns
  virtual bool initCalSet(const int& calSet);

  bool cleanupVisSet();

 protected:

  // Organize sort columns for correction
  virtual VisibilityIterator::DataColumn configureForCorrection ();

  // Select on channel using MSSelection
  virtual void selectChannel(const std::string& spw);

  // Channel mask services
  virtual void initChanMask();

  // Select on channel in the VisSet
  virtual void selectChannel(const std::string& mode,
			     const int& nchan, const int& start, const int& step,
			     const casacore::MRadialVelocity& mStart,
			     const casacore::MRadialVelocity& mStep);
  

  // Returns true if calibrator object is in a valid state
  virtual bool ok();

  // The standard solving mechanism
  virtual bool genericGatherAndSolve();

  // VisSet that hosts an old VI
  VisSet* vs_p;
  VisSet* rawvs_p;

  // channel masking 
  casacore::Block<casacore::Vector<bool>*> chanmask_;

 private:
  // Copy constructor and assignment operator are forbidden
  OldCalibrater(const OldCalibrater&);
  OldCalibrater& operator=(const OldCalibrater&);


};





} //# NAMESPACE CASA - END

#endif
