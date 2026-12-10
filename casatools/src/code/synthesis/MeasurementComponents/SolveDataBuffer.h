//# SolveDataBuffer.h: A container for data and residuals for solving
//# Copyright (C) 2008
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
//# $Id: VisBuffer.h,v 19.14 2006/02/28 04:48:58 mvoronko Exp $

#ifndef SYNTHESIS_SOLVEDATABUFFER_H
#define SYNTHESIS_SOLVEDATABUFFER_H

#include <casacore/casa/aips.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Containers/Block.h>
namespace casa { //# NAMESPACE CASA - BEGIN

//#forward

//<summary>SolveDataBuffer is a container for VisBuffer2 data and related residual and differentiation results related to generic calibration solving </summary>
//
// <use visibility=export>
//
// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="VisBuffer">VisBuffer</linkto>
// </prerequisite>
//
// <etymology>
// SolveDataBuffer is a Buffer for Solving Data
// </etymology>
//
//<synopsis>
// 
// 
//</synopsis>

//<todo>
// <li> write todo list
//</todo>

class SolveDataBuffer 
{
public:
  // Generic ctor
  SolveDataBuffer();

  // Create from a VisBuffer2
  SolveDataBuffer(const vi::VisBuffer2& vb);

  // Copy construct
  // current iteration (or reattach).
  SolveDataBuffer(const SolveDataBuffer& sdb);

  // Destructor 
  ~SolveDataBuffer(); 

  // Assignment
  SolveDataBuffer& operator=(const SolveDataBuffer& sdb);

  // Does SDB contain finite weight?
  bool Ok();

  // Divide corrected by model
  //  NB: disable for now, may not be needed...
  //void divideCorrByModel();

  // Apply amp-only or phase-only to data
  void enforceAPonData(const casacore::String& apmode);

  // Zero flagged weights, and optionally the cross-hand weights
  void enforceSolveWeights(const bool pHandOnly);

  // Set the focus channel
  //  (forms references to focus-channel flag/data/model)
  void setFocusChan(const int focusChan=-1);

  // Size/init/finalize the residuals workspaces
  void sizeResiduals(const int& nPar,const int& nDiff);
  void initResidWithModel();
  void finalizeResiduals();
  void computeRMS();

  // Manage working weights
  void updateWorkingFlags();
  void updateWorkingWeights(bool, float clamp=0.0);

  // Delete the workspaces
  void cleanUp();

  // Return pol basis
  casacore::String polBasis() const;

  // VB2-like data access methods (mostly const)
  int nRows() const { return vb_->nRows(); };
  int nAntennas() const { return nAnt_; };  // stored on ctor
  const casacore::Vector<int>& observationId() const { return vb_->observationId(); };
  const casacore::Vector<int>& arrayId() const { return vb_->arrayId(); };
  const casacore::Vector<int>& antenna1() const { return vb_->antenna1(); };
  const casacore::Vector<int>& antenna2() const { return vb_->antenna2(); };
  const casacore::Vector<int>& dataDescriptionIds() const { return vb_->dataDescriptionIds(); };
  const casacore::Vector<int>& spectralWindow() const { return vb_->spectralWindows(); };
  const casacore::Vector<int>& scan() const { return vb_->scan(); };
  const casacore::Vector<double>& time() const { return vb_->time(); };
  const casacore::Vector<double>& timeCentroid() const { return vb_->timeCentroid(); };
  const casacore::Vector<int>& fieldId() const { return vb_->fieldId(); };
  int nChannels() const { return vb_->nChannels(); };
  const casacore::Vector<double>& freqs() const { return freqs_; };  // stored on ctor
  double centroidFreq() const { return centroidFreq_; };        // calc/stored on ctor
  int nCorrelations() const { return vb_->nCorrelations(); };
  const casacore::Cube<casacore::Complex>& visCubeModel() const { return vb_->visCubeModel(); };
  const casacore::Cube<casacore::Complex>& visCubeCorrected() const { return vb_->visCubeCorrected(); };

  // The feedPa
  const casacore::Vector<float>& feedPa() const { return feedPa_; };

  // These are not const, because we will generally amend them:
  casacore::Vector<bool>& flagRow() {fR_.reference(vb_->flagRow());return fR_;};
  casacore::Cube<bool>& flagCube() {fC_.reference(vb_->flagCube());return fC_;};
  casacore::Cube<float>& weightSpectrum() {wS_.reference(vb_->weightSpectrum());return wS_;};

  // <group>

  // Access functions
  //
  // Access to focus-channel slices of the flags, data, and model
  casacore::Cube<bool>& infocusFlagCube() { return infocusFlagCube_p; };
  const casacore::Cube<bool>& infocusFlagCube() const {return infocusFlagCube_p;};

  casacore::Cube<casacore::Complex>& infocusVisCube() { return infocusVisCube_p; };
  const casacore::Cube<casacore::Complex>& infocusVisCube() const {return infocusVisCube_p;};

  casacore::Cube<float>& infocusWtSpec() { return infocusWtSpec_p; };
  const casacore::Cube<float>& infocusWtSpec() const {return infocusWtSpec_p;};

  casacore::Cube<casacore::Complex>& infocusModelVisCube() { return infocusModelVisCube_p; };
  const casacore::Cube<casacore::Complex>& infocusModelVisCube() const {return infocusModelVisCube_p;};

  // Working weights and flags
  //  const versions return infocus versions if working versions are empty!
  casacore::Cube<float>& workingWtSpec() { return workingWtSpec_p;};
  const casacore::Cube<float>& const_workingWtSpec() const { return (workingWtSpec_p.nelements()==0 ? infocusWtSpec() : workingWtSpec_p); };
  casacore::Cube<bool>& workingFlagCube() { return workingFlagCube_p; };
  const casacore::Cube<bool>& const_workingFlagCube() const { return (workingFlagCube_p.nelements()==0 ? 
										(residFlagCube_p.nelements()==0 ? 
										 infocusFlagCube() : residFlagCube()) : workingFlagCube_p); };
									       


  // Workspace for the residual visibilities
  casacore::Cube<casacore::Complex>& residuals() { return residuals_p; };
  const casacore::Cube<casacore::Complex>& residuals() const {return residuals_p;}; 

  // Workspace for flags of the residuals
  casacore::Cube<bool>& residFlagCube() { return residFlagCube_p; };
  const casacore::Cube<bool>& residFlagCube() const {return residFlagCube_p;};

  // Workspace for the differentiated residuals
  casacore::Array<casacore::Complex>& diffResiduals() { return diffResiduals_p; };
  const casacore::Array<casacore::Complex>& diffResiduals() const {return diffResiduals_p;};

  // Workspace for the rms of the residual visibilities
  double& rms() { return rms_p; };
  const double& rms() const {return rms_p;};

  float& frac() { return frac_p; }
  const float& frac() const { return frac_p; }
  
  void countFracAboveRMS(const float& threshold);


  //</group>

  // Print out data, weights, flags for debugging purposes
  void reportData();

protected:

  // Handle copy from the input VB2
  void initFromVB(const vi::VisBuffer2& vb);


private:

  // The underlying VisBuffer2
  vi::VisBuffer2* vb_;

  // The number of antennas 
  int nAnt_;

  // The frequencies
  //  Currently, assumed uniform over rows
  casacore::Vector<double> freqs_;
  double centroidFreq_;

  // The correlation types
  //  Currently, assumed uniform over rows
  //  (private; used only by polBasis, currently)
  casacore::Vector<int> corrs_;

  // The feedPa
  //  Currently, assumed uniform (per antenna) over rows
  casacore::Vector<float> feedPa_;

    // Array reference objects for things in the vb we need to mess with
  casacore::Vector<bool> fR_;
  casacore::Cube<bool> fC_;
  casacore::Cube<float> wS_;
  

  // The current in-focus channel
  int focusChan_p;

  // actual storage for the data
  casacore::Cube<bool> infocusFlagCube_p;
  casacore::Cube<float> infocusWtSpec_p;
  casacore::Cube<casacore::Complex> infocusVisCube_p;
  casacore::Cube<casacore::Complex> infocusModelVisCube_p;

  casacore::Cube<bool> workingFlagCube_p;
  casacore::Cube<float> workingWtSpec_p;

  casacore::Cube<casacore::Complex> residuals_p;
  casacore::Cube<bool> residFlagCube_p;
  casacore::Array<casacore::Complex> diffResiduals_p;
  double rms_p;
  float frac_p;

};


class SDBList 
{
public:

  // Construct empty list
  SDBList();

  // Destructor
  ~SDBList();

  // How many SDBs?
  int nSDB() const { return nSDB_; };

  // Generate a new SDB from an input VB2
  void add(const vi::VisBuffer2& vb);

  // Access an SDB by index
  SolveDataBuffer& operator()(int i);

  // Aggregate meta info
  int aggregateObsId() const;
  int aggregateScan() const;
  int aggregateSpw() const;
  int aggregateFld() const;
  double aggregateTime() const;
  double aggregateTimeCentroid() const;

  // Return pol basis
  casacore::String polBasis() const;

  // How many antennas 
  //   Currently, this insists on uniformity over all SDBs
  int nAntennas() const;

  // How man correlations
  //   Currently, this insists on uniformity over all SDBs
  int nCorrelations() const;

  // How many data chans?
  //   Currently, this insists on uniformity over all SDBs
  int nChannels() const;

  // The frequencies
  //   Currently, this insists on uniformity over all SDBs
  const casacore::Vector<double>& freqs() const;

  // ~Centroid frequency over all SDBs
  double centroidFreq() const;

  // Simple centroid of per-SDB centroidFreqs 
  //  NB: this differs from centroidFreq in that it is _not_ a simple average of all SDB channel freqs
  //      this matters when different SDBs have different spws with different bandwidths/channelizations
  //      Eventually, this aggregation should be weighted by aggregate bandwidth, but this is not
  //      yet available from the VB2.
  double aggregateCentroidFreq() const;

  // Does the SDBList contain usable data?
  //  (at least one SDB, with non-zero net weight)
  bool Ok();

  // Aggregated methods
  void enforceAPonData(const casacore::String& apmode);
  void enforceSolveWeights(const bool pHandOnly);
  void sizeResiduals(const int& nPar, const int& nDiff);
  void initResidWithModel();
  void finalizeResiduals();
  //  NB: disable for now, may not be needed...
  //  void divideCorrByModel();


  // Manage working flags and weights
  void updateWorkingFlags();
  void updateWorkingWeights(bool doL1=false,float clamp=0.0);

  // Print out data, weights, flags for debugging purposes
  void reportData();
  
  // Extend baseline-dependent flags to all SDBs in the list
  //  This uniformizes the baseline-dependent flags
  //  NB: Cross-hands only, for now!
  int extendCrossHandBaselineFlags(casacore::String& message);

private:

  // How many SDBs contained herein
  int nSDB_;

  // Keep SDBs as a list of pointers
  casacore::PtrBlock<SolveDataBuffer*> SDB_;

  // Aggregate frequency storage (so we can calculate once-ish and return a reference)
  mutable casacore::Vector<double> freqs_;
  mutable double aggCentroidFreq_;
  mutable bool aggCentroidFreqOK_;

};



} //# NAMESPACE CASA - END

#endif

