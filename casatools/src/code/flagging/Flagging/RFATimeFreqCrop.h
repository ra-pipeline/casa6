//# RFATimeFreqCrop.h : This defines RFATimeFreqCrop
//# Copyright (C) 2000,2001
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
//# $Id$

#ifndef FLAGGING_RFATIMEFREQCROP_H
#define FLAGGING_RFATIMEFREQCROP_H

#include <string>

#include <flagging/Flagging/RFAFlagCubeBase.h> 
#include <flagging/Flagging/RFDataMapper.h> 
#include <flagging/Flagging/RFFlagCube.h> 
#include <flagging/Flagging/RFRowClipper.h> 
#include <flagging/Flagging/RFABase.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/scimath/Functionals/Polynomial.h>
#include <casacore/scimath/Fitting.h>
#include <casacore/scimath/Fitting/LinearFit.h>
#include <casacore/scimath/Fitting/GenericL2Fit.h>
#include <casacore/scimath/Mathematics/MedianSlider.h> 
#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/VisBuffer.h>

namespace casa { //# NAMESPACE CASA - BEGIN


// <summary>
// RFATimeFreqCrop : 2-Dimensional casacore::Time Frequency Autoflag agent 
// </summary>

// <use visibility=local>

// <reviewed reviewer="" date="" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> RFDataMapper
//   <li> RFFlagCubeBase
//   <li> RFCubeLattice
// </prerequisite>
//
// <synopsis>
// </synopsis>
//
// <todo asof="2002/08/06">
//   <li> 
//   <li> 
//   <li> 
//   // </todo>



//class RFATimeFreqCrop : public RFADiffMapBase
class RFATimeFreqCrop : public RFAFlagCubeBase, public RFDataMapper
{
public:
  RFATimeFreqCrop  ( RFChunkStats &ch,const casacore::RecordInterface &parm );
  virtual ~RFATimeFreqCrop ();

  virtual bool newChunk (int &i);
  virtual void endChunk ();
  virtual void startData (bool verbose);
  virtual IterMode iterTime (unsigned int itime);
  virtual IterMode iterRow  (unsigned int irow);
  virtual IterMode endData  ();
  virtual void startFlag (bool verbose);
  virtual void iterFlag(unsigned int itime);
  static const casacore::RecordInterface & getDefaults ();
  
private:
  
  float UMean(casacore::Vector<float> vect, casacore::Vector<bool> flag);
  float UStd(casacore::Vector<float> vect, casacore::Vector<bool> flag, casacore::Vector<float> fit);
  float UStd(casacore::Vector<float> vect, casacore::Vector<bool> flag, float mean);
  void CleanBand(casacore::Vector<float> data,casacore::Vector<float> fit);
  void PolyFit(casacore::Vector<float> data,casacore::Vector<bool> flag, casacore::Vector<float> fit, unsigned int lim1, unsigned int lim2,unsigned int deg);
  void LineFit(casacore::Vector<float> data,casacore::Vector<bool> flag, casacore::Vector<float> fit, unsigned int lim1, unsigned int lim2);
  void Ants(unsigned int bs, unsigned int *a1, unsigned int *a2);
  unsigned int BaselineIndex(unsigned int row, unsigned int a1, unsigned int a2);

  void Display_ds9(int xdim, int ydim, casacore::Matrix<float> &data, int frame);
  void Plot_ds9(int dim, casacore::Vector<float> data1, casacore::Vector<float> data2);

  void AllocateMemory();  
  void FlagZeros();
  void RunTFCrop();
  void FlagTimeSeries(unsigned int pl, unsigned int bs);
  void FitCleanBandPass(unsigned int pl, unsigned int bs);
  void FlagBandPass(unsigned int pl, unsigned int bs);
  void GrowFlags(unsigned int pl, unsigned int bs);
  RFA::IterMode ShowFlagPlots();
  void ExtendFlags();
  void FillChunkFlags();

  // casacore::uInt itime;  
  VisibilityIterator &vi; 
  VisBuffer &vb;
  // casacore::uInt TimeStamps;
  std::string msname;
  casacore::Vector<int> ant1,ant2;
  
  // casacore::Cube <casacore::Complex> *vv; 	// visCube ptr - for one timestamp
  casacore::Cube <casacore::Complex> vc; 	// visCube ptr - for one timestamp
  casacore::Cube <bool> ff; 	// flagCube ptr - for one timestamp
  casacore::Vector <bool> fr;     // rowflag ptr - for one timestamp
  casacore::Cube<float> visc; 	// visCube
  casacore::Cube<bool> flagc; 	// flagCube
  casacore::Cube<float> meanBP; 	// mean bandpass - npol x nbaselines x nchannels
  casacore::Cube<float> cleanBP; 	// cleaned bandpasses - npol x nbaselines x nchannels
  casacore::Vector<bool> rowflags; // rowflags from the casacore::MS - ntime x nbaselines
  casacore::Vector<bool> baselineflags; // flags for baselines - NumB (for internal use)

  casacore::Cube<bool> chunkflags; // Flags for the entire chunk.
  
  casacore::Vector<float> tempBP; // temporary workspace - nchannels
  casacore::Vector<float> tempTS; // temporary workspace - ntimes
  casacore::Vector<bool> flagBP; 	// temporary list of flags - nchannels
  casacore::Vector<bool> flagTS; 	// temporary list of flags - ntimes
  casacore::Vector<float> fitBP; 	// temporary fit array - nchannels
  casacore::Vector<float> fitTS; 	// temporary fit array - ntimes
 
  float T_TOL,F_TOL,ANT_TOL,BASELN_TOL; // casacore::Input parameters
  unsigned int FlagLevel,CorrChoice,NumTime,MaxNPieces;//casacore::Input parameters
  bool ShowPlots,DryRun,IgnorePreflags;
  // casacore::uInt nPol;
  bool FreqLineFit;
  bool StopAndExit;
  std::string Column;
  casacore::Vector<std::string> Expr;
 
  casacore::Matrix<bool> RowFlags; // Row Flags
  
  casacore::IPosition cubepos,matpos; 

  // casacore::uInt passcnt;
  // casacore::uInt iterRowcnt;
  unsigned int iterTimecnt;
  unsigned int timecnt;

  unsigned int NumT; // Number of timestamps in one block
  unsigned int NumB; // Number of baselines.
  unsigned int NumAnt; // Number of antennas.
  unsigned int NumC; // Number of channels
  unsigned int NumP; // Number of polarizations
 
  FlagCubeIterator flag_iter; // Local Flag Iterator
};

    

} //# NAMESPACE CASA - END

#ifndef AIPS_NO_TEMPLATE_SRC
#include <flagging/Flagging/RFATimeFreqCrop.tcc>
#endif //# AIPS_NO_TEMPLATE_SRC
#endif
