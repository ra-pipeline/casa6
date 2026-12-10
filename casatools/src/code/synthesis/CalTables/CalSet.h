//# CalSet.h: Definition for Calibration parameter cache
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#

#ifndef CALTABLES_CALSET_H
#define CALTABLES_CALSET_H
#include <casacore/casa/aips.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/Arrays.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <synthesis/CalTables/CalTableDesc2.h>
#include <synthesis/CalTables/CalTable2.h>
#include <synthesis/CalTables/SolvableCalSetMCol.h>
#include <synthesis/CalTables/VisCalEnum.h>
//#include <synthesis/CalTables/BaseCalSet.h>

// #include <synthesis/MeasurementComponents/VisJones.h>
// #include <synthesis/MeasurementEquations/VisEquation.h>

namespace casa { //# NAMESPACE CASA - BEGIN


template<class T>
class CalSet 
{
public:

  // Null ctor does nothing
  CalSet() {};

  // Minimal, knows only how many potential spws
  //   (solve context)
  CalSet(const int& nSpw);

  // From full shape
  CalSet(const int& nSpw,
	 const int& nPar,
	 const casacore::Vector<int>& nChan,
	 const int& nElem,
	 const casacore::Vector<int>& nTime);


  // From existing CalTable
  //   (apply context)
  //   (for now, we will verify that filled solutions match nPar,nElem,nSpw)
  CalSet(const casacore::String& calTableName,
	 const casacore::String& select,
	 const int& nSpw,
	 const int& nPar,
	 const int& nElem);

  // Copy
  CalSet(const CalSet& other);

  // Assignment
  //  virtual CalSet& operator=(const CalSet& other);

  // Destructor
  virtual ~CalSet();

  // Resize caches
  void resize(const int& nPar,
	      const casacore::Vector<int>& nChan,
	      const int& nElem,
	      const casacore::Vector<int>& nTime);

  // Access to shape info:
  int& nSpw() { return nSpw_; };
  int& nPar() { return nPar_; };
  casacore::Vector<int>& nChan()  { return nChan_; };
  int& nChan(const int& spw)  { return nChan_(spw); };
  int& nElem()  { return nElem_; };
  casacore::Vector<int>& nTime()  { return nTime_; };
  int& nTime(const int& spw) { return nTime_(spw); };

  //  casacore::IPosition& shape(const casacore::Int& spw) { return casacore::IPosition(4,nPar(),nChan(spw),nElem(),nTime(spw)); };
  casacore::IPosition shape(const int& spw) { return casacore::IPosition(4,nPar_,nChan_(spw),nElem_,nTime_(spw)); };

  // Set up spwOK according to solution availability
  inline void setSpwOK() { spwOK_ = (nTime()!=0); };

  // Report if solutions available for specified spw
  casacore::Vector<bool> spwOK() { return spwOK_; };

  // Freq list per spw
  casacore::Vector<double>& frequencies(const int& spw) { return *freq_[spw]; };

  // Temporary method to support current conventions in SVJ
  void setStartChan(const casacore::Vector<int>& startChan) {startChan_ = startChan;};
  casacore::Vector<int>& startChan() {return startChan_;};

  // Access to whole solution caches 
  casacore::Vector<double>& startTime(const int& spw)    { return *MJDStart_[spw]; };
  casacore::Vector<double>& stopTime(const int& spw)     { return *MJDStop_[spw]; };
  casacore::Vector<double>& time(const int& spw)         { return *MJDTimeStamp_[spw]; };
  casacore::Vector<int>&    fieldId(const int& spw)      { return *fieldId_[spw]; };
  casacore::Vector<casacore::String>& fieldName(const int& spw)    { return *fieldName_[spw]; };
  casacore::Vector<casacore::String>& sourceName(const int& spw)   { return *sourceName_[spw]; };
  casacore::Array<T>&       par(const int& spw)          { return *par_[spw]; };
  casacore::Array<bool>&    parOK(const int& spw)        { return *parOK_[spw]; };
  casacore::Array<float>&   parErr(const int& spw)       { return *parErr_[spw]; };
  casacore::Array<float>&   parSNR(const int& spw)       { return *parSNR_[spw]; };

  // Statistics
  //  casacore::Matrix<casacore::Bool>&   iSolutionOK(const casacore::Int& spw)  { return *iSolutionOK_[spw]; };
  casacore::Matrix<float>&  iFit(const int& spw)         { return *iFit_[spw]; };
  casacore::Matrix<float>&  iFitwt(const int& spw)       { return *iFitwt_[spw]; };
  casacore::Vector<bool>&   solutionOK(const int& spw)   { return *solutionOK_[spw]; };
  casacore::Vector<float>&  fit(const int& spw)          { return *fit_[spw]; };
  casacore::Vector<float>&  fitwt(const int& spw)        { return *fitwt_[spw]; };

  // Store/Retrieve solutions to/from a table.
  //  (will evolve to use table iteration)
  virtual void initCalTableDesc(const casacore::String& type, const int& parType);
  virtual void attach();
  virtual void store(const casacore::String& file, const casacore::String& type, const bool& append,
		     const casacore::String& msname="");
//   virtual void store(const casacore::String& file, const casacore::String& type, 
// 		     const casacore::String& msname, const casacore::Bool& append);
  virtual void load(const casacore::String& file, const casacore::String& select);

protected:


private:

  // new/delete of cache
  void inflate();
  void deflate();


  // casacore::Table name
  casacore::String calTableName_;

  // Number of Spectral windows
  int nSpw_;

  // Number of parameters describing this calibration component
  int nPar_;

  // Number of channels
  casacore::Vector<int> nChan_;          // (nSpw_) number of _soln_ channels per spw

  // Number of elements (ants or baselines)
  int nElem_;

  // Number of time slots
  casacore::Vector<int> nTime_;         // (nSpw_) number of slots per spw

  // Spw OK?
  casacore::Vector<bool> spwOK_;

  // Channel frequencies, etc.
  casacore::Vector<int> startChan_;            // (nSpw_) start data channel per spw
  casacore::PtrBlock<casacore::Vector<double>*> freq_;   // [nSpw_](nChan_)

  // Per spw, per slot Meta information
  casacore::PtrBlock<casacore::Vector<double>*> MJDStart_;       // (nSpw_)(numberSlots_)
  casacore::PtrBlock<casacore::Vector<double>*> MJDStop_;        // (nSpw_)(numberSlots_)
  casacore::PtrBlock<casacore::Vector<double>*> MJDTimeStamp_;   // (nSpw_)(numberSlots_)
  casacore::PtrBlock<casacore::Vector<int>*>    fieldId_;        // (nSpw_)(numberSlots_)
  casacore::PtrBlock<casacore::Vector<casacore::String>*> fieldName_;      // (nSpw_)(numberSlots_)
  casacore::PtrBlock<casacore::Vector<casacore::String>*> sourceName_;     // (nSpw_)(numberSlots_)

  // Per spw, per channel, per element, per slot solution generic PARAMETER storage  
  casacore::PtrBlock<casacore::Array<T>*>      par_;    // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)
  casacore::PtrBlock<casacore::Array<bool>*>   parOK_;  // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)
  casacore::PtrBlock<casacore::Array<float>*>  parErr_; // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)
  casacore::PtrBlock<casacore::Array<float>*>  parSNR_; // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)

  // Statistics
  //  casacore::PtrBlock<casacore::Matrix<casacore::Bool>*> iSolutionOK_;  // [nSpw_](nElem_,nSlots_)
  casacore::PtrBlock<casacore::Matrix<float>*> iFit_;        // [nSpw_](nElem_,nSlots_)
  casacore::PtrBlock<casacore::Matrix<float>*> iFitwt_;      // [nSpw_](nElem_,nSlots_)

  casacore::PtrBlock<casacore::Vector<bool>*> solutionOK_;   // [nSpw_](numberSlots_)
  casacore::PtrBlock<casacore::Vector<float>*> fit_;         // [nSpw_](numberSlots_)
  casacore::PtrBlock<casacore::Vector<float>*> fitwt_;       // [nSpw_](numberSlots_)

  casacore::LogSink logSink_p;
  casacore::LogSink& logSink() {return logSink_p;};

  CalTableDesc2 *calTabDesc_;
  CalTable2 *calTab_;
  SolvableCalSetMCol<T> *svjmcol_;

};

// Globals

// casacore::Smooth the solutions in a CalSet
  void smooth(CalSet<casacore::Complex>& cs,
	      const casacore::String& smtype,
	      const double& smtime,
	      casacore::Vector<int> selfields);

} //# NAMESPACE CASA - END

#ifndef AIPS_NO_TEMPLATE_SRC
#include <synthesis/CalTables/CalSet.tcc>
#endif

#endif
