//# DelayRateFFT.h: Declaration of fringe-fitting aux class
//# Copyright (C) 1996,1997,2000,2001,2002,2003,2011,2016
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

namespace casa { //# NAMESPACE CASA - BEGIN

     class SDBListGridManager {
     public:
          double fmin_, fmax_, df_;
          double tmin_, tmax_, dt_;
          std::set< int > spwins_;
          std::set< double > times_;
          int nt_;
     protected:
          SDBList& sdbs_;
     public:
          virtual void describe() { std::cerr << "I'm a SDBListGridManager superclass!" << endl; }
          int nSPW() { return spwins_.size(); }
          int nTimes() { return nt_; }
          int getTimeIndex(double t) {
               int i = round( (t - tmin_)/dt_ );
               if (i < 0) {
                    cerr << "Index < 0! " << endl;
                    cerr << "t " << t << " tmin_ " << tmin_ << " dt_ " << dt_ << endl;
               }
               return i;
          }
          SDBListGridManager(SDBList& sdbs) :  sdbs_(sdbs) {}
     };
     
// A utility class that provides an API that allows clients to find
// grid indices in time and frequency from a SBDList that can include
// multiple spectral windows.
     class SDBListGridManagerCombo : public SDBListGridManager {
     public:
          int nchan_;
     public:
          std::map< int, int > spwPMap_; // Maps MS spws to indices in our visibility arrays
          // You can't store references in a map.
          // C++ 11 has a reference_wrapper type, but for now:
          std::map< int, casacore::Vector<double> const * > pspwIdToFreqMap_;
     public:
          SDBListGridManagerCombo(SDBList& sdbs_); 
          void describe() { std::cerr << "I'm a SDBListGridManagerCombo" << endl; }
          // pspw is the physical spw; the one the SolveDataBuffer returns from ::spectralWindow()
          // lspw is the logical spw; the one used as an index in the fringe fitter
          int getLSPW(int i) { return spwPMap_.find(i)->second; }
          float getRefFreqFromLSPW(int lspw);
     };


     class SDBListGridManagerConcat : public SDBListGridManager {
     public:
          double fmin_, fmax_, df_;
          int totalChans_ = 0;
          std::map<int, int> chansPerSPW_;
     private:
          // You can't store references in a map.
          // C++ 11 has a reference_wrapper type, but for now:
          std::map< int, casacore::Vector<double> const * > spwIdToFreqMap_;
     public:
          SDBListGridManagerConcat(SDBList&);
          int bigFreqGridIndex(double f) {
	    if (totalChans_ == 1) { return 0; }
	    else {return round( (f - fmin_)/df_ ); }
	  }
          int swStartIndex(int);
          int nChannels() { return totalChans_;  }
          void setNChans(int spw, int nchans) {
	    chansPerSPW_.insert({spw, nchans});
	    }
          int getNChans(int spw) {
	    return chansPerSPW_[spw];
	  }
          void describe() { std::cerr << "I'm a SDBListGridManagerConcat" << endl; }
          void checkAllGridpoints();
     };


// DelayRateFFT is responsible for the two-dimensional FFT of
// visibility phases to find an estimate for deay. rate and phase
// offset parameters during fringe-fitting.
     // The idiom used in KJones solvers is:
     // DelayFFT delfft1(vbga(ibuf), ptbw, refant());
     // delfft1.FFT();
     // delfft1.shift(f0[0]);
     // delfft1.searchPeak();
     // This class is designed to follow that API (without the shift).

     class DelayRateFFT {
     protected:
          double dt_, f0_, df_;
          int nt_;
          int nChan_;
          int refant_;
          // SBDListGridManager handles all the sizing and interpolating of
          // multiple spectral windows onto a single frequency grid.
          const std::vector<bool>& paramFlags_;
          casacore::Array<double>& delayWindow_;
          casacore::Array<double>& rateWindow_;
          casacore::Array<casacore::Complex> Vall_;
          casacore::Array<int> xcount_;
          casacore::Array<float> sumw_;
          casacore::Array<float> sumww_;
          casacore::Array<float> peak_;
          int nCorr_;
          int nElem_;
          std::map< int, std::set<int> > activeAntennas_;
          std::set<int> allActiveAntennas_;
          casacore::Matrix<float> param_;
          casacore::Matrix<bool> flag_;
          casacore::LogIO& logSink_;
     public:
          DelayRateFFT(SDBList& sdbs,
                       int refant,
                       const std::vector<bool>& paramFlags_,
                       casacore::Array<double>& delayWindow_,
                       casacore::Array<double>& rateWindow_,
                       casacore::LogIO& logSink
               );
          virtual ~DelayRateFFT() {};
          // Declaring makeAChild static seems to upset the package builder
          // Meanwhile *not* making it static means that calling it without an object
          // (which we do) is an error.
          static DelayRateFFT *makeAChild(int concat, SDBList& sdbs,
                                          int refant,
                                          const std::vector<bool>& paramFlags,
                                          casacore::Array<double>& delayWindow_,
                                          casacore::Array<double>& rateWindow_,
                                          casacore::LogIO& logSink
               );
          const casacore::Matrix<float>& param() { return param_; }
          int refant() const { return refant_; }
          const std::vector<bool>& paramFlags() { return paramFlags_; }
          const std::map<int, std::set<int> >& getActiveAntennas() const
          { return activeAntennas_; }
          const std::set<int>& getActiveAntennasCorrelation(int icor) const
          { return activeAntennas_.find(icor)->second; }
          void removeAntennasCorrelation(int, std::set< int >);
          const casacore::Matrix<bool>& flag() const { return flag_; }
          void printActive();
          casacore::Matrix<float> delay() const;
          casacore::Matrix<float> rate() const;
          // If I make these NULL then the class is abstract and I can't define a factory
          // method to generate subclass instances, so I define them (recklessly!) empty
          // instead
          virtual void FFT() { 
               cerr << "DelayRateFFT::FFT()" << endl;
          } 
          virtual void searchPeak() {
               cerr << "DelayRateFFT::searchPeak()" << endl;
          }
          virtual float snr(int icorr, int ielem, float delay,
                                      float rate) {
               cerr << "DelayRateFFTConcat::snr"<< endl;
               return 0.0; }
     };

     class DelayRateFFTCombo : public DelayRateFFT {
     private:
          SDBListGridManagerCombo gm_;
          int nspw_;
          int nPadFactor_;
          int nPadChan_;
          int nPadT_;
          // 
     public:
          
          DelayRateFFTCombo(SDBList& sdbs, int refant,
                            const std::vector<bool>& paramFlags_,
                            casacore::Array<double>& delayWindow_,
                            casacore::Array<double>& rateWindow_,
                            casacore::LogIO& logSink
               );
          DelayRateFFTCombo(casacore::Array<casacore::Complex>& data, 
                            float f0, float df, float dt, SDBList& s,
                            const std::vector<bool>& paramFlags_,
                            casacore::Array<double>& delayWindow_,
                            casacore::Array<double>& rateWindow_,
                            casacore::LogIO& logSink
               );
          ~DelayRateFFTCombo() {};
          void FFT() override;
          void searchPeak() override;
          float snr(int icorr, int ielem, float delay,
                              float rate) override;
          const casacore::Array<casacore::Complex>& Vall() const { return Vall_; }
          std::tuple<double, double, double, double>
               refineSearch(const casacore::Cube<casacore::Complex>&,
                            const casacore::Vector<float>&,
                            double, double);
     }; // End of class DelayRateFFTCombo.

     
// DelayRateFFTConcat is responsible for the two-dimensional FFT of
// visibility phases to find an estimate for deay. rate and phase
// offset parameters during fringe-fitting.
     class DelayRateFFTConcat : public DelayRateFFT {
     private:
          int nPadFactor_;
          int nPadT_;
          int nPadChan_;
          double df_all_;
          casacore::Array<casacore::Complex> Vpad_;
          SDBListGridManagerConcat gm_;
     public:
          DelayRateFFTConcat(SDBList& sdbs, int refant,
			     const std::vector<bool>& paramFlags_,
                             casacore::Array<double>& delayWindow_,
                             casacore::Array<double>& rateWindow_,
                             casacore::LogIO& logSink
               );
          DelayRateFFTConcat(casacore::Array<casacore::Complex>& data, int nPadFactor,
                             float f0, float df, float dt, SDBList& s,
			     const std::vector<bool>& paramFlags_,
                             casacore::Array<double>& delayWindow_,
                             casacore::Array<double>& rateWindow_,
                             casacore::LogIO& logSink
               );
          ~DelayRateFFTConcat() {};
          double get_df_all() { return df_all_; }
          std::pair<bool, float> xinterp(float alo, float amax,
                                                              float ahi);
          const casacore::Array<casacore::Complex>& Vpad() const { return Vpad_; }
          void FFT() override;
          void searchPeak() override;
          float snr(int icorr, int ielem, float delay,
                              float rate) override;
          

     }; // End of class DelayRateFFTConcat.




} //# NAMESPACE CASA - END

