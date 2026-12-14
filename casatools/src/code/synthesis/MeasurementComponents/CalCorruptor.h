//# CalCorruptor.h
//# Copyright (C) 1996,1997,2000,2001,2002,2003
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

#ifndef SYNTHESIS_CALCORRUPTOR_H
#define SYNTHESIS_CALCORRUPTOR_H

#include <string>

// for simulation 
#include <casacore/casa/BasicMath/Random.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MSAntennaColumns.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <synthesis/MeasurementComponents/VisCal.h>

using namespace std;

//#ifndef CASA_STANDALONE //libatmosphere should always be available now
#include <atmosphere/ATM/ATMRefractiveIndexProfile.h>
#include <atmosphere/ATM/ATMPercent.h>
#include <atmosphere/ATM/ATMPressure.h>
#include <atmosphere/ATM/ATMNumberDensity.h>
#include <atmosphere/ATM/ATMMassDensity.h>
#include <atmosphere/ATM/ATMTemperature.h>
#include <atmosphere/ATM/ATMLength.h>
#include <atmosphere/ATM/ATMInverseLength.h>
#include <atmosphere/ATM/ATMOpacity.h>
#include <atmosphere/ATM/ATMHumidity.h>
#include <atmosphere/ATM/ATMFrequency.h>
#include <atmosphere/ATM/ATMWaterVaporRadiometer.h>
#include <atmosphere/ATM/ATMWVRMeasurement.h>
#include <atmosphere/ATM/ATMProfile.h>
#include <atmosphere/ATM/ATMSpectralGrid.h>
#include <atmosphere/ATM/ATMRefractiveIndex.h>
#include <atmosphere/ATM/ATMSkyStatus.h>
#include <atmosphere/ATM/ATMAngle.h>
/* #else */
/* //#ATM Not available; mimic the classes and functions used */
/* namespace atm{ */
/* class Angle */
/* { */
/* public: */
/*   double get(string) const {return 0.0;} */
/* }; */
/* class RefractiveIndexProfile */
/* { */
/* public: */
/*   Angle getDispersiveWetPhaseDelay(int,int) const {return Angle();} */
/* }; */
/* class AtmProfile; */
/* class SkyStatus; */
/* class SpectralGrid; */

/* } */
/* #endif */


namespace casa { //# NAMESPACE CASA - BEGIN


// for simulating corruptions
class CalCorruptor {
  
 public:
  
  CalCorruptor(const int nSim);
  virtual ~CalCorruptor();
  inline unsigned int& nSim() { return nSim_; };
  inline bool& times_initialized() { return times_initialized_; };
  inline int& curr_slot() { return curr_slot_; };
  inline double& curr_time() { return curr_time_; };
  inline double& startTime() { return starttime_; };
  inline double& stopTime() { return stoptime_; };
  inline double& slot_time(const int i) { return slot_times_(i); };
  inline double& slot_time() { return slot_times_(curr_slot()); };
  inline casacore::Vector<double>& slot_times() { return slot_times_; };
  inline float& amp() { return amp_;};
  virtual void initialize() {};

  // a generic initializer that just takes amplitude and simpar
  void initialize(const float amp, const casacore::Record& simpar) {
    amp_=amp;
    simpar_=simpar;   
  };
  inline casacore::Record& simpar() {return simpar_;}
  inline std::string& mode() { return mode_; };

  void setEvenSlots(const double& dt);
  virtual casacore::Complex simPar(const VisIter& vi, VisCal::Type type,int ipar);

  inline unsigned int& nPar() { return nPar_; };
  inline unsigned int& nChan() { return fnChan_[currSpw()]; };  
  inline const unsigned int& focusChan() {return curr_chan_[currSpw()];};
  inline const double& focusFreq() {return curr_freq_;};
  virtual void setFocusChan(int chan) {
    curr_chan_[currSpw()]=chan;
    // WARN:  this assumes constant channel width - more detailed 
    // channel freq may be inaccurate
    double fRes(fWidth()[currSpw()]/double(fnChan()[currSpw()]));
    curr_freq_=fRefFreq()[currSpw()]+chan*fRes;
  };

  virtual void setCurrTime(const double& time);
  
  // inherited from VC
  inline unsigned int& prtlev() { return prtlev_; };
  inline unsigned int& nAnt() { return nAnt_; };
  inline unsigned int& nSpw() { return nSpw_; };  
  inline unsigned int& currAnt() { return curr_ant_; };
  inline unsigned int& currAnt2() { return curr_ant2_; };
  inline unsigned int& currSpw() { return curr_spw_; };
  inline casacore::Vector<float>& fRefFreq() { return fRefFreq_; };
  inline casacore::Vector<float>& fWidth() { return fWidth_; };
  inline casacore::Vector<unsigned int>& fnChan() { return fnChan_; };
  inline casacore::Vector<unsigned int>& currChans() { return curr_chan_; };

  inline bool& freqDepPar() { return freqdep_; };

 protected:
   
   unsigned int nSim_;
   int curr_slot_;
   bool times_initialized_,freqdep_;
   unsigned int nPar_;
   double curr_time_,starttime_,stoptime_,curr_freq_;
   float amp_;
   casacore::Vector<double> slot_times_;   
   casacore::Record simpar_;
   std::string mode_; // general parameter for different kinds of corruptions

   unsigned int prtlev_;   
   unsigned int nAnt_,curr_ant_,nSpw_,curr_spw_,curr_ant2_;
   casacore::Vector<float> fRefFreq_,fWidth_; // for each spw
   casacore::Vector<unsigned int> fnChan_,curr_chan_;

 private:

};







class ANoiseCorruptor : public CalCorruptor {

  public:
    ANoiseCorruptor(): CalCorruptor(1) {};
    virtual ~ANoiseCorruptor();
    virtual void initialize() {
      initialize(1234,1.0);
    }
    void initialize(const int seed, const float amp) {
      rndGen_p = new casacore::MLCG(seed);
      nDist_p = new casacore::Normal(rndGen_p, 0.0, 1.0); // sigma=1.
      amp_=amp;
    };
    virtual casacore::Complex simPar(const VisIter& vi,VisCal::Type type,int ipar);
    virtual casacore::Complex simPar();

  private:
    casacore::MLCG *rndGen_p;
    casacore::Normal *nDist_p;
  };





// D is like ANoise but has a complex amplitude (different sigma in real/imag), and 
// a systematic offset
class DJonesCorruptor : public CalCorruptor {

  public:
    DJonesCorruptor(): CalCorruptor(1) {};
    virtual ~DJonesCorruptor();
    virtual void initialize() {
      initialize(1234,casacore::Complex(1.0,1.0),casacore::Complex(0.0));
    }
    void initialize(const int seed, const casacore::Complex camp, const casacore::Complex offset) {
      rndGen_p = new casacore::MLCG(seed);
      nDist_p = new casacore::Normal(rndGen_p, 0.0, 1.0); // sigma=1.
      camp_=camp;
      offset_=offset;
    };
    virtual casacore::Complex simPar(const VisIter& vi,VisCal::Type type,int ipar);
    inline casacore::Complex& camp() { return camp_; };
    inline casacore::Complex& offset() { return offset_; };

  private:
    casacore::MLCG *rndGen_p;
    casacore::Normal *nDist_p;
    casacore::Complex camp_,offset_;
  };







// this generates fractional brownian motion aka generalized 1/f noise
// class fBM : public casacore::Array<casacore::Double> {
class fBM {

 public:

  fBM(unsigned int i1);
  fBM(unsigned int i1, unsigned int i2);
  fBM(unsigned int i1, unsigned int i2, unsigned int i3);
  // virtual ~fBM(); // not ness if we don't derive from this
  inline bool& initialized() { return initialized_; };
  void initialize(const int seed, const float beta);

  inline casacore::Array<float> data() { return *data_; };
  inline float data(unsigned int i1) { return data_->operator()(casacore::IPosition(1,i1)); };
  inline float data(unsigned int i1, unsigned int i2) { return data_->operator()(casacore::IPosition(2,i1,i2)); };
  inline float data(unsigned int i1, unsigned int i2, unsigned int i3) { return data_->operator()(casacore::IPosition(3,i1,i2,i3)); };


 private:
  bool initialized_;
  casacore::Array<float>* data_;

};






class AtmosCorruptor : public CalCorruptor {

 public:
   AtmosCorruptor();
   AtmosCorruptor(const int nSim);
   virtual ~AtmosCorruptor();

   float& pwv(const int i); 
   casacore::Vector<float>* pwv();
   void initAtm();
   inline float& mean_pwv() { return mean_pwv_; };
   // pwv screen e.g. for a T
   inline casacore::Matrix<float>& screen() { return *screen_p; };
   inline float screen(const int i, const int j) { 
     return screen_p->operator()(i,j); };
   using CalCorruptor::initialize;
   virtual void initialize(const int rxType);

   // use ATM but no time dependence - e.g. for B[Tsys]
   void initialize(const VisIter& vi, const casacore::Record& simpar, VisCal::Type type, const int rxType);
   casacore::Vector<double> antDiams;

   void initialize(const int Seed, const float Beta, const float scale, const int rxType);
   void initialize(const int Seed, const float Beta, const float scale, const int rxType, 
		   const casacore::MSAntennaColumns& antcols);
   // phase corruption gain for a T
   casacore::Complex cphase(const int islot);
   casacore::Complex cphase(const int ix, const int iy, const int islot);
   inline casacore::Vector<float>& antx() { return antx_; };
   inline casacore::Vector<float>& anty() { return anty_; };
   inline float& windspeed() { return windspeed_; };
   inline float& pixsize() { return pixsize_; };

   inline float& tauscale() { return tauscale_; };
   float tsys(const float& airmass);
   float opac(const int ichan);
   inline float& spilleff() { return spilleff_; };

   inline float& tground() { return tground_; };
   inline float& tatmos() { return tatmos_; };
   inline float& trx() { return trx_; };
   inline float& tcmb() { return tcmb_; };
   inline int& rxType() { return rxtype_; };  // 0=2SB, 1=DSB
   // gets slow to calculate 1/exp(hv/kt)-1 all the time so 
   inline double& Rtground() { return Rtground_; };
   inline double& Rtatmos() { return Rtatmos_; };
   //inline casacore::Double& Rtrx() { return Rtrx_; };
   inline double& Rtcmb() { return Rtcmb_; };
   inline float& senscoeff() { return sensitivityCoeff_; };

   virtual casacore::Complex simPar(const VisIter& vi, VisCal::Type type,int ipar);
   
   inline casacore::Vector<unsigned int>& ATMnChan() { return ATMnChan_; };
   inline casacore::Vector<unsigned int>& ATMchanMap(unsigned int ispw) { return ATMchanMap_[ispw]; };
  
   virtual void setFocusChan(int chan) {
     curr_chan_[currSpw()]=chan;
     // WARN:  this assumes constant channel width - more detailed 
     // channel freq may be inaccurate
     double fRes(fWidth()[currSpw()]/double(fnChan()[currSpw()]));
     curr_freq_=fRefFreq()[currSpw()]+chan*fRes;
     // for temp calculations, recalculate the radiances 1/exp(hn/kt)-1
     double hn_k = 0.04799274551*1e-9*focusFreq(); 
     Rtcmb() = 1./(exp(hn_k/tcmb())-1.);
     Rtground() = 1./(exp(hn_k/tground())-1.);
     //Rtrx() = 1./(exp(hn_k/trx())-1.);
     Rtatmos() = 1./(exp(hn_k/tatmos())-1.);
  };

  virtual void setCurrTime(const double& time);
  
 protected:

 private:   
   int rxtype_;
   float mean_pwv_,windspeed_,pixsize_,tauscale_,
     tground_,spilleff_,trx_,tatmos_,tcmb_;
   double Rtatmos_,Rtcmb_,Rtground_;//,Rtrx_
   casacore::Matrix<float>* screen_p; 

   atm::AtmProfile *itsatm;
   atm::RefractiveIndexProfile *itsRIP;
   atm::SkyStatus *itsSkyStatus;
   atm::SpectralGrid *itsSpecGrid;

   casacore::Vector<unsigned int> ATMnChan_;
   casacore::Vector<casacore::Vector<unsigned int> > ATMchanMap_;

   casacore::Block<casacore::Vector<float>*> pwv_p;
   casacore::Vector<float> antx_,anty_;  // antenna positions in units of screen resl

   casacore::Vector<float> airMass_; // length= nAnt, recalculated if ness
   bool airMassValid_;
   double airMassTime_;
   float sensitivityCoeff_;
};





class GJonesCorruptor : public CalCorruptor {

 public:
   GJonesCorruptor(const int nSim);
   virtual ~GJonesCorruptor();

   //casacore::Complex& drift(const casacore::Int i);  // drift as fBM
   casacore::Matrix<casacore::Complex>* drift();   
   inline float& tsys() { return tsys_; };
   virtual void initialize();
   void initialize(const int Seed, const float Beta, const float scale);
   casacore::Complex gain(const int icorr, const int islot);  // tsys scale and time-dep drift   
   virtual casacore::Complex simPar(const VisIter& vi, VisCal::Type type,int ipar);

   // for the residual/gaussian noise
   void initialize(const int seed, const casacore::Complex camp) {
     rndGen_p = new casacore::MLCG(seed);
     nDist_p = new casacore::Normal(rndGen_p, 0.0, 1.0); // sigma=1.
     camp_=camp;
    };
    inline casacore::Complex& camp() { return camp_; };

 protected:

 private:   
   float tsys_;
   casacore::Block<casacore::Matrix<casacore::Complex>*> drift_p;
   // RI todo rearrange so there's a Gauss corruptor for AN,D,G, a fBMcorrupt,etc
   casacore::MLCG *rndGen_p;
   casacore::Normal *nDist_p;
   casacore::Complex camp_;
};





}
#endif
