//# DelayRateFFT.cc: Part of the implementation of FringeJones
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003,2011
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

#include <synthesis/MeasurementComponents/FringeJones.h>

#include <synthesis/MeasurementComponents/SolveDataBuffer.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>

#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/OS/HostInfo.h>
#include <fftw3.h>

#include <gsl/gsl_rng.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_multimin.h>

#include <iomanip>                // needed for setprecision

// DEVDEBUG gates the development debugging information to standard
// error; it should be set to 0 for production.

#define DEVDEBUG false

using namespace casa::vi;
using namespace casacore;
 
namespace casa {

Complex
dotMatrixWithModel(const Matrix<Complex>& data, double k, double l, double offset);

Complex
dotMatrixWithModel2(const Matrix<Complex>& f, double k, double l, double offset);

Complex
dotWithOffsets(const Cube<Complex>& ft, const Vector<float>& offsets, double k, double l);

tuple<double, double, double, double>
multibandFFTs(const Array<Complex>& ffts, const Vector<float>& offsets);

double
multibandFFT(const Vector<Complex>& peaks, const Vector<float>& offsets);

tuple<double, double, double, double>
refineSearch2(const Cube<Complex>& ft,  const Vector<float>& offsets, double ipkt0, double ipkch0);

tuple<double, double, double, double>
bruteForceDelay(const Cube<Complex>& ft,  const Vector<float>& offsets, int ipkt, int ipkch);



static void unitize(Array<Complex>& vC) 
{
    Array<float> vCa(amplitude(vC));
    // Divide by non-zero amps
    vCa(vCa<FLT_EPSILON)=1.0;
    vC /= vCa;
}

SDBListGridManagerCombo::SDBListGridManagerCombo(SDBList& sdbs) :
    SDBListGridManager(sdbs),
    nchan_(0)
{
    std::set<double> fmaxes_;
    std::set<double> fmins_;

    if (sdbs.nSDB()==0) {
        // The for loop is fine with an empty list, but code below it
        // isn't and there's nothing to lose by bailing early!
        if (DEVDEBUG) {
            cerr << "No data I guess?";
        }
        return;
    }
    
    for (int i=0; i != sdbs_.nSDB(); i++) {
        SolveDataBuffer& sdb = sdbs_(i);
        int pspw = sdb.spectralWindow()(0);
        double t = sdbs_(i).time()(0);
        times_.insert(t); 
        if (spwins_.find(pspw) == spwins_.end()) {
            spwins_.insert(pspw);
            const Vector<double>& fs = sdb.freqs();
            df_ = fs[1] - fs[0];
            pspwIdToFreqMap_[pspw] = &(sdb.freqs());
            nchan_ = max(nchan_, sdb.nChannels());
            fmaxes_.insert(fs(nchan_-1));
            fmins_.insert(fs(0));
        } else {
            continue;
        }
    }
    nt_ = times_.size();
    // nt_ = sdbs_.nSDB()/spwins_.size();
    tmin_ = *(times_.begin());
    tmax_ = *(times_.rbegin());
    dt_ = (tmax_ - tmin_)/(nt_ - 1);
    // If there's only one channel it makes no sense to calculate delays,
    // but we still do a 2D FFT and we don't want to divide by zero anywhere.
    if (nchan_ == 1) {
      df_ = 1;
      return;
    }
    size_t i = 0;
    for (auto p=spwins_.begin(); p!=spwins_.end(); p++) {
        spwPMap_[*p] = i;
        i++;
    }
}




float
SDBListGridManagerCombo::getRefFreqFromLSPW(int lspw) {
    auto p = spwins_.begin();
    std::advance(p, lspw);
    int pspw = *p;
    const Vector<double>& fs = *(pspwIdToFreqMap_[pspw]);
    return fs[0];
}
   
DelayRateFFT::DelayRateFFT(SDBList& sdbs, int refant, const std::vector<bool>& paramFlags,
                           Array<double>& delayWindow, Array<double>& rateWindow, LogIO& logSink) :
    f0_(sdbs.centroidFreq() / 1.e9),      // GHz, for delayrate calc
    refant_(refant),
    paramFlags_(paramFlags),
    delayWindow_(delayWindow),
    rateWindow_(rateWindow),
    logSink_(logSink),
    Vall_(),
    xcount_(),
    sumw_(),
    sumww_(),
    activeAntennas_(),
    allActiveAntennas_()
{}

DelayRateFFT *
DelayRateFFT::makeAChild(int concat, SDBList& sdbs,
                         int refant,
			 const std::vector<bool>& paramFlags_,
                         Array<double>& delayWindow_,
                         Array<double>& rateWindow_,
                         LogIO& logSink)
{
    if (concat) {
        return new DelayRateFFTConcat(sdbs, refant, paramFlags_, delayWindow_, rateWindow_, logSink);
    } else {
        return new DelayRateFFTCombo(sdbs, refant, paramFlags_, delayWindow_, rateWindow_, logSink);
    }
}

Matrix<float>
DelayRateFFT::delay() const {
    IPosition start(2, 1, 0);
    IPosition stop(2, 3*nCorr_-1, nElem_-1);
    IPosition stride(2, 3, 1);
    Slicer sl(start,  stop, stride, Slicer::endIsLast);
    return param_(sl);
}

Matrix<float>
DelayRateFFT::rate() const {
    IPosition start(2, 2, 0);
    IPosition stop(2, 3*nCorr_-1, nElem_-1);
    IPosition stride(2, 3, 1);
    Slicer sl(start,  stop, stride, Slicer::endIsLast);
    return param_(sl);
}


void DelayRateFFT::removeAntennasCorrelation(int icor, std::set< int > s) {
    std::set< int > & as = activeAntennas_.find(icor)->second;
    for (std::set< int >::iterator it=s.begin(); it!=s.end(); it++) {
        as.erase(*it);
    }
}

void
DelayRateFFT::printActive() {
    for (int icorr=0; icorr != nCorr_; icorr++) {
        cerr << "Antennas found for correlation " << icorr << ": ";
        for (std::set<int>::iterator it = activeAntennas_[icorr].begin();
             it != activeAntennas_[icorr].end(); it++) {
            cerr << *it << ", ";
        }
        cerr << endl;
    }
    cerr << endl;
}    



// DelayRateFFTCombo is modeled on DelayFFT in KJones.{cc|h}
DelayRateFFTCombo::DelayRateFFTCombo(SDBList& sdbs, int refant, const std::vector<bool>& paramFlags0,
				     Array<double>& delayWindow, Array<double>& rateWindow, LogIO& logSink) :
    DelayRateFFT(sdbs, refant, paramFlags0, delayWindow, rateWindow, logSink),
    gm_(sdbs)
{
    if (DEVDEBUG) {
        gm_.describe();
    }
    nt_ = gm_.nt_;
    nChan_ = gm_.nchan_;
    
    // We might want to pad these too
    nPadFactor_ = 4;
    nPadT_ = nPadFactor_*nt_;
    nPadChan_ = nPadFactor_*nChan_;
    nspw_ = gm_.nSPW();
    dt_ = gm_.dt_;
    df_ = gm_.df_ / 1.e9;
    // FIXME: We should allow single timesteps if we are not solving for rate!
    // And we should check we are not solving for delay if we have a single channel.
    // The grid manager should know which parameters are active in the solve!
    //
    if (nt_ < 2)  {
        throw AipsError("Can't do a 2-dimensional FFT on a single timestep! Please consider changing solint to avoid orphan timesteps.");
    }
    IPosition ds = delayWindow_.shape();
    if (ds.size()!=1 || ds.nelements() != 1) {
        throw AipsError("delaywindow must be a list of length 2.");
    }
    IPosition rs = rateWindow_.shape();
    if (rs.size()!=1 || rs.nelements() != 1) {
        throw AipsError("ratewindow must be a list of length 2.");
    }
    int nCorrOrig(sdbs(0).nCorrelations());
    nCorr_ = (nCorrOrig> 1 ? 2 : 1); // number of p-hands
    for (int i=0; i<nCorr_; i++) {
        activeAntennas_[i].insert(refant_);
    }
    // when we get the visCubecorrected it is already
    // reduced to parallel hands, but there isn't a
    // corresponding method for flags.
    int corrStep = (nCorrOrig > 2 ? 3 : 1); // step for p-hands
    for (int ibuf=0; ibuf != sdbs.nSDB(); ibuf++) {
        SolveDataBuffer& s(sdbs(ibuf));
        for (int irow=0; irow!=s.nRows(); irow++) {
            int a1(s.antenna1()(irow)), a2(s.antenna2()(irow));
            allActiveAntennas_.insert(a1);
            allActiveAntennas_.insert(a2);
        }
    }
    nElem_ =  1 + *(allActiveAntennas_.rbegin()) ;

    IPosition aggregateDim(2, nCorr_, nElem_);
    xcount_.resize(aggregateDim);
    sumw_.resize(aggregateDim);
    sumww_.resize(aggregateDim);
    peak_.resize(aggregateDim);

    xcount_ = 0;
    sumw_ = 0.0;
    sumww_ = 0.0;
    IPosition dataSize(5, nCorr_, nElem_, nspw_, nPadT_, nPadChan_);
    Vall_.resize(dataSize);
    int totalRows = 0;   // used?
    int goodRows = 0;    // used?

    if (DEVDEBUG) {
      cerr << "DelayRateFFTCombo constructor: Here" << endl;
    }
    for (int ibuf=0; ibuf != sdbs.nSDB(); ibuf++) {
        SolveDataBuffer& s(sdbs(ibuf));
        totalRows += s.nRows();
        if (!s.Ok())
            continue;

        int nr = 0;   // used?
        for (int irow=0; irow!=s.nRows(); irow++) {
            if (s.flagRow()(irow))
                continue;
            int iant;
            int a1(s.antenna1()(irow)), a2(s.antenna2()(irow));
            if (a1 == a2) { continue; } // we don't do autocorrelations
            else if (a1 == refant_) { iant = a2; }
            else if (a2 == refant_) { iant = a1; }
            else { continue; } // not a baseline to reference antenna
            // v has shape (nelems, ?, nrows, nchannels); can't be a reference.
            Cube<Complex> v = s.visCubeCorrected();
            const Cube<float>& w( s.weightSpectrum() );
            const Cube<bool>& fl( s.flagCube() );
            int pspw = s.spectralWindow()(0);
            int ispw = gm_.getLSPW(pspw);
            int t_index = gm_.getTimeIndex(s.time()(0));
            // FIXME! ispw is the Measurement Set spectral window; it
            // doesn't follow that that is addressible in our array
            // which is dimensioned for logical spectral
            // window. E.g. and i.e., if we are not joining spectral
            // windows, the spectral-window dimension of our target
            // array will always have size 1
            IPosition start (5,        0,   iant, ispw, t_index,      0);
            IPosition stop  (5,   nCorr_,      1,    1,       1, nChan_);
            IPosition stride(5,        1,      1,    1,       1,      1);
            Slicer target_slice(start, stop, stride, Slicer::endIsLength); 
            // Slicer::endIsLast is also possible
            if (DEVDEBUG && false) {
                cerr << " nSDBs" << sdbs.nSDB()
                     << " nspwins " << gm_.spwins_.size() << endl;
                cerr <<  "nCorr_ " << nCorr_
                     << " iant " << iant
                     << " ispw " << ispw
                     << " t_index " << t_index
                     << " s.time()(0) " << s.time()(0)
                     << " nt_ " << nt_
                     << " dt_ " << dt_
                     << " nChan_ " << nChan_
                     << " corrStep " << corrStep
                     << " distinct times " << gm_.times_.size()
                     << endl;
            }
            Slicer source_slice(IPosition(3, 0,         0, irow),
                                IPosition(3, nCorr_,  nChan_, 1),
                                IPosition(3, corrStep,      1,  1), Slicer::endIsLength);
                
            Slicer flagSlice(IPosition(3, 0,             0, irow),
                             IPosition(3, nCorr_,    nChan_, 1),
                             IPosition(3, corrStep,       1, 1), Slicer::endIsLength);
            nr++;
            Array<Complex>rhs( v(source_slice).nonDegenerate(1) );
            const Array<float>& weights( w(source_slice).nonDegenerate(1) );
            unitize(rhs); 
            Vall_(target_slice).nonDegenerate(1) = rhs * weights;
            const Array<bool>& flagged( fl(flagSlice).nonDegenerate(1) );

            // Zero flagged entries.
            Vall_(target_slice).nonDegenerate(1)(flagged) = Complex(0.0);

            if (!allTrue(flagged)) {
                for (int icorr=0; icorr<nCorr_; ++icorr) {
                    // Book keeping now done per spw!
                    IPosition p(3, icorr, iant, ispw);
                    bool actually = false;
                    activeAntennas_[icorr].insert(iant);
                    for (int ichan=0; ichan != (int) nChan_; ichan++) {
                        IPosition pchan(2, icorr, ichan);
                        if (!flagged(pchan)) {
                            float wv = weights(pchan);
                            xcount_(p)++;
                            sumw_(p) += wv;
                            sumww_(p) += wv*wv;
                            actually = true;
                        }
                    }
                    if (actually) {
                        activeAntennas_[icorr].insert(iant);
                        goodRows++;
                    }
                }
            }
        }
    }
}


// What even *is* this?
DelayRateFFTCombo::DelayRateFFTCombo(Array<Complex>& data, float f0, float df, float dt, SDBList& s, 
				     const std::vector<bool>& paramFlags,
                                     Array<double>& delayWindow, Array<double>& rateWindow, LogIO& logSink) :
    DelayRateFFT(s, -1, paramFlags, delayWindow, rateWindow, logSink),
    gm_(s)
{
    dt_ = dt;
    df_ = df;
    IPosition shape = data.shape();
    nCorr_ = shape(0);
    nElem_ = shape(1);
    nspw_ = shape(2);
    nt_ = shape(3);
    nChan_ = shape(4);
    IPosition dataSize(5, nCorr_, nElem_, nspw_, nt_, nChan_);
    Vall_.resize(dataSize);
    
    IPosition start(5, 0, 0, 0, 0, 0);
    IPosition stop(5, nCorr_,  nElem_, nspw_, nt_, nChan_);
    IPosition stride(5, 1, 1, 1, 1);
    Slicer target_slice(start, stop, stride, Slicer::endIsLength);
    Vall_(target_slice) = data;
    
    unitize(Vall_);

}

void
DelayRateFFTCombo::FFT() {
    if (DEVDEBUG) {
        cerr << "DelayRateFFTCombo::FFT()" << endl;
    }
    // Axes are 0: correlation (i.e., hand of polarization), 1: antenna, 2: spectral window, 3: time, 4: channel
    // the machinery is there to say that we only want to FFT the last two axes
    Vector<bool> ax(5, false);
    ax(3) = true;
    ax(4) = true;
    // Also copied from DelayFFT in KJones.
    // we make a copy to FFT in place.
    ArrayLattice<Complex> c(Vall_);
    LatticeFFT::cfft0(c, ax, true);
    if (DEVDEBUG) {
        cerr << "FFT transformed" << endl;
    }
}

// In the new paradigm, this is where the new stuff happens. Instead of
// interpolating the peaks on a single big grid, we have to synthesise
// our estimate from separately FFT-ed spectral windows, using the new
// off-grid peak formalism
void
DelayRateFFTCombo::searchPeak() {
    if (DEVDEBUG) {
        cerr << "DelayRateFFTCombo::searchPeak()" << endl;
    }
    
    // Recall param_ -> [phase, delay, rate] for each correlation
    param_.resize(3*nCorr_, nElem_); // This might be better done elsewhere.
    param_.set(0.0);
    flag_.resize(3*nCorr_, nElem_);
    flag_.set(true);  // all flagged initially

    double bw = float(nChan_)*df_;
    for (int icorr=0; icorr<nCorr_; ++icorr) {
        flag_(icorr*3 + 0, refant()) = false; 
        flag_(icorr*3 + 1, refant()) = false;
        flag_(icorr*3 + 2, refant()) = false;
        for (int ielem=0; ielem<nElem_; ++ielem) {
            if (ielem==refant()) {
                continue;
            }
            if (activeAntennas_[icorr].find(ielem)==activeAntennas_[icorr].end()) {
                continue;
            }

            // Below is the gory details for turning delay window into index range
            int sgn = (ielem < refant()) ? 1 : -1;
            double d0 = sgn*delayWindow_(IPosition(1, 0));
            double d1 = sgn*delayWindow_(IPosition(1, 1));
            if (d0 > d1) std::swap(d0, d1);
            d0 = max(d0, -0.5/df_);
            d1 = min(d1, (0.5-1/nChan_)/df_);
    
            // It's simpler to keep the ranges as signed integers and
            // handle the wrapping of the FFT in the loop over
            // indices. Recall that the FFT result returned has indices
            // that run from 0 to nChan_/2 -1 and then from
            // -nChan/2 to -1, so far as our delay is concerned.
            int i0 = bw*d0;
            int i1 = bw*d1;
            i0 *= nPadFactor_;
            i1 *= nPadFactor_;
            if (i1==i0) i1++;
            // Now for the gory details for turning rate window into index range
            double width = nt_*dt_*1e9*f0_;
            double r0 = sgn*rateWindow_(IPosition(1,0));
            double r1 = sgn*rateWindow_(IPosition(1,1));
            if (r0 > r1) std::swap(r0, r1);
            r0 = max(r0, -0.5/(dt_*1e9*f0_));
            r1 = min(r1, (0.5 - 1/nt_)/(dt_*1e9*f0_));
    
            int j0 = width*r0;
            int j1 = width*r1;
            j0 *= nPadFactor_;
            j1 *= nPadFactor_;
            if (j1==j0) j1++;
            Array<Complex> blVis(
                Vall_(Slicer(
                          IPosition(5, icorr, ielem,     0,   0,      0),
                          IPosition(5,     1,     1, nspw_, nPadT_, nPadChan_),
                          IPosition(5,     1,     1,     1,   1,      1),
                          Slicer::endIsLength)).nonDegenerate(IPosition(1,2)));

            Vector<float> offsets(nspw_);
            double bw = gm_.nchan_ * gm_.df_;
            for (size_t lspw=0; lspw!=size_t(nspw_); lspw++) {
                double f = gm_.getRefFreqFromLSPW(lspw);
                double f0 = gm_.getRefFreqFromLSPW(0);
                offsets(lspw) = (f - f0)/bw;
            }

            // Get the DFT estimates of peak location instead
            tuple<double, double, double, double> mp = multibandFFTs(blVis , offsets);
            double mpkt  = std::get<0>(mp);
            double mpkch = std::get<1>(mp);
            double mpeak = std::get<2>(mp);   // used?
            double marg  = std::get<3>(mp);   // used?

            Complex c0 = dotWithOffsets(blVis, offsets, mpkt, mpkch);
            if (DEVDEBUG) {
                cerr << "DelayRateFFTCombo: abs(c1) " << abs(c0) << endl;
            }
            tuple<double, double, double, double> p = refineSearch(blVis, offsets, mpkt, mpkch);
            double pkt   = std::get<0>(p);
            double pkch  = std::get<1>(p);
            double peak  = std::get<2>(p);
            double phase = std::get<3>(p);

            if (DEVDEBUG) {
                cerr << "[DelayRateFFTCombo::SearchPeak] " << "icorr " << icorr << " ielem " << ielem
                     << " from (" << mpkt << ", " << mpkch << ", peak "  << abs(c0)
                     <<  ", angle " << arg(c0) << ")" 
                     << " to (" << pkt << ", " << pkch << ", peak " << peak << ", angle " << phase <<  ")"
                     << endl;
            }
            peak_(IPosition(2, icorr, ielem)) = peak;
            param_(icorr*3 + 0, ielem) = sgn*phase;
            double delay = (pkch)/double(nChan_);
            if (delay > 0.5) delay -= 1.0;           // fold
            delay /= df_;                            // nsec
            param_(icorr*3 + 1, ielem) = sgn*delay; 
            double rate = (pkt)/double(nt_);
            if (rate > 0.5) rate -= 1.0;
            double rate0 = rate/dt_;
            double rate1 = rate0/(1e9 * f0_); 
            param_(icorr*3 + 2, ielem) = double(sgn*rate1);
            if (DEVDEBUG) {
                cerr << "delay " << sgn*delay << " rate1 " << sgn*rate1 << endl;
            }
            // Set 3 flags.
            flag_(icorr*3 + 0, ielem)=false; 
            flag_(icorr*3 + 1, ielem)=false;
            flag_(icorr*3 + 2, ielem)=false;
            if (DEVDEBUG) {
                cerr << "End of this element/correlation combination" << endl;
                //cerr << "Set everything " << endl;
            }
        }
    }
}


tuple<double, double, double, double>
multibandFFTs(const Array<Complex>& ffts, const Vector<float>& offsets) {
    if (DEVDEBUG) {
        cerr << "multibandFFTs() " << endl;
    }
    // We take the individual band phases from the peaks of the SPWs
    // and assume they are the peculiar phases for their SPW; then we
    // calculate the Direct Discrete FT of those phases on their
    // offsets and read the peak off of that

    // This code is based on multibandFFT below, which we were using to
    // combine the peak values of individual SPW ffts; this version
    // combines *all* the values, because it turns out we can't
    // reliably get the peaks first.
    
    IPosition shp = ffts.shape();
    int nspw = shp(0);
    int nt = shp(1);
    int nchan = shp(2);

    int binScale = 1;
    size_t nbins= size_t(binScale*max(offsets)+1+0.5);
    Vector<double> freqs(nbins);
    freqs = 0;
    for (size_t k=0; k!=nbins; k++) {
        freqs[k] = (double(k) - nbins/2)/float(nbins);
    }
    // We need to store out results in an (nt, nchan, nbins) array this time
    // We do the loop manually because array arithmetic in Casacore is beyond me
    Array<Complex> X(IPosition(3, nbins, nt, nchan));
    X = 0;

    for (size_t ispw=0; ispw!=size_t(nspw); ispw++) {
        for (size_t it=0; it != nt; it++) {
            for (size_t ichan=0; ichan != nchan; ichan++) {
                double x = abs(ffts(IPosition(3, ispw, 0, 0)));
                if (std::isnan(x)) {cerr << "Skipping FFT " << ispw << endl;
                    continue;
                }
                for (size_t ibin=0; ibin!=nbins; ibin++) {
                    Complex rotation = exp(-Complex(0,1)*Complex((2.0*M_PI)*offsets(ispw)*freqs(ibin)));
                    X(IPosition(3, ibin, it, ichan)) += ffts(IPosition(3, ispw, it, ichan))*rotation;
                }
            }
        }
    }
    /* 
    // New!
    Array<Complex> rateAveraged(IPosition(2, nbins, nchan));
    rateAveraged = 0;
    for (size_t ibin; ibin!=nbins; ibin++) {
        for (size_t ichan=0; ichan != nchan; ichan++) {
            for (size_t it=0; it != nt; it++) {
                rateAveraged(IPosition(2, ibin, ichan)) += abs(ffts(IPosition(3, ibin, it, ichan)));
            }
        }
    }
    
    // Search for a peak with delay in the average first
    Int ichanmax1 = -1;
    Int ibinmax1 = -1;
    Double zmax1 = -1.0;
    for (Int ichan=0; ichan != nchan; ichan++) {
        for (Int ibin=0; ibin != nbins; ibin++) {
            Complex c = rateAveraged(IPosition(2, ibin, ichan));
            Double a = abs(c);
            if (a>zmax1) {
                ichanmax1 = ichan;
                ibinmax1 = ibin;
                zmax1 = a;
            }
        }
    }
    // Then we search the time dimension
    zmax1 = -1.0;
    Int itmax1 = -1;
    for (Int it = 0; it != nt; it++) {
        Complex c = X(IPosition(3, ibinmax1, it, ichanmax1));
        Double a = abs(c);
        if (a>zmax1) {
            itmax1 = it;
        }
    }
    cerr << "Averaged stacked DFT peaks at " << itmax1 << "/" << nt << ", "
         << ichanmax1 << "/" << nchan << "; Bin " << ibinmax1
         << " Peak " << abs(X(IPosition(3, ibinmax1, itmax1, ichanmax1)))
         << endl;
 */
    // We search for the maximum ourself, by brute force.
    int itmax = -1;
    int ichanmax = -1;
    int ibinmax = -1;
    double zmax = -1.0;
    for (int ibin=0; ibin != nbins; ibin++) {
        for (int it = 0; it != nt; it++) {
            for (int ichan=0; ichan != nchan; ichan++) {
                Complex c = X(IPosition(3, ibin, it, ichan));
                double a = abs(c);
                if (a>zmax) {
                    itmax = it;
                    ichanmax = ichan;
                    ibinmax = ibin;
                    zmax = a;
                }
            }
        }
    }
    //cerr << "Unaveraged stacked DFT peaks at " << itmax << "/" << nt << ", "
    //     << ichanmax << "/" << nchan << "; Bin " << ibinmax
    //     << " Peak " << abs(X(IPosition(3, ibinmax, itmax, ichanmax))) 
    //     << endl;
    //for (Int i=0; i < nspw; i++) {
    //    cerr << "Peak for bin " << i << " = " << abs(ffts(IPosition(3, i, itmax, ichanmax))) << endl;
    //}
    
    Complex c = X(IPosition(3, ibinmax, itmax, ichanmax));
    double dpkch = freqs(ibinmax);
    
    tuple<double, double, double, double> t;
    t = std::make_tuple(double(itmax), double(ichanmax) + dpkch, abs(c), arg(c));
    // t = std::make_tuple(Double(itmax), Double(ichanmax), abs(c), arg(c));
    if (DEVDEBUG) {
        cerr << "itmax " << itmax << " ichanmax " << ichanmax << " ibinmax " << ibinmax
             << " peak " << abs(c) << endl;
        cerr << "MultibandFFTs dpkch=" << dpkch << endl;
        cerr << "multibandFFTs() finished" << endl;
    }
    return t;
}
    
double
multibandFFT(const Vector<Complex>& peaks, const Vector<float>& offsets) {
    // We take the individual band phases from the peaks of the SPWs
    // and assume they are the peculiar phases for their SPW; then we
    // calculate the Direct Discrete FT of those phases on their
    // offsets and read the peak off of that
    int nspw = peaks.size();

    Vector<float> amps( amplitude(peaks) );
    int len;
    amps.shape(len);

    float eps = 1e-10;
    std::set<size_t> badInds;
    for (size_t i=0; i!=size_t(len); i++) {
        if (amps[i] < eps) {
            if (DEVDEBUG) {
                cerr << " blacklisting " << i << endl;
            }
            badInds.insert(i);
        }
    }
    Vector<Complex> phasors( peaks/amplitude(peaks) );

    // I want to print angles but I can't get the API to do that
    // in a reasonable way; arg(phasors) doesn't work
    // Vector<Float> angles ( arg(phasors) );
    if (DEVDEBUG) {
        cerr << "phasors " << phasors << endl;
    }
    // FIXME: the last offset is at the *beginning* of the subband!
    // size_t nbins=2*size_t(max(offsets)+1+0.5);
    size_t nbins= size_t(max(offsets)+1+0.5);

    Vector<float> freqs(nbins);
    freqs = 0;
    for (size_t k=0; k!=nbins; k++) {
        freqs[k] = (float(k) - nbins/2)/float(nbins);
    }
    Vector<Complex> X(nbins);
    X = 0;
    for (size_t n=0; n!=size_t(nspw); n++) {
        if (badInds.find(n) != badInds.end()) {
            if (DEVDEBUG) {
                cerr << " skipping " << n << endl;
            }
            continue;
        }
        for (size_t k=0; k!=nbins; k++) {
            // FIXME: also swap signs here!
            X[k] += peaks[n]*exp(-Complex(0,1)*Complex((2.0*M_PI)*offsets(n)*freqs(k)));
            // X[k] += phasors[n]*exp(-Complex(0,1)*Complex((2.0*M_PI)*offsets(n)*freqs(k)));
        }
    }
    int k_max = -1;
    float zmax = -1.0;
    for (size_t k=0; k!=nbins; k++) {
        Complex z = X[k];
        float a = abs(z);
        if (DEVDEBUG) {
            cerr << "DFT Bin " << k << " freq " << freqs(k) << " coeff " << a << endl;
        }
        if (a>zmax) {
            k_max = k;
            zmax = a;
        }
    }
    if (DEVDEBUG) {
        cerr << "k_max = " << k_max 
             << "; peak at k_max= " << abs(X[k_max]) 
             << "; freqs(k_max) = " << freqs(k_max) << endl;
    }
    return freqs(k_max);
}

// Auxilliary function
Complex
dotWithOffsets(const Cube<Complex>& ft, const Vector<float>& offsets, double k, double l) {
    int nspw = ft.nrow();
    int ni = ft.ncolumn();
    int nj = ft.nplane();

    if (k<0) k += (ni);
    if (l<0) l += (nj);
    Complex p(0.0, 0.0);
    for (int s=0; s!=nspw; s++) {
        const Matrix<Complex>& ft_s = ft.yzPlane(s);
        double f_off = offsets(s);
        Complex r = dotMatrixWithModel(ft_s, k, l, f_off);
        p += r;
    }    
    return p;
}

// We need a function to minimize, which has to return a real value,
// but when we're done we need to find the peak and also its argument,
// so we factor out the complex version...
Complex
c_peak_fn(const gsl_vector *x, void *vparams) {
    std::pair< Cube<Complex> const *, Vector<float> const * > *params =
        (std::pair< Cube<Complex> const *, Vector<float> const * > *)(vparams );

    double k = gsl_vector_get(x, 0);
    double l = gsl_vector_get(x, 1);

    const Cube<Complex>& ft ( *(params->first ));
    const Vector<float>& offsets ( *(params->second));
    return dotWithOffsets(ft, offsets, k, l);
}

// ... and then call it from a real version that we can give to the
// optimizer (with a sign change; by tradition these are minimizer
// routines and we want a maximum)
double
my_peak_fn(const gsl_vector *x, void *vparams) {
    Complex p = c_peak_fn(x, vparams);
    return -abs(p);
}

tuple<double, double, double, double>
bruteForceDelay(const Cube<Complex>& ft,  const Vector<float>& offsets, int ipkt, int ipkch) {
    double k(ipkt);
    double l(ipkch);
    int n = 10;

    double l_p = l;
    Complex peak = Complex(0, 0);
    for (int i=-n; i!=n+1; i++) {
        double dch = double(i)/(2*n);
        Complex p = dotWithOffsets(ft, offsets, k, l+dch);
        if (abs(p) > abs(peak)) {
            if (DEVDEBUG) {
                cerr << "[bruteForceDelay] l " << l+dch << " peak " << abs(p) << endl;
            }
            peak = p;
            l_p = l+dch;
            
        }
    }            
    tuple<double, double, double, double> t;
    t = std::make_tuple(k, l_p, abs(peak), arg(peak));
    return t;
}

tuple<double, double, double, double>
DelayRateFFTCombo::refineSearch(const Cube<Complex>& ft,  const Vector<float>& offsets, double pkt, double pkch) {
    // small@jive.eu: I borrowed most of this code from the GSL documentation of multimin:
    // <https://www.gnu.org/software/gsl/doc/html/multimin.html>
    if (DEVDEBUG) {
        cerr << "refineSearch" << endl;
    }
    const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex2;
    /* Starting point */
    gsl_vector *x = gsl_vector_alloc (2);
    gsl_vector_set(x, 0, pkt);
    gsl_vector_set(x, 1, pkch);
    if (DEVDEBUG) {
        cerr << "pkch starts at " << pkch << endl;
    }
    /* Set initial step sizes */
    /* Fixme! I need to think harder about this value! */
    gsl_vector* steps = gsl_vector_alloc (2);
    gsl_vector_set_all(steps, 0.01);
    
    /* Initialize method and iterate */
    
    gsl_multimin_function minex_func;
    std::pair< Cube<Complex> const * , Vector<float> const * > par = make_pair(&ft, &offsets);
     
    minex_func.n = 2;
    minex_func.f = my_peak_fn;
    minex_func.params = &par;
     
    gsl_multimin_fminimizer *s = gsl_multimin_fminimizer_alloc(T, 2);
    gsl_multimin_fminimizer_set (s, &minex_func, x, steps);

    float minstep = 1e-5;
    int status;
    size_t iter = 0;
    do {
        if (DEVDEBUG) {
            cerr << "Starting iteration" << endl;
        }
        
        iter++;
        status = gsl_multimin_fminimizer_iterate(s);
        if (status) break;
        double size = gsl_multimin_fminimizer_size(s);
        status = gsl_multimin_test_size(size, minstep);
        if (status == GSL_SUCCESS) {
            printf ("converged to minimum at\n");
        }
        if (DEVDEBUG) {
            printf("%5zd ipkt %12.5e ipkch %12.5e f() = %12.5g size = %12.5f\n",
                   iter,
                   gsl_vector_get(s->x, 0),
                   gsl_vector_get(s->x, 1),
                   s->fval,
                   size);
        }
    } while (status == GSL_CONTINUE && iter < 5);
    // while (status == GSL_CONTINUE && iter < 100);
    tuple<double, double, double, double> p;
    // if (status == GSL_SUCCESS) {
    if (1) {
        // Double peak = gsl_multimin_fminimizer_minimum(s);
        double ipkt  = gsl_vector_get(s->x, 0);
        double ipkch = gsl_vector_get(s->x, 1);
        Complex c = c_peak_fn(s->x, &par);
        p = std::make_tuple(ipkt, ipkch, abs(c), arg(c));
    } else {
        p = std::make_tuple(pkt, pkch, 0.0, 0.0);
    }
    gsl_vector_free(steps);
    gsl_vector_free(x);
    gsl_multimin_fminimizer_free(s);
     
    return p;
}

float
DelayRateFFTCombo::snr(int icorr, int ielem, float delay, float rate) {
    // We calculate a signal-to-noise ration for the 2D FFT fringefit
    // using a formula transcribed from AIPS FRING.
    //
    // Have to convert delay and rate back into indices on the padded 2D grid.

    IPosition p(2, icorr, ielem);
    float peak = peak_(p);
    if (peak > 0.999*sumw_(p)) {
      //cerr << "Clipping peak for element " << ielem << " from " << peak << " to " << 0.999*sumw_(p) << endl;
        peak=0.999*sumw_(p);
    }
    // xcount is number of data points for baseline to ielem
    // sumw is sum of weights,
    // sumww is sum of squares of weights
    float cwt;
    if (fabs(sumw_(p))<FLT_EPSILON) {
        cwt = 0;
        if (DEVDEBUG) {
            cerr << "Correlation " << icorr << " antenna " << ielem << ": sum of weights is zero." << endl;
        }
    } else {
        float x = M_PI/2*peak/sumw_(p);
        // The magic numbers in the following formula are from AIPS FRING
        cwt = (pow(tan(x), 1.163) * sqrt(sumw_(p)/sqrt(sumww_(p)/xcount_(p))));
        if (DEVDEBUG) {
            cerr << "Correlation " << icorr << " antenna " << ielem 
                 << " peak=" << peak << "; xang=" << x << "; xcount=" << xcount_(p) << "; sumw=" << sumw_(p) << "; sumww=" << sumww_(p)
                 << " snr " << cwt << endl;
        }
    }
    return cwt;
}
    

// There isn't a usable sinc lying around that I can see
double sinc(double x) {
    double p = M_PI*x;
    return sin(p)/p;
}

// This implements a Fancy Sinc strategy for finding the peak of a
// single SPW. I no longer know if this can be extended to multiple
// SPWs.
tuple<double, double, double, double>
refineSearch2(const Cube<Complex>& ft, const Vector<float>& offsets, int ipkt0, int ipkch0) {
    double imax, jmax;
    // FIXME! We need to do a single SPW first
    if (ft.nrow() > 1) {
        throw AipsError("Only one spw for now");
    }
    int s = 0;
    const Matrix<Complex>& ft_s(ft.yzPlane(s));
    size_t ni = ft_s.nrow();
    size_t nj = ft_s.ncolumn();
    // we need to do a roll left/down and sum but Casacore doesn't have a matrix roll so we may as well do it by hand
    float pmax = -1;
    size_t ipkt(0);
    size_t ipkch(0);
    Matrix<float> sumAbs(ni, nj);
    for (size_t i=0; i!=ni; i++) {
        // FIXME: The variable i1 is unused!
        // Either use it or lose it!
        // size_t i1 = (i==ni-1) ? 0 : i+1;
        for (size_t j=0; j!=nj; j++) {
            size_t j1 = (j==nj-1) ? 0 : j+1;
            float sumAbs = (abs(ft_s(i, j)) + abs(ft_s(i, j1)));
            if ((sumAbs) > pmax) {
                ipkt = i;
                ipkch = j;
                pmax = sumAbs;
            }
        }
    }
    double y0 = abs(ft_s(ipkt, ipkch));
    double y1 = abs(ft_s(ipkt, (ipkch==nj-1)? 0 : ipkch+1));
    double ym1 = abs(ft_s(ipkt, (ipkch==0)? nj-1 : ipkch-1));

    double z1 =  abs(ft_s((ipkt==ni-1) ? 0 : ipkt+1, ipkch));
    double zm1 =  abs(ft_s((ipkt==0) ? ni-1 : ipkt-1, ipkch));
    
    
    double d0 = y1/(y0+y1);
    double peak( y0/sinc(d0) );
    if (DEVDEBUG) {
        cerr << "y0 " << y0 << " y1 " << y1 << " ym1 " << ym1 << " d0 " << d0 << " sinc(d0) "
             << sinc(d0) << " peak " << peak << endl;
        cerr << "y0 " << y0 << " z1 " << z1 << " zm1 " << zm1 << endl;
        cerr << real(abs(ft_s.row(ipkt)))/y0 << endl;
    }
    double phase( 0.0 );
    imax = double(ipkt);
    jmax = double(ipkch) + d0;
    tuple<double, double, double, double> p = std::make_tuple(imax, jmax, peak, phase);
    return p;
}

Complex
dotMatrixWithModel(const Matrix<Complex>& data, double k, double l, double offset)
{
    size_t ni = data.nrow();
    size_t nj = data.ncolumn();
    Matrix<Complex> model(ni, nj);

    // Note that k is the time index of the array, l is the frequency index.
    // Offsets correspond to frequencies
    double eps = 1e-8;
    int k_int = floor(k);
    double k_del = k - k_int;
    bool k_flag =  (fabs(k_del) < eps);
    int l_int = floor(l);
    double l_del = l - l_int;
    bool l_flag = (fabs(l_del) < eps);
    Complex t0;
    Complex t1;
    // FIXME! We're messing with reversing signs
    for (size_t i=0; i!=ni; i++) {
        if (k_flag) {
            t0 = Complex(i==k);
        } else { // if k isn't an integer!
            t0 = ( (1-exp(Complex(0, -1.0*(2.0*M_PI)*(k-i))))/
                   (1-exp(Complex(0, -1.0*(2.0*M_PI)*(k-i)/double(ni)))) );
            t0 /= ni;
        }
        for (size_t j=0; j!=nj; j++) {
            if (l_flag) {
                t1 = Complex(j==l);
            } else { // if l isn't an integer!
                t1 = ( (1-exp(Complex(0, -1.0*(2.0*M_PI)*(l-j))))/
                       (1-exp(Complex(0, -1.0*(2.0*M_PI)*(l-j)/double(nj)))) );
                t1 /= nj;
            }
            model(i, j) = exp(Complex(0, -1.0*(2.0*M_PI)*offset*l_del))*t0*t1;
        }
    }
    Complex t2 = sum(data*model);
    return t2;
}


Complex
dotMatrixWithModel2(const Matrix<Complex>& data, double k0, double l0, double offset)
{
    size_t ni = data.nrow();
    size_t nj = data.ncolumn();
    Matrix<Complex> model(ni, nj);
    model = 0.0;
    
    double eps = 1e-8;
    int k_int = int(ceil(k0));
    int l_int = int(ceil(l0));
    
    double d0 = k_int - k0;
    double d1 = l_int - l0;

    bool k_flag = (fabs(d0) < eps);
    bool l_flag = (fabs(d1) < eps);

    Complex c0, c1;

    Complex s (0.0);
    Complex t0 = Complex(sin(M_PI*d0)/M_PI)*exp(Complex(0, M_PI*d0));
    Complex t1 = Complex(sin(M_PI*d1)/M_PI)*exp(Complex(0, M_PI*d1));
    for (int dk=-2; dk!=2; dk++) {
        size_t k = (k_int + dk + ni) % ni;
        if (k_flag) {
            c0 = Complex(dk==0);
        } else { // if k isn't an integer!
            c0 = Complex(1/(d0+dk))*t0;
        }
        for (int dl=-2; dl!=2; dl++) {
            size_t l = (l_int+dl+nj) % nj;
            if (l_flag) {
                c1 = Complex(dl==0);
            } else { // if l isn't an integer!
                c1 = Complex(1/(d1+dl))*t1;
            }
            Complex d = data(k, l);
            Complex m = c0*c1;
            s += d*m;
        }
    }
    return s;
}

SDBListGridManagerConcat::SDBListGridManagerConcat(SDBList& sdbs) :
  SDBListGridManager(sdbs)
{
    std::set<double> fmaxes;
    std::set<double> fmins;
    float dfn(0.0);
    int totalChans0(0);

    if (sdbs_.nSDB()==0) {
        // The for loop is fine with an empty list, but code below it
        // isn't and there's nothing to lose by bailing early!
        return;
    }
        
    for (int i=0; i != sdbs_.nSDB(); i++) {
        SolveDataBuffer& sdb = sdbs_(i);

        int spw = sdb.spectralWindow()(0);
        double t = sdbs_(i).time()(0);
        times_.insert(t);
	// If we haven't seen this spectral window before, handle it
        if (spwins_.find(spw) == spwins_.end()) {
	    spwins_.insert(spw);
	    int nActualChannels = sdb.nChannels();
            setNChans(spw, nActualChannels);
            const Vector<double>& fs = sdb.freqs();
            spwIdToFreqMap_[spw] = &(sdb.freqs());
            fmaxes.insert(fs(nActualChannels-1));
            fmins.insert(fs(0));
            totalChans0 += nActualChannels;
	    if (nActualChannels == 1) {
	      dfn = 0;
	    } else {
	      dfn = (fs(nActualChannels-1) - fs(0))/(nActualChannels-1);
	    }
        } else {
            continue;
        }
    }
    nt_ = times_.size();
    tmin_ = *(times_.begin());
    tmax_ = *(times_.rbegin());
    // FIXME: If nt_ is 1 this is infinite
    dt_ = (tmax_ - tmin_)/(nt_ - 1);
    fmin_ = *(fmins.begin());
    fmax_ = *(fmaxes.rbegin());
    if (totalChans0==1) {
      totalChans_ = 1;
      df_ = 0;
    } else {
      totalChans_ = round((fmax_ - fmin_)/dfn + 1);
      df_ = (fmax_ - fmin_)/(totalChans_-1);
    }
    if (DEVDEBUG) {
        cerr << "Global fmin " << fmin_ << " global max " << fmax_ << endl;
        cerr << "nt " << nt_ << " dt " << dt_ << endl;
        cerr << "tmin " << tmin_ << " tmax " << tmax_ << endl;
        cerr << "Global dt " << tmax_ - tmin_ << endl;
        cerr << "Global df " << df_ << endl;
        cerr << "I guess we'll need " << totalChans_ << " freq points in total." << endl;
        cerr << "Compared to " << totalChans0 << " with simple-minded concatenation." << endl;
        cerr << "spwins_.size() " << spwins_.size() << endl;
        cerr << "nSPW() " << nSPW() << endl;
    }
}

// checkAllGridPoints is a diagnostic funtion that should not be called
// in production releases, but it doesn't do any harm to have it
// latent.
void
SDBListGridManagerConcat::checkAllGridpoints() {
    map<int, Vector<double> const *>::iterator it;
    for (it = spwIdToFreqMap_.begin(); it != spwIdToFreqMap_.end(); it++) {
        int spwid = it->first;
        Vector<double> const* fs = it->second;
        int length;
        fs->shape(length);
        for (int i=0; i!=length; i++) {
            double f = (*fs)(i);
            int j = bigFreqGridIndex(f);
            if (DEVDEBUG) {
                cerr << "spwid, i = (" << spwid << ", " << i << ") => " << j << " (" << f << ")" << endl;
            }
        }
    }
    if (DEVDEBUG) {
        cerr << "[1] spwins.size() " << nSPW() << endl;
    }
}

int
SDBListGridManagerConcat::swStartIndex(int spw) {
    Vector<double> const* fs = spwIdToFreqMap_[spw];
    double f0 = (*fs)(0);
    return bigFreqGridIndex(f0);
}
   
DelayRateFFTConcat::DelayRateFFTConcat(SDBList& sdbs, int refant, const std::vector<bool>& paramFlags0,
				       Array<double>& delayWindow, Array<double>& rateWindow, LogIO& logSink) :
    DelayRateFFT(sdbs, refant, paramFlags0, delayWindow, rateWindow, logSink),
    gm_(sdbs)
{
    // Evaluate validity of delay and rate window
    IPosition ds = delayWindow_.shape();
    if (ds.size()!=1 || ds.nelements() != 1) {
        throw AipsError("delaywindow must be a list of length 2.");
    }
    IPosition rs = rateWindow_.shape();
    if (rs.size()!=1 || rs.nelements() != 1) {
        throw AipsError("ratewindow must be a list of length 2.");
    }

    if (DEVDEBUG) {
        gm_.describe();
        cerr << "gm_.nSPW() " << gm_.nSPW() << endl;
    }
    
    nPadFactor_= max(2, 8  / gm_.nSPW());
    
    nt_ = gm_.nt_;              // Total number of gridded timestamps
    nPadT_ = nPadFactor_ * nt_;
    
    nChan_ = gm_.nChannels();   // Total number of gridded channels, over all spws
    nPadChan_ = nPadFactor_*nChan_;

    // Stuff needed for solution units, etc.
    dt_ = gm_.dt_;
    f0_ = sdbs.centroidFreq() / 1.e9;   // GHz, for delayrate calc
    df_ = gm_.df_ / 1.e9;
    df_all_ = gm_.fmax_ - gm_.fmin_;    // not used?

    // This check should be commented out in production:
    // gm_.checkAllGridpoints();

    if (nt_ <= 1)  {
        throw AipsError("Can't do a 2-dimensional FFT on a single timestep! Please consider changing solint to avoid orphan timesteps.");
    }

    int nCorrOrig(sdbs(0).nCorrelations());
    nCorr_ = (nCorrOrig> 1 ? 2 : 1); // number of p-hands
    for (int i=0; i<nCorr_; i++) {
        activeAntennas_[i].insert(refant_);
    }

    std::map<int, int> activeAnts;
    // when we get the visCubecorrected it is already
    // reduced to parallel hands, but there isn't a
    // corresponding method for flags.
    int corrStep = (nCorrOrig > 2 ? 3 : 1); // step for p-hands
    for (int ibuf=0; ibuf != sdbs.nSDB(); ibuf++) {
        SolveDataBuffer& s(sdbs(ibuf));
        if (!s.Ok()) continue;
        for (int irow=0; irow!=s.nRows(); irow++) {
            if (s.flagRow()(irow))
                continue;
            int a1(s.antenna1()(irow)), a2(s.antenna2()(irow));
	    if (a1==a2) continue; // Don't care about autos
            allActiveAntennas_.insert(a1);
            allActiveAntennas_.insert(a2);
	    activeAnts[a1]++;
	    activeAnts[a2]++;
        }
    }

    int nElem0 = 1 + *(allActiveAntennas_.rbegin());
    for (auto pair : activeAnts) {
      if ((pair.second/float(nElem0)) < 2.5 and nt_>=2) {
         logSink_ << "Antenna " << pair.first << " has  "
                  << pair.second/float(nElem0)
                  << " visibilities per baseline and will be omitted from this solution interval."
                  << LogIO::POST;
	allActiveAntennas_.erase(pair.first);
      }
    }

    if (allActiveAntennas_.empty()) {
        throw AipsError("No antenna has enough data to fringefit");
    }

    nElem_ =  1 + *(allActiveAntennas_.rbegin()) ;

    IPosition aggregateDim(2, nCorr_, nElem_);
    xcount_.resize(aggregateDim);
    xcount_ = 0;

    // Accumulate weight sums in Double;
    //   copy to persistent Matrix<Float>s at the end.
    Matrix<double> sumw2(nCorr_,nElem_);
    sumw2.set(0.0);
    Matrix<double> sumww2(nCorr_,nElem_);
    sumww2.set(0.0);

    if (DEVDEBUG) {
        cerr << "Filling FFT grid with " << sdbs.nSDB() << " data buffers." << endl;
    }

    // Create workspace for big FFT
    //  2D transform axes are first two axes (fastest)
    IPosition paddedDataSize(4, nPadT_, nPadChan_, nCorr_, nElem_);
    Vpad_.resize(paddedDataSize);


    int totalRows = 0;
    int goodRows = 0;
    for (int ibuf=0; ibuf != sdbs.nSDB(); ibuf++) {
        SolveDataBuffer& s(sdbs(ibuf));
        totalRows += s.nRows();
        if (!s.Ok())
	  continue;  // This SDB is bad for some reason; skip it

	// Current buffer info
	//  (Each SDB is a single timestamp, and single spw)
	int spw = s.spectralWindow()(0);
	int f_index = gm_.swStartIndex(spw);  
	int t_index = gm_.getTimeIndex(s.time()(0));
	int spwchans = gm_.getNChans(spw);

	// For indexing the input data/wts/flags from the current SDB
	//  [icorr,chans,irow]
	// NB: icorr, iant will be updated for each row 
	IPosition  startIn(3, 0, 0,        0);
	IPosition lengthIn(3, 1, spwchans, 1);
	IPosition strideIn(3, 1, 1,        1);

	// For indexing the slice of Vpad_ into which data is deposited
	//  [itime,chans,icorr,iant]
	//  NB: iant will be updated for each row, 

	IPosition  startOut(4, t_index, f_index,  0, 0);
	IPosition lengthOut(4, 1,       spwchans, 1, 1);
	IPosition strideOut(4, 1,       1,        1, 1);

	//  References to the data/wts/flags
	const Cube<Complex> v(s.visCubeCorrected());
	const Cube<float> w(s.weightSpectrum());
	const Cube<bool> fl(s.flagCube());
	
        int nr = 0;  // used?
        for (int irow=0; irow!=s.nRows(); irow++) {
            if (s.flagRow()(irow))
                continue;

	    nr++;
	    
	    // Is this baseline to the refant_ and not an AC?
            int iant;
            int a1(s.antenna1()(irow)), a2(s.antenna2()(irow));
	    if (allActiveAntennas_.find(a1) == allActiveAntennas_.end()) {
	      continue;
	    }
	    if (allActiveAntennas_.find(a2) == allActiveAntennas_.end()) {
	      continue;
	    }
            if (a1 == a2) {
                continue;
            }
            else if (a1 == refant_) {
	        // first ant is refant, second is iant
	        //  (NB: solution sign will be sorted out elsewhere)
                iant = a2;
            }
            else if (a2 == refant_) {
	        // second ant is refant, first is iant
                iant = a1;
            }
            else {
	      // no, so
                continue;
            }

            // OK, we're not skipping this one so we have to do something.

	  {  // Revised data gatherer, for improved FFT calls
	  
	    // Update IPositions (and thus Slicers) for iant in current irow
	    startIn(2)=irow;
	    startOut(3)=iant;
	   
	    for (int icorr=0; icorr<nCorr_; ++icorr) {

	      // in/out corrs
	      startIn(0)=icorr*corrStep;  // ensures parallel-hands only
	      startOut(2)=icorr;

	      // References to vis/wts/flags in current iant, icorr  (can/should these be Vector<*>)
	      //  (only non-degenerate axis is channel)
	      Slicer insl(startIn,lengthIn,strideIn,Slicer::endIsLength);
	      IPosition inigax(1,1);  // Ignore channel axis in nonDeg so it is kept
	      Array<Complex> vis = v(insl).nonDegenerate(inigax);  
	      Array<bool> flg = fl(insl).nonDegenerate(inigax);
	      Array<float> wts = w(insl).nonDegenerate(inigax);

	      
	      // Set flags for negative weights, and then zero all flagged weights
	      LogicalArray negwt(wts<0.0f);
	      flg(negwt)=true;
	      wts(flg)=0.0f;

	      // Set amplitudes to 1.0
	      unitize(vis);
	      
	      // If some unflagged data occurs in this icorr,irow:  USE IT
	      if (!allTrue(flg) ) {  

		// (Temporary) Double version of weights, for accumulation
		Array<double> wts2(wts.shape());
		convertArray(wts2,wts);

		// Copy weighted data into the padded array
		Slicer outsl(startOut,lengthOut,strideOut,Slicer::endIsLength);
		IPosition outigax(1,1);      // Ignore channel axis in nonDeg
		Array<Complex> Vout(Vpad_(outsl).nonDegenerate(outigax));

		if (DEVDEBUG) {
		  // Report shape stuff, etc.
		  cerr << "nr " << nr
		       << " irow " << endl
		       << "Vpad shape " << Vpad_.shape() << endl
		       << "v shape " << v.shape() << endl
		       << "insl " << insl << endl
		       << "outsl " << outsl << endl;
		  cerr << "s.time()(0) " <<s.time()(0) 
		       << " gm_.tmin_ " << gm_.tmin_ 
		       << " gm_.tmax_ " << gm_.tmax_
		       << " tmax - tmin " << gm_.tmax_ - gm_.tmin_
		       << " time - tmin " << s.time()(0) - gm_.tmin_
		       << " t_index " << t_index
		       << " f_index " << f_index
		       << endl;
		}
		


		// shapes (nchan) of these should all match
		Vout = vis * wts;

		// Count good data, and accumulate weight info
		IPosition countpos(2,icorr,iant);

		xcount_(countpos)+=nfalse(flg);   // the number of unflagged channels

		// Accumulate Double weight sums
		sumw2(countpos)+=double(sum(wts2));  // NB: flagged channels already have zero weights
		sumww2(countpos)+=double(sum(square(wts2)));

		activeAntennas_[icorr].insert(iant);
		goodRows++;   // NB: double-counts for nCorr=2

		if (DEVDEBUG)
		  cout << "irow=" << irow << "->" << "iant=" << iant << " icorr=" << icorr << " " << startIn << "-->" << startOut << endl
		       << " " << vis.shape() << " " << Vpad_(outsl).nonDegenerate().shape()
		       << endl;
	      }

	      
	    } // icorr

	  } // Revised data gatherer
	    
        } // irow

    }  // ibuf
    
    // Size and copy weight info from Double versions
    sumw_.resize(aggregateDim);
    convertArray(sumw_,sumw2);
    sumww_.resize(aggregateDim);
    convertArray(sumww_,sumww2);

    
    if (DEVDEBUG) {
      
      cerr << "In DelayRateFFTConcat::DelayRateFFTConcat " << endl;
      printActive();
      cerr.precision(15);
      cerr << "Constructed a DelayRateFFTConcat object." << endl;
      
      cerr << "xcount_ " << xcount_ << endl;
      cerr << "sumw_   " << sumw_ << endl;
      
      Array<double> sumwf2d(sumw_.shape());
      convertArray(sumwf2d,sumw_);
      cerr << "sumw f/d: " << sumwf2d/sumw2 << endl;
      
      cerr << "sumww_  " << sumww_ << endl;
      
      Array<double> sumwwf2d(sumw_.shape());
      convertArray(sumwwf2d,sumww_);
      cerr << "sumww f/d: " << sumwwf2d/sumww2 << endl;
      
	
      cerr << "totalRows " << totalRows << endl;
      cerr << "goodRows " << goodRows << endl;
      cerr << "memory (GB): "
	   << HostInfo::memoryTotal(true)/1024/1024
	   << " " << HostInfo::memoryTotal(false)/1024/1024
	   << " " << HostInfo::memoryUsed()/1024/1024
	   << " " << HostInfo::memoryFree()/1024/1024
	   << endl << endl;
    }

    
}

DelayRateFFTConcat::DelayRateFFTConcat(Array<Complex>& data, int nPadFactor, float f0, float df, float dt, SDBList& s,
				       const std::vector<bool>& paramFlags, Array<double>& delayWindow, Array<double>& rateWindow, LogIO& logSink) :
    DelayRateFFT(s, 0, paramFlags, delayWindow, rateWindow, logSink),
    gm_(s),
    nPadFactor_(nPadFactor),
     Vpad_() {
    dt_ = dt;
    f0_ = f0;
    df_ = df;
    IPosition shape = data.shape();
    nCorr_ = shape(0);
    nElem_ = shape(1);
    nt_ = shape(2);
    nChan_ = shape(3);
    nPadT_ = nPadFactor_*nt_;
    nPadChan_ = nPadFactor_*nChan_;
    //IPosition paddedDataSize(4, nCorr_, nElem_, nPadT_, nPadChan_);
    IPosition paddedDataSize(4, nPadT_, nPadChan_, nCorr_, nElem_);   // new axis order (CAS-14348)
    Vpad_.resize(paddedDataSize);
    
    IPosition start(4, 0, 0, 0, 0);
    IPosition stop(4,  nt_, nChan_, nCorr_, nElem_);   // new axis order (CAS-14348)
    IPosition stride(4, 1, 1, 1, 1);
    Slicer sl1(start, stop, stride, Slicer::endIsLength);
    Vpad_(sl1) = data;

    unitize(Vpad_);

}

void
DelayRateFFTConcat::FFT() {
    if (DEVDEBUG) {
        cerr << "DelayRateFFTConcat::FFT()" << endl;
    }

    // Shape of the working array
    IPosition Vsh(Vpad_.shape());

    if (DEVDEBUG) {
      int vol=Vsh.product();
      cout << "Vpad_memory (Complex)  = " << vol*double(sizeof(Complex))/1024/1024/1024 << "  (" << Vsh << "=" << vol << ")" << endl;
    }

    bool oldWay(false);
    if (oldWay) {
      cout << "   Old Way ";
      // time,freq on first 2 axes
      Vector<bool> ax0(4,false);
      ax0(0)=true;
      ax0(1)=true;
      ArrayLattice<Complex> c0(Vpad_);
      LatticeFFT::cfft0(c0,ax0,true);

    } else {

      // Do it faster than LatticeFFT by calling fftw directly! (CAS-14348)
      //  (avoids unnecessary copies)
    
      // many-FFT (2d) by fftw
      
      // Reinterpret shape for FFTW variables
      int rank=2;   // 2d FFT
      int n[] = {static_cast<int>(Vsh(1)),static_cast<int>(Vsh(0))};    // nChan x nTime
      int howmany = Vsh(2)*Vsh(3);  // nElem_*nCorr_
      int stride=1;                 // each FFT is on contiguous data
      int dist=Vsh(0)*Vsh(1);       // sample vol per FFT
      
      // use threads
      int numThreads=HostInfo::numCPUs(true);
      fftwf_init_threads();
      fftwf_plan_with_nthreads(numThreads>0 ? numThreads : 1);
      
      // Address of the array we are transforming
      Complex* in=Vpad_.data();
      
      // Generate the plan
      fftwf_plan fftplan = fftwf_plan_many_dft(rank,n,howmany,
					       reinterpret_cast<fftwf_complex *>(in),
					       n,stride,dist,
					       reinterpret_cast<fftwf_complex *>(in),
					       n,stride,dist,
					       FFTW_FORWARD,FFTW_ESTIMATE);

      // Execute it:
      fftwf_execute(fftplan);
      
      // Clean up
      fftwf_destroy_plan(fftplan);

    }
        
}

std::pair<bool, float>
DelayRateFFTConcat::xinterp(float alo, float amax, float ahi) {
    if (amax > 0.0 && alo == amax && amax == ahi)
        return std::make_pair(true, 0.5);

    float denom(alo-2.0*amax+ahi);
    bool cond = amax>0.0 && abs(denom)>0.0 ;
    float fpk = cond ? 0.5-(ahi-amax)/denom : 0.0;
    return std::make_pair(cond, fpk);
}
    
void
DelayRateFFTConcat::searchPeak() {
    if (DEVDEBUG) {
        cerr << "DelayRateFFTConcat::searchPeak()" << endl;
    }

    // Recall param_ -> [phase, delay, rate] for each correlation
    param_.resize(3*nCorr_, nElem_); // This might be better done elsewhere.
    param_.set(0.0);
    flag_.resize(3*nCorr_, nElem_);
    flag_.set(true);  // all flagged initially
    // Save peak amplitude (for snr calc later)
    peak_.resize(IPosition(2,nCorr_,nElem_));
    peak_.set(0.0);
    if (DEVDEBUG) {
        cerr << "nt_ " << nt_ << " nPadChan_ " << nPadChan_ << endl;
        cerr << "Vpad_.shape() " << Vpad_.shape() << endl;
        cerr << "delayWindow_ " << delayWindow_ << endl;

    }
    
    for (int icorr=0; icorr<nCorr_; ++icorr) {
        flag_(icorr*3 + 0, refant()) = false; 
        flag_(icorr*3 + 1, refant()) = false;
        flag_(icorr*3 + 2, refant()) = false;
        for (int ielem=0; ielem<nElem_; ++ielem) {
            if (ielem==refant()) {
                continue;
            }


	    Matrix<Complex> aS;
	    IPosition start(4, 0,      0,         icorr, ielem);
	    IPosition  stop(4, nPadT_, nPadChan_, 1,     1);
	    IPosition  step(4, 1,      1,         1,     1);
	    Slicer sl(start, stop, step, Slicer::endIsLength);
	    aS.reference(Vpad_(sl).nonDegenerate(2));

	    // Handle soluton sign (negate when ielem is 2nd antenna in baseline)
	    int sgn = (ielem < refant()) ? 1 : -1;

            // Below is the gory details for turning delay window into index range
            double bw = float(nPadChan_)*df_;
            double d0 = sgn*delayWindow_(IPosition(1, 0));
            double d1 = sgn*delayWindow_(IPosition(1, 1));
            if (d0 > d1) std::swap(d0, d1);
            d0 = max(d0, -0.5/df_);
            d1 = min(d1, (0.5-1/nPadChan_)/df_);

            // It's simpler to keep the ranges as signed integers and
            // handle the wrapping of the FFT in the loop over
            // indices. Recall that the FFT result returned has indices
            // that run from 0 to nPadChan_/2 -1 and then from
            // -nPadChan/2 to -1, so far as our delay is concerned.
            int i0 = bw*d0;
            int i1 = bw*d1;
            if (i1==i0) i1++;
            // Now for the gory details for turning rate window into index range
            double width = nPadT_*dt_*1e9*f0_;
            double r0 = sgn*rateWindow_(IPosition(1,0));
            double r1 = sgn*rateWindow_(IPosition(1,1));
            if (r0 > r1) std::swap(r0, r1);
            r0 = max(r0, -0.5/(dt_*1e9*f0_));
            r1 = min(r1, (0.5 - 1/nPadT_)/(dt_*1e9*f0_));
            
            int j0 = width*r0;
            int j1 = width*r1;
            if (j1==j0) j1++;
            if (DEVDEBUG) {
                cerr << "Checking the windows for delay and rate search." << endl;
                cerr << "bw " << bw << endl;
                cerr << "d0 " << d0 << " d1 " << d1 << endl;
                cerr << "i0 " << i0 << " i1 " << i1 << endl; 
                cerr << "r0 " << r0 << " r1 " << r1 << endl;
                cerr << "j0 " << j0 << " j1 " << j1 << endl; 
            }
            Matrix<float> amp(amplitude(aS));
            int ipkch(0);
            int ipkt(0);
            float amax(-1.0);
            // Unlike KJones we have to iterate in time too
            for (int itime0=j0; itime0 != j1; itime0++) {
                int itime = (itime0 < 0) ? itime0 + nPadT_ : itime0;
                for (int ich0=i0; ich0 != i1; ich0++) {
                    int ich = (ich0 < 0) ? ich0 + nPadChan_ : ich0;
                    // cerr << "Gridpoint " << itime << ", " << ich << "->" << amp(itime, ich) << endl;
                    if (amp(itime, ich) > amax) {
                        ipkch = ich;
                        ipkt  = itime;
                        amax=amp(itime, ich);
                    }
                }
            }
	    peak_(IPosition(2,icorr,ielem))=amax;

	    if (DEVDEBUG) {
	      cout << "peak: "<< IPosition(4,ipkt,ipkch,icorr,ielem) << " " << amax << endl;
	    }
	    
            // Finished grovelling. Now we have the location of the
            // maximum amplitude.

	    // Find amps at pixels bracketing peak on both axes
            //   (NB: handling when peak is at the edge) 

            float alo_ch = amp(ipkt, (ipkch > 0) ? ipkch-1 : nPadChan_-1);
            float ahi_ch = amp(ipkt, ipkch<(nPadChan_-1) ? ipkch+1 : 0);

            float alo_t = amp(ipkt > 0 ? ipkt-1 : nPadT_ -1,     ipkch);
            float ahi_t = amp(ipkt < (nPadT_ -1) ? ipkt+1 : 0,   ipkch);
            if (DEVDEBUG) {
                cerr << "For element " << ielem << endl;
                cerr << "In channel dimension ipkch " << ipkch << " alo " << alo_ch
                     << " amax " << amax << " ahi " << ahi_ch << endl;
                cerr << "In time dimension ipkt " << ipkt << " alo " << alo_t
                     << " amax " << amax << " ahi " << ahi_t << endl;
            }

            std::pair<bool, float> maybeFpkch = xinterp(alo_ch, amax, ahi_ch);
            std::pair<bool, float> maybeFpkt = xinterp(alo_t, amax, ahi_t);

            if (maybeFpkch.first and maybeFpkt.first) {
                // Phase
                Complex c = aS(ipkt, ipkch);
                float phase = arg(c);
                param_(icorr*3 + 0, ielem) = sgn*phase;

		float delay;
		if (gm_.nChannels() == 1) {
		  delay = 0;
		} else {
		  delay = (ipkch)/float(nPadChan_);
		  if (delay > 0.5) delay -= 1.0;           // fold
		  delay /= df_;                           // nsec
		}
                param_(icorr*3 + 1, ielem) = sgn*delay; //

                double rate;
		if (gm_.nTimes() == 1) {
		  rate = 0;
		} else {
		  rate = (ipkt)/float(nPadT_);
		}
                if (rate > 0.5) rate -= 1.0;
                double rate0 = rate/dt_;
                double rate1 = rate0/(1e9 * f0_); 
                param_(icorr*3 + 2, ielem) = float(sgn*rate1); 

		
                if (DEVDEBUG) {
                    cerr << "maybeFpkch.second=" << maybeFpkch.second
                         << ", df_= " << df_ 
                         << " fpkch=" << (ipkch + maybeFpkch.second) << endl;
                    cerr << " maybeFpkt.second=" << maybeFpkt.second
                         << " rate0=" << rate
                         << " 1e9 * f0_=" << 1e9 * f0_ 
                         << ", dt_=" << dt_
                         << " fpkt=" << (ipkt + maybeFpkt.second) << endl;
                        
                }
                if (DEVDEBUG) {
                    cerr << "Found peak for element " << ielem << " correlation " << icorr
                         << " ipkt=" << ipkt << "/" << nPadT_ << ", ipkch=" << ipkch << "/" << nPadChan_
                         << " peak=" << amax 
                         << "; delay " << delay << ", rate " << rate
                         << ", phase " << arg(c) << " sign= " << sgn << endl;
                }
                // Set 3 flags.
                flag_(icorr*3 + 0, ielem)=false; 
                flag_(icorr*3 + 1, ielem)=false;
                flag_(icorr*3 + 2, ielem)=false;
            }
            else {
                if (DEVDEBUG) {
                    cerr << "No peak in 2D FFT for element " << ielem << " correlation " << icorr << endl;
                }
            }
        }
    }
    if (DEVDEBUG) {
      cerr << "peak_=" << peak_ << endl;
      cerr << "R = " << peak_/sumw_ << endl;
    }
}


float
DelayRateFFTConcat::snr(int icorr, int ielem, float delay, float rate) {
    if (DEVDEBUG) {
        cerr << "DelayRateFFTConcat::snr"<< endl;
    }
    // We calculate a signal-to-noise ration for the 2D FFT fringefit
    // using a formula transcribed from AIPS FRING.
    //

    IPosition p(2, icorr, ielem);
    float peak = peak_(p);
    if (peak > 0.999*sumw_(p)) peak=0.999*sumw_(p);
    // xcount is number of data points for baseline to ielem
    // sumw is sum of weights,
    // sumww is sum of squares of weights

    float cwt;
    if (fabs(sumw_(p))<FLT_EPSILON) {
        cwt = 0;
        if (DEVDEBUG) {
            cerr << "Correlation " << icorr << " antenna " << ielem << ": sum of weights is zero." << endl;
        }
    } else {
        float x = M_PI/2*peak/sumw_(p);
        // The magic numbers in the following formula are from AIPS FRING
        cwt = (pow(tan(x), 1.163) * sqrt(sumw_(p)/sqrt(sumww_(p)/xcount_(p))));
        if (DEVDEBUG) {
            cerr << "Correlation " << icorr << " antenna " << ielem 
                 << " peak=" << peak << "; xang=" << x << "; xcount=" << xcount_(p) << "; sumw=" << sumw_(p) << "; sumww=" << sumww_(p)
                 << " snr " << cwt << endl;
        }
    }
    return cwt;
}

} // end namespace
