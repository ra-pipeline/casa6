//# VisBuffGroupAcc.cc: Implementation of VisBuffGroupAcc.h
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
//# $Id: VisBuffAccumulator.cc,v 19.7 2006/01/17 08:22:27 gvandiep Exp $
//----------------------------------------------------------------------------

#include <string>
#include <msvis/MSVis/VisBuffGroupAcc.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/casa/Exceptions/Error.h>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

//----------------------------------------------------------------------------
  
VisBuffGroupAcc::VisBuffGroupAcc(const int& nAnt, 
				 const int& nSpw,
				 const int& nFld,
				 const double& subinterval,
                                 const bool fillModel)
  : nAnt_p(nAnt), 
    nSpw_p(nSpw),
    nFld_p(nFld),
    nBuf_p(0),
    subinterval_p(subinterval),
    fillModel_p(fillModel),
    prenorm_p(false),
    globalTimeStamp_p(0.0),
    VBA_p(),
    spwfldids_p(nSpw,nFld,-1),
    tvi_debug(false)
{
  // Interval MUST be strictly greater than zero
  if (subinterval_p < DBL_EPSILON)
    subinterval_p=0.1;   // TBD: is this reasonable? 

  // NB: Enforcing no prenormalization here, for now

}

//----------------------------------------------------------------------------

VisBuffGroupAcc::~VisBuffGroupAcc()
{
// Null default destructor
//

  // Delete all VBAs.
  // TBD: encapsulate this for more general use?
  for (int i=0;i<nBuf_p;++i)
    if (VBA_p[i]) delete VBA_p[i];

  VBA_p.resize(0);
}

void VisBuffGroupAcc::clearChanMask(std::map<int, Vector<bool>*>& chanmask)
{
  for(std::map<int, Vector<bool>*>::iterator it = chanmask.begin();
      it != chanmask.end(); ++it)
    if(it->second)
      delete it->second;
  chanmask.clear();
}

bool VisBuffGroupAcc::fillChanMask(std::map<int, Vector<bool>*>& chanmask,
                                   const std::string& spwstr,
                                   const MeasurementSet& ms)
{
  clearChanMask(chanmask);

  MSSelection mssel;
  mssel.setSpwExpr(spwstr != "" ? spwstr : "*");
  Matrix<int> chansel = mssel.getChanList(&ms, 1);
  unsigned int nranges = chansel.nrow();
  bool didSel = nranges > 0;

  if(didSel){
    MSSpWindowColumns spwCols(ms.spectralWindow());
    Vector<int> nChan0 = spwCols.numChan().getColumn();

    Vector<int> uspw(chansel.column(0));
    Vector<int> ustart(chansel.column(1));
    Vector<int> uend(chansel.column(2));
    Vector<int> ustep(chansel.column(3));

    for(unsigned int rangenum = 0; rangenum < nranges; ++rangenum){
      int spw = uspw[rangenum];

      // Initialize this spw mask, if necessary (def = masked)
      if(chanmask.count(spw) < 1)
      	chanmask[spw] = new Vector<bool>(nChan0[spw], true);

      int unchan = uend[rangenum] - ustart[rangenum] + 1;
      
      // Update the mask (false = selected)
      (*chanmask[spw])(Slice(ustart[rangenum], unchan, ustep[rangenum])) = false;
    } // rangenum
  } // non-triv spw selection
  return didSel;
}

unsigned int VisBuffGroupAcc::applyChanMask(std::map<int, Vector<bool>*>& chanmask)
{
  unsigned int naffected = 0;

  for(int i = 0; i < nBuf_p; ++i){
    int spw = VBA_p[i]->aveCalVisBuff().spectralWindow();
    if(chanmask.count(spw) > 0){
      int chan0 = VBA_p[i]->aveCalVisBuff().channel()(0);
      int nchan = VBA_p[i]->aveCalVisBuff().nChannel();
      if(sum((*(chanmask[spw]))(Slice(chan0, nchan))) > 0){
        // There are some channels to mask...
        Vector<bool> fr(VBA_p[i]->aveCalVisBuff().flagRow());
        Matrix<bool> f(VBA_p[i]->aveCalVisBuff().flag());
        Vector<bool> fc;
        Vector<bool> chm((*(chanmask[spw]))(Slice(chan0, nchan)));
        unsigned int nr = VBA_p[i]->aveCalVisBuff().nRow();

        for(unsigned int irow = 0; irow < nr; ++irow){
          if(!fr(irow)){
            fc.reference(f.column(irow));
            fc = fc || chm;
          }
        }
        ++naffected;
      }
    }
  }
  return naffected;
}

//----------------------------------------------------------------------------

void VisBuffGroupAcc::accumulate (const VisBuffer& vb)
{
  int spw = vb.spectralWindow();
  int fld = vb.fieldId();
  int ibuf = spwfldids_p(spw, fld);

  // Create the new VisBuffAccumulator, if needed
  if (ibuf<0) {
    ibuf=nBuf_p;
    ++nBuf_p;
    VBA_p.resize(nBuf_p, false, true);
    spwfldids_p(spw, fld) = ibuf;
    VBA_p[ibuf] = new VisBuffAccumulator(nAnt_p, subinterval_p, prenorm_p, fillModel_p);
    VBA_p[ibuf]->setTVIDebug(tvi_debug);
  }

  // ibuf should be non-negative now
  if(ibuf < 0)
    throw(AipsError("VisBuffGroupAcc: VisBuffAccumulator index failure."));

  // Accumulate the vb into the correct accumulator
  VBA_p[ibuf]->accumulate(vb);
}

//----------------------------------------------------------------------------

void VisBuffGroupAcc::finalizeAverage()
{
  globalTimeStamp_p=0.0;
  double globalTimeStampWt(0.0);
  double t0(-1.0);  // avoid round-off problems in time average

  for (int ibuf=0;ibuf<nBuf_p;++ibuf) {
    // tell a VBA to finalize itself
    VBA_p[ibuf]->finalizeAverage();

    // Accumulate weighted timestamps
    double& thistimewt(VBA_p[ibuf]->timeStampWt());
    if (thistimewt>0.0) {
      globalTimeStampWt+=(thistimewt);
      double& thistime(VBA_p[ibuf]->timeStamp());
      if (t0<0.0) 
	t0=thistime;
      else
	globalTimeStamp_p+=(thistimewt*(thistime-t0));
    }
  }

  // Form global timestamp
  if (globalTimeStampWt>0.0)
    globalTimeStamp_p/=globalTimeStampWt;

  // Add offset back in!
  globalTimeStamp_p+=t0;

  // NB: the per-VBA timestamp weights are approximately (exactly?)
  //  the relative weights of the _data_ going into the solution.
  //  This could be a useful log message?....

};
  
void VisBuffGroupAcc::enforceAPonData(const std::string& apmode)
{

  // Delegate to each CalVisBuffer in turn
  for (int ibuf=0;ibuf<nBuf_p;++ibuf)
    if (VBA_p[ibuf])
      this->operator()(ibuf).enforceAPonData(apmode);

}

void VisBuffGroupAcc::enforceSolveCorrWeights(const bool phandonly)
{

  // If requested set cross-hand weights to zero (if they exist):
  if(phandonly)
    for(int ibuf = 0; ibuf < nBuf_p; ++ibuf)
      if (VBA_p[ibuf]) {
	CalVisBuffer& cvb(this->operator()(ibuf));
	if (cvb.nCorr() > 2)
	  cvb.weightMat()(Slice(1, 2, 1), Slice()).set(0.0);
      }       

}

CalVisBuffer& VisBuffGroupAcc::operator()(const int& buf) 
{
  if (buf > -1 && buf < nBuf_p)
    return VBA_p[buf]->aveCalVisBuff();
  else
    throw(AipsError("VisBuffGroupAcc: operator(buf) index out-of-range."));
}

CalVisBuffer& VisBuffGroupAcc::operator()(const int& spw,const int& fld) 
{
  if (spw>-1 && fld > -1 && spwfldids_p(spw,fld) > 0)
    return this->operator()(spwfldids_p(spw,fld));
  else
    throw(AipsError("VisBuffGroupAcc: operator(spw,fld) index out-of-range."));
}

const Vector<int>& VisBuffGroupAcc::outToInRow(const int buf,
                                               const bool hurl) const
{
  if(buf > -1 && buf < nBuf_p)
    return VBA_p[buf]->outToInRow(hurl);
  else
    throw(AipsError("VisBuffGroupAcc outToInRow: buf index out of range."));
}

const Vector<int>& VisBuffGroupAcc::outToInRow(const int spw,
                                               const int fld,
                                               const bool hurl) const
{
  if(spw > -1 && fld > -1 && spwfldids_p(spw, fld) > 0)
    return outToInRow(spwfldids_p(spw, fld), hurl);
  else
    throw(AipsError(
        "VisBuffGroupAcc outToInRow: (spw, fld) index out of range."));
}

void VisBuffGroupAcc::reportData()
{
  cout << "nBuf=" << nBuf_p << endl;
  for(int ibuf = 0; ibuf < nBuf_p; ++ibuf) {
    cout << "iBuf=" << ibuf << endl;
    if (VBA_p[ibuf]) VBA_p[ibuf]->reportData();
  }

}

} //# NAMESPACE CASA - END

