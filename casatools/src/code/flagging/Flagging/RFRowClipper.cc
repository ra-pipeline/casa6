//# RFRowClipper.cc: this defines RFRowClipper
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
#include <string>
#include <flagging/Flagging/Flagger.h>
#include <flagging/Flagging/RFFlagCube.h>
#include <flagging/Flagging/RFChunkStats.h>
#include <flagging/Flagging/RFRowClipper.h>
#include <casacore/casa/Arrays/LogiVector.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/MaskArrMath.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/scimath/Mathematics/MedianSlider.h>
    
using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

RFRowClipper::RFRowClipper( RFChunkStats &ch,RFFlagCube &fl,float clip,unsigned int hw,unsigned int maxp ) :
  chunk(ch),flag(fl),clip_level(clip),halfwin(hw),maxpass(maxp),
  os(fl.logSink())
{}
    
void RFRowClipper::init( unsigned int ni,unsigned int nt ) 
{
  sig = Matrix<float>(ntime=nt,nifr=ni,-1);
  sig0 = Matrix<float>(nt,ni,-1);
  sigupdated = Vector<bool>(ni,false);
}
        
void RFRowClipper::cleanup ()
{
  sig.resize();
  sig0.resize();
  sigupdated.resize();
}

void RFRowClipper::reset ()
{
  sigupdated = false;
}

float RFRowClipper::updateSigma (unsigned int &ifrmax,unsigned int &itmax,bool flag_rows, bool clear_flags )
{
  Vector<float> medsigma(ntime);
  Vector<float> diffsigma(ntime);
  Vector<float> diffs(ntime);
  
  float dmax=0;
  ifrmax=itmax=0;
  RFlagWord fm = flag.flagMask()|flag.fullCorrMask();

  for( unsigned int ifr=0; ifr<nifr; ifr++ ) 
  {
    if( sigupdated(ifr) )
    {
      bool fl;
      float d;
      Vector<float> sigma( sig.column(ifr) );
      bool recalc=true;
      for( unsigned int ipass=0; ipass<maxpass && recalc; ipass++ ) // loop while some rows are being flagged
      {
        unsigned int idiff=0;
        recalc=false;
        // Precompute mask of valid sigmas: existing and not flagged
        LogicalVector valid(ntime,true);
        for( unsigned int i=0; i<ntime; i++ )
          if( sigma(i)<=0 || flag.getRowFlag(ifr,i)&fm )
            valid(i) = false;
        
        // If we have a valid half-window specified, then compute diff WRT
        // to a sliding median. 
        if( halfwin>0 )
        {
          MedianSlider msl(halfwin);
          for( unsigned int it = 0; it<ntime; it++ ) 
          {
            msl.add( sigma(it), !valid(it) ); 
            if( it>=halfwin )
            {
              medsigma(it-halfwin) = msl.median();
              diffsigma(it-halfwin) = d = abs( msl.diff(fl) );
              if( !fl )
                diffs(idiff++) = d;
            }
          }
          for( unsigned int it=ntime-halfwin; it<ntime; it++ )
          {
            msl.next(); 
            medsigma(it) = msl.median();
            diffsigma(it) = d = abs(msl.diff(fl));
            if( !fl )
              diffs(idiff++) = d;
          }
        }
        else // No half-window, compute diff WRT global median
        {
          Vector<float> s;
          s = sigma(valid);
          float med = median(s);
          medsigma.set(med);
          diffsigma = abs( sigma - med );
          diffs.resize();
          diffs = diffsigma(valid);
          idiff = diffs.nelements();
        }
        if( !idiff ) // no data? go on
          continue;
  // compute threshold, using median of the good datums
        float meddiff = idiff ? median( diffs( Slice(0,idiff) ) ) : 0;
        float thr = clip_level*meddiff;
        unsigned int nbad=0;
        LogicalVector goodsigma( diffsigma<thr );
        for( unsigned int it=0; it<ntime; it++ )
        {
          float s=sigma(it);
          if( s>0 )
          {
            // for good rows (or when not using row flagging at all)
            // update stats and clear flags, if needed
            if( !flag_rows || goodsigma(it) ) 
            {
              bool res = false;
              if( flag_rows && clear_flags ) // clear row flag
              {
                recalc |= ( res = flag.clearRowFlag(ifr,it) );
                for( unsigned int ich=0; ich<chunk.num(CHAN); ich++ )
                        flag.clearFlag(ich,ifr);
              }
              float s0 = sig0(it,ifr),
                    m = max(s,s0),
                    d= m!=0 ? abs(s-s0)/m : 0;
              if( d>dmax )  // compute new max difference in sigma
              {
                dmax=d;
                ifrmax=ifr; itmax=it;
              }
            }
            else   // set flags on apparently bad rows
            {
              bool res = flag.setRowFlag(ifr,it);
              recalc |= res;
              for( unsigned int ich=0; ich<chunk.num(CHAN); ich++ )
                        flag.setFlag(ich,ifr);
              nbad++;
            }
          }
          else // ignore rows that are apriori bad/nonexistent
          {
          }
        }
        std::string ifrid( chunk.ifrString(ifr) );
//        dprintf(os,"IFR %d (%s): %d rows flagged, recalc=%d\n",ifr,ifrid.chars(),nbad,(Int)recalc);
      } // endwhile(recalc)
    } // endif( sigupated(ifr) )
  } // endfor( ifr )

  sig0 = sig;
      
//  dprintf(os,"Max diff (%f) at ifr %d (%s), it %d: new sigma is %f\n",
//      dmax,ifrmax,chunk.ifrString(ifrmax).chars(),itmax,sig0(itmax,ifrmax));

  return dmax;
}

} //# NAMESPACE CASA - END

