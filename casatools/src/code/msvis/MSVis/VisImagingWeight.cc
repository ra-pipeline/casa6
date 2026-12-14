#include <string>
#include <memory>
//# VisImagingWeight.cc: imaging weight calculation for a give buffer
//# Copyright (C) 2009-2018
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU  General Public
//# License for more details.
//#
//# You should have received a copy of the GNU General Public License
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
//# $Id$
#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <msvis/MSVis/VisImagingWeight.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/lattices/Lattices/TempLattice.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>


using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN


  VisImagingWeight::VisImagingWeight() : wgtType_p("none"), doFilter_p(false), robust_p(0.0), rmode_p("norm"), noise_p(Quantity(0.0, "Jy")) , activeFieldIndex_p(-1){

    }

  VisImagingWeight::VisImagingWeight(const std::string& type) : doFilter_p(false),  robust_p(0.0), rmode_p("norm"), noise_p(Quantity(0.0, "Jy")) , activeFieldIndex_p(-1){
  

        wgtType_p=type;
        casacore::ToLowerCaseInPlace(wgtType_p);
        if (wgtType_p != "natural" && wgtType_p != "radial"){

            throw(AipsError("Programmer error...wrong constructor used"));
        }
  
    }


  VisImagingWeight::VisImagingWeight(ROVisibilityIterator& vi, const std::string& rmode, const Quantity& noise,
                                     const double robust, const int nx, const int ny,
                                     const Quantity& cellx, const Quantity& celly,
                                     const int uBox, const int vBox, const bool multiField) : doFilter_p(false), robust_p(robust), rmode_p(rmode), noise_p(noise), activeFieldIndex_p(-1) {

      LogIO os(LogOrigin("VisSetUtil", "VisImagingWeight()", WHERE));

      VisBufferAutoPtr vb (vi);
      wgtType_p="uniform";
      // Float uscale, vscale;
      //Int uorigin, vorigin;
      Vector<double> deltas;
      uscale_p=(nx*cellx.get("rad").getValue());
      vscale_p=(ny*celly.get("rad").getValue());
      uorigin_p=nx/2;
      vorigin_p=ny/2;
      nx_p=nx;
      ny_p=ny;
      // Simply declare a big matrix
      //Matrix<Float> gwt(nx,ny);
      gwt_p.resize(1);
      multiFieldMap_p.clear();
      vi.originChunks();
      vi.origin();
      
      // Detect usable WEIGHT_SPECTRUM
      bool doWtSp=(vb->weightSpectrum().nelements()>0);

      std::string mapid=casacore::ValueToString(vb->msId())+"_"+casacore::ValueToString(vb->fieldId());
      multiFieldMap_p.insert(std::pair<std::string, int>(mapid, 0));
      gwt_p[0].reset(new TempLattice<float>(IPosition(2, nx,ny), 0));
      gwt_p[0]->set(0.0);
      a_gwt_p.resize(nx_p, ny_p);
      a_gwt_p.set(0.0);

      int fields=0;
      for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
          for (vi.origin();vi.more();vi++) {
        
              if(vb->newFieldId()){
                  mapid=casacore::ValueToString(vb->msId())+"_"+casacore::ValueToString(vb->fieldId());
                  if(multiField){
                      if( multiFieldMap_p.find(mapid) == multiFieldMap_p.end( ) ){
                          fields+=1;
                          gwt_p.resize(fields+1);
                          gwt_p[fields].reset(new TempLattice<float>(IPosition(2, nx_p,ny_p),0));
                          gwt_p[fields]->set(0.0);
                      }
                  }

                  if( multiFieldMap_p.find(mapid) == multiFieldMap_p.end( ) )
                      multiFieldMap_p.insert(std::pair<std::string, int>(mapid, fields));
              }
          }
      }

      float u, v;
      Vector<double> sumwt(fields+1,0.0);
      f2_p.resize(fields+1);
      d2_p.resize(fields+1);
      int fid=0;
      for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
          for (vi.origin();vi.more();vi++) {
        if(vb->newFieldId()){
                  mapid=casacore::ValueToString(vb->msId())+"_"+casacore::ValueToString(vb->fieldId());

              
          if(multiField){
            if(activeFieldIndex_p >=0)
              gwt_p[activeFieldIndex_p]->put(a_gwt_p);
          }
          activeFieldIndex_p=multiFieldMap_p.find(mapid) !=multiFieldMap_p.end( ) ? multiFieldMap_p[mapid] : -1;
          if(multiField && activeFieldIndex_p >=0)
            gwt_p[activeFieldIndex_p]->get(a_gwt_p);
          
        }
            auto mapvp = multiFieldMap_p.find(mapid);
            fid= mapvp != multiFieldMap_p.end( ) ? mapvp->second : -1;
              int nRow=vb->nRow();
              int nChan=vb->nChannel();

          // Extract weights correctly (use WEIGHT_SPECTRUM, if available)
          Matrix<float> wtm;
          ////////////////
          doWtSp=(vb->weightSpectrum().nelements()>0);
          //////////////
          if (doWtSp)
        // WS available,
        unPolChanWeight(wtm,vb->weightSpectrum());               // collapse corr axis (parallel-hand average)
          else
        // WS UNavailable
        wtm.reference(vb->weight().reform(IPosition(2,1,nRow))); // use vb.weight() (corr-collapsed, w/ 1 channel)

          // Use this to mod the channel indexing below
          int nChanWt=wtm.shape()(0);

              for (int row=0; row<nRow; row++) {
                  for (int chn=0; chn<nChan; chn++) {
                      if(!vb->flag()(chn,row)) {
              float currwt=wtm(chn%nChanWt,row);  // the weight for this chan,row
                          float f=vb->frequency()(chn)/C::c;
                          u=vb->uvw()(row)(0)*f;
                          v=vb->uvw()(row)(1)*f;
                          int ucell=int(uscale_p*u+uorigin_p);
                          int vcell=int(vscale_p*v+vorigin_p);
             
                          if(((ucell-uBox)>0)&&((ucell+uBox)<nx)&&((vcell-vBox)>0)&&((vcell+vBox)<ny)) {
                              for (int iv=-vBox;iv<=vBox;iv++) {
                                  for (int iu=-uBox;iu<=uBox;iu++) {
                      a_gwt_p(ucell+iu,vcell+iv)+=currwt;
                                      sumwt[fid]+=currwt;
                                  }
                              }
                          }
                          ucell=int(-uscale_p*u+uorigin_p);
                          vcell=int(-vscale_p*v+vorigin_p);
                          if(((ucell-uBox)>0)&&((ucell+uBox)<nx)&&((vcell-vBox)>0)&&((vcell+vBox)<ny)) {
                              for (int iv=-vBox;iv<=vBox;iv++) {
                                  for (int iu=-uBox;iu<=uBox;iu++) {
                                      a_gwt_p(ucell+iu,vcell+iv)+=currwt;
                                      sumwt[fid]+=currwt;
                                  }
                              }
                          }
                      }
                  }
              }
          }
      }
      // make sure last active plane is saved
      gwt_p[activeFieldIndex_p]->put(a_gwt_p);
      // We use the approximation that all statistical weights are equal to
      // calculate the average summed weights (over visibilities, not bins!)
      // This is simply to try an ensure that the normalization of the robustness
      // parameter is similar to that of the ungridded case, but it doesn't have
      // to be exact, since any given case will require some experimentation.

      //Float f2, d2;
      for(fid=0; fid < int(gwt_p.nelements()); ++fid){
    gwt_p[fid]->get(a_gwt_p);
    activeFieldIndex_p=fid;
    if (rmode=="norm") {
              os << "Normal robustness, robust = " << robust << LogIO::POST;
              double sumlocwt = 0.;
              for(int vgrid=0;vgrid<ny;vgrid++) {
                  for(int ugrid=0;ugrid<nx;ugrid++) {
                      if(a_gwt_p(ugrid, vgrid)>0.0) sumlocwt+=square(a_gwt_p(ugrid,vgrid));
                  }
              }
              f2_p[fid]=0.0;
              if(sumlocwt !=0.0 && sumwt[fid] != 0.0)
                f2_p[fid] = square(5.0*pow(10.0,double(-robust))) / (sumlocwt / sumwt[fid]);
              d2_p[fid] = 1.0;

          }
          else if (rmode=="abs") {
              os << "Absolute robustness, robust = " << robust << ", noise = "
                      << noise.get("Jy").getValue() << "Jy" << LogIO::POST;
              f2_p[fid] = square(robust);
              d2_p[fid] = 2.0 * square(noise.get("Jy").getValue());

          }
          else {
              f2_p[fid] = 1.0;
              d2_p[fid] = 0.0;
          }
      }

  }

  VisImagingWeight::VisImagingWeight(ROVisibilityIterator& vi, Block<std::shared_ptr<TempLattice<float> > >& grids, const std::string& rmode, const Quantity& noise,
                                     const double robust, const Quantity& cellx, const Quantity& celly,
                                     const bool multiField) : doFilter_p(false), robust_p(robust), rmode_p(rmode), noise_p(noise) {

   LogIO os(LogOrigin("VisSetUtil", "VisImagingWeight()", WHERE));

      VisBufferAutoPtr vb (vi);
      wgtType_p="uniform";
      gwt_p.resize(grids.nelements(), true, false);
      for (unsigned int k =0; k < gwt_p.nelements(); ++k)
    gwt_p[k]=grids[k];
      nx_p=gwt_p[0]->shape()[0];
      ny_p=gwt_p[0]->shape()[1];
      uscale_p=(nx_p*cellx.get("rad").getValue());
      vscale_p=(ny_p*celly.get("rad").getValue());
      uorigin_p=nx_p/2;
      vorigin_p=ny_p/2;
      
      multiFieldMap_p.clear();
      int fields=0;
      std::string mapid;
      for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
    for (vi.origin();vi.more();vi++) {
      if(vb->newFieldId()){
        mapid=casacore::ValueToString(vb->msId())+"_"+casacore::ValueToString(vb->fieldId());
        if(multiField){
          if( multiFieldMap_p.find(mapid) == multiFieldMap_p.end( ) ){
        fields+=1;
                   
          }
        }
        if( multiFieldMap_p.find(mapid) == multiFieldMap_p.end( ) )
          multiFieldMap_p.insert(std::pair<std::string, int>(mapid, fields));
      }
    }
      }
      f2_p.resize(gwt_p.nelements());
      d2_p.resize(gwt_p.nelements());
      for(unsigned int fid=0; fid < gwt_p.nelements(); ++fid){
    activeFieldIndex_p=fid;
    gwt_p[fid]->get(a_gwt_p);
    if (rmode_p=="norm") {
      os << "Normal robustness, robust = " << robust_p << LogIO::POST;
      double sumlocwt = 0.;
      for(int vgrid=0;vgrid<ny_p;vgrid++) {
        for(int ugrid=0;ugrid<nx_p;ugrid++) {
          if(a_gwt_p(ugrid, vgrid)>0.0) sumlocwt+=square(a_gwt_p(ugrid,vgrid));
        }
      }
      double sumwt_fid=sum(a_gwt_p);
      f2_p[fid]=0.0;
      if(sumlocwt !=0.0 && sumwt_fid != 0)
        f2_p[fid] = square(5.0*pow(10.0,double(-robust_p))) / (sumlocwt / sumwt_fid);
      d2_p[fid] = 1.0;

    }
          else if (rmode=="abs") {
              os << "Absolute robustness, robust = " << robust_p << ", noise = "
                      << noise_p.get("Jy").getValue() << "Jy" << LogIO::POST;
              f2_p[fid] = square(robust_p);
              d2_p[fid] = 2.0 * square(noise_p.get("Jy").getValue());

          }
          else {
              f2_p[fid] = 1.0;
              d2_p[fid] = 0.0;
          }
      }
}

  VisImagingWeight::VisImagingWeight(vi::VisibilityIterator2& visIter,
                     const std::string& rmode, const Quantity& noise,
                                     const double robust, const int nx, const int ny,
                                     const Quantity& cellx, const Quantity& celly,
                                     const int uBox, const int vBox, const bool multiField) : doFilter_p(false), robust_p(robust), rmode_p(rmode), noise_p(noise), activeFieldIndex_p(-1) {

      LogIO os(LogOrigin("VisSetUtil", "VisImagingWeight()", WHERE));



      vi::VisBuffer2* vb=(visIter.getVisBuffer());
      wgtType_p="uniform";
      // Float uscale, vscale;
      //Int uorigin, vorigin;
      Vector<double> deltas;
      uscale_p=(nx*cellx.get("rad").getValue());
      vscale_p=(ny*celly.get("rad").getValue());
      uorigin_p=nx/2;
      vorigin_p=ny/2;
      nx_p=nx;
      ny_p=ny;
      // Simply declare a big matrix
      //Matrix<Float> gwt(nx,ny);
      gwt_p.resize(1);
      multiFieldMap_p.clear();
      visIter.originChunks();
      visIter.origin();
      std::string mapid=casacore::ValueToString(vb->msId())+"_"+casacore::ValueToString(vb->fieldId()[0]);

      multiFieldMap_p.insert( std::pair<std::string, int>(mapid, 0) );
      gwt_p[0].reset(new TempLattice<float>(IPosition(2,nx_p, ny_p), 0));
      gwt_p[0]->set(0.0);
      a_gwt_p.resize(nx_p, ny_p);
      a_gwt_p.set(0.0);


      // Discover if weightSpectrum non-trivially available
      bool doWtSp=visIter.weightSpectrumExists();

      int fields=0;
      for (visIter.originChunks();visIter.moreChunks();visIter.nextChunk()) {
          for (visIter.origin();visIter.more();visIter.next()) {
              if(vb->isNewFieldId()){
                  mapid=casacore::ValueToString(vb->msId())+"_"+casacore::ValueToString(vb->fieldId()[0]);
                  if(multiField){
                      if( multiFieldMap_p.find(mapid) == multiFieldMap_p.end( ) ){
                          fields+=1;
                          gwt_p.resize(fields+1);
                          gwt_p[fields].reset(new TempLattice<float>(IPosition(2,nx_p, ny_p), 0));
                          gwt_p[fields]->set(0.0);
                      }
                  }
                  if( multiFieldMap_p.find(mapid) == multiFieldMap_p.end( ) )
                      multiFieldMap_p.insert(std::pair<std::string, int>(mapid, fields));
              }
          }
      }

      float u, v;
      Vector<double> sumwt(fields+1,0.0);
      f2_p.resize(fields+1);
      d2_p.resize(fields+1);
      int fid=0;
      for (visIter.originChunks();visIter.moreChunks();visIter.nextChunk()) {
          for (visIter.origin();visIter.more();visIter.next()) {
        if(vb->isNewFieldId()){
                  mapid=casacore::ValueToString(vb->msId())+"_"+casacore::ValueToString(vb->fieldId()[0]);

          if(multiField){
            if(activeFieldIndex_p >=0)
              gwt_p[activeFieldIndex_p]->put(a_gwt_p);
          }
          activeFieldIndex_p= multiFieldMap_p.find(mapid) != multiFieldMap_p.end( ) ? multiFieldMap_p[mapid] :  -1;
          if(multiField && activeFieldIndex_p >=0)
            gwt_p[activeFieldIndex_p]->get(a_gwt_p);
        }
           
              auto mapvp = multiFieldMap_p.find(mapid);
              fid= mapvp != multiFieldMap_p.end( ) ? mapvp->second : -1;
              int nRow=vb->nRows();
              int nChan=vb->nChannels();

          // Extract weights correctly (use WEIGHT_SPECTRUM, if available)
          Matrix<float> wtm;
          Cube<float> wtc;
          if (doWtSp)
        // WS available [nCorr,nChan,nRow]
        wtc.reference(vb->weightSpectrum());
          else {
        int nCorr=vb->nCorrelations();
        // WS UNavailable weight()[nCorr,nRow] --> [nCorr,nChan,nRow]
            wtc.reference(vb->weight().reform(IPosition(3,nCorr,1,nRow)));  // unchan'd weight as single-chan
          }
          unPolChanWeight(wtm,wtc);   // Collapse on corr axis

          // Used for mod of chn index below
          int nChanWt=wtm.shape()(0);

          //Oww !!! temporary implementation of old vb.flag just to see if things work
          Matrix<bool> flag;
          cube2Matrix(vb->flagCube(), flag);
              for (int row=0; row<nRow; row++) {
                  for (int chn=0; chn<nChan; chn++) {
                      
            float currwt=wtm(chn%nChanWt,row);  // the weight for this chan,row
            
                      if(!flag(chn,row)) {
                          float f=vb->getFrequency(row, chn)/C::c;
                          u=vb->uvw()(0,row)*f;
                          v=vb->uvw()(1,row)*f;
                          int ucell=int(uscale_p*u+uorigin_p);
                          int vcell=int(vscale_p*v+vorigin_p);
                          if(((ucell-uBox)>0)&&((ucell+uBox)<nx)&&((vcell-vBox)>0)&&((vcell+vBox)<ny)) {
                              for (int iv=-vBox;iv<=vBox;iv++) {
                                  for (int iu=-uBox;iu<=uBox;iu++) {
                      a_gwt_p(ucell+iu,vcell+iv)+=currwt;
                                      sumwt[fid]+=currwt;
                                  }
                              }
                          }
                          ucell=int(-uscale_p*u+uorigin_p);
                          vcell=int(-vscale_p*v+vorigin_p);
                          if(((ucell-uBox)>0)&&((ucell+uBox)<nx)&&((vcell-vBox)>0)&&((vcell+vBox)<ny)) {
                              for (int iv=-vBox;iv<=vBox;iv++) {
                                  for (int iu=-uBox;iu<=uBox;iu++) {
                                      a_gwt_p(ucell+iu,vcell+iv)+=currwt;
                                      sumwt[fid]+=currwt;
                                  }
                              }
                          }
                      }
                  }
              }
          }
      }

      // make sure last active plane is saved
      gwt_p[activeFieldIndex_p]->put(a_gwt_p);
      // We use the approximation that all statistical weights are equal to
      // calculate the average summed weights (over visibilities, not bins!)
      // This is simply to try an ensure that the normalization of the robustness
      // parameter is similar to that of the ungridded case, but it doesn't have
      // to be exact, since any given case will require some experimentation.

      //Float f2, d2;
      for(fid=0; fid < int(gwt_p.nelements()); ++fid){
    gwt_p[fid]->get(a_gwt_p);
    activeFieldIndex_p=fid;
    if (rmode=="norm") {
              os << "Normal robustness, robust = " << robust << LogIO::POST;
              double sumlocwt = 0.;
              for(int vgrid=0;vgrid<ny;vgrid++) {
                  for(int ugrid=0;ugrid<nx;ugrid++) {
                      if(a_gwt_p(ugrid, vgrid)>0.0) sumlocwt+=square(a_gwt_p(ugrid,vgrid));
                  }
              }
              f2_p[fid]=0.0;
              if(sumlocwt != 0.0 && sumwt[fid] != 0.0)
                f2_p[fid] = square(5.0*pow(10.0,double(-robust))) / (sumlocwt / sumwt[fid]);
                
              d2_p[fid] = 1.0;

          }
          else if (rmode=="abs") {
              os << "Absolute robustness, robust = " << robust << ", noise = "
                      << noise.get("Jy").getValue() << "Jy" << LogIO::POST;
              f2_p[fid] = square(robust);
              d2_p[fid] = 2.0 * square(noise.get("Jy").getValue());

          }
          else {
              f2_p[fid] = 1.0;
              d2_p[fid] = 0.0;
          }
      }
  }


  VisImagingWeight::VisImagingWeight(ImageInterface<float>& im) :  robust_p(0.0), rmode_p(""), noise_p(Quantity(0.0, "Jy")) {

      LogIO os(LogOrigin("VisSetUtil", "VisImagingWeight()", WHERE));

      doFilter_p=false;

      wgtType_p="uniform";
      nx_p=im.shape()(0);
      ny_p=im.shape()(1);
      DirectionCoordinate dc=im.coordinates().directionCoordinate(0);
      dc.setWorldAxisUnits(Vector<std::string>(2, "rad"));
      double cellx=dc.increment()(0);
      double celly=dc.increment()(1);
      uscale_p=nx_p*cellx;
      vscale_p=ny_p*celly;
      uorigin_p=nx_p/2;
      vorigin_p=ny_p/2;
      //Now to recover from image density and other parameters
      int nplanes=1;
      if(im.shape().nelements()==5)
        nplanes=im.shape()[4];
      gwt_p.resize(nplanes, true, false);
      if(im.shape().nelements()==5){
      IPosition blc(Vector<int>(5,0));
     
      for (int fid=0;fid<nplanes;fid++)
        {
          gwt_p[fid].reset(new TempLattice<float>(IPosition(2,nx_p, ny_p), 0));
          Array<float> lala;
          blc[4]=fid;
          im.getSlice(lala, blc, IPosition(5, nx_p, ny_p,1,1,1), true);
          gwt_p[fid]->put( lala.reform(IPosition(2, nx_p, ny_p)));

        }
    }
    else{
      Array<float> lala;
      im.get(lala, true);
      gwt_p[0].reset(new TempLattice<float>(IPosition(2,nx_p, ny_p), 0));
      gwt_p[0]->put( lala.reform(IPosition(2, nx_p, ny_p)));

    }
      const TableRecord& rec=im.miscInfo();
      if(rec.isDefined("d2")){
    d2_p.resize();
    rec.get("d2", d2_p);
    f2_p.resize();
    rec.get("f2", f2_p);
    multiFieldMap_p.clear();
    int mapsize;
    rec.get("multimapsize", mapsize);
    for(int k=0; k < mapsize; ++k){
      std::string key;
      int val;
      rec.get("key"+std::string(casacore::ValueToString(k)), key);
      rec.get("val"+std::string(casacore::ValueToString(k)), val);
      multiFieldMap_p.insert(std::pair<std::string, int>(key, val));
    }
    

      }
      activeFieldIndex_p=0;
      gwt_p[0]->get(a_gwt_p);
      if(rec.isDefined("dofilter")){
        rec.get("dofilter", doFilter_p);
        rec.get("rbmaj", rbmaj_p);
        rec.get("rbmin", rbmin_p);
        rec.get("cospa", cospa_p);
        rec.get("sinpa", sinpa_p);
      }

      
  }

  
  VisImagingWeight::~VisImagingWeight(){
    /*for (uInt fid=0; fid < gwt_p.nelements(); ++fid){
          gwt_p[fid].resize();
      }*/
    
  }

    Vector<int> VisImagingWeight::shapeOfdensityGrid(){
      Vector<int> retval(3, 0);
      retval(2)=gwt_p.nelements();
      if(retval(2) > 0){
    retval[0]=gwt_p[0]->shape()(0);
    retval[1]=gwt_p[0]->shape()(1);

      }
      
      return retval;
    }
    void VisImagingWeight::toImageInterface(casacore::ImageInterface<float>& im){

      if( wgtType_p != "uniform")
    throw(AipsError("cannot save weight density for non-Briggs' weighting schemes"));
      
      IPosition where=    IPosition(im.shape().nelements(),0);
      int lastAx=where.nelements()-1;
      for (unsigned int fid=0;fid<gwt_p.nelements(); ++fid){
    activeFieldIndex_p=fid;
    gwt_p[fid]->get(a_gwt_p);
    where[lastAx]=fid;
    im.putSlice(a_gwt_p, where);

      }
      Record rec(im.miscInfo());
      rec.define("d2", d2_p);
      rec.define("f2", f2_p);
      rec.define("numfield", int(multiFieldMap_p.size()));
      unsigned int keycount=0;
      for (auto iter = multiFieldMap_p.begin( ); iter != multiFieldMap_p.end( ); ++iter, ++keycount){
    rec.define("key"+std::string(casacore::ValueToString(keycount)), iter->first);
    rec.define("val"+std::string(casacore::ValueToString(keycount)), iter->second);
      }
      rec.define("multimapsize",keycount);
      if(doFilter_p){
        rec.define("dofilter", doFilter_p);
        rec.define("rbmaj", rbmaj_p);
        rec.define("rbmin", rbmin_p);
        rec.define("cospa", cospa_p);
        rec.define("sinpa", sinpa_p);
      }

      
      im.setMiscInfo(rec);

    }
  void VisImagingWeight::setFilter(const std::string& type, const Quantity& bmaj,
                   const Quantity& bmin, const Quantity& bpa)
  {

     LogIO os(LogOrigin("VisImagingWeight", "setFilter()", WHERE));

     // Steps : (1) Convert the uvtaper information into "sigma" for the uv-domain Gaussian.
     //             (2) Rotate u,v per cell in the weightdensity grid onto an axis where the position angle is zero.  The u,v becomes ru,rv.          
     //             (3) Evaluate the Gaussian as e^{-1/2 (ru^2/sigma_{maj}^2 + rv^2/sigma_{min}^2)} where sigma is separate for the maj and min axes.  
     //             (4) Multiply the weightdensity grid (each cell) with the evaluated Gaussian above.

     // There are two ways this input may be supplied : In the image domain or the UV domain.
     // For both options, the code below calculates xx = 1 / ( 2 sigma_{maj}^2) and yy = 1 / (2 sigma_{min}^2)  for the major and minor axes. 
     // The Gaussian is then evaluated as exp( - xx * ru^2  - yy * rv^2 ) in the ::filter() method. In this code, xx is called rbmaj_p and rbmin_p. 

    if (type=="gaussian") {

      // uvtaper input is supplied in the uv domain as the HWHM of a Gaussian. This is a 'uvdistance' or 'baseline length' interpretation
      // The FWHM_uv (in wavelengths) = beam_lambda * 2  to take it from HWHM to FWHM.
      // sigma_uv = FWHM_uv / (2 sqrt(2 log2))
      // xx = 1 / ( 2 sigma_uv^2) = (log2) / (beam_lambda)^2

        bool lambdafilt=false;
      
        if( casacore::StringContains(bmaj.getUnit(), "lambda"))
            lambdafilt=true;
        if(lambdafilt){
            os << "Filtering for Gaussian of shape from read: "
            << bmaj.get("klambda").getValue() << " by "
            << bmin.get("klambda").getValue() << " (klambda) at p.a. "
            << bpa.get("deg").getValue() << " (degrees)" << LogIO::POST;
      
            rbmaj_p=log(2.0)/square(bmaj.get("lambda").getValue());
            rbmin_p=log(2.0)/square(bmin.get("lambda").getValue());

      }
      else{

	// uvtaper input is supplied in the image domain, as the FWHM of a Gaussian. This is an 'convolving' angular resolution interpretation
	// This FWHM_lm (in radians) must be converted to a "Sigma" of the Gaussian, and then taken to the UV-domain. 
        // FWHM_lm = beam_radians
	// sigma_lm = FWHM_lm / (2 sqrt(2 log2))
	// sigma_uv = 1 / ( 2 pi sigma_lm )
	// xx = 1 / ( 2 sigma_uv^2) = ( (pi^2)/(4 log2) ) * (beam_radians)^2
	
            os << "Filtering for Gaussian of shape: "
            << bmaj.get("arcsec").getValue() << " by "
            << bmin.get("arcsec").getValue() << " (arcsec) at p.a. "
            << bpa.get("deg").getValue() << " (degrees)" << LogIO::POST;
    
            // Convert to values that we can use
            double fact = M_PI*M_PI/(4.0*log(2.0));
            rbmaj_p = fact*square(bmaj.get("rad").getValue());
            rbmin_p = fact*square(bmin.get("rad").getValue());
          }

       double rbpa  = MVAngle(bpa).get("rad").getValue();
       cospa_p = sin(rbpa);
       sinpa_p = cos(rbpa);

       os << "Filtering for Gaussian of shape after convention: maj"
          << rbmaj_p << " min "
          << rbmin_p<<  " pa "
          << rbpa << " " << LogIO::POST;
       
       doFilter_p=true;
    }
    else {
      os << "Unknown filtering " << type << LogIO::EXCEPTION;
    }

  }


  bool VisImagingWeight::doFilter() const{

    return doFilter_p;
  }


  void VisImagingWeight::filter(Matrix<float>& imWeight, const Matrix<bool>& flag,
                const Matrix<double>& uvw,
                const Vector<double>& frequency, const Matrix<float>& weight) const{

    // Expecting weight[nchan,nrow], where nchan=1 or nChan (data)
    // If nchan=1 (i.e., WEIGHT_SPECTRUM unavailable), then the
    //  following will be handle the channel degeneracy correctly, using %.


    int nRow=imWeight.shape()(1);
    int nChan=imWeight.shape()(0);
    int nChanWt=weight.shape()(0);
    for (int row=0; row<nRow; row++) {
      for (int chn=0; chn<nChan; chn++) {
    double invLambdaC=frequency(chn)/C::c;
    double u = uvw(0,row);
    double v = uvw(1,row);
    if(!flag(chn,row) && (weight(chn%nChanWt,row)>0.0) ) {
      // Rotate the u,v values of each cell, so that 'ru' and 'rv' are aligned with the Major and Minor axie of the uvtaper Gaussian. 
      // If the uvtaper Gaussian has positionangle=0, then ru=u, rv=v.
      // If the uvtaper Gaussian has positionangle=90, then ru=v,  rv= -u 
      double ru = invLambdaC*(  cospa_p * u + sinpa_p * v);
      double rv = invLambdaC*(- sinpa_p * u + cospa_p * v);
      double filter = exp(-rbmaj_p*square(ru) - rbmin_p*square(rv));
      imWeight(chn,row)*=filter;
    }
    else {
      imWeight(chn,row)=0.0;
    }
      }
    }


  }


    void VisImagingWeight::weightUniform(Matrix<float>& imWeight, const Matrix<bool>& flag, const Matrix<double>& uvw,
                                         const Vector<double>& frequency,
                                         const Matrix<float>& weight, const int msId, const int fieldId) const{


      //cout << " WEIG " << nx_p << "  " << ny_p << "   " << gwt_p[0].shape() << endl;
      //cout << "f2 " << f2_p[0] << " d2 " << d2_p[0] << " uscale " << uscale_p << " vscal " << vscale_p << " origs " << uorigin_p << "  " << vorigin_p << endl;
      std::string mapid=casacore::ValueToString(msId)+"_"+casacore::ValueToString(fieldId);
      //cout << "min max gwt " << min(gwt_p[0]) << "    " << max(gwt_p[0]) << " mapid " << mapid <<endl;

      if( multiFieldMap_p.find(mapid) == multiFieldMap_p.end( ) )
    throw(AipsError("Imaging weight calculation is requested for a data that was not selected"));
      
      auto mapvp = multiFieldMap_p.find(mapid);
      int fid = mapvp != multiFieldMap_p.end( ) ? mapvp->second : -1;
      //Int ndrop=0;
      if(activeFieldIndex_p != fid){
    a_gwt_p=gwt_p[fid]->get();
    activeFieldIndex_p=fid;
      }
      double sumwt=0.0;
      int nRow=imWeight.shape()(1);
      int nChannel=imWeight.shape()(0);
      int nChanWt=weight.shape()(0);
      float u, v;
      for (int row=0; row<nRow; row++) {
    for (int chn=0; chn<nChannel; chn++) {
      if (!flag(chn,row)) {
        float f=frequency(chn)/C::c;
        u=uvw(0, row)*f;
        v=uvw(1, row)*f;
        int ucell=int(uscale_p*u+uorigin_p);
        int vcell=int(vscale_p*v+vorigin_p);
        imWeight(chn,row)=weight(chn%nChanWt,row);
        if((ucell>0)&&(ucell<nx_p)&&(vcell>0)&&(vcell<ny_p) &&a_gwt_p(ucell,vcell)>0.0) {
        imWeight(chn,row)/=a_gwt_p(ucell,vcell)*f2_p[fid]+d2_p[fid];
        sumwt+=imWeight(chn,row);
          
        }
        else {
          imWeight(chn,row)=0.0;
          //ndrop++;
        }
      }
      else{
        imWeight(chn,row)=0.0;
      }
    }
      }
      
    }

  /*  unused version?
void VisImagingWeight::weightNatural(Matrix<Float>& imagingWeight, const Matrix<Bool>& flag,
                                         const Matrix<Float>& weight) const{

      

        Int nRow=imagingWeight.shape()(1);
        Vector<Float> wgtRow(nRow);
    
        for (Int row=0; row<nRow; row++) {
      wgtRow(row)=max(weight.column(row));
        }
    weightNatural(imagingWeight, flag, wgtRow);

    }
  */
    void VisImagingWeight::weightNatural(Matrix<float>& imagingWeight, const Matrix<bool>& flag,
                                         const Matrix<float>& weight) const{

        double sumwt=0.0;
    //cerr << "shape of weight " << weight.shape() << " max " << max (weight.column(0) ) << " max " << min(weight.column(0)) << " " << weight.column(0).shape() << endl;
        int nRow=imagingWeight.shape()(1);
        int nChan=imagingWeight.shape()(0);
        int nChanWt=weight.shape()(0);
        for (int row=0; row<nRow; row++) {
            for (int chn=0; chn<nChan; chn++) {
                if( !flag(chn,row) ) {
             imagingWeight(chn,row)=weight(chn%nChanWt,row);
                    sumwt+=imagingWeight(chn,row);
                }
                else {
                    imagingWeight(chn,row)=0.0;
                }
            }
        }


    }


    void VisImagingWeight::weightRadial(Matrix<float>& imagingWeight,
                                        const Matrix<bool>& flag,
                                        const Matrix<double>& uvw,
                                        const Vector<double>& frequency,
                                        const Matrix<float>& weight) const{

        double sumwt=0.0;
        int nRow=imagingWeight.shape()(1);
        int nChan=imagingWeight.shape()(0);
    int nChanWt=weight.shape()(0);

        for (int row=0; row<nRow; row++) {
            for (int chn=0; chn< nChan; chn++) {
                float f=frequency(chn)/C::c;
                if( !flag(chn,row) ) {
                    imagingWeight(chn,row)=
              f*sqrt(square(uvw(0, row))+square(uvw(1, row)))
                    *weight(chn%nChanWt,row);
                    sumwt+=imagingWeight(chn,row);
                }
                else {
                    imagingWeight(chn,row)=0.0;
                }
            }
        }


    }

    VisImagingWeight& VisImagingWeight::operator=(const VisImagingWeight& other){
        if(this != &other){
      //            gwt_p=other.gwt_p;

        gwt_p.resize(other.gwt_p.nelements(), true, false);
        for (unsigned int k=0; k < gwt_p.nelements(); ++k){
          //gwt_p[k].resize();
          gwt_p[k]=other.gwt_p[k];
        }


            wgtType_p=other.wgtType_p;
            uscale_p=other.uscale_p;
            vscale_p=other.vscale_p;
        f2_p.resize();
        d2_p.resize();
            f2_p=other.f2_p;
            d2_p=other.d2_p;
            uorigin_p=other.uorigin_p;
            vorigin_p=other.vorigin_p;
            nx_p=other.nx_p;
            ny_p=other.ny_p;
        doFilter_p=other.doFilter_p;
        cospa_p=other.cospa_p;
        sinpa_p=other.sinpa_p;
        rbmaj_p=other.rbmaj_p;
        rbmin_p=other.rbmin_p;
        robust_p=other.robust_p;
        rmode_p=other.rmode_p;
        multiFieldMap_p=other.multiFieldMap_p;
        }
        return *this;
    }

    std::string VisImagingWeight::getType() const{

        return wgtType_p;

    }
  bool VisImagingWeight::getWeightDensity (Block<Matrix<float> >& density){
    if(wgtType_p != "uniform"){
      density.resize(0, true, false);
      return false;
    }
    density.resize(gwt_p.nelements(), true, false);
    for (unsigned int k=0; k < gwt_p.nelements(); ++k){
      density[k].resize(gwt_p[k]->shape());
      density[k]=gwt_p[k]->get();
    }
    return true;
  }
  void VisImagingWeight::setWeightDensity(const Block<Matrix<float> >& density){
    if(wgtType_p=="uniform"){
      gwt_p.resize(density.nelements(), true, false);
      for (unsigned int k=0; k < gwt_p.nelements(); ++k){
    //gwt_p[k].resize();
    gwt_p[k].reset(new TempLattice<float>(IPosition(2, density[k].shape()[0],  density[k].shape()[1]),0));
    gwt_p[k]->put(density[k]);
      }
      //break any old reference
      f2_p.resize();
      d2_p.resize();
      f2_p.resize(gwt_p.nelements());
      d2_p.resize(gwt_p.nelements());
      f2_p.set(1.0);
      d2_p.set(0.0);
       //Float f2, d2;
      for(unsigned int fid=0; fid < gwt_p.nelements(); ++fid){
    activeFieldIndex_p=fid;
    a_gwt_p=gwt_p[fid]->get();
    if (rmode_p=="norm") {
      double sumlocwt = 0.;
      for(int vgrid=0;vgrid<a_gwt_p.shape()(1);vgrid++) {
          for(int ugrid=0;ugrid<a_gwt_p.shape()(0);ugrid++) {
        if(a_gwt_p(ugrid, vgrid)>0.0) sumlocwt+=square(a_gwt_p(ugrid,vgrid));
          }
      }
      double sumwt_fid=sum(a_gwt_p);
      f2_p[fid]=0.0;
      if(sumlocwt != 0.0 && sumwt_fid != 0.0)
        f2_p[fid] = square(5.0*pow(10.0,double(-robust_p))) / (sumlocwt / sumwt_fid);
      d2_p[fid] = 1.0;
    }
    else if (rmode_p=="abs") {
      f2_p[fid] = square(robust_p);
      d2_p[fid] = 2.0 * square(noise_p.get("Jy").getValue());
      
    }
    else {
      f2_p[fid] = 1.0;
      d2_p[fid] = 0.0;
    }
      }
      
    }
    
    
  }
  void VisImagingWeight::cube2Matrix(const Cube<bool>& fcube, Matrix<bool>& fMat)
  {
      fMat.resize(fcube.shape()[1], fcube.shape()[2]);
      bool deleteIt1;
      bool deleteIt2;
      const bool * pcube = fcube.getStorage (deleteIt1);
      bool * pflags = fMat.getStorage (deleteIt2);
      for (unsigned int row = 0; row < fcube.shape()[2]; row++) {
          for (int chn = 0; chn < fcube.shape()[1]; chn++) {
              *pflags = *pcube++;
              for (int pol = 1; pol < fcube.shape()[0]; pol++, pcube++) {
                  *pflags = *pcube ? *pcube : *pflags;
              }
              pflags++;
          }
      }
      fcube.freeStorage (pcube, deleteIt1);
      fMat.putStorage (pflags, deleteIt2);
  }


  void VisImagingWeight::unPolChanWeight(Matrix<float>& chanRowWt, const Cube<float>& corrChanRowWt)  {

    //cout << "VIW::uPCW" << endl;

    IPosition sh3=corrChanRowWt.shape();
    IPosition sh2=sh3.getLast(2);
    //cerr  << "sh3" <<  sh3 << " sh2 " << sh2 << endl;
    chanRowWt.resize(sh2);
    //cout << "assign..." << endl;
    chanRowWt=corrChanRowWt(Slice(0,1,1),Slice(),Slice()).reform(sh2);
    const int& nPol=sh3[0];
    if (nPol>1) {
      chanRowWt += corrChanRowWt(Slice(nPol-1,1,1),Slice(),Slice()).reform(sh2);
      chanRowWt /= 2.0f;
    }

    //    cout << "VIW::uPCW" << endl;

  }


}//# NAMESPACE CASA - END


