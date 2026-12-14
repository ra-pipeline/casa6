//# SimpleComponentFTMachine.cc: Implementation of SimpleComponentFTMachine class
//# Copyright (C) 1997,1998,1999,2000,2001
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
#include <synthesis/TransformMachines2/SimpleComponentFTMachine.h>
#include <casacore/scimath/Mathematics/RigidVector.h>
#include <components/ComponentModels/ComponentShape.h>
#include <components/ComponentModels/ComponentList.h>
#include <components/ComponentModels/ComponentType.h>
#include <components/ComponentModels/Flux.h>
#include <components/ComponentModels/SkyComponent.h>
#include <components/ComponentModels/SpectralModel.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/ms/MeasurementSets/MSIter.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/measures/Measures/UVWMachine.h>
#ifdef _OPENMP
#include <omp.h>
#endif


using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

namespace refim { // namespace for refactor
using namespace casacore;
using namespace casa;
using namespace casacore;
using namespace casa::refim;
using namespace casacore;
using namespace casa::vi;

void SimpleComponentFTMachine::get(VisBuffer2& vb, SkyComponent& component,
				   int row)
{
  // If row is -1 then we pass through all rows
  unsigned int startRow, endRow;
  if (row < 0) {
    startRow = 0;
    endRow = vb.nRows() - 1;
  } else {
    startRow = endRow = row;
  }
  const unsigned int nRow = endRow - startRow + 1;
   
  component.flux().convertUnit(Unit("Jy"));
   // Rotate the uvw
  Matrix<double> uvw(3, nRow);
  Vector<double> dphase(nRow);
  {
    //const Vector<RigidVector<Double,3> >& uvwBuff = vb.uvw();
    for (unsigned int i = startRow, n = 0; i <= endRow; i++, n++) {
      //const RigidVector<Double,3>& uvwValue = uvwBuff(i);
      //NEGATING THE UV to be consitent with the GridFT::get
      for (int idim = 0; idim < 2; idim++) {
    	  uvw(idim, n) = -vb.uvw()(idim, n);
      }
      uvw(2, n) = vb.uvw()(2,n);
    }
    rotateUVW(uvw, dphase, vb, component.shape().refDirection());
    dphase *= -(2.0*M_PI);
  }
  unsigned int npol=vb.nCorrelations();
  unsigned int nChan=vb.nChannels();
  Cube<Complex> modelData;
  modelData.reference(vb.visCubeModel());
  Vector<Complex> visibility(4);
  //UNUSED: Double phase;
  //UNUSED: Double phaseMult;
  Vector<double> frequency = vb.getFrequencies(0);
  Vector<double> invLambda = frequency/C::c;
   
  // Find the offsets in polarization. 
  Vector<int> corrType(vb.getCorrelationTypesSelected().nelements());
  convertArray(corrType, vb.getCorrelationTypesSelected());
  {
    int startPol = corrType(0);
    if((startPol > 4) && (startPol < 9)) {
      component.flux().convertPol(ComponentType::CIRCULAR);
      corrType -= 5;
    }
    else if((startPol > 8) && (startPol < 13)) {
      component.flux().convertPol(ComponentType::LINEAR);
      corrType -= 9;
    }
    else {
      component.flux().convertPol(ComponentType::STOKES);
      corrType -= startPol;
    }
  }


  unsigned int npart=1;
#ifdef _OPENMP
  npart= numthreads_p <0 ? omp_get_max_threads() : min(numthreads_p, omp_get_max_threads());
#endif
  if((nRow/npart)==0) npart=1;
  Block<Cube<DComplex> > dVisp(npart);
  Vector<unsigned int> nRowp(npart);
  Block<Matrix<double> > uvwp(npart);
  Block<SkyComponent> compp(npart);
  Block<int> startrow(npart);
  startrow[0]=0;

  nRowp.set(nRow/npart);
  nRowp(npart-1) += nRow%npart;
  int sumrow=0;
  Record lala;
  std::string err;
  component.toRecord(err, lala);
  for (unsigned int k=0; k < npart; ++k){
    dVisp[k].resize(4, nChan, nRowp(k));
    uvwp[k].resize(3, nRowp(k));
    uvwp[k]=uvw(IPosition(2,0, sumrow  ), IPosition(2, 2, sumrow+nRowp(k)-1));
    compp[k].fromRecord(err, lala);
    sumrow+=nRowp(k);
    startrow[k]=0;
    for (unsigned int j=0; j < k; ++j) startrow[k]+=nRowp(j);
  }

  
//#pragma omp parallel default(none)  firstprivate(npart) shared(frequency,dVisp, uvwp, compp) num_threads(npart)
#pragma omp parallel firstprivate(npart) shared(dVisp, uvwp, compp) num_threads(npart)
{

#pragma omp for
  for (int k=0; k < int(npart); ++k){
    //Cube<DComplex> dVis(4, nChan, nRow);
    compp[k].visibility(dVisp[k], uvwp[k], frequency);
  }

}
  
  // Loop over all rows
  sumrow=0;
  
  bool isCopy;  
  Complex *modData=modelData.getStorage(isCopy);
 
#pragma omp parallel default(none)  firstprivate(npart, npol, nChan, modData, corrType, nRowp, dphase, invLambda) shared(startrow,  dVisp) num_threads(npart)
  {
#pragma omp for
    for (int k = 0; k < int(npart); ++k) {
    

    
      applyPhasor(k, startrow, nRowp, dphase, invLambda, npol, nChan, corrType, dVisp[k], modData);

    }
    
  }
  
  modelData.putStorage(modData, isCopy);
  
}

void SimpleComponentFTMachine::applyPhasor(int part, const Block<int>& startrow, const Vector<unsigned int>& nRowp,  const Vector<double>& dphase, const Vector<double>& invLambda, const int npol, const int nchan, const Vector<int>& corrType, const Cube<DComplex>& dVis, Complex*& modData){

  int r;
  int rowoff;
  double phaseMult;
  double phase;
  for (unsigned int j=0; j< nRowp[part]; ++j){  
    r=startrow[part]+j;
    rowoff=r*nchan*npol; 
    phaseMult = dphase(r);
    for (int chn = 0; chn < nchan; chn++) {
      phase = phaseMult * invLambda(chn);
      Complex phasor(cos(phase), sin(phase));
      for (int pol=0; pol < npol; pol++) {
	const DComplex& val = dVis(corrType(pol), chn, j);
	modData[rowoff+chn*npol+pol] = Complex(val.real(), val.imag()) * conj(phasor);
      }
    }
  }



}


void SimpleComponentFTMachine::get(VisBuffer2& vb, const ComponentList& compList,
				   int row)
{
  // If row is -1 then we pass through all rows
  unsigned int startRow, endRow;
  if (row < 0) {
    startRow = 0;
    endRow = vb.nRows() - 1;
  } else {
    startRow = endRow = row;
  }
  const unsigned int nRow = endRow - startRow + 1;
   
   // Rotate the uvw
  Matrix<double> uvw0(3, nRow);
  Matrix<double> uvw(3, nRow); 
  Vector<double> dphase(nRow);

  //const Vector<RigidVector<Double,3> >& uvwBuff = vb.uvw();
  for (unsigned int i = startRow, n = 0; i <= endRow; i++, n++) {
    //const RigidVector<Double,3>& uvwValue = uvwBuff(i);
    //NEGATING the UV to be consitent with GridFT::get
    for (int idim = 0; idim < 2; idim++) {
      uvw(idim, n) = -vb.uvw()(idim,n);
    }
    uvw(2, n) = vb.uvw()(2,n);
  }
  uvw0=uvw.copy();
  
  unsigned int ncomponents=compList.nelements();
  unsigned int npol=vb.nCorrelations();
  unsigned int nChan=vb.nChannels();
  Cube<Complex> modelData;
  modelData.reference(vb.visCubeModel());
  modelData=0.0;

  Vector<Complex> visibility(4);
  //UNUSED: Double phase;
  //UNUSED: Double phaseMult;
  Vector<double> frequency;
  frequency= vb.getFrequencies(0);
  Vector<double> invLambda = frequency/C::c;
  // Find the offsets in polarization. 
  Vector<int> corrTypeL(vb.getCorrelationTypesSelected().nelements());
  convertArray(corrTypeL, vb.getCorrelationTypesSelected());
  Vector<int> corrTypeC = corrTypeL.copy();
  Vector<int> corrType = corrTypeL.copy();
  corrTypeL -= 9;
  corrTypeC -= 5;
  Cube<DComplex> dVis(4, nChan, nRow);
  ComponentType::Polarisation poltype=ComponentType::CIRCULAR;
  if(anyGT(int(Stokes::RR), corrType)){
    poltype=ComponentType::STOKES;
    corrType = corrType-1;
  }
  else if(vb.polarizationFrame()==MSIter::Linear) {
    poltype=ComponentType::LINEAR;
    corrType = corrTypeL;
    } else {
    poltype=ComponentType::CIRCULAR;
    corrType = corrTypeC;
  }

 unsigned int npart=1;
#ifdef _OPENMP
 npart= numthreads_p <0 ? omp_get_max_threads() : min(numthreads_p, omp_get_max_threads());
#endif



  if((nRow/npart)==0) npart=1;
  Block<Cube<DComplex> > dVisp(npart);
  Vector<unsigned int> nRowp(npart);
  Block<Matrix<double> > uvwp(npart);
  Block<ComponentList> compp(npart);
  Block<MeasFrame> mFramep(npart);
  Block<MDirection> mDir(npart);
  Block<unsigned int> startrow(npart);

  nRowp.set(nRow/npart);
  nRowp(npart-1) += nRow%npart;

  
  Block<Vector<double> > dphasecomp(ncomponents);
  Block<Matrix<double> > uvwcomp(ncomponents);
  Block<Block<Vector<double> > > dphasecomps(npart);
  Block<Block<Matrix<double> > > uvwcomps(npart);
  for (unsigned int jj=0; jj < npart; ++jj){
    dphasecomps[jj].resize(ncomponents);
    uvwcomps[jj].resize(ncomponents);
  }
  ///Have to do this in one thread as MeasFrame and thus uvwmachine is not thread safe
  for (unsigned int k=0; k < ncomponents; ++k){
    uvwcomp[k]=uvw;
    dphasecomp[k].resize(nRow);
    rotateUVW(uvwcomp[k], dphasecomp[k],  vb, compList.component(k).shape().refDirection());
    dphasecomp[k] *= -(2.0*M_PI);
    int sumrow=0;
    for (unsigned int jj=0; jj < npart; ++jj){
      dphasecomps[jj][k]=dphasecomp[k](IPosition(1,sumrow), IPosition(1, sumrow+nRowp(jj)-1));
      uvwcomps[jj][k]=uvwcomp[k](IPosition(2,0, sumrow  ), IPosition(2, 2, sumrow+nRowp(jj)-1));
      sumrow+=nRowp(jj);
    }
   
  }



  //UNUSED: Int sumrow=0;
  Record lala;
  std::string err;
  compList.toRecord(err, lala);
  for (unsigned int k=0; k < npart; ++k){
    compp[k].fromRecord(err, lala);
    startrow[k]=0;
    for (unsigned int j=0; j < k; ++j) startrow[k]+=nRowp(j);
  }
  bool isCopy;
  Complex *modData=modelData.getStorage(isCopy);
  MDirection dataMDir=vb.phaseCenter();

#pragma omp parallel default(none)  firstprivate(npart, npol, nChan, modData, corrType, nRowp,  invLambda, frequency, poltype) shared(startrow, compp, uvwcomps, dphasecomps) num_threads(npart)
  {
#pragma omp for

    for (int k=0; k < int(npart); ++k){

    predictVis(modData, invLambda, frequency, compp[k],  poltype, corrType, 
	       startrow[k], nRowp[k], nChan, npol, uvwcomps[k], dphasecomps[k]);

  }

  
  }
  modelData.putStorage(modData, isCopy);
 
}


  void SimpleComponentFTMachine::predictVis(Complex*& modData, const Vector<double>& invLambda, 
					    const Vector<double>& frequency, const ComponentList& compList,   
					    ComponentType::Polarisation poltype, const Vector<int>& corrType, 
					    const unsigned int startrow, const unsigned int nrows, const unsigned int nchan, const unsigned int npol, const Block<Matrix<double> > & uvwcomp, const Block<Vector<double> > & dphasecomp){
    Cube<DComplex> dVis(4, nchan, nrows);
    unsigned int ncomponents=compList.nelements();
    Vector<double> dphase(nrows);
    
    for (unsigned int icomp=0;icomp<ncomponents; ++icomp) {
      SkyComponent component=compList.component(icomp);
      component.flux().convertUnit(Unit("Jy"));
      component.flux().convertPol(poltype);
      MDirection compdir=component.shape().refDirection();
      Vector<double> thisRow(3);
      thisRow=0.0;
      //UNUSED: uInt i;
      Matrix<double> uvw;
      uvw=uvwcomp[icomp];
      Vector<double> dphase;
      dphase=dphasecomp[icomp];
      component.visibility(dVis, uvw, frequency);
      double phaseMult;
      double phase;
      unsigned int realrow;
      //// Loop over all rows
      for (unsigned int r = 0; r < nrows ; r++) {
	phaseMult = dphase(r);
	realrow=r+startrow;
	for (unsigned int chn = 0; chn < nchan; chn++) {
	  phase = phaseMult * invLambda(chn);	
	  Complex phasor(cos(phase), sin(phase));
	  for (unsigned int pol=0; pol < npol; pol++) {
	    const DComplex& val = dVis(corrType(pol), chn, r);
	    modData[realrow*npol*nchan+chn*npol + pol] += Complex(val.real(), val.imag()) * conj(phasor);
	  }
	}
      }


    }
    
  }  


}// end namespace refim
} //# NAMESPACE CASA - END

