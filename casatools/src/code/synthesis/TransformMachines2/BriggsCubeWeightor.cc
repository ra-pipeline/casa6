#include <string>
#include <sstream>
#include <memory>
//# BriggsCubeWeight.cc: Implementation for Briggs weighting for cubes
//# Copyright (C) 2018-2021
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 3 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
//# License for more details.
//#
//# https://www.gnu.org/licenses/
//#
//# You should have received a copy of the GNU  General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Queries concerning CASA should be submitted at
//#        https://help.nrao.edu
//#
//#        Postal address: CASA Project Manager
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/tables/DataMan/IncrementalStMan.h>
#include <casacore/tables/DataMan/StManAipsIO.h>
#include <casacore/tables/DataMan/StandardStMan.h>
#include <casacore/tables/DataMan/TiledShapeStMan.h>
#include <casacore/tables/Tables/ArrColDesc.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/tables/Tables/ScaColDesc.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/TableUtil.h>
#include <msvis/MSVis/MSUtil.h>
#include <msvis/MSVis/VisBuffer2.h>
#include <msvis/MSVis/VisImagingWeight.h>
#include <msvis/MSVis/VisibilityIterator2.h>
#include <synthesis/TransformMachines2/BriggsCubeWeightor.h>
#include <synthesis/TransformMachines2/FTMachine.h>

namespace casa {  //# CASA namespace
namespace refim { //# namespace refactor imaging

using namespace casacore;
using namespace casa;
using namespace casacore;
using namespace casa::refim;
using namespace casacore;
using namespace casa::vi;

BriggsCubeWeightor::BriggsCubeWeightor()
    : grids_p(0), ft_p(0), f2_p(0), d2_p(0), uscale_p(0), vscale_p(0),
      uorigin_p(0), vorigin_p(0), nx_p(0), ny_p(0), rmode_p(""), noise_p(0.0),
      robust_p(2), superUniformBox_p(0), multiField_p(false),
      initialized_p(false), refFreq_p(-1.0),
      freqInterpMethod_p(InterpolateArray1D<double, Complex>::nearestNeighbour),
      fracBW_p(0.0), wgtTab_p(nullptr), imWgtColName_p("") {

  multiFieldMap_p.clear();
}

BriggsCubeWeightor::BriggsCubeWeightor(
    const std::string &rmode, const Quantity &noise, const double robust,
    const double &fracBW, const int superUniformBox, const bool multiField)
    : grids_p(0), ft_p(0), f2_p(0), d2_p(0), uscale_p(0), vscale_p(0),
      uorigin_p(0), vorigin_p(0), nx_p(0), ny_p(0), initialized_p(false),
      refFreq_p(-1.0),
      freqInterpMethod_p(InterpolateArray1D<double, Complex>::nearestNeighbour),
      wgtTab_p(nullptr), imWgtColName_p("") {

  rmode_p = rmode;
  noise_p = noise;
  robust_p = robust;
  superUniformBox_p = superUniformBox;
  multiField_p = multiField;
  multiFieldMap_p.clear();
  msObsMap_p.clear();
  fracBW_p = fracBW;
}

BriggsCubeWeightor::BriggsCubeWeightor(
    vi::VisibilityIterator2 &vi, const std::string &rmode, const Quantity &noise,
    const double robust, const ImageInterface<Complex> &templateimage,
    const RecordInterface &inrec, const double &fracBW,
    const int superUniformBox, const bool multiField)
    : wgtTab_p(nullptr) {
  rmode_p = rmode;
  noise_p = noise;
  robust_p = robust;
  superUniformBox_p = superUniformBox;
  multiField_p = multiField;
  initialized_p = false;
  refFreq_p = -1.0;
  fracBW_p = fracBW;

  init(vi, templateimage, inrec);
}

std::string BriggsCubeWeightor::initImgWeightCol(
    vi::VisibilityIterator2 &vi, const ImageInterface<Complex> &templateimage,
    const RecordInterface &inRec) {

  // cout << "BriggsCubeWeightor::initImgWeightCol " << endl;

  CoordinateSystem cs = templateimage.coordinates();

  if (initialized_p && nx_p == templateimage.shape()(0) &&
      ny_p == templateimage.shape()(1)) {

    double freq = cs.toWorld(IPosition(4, 0, 0, 0, 0))[3];
    if (freq == refFreq_p)
      return imWgtColName_p;
  }

  refFreq_p = cs.toWorld(IPosition(4, 0, 0, 0, 0))[3];
  visWgt_p = vi.getImagingWeightGenerator();
  VisImagingWeight vWghtNat("natural");
  vi.useImagingWeight(vWghtNat);
  vi::VisBuffer2 *vb = vi.getVisBuffer();
  std::vector<pair<int, int>> fieldsToUse;
  std::set<int> msInUse;
  rownr_t nrows = 0;
  std::string ephemtab("");
  if (inRec.isDefined("ephemeristable")) {
    inRec.get("ephemeristable", ephemtab);
  }
  double freqbeg = cs.toWorld(IPosition(4, 0, 0, 0, 0))[3];
  double freqend =
      cs.toWorld(IPosition(4, 0, 0, 0, templateimage.shape()[3] - 1))[3];

  for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
    for (vi.origin(); vi.more(); vi.next()) {
      nrows += vb->nRows();
      msInUse.insert(vb->msId());
      int vbObsId = -1;
      if (vb->observationId().nelements() > 0) {
        vbObsId = vb->observationId()(0);
      }
      msObsMap_p[vb->msId()].insert(vbObsId);
      if (multiField_p) {

        pair<int, int> ms_field = make_pair(vb->msId(), vb->fieldId()[0]);
        if (std::find(fieldsToUse.begin(), fieldsToUse.end(), ms_field) ==
            fieldsToUse.end()) {
          fieldsToUse.push_back(ms_field);
        }
      }
    }
  }
  wgtTab_p = nullptr;
  int tmpInt;
  inRec.get("freqinterpmethod", tmpInt);
  freqInterpMethod_p =
      static_cast<InterpolateArray1D<double, Complex>::InterpolationMethod>(
          tmpInt);
  std::ostringstream oss;
  oss << std::setprecision(12) << nrows << "_" << freqbeg << "_" << freqend
      << "_" << rmode_p << "_" << robust_p << "_interp_" << tmpInt;

  // cerr << "STRING " << oss.str() << endl;;
  imWgtColName_p = makeScratchImagingWeightTable(wgtTab_p, oss.str());
  if (wgtTab_p->nrow() == nrows) {
    // cerr << "REUSING "<< wgtTab_p << endl;
    return imWgtColName_p;
  } else {
    wgtTab_p->lock(true, 100);
    wgtTab_p->removeRow(wgtTab_p->rowNumbers());
  }
  // cerr << "CREATING "<< wgtTab_p << endl;
  vbrowms2wgtrow_p.clear();
  if (fieldsToUse.size() == 0)
    fieldsToUse.push_back(make_pair(int(-1), int(-1)));
  // cerr << "FIELDs to use " << Vector<pair<Int,Int> >(fieldsToUse) << endl;

  bool inOneGo = true;
  unsigned int allSwingPad = 4;
  // if multifield each field weight density are independent so no other field
  // or ms  fields would contribute
  if (!multiField_p) {
    allSwingPad =
        estimateSwingChanPad(vi, -1, -1, cs, templateimage.shape()[3], ephemtab);
  }
  // determine if MS contains multiple observation Ids
  bool multiObsInMS = false;
  for (auto msit = msInUse.begin(); msit != msInUse.end(); ++msit) {
    auto obsiter = msObsMap_p.find(*msit);
    if (obsiter != msObsMap_p.end() && obsiter->second.size() > 1) {
      multiObsInMS = true;
      break;
    }
  }
  if ((msInUse.size() > 1) || multiObsInMS) {
    SpectralCoordinate spCoord =
        cs.spectralCoordinate(cs.findCoordinate(Coordinate::SPECTRAL));
    MFrequency::Types freqframe = spCoord.frequencySystem(true);
    if (((allSwingPad > 4) &&
        (allSwingPad > static_cast<unsigned int>(templateimage.shape()[3] / 10))) 
         || ephemtab.size() > 0 || freqframe==MFrequency::REST){
  
      inOneGo = false;
         }
  }
  ///////////////
  // cerr << "###fieldsInUSE " << Vector<pair<Int, Int> >(fieldsToUse) << endl;;
  // inOneGo=True;

  /////////////////////////////
  if (inOneGo) {
    fillImgWeightCol(vi, inRec, -1, -1, fieldsToUse, allSwingPad,
                     templateimage.shape(), cs);
  } else {
    /// Lets process the ms and observation independently as swingpad can become very large for
    /// MSs seperated by large epochs
    unsigned int maxswingpad=0;
    for (auto msiter = msInUse.begin(); msiter != msInUse.end(); ++msiter) {
      auto obsiter = msObsMap_p.find(*msiter);
      if (multiObsInMS && obsiter != msObsMap_p.end()) {
        for (auto obsIdIter = obsiter->second.begin(); obsIdIter != obsiter->second.end(); ++obsIdIter) {
          unsigned int swingpad = estimateSwingChanPad(vi, *msiter, *obsIdIter, cs,
                                           templateimage.shape()[3], ephemtab);
          // cerr<< "Multiobs case: msid " << *msiter << "obsid " << *obsIdIter << " swingpad " << swingpad << endl;
          if (maxswingpad < swingpad) {
            maxswingpad = swingpad;
          }
        } 
      } else {
        unsigned int swingpad = estimateSwingChanPad(vi, *msiter, -1, cs,
                                           templateimage.shape()[3], ephemtab);
        if(maxswingpad < swingpad) {
          maxswingpad=swingpad;
        }
        // cerr<< "msid " << *msiter << "obsid = -1 "  << " swingpad " << swingpad << endl;
      }
    }
  
    for (auto msiter = msInUse.begin(); msiter != msInUse.end(); ++msiter) {
      if (multiObsInMS) {
        auto obsiter = msObsMap_p.find(*msiter);
        if (obsiter != msObsMap_p.end()) {
          for (auto obsIdIter = obsiter->second.begin(); obsIdIter != obsiter->second.end(); ++obsIdIter) {
            fillImgWeightCol(vi, inRec, *msiter, *obsIdIter, fieldsToUse, maxswingpad,
                             templateimage.shape(), cs);
          }
        }
      } else { 
      fillImgWeightCol(vi, inRec, *msiter, -1, fieldsToUse, maxswingpad,
                       templateimage.shape(), cs);
      }
    }
  }
  initialized_p = true;
  wgtTab_p->unlock();
  return imWgtColName_p;
}

void BriggsCubeWeightor::fillImgWeightCol(
    vi::VisibilityIterator2 &vi, const Record &inRec, const int msid,
    const int obsid, std::vector<pair<int, int>> &fieldsToUse, const unsigned int swingpad,
    const IPosition &origShp, CoordinateSystem csOrig) {
  vi::VisBuffer2 *vb = vi.getVisBuffer();
  for (unsigned int k = 0; k < fieldsToUse.size(); ++k) {
    vi.originChunks();
    vi.origin();
    // cerr << "####nchannels " << vb->nChannels() << " swingpad " << swingpad
    // << endl;
    IPosition shp = origShp;
    nx_p = shp[0];
    ny_p = shp[1];
    CoordinateSystem cs = csOrig;
    // CoordinateSystem cs=templateimage.coordinates();

    Vector<std::string> units = cs.worldAxisUnits();
    units[0] = "rad";
    units[1] = "rad";
    cs.setWorldAxisUnits(units);
    Vector<double> incr = cs.increment();
    uscale_p = (nx_p * incr[0]);
    vscale_p = (ny_p * incr[1]);
    uorigin_p = nx_p / 2;
    vorigin_p = ny_p / 2;
    // IPosition shp=templateimage.shape();
    shp[3] = shp[3] + swingpad; // add extra channels at begining and end;
    Vector<double> refpix = cs.referencePixel();
    refpix[3] += swingpad / 2;
    cs.setReferencePixel(refpix);
    // cerr << "REFPIX " << refpix << " new SHAPE " << shp  << " swigpad " <<
    // swingpad  << " msid "<< msid << " fieldToUse.msid "
    // <<fieldsToUse[k].first << " fieldid " <<  fieldsToUse[k].second << endl;
    TempImage<Complex> newTemplate(shp, cs);
    Matrix<double> sumWgts;

    initializeFTMachine(0, newTemplate, inRec);
    Matrix<float> dummy;
    // cerr << "new template shape " << newTemplate.shape() << endl;
    ft_p[0]->initializeToSky(newTemplate, dummy, *vb);
    Vector<double> convFunc(2 + superUniformBox_p, 1.0);
    // cerr << "superuniform box " << superUniformBox_p << endl;
    ft_p[0]->modifyConvFunc(convFunc, superUniformBox_p, 1);
    for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
      for (vi.origin(); vi.more(); vi.next()) {
        // cerr << "key and index "<< key << "   " << index << "   " <<
        // multiFieldMap_p[key] << endl;
        if ((vb->fieldId()[0] == fieldsToUse[k].second &&
             vb->msId() == fieldsToUse[k].first) ||
            fieldsToUse[k].first == -1) {
          ft_p[0]->put(*vb, -1, true, FTMachine::PSF);
        }
      }
    }
    Array<float> griddedWeight;
    ft_p[0]->getGrid(griddedWeight);
    // cerr  << " griddedWeight Shape " << griddedWeight.shape() << endl;
    // grids_p[index]->put(griddedWeight.reform(newTemplate.shape()));
    sumWgts = ft_p[0]->getSumWeights();
    // cerr << "sumweight " << sumWgts[index] << endl;
    // clear the ftmachine
    ft_p[0]->finalizeToSky();

    int nchan = newTemplate.shape()(3);
    // cerr << "rmode " << rmode_p << endl;

    for (unsigned int chan = 0; chan < static_cast<unsigned int>(nchan); ++chan) {
      IPosition start(4, 0, 0, 0, chan);
      IPosition end(4, nx_p - 1, ny_p - 1, 0, chan);
      Matrix<float> gwt(
          griddedWeight(start, end).reform(IPosition(2, nx_p, ny_p)));
      if ((rmode_p == "norm" || rmode_p == "bwtaper") &&
          (sumWgts(0, chan) >
           0.0)) { // See CAS-13021 for bwtaper algorithm details
        // os << "Normal robustness, robust = " << robust << LogIO::POST;
        double sumlocwt = 0.;
        for (int vgrid = 0; vgrid < ny_p; vgrid++) {
          for (int ugrid = 0; ugrid < nx_p; ugrid++) {
            if (gwt(ugrid, vgrid) > 0.0)
              sumlocwt += square(gwt(ugrid, vgrid));
          }
        }
        f2_p[0][chan] = square(5.0 * pow(10.0, double(-robust_p))) /
                        (sumlocwt / (2 * sumWgts(0, chan)));
        d2_p[0][chan] = 1.0;

      } else if (rmode_p == "abs") {
        // os << "Absolute robustness, robust = " << robust << ", noise = "
        //    << noise.get("Jy").getValue() << "Jy" << LogIO::POST;
        f2_p[0][chan] = square(robust_p);
        d2_p[0][chan] = 2.0 * square(noise_p.get("Jy").getValue());

      } else {
        f2_p[0][chan] = 1.0;
        d2_p[0][chan] = 0.0;
      }

    } // chan

    // std::ofstream myfile;
    // myfile.open (wgtTab_p->tableName()+".txt");
    vi.originChunks();
    vi.origin();
    for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
      for (vi.origin(); vi.more(); vi.next()) {
        int vbObsId = -1;
        if (vb->observationId().nelements() > 0) {
          vbObsId = vb->observationId()(0);
        }
        if (((msid < 0) || (vb->msId() == msid)) &&
            ((obsid < 0) || (vbObsId == obsid))) {
          if ((vb->fieldId()[0] == fieldsToUse[k].second &&
               vb->msId() == fieldsToUse[k].first) ||
              fieldsToUse[k].first == -1) {
            Matrix<float> imweight;
            /*///////////
              std::vector<Int> cmap=(ft_p[0]->channelMap(*vb)).tovector();
              int n=0;
              std::for_each(cmap.begin(), cmap.end(), [&n, &myfile](int
              &val){if(val > -1)myfile << " " << n; n++; }); myfile << "----msid
              " << vb->msId() << endl;
                  /////////////////////////////*/
            getWeightUniform(griddedWeight, imweight, *vb);
            rownr_t nRows = vb->nRows();
            // Int nChans=vb->nChannels();
            Vector<unsigned int> msId(nRows, static_cast<unsigned int>(vb->msId()));
            RowNumbers rowidsnr = vb->rowIds();
            Vector<unsigned int> rowids(rowidsnr.nelements());
            convertArray(rowids, rowidsnr);
            wgtTab_p->addRow(nRows, false);
            rownr_t endrow = wgtTab_p->nrow() - 1;
            rownr_t beginrow = endrow - nRows + 1;
            // Slicer sl(IPosition(2,beginrow,0), IPosition(2,endrow,nChans-1),
            // Slicer::endIsLast);
            ArrayColumn<float> col(*wgtTab_p, "IMAGING_WEIGHT");
            // cerr << "sl length " << sl.length() << " array shape " <<
            // fakeweight.shape() << " col length " << col.nrow() << endl;
            // col.putColumnRange(sl, fakeweight);
            // cerr << "nrows " << nRows << " imweight.shape " <<
            // imweight.shape() << endl;
            for (rownr_t row = 0; row < nRows; ++row)
              col.put(beginrow + row, imweight.column(row));

            Slicer sl2(IPosition(1, endrow - nRows + 1), IPosition(1, endrow),
                       Slicer::endIsLast);
            ScalarColumn<unsigned int> col2(*wgtTab_p, "MSID");
            col2.putColumnRange(sl2, msId);
            ScalarColumn<unsigned int> col3(*wgtTab_p, "ROWID");

            col3.putColumnRange(sl2, rowids);
          }
        }
      }
    }
    // myfile.close();
  }

  ////Lets reset vi before returning
  vi.originChunks();
  vi.origin();
}

int BriggsCubeWeightor::estimateSwingChanPad(vi::VisibilityIterator2 &vi,
                                             const int msid,
                                             const int obsid,
                                             const CoordinateSystem &cs,
                                             const int imNChan,
                                             const std::string &ephemtab) {

  vi.originChunks();
  vi.origin();
  vi::VisBuffer2 *vb = vi.getVisBuffer();
  double freqbeg = cs.toWorld(IPosition(4, 0, 0, 0, 0))[3];
  double freqend = cs.toWorld(IPosition(4, 0, 0, 0, imNChan - 1))[3];
  double freqincr = fabs(cs.increment()[3]);

  SpectralCoordinate spCoord =
      cs.spectralCoordinate(cs.findCoordinate(Coordinate::SPECTRAL));
  MFrequency::Types freqframe = spCoord.frequencySystem(true);
  ////If using Undefined there is no Doppler correction to do
  // so no need of padding frequency
  if(freqframe == MFrequency::Undefined )
    return 0;
  bool sameframe = true;

  unsigned int swingpad = 16;
  double swingFreq = 0.0;
  double minFreq = 1e99;
  double maxFreq = 0.0;
  std::vector<double> localminfreq, localmaxfreq, firstchanfreq;
  int msID = -1;
  int fieldID = -1;
  int spwID = -1;
  int obsID = -1;
  ////TESTOO
  // int my_cpu_id;
  // MPI_Comm_rank(MPI_COMM_WORLD, &my_cpu_id);
  ///////////////////
  ///////
  for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
    for (vi.origin(); vi.more(); vi.next()) {
      int vbObsId = -1;
      if (vb->observationId().nelements()>0) vbObsId = vb->observationId()(0);
      // process for required msid and obsid
      if (((msid < 0) || (msid == vb->msId())) &&
          ((obsid < 0) || (vbObsId == obsid))) {
        if (msID != vb->msId() || (fieldID != vb->fieldId()(0)) ||
            (obsID != vbObsId)) {
          if((spwID != vb->spectralWindows()(0)) || (!sameframe) )  // if already not sameframe no need to test further
            sameframe = sameframe && compareframe(freqframe, *vb);
          msID = vb->msId();
          fieldID = vb->fieldId()(0);
          spwID = vb->spectralWindows()(0);
          obsID = vbObsId;
          double localBeg, localEnd;
          double localNchan = imNChan > 1 ? double(imNChan - 1) : 1.0;
          double localStep = abs(freqend - freqbeg) / localNchan;
          if (freqbeg < freqend) {
            localBeg = freqbeg;
            localEnd = freqend;
          } else {
            localBeg = freqend;
            localEnd = freqbeg;
          }
          Vector<int> spw, start, nchan;
          if (ephemtab.size() != 0) {
            MSUtil::getSpwInSourceFreqRange(spw, start, nchan, vb->ms(),
                                            localBeg, localEnd, localStep,
                                            ephemtab, fieldID);
          } else {
            MSUtil::getSpwInFreqRange(spw, start, nchan, vb->ms(), localBeg,
                                      localEnd, localStep, freqframe, fieldID);
            //cerr <<"SPWID " << spwID << " localBeg " << localBeg << " localEnd " << localEnd
            //     << " spw " << spw << " start " << start << " nchan " << nchan
            //     << endl;
          }
          for (unsigned int spwk = 0; spwk < spw.nelements(); ++spwk) {
            if (spw[spwk] == spwID) {
              Vector<double> mschanfreq = (vb->subtableColumns())
                                              .spectralWindow()
                                              .chanFreq()(spw[spwk]);
              if (mschanfreq[start[spwk] + nchan[spwk] - 1] >
                  mschanfreq[start[spwk]]) {
                localminfreq.push_back(mschanfreq[start[spwk]]);
                localmaxfreq.push_back(
                    mschanfreq[start[spwk] + nchan[spwk] - 1]);
              } else {
                localminfreq.push_back(
                    mschanfreq[start[spwk] + nchan[spwk] - 1]);
                localmaxfreq.push_back(mschanfreq[start[spwk]]);
              }
              firstchanfreq.push_back(min(mschanfreq));
              // if(mschanfreq[start[spwk]+nchan[spwk]-1] <
              // localminfreq[localminfreq.size()-1])
              // localminfreq[localminfreq.size()-1]=mschanfreq[start[spwk]+nchan[spwk]-1];
              if (minFreq > localminfreq[localminfreq.size() - 1])
                minFreq = localminfreq[localminfreq.size() - 1];
              if (maxFreq < localmaxfreq[localmaxfreq.size() - 1])
                maxFreq = localmaxfreq[localmaxfreq.size() - 1];
            }
          }
        }

      } // input msid, obsid
    }
  }
  vi.originChunks();
  vi.origin();
  if(sameframe)    //no channel swing will happen
    return 0;
  // no matching spw for field and  in this data selection
  if(firstchanfreq.size()==0)
    return 0;
  auto itf = firstchanfreq.begin();
  auto itmax = localmaxfreq.begin();
  double firstchanshift = 0.0;
  double minfirstchan = min(Vector<double>(firstchanfreq));
  for (auto itmin = localminfreq.begin(); itmin != localminfreq.end();
       ++itmin) {
    if (swingFreq < abs(*itmin - minFreq))
      swingFreq = abs(*itmin - minFreq);
    if (swingFreq < abs(*itmax - maxFreq))
      swingFreq = abs(*itmax - maxFreq);
    if (firstchanshift < abs(*itf - minfirstchan))
      firstchanshift = abs(*itf - minfirstchan);
    itf++;
    itmax++;
  }
  int extrapad = max(min(4, int(imNChan / 10)), 1);
  swingpad =
      2 * (int(std::ceil((swingFreq + firstchanshift) / freqincr)) + extrapad);
  // cerr <<" swingfreq " << (swingFreq/freqincr) << " firstchanshift " <<
  // (firstchanshift/freqincr) << " SWINGPAD " << swingpad << endl;
  ////////////////
  return swingpad;
}

bool BriggsCubeWeightor::compareframe(const MFrequency::Types freqFrame, const vi::VisBuffer2& vb){
  int spwId = vb.spectralWindows()(0);
  MFrequency::Types dataFrame =
      (MFrequency::Types)vb.subtableColumns().spectralWindow().measFreqRef()(spwId);
  return (freqFrame == dataFrame);
}
std::string BriggsCubeWeightor::makeScratchImagingWeightTable(
    std::shared_ptr<Table> &weightTable, const std::string &filetag) {

  // String wgtname=File::newUniqueName(".", "IMAGING_WEIGHT").absoluteName();
  std::string wgtname = Path("IMAGING_WEIGHT_" + filetag).absoluteName();
  if (Table::isReadable(wgtname)) {
    weightTable.reset(new Table(wgtname, Table::Update));
    if (weightTable->nrow() > 0)
      return wgtname;
    weightTable = nullptr;
    TableUtil::deleteTable(wgtname, false);
  }

  TableDesc td;
  unsigned int cache_val = 32768;
  td.comment() = "Imaging_weight";
  td.addColumn(ScalarColumnDesc<unsigned int>("MSID"));
  td.addColumn(ScalarColumnDesc<unsigned int>("ROWID"));
  td.addColumn(ArrayColumnDesc<float>("IMAGING_WEIGHT", 1));

  td.defineHypercolumn("TiledImagingWeight", 2,
                       stringToVector("IMAGING_WEIGHT"));
  SetupNewTable newtab(wgtname, td, Table::New);
  IncrementalStMan incrStMan("MS_ID", cache_val);
  newtab.bindColumn("MSID", incrStMan);
  StandardStMan aipsStMan("ROWID", cache_val / 4);
  newtab.bindColumn("ROWID", aipsStMan);
  TiledShapeStMan tiledStMan("TiledImagingWeight", IPosition(2, 50, 500));
  newtab.bindColumn("IMAGING_WEIGHT", tiledStMan);
  weightTable.reset(new Table(newtab));
  // weightTable->markForDelete();
  return wgtname;
}

void BriggsCubeWeightor::init(vi::VisibilityIterator2 &vi,
                              const ImageInterface<Complex> &templateimage,
                              const RecordInterface &inRec) {
  // cout << "BriggsCubeWeightor::init " << endl;
  LogIO os(LogOrigin("BriggsCubeWeightor", "constructor", WHERE));

  // freqInterpMethod_p=interpMethod;
  // freqFrameValid_p=freqFrameValid;
  // chanchunk may call the same object
  if (initialized_p && nx_p == templateimage.shape()(0) &&
      ny_p == templateimage.shape()(1)) {
    CoordinateSystem cs = templateimage.coordinates();
    double freq = cs.toWorld(IPosition(4, 0, 0, 0, 0))[3];
    if (freq == refFreq_p)
      return;
  }
  // cerr << "in bgwt init " << endl;
  // Need to save previous wieght scheme of vi
  visWgt_p = vi.getImagingWeightGenerator();
  VisImagingWeight vWghtNat("natural");
  vi.useImagingWeight(vWghtNat);
  vi::VisBuffer2 *vb = vi.getVisBuffer();
  int nIndices = 0;
  for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
    for (vi.origin(); vi.more(); vi.next()) {
      std::string key = casacore::ValueToString(vb->msId()) + "_" +
                   casacore::ValueToString(vb->fieldId()(0));
      int index = 0;
      if (multiField_p) {
        // find how many indices will be needed
        index = multiFieldMap_p.size();
        if (multiFieldMap_p.count(key) < 1)
          multiFieldMap_p[key] = index;
        nIndices = multiFieldMap_p.size();
      } else {
        multiFieldMap_p[key] = 0;
        nIndices = 1;
      }
    }
  }
  // cerr << "nindices " << nIndices << endl;
  vi.originChunks();
  vi.origin();
  std::string key =
      casacore::ValueToString(vb->msId()) + "_" + casacore::ValueToString(vb->fieldId()(0));
  IPosition shp = templateimage.shape();
  nx_p = shp[0];
  ny_p = shp[1];
  CoordinateSystem cs = templateimage.coordinates();
  refFreq_p = cs.toWorld(IPosition(4, 0, 0, 0, 0))[3];
  Vector<std::string> units = cs.worldAxisUnits();
  units[0] = "rad";
  units[1] = "rad";
  cs.setWorldAxisUnits(units);
  Vector<double> incr = cs.increment();
  uscale_p = (nx_p * incr[0]);
  vscale_p = (ny_p * incr[1]);
  uorigin_p = nx_p / 2;
  vorigin_p = ny_p / 2;
  ////TESTOO
  // IPosition shp=templateimage.shape();
  shp[3] = shp[3] + 4; // add two channel at begining and end;
  Vector<double> refpix = cs.referencePixel();
  refpix[3] += 2;
  cs.setReferencePixel(refpix);
  TempImage<Complex> newTemplate(shp, cs);
  ///////////////////////
  // ImageInterface<Complex>& newTemplate=const_cast<ImageInterface<Complex>&
  // >(templateimage);
  Vector<Matrix<double>> sumWgts(nIndices);

  for (int index = 0; index < nIndices; ++index) {
    initializeFTMachine(index, newTemplate, inRec);
    Matrix<float> dummy;

    ft_p[index]->initializeToSky(newTemplate, dummy, *vb);
    Vector<double> convFunc(2 + superUniformBox_p, 1.0);
    // cerr << "superuniform box " << superUniformBox_p << endl;
    ft_p[index]->modifyConvFunc(convFunc, superUniformBox_p, 1);
    for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
      for (vi.origin(); vi.more(); vi.next()) {

        key = casacore::ValueToString(vb->msId()) + "_" +
              casacore::ValueToString(vb->fieldId()(0));

        // cerr << "key and index "<< key << "   " << index << "   " <<
        // multiFieldMap_p[key] << endl;
        if (multiFieldMap_p[key] == index) {
          ft_p[index]->put(*vb, -1, true, FTMachine::PSF);
        }
      }
    }
    Array<float> griddedWeight;
    ft_p[index]->getGrid(griddedWeight);
    // cerr << index << " griddedWeight Shape " << griddedWeight.shape() <<
    // endl;
    grids_p[index]->put(griddedWeight.reform(newTemplate.shape()));
    sumWgts[index] = ft_p[index]->getSumWeights();
    // cerr << "sumweight " << sumWgts[index] << endl;
    // clear the ftmachine
    ft_p[index]->finalizeToSky();
  }
  ////Lets reset vi before returning
  vi.originChunks();
  vi.origin();

  int nchan = newTemplate.shape()(3);
  for (unsigned int index = 0; index < f2_p.nelements(); ++index) {
    // cerr << "rmode " << rmode_p << endl;

    for (unsigned int chan = 0; chan < static_cast<unsigned int>(nchan); ++chan) {
      IPosition start(4, 0, 0, 0, chan);
      IPosition shape(4, nx_p, ny_p, 1, 1);
      Array<float> arr;
      grids_p[index]->getSlice(arr, start, shape, true);
      Matrix<float> gwt(arr);
      if ((rmode_p == "norm" || rmode_p == "bwtaper") &&
          (sumWgts[index](0, chan) >
           0.0)) { // See CAS-13021 for bwtaper algorithm details
        // os << "Normal robustness, robust = " << robust << LogIO::POST;
        double sumlocwt = 0.;
        for (int vgrid = 0; vgrid < ny_p; vgrid++) {
          for (int ugrid = 0; ugrid < nx_p; ugrid++) {
            if (gwt(ugrid, vgrid) > 0.0)
              sumlocwt += square(gwt(ugrid, vgrid));
          }
        }
        f2_p[index][chan] = square(5.0 * pow(10.0, double(-robust_p))) /
                            (sumlocwt / (2 * sumWgts[index](0, chan)));
        d2_p[index][chan] = 1.0;

      } else if (rmode_p == "abs") {
        // os << "Absolute robustness, robust = " << robust << ", noise = "
        //    << noise.get("Jy").getValue() << "Jy" << LogIO::POST;
        f2_p[index][chan] = square(robust_p);
        d2_p[index][chan] = 2.0 * square(noise_p.get("Jy").getValue());

      } else {
        f2_p[index][chan] = 1.0;
        d2_p[index][chan] = 0.0;
      }

    } // chan
  }
  initialized_p = true;
}

void BriggsCubeWeightor::weightUniform(Matrix<float> &imweight,
                                       const vi::VisBuffer2 &vb) {

  // cout << "BriggsCubeWeightor::weightUniform" << endl;

  if (wgtTab_p != nullptr)
    return readWeightColumn(imweight, vb);

  if (multiFieldMap_p.size() == 0)
    throw(AipsError("BriggsCubeWeightor has not been initialized"));
  std::string key =
      casacore::ValueToString(vb.msId()) + "_" + casacore::ValueToString(vb.fieldId()(0));
  int index = multiFieldMap_p[key];
  Vector<int> chanMap = ft_p[0]->channelMap(vb);
  // cerr << "weightuniform chanmap " << chanMap << endl;
  /// No matching channels
  if (max(chanMap) == -1)
    return;
  int nvischan = vb.nChannels();
  rownr_t nRow = vb.nRows();
  Matrix<double> uvw = vb.uvw();
  imweight.resize(nvischan, nRow);
  imweight.set(0.0);

  Matrix<float> weight;
  VisImagingWeight::unPolChanWeight(weight, vb.weightSpectrum());
  Matrix<bool> flag;
  cube2Matrix(vb.flagCube(), flag);

  int nChanWt = weight.shape()(0);
  double sumwt = 0.0;
  float u, v;
  double fracBW, nCellsBW, uvDistanceFactor;
  IPosition pos(4, 0);

  fracBW = fracBW_p;
  if (rmode_p == "bwtaper") // See CAS-13021 for bwtaper algorithm details
  {
    if (fracBW == 0.0) {
      throw(AipsError(
          "BriggsCubeWeightor fractional bandwith is not a valid value, 0.0."));
    }
    // cout << "BriggsCubeWeightor::weightUniform fracBW " << fracBW << endl;
  }

  for (rownr_t row = 0; row < nRow; row++) {
    for (int chn = 0; chn < nvischan; chn++) {
      if ((!flag(chn, row)) && (chn < int(chanMap.nelements())) && (chanMap(chn) > -1) && (chanMap(chn) < int(grids_p[index]->shape()[3]))) {
        pos(3) = chanMap(chn);
        float f = vb.getFrequency(0, chn) / C::c;
        u = -uvw(0, row) * f;
        v = -uvw(1, row) * f;
        int ucell = int(std::round(uscale_p * u + uorigin_p));
        int vcell = int(std::round(vscale_p * v + vorigin_p));
        pos(0) = ucell;
        pos(1) = vcell;

        imweight(chn, row) = 0.0;
        if ((ucell > 0) && (ucell < nx_p) && (vcell > 0) && (vcell < ny_p)) {
          float gwt = grids_p[index]->getAt(pos);
          if (gwt > 0) {
            imweight(chn, row) = weight(chn % nChanWt, row);

            if (rmode_p ==
                "bwtaper") { // See CAS-13021 for bwtaper algorithm details
              nCellsBW = fracBW *
                         sqrt(pow(uscale_p * u, 2.0) + pow(vscale_p * v, 2.0));
              uvDistanceFactor = nCellsBW + 0.5;
              if (uvDistanceFactor < 1.5)
                uvDistanceFactor = (4.0 - nCellsBW) / (4.0 - 2.0 * nCellsBW);
              imweight(chn, row) /=
                  gwt * f2_p[index][pos[3]] / uvDistanceFactor +
                  d2_p[index][pos[3]];
            } else {
              imweight(chn, row) /=
                  gwt * f2_p[index][pos[3]] + d2_p[index][pos[3]];
            }

            sumwt += imweight(chn, row);
          }
        }
      } else {
        imweight(chn, row) = 0.0;
      }
    }
  }

  if (visWgt_p.doFilter()) {
    visWgt_p.filter(imweight, flag, uvw, vb.getFrequencies(0), imweight);
  }
}
void BriggsCubeWeightor::readWeightColumn(
    casacore::Matrix<float> &imweight, const vi::VisBuffer2 &vb) {

  if (vbrowms2wgtrow_p.size() == 0) {
    Vector<unsigned int> msids = ScalarColumn<unsigned int>(*wgtTab_p, "MSID").getColumn();
    Vector<rownr_t> msrowid(ScalarColumn<unsigned int>(*wgtTab_p, "ROWID").nrow());
    convertArray(msrowid, ScalarColumn<unsigned int>(*wgtTab_p, "ROWID").getColumn());
    for (unsigned int k = 0; k < msids.nelements(); ++k) {
      vbrowms2wgtrow_p[make_pair(msids[k], msrowid[k])] = k;
    }
    // cerr << "Map size " << vbrowms2wgtrow_p.size() << " max size " <<
    // vbrowms2wgtrow_p.max_size() << endl;
  }
  imweight.resize(vb.nChannels(), vb.nRows());
  unsigned int msidnow = vb.msId();
  RowNumbers rowIds = vb.rowIds();
  ArrayColumn<float> imwgtcol(*wgtTab_p, "IMAGING_WEIGHT");
  for (rownr_t k = 0; k < (vb.nRows()); ++k) {
    rownr_t tabrow = vbrowms2wgtrow_p[make_pair(msidnow, rowIds[k])];
    // cerr << imwgtcol.get(tabrow).shape() << "   " <<
    // imweight.column(k).shape() << endl;
    imweight.column(k) = imwgtcol.get(tabrow);
  }
}
void BriggsCubeWeightor::getWeightUniform(const Array<float> &wgtDensity,
                                          Matrix<float> &imweight,
                                          const vi::VisBuffer2 &vb) {
  // cout << "BriggsCubeWeightor::getWeightUniform" << endl;
  Vector<int> chanMap = ft_p[0]->channelMap(vb);
  // cerr << "weightuniform chanmap " << chanMap << endl;
  ////
  // std::vector<Int> cmap=chanMap.tovector();
  // int n=0;
  // std::for_each(cmap.begin(), cmap.end(), [&n](int &val){if(val > -1)cerr <<
  // " " << n; n++; }); cerr << "----msid " << vb.msId() << endl;
  int nvischan = vb.nChannels();
  rownr_t nRow = vb.nRows();
  Matrix<double> uvw = vb.uvw();
  imweight.resize(nvischan, nRow);
  imweight.set(0.0);
  /// No matching channels
  if (max(chanMap) == -1)
    return;
  Matrix<float> weight;
  VisImagingWeight::unPolChanWeight(weight, vb.weightSpectrum());
  Matrix<bool> flag;
  cube2Matrix(vb.flagCube(), flag);

  int nChanWt = weight.shape()(0);
  double sumwt = 0.0;
  float u, v;
  double fracBW, nCellsBW, uvDistanceFactor;
  IPosition pos(4, 0);

  fracBW = fracBW_p;
  if (rmode_p == "bwtaper") // See CAS-13021 for bwtaper algorithm details
  {
    // cout << "BriggsCubeWeightor::getWeightUniform bwtaper" << f2_p[0] <<
    // endl;
    if (fracBW == 0.0) {
      throw(AipsError(
          "BriggsCubeWeightor fractional bandwith is not a valid value, 0.0."));
    }
    // cout << "BriggsCubeWeightor::weightUniform fracBW " << fracBW << endl;
  }

  for (rownr_t row = 0; row < nRow; row++) {
    for (int chn = 0; chn < nvischan; chn++) {
      if ((!flag(chn, row)) && (chn < int(chanMap.nelements())) && (chanMap(chn) > -1) && (chanMap(chn) < int(wgtDensity.shape()[3]))) {
        pos(3) = chanMap(chn);
        float f = vb.getFrequency(0, chn) / C::c;
        u = -uvw(0, row) * f;
        v = -uvw(1, row) * f;
        int ucell = int(std::round(uscale_p * u + uorigin_p));
        int vcell = int(std::round(vscale_p * v + vorigin_p));
        pos(0) = ucell;
        pos(1) = vcell;
        ////TESTOO
        // if(row==0){

        //  ofstream myfile;
        //  myfile.open ("briggsLoc.txt", ios::out | ios::app | ios::ate );
        //  myfile << vb.rowIds()(0) << " uv " << uvw.column(0) << " loc " <<
        //  pos[0] << ", " << pos[1] << "\n"<< endl; myfile.close();

        //}
        //////
        imweight(chn, row) = 0.0;
        if ((ucell > 0) && (ucell < nx_p) && (vcell > 0) && (vcell < ny_p)) {
          float gwt = wgtDensity(pos);
          if (gwt > 0) {
            imweight(chn, row) = weight(chn % nChanWt, row);

            if (rmode_p ==
                "bwtaper") { // See CAS-13021 for bwtaper algorithm details
              nCellsBW = fracBW *
                         sqrt(pow(uscale_p * u, 2.0) + pow(vscale_p * v, 2.0));
              uvDistanceFactor = nCellsBW + 0.5;
              if (uvDistanceFactor < 1.5)
                uvDistanceFactor = (4.0 - nCellsBW) / (4.0 - 2.0 * nCellsBW);
              imweight(chn, row) /=
                  gwt * f2_p[0][pos[3]] / uvDistanceFactor + d2_p[0][pos[3]];
            } else {
              imweight(chn, row) /= gwt * f2_p[0][pos[3]] + d2_p[0][pos[3]];
            }

            sumwt += imweight(chn, row);
          }
        }
        // else {
        //  imweight(chn,row)=0.0;
        // ndrop++;
        //}
      } else {
        imweight(chn, row) = 0.0;
      }
    }
  }

  if (visWgt_p.doFilter()) {
    visWgt_p.filter(imweight, flag, uvw, vb.getFrequencies(0), imweight);
  }
}

void BriggsCubeWeightor::initializeFTMachine(
    const unsigned int index, const ImageInterface<Complex> &templateimage,
    const RecordInterface &inRec) {
  int nchan = templateimage.shape()(3);
  if (ft_p.nelements() <= index) {
    ft_p.resize(index + 1);
    grids_p.resize(index + 1);
    f2_p.resize(index + 1);
    d2_p.resize(index + 1);
    f2_p[index] = Vector<float>(nchan, 0.0);
    d2_p[index] = Vector<float>(nchan, 0.0);
  }
  ft_p[index].reset(new refim::GridFT(long(1000000), int(200), "BOX", 1.0, true, false));
  int tmpInt;
  inRec.get("freqinterpmethod", tmpInt);
  freqInterpMethod_p =
      static_cast<InterpolateArray1D<double, Complex>::InterpolationMethod>(
          tmpInt);
  ft_p[index]->setFreqInterpolation(freqInterpMethod_p);
  inRec.get("freqframevalid", freqFrameValid_p);
  ft_p[index]->setFrameValidity(freqFrameValid_p);
  std::string error;
  if (!(ft_p[index]->recoverMovingSourceState(error, inRec)))
    throw(AipsError(
        "BriggsCubeWeightor could not get the state of the ftmachine:" +
        error));
  Record rec = inRec.asRecord("movingdir_rec");
  MeasureHolder mh;
  if(!mh.fromRecord(error, rec))
    throw(AipsError(
        "BriggsCubeWeightor could not get movingdir_rec from the state of the ftmachine:" +
        error));
  MDirection movingdir=mh.asMDirection();
  if (inRec.isDefined("ephemeristable") && casacore::StringContains(movingdir.getRefString(), "COMET")) {
     std::string ephemtabname;
     inRec.get("ephemeristable", ephemtabname);
     ft_p[index]->setMovingSource(ephemtabname);
  }
  else if(casacore::StringContains(movingdir.getRefString(), "APP")){
    ft_p[index]->setMovingSource("TRACKFIELD");
  }
  // remember to make the stokes I
  grids_p[index].reset(new TempImage<float>(templateimage.shape(),
                                        templateimage.coordinates(), 0.0));
}
void BriggsCubeWeightor::cube2Matrix(const Cube<bool> &fcube,
                                     Matrix<bool> &fMat) {
  fMat.resize(fcube.shape()[1], fcube.shape()[2]);
  bool deleteIt1;
  bool deleteIt2;
  const bool *pcube_orig = fcube.getStorage(deleteIt1);
  bool *pflags_orig = fMat.getStorage(deleteIt2);
  const bool *pcube = pcube_orig;
  bool *pflags = pflags_orig;
  for (unsigned int row = 0; row < fcube.shape()[2]; row++) {
    for (int chn = 0; chn < fcube.shape()[1]; chn++) {
      *pflags = *pcube++;
      for (int pol = 1; pol < fcube.shape()[0]; pol++, pcube++) {
        *pflags = *pcube ? *pcube : *pflags;
      }
      pflags++;
    }
  }
  fcube.freeStorage(pcube_orig, deleteIt1);
  fMat.putStorage(pflags_orig, deleteIt2);
}

} // namespace refim
} // namespace casa
