//# BaselineTable.cc: this code defines baseline table
//# Copyright (C) 2015
//# National Astronomical Observatory of Japan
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
#ifndef SD_BASELINETABLE_H
#define SD_BASELINETABLE_H

#include <string>

#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/measures/TableMeasures/ScalarMeasColumn.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <libsakura/sakura.h>

#define BaselineType_kPolynomial     0
#define BaselineType_kChebyshev      1
#define BaselineType_kCubicSpline    2
#define BaselineType_kSinusoid       3
#define BaselineType_kNumElements    4

namespace casa {

class BaselineTable {
public:
  BaselineTable() {;}
  BaselineTable(const casacore::MeasurementSet& parent);
  BaselineTable(const std::string &name);

  virtual ~BaselineTable();

  void setup();
  const std::string& name() const {return name_;};

  const casacore::Table& table() const { return table_; }
  casacore::Table table() { return table_; }
  void attach();
  void attachBaseColumns();
  void attachOptionalColumns();

  unsigned int nrow() {return table_.nrow();}

  unsigned int getScan(unsigned int irow) const {return scanCol_.get(irow);}
  unsigned int getBeam(unsigned int irow) const {return beamCol_.get(irow);}
  unsigned int getAntenna(unsigned int irow) const {return antCol_.get(irow);}
  uint getSpw(unsigned int irow) const {return static_cast<uint>(ifCol_.get(irow));}
  double getTime(unsigned int irow) const {return static_cast<double>(timeCol_.get(irow));}

  bool getApply(unsigned int irow, unsigned int ipol) const;
  std::vector<bool> getMask(unsigned int irow, unsigned int ipol);
  uint getBaselineType(unsigned int irow, unsigned int ipol) const;
  int getFPar(unsigned int irow, unsigned int ipol, unsigned int bltype) const;
  std::vector<size_t> getFParSinusoid(unsigned int irow, unsigned int ipol) const;

  void setdata(unsigned int irow, unsigned int scanno, unsigned int beamno, 
	       unsigned int antno, unsigned int ifno, 
               unsigned int freqid, double time, 
	       casacore::Array<bool> apply,
               casacore::Array<unsigned int> ftype, 
	       casacore::Array<int> fpar, 
	       casacore::Array<float> ffpar, 
               casacore::Array<unsigned int> mask,
	       casacore::Array<float> res,
               casacore::Array<float> rms, 
               unsigned int nchan, 
	       casacore::Array<float> cthres,
               casacore::Array<unsigned int> citer, 
	       casacore::Array<bool> uself,
	       casacore::Array<float> lfthres, 
	       casacore::Array<unsigned int> lfavg, 
	       casacore::Array<unsigned int> lfedge);
  void appenddata(unsigned int scanno, unsigned int beamno, 
		  unsigned int antno, unsigned int ifno, 
                  unsigned int freqid, double time, 
		  casacore::Array<bool> apply,
		  casacore::Array<unsigned int> ftype, 
		  casacore::Array<int> fpar, 
		  casacore::Array<float> ffpar, 
		  casacore::Array<unsigned int> mask,
		  casacore::Array<float> res,
		  casacore::Array<float> rms, 
		  unsigned int nchan, 
		  casacore::Array<float> cthres,
		  casacore::Array<unsigned int> citer, 
		  casacore::Array<bool> uself,
		  casacore::Array<float> lfthres, 
		  casacore::Array<unsigned int> lfavg, 
		  casacore::Array<unsigned int> lfedge);
  void appendbasedata(int scanno, int beamno, int antno, int ifno, 
		      int freqid, double time);
  void setresult(unsigned int irow, 
		 casacore::Vector<float> res, 
		 casacore::Array<float> rms);
  void save(const std::string &filename);
  unsigned int nchan(unsigned int ifno);

  casacore::Matrix<bool> getApply() {return applyCol_.getColumn();}
  void setApply(int irow, int ipol, bool apply);
  casacore::Matrix<int> getFuncParam() {return fparCol_.getColumn();}
  casacore::Matrix<int> getFuncParam(unsigned int irow) {return fparCol_.get(irow);}
  casacore::Matrix<float> getFuncFParam() {return ffparCol_.getColumn();}
  casacore::Matrix<float> getFuncFParam(unsigned int irow) {return ffparCol_.get(irow);}
  casacore::Matrix<unsigned int> getMaskList() {return maskCol_.getColumn();}
  casacore::Matrix<unsigned int> getMaskList(unsigned int irow) {return maskCol_.get(irow);}
  casacore::Matrix<float> getResult() {return resCol_.getColumn();}
  casacore::Matrix<float> getResult(unsigned int irow) {return resCol_.get(irow);}
  casacore::Matrix<float> getRms() {return rmsCol_.getColumn();}
  casacore::Vector<unsigned int> getNChan() {return nchanCol_.getColumn();}
  unsigned int getNChan(int irow);
  casacore::Matrix<float> getClipThreshold() {return cthresCol_.getColumn();}
  casacore::Matrix<unsigned int> getClipIteration() {return citerCol_.getColumn();}
  casacore::Matrix<bool> getUseLineFinder() {return uselfCol_.getColumn();}
  casacore::Matrix<float> getLineFinderThreshold() {return lfthresCol_.getColumn();}
  casacore::Matrix<unsigned int> getLineFinderChanAvg() {return lfavgCol_.getColumn();}
  casacore::Matrix<unsigned int> getLineFinderEdge() {return lfedgeCol_.getColumn();}

private:
  void setbasedata(unsigned int irow, unsigned int scanno, unsigned int beamno, unsigned int antno, 
		   unsigned int ifno, unsigned int freqid, double time);
  casacore::Table table_, originaltable_;
  casacore::ScalarColumn<unsigned int> scanCol_, beamCol_, antCol_, ifCol_, freqidCol_;
  casacore::ScalarColumn<double> timeCol_;
  casacore::MEpoch::ScalarColumn timeMeasCol_;
  static const std::string name_;

  casacore::ArrayColumn<bool> applyCol_;
  casacore::ArrayColumn<unsigned int> ftypeCol_;
  casacore::ArrayColumn<int> fparCol_;
  casacore::ArrayColumn<float> ffparCol_;
  casacore::ArrayColumn<unsigned int> maskCol_;
  casacore::ArrayColumn<float> resCol_;
  casacore::ArrayColumn<float> rmsCol_;
  casacore::ScalarColumn<unsigned int> nchanCol_;
  casacore::ArrayColumn<float> cthresCol_;
  casacore::ArrayColumn<unsigned int> citerCol_;
  casacore::ArrayColumn<bool> uselfCol_;
  casacore::ArrayColumn<float> lfthresCol_;
  casacore::ArrayColumn<unsigned int> lfavgCol_;
  casacore::ArrayColumn<unsigned int> lfedgeCol_;

  std::vector<bool> getMaskFromMaskList(unsigned int const nchan, casacore::Vector<unsigned int> const& masklist);
};

}

#endif
