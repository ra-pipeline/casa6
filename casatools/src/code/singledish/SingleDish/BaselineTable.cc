#include <string>
#include <sstream>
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
#include <assert.h>

#include <casacore/casa/Containers/ValueHolder.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/OS/Path.h>
#include <casacore/measures/TableMeasures/TableMeasDesc.h>
#include <casacore/measures/TableMeasures/TableMeasRefDesc.h>
#include <casacore/measures/TableMeasures/TableMeasValueDesc.h>
#include <singledish/SingleDish/BaselineTable.h>
#include <stdcasa/StdCasa/CasacSupport.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/SetupNewTab.h>
#include <casacore/tables/Tables/ArrColDesc.h>
#include <casacore/tables/Tables/ScaColDesc.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/tables/Tables/TableProxy.h>

using namespace casacore;
using namespace casacore;
using namespace casacore;
using namespace casacore;
using namespace casacore;
using namespace casacore;
using namespace casacore;
namespace casa {

const std::string BaselineTable::name_ = "APPLY_BASELINE";

BaselineTable::BaselineTable(const MeasurementSet& parent)
{
  TableDesc td("", "1", TableDesc::Scratch);
  td.addColumn(ScalarColumnDesc<unsigned int>("SCANNO"));
  td.addColumn(ScalarColumnDesc<unsigned int>("BEAMNO"));
  td.addColumn(ScalarColumnDesc<unsigned int>("ANTNO"));
  td.addColumn(ScalarColumnDesc<unsigned int>("IFNO"));
  td.addColumn(ScalarColumnDesc<unsigned int>("FREQ_ID"));
  td.addColumn(ScalarColumnDesc<double>("TIME"));
  TableMeasRefDesc measRef(MEpoch::UTC); // UTC as default
  TableMeasValueDesc measVal(td, "TIME");
  TableMeasDesc<MEpoch> mepochCol(measVal, measRef);
  mepochCol.write(td);
  std::string tabname = parent.tableName()+"/"+name_;
  SetupNewTable aNewTab(tabname, td, Table::Scratch);
  table_ = Table(aNewTab, Table::Memory);
  attachBaseColumns();

  table_.rwKeywordSet().define("VERSION", 1);
  table_.rwKeywordSet().define("MSName", parent.tableName());
  table_.rwKeywordSet().define("ApplyType", "NONE");
  table_.rwKeywordSet().defineTable("FREQUENCIES", parent.spectralWindow());
  table_.tableInfo().setType("ApplyTable");
  originaltable_ = table_;

  setup();
}

BaselineTable::BaselineTable(const std::string &name)
{
  table_ = Table(name, Table::Update);
  attachBaseColumns();
  originaltable_ = table_;
  attachOptionalColumns();
}

BaselineTable::~BaselineTable()
{
}

void BaselineTable::attach()
{
  attachBaseColumns();
  attachOptionalColumns();
}

void BaselineTable::attachBaseColumns()
{
  scanCol_.attach(table_, "SCANNO");
  beamCol_.attach(table_, "BEAMNO");
  antCol_.attach(table_, "ANTNO");
  ifCol_.attach(table_, "IFNO");
  timeCol_.attach(table_, "TIME");
  timeMeasCol_.attach(table_, "TIME");
  freqidCol_.attach(table_, "FREQ_ID");
}
void BaselineTable::setup()
{
  table_.addColumn(ArrayColumnDesc<bool>("APPLY"));
  table_.addColumn(ArrayColumnDesc<unsigned int>("FUNC_TYPE"));
  table_.addColumn(ArrayColumnDesc<int>("FUNC_PARAM"));
  table_.addColumn(ArrayColumnDesc<float>("FUNC_FPARAM"));
  table_.addColumn(ArrayColumnDesc<unsigned int>("MASKLIST"));
  table_.addColumn(ArrayColumnDesc<float>("RESULT"));
  table_.addColumn(ArrayColumnDesc<float>("RMS"));
  table_.addColumn(ScalarColumnDesc<unsigned int>("NCHAN"));
  table_.addColumn(ArrayColumnDesc<float>("CLIP_THRESHOLD"));
  table_.addColumn(ArrayColumnDesc<unsigned int>("CLIP_ITERATION"));
  table_.addColumn(ArrayColumnDesc<bool>("USE_LF"));
  table_.addColumn(ArrayColumnDesc<float>("LF_THRESHOLD"));
  table_.addColumn(ArrayColumnDesc<unsigned int>("LF_AVERAGE"));
  table_.addColumn(ArrayColumnDesc<unsigned int>("LF_EDGE"));

  table_.rwKeywordSet().define("ApplyType", "BASELINE");

  attachOptionalColumns();
}

void BaselineTable::attachOptionalColumns()
{
  applyCol_.attach(table_, "APPLY");
  ftypeCol_.attach(table_, "FUNC_TYPE");
  fparCol_.attach(table_, "FUNC_PARAM");
  ffparCol_.attach(table_, "FUNC_FPARAM");
  maskCol_.attach(table_, "MASKLIST");
  resCol_.attach(table_, "RESULT");
  rmsCol_.attach(table_, "RMS");
  nchanCol_.attach(table_, "NCHAN");
  cthresCol_.attach(table_, "CLIP_THRESHOLD");
  citerCol_.attach(table_, "CLIP_ITERATION");
  uselfCol_.attach(table_, "USE_LF");
  lfthresCol_.attach(table_, "LF_THRESHOLD");
  lfavgCol_.attach(table_, "LF_AVERAGE");
  lfedgeCol_.attach(table_, "LF_EDGE");

  ftypeCol_.rwKeywordSet().define("Polynomial",   BaselineType_kPolynomial);
  ftypeCol_.rwKeywordSet().define("Chebyshev",    BaselineType_kChebyshev);
  ftypeCol_.rwKeywordSet().define("Cubic Spline", BaselineType_kCubicSpline);
  ftypeCol_.rwKeywordSet().define("Sinusoid",     BaselineType_kSinusoid);
}

void BaselineTable::save(const std::string &filename)
{
  std::string inname(filename);
  Path path(inname);
  inname = path.expandedName();
  table_.deepCopy(inname, Table::New);
}

bool BaselineTable::getApply(unsigned int irow, unsigned int ipol) const
{
  Vector<bool> apply = applyCol_.get(irow);
  return static_cast<bool>(apply[ipol]);
}

std::vector<bool> BaselineTable::getMask(unsigned int irow, unsigned int ipol)
{
  unsigned int nchan = nchanCol_.get(irow);
  Matrix<unsigned int> masklist = maskCol_.get(irow);
  return getMaskFromMaskList(nchan, masklist.row(ipol));
}

uint BaselineTable::getBaselineType(unsigned int irow, unsigned int ipol) const
{
  Vector<unsigned int> ftype = ftypeCol_.get(irow);
  return static_cast<uint>(ftype[ipol]);
}

int BaselineTable::getFPar(unsigned int irow, unsigned int ipol, unsigned int bltype) const
{
  auto fpar = fparCol_.get(irow);  // Get the stored data

  assert(fpar.ndim() == 1 || fpar.ndim() == 2);
  if (fpar.ndim() == 2) {  // If it is a matrix
    Matrix<int> fpar_data = fpar;

    if (bltype == BaselineType_kSinusoid)
      return static_cast<int>(max(fpar_data.row(ipol)));
    
    auto res = static_cast<int>(fpar_data.row(ipol)[0]);
    return res;
  } 
  else {  // If it is a vector
    Vector<int> fpar_data = fpar;
    return static_cast<int>(fpar_data[ipol]);
  }
}

std::vector<size_t> BaselineTable::getFParSinusoid(unsigned int irow, unsigned int ipol) const
{
  // To retrieve number of waves array
  Matrix<int> fparsin = fparCol_.get(irow);
  Vector<int> vector_nwave = fparsin.row(ipol);
  std::vector<size_t>preprocess(vector_nwave.begin(), vector_nwave.end());
  // Due to the use of Matrix in bltable creation, the shape must be rectangular
  // By the default initialized by 0s, therefore the following situation can occur
  // 0,0 ->[0,1,3,5,12]  0,1 ->[0,1,3,0,0]
  // Check all numbers except the first element which can be 0
  auto it = std::find(preprocess.begin() + 1, preprocess.end(), 0);

  // No 0s found return vector as it is
  if (it == preprocess.end()) return preprocess;

  // Return the subvector up to (but not including) the first 0
  return std::vector<size_t>(preprocess.begin(), it);
}

void BaselineTable::setbasedata(unsigned int irow, unsigned int scanno, unsigned int beamno, unsigned int antno, 
				unsigned int ifno, unsigned int freqid, double time)
{
  scanCol_.put(irow, scanno);
  beamCol_.put(irow, beamno);
  antCol_.put(irow, antno);
  ifCol_.put(irow, ifno);
  timeCol_.put(irow, time);
  freqidCol_.put(irow, freqid);
}

void BaselineTable::setdata(unsigned int irow, unsigned int scanno, 
			    unsigned int beamno, unsigned int antno, unsigned int ifno, 
			    unsigned int freqid, double time, 
			    Array<bool> apply, 
		            Array<unsigned int> ftype,
		            Array<int> fpar, 
		            Array<float> ffpar, 
		            Array<unsigned int> mask,
			    Array<float> res,
		            Array<float> rms, 
		            unsigned int nchan, 
		            Array<float> cthres,
		            Array<unsigned int> citer, 
			    Array<bool> uself, 
		            Array<float> lfthres, 
		            Array<unsigned int> lfavg, 
		            Array<unsigned int> lfedge)
{
  if (irow >= (unsigned int)nrow()) {
    std::stringstream ss;
    ss << "row index out of range[irow=" << irow << "][nrow=" << nrow() << "]";
    throw AipsError(ss.str());
  }

  setbasedata(irow, scanno, beamno, antno, ifno, freqid, time);
  applyCol_.put(irow, apply);
  ftypeCol_.put(irow, ftype);
  fparCol_.put(irow, fpar);
  ffparCol_.put(irow, ffpar);
  maskCol_.put(irow, mask);
  resCol_.put(irow, res);
  rmsCol_.put(irow, rms);
  nchanCol_.put(irow, nchan);
  cthresCol_.put(irow, cthres);
  citerCol_.put(irow, citer);
  uselfCol_.put(irow, uself);
  lfthresCol_.put(irow, lfthres);
  lfavgCol_.put(irow, lfavg);
  lfedgeCol_.put(irow, lfedge);
}

void BaselineTable::appenddata(unsigned int scanno, unsigned int beamno, 
			       unsigned int antno, unsigned int ifno, 
			       unsigned int freqid, double time, 
			       Array<bool> apply, 
			       Array<unsigned int> ftype, 
			       Array<int> fpar, 
			       Array<float> ffpar, 
			       Array<unsigned int> mask,
			       Array<float> res,
			       Array<float> rms,
			       unsigned int nchan, 
			       Array<float> cthres,
			       Array<unsigned int> citer, 
			       Array<bool> uself, 
			       Array<float> lfthres, 
			       Array<unsigned int> lfavg, 
			       Array<unsigned int> lfedge)
{
  unsigned int irow = nrow();
  table_.addRow(1, true);
  setdata(irow, scanno, beamno, antno, ifno, freqid, time, 
	  apply, ftype, fpar, ffpar, mask, res, rms, 
	  nchan, cthres, citer, uself, lfthres, lfavg, lfedge);
}

void BaselineTable::appendbasedata(int scanno, int beamno, 
				   int antno, int ifno, 
				   int freqid, double time)
{
  unsigned int irow = nrow();
  table_.addRow(1, true);
  setbasedata(irow, static_cast<unsigned int>(scanno), static_cast<unsigned int>(beamno), static_cast<unsigned int>(antno), 
	      static_cast<unsigned int>(ifno), static_cast<unsigned int>(freqid), time);
}

void BaselineTable::setresult(unsigned int irow, 
			      Vector<float> res, 
			      Array<float> rms)
{
  resCol_.put(irow, res);
  rmsCol_.put(irow, rms);
}

unsigned int BaselineTable::getNChan(int irow)
{
  return nchanCol_.get(irow);
}

unsigned int BaselineTable::nchan(unsigned int ifno)
{
  unsigned int tmp = ifno;
  return tmp;
}

std::vector<bool> BaselineTable::getMaskFromMaskList(unsigned int const nchan, Vector<unsigned int> const& masklist)
{
  if (masklist.size() % 2 != 0) {
    throw(AipsError("masklist must have even number of elements."));
  }

  std::vector<bool> res((int)nchan, false);

  for (unsigned int j = 0; j < masklist.size(); j += 2) {
    for (int i = masklist[j]; i <= min((int)nchan-1, (int)masklist[j+1]); ++i) {
      res[i] = true;
    }
    if (masklist[j+1] == nchan-1) {
      break;
    }
  }

  return res;
}
}
