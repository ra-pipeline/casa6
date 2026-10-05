//# AspMatrixCleaner.h: Minor Cycle for Asp deconvolution
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//#
//# $Id: AspMatrixCleaner.h Genie H. 2020-04-06 <mhsieh@nrao.edu $

#include <synthesis/ImagerObjects/CleanComponentTable.h>
#include <casacore/tables/Tables/SetupNewTab.h>
#include <casacore/tables/Tables/ScaColDesc.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/casa/OS/File.h>
#include <cmath>
using namespace casacore;
namespace casa {
CleanComponentTable::CleanComponentTable(const String& path, const String& algorithm,
                                         const IPosition& shape,
                                         const CoordinateSystem& coordinates)
  : algorithm_(algorithm), shape_(shape) {
  if (File(path).exists())
    throw AipsError("componenttable output already exists; choose a new path: "+path);
  const bool wavelet=algorithm=="waveletmultiscale";
  TableDesc desc("", "1", TableDesc::Scratch);
  for (const auto name:{"AMPLITUDE","SIGMA_PIX","NATIVE_AMPLITUDE","NATIVE_SCALE_PIX","INTEGRATED_FLUX"})
    desc.addColumn(ScalarColumnDesc<Double>(name));
  for (const auto name:{"X_PIX","Y_PIX","CHANNEL_INDEX","POLARIZATION_INDEX"})
    desc.addColumn(ScalarColumnDesc<Int>(name));
  if (wavelet) {
    desc.addColumn(ScalarColumnDesc<String>("KERNEL_FAMILY"));
    desc.addColumn(ScalarColumnDesc<Double>("SCALE_PIX"));
    desc.addColumn(ScalarColumnDesc<Double>("NEXT_SCALE_PIX"));
    desc.addColumn(ScalarColumnDesc<Bool>("LOW_PASS"));
    for (const auto name:{"X_MIN","Y_MIN","X_MAX","Y_MAX"})
      desc.addColumn(ScalarColumnDesc<Int>(name));
  }
  SetupNewTable setup(path,desc,Table::NewNoReplace);
  table_=Table(setup,0);
  auto& keys=table_.rwKeywordSet();
  keys.define("FORMAT_VERSION",wavelet ? 2 : 1);
  keys.define("PIXEL_ORIGIN",0);
  keys.define("AMPLITUDE_NORMALIZATION",String(wavelet ? "WAVELET_NATIVE" : "ASP_GAUSSIAN_1D"));
  keys.define("SOURCE_ALGORITHM",algorithm);
  keys.define("COMPONENT_SCOPE",String("Applied increments in this imaging run; excludes pre-existing model"));
  keys.define("SEED_CONVERSION",String(wavelet ? "Native kernel coefficients; DoG clipped, DoB/Meyer periodic" : "Flux-matched Gaussian; MS sigma from radial second moment; point sigma initialized to 1 pixel"));
  Vector<Int> xy(2);xy[0]=shape[0];xy[1]=shape[1];keys.define("IMAGE_SHAPE",xy);
  keys.define("FULL_IMAGE_SHAPE",shape.asVector());
  Record saved;coordinates.save(saved,"coordsys");
  keys.defineRecord("COORDINATE_SYSTEM",saved.asRecord("coordsys"));
  table_.flush();
}
void CleanComponentTable::append(const std::vector<CleanComponent>& components,
                                  Int channel, Int polarization) {
  const auto first=table_.nrow();
  table_.addRow(components.size());
  ScalarColumn<Double> amplitude(table_,"AMPLITUDE"), sigma(table_,"SIGMA_PIX");
  ScalarColumn<Double> nativeAmp(table_,"NATIVE_AMPLITUDE"), nativeScale(table_,"NATIVE_SCALE_PIX");
  ScalarColumn<Double> flux(table_,"INTEGRATED_FLUX");
  ScalarColumn<Int> x(table_,"X_PIX"),y(table_,"Y_PIX");
  ScalarColumn<Int> chan(table_,"CHANNEL_INDEX"),pol(table_,"POLARIZATION_INDEX");
  for (size_t j=0;j<components.size();++j) {
    const auto& c=components[j];
    if (algorithm_=="waveletmultiscale") {
      const auto row=first+j;
      amplitude.put(row,c.amplitude);sigma.put(row,0.0);
      nativeAmp.put(row,c.amplitude);nativeScale.put(row,c.scale);
      // Informational applied flux only; never use it to recover a band coefficient.
      flux.put(row,c.flux);
      x.put(row,c.position[0]);y.put(row,c.position[1]);
      chan.put(row,channel);pol.put(row,polarization);
      ScalarColumn<String>(table_,"KERNEL_FAMILY").put(row,c.family);
      ScalarColumn<Double>(table_,"SCALE_PIX").put(row,c.scale);
      ScalarColumn<Double>(table_,"NEXT_SCALE_PIX").put(row,c.nextScale);
      ScalarColumn<Bool>(table_,"LOW_PASS").put(row,c.lowPass);
      ScalarColumn<Int>(table_,"X_MIN").put(row,c.lower[0]);
      ScalarColumn<Int>(table_,"Y_MIN").put(row,c.lower[1]);
      ScalarColumn<Int>(table_,"X_MAX").put(row,c.upper[0]);
      ScalarColumn<Int>(table_,"Y_MAX").put(row,c.upper[1]);
      continue;
    }
    const double width=algorithm_=="asp" ? c.scale : c.momentSigma;
    const double seedWidth=width>0 ? width : 1.0;
    // Separable Gaussian sum on this finite image, including clipped edge atoms.
    double sx=0,sy=0;
    for (Int i=0;i<shape_[0];++i) sx+=std::exp(-0.5*std::pow((i-c.position[0])/seedWidth,2));
    for (Int i=0;i<shape_[1];++i) sy+=std::exp(-0.5*std::pow((i-c.position[1])/seedWidth,2));
    const double volume=sx*sy/(std::sqrt(2*std::acos(-1.))*seedWidth);
    const auto row=first+j;
    amplitude.put(row,c.flux/volume);sigma.put(row,width);
    nativeAmp.put(row,c.amplitude);nativeScale.put(row,c.scale);flux.put(row,c.flux);
    x.put(row,c.position[0]);y.put(row,c.position[1]);
    chan.put(row,channel);pol.put(row,polarization);
  }
  table_.flush();
}
}
