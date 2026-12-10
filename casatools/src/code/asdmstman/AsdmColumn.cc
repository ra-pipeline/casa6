//# AsdmColumn.cc: A column in the ASDM Storage Manager
//# Copyright (C) 2012
//# Associated Universities, Inc. Washington DC, USA.
//# (c) European Southern Observatory, 2012
//# Copyright by ESO (in the framework of the ALMA collaboration)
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
//# You should have receied a copy of the GNU Library General Public License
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
//# $Id: AsdmColumn.cc 19324 2011-11-21 07:29:55Z diepen $

#include <asdmstman/AsdmColumn.h>
#include <casacore/casa/Arrays/Array.h>

using namespace casacore;
using namespace casa;

using namespace casacore;
namespace casa {

  AsdmColumn::~AsdmColumn()
  {}
  bool AsdmColumn::isWritable() const
  {
    // We return true even though the column is not writable. If an actual write is done,
    // an exception will be thrown. This ensures that the AsdmStMan will work with MSMainColumns.
    // The alternative solutions would cause too much code duplication.
    return true;
  }
  void AsdmColumn::setShapeColumn (const IPosition&)
  {}
  void AsdmColumn::prepareCol()
  {}


  AsdmDataColumn::~AsdmDataColumn()
  {}
  IPosition AsdmDataColumn::shape (unsigned int rownr)
  {
    return itsParent->getShape (rownr);
  }
  void AsdmDataColumn::getArrayComplexV (unsigned int rownr, Array<Complex>* dataPtr)
  {
    bool deleteIt;
    Complex* data = dataPtr->getStorage(deleteIt);
    itsParent->getData (rownr, data);
    dataPtr->putStorage (data, deleteIt);
  }

  void AsdmDataColumn::getSliceComplexV (unsigned int rowNumber, const Slicer & slicer,
                                         Array<casacore::Complex> * destination)
  {
     // Create an array to hold the entire table cell.

    Array<Complex> entireCell (shape (rowNumber));

    // Load the entire cell into an array

    bool deleteIt;
    Complex * entireCellData = entireCell.getStorage(deleteIt); // get pointer to storage

    itsParent->getData (rowNumber, entireCellData); // fill storage with data

    entireCell.putStorage (entireCellData, deleteIt); // "return" storage

    // Transfer the data specified by the slicer into the destination array.

    destination->assign (entireCell (slicer));
  }

  AsdmFloatDataColumn::~AsdmFloatDataColumn()
  {}
  IPosition AsdmFloatDataColumn::shape (unsigned int rownr)
  {
    return itsParent->getShape (rownr);
  }
  void AsdmFloatDataColumn::getArrayfloatV (unsigned int rownr, Array<float>* dataPtr)
  {
    bool deleteIt;
    float* data = dataPtr->getStorage(deleteIt);
    itsParent->getData (rownr, data);
    dataPtr->putStorage (data, deleteIt);
  }

  void AsdmFloatDataColumn::getSlicefloatV (unsigned int rowNumber, const Slicer & slicer,
					    Array<float> * destination)
  {
     // Create an array to hold the entire table cell.

    Array<float> entireCell (shape (rowNumber));

    // Load the entire cell into an array

    bool deleteIt;
    float * entireCellData = entireCell.getStorage(deleteIt); // get pointer to storage

    itsParent->getData (rowNumber, entireCellData); // fill storage with data

    entireCell.putStorage (entireCellData, deleteIt); // "return" storage

    // Transfer the data specified by the slicer into the destination array.

    destination->assign (entireCell (slicer));
  }




  AsdmFlagColumn::~AsdmFlagColumn()
  {}
  IPosition AsdmFlagColumn::shape (unsigned int rownr)
  {
    return itsParent->getShape (rownr);
  }
  void AsdmFlagColumn::getArrayBoolV (unsigned int, Array<bool>* dataPtr)
  {
    *dataPtr = false;
  }

  void AsdmFlagColumn::getSliceBoolV (unsigned int /*rowNumber*/, const Slicer & /* slicer */,
                                       Array<bool> * destination)
  {
    * destination = false;
  }


  AsdmWeightColumn::~AsdmWeightColumn()
  {}
  IPosition AsdmWeightColumn::shape (unsigned int rownr)
  {
    return IPosition(1, itsParent->getShape(rownr)[0]);
  }
  void AsdmWeightColumn::getArrayfloatV (unsigned int, Array<float>* dataPtr)
  {
    *dataPtr = float(1);
  }
    void AsdmWeightColumn::getSlicefloatV (unsigned int /*rowNumber*/, const Slicer & /* slicer */,
                                         Array<float> * destination)
  {
    * destination = 1.0f;
  }


  AsdmSigmaColumn::~AsdmSigmaColumn()
  {}
  IPosition AsdmSigmaColumn::shape (unsigned int rownr)
  {
    return IPosition(1, itsParent->getShape(rownr)[0]);
  }
  void AsdmSigmaColumn::getArrayfloatV (unsigned int, Array<float>* dataPtr)
  {
    *dataPtr = float(1);
  }

  void AsdmSigmaColumn::getSlicefloatV (unsigned int /*rowNumber*/, const Slicer & /* slicer */,
                                        Array<float> * destination)
  {
    * destination = 1.0f;
  }


} //# end namespace
