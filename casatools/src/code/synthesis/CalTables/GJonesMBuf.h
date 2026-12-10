//# GJonesMBuf.h: GJones calibration main table buffer
//# Copyright (C) 1996,1997,1998,2001,2002,2003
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$

#ifndef CALIBRATION_GJONESMBUF_H
#define CALIBRATION_GJONESMBUF_H

#include <casacore/measures/Measures/MFrequency.h>
#include <synthesis/CalTables/SolvableVJMBuf.h>
#include <synthesis/CalTables/GJonesMCol.h>
#include <synthesis/CalTables/GJonesTable.h>

namespace casa { //# NAMESPACE CASA - BEGIN

// <summary> 
// GJonesPolyMBuf: GJonesPoly calibration main table buffer
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//<li><linkto class="CalMainBuffer">CalMainBuffer</linkto> module
//<li><linkto class="SolvableVisJonesMBuf">SolvableVisJonesMBuf</linkto> module
//<li><linkto class="GJonesMBuf">GJonesMBuf</linkto> module
// </prerequisite>
//
// <etymology>
// From "GJonesPoly matrix", "cal main table" and "buffer"
// </etymology>
//
// <synopsis>
// The GJonesPolyMBuf class holds a buffer, optionally connected to a 
// GJonesPoly calibration main table iterator (of base type CalIterBase). 
// The GJonesPoly matrix contains electronic gains expressed as
// polynomials over time.
// </synopsis>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate GJonesPoly calibration main table data buffers.
// </motivation>
//
// <todo asof="01/08/01">
// (i) Deal with non-standard columns.
// </todo>

class GJonesPolyMBuf : public GJonesMBuf
{
 public:
  // Default constructor. No connection to an underlying
  // calibration table iterator in this case.
  GJonesPolyMBuf();

  // Construct from a set of calibration buffer indices and
  // their specified values. Non-index columns will be set 
  // to default values, and there is no connection to an 
  // underlying calibration table iterator in this case.
  GJonesPolyMBuf (const casacore::Vector<int>& calIndices, 
		  const casacore::Block<casacore::Vector<int> >& indexValues);

  // Construct from a calibration table iterator. The calibration
  // buffer will remain synchronized with the iterator.
  GJonesPolyMBuf (CalIterBase& calIter);

  // Invalidate the current calibration buffer. This signals 
  // that a re-read is required as the iterator has advanced
  virtual void invalidate();

  // Write the current buffer at the end of a specified cal table
  virtual int append (CalTable& calTable);

  // Maximum number of rows in the calibration buffer
  virtual int nRow();

  // Update the parametrized solution in each of a set of buffer rows
  virtual bool fillMatchingRows (const casacore::Vector<int>& matchingRows,
				 const casacore::String& sFreqGrpName,
				 const casacore::String& sPolyType, 
				 const casacore::String& sPolyMode,
				 const casacore::Complex& sScaleFactor,
				 const int& sNPolyAmp, const int& sNPolyPhase, 
				 const casacore::Vector<double>& sPolyCoeffAmp,
				 const casacore::Vector<double>& sPolyCoeffPhase,
				 const casacore::String& sPhaseUnits, 
				 const casacore::MFrequency& sRefFreq, 
				 const int& sRefAnt);

  // casacore::Data field accessors
  virtual casacore::Vector<casacore::String>& polyType();
  virtual casacore::Vector<casacore::String>& polyMode();
  virtual casacore::Vector<casacore::Complex>& scaleFactor();
  virtual casacore::Vector<int>& nPolyAmp();
  virtual casacore::Vector<int>& nPolyPhase();
  virtual casacore::Array<double>& polyCoeffAmp();
  virtual casacore::Array<double>& polyCoeffPhase();
  virtual casacore::Vector<casacore::String>& phaseUnits();

 protected:
  // Factory method to create a columns accessor object of the 
  // appropriate type
  virtual GJonesPolyMCol* newCalMainCol (CalTable& calTable) {
    return new GJonesPolyMCol(dynamic_cast<GJonesPolyTable&>(calTable));};
  
  // Access to the columns accessor object
  virtual GJonesPolyMCol* calMainCol() 
    {return dynamic_cast<GJonesPolyMCol*>(CalMainBuffer::calMainCol());};

  // <group>
  // Fill the GJonesPoly cal buffer attribute columns in an empty 
  // cal buffer, to extend the inherited method fillAttributes. The
  // cal indices, specified as enums from class MSCalEnums, are excluded
  // as non-attribute columns.
  //
  // Use a visibility buffer to define the attribute values (NYI)
  virtual void fillAttributes(const casacore::Vector<int>& /*calIndices*/,
			      const VisBuffer& /*vb*/) {};
  //
  // Set default attribute values
  virtual void fillAttributes(const casacore::Vector<int>& calIndices);
  // </group>

 private:
  // Buffer fields
  casacore::Vector<casacore::String> polyType_p;
  casacore::Vector<casacore::String> polyMode_p;
  casacore::Vector<casacore::Complex> scaleFactor_p;
  casacore::Vector<int> nPolyAmp_p;
  casacore::Vector<int> nPolyPhase_p;
  casacore::Array<double> polyCoeffAmp_p;
  casacore::Array<double> polyCoeffPhase_p;
  casacore::Vector<casacore::String> phaseUnits_p;

  // Buffer field status flags
  bool polyTypeOK_p;
  bool polyModeOK_p;
  bool scaleFactorOK_p;
  bool nPolyAmpOK_p;
  bool nPolyPhaseOK_p;
  bool polyCoeffAmpOK_p;
  bool polyCoeffPhaseOK_p;
  bool phaseUnitsOK_p;
};

// <summary> 
// GJonesSplineMBuf: GJonesSpline calibration main table buffer
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//<li><linkto class="CalMainBuffer">CalMainBuffer</linkto> module
//<li><linkto class="SolvableVisJonesMBuf">SolvableVisJonesMBuf</linkto> module
//<li><linkto class="GJonesMBuf">GJonesMBuf</linkto> module
//<li><linkto class="GJonesPolyMBuf">GJonesPolyMBuf</linkto> module
// </prerequisite>
//
// <etymology>
// From "GJonesSpline matrix", "cal main table" and "buffer"
// </etymology>
//
// <synopsis>
// The GJonesSplineMBuf class holds a buffer, optionally connected to a 
// GJonesSpline calibration main table iterator (of base type CalIterBase). 
// The GJonesSpline matrix contains electronic gain terms expressed as
// as spline polynomials over time.
// </synopsis>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate GJonesSpline calibration main table data buffers.
// </motivation>
//
// <todo asof="01/08/01">
// (i) Deal with non-standard columns.
// </todo>

class GJonesSplineMBuf : public GJonesPolyMBuf
{
 public:
  // Default constructor. No connection to an underlying
  // calibration table iterator in this case.
  GJonesSplineMBuf();

  // Construct from a set of calibration buffer indices and
  // their specified values. Non-index columns will be set 
  // to default values, and there is no connection to an 
  // underlying calibration table iterator in this case.
  GJonesSplineMBuf (const casacore::Vector<int>& calIndices, 
		    const casacore::Block<casacore::Vector<int> >& indexValues);

  // Construct from a calibration table iterator. The calibration
  // buffer will remain synchronized with the iterator.
  GJonesSplineMBuf (CalIterBase& calIter);

  // Invalidate the current calibration buffer. This signals 
  // that a re-read is required as the iterator has advanced
  virtual void invalidate();

  // Write the current buffer at the end of a specified cal table
  virtual int append (CalTable& calTable);

  // Maximum number of rows in the calibration buffer
  virtual int nRow();

  // Update the parametrized solution in each of a set of buffer rows
  virtual bool fillMatchingRows (const casacore::Vector<int>& matchingRows,
				 const casacore::String& sFreqGrpName,
				 const casacore::String& sPolyType, 
				 const casacore::String& sPolyMode,
				 const casacore::Complex& sScaleFactor,
				 const int& sNPolyAmp, const int& sNPolyPhase, 
				 const casacore::Vector<double>& sPolyCoeffAmp,
				 const casacore::Vector<double>& sPolyCoeffPhase,
				 const casacore::String& sPhaseUnits, 
				 const int& sNKnotsAmp, 
				 const int& sNKnotsPhase,
				 const casacore::Vector<double>& sSplineKnotsAmp,
				 const casacore::Vector<double>& sSplineKnotsPhase,
				 const casacore::MFrequency& sRefFreq, 
				 const int& sRefAnt);

  // casacore::Data field accessors
  virtual casacore::Vector<int>& nKnotsAmp();
  virtual casacore::Vector<int>& nKnotsPhase();
  virtual casacore::Array<double>& splineKnotsAmp();
  virtual casacore::Array<double>& splineKnotsPhase();

 protected:
  // Factory method to create a columns accessor object of the 
  // appropriate type
  virtual GJonesSplineMCol* newCalMainCol (CalTable& calTable) {
    return new GJonesSplineMCol(dynamic_cast<GJonesSplineTable&>(calTable));};
  
  // Access to the columns accessor object
  virtual GJonesSplineMCol* calMainCol() 
    {return dynamic_cast<GJonesSplineMCol*>(CalMainBuffer::calMainCol());};

  // <group>
  // Fill the GJonesSpline cal buffer attribute columns in an empty 
  // cal buffer, to extend the inherited method fillAttributes. The
  // cal indices, specified as enums from class MSCalEnums, are excluded
  // as non-attribute columns.
  //
  // Use a visibility buffer to define the attribute values (NYI)
  virtual void fillAttributes(const casacore::Vector<int>& /*calIndices*/,
			      const VisBuffer& /*vb*/) {};
  //
  // Set default attribute values
  virtual void fillAttributes(const casacore::Vector<int>& calIndices);
  // </group>

    private:
  // Buffer fields
  casacore::Vector<int> nKnotsAmp_p;
  casacore::Vector<int> nKnotsPhase_p;
  casacore::Array<double> splineKnotsAmp_p;
  casacore::Array<double> splineKnotsPhase_p;

  // Buffer field status flags
  bool nKnotsAmpOK_p;
  bool nKnotsPhaseOK_p;
  bool splineKnotsAmpOK_p;
  bool splineKnotsPhaseOK_p;
};


} //# NAMESPACE CASA - END

#endif
   
  



