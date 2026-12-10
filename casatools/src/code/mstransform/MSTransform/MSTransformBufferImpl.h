//# MSTransformBufferImpl.h: This file contains the interface definition of the MSTransformBufferImpl.h class.
//#
//#  CASA - Common Astronomy Software Applications (http://casa.nrao.edu/)
//#  Copyright (C) Associated Universities, Inc. Washington DC, USA 2011, All rights reserved.
//#  Copyright (C) European Southern Observatory, 2011, All rights reserved.
//#
//#  This library is free software; you can redistribute it and/or
//#  modify it under the terms of the GNU Lesser General Public
//#  License as published by the Free software Foundation; either
//#  version 2.1 of the License, or (at your option) any later version.
//#
//#  This library is distributed in the hope that it will be useful,
//#  but WITHOUT ANY WARRANTY, without even the implied warranty of
//#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
//#  Lesser General Public License for more details.
//#
//#  You should have received a copy of the GNU Lesser General Public
//#  License along with this library; if not, write to the Free Software
//#  Foundation, Inc., 59 Temple Place, Suite 330, Boston,
//#  MA 02111-1307  USA
//# $Id: $

#ifndef MSTransformBufferImpl_H_
#define MSTransformBufferImpl_H_

// Where VisBufferImpl2 interface is defined
#include <msvis/MSVis/VisBufferImpl2.h>

// Class containing the actual transformation logic
#include <mstransform/MSTransform/MSTransformManager.h>

namespace casa {

class DataCubeHolderBase
{

public:

	DataCubeHolderBase() {}
	virtual ~DataCubeHolderBase() {}
	virtual void setMatrixIndex(unsigned int matrixIndex) = 0;
	virtual void setVectorIndex(unsigned int vectorIndex) = 0;
	unsigned int getMatrixIndex() {return matrixIndex_p;}
	unsigned int getVectorIndex() {return vectorIndex_p;}
	casacore::IPosition & getMatrixShape() {return matrixShape_p;}
	casacore::IPosition & getVectorShape() {return vectorShape_p;}

protected:

	unsigned int matrixIndex_p;
	unsigned int vectorIndex_p;
	casacore::IPosition matrixShape_p;
	casacore::IPosition vectorShape_p;
};

template <class T> class DataCubeHolder : public DataCubeHolderBase
{

public:

	DataCubeHolder(casacore::Cube<T> &dataCube) {cube_p.reference(dataCube);}
	~DataCubeHolder() {}

	casacore::Matrix<T> & getMatrix() {return matrix_p;}
	casacore::Vector<T> & getVector() {return vector_p;}

	void setMatrixIndex(unsigned int matrixIndex)
	{
		matrix_p.resize(); // Resize to 0 to avoid shape conformance problems
		matrixIndex_p = matrixIndex;
		matrix_p.reference(cube_p.xyPlane(matrixIndex));
		matrixShape_p = matrix_p.shape();
	}

	void setVectorIndex(unsigned int vectorIndex)
	{
		vector_p.resize(); // Resize to 0 to avoid shape conformance problems
		vectorIndex_p = vectorIndex;
		vector_p.reference(matrix_p.row(vectorIndex));
		vectorShape_p = vector_p.shape();
	}

protected:

	casacore::Cube<T> cube_p;
	casacore::Matrix<T> matrix_p;
	casacore::Vector<T> vector_p;
};

class DataCubeMap
{

public:

	DataCubeMap() {dataCubeMap_p.clear();}
	~DataCubeMap() {dataCubeMap_p.clear();}

	void add(casacore::MS::PredefinedColumns key,DataCubeHolderBase* dataCubeHolder){dataCubeMap_p[key] = dataCubeHolder;}

	void setWindowShape(casacore::IPosition windowShape) {windowShape_p = windowShape;}
	casacore::IPosition & getWindowShape() {return windowShape_p;}

	template <class T> casacore::Vector<T> & getVector(casacore::MS::PredefinedColumns key)
	{
		DataCubeHolder<T> *flagCubeHolder = static_cast< DataCubeHolder<T>* >(dataCubeMap_p[key]);
		return flagCubeHolder->getVector();
	}

	template <class T> casacore::Matrix<T> & getMatrix(casacore::MS::PredefinedColumns key)
	{
		DataCubeHolder<T> *flagCubeHolder = static_cast< DataCubeHolder<T>* >(dataCubeMap_p[key]);
		return flagCubeHolder->getVector();
	}

	void setMatrixIndex(unsigned int rowIndex)
	{
		for (dataCubeMapIter_p = dataCubeMap_p.begin();dataCubeMapIter_p!= dataCubeMap_p.end();dataCubeMapIter_p++)
		{
			dataCubeMapIter_p->second->setMatrixIndex(rowIndex);
		}
	}

	void setVectorIndex(unsigned int vectorIndex)
	{
		for (dataCubeMapIter_p = dataCubeMap_p.begin();dataCubeMapIter_p!= dataCubeMap_p.end();dataCubeMapIter_p++)
		{
			dataCubeMapIter_p->second->setVectorIndex(vectorIndex);
		}
	}

	casacore::IPosition & getMatrixShape()
	{
		return dataCubeMap_p.begin()->second->getMatrixShape();
	}

	casacore::IPosition & getVectorShape()
	{
		return dataCubeMap_p.begin()->second->getVectorShape();
	}


protected:

	casacore::IPosition windowShape_p;
	std::map<casacore::MS::PredefinedColumns, DataCubeHolderBase*> dataCubeMap_p;
	std::map<casacore::MS::PredefinedColumns, DataCubeHolderBase*>::iterator dataCubeMapIter_p;
};

typedef void (casa::MSTransformBufferImpl::*TransformFunction)(	vi::VisBuffer2 *vb,
																DataCubeMap &inputDataMap,
																DataCubeMap &outputDataMap) const;

typedef void (casa::MSTransformBufferImpl::*TransformKernel)(	vi::VisBuffer2 *vb,
																DataCubeMap &inputDataMap,
																DataCubeMap &outputDataMap,
																casacore::IPosition &inputPos,
																casacore::IPosition &outputPos,
																casacore::IPosition &kernelShape) const;

typedef void (casa::MSTransformBufferImpl::*TransformKernel1D)(	vi::VisBuffer2 *vb,
																DataCubeMap &inputDataMap,
																DataCubeMap &outputDataMap,
																unsigned int &inputPos,
																unsigned int &outputPos,
																unsigned int &kernelSize) const;

class MSTransformBufferImpl : public vi::VisBufferImpl2
{

public:

	MSTransformBufferImpl(MSTransformManager *manager);
	~MSTransformBufferImpl() {};

	void resetState();
	void setRowIdOffset(unsigned int rowOffset) {rowIdOffset_p = rowOffset;}
	void shiftRowIdOffset(int nRows) {rowIdOffset_p += nRows;}

	void generateWeights() const;

	// Re-indexable Vectors
    const casacore::Vector<int> & dataDescriptionIds () const; // [nR]
    const casacore::Vector<int> & spectralWindows () const; // [nR]
    const casacore::Vector<int> & observationId () const; // [nR]
    const casacore::Vector<int> & arrayId () const; // [nR]
    const casacore::Vector<int> & fieldId () const; // [nR]
    const casacore::Vector<int> & stateId () const; // [nR]
    const casacore::Vector<int> & antenna1 () const; // [nR]
    const casacore::Vector<int> & antenna2 () const; // [nR]

	// Not-Re-indexable Vectors
    const casacore::Vector<int> & scan () const; // [nR]
    const casacore::Vector<int> & processorId () const; // [nR]
    const casacore::Vector<int> & feed1 () const; // [nR]
    const casacore::Vector<int> & feed2 () const; // [nR]
    const casacore::Vector<double> & time () const; // [nR]
    const casacore::Vector<double> & timeCentroid () const; // [nR]
    const casacore::Vector<double> & timeInterval () const; // [nR]

    // Average-able vectors
    const casacore::Vector<double> & exposure () const; // [nR]
    const casacore::Vector<bool> & flagRow () const; // [nR]

    const casacore::Matrix<double> & uvw () const; // [3,nR]
    const casacore::Matrix<float> & weight () const; // [nC, nR]
    const casacore::Matrix<float> & sigma () const; // [nC, nR]
    const casacore::Cube<bool> & flagCube () const; // [nC,nF,nR]
    const casacore::Cube<casacore::Complex> & visCube () const; // [nC,nF,nR]
    const casacore::Cube<casacore::Complex> & visCubeCorrected () const; // [nC,nF,nR]
    const casacore::Cube<casacore::Complex> & visCubeModel () const; // [nC,nF,nR]
    const casacore::Cube<float> & visCubeFloat () const; // [nC,nF,nR]
    const casacore::Cube<float> & weightSpectrum () const; // [nC,nF,nR]
    const casacore::Cube<float> & sigmaSpectrum () const; // [nC,nF,nR]
    const casacore::Array<bool> & flagCategory () const; // [nC,nF,nCategories,nR]

	casacore::IPosition getShape () const;
	casacore::rownr_t nRows () const;
	int nChannels () const;
	int nCorrelations () const;
	int nAntennas () const;

	// For plotms
    const casacore::Vector<float> & feedPa (double time) const; // [nA]
    float parang0(double time) const;
    const casacore::Vector<float> & parang(double time) const; // [nA]
    casacore::MDirection azel0(double time) const;
    const casacore::Vector<casacore::MDirection> & azel(double time) const; // [nA]
    double hourang(double time) const;
    const casacore::Vector<casacore::MDirection> & direction1() const; // ??

    casacore::Vector<int> getCorrelationTypes () const;
    const casacore::Vector<int> & correlationTypes () const;
    casacore::Vector<casacore::Stokes::StokesTypes> getCorrelationTypesDefined () const;
    casacore::Vector<casacore::Stokes::StokesTypes> getCorrelationTypesSelected () const;

    double getFrequency (int rowInBuffer, int frequencyIndex, int frame = FrameNotSpecified) const;
    const casacore::Vector<double> & getFrequencies (int rowInBuffer,int frame = FrameNotSpecified) const;
    int getChannelNumber (int rowInBuffer, int frequencyIndex) const;
    const casacore::Vector<int> & getChannelNumbers (int rowInBuffer) const;
    casacore::Vector<int> getChannelNumbersSelected (int outputChannelIndex) const;

    const casacore::Vector<casacore::rownr_t> & rowIds () const;

    // Rotate visibility phase for given vector (dim = nrow of vb) of phases (metres)
    void phaseCenterShift(const casacore::Vector<double>& phase);
    // Rotate visibility phase for phase center offsets (arcsecs)
    void phaseCenterShift(double dx, double dy);

    const casacore::MDirection& phaseCenter () const;
    const casacore::MFrequency::Types & freqRefFrameType () const;

protected:

    casacore::MFrequency::Convert generateFreqRefTranEngine (double time,int outputRefFrame,bool toObservedFrame) const;

    void transformDataCube(	vi::VisBuffer2 *vb,
    						DataCubeMap &inputDataCubeMap,
    						DataCubeMap &outputDataCubeMap,
    						TransformFunction funcPointer) const;

    void channelAverage(	vi::VisBuffer2 *vb,
    						DataCubeMap &inputDataCubeMap,
    						DataCubeMap &outputDataCubeMap) const;

    void decimationWindow(	vi::VisBuffer2 *vb,
    						DataCubeMap &inputDataCubeMap,
    						DataCubeMap &outputDataCubeMap,
    						TransformKernel1D kernelPointer) const;

    void flagAverageKernel(	vi::VisBuffer2 *vb,
    						DataCubeMap &inputDataCubeMap,
    						DataCubeMap &outputDataCubeMap,
    						unsigned int &inputPos,
    						unsigned int &outputPos,
    						unsigned int &kernelSize) const;

private:

	MSTransformManager *manager_p;
	casacore::ArrayColumn<double> spwFrequencies_p;
	map<unsigned int,unsigned int> inputOutputSPWIndexMap_p;
	unsigned int rowIdOffset_p;

	// OTF frequency transformation
	casacore::MDirection phaseCenter_p;
	casacore::MPosition observatoryPosition_p;
	casacore::ArrayMeasColumn<casacore::MFrequency> spwRefRame_p;

	// Phase shifting
	bool applyPhaseShifting_p;
	double dx_p, dy_p;

	// NONE datacol handling
	bool noneDataCol_p;

	mutable casacore::Vector<int> observationId_p;
	mutable casacore::Vector<int> arrayId_p;
	mutable casacore::Vector<int> scan_p;
	mutable casacore::Vector<int> stateId_p;
	mutable casacore::Vector<int> fieldId_p;
	mutable casacore::Vector<int> dataDescriptionIds_p;
	mutable casacore::Vector<int> spectralWindows_p;
	mutable casacore::Vector<int> processorId_p;
	mutable casacore::Vector<int> antenna1_p;
	mutable casacore::Vector<int> antenna2_p;
	mutable casacore::Vector<int> feed1_p;
	mutable casacore::Vector<int> feed2_p;
	mutable casacore::Vector<bool> flagRow_p;
	mutable casacore::Vector<double> time_p;
	mutable casacore::Vector<double> timeCentroid_p;
	mutable casacore::Vector<double> timeInterval_p;
	mutable casacore::Vector<double> exposure_p;
	mutable casacore::Matrix< double> uvw_p;
	mutable casacore::Matrix<float> weight_p;
	mutable casacore::Matrix<float> sigma_p;
	mutable casacore::Cube<bool> flagCube_p;
	mutable casacore::Cube<casacore::Complex> visCube_p;
	mutable casacore::Cube<casacore::Complex> visCubeCorrected_p;
	mutable casacore::Cube<casacore::Complex> visCubeModel_p;
	mutable casacore::Cube<float> visCubeFloat_p;
	mutable casacore::Cube<float> weightSpectrum_p;
	mutable casacore::Cube<float> sigmaSpectrum_p;
	mutable casacore::Array<bool> flagCategory_p;
	mutable casacore::Vector<float> feedPa_p;
	mutable casacore::Vector<float> parang_p;
	mutable casacore::Vector<casacore::MDirection> azel_p;
	mutable casacore::Vector<double> frequencies_p;
	mutable casacore::Vector<int> channelNumbers_p;
	mutable map< int,casacore::Vector<int> > outputInputChannelMap_p;
	mutable casacore::Vector<casacore::rownr_t> rowIds_p;
	mutable casacore::IPosition shape_p;
	mutable unsigned int nRows_p;
	mutable unsigned int nChannels_p;
	mutable unsigned int nCorrelations_p;
	mutable unsigned int nAntennas_p;
	mutable casacore::MFrequency::Types freqRefFrameType_p;

	mutable bool observationIdOk_p;
	mutable bool arrayIdOk_p;
	mutable bool scanOk_p;
	mutable bool stateIdOk_p;
	mutable bool fieldIdOk_p;
	mutable bool dataDescIdOk_p;
	mutable bool spectralWindowsOk_p;
	mutable bool processorIdOk_p;
	mutable bool antenna1Ok_p;
	mutable bool antenna2Ok_p;
	mutable bool feed1Ok_p;
	mutable bool feed2Ok_p;
	mutable bool flagRowOk_p;
	mutable bool timeOk_p;
	mutable bool timeCentroidOk_p;
	mutable bool timeIntervalOk_p;
	mutable bool exposureOk_p;
	mutable bool uvwOk_p;
	mutable bool weightOk_p;
	mutable bool sigmaOk_p;
	mutable bool flagCubeOk_p;
	mutable bool visCubeOk_p;
	mutable bool visCubeCorrectedOk_p;
	mutable bool visCubeModelOk_p;
	mutable bool visCubeFloatOk_p;
	mutable bool weightSpectrumOk_p;
	mutable bool sigmaSpectrumOk_p;
	mutable bool flagCategoryOk_p;
	mutable bool feedPaOk_p;
	mutable bool parangOk_p;
	mutable bool azelOk_p;
	mutable bool frequenciesOk_p;
	mutable bool channelNumbersOk_p;
	mutable bool channelNumbersSelectedOk_p;
	mutable bool rowIdsOk_p;
	mutable bool shapeOk_p;
	mutable bool nRowsOk_p;
	mutable bool nChannelsOk_p;
	mutable bool nCorrelationsOk_p;
	mutable bool nAntennasOk_p;
	mutable bool freqRefFrameTypeOk_p;

	mutable bool observationIdTransformed_p;
	mutable bool arrayIdTransformed_p;
	mutable bool scanTransformed_p;
	mutable bool stateIdTransformed_p;
	mutable bool fieldIdTransformed_p;
	mutable bool dataDescIdTransformed_p;
	mutable bool spectralWindowsTransformed_p;
	mutable bool processorIdTransformed_p;
	mutable bool antenna1Transformed_p;
	mutable bool antenna2Transformed_p;
	mutable bool feed1Transformed_p;
	mutable bool feed2Transformed_p;
	mutable bool flagRowTransformed_p;
	mutable bool uvwTransformed_p;
	mutable bool weightTransformed_p;
	mutable bool sigmaTransformed_p;
	mutable bool timeTransformed_p;
	mutable bool timeCentroidTransformed_p;
	mutable bool timeIntervalTransformed_p;
	mutable bool exposureTransformed_p;
	mutable bool feedPaTransformed_p;
	mutable bool parangTransformed_p;
	mutable bool azelTransformed_p;
	mutable bool frequenciesTransformed_p;
	mutable bool channelNumbersTransformed_p;
	mutable bool rowIdsTransformed_p;

};

} //# NAMESPACE CASA - END


#endif /* MSTransformBufferImpl_H_ */

