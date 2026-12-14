#include <string>
#include <sstream>
//# MSTransformManager.cc: This file contains the implementation of the MSTransformManager class.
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

#include <mstransform/MSTransform/MSTransformManager.h>

#include <casacore/tables/Tables/TableUtil.h>

#include <mstransform/TVI/PolAverageTVI.h>
#include <mstransform/TVI/PointingInterpolationTVI.h>
#include <mstransform/TVI/SDAtmosphereCorrectionTVI.h>

#include <limits>

using namespace casacore;
namespace casa { //# NAMESPACE CASA - BEGIN

/////////////////////////////////////////////
////// MS Transform Framework utilities /////
/////////////////////////////////////////////
namespace MSTransformations
{
	double wtToSigma(double weight)
	{
		return weight > FLT_MIN ? 1.0 / std::sqrt (weight) : -1.0;
	}

	double sigmaToWeight(double sigma)
	{
		return sigma > FLT_MIN ? 1.0 / std::pow (sigma,2) : 0.0;
	}

	Unit Hz(std::string("Hz"));
}

/////////////////////////////////////////////
/// MSTransformManager implementation ///
/////////////////////////////////////////////

// -----------------------------------------------------------------------
// Default constructor
// -----------------------------------------------------------------------
MSTransformManager::MSTransformManager()
{
	initialize();
	return;
}


// -----------------------------------------------------------------------
// Configuration constructor
// -----------------------------------------------------------------------
MSTransformManager::MSTransformManager(Record configuration)
{
	initialize();
	configure(configuration);
	return;
}


// -----------------------------------------------------------------------
// Default destructor
// -----------------------------------------------------------------------
MSTransformManager::~MSTransformManager()
{
	// Close the output MS in case the application layer does not do it
	close();

	if (channelSelector_p) delete channelSelector_p;
	if (visibilityIterator_p and !factory_p) delete visibilityIterator_p;
	if (dataHandler_p) delete dataHandler_p;
	if (phaseCenterPar_p) delete phaseCenterPar_p;

	// Delete the output Ms if we are in buffer mode
	// This has to be done after deleting the outputMS data handler
	if (userBufferMode_p)
	{
		TableUtil::deleteTable(outMsName_p,true);
	}

	return;
}

// -----------------------------------------------------------------------
// Method to initialize members to default values
// -----------------------------------------------------------------------
void MSTransformManager::initialize()
{
	// MS specification parameters
	inpMsName_p = std::string("");
	outMsName_p = std::string("");
	datacolumn_p = std::string("CORRECTED");
	makeVirtualModelColReal_p = false; // MODEL_DATA should always be made real via the datacol param.
	makeVirtualCorrectedColReal_p = true; // TODO: CORRECTED_DATA should be made real on request
	tileShape_p.resize(1,false);
	//TileShape of size 1 can have 2 values [0], and [1] ...these are used in to
	//determine the tileshape by using MSTileLayout. Otherwise it has to be a
	//vector size 3 e.g [4, 15, 351] => a tile shape of 4 stokes, 15 channels 351
	//rows.
	tileShape_p(0) = 0;

	// Data selection parameters
	arraySelection_p = std::string("");
	fieldSelection_p = std::string("");
	scanSelection_p = std::string("");
	timeSelection_p = std::string("");
	spwSelection_p = std::string("");
	baselineSelection_p = std::string("");
	uvwSelection_p = std::string("");
	polarizationSelection_p = std::string("");
	scanIntentSelection_p = std::string("");
	observationSelection_p = std::string("");
	taqlSelection_p = std::string("");
	feedSelection_p = std::string("");

	// Input-Output index maps
	inputOutputObservationIndexMap_p.clear();
	inputOutputArrayIndexMap_p.clear();
	inputOutputScanIndexMap_p.clear();
	inputOutputScanIntentIndexMap_p.clear();
	inputOutputFieldIndexMap_p.clear();
	inputOutputSPWIndexMap_p.clear();
	inputOutputDDIndexMap_p.clear();
	inputOutputAntennaIndexMap_p.clear();
	outputInputSPWIndexMap_p.clear();
	inputOutputChanIndexMap_p.clear();

	// Frequency transformation parameters
	smoothCoeff_p.resize(3,false);
	smoothCoeff_p(0) = 0.25;
	smoothCoeff_p(1) = 0.5;
	smoothCoeff_p(2) = 0.25;

	// Frequency specification parameters
	mode_p = std::string("channel"); 					// Options are: channel, frequency, velocity
	start_p = std::string("0");
	width_p = std::string("1");
	nChan_p = -1;									// -1 means use all the input channels
	velocityType_p = std::string("radio");				// When mode is velocity options are: optical, radio

	// Phase shifting parameters
	// CAS-12706 To run phase shift via a TVI which has
	// support for shifting across large offset/angles
	dx_p = 0;
	dy_p = 0;
	tviphaseshift_p = false;
	tviphaseshiftConfig_p = Record();

	// Time transformation parameters
	scalarAverage_p = false;
	timeAverage_p = false;
	timeBin_p = 0.0;
	timespan_p = std::string("");
	timeAvgOptions_p = vi::AveragingOptions(vi::AveragingOptions::Nothing);
	maxuvwdistance_p = 0;
	// minbaselines_p = 0;

	// Cal parameters
	calibrate_p = false;
	callib_p = "";
	callibRec_p = Record();

	// UVContSub parameters
	uvcontsub_p = false;
	uvcontsubRec_p = Record();

	// Spw averaging
	spwAverage_p = false;

	// Polarization transformation
	polAverage_p = false;
	polAverageConfig_p = Record();

	// Pointings interpolation
	pointingsInterpolation_p = false;
	pointingsInterpolationConfig_p = Record();

	// Weight Spectrum parameters
	usewtspectrum_p = false;
	spectrumTransformation_p = false;
	propagateWeights_p = false;
	flushWeightSpectrum_p = false;

	// MS-related members
	dataHandler_p = NULL;
	inputMs_p = NULL;
	selectedInputMs_p = NULL;
	outputMs_p = NULL;
	selectedInputMsCols_p = NULL;
	outputMsCols_p = NULL;

	// VI/VB related members
	sortColumns_p = Block<int>(7);
	sortColumns_p[0] = MS::OBSERVATION_ID;
	sortColumns_p[1] = MS::ARRAY_ID;
	sortColumns_p[2] = MS::SCAN_NUMBER;
	sortColumns_p[3] = MS::STATE_ID;
	sortColumns_p[4] = MS::FIELD_ID;
	sortColumns_p[5] = MS::DATA_DESC_ID;
	sortColumns_p[6] = MS::TIME;
	visibilityIterator_p = NULL;
	channelSelector_p = NULL;

	// Output MS structure related members
	inputFlagCategoryAvailable_p = false;
	inputWeightSpectrumAvailable_p = false;
	weightSpectrumFromSigmaFilled_p = false;
	correctedToData_p = false;
	bothDataColumnsAreOutput_p = false;
	doingData_p = false;
	doingCorrected_p = false;
	doingModel_p = false;
	dataColMap_p.clear();
	mainColumn_p = MS::CORRECTED_DATA;
	nRowsToAdd_p = 0;

	// Frequency transformation members
	chansPerOutputSpw_p = 0;
	tailOfChansforLastSpw_p = 0;
	interpolationMethod_p = MSTransformations::linear;
	baselineMap_p.clear();
	rowIndex_p.clear();
	spwChannelMap_p.clear();
	inputOutputSpwMap_p.clear();
	inputOutputChanFactorMap_p.clear();
	freqbinMap_p.clear();
	numOfInpChanMap_p.clear();
	numOfSelChanMap_p.clear();
	numOfOutChanMap_p.clear();
	numOfCombInputChanMap_p.clear();
	numOfCombInterChanMap_p.clear();
	weightFactorMap_p.clear();
	sigmaFactorMap_p.clear();
	newWeightFactorMap_p.clear();
	newSigmaFactorMap_p.clear();

	// Reference frame transformation members
	fftShiftEnabled_p = false;
	fftShift_p = 0;

	// Weight Spectrum members
	inputWeightSpectrumAvailable_p = false;
	combinationOfSPWsWithDifferentExposure_p = false;

	// Transformations - related function pointers
	transformCubeOfDataComplex_p = NULL;
	transformCubeOfDataFloat_p = NULL;
	fillWeightsPlane_p = NULL;
	setWeightsPlaneByReference_p = NULL;
	setWeightStripeByReference_p = NULL;
	transformStripeOfDataComplex_p = NULL;
	transformStripeOfDataFloat_p = NULL;
	averageKernelComplex_p = NULL;
	averageKernelFloat_p = NULL;
	smoothKernelComplex_p = NULL;
	smoothKernelFloat_p = NULL;

	// I/O related function pointers
	writeOutputPlanesComplex_p = NULL;
	writeOutputPlanesFloat_p = NULL;
	writeOutputFlagsPlane_p = NULL;
	writeOutputFlagsPlaneSlices_p = NULL;
	writeOutputFlagsPlaneReshapedSlices_p = NULL;

	// Buffer handling members
	bufferMode_p = false;
	userBufferMode_p = false;
	reindex_p = true;
	factory_p = false;
	interactive_p = false;
	spectrumReshape_p = false;
	cubeTransformation_p = false;
	dataColumnAvailable_p = false;
	correctedDataColumnAvailable_p = false;
	modelDataColumnAvailable_p = false;
	floatDataColumnAvailable_p = false;
	flagCube_p = NULL;
	visCube_p = NULL;
	visCubeCorrected_p = NULL;
	visCubeModel_p = NULL;
	visCubeFloat_p = NULL;
	weightSpectrum_p = NULL;
	sigmaSpectrum_p = NULL;
	weight_p = NULL;
	sigma_p = NULL;
	relativeRow_p = 0;

	// single dish specific
	smoothFourier_p = false;

	return;
}

// -----------------------------------------------------------------------
// Method to parse the configuration parameters
// -----------------------------------------------------------------------
void MSTransformManager::configure(Record &configuration)
{
	parseMsSpecParams(configuration);
	parseDataSelParams(configuration);
	parseFreqTransParams(configuration);
	parseChanAvgParams(configuration);
	parseRefFrameTransParams(configuration);
	parseTimeAvgParams(configuration);
	parseCalParams(configuration);
	parseUVContSubParams(configuration);
	setSpwAvg(configuration);
	parsePolAvgParams(configuration);
	parsePointingsInterpolationParams(configuration);
	parsePhaseShiftParams(configuration);
	parseAtmCorrectionParams(configuration);

	return;
}

// -----------------------------------------------------------------------
// Method to parse input/output MS specification
// -----------------------------------------------------------------------
void MSTransformManager::parseMsSpecParams(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber ("inputms");
	if (exists >= 0)
	{
		configuration.get (exists, inpMsName_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Input file name is " << inpMsName_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("buffermode");
	if (exists >= 0)
	{
		configuration.get (exists, userBufferMode_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Buffer mode is on " << LogIO::POST;

		bufferMode_p = userBufferMode_p;
	}

	// In buffer mode this is needed for the time average VI/VB which needs to be informed beforehand
	exists = -1;
	exists = configuration.fieldNumber ("datacolumn");
	if (exists >= 0)
	{
		configuration.get (exists, datacolumn_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Data column is " << datacolumn_p << LogIO::POST;
	}

	// In buffer mode outputms is just a random generated filename used as a placeholder for the re-indexed subtables
	exists = -1;
	exists = configuration.fieldNumber ("outputms");
	if (exists >= 0)
	{
		configuration.get (exists, outMsName_p);

		// Inform of filename only in normal mode, as in buffer mode is random generated
		if (not bufferMode_p)
		{
			logger_p 	<< LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Output file name is " << outMsName_p << LogIO::POST;
		}
	}

	exists = -1;
	exists = configuration.fieldNumber ("reindex");
	if (exists >= 0)
	{
		configuration.get (exists, reindex_p);

		if (reindex_p)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Re-index is enabled " << LogIO::POST;
		}
		else
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Re-index is disabled " << LogIO::POST;
		}
	}

	exists = -1;
	exists = configuration.fieldNumber ("factory");
	if (exists >= 0)
	{
		configuration.get (exists, factory_p);

		if (factory_p)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Factory mode enabled " << LogIO::POST;
		}
	}

	if (userBufferMode_p)
	{
		interactive_p = true;

		exists = -1;
		exists = configuration.fieldNumber ("interactive");
		if (exists >= 0)
		{
			configuration.get (exists, interactive_p);

			if (interactive_p)
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Interactive mode is enabled - flagging will be applied on input MS " << LogIO::POST;
			}
			else
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Interactive mode is disabled - flagging will not be applied on input MS " << LogIO::POST;
			}
		}
	}
	else
	{
		interactive_p = false;

		exists = -1;
		exists = configuration.fieldNumber ("realmodelcol");
		if (exists >= 0)
		{
			configuration.get (exists, makeVirtualModelColReal_p);
			if (makeVirtualModelColReal_p)
			{
				if (casacore::StringContains(datacolumn_p, "ALL") or casacore::StringContains(datacolumn_p, "MODEL"))
				{
					logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
							<< "MODEL column will be made real in the output MS "
							<< LogIO::POST;
				}
				else
				{
					logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
							 << "Requested to make virtual MODEL_DATA column real but "
							 << "MODEL_DATA column not selected in datacolumn parameter "
							 << "Options that include MODEL_DATA are 'MODEL' and 'ALL'"
							 << LogIO::POST;
					makeVirtualModelColReal_p = false;
				}
			}
		}

		exists = -1;
		exists = configuration.fieldNumber ("usewtspectrum");
		if (exists >= 0)
		{
			configuration.get (exists, usewtspectrum_p);
			if (usewtspectrum_p)
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "WEIGHT_SPECTRUM will be written in output MS " << LogIO::POST;
			}
		}

		exists = -1;
		exists = configuration.fieldNumber ("tileshape");
		if (exists >= 0)
		{
			if ( configuration.type(exists) == casacore::TpInt )
			{
				int mode;
				configuration.get (exists, mode);
				tileShape_p = Vector<int>(1,mode);
			}
			else if ( configuration.type(exists) == casacore::TpArrayInt)
			{
				configuration.get (exists, tileShape_p);
			}

			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Tile shape is " << tileShape_p << LogIO::POST;
		}
	}

	return;
}

// -----------------------------------------------------------------------
// Method to parse the data selection parameters
// -----------------------------------------------------------------------
void MSTransformManager::parseDataSelParams(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber ("array");
	if (exists >= 0)
	{
		configuration.get (exists, arraySelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "array selection is " << arraySelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("field");
	if (exists >= 0)
	{
		configuration.get (exists, fieldSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "field selection is " << fieldSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("scan");
	if (exists >= 0)
	{
		configuration.get (exists, scanSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "scan selection is " << scanSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("timerange");
	if (exists >= 0)
	{
		configuration.get (exists, timeSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "timerange selection is " << timeSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("spw");
	if (exists >= 0)
	{
		configuration.get (exists, spwSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "spw selection is " << spwSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("antenna");
	if (exists >= 0)
	{
		configuration.get (exists, baselineSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "antenna selection is " << baselineSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("uvrange");
	if (exists >= 0)
	{
		configuration.get (exists, uvwSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "uvrange selection is " << uvwSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("correlation");
	if (exists >= 0)
	{
		configuration.get (exists, polarizationSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "correlation selection is " << polarizationSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("observation");
	if (exists >= 0)
	{
		configuration.get (exists, observationSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<<"observation selection is " << observationSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("intent");
	if (exists >= 0)
	{
		configuration.get (exists, scanIntentSelection_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "scan intent selection is " << scanIntentSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("taql");
	if (exists >= 0)
	{
		configuration.get (exists, taqlSelection_p);
		logger_p << LogIO::NORMAL2 << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "TaQL selection is " << taqlSelection_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("feed");
	if (exists >= 0)
	{
		configuration.get (exists, feedSelection_p);
		logger_p << LogIO::NORMAL2 << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "feed selection is " << feedSelection_p << LogIO::POST;
	}

	return;
}

// -----------------------------------------------------------------------
// Method to parse the channel average parameters
// -----------------------------------------------------------------------
void MSTransformManager::parseChanAvgParams(Record &configuration)
{
    int exists = -1;

    exists = -1;
    exists = configuration.fieldNumber ("chanaverage");
    if (exists >= 0)
    {
        configuration.get (exists, channelAverage_p);
        if (channelAverage_p)
        {
            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					        << "Channel average is activated" << LogIO::POST;
        }
        else
        {
            return;
        }
    }
    else
    {
        return;
    }

    exists = -1;
    exists = configuration.fieldNumber ("chanbin");
    if (exists >= 0)
    {
        if ( configuration.type(exists) == casacore::TpInt )
        {
            int freqbin;
            configuration.get (exists, freqbin);

            if (freqbin < 2)
            {
                logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
						        << "Channel bin is " << freqbin << " disabling channel average" << LogIO::POST;
                channelAverage_p = false;
            }
            else
            {
                freqbin_p = Vector<int>(1,freqbin);

            }
        }
        else if ( configuration.type(exists) == casacore::TpArrayInt)
        {
            if(combinespws_p)
                logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
                << "If SPW combination is active, "
                "chabin cannot be an array" << LogIO::EXCEPTION;

            configuration.get (exists, freqbin_p);
        }
        else
        {
            logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
					        << "Wrong format for chanbin parameter (only Int and arrayInt are supported) " << LogIO::POST;
        }

        logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				        << "Channel bin is " << freqbin_p << LogIO::POST;
    }
    else
    {
        logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
				        << "Channel average is activated but no chanbin parameter provided " << LogIO::POST;
        channelAverage_p = false;
        return;
    }

    // jagonzal: This is now determined by usewtspectrum param and the presence of input WeightSpectrum
    /*
	exists = configuration.fieldNumber ("useweights");
	if (exists >= 0)
	{
		configuration.get (exists, useweights_p);

		useweights_p.downcase();

		if (useweights_p == "flags")
		{
			weightmode_p = MSTransformations::flags;
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Using FLAGS as weights for channel average" << LogIO::POST;
		}
		else if (useweights_p == "spectrum")
		{
			weightmode_p = MSTransformations::spectrum;
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Using WEIGHT_SPECTRUM as weights for channel average" << LogIO::POST;
		}
		else
		{
			weightmode_p = MSTransformations::flags;
			useweights_p = String("flags");
		}
	}
     */

    return;
}

// -----------------------------------------------------------------------
// Method to parse the frequency transformation parameters
// -----------------------------------------------------------------------
void MSTransformManager::parseFreqTransParams(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber ("combinespws");
	if (exists >= 0)
	{
		configuration.get (exists, combinespws_p);

		if (combinespws_p)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Combine Spectral Windows is activated" << LogIO::POST;
		}
	}

	exists = -1;
	exists = configuration.fieldNumber ("ddistart");
	if (exists >= 0)
	{
		configuration.get (exists, ddiStart_p);
		if (ddiStart_p > 0)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "DDI start is " << ddiStart_p << LogIO::POST;
		}
		else
		{
			ddiStart_p = 0;
		}

	}

	exists = -1;
	exists = configuration.fieldNumber ("hanning");
	if (exists >= 0)
	{
		configuration.get (exists, hanningSmooth_p);

		if (hanningSmooth_p)
		{
			smoothBin_p = 3;
			smoothCoeff_p.resize(3,false);
			smoothCoeff_p(0) = 0.25;
			smoothCoeff_p(1) = 0.5;
			smoothCoeff_p(2) = 0.25;
			weightmode_p = MSTransformations::plainSmooth;
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Hanning Smooth is activated" << LogIO::POST;
			exists = -1;
			exists = configuration.fieldNumber ("smooth_spw");
			if (exists >= 0)
			{
				Array<int> smooth_spw;
				configuration.get (exists, smooth_spw);
				smooth_spw_p = smooth_spw.tovector();
			}
		}
	}

	exists = -1;
	exists = configuration.fieldNumber("smoothFourier");
	if (exists >= 0)
	{
	    configuration.get(exists, smoothFourier_p);
	    if (smoothFourier_p) {
	        logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	                << "Fourier smoothing (single dish specific) is activated" << LogIO::POST;
	    }
	}

	return;
}

// -----------------------------------------------------------------------
// Method to parse the reference frame transformation parameters
// -----------------------------------------------------------------------
void MSTransformManager::parseRefFrameTransParams(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber ("regridms");
	if (exists >= 0)
	{
		configuration.get (exists, regridding_p);

		if (regridding_p)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Regrid MS is activated"<< LogIO::POST;
		}
		else
		{
			return;
		}
	}

	exists = -1;
	exists = configuration.fieldNumber ("phasecenter");
	if (exists >= 0)
	{
		//If phase center is a simple numeric value then it is taken
		// as a FIELD_ID otherwise it is converted to a MDirection
        if( configuration.type(exists) == TpInt )
        {
        	int fieldIdForPhaseCenter = -1;
    		configuration.get (exists, fieldIdForPhaseCenter);
    		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    				<< "Field Id for phase center is " << fieldIdForPhaseCenter << LogIO::POST;
    		if (phaseCenterPar_p) delete phaseCenterPar_p;
    		phaseCenterPar_p = new casac::variant((long)fieldIdForPhaseCenter);
        }
        else
        {
                std::string phaseCenter("");
    		configuration.get (exists, phaseCenter);
    		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    				<< "Phase center is " << phaseCenter << LogIO::POST;
    		if (phaseCenterPar_p) delete phaseCenterPar_p;
    		phaseCenterPar_p = new casac::variant(phaseCenter);
        }
	}

	exists = -1;
	exists = configuration.fieldNumber ("restfreq");
	if (exists >= 0)
	{
		configuration.get (exists, restFrequency_p);
		if (!restFrequency_p.empty())
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Rest frequency is " << restFrequency_p << LogIO::POST;
		}
	}

	exists = -1;
	exists = configuration.fieldNumber ("outframe");
	if (exists >= 0)
	{
		configuration.get (exists, outputReferenceFramePar_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Output reference frame is " << outputReferenceFramePar_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("interpolation");
	if (exists >= 0)
	{
		configuration.get (exists, interpolationMethodPar_p);

		if (casacore::StringContains(interpolationMethodPar_p, "nearest"))
		{
			interpolationMethod_p = MSTransformations::nearestNeighbour;
		}
		else if (casacore::StringContains(interpolationMethodPar_p, "linear"))
		{
			interpolationMethod_p = MSTransformations::linear;
		}
		else if (casacore::StringContains(interpolationMethodPar_p, "cubic"))
		{
			interpolationMethod_p = MSTransformations::cubic;
		}
		else if (casacore::StringContains(interpolationMethodPar_p, "spline"))
		{
			interpolationMethod_p = MSTransformations::spline;
		}
		else if (casacore::StringContains(interpolationMethodPar_p, "fftshift"))
		{
			fftShiftEnabled_p = true;
			interpolationMethod_p = MSTransformations::linear;
		}
		else
		{
			logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Interpolation method " << interpolationMethodPar_p  << " not available " << LogIO::POST;
		}

		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Interpolation method is " << interpolationMethodPar_p  << LogIO::POST;
	}
	else
	{
		interpolationMethod_p = MSTransformations::linear;
	}

	exists = -1;
	exists = configuration.fieldNumber ("nspw");
	if (exists >= 0)
	{
		configuration.get (exists, nspws_p);

		if (nspws_p > 1)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Number of output SPWs is " << nspws_p << LogIO::POST;
			combinespws_p = true;
		}
		else
		{
			nspws_p = 1;
		}
	}

	parseFreqSpecParams(configuration);

	exists = configuration.fieldNumber ("preaverage");
	if (exists >= 0) {
	  configuration.get (exists, enableChanPreAverage_p);

	  if (combinespws_p) {
	    logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
		     << "Enabling channel pre-averaging" << LogIO::POST;
	  }
	}

	return;
}

// -----------------------------------------------------------------------
// Method to parse the frequency selection specification
// -----------------------------------------------------------------------
void MSTransformManager::parseFreqSpecParams(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber ("mode");
	if (exists >= 0)
	{
		configuration.get (exists, mode_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Mode is " << mode_p<< LogIO::POST;

		if ((mode_p == "frequency") or (mode_p == "velocity"))
		{
			start_p = std::string("");
			width_p = std::string("");
		}
	}

	exists = -1;
	exists = configuration.fieldNumber ("nchan");
	if (exists >= 0)
	{
		configuration.get (exists, nChan_p);
		if (nspws_p > 1)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Number of output channels per output spw is " << nChan_p << LogIO::POST;
			nChan_p *=  nspws_p;
		}
		else
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Number of output channels is " << nChan_p<< LogIO::POST;
		}
	}

	exists = -1;
	exists = configuration.fieldNumber ("start");
	if (exists >= 0)
	{
		configuration.get (exists, start_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Start is " << start_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("width");
	if (exists >= 0)
	{
		configuration.get (exists, width_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Width is " << width_p << LogIO::POST;
	}

	exists = -1;
	exists = configuration.fieldNumber ("veltype");
	if ((exists >= 0) and (mode_p == "velocity"))
	{
		configuration.get (exists, velocityType_p);
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Velocity type is " << velocityType_p << LogIO::POST;
	}

	return;
}

// -----------------------------------------------------------------------
// Method to parse the phase shifting specification
// -----------------------------------------------------------------------
// CAS-12706 To run phase shift via a TVI which has
// support for shifting across large offset/angles
// -----------------------------------------------------------------------
void MSTransformManager::parsePhaseShiftParams(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber("tviphaseshift");
	if (exists >= 0)
	{
		configuration.get (exists, tviphaseshift_p);

		if (tviphaseshift_p)
		{
			// Extract the callib Record
			exists = -1;
			exists = configuration.fieldNumber("tviphaseshiftlib");
			if (configuration.type(exists) == TpRecord)
			{
				tviphaseshiftConfig_p = configuration.subRecord(exists);
			}

			logger_p 	<< LogIO::NORMAL << LogOrigin("MSTransformManager",__FUNCTION__)
						<< "Phase shifting via TVI with support for large offset/angle "
						<< LogIO::POST;
		}
	}

	return;
}

// -----------------------------------------------------------------------
// Method to parse the time average specification
// -----------------------------------------------------------------------
void MSTransformManager::parseTimeAvgParams(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber ("timeaverage");
	if (exists >= 0)
	{
		configuration.get (exists, timeAverage_p);

		if (timeAverage_p)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Time average is activated" << LogIO::POST;
		}
	}

    exists = -1;
	exists = configuration.fieldNumber ("scalaraverage");
	if (exists >= 0)
	{
		configuration.get (exists, scalarAverage_p);

		if (scalarAverage_p)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Scalar average is activated" << LogIO::POST;
		}
	}

	if (timeAverage_p || scalarAverage_p)
	{
		exists = -1;
		exists = configuration.fieldNumber ("timebin");
		if (exists >= 0)
		{
			std::string timebin;
			configuration.get (exists, timebin);
			timeBin_p=casaQuantity(timebin).get("s").getValue();

			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Time bin is " << timeBin_p << " seconds" << LogIO::POST;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Time or scalar average is activated but no timebin parameter provided " << LogIO::POST;
			timeAverage_p = false;
			scalarAverage_p = false;
			return;
		}

		exists = -1;
		exists = configuration.fieldNumber ("timespan");
		if (exists >= 0)
		{
			configuration.get (exists, timespan_p);

			if (!casacore::StringContains(timespan_p, "scan") and !casacore::StringContains(timespan_p, "state") and !casacore::StringContains(timespan_p, "field"))
			{
				timespan_p = std::string("");
			}
			else
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Time span is " << timespan_p << LogIO::POST;
			}
		}

		// CAS-4850 (jagonzal): For ALMA each bdf is limited to 30s, so we need to combine across state (i.e. su-scan)
		if (timeAverage_p && (timeBin_p > 30.0) and !casacore::StringContains(timespan_p, "state"))
		{
			MeasurementSet tmpMs(inpMsName_p,Table::Old);
			MSObservation observationTable = tmpMs.observation();
			MSObservationColumns observationCols(observationTable);
			std::string telescopeName = observationCols.telescopeName()(0);

			if (casacore::StringContains(telescopeName, "ALMA"))
			{
			        logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Operating with ALMA data, automatically adding state to timespan "<< endl
						<< "In order to remove sub-scan boundaries which limit time average to 30s "<< LogIO::POST;
				timespan_p += std::string(",state");
			}
		}

		exists = -1;
		exists = configuration.fieldNumber ("maxuvwdistance");
		if (exists >= 0)
		{
			configuration.get (exists, maxuvwdistance_p);

			if (maxuvwdistance_p > 0)
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Maximum UV distance for baseline-dependent time average is: "
						<< maxuvwdistance_p << " meters" << LogIO::POST;
			}
		}

		/*
		exists = configuration.fieldNumber ("minbaselines");
		if (exists >= 0)
		{
			configuration.get (exists, minbaselines_p);

			if (minbaselines_p > 0)
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Minimum number of baselines for time average: " << minbaselines_p << LogIO::POST;
			}
		}
		*/
	}

	return;
}

// -----------------------------------------------------------------------
// Parameter parser for on-the-fly (OTF) calibration
// -----------------------------------------------------------------------
void MSTransformManager::parseCalParams(Record &configuration)
{
	int exists = configuration.fieldNumber("callib");
	if (exists >= 0)
	{

		if (configuration.type(exists) == TpRecord)
		{
			// Extract the callib Record
			callibRec_p = configuration.subRecord(exists);
			callib_p="";

			// If the Record is non-trivial, calibration is turned on
			calibrate_p = callibRec_p.nfields() > 0;
		}
		else if (configuration.type(exists) == TpString)
		{
			// Extract the callib String
			callib_p = configuration.asString(exists);
			callibRec_p = Record();

			// If the callib_p String has non-trivial content, calibration in turned on
			calibrate_p = callib_p.length() > 0;

		}

		if (calibrate_p)
		{
			logger_p 	<< LogIO::NORMAL << LogOrigin("MSTransformManager",__FUNCTION__)
						<< "Calibration is activated" << LogIO::POST;
		}

	}

	return;
}

// -----------------------------------------------------------------------
// Parameter parser for continuum subtraction
// -----------------------------------------------------------------------
void MSTransformManager::parseUVContSubParams(Record &configuration)
{
    int exists = -1;

    exists = -1;
    exists = configuration.fieldNumber("uvcontsub");
    if (exists >= 0)
    {
        configuration.get (exists, uvcontsub_p);

        if (uvcontsub_p)
        {
            // Extract the callib Record
            exists = -1;
            exists = configuration.fieldNumber("uvcontsublib");
            if (configuration.type(exists) == TpRecord)
            {
                uvcontsubRec_p = configuration.subRecord(exists);
            }

            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager",
                                                   __FUNCTION__)
                     << "Continuum subtraction is activated "
                     << LogIO::POST;

            // not nice going into the subRec, perhaps a writemodel var
            // could be put in the top level record
            int writemodel = uvcontsubRec_p.fieldNumber("writemodel");
            if (writemodel >= 0) {
                bool dowrite = false;
                uvcontsubRec_p.get(writemodel, dowrite);
                if (dowrite) {
                    produceModel_p = true;
                }
            }
        }
    }
}

// -----------------------------------------------------------------------
// Method to set spw averaging
// -----------------------------------------------------------------------
void MSTransformManager::setSpwAvg(Record &configuration)
{
	int exists = -1;

	exists = -1;
	exists = configuration.fieldNumber ("spwaverage");
	if (exists >= 0)
	{
		configuration.get (exists, spwAverage_p);

		if (spwAverage_p)
		{
			logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Spw average is activated" << LogIO::POST;
		}
	}
}

// -----------------------------------------------------------------------
// Parameter parser for polarization transformation
// -----------------------------------------------------------------------
void MSTransformManager::parsePolAvgParams(Record &configuration)
{
  std::string key("polaverage");
  bool exists = configuration.isDefined(key);
  if (exists) {
    polAverage_p = configuration.asBool(key);
  }

  key = "polaveragemode";
  if (polAverage_p) {
    if (configuration.isDefined(key)) {
      polAverageConfig_p.define("mode", configuration.asString(key));
    } else {
      polAverageConfig_p.define("mode", "default");
    }
  }
}

void MSTransformManager::parsePointingsInterpolationParams(casacore::Record &configuration){
	std::string key("pointingsinterpolation");
	bool exists = configuration.isDefined(key);
	if (exists) {
		pointingsInterpolation_p = configuration.asBool(key);
	}
}

void MSTransformManager::parseAtmCorrectionParams(casacore::Record &configuration) {
    std::string key("atmCor");
    if (configuration.isDefined(key)) {
        doAtmCor_p = configuration.asBool(key);
        atmCorConfig_p = configuration;
    } else {
        doAtmCor_p = false;
    }
}

// -----------------------------------------------------------------------
// Method to open the input MS, select the data and create the
// structure of the output MS filling the auxiliary tables.
// -----------------------------------------------------------------------
void MSTransformManager::open()
{
	// Initialize MSTransformDataHandler to open the MeasurementSet object
	if (interactive_p)
	{
		// In buffer mode we may have to modify the flags
		dataHandler_p = new MSTransformDataHandler(inpMsName_p,Table::Update);
	}
	else
	{
		dataHandler_p = new MSTransformDataHandler(inpMsName_p,Table::Old);
	}


	// WARNING: Input MS is re-set at the end of a successful MSTransformDataHandler::makeMSBasicStructure,
	// call therefore we have to use the selected MS always
	inputMs_p = dataHandler_p->getInputMS();
	// Note: We always get the input number of channels because we don't know if pre-averaging will be necessary
	getInputNumberOfChannels();

	// Check available data cols to pass this information on to MSTransformDataHandler which creates the MS structure
	checkDataColumnsAvailable();
	checkDataColumnsToFill();


	// Check whether the MS has correlator pre-averaging and we are smoothing or averaging
	checkCorrelatorPreaveraging();

	// Set virtual column operation
	dataHandler_p->setVirtualModelCol(makeVirtualModelColReal_p);
	dataHandler_p->setVirtualCorrectedCol(makeVirtualCorrectedColReal_p);

	// Once the input MS is opened we can get the selection indexes,
	// in this way we also validate the selection parameters
	dataHandler_p->setReindex(reindex_p);
	initDataSelectionParams();

	// Once the selection parameters have been processed, check consistency in
	// number of channels, if needed.
	checkSPWChannelsKnownLimitation();

	// Determine channel specification for output MS
	Vector<int> chanSpec;
	bool spectralRegridding = combinespws_p or regridding_p;
	if (channelAverage_p and !spectralRegridding)
	{
		chanSpec =  freqbin_p;
	}
	else
	{
		chanSpec = Vector<int>(1,1);
	}

	// Set-up splitter object
	const std::string dummyExpr = std::string("");
	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__) << "Select data" << LogIO::POST;
	dataHandler_p->setmsselect((const std::string)spwSelection_p,
							(const std::string)fieldSelection_p,
							(const std::string)baselineSelection_p,
							(const std::string)scanSelection_p,
							(const std::string)uvwSelection_p,
							(const std::string)taqlSelection_p,
							chanSpec,
							(const std::string)arraySelection_p,
							(const std::string)polarizationSelection_p,
							(const std::string)scanIntentSelection_p,
							(const std::string)observationSelection_p,
							(const std::string)feedSelection_p);

	dataHandler_p->selectTime(timeBin_p,timeSelection_p);

	createOutputMSStructure();

	// jagonzal (CAS-5076): Reindex state column when there is scan selection
	// jagonzal (CAS-6351): Removing this fix as only implicit selection-based re-indexing has to be applied
	/*
	map<Int, Int> stateRemapper = dataHandler_p->getStateRemapper();
    std::map<Int, Int>::iterator stateRemapperIter;
    for (	stateRemapperIter = stateRemapper.begin();
    		stateRemapperIter != stateRemapper.end();
    		stateRemapperIter++)
    {
    	inputOutputScanIntentIndexMap_p[stateRemapperIter->first] = stateRemapperIter->second;

    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "State " << stateRemapperIter->first << " mapped to " << stateRemapperIter->second << LogIO::POST;
    }
    */

    // jagonzal (CAS-5349): Reindex antenna columns when there is antenna selection
    if (!baselineSelection_p.empty() and reindex_p)
    {
    	Vector<int> antennaRemapper = dataHandler_p->getAntennaRemapper();
    	for (unsigned int oldIndex=0;oldIndex<antennaRemapper.size();oldIndex++)
    	{
    		inputOutputAntennaIndexMap_p[oldIndex] = antennaRemapper[oldIndex];
    	}
    }


	selectedInputMs_p = dataHandler_p->getSelectedInputMS();
	outputMs_p = dataHandler_p->getOutputMS();
	selectedInputMsCols_p = dataHandler_p->getSelectedInputMSColumns();
	outputMsCols_p = dataHandler_p->getOutputMSColumns();

	return;
}

/**
 * Whether the WEIGHT/SIGMA_SPECTRUM columns should be created in the output MS.
 * This should be honored when creating the output MS structure (in
 * createOutputMSStructure().
 *
 * The logic to say true is: if the WEIGHT/SIGMA_SPECTRUM are present in the input MS or
 * the user has requested the creation of these columns in the output MS anyway via the
 * parameter 'usewtspectrum'
 * This requires that the input configuration be parsed here in MSTransformManager before
 * calling this method, and passed as parameter.
 *
 * @param usewtspectrum value of the usewtspectrum input parameter of mstransform
 *
 * @return whether WEIGHT/SIGMA_SPECTRUM columns should be created in the output MS.
 */
bool MSTransformManager::shouldCreateOutputWtSpectrum(bool usewtspectrum)
{
    if (nullptr == inputMs_p) {
        throw AipsError("When trying to guess if WEIGHT/SIGMA_SPECTRUM should be created "
                        "in the output MS: the input MS has not been initialized.");
    }

    auto wtSpec = MSColumns(*inputMs_p).weightSpectrum();
    auto inputWeightSpectrumAvailable = !wtSpec.isNull() and wtSpec.isDefined(0);
    return inputWeightSpectrumAvailable or usewtspectrum;
}

/**
 * Helper method for open() to create the structure of the output MS
 * and check errors.
 *
 * @throws AipsError in case of errors creating the output MS
 */
void MSTransformManager::createOutputMSStructure()
{
	// Create output MS structure
	if (not bufferMode_p)
	{
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Create output MS structure" << LogIO::POST;
	}
	else
	{
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Create transformed MS Subtables to be stored in memory" << LogIO::POST;
	}


	//jagonzal (CAS-5174)
	bool outputMSStructureCreated = false;
	try
	{
            Table::TableOption option = Table::New;
            if (bufferMode_p) {
                logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
                         << "Create output MS structure" << LogIO::POST;
                option = Table::Scratch;
            }

            auto createWeightSpectrum = shouldCreateOutputWtSpectrum(usewtspectrum_p);
            outputMSStructureCreated = dataHandler_p->makeMSBasicStructure(outMsName_p,
                                                                           datacolumn_p,
                                                                           produceModel_p,
                                                                           createWeightSpectrum,
                                                                           tileShape_p,
                                                                           timespan_p,
                                                                           option);
	}
	catch (const AipsError &ex)
	{
		outputMSStructureCreated = false;
		logger_p 	<< LogIO::DEBUG1
					<< "Exception creating output MS structure: " << ex.getMesg() << endl
					<< LogIO::POST;

		throw AipsError(ex.getMesg());
	}



	if (!outputMSStructureCreated)
	{
		throw AipsError("Error creating output MS structure");
	}
}

// -----------------------------------------------------------------------
// Method to close the output MS
// -----------------------------------------------------------------------
void MSTransformManager::close()
{
	if (outputMs_p)
	{
		// unlock MS (the MS data handler will flush it when destroying it).
		outputMs_p->unlock();
		Table::relinquishAutoLocks(true);

		// Unset the output MS
		outputMs_p = NULL;
	}

	return;
}

// -----------------------------------------------------------------------
// Check configuration and input MS characteristics to determine run parameters
// -----------------------------------------------------------------------
void MSTransformManager::setup()
{
	// Check what columns have to filled
	// CAS-5581 (jagonzal): Moving these methods here because we need to know if
	// WEIGHT_SPECTRUM is available to configure the appropriate averaging kernel.
	// - note also that the availability of WEIGHT_SPECTRUM in the input MS needs
	// to be checked even before, as it is needed when doing
	// dataHandler_p->makeMSBasicStructure() in createOutputMSStructure() - CAS-11269
	checkFillFlagCategory();
        checkFillWeightSpectrum();

	// Check if we really need to combine SPWs
	if (combinespws_p)
	{
		auto nInputSpws = outputMs_p->spectralWindow().nrow();
		if (nInputSpws < 2)
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "There is only one selected SPW, no need to combine " << LogIO::POST;
			combinespws_p = false;
		}
	}

	// Regrid SPW subtable
	if (combinespws_p)
	{
		initRefFrameTransParams();
		regridAndCombineSpwSubtable();
		reindexDDISubTable();
		reindexSourceSubTable();
		//reindexFeedSubTable();
		//reindexSysCalSubTable();
		reindexFreqOffsetSubTable();
		reindexGenericTimeDependentSubTable("FEED");
		reindexGenericTimeDependentSubTable("SYSCAL");
		reindexGenericTimeDependentSubTable("CALDEVICE");
		reindexGenericTimeDependentSubTable("SYSPOWER");
	}
	else if (regridding_p)  // regrid as in the regridms option
	{
		initRefFrameTransParams();
		regridSpwSubTable();
	}

	// Subtable manipulation for polarization averaging
	if (polAverage_p) {
//	  Int nInputPolarizations = outputMs_p->polarization().nrow();
	  int averagedPolId = getAveragedPolarizationId();
	  reindexPolarizationIdInDataDesc(averagedPolId);
	}

	//// Determine the frequency transformation methods to use ////


	// Cube level
	if (combinespws_p)
	{
		transformCubeOfDataComplex_p = &MSTransformManager::combineCubeOfData;
		transformCubeOfDataFloat_p = &MSTransformManager::combineCubeOfData;
		spectrumTransformation_p = true;
		propagateWeights_p = true;
		spectrumReshape_p = true;
		cubeTransformation_p = true;
	}
	else if (regridding_p)
	{
		transformCubeOfDataComplex_p = &MSTransformManager::regridCubeOfData;
		transformCubeOfDataFloat_p = &MSTransformManager::regridCubeOfData;
		spectrumTransformation_p = true;
		propagateWeights_p = true;
		spectrumReshape_p = true;
		cubeTransformation_p = true;
	}
	else if (channelAverage_p)
	{
		transformCubeOfDataComplex_p = &MSTransformManager::averageCubeOfData;
		transformCubeOfDataFloat_p = &MSTransformManager::averageCubeOfData;
		spectrumTransformation_p = true;
		propagateWeights_p = true;
		spectrumReshape_p = true;
		cubeTransformation_p = true;
	}
	else if (hanningSmooth_p || smoothFourier_p)
	{
		transformCubeOfDataComplex_p = &MSTransformManager::smoothCubeOfData;
		transformCubeOfDataFloat_p = &MSTransformManager::smoothCubeOfData;
		spectrumTransformation_p = true;
		cubeTransformation_p = true;
	}
	else if (nspws_p > 1)
	{
		transformCubeOfDataComplex_p = &MSTransformManager::separateCubeOfData;
		transformCubeOfDataFloat_p = &MSTransformManager::separateCubeOfData;
		spectrumReshape_p = true;
		cubeTransformation_p = true;
	}
	else
	{
		transformCubeOfDataComplex_p = &MSTransformManager::copyCubeOfData;
		transformCubeOfDataFloat_p = &MSTransformManager::copyCubeOfData;
	}

	bool spectralRegridding = combinespws_p or regridding_p;

	// Vector level
	if (channelAverage_p and !hanningSmooth_p and !spectralRegridding)
	{
		transformStripeOfDataComplex_p = &MSTransformManager::average;
		transformStripeOfDataFloat_p = &MSTransformManager::average;
	}
	else if (!channelAverage_p and hanningSmooth_p and !spectralRegridding)
	{
		transformStripeOfDataComplex_p = &MSTransformManager::smooth;
		transformStripeOfDataFloat_p = &MSTransformManager::smooth;
	}
	else if (!channelAverage_p and !hanningSmooth_p and spectralRegridding)
	{
		transformStripeOfDataComplex_p = &MSTransformManager::regrid;
		transformStripeOfDataFloat_p = &MSTransformManager::regrid;
	}
	else if (channelAverage_p and hanningSmooth_p and !spectralRegridding)
	{
		transformStripeOfDataComplex_p = &MSTransformManager::averageSmooth;
		transformStripeOfDataFloat_p = &MSTransformManager::averageSmooth;
	}
	else if (channelAverage_p and !hanningSmooth_p and spectralRegridding)
	{
		transformStripeOfDataComplex_p = &MSTransformManager::averageRegrid;
		transformStripeOfDataFloat_p = &MSTransformManager::averageRegrid;
	}
	else if (!channelAverage_p and hanningSmooth_p and spectralRegridding)
	{
		transformStripeOfDataComplex_p = &MSTransformManager::smoothRegrid;
		transformStripeOfDataFloat_p = &MSTransformManager::smoothRegrid;
	}
	else if (channelAverage_p and hanningSmooth_p and spectralRegridding)
	{
		transformStripeOfDataComplex_p = &MSTransformManager::averageSmoothRegrid;
		transformStripeOfDataFloat_p = &MSTransformManager::averageSmoothRegrid;
	}
	else if (smoothFourier_p) {
        transformStripeOfDataComplex_p = &MSTransformManager::smoothFourierComplex;
        transformStripeOfDataFloat_p = &MSTransformManager::smoothFourierFloat;
	}

	// If there is not inputWeightSpectrumAvailable_p and no time average then
	// weightSpectrum is constant and has no effect in frequency avg./regridding
	if ((not inputWeightSpectrumAvailable_p) and (not timeAverage_p))
	{
		propagateWeights_p = false;
		weightmode_p = MSTransformations::flagsNonZero;
	}
	else
	{
		// NOTE: It does not hurt to set the averaging kernel even if we are not going to use it
		weightmode_p = MSTransformations::flagSpectrumNonZero;
	}

	// SPECTRUM columns have to be set when they exists in the input or the user specifies it via usewtspectrum_p
	if (inputWeightSpectrumAvailable_p or usewtspectrum_p)
	{
		flushWeightSpectrum_p = true;
	}
	else
	{
		flushWeightSpectrum_p = false;
	}

	propagateWeights(propagateWeights_p);
	setChannelAverageKernel(weightmode_p);
	setSmoothingKernel(smoothmode_p);


	// Set Regridding kernel
	if (fftShiftEnabled_p)
	{
		regridCoreComplex_p = &MSTransformManager::interpol1Dfftshift;
		regridCoreFloat_p = &MSTransformManager::interpol1Dfftshift;
	}
	else
	{
		regridCoreComplex_p = &MSTransformManager::interpol1D;
		regridCoreFloat_p = &MSTransformManager::interpol1D;
	}

	//// Determine the frequency transformation methods to use ////

	// Drop channels with non-uniform width when doing only channel average
	if (channelAverage_p and !regridding_p and !combinespws_p )
	{
		dropNonUniformWidthChannels();
	}

	// Get number of output channels (needed by chan avg and separate SPWs when there is only 1 selected SPW)
	if (channelAverage_p or (nspws_p>1 and !combinespws_p))
	{
		getOutputNumberOfChannels();
	}

	// Determine weight and sigma factors when either auto or user channel average is set
	if (channelAverage_p or combinespws_p or regridding_p)
	{
		calculateNewWeightAndSigmaFactors();
	}


	if (nspws_p > 1)
	{
		unsigned int totalNumberOfOutputChannels = 0;
		if (combinespws_p)
		{
			totalNumberOfOutputChannels = inputOutputSpwMap_p[0].second.NUM_CHAN;
		}
		// jagonzal: This is the case when there is only one input SPW and there is no need to combine
		else
		{
			unsigned int spwId = 0;
	    	if (outputInputSPWIndexMap_p.size()>0)
	    	{
	    		spwId = outputInputSPWIndexMap_p[0];
	    	}
	    	else
	    	{
	    		spwId = 0;
	    	}

	    	totalNumberOfOutputChannels = numOfOutChanMap_p[spwId];
		}


		chansPerOutputSpw_p = totalNumberOfOutputChannels / nspws_p;
		if (totalNumberOfOutputChannels % nspws_p)
		{
			chansPerOutputSpw_p += 1;
			tailOfChansforLastSpw_p = totalNumberOfOutputChannels - chansPerOutputSpw_p*(nspws_p-1);
		}
		else
		{
			tailOfChansforLastSpw_p = chansPerOutputSpw_p;
		}

		if (bufferMode_p)
		{
			writeOutputPlanesComplex_p = &MSTransformManager::bufferOutputPlanesInSlices;
			writeOutputPlanesFloat_p = &MSTransformManager::bufferOutputPlanesInSlices;
		}
		else
		{
			writeOutputPlanesComplex_p = &MSTransformManager::writeOutputPlanesInSlices;
			writeOutputPlanesFloat_p = &MSTransformManager::writeOutputPlanesInSlices;
		}

		separateSpwSubtable();
		separateFeedSubtable();
		separateSourceSubtable();
		separateSyscalSubtable();
		separateFreqOffsetSubtable();
		separateCalDeviceSubtable();
		separateSysPowerSubtable();

		// CAS-5404. DDI sub-table has to be re-indexed after separating SPW sub-table
		if (not combinespws_p) reindexDDISubTable();
	}
	else
	{
		if (bufferMode_p)
		{
			writeOutputPlanesComplex_p = &MSTransformManager::bufferOutputPlanes;
			writeOutputPlanesFloat_p = &MSTransformManager::bufferOutputPlanes;
		}
		else
		{
			writeOutputPlanesComplex_p = &MSTransformManager::writeOutputPlanesInBlock;
			writeOutputPlanesFloat_p = &MSTransformManager::writeOutputPlanesInBlock;
		}
	}

	// Generate Iterator
	setIterationApproach();
	generateIterator();

	return;
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
IPosition MSTransformManager::getShape()
{
	return getTransformedShape(visibilityIterator_p->getVisBuffer());
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
IPosition MSTransformManager::getTransformedShape(vi::VisBuffer2 *visBuffer)
{
	IPosition outputCubeShape(3);

	// Correlations
	outputCubeShape(0) = visBuffer->nCorrelations();

	// Rows
	outputCubeShape(2) = nRowsToAdd_p;

	// Channels
	if (nspws_p > 1)
	{
		outputCubeShape(1) = chansPerOutputSpw_p;
	}
	else if (combinespws_p)
	{
		outputCubeShape(1) = inputOutputSpwMap_p[0].second.NUM_CHAN;
	}
	else if (regridding_p)
	{
		int inputSpw = visBuffer->spectralWindows()(0);
		outputCubeShape(1) = inputOutputSpwMap_p[inputSpw].second.NUM_CHAN;
	}
	else if (channelAverage_p)
	{
		int inputSpw = visBuffer->spectralWindows()(0);
		outputCubeShape(1) = numOfOutChanMap_p[inputSpw];
	}
	else
	{
		outputCubeShape(1) = visBuffer->nChannels();
	}

	return outputCubeShape;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::propagateWeights(bool on)
{

	if (on)
	{
		// Used by SPW combination
		fillWeightsPlane_p = &MSTransformManager::fillWeightsPlane;
		normalizeWeightsPlane_p = &MSTransformManager::normalizeWeightsPlane;

		// Used by channel average
		setWeightsPlaneByReference_p = &MSTransformManager::setWeightsPlaneByReference;
		setWeightStripeByReference_p = &MSTransformManager::setWeightStripeByReference;
	}
	else
	{
		// Used by SPW combination
		fillWeightsPlane_p = &MSTransformManager::dontfillWeightsPlane;
		normalizeWeightsPlane_p = &MSTransformManager::dontNormalizeWeightsPlane;

		// Used by channel average
		setWeightsPlaneByReference_p = &MSTransformManager::dontsetWeightsPlaneByReference;
		setWeightStripeByReference_p = &MSTransformManager::dontSetWeightStripeByReference;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setBufferMode(bool on)
{
	bufferMode_p = on;

	if (nspws_p > 1)
	{
		if (bufferMode_p)
		{
			writeOutputPlanesComplex_p = &MSTransformManager::bufferOutputPlanesInSlices;
			writeOutputPlanesFloat_p = &MSTransformManager::bufferOutputPlanesInSlices;
		}
		else
		{
			writeOutputPlanesComplex_p = &MSTransformManager::writeOutputPlanesInSlices;
			writeOutputPlanesFloat_p = &MSTransformManager::writeOutputPlanesInSlices;
		}
	}
	else
	{
		if (bufferMode_p)
		{
			writeOutputPlanesComplex_p = &MSTransformManager::bufferOutputPlanes;
			writeOutputPlanesFloat_p = &MSTransformManager::bufferOutputPlanes;
		}
		else
		{
			writeOutputPlanesComplex_p = &MSTransformManager::writeOutputPlanesInBlock;
			writeOutputPlanesFloat_p = &MSTransformManager::writeOutputPlanesInBlock;
		}
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setChannelAverageKernel(unsigned int mode)
{
	switch (mode)
	{
		case MSTransformations::spectrum:
		{
			averageKernelComplex_p = &MSTransformManager::weightAverageKernel;
			averageKernelFloat_p = &MSTransformManager::weightAverageKernel;
			break;
		}
		case MSTransformations::flags:
		{
			averageKernelComplex_p = &MSTransformManager::flagAverageKernel;
			averageKernelFloat_p = &MSTransformManager::flagAverageKernel;
			break;
		}
		case MSTransformations::cumSum:
		{
			averageKernelComplex_p = &MSTransformManager::cumSumKernel;
			averageKernelFloat_p = &MSTransformManager::cumSumKernel;
			break;
		}
		case MSTransformations::flagSpectrum:
		{
			averageKernelComplex_p = &MSTransformManager::flagWeightAverageKernel;
			averageKernelFloat_p = &MSTransformManager::flagWeightAverageKernel;
			break;
		}
		case MSTransformations::flagCumSum:
		{
			averageKernelComplex_p = &MSTransformManager::flagCumSumKernel;
			averageKernelFloat_p = &MSTransformManager::flagCumSumKernel;
			break;
		}
		case MSTransformations::flagsNonZero:
		{
			averageKernelComplex_p = &MSTransformManager::flagNonZeroAverageKernel;
			averageKernelFloat_p = &MSTransformManager::flagNonZeroAverageKernel;
			break;
		}
		case MSTransformations::flagSpectrumNonZero:
		{
			averageKernelComplex_p = &MSTransformManager::flagWeightNonZeroAverageKernel;
			averageKernelFloat_p = &MSTransformManager::flagWeightNonZeroAverageKernel;
			break;
		}
		case MSTransformations::flagCumSumNonZero:
		{
			averageKernelComplex_p = &MSTransformManager::flagCumSumNonZeroKernel;
			averageKernelFloat_p = &MSTransformManager::flagCumSumNonZeroKernel;
			break;
		}
		default:
		{
			averageKernelComplex_p = &MSTransformManager::simpleAverageKernel;
			averageKernelFloat_p = &MSTransformManager::simpleAverageKernel;
			break;
		}
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setSmoothingKernel(unsigned int mode)
{
	switch (mode)
	{
		case MSTransformations::plainSmooth:
		{
			smoothKernelComplex_p = &MSTransformManager::plainSmooth;
			smoothKernelFloat_p = &MSTransformManager::plainSmooth;
			break;
		}
		case MSTransformations::plainSmoothSpectrum:
		{
			smoothKernelComplex_p = &MSTransformManager::plainSmoothSpectrum;
			smoothKernelFloat_p = &MSTransformManager::plainSmoothSpectrum;
			break;
		}
		default:
		{
			smoothKernelComplex_p = &MSTransformManager::plainSmooth;
			smoothKernelFloat_p = &MSTransformManager::plainSmooth;
			break;
		}
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setSmoothingFourierKernel(unsigned int mode)
{
  if (smoothFourier_p) {
    switch (mode)
    {
      case MSTransformations::plainSmooth:
      {
        //logger_p << "Set smoothing kernel to smoothFourier" << LogIO::POST;
        transformStripeOfDataComplex_p = &MSTransformManager::smoothFourierComplex;
        transformStripeOfDataFloat_p = &MSTransformManager::smoothFourierFloat;
        break;
      }
      case MSTransformations::plainSmoothSpectrum:
      {
        //logger_p << "Set smoothing kernel to smooth (for weight propagation)" << LogIO::POST;
        transformStripeOfDataComplex_p = &MSTransformManager::smooth;
        transformStripeOfDataFloat_p = &MSTransformManager::smooth;
        break;
      }
      default:
      {
        transformStripeOfDataComplex_p = &MSTransformManager::smoothFourierComplex;
        transformStripeOfDataFloat_p = &MSTransformManager::smoothFourierFloat;
        break;
      }
    }
  }

  return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::initDataSelectionParams()
{
    MSSelection mssel;

    if (reindex_p)
    {
        if (!observationSelection_p.empty())
        {
            mssel.setObservationExpr(observationSelection_p);
            Vector<int> observationList = mssel.getObservationList(inputMs_p);
            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					        << "Selected Observations Ids are " << observationList << LogIO::POST;

            for (unsigned int index=0; index < observationList.size(); index++)
            {
                inputOutputObservationIndexMap_p[observationList(index)] = index;
            }
        }

        if (!arraySelection_p.empty())
        {
            mssel.setArrayExpr(arraySelection_p);
            Vector<int> arrayList = mssel.getSubArrayList(inputMs_p);
            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					        << "Selected Arrays Ids are " << arrayList << LogIO::POST;

            for (unsigned int index=0; index < arrayList.size(); index++)
            {
                inputOutputArrayIndexMap_p[arrayList(index)] = index;
            }
        }

        if (!scanSelection_p.empty())
        {
            mssel.setScanExpr(scanSelection_p);
            Vector<int> scanList = mssel.getScanList(inputMs_p);
            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					        << "Selected Scans Ids are " << scanList << LogIO::POST;

            for (unsigned int index=0; index < scanList.size(); index++)
            {
                inputOutputScanIndexMap_p[scanList(index)] = index;
            }
        }

        if (!scanIntentSelection_p.empty())
        {
            mssel.setStateExpr(scanIntentSelection_p);
            Vector<int> scanIntentList = mssel.getStateObsModeList(inputMs_p);
            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					        << "Selected Scans Intents Ids are " << scanIntentList << LogIO::POST;

            for (unsigned int index=0; index < scanIntentList.size(); index++)
            {
                inputOutputScanIntentIndexMap_p[scanIntentList(index)] = index;
            }
        }

        if (!fieldSelection_p.empty())
        {
            mssel.setFieldExpr(fieldSelection_p);
            Vector<int> fieldList = mssel.getFieldList(inputMs_p);
            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
					        << "Selected Fields Ids are " << fieldList << LogIO::POST;

            for (unsigned int index=0; index < fieldList.size(); index++)
            {
                inputOutputFieldIndexMap_p[fieldList(index)] = index;
            }
        }
    }


    if (!spwSelection_p.empty())
    {
        mssel.setSpwExpr(spwSelection_p);
        Matrix<int> spwchan = mssel.getChanList(inputMs_p);

        // Get the DD IDs of this spw selection
        Vector<int> spwddi = mssel.getSPWDDIDList(inputMs_p);

        // Take into account the polarization selections
        if (!polarizationSelection_p.empty()){
            mssel.setPolnExpr(polarizationSelection_p.c_str());
            Vector<int> polddi = mssel.getDDIDList(inputMs_p);
            if (polddi.size() > 0){
                // make an intersection
                Vector<int> commonDDI = set_intersection(spwddi, polddi);
                unsigned int nddids = commonDDI.size();
                if (nddids > 0){
                    spwddi.resize(nddids);
                    for (unsigned int ii = 0; ii < nddids; ++ii){
                        spwddi[ii] = commonDDI[ii];
                    }
                }
            }
        }

        unsigned int nddi = spwddi.size();
        int ddid;
        logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				        << "Selected SPWs Ids are " << spwchan << LogIO::POST;
        // Example of MS with repeated SPW ID in DD table:
        // DD	POL		SPW
        //	0	0		0 (RR)
        //	1	1		0 (LL)
        //	2	2		1 (RR,LL)
        //	3	3		2 (RR,LL,RL,LR)
        // example of selection: spw=0,1 correlation=RR, so selected DDs are
        //	DD	POL		SPW
        //	0	0		0
        //	2	2		1

        // Do the mapping of DD between input and output
        if (reindex_p)
        {
            for(unsigned int selection_ii=0;selection_ii<nddi;selection_ii++)
            {
                // Get dd id and set the input-output dd map
                // This will only be used to write the DD ids in the main table
                ddid = spwddi[selection_ii];
                inputOutputDDIndexMap_p[ddid] = selection_ii + ddiStart_p;
            }
        }

        IPosition shape = spwchan.shape();
        unsigned int nSelections = shape[0];
        int spw,channelStart,channelStop,channelStep,channelWidth;
        if (channelSelector_p == NULL) channelSelector_p = new vi::FrequencySelectionUsingChannels();

        // Do the spw mapping between input and output
        unsigned int outputSpwIndex = 0;
        for(unsigned int selection_i=0;selection_i<nSelections;selection_i++)
        {
            // Get spw id and set the input-output spw map
            spw = spwchan(selection_i,0);

            // Set the channel selection ()
            channelStart = spwchan(selection_i,1);
            channelStop = spwchan(selection_i,2);
            channelStep = spwchan(selection_i,3);
            // number of channels to select, starting with first selected channel:
            channelWidth = 1 + floor(float(channelStop - channelStart) / float(channelStep));
            channelSelector_p->add (spw, channelStart, channelWidth, channelStep);

            if (numOfSelChanMap_p.find(spw) == numOfSelChanMap_p.end())
            {
                if (reindex_p)
                {
                    inputOutputSPWIndexMap_p[spw] = outputSpwIndex + ddiStart_p;

                    outputInputSPWIndexMap_p[outputSpwIndex] = spw;
                }

                numOfSelChanMap_p[spw] = channelWidth;

                outputSpwIndex ++;

                inputOutputChanIndexMap_p[spw].clear(); // Accesing the vector creates it
            }
            else
            {
                numOfSelChanMap_p[spw] += channelWidth;
            }

            for (int inpChan=channelStart;inpChan<=channelStop;inpChan += channelStep)
            {
                inputOutputChanIndexMap_p[spw].push_back(inpChan);
            }
        }
    }

    // jagonzal: must fill numOfSelChanMap_p
    else
    {
        spwSelection_p = "*";
        mssel.setSpwExpr(spwSelection_p);
        Matrix<int> spwchan = mssel.getChanList(inputMs_p);

        IPosition shape = spwchan.shape();
        unsigned int nSelections = shape[0];
        int spw,channelStart,channelStop,channelWidth;
        for(unsigned int selection_i=0;selection_i<nSelections;selection_i++)
        {
            // Get spw id and set the input-output spw map
            spw = spwchan(selection_i,0);

            // Set the channel selection ()
            channelStart = spwchan(selection_i,1);
            channelStop = spwchan(selection_i,2);
            channelWidth = channelStop-channelStart+1;
            numOfSelChanMap_p[spw] = channelWidth;
        }

        // CAS-8631: Even w/o spw selection MSTransformDataHandler sets spws selection to *
        //           in order to obtain the SPW-DDI list. It turns out that sometimes the
        //           output DDI sub-table is resorted, for instance in case of non-monotonic
        //           DDI-SPW relation,  therefore it is necessary to map input-output DDIS
        if (reindex_p)
        {
            Vector<int> spwddi = mssel.getSPWDDIDList(inputMs_p);

            int ddid;
            unsigned int nddi = spwddi.size();
            for(unsigned int selection_ii=0;selection_ii<nddi;selection_ii++)
            {
                // Get dd id and set the input-output dd map
                // This will only be used to write the DD ids in the main table
                ddid = spwddi[selection_ii];
                inputOutputDDIndexMap_p[ddid] = selection_ii + ddiStart_p;
            }
        }

        spwSelection_p = "";
    }

    // If we have channel average we have to populate the freqbin map
    if (channelAverage_p)
    {
        if (!spwSelection_p.empty())
        {
            mssel.setSpwExpr(spwSelection_p);
        }
        else
        {
            mssel.setSpwExpr("*");
        }

        //Vector<Int> spwList = mssel.getSpwList(inputMs_p);
        Matrix<int> spwchan = mssel.getChanList(inputMs_p);

        // jagonzal (CAS-7149): Have to remove duplicates: With multiple pols per SPW
        // each SPWId appears various (see times test_chanavg_spw_with_diff_pol_shape)
        vector<int> noDupSpwList;
        for (size_t idx=0;idx < spwchan.nrow(); idx++)
        {
            if (find(noDupSpwList.begin(),noDupSpwList.end(),spwchan(idx,0)) == noDupSpwList.end())
            {
                noDupSpwList.push_back(spwchan(idx,0));
            }
        }

        //spwList.resize(noDupSpwList.size());
        //for (uInt idx=0;idx < noDupSpwList.size(); idx++) spwList(idx) = noDupSpwList[idx];
        Vector<int> spwList(noDupSpwList);

        if (freqbin_p.size() == 1)
        {
            if(combinespws_p)
            {
                unsigned int spwAfterComb = 0;
                freqbinMap_p[spwAfterComb] = freqbin_p(spwAfterComb);
            }
            else
            {
                // jagonzal (CAS-8018): Update chanbin, otherwise there is a problem with dropped channels
                int freqbin = freqbin_p(0);
                freqbin_p.resize(spwList.size(),true);
                freqbin_p = freqbin;

                for (size_t spw_i=0;spw_i<spwList.size();spw_i++)
                {
                    freqbinMap_p[spwList(spw_i)] = freqbin_p(spw_i);

                    // jagonzal (new WEIGHT/SIGMA convention)
                    // jagonzal (CAS-7149): Cut chanbin to not exceed n# selected channels
                    if (freqbin_p(spw_i) > (int)numOfSelChanMap_p[spwList(spw_i)])
                    {
                        logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
							             << "Number of selected channels " << numOfSelChanMap_p[spwList(spw_i)]
							                                                                    << " for SPW " << spwList(spw_i)
							                                                                    << " is smaller than specified chanbin " << freqbin_p(spw_i) << endl
							                                                                    << "Setting chanbin to " << numOfSelChanMap_p[spwList(spw_i)]
							                                                                                                                  << " for SPW " << spwList(spw_i)
							                                                                                                                  << LogIO::POST;
                        freqbinMap_p[spwList(spw_i)] = numOfSelChanMap_p[spwList(spw_i)];
                        newWeightFactorMap_p[spwList(spw_i)] = numOfSelChanMap_p[spwList(spw_i)];
                        // jagonzal (CAS-8018): Update chanbin, otherwise there is a problem with dropped channels
                        freqbin_p(spw_i) = numOfSelChanMap_p[spwList(spw_i)];
                    }
                    else
                    {
                        newWeightFactorMap_p[spwList(spw_i)] = freqbin_p(spw_i);
                    }
                }
            }
        }
        else
        {
            if (spwList.size() != freqbin_p.size())
            {
                logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
						        << "Number of frequency bins ( "
						        << freqbin_p.size() << " ) different from number of selected spws ( "
						        << spwList.size() << " )" << LogIO::POST;
            }
            else
            {
                for (size_t spw_i=0;spw_i<spwList.size();spw_i++)
                {
                    freqbinMap_p[spwList(spw_i)] = freqbin_p(spw_i);
                    // jagonzal (new WEIGHT/SIGMA convention)
                    // jagonzal (CAS-7149): Cut chanbin to not exceed n# selected channels
                    if (freqbin_p(spw_i) > (int)numOfSelChanMap_p[spwList(spw_i)])
                    {
                        logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
								        << "Number of selected channels " << numOfSelChanMap_p[spwList(spw_i)]
								                                                               << " for SPW " << spwList(spw_i)
								                                                               << " is smaller than specified chanbin " << freqbin_p(spw_i) << endl
								                                                               << "Setting chanbin to " << numOfSelChanMap_p[spwList(spw_i)]
								                                                                                                             << " for SPW " << spwList(spw_i)
								                                                                                                             << LogIO::POST;
                        freqbinMap_p[spwList(spw_i)] = numOfSelChanMap_p[spwList(spw_i)];
                        newWeightFactorMap_p[spwList(spw_i)] = numOfSelChanMap_p[spwList(spw_i)];
                        // jagonzal (CAS-8018): Update chanbin, otherwise there is a problem with dropped channels
                        freqbin_p(spw_i) = numOfSelChanMap_p[spwList(spw_i)];
                    }
                    else
                    {
                        newWeightFactorMap_p[spwList(spw_i)] = freqbin_p(spw_i);
                    }
                }
            }
        }
    }

    if (!polarizationSelection_p.empty())
    {
        mssel.setPolnExpr(polarizationSelection_p.c_str());
        Vector <Vector <Slice> > correlationSlices;
        mssel.getCorrSlices(correlationSlices,inputMs_p);
        logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				        << "Selected correlations are " << correlationSlices << LogIO::POST;

        if (channelSelector_p == NULL) channelSelector_p = new vi::FrequencySelectionUsingChannels();

        channelSelector_p->addCorrelationSlices(correlationSlices);

        // Get the DDs related to the polarization selection
        // when there is no spw selection
        if (spwSelection_p.empty() and reindex_p)
        {
            std::vector<int> polddids = mssel.getDDIDList(inputMs_p).tovector();
            // The output from MSSelection might not be sorted
            std::sort(polddids.begin(), polddids.end());

            // Make the in/out DD mapping
            size_t nddids = polddids.size();
            int dd;
            for(size_t ii=0;ii<nddids;ii++)
            {
                // Get dd id and set the input-output dd map
                dd = polddids[ii];
                inputOutputDDIndexMap_p[dd] = ii + ddiStart_p;
            }

        }

    }

    return;
}

// -----------------------------------------------------------------------
// Method to initialize the reference frame transformation parameters
// -----------------------------------------------------------------------
void MSTransformManager::initRefFrameTransParams()
{
  inputReferenceFrame_p = determineInputRefFrame();

  // Parse output reference frame
  refFrameTransformation_p = true;
  radialVelocityCorrection_p = false;
  if(outputReferenceFramePar_p.empty()) {
    outputReferenceFrame_p = inputReferenceFrame_p;
  }
  // CAS-6778: Support for new ref. frame SOURCE that requires radial velocity correction
  else if (outputReferenceFramePar_p == "SOURCE") {
    outputReferenceFrame_p = MFrequency::GEO;
    radialVelocityCorrection_p = true;
  } else if(!MFrequency::getType(outputReferenceFrame_p, outputReferenceFramePar_p)) {
    logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
	     << "Problem parsing output reference frame:" << outputReferenceFramePar_p
	     << LogIO::EXCEPTION;
  }

  if (outputReferenceFrame_p == inputReferenceFrame_p) {
    refFrameTransformation_p = false;
  }

  // Determine observatory position from the first row in the observation sub-table of the output (selected) MS
  MSObservation observationTable;
  if (userBufferMode_p) {
    observationTable = selectedInputMs_p->observation();
  } else {
    observationTable = outputMs_p->observation();
  }
  MSObservationColumns observationCols(observationTable);
  std::string observatoryName = observationCols.telescopeName()(0);
  MeasTable::Observatory(observatoryPosition_p,observatoryName);

  // jagonzal: This conversion is needed only for cosmetic reasons
  // observatoryPosition_p=MPosition::Convert(observatoryPosition_p, MPosition::ITRF)();

  // Determine observation time from the first row in the selected MS
  referenceTime_p = selectedInputMsCols_p->timeMeas()(0);

  // Access FIELD cols to get phase center and radial velocity
  inputMSFieldCols_p = std::make_shared<MSFieldColumns>(selectedInputMs_p->field());

  phaseCenter_p = determinePhaseCenter();
}

/**
 * Determine input reference frame from the first row in the SPW 8
 * sub-table of the output/selected MS.
 * Helper for the initialization of the reference frame transformations
 *
 * @return Reference frame of output/selected MS.
 */
casacore::MFrequency::Types MSTransformManager::determineInputRefFrame() {
  MSSpectralWindow spwTable;
  if (userBufferMode_p)	{
    spwTable = selectedInputMs_p->spectralWindow();
  } else {
    spwTable = outputMs_p->spectralWindow();
  }
  MSSpWindowColumns spwCols(spwTable);

  casacore::MFrequency::Types result;
  if (reindex_p) {
    result = MFrequency::castType(spwCols.measFreqRef()(0));
  } else {
    int firstSelectedDDI = selectedInputMsCols_p->dataDescId()(0);
    MSDataDescription ddiTable = outputMs_p->dataDescription();
    MSDataDescColumns ddiCols(ddiTable);
    int firstSelectedSPW = ddiCols.spectralWindowId()(firstSelectedDDI);
    result = MFrequency::castType(spwCols.measFreqRef()(firstSelectedSPW));
  }

  return result;
}

/**
 * Determine phase center from output/selected MS.
 * Helper for the initialization of the reference frame transformations
 *
 * @return phase center from output/selected MS.
 */
casacore::MDirection MSTransformManager::determinePhaseCenter() {
  casacore::MDirection result;

  // Determine phase center
  if (phaseCenterPar_p->type() == casac::variant::INT) {
    int fieldIdForPhaseCenter = phaseCenterPar_p->toInt();

    if (fieldIdForPhaseCenter >= (int)inputMSFieldCols_p->nrow() ||
	fieldIdForPhaseCenter < 0) {
      logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
	       << "Selected FIELD_ID to determine phase center does not exist "
	       << LogIO::POST;
    } else {
      // CAS-6778: Support for new ref. frame SOURCE that requires radial velocity correction
      if (radialVelocityCorrection_p) {
	radialVelocity_p = inputMSFieldCols_p->radVelMeas(fieldIdForPhaseCenter,
							  referenceTime_p.get("s").getValue());
	result = inputMSFieldCols_p->phaseDirMeas(fieldIdForPhaseCenter,
							 referenceTime_p.get("s").getValue());
      } else {
	result = inputMSFieldCols_p->phaseDirMeasCol()(fieldIdForPhaseCenter)(IPosition(1,0));
      }
    }
  } else {
    std::string phaseCenter = phaseCenterPar_p->toString(true);

    // Determine phase center from the first row in the FIELD sub-table of the output
    // (selected) MS
    if (phaseCenter.empty()) {
      std::shared_ptr<MSFieldColumns> fieldCols;
      if (userBufferMode_p) {
	fieldCols = inputMSFieldCols_p;
      } else {
	MSField fieldTable = outputMs_p->field();
	fieldCols = std::make_shared<MSFieldColumns>(fieldTable);
      }

      // CAS-8870: Mstransform with outframe=’SOURCE’ crashes because of ephemeris type
      int firstSelectedField = selectedInputMsCols_p->fieldId()(0);
      if (inputOutputFieldIndexMap_p.find(firstSelectedField) !=
	  inputOutputFieldIndexMap_p.end()) {
	firstSelectedField = inputOutputFieldIndexMap_p[firstSelectedField];
      }

      // CAS-6778: Support for new ref. frame SOURCE that requires radial velocity correction
      if (radialVelocityCorrection_p) {
	radialVelocity_p = fieldCols->radVelMeas(firstSelectedField, referenceTime_p.get("s").getValue());

	if (radialVelocity_p.getRef().getType() != MRadialVelocity::GEO) {
	  logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
		   << "Cannot perform radial velocity correction with ephemerides attached "
		   << "to first selected field " << firstSelectedField << " of type "
		   << MRadialVelocity::showType(radialVelocity_p.getRef().getType())
		   << ".\nType needs to be GEO."
		   << LogIO::EXCEPTION;
	}

	result = fieldCols->phaseDirMeas(firstSelectedField,referenceTime_p.get("s").getValue());
      } else {
	result = fieldCols->phaseDirMeasCol()(firstSelectedField)(IPosition(1,0));
      }
    } else {
      // Parse phase center
      if(!casaMDirection(phaseCenter, result)) {
	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
		 << "Cannot interpret phase center " << phaseCenter << LogIO::POST;
      }
    }
  }

  return result;
}

// -----------------------------------------------------------------------
// Method to re-grid each SPW separately in the SPW sub-table
// It also sets the input/output frequency arrays to be used by the interpolations
// -----------------------------------------------------------------------
void MSTransformManager::regridSpwSubTable()
{
  // Access Spectral Window sub-table
  MSSpectralWindow spwTable = outputMs_p->spectralWindow();
  auto nInputSpws = spwTable.nrow();
  MSSpWindowColumns spwCols(spwTable);

  // Access columns which have to be modified
  ArrayColumn<double> chanFreqCol = spwCols.chanFreq();
  ArrayColumn<double> chanWidthCol = spwCols.chanWidth();
  ArrayColumn<double> effectiveBWCol = spwCols.effectiveBW();
  ArrayColumn<double> resolutionCol = spwCols.resolution();
  ScalarColumn<int> numChanCol = spwCols.numChan();
  ScalarColumn<double> refFrequencyCol = spwCols.refFrequency();
  ScalarColumn<double> totalBandwidthCol = spwCols.totalBandwidth();
  ScalarColumn<int> measFreqRefCol = spwCols.measFreqRef();

  int spwId;
  for(rownr_t spw_idx=0; spw_idx<nInputSpws; ++spw_idx) {
    if (outputInputSPWIndexMap_p.size() > 0) {
      spwId = outputInputSPWIndexMap_p[spw_idx];
    } else {
      spwId = spw_idx;
    }

    // jagonzal: Skip this SPW in non-reindex mode
    if ((!reindex_p) and (numOfSelChanMap_p.find(spwId) == numOfSelChanMap_p.end()))
      continue;

    logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	     << "Regridding SPW with Id " <<  spwId << LogIO::POST;

    // Get input frequencies and widths
    Vector<double> originalChanFreq(chanFreqCol(spw_idx));
    Vector<double> originalChanWidth(chanWidthCol(spw_idx));

    // Calculate output SPW
    Vector<double> regriddedCHAN_FREQ;
    Vector<double> regriddedCHAN_WIDTH;
    Vector<double> inputCHAN_FREQ;
    Vector<double> inputCHAN_WIDTH;
    regridSpwAux(spwId, MFrequency::castType(spwCols.measFreqRef()(spw_idx)),
		 originalChanFreq, originalChanWidth,
		 inputCHAN_FREQ, inputCHAN_WIDTH,
		 regriddedCHAN_FREQ, regriddedCHAN_WIDTH, string("Input"));
    spwInfo inputSpw(inputCHAN_FREQ, inputCHAN_WIDTH);
    spwInfo outputSpw(regriddedCHAN_FREQ, regriddedCHAN_WIDTH);

    // Set the output SPW characteristics in the SPW sub-table
    numChanCol.put(spw_idx, outputSpw.NUM_CHAN);
    chanFreqCol.put(spw_idx, outputSpw.CHAN_FREQ);
    chanWidthCol.put(spw_idx, outputSpw.CHAN_WIDTH);
    effectiveBWCol.put(spw_idx, outputSpw.EFFECTIVE_BW);
    resolutionCol.put(spw_idx, outputSpw.RESOLUTION);
    refFrequencyCol.put(spw_idx, outputSpw.REF_FREQUENCY);
    totalBandwidthCol.put(spw_idx, outputSpw.TOTAL_BANDWIDTH);

    // CAS-6778: Support for new ref. frame SOURCE that requires radial velocity correction
    if(outputReferenceFrame_p==MFrequency::GEO) {
      // i.e. outframe was GEO or SOURCE
      measFreqRefCol.put(spw_idx, (int)MFrequency::REST);
    } else {
      measFreqRefCol.put(spw_idx, (int)outputReferenceFrame_p);
    }

    // Add input-output SPW pair to map
    inputOutputSpwMap_p[spwId] = std::make_pair(inputSpw,outputSpw);

    // Prepare frequency transformation engine for the reference time
    if (fftShiftEnabled_p) {
      MFrequency::Ref inputFrameRef(inputReferenceFrame_p,
				    MeasFrame(phaseCenter_p, observatoryPosition_p, referenceTime_p));
      MFrequency::Ref outputFrameRef(outputReferenceFrame_p,
				     MeasFrame(phaseCenter_p, observatoryPosition_p, referenceTime_p));
      refTimeFreqTransEngine_p = MFrequency::Convert(MSTransformations::Hz, inputFrameRef, outputFrameRef);

      for(unsigned int chan_idx=0; chan_idx < inputOutputSpwMap_p[spwId].first.CHAN_FREQ.size();
	  ++chan_idx) {
	inputOutputSpwMap_p[spwId].first.CHAN_FREQ_aux[chan_idx] =
	  refTimeFreqTransEngine_p(inputOutputSpwMap_p[spwId].first.CHAN_FREQ[chan_idx]).
	  get(MSTransformations::Hz).getValue();
      }
    }
  }
}

// -----------------------------------------------------------------------
// Method to combine and re-grid the SPW sub-table
// It also sets the input/output frequency arrays to be used by the interpolations
// -----------------------------------------------------------------------
void MSTransformManager::regridAndCombineSpwSubtable()
{
    /// Determine input SPW structure ////////////////////

    // Access Spectral Window sub-table
    MSSpectralWindow spwTable = outputMs_p->spectralWindow();
    auto nInputSpws = spwTable.nrow();
    MSSpWindowColumns spwCols(spwTable);

    // Access columns which have to be modified
    ArrayColumn<double> chanFreqCol = spwCols.chanFreq();
    ArrayColumn<double> chanWidthCol = spwCols.chanWidth();
    ArrayColumn<double> effectiveBWCol = spwCols.effectiveBW();
    ArrayColumn<double> resolutionCol = spwCols.resolution();
    ScalarColumn<int> numChanCol = spwCols.numChan();
    ScalarColumn<double> refFrequencyCol = spwCols.refFrequency();
    ScalarColumn<double> totalBandwidthCol = spwCols.totalBandwidth();
    ScalarColumn<int> measFreqRefCol = spwCols.measFreqRef();

    // Create list of input channels
    vector<channelInfo> inputChannels;
    for(rownr_t spw_idx=0; spw_idx<nInputSpws; spw_idx++)
    {
    	int spwId;
		if (outputInputSPWIndexMap_p.size())
		{
			spwId = outputInputSPWIndexMap_p[spw_idx];
		}
		else
		{
			spwId = spw_idx;
		}

		// jagonzal: Skip this SPW in non-reindex mode
    	if ((!reindex_p) and (numOfSelChanMap_p.find(spw_idx) == numOfSelChanMap_p.end())) continue;

    	Vector<double> originalChanFreq(chanFreqCol(spw_idx));
    	Vector<double> originalChanWidth(chanWidthCol(spw_idx));
    	Vector<double> inputEffectiveBW(effectiveBWCol(spw_idx));
    	Vector<double> inputResolution(resolutionCol(spw_idx));
    	unsigned int nChannels = originalChanFreq.size();

    	for (unsigned int chan_idx=0;chan_idx<nChannels;chan_idx++)
    	{
    		channelInfo channelInfo_idx;
    		channelInfo_idx.SPW_id = spwId;

    		channelInfo_idx.inpChannel = chan_idx;
    		channelInfo_idx.CHAN_FREQ = originalChanFreq(chan_idx);
    		channelInfo_idx.CHAN_WIDTH = originalChanWidth(chan_idx);
    		channelInfo_idx.EFFECTIVE_BW = inputEffectiveBW(chan_idx);
    		channelInfo_idx.RESOLUTION = inputResolution(chan_idx);

    		inputChannels.push_back(channelInfo_idx);
    	}
    }

    // Sort input channels
    sort (inputChannels.begin(), inputChannels.end());

    /// Determine combined SPW structure ///////////////////

    // Determine combined SPWs
    logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	     << "Calculate combined SPW frequencies" << LogIO::POST;

    Vector<double> combinedCHAN_FREQ;
    Vector<double> combinedCHAN_WIDTH;
    std::vector<std::vector<int> > averageWhichChan;
    std::vector<std::vector<int> > averageWhichSPW;
    std::vector<std::vector<double> > averageChanFrac;
    MSTransformRegridder::combineSpws(logger_p,outMsName_p,Vector<int>(1,-1),
    								  combinedCHAN_FREQ,combinedCHAN_WIDTH,
									  averageWhichChan, averageWhichSPW, averageChanFrac, true);

	// Create list of combined channels
	vector<channelInfo> combinedChannels;
	unsigned int nCombinedChannels = combinedCHAN_FREQ.size();
	for (unsigned int chan_idx=0;chan_idx<nCombinedChannels;chan_idx++)
	{
		channelInfo channelInfo_idx;
		channelInfo_idx.SPW_id = 0;
		channelInfo_idx.inpChannel = chan_idx;
		channelInfo_idx.CHAN_FREQ = combinedCHAN_FREQ(chan_idx);
		channelInfo_idx.CHAN_WIDTH = combinedCHAN_WIDTH(chan_idx);
		channelInfo_idx.EFFECTIVE_BW = combinedCHAN_WIDTH(chan_idx);
		channelInfo_idx.RESOLUTION = combinedCHAN_WIDTH(chan_idx);
		channelInfo_idx.contribFrac = averageChanFrac.at(chan_idx);
		channelInfo_idx.contribSPW_id = averageWhichSPW.at(chan_idx);
		channelInfo_idx.contribChannel = averageWhichChan.at(chan_idx);
		combinedChannels.push_back(channelInfo_idx);
	}

	// create list of input overlapping channels per combined channel
	// note combineSpws has an edge case growing channels for slight overlap on edges,
	// there the overlap is 1 even though combchannel->overlap(inputchannel) is slightly smaller than 1
	inputOutputChanFactorMap_p.clear();

	for (auto combChanIter = combinedChannels.begin(); combChanIter != combinedChannels.end(); combChanIter++)
	{
		for (auto k = 0lu; k < combChanIter->contribFrac.size(); k++)
		{
			// combineSpws sorts spw so we need to map back to input selection to get correct input spw
			unsigned int spw_idx = combChanIter->contribSPW_id[k];
			if (outputInputSPWIndexMap_p.size())
			{
				spw_idx = outputInputSPWIndexMap_p[spw_idx];
			}

			// jagonzal: Skip this SPW in non-reindex mode
	    	if ((!reindex_p) and (numOfSelChanMap_p.find(spw_idx) == numOfSelChanMap_p.end())) continue;

			inputOutputChanFactorMap_p[combChanIter->inpChannel].
			push_back(channelContribution(spw_idx, combChanIter->contribChannel[k], combChanIter->inpChannel, combChanIter->contribFrac[k]));
		}
	}

    /// Calculate output SPW ///////////////////////////////
    Vector<double> regriddedCHAN_FREQ;
    Vector<double> regriddedCHAN_WIDTH;
    Vector<double> inputCHAN_FREQ;
    Vector<double> inputCHAN_WIDTH;
    regridSpwAux(0,inputReferenceFrame_p,combinedCHAN_FREQ,combinedCHAN_WIDTH,inputCHAN_FREQ,inputCHAN_WIDTH,regriddedCHAN_FREQ,regriddedCHAN_WIDTH,string("Combined"));
    spwInfo inputSpw(inputCHAN_FREQ,inputCHAN_WIDTH);
    spwInfo outputSpw(regriddedCHAN_FREQ,regriddedCHAN_WIDTH);

    /// Modify SPW subtable ////////////////////////////////

    logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    		<< "Write output SPW subtable " << LogIO::POST;

    // Delete combined SPWs (reverse to preserve row number)
    unsigned int rowsToDelete = nInputSpws-1;
    for(int spw_idx=rowsToDelete; spw_idx>0; spw_idx--)
    {
    	spwTable.removeRow(spw_idx);
    }

    // Set the output SPW characteristics in the SPW sub-table
    numChanCol.put(0,outputSpw.NUM_CHAN);
    chanFreqCol.put(0, outputSpw.CHAN_FREQ);
    chanWidthCol.put(0,  outputSpw.CHAN_WIDTH);
    effectiveBWCol.put(0, outputSpw.EFFECTIVE_BW);
    resolutionCol.put(0, outputSpw.RESOLUTION);
    refFrequencyCol.put(0,outputSpw.REF_FREQUENCY);
    totalBandwidthCol.put(0,outputSpw.TOTAL_BANDWIDTH);
    measFreqRefCol.put(0,outputReferenceFrame_p);

    /// Add input-output SPW pair to map ///////////////////
    inputOutputSpwMap_p[0] = std::make_pair(inputSpw,outputSpw);

    // Prepare frequency transformation engine for the reference time
    if (fftShiftEnabled_p)
    {
    	MFrequency::Ref inputFrameRef(inputReferenceFrame_p,
    			MeasFrame(phaseCenter_p, observatoryPosition_p, referenceTime_p));
    	MFrequency::Ref outputFrameRef(outputReferenceFrame_p,
    			MeasFrame(phaseCenter_p, observatoryPosition_p, referenceTime_p));
    	refTimeFreqTransEngine_p = MFrequency::Convert(MSTransformations::Hz, inputFrameRef, outputFrameRef);

        for(unsigned int chan_idx=0; chan_idx<inputOutputSpwMap_p[0].first.CHAN_FREQ.size(); chan_idx++)
        {
        	inputOutputSpwMap_p[0].first.CHAN_FREQ_aux[chan_idx] =
		  refTimeFreqTransEngine_p(inputOutputSpwMap_p[0].first.CHAN_FREQ[chan_idx]).
		  get(MSTransformations::Hz).getValue();
        }
    }

    return;
}


// -----------------------------------------------------------------------
// Auxiliary method common whenever re-gridding is necessary (with or without combining
// the SPWs). It regrids one SPW.
// -----------------------------------------------------------------------
void MSTransformManager::regridSpwAux(int spwId, MFrequency::Types spwInputRefFrame,
				      Vector<double> &originalCHAN_FREQ,
				      Vector<double> &originalCHAN_WIDTH,
				      Vector<double> &inputCHAN_FREQ,
				      Vector<double> &inputCHAN_WIDTH,
				      Vector<double> &regriddedCHAN_FREQ,
				      Vector<double> &regriddedCHAN_WIDTH,
				      string msg)
{

  // Print characteristics of input SPW
  std::ostringstream oss;
  oss << msg;
  oss << " SPW: " << std::setw(5) << originalCHAN_FREQ.size()
      << " channels, first channel = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << originalCHAN_FREQ(0) << " Hz"
      << ", last channel = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << originalCHAN_FREQ(originalCHAN_FREQ.size() -1) << " Hz"
      << ", first width = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << originalCHAN_WIDTH(originalCHAN_WIDTH.size()-1) << " Hz"
      << ", last width = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << originalCHAN_WIDTH(originalCHAN_WIDTH.size()-1) << " Hz"
    ;

  logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__) << oss.str() << LogIO::POST;

  // Apply channel average if necessary
  if (freqbinMap_p.find(spwId) != freqbinMap_p.end()) {
    calculateIntermediateFrequencies(spwId,originalCHAN_FREQ,originalCHAN_WIDTH,inputCHAN_FREQ,inputCHAN_WIDTH);

    oss.str("");
    oss.clear();
    oss << "Averaged SPW: " << std::setw(5) << inputCHAN_WIDTH.size()
	<< " channels, first channel = "
	<< std::setprecision(9) << std::setw(14) << std::scientific
	<< inputCHAN_FREQ(0) << " Hz"
	<< ", last channel = "
	<< std::setprecision(9) << std::setw(14) << std::scientific
	<< inputCHAN_FREQ(inputCHAN_WIDTH.size() -1) << " Hz";
    logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	     << oss.str() << LogIO::POST;
  } else {
    numOfCombInputChanMap_p[spwId] = originalCHAN_FREQ.size();
    numOfCombInterChanMap_p[spwId] = originalCHAN_FREQ.size();
    inputCHAN_FREQ = originalCHAN_FREQ;
    inputCHAN_WIDTH = originalCHAN_WIDTH;
  }

  // Re-grid the output SPW to be uniform and change reference frame
  logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	   << "Calculate frequencies in output reference frame " << LogIO::POST;

  double weightScale;
  bool ret = MSTransformRegridder::calcChanFreqs(logger_p,
						 regriddedCHAN_FREQ, regriddedCHAN_WIDTH,
						 weightScale, inputCHAN_FREQ,
						 inputCHAN_WIDTH, phaseCenter_p,
						 spwInputRefFrame, referenceTime_p,
						 observatoryPosition_p, mode_p, nChan_p,
						 start_p, width_p, restFrequency_p,
						 outputReferenceFramePar_p,
						 velocityType_p,
						 true, // verbose
						 radialVelocity_p);

  if (!ret) {
    logger_p << LogIO::SEVERE << "calcChanFreqs failed, check input start and width parameters"
	     << LogIO::EXCEPTION;
  }

  std::ostringstream oss_debug;
  oss_debug << "after calcChanFreqs, phaseCenter_p=" << phaseCenter_p << endl
	    << " inputReferenceFrame_p=" << inputReferenceFrame_p << endl
	    << " referenceTime_p=" << referenceTime_p << endl
	    << " observatoryPosition_p=" << observatoryPosition_p << endl
	    << " mode_p=" << mode_p << endl
	    << " nChan_p=" << nChan_p << endl
	    << " start_p=" << start_p << endl
	    << " width_p=" << width_p << endl
	    << " restFrequency_p=" << restFrequency_p << endl
	    << " outputReferenceFrame_p=" << outputReferenceFrame_p << endl
	    << " velocityType_p=" << velocityType_p << endl
	    << " radialVelocity_p=" << radialVelocity_p;
  logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__) <<
    oss_debug.str() << LogIO::POST;

  // jagonzal (new WEIGHT/SIGMA convention in CASA 4.2.2)
  if (newWeightFactorMap_p.find(spwId) == newWeightFactorMap_p.end()) {
    newWeightFactorMap_p[spwId] = weightScale;
  } else {
    newWeightFactorMap_p[spwId] *= weightScale;
  }

  checkAndPreaverageChannelsIfNeeded(spwId, inputCHAN_FREQ, inputCHAN_WIDTH,
				     originalCHAN_FREQ, originalCHAN_WIDTH,
				     regriddedCHAN_FREQ, regriddedCHAN_WIDTH);

  // Print characteristics of output SPW
  oss.str("");
  oss.clear();
  oss << "Output SPW: " << std::setw(5) << regriddedCHAN_FREQ.size()
      << " channels, first channel = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << regriddedCHAN_FREQ(0) << " Hz"
      << ", last channel = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << regriddedCHAN_FREQ(regriddedCHAN_FREQ.size()-1) << " Hz"
      <<", first width = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << regriddedCHAN_WIDTH(0) << " Hz"
      << ", last width = "
      << std::setprecision(9) << std::setw(14) << std::scientific
      << regriddedCHAN_WIDTH(regriddedCHAN_WIDTH.size()-1) << " Hz";

  logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	   << oss.str() << LogIO::POST;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::separateSpwSubtable()
{
	if (Table::isReadable(outputMs_p->spectralWindowTableName()) and !outputMs_p->spectralWindow().isNull())
	{
		// Access Spectral Window sub-table
		MSSpectralWindow spwTable = outputMs_p->spectralWindow();

		if (spwTable.nrow() > 0)
		{
        	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
        			<< " Multiplexing SPECTRAL_WINDOW sub-table to take into account new SPWs " << LogIO::POST;

			MSSpWindowColumns spwCols(spwTable);

			// Access columns which have to be separated
			ArrayColumn<double> chanFreqCol = spwCols.chanFreq();
			Vector<double> chanFreq = chanFreqCol(0);
			ArrayColumn<double> chanWidthCol = spwCols.chanWidth();
			Vector<double> chanWidth = chanWidthCol(0);
			ArrayColumn<double> effectiveBWCol = spwCols.chanWidth();
			Vector<double> effectiveBW = effectiveBWCol(0);
			ArrayColumn<double> resolutionCol = spwCols.resolution();
			Vector<double> resolution = resolutionCol(0);

			// Resize columns to be separated
			// jagonzal (jagonzal (CAS-7435)): Last spw must have fewer channels
			/*
			if (tailOfChansforLastSpw_p)
			{
				uInt nInChannels = chanFreq.size();
				uInt nOutChannels = nspws_p*chansPerOutputSpw_p;
				uInt newChannels = nOutChannels-nInChannels;
				Double lastFreq = chanFreq(chanFreq.size()-1);
				Double lastWidth = chanWidth(chanFreq.size()-1);
				Double lastEffectiveBW = effectiveBW(chanFreq.size()-1);
				Double lastResolution = resolution(chanFreq.size()-1);

				chanFreq.resize(nOutChannels,true);
				chanWidth.resize(nOutChannels,true);
				effectiveBW.resize(nOutChannels,true);
				resolution.resize(nOutChannels,true);

				uInt outIndex;
				for (uInt newChanIdx = 0; newChanIdx<newChannels; newChanIdx++)
				{
					outIndex = nInChannels+newChanIdx;
					chanFreq(outIndex) = lastFreq + (newChanIdx+1)*lastWidth;
					chanWidth(outIndex) = lastWidth;
					effectiveBW(outIndex) = lastEffectiveBW;
					resolution(outIndex) = lastResolution;
				}
			}
			*/

			// Calculate bandwidth per output spw
			double totalBandwidth = chanWidth(0)*chansPerOutputSpw_p;

			unsigned int rowIndex = 0;
			for (unsigned int spw_i=0; spw_i<nspws_p; spw_i++)
			{
				// Columns that can be just copied
				if (rowIndex > 0)
				{
					// Add row
					spwTable.addRow(1,true);

					spwCols.measFreqRef().put(rowIndex,spwCols.measFreqRef()(0));
					spwCols.flagRow().put(rowIndex,spwCols.flagRow()(0));
					spwCols.freqGroup().put(rowIndex,spwCols.freqGroup()(0));
					spwCols.freqGroupName().put(rowIndex,spwCols.freqGroupName()(0));
					spwCols.ifConvChain().put(rowIndex,spwCols.ifConvChain()(0));
					spwCols.name().put(rowIndex,spwCols.name()(0));
					spwCols.netSideband().put(rowIndex,spwCols.netSideband()(0));

					// Optional columns
					if (MSTransformDataHandler::columnOk(spwCols.bbcNo()))
					{
						spwCols.bbcNo().put(rowIndex,spwCols.bbcNo()(0));
					}

					if (MSTransformDataHandler::columnOk(spwCols.assocSpwId()))
					{
						spwCols.assocSpwId().put(rowIndex,spwCols.assocSpwId()(0));
					}

					if (MSTransformDataHandler::columnOk(spwCols.assocNature()))
					{
						spwCols.assocNature().put(rowIndex,spwCols.assocNature()(0));
					}

					if (MSTransformDataHandler::columnOk(spwCols.bbcSideband()))
					{
						spwCols.bbcSideband().put(rowIndex,spwCols.bbcSideband()(0));
					}

					if (MSTransformDataHandler::columnOk(spwCols.dopplerId()))
					{
						spwCols.dopplerId().put(rowIndex,spwCols.dopplerId()(0));
					}

                    if (MSTransformDataHandler::columnOk(spwCols.receiverId()))
                    {
                        spwCols.receiverId().put(rowIndex,spwCols.receiverId()(0));
                    }

                    if (spwTable.tableDesc().isColumn("SDM_WINDOW_FUNCTION") &&
                        spwTable.tableDesc().columnDescSet().isDefined("SDM_WINDOW_FUNCTION"))
                    {
                        ScalarColumn<std::string> swfCol(spwTable, "SDM_WINDOW_FUNCTION");
                        swfCol.put(rowIndex, swfCol(0));
                    }

                    if (spwTable.tableDesc().isColumn("SDM_NUM_BIN") &&
                        spwTable.tableDesc().columnDescSet().isDefined("SDM_NUM_BIN"))
                    {
                        ScalarColumn<int> snbCol(spwTable, "SDM_NUM_BIN");
                        snbCol.put(rowIndex, snbCol(0));
                    }

                    if (spwTable.tableDesc().isColumn("SDM_CORR_BIT") &&
                        spwTable.tableDesc().columnDescSet().isDefined("SDM_CORR_BIT"))
                    {
                        ScalarColumn<std::string> corrBitCol(spwTable, "SDM_CORR_BIT");
                        corrBitCol.put(rowIndex, corrBitCol(0));
                    }

				}

				if ( (spw_i < nspws_p-1) or (tailOfChansforLastSpw_p == 0) )
				{
					Slice range(chansPerOutputSpw_p*spw_i,chansPerOutputSpw_p);

					// Array columns that have to be modified
					spwCols.chanFreq().put(rowIndex,chanFreq(range));
					spwCols.chanWidth().put(rowIndex,chanWidth(range));
					spwCols.effectiveBW().put(rowIndex,effectiveBW(range));
					spwCols.resolution().put(rowIndex,resolution(range));

					// Scalar columns that have to be modified
					spwCols.numChan().put(rowIndex,chansPerOutputSpw_p);
					spwCols.totalBandwidth().put(rowIndex,totalBandwidth);
					spwCols.refFrequency().put(rowIndex,chanFreq(range)(0));
				}
				// jagonzal (jagonzal (CAS-7435)): Last spw must have fewer channels
				else
				{
					Slice range(chansPerOutputSpw_p*spw_i,tailOfChansforLastSpw_p);

					// Array columns that have to be modified
					spwCols.chanFreq().put(rowIndex,chanFreq(range));
					spwCols.chanWidth().put(rowIndex,chanWidth(range));
					spwCols.effectiveBW().put(rowIndex,effectiveBW(range));
					spwCols.resolution().put(rowIndex,resolution(range));

					// Scalar columns that have to be modified
					spwCols.numChan().put(rowIndex,tailOfChansforLastSpw_p);
					spwCols.totalBandwidth().put(rowIndex,chanWidth(0)*tailOfChansforLastSpw_p);
					spwCols.refFrequency().put(rowIndex,chanFreq(range)(0));
				}

				rowIndex += 1;
			}

			// Remove first row
			// spwTable.removeRow(0);
		}
    	else
    	{
    		logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "SPECTRAL_WINDOW sub-table found but has no valid content" << LogIO::POST;
    	}
    }
    else
    {
    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "SPECTRAL_WINDOW sub-table not found " << LogIO::POST;
    }

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::separateFeedSubtable()
{
	if (Table::isReadable(outputMs_p->feedTableName()) and !outputMs_p->feed().isNull())
	{
		// Access Feed sub-table
		MSFeed feedtable = outputMs_p->feed();

		if (feedtable.nrow() > 0)
		{
        	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
        			<< " Multiplexing FEED sub-table to take into account new SPWs " << LogIO::POST;

			MSFeedColumns feedCols(feedtable);

		    // Get original content from columns
			Array<double> position = feedCols.position().getColumn();
			Array<double> beamOffset = feedCols.beamOffset().getColumn();
			Array<std::string> polarizationType = feedCols.polarizationType().getColumn();
			Array<Complex> polResponse = feedCols.polResponse().getColumn();
			Array<double> receptorAngle = feedCols.receptorAngle().getColumn();
			Array<int> antennaId = feedCols.antennaId().getColumn();
			Array<int> beamId = feedCols.beamId().getColumn();
			Array<int> feedId = feedCols.feedId().getColumn();
			Array<double> interval = feedCols.interval().getColumn();
			Array<int> numReceptors = feedCols.numReceptors().getColumn();
			Array<int> spectralWindowId = feedCols.spectralWindowId().getColumn();
			Array<double> time = feedCols.time().getColumn();

			// Optional columns
			Array<double> focusLength;
			if (MSTransformDataHandler::columnOk(feedCols.focusLength()))
			{
				focusLength = feedCols.focusLength().getColumn();
			}

			Array<int> phasedFeedId;
			if (MSTransformDataHandler::columnOk(feedCols.phasedFeedId()))
			{
				phasedFeedId = feedCols.phasedFeedId().getColumn();
			}

			auto nRowsPerSpw = feedCols.spectralWindowId().nrow();
		    auto rowIndex = nRowsPerSpw;
		    for (unsigned int spw_i=1; spw_i<nspws_p; spw_i++)
		    {
		    	// Add rows
		    	feedtable.addRow(nRowsPerSpw);

		    	// Prepare row reference object
		    	RefRows refRow(rowIndex,rowIndex+nRowsPerSpw-1);

		    	// Reindex SPW col
		    	spectralWindowId = spw_i;
		    	feedCols.spectralWindowId().putColumnCells(refRow,spectralWindowId);

		    	// Columns that can be just copied
		    	feedCols.position().putColumnCells(refRow,position);
		    	feedCols.beamOffset().putColumnCells(refRow,beamOffset);
		    	feedCols.polarizationType().putColumnCells(refRow,polarizationType);
		    	feedCols.polResponse().putColumnCells(refRow,polResponse);
		    	feedCols.receptorAngle().putColumnCells(refRow,receptorAngle);
		    	feedCols.antennaId().putColumnCells(refRow,antennaId);
		    	feedCols.beamId().putColumnCells(refRow,beamId);
		    	feedCols.feedId().putColumnCells(refRow,feedId);
		    	feedCols.interval().putColumnCells(refRow,interval);
		    	feedCols.numReceptors().putColumnCells(refRow,numReceptors);
		    	feedCols.time().putColumnCells(refRow,time);

				// Optional columns
		    	if (MSTransformDataHandler::columnOk(feedCols.focusLength()))
				{
					feedCols.focusLength().putColumnCells(refRow,focusLength);
				}

		    	if (MSTransformDataHandler::columnOk(feedCols.phasedFeedId()))
				{
					feedCols.phasedFeedId().putColumnCells(refRow,phasedFeedId);
				}

		    	// Increment row offset
		    	rowIndex += nRowsPerSpw;
		    }

		}
    	else
    	{
    		logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "FEED sub-table found but has no valid content" << LogIO::POST;
    	}
    }
    else
    {
    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "FEED sub-table not found " << LogIO::POST;
    }

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::separateSourceSubtable()
{
	if (Table::isReadable(outputMs_p->sourceTableName()) and !outputMs_p->source().isNull())
	{
		// Access Source sub-table
		MSSource sourcetable = outputMs_p->source();

		if (sourcetable.nrow() > 0)
		{
        	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
        			<< " Multiplexing SOURCE sub-table to take into account new SPWs " << LogIO::POST;

			MSSourceColumns sourceCols(sourcetable);

		    // Get original content from columns
			Array<double> direction = sourceCols.direction().getColumn();
			Array<double> properMotion = sourceCols.properMotion().getColumn();
			Array<int> calibrationGroup = sourceCols.calibrationGroup().getColumn();
			Array<std::string> code = sourceCols.code().getColumn();
			Array<double> interval = sourceCols.interval().getColumn();
			Array<std::string> name = sourceCols.name().getColumn();
			Array<int> numLines = sourceCols.numLines().getColumn();
			Array<int> sourceId = sourceCols.sourceId().getColumn();
			Array<int> spectralWindowId = sourceCols.spectralWindowId().getColumn();
			Array<double> time = sourceCols.time().getColumn();

			// Optional columns
			Array<double> position;
			if (MSTransformDataHandler::columnOk(sourceCols.position()))
			{
				position = sourceCols.position().getColumn();
			}

			Array<std::string> transition;
			if (MSTransformDataHandler::columnOk(sourceCols.transition()))
			{
				transition = sourceCols.transition().getColumn();
			}

			Array<double> restFrequency;
			if (MSTransformDataHandler::columnOk(sourceCols.restFrequency()))
			{
				restFrequency = sourceCols.restFrequency().getColumn();
			}

			Array<double> sysvel;
			if (MSTransformDataHandler::columnOk(sourceCols.sysvel()))
			{
				sysvel = sourceCols.sysvel().getColumn();
			}

			Array<int> pulsarId;
			if (MSTransformDataHandler::columnOk(sourceCols.pulsarId()))
			{
				pulsarId = sourceCols.pulsarId().getColumn();
			}

			Array<TableRecord> sourceModel;
			if (MSTransformDataHandler::columnOk(sourceCols.sourceModel()))
			{
				sourceModel = sourceCols.sourceModel().getColumn();
			}


			auto nRowsPerSpw = sourceCols.spectralWindowId().nrow();
		    auto rowIndex = nRowsPerSpw;
		    for (unsigned int spw_i=1; spw_i<nspws_p; spw_i++)
		    {
		    	// Add rows
		    	sourcetable.addRow(nRowsPerSpw);

		    	// Prepare row reference object
		    	RefRows refRow(rowIndex,rowIndex+nRowsPerSpw-1);

		    	// Re-index SPW col
		    	spectralWindowId = spw_i;
		    	sourceCols.spectralWindowId().putColumnCells(refRow,spectralWindowId);

		    	// Columns that can be just copied
		    	sourceCols.direction().putColumnCells(refRow,direction);
		    	sourceCols.properMotion().putColumnCells(refRow,properMotion);
		    	sourceCols.calibrationGroup().putColumnCells(refRow,calibrationGroup);
		    	sourceCols.code().putColumnCells(refRow,code);
		    	sourceCols.interval().putColumnCells(refRow,interval);
		    	sourceCols.name().putColumnCells(refRow,name);
		    	sourceCols.numLines().putColumnCells(refRow,numLines);
		    	sourceCols.sourceId().putColumnCells(refRow,sourceId);
		    	sourceCols.time().putColumnCells(refRow,time);

		    	// Optional columns
		    	if (MSTransformDataHandler::columnOk(sourceCols.position()))
		    	{
		    		sourceCols.position().putColumnCells(refRow,position);
		    	}

		    	if (MSTransformDataHandler::columnOk(sourceCols.transition()))
		    	{
		    		sourceCols.transition().putColumnCells(refRow,transition);
		    	}

		    	if (MSTransformDataHandler::columnOk(sourceCols.restFrequency()))
		    	{
		    		sourceCols.restFrequency().putColumnCells(refRow,restFrequency);
		    	}

		    	if (MSTransformDataHandler::columnOk(sourceCols.sysvel()))
		    	{
		    		sourceCols.sysvel().putColumnCells(refRow,sysvel);
		    	}

		    	if (MSTransformDataHandler::columnOk(sourceCols.pulsarId()))
		    	{
		    		sourceCols.pulsarId().putColumnCells(refRow,pulsarId);
		    	}

		    	if (MSTransformDataHandler::columnOk(sourceCols.sourceModel()))
		    	{
		    		sourceCols.sourceModel().putColumnCells(refRow,sourceModel);
		    	}

		    	// Increment row offset
		    	rowIndex += nRowsPerSpw;
		    }

		}
    	else
    	{
    		logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "SOURCE sub-table found but has no valid content" << LogIO::POST;
    	}
    }
    else
    {
    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "SOURCE sub-table not found " << LogIO::POST;
    }

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::separateSyscalSubtable()
{

    if (Table::isReadable(outputMs_p->sysCalTableName()) and !outputMs_p->sysCal().isNull())
    {
    	// Access SysCal sub-table
    	MSSysCal syscalTable = outputMs_p->sysCal();

    	if (syscalTable.nrow() > 0)
    	{
        	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
        			<< " Multiplexing SYSCAL sub-table to take into account new SPWs " << LogIO::POST;

          	MSSysCalColumns syscalCols(syscalTable);

			// Get original content from columns
			Array<int> antennaId = syscalCols.antennaId().getColumn();
			Array<int> feedId = syscalCols.feedId().getColumn();
			Array<double> interval = syscalCols.interval().getColumn();
			Array<int> spectralWindowId = syscalCols.spectralWindowId().getColumn();
			Array<double> time = syscalCols.time().getColumn();

			// Optional columns
			Array<float> phaseDiff;
			if (MSTransformDataHandler::columnOk(syscalCols.phaseDiff()))
			{
				phaseDiff = syscalCols.phaseDiff().getColumn();
			}

			Array<bool> phaseDiffFlag;
			if (MSTransformDataHandler::columnOk(syscalCols.phaseDiffFlag()))
			{
				phaseDiffFlag = syscalCols.phaseDiffFlag().getColumn();
			}

			Array<float> tant;
			if (MSTransformDataHandler::columnOk(syscalCols.tant()))
			{
				tant = syscalCols.tant().getColumn();
			}

			Array<bool> tantFlag;
			if (MSTransformDataHandler::columnOk(syscalCols.tantFlag()))
			{
				tantFlag = syscalCols.tantFlag().getColumn();
			}

			Array<float> tantSpectrum;
			if (MSTransformDataHandler::columnOk(syscalCols.tantSpectrum()))
			{
				tantSpectrum = syscalCols.tantSpectrum().getColumn();
			}

			Array<float> tantTsys;
			if (MSTransformDataHandler::columnOk(syscalCols.tantTsys()))
			{
				tantTsys = syscalCols.tantTsys().getColumn();
			}

			Array<bool> tantTsysFlag;
			if (MSTransformDataHandler::columnOk(syscalCols.tantTsysFlag()))
			{
				tantTsysFlag = syscalCols.tantTsysFlag().getColumn();
			}

			Array<float> tantTsysSpectrum;
			if (MSTransformDataHandler::columnOk(syscalCols.tantTsysSpectrum()))
			{
				tantTsysSpectrum = syscalCols.tantTsysSpectrum().getColumn();
			}

			Array<float> tcal;
			if (MSTransformDataHandler::columnOk(syscalCols.tcal()))
			{
				tcal = syscalCols.tcal().getColumn();
			}

			Array<bool> tcalFlag;
			if (MSTransformDataHandler::columnOk(syscalCols.tcalFlag()))
			{
				tcalFlag = syscalCols.tcalFlag().getColumn();
			}

			Array<float> tcalSpectrum;
			if (MSTransformDataHandler::columnOk(syscalCols.tcalSpectrum()))
			{
				tcalSpectrum = syscalCols.tcalSpectrum().getColumn();
			}

			Array<float> trx;
			if (MSTransformDataHandler::columnOk(syscalCols.trx()))
			{
				trx = syscalCols.trx().getColumn();
			}

			Array<bool> trxFlag;
			if (MSTransformDataHandler::columnOk(syscalCols.trxFlag()))
			{
				trxFlag = syscalCols.trxFlag().getColumn();
			}

			Array<float> trxSpectrum;
			if (MSTransformDataHandler::columnOk(syscalCols.trxSpectrum()))
			{
				trxSpectrum = syscalCols.trxSpectrum().getColumn();
			}

			Array<float> tsky;
			if (MSTransformDataHandler::columnOk(syscalCols.tsky()))
			{
				tsky = syscalCols.tsky().getColumn();
			}

			Array<bool> tskyFlag;
			if (MSTransformDataHandler::columnOk(syscalCols.tskyFlag()))
			{
				tskyFlag = syscalCols.tskyFlag().getColumn();
			}

			Array<float> tskySpectrum;
			if (MSTransformDataHandler::columnOk(syscalCols.tskySpectrum()))
			{
				tskySpectrum = syscalCols.tskySpectrum().getColumn();
			}

			Array<float> tsys;
			if (MSTransformDataHandler::columnOk(syscalCols.tsys()))
			{
				tsys = syscalCols.tsys().getColumn();
			}

			Array<bool> tsysFlag;
			if (MSTransformDataHandler::columnOk(syscalCols.tsysFlag()))
			{
				tsysFlag = syscalCols.tsysFlag().getColumn();
			}

			Array<float> tsysSpectrum;
			if (MSTransformDataHandler::columnOk(syscalCols.tsysSpectrum()))
			{
				tsysSpectrum = syscalCols.tsysSpectrum().getColumn();
			}


			auto nRowsPerSpw = syscalCols.spectralWindowId().nrow();
			auto rowIndex = nRowsPerSpw;
			for (unsigned int spw_i=1; spw_i<nspws_p; spw_i++)
			{
				// Add rows
				syscalTable.addRow(nRowsPerSpw);

				// Prepare row reference object
				RefRows refRow(rowIndex,rowIndex+nRowsPerSpw-1);

				// Re-index SPW col
				spectralWindowId = spw_i;
				syscalCols.spectralWindowId().putColumnCells(refRow,spectralWindowId);

				// Columns that can be just copied
				syscalCols.antennaId().putColumnCells(refRow,antennaId);
				syscalCols.feedId().putColumnCells(refRow,feedId);
				syscalCols.interval().putColumnCells(refRow,interval);
				syscalCols.time().putColumnCells(refRow,time);

				// Optional columns
				if (MSTransformDataHandler::columnOk(syscalCols.phaseDiff()))
				{
					syscalCols.phaseDiff().putColumnCells(refRow,phaseDiff);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.phaseDiffFlag()))
				{
					syscalCols.phaseDiffFlag().putColumnCells(refRow,phaseDiffFlag);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tant()))
				{
					syscalCols.tant().putColumnCells(refRow,tant);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tantFlag()))
				{
					syscalCols.tantFlag().putColumnCells(refRow,tantFlag);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tantSpectrum()))
				{
					syscalCols.tantSpectrum().putColumnCells(refRow,tantSpectrum);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tantTsys()))
				{
					syscalCols.tantTsys().putColumnCells(refRow,tantTsys);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tantTsysFlag()))
				{
					syscalCols.tantTsysFlag().putColumnCells(refRow,tantTsysFlag);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tantTsysSpectrum()))
				{
					syscalCols.tantTsysSpectrum().putColumnCells(refRow,tantTsysSpectrum);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tcal()))
				{
					syscalCols.tcal().putColumnCells(refRow,tcal);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tcalFlag()))
				{
					syscalCols.tcalFlag().putColumnCells(refRow,tcalFlag);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tcalSpectrum()))
				{
					syscalCols.tcalSpectrum().putColumnCells(refRow,tcalSpectrum);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.trx()))
				{
					syscalCols.trx().putColumnCells(refRow,trx);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.trxFlag()))
				{
					syscalCols.trxFlag().putColumnCells(refRow,trxFlag);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.trxSpectrum()))
				{
					syscalCols.trxSpectrum().putColumnCells(refRow,trxSpectrum);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tsky()))
				{
					syscalCols.tsky().putColumnCells(refRow,tsky);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tskyFlag()))
				{
					syscalCols.tskyFlag().putColumnCells(refRow,tskyFlag);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tskySpectrum()))
				{
					syscalCols.tskySpectrum().putColumnCells(refRow,tskySpectrum);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tsys()))
				{
					syscalCols.tsys().putColumnCells(refRow,tsys);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tsysFlag()))
				{
					syscalCols.tsysFlag().putColumnCells(refRow,tsysFlag);
				}

				if (MSTransformDataHandler::columnOk(syscalCols.tsysSpectrum()))
				{
					syscalCols.tsysSpectrum().putColumnCells(refRow,tsysSpectrum);
				}

				// Increment row offset
				rowIndex += nRowsPerSpw;
			}

    	}
    	else
    	{
    		logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "SYSCAL sub-table found but has no valid content" << LogIO::POST;
    	}
    }
    else
    {
    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "SYSCAL sub-table not found " << LogIO::POST;
    }

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::separateFreqOffsetSubtable()
{

    if (Table::isReadable(outputMs_p->freqOffsetTableName()) and !outputMs_p->freqOffset().isNull())
    {
    	// Access SysCal sub-table
    	MSFreqOffset freqoffsetTable = outputMs_p->freqOffset();

    	if (freqoffsetTable.nrow() > 0)
    	{
    		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    	    					<< " Multiplexing FREQ_OFFSET sub-table to take into account new SPWs " << LogIO::POST;

    		MSFreqOffsetColumns freqoffsetCols(freqoffsetTable);

    		// Get original content from columns
    		Array<int> antenna1 = freqoffsetCols.antenna1().getColumn();
    		Array<int> antenna2 = freqoffsetCols.antenna2().getColumn();
    		Array<int> feedId = freqoffsetCols.feedId().getColumn();
    		Array<double> interval = freqoffsetCols.interval().getColumn();
    		Array<double> offset = freqoffsetCols.offset().getColumn();
    		Array<int> spectralWindowId = freqoffsetCols.spectralWindowId().getColumn();
    		Array<double> time = freqoffsetCols.time().getColumn();

    		// NOTE (jagonzal): FreqOffset does not have optional columns

    		auto nRowsPerSpw = freqoffsetCols.spectralWindowId().nrow();
    		auto rowIndex = nRowsPerSpw;
    		for (unsigned int spw_i=1; spw_i<nspws_p; spw_i++)
    		{
    			// Add rows
    			freqoffsetTable.addRow(nRowsPerSpw);

    			// Prepare row reference object
    			RefRows refRow(rowIndex,rowIndex+nRowsPerSpw-1);

    			// Re-index SPW col
    			spectralWindowId = spw_i;
    			freqoffsetCols.spectralWindowId().putColumnCells(refRow,spectralWindowId);

    			// Columns that can be just copied
    			freqoffsetCols.antenna1().putColumnCells(refRow,antenna1);
    			freqoffsetCols.antenna2().putColumnCells(refRow,antenna2);
    			freqoffsetCols.feedId().putColumnCells(refRow,feedId);
    			freqoffsetCols.interval().putColumnCells(refRow,interval);
    			freqoffsetCols.offset().putColumnCells(refRow,offset);
    			freqoffsetCols.time().putColumnCells(refRow,time);

    			// Increment row offset
    			rowIndex += nRowsPerSpw;
    		}

    	}
    	else
    	{
    		logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "FREQ_OFFSET sub-table found but has no valid content" << LogIO::POST;
    	}
    }
    else
    {
    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "FREQ_OFFSET sub-table not found " << LogIO::POST;
    }

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::separateCalDeviceSubtable()
{
	if (Table::isReadable(outputMs_p->tableName() + "/CALDEVICE"))
	{
		Table subtable(outputMs_p->tableName() + "/CALDEVICE", Table::Update);

		if (subtable.nrow() > 0)
		{
	    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< " Multiplexing CALDEVICE sub-table to take into account new SPWs " << LogIO::POST;

	        // Get RW access to columns
			ScalarColumn<int> antennaIdCol(subtable, "ANTENNA_ID");
			ScalarColumn<int> feedIdCol(subtable, "FEED_ID");
			ScalarColumn<int> spectralWindowIdCol(subtable, "SPECTRAL_WINDOW_ID");
			ScalarColumn<double> timeCol(subtable, "TIME");
			ScalarColumn<double> intervalCol(subtable, "INTERVAL");
			ScalarColumn<int> numCalLoadCol(subtable, "NUM_CAL_LOAD");
			ArrayColumn<std::string> calLoadNamesCol(subtable, "CAL_LOAD_NAMES");
			ScalarColumn<int> numReceptorCol(subtable, "NUM_RECEPTOR");
			ArrayColumn<float> noiseCalCol(subtable, "NOISE_CAL");
			ArrayColumn<float> calEffCol(subtable, "CAL_EFF");
			ArrayColumn<double> temperatureLoadCol(subtable, "TEMPERATURE_LOAD");

	        // Get original content of columns
			Array<int> antennaId;
			if (MSTransformDataHandler::columnOk(antennaIdCol))
				antennaId = antennaIdCol.getColumn();
			Array<int> feedId;
			if (MSTransformDataHandler::columnOk(feedIdCol))
				feedId = feedIdCol.getColumn();
			Array<int> spectralWindowId;
			if (MSTransformDataHandler::columnOk(spectralWindowIdCol))
				spectralWindowId = spectralWindowIdCol.getColumn();
			Array<double> time;
			if (MSTransformDataHandler::columnOk(timeCol))
				time = timeCol.getColumn();
			Array<double> interval;
			if (MSTransformDataHandler::columnOk(intervalCol))
				interval = intervalCol.getColumn();

			Array<int> numCalLoad;
			if (MSTransformDataHandler::columnOk(numCalLoadCol))
				numCalLoad = numCalLoadCol.getColumn();
			Array<std::string> calLoadNames;
			if (MSTransformDataHandler::columnOk(calLoadNamesCol))
				calLoadNames = calLoadNamesCol.getColumn();
			Array<int> numReceptor;
			if (MSTransformDataHandler::columnOk(numReceptorCol))
				numReceptor = numReceptorCol.getColumn();
			Array<float> noiseCal;
			if (MSTransformDataHandler::columnOk(noiseCalCol))
				noiseCal = noiseCalCol.getColumn();
			Array<float> calEff;
			if (MSTransformDataHandler::columnOk(calEffCol))
				calEff = calEffCol.getColumn();
			Array<double> temperatureLoad;
			if (MSTransformDataHandler::columnOk(temperatureLoadCol))
				temperatureLoad = temperatureLoadCol.getColumn();


	    	unsigned int nRowsPerSpw = spectralWindowId.nelements();
	        unsigned int rowIndex = nRowsPerSpw;
	        for (unsigned int spw_i=1; spw_i<nspws_p; spw_i++)
	        {
	        	// Add rows
	        	subtable.addRow(nRowsPerSpw);

	        	// Prepare row reference object
	        	RefRows refRow(rowIndex,rowIndex+nRowsPerSpw-1);

	        	// Re-index SPW col
	        	spectralWindowId = spw_i;
	        	spectralWindowIdCol.putColumnCells(refRow,spectralWindowId);

	        	// Columns that can be just copied
	        	if (MSTransformDataHandler::columnOk(antennaIdCol))
	        		antennaIdCol.putColumnCells(refRow,antennaId);
	        	if (MSTransformDataHandler::columnOk(feedIdCol))
	        		feedIdCol.putColumnCells(refRow,feedId);
	        	if (MSTransformDataHandler::columnOk(timeCol))
	        		timeCol.putColumnCells(refRow,time);
	        	if (MSTransformDataHandler::columnOk(intervalCol))
	        		intervalCol.putColumnCells(refRow,interval);

	        	if (MSTransformDataHandler::columnOk(numCalLoadCol))
	        		numCalLoadCol.putColumnCells(refRow,numCalLoad);
	        	if (MSTransformDataHandler::columnOk(calLoadNamesCol))
	        		calLoadNamesCol.putColumnCells(refRow,calLoadNames);
	        	if (MSTransformDataHandler::columnOk(numReceptorCol))
	        		numReceptorCol.putColumnCells(refRow,numReceptor);
	        	if (MSTransformDataHandler::columnOk(noiseCalCol))
	        		noiseCalCol.putColumnCells(refRow,noiseCal);
	        	if (MSTransformDataHandler::columnOk(calEffCol))
	        		calEffCol.putColumnCells(refRow,calEff);
	        	if (MSTransformDataHandler::columnOk(temperatureLoadCol))
	        		temperatureLoadCol.putColumnCells(refRow,temperatureLoad);

	        	// Increment row offset
	        	rowIndex += nRowsPerSpw;
	        }

		}
		else
		{
	    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "CALDEVICE sub-table found but has no valid content" << LogIO::POST;
		}
	}
	else
	{
    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "CALDEVICE sub-table not found." << LogIO::POST;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::separateSysPowerSubtable()
{
	if (Table::isReadable(outputMs_p->tableName() + "/SYSPOWER"))
	{
		Table subtable(outputMs_p->tableName() + "/SYSPOWER", Table::Update);

		if (subtable.nrow() > 0)
		{
	    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< " Multiplexing SYSPOWER sub-table to take into account new SPWs " << LogIO::POST;

	        // Get RW access to columns
			ScalarColumn<int> antennaIdCol(subtable, "ANTENNA_ID");
			ScalarColumn<int> feedIdCol(subtable, "FEED_ID");
			ScalarColumn<int> spectralWindowIdCol(subtable, "SPECTRAL_WINDOW_ID");
			ScalarColumn<double> timeCol(subtable, "TIME");
			ScalarColumn<double> intervalCol(subtable, "INTERVAL");
			ArrayColumn<float> switchedDiffCol(subtable, "SWITCHED_DIFF");
			ArrayColumn<float> switchedSumCol(subtable, "SWITCHED_SUM");
			ArrayColumn<float> requantizerGainCol(subtable, "REQUANTIZER_GAIN");

	        // Get original content of columns
			Array<int> antennaId;
			if (MSTransformDataHandler::columnOk(antennaIdCol))
				antennaId = antennaIdCol.getColumn();
			Array<int> feedId;
			if (MSTransformDataHandler::columnOk(feedIdCol))
				feedId = feedIdCol.getColumn();
			Array<int> spectralWindowId;
			if (MSTransformDataHandler::columnOk(spectralWindowIdCol))
				spectralWindowId = spectralWindowIdCol.getColumn();
			Array<double> time;
			if (MSTransformDataHandler::columnOk(timeCol))
				time = timeCol.getColumn();
			Array<double> interval;
			if (MSTransformDataHandler::columnOk(intervalCol))
				interval = intervalCol.getColumn();

			Array<float> switchedDiff;
			if (MSTransformDataHandler::columnOk(switchedDiffCol))
				switchedDiff = switchedDiffCol.getColumn();
			Array<float> switchedSum;
			if (MSTransformDataHandler::columnOk(switchedSumCol))
				switchedSum = switchedSumCol.getColumn();
			Array<float> requantizerGain;
			if (MSTransformDataHandler::columnOk(requantizerGainCol))
				requantizerGain = requantizerGainCol.getColumn();

	    	auto nRowsPerSpw = spectralWindowId.nelements();
	        auto rowIndex = nRowsPerSpw;
	        for (unsigned int spw_i=1; spw_i<nspws_p; spw_i++)
	        {
	        	// Add rows
	        	subtable.addRow(nRowsPerSpw);

	        	// Prepare row reference object
	        	RefRows refRow(rowIndex,rowIndex+nRowsPerSpw-1);

	        	// Re-index SPW col
	        	spectralWindowId = spw_i;
	        	spectralWindowIdCol.putColumnCells(refRow,spectralWindowId);

	        	// Columns that can be just copied
	        	if (MSTransformDataHandler::columnOk(antennaIdCol))
	        		antennaIdCol.putColumnCells(refRow,antennaId);
	        	if (MSTransformDataHandler::columnOk(feedIdCol))
	        		feedIdCol.putColumnCells(refRow,feedId);
	        	if (MSTransformDataHandler::columnOk(timeCol))
	        		timeCol.putColumnCells(refRow,time);
	        	if (MSTransformDataHandler::columnOk(intervalCol))
	        		intervalCol.putColumnCells(refRow,interval);

	        	if (MSTransformDataHandler::columnOk(switchedDiffCol))
					switchedDiffCol.putColumnCells(refRow,switchedDiff);
	        	if (MSTransformDataHandler::columnOk(switchedSumCol))
					switchedSumCol.putColumnCells(refRow,switchedSum);
	        	if (MSTransformDataHandler::columnOk(requantizerGainCol))
					requantizerGainCol.putColumnCells(refRow,requantizerGain);

	        	// Increment row offset
	        	rowIndex += nRowsPerSpw;
	        }

		}
		else
		{
	    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "SYSPOWER sub-table found but has no valid content" << LogIO::POST;
		}
	}
	else
	{
    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "SYSPOWER sub-table not found." << LogIO::POST;
	}

	return;
}

// -----------------------------------------------------------------------
// Return polarization id corresponding to polarization averaged data (Stokes I)
// Append Polarization row if necessary
// -----------------------------------------------------------------------
int MSTransformManager::getAveragedPolarizationId() {
  logger_p << LogOrigin("MSTransformManager", __func__, WHERE);
  MSPolarizationColumns cols(outputMs_p->polarization());
  int polId = -1;
  auto nrow = cols.nrow();
  for (rownr_t i = 0; i < nrow; ++i) {
    auto const numCorr = cols.numCorr()(i);
    auto const flagRow = cols.flagRow()(i);
    if (numCorr == 1 && flagRow == false) {
      Vector<int> const corrType = cols.corrType()(i);
      int const corrType0 = corrType[0];
      if (Stokes::type(corrType0) == Stokes::I) {
        logger_p << "Matched " << i << LogIO::POST;
        polId = i;
        break;
      }
    }
  }

  if (polId < 0) {
    // add new row to PolarizationTable
    outputMs_p->polarization().addRow(1, false);
    polId = nrow;
    Matrix<int> corrProduct(2, 1, 0);
    cols.corrProduct().put(polId, corrProduct);
    Vector<int> corrType(1, Stokes::I);
    cols.corrType().put(polId, corrType);
    cols.flagRow().put(polId, false);
    cols.numCorr().put(polId, 1);
  }

  return polId;
}

// -----------------------------------------------------------------------
// Re-index POLARIZATION_ID's in DATA_DESCRIPTION table
// -----------------------------------------------------------------------
void MSTransformManager::reindexPolarizationIdInDataDesc(int newPolarizationId) {
  logger_p << LogOrigin("MSTransformManager", __func__, WHERE);
  logger_p << "new polid is " << newPolarizationId << LogIO::POST;
  MSDataDescColumns ddcols(outputMs_p->dataDescription());
  MSPolarizationColumns pcols(outputMs_p->polarization());
  rownr_t nrow = ddcols.nrow();
  auto __isValidType = [&](Vector<int> const &ctype) {
    return (anyEQ(ctype, (int)Stokes::XX) && anyEQ(ctype, (int)Stokes::YY))
      || (anyEQ(ctype, (int)Stokes::RR) && anyEQ(ctype, (int)Stokes::LL));
  };
  for (rownr_t i = 0; i < nrow; ++i) {
    int const polarizationId = ddcols.polarizationId()(i);
    int nCorr = pcols.numCorr()(polarizationId);
    Vector<int> corrType = pcols.corrType()(polarizationId);
    bool flagRow = pcols.flagRow()(polarizationId);
    bool needReindex = (polarizationId != newPolarizationId) &&
        (nCorr > 1) && (flagRow == false) && __isValidType(corrType);
    if (needReindex) {
      logger_p << "ddid " << i << " polid " << polarizationId << " needs reindex" << LogIO::POST;
      ddcols.polarizationId().put(i, newPolarizationId);
    }
  }
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::checkAndPreaverageChannelsIfNeeded(int spwId,
							    Vector<double> &inputCHAN_FREQ,
							    Vector<double> &inputCHAN_WIDTH,

							    const Vector<double> &originalCHAN_FREQ,
							    const Vector<double> &originalCHAN_WIDTH,
							    const Vector<double> &regriddedCHAN_FREQ,
							    const Vector<double> &regriddedCHAN_WIDTH
							    ) {
  // Check if pre-averaging step is necessary
  if (freqbinMap_p.find(spwId) == freqbinMap_p.end()) {
    double weightScaleDummy;
    Vector<double> tmpCHAN_FREQ;
    Vector<double> tmpCHAN_WIDTH;
    MSTransformRegridder::calcChanFreqs(logger_p, tmpCHAN_FREQ, tmpCHAN_WIDTH,
					weightScaleDummy, originalCHAN_FREQ,
					originalCHAN_WIDTH, phaseCenter_p,
					inputReferenceFrame_p,
					referenceTime_p,
					observatoryPosition_p,
					std::string("channel"), -1,
					std::string("0"), std::string("1"),
					restFrequency_p,
					outputReferenceFramePar_p,
					velocityType_p, false // verbose
					);

    double avgCombinedWidth = 0;
    for (unsigned int chanIdx = 0; chanIdx < tmpCHAN_WIDTH.size(); ++chanIdx) {
      avgCombinedWidth += tmpCHAN_WIDTH(chanIdx);
    }
    avgCombinedWidth /= tmpCHAN_WIDTH.size();

    double avgRegriddedWidth = 0;
    for (unsigned int chanIdx=0;chanIdx<regriddedCHAN_WIDTH.size();chanIdx++) {
      avgRegriddedWidth += regriddedCHAN_WIDTH(chanIdx);
    }
    avgRegriddedWidth /= regriddedCHAN_WIDTH.size();

    double widthFactor = fabs(avgRegriddedWidth/avgCombinedWidth);
    unsigned int widthFactorInt =  (unsigned int)floor(widthFactor + 0.001);

    if ((widthFactorInt >= 2) and 2*widthFactorInt <= originalCHAN_WIDTH.size()) {
      if (!enableChanPreAverage_p) {
	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
		 << "Ratio between input and output width is >=2: " << avgRegriddedWidth/avgCombinedWidth
		 << ", but not doing pre-channel average (it is disabled by "
		 << "default since CASA release 5.0)." << LogIO::POST;

	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
		 << "Regridding to intermediate grid ("
		 << originalCHAN_FREQ.size()
		 << " channels) for interpolation as in tclean when the "
		 << " ratio between the output and input widths is >2."
		 << LogIO::POST;

	initGridForRegridTClean(originalCHAN_FREQ, regriddedCHAN_FREQ,
				regriddedCHAN_WIDTH, widthFactor);

      } else {
	logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
		 << "mstransform with regridms does not regrid properly for channel widths "
	  "> or = 2 x the native channel width, when using channel pre-averaging. Please "
	  "use clean or tclean for larger regridding. "
		 << LogIO::POST;

	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
		 << "Ratio between input and output width is " << avgRegriddedWidth/avgCombinedWidth
		 << ", setting pre-channel average width to " << widthFactorInt << LogIO::POST;

	doPreAveragingBeforeRegridding(widthFactorInt, spwId,
				       originalCHAN_FREQ, originalCHAN_WIDTH,
				       inputCHAN_FREQ, inputCHAN_WIDTH);
      }
    }
  }
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::doPreAveragingBeforeRegridding(unsigned int widthFactor, int spwId,
							const Vector<double> &originalCHAN_FREQ,
							const Vector<double> &originalCHAN_WIDTH,
							Vector<double> &inputCHAN_FREQ,
							Vector<double> &inputCHAN_WIDTH) {
  channelAverage_p = true;
  freqbinMap_p[spwId] = widthFactor;
  newWeightFactorMap_p[spwId] /= widthFactor; // jagonzal: Remove channel width contribution to the scale factor

  // Calculate averaged frequencies
  calculateIntermediateFrequencies(spwId, originalCHAN_FREQ, originalCHAN_WIDTH,
				   inputCHAN_FREQ, inputCHAN_WIDTH);

  std::ostringstream oss;
  oss 	<< "Averaged SPW: " << std::setw(5) << inputCHAN_WIDTH.size()
	<< " channels, first channel = "
	<< std::setprecision(9) << std::setw(14) << std::scientific
	<< inputCHAN_FREQ(0) << " Hz"
	<< ", last channel = "
	<< std::setprecision(9) << std::setw(14) << std::scientific
	<< inputCHAN_FREQ(inputCHAN_WIDTH.size() -1) << " Hz";
  logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	   << oss.str() << LogIO::POST;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::calculateIntermediateFrequencies(	int spwId,
																const Vector<double> &inputChanFreq,
																const Vector<double> &inputChanWidth,
																Vector<double> &intermediateChanFreq,
																Vector<double> &intermediateChanWidth)
{
	unsigned int mumOfInterChan = inputChanFreq.size() / freqbinMap_p[spwId];
	unsigned int lastChannelWidth = inputChanFreq.size() % freqbinMap_p[spwId];
	if (lastChannelWidth > 0)
	{
		mumOfInterChan += 1;
	}
	numOfCombInputChanMap_p[spwId] = inputChanFreq.size();
	numOfCombInterChanMap_p[spwId] = mumOfInterChan;
	intermediateChanFreq.resize(mumOfInterChan,false);
	intermediateChanWidth.resize(mumOfInterChan,false);
	simpleAverage(freqbinMap_p[spwId], inputChanFreq, intermediateChanFreq);
	simpleAverage(freqbinMap_p[spwId], inputChanWidth, intermediateChanWidth);

	for (unsigned int chanIdx=0;chanIdx<mumOfInterChan;chanIdx++)
	{
		intermediateChanWidth[chanIdx] *= freqbinMap_p[spwId];
	}

	if (lastChannelWidth > 0)
	{
		intermediateChanWidth[mumOfInterChan-1] /= freqbinMap_p[spwId];
		intermediateChanWidth[mumOfInterChan-1] *= lastChannelWidth;
	}

    return;
}

/**
 * Create a fake grid and create a map [input channels] => [output channels]
 * from it. This is for the tclean-like interpolation that is applied when
 * the width of the output is > 2 x width of the inputs.
 *
 * Irrespective of channel widths, we want as many channels as in the
 * original input, with their (lower) width, but projected/aligned
 * with the output grid. As the output grid is fixed based on the
 * first row timestamp, this only need to be done once, at init time.
 *
 * After this method is run, the interpolation methods can use
 * regridTCleanChanMap_p to interpolate the tclean way.
 *
 * @param originalCHAN_FREQ initial input channel frequencies
 * @param outCHAN_FREQ final output channel frequencies
 * @param outCHAN_WIDTH final output channel widths
 * @param widthFactor avg(output_widths) / avg(input_widths)
 */
void MSTransformManager::initGridForRegridTClean(const Vector<double> &originalCHAN_FREQ,
						 const Vector<double> &outCHAN_FREQ,
						 const Vector<double> &outCHAN_WIDTH,
						 double widthFactor)
{
  // build grid with widths of the input channels but aligned with the output
  // grid
  regridTCleanCHAN_FREQ_p.resize(originalCHAN_FREQ.size());
  Vector<double> regridTCleanCHAN_WIDTH_p;
  regridTCleanCHAN_WIDTH_p.resize(regridTCleanCHAN_FREQ_p.size());

  const auto &outputFreqs = outCHAN_FREQ;
  bool negativeWidths = outputFreqs[0] > outputFreqs[outputFreqs.size()-1];

  // swap first/last if "negative width" (decreasing frequencies)
  auto startIdx = negativeWidths ? (outCHAN_FREQ.size() -1) : 0;
  regridTCleanCHAN_FREQ_p[0] = outCHAN_FREQ[startIdx] - outCHAN_WIDTH[startIdx]/2.;
  regridTCleanCHAN_WIDTH_p[0] = outCHAN_WIDTH[startIdx] / widthFactor;
  double widthFactorIdx = static_cast<double>(regridTCleanCHAN_FREQ_p.size()) /
    outCHAN_FREQ.size();

  for (size_t idx = 1; idx < regridTCleanCHAN_FREQ_p.size(); ++idx) {
    int outIdx = static_cast<int>(idx / widthFactorIdx);
    regridTCleanCHAN_WIDTH_p[idx] = outCHAN_WIDTH[outIdx] / widthFactorIdx;
    regridTCleanCHAN_FREQ_p[idx] = regridTCleanCHAN_FREQ_p[idx-1] +
      regridTCleanCHAN_WIDTH_p[idx];
  }


  // Build map from fake input channels => output channels
  regridTCleanChanMap_p.resize(regridTCleanCHAN_FREQ_p.size());
  regridTCleanChanMap_p = -1;
  const auto &intermFreqs = regridTCleanCHAN_FREQ_p;
  const auto &outputWidths = outCHAN_WIDTH;
  for (unsigned int mapIdx = 0; mapIdx < regridTCleanChanMap_p.size(); ++mapIdx) {
    for (unsigned int outIdx = 0; outIdx < outputFreqs.size(); ++outIdx) {
      if (intermFreqs[mapIdx] >= outputFreqs[outIdx] - outputWidths[outIdx]/2. and
	  intermFreqs[mapIdx] < outputFreqs[outIdx] + outputWidths[outIdx]/2.) {
	regridTCleanChanMap_p(mapIdx) = outIdx;
	break;
      }
    }
  }
  regridTClean_p = true;
}

// -----------------------------------------------------------------------
// Method to set all the elements of a scalar column to a given value
// -----------------------------------------------------------------------
void MSTransformManager::reindexColumn(ScalarColumn<int> &inputCol, int value)
{
	for(rownr_t idx=0; idx<inputCol.nrow(); idx++)
	{
		inputCol.put(idx,value);
	}

	return;
}

// -----------------------------------------------------------------------
// Method to re-index Spectral Window column in Source sub-table
// -----------------------------------------------------------------------
void MSTransformManager::reindexSourceSubTable()
{
    if(Table::isReadable(outputMs_p->sourceTableName()) and !outputMs_p->source().isNull())
    {

    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "Re-indexing SOURCE sub-table" << LogIO::POST;


    	MSSource sourceSubtable = outputMs_p->source();
    	MSSourceColumns tableCols(sourceSubtable);
       	ScalarColumn<int> spectralWindowId = tableCols.spectralWindowId();
       	ScalarColumn<int> sourceId = tableCols.sourceId();
        reindexColumn(spectralWindowId,0);

        // Remove duplicates
        std::vector<rownr_t> duplicateIdx;
    	std::vector< std::pair<unsigned int,unsigned int> > sourceIdSpwIdMap;

    	for (rownr_t idx = 0; idx < spectralWindowId.nrow(); idx++)
    	{
    		std::pair<unsigned int,unsigned int> sourceIdSpwId = std::make_pair(spectralWindowId(idx),sourceId(idx));

    		if (std::find(sourceIdSpwIdMap.begin(),sourceIdSpwIdMap.end(),sourceIdSpwId) != sourceIdSpwIdMap.end())
    		{
    			duplicateIdx.push_back(idx);
    		}
    		else
    		{
    			sourceIdSpwIdMap.push_back(sourceIdSpwId);
    		}
    	}

    	sourceSubtable.removeRow(Vector<rownr_t>(duplicateIdx.begin(),duplicateIdx.end()));

    }
    else
    {
    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "SOURCE sub-table not found " << LogIO::POST;
    }

    return;
}

// -----------------------------------------------------------------------
// Method to re-index Spectral Window column in DDI sub-table
// -----------------------------------------------------------------------
void MSTransformManager::reindexDDISubTable()
{
    if(Table::isReadable(outputMs_p->dataDescriptionTableName()) and !outputMs_p->dataDescription().isNull())
    {
    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "Re-indexing DDI sub-table" << LogIO::POST;

    	// Access DDI sub-table
    	MSDataDescription ddiTable = outputMs_p->dataDescription();
    	MSDataDescColumns ddiCols(ddiTable);

    	// Add a new row for each of the separated SPWs
    	unsigned int rowIndex = 0;
      for (unsigned int spw_i=0; spw_i<nspws_p; spw_i++)
    	{
    		if (rowIndex > 0)
    		{
        		// Add row
        		ddiTable.addRow(1,true);

        	    // Copy polID and flagRow from the first original SPW
        		ddiCols.polarizationId().put(rowIndex,ddiCols.polarizationId()(0));
        		ddiCols.flagRow().put(rowIndex,ddiCols.flagRow()(0));

        		// Optional columns
        		if (ddiCols.lagId().isNull()==false and ddiCols.lagId().hasContent()==true)
        		{
        			ddiCols.lagId().put(rowIndex,ddiCols.lagId()(0));
        		}
    		}

    		// Set SPW id separately
    		ddiCols.spectralWindowId().put(rowIndex,ddiStart_p+spw_i);

    		rowIndex += 1;
    	}

    	// Delete the old rows
    	rownr_t nrowsToDelete = ddiCols.nrow()-nspws_p;
    	if (nrowsToDelete > 0)
    	{
            rownr_t rownr = ddiCols.nrow()-1;
            Vector<rownr_t> rowsToDelete(nrowsToDelete);
            for(rownr_t idx=0; idx<nrowsToDelete; idx++)
            {
                rowsToDelete(idx) = rownr;
                rownr -= 1;
            }

            ddiTable.removeRow(rowsToDelete);
    	}


    }
    else
    {
    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "DATA_DESCRIPTION sub-table not found " << LogIO::POST;
    }
}

// -----------------------------------------------------------------------
// Method to re-index Spectral Window column in Feed sub-table
// -----------------------------------------------------------------------
void MSTransformManager::reindexFeedSubTable()
{
    if(Table::isReadable(outputMs_p->feedTableName()) and !outputMs_p->feed().isNull())
    {
    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "Re-indexing FEED sub-table and removing duplicates" << LogIO::POST;

    	MSFeed feedSubtable = outputMs_p->feed();
    	MSFeedColumns tableCols(feedSubtable);
    	ScalarColumn<int> feedId = tableCols.feedId();
    	ScalarColumn<int> antennaId = tableCols.antennaId();
    	ScalarColumn<int> spectralWindowId = tableCols.spectralWindowId();
    	ScalarColumn<double> time = tableCols.time();

    	// Re-index SPWId to be 0
    	reindexColumn(spectralWindowId,0);

    	// Remove duplicates
    	std::vector<rownr_t> duplicateIdx;
    	std::map< std::pair<unsigned int,unsigned int> , double > antennaFeedTimeMap;
    	std::map< std::pair<unsigned int,unsigned int> , double >::iterator antennaFeedTimeIter;

    	for (rownr_t idx = 0; idx < spectralWindowId.nrow(); idx++)
    	{
    		std::pair<unsigned int,unsigned int> antennaFeedPair = std::make_pair(antennaId(idx),feedId(idx));
    		antennaFeedTimeIter = antennaFeedTimeMap.find(antennaFeedPair);

    		if (antennaFeedTimeIter != antennaFeedTimeMap.end())
    		{
    			if (abs(antennaFeedTimeIter->second - time(idx)) < 2*FLT_MIN)
    			{
    				duplicateIdx.push_back(idx);
    			}
    			else
    			{
    				antennaFeedTimeMap[antennaFeedPair] = time(idx);
    			}
    		}
    		else
    		{
    			antennaFeedTimeMap[antennaFeedPair] = time(idx);
    		}
    	}


    	feedSubtable.removeRow(Vector<rownr_t>(duplicateIdx.begin(),duplicateIdx.end()));

    }
    else
    {
    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__) <<
    			 "FEED sub-table not found " << LogIO::POST;
    }

	return;
}

// -----------------------------------------------------------------------
// Method to re-index Spectral Window column in SysCal sub-table
// -----------------------------------------------------------------------
void MSTransformManager::reindexSysCalSubTable()
{
    if(Table::isReadable(outputMs_p->sysCalTableName()) and !outputMs_p->sysCal().isNull())
    {
    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "Re-indexing SYSCAL sub-table and removing duplicates" << LogIO::POST;

    	MSSysCal syscalSubtable = outputMs_p->sysCal();
    	MSSysCalColumns tableCols(syscalSubtable);
    	ScalarColumn<int> feedId = tableCols.feedId();
    	ScalarColumn<int> antennaId = tableCols.antennaId();
    	ScalarColumn<int> spectralWindowId = tableCols.spectralWindowId();
    	ScalarColumn<double> time = tableCols.time();

    	// Re-index SPWId to be 0
    	reindexColumn(spectralWindowId,0);

    	// Remove duplicates
    	std::vector<rownr_t> duplicateIdx;
    	std::map< std::pair<unsigned int,unsigned int> , double > antennaFeedTimeMap;
    	std::map< std::pair<unsigned int,unsigned int> , double >::iterator antennaFeedTimeIter;

    	for (rownr_t idx = 0; idx < spectralWindowId.nrow(); idx++)
    	{
    		std::pair<unsigned int,unsigned int> antennaFeedPair = std::make_pair(antennaId(idx),feedId(idx));
    		antennaFeedTimeIter = antennaFeedTimeMap.find(antennaFeedPair);

    		if (antennaFeedTimeIter != antennaFeedTimeMap.end())
    		{
    			if (abs(antennaFeedTimeIter->second - time(idx)) < 2*FLT_MIN)
    			{
    				duplicateIdx.push_back(idx);
    			}
    			else
    			{
    				antennaFeedTimeMap[antennaFeedPair] = time(idx);
    			}
    		}
    		else
    		{
    			antennaFeedTimeMap[antennaFeedPair] = time(idx);
    		}
    	}

    	syscalSubtable.removeRow(Vector<rownr_t>(duplicateIdx.begin(),duplicateIdx.end()));

    }
    else
    {
    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "SYSCAL sub-table not found " << LogIO::POST;
    }

	return;
}

// -----------------------------------------------------------------------
// Method to re-index Spectral Window column in FreqOffset sub-table
// -----------------------------------------------------------------------
void MSTransformManager::reindexFreqOffsetSubTable()
{
    if(Table::isReadable(outputMs_p->freqOffsetTableName()) and !outputMs_p->freqOffset().isNull())
    {
    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "Re-indexing FREQ_OFFSET sub-table and removing duplicates" << LogIO::POST;

    	MSFreqOffset freqoffsetSubtable = outputMs_p->freqOffset();
    	MSFreqOffsetColumns tableCols(freqoffsetSubtable);
    	ScalarColumn<int> feedId = tableCols.feedId();
    	ScalarColumn<int> antenna1 = tableCols.antenna1();
    	ScalarColumn<int> antenna2 = tableCols.antenna2();
    	ScalarColumn<int> spectralWindowId = tableCols.spectralWindowId();
    	ScalarColumn<double> time = tableCols.time();

    	// Re-index SPWId to be 0
    	reindexColumn(spectralWindowId,0);

    	// Remove duplicates
    	std::vector<rownr_t> duplicateIdx;
    	std::map< std::pair < std::pair<unsigned int,unsigned int> , unsigned int> , double > antennaFeedTimeMap;
    	std::map< std::pair < std::pair<unsigned int,unsigned int> , unsigned int> , double >::iterator antennaFeedTimeIter;

    	for (rownr_t idx = 0; idx < spectralWindowId.nrow(); idx++)
    	{
    		std::pair < std::pair<unsigned int,unsigned int> , unsigned int> antennaFeedPair = std::make_pair(std::make_pair(antenna1(idx),antenna2(idx)),feedId(idx));
    		antennaFeedTimeIter = antennaFeedTimeMap.find(antennaFeedPair);

    		if (antennaFeedTimeIter != antennaFeedTimeMap.end())
    		{
    			if (abs(antennaFeedTimeIter->second - time(idx)) < 2*FLT_MIN)
    			{
    				duplicateIdx.push_back(idx);
    			}
    			else
    			{
    				antennaFeedTimeMap[antennaFeedPair] = time(idx);
    			}
    		}
    		else
    		{
    			antennaFeedTimeMap[antennaFeedPair] = time(idx);
    		}
    	}

    	freqoffsetSubtable.removeRow(Vector<rownr_t>(duplicateIdx.begin(),duplicateIdx.end()));

    }
    else
    {
    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
    			<< "FREQ_OFFSET sub-table not found " << LogIO::POST;
    }

    return;
}

// -----------------------------------------------------------------------
// Method to re-index Spectral Window column in a generic sub-table (with feedId, antennaId and time columns)
// -----------------------------------------------------------------------
void MSTransformManager::reindexGenericTimeDependentSubTable(const std::string& subtabname)
{
	if (Table::isReadable(outputMs_p->tableName() + "/" + subtabname))
	{
		Table subtable(outputMs_p->tableName() + "/" + subtabname, Table::Update);

		if (subtable.nrow() > 0)
		{
	    	logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< "Re-indexing SPW column of " << subtabname
	    			<< " sub-table and removing duplicates " << LogIO::POST;

			ScalarColumn<int> feedId(subtable, "FEED_ID");
			ScalarColumn<int> antennaId(subtable, "ANTENNA_ID");
			ScalarColumn<int> spectralWindowId(subtable, "SPECTRAL_WINDOW_ID");
			ScalarColumn<double> time(subtable, "TIME");

	    	// Re-index SPWId to be 0
	    	reindexColumn(spectralWindowId,0);

	    	// Remove duplicates
	    	std::vector<rownr_t> duplicateIdx;
	    	std::map< std::pair<unsigned int,unsigned int> , double > antennaFeedTimeMap;
	    	std::map< std::pair<unsigned int,unsigned int> , double >::iterator antennaFeedTimeIter;

	    	for (rownr_t idx = 0; idx < spectralWindowId.nrow(); idx++)
	    	{
	    		std::pair<unsigned int,unsigned int> antennaFeedPair = std::make_pair(antennaId(idx),feedId(idx));
	    		antennaFeedTimeIter = antennaFeedTimeMap.find(antennaFeedPair);

	    		if (antennaFeedTimeIter != antennaFeedTimeMap.end())
	    		{
	    			if (abs(antennaFeedTimeIter->second - time(idx)) < 2*FLT_MIN)
	    			{
	    				duplicateIdx.push_back(idx);
	    			}
	    			else
	    			{
	    				antennaFeedTimeMap[antennaFeedPair] = time(idx);
	    			}
	    		}
	    		else
	    		{
	    			antennaFeedTimeMap[antennaFeedPair] = time(idx);
	    		}
	    	}

	    	subtable.removeRow(Vector<rownr_t>(duplicateIdx.begin(),duplicateIdx.end()));

		}
		else
		{
			if (subtabname == std::string("FEED"))
			{
		    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
		    			<< subtabname << " sub-table found but has no valid content" << LogIO::POST;
			}
			else
			{
		    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
		    			<< subtabname << " sub-table found but has no valid content" << LogIO::POST;
			}
		}
	}
	else
	{
		if (subtabname == std::string("FEED"))
		{
	    	logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< subtabname << " sub-table not found" << LogIO::POST;
		}
		else
		{
	    	logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager", __FUNCTION__)
	    			<< subtabname << " sub-table not found" << LogIO::POST;
		}
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::getInputNumberOfChannels()
{
    // Access spectral window sub-table
    MSSpectralWindow spwTable = inputMs_p->spectralWindow();
    auto nInputSpws = spwTable.nrow();
    MSSpWindowColumns spwCols(spwTable);
    ScalarColumn<int> numChanCol = spwCols.numChan();

    // Get number of output channels per input spw
    for(rownr_t spw_idx=0; spw_idx<nInputSpws; spw_idx++)
    {
    	numOfInpChanMap_p[spw_idx] = numChanCol(spw_idx);
    }

    return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::dropNonUniformWidthChannels()
{
	// Access spectral window sub-table
	MSSpectralWindow spwTable = outputMs_p->spectralWindow();
	auto nInputSpws = spwTable.nrow();
	MSSpWindowColumns spwCols(spwTable);
    ArrayColumn<double> chanFreqCol = spwCols.chanFreq();
    ArrayColumn<double> chanWidthCol = spwCols.chanWidth();
    ArrayColumn<double> effectiveBWCol = spwCols.effectiveBW();
    ArrayColumn<double> resolutionCol = spwCols.resolution();
    ScalarColumn<int> numChanCol = spwCols.numChan();
    ScalarColumn<double> totalBandwidthCol = spwCols.totalBandwidth();

	unsigned int nChans;
	int spwId;
	for(rownr_t spw_idx=0; spw_idx<nInputSpws; spw_idx++)
	{
		nChans = numChanCol(spw_idx);
		Vector<double> widthVector = chanWidthCol(spw_idx);

    	if (outputInputSPWIndexMap_p.size()>0)
    	{
    		spwId = outputInputSPWIndexMap_p[spw_idx];
    	}
    	else
    	{
    		spwId = spw_idx;
    	}

    	// Skip this SPW in non-reindex mode
    	if ((!reindex_p) and (numOfSelChanMap_p.find(spwId) == numOfSelChanMap_p.end())) continue;

    	//logger_p << dataHandler_p->getDroppedChannelsMap() << LogIO::POST;

    	if (dataHandler_p->getDroppedChannelsMap().find(spwId) != dataHandler_p->getDroppedChannelsMap().end())
    	{
    		vector<int>::iterator iter;
    		double droppedWidth = 0;
    		vector<int> &droppedChannels = dataHandler_p->getDroppedChannelsMap()[spwId];
    		for (iter = droppedChannels.begin(); iter != droppedChannels.end(); iter++)
    		{
    			logger_p 	<< LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
    						<< "Not enough input channels to populate output channel n# "
    						<< *iter << " from SPW " << spwId << "." << endl
    						<< "The channel will be dropped in order to have an uniform grid."
    						<< LogIO::POST;

    			droppedWidth += widthVector(*iter);
    		}

    		// Calculate final number of channels
    		unsigned int nChansFinal = nChans-droppedChannels.size();

    		if (nChansFinal <= 0)
    		{
    			logger_p 	<< LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
    						<< "Channel selection does not allow to produce any output channel with the requested width "
    						<< LogIO::POST;

    			throw AipsError("Channel selection does not allow to produce any output channel with the requested width ");
    		}



    		numChanCol.put(spw_idx, nChansFinal);

    		// Total BW has to be reduced to account for the dropped channels
    		totalBandwidthCol.put(spw_idx, totalBandwidthCol(spw_idx)-droppedWidth);

    		// Get current vectors
    		Vector<double> effectiveBWVector = effectiveBWCol(spw_idx);
    		Vector<double> resolutionVector = resolutionCol(spw_idx);
    		Vector<double> frequencyVector = chanFreqCol(spw_idx);

    		// Declare new vectors
    		Vector<double> newWidthVector(nChansFinal);
    		Vector<double> newEffectiveBWVector(nChansFinal);
    		Vector<double> newResolutionVector(nChansFinal);
    		Vector<double> newFrequencyVector(nChansFinal);

    		// Create a new frequency vector
    		unsigned int finalIdx = 0;
    		vector<int>::iterator matchIdx;
    		for (unsigned int idx=0;idx < widthVector.size(); idx++)
    		{
    			matchIdx = find (droppedChannels.begin(), droppedChannels.end(), idx);
    			if (matchIdx == droppedChannels.end() )
    			{
    				newWidthVector(finalIdx) = widthVector(idx);
    				newEffectiveBWVector(finalIdx) = effectiveBWVector(idx);
    				newResolutionVector(finalIdx) = resolutionVector(idx);
    				newFrequencyVector(finalIdx) = frequencyVector(idx);
        			finalIdx ++;
    			}
    		}

    		// Put new vectors in corresponding columns
    		chanWidthCol.put(spw_idx, newWidthVector);
    		effectiveBWCol.put(spw_idx, newEffectiveBWVector);
    		resolutionCol.put(spw_idx, newResolutionVector);
    		chanFreqCol.put(spw_idx, newFrequencyVector);

    		// Update output number of channels
    		if (regridding_p) inputOutputSpwMap_p[spw_idx].second.resize(nChansFinal);
    	}
	}

	return;
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::getOutputNumberOfChannels()
{
	if (regridding_p or combinespws_p)
	{
		map<unsigned int,unsigned int>::iterator iter;
		for(iter = numOfSelChanMap_p.begin(); iter != numOfSelChanMap_p.end(); iter++)
		{
			if (freqbinMap_p.find(iter->first) == freqbinMap_p.end())
			{
				// When doing only re-gridding, maybe not all SPWs require pre-averaging
				if (not combinespws_p)
				{
					freqbinMap_p[iter->first] = 1;
				}
				// When combining SPWs all of them get the same freqbin
				else
				{
					freqbinMap_p[iter->first] = freqbinMap_p[0];
				}
			}
		}
	}

	// Access spectral window sub-table
	MSSpectralWindow spwTable = outputMs_p->spectralWindow();
    auto nInputSpws = spwTable.nrow();
    MSSpWindowColumns spwCols(spwTable);
    ScalarColumn<int> numChanCol = spwCols.numChan();
    ArrayColumn<double> chanFreqCol = spwCols.chanFreq();

    if (combinespws_p)
    {
		map<unsigned int,unsigned int>::iterator iter;
		for(iter = numOfSelChanMap_p.begin(); iter != numOfSelChanMap_p.end(); iter++)
		{
			// Note: This will truncate the result, but it is ok because we are dropping the last channel
			numOfOutChanMap_p[iter->first] = numOfSelChanMap_p[iter->first] / freqbinMap_p[iter->first];
		}
    }
    else
    {
	    // Get number of output channels per input spw
	    int spwId;
	    for(rownr_t spw_idx=0; spw_idx<nInputSpws; spw_idx++)
	    {
	    	if (outputInputSPWIndexMap_p.size()>0)
	    	{
	    		spwId = outputInputSPWIndexMap_p[spw_idx];
	    	}
	    	else
	    	{
	    		spwId = spw_idx;
	    	}

	    	numOfOutChanMap_p[spwId] = numChanCol(spw_idx);
	    }
    }

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::calculateWeightAndSigmaFactors()
{
	map<unsigned int,unsigned int>::iterator iter;
	for(iter = numOfSelChanMap_p.begin(); iter != numOfSelChanMap_p.end(); iter++)
	{
		weightFactorMap_p[iter->first] = (float)numOfSelChanMap_p[iter->first] /
										(float)numOfInpChanMap_p[iter->first];
		sigmaFactorMap_p[iter->first] = 1./sqrt((float)numOfSelChanMap_p[iter->first] /
										(float)numOfOutChanMap_p[iter->first]);
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::calculateNewWeightAndSigmaFactors()
{

	map<unsigned int, unsigned int>::iterator iter;
	for (iter = numOfSelChanMap_p.begin(); iter != numOfSelChanMap_p.end(); iter++)
	{
		// Populateremaining SPWs of weight factor map
		if (newWeightFactorMap_p.find(iter->first)== newWeightFactorMap_p.end())
		{
			// When doing only re-gridding, maybe not all SPWs require pre-averaging
			if (not combinespws_p)
			{
				newWeightFactorMap_p[iter->first] = 1;
			}
			// When combining SPWs all of them get the same freqbin
			else
			{
				newWeightFactorMap_p[iter->first] = newWeightFactorMap_p[0];
			}
		}

		// Populate sigma factor map
		newSigmaFactorMap_p[iter->first] = 1 / sqrt(newWeightFactorMap_p[iter->first]);
	}

	return;
}

// -----------------------------------------------------------------------
// Method to check if flag category has to be filled
// -----------------------------------------------------------------------
void MSTransformManager::checkFillFlagCategory()
{
	inputFlagCategoryAvailable_p = false;
	if (	!selectedInputMsCols_p->flagCategory().isNull()
			&& selectedInputMsCols_p->flagCategory().isDefined(0)
			&& selectedInputMsCols_p->flagCategory()(0).shape() == 3)
	{
		inputFlagCategoryAvailable_p = true;
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Optional column FLAG_CATEGORY found in input MS will be written to output MS" << LogIO::POST;
	}

	return;
}

// -----------------------------------------------------------------------
// Method to check if weight spectrum column has to be filled
// -----------------------------------------------------------------------
void MSTransformManager::checkFillWeightSpectrum()
{
	inputWeightSpectrumAvailable_p = false;
	if (!selectedInputMsCols_p->weightSpectrum().isNull() and
            selectedInputMsCols_p->weightSpectrum().isDefined(0))
	{
		inputWeightSpectrumAvailable_p = true;
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Optional column WEIGHT_SPECTRUM found in input MS will be written to output MS" << LogIO::POST;
	}
}

/**
 * Early check for a potential issue that would prevent an MSTransform
 * setup which looks in principle fine from running correctly. Ensures
 * that we catch a current limitation in the underlying iterators /
 * VI/VB2 framework whereby combinespws won't work when the number of
 * channels is different for different SPWs.
 *
 * Requires that numOfInpChanMap_p be populated previously (in
 * getInputNumberOfChannels()).
 *
 * @throws AipsError if combinespws is enabled and the input MS of the
 * current configuration has different number of channels for
 * different SPWs
 */
void MSTransformManager::checkSPWChannelsKnownLimitation()
{
  if (not combinespws_p)
    return;

  auto nSpws = inputMs_p->spectralWindow().nrow();
  if (1 >= nSpws or numOfInpChanMap_p.empty() or numOfSelChanMap_p.empty())
    return;

  auto firstNum = numOfSelChanMap_p.begin()->second;
  auto diff = std::find_if(numOfSelChanMap_p.begin(), numOfSelChanMap_p.end(),
			   [&firstNum](const std::pair<unsigned int,unsigned int> &other) {
			     return firstNum != other.second; });


  if (numOfSelChanMap_p.end() != diff) {
    auto otherNum = diff->second;
    throw AipsError("Currently the option 'combinespws' is only supported when the number "
		    "of channels is the same for all the spw's selected. One of the SPWs "
		    "selected has " + std::to_string(firstNum) + " channels, but another "
		    "selected SPW has " + std::to_string(otherNum) + " channels.");
  }
}

/**
 * Early check to issue a warning if the data was preaveraged
 * by the correlator ans we are performing a further
 * smoothing and average.
 */
void MSTransformManager::checkCorrelatorPreaveraging()
{
  std::string spwPreaveraged;
  if (hanningSmooth_p || channelAverage_p)
  {
    auto spwTable = inputMs_p->spectralWindow();
    MSSpWindowColumns spwColumns(spwTable);
    if (spwTable.tableDesc().isColumn("SDM_WINDOW_FUNCTION") &&
        spwTable.tableDesc().columnDescSet().isDefined("SDM_WINDOW_FUNCTION") &&
        spwTable.tableDesc().isColumn("SDM_NUM_BIN") &&
        spwTable.tableDesc().columnDescSet().isDefined("SDM_NUM_BIN"))
    {
      auto nrows = spwColumns.nrow();
      auto effBWCol = spwColumns.effectiveBW();
      auto chanWidthCol = spwColumns.chanWidth();
      ScalarColumn<std::string> windowFunctionCol(spwTable, "SDM_WINDOW_FUNCTION");
      ScalarColumn<int> numBinCol(spwTable, "SDM_NUM_BIN");
      for (size_t spwIdx = 0; spwIdx < nrows; spwIdx++)
      {
        auto numBin =  numBinCol(spwIdx);
        auto windowFunction = windowFunctionCol(spwIdx);
        if(windowFunction != "UNKNOWN" && numBin != 1)
          spwPreaveraged += std::to_string(spwIdx)+" ";
      }
    }
  }

  if(spwPreaveraged != "")
    logger_p << LogIO::WARN<<LogOrigin("MSTransformManager", __func__) <<
        "The data has already been preaveraged by the correlator but "
        "further smoothing or averaging has been requested. "
        "Preaveraged SPWs are: "<<spwPreaveraged<<LogIO::POST;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::checkDataColumnsAvailable()
{
	dataColumnAvailable_p = false;
	correctedDataColumnAvailable_p = false;
	modelDataColumnAvailable_p = false;


	floatDataColumnAvailable_p = false;
	lagDataColumnAvailable_p = false;


	// DATA
	if (inputMs_p->tableDesc().isColumn(MS::columnName(MS::DATA)))
	{
		dataColumnAvailable_p = true;
	}


	// CORRECTED_DATA already exists in the input MS
	if (inputMs_p->tableDesc().isColumn(MS::columnName(MS::CORRECTED_DATA)))
	{
		correctedDataColumnAvailable_p = true;
	}
	// CORRECTED_DATA does not exist but there is a calibration parameter set available
	else if (calibrate_p and (makeVirtualCorrectedColReal_p or bufferMode_p))
	{
		correctedDataColumnAvailable_p = true;
	}
	// There is no calibration parameter set available
	else
	{
		// TODO: Inform that virtual CORRECTED_DATA is not available

		// Unset makeVirtualModelColReal_p as virtual CORRECTED col. is not available
		makeVirtualCorrectedColReal_p = false;
	}

	// FLOAT_DATA
	if (inputMs_p->tableDesc().isColumn(MS::columnName(MS::FLOAT_DATA)))
	{
		floatDataColumnAvailable_p = true;
	}


	// MODEL_DATA already exists in the input MS
	if (inputMs_p->tableDesc().isColumn(MS::columnName(MS::MODEL_DATA)))
	{
		modelDataColumnAvailable_p = true;
	}
	// MODEL_DATA does not exist but there is a model available in the SOURCE sub-table
	// MODEL_DATA should not be made real if the user does not specify it implicitly
	else if (inputMs_p->source().isColumn(MSSource::SOURCE_MODEL) and makeVirtualModelColReal_p)
	{
		modelDataColumnAvailable_p = true;
	}
	// CAS-7390: Provide default MODEL_DATA in buffer mode
	else if (bufferMode_p and not floatDataColumnAvailable_p) // MODEL is not defined for SD data
	{
		makeVirtualModelColReal_p = true;
		modelDataColumnAvailable_p = true;
	}
	// There is no model available in the SOURCE sub-table
	else
	{
		modelDataColumnAvailable_p = false;

		// Inform that virtual MODEL_DATA is not available
		if (makeVirtualModelColReal_p)
		{
			if (bufferMode_p)
			{
				logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Requested to make virtual MODEL_DATA column available from MSTransformBuffer but"
						<< "SOURCE_MODEL column is not present in SOURCE sub-table"
						<< LogIO::POST;
			}
			else
			{
				logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
						 << "Requested to make virtual MODEL_DATA column real but "
						 << "SOURCE_MODEL column is not present in SOURCE sub-table"
						 << LogIO::POST;
			}
		}

		// Unset makeVirtualModelColReal_p as virtual MODEL col. is not available
		makeVirtualModelColReal_p = false;
	}


	// LAG_DATA
	if (inputMs_p->tableDesc().isColumn(MS::columnName(MS::LAG_DATA)))
	{
		lagDataColumnAvailable_p = true;
	}

	return;
}

// -----------------------------------------------------------------------
// Method to check which data columns have to be filled
// -----------------------------------------------------------------------
void MSTransformManager::checkDataColumnsToFill()
{
	dataColMap_p.clear();
	bool mainColSet=false;
	timeAvgOptions_p = vi::AveragingOptions(vi::AveragingOptions::Nothing);

	if (casacore::StringContains(datacolumn_p, "ALL"))
	{
		if (dataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::DATA] = MS::DATA;
			colCheckInfo(MS::columnName(MS::DATA),MS::columnName(dataColMap_p[MS::DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageObserved;
			timeAvgOptions_p |= vi::AveragingOptions::ObservedFlagWeightAvgFromSIGMA;
		}

		if (correctedDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::CORRECTED_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::CORRECTED_DATA] = MS::CORRECTED_DATA;
			colCheckInfo(MS::columnName(MS::CORRECTED_DATA),MS::columnName(dataColMap_p[MS::CORRECTED_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageCorrected;
			timeAvgOptions_p |= vi::AveragingOptions::CorrectedFlagWeightAvgFromWEIGHT;
		}
        if (dataColumnAvailable_p && correctedDataColumnAvailable_p)
            bothDataColumnsAreOutput_p = true;


		if (modelDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::MODEL_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::MODEL_DATA] = MS::MODEL_DATA;
			colCheckInfo(MS::columnName(MS::MODEL_DATA),MS::columnName(dataColMap_p[MS::MODEL_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageModel;

			if (correctedDataColumnAvailable_p)
			{
				timeAvgOptions_p |= vi::AveragingOptions::ModelFlagWeightAvgFromWEIGHT;
			}
			else if (dataColumnAvailable_p)
			{
				timeAvgOptions_p |= vi::AveragingOptions::ModelFlagWeightAvgFromSIGMA;
			}
			else
			{
				timeAvgOptions_p |= vi::AveragingOptions::ModelPlainAvg;
			}
		}

		if (floatDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::FLOAT_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::FLOAT_DATA] = MS::FLOAT_DATA;
			colCheckInfo(MS::columnName(MS::FLOAT_DATA),MS::columnName(dataColMap_p[MS::FLOAT_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageFloat;
		}

		if (lagDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::LAG_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::LAG_DATA] = MS::LAG_DATA;
			colCheckInfo(MS::columnName(MS::LAG_DATA),MS::columnName(dataColMap_p[MS::LAG_DATA]));

			// TODO: LAG_DATA is not yet supported by TVI
			// timeAvgOptions_p |= vi::AveragingOptions::AverageLagData;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "DATA,MODEL,CORRECTED"))
	{
		if (dataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::DATA] = MS::DATA;
			colCheckInfo(MS::columnName(MS::DATA),MS::columnName(dataColMap_p[MS::DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageObserved;
			timeAvgOptions_p |= vi::AveragingOptions::ObservedFlagWeightAvgFromSIGMA;
		}

		if (correctedDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::CORRECTED_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::CORRECTED_DATA] = MS::CORRECTED_DATA;
			colCheckInfo(MS::columnName(MS::CORRECTED_DATA),MS::columnName(dataColMap_p[MS::CORRECTED_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageCorrected;
			timeAvgOptions_p |= vi::AveragingOptions::CorrectedFlagWeightAvgFromWEIGHT;
		}

        if (dataColumnAvailable_p && correctedDataColumnAvailable_p)
            bothDataColumnsAreOutput_p = true;
		if (modelDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::MODEL_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::MODEL_DATA] = MS::MODEL_DATA;
			colCheckInfo(MS::columnName(MS::MODEL_DATA),MS::columnName(dataColMap_p[MS::MODEL_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageModel;

			if (correctedDataColumnAvailable_p)
			{
				timeAvgOptions_p |= vi::AveragingOptions::ModelFlagWeightAvgFromWEIGHT;
			}
			else if (dataColumnAvailable_p)
			{
				timeAvgOptions_p |= vi::AveragingOptions::ModelFlagWeightAvgFromSIGMA;
			}
			else
			{
				timeAvgOptions_p |= vi::AveragingOptions::ModelPlainAvg;
			}
		}
	}
	else if (casacore::StringContains(datacolumn_p, "FLOAT_DATA,DATA"))
	{

		if (dataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::DATA] = MS::DATA;
			colCheckInfo(MS::columnName(MS::DATA),MS::columnName(dataColMap_p[MS::DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageObserved;
			timeAvgOptions_p |= vi::AveragingOptions::ObservedFlagWeightAvgFromSIGMA;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"DATA column requested but not available in input MS "<< LogIO::POST;
		}

		if (floatDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::FLOAT_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::FLOAT_DATA] = MS::FLOAT_DATA;
			colCheckInfo(MS::columnName(MS::FLOAT_DATA),MS::columnName(dataColMap_p[MS::FLOAT_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageFloat;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"FLOAT_DATA column requested but not available in input MS "<< LogIO::POST;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "FLOAT_DATA"))
	{
		if (floatDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::FLOAT_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::FLOAT_DATA] = MS::FLOAT_DATA;
			colCheckInfo(MS::columnName(MS::FLOAT_DATA),MS::columnName(dataColMap_p[MS::FLOAT_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageFloat;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"FLOAT_DATA column requested but not available in input MS "<< LogIO::POST;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "LAG_DATA,DATA"))
	{
		if (dataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::DATA] = MS::DATA;
			colCheckInfo(MS::columnName(MS::DATA),MS::columnName(dataColMap_p[MS::DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageObserved;
			timeAvgOptions_p |= vi::AveragingOptions::ObservedFlagWeightAvgFromSIGMA;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"DATA column requested but not available in input MS "<< LogIO::POST;
		}

		if (lagDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::LAG_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::LAG_DATA] = MS::LAG_DATA;
			colCheckInfo(MS::columnName(MS::LAG_DATA),MS::columnName(dataColMap_p[MS::LAG_DATA]));

			// TODO: LAG_DATA is not yet supported by TVI
			// timeAvgOptions_p |= vi::AveragingOptions::AverageLagData;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"LAG_DATA column requested but not available in input MS "<< LogIO::POST;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "LAG_DATA"))
	{
		if (lagDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::LAG_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::LAG_DATA] = MS::LAG_DATA;
			colCheckInfo(MS::columnName(MS::LAG_DATA),MS::columnName(dataColMap_p[MS::LAG_DATA]));

			// TODO: LAG_DATA is not yet supported by TVI
			// timeAvgOptions_p |= vi::AveragingOptions::AverageLagData;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"LAG_DATA column requested but not available in input MS "<< LogIO::POST;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "DATA"))
	{
		if (dataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::DATA] = MS::DATA;
			colCheckInfo(MS::columnName(MS::DATA),MS::columnName(dataColMap_p[MS::DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageObserved;
			timeAvgOptions_p |= vi::AveragingOptions::ObservedFlagWeightAvgFromSIGMA;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"DATA column requested but not available in input MS "<< LogIO::POST;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "CORRECTED"))
	{
		if (correctedDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::CORRECTED_DATA;
				mainColSet = true;
			}
			dataColMap_p[MS::CORRECTED_DATA] = MS::DATA;
			correctedToData_p = true;
			colCheckInfo(MS::columnName(MS::CORRECTED_DATA),MS::columnName(dataColMap_p[MS::CORRECTED_DATA]));

			timeAvgOptions_p |= vi::AveragingOptions::AverageCorrected;
			timeAvgOptions_p |= vi::AveragingOptions::CorrectedFlagWeightAvgFromWEIGHT;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"CORRECTED_DATA column requested but not available in input MS "<< LogIO::POST;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "MODEL"))
	{

		if (modelDataColumnAvailable_p)
		{
			if (!mainColSet)
			{
				mainColumn_p = MS::MODEL_DATA;
				mainColSet = true;
			}

			dataColMap_p[MS::MODEL_DATA] = MS::DATA;
			colCheckInfo(MS::columnName(MS::MODEL_DATA),MS::columnName(dataColMap_p[MS::MODEL_DATA]));
			timeAvgOptions_p |= vi::AveragingOptions::AverageModel;
			timeAvgOptions_p |= vi::AveragingOptions::ModelPlainAvg;
		}
		else
		{
			logger_p << LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__) <<
					"MODEL_DATA column requested but not available in input MS "<< LogIO::POST;
		}
	}
	else if (casacore::StringContains(datacolumn_p, "NONE") and userBufferMode_p)
	{
		logger_p 	<< LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "No datacolumn selected in buffer mode"
					<< LogIO::POST;
	}
	else
	{
		logger_p 	<< LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
					<< "Requested data column " << datacolumn_p
					<< " is not supported, possible choices are ALL,DATA,CORRECTED,MODEL,FLOAT_DATA,LAG_DATA"
					<< LogIO::POST;
	}

        if (produceModel_p) {
            const auto colname = (MS::DATA == mainColumn_p) ? "DATA" : "CORRECTED_DATA";
            logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
                     << "Will produce a MODEL_DATA column in the output MS, "
                     << "with the fit calculated for input " << colname
                     << LogIO::POST;
            dataColMap_p[MS::MODEL_DATA] = mainColumn_p;
        }

	// Add shortcuts to be used in the context of WeightSpectrum related transformations
	dataColMap::iterator iter;

	// Check if we are doing DATA
	iter = dataColMap_p.find(MS::DATA);
	if (iter != dataColMap_p.end()) doingData_p = true;

	// Check if we are doing CORRECTED_DATA
	iter = dataColMap_p.find(MS::CORRECTED_DATA);
	if (iter != dataColMap_p.end()) doingCorrected_p = true;

	// Check if we are doing MODEL_DATA
	iter = dataColMap_p.find(MS::MODEL_DATA);
	if (iter != dataColMap_p.end()) doingModel_p = true;

	return;
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::colCheckInfo(const std::string& inputColName, const std::string& outputColName)
{
	if (inputMs_p->tableDesc().isColumn(inputColName))
	{
		if (not bufferMode_p)
		{
			logger_p 	<< LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Adding " << outputColName << " column to output MS from input " << inputColName<< " column"
						<< LogIO::POST;
		}
		else
		{
			logger_p 	<< LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< inputColName << " column present in input MS will be available from MSTransformBuffer"
						<< LogIO::POST;
		}
	}
	else
	{
		if (not bufferMode_p)
		{
			logger_p 	<< LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Adding " << outputColName << " column to output MS from input virtual " << inputColName<< " column"
						<< LogIO::POST;
		}
		else
		{
			logger_p 	<< LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
						<< "Virtual " << inputColName << " column present in input MS will be available from MSTransformBuffer"
						<< LogIO::POST;
		}
	}

	return;
}


// -----------------------------------------------------------------------
// Method to determine sort columns order
// -----------------------------------------------------------------------
void MSTransformManager::setIterationApproach()
{
	unsigned int nSortColumns = 7;

	if (casacore::StringContains(timespan_p, "scan")) nSortColumns -= 1;
	if (casacore::StringContains(timespan_p, "state")) nSortColumns -= 1;
	if (casacore::StringContains(timespan_p, "field")) nSortColumns -= 1;
	if ((combinespws_p) || (spwAverage_p)) nSortColumns -= 1;

	sortColumns_p = Block<int>(nSortColumns);
	unsigned int sortColumnIndex = 0;

	sortColumns_p[0] = MS::OBSERVATION_ID;
	sortColumnIndex += 1;

	sortColumns_p[1] = MS::ARRAY_ID;
	sortColumnIndex += 1;

	if (!casacore::StringContains(timespan_p, "scan"))
	{
		sortColumns_p[sortColumnIndex] =  MS::SCAN_NUMBER;
		sortColumnIndex += 1;
	}
	else
	{
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Combining data through scans for time average " << LogIO::POST;
	}

	if (!casacore::StringContains(timespan_p, "state"))
	{
		sortColumns_p[sortColumnIndex] =  MS::STATE_ID;
		sortColumnIndex += 1;
	}
	else
	{
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Combining data through state for time average" << LogIO::POST;
	}

	if (!casacore::StringContains(timespan_p, "field"))
	{
		sortColumns_p[sortColumnIndex] =  MS::FIELD_ID;
		sortColumnIndex += 1;
	}
	else
	{
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Combining data through field time average" << LogIO::POST;
	}

	if ((!combinespws_p) && (!spwAverage_p))
	{
		sortColumns_p[sortColumnIndex] =  MS::DATA_DESC_ID;
		sortColumnIndex += 1;
	}
	else
	{
		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "Combining data from selected spectral windows" << LogIO::POST;
	}

	sortColumns_p[sortColumnIndex] =  MS::TIME;

	return;
}


// -----------------------------------------------------------------------
// Method to generate the initial iterator
// -----------------------------------------------------------------------
void MSTransformManager::generateIterator()
{
	bool isWritable = false;
	if (interactive_p) isWritable = true;

	// Prepare time average parameters (common for all cases)
	std::shared_ptr<vi::AveragingParameters> timeavgParams = nullptr;
	if (timeAverage_p)
	{
		if (maxuvwdistance_p > 0)
		{
			timeAvgOptions_p |= vi::AveragingOptions::BaselineDependentAveraging;
		}

		timeavgParams = std::make_shared<vi::AveragingParameters>
                    (timeBin_p, .0, vi::SortColumns(sortColumns_p, false),
                     timeAvgOptions_p, maxuvwdistance_p, nullptr, isWritable, dx_p, dy_p);
	}

	// Calibrating VI
	if (uvcontsub_p)
	{
		// First determine number of layers
		unsigned int nTVIs = 1;
		if (timeAverage_p) nTVIs++;
		if (uvcontsub_p) nTVIs++;

		// Init vector of TVI factories and populate it
		unsigned int TVIFactoryIdx = 0;
		Vector<vi::ViiLayerFactory*> TVIFactories(nTVIs);

		// Data layer
		vi::IteratingParameters ipar(timeBin_p,vi::SortColumns(sortColumns_p, false));
		vi::VisIterImpl2LayerFactory dataLayerTVIFactory(selectedInputMs_p,ipar,isWritable);
		TVIFactories[TVIFactoryIdx]=&dataLayerTVIFactory;
		TVIFactoryIdx++;

		// Time avg. layer
		std::unique_ptr<vi::AveragingVi2LayerFactory> timeAverageTVIFactory;
		if (timeAverage_p)
		{
			timeAverageTVIFactory.reset(new vi::AveragingVi2LayerFactory(*timeavgParams));
			TVIFactories[TVIFactoryIdx]=timeAverageTVIFactory.get();
			TVIFactoryIdx++;
		}

		// UVContSub layer
		std::unique_ptr<vi::UVContSubTVILayerFactory> uvContSubTVIFactory;
		if (uvcontsub_p)
		{
			// needed for warning to prevent confusion with old uvcontsub!
			uvcontsubRec_p.define("allowed_spws", spwSelection_p);
			uvContSubTVIFactory.reset(new vi::UVContSubTVILayerFactory (uvcontsubRec_p));
			TVIFactories[TVIFactoryIdx]=uvContSubTVIFactory.get();
			TVIFactoryIdx++;
		}

		visibilityIterator_p = new vi::VisibilityIterator2 (TVIFactories);

		logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__)
				<< "TVI chain is " << visibilityIterator_p->ViiType() << LogIO::POST;
	}
	else if (calibrate_p || scalarAverage_p)
	{
		try
		{
			// Isolate iteration parameters
			vi::IteratingParameters iterpar;
			if (scalarAverage_p)
				iterpar = vi::IteratingParameters(timeBin_p,vi::SortColumns(sortColumns_p, false));
			else
				iterpar = vi::IteratingParameters(0,vi::SortColumns(sortColumns_p, false));

			// By callib String
			if (callib_p.length() > 0)
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager",__FUNCTION__)
					<< "OTF calibration activated, using calibration file spec to generate iterator"
					<< LogIO::POST;

				visibilityIterator_p = new vi::VisibilityIterator2(vi::LayeredVi2Factory(selectedInputMs_p, &iterpar,callib_p, timeavgParams.get()));
			}
			// By callib Record
			else if (callibRec_p.nfields() > 0)
			{
				logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager",__FUNCTION__)
					<< "OTF calibration activated, using calibration record spec to generate iterator"
					<< LogIO::POST;

				visibilityIterator_p = new vi::VisibilityIterator2(vi::LayeredVi2Factory(selectedInputMs_p, &iterpar,callibRec_p, timeavgParams.get()));
			}
			else // scalar
			{
				visibilityIterator_p = new vi::VisibilityIterator2(vi::LayeredVi2Factory(selectedInputMs_p, &iterpar));
			}
		}
		catch (const MSSelectionError &x)
		{
			delete visibilityIterator_p;

			correctedDataColumnAvailable_p = false;
			checkDataColumnsToFill();

			// Averaging VI
			if (timeAverage_p && !tviphaseshift_p)
			{
				visibilityIterator_p = new vi::VisibilityIterator2(vi::AveragingVi2Factory(*timeavgParams, selectedInputMs_p));
			}
			// Polarization Averaging VI
			else if (polAverage_p) {
				visibilityIterator_p = new vi::VisibilityIterator2(vi::PolAverageVi2Factory(polAverageConfig_p, selectedInputMs_p,
					vi::SortColumns(sortColumns_p, false), timeBin_p, isWritable));
			}
			// Pointings Interpolator VI
			else if (pointingsInterpolation_p) {
				visibilityIterator_p = new vi::VisibilityIterator2(vi::PointingInterpolationVi2Factory(pointingsInterpolationConfig_p, selectedInputMs_p,
					vi::SortColumns(sortColumns_p, false), timeBin_p, isWritable));
			}
			// CAS-12706 To run phase shift via a TVI which has
			// support for shifting across large offset/angles
			else if (tviphaseshift_p) {

				// First determine number of layers
				unsigned int nTVIs = (timeAverage_p ? 3 : 2);

				// Init vector of TVI factories and populate it
				unsigned int TVIFactoryIdx = 0;
				Vector<vi::ViiLayerFactory*> TVIFactories(nTVIs);

				// Data layer
				vi::IteratingParameters ipar(timeBin_p,vi::SortColumns(sortColumns_p, false));
				vi::VisIterImpl2LayerFactory dataLayerTVIFactory(selectedInputMs_p,ipar,isWritable);
				TVIFactories[TVIFactoryIdx++]=&dataLayerTVIFactory;

				// Time avg. layer
				std::unique_ptr<vi::AveragingVi2LayerFactory> timeAverageTVIFactory;
				if (timeAverage_p)
				{
					timeAverageTVIFactory.reset(new vi::AveragingVi2LayerFactory(*timeavgParams));
					TVIFactories[TVIFactoryIdx++]=timeAverageTVIFactory.get();
				}

				// Phaseshift layer
				vi::PhaseShiftingTVILayerFactory phaseShiftingTVILayerFactory(tviphaseshiftConfig_p);
				TVIFactories[TVIFactoryIdx]=&phaseShiftingTVILayerFactory;

				visibilityIterator_p = new vi::VisibilityIterator2 (TVIFactories);
			}
			// Plain VI
			else
			{
				visibilityIterator_p = new vi::VisibilityIterator2(*selectedInputMs_p,vi::SortColumns(sortColumns_p, false),
																	isWritable, NULL, timeBin_p);
			}
		}
		catch (const AipsError &x)
		{
			logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager",__FUNCTION__)
				<< "Error initializing calibration VI: " << x.getMesg()
				<< LogIO::POST;
			throw(x);
		}
	}
	// Averaging VI
	else if (timeAverage_p && !tviphaseshift_p)
	{
		visibilityIterator_p = new vi::VisibilityIterator2(vi::AveragingVi2Factory(*timeavgParams, selectedInputMs_p));
	}
	// Polarization Averaging VI
	else if (polAverage_p) {
		visibilityIterator_p = new vi::VisibilityIterator2(vi::PolAverageVi2Factory(polAverageConfig_p, selectedInputMs_p,
			vi::SortColumns(sortColumns_p, false), timeBin_p, isWritable));
	}
	// VI interpolating pointing directions
	else if (pointingsInterpolation_p) {
		visibilityIterator_p = new vi::VisibilityIterator2(vi::PointingInterpolationVi2Factory(pointingsInterpolationConfig_p, selectedInputMs_p,
			vi::SortColumns(sortColumns_p, false), timeBin_p, isWritable));
	}
	// CAS-12706 To run phase shift via a TVI which has
	// support for shifting across large offset/angles
	else if (tviphaseshift_p) {

		// First determine number of layers
		unsigned int nTVIs = (timeAverage_p ? 3 : 2);

		// Init vector of TVI factories and populate it
		unsigned int TVIFactoryIdx = 0;
		Vector<vi::ViiLayerFactory*> TVIFactories(nTVIs);

		// Data layer
		vi::IteratingParameters ipar(timeBin_p,vi::SortColumns(sortColumns_p, false));
		vi::VisIterImpl2LayerFactory dataLayerTVIFactory(selectedInputMs_p,ipar,isWritable);
		TVIFactories[TVIFactoryIdx++]=&dataLayerTVIFactory;

		// Time avg. layer
		std::unique_ptr<vi::AveragingVi2LayerFactory> timeAverageTVIFactory;
		if (timeAverage_p)
		{
			timeAverageTVIFactory.reset(new vi::AveragingVi2LayerFactory(*timeavgParams));
			TVIFactories[TVIFactoryIdx++]=timeAverageTVIFactory.get();
		}

		// Phaseshift layer
		vi::PhaseShiftingTVILayerFactory phaseShiftingTVILayerFactory(tviphaseshiftConfig_p);
		TVIFactories[TVIFactoryIdx]=&phaseShiftingTVILayerFactory;

		visibilityIterator_p = new vi::VisibilityIterator2 (TVIFactories);
    }
    // Offline ATM correction
	else if (doAtmCor_p) {
		visibilityIterator_p = new vi::VisibilityIterator2(
			vi::SDAtmosphereCorrectionVi2Factory(
				atmCorConfig_p, selectedInputMs_p, vi::SortColumns(sortColumns_p, false), timeBin_p, isWritable
			)
		);
	}
	// Plain VI
	else
	{
		visibilityIterator_p = new vi::VisibilityIterator2(*selectedInputMs_p,vi::SortColumns(sortColumns_p, false),
															isWritable, NULL, timeBin_p);
	}

	if (timeAverage_p) visibilityIterator_p->setWeightScaling(vi::WeightScaling::generateUnityWeightScaling());
	if (channelSelector_p != NULL) visibilityIterator_p->setFrequencySelection(*channelSelector_p);

	return;
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setupBufferTransformations(vi::VisBuffer2 *vb)
{
	// Calculate number of rows to add to the output MS depending on the combination parameters
	unsigned int rowsToAdd = 0;

	if ((combinespws_p) or (nspws_p > 1))
	{
		// Fill baseline map using as key Ant1,Ant2,Scan and State,
		// Which are the elements that can be combined in one chunk
		rowIndex_p.clear();
		baselineMap_p.clear();
		Vector<int> antenna1 = vb->antenna1();
		Vector<int> antenna2 = vb->antenna2();
		Vector<int> scan = vb->scan();
		Vector<int> state = vb->stateId();
		int relativeTimeInMiliseconds = 0;
		for (unsigned int row=0;row<antenna1.size();row++)
		{
			pair<unsigned int,unsigned int> baseline = std::make_pair(antenna1(row),antenna2(row));
			relativeTimeInMiliseconds = (int)floor(1E3*(vb->time()(row) - vb->time()(0)));
			pair< pair<unsigned int,unsigned int>, unsigned int > baselineTime = std::make_pair(baseline,relativeTimeInMiliseconds);

			// Fill row index vector with to the first row for every element in the baseline map
			if (baselineMap_p.find(baselineTime) == baselineMap_p.end())
			{
				rowIndex_p.push_back(row);
			}

			baselineMap_p[baselineTime].push_back(row);

		}

		rowsToAdd = baselineMap_p.size();

		// Fill row index vector with to the first row for every element in the baseline map
		// jagonzal (CAS-8492): For SPW separation only we don't
		// follow the baselineMap order but the input order
		if (combinespws_p)
		{
			unsigned int rowIndex = 0;
			rowIndex_p.clear();
			for (baselineMap::iterator iter = baselineMap_p.begin(); iter != baselineMap_p.end(); iter++)
			{
				rowIndex_p.push_back((iter->second)[0]);
				rowIndex ++;
			}
		}
	}
	else
	{
		rowsToAdd = vb->nRows();
	}

	// Initialize reference frame transformation parameters
	if (refFrameTransformation_p)
	{
		initFrequencyTransGrid(vb);
	}

	// Calculate total number for rows to add
	nRowsToAdd_p = rowsToAdd*nspws_p;

    return;

}

// -----------------------------------------------------------------------
// Fill output MS with data from an input VisBuffer
// -----------------------------------------------------------------------
void MSTransformManager::fillOutputMs(vi::VisBuffer2 *vb)
{
	setupBufferTransformations(vb);

	if (not bufferMode_p)
	{
		// Create RowRef object to fill new rows
		auto currentRows = outputMs_p->nrow();
		RefRows rowRef( currentRows, currentRows + nRowsToAdd_p/nspws_p - 1);

		// Add new rows to output MS
		outputMs_p->addRow(nRowsToAdd_p,false);

		// Fill new rows
		weightSpectrumFlatFilled_p = false;
		weightSpectrumFromSigmaFilled_p = false;
	    fillWeightCols(vb,rowRef);
	    fillDataCols(vb,rowRef);
		fillIdCols(vb,rowRef);
	}

    return;
}

// -----------------------------------------------------------------------
// Method to initialize the input frequency grid to change reference frame
// -----------------------------------------------------------------------
void MSTransformManager::initFrequencyTransGrid(vi::VisBuffer2 *vb)
{
	// NOTE (jagonzal): According to dpetry the difference between times is negligible but he recommends to use TIME
	//                  However it does not cross-validate unless we use timeMeas from the MS columns
	ScalarMeasColumn<MEpoch> mainTimeMeasCol = selectedInputMsCols_p->timeMeas();
	MEpoch currentRowTime = mainTimeMeasCol(vb->rowIds()(0));

	// CAS-6778: Support for new ref. frame SOURCE that requires radial velocity correction
	MDoppler radVelCorr;
	MDirection inputFieldDirection;
	bool radVelSignificant = false;
	if (radialVelocityCorrection_p && inputMSFieldCols_p->needInterTime(vb->fieldId()(0)))
	{
		MRadialVelocity mRV = inputMSFieldCols_p->radVelMeas(vb->fieldId()(0),vb->time()(0));
		Quantity mrv = mRV.get("m/s");
		radVelCorr =  MDoppler(-mrv); // NOTE: opposite sign to achieve correction
		if (fabs(mrv.getValue()) > 1E-6) radVelSignificant = true;

		inputFieldDirection = inputMSFieldCols_p->phaseDirMeas(vb->fieldId()(0), vb->time()(0));
	}
	else
	{
		inputFieldDirection = vb->phaseCenter();
	}

	MFrequency::Ref inputFrameRef = MFrequency::Ref(inputReferenceFrame_p,
													MeasFrame(inputFieldDirection, observatoryPosition_p, currentRowTime));

	MFrequency::Ref outputFrameRef;
	outputFrameRef = MFrequency::Ref(outputReferenceFrame_p,
			MeasFrame(phaseCenter_p, observatoryPosition_p, referenceTime_p));

	freqTransEngine_p = MFrequency::Convert(MSTransformations::Hz, inputFrameRef, outputFrameRef);

	int spwIndex = 0;
	if (not combinespws_p)
	{
		// jagonzal : It is not necessary to map spwIndex because we
		// pass the original SPWId down to the interpol1D method
		spwIndex = vb->spectralWindows()(0);
	}


	if (fftShiftEnabled_p)
	{
		unsigned int centralChan = inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ.size()/2;

		double oldCentralFrequencyBeforeRegridding = inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ[centralChan];
		double newCentralFrequencyBeforeRegriddingAtCurrentTime =
				freqTransEngine_p(oldCentralFrequencyBeforeRegridding).get(MSTransformations::Hz).getValue();

		// CAS-6778: Support for new ref. frame SOURCE that requires radial velocity correction
		if (radVelSignificant)
		{
			Vector<double> tmp(1,newCentralFrequencyBeforeRegriddingAtCurrentTime);
			newCentralFrequencyBeforeRegriddingAtCurrentTime = radVelCorr.shiftFrequency(tmp)(0);
		}

		double newCentralFrequencyBeforeRegriddingAtReferenceTime = inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ_aux[centralChan];
		double absoluteShift = newCentralFrequencyBeforeRegriddingAtCurrentTime - newCentralFrequencyBeforeRegriddingAtReferenceTime;

		double chanWidth = inputOutputSpwMap_p[spwIndex].second.CHAN_FREQ[1] - inputOutputSpwMap_p[spwIndex].second.CHAN_FREQ[0];
		double bandwidth = inputOutputSpwMap_p[spwIndex].second.CHAN_FREQ[inputOutputSpwMap_p[spwIndex].second.NUM_CHAN-1] - inputOutputSpwMap_p[spwIndex].second.CHAN_FREQ[0];
		bandwidth += chanWidth;

		fftShift_p = - absoluteShift / bandwidth;

                std::ostringstream current;
                current << setprecision(numeric_limits<double>::max_digits10)
                        << newCentralFrequencyBeforeRegriddingAtCurrentTime;
                std::ostringstream reference;
                reference << setprecision(numeric_limits<double>::max_digits10)
                          << newCentralFrequencyBeforeRegriddingAtReferenceTime;
                logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager",__FUNCTION__)
                         << "Using fftshift interpolation. The absolute shift is the "
                         << "new central frequency at current (input SPW) time - new "
                         << "central frequency "
                         << "at reference (output SPW) time\nAbsolute shift: "
                         << current.str()
                         << " - " << reference.str()
                         << " = " << absoluteShift << ", bandwidth " << bandwidth
                         << ", relative shift: " << fftShift_p << LogIO::POST;

	}
	else
	{
	    for(unsigned int chan_idx=0; chan_idx<inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ.size(); chan_idx++)
	    {
	    	inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ_aux[chan_idx] =
	    	freqTransEngine_p(inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ[chan_idx]).get(MSTransformations::Hz).getValue();
	    }

	    /*
		ostringstream oss;
		oss.precision(30);
		oss << " field direction input frame=" << inputFieldDirection << endl;
		oss << " input frame=" << inputFrameRef << endl;
		oss << " field direction output frame=" << phaseCenter_p << endl;
		oss << " output frame=" << outputFrameRef << endl;
		oss << " transformation engine=" << freqTransEngine_p << endl;
		oss << " before transformation=" << inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ[0] << endl;
		oss << " after transformation=" << inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ_aux[0] << endl;
		*/


    	if (radVelSignificant)
    	{
    		inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ_aux =
    				radVelCorr.shiftFrequency(inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ_aux);

    		/*
    		oss << " correction engine=" << radVelCorr << endl;
    		oss << " after radial velocity correction=" << inputOutputSpwMap_p[spwIndex].first.CHAN_FREQ_aux[0] << endl;
			*/
    	}

		//logger_p << LogIO::NORMAL << LogOrigin("MSTransformManager", __FUNCTION__) << oss.str() << LogIO::POST;
	}

	return;
}

// ----------------------------------------------------------------------------------------
// Fill auxiliary (meta data) columns which don't depend on the SPW (merely consist of Ids)
// ----------------------------------------------------------------------------------------
void MSTransformManager::fillIdCols(vi::VisBuffer2 *vb,RefRows &rowRef)
{
    // Declare common auxiliary variables
    RefRows absoluteRefRows(rowRef.firstRow(),rowRef.firstRow()+nRowsToAdd_p-1);
    Vector<int> tmpVectorInt(nRowsToAdd_p,0);
    Vector<double> tmpVectorDouble(nRowsToAdd_p,0.0);
    Vector<bool> tmpVectorbool(nRowsToAdd_p,false);

    // Special case for Data description Id
    if (transformDDIVector(vb->dataDescriptionIds(),tmpVectorInt))
    {
        outputMsCols_p->dataDescId().putColumnCells(absoluteRefRows,tmpVectorInt);
    }
    else
    {
        outputMsCols_p->dataDescId().putColumnCells(absoluteRefRows,vb->dataDescriptionIds());
    }

    // Re-indexable Columns
    transformAndWriteReindexableVector(vb->observationId(),tmpVectorInt,true,
                                       inputOutputObservationIndexMap_p,
                                       outputMsCols_p->observationId(),absoluteRefRows);
    transformAndWriteReindexableVector(vb->arrayId(),tmpVectorInt,true,
                                       inputOutputArrayIndexMap_p,
                                       outputMsCols_p->arrayId(),absoluteRefRows);
    transformAndWriteReindexableVector(vb->fieldId(),tmpVectorInt,!casacore::StringContains(timespan_p, "field"),
                                       inputOutputFieldIndexMap_p,
                                       outputMsCols_p->fieldId(),absoluteRefRows);
    transformAndWriteReindexableVector(vb->stateId(),tmpVectorInt,!casacore::StringContains(timespan_p, "state"),
                                       inputOutputScanIntentIndexMap_p,
                                       outputMsCols_p->stateId(),absoluteRefRows);
    transformAndWriteReindexableVector(vb->antenna1(),tmpVectorInt,false,
                                       inputOutputAntennaIndexMap_p,
                                       outputMsCols_p->antenna1(),absoluteRefRows);
    transformAndWriteReindexableVector(vb->antenna2(),tmpVectorInt,false,
                                       inputOutputAntennaIndexMap_p,
                                       outputMsCols_p->antenna2(),absoluteRefRows);

    // Not Re-indexable Columns
    transformAndWriteNotReindexableVector(vb->scan(),tmpVectorInt,!casacore::StringContains(timespan_p, "scan"),outputMsCols_p->scanNumber(),absoluteRefRows);
    transformAndWriteNotReindexableVector(vb->processorId(),tmpVectorInt,false,outputMsCols_p->processorId(),absoluteRefRows);
    transformAndWriteNotReindexableVector(vb->feed1(),tmpVectorInt,false,outputMsCols_p->feed1(),absoluteRefRows);
    transformAndWriteNotReindexableVector(vb->feed2(),tmpVectorInt,false,outputMsCols_p->feed2(),absoluteRefRows);
    transformAndWriteNotReindexableVector(vb->time(),tmpVectorDouble,false,outputMsCols_p->time(),absoluteRefRows);
    transformAndWriteNotReindexableVector(vb->timeCentroid(),tmpVectorDouble,false,outputMsCols_p->timeCentroid(),absoluteRefRows);
    transformAndWriteNotReindexableVector(vb->timeInterval(),tmpVectorDouble,false,outputMsCols_p->interval(),absoluteRefRows);

    // Special case for vectors that have to be averaged
    if (combinespws_p)
    {
        mapAndAverageVector(vb->flagRow(),tmpVectorbool);
        outputMsCols_p->flagRow().putColumnCells(absoluteRefRows, tmpVectorbool);

        // jagonzal: We average exposures by default, if they are the same we obtain the same results
        mapAndAverageVector(vb->exposure(),tmpVectorDouble);
        outputMsCols_p->exposure().putColumnCells(absoluteRefRows, tmpVectorDouble);
    }
    else
    {
        transformAndWriteNotReindexableVector(vb->flagRow(),tmpVectorbool,false,outputMsCols_p->flagRow(),absoluteRefRows);
        transformAndWriteNotReindexableVector(vb->exposure(),tmpVectorDouble,false,outputMsCols_p->exposure(),absoluteRefRows);
    }

    if (combinespws_p)
    {
        Matrix<double> tmpUvw(IPosition(2,3,rowRef.nrows()),0.0);
        Matrix<float> tmpMatrixFloat(IPosition(2,vb->nCorrelations(),rowRef.nrows()),0.0);

        mapMatrix(vb->uvw(),tmpUvw);
        writeMatrix(tmpUvw,outputMsCols_p->uvw(),rowRef,nspws_p);

        // WEIGHT/SIGMA are defined as the median of WEIGHT_SPECTRUM / SIGMA_SPECTRUM in the case of SPECTRUM transformation
        if (not spectrumTransformation_p)
        {
            if (newWeightFactorMap_p.size() > 0)
            {
                mapAndScaleMatrix(vb->weight(),tmpMatrixFloat,newWeightFactorMap_p,vb->spectralWindows());
                writeMatrix(tmpMatrixFloat,outputMsCols_p->weight(),rowRef,nspws_p);
            }
            else
            {
                // jagonzal: According to dpetry we have to copy weights from the first SPW
                // This is justified since the rows to be combined _must_ be from the
                // same baseline and therefore have the same UVW coordinates in the MS (in meters).
                // They could therefore be regarded to also have the same WEIGHT, at least to
                // a good approximation.
                mapMatrix(vb->weight(),tmpMatrixFloat);
                writeMatrix(tmpMatrixFloat,outputMsCols_p->weight(),rowRef,nspws_p);
            }


            // Sigma must be redefined to 1/weight when corrected data becomes data
            if (correctedToData_p)
            {
                arrayTransformInPlace(tmpMatrixFloat, vi::AveragingTvi2::weightToSigma);
                outputMsCols_p->sigma().putColumnCells(rowRef, tmpMatrixFloat);
                writeMatrix(tmpMatrixFloat,outputMsCols_p->sigma(),rowRef,nspws_p);
            }
            else
            {
                if (newSigmaFactorMap_p.size() > 0)
                {
                    mapAndScaleMatrix(vb->sigma(),tmpMatrixFloat,newSigmaFactorMap_p,vb->spectralWindows());
                    outputMsCols_p->sigma().putColumnCells(rowRef, tmpMatrixFloat);
                    writeMatrix(tmpMatrixFloat,outputMsCols_p->sigma(),rowRef,nspws_p);
                }
                else
                {
                    // jagonzal: According to dpetry we have to copy weights from the first SPW
                    // This is justified since the rows to be combined _must_ be from the
                    // same baseline and therefore have the same UVW coordinates in the MS (in meters).
                    // They could therefore be regarded to also have the same WEIGHT, at least to
                    // a good approximation.
                    mapMatrix(vb->sigma(),tmpMatrixFloat);
                    writeMatrix(tmpMatrixFloat,outputMsCols_p->sigma(),rowRef,nspws_p);
                }
            }
        }

    }
    else
    {
        writeMatrix(vb->uvw(),outputMsCols_p->uvw(),rowRef,nspws_p);

        // WEIGHT/SIGMA are defined as the median of WEIGHT_SPECTRUM / SIGMA_SPECTRUM in the case of SPECTRUM transformation
        if (not spectrumTransformation_p)
        {
            if (correctedToData_p) {

              // weight -> weight
                Matrix<float> weights = vb->weight();
                if (newWeightFactorMap_p.size() > 0)
                {
                    if ( (newWeightFactorMap_p.find(vb->spectralWindows()(0))  != newWeightFactorMap_p.end()) and
                            (newWeightFactorMap_p[vb->spectralWindows()(0)] != 1) )
                    {
                         weights *= newWeightFactorMap_p[vb->spectralWindows()(0)];
                    }
                }
                writeMatrix(weights,outputMsCols_p->weight(),rowRef,nspws_p);

                // weight -> sigma
                arrayTransformInPlace(weights, vi::AveragingTvi2::weightToSigma);
                writeMatrix(weights,outputMsCols_p->sigma(),rowRef,nspws_p);

            }
            else if(!bothDataColumnsAreOutput_p)
            {
                // sigma -> sigma
                Matrix<float> sigma = vb->sigma();
                if (newSigmaFactorMap_p.size() > 0)
                {
                    if ( (newSigmaFactorMap_p.find(vb->spectralWindows()(0)) != newSigmaFactorMap_p.end()) and
                            (newSigmaFactorMap_p[vb->spectralWindows()(0)] != 1) )
                    {
                        sigma *= newSigmaFactorMap_p[vb->spectralWindows()(0)];
                    }
                }
                writeMatrix(sigma,outputMsCols_p->sigma(),rowRef,nspws_p);

                // sigma -> weight
                arrayTransformInPlace(sigma, vi::AveragingTvi2::sigmaToWeight);
                writeMatrix(sigma, outputMsCols_p->weight(), rowRef, nspws_p);
            }
            // If both DATA and DATA_CORRECTED are input and output then
            // SIGMA(_SPECTRUM) and WEIGHT(_SPECTRUM) should maintain their alignment
            // with DATA and CORRECTED_DATA, respectively and nothing is done. See CAS-11139
            else
            {
                // weight -> weight
                Matrix<float> weights = vb->weight();
                if (newWeightFactorMap_p.size() > 0)
                {
                    if ( (newWeightFactorMap_p.find(vb->spectralWindows()(0))  != newWeightFactorMap_p.end()) and
                            (newWeightFactorMap_p[vb->spectralWindows()(0)] != 1) )
                    {
                         weights *= newWeightFactorMap_p[vb->spectralWindows()(0)];
                    }
                }
                writeMatrix(weights,outputMsCols_p->weight(),rowRef,nspws_p);

                // sigma -> sigma
                Matrix<float> sigma = vb->sigma();
                if (newSigmaFactorMap_p.size() > 0)
                {
                    if ( (newSigmaFactorMap_p.find(vb->spectralWindows()(0)) != newSigmaFactorMap_p.end()) and
                            (newSigmaFactorMap_p[vb->spectralWindows()(0)] != 1) )
                    {
                        sigma *= newSigmaFactorMap_p[vb->spectralWindows()(0)];
                    }
                }
                writeMatrix(sigma,outputMsCols_p->sigma(),rowRef,nspws_p);
            }
        }
    }

    return;
}

// ------------------------------------------------------------------------------------
//
// ------------------------------------------------------------------------------------
template <class T> void MSTransformManager::transformAndWriteNotReindexableVector(	const Vector<T> &inputVector,
																					Vector<T> &outputVector,
																					bool constant,
																					ScalarColumn<T> &outputCol,
																					RefRows &rowReference)
{
	bool transformed = transformNotReindexableVector(inputVector,outputVector,constant);

	if (transformed)
	{
		outputCol.putColumnCells(rowReference, outputVector);
	}
	else
	{
		outputCol.putColumnCells(rowReference, inputVector);
	}

	return;
};

// ------------------------------------------------------------------------------------
//
// ------------------------------------------------------------------------------------
template <class T> void MSTransformManager::transformAndWriteReindexableVector(	const Vector<T> &inputVector,
															Vector<T> &outputVector,
															bool constant,
															map<unsigned int,unsigned int> &inputOutputIndexMap,
															ScalarColumn<T> &outputCol,
															RefRows &rowReference)
{
	bool transformed = transformReindexableVector(inputVector,outputVector,constant,inputOutputIndexMap);

	if (transformed)
	{
		outputCol.putColumnCells(rowReference, outputVector);
	}
	else
	{
		outputCol.putColumnCells(rowReference, inputVector);
	}

	return;
};

// ------------------------------------------------------------------------------------
//
// ------------------------------------------------------------------------------------
bool MSTransformManager::transformDDIVector(const Vector<int> &inputVector,Vector<int> &outputVector)
{
	bool transformed = true;

	if ((combinespws_p) or (nspws_p > 1))
	{
		if (nspws_p > 1)
		{
			unsigned int absoluteIndex = 0;
			for (unsigned int index=0; index<rowIndex_p.size();index++)
			{
				for (unsigned int spwIndex=0;spwIndex < nspws_p; spwIndex++)
				{
					outputVector(absoluteIndex) = ddiStart_p + spwIndex;
					absoluteIndex += 1;
				}
			}
		}
		else
		{
			outputVector = ddiStart_p;
		}
	}
	else
	{
		transformed = transformReindexableVector(inputVector,outputVector,true,inputOutputDDIndexMap_p);
	}

	return transformed;
}

// ------------------------------------------------------------------------------------
//
// ------------------------------------------------------------------------------------
void MSTransformManager::mapAndAverageVector(	const Vector<double> &inputVector,
												Vector<double> &outputVector)
{
	double vec_average = 0;
	vector<unsigned int> baselineRows;
	unsigned int row, counts, absoluteIndex = 0;
	for (baselineMap::iterator iter = baselineMap_p.begin(); iter != baselineMap_p.end(); iter++)
	{
		// Get baseline rows vector
		baselineRows = iter->second;

		// Compute combined value from each SPW
		counts = 0;

		for (auto iter_row = baselineRows.begin();iter_row != baselineRows.end(); iter_row++)
		{
			row = *iter_row;
			if (counts == 0)
			{
				vec_average = inputVector(row);
			}
			else
			{
				vec_average += inputVector(row);
			}

			counts += 1;
		}

		// Normalize value
		if (counts) vec_average /= counts;

		// Set value in output vector
		for (unsigned int spwIndex=0;spwIndex < nspws_p; spwIndex++)
		{
			outputVector(absoluteIndex) = vec_average;
			absoluteIndex += 1;
		}
	}

	return;
}

// ------------------------------------------------------------------------------------
//
// ------------------------------------------------------------------------------------
void MSTransformManager::mapAndAverageVector(	const Vector<bool> &inputVector,
												Vector<bool> &outputVector)
{
	bool vec_average = false;
	vector<unsigned int> baselineRows;
	unsigned int row, counts, absoluteIndex = 0;
	for (baselineMap::iterator iter = baselineMap_p.begin(); iter != baselineMap_p.end(); iter++)
	{
		// Get baseline rows vector
		baselineRows = iter->second;

		// Compute combined value from each SPW
		counts = 0;

		for (auto iter_row = baselineRows.begin();iter_row != baselineRows.end(); iter_row++)
		{
			row = *iter_row;
			if (counts == 0)
			{
				vec_average = inputVector(row);
			}
			else
			{
				vec_average &= inputVector(row);
			}
		}

		// Set value in output vector
		for (unsigned int spwIndex=0;spwIndex < nspws_p; spwIndex++)
		{
			outputVector(absoluteIndex) = vec_average;
			absoluteIndex += 1;
		}
	}

	return;
}


// -----------------------------------------------------------------------------------
// Fill the data from an input matrix with shape [nCol,nBaselinesxnSPWs] into an
// output matrix with shape [nCol,nBaselines] accumulating the averaging from all SPWS
// -----------------------------------------------------------------------------------
template <class T> void MSTransformManager::mapAndAverageMatrix(	const Matrix<T> &inputMatrix,
																		Matrix<T> &outputMatrix,
																		bool convolveFlags,
																		vi::VisBuffer2 *vb)
{
	// Get number of columns
	unsigned int nCols = outputMatrix.shape()(0);

    // Access FLAG_ROW in case we need to convolute the average
	Vector<bool> flags;
	if (convolveFlags) flags = vb->flagRow();

    // Fill output array with the combined data from each SPW
	unsigned int row;
	unsigned int baseline_index = 0;
	double normalizingFactor = 0;
	double contributionFactor = 0;
	vector<unsigned int> baselineRows;
	for (baselineMap::iterator iter = baselineMap_p.begin(); iter != baselineMap_p.end(); iter++)
	{
		// Get baseline rows vector
		baselineRows = iter->second;

		// Reset normalizing factor
		normalizingFactor = 0;

		// Compute combined value from each SPW
		for (vector<unsigned int>::iterator iter_row = baselineRows.begin();iter_row != baselineRows.end(); iter_row++)
		{
			row = *iter_row;
			if (convolveFlags)
			{
				contributionFactor = !flags(row);
			}
			else
			{
				contributionFactor = 1;
			}

			for (unsigned int col = 0; col < nCols; col++)
			{
				outputMatrix(col,baseline_index) += contributionFactor*inputMatrix(col,row);
			}

			normalizingFactor += contributionFactor;
		}

		// Normalize accumulated value
		if (normalizingFactor>0)
		{
			for (unsigned int col = 0; col < nCols; col++)
			{
				outputMatrix(col,baseline_index) /= normalizingFactor;
			}
		}

		baseline_index += 1;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::mapAndScaleMatrix(	const Matrix<T> &inputMatrix,
																		Matrix<T> &outputMatrix,
																		map<unsigned int,T> scaleMap,
																		Vector<int> spws)
{
	// Reset output Matrix
	outputMatrix = 0;

	// Get number of columns
	unsigned int nCols = outputMatrix.shape()(0);

    // Fill output array with the combined data from each SPW
	int spw;
	unsigned int row;
	unsigned int baseline_index = 0;
	vector<unsigned int> baselineRows;
	T contributionFactor;
	for (baselineMap::iterator iter = baselineMap_p.begin(); iter != baselineMap_p.end(); iter++)
	{
		// Get baseline rows vector
		baselineRows = iter->second;

		// Reset normalizing factor

		// Get value from first SPW (this is for Weight and Sigma and cvel is doing it so)
		row = baselineRows.at(0);
		spw = spws(row);
		if (scaleMap.find(spw) != scaleMap.end())
		{
			contributionFactor = scaleMap[spw];
		}
		else
		{
			contributionFactor = 1;
		}

		for (unsigned int col = 0; col < nCols; col++)
		{
			outputMatrix(col,baseline_index) = contributionFactor*inputMatrix(col,row);
		}

		baseline_index += 1;
	}

	return;
}


// ----------------------------------------------------------------------------------------
// Fill main (data) columns which have to be combined together to produce bigger SPWs
// ----------------------------------------------------------------------------------------
void MSTransformManager::fillDataCols(vi::VisBuffer2 *vb,RefRows &rowRef)
{
	ArrayColumn<bool> *outputFlagCol=NULL;
	for (dataColMap::iterator iter = dataColMap_p.begin();iter != dataColMap_p.end();iter++)
	{
		// Get applicable *_SPECTRUM (copy constructor uses reference semantics)
		// If channel average or combine, otherwise no need to copy
		const Cube<float> &applicableSpectrum = getApplicableSpectrum(vb,iter->first);

		// Apply transformations
		switch (iter->first)
		{
			case MS::DATA:
			{
				if (mainColumn_p == MS::DATA)
				{
					outputFlagCol = &(outputMsCols_p->flag());
					setTileShape(rowRef,outputMsCols_p->flag());
				}
				else
				{
					outputFlagCol = NULL;
				}

				setTileShape(rowRef,outputMsCols_p->data());
				transformCubeOfData(vb,rowRef,vb->visCube(),outputMsCols_p->data(), outputFlagCol,applicableSpectrum);

				break;
			}
			case MS::CORRECTED_DATA:
			{
				if (mainColumn_p == MS::CORRECTED_DATA)
				{
					outputFlagCol = &(outputMsCols_p->flag());
					setTileShape(rowRef,outputMsCols_p->flag());
				}
				else
				{
					outputFlagCol = NULL;
				}

				if (iter->second == MS::DATA)
				{
					setTileShape(rowRef,outputMsCols_p->data());
					transformCubeOfData(vb,rowRef,vb->visCubeCorrected(),outputMsCols_p->data(), outputFlagCol,applicableSpectrum);
				}
				else
				{
					setTileShape(rowRef,outputMsCols_p->correctedData());
					transformCubeOfData(vb,rowRef,vb->visCubeCorrected(),outputMsCols_p->correctedData(), outputFlagCol,applicableSpectrum);
				}

				break;
			}
			case MS::MODEL_DATA:
			{
				if (mainColumn_p == MS::MODEL_DATA)
				{
					outputFlagCol = &(outputMsCols_p->flag());
					setTileShape(rowRef,outputMsCols_p->flag());
				}
				else
				{
					outputFlagCol = NULL;
				}

				if (produceModel_p)
				{
                                    // irrespective of wheter iter->second == MS::DATA
                                    // or iter->second == MS::CORRECTED_DATA
                                    setTileShape(rowRef,outputMsCols_p->modelData());
                                    transformCubeOfData(vb,rowRef,vb->visCubeModel(),outputMsCols_p->modelData(), outputFlagCol,applicableSpectrum);
                                } else if (iter->second == MS::DATA) {
                                        setTileShape(rowRef,outputMsCols_p->data());
                                        transformCubeOfData(vb,rowRef,vb->visCubeModel(),outputMsCols_p->data(), outputFlagCol,applicableSpectrum);
                                }
				else
				{
					setTileShape(rowRef,outputMsCols_p->modelData());
					transformCubeOfData(vb,rowRef,vb->visCubeModel(),outputMsCols_p->modelData(), outputFlagCol,applicableSpectrum);
				}
				break;
			}
			case MS::FLOAT_DATA:
			{
				if (mainColumn_p == MS::FLOAT_DATA)
				{
					outputFlagCol = &(outputMsCols_p->flag());
					setTileShape(rowRef,outputMsCols_p->flag());
				}
				else
				{
					outputFlagCol = NULL;
				}

				setTileShape(rowRef,outputMsCols_p->floatData());
				transformCubeOfData(vb,rowRef,vb->visCubeFloat(),outputMsCols_p->floatData(), outputFlagCol,applicableSpectrum);

				break;
			}
			case MS::LAG_DATA:
			{
				// jagonzal: TODO
				break;
			}
			default:
			{
				// jagonzal: TODO
				break;
			}
		}
	}

    // Special case for flag category
    if (inputFlagCategoryAvailable_p)
    {
    	if (spectrumReshape_p)
    	{
    		IPosition transformedCubeShape = getShape(); //[nC,nF,nR]
    		IPosition inputFlagCategoryShape = vb->flagCategory().shape(); // [nC,nF,nCategories,nR]
    		IPosition flagCategoryShape(4,	inputFlagCategoryShape(1),
    										transformedCubeShape(2),
    										inputFlagCategoryShape(2),
    										transformedCubeShape(2));
    		Array<bool> flagCategory(flagCategoryShape,false);

        	outputMsCols_p->flagCategory().putColumnCells(rowRef, flagCategory);
    	}
    	else
    	{
        	outputMsCols_p->flagCategory().putColumnCells(rowRef, vb->flagCategory());
    	}
    }

	return;
}

// ----------------------------------------------------------------------------------------
// Fill weight cols (WEIGHT_SPECTRUM and SIGMA_SPECTRUM) as well as WEIGHT/SIGMA which have to be derived from it using median
// ----------------------------------------------------------------------------------------
void MSTransformManager::fillWeightCols(vi::VisBuffer2 *vb,RefRows &rowRef)
{
	// WEIGHT_SPECTRUM and SIGMA_SPECTRUM are only filled if requested or when WEIGHT_SPECTRUM is present in the input MS
	// But WEIGHT/SIGMA have always to be derived from in-memory WEIGHT_SPECTRUM/SIGMA_SPECTRUM
	if (flushWeightSpectrum_p or spectrumTransformation_p or userBufferMode_p)
	{
		// Switch aux Weight propagation off
		propagateWeights(false);

		// Switch average and smooth kernels
		setChannelAverageKernel(MSTransformations::flagCumSumNonZero);
		setSmoothingKernel(MSTransformations::plainSmoothSpectrum);
		setSmoothingFourierKernel(MSTransformations::plainSmoothSpectrum);

		// Dummy auxiliary weightSpectrum
		const Cube<float> applicableSpectrum;

		if (spectrumTransformation_p)
		{
			// For SPW separation:
			// Prepare RowReference for spectrum transformations
			// (all data is flushed at once instead of blocks)
			RefRows rowRefSpectrum(rowRef.firstRow(), rowRef.firstRow() + nRowsToAdd_p-1);

			// Switch on buffer mode
			Cube<float> transformedSpectrum;
			Cube<bool> transformedFlag;
			if (not userBufferMode_p)
			{
				setBufferMode(true);
				dataBuffer_p = MSTransformations::weightSpectrum;
				transformedSpectrum.resize(getShape(),false);
				weightSpectrum_p = &transformedSpectrum;
				transformedFlag.resize(getShape(),false);
				flagCube_p = &transformedFlag; // Not used for the output but to extract the average/median
			}


			// Multiple column operation
			if (doingData_p and doingCorrected_p)
			{
				// Transform WEIGHT_SPECTRUM but don't derive SIGMA_SPECTRUM from it
				transformAndWriteSpectrum(	vb,rowRefSpectrum,vb->weightSpectrum(),
											getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),
											getOutputWeightColumn(vb,MS::WEIGHT),
											MSTransformations::transformWeight,flushWeightSpectrum_p);

				// Convert SIGMA_SPECTRUM to WEIGHT format, transform it and derive SIGMA_SPECTRUM from it
				transformAndWriteSpectrum(	vb,rowRefSpectrum,getWeightSpectrumFromSigmaSpectrum(vb),
											getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),
											getOutputWeightColumn(vb,MS::SIGMA),
											MSTransformations::transformWeightIntoSigma,flushWeightSpectrum_p);
			}
			// In case of time average we can use directly WEIGHT_SPECTRUM because
			// AveragingTvi2 derives it from the input SIGMA_SPECTRUM or WEIGHT_SPECTRUM
			// depending on the selected DATA column
			else if (timeAverage_p)
			{
				// Transform WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,vb->weightSpectrum(),
											getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),
											getOutputWeightColumn(vb,MS::WEIGHT),
											MSTransformations::transformWeight,flushWeightSpectrum_p);

				// Derive SIGMA_SPECTRUM from WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,vb->weightSpectrum(),
											getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),
											getOutputWeightColumn(vb,MS::SIGMA),
											MSTransformations::weightIntoSigma,flushWeightSpectrum_p);
			}
			// DATA to DATA: Convert SIGMA_SPECTRUM to WEIGHT format, transform it and derive SIGMA_SPECTRUM from it
			else if (doingData_p)
			{
				// Transform WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,getWeightSpectrumFromSigmaSpectrum(vb),
											getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),
											getOutputWeightColumn(vb,MS::WEIGHT),
											MSTransformations::transformWeight,flushWeightSpectrum_p);

				// Derive SIGMA_SPECTRUM from WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,vb->weightSpectrum(),
											getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),
											getOutputWeightColumn(vb,MS::SIGMA),
											MSTransformations::weightIntoSigma,flushWeightSpectrum_p);
			}
			// CORRECTED to DATA: Transform WEIGHT_SPECTRUM and derive SIGMA_SPECTRUM from it
			else if (doingCorrected_p) // CORRECTED to DATA
			{
				// Transform WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,vb->weightSpectrum(),
											getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),
											getOutputWeightColumn(vb,MS::WEIGHT),
											MSTransformations::transformWeight,flushWeightSpectrum_p);

				// Derive SIGMA_SPECTRUM from WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,vb->weightSpectrum(),
											getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),
											getOutputWeightColumn(vb,MS::SIGMA),
											MSTransformations::weightIntoSigma,flushWeightSpectrum_p);
			}
			// MODEL to DATA: Calculate WEIGHT_SPECTRUM using FLAG and derive SIGMA_SPECTRUM from it
			else if (doingModel_p)
			{
				// Transform WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,getWeightSpectrumFlat(vb),
											getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),
											getOutputWeightColumn(vb,MS::WEIGHT),
											MSTransformations::transformWeight,flushWeightSpectrum_p);

				// Derive SIGMA_SPECTRUM from WEIGHT_SPECTRUM
				transformAndWriteSpectrum(	vb,rowRefSpectrum,vb->weightSpectrum(),
											getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),
											getOutputWeightColumn(vb,MS::SIGMA),
											MSTransformations::weightIntoSigma,flushWeightSpectrum_p);
			}

			// Switch off buffer mode
			if (not userBufferMode_p)
			{
				setBufferMode(false);
				weightSpectrum_p = NULL;
			}
		}
		// Within AveragingTvi2 SIGMA_SPECTRUM is already re-defined to 1/sqrt(WEIGHT_SPECTRUM) if CORRECTED->DATA
		// or obtained from the input SIGMA_SPECTRUM in the case of DATA->DATA or multiple column operation
		else if (timeAverage_p)
		{
			// TransformCubeOfData is either copyCubeOfData or separateCubeOfData
			if (userBufferMode_p)
			{
				dataBuffer_p = MSTransformations::weightSpectrum;
			}
			else
			{
				setTileShape(rowRef,getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM));
			}
			transformCubeOfData(vb,rowRef,vb->weightSpectrum(),getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),NULL,applicableSpectrum);

			if (userBufferMode_p)
			{
				dataBuffer_p = MSTransformations::sigmaSpectrum;
			}
			else
			{
				setTileShape(rowRef,getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM));
			}
			transformCubeOfData(vb,rowRef,vb->sigmaSpectrum(),getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),NULL,applicableSpectrum);
		}
		// When CORRECTED becomes DATA, then SIGMA_SPECTRUM has to be re-defined to 1/sqrt(WEIGHT_SPECTRUM)
		else if (correctedToData_p)
		{
			// TransformCubeOfData is either copyCubeOfData or separateCubeOfData
			if (userBufferMode_p)
			{
				dataBuffer_p = MSTransformations::weightSpectrum;
			}
			else
			{
				setTileShape(rowRef,getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM));
			}
			transformCubeOfData(vb,rowRef,vb->weightSpectrum(),getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),NULL,applicableSpectrum);

			if (userBufferMode_p)
			{
				dataBuffer_p = MSTransformations::sigmaSpectrum;
			}
			else
			{
				setTileShape(rowRef,getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM));
			}
			// VI/VB only allocates and populates sigmaSpectrum on request
			// But its contents are not usable for this case
			// So we should just create a local storage
			Cube<float> sigmaSpectrum;
			sigmaSpectrum = vb->weightSpectrum(); // Copy constructor does not use reference semantics, but deep copy
			// Apply transformation
			arrayTransformInPlace(sigmaSpectrum, vi::AveragingTvi2::weightToSigma);
			// TransformCubeOfData is either copyCubeOfData or separateCubeOfData
			transformCubeOfData(vb,rowRef,sigmaSpectrum,getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),NULL,applicableSpectrum);
		}
		// Pure split operation
		else
		{
			// TransformCubeOfData is either copyCubeOfData or separateCubeOfData
			if (userBufferMode_p)
			{
				dataBuffer_p = MSTransformations::weightSpectrum;
			}
			else
			{
				setTileShape(rowRef,getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM));
			}
			transformCubeOfData(vb,rowRef,vb->weightSpectrum(),getOutputWeightColumn(vb,MS::WEIGHT_SPECTRUM),NULL,applicableSpectrum);

			if (userBufferMode_p)
			{
				dataBuffer_p = MSTransformations::sigmaSpectrum;
			}
			else
			{
				setTileShape(rowRef,getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM));
			}
			transformCubeOfData(vb,rowRef,vb->sigmaSpectrum(),getOutputWeightColumn(vb,MS::SIGMA_SPECTRUM),NULL,applicableSpectrum);
		}

		// Switch aux Weight propagation on
		propagateWeights(propagateWeights_p);

		// Reset average and smooth kernels
		setChannelAverageKernel(weightmode_p);
		setSmoothingKernel(smoothmode_p);
    setSmoothingFourierKernel(MSTransformations::plainSmooth);
	}

	return;
}


// ----------------------------------------------------------------------------------------
// Set tile shape
// ----------------------------------------------------------------------------------------
template <class T> void MSTransformManager::setTileShape(	RefRows &rowRef,
															ArrayColumn<T> &outputDataCol)
{
	IPosition outputCubeShape = getShape();
	size_t nCorr = outputCubeShape(0);
	size_t nChan = outputCubeShape(1);
	ssize_t nRows = 1048576 / (sizeof(T)*nCorr*nChan);
	IPosition outputPlaneShape(2,nCorr,nChan);
	IPosition tileShape(3,nCorr,nChan,nRows);

	outputDataCol.setShape(rowRef.firstRow(),outputPlaneShape,tileShape);

	return;
}

// explicit instatiation for the use from SDMSManager
template void MSTransformManager::setTileShape<float>(RefRows &, ArrayColumn<float> &);
template void MSTransformManager::setTileShape<bool>(RefRows &, ArrayColumn<bool> &);
template void MSTransformManager::setTileShape<Complex>(RefRows &, ArrayColumn<Complex> &);

// ----------------------------------------------------------------------------------------
//
// ----------------------------------------------------------------------------------------
void MSTransformManager::transformAndWriteSpectrum(	vi::VisBuffer2 *vb,
													RefRows &rowRef,
													const Cube<float> &inputSpectrum,
													ArrayColumn<float> &outputCubeCol,
													ArrayColumn<float> &outputMatrixCol,
													MSTransformations::weightTransformation weightTransformation,
													bool  /* flushSpectrumCube */)
{
	// Dummy auxiliary weightSpectrum
	const Cube<float> applicableSpectrum;

	// Check if weight scaling has to be applied
	float weightScale = 0, sigmaScale = 0;
	if (refFrameTransformation_p)
	{
		if ( (newWeightFactorMap_p.find(vb->spectralWindows()(0))  != newWeightFactorMap_p.end()) and
				(newWeightFactorMap_p[vb->spectralWindows()(0)] != 1) )
		{
			weightScale = newWeightFactorMap_p[vb->spectralWindows()(0)];
		}

		if ( (newSigmaFactorMap_p.find(vb->spectralWindows()(0))  != newSigmaFactorMap_p.end()) and
				(newSigmaFactorMap_p[vb->spectralWindows()(0)] != 1) )
		{
			sigmaScale = newSigmaFactorMap_p[vb->spectralWindows()(0)];
		}
	}

	// Apply transformations
	switch (weightTransformation)
	{
		case MSTransformations::transformWeight:
		{
			dataBuffer_p = MSTransformations::weightSpectrum;
			transformCubeOfData(vb,rowRef,inputSpectrum,outputCubeCol,NULL,applicableSpectrum);

			if (weightScale > 0) *weightSpectrum_p *= weightScale;

			break;
		}
		case MSTransformations::transformWeightIntoSigma:
		{
			if (userBufferMode_p)
			{
				dataBuffer_p = MSTransformations::sigmaSpectrum;
				transformCubeOfData(vb,rowRef,inputSpectrum,outputCubeCol,NULL,applicableSpectrum);
				arrayTransformInPlace (*sigmaSpectrum_p,vi::AveragingTvi2::weightToSigma);

				if (sigmaScale > 0) *sigmaSpectrum_p *= sigmaScale;
			}
			else
			{
				transformCubeOfData(vb,rowRef,inputSpectrum,outputCubeCol,NULL,applicableSpectrum);
				arrayTransformInPlace (*weightSpectrum_p,vi::AveragingTvi2::weightToSigma);

				if (sigmaScale > 0) *weightSpectrum_p *= sigmaScale;
			}

			break;
		}
		case MSTransformations::weightIntoSigma:
		{
			if (userBufferMode_p)
			{
				// WeightSpectrum is always transformed before sigmaSpectrum
				// so copy weightSpectrum into sigmaSpectrum
				sigmaSpectrum_p->operator =(*weightSpectrum_p);
				arrayTransformInPlace (*sigmaSpectrum_p,vi::AveragingTvi2::weightToSigma);

				// No need to scale in this case as it already happened before
			}
			else
			{
				// WeightSpectrum is always transformed before sigmaSpectrum
				// so transform directly weightSpectrum into sigmaSpectrum
				arrayTransformInPlace (*weightSpectrum_p,vi::AveragingTvi2::weightToSigma);

				// No need to scale in this case as it already happened before
			}
			break;
		}
	}

	// Write resulting cube
	if ( (not userBufferMode_p) and flushWeightSpectrum_p)
	{
		setTileShape(rowRef,outputCubeCol);
		writeCube(*weightSpectrum_p,outputCubeCol,rowRef);
	}

	// Extract median matrix (nCorr x nRow)
	// When separating SPWs this procedure computes the mean of each separated SPW
	// Matrix<Float> medians = partialMedians(*weightSpectrum_p,IPosition(1,1),true);
	if (userBufferMode_p)
	{
		switch (weightTransformation)
		{
			case MSTransformations::transformWeight:
			{
				weight_p->operator =(vi::AveragingTvi2::average(*weightSpectrum_p,*flagCube_p));
				break;
			}
			case MSTransformations::transformWeightIntoSigma:
			{
				sigma_p->operator =(vi::AveragingTvi2::average(*sigmaSpectrum_p,*flagCube_p));
				break;
			}
			case MSTransformations::weightIntoSigma:
			{
				sigma_p->operator =(vi::AveragingTvi2::average(*sigmaSpectrum_p,*flagCube_p));
				break;
			}
		}
	}
	else
	{
		Matrix<float> means = vi::AveragingTvi2::average(*weightSpectrum_p,*flagCube_p);
		writeMatrix(means,outputMatrixCol,rowRef,1);
	}

	return;
}

// -----------------------------------------------------------------------
// Get *_SPECTRUM column to use depending on the input col
// -----------------------------------------------------------------------
const Cube<float>& MSTransformManager::getApplicableSpectrum(vi::VisBuffer2 *vb, MS::PredefinedColumns datacol)
{
	if (propagateWeights_p)
	{
		switch (datacol)
		{
			case MS::DATA:
			{
				// NOTE: There is room for optimization here if in the case of
				// A.- Time average and single column operation
				// B.- Single column in the input (George denied this)
				// C.- Time average should not convert SIGMA_SPECTRUM to WEIGHT format if there is chan.avg downstream
				// D.- SIGMA_SPECTRUM should be in WEIGHT format
				return getWeightSpectrumFromSigmaSpectrum(vb);
				break;
			}
			case MS::CORRECTED_DATA:
			{
				return vb->weightSpectrum();
				break;
			}
			case MS::MODEL_DATA:
			{
				// Return either WEIGHT_SPECTRUM or SIGMA_SPECTRUM depending on the other accompany col
				if (doingCorrected_p)
				{
					return vb->weightSpectrum();
				}
				else if (doingData_p)
				{
					return getWeightSpectrumFromSigmaSpectrum(vb);
				}
				// When doing only MODEL_DATA only FLAG cube is used, and applicable weightSpectrum must be flat unit
				// The same convention is applied in VbAvg::accumulateElementForCubes for time average
				else
				{
					return getWeightSpectrumFlat(vb);
				}

				break;
			}
			default:
			{
				return vb->weightSpectrum();
				break;
			}
		}
	}
	else
	{
		return weightSpectrumCubeDummy_p;
	}
}

// -----------------------------------------------------------------------
// Get output weight column
// -----------------------------------------------------------------------
ArrayColumn<float>&  MSTransformManager::getOutputWeightColumn(vi::VisBuffer2 *, MS::PredefinedColumns datacol)
{
	if (userBufferMode_p)
	{
		return dummyWeightCol_p;
	}
	else
	{
		switch (datacol)
		{
			case MS::WEIGHT_SPECTRUM:
			{
				return outputMsCols_p->weightSpectrum();
				break;
			}
			case MS::SIGMA_SPECTRUM:
			{
				return outputMsCols_p->sigmaSpectrum();
				break;
			}
			case MS::WEIGHT:
			{
				return outputMsCols_p->weight();
				break;
			}
			case MS::SIGMA:
			{
				return outputMsCols_p->sigma();
				break;
			}
			default:
			{
				return outputMsCols_p->weight();
				break;
			}
		}
	}
}


// -----------------------------------------------------------------------
// Pupulate weightSpectrum derived from sigmaSpectrum
// -----------------------------------------------------------------------
const Cube<float>& MSTransformManager::getWeightSpectrumFromSigmaSpectrum(vi::VisBuffer2 *vb)
{
	if (weightSpectrumFromSigmaFilled_p)
	{
		return weightSpectrumCube_p;
	}
	else
	{
		weightSpectrumCube_p.resize(vb->getShape(),false);
		weightSpectrumCube_p = vb->sigmaSpectrum(); // = Operator makes a copy
		arrayTransformInPlace (weightSpectrumCube_p,vi::AveragingTvi2::sigmaToWeight);
		weightSpectrumFromSigmaFilled_p = true;
		return weightSpectrumCube_p;
	}
}

// -----------------------------------------------------------------------
// Populate a synthetic flat unit weightSpectrum to be use for MODEL_DATA
// -----------------------------------------------------------------------
const Cube<float>& MSTransformManager::getWeightSpectrumFlat(vi::VisBuffer2 *vb)
{
	if (weightSpectrumFlatFilled_p)
	{
		return weightSpectrumCubeFlat_p;
	}
	else if (weightSpectrumCubeFlat_p.shape().isEqual(vb->getShape()))
	{
		weightSpectrumFlatFilled_p = true;
		return weightSpectrumCubeFlat_p;
	}
	else
	{
		weightSpectrumCubeFlat_p.resize(vb->getShape(),false);
		weightSpectrumCubeFlat_p = 1.0f;
		weightSpectrumFlatFilled_p = true;
		return weightSpectrumCubeFlat_p;
	}
}

// -----------------------------------------------------------------------
// Generic method to write a Matrix from a VisBuffer into a ArrayColumn
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::writeMatrix(	const Matrix<T> &inputMatrix,
																ArrayColumn<T> &outputCol,
																RefRows &rowRef,
																unsigned int nBlocks)
{
	if (nBlocks == 1)
	{
		 outputCol.putColumnCells(rowRef, inputMatrix);
	}
	else
	{
		// jagonzal (CAS-8492): Huge bug, each input row must
		// be copied n times not the whole matrix n times
		unsigned int outRowIdx = 0;
		size_t nInputRows = inputMatrix.shape()(1);
		Matrix<T> outputMatrix(IPosition(2,3,nInputRows*nBlocks));
		for (size_t inputRowIdx = 0; inputRowIdx<nInputRows; inputRowIdx++)
		{
			for (unsigned int blockIdx = 0; blockIdx<nBlocks; blockIdx++)
			{
				outputMatrix.column(outRowIdx) = inputMatrix.column(inputRowIdx);
				outRowIdx += 1;
			}
		}

		RefRows outRowRef(rowRef.firstRow(),rowRef.firstRow()+nInputRows*nBlocks-1);
		outputCol.putColumnCells(outRowRef, outputMatrix);

		/*
		uInt offset = 0;
		for (uInt block_i=0;block_i<nBlocks;block_i++)
		{
			uInt startRow_i = rowRef.firstRow()+offset;
			RefRows rowRef_i(startRow_i, startRow_i+inputMatrix.shape()(1)-1);
		    outputCol.putColumnCells(rowRef_i, inputMatrix);
		    offset += inputMatrix.shape()(1);
		}
		*/
	}
	return;
}

// -----------------------------------------------------------------------
// Generic method to write a Cube from a VisBuffer into a ArrayColumn
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::writeCube(	const Cube<T> &inputCube,
															ArrayColumn<T> &outputCol,
															RefRows &rowRef)
{
	IPosition shape = inputCube.shape();
	shape(2) = rowRef.nrows();
	bool deleteIt;
    Array<T> outputArray(shape,const_cast<T*>(inputCube.getStorage(deleteIt)),SHARE);
    outputCol.putColumnCells(rowRef, outputArray);

	return;
}

// explicit instatiation for the use from SDMSManager
template void MSTransformManager::writeCube<bool>(const Cube<bool> &, ArrayColumn<bool> &, RefRows &);

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::transformCubeOfData(	vi::VisBuffer2 *vb,
													RefRows &rowRef,
													const Cube<Complex> &inputDataCube,
													ArrayColumn<Complex> &outputDataCol,
													ArrayColumn<bool> *outputFlagCol,
													const Cube<float> &inputWeightCube)
{
	(*this.*transformCubeOfDataComplex_p)(vb,rowRef,inputDataCube,outputDataCol,outputFlagCol,inputWeightCube);
	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::transformCubeOfData(	vi::VisBuffer2 *vb,
													RefRows &rowRef,
													const Cube<float> &inputDataCube,
													ArrayColumn<float> &outputDataCol,
													ArrayColumn<bool> *outputFlagCol,
													const Cube<float> &inputWeightCube)
{
	(*this.*transformCubeOfDataFloat_p)(vb,rowRef,inputDataCube,outputDataCol,outputFlagCol,inputWeightCube);
	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::copyCubeOfData(	vi::VisBuffer2 *vb,
																RefRows &rowRef,
																const Cube<T> &inputDataCube,
																ArrayColumn<T> &outputDataCol,
																ArrayColumn<bool> *outputFlagCol,
																const Cube<float> & /* inputWeightCube */)
{
	writeCube(inputDataCube,outputDataCol,rowRef);
	if (outputFlagCol != NULL)
	{
		writeCube(vb->flagCube(),*outputFlagCol,rowRef);
	}

	return;
}

// -----------------------------------------------------------------------
// combine - for combinespws=True
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::combineCubeOfData(	vi::VisBuffer2 *vb,
																	RefRows &rowRef,
																	const Cube<T> &inputDataCube,
																	ArrayColumn<T> &outputDataCol,
																	ArrayColumn<bool> *outputFlagCol,
																	const Cube<float> &inputWeightCube)
{
	// Write flag column too?
	if (outputFlagCol != NULL)
	{
		writeOutputFlagsPlaneSlices_p = &MSTransformManager::writeOutputFlagsPlaneSlices;
		writeOutputFlagsPlaneReshapedSlices_p = &MSTransformManager::writeOutputFlagsPlaneReshapedSlices;
		writeOutputFlagsPlane_p = &MSTransformManager::writeOutputFlagsPlane;
	}
	else
	{
		writeOutputFlagsPlaneSlices_p = &MSTransformManager::dontWriteOutputFlagsPlaneSlices;
		writeOutputFlagsPlaneReshapedSlices_p = &MSTransformManager::dontWriteOutputPlaneReshapedSlices;
		writeOutputFlagsPlane_p = &MSTransformManager::dontWriteOutputFlagsPlane;
	}

	// Get input flag cube
	const Cube<bool> inputFlagCube = vb->flagCube();

	// Get input SPWs and exposures
	Vector<int> spws = vb->spectralWindows();
	Vector<double> exposures = vb->exposure();

	// Get input cube shape
	IPosition inputCubeShape = inputDataCube.shape();
	unsigned int nInputCorrelations = inputCubeShape(0);

	// Initialize input planes
	IPosition inputPlaneShape(2,nInputCorrelations, numOfCombInputChanMap_p[0]);
	Matrix<double> normalizingFactorPlane(inputPlaneShape);
	Matrix<T> inputPlaneData(inputPlaneShape);
	Matrix<bool> inputPlaneFlags(inputPlaneShape,false);
	Matrix<float> inputPlaneWeights(inputPlaneShape);

	// Initialize output planes
	IPosition outputPlaneShape(2,nInputCorrelations, inputOutputSpwMap_p[0].second.NUM_CHAN);
	Matrix<T> outputPlaneData(outputPlaneShape);
	Matrix<bool> outputPlaneFlags(outputPlaneShape);

	int spw = 0;
	double weight;
	unsigned int inputChannel;
	bool inputChanelFlag;
	double normalizingFactor;
	unsigned int row = 0, baseline_index = 0;
	vector<unsigned int> baselineRows;
	map<int, unsigned int> spwRowMap;
	map<int, unsigned int>::iterator spwRowMapIter;
	map<int, unsigned int> spwFractionCountsMap;
	bool unityContributors = false;
	vector< channelContribution > contributions;
	vector< channelContribution >::iterator contributionsIter;
	map < int , map < unsigned int, bool > > removeContributionsMap;

	bool combinationOfSPWsWithDifferentExposure = false;
	double exposure = 0;

	relativeRow_p = 0; // Initialize relative row for buffer mode
	for (baselineMap::iterator iter = baselineMap_p.begin(); iter != baselineMap_p.end(); iter++)
	{
		// Initialize input plane
		inputPlaneData = 0.0;

		// Initialize weights plane
		inputPlaneWeights = 0.0;

		// Initialize normalizing factor plane
		normalizingFactorPlane = 0.0;

		// Fill input plane to benefit from contiguous access to the input cube
		baselineRows = iter->second;

		// Create spw-row map for this baseline and initialize detection of SPWs with different exposure
		spwRowMap.clear();
		if (combinationOfSPWsWithDifferentExposure_p and (inputWeightCube.shape().isEqual(inputCubeShape)))
		{
			combinationOfSPWsWithDifferentExposure = true;
			addWeightSpectrumContribution_p = &MSTransformManager::addWeightSpectrumContribution;
			for (vector<unsigned int>::iterator iter_row = baselineRows.begin();iter_row != baselineRows.end(); iter_row++)
			{
				row = *iter_row;
				spw = spws(row);
				spwRowMap[spw]=row;
			}
		}
		else
		{
			exposure = exposures(*baselineRows.begin());
			combinationOfSPWsWithDifferentExposure = false;
			for (vector<unsigned int>::iterator iter_row = baselineRows.begin();iter_row != baselineRows.end(); iter_row++)
			{
				row = *iter_row;
				spw = spws(row);
				spwRowMap[spw]=row;

				// In the case of *_SPECTRUM inputWeightCube is dummy
				if ((abs(exposure - exposures(row)) > FLT_EPSILON) and (inputWeightCube.shape().isEqual(inputCubeShape)))
				{
					combinationOfSPWsWithDifferentExposure = true;
				}
			}

			if (combinationOfSPWsWithDifferentExposure)
			{
				combinationOfSPWsWithDifferentExposure_p = true;
				addWeightSpectrumContribution_p = &MSTransformManager::addWeightSpectrumContribution;
				if (inputWeightSpectrumAvailable_p)
				{
					logger_p 	<< LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
								<< "Detected combination of SPWs with different EXPOSURE "<< endl
								<< "Will use WEIGHT_SPECTRUM to combine them "<< endl
								<< LogIO::POST;
				}
				else
				{
					logger_p 	<< LogIO::WARN << LogOrigin("MSTransformManager", __FUNCTION__)
								<< "Detected combination of SPWs with different EXPOSURE "<< endl
								<< "Will use WEIGHT to combine them (WEIGHT_SPECTRUM not available)"<< endl
								<< LogIO::POST;
				}
			}
			else
			{
				addWeightSpectrumContribution_p = &MSTransformManager::dontAddWeightSpectrumContribution;
			}
		}


		for (unsigned int outputChannel = 0; outputChannel < numOfCombInputChanMap_p[0]; outputChannel++)
		{
			contributions = inputOutputChanFactorMap_p[outputChannel];

			for (unsigned int pol = 0; pol < inputDataCube.shape()(0); pol++)
			{
				spwFractionCountsMap.clear();
				unityContributors = false;

				// Go through list of contributors for this output channel and polarization and gather flags info
				for (contributionsIter = contributions.begin(); contributionsIter != contributions.end(); contributionsIter++)
				{
					inputChannel = contributionsIter->inpChannel;
					weight = contributionsIter->weight;

					// Add WEIGHT_SPECTRUM to the contribution
					(*this.*addWeightSpectrumContribution_p)(weight,pol,inputChannel,row,inputWeightCube);

					// Find row for this input channel
					spw = contributionsIter->inpSpw;
					spwRowMapIter = spwRowMap.find(spw);
					if (spwRowMapIter != spwRowMap.end())
					{
						row = spwRowMap[spw];

						// Fill flags info
						inputChanelFlag = inputFlagCube(pol,inputChannel,row);
						contributionsIter->flag = inputChanelFlag;

						// Count input channel if it is not flagged and has non-unity overlapping fraction
						if (weight<1.0)
						{
							if (!inputChanelFlag) spwFractionCountsMap[spw] += 1;
						}
						// Count if we have valid unity contributors, otherwise we don't discard non-unity contributors
						else
						{
							unityContributors = true;
						}
					}
					else
					{
						// Fill flags info
						contributionsIter->flag = true;
					}
				}

				// Remove contributions from SPWs with odd numbers of contributors with non-unity
				// overlap fraction which could influence the averaging asymmetrically
				for (contributionsIter = contributions.begin(); contributionsIter != contributions.end(); contributionsIter++)
				{
					inputChannel = contributionsIter->inpChannel;
					weight = contributionsIter->weight;
					spw = contributionsIter->inpSpw;

					// Find row for this input channel
					if (!contributionsIter->flag)
					{
						// jagonzal: Caution, accessing the map populates it!!!
						row = spwRowMap[spw];

						if ((spwFractionCountsMap[spw] % 2 == 0) or (weight >= 1.0) or (!unityContributors))
						{
							inputPlaneData(pol,outputChannel) += weight*inputDataCube(pol,inputChannel,row);
							normalizingFactorPlane(pol,outputChannel) += weight;
							(*this.*fillWeightsPlane_p)(pol,inputChannel,outputChannel,row,inputWeightCube,inputPlaneWeights,weight);
						}
					}
				}
			}
		}

		// Normalize combined data and determine input plane flags
		inputPlaneFlags = false;
		for (unsigned int outputChannel = 0; outputChannel < numOfCombInputChanMap_p[0]; outputChannel++)
		{
			for (unsigned int pol = 0; pol < nInputCorrelations; pol++)
			{
				normalizingFactor = normalizingFactorPlane(pol,outputChannel);
				if (normalizingFactor >= 0.999999) // we lose a couple significant digits in the subtractions
				{
					inputPlaneData(pol,outputChannel) /= normalizingFactorPlane(pol,outputChannel);

					// Normalize weights plane
					(*this.*normalizeWeightsPlane_p)(pol,outputChannel,inputPlaneWeights,normalizingFactorPlane);
				}
				else if (normalizingFactor > 0)
				{
					inputPlaneData(pol,outputChannel) /= normalizingFactorPlane(pol,outputChannel);
					inputPlaneFlags(pol,outputChannel) = true;
				}
				else
				{
					inputPlaneFlags(pol,outputChannel) = true;
				}
			}
		}

		// Initialize output flags plane
		outputPlaneFlags = false;

		// Transform input planes and write them
		transformAndWritePlaneOfData(	0,rowRef.firstRow()+baseline_index*nspws_p,
										inputPlaneData,inputPlaneFlags,inputPlaneWeights,
										outputPlaneData,outputPlaneFlags,outputDataCol,outputFlagCol);


		relativeRow_p += nspws_p;
		baseline_index += 1;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::addWeightSpectrumContribution(	double &weight,
															unsigned int &pol,
															unsigned int &inputChannel,
															unsigned int &row,
															const Cube<float> &inputWeightsCube)
{
	weight *= inputWeightsCube(pol,inputChannel,row);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::dontAddWeightSpectrumContribution(	double &,
																unsigned int &,
																unsigned int &,
																unsigned int &,
																const Cube<float> &)
{
	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::fillWeightsPlane(	unsigned int pol,
												unsigned int inputChannel,
												unsigned int outputChannel,
												unsigned int inputRow,
												const Cube<float> &inputWeightsCube,
												Matrix<float> &inputWeightsPlane,
												double factor)
{
	inputWeightsPlane(pol,outputChannel) += factor*inputWeightsCube(pol,inputChannel,inputRow);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::normalizeWeightsPlane(	unsigned int pol,
													unsigned int outputChannel,
													Matrix<float> &inputPlaneWeights,
													Matrix<double> &normalizingFactorPlane)
{
	inputPlaneWeights(pol,outputChannel) /= normalizingFactorPlane(pol,outputChannel);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::averageCubeOfData(	vi::VisBuffer2 *vb,
																	RefRows &rowRef,
																	const Cube<T> &inputDataCube,
																	ArrayColumn<T> &outputDataCol,
																	ArrayColumn<bool> *outputFlagCol,
																	const Cube<float> &inputWeightCube)
{
	// Get input spw and flag and weight cubes
	int inputSpw = vb->spectralWindows()(0);
	const Cube<bool> inputFlagsCube = vb->flagCube();

	// Define output plane shape
	IPosition outputPlaneShape = IPosition(2,inputDataCube.shape()(0), numOfOutChanMap_p[inputSpw]);

	transformAndWriteCubeOfData(	inputSpw, rowRef,
									inputDataCube, inputFlagsCube, inputWeightCube,
									outputPlaneShape, outputDataCol, outputFlagCol);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::smoothCubeOfData(	vi::VisBuffer2 *vb,
																	RefRows &rowRef,
																	const Cube<T> &inputDataCube,
																	ArrayColumn<T> &outputDataCol,
																	ArrayColumn<bool> *outputFlagCol,
																	const Cube<float> &inputWeightCube)
{
	// Get input spw and flag cube
	int inputSpw = vb->spectralWindows()(0);
	const Cube<bool> inputFlagsCube = vb->flagCube();

	// Define output plane shape
	IPosition outputPlaneShape = IPosition(2,inputDataCube.shape()(0), inputDataCube.shape()(1));

	// Transform cube
	transformAndWriteCubeOfData(	inputSpw, rowRef,
									inputDataCube, inputFlagsCube, inputWeightCube,
									outputPlaneShape, outputDataCol, outputFlagCol);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::regridCubeOfData(	vi::VisBuffer2 *vb,
																	RefRows &rowRef,
																	const Cube<T> &inputDataCube,
																	ArrayColumn<T> &outputDataCol,
																	ArrayColumn<bool> *outputFlagCol,
																	const Cube<float> &inputWeightCube)
{
	// Get input spw and flag cube
	int inputSpw = vb->spectralWindows()(0);
	const Cube<bool> inputFlagsCube = vb->flagCube();

	// Define output plane shape
	IPosition outputPlaneShape = IPosition(2,inputDataCube.shape()(0), inputOutputSpwMap_p[inputSpw].second.NUM_CHAN);

	// Transform cube
	transformAndWriteCubeOfData(	inputSpw, rowRef,
									inputDataCube, inputFlagsCube, inputWeightCube,
									outputPlaneShape, outputDataCol, outputFlagCol);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::transformAndWriteCubeOfData(	int inputSpw,
																				RefRows &rowRef,
																				const Cube<T> &inputDataCube,
																				const Cube<bool> &inputFlagsCube,
																				const Cube<float> &inputWeightsCube,
																				IPosition &outputPlaneShape,
																				ArrayColumn<T> &outputDataCol,
																				ArrayColumn<bool> *outputFlagCol)
{
        logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager",__FUNCTION__)
                 << "Shape of input data cube: " << inputDataCube.shape()
                 << ", output plane shape: " << outputPlaneShape
                 << LogIO::POST;

	// Write flag column too?
	if (outputFlagCol != NULL)
	{
		writeOutputFlagsPlaneSlices_p = &MSTransformManager::writeOutputFlagsPlaneSlices;
		writeOutputFlagsPlaneReshapedSlices_p = &MSTransformManager::writeOutputFlagsPlaneReshapedSlices;
		writeOutputFlagsPlane_p = &MSTransformManager::writeOutputFlagsPlane;
	}
	else
	{
		writeOutputFlagsPlaneSlices_p = &MSTransformManager::dontWriteOutputFlagsPlaneSlices;
		writeOutputFlagsPlaneReshapedSlices_p = &MSTransformManager::dontWriteOutputPlaneReshapedSlices;
		writeOutputFlagsPlane_p = &MSTransformManager::dontWriteOutputFlagsPlane;
	}

	// Get input number of rows
	unsigned int nInputRows = inputDataCube.shape()(2);

	// Initialize input planes
	Matrix<T> inputPlaneData;
	Matrix<bool> inputPlaneFlags;
	Matrix<float> inputPlaneWeights;

	// Initialize output planes
	Matrix<T> outputPlaneData(outputPlaneShape);
	Matrix<bool> outputPlaneFlags(outputPlaneShape);

	// Iterate row by row in order to extract a plane
	relativeRow_p = 0; // Initialize relative row for buffer mode
	for (unsigned int rowIndex=0; rowIndex < nInputRows; rowIndex++)
	{
		// Initialize output flags plane
		outputPlaneFlags = false;

		// Fill input planes by reference
		inputPlaneData = inputDataCube.xyPlane(rowIndex);
		inputPlaneFlags = inputFlagsCube.xyPlane(rowIndex);
		(*this.*setWeightsPlaneByReference_p)(rowIndex,inputWeightsCube,inputPlaneWeights);

		// Transform input planes and write them
		transformAndWritePlaneOfData(	inputSpw,rowRef.firstRow()+rowIndex*nspws_p,
										inputPlaneData,inputPlaneFlags,inputPlaneWeights,
										outputPlaneData,outputPlaneFlags,outputDataCol,outputFlagCol);

		relativeRow_p += nspws_p;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::separateCubeOfData(	vi::VisBuffer2 *vb,
																	RefRows &rowRef,
																	const Cube<T> &inputDataCube,
																	ArrayColumn<T> &outputDataCol,
																	ArrayColumn<bool> *outputFlagCol,
																	const Cube<float> & /* inputWeightCube */)
{
	// Write flag column too?
	if (outputFlagCol != NULL)
	{
		writeOutputFlagsPlaneSlices_p = &MSTransformManager::writeOutputFlagsPlaneSlices;
		writeOutputFlagsPlaneReshapedSlices_p = &MSTransformManager::writeOutputFlagsPlaneReshapedSlices;
		writeOutputFlagsPlane_p = &MSTransformManager::writeOutputFlagsPlane;
	}
	else
	{
		writeOutputFlagsPlaneSlices_p = &MSTransformManager::dontWriteOutputFlagsPlaneSlices;
		writeOutputFlagsPlaneReshapedSlices_p = &MSTransformManager::dontWriteOutputPlaneReshapedSlices;
		writeOutputFlagsPlane_p = &MSTransformManager::dontWriteOutputFlagsPlane;
	}

	// Get input flags, spw and number of rows
	unsigned int nInputRows = inputDataCube.shape()(2);
	const Cube<bool> inputFlagsCube = vb->flagCube();

	// Initialize input planes
	Matrix<T> inputPlaneData;
	Matrix<bool> inputPlaneFlags;

	// Iterate row by row in order to extract a plane
	relativeRow_p = 0; // Initialize relative row for buffer mode
	for (unsigned int rowIndex=0; rowIndex < nInputRows; rowIndex++)
	{
		// Fill input planes by reference
		inputPlaneData = inputDataCube.xyPlane(rowIndex);
		inputPlaneFlags = inputFlagsCube.xyPlane(rowIndex);

		// Directly write output plane
		writeOutputPlanes(	rowRef.firstRow()+rowIndex*nspws_p,
							inputPlaneData,inputPlaneFlags,
							outputDataCol,*outputFlagCol);

		relativeRow_p += nspws_p;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setWeightsPlaneByReference(	unsigned int inputRow,
															const Cube<float> &inputWeightsCube,
															Matrix<float> &inputWeightsPlane)
{
	inputWeightsPlane = inputWeightsCube.xyPlane(inputRow);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::transformAndWritePlaneOfData(	int inputSpw,
																				unsigned int row,
																				Matrix<T> &inputDataPlane,
																				Matrix<bool> &inputFlagsPlane,
																				Matrix<float> &inputWeightsPlane,
																				Matrix<T> &outputDataPlane,
																				Matrix<bool> &outputFlagsPlane,
																				ArrayColumn<T> &outputDataCol,
																				ArrayColumn<bool> *outputFlagCol)
{
	// Get input number of correlations
	unsigned int nCorrs = inputDataPlane.shape()(0);

	// Get output plane shape
	IPosition outputPlaneShape = outputDataPlane.shape();

	// Initialize vectors
	Vector<T> inputDataStripe;
	Vector<bool> inputFlagsStripe;
	Vector<float> inputWeightsStripe;
	Vector<T> outputDataStripe;
	Vector<bool> outputFlagsStripe;

	// Iterate correlation by correlation in order to extract a vector
	for (unsigned int corrIndex=0; corrIndex < nCorrs; corrIndex++)
	{
		// Fill input stripes by reference
		inputDataStripe.reference(inputDataPlane.row(corrIndex));
		inputFlagsStripe.reference(inputFlagsPlane.row(corrIndex));
		(*this.*setWeightStripeByReference_p)(corrIndex,inputWeightsPlane,inputWeightsStripe);

		// Fill output stripes by reference
		outputDataStripe.reference(outputDataPlane.row(corrIndex));
		outputFlagsStripe.reference(outputFlagsPlane.row(corrIndex));

		transformStripeOfData(inputSpw,inputDataStripe,inputFlagsStripe,
				inputWeightsStripe,outputDataStripe,outputFlagsStripe);
	}

	// Write output planes
	writeOutputPlanes(row,outputDataPlane,outputFlagsPlane,outputDataCol,*outputFlagCol);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::writeOutputPlanes(	unsigned int row,
											Matrix<Complex> &outputDataPlane,
											Matrix<bool> &outputFlagsPlane,
											ArrayColumn<Complex> &outputDataCol,
											ArrayColumn<bool> &outputFlagCol)
{
	(*this.*writeOutputPlanesComplex_p)(row,outputDataPlane,outputFlagsPlane,outputDataCol,outputFlagCol);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::writeOutputPlanes(	unsigned int row,
											Matrix<float> &outputDataPlane,
											Matrix<bool> &outputFlagsPlane,
											ArrayColumn<float> &outputDataCol,
											ArrayColumn<bool> &outputFlagCol)
{
	(*this.*writeOutputPlanesFloat_p)(row,outputDataPlane,outputFlagsPlane,outputDataCol,outputFlagCol);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setOutputbuffer(Cube<Complex> *& dataBufferPointer,Cube<bool> *& flagBufferPointer)
{
	switch (dataBuffer_p)
	{
		case MSTransformations::visCube:
		{
			dataBufferPointer=visCube_p;
			if (userBufferMode_p)
			{
				flagBufferPointer = flagCube_p;
			}
			else
			{
				flagBufferPointer = NULL;
			}
			break;
		}
		case MSTransformations::visCubeCorrected:
		{
			dataBufferPointer=visCubeCorrected_p;
			if (userBufferMode_p)
			{
				flagBufferPointer = flagCube_p;
			}
			else
			{
				flagBufferPointer = NULL;
			}
			break;
		}
		case MSTransformations::visCubeModel:
		{
			dataBufferPointer=visCubeModel_p;
			if (userBufferMode_p)
			{
				flagBufferPointer = flagCube_p;
			}
			else
			{
				flagBufferPointer = NULL;
			};
			break;
		}
		default:
		{
			logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
					<< " Data buffer not specified"
					<< LogIO::POST;
			dataBufferPointer=NULL;
			flagBufferPointer=NULL;
			break;
		}
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setOutputbuffer(Cube<float> *& dataBufferPointer,Cube<bool> *& flagBufferPointer)
{
	switch (dataBuffer_p)
	{
		case MSTransformations::visCubeFloat:
		{
			dataBufferPointer=visCubeFloat_p;
			if (userBufferMode_p)
			{
				flagBufferPointer = flagCube_p;
			}
			else
			{
				flagBufferPointer = NULL;
			};
			break;
		}
		case MSTransformations::weightSpectrum:
		{
			dataBufferPointer=weightSpectrum_p;
			// In buffer mode we already have a memory resident flagCube
			// And the vector transformations use vectors from a dynamically initialize matrixes
			if (userBufferMode_p)
			{
				flagBufferPointer=NULL;
			}
			else
			{
				flagBufferPointer = flagCube_p;
			}
			break;
		}
		case MSTransformations::sigmaSpectrum:
		{
			dataBufferPointer=sigmaSpectrum_p;
			// In buffer mode we already have a memory resident flagCube
			// And the vector transformations use vectors from a dynamically initialize matrixes
			if (userBufferMode_p)
			{
				flagBufferPointer=NULL;
			}
			else
			{
				flagBufferPointer = flagCube_p;
			}
			break;
		}
		default:
		{
			logger_p << LogIO::SEVERE << LogOrigin("MSTransformManager", __FUNCTION__)
					<< " Data buffer not specified"
					<< LogIO::POST;
			dataBufferPointer=NULL;
			flagBufferPointer = NULL;
			break;
		}
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void  MSTransformManager::bufferOutputPlanes(	unsigned int ,
																	Matrix<T> &outputDataPlane,
																	Matrix<bool> &outputFlagsPlane,
																	ArrayColumn<T> &,
																	ArrayColumn<bool> &)
{
	// Get buffer pointers
	Cube<T> *dataBufferPointer;
	Cube<bool> *flagBufferPointer;
	setOutputbuffer(dataBufferPointer,flagBufferPointer);

	// Copy data to buffer
	dataBufferPointer->xyPlane(relativeRow_p) = outputDataPlane;

	// Copy flags to buffer
	if (flagBufferPointer != NULL)
	{
		flagBufferPointer->xyPlane(relativeRow_p) = outputFlagsPlane;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::bufferOutputPlanesInSlices(	unsigned int,
																		Matrix<T> &outputDataPlane,
																		Matrix<bool> &outputFlagsPlane,
																		ArrayColumn<T> & /* outputDataCol */,
																		ArrayColumn<bool> & /* outputFlagCol */)
{
	// Get buffer pointers
	Cube<T> *dataBufferPointer;
	Cube<bool> *flagBufferPointer;
	setOutputbuffer(dataBufferPointer,flagBufferPointer);

	// Copy data to buffer
	IPosition outputPlaneShape = outputDataPlane.shape();
	unsigned int nCorrs = outputPlaneShape(0);
	IPosition outputPlaneShape_i(2,nCorrs,chansPerOutputSpw_p);
	Slice sliceX(0,nCorrs);

	unsigned int spw_i;
	unsigned int nspws = nspws_p-1;
	for (spw_i=0;spw_i<nspws;spw_i++)
	{
		unsigned int outRow = relativeRow_p+spw_i;
		Slice sliceY(chansPerOutputSpw_p*spw_i,chansPerOutputSpw_p);
		Matrix<T> outputPlane_i = outputDataPlane(sliceX,sliceY);
		dataBufferPointer->xyPlane(outRow) = outputPlane_i;

		if (flagBufferPointer != NULL)
		{
			Matrix<bool> outputFlagPlane_i = outputFlagsPlane(sliceX,sliceY);
			flagBufferPointer->xyPlane(outRow) = outputFlagPlane_i;
		}
	}

	unsigned int outRow = relativeRow_p+spw_i;
	Slice sliceY(chansPerOutputSpw_p*spw_i,tailOfChansforLastSpw_p);
	Matrix<T> outputPlane_i = outputDataPlane(sliceX,sliceY);
	outputPlane_i.resize(outputPlaneShape_i,true); // Resize uses a new storage and copies the old values to it
	// jagonzal (CAS-7435): We have to set the new values to 0
	Slice sliceTail(tailOfChansforLastSpw_p,chansPerOutputSpw_p-tailOfChansforLastSpw_p);
	outputPlane_i(sliceX,sliceTail) = 0; // Slices use reference semantics.
	dataBufferPointer->xyPlane(outRow) = outputPlane_i;

	if (flagBufferPointer != NULL)
	{
		Matrix<bool> outputFlagPlane_i = outputFlagsPlane(sliceX,sliceY);
		outputFlagPlane_i.resize(outputPlaneShape_i,true); // Resize uses a new storage and copies the old values to it
		// jagonzal (CAS-7435): We have to set the new values to 0
		outputFlagPlane_i(sliceX,sliceTail) = true; // Slices use reference semantics.
		flagBufferPointer->xyPlane(outRow) = outputFlagPlane_i;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::writeOutputPlanesInBlock(	unsigned int row,
																			Matrix<T> &outputDataPlane,
																			Matrix<bool> &outputFlagsPlane,
																			ArrayColumn<T> &outputDataCol,
																			ArrayColumn<bool> &outputFlagCol)
{
	IPosition outputPlaneShape = outputDataPlane.shape();
	outputDataCol.setShape(row,outputPlaneShape);
	outputDataCol.put(row, outputDataPlane);
	(*this.*writeOutputFlagsPlane_p)(outputFlagsPlane,outputFlagCol, outputPlaneShape, row);
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::writeOutputFlagsPlane(	Matrix<bool> &outputPlane,
													ArrayColumn<bool> &outputCol,
													IPosition &outputPlaneShape,
													unsigned int &outputRow)
{
	outputCol.setShape(outputRow,outputPlaneShape);
	outputCol.put(outputRow, outputPlane);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::writeOutputPlanesInSlices(	unsigned int row,
																			Matrix<T> &outputDataPlane,
																			Matrix<bool> &outputFlagsPlane,
																			ArrayColumn<T> &outputDataCol,
																			ArrayColumn<bool> &outputFlagCol)
{
	IPosition outputPlaneShape = outputDataPlane.shape();
	unsigned int nCorrs = outputPlaneShape(0);
	IPosition outputPlaneShape_i(2,nCorrs,chansPerOutputSpw_p);
	Slice sliceX(0,nCorrs);

	unsigned int spw_i;
	unsigned int nspws = nspws_p-1;
	for (spw_i=0;spw_i<nspws;spw_i++)
	{
		unsigned int outRow = row+spw_i;
		Slice sliceY(chansPerOutputSpw_p*spw_i,chansPerOutputSpw_p);
		writeOutputPlaneSlices(outputDataPlane,outputDataCol,sliceX,sliceY,outputPlaneShape_i,outRow);
		(*this.*writeOutputFlagsPlaneSlices_p)(	outputFlagsPlane,outputFlagCol,
												sliceX,sliceY,outputPlaneShape_i,outRow);
	}

	unsigned int outRow = row+spw_i;
	IPosition outputPlaneShape_tail(2,nCorrs,tailOfChansforLastSpw_p);
	Slice sliceY(chansPerOutputSpw_p*spw_i,tailOfChansforLastSpw_p);
	writeOutputPlaneReshapedSlices(outputDataPlane,outputDataCol,sliceX,sliceY,outputPlaneShape_tail,outRow);
	(*this.*writeOutputFlagsPlaneReshapedSlices_p)(	outputFlagsPlane,outputFlagCol,
													sliceX,sliceY,outputPlaneShape_tail,outRow);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::writeOutputFlagsPlaneSlices(	Matrix<bool> &outputPlane,
															ArrayColumn<bool> &outputCol,
															Slice &sliceX,
															Slice &sliceY,
															IPosition &outputPlaneShape,
															unsigned int &outputRow)
{
	writeOutputPlaneSlices(outputPlane,outputCol,sliceX,sliceY,outputPlaneShape,outputRow);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::writeOutputFlagsPlaneReshapedSlices(	Matrix<bool> &outputPlane,
																	ArrayColumn<bool> &outputCol,
																	Slice &sliceX,
																	Slice &sliceY,
																	IPosition &outputPlaneShape,
																	unsigned int &outputRow)
{
	writeOutputPlaneReshapedSlices(outputPlane,outputCol,sliceX,sliceY,outputPlaneShape,outputRow);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::writeOutputPlaneSlices(	Matrix<T> &outputPlane,
																		ArrayColumn<T> &outputCol,
																		Slice &sliceX,
																		Slice &sliceY,
																		IPosition &outputPlaneShape,
																		unsigned int &outputRow)
{
	Matrix<T> outputPlane_i = outputPlane(sliceX,sliceY);
	outputCol.setShape(outputRow,outputPlaneShape);
	outputCol.put(outputRow, outputPlane_i);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::writeOutputPlaneReshapedSlices(	Matrix<T> &outputPlane,
																				ArrayColumn<T> &outputCol,
																				Slice &sliceX,
																				Slice &sliceY,
																				IPosition &outputPlaneShape,
																				unsigned int &outputRow)
{
	Matrix<T> outputPlane_i = outputPlane(sliceX,sliceY);
	outputPlane_i.resize(outputPlaneShape,true);
	outputCol.setShape(outputRow,outputPlaneShape);
	outputCol.put(outputRow, outputPlane_i);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::setWeightStripeByReference(	unsigned int corrIndex,
															Matrix<float> &inputWeightsPlane,
															Vector<float> &inputWeightsStripe)
{
	inputWeightsStripe.reference(inputWeightsPlane.row(corrIndex));
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::transformStripeOfData(int inputSpw,
					       const Vector<Complex> &inputDataStripe,
					       const Vector<bool> &inputFlagsStripe,
					       const Vector<float> &inputWeightsStripe,
					       Vector<Complex> &outputDataStripe,
					       Vector<bool> &outputFlagsStripe)
{
    if(!smooth_spw_p.empty())
    {
        // Skip this SPW if it is not found in the list of SPWs to smooth
        if( std::find(smooth_spw_p.begin(), smooth_spw_p.end(), inputSpw) == smooth_spw_p.end())
        {
            outputDataStripe = inputDataStripe;
            outputFlagsStripe = inputFlagsStripe;
            return;
        }
    }

    auto shapeBefore = outputDataStripe.shape();
    (*this.*transformStripeOfDataComplex_p)(inputSpw, inputDataStripe, inputFlagsStripe,
                                            inputWeightsStripe, outputDataStripe,
                                            outputFlagsStripe);
    auto shapeAfter = outputDataStripe.shape();
    if (shapeAfter != shapeBefore) {
        std::ostringstream msg;
        msg << "Shape of output complex data stripe changed after applying "
            << "transformation. Output shape expected before transformation: "
            << shapeBefore
            << ". Output shape produced by transformation: " << shapeAfter;
        logger_p << LogIO::DEBUG1 << LogOrigin("MSTransformManager",__FUNCTION__)
                 << LogIO::POST;
        throw AipsError(msg.str());
    }
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::transformStripeOfData(int inputSpw,
					       const Vector<float> &inputDataStripe,
					       const Vector<bool> &inputFlagsStripe,
					       const Vector<float> &inputWeightsStripe,
					       Vector<float> &outputDataStripe,
					       Vector<bool> &outputFlagsStripe)
{
	(*this.*transformStripeOfDataFloat_p)(	inputSpw,inputDataStripe,inputFlagsStripe,inputWeightsStripe,
											outputDataStripe,outputFlagsStripe);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::average(int inputSpw,
						    const Vector<T> &inputDataStripe,
						    const Vector<bool> &inputFlagsStripe,
						    const Vector<float> &inputWeightsStripe,
						    Vector<T> &outputDataStripe,
						    Vector<bool> &outputFlagsStripe)
{
	unsigned int width = freqbinMap_p[inputSpw];
	unsigned int startChan = 0;
	unsigned int outChanIndex = 0;
	unsigned int tail = inputDataStripe.size() % width;
	while (outChanIndex < outputDataStripe.size())
	{
		averageKernel(	inputDataStripe,inputFlagsStripe,inputWeightsStripe,
						outputDataStripe,outputFlagsStripe,startChan,outChanIndex,width);
		startChan += width;
		outChanIndex += 1;
	}

	// jagonzal: The last channel is dropped when there are not enough input channels
	//           to populate it only when there is no regridding afterwards
	if (tail and (outChanIndex <= outputDataStripe.size()-1) )
	{
		averageKernel(	inputDataStripe,inputFlagsStripe,inputWeightsStripe,
						outputDataStripe,outputFlagsStripe,startChan,outChanIndex,tail);
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void  MSTransformManager::simpleAverage(unsigned int width,
							   const Vector<T> &inputData,
							   Vector<T> &outputData)
{
	// Dummy variables
	Vector<bool> inputFlags,outputFlags;
	Vector<float> inputWeights;

	unsigned int startChan = 0;
	unsigned int outChanIndex = 0;
	unsigned int tail = inputData.size() % width;
	unsigned int limit = inputData.size() - tail;
	while (startChan < limit)
	{
		simpleAverageKernel(inputData,inputFlags,inputWeights,outputData,outputFlags,startChan,outChanIndex,width);
		startChan += width;
		outChanIndex += 1;
	}

	// jagonzal: The last channel is dropped when there are not enough input channels
	//           to populate it only when there is no regridding afterwards
	if (tail and (outChanIndex <= outputData.size()-1) )
	{
		simpleAverageKernel(inputData,inputFlags,inputWeights,outputData,outputFlags,startChan,outChanIndex,tail);
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::averageKernel(const Vector<Complex> &inputData,
				       const Vector<bool> &inputFlags,
				       const Vector<float> &inputWeights,
				       Vector<Complex> &outputData,
				       Vector<bool> &outputFlags,
				       unsigned int startInputPos,
				       unsigned int outputPos,
				       unsigned int width)
{
	(*this.*averageKernelComplex_p)(	inputData,inputFlags,inputWeights,
										outputData,outputFlags,startInputPos,outputPos,width);
	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::averageKernel(const Vector<float> &inputData,
				       const Vector<bool> &inputFlags,
				       const Vector<float> &inputWeights,
				       Vector<float> &outputData,
				       Vector<bool> &outputFlags,
				       unsigned int startInputPos,
				       unsigned int outputPos,
											unsigned int width)
{
	(*this.*averageKernelFloat_p)(	inputData,inputFlags,inputWeights,
									outputData,outputFlags,startInputPos,outputPos,width);
	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::simpleAverageKernel(const Vector<T> &inputData,
								const Vector<bool> &,
								const Vector<float> &,
								Vector<T> &outputData,
								Vector<bool> &,
								unsigned int startInputPos,
								unsigned int outputPos,
																	unsigned int width)
{
	unsigned int pos = startInputPos + 1;
	unsigned int counts = 1;
	T avg = inputData(startInputPos);
	while (counts < width)
	{
		avg += inputData(pos);
		counts += 1;
		pos += 1;
	}

	if (counts > 0)
	{
		avg /= counts;
	}

	outputData(outputPos) = avg;

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::flagAverageKernel(const Vector<T> &inputData,
							      const Vector<bool> &inputFlags,
							      const Vector<float> &,
							      Vector<T> &outputData,
							      Vector<bool> &outputFlags,
							      unsigned int startInputPos,
							      unsigned int outputPos,
							      unsigned int width)
{
	unsigned int samples = 1;
	unsigned int pos = startInputPos + 1;
	unsigned int counts = !inputFlags(startInputPos);
	T avg = inputData(startInputPos)*(!inputFlags(startInputPos));
	while (samples < width)
	{
		avg += inputData(pos)*(!inputFlags(pos));
		counts += (!inputFlags(pos));
		samples += 1;
		pos += 1;
	}

	if (counts > 0)
	{
		avg /= counts;
	}
	else
	{
		outputFlags(outputPos) = true;
	}

	outputData(outputPos) = avg;

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::weightAverageKernel(const Vector<T> &inputData,
								const Vector<bool> &,
								const Vector<float> &inputWeights,
								Vector<T> &outputData,
								Vector<bool> &outputFlags,
								unsigned int startInputPos,
								unsigned int outputPos,
								unsigned int width)
{
	unsigned int samples = 1;
	unsigned int pos = startInputPos + 1;
	float counts = inputWeights(startInputPos);
	T avg = inputData(startInputPos)*inputWeights(startInputPos);
	while (samples < width)
	{
		avg += inputData(pos)*inputWeights(pos);
		counts += inputWeights(pos);
		samples += 1;
		pos += 1;
	}

	if (counts > 0)
	{
		avg /= counts;
	}
	else
	{
		outputFlags(outputPos) = true;
	}

	outputData(outputPos) = avg;

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::cumSumKernel(const Vector<T> &inputData,
							 const Vector<bool> &,
							 const Vector<float> &,
							 Vector<T> &outputData,
							 Vector<bool> &,
							 unsigned int startInputPos,
							 unsigned int outputPos,
							 unsigned int width)
{
	unsigned int pos = startInputPos + 1;
	unsigned int counts = 1;
	T avg = inputData(startInputPos);
	while (counts < width)
	{
		avg += inputData(pos);
		counts += 1;
		pos += 1;
	}

	outputData(outputPos) = avg;

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::flagWeightAverageKernel(const Vector<T> &inputData,
								    const Vector<bool> &inputFlags,
								    const Vector<float> &inputWeights,
								    Vector<T> &outputData,
								    Vector<bool> &outputFlags,
								    unsigned int startInputPos,
								    unsigned int outputPos,
								    unsigned int width)
{
	unsigned int samples = 1;
	unsigned int pos = startInputPos + 1;
	float totalWeight = inputWeights(startInputPos)*(!inputFlags(startInputPos));
	float counts = totalWeight;
	T avg = inputData(startInputPos)*totalWeight;
	while (samples < width)
	{
		totalWeight = inputWeights(pos)*(!inputFlags(pos));
		avg += inputData(pos)*totalWeight;
		counts += totalWeight;
		samples += 1;
		pos += 1;
	}

	if (counts > 0)
	{
		avg /= counts;
	}
	else
	{
		outputFlags(outputPos) = true;
	}

	outputData(outputPos) = avg;

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::flagCumSumKernel(const Vector<T> &inputData,
							     const Vector<bool> &inputFlags,
							     const Vector<float> &,
							     Vector<T> &outputData,
							     Vector<bool> &,
							     unsigned int startInputPos,
							     unsigned int outputPos,
							     unsigned int width)
{
	unsigned int samples = 1;
	unsigned int pos = startInputPos + 1;
	T avg = inputData(startInputPos)*(!inputFlags(startInputPos));
	while (samples < width)
	{
		avg += inputData(pos)*(!inputFlags(pos));
		samples += 1;
		pos += 1;
	}

	outputData(outputPos) = avg;

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::flagNonZeroAverageKernel(const Vector<T> &inputData,
								     const Vector<bool> &inputFlags,
								     const Vector<float> & /* inputWeights */,
								     Vector<T> &outputData,
								     Vector<bool> &outputFlags,
								     unsigned int startInputPos,
								     unsigned int outputPos,
								     unsigned int width)
{
	T avg = 0;
	unsigned int samples = 0;
	unsigned int inputPos = 0;
	bool accumulatorFlag = inputFlags(startInputPos);

	for (unsigned int sample_i=0;sample_i<width;sample_i++)
	{
		// Get input index
		inputPos = startInputPos + sample_i;

		// true/true or false/false
		if (accumulatorFlag == inputFlags(inputPos))
		{
			samples += 1;
			avg += inputData(inputPos);
		}
		// true/false: Reset accumulation when accumulator switches from flagged to unflag
		else if ( (accumulatorFlag == true) and (inputFlags(inputPos) == false) )
		{
			accumulatorFlag = false;
			samples = 1;
			avg = inputData(inputPos);
		}
	}


	// Apply normalization factor
	if (samples > 0)
	{
		avg /= samples;
		outputData(outputPos) = avg;
	}
	// This should never happen
	else
	{
		accumulatorFlag = true;
		outputData(outputPos) = 0; // this should be a code error
	}


	// Set output flag (it is initialized to false)
	if (accumulatorFlag)
	{
		outputFlags(outputPos) = true;
	}

	return;
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::flagWeightNonZeroAverageKernel(const Vector<T> &inputData,
									   const Vector<bool> &inputFlags,
									   const Vector<float> &inputWeights,
									   Vector<T> &outputData,
									   Vector<bool> &outputFlags,
									   unsigned int startInputPos,
									   unsigned int outputPos,
									   unsigned int width)
{
	T avg = 0;
	T normalization = 0;
	unsigned int inputPos = 0;
	bool accumulatorFlag = inputFlags(startInputPos);

	for (unsigned int sample_i=0;sample_i<width;sample_i++)
	{
		// Get input index
		inputPos = startInputPos + sample_i;

		// true/true or false/false
		if (accumulatorFlag == inputFlags(inputPos))
		{
			normalization += inputWeights(inputPos);
			avg += inputData(inputPos)*inputWeights(inputPos);
		}
		// true/false: Reset accumulation when accumulator switches from flagged to unflag
		else if ( (accumulatorFlag == true) and (inputFlags(inputPos) == false) )
		{
			accumulatorFlag = false;
			normalization = inputWeights(inputPos);
			avg = inputData(inputPos)*inputWeights(inputPos);
		}
	}


	// Apply normalization factor
	if (normalization > 0)
	{
		avg /= normalization;
		outputData(outputPos) = avg;
	}
	// If all weights are zero set accumulatorFlag to true
	else
	{
		accumulatorFlag = true;
		outputData(outputPos) = 0; // If all weights are zero then the avg is 0 too
	}


	// Set output flag (it is initialized to false)
	if (accumulatorFlag)
	{
		outputFlags(outputPos) = true;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::flagCumSumNonZeroKernel(const Vector<T> &inputData,
								    const Vector<bool> &inputFlags,
								    const Vector<float> & /* inputWeights */,
								    Vector<T> &outputData,
								    Vector<bool> &outputFlags,
								    unsigned int startInputPos,
								    unsigned int outputPos,
								    unsigned int width)
{
	T avg = 0;
	unsigned int inputPos = 0;
	bool accumulatorFlag = inputFlags(startInputPos);

	for (unsigned int sample_i=0;sample_i<width;sample_i++)
	{
		// Get input index
		inputPos = startInputPos + sample_i;

		// true/true or false/false
		if (accumulatorFlag == inputFlags(inputPos))
		{
			avg += inputData(inputPos);
		}
		// true/false: Reset accumulation when accumulator switches from flagged to unflag
		else if ( (accumulatorFlag == true) and (inputFlags(inputPos) == false) )
		{
			accumulatorFlag = false;
			avg = inputData(inputPos);
		}
	}

	outputData(outputPos) = avg;

	// Set output flag (it is initialized to false)
	if (accumulatorFlag)
	{
		outputFlags(outputPos) = true;
	}

	return;
}


// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::smooth(int ,
						   const Vector<T> &inputDataStripe,
						   const Vector<bool> &inputFlagsStripe,
						   const Vector<float> &inputWeightsStripe,
						   Vector<T> &outputDataStripe,
						   Vector<bool> &outputFlagsStripe)
{
	// Calculate limits
	unsigned int width = smoothBin_p;
	unsigned int halfWidth = width / 2;
	unsigned int outChanStart = halfWidth;
	unsigned int outChanStop = inputDataStripe.size() - outChanStart;

	// Main loop
	for (unsigned int outChan = outChanStart; outChan<outChanStop; outChan++)
	{
		smoothKernel(	inputDataStripe,inputFlagsStripe,inputWeightsStripe,
						outputDataStripe,outputFlagsStripe,outChan);
	}

	// Flag lower edge
	for (unsigned int outChan = 0; outChan<outChanStart; outChan++)
	{
		outputFlagsStripe(outChan) = true;
		outputDataStripe(outChan) = inputDataStripe(outChan);
	}

	// Flag higher edge
	for (unsigned int outChan = outChanStop; outChan<inputDataStripe.size(); outChan++)
	{
		outputFlagsStripe(outChan) = true;
		outputDataStripe(outChan) = inputDataStripe(outChan);
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::smoothKernel(const Vector<Complex> &inputData,
				      const Vector<bool> &inputFlags,
				      const Vector<float> &inputWeights,
				      Vector<Complex> &outputData,
				      Vector<bool> &outputFlags,
				      unsigned int outputPos)
{
	(*this.*smoothKernelComplex_p)(	inputData,inputFlags,inputWeights,
										outputData,outputFlags,outputPos);
	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::smoothKernel(const Vector<float> &inputData,
				      const Vector<bool> &inputFlags,
				      const Vector<float> &inputWeights,
				      Vector<float> &outputData,
				      Vector<bool> &outputFlags,
				      unsigned int outputPos)
{
	(*this.*smoothKernelFloat_p)(	inputData,inputFlags,inputWeights,
									outputData,outputFlags,outputPos);
	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void  MSTransformManager::plainSmooth(const Vector<T> &inputData,
							 const Vector<bool> &inputFlags,
							 const Vector<float> &,
							 Vector<T> &outputData,
							 Vector<bool> &outputFlags,
							 unsigned int outputPos)
{
	unsigned int halfWidth = smoothBin_p / 2;

	// Initialization
	outputFlags(outputPos) = inputFlags(outputPos-halfWidth);
	outputData(outputPos) = smoothCoeff_p(0)*inputData(outputPos-halfWidth);

	// Main loop
	for (unsigned int i = 1; i<smoothBin_p;i++)
	{
		outputData(outputPos) += smoothCoeff_p(i)*inputData(outputPos-halfWidth+i);

		// Output sample is flagged if any of the contributors are flagged
		if (inputFlags(outputPos-halfWidth+i)) outputFlags(outputPos)=true;
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void  MSTransformManager::plainSmoothSpectrum(const Vector<T> &inputData,
								 const Vector<bool> &inputFlags,
								 const Vector<float> &,
								 Vector<T> &outputData,
								 Vector<bool> &outputFlags,
								 unsigned int outputPos)
{
	unsigned int halfWidth = smoothBin_p / 2;

	// Initialization (mind for zeros as there is a division operation)
	if (inputData(outputPos-halfWidth) <= FLT_MIN)
	{
		outputData(outputPos) = 0;
		outputFlags(outputPos) = true;
	}
	else
	{
		outputFlags(outputPos) = inputFlags(outputPos-halfWidth);
		outputData(outputPos) = smoothCoeff_p(0)*smoothCoeff_p(0)/inputData(outputPos-halfWidth);
	}

	// Main accumulation loop
	for (unsigned int i = 1; i<smoothBin_p;i++)
	{
		// Mind for zeros as there is a division operation
		if (inputData(outputPos-halfWidth+i) <= FLT_MIN)
		{
			outputFlags(outputPos) = true;
		}
		else
		{
			outputData(outputPos) += smoothCoeff_p(i)*smoothCoeff_p(i)/inputData(outputPos-halfWidth+i);

			// Output sample is flagged if any of the contributors are flagged
			if (inputFlags(outputPos-halfWidth+i)) outputFlags(outputPos)=true;
		}
	}

	// Final propaged weight si the inverse of the accumulation
	if (outputData(outputPos) > FLT_MIN)
	{
		outputData(outputPos) = 1/outputData(outputPos);
	}

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::regrid(int inputSpw,
						   const Vector<T> &inputDataStripe,
						   const Vector<bool> &inputFlagsStripe,
						   const Vector<float> &inputWeightsStripe,
						   Vector<T> &outputDataStripe,
						   Vector<bool> &outputFlagsStripe)
{

	regridCore(	inputSpw,
				inputDataStripe,
				inputFlagsStripe,
				inputWeightsStripe,
				outputDataStripe,
				outputFlagsStripe);

}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::regridCore(int inputSpw,
				    const Vector<Complex> &inputDataStripe,
				    const Vector<bool> &inputFlagsStripe,
				    const Vector<float> &inputWeightsStripe,
				    Vector<Complex> &outputDataStripe,
				    Vector<bool> &outputFlagsStripe)
{

	(*this.*regridCoreComplex_p)(	inputSpw,
									inputDataStripe,
									inputFlagsStripe,
									inputWeightsStripe,
									outputDataStripe,
									outputFlagsStripe);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
  void MSTransformManager::regridCore(int inputSpw,
				      const Vector<float> &inputDataStripe,
				      const Vector<bool> &inputFlagsStripe,
				      const Vector<float> &inputWeightsStripe,
				      Vector<float> &outputDataStripe,
				      Vector<bool> &outputFlagsStripe)
{
	(*this.*regridCoreFloat_p)(	inputSpw,
								inputDataStripe,
								inputFlagsStripe,
								inputWeightsStripe,
								outputDataStripe,
								outputFlagsStripe);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::fftshift(int ,
				  const Vector<Complex> &inputDataStripe,
				  const Vector<bool> &inputFlagsStripe,
				  const Vector<float> &,
				  Vector<Complex> &outputDataStripe,
				  Vector<bool> &outputFlagsStripe)
{
	fFFTServer_p.fftshift(outputDataStripe,
    					outputFlagsStripe,
    					(const Vector<Complex>)inputDataStripe,
    					(const Vector<bool>)inputFlagsStripe,
    					(const unsigned int)0, // In vectors axis 0 is the only dimension
    					(const double)fftShift_p,
    					false, // A good data point has its flag set to false
    					false);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::fftshift(int ,
				  const Vector<float> &inputDataStripe,
				  const Vector<bool> &inputFlagsStripe,
				  const Vector<float> &,
				  Vector<float> &outputDataStripe,
				  Vector<bool> &outputFlagsStripe)
{
    fFFTServer_p.fftshift(outputDataStripe,
    					outputFlagsStripe,
    					(const Vector<float>)inputDataStripe,
    					(const Vector<bool>)inputFlagsStripe,
    					(const unsigned int)0, // In vectors axis 0 is the only dimension
    					(const double)fftShift_p,
    					false); // A good data point has its flag set to false
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::interpol1D(int inputSpw,
						       const Vector<T> &inputDataStripe,
						       const Vector<bool> &inputFlagsStripe,
						       const Vector<float> &,
						       Vector<T> &outputDataStripe,
						       Vector<bool> &outputFlagsStripe)
{
  if (inputDataStripe.size() < 2) {
    outputDataStripe = inputDataStripe(0);
    outputFlagsStripe = true;
    return;
  }

  if (!regridTClean_p) {
    InterpolateArray1D<double,T>::interpolate(outputDataStripe, // Output data
					      outputFlagsStripe, // Output flags
					      inputOutputSpwMap_p[inputSpw].second.CHAN_FREQ, // Out chan freq
					      inputOutputSpwMap_p[inputSpw].first.CHAN_FREQ_aux, // In chan freq
					      inputDataStripe, // Input data
					      inputFlagsStripe, // Input Flags
					      interpolationMethod_p, // Interpolation method
					      false, // A good data point has its flag set to false
					      false // If false extrapolated data points are set flagged
					      );
  } else {
    interpolateByChannelMap(inputSpw,
			    inputDataStripe, inputFlagsStripe,
			    outputDataStripe, outputFlagsStripe);
  }
}

/**
 * Introduced to mimic the way tclean regrids when the factor between
 * the output channel width and the input channel width is > 2.
 * Ref. TransformMachines2/FTMachine.cc
 *
 * Uses a map from original input channels => fake output channels,
 * where the fake output channels have the (lower) width of the
 * input channels but are projected/aligned with the output channel
 * grid.
 *
 * @param spw spw index of the input channels, to fetch original
 *        input channel freqs
 * @param inputDataStripe input data coming from regridCubeOfData,
 *        transformAndWriteCubeOfData, etc. and passed to the
 *        regrid/interpolation kernels.
 * @param inputFlagsStripe flags for the inputDataStripe
 * @param outputDataStripe will be interpolated by aggregating
 *        input visibilities into wider channels
 * @param outputFlagsStripe flags for outputDataStripe
 */
template <class T> void MSTransformManager::interpolateByChannelMap(int spw,
								    const Vector<T> &inputDataStripe,
								    const Vector<bool> &inputFlagsStripe,
								    Vector<T> &outputDataStripe,
								    Vector<bool> &outputFlagsStripe)
{
  Vector<T> intermDataStripe;
  Vector<bool> intermFlagsStripe;
  // Bring frequencies from input grid to fake output grid ( the
  // one with same widths as the original input channels).
  InterpolateArray1D<double,T>::interpolate(intermDataStripe,
					    intermFlagsStripe,
					    regridTCleanCHAN_FREQ_p, // Out channel freqs
					    inputOutputSpwMap_p[spw].first.CHAN_FREQ_aux, // Input chan freqs
					    inputDataStripe,
					    inputFlagsStripe,
					    interpolationMethod_p,
					    false, // flags
					    false // extrapolated data points are set flagged
					    );

  // Aggregate fine grain fake output channels into the final
  // output channels
  outputDataStripe = 0;
  Vector<double> outWeights;
  outWeights.resize(outputDataStripe.size());
  outWeights = 0.;
  for (unsigned int mapIdx = 0; mapIdx < regridTCleanChanMap_p.size(); ++mapIdx) {
    int outIdx = regridTCleanChanMap_p[mapIdx];
    if (outIdx < 0)
      continue;

    outputDataStripe[outIdx] = (outputDataStripe[outIdx] * outWeights[outIdx] +
				intermDataStripe[mapIdx]) /
      (1. + outWeights[outIdx]);
    outWeights[outIdx] += 1;
    outputFlagsStripe[outIdx] |= intermFlagsStripe[mapIdx];
  }
}

// ------------------------------------------------------------------------
// casacore::fftshift does not interpolate, it needs interpolation+fftshift
// ------------------------------------------------------------------------
template <class T> void MSTransformManager::interpol1Dfftshift(int inputSpw,
							       const Vector<T> &inputDataStripe,
							       const Vector<bool> &inputFlagsStripe,
							       const Vector<float> &inputWeightsStripe,
							       Vector<T> &outputDataStripe,
							       Vector<bool> &outputFlagsStripe)
{
    Vector<T> regriddedDataStripe(outputDataStripe.shape(),T());
    Vector<bool> regriddedFlagsStripe(outputFlagsStripe.shape(),false);

    // This linear interpolation provides a uniform grid (pre-condition to apply fftshift)
    interpol1D(inputSpw,inputDataStripe,inputFlagsStripe,inputWeightsStripe,regriddedDataStripe,regriddedFlagsStripe);

    // fftshift takes care of time
    fftshift(inputSpw,regriddedDataStripe,regriddedFlagsStripe,inputWeightsStripe,outputDataStripe,outputFlagsStripe);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::averageRegrid(int inputSpw,
							  const Vector<T> &inputDataStripe,
							  const Vector<bool> &inputFlagsStripe,
							  const Vector<float> &inputWeightsStripe,
							  Vector<T> &outputDataStripe,
							  Vector<bool> &outputFlagsStripe)
{
	Vector<T> averagedDataStripe(numOfCombInterChanMap_p[inputSpw],T());
	Vector<bool> averagedFlagsStripe(numOfCombInterChanMap_p[inputSpw],false);

	average(inputSpw,inputDataStripe,inputFlagsStripe,inputWeightsStripe, averagedDataStripe,averagedFlagsStripe);

	regrid(inputSpw,averagedDataStripe,averagedFlagsStripe,inputWeightsStripe,outputDataStripe,outputFlagsStripe);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::smoothRegrid(int inputSpw,
							 const Vector<T> &inputDataStripe,
							 const Vector<bool> &inputFlagsStripe,
							 const Vector<float> &inputWeightsStripe,
							 Vector<T> &outputDataStripe,
							 Vector<bool> &outputFlagsStripe)
{
	Vector<T> smoothedDataStripe(inputDataStripe.shape(),T());
	Vector<bool> smoothedFlagsStripe(inputFlagsStripe.shape(),false);

	smooth(inputSpw,inputDataStripe,inputFlagsStripe,inputWeightsStripe,smoothedDataStripe,smoothedFlagsStripe);

	regrid(inputSpw,smoothedDataStripe,smoothedFlagsStripe,inputWeightsStripe,outputDataStripe,outputFlagsStripe);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
template <class T> void MSTransformManager::averageSmooth(int inputSpw,
							  const Vector<T> &inputDataStripe,
							  const Vector<bool> &inputFlagsStripe,
							  const Vector<float> &inputWeightsStripe,
							  Vector<T> &outputDataStripe,
							  Vector<bool> &outputFlagsStripe)
{
	Vector<T> averagedDataStripe(outputDataStripe.shape(),T());
	Vector<bool> averagedFlagsStripe(outputFlagsStripe.shape(),false);

	average(inputSpw,inputDataStripe,inputFlagsStripe,inputWeightsStripe, averagedDataStripe,averagedFlagsStripe);

	smooth(inputSpw,averagedDataStripe,averagedFlagsStripe, inputWeightsStripe, outputDataStripe,outputFlagsStripe);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
  template <class T> void MSTransformManager::averageSmoothRegrid(int inputSpw,
								  const Vector<T> &inputDataStripe,
								  const Vector<bool> &inputFlagsStripe,
								  const Vector<float> &inputWeightsStripe,
								  Vector<T> &outputDataStripe,
								  Vector<bool> &outputFlagsStripe)
{
	Vector<T> averageSmoothedDataStripe(numOfCombInterChanMap_p[inputSpw],T());
	Vector<bool> averageSmoothedFlagsStripe(numOfCombInterChanMap_p[inputSpw],false);

	averageSmooth(	inputSpw,inputDataStripe,inputFlagsStripe,
					inputWeightsStripe,averageSmoothedDataStripe,averageSmoothedFlagsStripe);

	regrid(	inputSpw,averageSmoothedDataStripe,averageSmoothedFlagsStripe,
			inputWeightsStripe,outputDataStripe,outputFlagsStripe);

	return;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::smoothFourierFloat(int,
					    const Vector<float> &inputDataStripe,
					    const Vector<bool> &inputFlagStripe,
					    const Vector<float> &,
					    Vector<float> &outputDataStripe,
					    Vector<bool> &outputFlagStripe)
{
    // replace flagged channel data with zero
    auto mutableInputDataStripe = inputDataStripe;
    int const numChan = mutableInputDataStripe.nelements();
    for (int ichan = 0; ichan < numChan; ++ichan) {
        if (inputFlagStripe[ichan]) {
            mutableInputDataStripe[ichan] = 0.0f;
        }
    }

    // execute convolution
    Convolver<float> *convolver = getConvolver(numChan);
    convolver->linearConv(outputDataStripe, mutableInputDataStripe);

    // copy input flags
    outputFlagStripe = inputFlagStripe;
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
void MSTransformManager::smoothFourierComplex(int n,
					      const Vector<Complex> &inputDataStripe,
					      const Vector<bool> &inputFlagStripe,
					      const Vector<float> &inputWeightStripe,
					      Vector<Complex> &outputDataStripe, Vector<bool> &outputFlagStripe)
{
    Vector<float> inputDataStripeFloat = real(inputDataStripe);
    Vector<float> outputDataStripeFloat(inputDataStripeFloat.nelements());
    smoothFourierFloat(n, inputDataStripeFloat, inputFlagStripe,
            inputWeightStripe, outputDataStripeFloat, outputFlagStripe);
    convertArray(outputDataStripe, outputDataStripeFloat);
}

// -----------------------------------------------------------------------
//
// -----------------------------------------------------------------------
Convolver<float> *MSTransformManager::getConvolver(int const numChan) {
    if (convolverPool_.find(numChan) == convolverPool_.end()) {
        throw AipsError("Failed to get convolver. Smoothing is not properly configured.");
    }
    return &convolverPool_[numChan];
}

} //# NAMESPACE CASA - END
