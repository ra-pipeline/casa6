#ifndef asdmCASASAXHANDLER_H
#define asdmCASASAXHANDLER _H
/*
 *
 * Spawn from CasaSaxHandler to parse ASDM XML tables
 * Paulo Cortes
 *
 */

#include <xercesc/sax2/DefaultHandler.hpp>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/DataType.h>
#include <vector>
///
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/casa/Arrays/Array.h>



using namespace xercesc;
using namespace std;

namespace casacore{

class Table;
}

namespace casa {


class asdmCasaSaxHandler : public DefaultHandler {
	public :
		asdmCasaSaxHandler(casacore::Table &, const casacore::String &tabName);
		void characters (const XMLCh * const chars,
				 const unsigned int length);
		void startElement (const XMLCh * const uri,
				   const XMLCh * const localname,
				   const XMLCh * const qname,
				   const Attributes & attr);
		void endElement (const XMLCh * const uri,
				 const XMLCh * const localname,
				 const XMLCh * const qname);
		void fatalError(const SAXParseException&);
		void setDescriptor (const casacore::String tabName);
                int countIt(char *str);
                casacore::Array<casacore::String> sSplit(char *str);
                casacore::Array<double> sSplit_d(char *str);
                casacore::Array<int>    sSplit_i(char *str);

		void    assignColumn(char *str, casacore::Array<double> &doubleColumn);
                void    assignColumn(char *str, casacore::Array<int> &intColumn);
                void    assignColumn(char *str, casacore::Array<casacore::String> &stringColumn);
                void    assignColumn(char *str, casacore::Array<bool> &stringColumn);
                void    assignColumn(char *str, casacore::Array<casacore::Complex> &stringColumn);

	private :
		bool flagIn;
		bool isRow;
		bool itsEntityRef;
                int  nRow;
		int nElements;
		casacore::String itsElement;
		casacore::String currentElement;
		casacore::String valueName;
		casacore::String tName;
		casacore::String xmlTableName;
		//casacore::TableDesc itsTableDesc;
		casacore::Table &itsTable;
		std::string  itsTag;
		std::string  tagList;
                const int nMaxBuffer;
                

		//
		//Scalar and casacore::Array objects are declared here
                //There is a finite number of datatypes used at each table
                //However, I cannot have repeated names attached to each 
                //column, if I have to casacore::Int xml tags I have to assign unique
                //names to the casacore::Table columns, i.e. 
                //
                //        IntScalarColumn attach(itsTable,"xmlTag1")
                //        IntScalarColumn attach(itsTable,"xmlTag2")
                //
                //this will compile, but produce a segmentation fault signal
                //For the sake of readability, at considering that (most likely)
                //I won't maintain this code, I decided to use the tag names 
                //for each column. This is inneficient, but will allow the next
                //developer to better understand what I did, and to add, or modify,
                // new tables more easily



                //
	        //Scan table definition
		//
		casacore::ScalarColumn<casacore::String> execBlockId;
                casacore::ScalarColumn<int>    scanNumber;
                casacore::ScalarColumn<casacore::String> startTime;
                casacore::ScalarColumn<casacore::String> endTime;
                casacore::ScalarColumn<int>    numSubScan;
                casacore::ScalarColumn<int>    numIntent;
                casacore::ArrayColumn<casacore::String>  scanIntent;
                casacore::ScalarColumn<bool>   flagRow;
                casacore::ScalarColumn<int>    numField;
                casacore::ScalarColumn<casacore::String> sourceName;
                casacore::ArrayColumn<casacore::String>  fieldName;

                //Main table

                casacore::ScalarColumn<casacore::String> configDescriptionId;
                casacore::ScalarColumn<casacore::String> fieldId;
                casacore::ScalarColumn<casacore::String> time;
                casacore::ArrayColumn<casacore::String>  stateId;
                casacore::ScalarColumn<int>    subscanNumber;
                casacore::ScalarColumn<int>    integrationNumber;
                casacore::ArrayColumn<double>  uvw;
                casacore::ArrayColumn<casacore::String>  exposure;
                casacore::ArrayColumn<casacore::String>  timeCentroid;
                casacore::ScalarColumn<casacore::String>  dataOid;
                casacore::ArrayColumn<int>     flagAnt;
                casacore::ArrayColumn<int>     flagPol;
                casacore::ArrayColumn<int>     flagBaseband;
                casacore::ScalarColumn<casacore::String> interval;
                casacore::ScalarColumn<int>    subintegrationNumber;
               
                //AlmaCorrelatorModeId Table

                casacore::ScalarColumn<casacore::String> almaCorrelatorModeId;
                casacore::ScalarColumn<int>    numBaseband;
                casacore::ArrayColumn<int>     basebandIndex;
                casacore::ScalarColumn<casacore::String> accumMode;
                casacore::ArrayColumn<int>     basebandConfig;
                casacore::ScalarColumn<int>    binMode;
                casacore::ScalarColumn<bool>   quantization;
                casacore::ScalarColumn<casacore::String> windowFunction;
                casacore::ArrayColumn<int>     axesOrderArray;

		//Antenna Table

                casacore::ScalarColumn<casacore::String> antennaId;
                casacore::ScalarColumn<casacore::String> stationId;
                casacore::ScalarColumn<casacore::String> name;
                casacore::ScalarColumn<casacore::String> type;
                casacore::ScalarColumn<double> xPosition;
                casacore::ScalarColumn<double> yPosition;
                casacore::ScalarColumn<double> zPosition;
                casacore::ScalarColumn<double> xOffset;
                casacore::ScalarColumn<double> yOffset;
                casacore::ScalarColumn<double> zOffset;
                casacore::ScalarColumn<double> dishDiameter;
                casacore::ScalarColumn<casacore::String> assocAntennaId;

                //ConfigDescription Table
                //The AUX suffix in antennaIdAUX stands for
		//auxiliary
                
                casacore::ArrayColumn <casacore::String>  dataDescriptionId;
                casacore::ArrayColumn <casacore::String>  antennaIdAUX;
                casacore::ArrayColumn <int>     feedId;
                casacore::ScalarColumn<casacore::String>  processorId;
                casacore::ArrayColumn <casacore::String>  switchCycleId;
                casacore::ScalarColumn<int>     numAntenna;
                casacore::ScalarColumn<int>     numFeed;
                casacore::ArrayColumn <int>     numSubBand;
                casacore::ScalarColumn<int>     correlationMode;
                casacore::ScalarColumn<int>     atmPhaseCode;
                casacore::ArrayColumn <int>     phasedArrayList;
                casacore::ArrayColumn <bool>    flagAntAUX;
		
		//DataDescription Table

                casacore::ScalarColumn<casacore::String>  dataDescriptionIdDDT;
                casacore::ScalarColumn<casacore::String>  polOrHoloId;
                casacore::ScalarColumn<casacore::String>  spectralWindowId;

		//ExecBlock Table

                casacore::ScalarColumn<casacore::String> telescopeName;
                casacore::ScalarColumn<casacore::String> configName;
                casacore::ScalarColumn<double> baseRangeMin;
                casacore::ScalarColumn<double> baseRangeMax;
                casacore::ScalarColumn<double> baseRangeMinor;
                casacore::ScalarColumn<double> baseRangeMajor;
                casacore::ScalarColumn<double> basePa;
                casacore::ScalarColumn<casacore::String> timeInterval;
                casacore::ScalarColumn<casacore::String> observerName;
                casacore::ArrayColumn<casacore::String>  observingLog;
                casacore::ArrayColumn<casacore::String>  schedulerMode;
                casacore::ScalarColumn<casacore::String> projectId;
                casacore::ScalarColumn<double> siteLongitude;
                casacore::ScalarColumn<double> siteLatitude;
                casacore::ScalarColumn<double> siteAltitude;
                casacore::ScalarColumn<casacore::String> execBlockUID;
                casacore::ScalarColumn<bool>   aborted;

		//Feed Table

                casacore::ScalarColumn<int>    feedIdFT;
                casacore::ArrayColumn<int>     receiverId;
                casacore::ScalarColumn<int>    numReceptors;
                casacore::ArrayColumn<double>  beamOffset;
                casacore::ArrayColumn<double>  focusReference;
                casacore::ArrayColumn<casacore::String>  polarizationType;
                casacore::ArrayColumn<casacore::Complex> polResponse;
                casacore::ArrayColumn<double>  receptorAngle;
                casacore::ArrayColumn<casacore::String>  beamId;
                casacore::ScalarColumn<int>    feedNum;
                casacore::ScalarColumn<float>  illumOffset;
                casacore::ScalarColumn<float>  illumOffsetPa;

	        //Field Table

                casacore::ScalarColumn<casacore::String> fieldNameAUX;
                casacore::ScalarColumn<casacore::String> code;
                casacore::ScalarColumn<int>    numPoly;
                casacore::ArrayColumn<double>  delayDir;
                casacore::ArrayColumn<double>  phaseDir;
                casacore::ArrayColumn<double>  referenceDir;
                casacore::ArrayColumn<casacore::String>  assocFieldId;
                casacore::ScalarColumn<casacore::String> ephemerisId;
                casacore::ScalarColumn<int>    sourceId;
                casacore::ScalarColumn<casacore::String> assocNature;

		//Polarization Table

		casacore::ScalarColumn<casacore::String> polarizationId;
                casacore::ScalarColumn<int>    numCorr;
                casacore::ArrayColumn<int>     corrType;
                casacore::ArrayColumn<int>     corrProduct;

                //Processor Table

		casacore::ScalarColumn<casacore::String> subType;

		//Reciever Table

                casacore::ScalarColumn<int>    receiverIdAUX;
                casacore::ScalarColumn<int>    numLo;
                casacore::ScalarColumn<casacore::String> frequencyBand;
                casacore::ArrayColumn<double>  freqLo;
                casacore::ScalarColumn<double> stability;
                casacore::ArrayColumn<int>     sidebandLo;
                casacore::ScalarColumn<double> tDewar;
                casacore::ScalarColumn<casacore::String> stabilityDuration;
                casacore::ScalarColumn<casacore::String> dewarName;
                casacore::ScalarColumn<bool>   stabilityflag;

		//SBSummary Table

                casacore::ScalarColumn<casacore::String> sbId;
                casacore::ScalarColumn<casacore::String> obsUnitSetId;
                casacore::ScalarColumn<casacore::String> sbIntent;
                casacore::ScalarColumn<casacore::String> sbType;
                casacore::ScalarColumn<casacore::String> sbDuration;
                casacore::ScalarColumn<int>    numScan;
                casacore::ScalarColumn<int>    numberRepeats;
                casacore::ArrayColumn<casacore::String>  weatherConstraint;
                casacore::ArrayColumn<casacore::String>  scienceGoal;
                casacore::ScalarColumn<double> raCenter;
                casacore::ScalarColumn<double> decCenter;
                casacore::ScalarColumn<double> frequency;
                casacore::ArrayColumn<casacore::String>  observingMode;

		//Source Table

                casacore::ScalarColumn<int>    numLines;
                casacore::ArrayColumn<double>  direction;
                casacore::ArrayColumn<double>  properMotion;
                casacore::ScalarColumn<int>    sourceParameterId;
                casacore::ScalarColumn<casacore::String> catalog;
                casacore::ScalarColumn<int>    calibrationGroup;
                casacore::ArrayColumn<double>  position;
                casacore::ArrayColumn<casacore::String>  transition;
                casacore::ArrayColumn<double>  restFrequency;
                casacore::ArrayColumn<double>  sysVel;
                casacore::ScalarColumn<casacore::String> sourceModel;
                casacore::ScalarColumn<double> deltaVel;
                casacore::ArrayColumn<double>  rangeVel;

		//SpectralWindow Table

                casacore::ScalarColumn<int>    numChan;
                casacore::ScalarColumn<double> refFreq;
                casacore::ArrayColumn<double>  chanFreq;
                casacore::ArrayColumn<double>  chanWidth;
                casacore::ArrayColumn<double>  effectiveBw;
                casacore::ArrayColumn<double>  resolution;
                casacore::ScalarColumn<double> totBandwidth;
                casacore::ScalarColumn<int>    netSideband;
                casacore::ArrayColumn<casacore::String>  assocSpectralWindowId;
                casacore::ScalarColumn<int>    dopplerId;
                casacore::ScalarColumn<int>    measFreqRef;
                casacore::ScalarColumn<int>    bbcNo;
                casacore::ScalarColumn<int>    bbcSideband;
                casacore::ScalarColumn<int>    ifConvChain;
                casacore::ScalarColumn<int>    freqGroup;
                casacore::ScalarColumn<casacore::String> freqGroupName;
                casacore::ArrayColumn<casacore::String>  assocNatureAUX;

		//State Table

                casacore::ScalarColumn<casacore::String> stateIdAUX;
                casacore::ScalarColumn<bool>   sig;
                casacore::ScalarColumn<bool>   ref;
                casacore::ScalarColumn<int>    calloadNum;
                casacore::ScalarColumn<casacore::String> obsMode;
                casacore::ScalarColumn<casacore::String> obsIntent;
                casacore::ScalarColumn<float>  weight;

		//Subscan Table

                casacore::ScalarColumn<casacore::String> subscanIntent;
                casacore::ScalarColumn<int>    numberIntegration;
                casacore::ArrayColumn<int>     numberSubintegration;
                casacore::ScalarColumn<casacore::String> subscanMode;

		//SwitchCycle Table

                casacore::ScalarColumn<casacore::String> switchCycleIdAUX;
                casacore::ScalarColumn<int>    numStep;
                casacore::ArrayColumn<double>   weightArray;
                casacore::ArrayColumn<double>  offsetArray;
                casacore::ArrayColumn<double>  freqOffsetArray;

		//CalCurve Table

                casacore::ScalarColumn<casacore::String> calDataId;
                casacore::ScalarColumn<casacore::String> calReductionId;
                casacore::ScalarColumn<casacore::String> antennaName;
                casacore::ScalarColumn<casacore::String> startValidTime;
                casacore::ScalarColumn<casacore::String> endValidTime;
                casacore::ScalarColumn<casacore::String> typeCurve;
                casacore::ArrayColumn<double>  curve;
                casacore::ArrayColumn<double>  frequencyRange;
                casacore::ScalarColumn<casacore::String> refAntennaName;
                casacore::ScalarColumn<casacore::String> receiverBand;
                casacore::ScalarColumn<casacore::String> timeOrigin;


		//CalData Table

                casacore::ArrayColumn<int>     scanSet;
                casacore::ScalarColumn<casacore::String> calType;
                casacore::ScalarColumn<casacore::String> startTimeObserved;
                casacore::ScalarColumn<casacore::String> endTimeObserved;
                casacore::ScalarColumn<casacore::String> calDataType;
                casacore::ScalarColumn<int>    frequencyGroup;
                casacore::ArrayColumn<casacore::String>  fieldCode;
                casacore::ArrayColumn<casacore::String>  sourceNameAUX;
                casacore::ArrayColumn<casacore::String>  sourceCode;
                casacore::ScalarColumn<casacore::String> assocCalDataId;
                casacore::ScalarColumn<casacore::String> assocCalNature;

		//CalPhase Table

                casacore::ScalarColumn<casacore::String> basebandName;
                casacore::ScalarColumn<int>    numBaseline;
                casacore::ArrayColumn<casacore::String>  antennaNames;
                casacore::ArrayColumn<double>  decorrelationFactor;
                casacore::ArrayColumn<double>  uncorrPhaseRms;
                casacore::ArrayColumn<double>  corrPhaseRms;
                casacore::ArrayColumn<double>  statPhaseRms;
                casacore::ArrayColumn<bool>    corrValidity;

		//CalReduction Table

                casacore::ScalarColumn<int>    numApplied;
                casacore::ScalarColumn<int>    numParam;
                casacore::ScalarColumn<casacore::String> timeReduced;
                casacore::ArrayColumn<casacore::String>  calAppliedArray;
                casacore::ArrayColumn<casacore::String>  paramSet;
                casacore::ScalarColumn<casacore::String> messages;
                casacore::ScalarColumn<casacore::String> software;
                casacore::ScalarColumn<casacore::String> softwareVersion;
                casacore::ScalarColumn<casacore::String> invalidConditions;

		//CalSeeingTable

                casacore::ScalarColumn<int>    numBaseLength;
                casacore::ArrayColumn<double>  baseLength;
                casacore::ScalarColumn<double> seeing;
                casacore::ScalarColumn<double> seeingFrequency;
                casacore::ScalarColumn<double> seeingFreqBandwidth;
                casacore::ScalarColumn<double> exponent;

		//CalAtmosphere Table

                casacore::ScalarColumn<int>    numFreq;
                casacore::ArrayColumn<double>  frequencySpectrum;
                casacore::ScalarColumn<casacore::String> syscalType;
                casacore::ArrayColumn<double>  tSysSpectrum;
                casacore::ArrayColumn<double>  tRecSpectrum;
                casacore::ArrayColumn<double>  tAtmSpectrum;
                casacore::ArrayColumn<double>  tauSpectrum;
                casacore::ArrayColumn<double>  sbGainSpectrum;
                casacore::ArrayColumn<double>  forwardEffSpectrum;
                casacore::ScalarColumn<double> groundPressure;
                casacore::ScalarColumn<double> groundTemperature;
                casacore::ScalarColumn<double> groundRelHumidity;
                casacore::ArrayColumn<double>  tSys;
                casacore::ArrayColumn<double>  tRec;
                casacore::ArrayColumn<double>  tAtm;
                casacore::ArrayColumn<double>  sbGain;
                casacore::ArrayColumn<double>  water;
                casacore::ArrayColumn<double>  forwardEfficiency;
                casacore::ArrayColumn<double>  tau;

		//CalAmpli Table

                casacore::ArrayColumn<double>  apertureEfficiencyError;
                casacore::ArrayColumn<double>  uncorrectedApertureEfficiency;
                casacore::ArrayColumn<double>  correctedApertureEfficiency;
                casacore::ArrayColumn<bool>    correctionValidity;

                //CalBandpass Table

                casacore::ArrayColumn<double>  freqLimits;
                casacore::ScalarColumn<int>    numPhasePoly;
                casacore::ScalarColumn<int>    numAmpliPoly;
                casacore::ArrayColumn<double>  phaseCurve;
                casacore::ArrayColumn<double>  ampliCurve;
        
                //AlmaRadiometer Table

                casacore::ScalarColumn<casacore::String> modeId;
                casacore::ScalarColumn<int>    numBand;

		//CalDelay Table

                casacore::ArrayColumn<double>  delayOffset;
                casacore::ArrayColumn<double>  delayError;
                casacore::ScalarColumn<double> crossDelayOffset;
                casacore::ScalarColumn<double> crossDelayOffsetError;

		//CalDevice Table

                casacore::ScalarColumn<int>    numCalload;
                casacore::ArrayColumn<double>  noiseCal;
                casacore::ArrayColumn<double>  temperatureLoad;
                casacore::ArrayColumn<double>  calEff;

                //CalFlux Table

                casacore::ScalarColumn<int>    numStokes;
                casacore::ArrayColumn<int>     Stokes;
                casacore::ArrayColumn<double>  frequencyAUX;
                casacore::ArrayColumn<double>  frequencyWidth;
                casacore::ArrayColumn<double>  flux;
                casacore::ArrayColumn<double>  fluxError;
                casacore::ScalarColumn<casacore::String> fluxMethod;
                casacore::ArrayColumn<double>  size;
                casacore::ArrayColumn<double>  sizeError;
                casacore::ArrayColumn<double>  PA;
                casacore::ArrayColumn<double>  PAError;


                //CalFocus Table

                casacore::ArrayColumn<double>  offset;
                casacore::ArrayColumn<double>  error;
                casacore::ScalarColumn<casacore::String> method;
                casacore::ArrayColumn<double>  pointingDirection;
                casacore::ArrayColumn<bool>    wasFixed;


                //CalFocusModel Table

                casacore::ScalarColumn<int>    numCoeff;
                casacore::ArrayColumn<double>  focusRMS;
                casacore::ArrayColumn<casacore::String>  coeffName;
                casacore::ArrayColumn<casacore::String>  coeffFormula;
                casacore::ArrayColumn<double>  coeffValue;
                casacore::ArrayColumn<double>  coeffError;
                casacore::ArrayColumn<bool>    coeffFixed;
                casacore::ScalarColumn<casacore::String> focusModel;
                casacore::ScalarColumn<int>    numSourceObs;


                //CalGain Table

                casacore::ArrayColumn<double>  gain;
                casacore::ArrayColumn<bool>    gainValid;
                casacore::ArrayColumn<double>  fit;
                casacore::ArrayColumn<double>  fitWeight;
                casacore::ScalarColumn<bool>   totalGainValid;
                casacore::ScalarColumn<double> totalFit;
                casacore::ScalarColumn<double> totalFitWeight;

                //CalHolography Table
 
                casacore::ScalarColumn<int>    numScrew;
                casacore::ArrayColumn<double>  focusPosition;
                casacore::ScalarColumn<double> rawRms;
                casacore::ScalarColumn<double> weightedRms;
                casacore::ArrayColumn<casacore::String>  screwName;
                casacore::ArrayColumn<double>  screwMotion;
                casacore::ArrayColumn<double>  screwMotionError;
                casacore::ScalarColumn<int>    panelModes;
                casacore::ScalarColumn<casacore::String> beamMapUID;
                casacore::ScalarColumn<casacore::String> surfaceMapUID;


                //CalPointing Table

                casacore::ArrayColumn<double>  collOffset;
                casacore::ArrayColumn<double>  collError;
                casacore::ScalarColumn<casacore::String> pointingMethod;
                casacore::ScalarColumn<casacore::String> mode;
                casacore::ArrayColumn<double>  beamWidth;
                casacore::ArrayColumn<double>  beamWidthError;
                casacore::ScalarColumn<double> beamPA;
                casacore::ScalarColumn<double> beamPAError;
                casacore::ScalarColumn<double> peakIntensity;
                casacore::ScalarColumn<double> peakIntensityError;

                //CalPointingModel Table


                casacore::ScalarColumn<int>    numObs;
                casacore::ScalarColumn<int>    numFormula;
                casacore::ScalarColumn<double> azimuthRms;
                casacore::ScalarColumn<double> elevationRms;
                casacore::ScalarColumn<double> skyRms;
                casacore::ArrayColumn<double>  coeffVal;
                casacore::ScalarColumn<casacore::String> pointingModel;

		//CalPosition Table

                casacore::ArrayColumn<double>  positionOffset;
                casacore::ArrayColumn<double>  positionErr;
                casacore::ScalarColumn<casacore::String> delayRms;
                casacore::ScalarColumn<double> phaseRms;
                casacore::ScalarColumn<double> axesOffset;
                casacore::ScalarColumn<bool>   axesOffsetFixed;
                casacore::ScalarColumn<double> axesOffsetErr;
                casacore::ScalarColumn<casacore::String> positionMethod;
                casacore::ArrayColumn<casacore::String>  refAntennaNames;

                //CalPrimaryBeam Table

                casacore::ScalarColumn<int>    numPixelX;
                casacore::ScalarColumn<int>    numPixelY;
                casacore::ScalarColumn<double> refX;
                casacore::ScalarColumn<double> refY;
                casacore::ScalarColumn<double> valX;
                casacore::ScalarColumn<double> valY;
                casacore::ScalarColumn<double> incX;
                casacore::ScalarColumn<double> incY;
                casacore::ArrayColumn<double>  amplitude;
                casacore::ArrayColumn<double>  phase;

	        //CalWVR Table
       
                casacore::ScalarColumn<casacore::String> WVRMethod;
                casacore::ArrayColumn<double>  pathCoeff;

		//Doppler Table

                casacore::ScalarColumn<int>    transitionIndex;
                casacore::ScalarColumn<double> velDef;
		
		//Observation Table

                casacore::ScalarColumn<casacore::String> observationId;

                //FlagCmd Table

                casacore::ScalarColumn<casacore::String> reason;
                casacore::ScalarColumn<int>    level;
                casacore::ScalarColumn<int>    severity;
                casacore::ScalarColumn<bool>   applied;
                casacore::ScalarColumn<casacore::String> command;

		//Focus Table

                casacore::ScalarColumn<casacore::String> focusModelId;
                casacore::ScalarColumn<double> xFocusPosition;
                casacore::ScalarColumn<double> yFocusPosition;
                casacore::ScalarColumn<double> zFocusPosition;
                casacore::ScalarColumn<double> focusTracking;
                casacore::ScalarColumn<double> xFocusOffset;
                casacore::ScalarColumn<double> yFocusOffset;
                casacore::ScalarColumn<double> zFocusOffset;

		//GainTracking Table

                casacore::ScalarColumn<double> attenuator;
                casacore::ScalarColumn<casacore::String> delayoff1;
                casacore::ScalarColumn<casacore::String> delayoff2;
                casacore::ScalarColumn<double> phaseoff1;
                casacore::ScalarColumn<double> phaseoff2;
                casacore::ScalarColumn<double> rateoff1;
                casacore::ScalarColumn<double> rateoff2;
                casacore::ScalarColumn<double> samplingLevel;
                casacore::ScalarColumn<double> phaseRefOffset;

		//History Table

                casacore::ScalarColumn<casacore::String> message;
                casacore::ScalarColumn<casacore::String> priority;
                casacore::ScalarColumn<casacore::String> origin;
                casacore::ScalarColumn<casacore::String> objectId;
                casacore::ScalarColumn<casacore::String> application;
                casacore::ScalarColumn<casacore::String> cliCommand;
                casacore::ScalarColumn<casacore::String> appParms;

		//Holography Table

                casacore::ScalarColumn<casacore::String> holographyId;
                casacore::ScalarColumn<double> distance;
                casacore::ScalarColumn<double> focus;

		//Pointing Table

                casacore::ScalarColumn<int>    pointingModelId;
                casacore::ArrayColumn<double>  target;
                casacore::ArrayColumn<double>  encoder;
                casacore::ScalarColumn<bool>   pointingTracking;
                casacore::ArrayColumn<double>  sourceOffset;
                casacore::ScalarColumn<bool>   phaseTracking;
                casacore::ScalarColumn<bool>   overTheTop;


		//Pointing Table

                casacore::ArrayColumn<int>     phaseRmsAUX;

		//SourceParameter Table

                casacore::ScalarColumn<int>    numDep;
                casacore::ArrayColumn<int>     stokeParameter;
                casacore::ArrayColumn<double>  frequencyInterval;
                casacore::ArrayColumn<double>  fluxErr;
                casacore::ArrayColumn<double>  positionAngle;
                casacore::ArrayColumn<double>  sizeErr;
                casacore::ArrayColumn<double>  positionAngleErr;
                casacore::ArrayColumn<int>     depSourceParameterId;


                //SquareLawDetector Table

                casacore::ScalarColumn<casacore::String> squareLawDetectorId;
                casacore::ScalarColumn<casacore::String> bandType;

		//SysCal Table
                casacore::ScalarColumn<int>    numLoad;
                casacore::ArrayColumn<int>     calLoad;
                casacore::ArrayColumn<double>  feff;
                casacore::ArrayColumn<double>  aeff;
                casacore::ScalarColumn<double> phaseDiff;
                casacore::ScalarColumn<double> sbgain;
                casacore::ArrayColumn<double>  tcal;
                casacore::ArrayColumn<double>  trx;
                casacore::ArrayColumn<double>  tsys;
                casacore::ArrayColumn<double>  tsky;
                casacore::ArrayColumn<double>  tant;
                casacore::ArrayColumn<double>  tantTsys;
                casacore::ArrayColumn<double>  pwvPath;
                casacore::ArrayColumn<double>  dpwvPath;
                casacore::ArrayColumn<double>  feffSpectrum;
                casacore::ArrayColumn<double>  tcalSpectrum;
                casacore::ArrayColumn<double>  sbgainSpectrum;
                casacore::ArrayColumn<double>  trxSpectrum;
                casacore::ArrayColumn<double>  tskySpectrum;
                casacore::ArrayColumn<double>  tsysSpectrum;
                casacore::ArrayColumn<double>  tantSpectrum;
                casacore::ArrayColumn<double>  tantTsysSpectrum;
                casacore::ArrayColumn<double>  pwvPathSpectrum;
                casacore::ArrayColumn<double>  dpwvPathSpectrum;
                casacore::ScalarColumn<int>    numPolyFreq;
                casacore::ScalarColumn<double> freqOrigin;
                casacore::ArrayColumn<double>  delayCurve;
                casacore::ArrayColumn<double>  bandpassCurve;
                casacore::ScalarColumn<bool>   phasediffFlag;
                casacore::ScalarColumn<bool>   sbgainFlag;
                casacore::ScalarColumn<bool>   tauFlag;
                casacore::ScalarColumn<bool>   tcalFlag;
                casacore::ScalarColumn<bool>   trxFlag;
                casacore::ScalarColumn<bool>   tskyFlag;
                casacore::ScalarColumn<bool>   tsysFlag;
                casacore::ScalarColumn<bool>   tantFlag;
                casacore::ScalarColumn<bool>   tantTsysFlag;
                casacore::ScalarColumn<bool>   pwvPathFlag;

		//TotalPower Table

                casacore::ArrayColumn<double>  floatData;

		//WVMCal Table

                casacore::ScalarColumn<casacore::String> calibrationMode;
                casacore::ScalarColumn<casacore::String> operationMode;
                casacore::ScalarColumn<double> wvrefModel;

		//Weather Table

                casacore::ScalarColumn<double> pressure;
                casacore::ScalarColumn<double> relHumidity;
                casacore::ScalarColumn<double> temperature;
                casacore::ScalarColumn<double> windDirection;
                casacore::ScalarColumn<double> windSpeed;
                casacore::ScalarColumn<double> windMax;
                casacore::ScalarColumn<bool>   pressureFlag;
                casacore::ScalarColumn<bool>   relHumidityFlag;
                casacore::ScalarColumn<bool>   temperatureFlag;
                casacore::ScalarColumn<bool>   windDirectionFlag;
                casacore::ScalarColumn<bool>   windSpeedFlag;
                casacore::ScalarColumn<bool>   windMaxFlag;
                casacore::ScalarColumn<double> dewPoint;
                casacore::ScalarColumn<bool>   dewPointFlag;

		//ASDM Table

                casacore::ScalarColumn<casacore::String> Name;
                casacore::ScalarColumn<int>    NumberRows;








 

};

#endif

}
