#ifndef asdmCASASAXHANDLER_H
#define asdmCASASAXHANDLER _H

#include <string>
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
		asdmCasaSaxHandler(casacore::Table &, const std::string &tabName);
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
		void setDescriptor (const std::string tabName);
                int countIt(char *str);
                casacore::Array<std::string> sSplit(char *str);
                casacore::Array<double> sSplit_d(char *str);
                casacore::Array<int>    sSplit_i(char *str);

		void    assignColumn(char *str, casacore::Array<double> &doubleColumn);
                void    assignColumn(char *str, casacore::Array<int> &intColumn);
                void    assignColumn(char *str, casacore::Array<std::string> &stringColumn);
                void    assignColumn(char *str, casacore::Array<bool> &stringColumn);
                void    assignColumn(char *str, casacore::Array<casacore::Complex> &stringColumn);

	private :
		bool flagIn;
		bool isRow;
		bool itsEntityRef;
                int  nRow;
		int nElements;
		std::string itsElement;
		std::string currentElement;
		std::string valueName;
		std::string tName;
		std::string xmlTableName;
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
		casacore::ScalarColumn<std::string> execBlockId;
                casacore::ScalarColumn<int>    scanNumber;
                casacore::ScalarColumn<std::string> startTime;
                casacore::ScalarColumn<std::string> endTime;
                casacore::ScalarColumn<int>    numSubScan;
                casacore::ScalarColumn<int>    numIntent;
                casacore::ArrayColumn<std::string>  scanIntent;
                casacore::ScalarColumn<bool>   flagRow;
                casacore::ScalarColumn<int>    numField;
                casacore::ScalarColumn<std::string> sourceName;
                casacore::ArrayColumn<std::string>  fieldName;

                //Main table

                casacore::ScalarColumn<std::string> configDescriptionId;
                casacore::ScalarColumn<std::string> fieldId;
                casacore::ScalarColumn<std::string> time;
                casacore::ArrayColumn<std::string>  stateId;
                casacore::ScalarColumn<int>    subscanNumber;
                casacore::ScalarColumn<int>    integrationNumber;
                casacore::ArrayColumn<double>  uvw;
                casacore::ArrayColumn<std::string>  exposure;
                casacore::ArrayColumn<std::string>  timeCentroid;
                casacore::ScalarColumn<std::string>  dataOid;
                casacore::ArrayColumn<int>     flagAnt;
                casacore::ArrayColumn<int>     flagPol;
                casacore::ArrayColumn<int>     flagBaseband;
                casacore::ScalarColumn<std::string> interval;
                casacore::ScalarColumn<int>    subintegrationNumber;
               
                //AlmaCorrelatorModeId Table

                casacore::ScalarColumn<std::string> almaCorrelatorModeId;
                casacore::ScalarColumn<int>    numBaseband;
                casacore::ArrayColumn<int>     basebandIndex;
                casacore::ScalarColumn<std::string> accumMode;
                casacore::ArrayColumn<int>     basebandConfig;
                casacore::ScalarColumn<int>    binMode;
                casacore::ScalarColumn<bool>   quantization;
                casacore::ScalarColumn<std::string> windowFunction;
                casacore::ArrayColumn<int>     axesOrderArray;

		//Antenna Table

                casacore::ScalarColumn<std::string> antennaId;
                casacore::ScalarColumn<std::string> stationId;
                casacore::ScalarColumn<std::string> name;
                casacore::ScalarColumn<std::string> type;
                casacore::ScalarColumn<double> xPosition;
                casacore::ScalarColumn<double> yPosition;
                casacore::ScalarColumn<double> zPosition;
                casacore::ScalarColumn<double> xOffset;
                casacore::ScalarColumn<double> yOffset;
                casacore::ScalarColumn<double> zOffset;
                casacore::ScalarColumn<double> dishDiameter;
                casacore::ScalarColumn<std::string> assocAntennaId;

                //ConfigDescription Table
                //The AUX suffix in antennaIdAUX stands for
		//auxiliary
                
                casacore::ArrayColumn <std::string>  dataDescriptionId;
                casacore::ArrayColumn <std::string>  antennaIdAUX;
                casacore::ArrayColumn <int>     feedId;
                casacore::ScalarColumn<std::string>  processorId;
                casacore::ArrayColumn <std::string>  switchCycleId;
                casacore::ScalarColumn<int>     numAntenna;
                casacore::ScalarColumn<int>     numFeed;
                casacore::ArrayColumn <int>     numSubBand;
                casacore::ScalarColumn<int>     correlationMode;
                casacore::ScalarColumn<int>     atmPhaseCode;
                casacore::ArrayColumn <int>     phasedArrayList;
                casacore::ArrayColumn <bool>    flagAntAUX;
		
		//DataDescription Table

                casacore::ScalarColumn<std::string>  dataDescriptionIdDDT;
                casacore::ScalarColumn<std::string>  polOrHoloId;
                casacore::ScalarColumn<std::string>  spectralWindowId;

		//ExecBlock Table

                casacore::ScalarColumn<std::string> telescopeName;
                casacore::ScalarColumn<std::string> configName;
                casacore::ScalarColumn<double> baseRangeMin;
                casacore::ScalarColumn<double> baseRangeMax;
                casacore::ScalarColumn<double> baseRangeMinor;
                casacore::ScalarColumn<double> baseRangeMajor;
                casacore::ScalarColumn<double> basePa;
                casacore::ScalarColumn<std::string> timeInterval;
                casacore::ScalarColumn<std::string> observerName;
                casacore::ArrayColumn<std::string>  observingLog;
                casacore::ArrayColumn<std::string>  schedulerMode;
                casacore::ScalarColumn<std::string> projectId;
                casacore::ScalarColumn<double> siteLongitude;
                casacore::ScalarColumn<double> siteLatitude;
                casacore::ScalarColumn<double> siteAltitude;
                casacore::ScalarColumn<std::string> execBlockUID;
                casacore::ScalarColumn<bool>   aborted;

		//Feed Table

                casacore::ScalarColumn<int>    feedIdFT;
                casacore::ArrayColumn<int>     receiverId;
                casacore::ScalarColumn<int>    numReceptors;
                casacore::ArrayColumn<double>  beamOffset;
                casacore::ArrayColumn<double>  focusReference;
                casacore::ArrayColumn<std::string>  polarizationType;
                casacore::ArrayColumn<casacore::Complex> polResponse;
                casacore::ArrayColumn<double>  receptorAngle;
                casacore::ArrayColumn<std::string>  beamId;
                casacore::ScalarColumn<int>    feedNum;
                casacore::ScalarColumn<float>  illumOffset;
                casacore::ScalarColumn<float>  illumOffsetPa;

	        //Field Table

                casacore::ScalarColumn<std::string> fieldNameAUX;
                casacore::ScalarColumn<std::string> code;
                casacore::ScalarColumn<int>    numPoly;
                casacore::ArrayColumn<double>  delayDir;
                casacore::ArrayColumn<double>  phaseDir;
                casacore::ArrayColumn<double>  referenceDir;
                casacore::ArrayColumn<std::string>  assocFieldId;
                casacore::ScalarColumn<std::string> ephemerisId;
                casacore::ScalarColumn<int>    sourceId;
                casacore::ScalarColumn<std::string> assocNature;

		//Polarization Table

		casacore::ScalarColumn<std::string> polarizationId;
                casacore::ScalarColumn<int>    numCorr;
                casacore::ArrayColumn<int>     corrType;
                casacore::ArrayColumn<int>     corrProduct;

                //Processor Table

		casacore::ScalarColumn<std::string> subType;

		//Reciever Table

                casacore::ScalarColumn<int>    receiverIdAUX;
                casacore::ScalarColumn<int>    numLo;
                casacore::ScalarColumn<std::string> frequencyBand;
                casacore::ArrayColumn<double>  freqLo;
                casacore::ScalarColumn<double> stability;
                casacore::ArrayColumn<int>     sidebandLo;
                casacore::ScalarColumn<double> tDewar;
                casacore::ScalarColumn<std::string> stabilityDuration;
                casacore::ScalarColumn<std::string> dewarName;
                casacore::ScalarColumn<bool>   stabilityflag;

		//SBSummary Table

                casacore::ScalarColumn<std::string> sbId;
                casacore::ScalarColumn<std::string> obsUnitSetId;
                casacore::ScalarColumn<std::string> sbIntent;
                casacore::ScalarColumn<std::string> sbType;
                casacore::ScalarColumn<std::string> sbDuration;
                casacore::ScalarColumn<int>    numScan;
                casacore::ScalarColumn<int>    numberRepeats;
                casacore::ArrayColumn<std::string>  weatherConstraint;
                casacore::ArrayColumn<std::string>  scienceGoal;
                casacore::ScalarColumn<double> raCenter;
                casacore::ScalarColumn<double> decCenter;
                casacore::ScalarColumn<double> frequency;
                casacore::ArrayColumn<std::string>  observingMode;

		//Source Table

                casacore::ScalarColumn<int>    numLines;
                casacore::ArrayColumn<double>  direction;
                casacore::ArrayColumn<double>  properMotion;
                casacore::ScalarColumn<int>    sourceParameterId;
                casacore::ScalarColumn<std::string> catalog;
                casacore::ScalarColumn<int>    calibrationGroup;
                casacore::ArrayColumn<double>  position;
                casacore::ArrayColumn<std::string>  transition;
                casacore::ArrayColumn<double>  restFrequency;
                casacore::ArrayColumn<double>  sysVel;
                casacore::ScalarColumn<std::string> sourceModel;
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
                casacore::ArrayColumn<std::string>  assocSpectralWindowId;
                casacore::ScalarColumn<int>    dopplerId;
                casacore::ScalarColumn<int>    measFreqRef;
                casacore::ScalarColumn<int>    bbcNo;
                casacore::ScalarColumn<int>    bbcSideband;
                casacore::ScalarColumn<int>    ifConvChain;
                casacore::ScalarColumn<int>    freqGroup;
                casacore::ScalarColumn<std::string> freqGroupName;
                casacore::ArrayColumn<std::string>  assocNatureAUX;

		//State Table

                casacore::ScalarColumn<std::string> stateIdAUX;
                casacore::ScalarColumn<bool>   sig;
                casacore::ScalarColumn<bool>   ref;
                casacore::ScalarColumn<int>    calloadNum;
                casacore::ScalarColumn<std::string> obsMode;
                casacore::ScalarColumn<std::string> obsIntent;
                casacore::ScalarColumn<float>  weight;

		//Subscan Table

                casacore::ScalarColumn<std::string> subscanIntent;
                casacore::ScalarColumn<int>    numberIntegration;
                casacore::ArrayColumn<int>     numberSubintegration;
                casacore::ScalarColumn<std::string> subscanMode;

		//SwitchCycle Table

                casacore::ScalarColumn<std::string> switchCycleIdAUX;
                casacore::ScalarColumn<int>    numStep;
                casacore::ArrayColumn<double>   weightArray;
                casacore::ArrayColumn<double>  offsetArray;
                casacore::ArrayColumn<double>  freqOffsetArray;

		//CalCurve Table

                casacore::ScalarColumn<std::string> calDataId;
                casacore::ScalarColumn<std::string> calReductionId;
                casacore::ScalarColumn<std::string> antennaName;
                casacore::ScalarColumn<std::string> startValidTime;
                casacore::ScalarColumn<std::string> endValidTime;
                casacore::ScalarColumn<std::string> typeCurve;
                casacore::ArrayColumn<double>  curve;
                casacore::ArrayColumn<double>  frequencyRange;
                casacore::ScalarColumn<std::string> refAntennaName;
                casacore::ScalarColumn<std::string> receiverBand;
                casacore::ScalarColumn<std::string> timeOrigin;


		//CalData Table

                casacore::ArrayColumn<int>     scanSet;
                casacore::ScalarColumn<std::string> calType;
                casacore::ScalarColumn<std::string> startTimeObserved;
                casacore::ScalarColumn<std::string> endTimeObserved;
                casacore::ScalarColumn<std::string> calDataType;
                casacore::ScalarColumn<int>    frequencyGroup;
                casacore::ArrayColumn<std::string>  fieldCode;
                casacore::ArrayColumn<std::string>  sourceNameAUX;
                casacore::ArrayColumn<std::string>  sourceCode;
                casacore::ScalarColumn<std::string> assocCalDataId;
                casacore::ScalarColumn<std::string> assocCalNature;

		//CalPhase Table

                casacore::ScalarColumn<std::string> basebandName;
                casacore::ScalarColumn<int>    numBaseline;
                casacore::ArrayColumn<std::string>  antennaNames;
                casacore::ArrayColumn<double>  decorrelationFactor;
                casacore::ArrayColumn<double>  uncorrPhaseRms;
                casacore::ArrayColumn<double>  corrPhaseRms;
                casacore::ArrayColumn<double>  statPhaseRms;
                casacore::ArrayColumn<bool>    corrValidity;

		//CalReduction Table

                casacore::ScalarColumn<int>    numApplied;
                casacore::ScalarColumn<int>    numParam;
                casacore::ScalarColumn<std::string> timeReduced;
                casacore::ArrayColumn<std::string>  calAppliedArray;
                casacore::ArrayColumn<std::string>  paramSet;
                casacore::ScalarColumn<std::string> messages;
                casacore::ScalarColumn<std::string> software;
                casacore::ScalarColumn<std::string> softwareVersion;
                casacore::ScalarColumn<std::string> invalidConditions;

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
                casacore::ScalarColumn<std::string> syscalType;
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

                casacore::ScalarColumn<std::string> modeId;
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
                casacore::ScalarColumn<std::string> fluxMethod;
                casacore::ArrayColumn<double>  size;
                casacore::ArrayColumn<double>  sizeError;
                casacore::ArrayColumn<double>  PA;
                casacore::ArrayColumn<double>  PAError;


                //CalFocus Table

                casacore::ArrayColumn<double>  offset;
                casacore::ArrayColumn<double>  error;
                casacore::ScalarColumn<std::string> method;
                casacore::ArrayColumn<double>  pointingDirection;
                casacore::ArrayColumn<bool>    wasFixed;


                //CalFocusModel Table

                casacore::ScalarColumn<int>    numCoeff;
                casacore::ArrayColumn<double>  focusRMS;
                casacore::ArrayColumn<std::string>  coeffName;
                casacore::ArrayColumn<std::string>  coeffFormula;
                casacore::ArrayColumn<double>  coeffValue;
                casacore::ArrayColumn<double>  coeffError;
                casacore::ArrayColumn<bool>    coeffFixed;
                casacore::ScalarColumn<std::string> focusModel;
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
                casacore::ArrayColumn<std::string>  screwName;
                casacore::ArrayColumn<double>  screwMotion;
                casacore::ArrayColumn<double>  screwMotionError;
                casacore::ScalarColumn<int>    panelModes;
                casacore::ScalarColumn<std::string> beamMapUID;
                casacore::ScalarColumn<std::string> surfaceMapUID;


                //CalPointing Table

                casacore::ArrayColumn<double>  collOffset;
                casacore::ArrayColumn<double>  collError;
                casacore::ScalarColumn<std::string> pointingMethod;
                casacore::ScalarColumn<std::string> mode;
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
                casacore::ScalarColumn<std::string> pointingModel;

		//CalPosition Table

                casacore::ArrayColumn<double>  positionOffset;
                casacore::ArrayColumn<double>  positionErr;
                casacore::ScalarColumn<std::string> delayRms;
                casacore::ScalarColumn<double> phaseRms;
                casacore::ScalarColumn<double> axesOffset;
                casacore::ScalarColumn<bool>   axesOffsetFixed;
                casacore::ScalarColumn<double> axesOffsetErr;
                casacore::ScalarColumn<std::string> positionMethod;
                casacore::ArrayColumn<std::string>  refAntennaNames;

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
       
                casacore::ScalarColumn<std::string> WVRMethod;
                casacore::ArrayColumn<double>  pathCoeff;

		//Doppler Table

                casacore::ScalarColumn<int>    transitionIndex;
                casacore::ScalarColumn<double> velDef;
		
		//Observation Table

                casacore::ScalarColumn<std::string> observationId;

                //FlagCmd Table

                casacore::ScalarColumn<std::string> reason;
                casacore::ScalarColumn<int>    level;
                casacore::ScalarColumn<int>    severity;
                casacore::ScalarColumn<bool>   applied;
                casacore::ScalarColumn<std::string> command;

		//Focus Table

                casacore::ScalarColumn<std::string> focusModelId;
                casacore::ScalarColumn<double> xFocusPosition;
                casacore::ScalarColumn<double> yFocusPosition;
                casacore::ScalarColumn<double> zFocusPosition;
                casacore::ScalarColumn<double> focusTracking;
                casacore::ScalarColumn<double> xFocusOffset;
                casacore::ScalarColumn<double> yFocusOffset;
                casacore::ScalarColumn<double> zFocusOffset;

		//GainTracking Table

                casacore::ScalarColumn<double> attenuator;
                casacore::ScalarColumn<std::string> delayoff1;
                casacore::ScalarColumn<std::string> delayoff2;
                casacore::ScalarColumn<double> phaseoff1;
                casacore::ScalarColumn<double> phaseoff2;
                casacore::ScalarColumn<double> rateoff1;
                casacore::ScalarColumn<double> rateoff2;
                casacore::ScalarColumn<double> samplingLevel;
                casacore::ScalarColumn<double> phaseRefOffset;

		//History Table

                casacore::ScalarColumn<std::string> message;
                casacore::ScalarColumn<std::string> priority;
                casacore::ScalarColumn<std::string> origin;
                casacore::ScalarColumn<std::string> objectId;
                casacore::ScalarColumn<std::string> application;
                casacore::ScalarColumn<std::string> cliCommand;
                casacore::ScalarColumn<std::string> appParms;

		//Holography Table

                casacore::ScalarColumn<std::string> holographyId;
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

                casacore::ScalarColumn<std::string> squareLawDetectorId;
                casacore::ScalarColumn<std::string> bandType;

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

                casacore::ScalarColumn<std::string> calibrationMode;
                casacore::ScalarColumn<std::string> operationMode;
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

                casacore::ScalarColumn<std::string> Name;
                casacore::ScalarColumn<int>    NumberRows;








 

};

#endif

}
