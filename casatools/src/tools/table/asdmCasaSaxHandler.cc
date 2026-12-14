#include <string>
#include <iostream>
#include "asdmCasaSaxHandler.h"
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Arrays/Vector.h>
#include <xercesc/sax2/Attributes.hpp>


//
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Utilities/DataType.h>

#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableProxy.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/TaQL/TableParse.h>
#include <casacore/tables/Tables/TableLock.h>
#include <casacore/casa/Containers/ValueHolder.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/TableIter.h>
#include <casacore/tables/Tables/SetupNewTab.h>
#include <casacore/tables/Tables/ScaColDesc.h>
#include <casacore/tables/Tables/ArrColDesc.h>
#include <casacore/tables/DataMan/StandardStMan.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <ctype.h>
#include <fstream>



using namespace casacore;
namespace casa {

//The value for nStringmember is totaly arbitrary
//I don't know how large the vector<string> will be
//I will implement a better way to do this
//
//tagList will grow big, so for now I am puting all the values in a file
//taglist.txt, while I find a better way


asdmCasaSaxHandler::asdmCasaSaxHandler(Table &aTab, const std::string &tabName):
	flagIn    (false),
	isRow     (false),
	itsEntityRef(false),
        nRow      (0),
	nElements (5),
	tName     (tabName),
	itsTable  (aTab),
	nMaxBuffer(100)
{ }
//
//
//

//setDescriptor will creates the row nodes for each
//ASDM table. The assumtion here is that itsRecord,
//coming from table_cmpt.cc fromASDM function, had
//defined the Record as variable.


int asdmCasaSaxHandler::countIt(char *str)
{
        char ch;
        int nWords = 0;
        bool wordStarted = false;

        do {
           ch = *str++;
           if (!isspace(ch)){
               wordStarted = true;
           }else if (wordStarted) {
               wordStarted = false;
               ++nWords;
           }
        } while(ch);

        return nWords;
}

Array<std::string> asdmCasaSaxHandler::sSplit(char *str)
{
        char ch;
        char buffer[nMaxBuffer];
        int nWords;
        int k      = 0;
        int i      = 0;
        bool wordStarted = false;


	nWords=countIt(str);
        Vector<std::string> wTag(nWords);
        

        do {
           ch = *str++;
           if (!isspace(ch)){
               wordStarted = true;
               buffer[k]=ch;
               ++k;
           }else if (wordStarted) {
               wordStarted = false;
               wTag[i]=std::string(buffer,k);
               k=0;
	       ++i;
           }
        } while(ch);

        return wTag;
}

Array<double> asdmCasaSaxHandler::sSplit_d(char *str)
{
        char ch;
        //nMaxBuffer is maximum size for a word, so far I am using 100
        //characters
        char buffer[nMaxBuffer];
        int  nWords;
        int  k      = 0;
        int  i      = 0;
        bool wordStarted = false;


        nWords=countIt(str);
        Vector<double> wTag(nWords);


        do {
           ch = *str++;
           if ((!isspace(ch))){
               wordStarted = true;
               buffer[k]=ch;
               ++k;
           }else if (wordStarted) {
               wordStarted = false;
               wTag[i]=atof(std::string(buffer,k).c_str());
               k=0;
               ++i;
           }
        } while(ch);

        return wTag;
}


Array<int> asdmCasaSaxHandler::sSplit_i(char *str)
{
        char ch;
        char buffer[nMaxBuffer];
        int nWords;
        int k      = 0;
        int i      = 0;
        bool wordStarted = false;


        nWords=countIt(str);
        Vector<int> wTag(nWords);


        do {
           ch = *str++;
           if (!isspace(ch)){
               wordStarted = true;
               buffer[k]=ch;
               ++k;
           }else if (wordStarted) {
               wordStarted = false;
               wTag[i]=atoi(std::string(buffer,k).c_str());
               k=0;
               ++i;
           }
        } while(ch);

        return wTag;
}
void asdmCasaSaxHandler::assignColumn(char *str, Array<bool> &boolColumn)
{

        Vector<std::string> temp=sSplit(str);
        const int size=atoi(temp(0).c_str());
        int shape[size];
        for (int i=0; i<size; ++i)
                shape[i]=atoi(temp[i+1].c_str());
        if (size==1){
	   //Arbitrary decision, I am initializing the array as false
           Vector<bool> bColumn(shape[0],false);
           for (int k=size+1; k<(shape[0]+size+1); ++k){
	     if (temp[k]=="true")
                 bColumn(k-(size+1))=true;
	     else
                 bColumn(k-(size+1))=false;
           }
           boolColumn=bColumn;

        }
        if (size==2){
           Matrix<bool> bColumn(shape[0],shape[1],false);
           for (int k=size+1; k<(shape[0]*shape[1]+size+1); ++k){
             if (temp[k]=="true")
                 bColumn(int((k-(size+1))/shape[1]),(k-(size+1))%shape[1])=true;
             else
                 bColumn(int((k-(size+1))/shape[1]),(k-(size+1))%shape[1])=false;
           }
           boolColumn=bColumn;
        }
}

void asdmCasaSaxHandler::assignColumn(char *str, Array<std::string> &stringColumn)
{

        Vector<std::string> temp=sSplit(str);
        const int size=atoi(temp(0).c_str());
        int shape[size];
        for (int i=0; i<size; ++i)
                shape[i]=atoi(temp[i+1].c_str());
	if (size==1){
           Vector<std::string> sColumn(shape[0]," ");
           for (int k=size+1; k<(shape[0]+size+1); ++k){
             sColumn(k-(size+1))=temp[k];
           }
           stringColumn=sColumn;

        }
        if (size==2){
           Matrix<std::string> sColumn(shape[0],shape[1]," ");
           for (int k=size+1; k<(shape[0]*shape[1]+size+1); ++k){
             sColumn(int((k-(size+1))/shape[1]),(k-(size+1))%shape[1])=
                     temp[k];
           }
           stringColumn=sColumn;
        }
        //If a ever need Cube<String> I will have to do explicit instantiation
        /*else if (size==3){
           cout << "shape[0] :" << shape[0] <<
                   " shape[1]: "<< shape[1] <<
                   " shape[2]: "<< shape[2] << endl;
           Cube<String> sColumn(shape[0],shape[1],shape[2],0);
           for (int k=size+1;
                    k<((shape[0]*shape[1]*shape[2])+size+1);
                    ++k){
             sColumn(int((k-(size+1))/shape[1]),
                        ((k-(size+1))%shape[1]),
                     int((k-(size+1))/(shape[0]*shape[1])))=temp[k];
             cout << "k: " << k << endl;
             cout << "i: " << int((k-(size+1))/shape[1]) <<
                    " j: " << (k-(size+1))%shape[1] <<
                    " l: " << int((k-(size+1))/(shape[0]*shape[1])) << endl;
             cout << "icolumn1: " <<
                     sColumn(int((k-(size+1))/shape[1]),
                                ((k-(size+1))%shape[1]),
                             int((k-(size+1))/(shape[0]*shape[1]))) << endl;
           }
           stringColumn=sColumn;
        }*/
}



void asdmCasaSaxHandler::assignColumn(char *str, Array<int> &intColumn)
{

        Vector<int> temp=sSplit_i(str);
        const int size=temp(0);
        int shape[size];
        for (int i=0; i<size; ++i)
                shape[i]=temp[i+1];
        if (size==1){
           Vector<int> iColumn(shape[0],0);
           for (int k=size+1; k<(shape[0]+size+1); ++k){
             iColumn(k-(size+1))=temp[k];
           }
           intColumn=iColumn;

        }

        if (size==2){
           Matrix<int> iColumn(shape[0],shape[1],0);
           for (int k=size+1; k<(shape[0]*shape[1]+size+1); ++k){
             iColumn(int((k-(size+1))/shape[1]),(k-(size+1))%shape[1])=
                     temp[k];
           }
	   intColumn=iColumn;
        }
        else if (size==3){
           Cube<int> iColumn(shape[0],shape[1],shape[2],0);
           for (int k=size+1; 
                    k<((shape[0]*shape[1]*shape[2])+size+1); 
                    ++k){
             iColumn(int((k-(size+1))/shape[1]),
                        ((k-(size+1))%shape[1]),
                     int((k-(size+1))/(shape[0]*shape[1])))=temp[k];
           }
	   intColumn=iColumn;
        }
}


void  asdmCasaSaxHandler::assignColumn(char *str, Array<double> &doubleColumn)
{
	
	Vector<double> temp=sSplit_d(str);
        const int size=int(temp(0));
        int shape[size];
	for (int i=0; i<size; ++i)
		shape[i]=int(temp[i+1]);
        if (size==1){
           Vector<double> dColumn(shape[0],0.0);
           for (int k=size+1; k<(shape[0]+size+1); ++k){
             dColumn(k-(size+1))=temp[k];
           }
           doubleColumn=dColumn;
        }

        if (size==2){
           Matrix<double> dColumn(shape[0],shape[1],0.0);
	   for (int k=size+1; k<(shape[0]*shape[1]+size+1); ++k){
	     dColumn(int((k-(size+1))/shape[1]),(k-(size+1))%shape[1])=
                     temp[k];
           }
	   doubleColumn=dColumn;
        }
	else if (size==3){
           Cube<double> dColumn(shape[0],shape[1],shape[2],0.0);
           for (int k=size+1;
                    k<((shape[0]*shape[1]*shape[2])+size+1);
                    ++k){
             dColumn(int((k-(size+1))/shape[1]),
                        ((k-(size+1))%shape[1]),
                     int((k-(size+1))/(shape[0]*shape[1])))=temp[k];


           }
	   doubleColumn=dColumn;
	}
}

void  asdmCasaSaxHandler::assignColumn(char *str, Array<Complex> &complexColumn)
{

        Vector<double> temp=sSplit_d(str);
        const int size=int(temp(0));
        int shape[size],l=0;
        for (int i=0; i<size; ++i)
                shape[i]=int(temp[i+1]);
        if (size==1){
           Vector<Complex> cColumn(shape[0]);
           for (int k=size+1; k<(shape[0]+size+1); k+=2){
	     l=int((k-(size+1))/2);
             cColumn(l)=Complex(temp[k],temp[k+1]);
           }
           complexColumn=cColumn;

        }
        if (size==2){
           Matrix<Complex> cColumn(shape[0],shape[1]);
           for (int k=size+1; k<(int(shape[0]*shape[1])+size+1); k+=2){
	     l=int((k-(size+1))/2);
             cColumn(int(l/shape[1]),(l)%shape[1])=Complex(temp[k],temp[k+1]);
           }
           complexColumn=cColumn;
        }
        else if (size==3){
           Cube<Complex> cColumn(shape[0],shape[1],shape[2]);
           for (int k=size+1;
                    k<(int(shape[0]*shape[1]*shape[2])+size+1);
                    k+=2){
	     l=int((k-(size+1))/2);
             cColumn(int(l/shape[1]),
                        (l%shape[1]),
                     int(l/(shape[0]*shape[1])))=temp[k];


           }
           complexColumn=cColumn;
        }
}


void asdmCasaSaxHandler::setDescriptor(std::string tabName)
{
        //
        //The table descriptor is set below
        // 
	if (tabName=="ScanTable")
	{
           TableDesc td("ScanTable","1",TableDesc::Scratch);
	   td.addColumn(ScalarColumnDesc<std::string>("execBlockId",""));
           td.addColumn(ScalarColumnDesc<int>("scanNumber",""));
           td.addColumn(ScalarColumnDesc<std::string>("startTime",""));
           td.addColumn(ScalarColumnDesc<std::string>("endTime",""));
           td.addColumn(ScalarColumnDesc<int>("numSubScan",""));
           td.addColumn(ScalarColumnDesc<int>("numIntent",""));
           td.addColumn(ArrayColumnDesc<std::string >("scanIntent","",1,2));
           td.addColumn(ScalarColumnDesc<bool> ("flagRow",""));
           td.addColumn(ScalarColumnDesc<int> ("numField",""));
           td.addColumn(ScalarColumnDesc<std::string> ("sourceName",""));
           td.addColumn(ArrayColumnDesc<std::string >("fieldName",""));
 
           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           execBlockId.attach(itsTable,"execBlockId");
           scanNumber.attach(itsTable,"scanNumber");
           startTime.attach(itsTable,"startTime");
           endTime.attach(itsTable,"endTime");
           numSubScan.attach(itsTable,"numSubScan");
           numIntent.attach(itsTable,"numIntent");
           scanIntent.attach(itsTable,"scanIntent");
           flagRow.attach(itsTable,"flagRow");
           numField.attach(itsTable,"numField");
           sourceName.attach(itsTable,"sourceName");
           fieldName.attach(itsTable,"fieldName");

        } else if (tabName=="MainTable") {

           TableDesc td("MainTable","1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string>("configDesciptionId",""));
           td.addColumn(ScalarColumnDesc<std::string>("fieldId",""));
           td.addColumn(ScalarColumnDesc<std::string>("time",""));
           td.addColumn(ScalarColumnDesc<std::string>("execBlockId",""));
           td.addColumn(ArrayColumnDesc<std::string>("stateId",""));
           td.addColumn(ScalarColumnDesc<int>("scanNumber",""));
           td.addColumn(ScalarColumnDesc<int>("subscanNumber",""));
           td.addColumn(ScalarColumnDesc<int> ("integrationNumber",""));
           td.addColumn(ArrayColumnDesc<double> ("uvw",""));
           td.addColumn(ArrayColumnDesc<std::string> ("exposure",""));
           td.addColumn(ArrayColumnDesc<std::string> ("timeCentroid",""));
           td.addColumn(ScalarColumnDesc<std::string> ("dataOid",""));
           td.addColumn(ArrayColumnDesc<int>("flagAnt",""));
           td.addColumn(ArrayColumnDesc<int>("flagPol",""));
           td.addColumn(ArrayColumnDesc<int>("flagBaseband",""));
           td.addColumn(ScalarColumnDesc<bool> ("flagRow",""));
           td.addColumn(ScalarColumnDesc<std::string> ("interval",""));
           td.addColumn(ScalarColumnDesc<int> ("subintegrationNumber",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;


           configDescriptionId.attach(itsTable,"configDesciptionId");
           fieldId.attach(itsTable,"fieldId");
           time.attach(itsTable,"time");
           execBlockId.attach(itsTable,"execBlockId");
           stateId.attach(itsTable,"stateId");
           scanNumber.attach(itsTable,"scanNumber");
           subscanNumber.attach(itsTable,"subscanNumber");
           integrationNumber.attach(itsTable,"integrationNumber");
           uvw.attach(itsTable,"uvw");
           exposure.attach(itsTable,"exposure");
           timeCentroid.attach(itsTable,"timeCentroid");
           dataOid.attach(itsTable,"dataOid");
           flagAnt.attach(itsTable,"flagAnt");
           flagPol.attach(itsTable,"flagPol");
           flagBaseband.attach(itsTable,"flagBaseband");
           flagRow.attach(itsTable,"flagRow");
           interval.attach(itsTable,"interval");
           subintegrationNumber.attach(itsTable,"subintegrationNumber");

        } else if (tabName=="AlmaCorrelatorModeTable") {
           
           TableDesc td("AlmaCorrelatorModeTable","1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string>("AlmaCorrelatorModeId",""));
           td.addColumn(ScalarColumnDesc<int>("numBaseband",""));
           td.addColumn(ArrayColumnDesc<int>("basebandIndex",""));
           td.addColumn(ScalarColumnDesc<std::string>("accumMode",""));
           td.addColumn(ArrayColumnDesc<int> ("basebandConfig",""));
           td.addColumn(ScalarColumnDesc<int> ("binMode",""));
           td.addColumn(ScalarColumnDesc<bool>("quantization",""));
           td.addColumn(ScalarColumnDesc<std::string>("windowFunction",""));
           td.addColumn(ArrayColumnDesc<int>("axesOrderArray",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           almaCorrelatorModeId.attach(itsTable,"AlmaCorrelatorModeId");
           numBaseband.attach(itsTable,"numBaseband");
           basebandIndex.attach(itsTable,"basebandIndex");
           accumMode.attach(itsTable,"accumMode");
           basebandConfig.attach(itsTable,"basebandConfig");
           binMode.attach(itsTable,"binMode");
           quantization.attach(itsTable,"quantization");
           windowFunction.attach(itsTable,"windowFunction");
           axesOrderArray.attach(itsTable,"axesOrderArray");

        //
        // Antenna Table Descriptor
        //
        } else if (tabName=="AntennaTable") {

           TableDesc td("Antenna","1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string>("antennaId",""));
           td.addColumn(ScalarColumnDesc<std::string>("stationId",""));
           td.addColumn(ScalarColumnDesc<std::string>("name",""));
           td.addColumn(ScalarColumnDesc<std::string>("type",""));
           td.addColumn(ScalarColumnDesc<double>("xPosition",""));
           td.addColumn(ScalarColumnDesc<double>("yPosition",""));
           td.addColumn(ScalarColumnDesc<double>("zPosition",""));
           td.addColumn(ScalarColumnDesc<std::string>("time",""));
           td.addColumn(ScalarColumnDesc<double>("xOffset",""));
           td.addColumn(ScalarColumnDesc<double>("yOffset",""));
           td.addColumn(ScalarColumnDesc<double>("zOffset",""));
           td.addColumn(ScalarColumnDesc<double>("dishDiameter",""));
           td.addColumn(ScalarColumnDesc<bool>("flagRow",""));
           td.addColumn(ScalarColumnDesc<std::string>("assocAntennaId",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           antennaId.attach(itsTable,"antennaId");
           stationId.attach(itsTable,"stationId");
           name.attach(itsTable,"name");
           type.attach(itsTable,"type");
           xPosition.attach(itsTable,"xPosition");
           yPosition.attach(itsTable,"yPosition");
           zPosition.attach(itsTable,"zPosition");
           time.attach(itsTable,"time");
           xOffset.attach(itsTable,"xOffset");
           yOffset.attach(itsTable,"yOffset");
           zOffset.attach(itsTable,"zOffset");
           dishDiameter.attach(itsTable,"dishDiameter");
           flagRow.attach(itsTable,"flagRow");
           assocAntennaId.attach(itsTable,"assocAntennaId");

        } else if (tabName=="ConfigDescriptionTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string>("configDescriptionId",""));
           //
           //AntennaId, in this table, is described as vector<string>
           //So in this case, I'll change the datatype instead of keeping
           //string
           // 
           td.addColumn(ArrayColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ArrayColumnDesc<std::string> ("dataDescriptionId",""));
           td.addColumn(ArrayColumnDesc<int>    ("feedId",""));
           td.addColumn(ScalarColumnDesc<std::string>("processorId",""));
           td.addColumn(ArrayColumnDesc<std::string> ("switchCycleId",""));
           td.addColumn(ScalarColumnDesc<int>   ("numAntenna",""));
           td.addColumn(ScalarColumnDesc<int>   ("numFeed",""));
           td.addColumn(ArrayColumnDesc<int>    ("numSubBand",""));
           td.addColumn(ScalarColumnDesc<int>   ("correlationMode",""));
           td.addColumn(ScalarColumnDesc<int>   ("atmPhaseCode",""));
           td.addColumn(ArrayColumnDesc<int>    ("phasedArrayList",""));
	   //
           //Certain tags such as flagAnt, have conflicting datatypes.
           //at MainTable, it is declared as vector<int>, here is 
           //vector<bool>. Is this a bug in the ASDM definition
           //
           td.addColumn(ArrayColumnDesc<bool>    ("flagAnt",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;
           
           configDescriptionId.attach(itsTable,"configDescriptionId");
           antennaIdAUX.attach(itsTable,"antennaId");
           dataDescriptionId.attach(itsTable,"dataDescriptionId");
           feedId.attach(itsTable,"feedId");
           processorId.attach(itsTable,"processorId");
           switchCycleId.attach(itsTable,"switchCycleId");
           numAntenna.attach(itsTable,"numAntenna");
           numFeed.attach(itsTable,"numFeed");
           numSubBand.attach(itsTable,"numSubBand");
           correlationMode.attach(itsTable,"correlationMode");
           atmPhaseCode.attach(itsTable,"atmPhaseCode");
           phasedArrayList.attach(itsTable,"phasedArrayList");
           flagAntAUX.attach(itsTable,"flagAnt");
        
        } 
          //
	  // Now DataDescription Table 
          else if (tabName=="DataDescriptionTable") {
           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string>("dataDescriptionId",""));
           td.addColumn(ScalarColumnDesc<std::string>("polOrHoloId",""));
           td.addColumn(ScalarColumnDesc<std::string>("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<bool>  ("flagRow",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           dataDescriptionIdDDT.attach(itsTable,"dataDescriptionId");
           polOrHoloId.attach(itsTable,"polOrHoloId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           flagRow.attach(itsTable,"flagRow");
        }
	   //
	   //ExecBlock Table
	   //

          else if (tabName=="ExecBlockTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("execBlockId",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("antennaId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("telescopeName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("configName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numAntenna",""));
           td.addColumn(ScalarColumnDesc<double> ("baseRangeMin",""));
           td.addColumn(ScalarColumnDesc<double> ("baseRangeMax",""));
           td.addColumn(ScalarColumnDesc<double> ("baseRangeMinor",""));
           td.addColumn(ScalarColumnDesc<double> ("baseRangeMajor",""));
           td.addColumn(ScalarColumnDesc<double> ("basePa",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<std::string> ("observerName",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("observingLog",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("schedulerMode",""));
           td.addColumn(ScalarColumnDesc<std::string> ("projectId",""));
           td.addColumn(ScalarColumnDesc<double> ("siteLongitude",""));
           td.addColumn(ScalarColumnDesc<double> ("siteLatitude",""));
           td.addColumn(ScalarColumnDesc<double> ("siteAltitude",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));
           td.addColumn(ScalarColumnDesc<std::string> ("execBlockUID",""));
           td.addColumn(ScalarColumnDesc<bool>   ("aborted",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           execBlockId.attach(itsTable,"execBlockId");
           antennaIdAUX.attach(itsTable,"antennaId");
           telescopeName.attach(itsTable,"telescopeName");
           configName.attach(itsTable,"configName");
           numAntenna.attach(itsTable,"numAntenna");
           baseRangeMin.attach(itsTable,"baseRangeMin");
           baseRangeMax.attach(itsTable,"baseRangeMax");
           baseRangeMinor.attach(itsTable,"baseRangeMinor");
           baseRangeMajor.attach(itsTable,"baseRangeMajor");
           basePa.attach(itsTable,"basePa");
           timeInterval.attach(itsTable,"timeInterval");
           observerName.attach(itsTable,"observerName");
           observingLog.attach(itsTable,"observingLog");
           schedulerMode.attach(itsTable,"schedulerMode");
           projectId.attach(itsTable,"projectId");
           siteLongitude.attach(itsTable,"siteLongitude");
           siteLatitude.attach(itsTable,"siteLatitude");
           siteAltitude.attach(itsTable,"siteAltitude");
           execBlockUID.attach(itsTable,"execBlockUID");
           flagRow.attach(itsTable,"flagRow");
           aborted.attach(itsTable,"aborted");
        }
           //
           //Feed Tables
           //

          else if (tabName=="FeedTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<int>    ("feedId",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ArrayColumnDesc<int>     ("receiverId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ArrayColumnDesc<double>  ("beamOffset",""));
           td.addColumn(ArrayColumnDesc<double>  ("focusReference",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
           td.addColumn(ArrayColumnDesc<Complex> ("polResponse",""));
           td.addColumn(ArrayColumnDesc<double>  ("receptorAngle",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("beamId",""));
           td.addColumn(ScalarColumnDesc<int>    ("feedNum",""));
           td.addColumn(ScalarColumnDesc<float>  ("illumOffset",""));
           td.addColumn(ScalarColumnDesc<float>  ("illumOffsetPa",""));
           td.addColumn(ScalarColumnDesc<double> ("xPosition",""));
           td.addColumn(ScalarColumnDesc<double> ("yPosition",""));
           td.addColumn(ScalarColumnDesc<double> ("zPosition",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           feedIdFT.attach(itsTable,"feedId");
           timeInterval.attach(itsTable,"timeInterval");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           antennaId.attach(itsTable,"antennaId");
           receiverId.attach(itsTable,"receiverId");
           numReceptors.attach(itsTable,"numReceptors");
           beamOffset.attach(itsTable,"beamOffset");
           focusReference.attach(itsTable,"focusReference");
           polarizationType.attach(itsTable,"polarizationType");
           polResponse.attach(itsTable,"polResponse");
           receptorAngle.attach(itsTable,"receptorAngle");
           beamId.attach(itsTable,"beamId");
           feedNum.attach(itsTable,"feedNum");
           illumOffset.attach(itsTable,"illumOffset");
           illumOffsetPa.attach(itsTable,"illumOffsetPa");
           xPosition.attach(itsTable,"xPosition");
           yPosition.attach(itsTable,"yPosition");
           zPosition.attach(itsTable,"zPosition");
        }
	  //
	  //Field Table
	  //
          else if (tabName=="FieldTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("fieldId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("fieldName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("code",""));
           td.addColumn(ScalarColumnDesc<std::string> ("time",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPoly",""));
           td.addColumn(ArrayColumnDesc<double>  ("delayDir",""));
           td.addColumn(ArrayColumnDesc<double>  ("phaseDir",""));
           td.addColumn(ArrayColumnDesc<double>  ("referenceDir",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("assocFieldId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("ephemerisId",""));
           td.addColumn(ScalarColumnDesc<int>    ("sourceId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("assocNature",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           fieldId.attach(itsTable,"fieldId");
           fieldNameAUX.attach(itsTable,"fieldName");
           code.attach(itsTable,"code");
           time.attach(itsTable,"time");
           numPoly.attach(itsTable,"numPoly");
           delayDir.attach(itsTable,"delayDir");
           phaseDir.attach(itsTable,"phaseDir");
           referenceDir.attach(itsTable,"referenceDir");
           flagRow.attach(itsTable,"flagRow");
           assocFieldId.attach(itsTable,"assocFieldId");
           ephemerisId.attach(itsTable,"ephemerisId");
           sourceId.attach(itsTable,"sourceId");
           assocNature.attach(itsTable,"assocNature");
         }
          //
	  //Polarization Table
	  //
          else if (tabName=="PolarizationTable") {
           
           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("polarizationId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numCorr",""));
           td.addColumn(ArrayColumnDesc<int>     ("corrType",""));
           td.addColumn(ArrayColumnDesc<int>     ("corrProduct",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           polarizationId.attach(itsTable,"polarizationId");
           numCorr.attach(itsTable,"numCorr");
           corrType.attach(itsTable,"corrType");
           corrProduct.attach(itsTable,"corrProduct");
           flagRow.attach(itsTable,"flagRow");
         }
	   //
	   //Processor Table
	   //

          else if (tabName=="ProcessorTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("processorId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("almaCorrelatorModeId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("type",""));
           td.addColumn(ScalarColumnDesc<std::string> ("subType",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           processorId.attach(itsTable,"processorId");
           almaCorrelatorModeId.attach(itsTable,"almaCorrelatorModeId");
           type.attach(itsTable,"type");
           subType.attach(itsTable,"subType");
           flagRow.attach(itsTable,"flagRow");
         }
          //
          //Receiver Table
          //
          else if (tabName=="ReceiverTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<int>    ("receiverId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("numLo",""));
           td.addColumn(ScalarColumnDesc<std::string> ("name",""));
           td.addColumn(ScalarColumnDesc<std::string> ("frequencyBand",""));
           td.addColumn(ArrayColumnDesc<double>  ("freqLo",""));
           td.addColumn(ScalarColumnDesc<double> ("stability",""));
           td.addColumn(ArrayColumnDesc<int>     ("sidebandLo",""));
           td.addColumn(ScalarColumnDesc<double> ("tDewar",""));
           td.addColumn(ScalarColumnDesc<std::string> ("stabilityDuration",""));
           td.addColumn(ScalarColumnDesc<std::string> ("dewarName",""));
           td.addColumn(ScalarColumnDesc<bool>   ("stabilityflag",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           receiverIdAUX.attach(itsTable,"receiverId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           numLo.attach(itsTable,"numLo");
           name.attach(itsTable,"name");
           frequencyBand.attach(itsTable,"frequencyBand");
           freqLo.attach(itsTable,"freqLo");
           stability.attach(itsTable,"stability");
           sidebandLo.attach(itsTable,"sidebandLo");
           tDewar.attach(itsTable,"tDewar");
           stabilityDuration.attach(itsTable,"stabilityDuration");
           dewarName.attach(itsTable,"dewarName");
           stabilityflag.attach(itsTable,"stabilityflag");
         }
	//
	//SBSummary Table
	//
	
	 else if (tabName=="SBSummaryTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("sbId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("projectId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("obsUnitSetId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("sbIntent",""));
           td.addColumn(ScalarColumnDesc<std::string> ("sbType",""));
           td.addColumn(ScalarColumnDesc<std::string> ("sbDuration",""));
           td.addColumn(ScalarColumnDesc<int>    ("numScan",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("scanIntent",""));
           td.addColumn(ScalarColumnDesc<int>    ("numberRepeats",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("weatherConstraint",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("scienceGoal",""));
           td.addColumn(ScalarColumnDesc<double> ("raCenter",""));
           td.addColumn(ScalarColumnDesc<double> ("decCenter",""));
           td.addColumn(ScalarColumnDesc<double> ("frequency",""));
           td.addColumn(ScalarColumnDesc<std::string> ("frequencyBand",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("observingMode",""));
 
           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           sbId.attach(itsTable,"sbId");
           projectId.attach(itsTable,"projectId");
           obsUnitSetId.attach(itsTable,"obsUnitSetId");
           sbIntent.attach(itsTable,"sbIntent");
           sbType.attach(itsTable,"sbType");
           sbDuration.attach(itsTable,"sbDuration");
           numScan.attach(itsTable,"numScan");
           scanIntent.attach(itsTable,"scanIntent");
           numberRepeats.attach(itsTable,"numberRepeats");
           weatherConstraint.attach(itsTable,"weatherConstraint");
           scienceGoal.attach(itsTable,"scienceGoal");
           raCenter.attach(itsTable,"raCenter");
           decCenter.attach(itsTable,"decCenter");
           frequency.attach(itsTable,"frequency");
           frequencyBand.attach(itsTable,"frequencyBand");
           observingMode.attach(itsTable,"observingMode");
          }
        //
        //Source Table
        //

         else if (tabName=="SourceTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<int>    ("sourceId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("numLines",""));
           td.addColumn(ScalarColumnDesc<std::string> ("sourceName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("code",""));
           td.addColumn(ArrayColumnDesc<double>  ("direction",""));
           td.addColumn(ArrayColumnDesc<double>  ("properMotion",""));
           td.addColumn(ScalarColumnDesc<int>    ("sourceParameterId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("catalog",""));
           td.addColumn(ScalarColumnDesc<int>    ("calibrationGroup",""));
           td.addColumn(ArrayColumnDesc<double>  ("position",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("transition",""));
           td.addColumn(ArrayColumnDesc<double>  ("restFrequency",""));
           td.addColumn(ArrayColumnDesc<double>  ("sysVel",""));
           td.addColumn(ScalarColumnDesc<std::string> ("sourceModel",""));
           td.addColumn(ScalarColumnDesc<double> ("deltaVel",""));
           td.addColumn(ArrayColumnDesc<double>  ("rangeVel",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           sourceId.attach(itsTable,"sourceId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           numLines.attach(itsTable,"numLines");
           sourceName.attach(itsTable,"sourceName");
           code.attach(itsTable,"code");
           direction.attach(itsTable,"direction");
           properMotion.attach(itsTable,"properMotion");
           sourceParameterId.attach(itsTable,"sourceParameterId");
           catalog.attach(itsTable,"catalog");
           calibrationGroup.attach(itsTable,"calibrationGroup");
           position.attach(itsTable,"position");
           transition.attach(itsTable,"transition");
           restFrequency.attach(itsTable,"restFrequency");
           sysVel.attach(itsTable,"sysVel");
           sourceModel.attach(itsTable,"sourceModel");
           deltaVel.attach(itsTable,"deltaVel");
           rangeVel.attach(itsTable,"rangeVel");
         }
        //
        //SpectralWindow Table
        //

         else if (tabName=="SpectralWindowTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numChan",""));
           td.addColumn(ScalarColumnDesc<double> ("refFreq",""));
           td.addColumn(ArrayColumnDesc<double>  ("chanFreq",""));
           td.addColumn(ArrayColumnDesc<double>  ("chanWidth",""));
           td.addColumn(ArrayColumnDesc<double>  ("effectiveBw",""));
           td.addColumn(ArrayColumnDesc<double>  ("resolution",""));
           td.addColumn(ScalarColumnDesc<double> ("totBandwidth",""));
           td.addColumn(ScalarColumnDesc<int>    ("netSideband",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("assocSpectralWindowId",""));
           td.addColumn(ScalarColumnDesc<int>    ("dopplerId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("name",""));
           td.addColumn(ScalarColumnDesc<int>    ("measFreqRef",""));
           td.addColumn(ScalarColumnDesc<int>    ("bbcNo",""));
           td.addColumn(ScalarColumnDesc<int>    ("bbcSideband",""));
           td.addColumn(ScalarColumnDesc<int>    ("ifConvChain",""));
           td.addColumn(ScalarColumnDesc<int>    ("freqGroup",""));
           td.addColumn(ScalarColumnDesc<std::string> ("freqGroupName",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("assocNature",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           spectralWindowId.attach(itsTable,"spectralWindowId");
           numChan.attach(itsTable,"numChan");
           refFreq.attach(itsTable,"refFreq");
           chanFreq.attach(itsTable,"chanFreq");
           chanWidth.attach(itsTable,"chanWidth");
           effectiveBw.attach(itsTable,"effectiveBw");
           resolution.attach(itsTable,"resolution");
           totBandwidth.attach(itsTable,"totBandwidth");
           netSideband.attach(itsTable,"netSideband");
           flagRow.attach(itsTable,"flagRow");
           assocSpectralWindowId.attach(itsTable,"assocSpectralWindowId");
           dopplerId.attach(itsTable,"dopplerId");
           name.attach(itsTable,"name");
           measFreqRef.attach(itsTable,"measFreqRef");
           bbcNo.attach(itsTable,"bbcNo");
           bbcSideband.attach(itsTable,"bbcSideband");
           ifConvChain.attach(itsTable,"ifConvChain");
           freqGroup.attach(itsTable,"freqGroup");
           freqGroupName.attach(itsTable,"freqGroupName");
           assocNatureAUX.attach(itsTable,"assocNature");
         }
        //
        //State Table
        //

         else if (tabName=="StateTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("stateId",""));
           td.addColumn(ScalarColumnDesc<bool>   ("sig",""));
           td.addColumn(ScalarColumnDesc<bool>   ("ref",""));
           td.addColumn(ScalarColumnDesc<int>    ("calloadNum",""));
           td.addColumn(ScalarColumnDesc<std::string> ("obsMode",""));
           td.addColumn(ScalarColumnDesc<std::string> ("obsIntent",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));
           td.addColumn(ScalarColumnDesc<float>  ("weight",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           stateIdAUX.attach(itsTable,"stateId");
           sig.attach(itsTable,"sig");
           ref.attach(itsTable,"ref");
           calloadNum.attach(itsTable,"calloadNum");
           obsMode.attach(itsTable,"obsMode");
           obsIntent.attach(itsTable,"obsIntent");
           flagRow.attach(itsTable,"flagRow");
           weight.attach(itsTable,"weight");

         }
        //
        //Station Table
        //

         else if (tabName=="StationTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("stationId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("name",""));
           td.addColumn(ArrayColumnDesc<double>  ("position",""));
           td.addColumn(ScalarColumnDesc<std::string> ("type",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           stationId.attach(itsTable,"stationId");
           name.attach(itsTable,"name");
           position.attach(itsTable,"position");
           type.attach(itsTable,"type");

         }
        //
        //Subscan Table
        //

         else if (tabName=="SubscanTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("execBlockId",""));
           td.addColumn(ScalarColumnDesc<int>    ("scanNumber",""));
           td.addColumn(ScalarColumnDesc<int>    ("subscanNumber",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("subscanIntent",""));
           td.addColumn(ScalarColumnDesc<int>    ("numberIntegration",""));
           td.addColumn(ArrayColumnDesc<int>     ("numberSubintegration",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));
           td.addColumn(ScalarColumnDesc<std::string> ("fieldName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("subscanMode",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           execBlockId.attach(itsTable,"execBlockId");
           scanNumber.attach(itsTable,"scanNumber");
           subscanNumber.attach(itsTable,"subscanNumber");
           startTime.attach(itsTable,"startTime");
           endTime.attach(itsTable,"endTime");
           subscanIntent.attach(itsTable,"subscanIntent");
           numberIntegration.attach(itsTable,"numberIntegration");
           numberSubintegration.attach(itsTable,"numberSubintegration");
           flagRow.attach(itsTable,"flagRow");
           fieldNameAUX.attach(itsTable,"fieldName");
           subscanMode.attach(itsTable,"subscanMode");
         }
        //
        //SwitchCycle Table
        //

         else if (tabName=="SwitchCycleTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("switchCycleId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numStep",""));
           td.addColumn(ArrayColumnDesc<double>   ("weightArray",""));
           td.addColumn(ArrayColumnDesc<double>  ("offsetArray",""));
           td.addColumn(ArrayColumnDesc<double>  ("freqOffsetArray",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           switchCycleIdAUX.attach(itsTable,"switchCycleId");
           numStep.attach(itsTable,"numStep");
           weightArray.attach(itsTable,"weightArray");
           offsetArray.attach(itsTable,"offsetArray");
           freqOffsetArray.attach(itsTable,"freqOffsetArray");
        }
	//
	//CalCurve Table
	//

         else if (tabName=="CalCurveTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPoly",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("typeCurve",""));
           td.addColumn(ArrayColumnDesc<double>  ("curve",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
           td.addColumn(ScalarColumnDesc<std::string> ("refAntennaName",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeOrigin",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numReceptors.attach(itsTable,"numReceptors");
           numPoly.attach(itsTable,"numPoly");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           typeCurve.attach(itsTable,"typeCurve");
           curve.attach(itsTable,"curve");
           frequencyRange.attach(itsTable,"frequencyRange");
           refAntennaName.attach(itsTable,"refAntennaName");
           polarizationType.attach(itsTable,"polarizationType");
           receiverBand.attach(itsTable,"receiverBand");
           timeOrigin.attach(itsTable,"timeOrigin");

         }
	//
	//CalData Table
	//

         else if (tabName=="CalDataTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numScan",""));
           td.addColumn(ArrayColumnDesc<int>     ("scanSet",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calType",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startTimeObserved",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endTimeObserved",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calDataType",""));
           td.addColumn(ScalarColumnDesc<int>    ("frequencyGroup",""));
           td.addColumn(ScalarColumnDesc<std::string> ("freqGroupName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("fieldName",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("fieldCode",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("sourceName",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("sourceCode",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("scanIntent",""));
           td.addColumn(ScalarColumnDesc<std::string> ("assocCalDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("assocCalNature",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           numScan.attach(itsTable,"numScan");
           scanSet.attach(itsTable,"scanSet");
           calType.attach(itsTable,"calType");
           startTimeObserved.attach(itsTable,"startTimeObserved");
           endTimeObserved.attach(itsTable,"endTimeObserved");
           calDataType.attach(itsTable,"calDataType");
           frequencyGroup.attach(itsTable,"frequencyGroup");
           freqGroupName.attach(itsTable,"freqGroupName");
           fieldNameAUX.attach(itsTable,"fieldName");
           fieldCode.attach(itsTable,"fieldCode");
           sourceNameAUX.attach(itsTable,"sourceName");
           sourceCode.attach(itsTable,"sourceCode");
           scanIntent.attach(itsTable,"scanIntent");
           assocCalDataId.attach(itsTable,"assocCalDataId");
           assocCalNature.attach(itsTable,"assocCalNature");
         }

	//
	//CalPhase Table
	//
         else if (tabName=="CalPhaseTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("basebandName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ScalarColumnDesc<int>    ("numBaseline",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("antennaNames",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
           td.addColumn(ArrayColumnDesc<double>  ("decorrelationFactor",""));
           td.addColumn(ArrayColumnDesc<double>  ("uncorrPhaseRms",""));
           td.addColumn(ArrayColumnDesc<double>  ("corrPhaseRms",""));
           td.addColumn(ArrayColumnDesc<double>  ("statPhaseRms",""));
           td.addColumn(ArrayColumnDesc<bool>    ("corrValidity",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           basebandName.attach(itsTable,"basebandName");
           numReceptors.attach(itsTable,"numReceptors");
           numBaseline.attach(itsTable,"numBaseline");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           frequencyRange.attach(itsTable,"frequencyRange");
           antennaNames.attach(itsTable,"antennaNames");
           polarizationType.attach(itsTable,"polarizationType");
           decorrelationFactor.attach(itsTable,"decorrelationFactor");
           uncorrPhaseRms.attach(itsTable,"uncorrPhaseRms");
           corrPhaseRms.attach(itsTable,"corrPhaseRms");
           statPhaseRms.attach(itsTable,"statPhaseRms");
           corrValidity.attach(itsTable,"corrValidity");
         }
	//
	//CalReduction Table
	//
         else if (tabName=="CalReductionTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numApplied",""));
           td.addColumn(ScalarColumnDesc<int>    ("numParam",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeReduced",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("calAppliedArray",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("paramSet",""));
           td.addColumn(ScalarColumnDesc<std::string> ("messages",""));
           td.addColumn(ScalarColumnDesc<std::string> ("software",""));
           td.addColumn(ScalarColumnDesc<std::string> ("softwareVersion",""));
           td.addColumn(ScalarColumnDesc<std::string> ("invalidConditions",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calReductionId.attach(itsTable,"calReductionId");
           numApplied.attach(itsTable,"numApplied");
           numParam.attach(itsTable,"numParam");
           timeReduced.attach(itsTable,"timeReduced");
           calAppliedArray.attach(itsTable,"calAppliedArray");
           paramSet.attach(itsTable,"paramSet");
           messages.attach(itsTable,"messages");
           software.attach(itsTable,"software");
           softwareVersion.attach(itsTable,"softwareVersion");
           invalidConditions.attach(itsTable,"invalidConditions");

         } 
        //
        //CalSeeing Table
        //
         else if (tabName=="CalSeeingTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numBaseLength",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
           td.addColumn(ArrayColumnDesc<double>  ("baseLength",""));
           td.addColumn(ArrayColumnDesc<double>  ("uncorrPhaseRms",""));
           td.addColumn(ArrayColumnDesc<double>  ("corrPhaseRms",""));
           td.addColumn(ScalarColumnDesc<double> ("seeing",""));
           td.addColumn(ScalarColumnDesc<double> ("seeingFrequency",""));
           td.addColumn(ScalarColumnDesc<double> ("seeingFreqBandwidth",""));
           td.addColumn(ScalarColumnDesc<double> ("exponent",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           numBaseLength.attach(itsTable,"numBaseLength");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           frequencyRange.attach(itsTable,"frequencyRange");
           baseLength.attach(itsTable,"baseLength");
           corrPhaseRms.attach(itsTable,"corrPhaseRms");
           uncorrPhaseRms.attach(itsTable,"uncorrPhaseRms");
           seeing.attach(itsTable,"seeing");
           seeingFrequency.attach(itsTable,"seeingFrequency");
           seeingFreqBandwidth.attach(itsTable,"seeingFreqBandwidth");
           exponent.attach(itsTable,"exponent");
         } 
        //
        //CalSeeing Table
        //
         else if (tabName=="BeamTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("beamId",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;
           
           beamId.attach(itsTable,"beamId");
          }
        //
        //CalAtmosphere Table
        //
         else if (tabName=="CalAtmosphereTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ScalarColumnDesc<int>    ("numFreq",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencySpectrum",""));
           td.addColumn(ScalarColumnDesc<std::string> ("syscalType",""));
           td.addColumn(ArrayColumnDesc<double>  ("tSysSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tRecSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tAtmSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tauSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("sbGainSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("forwardEffSpectrum",""));
           td.addColumn(ScalarColumnDesc<double> ("groundPressure",""));
           td.addColumn(ScalarColumnDesc<double> ("groundTemperature",""));
           td.addColumn(ScalarColumnDesc<double> ("groundRelHumidity",""));
           td.addColumn(ScalarColumnDesc<std::string> ("subType",""));
           td.addColumn(ArrayColumnDesc<double>  ("tSys",""));
           td.addColumn(ArrayColumnDesc<double>  ("tRec",""));
           td.addColumn(ArrayColumnDesc<double>  ("tAtm",""));
           td.addColumn(ArrayColumnDesc<double>  ("sbGain",""));
           td.addColumn(ArrayColumnDesc<double>  ("water",""));
           td.addColumn(ArrayColumnDesc<double>  ("forwardEfficiency",""));
           td.addColumn(ArrayColumnDesc<double>  ("tau",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numReceptors.attach(itsTable,"numReceptors");
           numFreq.attach(itsTable,"numFreq");
           endValidTime.attach(itsTable,"endValidTime");
           startValidTime.attach(itsTable,"startValidTime");
           polarizationType.attach(itsTable,"polarizationType");
           frequencyRange.attach(itsTable,"frequencyRange");
           frequencySpectrum.attach(itsTable,"frequencySpectrum");
           syscalType.attach(itsTable,"syscalType");
           tSysSpectrum.attach(itsTable,"tSysSpectrum");
           tRecSpectrum.attach(itsTable,"tRecSpectrum");
           tAtmSpectrum.attach(itsTable,"tAtmSpectrum");
           tauSpectrum.attach(itsTable,"tauSpectrum");
           sbGainSpectrum.attach(itsTable,"sbGainSpectrum");
           forwardEffSpectrum.attach(itsTable,"forwardEffSpectrum");
           groundPressure.attach(itsTable,"groundPressure");
           groundTemperature.attach(itsTable,"groundTemperature");
           groundRelHumidity.attach(itsTable,"groundRelHumidity");
           subType.attach(itsTable,"subType");
           tSys.attach(itsTable,"tSys");
           tRec.attach(itsTable,"tRec");
           tAtm.attach(itsTable,"tAtm");
           sbGain.attach(itsTable,"sbGain");
           water.attach(itsTable,"water");
           forwardEfficiency.attach(itsTable,"forwardEfficiency");
           tau.attach(itsTable,"tau");
          }
        //
        //CalAmpli Table
        //
         else if (tabName=="CalAmpliTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
           td.addColumn(ArrayColumnDesc<double>  ("apertureEfficiencyError",""));
           td.addColumn(ArrayColumnDesc<double>  ("uncorrectedApertureEfficiency",""));
           td.addColumn(ArrayColumnDesc<double>  ("correctedApertureEfficiency",""));
           td.addColumn(ArrayColumnDesc<bool>    ("correctionValidity",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numReceptors.attach(itsTable,"numReceptors");
           numFreq.attach(itsTable,"numFreq");
           endValidTime.attach(itsTable,"endValidTime");
           startValidTime.attach(itsTable,"startValidTime");
           polarizationType.attach(itsTable,"polarizationType");
           frequencyRange.attach(itsTable,"frequencyRange");
           apertureEfficiencyError.attach(itsTable,"apertureEfficiencyError");
           uncorrectedApertureEfficiency.attach(itsTable,"uncorrectedApertureEfficiency");
           correctedApertureEfficiency.attach(itsTable,"correctedApertureEfficiency");
           correctionValidity.attach(itsTable,"correctionValidity");
         }
        //
        //CalBandpass Table
        //
         else if (tabName=="CalBandpassTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("basebandName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
           td.addColumn(ArrayColumnDesc<double>  ("freqLimits",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPhasePoly",""));
           td.addColumn(ScalarColumnDesc<int>    ("numAmpliPoly",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));
           td.addColumn(ScalarColumnDesc<std::string> ("refAntennaName",""));
           td.addColumn(ArrayColumnDesc<double>  ("phaseCurve",""));
           td.addColumn(ArrayColumnDesc<double>  ("ampliCurve",""));
      
           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           basebandName.attach(itsTable,"basebandName");
           endValidTime.attach(itsTable,"endValidTime");
           startValidTime.attach(itsTable,"startValidTime");
           polarizationType.attach(itsTable,"polarizationType");
           freqLimits.attach(itsTable,"freqLimits");
           numReceptors.attach(itsTable,"numReceptors");
           numPhasePoly.attach(itsTable,"numPhasePoly");
           numAmpliPoly.attach(itsTable,"numAmpliPoly");
           receiverBand.attach(itsTable,"receiverBand");
           refAntennaName.attach(itsTable,"refAntennaName");
           phaseCurve.attach(itsTable,"phaseCurve");
           ampliCurve.attach(itsTable,"ampliCurve");
         }
        //
        //AlmaRadiometer Table
        //
         else if (tabName=="AlmaRadiometerTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("modeId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numBand",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           modeId.attach(itsTable,"modeId");
           numBand.attach(itsTable,"numBand");
         }
        //
        //CalDelay Table
        //
         else if (tabName=="CalDelayTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("basebandName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("delayOffset",""));
           td.addColumn(ArrayColumnDesc<double>  ("delayError",""));
           td.addColumn(ScalarColumnDesc<double> ("crossDelayOffset",""));
           td.addColumn(ScalarColumnDesc<double> ("crossDelayOffsetError",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));
           td.addColumn(ScalarColumnDesc<std::string> ("refAntennaName",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           basebandName.attach(itsTable,"basebandName");
           numReceptors.attach(itsTable,"numReceptors");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           delayOffset.attach(itsTable,"delayOffset");
           delayError.attach(itsTable,"delayError");
           crossDelayOffset.attach(itsTable,"crossDelayOffset");
           crossDelayOffsetError.attach(itsTable,"crossDelayOffsetError");
           receiverBand.attach(itsTable,"receiverBand");
           refAntennaName.attach(itsTable,"refAntennaName");
           polarizationType.attach(itsTable,"polarizationType");
         }
        //
        //CalDevice Table
        //
         else if (tabName=="CalDeviceTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<int>    ("feedId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("numCalload",""));
           td.addColumn(ArrayColumnDesc<double>  ("noiseCal",""));
           td.addColumn(ArrayColumnDesc<double>  ("temperatureLoad",""));
           td.addColumn(ArrayColumnDesc<double>  ("calEff",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           antennaId.attach(itsTable,"antennaId");
           feedId.attach(itsTable,"feedId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           numCalload.attach(itsTable,"numCalload");
           noiseCal.attach(itsTable,"noiseCal");
           temperatureLoad.attach(itsTable,"temperatureLoad");
           calEff.attach(itsTable,"calEff");
         }
        //
        //CalFlux Table
        //
         else if (tabName=="CalFluxTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("sourceName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numFreq",""));
           td.addColumn(ScalarColumnDesc<int>    ("numStokes",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<int>     ("Stokes",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequency",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyWidth",""));
           td.addColumn(ArrayColumnDesc<double>  ("flux",""));
           td.addColumn(ArrayColumnDesc<double>  ("fluxError",""));
           td.addColumn(ScalarColumnDesc<std::string> ("fluxMethod",""));
           td.addColumn(ArrayColumnDesc<double>  ("size",""));
           td.addColumn(ArrayColumnDesc<double>  ("sizeError",""));
           td.addColumn(ArrayColumnDesc<double>  ("PA",""));
           td.addColumn(ArrayColumnDesc<double>  ("PAError",""));
           td.addColumn(ArrayColumnDesc<double>  ("direction",""));
   
           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           sourceName.attach(itsTable,"sourceName");
           numFreq.attach(itsTable,"numFreq");
           numStokes.attach(itsTable,"numStokes");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           Stokes.attach(itsTable,"Stokes");
           frequencyAUX.attach(itsTable,"frequency");
           frequencyWidth.attach(itsTable,"frequencyWidth");
           flux.attach(itsTable,"flux");
           fluxError.attach(itsTable,"fluxError");
           fluxMethod.attach(itsTable,"fluxMethod");
           size.attach(itsTable,"size");
           sizeError.attach(itsTable,"sizeError");
           PA.attach(itsTable,"PA");
           PAError.attach(itsTable,"PAError");
           direction.attach(itsTable,"direction");
         }
        //
        //CalFocus Table
        //
         else if (tabName=="CalFocusTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("offset",""));
           td.addColumn(ArrayColumnDesc<double>  ("error",""));
           td.addColumn(ScalarColumnDesc<std::string> ("method",""));
           td.addColumn(ArrayColumnDesc<double>  ("pointingDirection",""));
           td.addColumn(ArrayColumnDesc<bool>    ("wasFixed",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           frequencyRange.attach(itsTable,"frequencyRange");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           offset.attach(itsTable,"offset");
           error.attach(itsTable,"error");
           method.attach(itsTable,"method");
           pointingDirection.attach(itsTable,"pointingDirection");
           wasFixed.attach(itsTable,"wasFixed");
           receiverBand.attach(itsTable,"receiverBand");
         }
        //
        //CalFocusModel Table
        //
         else if (tabName=="CalFocusModelTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numCoeff",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("focusRMS",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("coeffName",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("coeffFormula",""));
           td.addColumn(ArrayColumnDesc<double>  ("coeffValue",""));
           td.addColumn(ArrayColumnDesc<double>  ("coeffError",""));
           td.addColumn(ArrayColumnDesc<bool>    ("coeffFixed",""));
           td.addColumn(ScalarColumnDesc<std::string> ("focusModel",""));
           td.addColumn(ScalarColumnDesc<int>    ("numSourceObs",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numCoeff.attach(itsTable,"numCoeff");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           focusRMS.attach(itsTable,"focusRMS");
           coeffName.attach(itsTable,"coeffName");
           coeffFormula.attach(itsTable,"coeffFormula");
           coeffValue.attach(itsTable,"coeffValue");
           coeffError.attach(itsTable,"coeffError");
           coeffFixed.attach(itsTable,"coeffFixed");
           focusModel.attach(itsTable,"focusModel");
           numSourceObs.attach(itsTable,"numSourceObs");
           receiverBand.attach(itsTable,"receiverBand");
         }
        //
        //CalGain Table
        //
         else if (tabName=="CalGainTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("gain",""));
           td.addColumn(ArrayColumnDesc<bool>    ("gainValid",""));
           td.addColumn(ArrayColumnDesc<double>  ("fit",""));
           td.addColumn(ArrayColumnDesc<double>  ("fitWeight",""));
           td.addColumn(ScalarColumnDesc<bool>   ("totalGainValid",""));
           td.addColumn(ScalarColumnDesc<double> ("totalFit",""));
           td.addColumn(ScalarColumnDesc<double> ("totalFitWeight",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           gain.attach(itsTable,"gain");
           gainValid.attach(itsTable,"gainValid");
           fit.attach(itsTable,"fit");
           fitWeight.attach(itsTable,"fitWeight");
           totalGainValid.attach(itsTable,"totalGainValid");
           totalFit.attach(itsTable,"totalFit");
           totalFitWeight.attach(itsTable,"totalFitWeight");
         }
        //
        //CalHolography Table
        //
         else if (tabName=="CalHolographyTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numScrew",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("focusPosition",""));
           td.addColumn(ScalarColumnDesc<double> ("rawRms",""));
           td.addColumn(ScalarColumnDesc<double> ("weightedRms",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("screwName",""));
           td.addColumn(ArrayColumnDesc<double>  ("screwMotion",""));
           td.addColumn(ArrayColumnDesc<double>  ("screwMotionError",""));
           td.addColumn(ScalarColumnDesc<int>    ("panelModes",""));
           td.addColumn(ScalarColumnDesc<double> ("frequency",""));
           td.addColumn(ScalarColumnDesc<std::string> ("beamMapUID",""));
           td.addColumn(ScalarColumnDesc<std::string> ("surfaceMapUID",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
 
           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numScrew.attach(itsTable,"numScrew");
           numReceptors.attach(itsTable,"numReceptors");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           focusPosition.attach(itsTable,"focusPosition");
           rawRms.attach(itsTable,"rawRms");
           weightedRms.attach(itsTable,"weightedRms");
           screwName.attach(itsTable,"screwName");
           screwMotionError.attach(itsTable,"screwMotionError");
           panelModes.attach(itsTable,"panelModes");
           frequency.attach(itsTable,"frequency");
           beamMapUID.attach(itsTable,"beamMapUID");
           surfaceMapUID.attach(itsTable,"surfaceMapUID");
           polarizationType.attach(itsTable,"polarizationType");
         }
        //
        //CalPointing Table
        //
         else if (tabName=="CalPointingTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));
	   td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
	   td.addColumn(ArrayColumnDesc<double>  ("direction",""));
	   td.addColumn(ArrayColumnDesc<double>  ("collOffset",""));
	   td.addColumn(ArrayColumnDesc<double>  ("collError",""));
           td.addColumn(ScalarColumnDesc<std::string> ("pointingMethod",""));
           td.addColumn(ScalarColumnDesc<std::string> ("mode",""));
	   td.addColumn(ArrayColumnDesc<double>  ("beamWidth",""));
	   td.addColumn(ArrayColumnDesc<double>  ("beamWidthError",""));
           td.addColumn(ScalarColumnDesc<double> ("beamPA",""));
           td.addColumn(ScalarColumnDesc<double> ("beamPAError",""));
           td.addColumn(ScalarColumnDesc<double> ("peakIntensity",""));
           td.addColumn(ScalarColumnDesc<double> ("peakIntensityError",""));
   
           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           receiverBand.attach(itsTable,"receiverBand");
           frequencyRange.attach(itsTable,"frequencyRange");
           direction.attach(itsTable,"direction");
           collOffset.attach(itsTable,"collOffset");
           collError.attach(itsTable,"collError");
           pointingMethod.attach(itsTable,"pointingMethod");
           mode.attach(itsTable,"mode");
           beamWidth.attach(itsTable,"beamWidth");
           beamWidthError.attach(itsTable,"beamWidthError");
           beamPA.attach(itsTable,"beamPA");
           beamPAError.attach(itsTable,"beamPAError");
           peakIntensity.attach(itsTable,"peakIntensity");
           peakIntensityError.attach(itsTable,"peakIntensityError");
         }
        //
        //CalPointingModel Table
        //
         else if (tabName=="CalPointingModelTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numObs",""));
           td.addColumn(ScalarColumnDesc<int>    ("numCoeff",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ScalarColumnDesc<int>    ("numFormula",""));
           td.addColumn(ScalarColumnDesc<double> ("azimuthRms",""));
           td.addColumn(ScalarColumnDesc<double> ("elevationRms",""));
           td.addColumn(ScalarColumnDesc<double> ("skyRms",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("coeffName",""));
           td.addColumn(ArrayColumnDesc<double>  ("coeffVal",""));
           td.addColumn(ArrayColumnDesc<double>  ("coeffError",""));
           td.addColumn(ArrayColumnDesc<bool>    ("coeffFixed",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("coeffFormula",""));
           td.addColumn(ScalarColumnDesc<std::string> ("pointingModel",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numObs.attach(itsTable,"numObs");
           numCoeff.attach(itsTable,"numCoeff");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           numFormula.attach(itsTable,"numFormula");
           azimuthRms.attach(itsTable,"azimuthRms");
           elevationRms.attach(itsTable,"elevationRms");
           skyRms.attach(itsTable,"skyRms");
           coeffName.attach(itsTable,"coeffName");
           coeffVal.attach(itsTable,"coeffVal");
           coeffError.attach(itsTable,"coeffError");
           coeffFixed.attach(itsTable,"coeffFixed");
           coeffFormula.attach(itsTable,"coeffFormula");
           pointingModel.attach(itsTable,"pointingModel");
           receiverBand.attach(itsTable,"receiverBand");
         } 

        //
        //CalPosition Table
        //
         else if (tabName=="CalPositionTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numAntenna",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("positionOffset",""));
           td.addColumn(ArrayColumnDesc<double>  ("positionErr",""));
           td.addColumn(ScalarColumnDesc<std::string> ("delayRms",""));
           td.addColumn(ScalarColumnDesc<double> ("phaseRms",""));
           td.addColumn(ScalarColumnDesc<double> ("axesOffset",""));
           td.addColumn(ScalarColumnDesc<bool>   ("axesOffsetFixed",""));
           td.addColumn(ScalarColumnDesc<double> ("axesOffsetErr",""));
           td.addColumn(ScalarColumnDesc<std::string> ("positionMethod",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("refAntennaNames",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numAntenna.attach(itsTable,"numAntenna");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           positionOffset.attach(itsTable,"positionOffset");
           positionErr.attach(itsTable,"positionErr");
           delayRms.attach(itsTable,"delayRms");
           phaseRms.attach(itsTable,"phaseRms");
           axesOffset.attach(itsTable,"axesOffset");
           axesOffsetFixed.attach(itsTable,"axesOffsetFixed");
           axesOffsetErr.attach(itsTable,"axesOffsetErr");
           positionMethod.attach(itsTable,"positionMethod");
           refAntennaNames.attach(itsTable,"refAntennaNames");
         }
        //
        //CalPosition Table
        //
         else if (tabName=="CalPrimaryBeamTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPixelX",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPixelY",""));
           td.addColumn(ScalarColumnDesc<int>    ("numReceptors",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("polarizationType",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyRange",""));
           td.addColumn(ScalarColumnDesc<double> ("refX",""));
           td.addColumn(ScalarColumnDesc<double> ("refY",""));
           td.addColumn(ScalarColumnDesc<double> ("valX",""));
           td.addColumn(ScalarColumnDesc<double> ("valY",""));
           td.addColumn(ScalarColumnDesc<double> ("incX",""));
	   td.addColumn(ScalarColumnDesc<double> ("incY",""));
           td.addColumn(ScalarColumnDesc<std::string> ("receiverBand",""));
           td.addColumn(ArrayColumnDesc<double>  ("amplitude",""));
           td.addColumn(ArrayColumnDesc<double>  ("phase",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numPixelX.attach(itsTable,"numPixelX");
           numPixelY.attach(itsTable,"numPixelY");
           numReceptors.attach(itsTable,"numReceptors");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           frequencyRange.attach(itsTable,"frequencyRange");
           refX.attach(itsTable,"refX");
           refY.attach(itsTable,"refY");
           valX.attach(itsTable,"valX");
           valY.attach(itsTable,"valY");
           incX.attach(itsTable,"incX");
           incY.attach(itsTable,"incY");
           receiverBand.attach(itsTable,"receiverBand");
           amplitude.attach(itsTable,"amplitude");
           phase.attach(itsTable,"phase");
        }
        //
        //CalWVR Table
        //
         else if (tabName=="CalWVRTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("calDataId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calReductionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("antennaName",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPoly",""));
           td.addColumn(ScalarColumnDesc<int>    ("numChan",""));
           td.addColumn(ScalarColumnDesc<std::string> ("startValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("endValidTime",""));
           td.addColumn(ScalarColumnDesc<std::string> ("WVRMethod",""));
           td.addColumn(ArrayColumnDesc<double>  ("freqLimits",""));
           td.addColumn(ArrayColumnDesc<double>  ("pathCoeff",""));
           td.addColumn(ArrayColumnDesc<double>  ("chanFreq",""));
           td.addColumn(ArrayColumnDesc<double>  ("chanWidth",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           calDataId.attach(itsTable,"calDataId");
           calReductionId.attach(itsTable,"calReductionId");
           antennaName.attach(itsTable,"antennaName");
           numPoly.attach(itsTable,"numPoly");
           numChan.attach(itsTable,"numChan");
           startValidTime.attach(itsTable,"startValidTime");
           endValidTime.attach(itsTable,"endValidTime");
           WVRMethod.attach(itsTable,"WVRMethod");
           freqLimits.attach(itsTable,"freqLimits");
           pathCoeff.attach(itsTable,"pathCoeff");
           chanFreq.attach(itsTable,"chanFreq");
           chanWidth.attach(itsTable,"chanWidth");
         }
        //
        //Doppler Table
        //
         else if (tabName=="DopplerTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<int>    ("dopplerId",""));
           td.addColumn(ScalarColumnDesc<int>    ("sourceId",""));
           td.addColumn(ScalarColumnDesc<int>    ("transitionIndex",""));
           td.addColumn(ScalarColumnDesc<double> ("velDef",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           dopplerId.attach(itsTable,"dopplerId");
           sourceId.attach(itsTable,"sourceId");
           transitionIndex.attach(itsTable,"transitionIndex");
           velDef.attach(itsTable,"velDef");
         }
        //
        //Ephemeris Table
        //
         else if (tabName=="EphemerisTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("ephemerisId",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           ephemerisId.attach(itsTable,"ephemerisId");
         }
        //
        //Observation Table
        //
         else if (tabName=="ObservationTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("observationId",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           observationId.attach(itsTable,"observationId");
        }
        //
        //FlagCmd Table
        //
         else if (tabName=="FlagCmdTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<std::string> ("type",""));
           td.addColumn(ScalarColumnDesc<std::string> ("reason",""));
           td.addColumn(ScalarColumnDesc<int>    ("level",""));
           td.addColumn(ScalarColumnDesc<int>    ("severity",""));
           td.addColumn(ScalarColumnDesc<bool>   ("applied",""));
           td.addColumn(ScalarColumnDesc<std::string> ("command",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           timeInterval.attach(itsTable,"timeInterval");
           type.attach(itsTable,"type");
           reason.attach(itsTable,"reason");
           level.attach(itsTable,"level");
           severity.attach(itsTable,"severity");
           applied.attach(itsTable,"applied");
           command.attach(itsTable,"command");
         }
        //
        //FlagCmd Table
        //
         else if (tabName=="FocusTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<int>    ("feedId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<std::string> ("focusModelId",""));
           td.addColumn(ScalarColumnDesc<double> ("xFocusPosition",""));
           td.addColumn(ScalarColumnDesc<double> ("yFocusPosition",""));
           td.addColumn(ScalarColumnDesc<double> ("zFocusPosition",""));
           td.addColumn(ScalarColumnDesc<double> ("focusTracking",""));
           td.addColumn(ScalarColumnDesc<double> ("xFocusOffset",""));
           td.addColumn(ScalarColumnDesc<double> ("yFocusOffset",""));
           td.addColumn(ScalarColumnDesc<double> ("zFocusOffset",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           antennaId.attach(itsTable,"antennaId");
           feedId.attach(itsTable,"feedId");
           timeInterval.attach(itsTable,"timeInterval");
           focusModelId.attach(itsTable,"focusModelId");
           xFocusPosition.attach(itsTable,"xFocusPosition");
           yFocusPosition.attach(itsTable,"yFocusPosition");
           zFocusPosition.attach(itsTable,"zFocusPosition");
           focusTracking.attach(itsTable,"focusTracking");
           xFocusOffset.attach(itsTable,"xFocusOffset");
           yFocusOffset.attach(itsTable,"yFocusOffset");
           zFocusOffset.attach(itsTable,"zFocusOffset");
         }
        //
        //FocusModel Table
        //
         else if (tabName=="FocusModelTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("focusModelId",""));
 

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           focusModelId.attach(itsTable,"focusModelId");
         }
        //
        //FreqOffset Table
        //
         else if (tabName=="FreqOffsetTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<int>    ("feedId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<double> ("offset",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           focusModelId.attach(itsTable,"focusModelId");
           feedId.attach(itsTable,"feedId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           offset.attach(itsTable,"offset");
         }
        //
        //GainTracking Table
        //
         else if (tabName=="GainTrackingTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<int>    ("feedId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<double> ("attenuator",""));
           td.addColumn(ScalarColumnDesc<std::string> ("delayoff1",""));
           td.addColumn(ScalarColumnDesc<std::string> ("delayoff2",""));
           td.addColumn(ScalarColumnDesc<double> ("phaseoff1",""));
           td.addColumn(ScalarColumnDesc<double> ("phaseoff2",""));
           td.addColumn(ScalarColumnDesc<double> ("rateoff1",""));
           td.addColumn(ScalarColumnDesc<double> ("rateoff2",""));
           td.addColumn(ScalarColumnDesc<double> ("samplingLevel",""));
           td.addColumn(ScalarColumnDesc<double> ("phaseRefOffset",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           focusModelId.attach(itsTable,"focusModelId");
           feedId.attach(itsTable,"feedId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           attenuator.attach(itsTable,"attenuator");
           delayoff1.attach(itsTable,"delayoff1");
           delayoff2.attach(itsTable,"delayoff2");
           phaseoff1.attach(itsTable,"phaseoff1");
           phaseoff2.attach(itsTable,"phaseoff2");
           rateoff1.attach(itsTable,"rateoff1");
           rateoff2.attach(itsTable,"rateoff2");
           samplingLevel.attach(itsTable,"samplingLevel");
           phaseRefOffset.attach(itsTable,"phaseRefOffset");
         }
        //
        //History Table
        //
         else if (tabName=="HistoryTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("ExecBlockId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("time",""));
           td.addColumn(ScalarColumnDesc<std::string> ("message",""));
           td.addColumn(ScalarColumnDesc<std::string> ("priority",""));
           td.addColumn(ScalarColumnDesc<std::string> ("origin",""));
           td.addColumn(ScalarColumnDesc<std::string> ("objectId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("application",""));
           td.addColumn(ScalarColumnDesc<std::string> ("cliCommand",""));
           td.addColumn(ScalarColumnDesc<std::string> ("appParms",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           focusModelId.attach(itsTable,"focusModelId");
           feedId.attach(itsTable,"feedId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           offset.attach(itsTable,"offset");
         }
        //
        //Holography Table
        //
         else if (tabName=="HolographyTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("holographyId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numCorr",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("type",""));
           td.addColumn(ScalarColumnDesc<double> ("distance",""));
           td.addColumn(ScalarColumnDesc<double> ("focus",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           holographyId.attach(itsTable,"holographyId");
           numCorr.attach(itsTable,"numCorr");
           type.attach(itsTable,"type");
           distance.attach(itsTable,"distance");
           focus.attach(itsTable,"focus");
           flagRow.attach(itsTable,"flagRow");
         }
        //
        //Pointing Table
        //
         else if (tabName=="PointingTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("pointingModelId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPoly",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeOrigin",""));
           td.addColumn(ArrayColumnDesc<double>  ("pointingDirection",""));
           td.addColumn(ArrayColumnDesc<double>  ("target",""));
           td.addColumn(ArrayColumnDesc<double>  ("offset",""));
           td.addColumn(ArrayColumnDesc<double>  ("encoder",""));
           td.addColumn(ScalarColumnDesc<bool>   ("pointingTracking",""));
           td.addColumn(ScalarColumnDesc<std::string> ("name",""));
           td.addColumn(ArrayColumnDesc<double>  ("sourceOffset",""));
           td.addColumn(ScalarColumnDesc<bool>   ("phaseTracking",""));
           td.addColumn(ScalarColumnDesc<bool>   ("overTheTop",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           antennaId.attach(itsTable,"antennaId");
           timeInterval.attach(itsTable,"timeInterval");
           pointingModelId.attach(itsTable,"pointingModelId");
           numPoly.attach(itsTable,"numPoly");
           timeOrigin.attach(itsTable,"timeOrigin");
           pointingDirection.attach(itsTable,"pointingDirection");
           target.attach(itsTable,"target");
           offset.attach(itsTable,"offset");
           encoder.attach(itsTable,"encoder");
           pointingTracking.attach(itsTable,"pointingTracking");
           name.attach(itsTable,"name");
           sourceOffset.attach(itsTable,"sourceOffset");
           phaseTracking.attach(itsTable,"phaseTracking");
           overTheTop.attach(itsTable,"overTheTop");
         }
        //
        //PointingModel Table
        //
         else if (tabName=="PointingModelTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<int>    ("pointingModelId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numCoeff",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("coeffName",""));
           td.addColumn(ArrayColumnDesc<double>  ("coeffVal",""));
           td.addColumn(ScalarColumnDesc<int>    ("numFormula",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("coeffFormula",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           antennaId.attach(itsTable,"antennaId");
           pointingModelId.attach(itsTable,"pointingModelId");
           numCoeff.attach(itsTable,"numCoeff");
           coeffName.attach(itsTable,"coeffName");
           coeffVal.attach(itsTable,"coeffVal");
           numFormula.attach(itsTable,"numFormula");
           coeffFormula.attach(itsTable,"coeffFormula");
         }
        //
        //Seeing Table
        //
         else if (tabName=="SeeingTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("numBaseLength",""));
           td.addColumn(ArrayColumnDesc<int>     ("baseLength",""));
           td.addColumn(ArrayColumnDesc<int>     ("phaseRms",""));
           td.addColumn(ScalarColumnDesc<double> ("seeing",""));
           td.addColumn(ScalarColumnDesc<double> ("exponent",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           timeInterval.attach(itsTable,"timeInterval");
           numBaseLength.attach(itsTable,"numBaseLength");
           baseLength.attach(itsTable,"baseLength");
           phaseRmsAUX.attach(itsTable,"phaseRms");
           seeing.attach(itsTable,"seeing");
           exponent.attach(itsTable,"exponent");
         }
        //
        //SourceParameter Table
        //
         else if (tabName=="SourceParameterTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<int>    ("sourceParameterId",""));
           td.addColumn(ScalarColumnDesc<int>    ("sourceId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("numFreq",""));
           td.addColumn(ScalarColumnDesc<int>    ("numStokes",""));
           td.addColumn(ScalarColumnDesc<int>    ("numDep",""));
           td.addColumn(ArrayColumnDesc<int>     ("stokeParameter",""));
           td.addColumn(ArrayColumnDesc<double>  ("flux",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequency",""));
           td.addColumn(ArrayColumnDesc<double>  ("frequencyInterval",""));
           td.addColumn(ArrayColumnDesc<double>  ("fluxErr",""));
           td.addColumn(ArrayColumnDesc<double>  ("size",""));
           td.addColumn(ArrayColumnDesc<double>  ("positionAngle",""));
           td.addColumn(ArrayColumnDesc<double>  ("sizeErr",""));
           td.addColumn(ArrayColumnDesc<double>  ("positionAngleErr",""));
           td.addColumn(ArrayColumnDesc<int>     ("depSourceParameterId",""));


           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           sourceParameterId.attach(itsTable,"sourceParameterId");
           sourceId.attach(itsTable,"sourceId");
           timeInterval.attach(itsTable,"timeInterval");
           numFreq.attach(itsTable,"numFreq");
           numStokes.attach(itsTable,"numStokes");
           numDep.attach(itsTable,"numDep");
           stokeParameter.attach(itsTable,"stokeParameter");
           flux.attach(itsTable,"flux");
           frequency.attach(itsTable,"frequency");
           frequencyInterval.attach(itsTable,"frequencyInterval");
           fluxErr.attach(itsTable,"fluxErr");
           size.attach(itsTable,"size");
           positionAngle.attach(itsTable,"positionAngle");
           sizeErr.attach(itsTable,"sizeErr");
           positionAngleErr.attach(itsTable,"positionAngleErr");
           depSourceParameterId.attach(itsTable,"depSourceParameterId");
         }
        //
        //SquareLawDetector Table
        //
         else if (tabName=="SquareLawDetectorTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("squareLawDetectorId",""));
           td.addColumn(ScalarColumnDesc<int>    ("numBand",""));
           td.addColumn(ScalarColumnDesc<std::string> ("bandType",""));
   
           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           squareLawDetectorId.attach(itsTable,"squareLawDetectorId");
           numBand.attach(itsTable,"numBand");
           bandType.attach(itsTable,"bandType");
         }
        //
        //SysCal Table
        //
         else if (tabName=="SysCalTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<int>    ("feedId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("numLoad",""));
           td.addColumn(ArrayColumnDesc<int>     ("calLoad",""));
           td.addColumn(ArrayColumnDesc<double>  ("feff",""));
           td.addColumn(ArrayColumnDesc<double>  ("aeff",""));
           td.addColumn(ScalarColumnDesc<double> ("phaseDiff",""));
           td.addColumn(ScalarColumnDesc<double> ("sbgain",""));
           td.addColumn(ArrayColumnDesc<double>  ("tau",""));
           td.addColumn(ArrayColumnDesc<double>  ("tcal",""));
           td.addColumn(ArrayColumnDesc<double>  ("trx",""));
           td.addColumn(ArrayColumnDesc<double>  ("tsky",""));
           td.addColumn(ArrayColumnDesc<double>  ("tant",""));
           td.addColumn(ArrayColumnDesc<double>  ("tantTsys",""));
           td.addColumn(ArrayColumnDesc<double>  ("pwvPath",""));
           td.addColumn(ArrayColumnDesc<double>  ("dpwvPath",""));
           td.addColumn(ArrayColumnDesc<double>  ("feffSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("sbgainSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tauSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tcalSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("trxSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tskySpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tsysSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tantSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("tantTsysSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("pwvPathSpectrum",""));
           td.addColumn(ArrayColumnDesc<double>  ("dpwvPathSpectrum",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPoly",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPolyFreq",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeOrigin",""));
           td.addColumn(ScalarColumnDesc<double> ("freqOrigin",""));
           td.addColumn(ArrayColumnDesc<double>  ("phaseCurve",""));
           td.addColumn(ArrayColumnDesc<double>  ("delayCurve",""));
           td.addColumn(ArrayColumnDesc<double>  ("ampliCurve",""));
           td.addColumn(ArrayColumnDesc<double>  ("bandpassCurve",""));
           td.addColumn(ScalarColumnDesc<bool>   ("phasediffFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("sbgainFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("tauFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("tcalFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("trxFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("tskyFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("tsysFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("tantFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("tantTsysFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("pwvPathFlag",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           antennaId.attach(itsTable,"antennaId");
           feedId.attach(itsTable,"feedId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           numLoad.attach(itsTable,"numLoad");
           calLoad.attach(itsTable,"calLoad");
           feff.attach(itsTable,"feff");
           aeff.attach(itsTable,"aeff");
           phaseDiff.attach(itsTable,"phaseDiff");
           sbgain.attach(itsTable,"sbgain");
           tau.attach(itsTable,"tau");
           trx.attach(itsTable,"trx");
           tsky.attach(itsTable,"tsky");
           tsys.attach(itsTable,"tsys");
           tant.attach(itsTable,"tant");
           tantTsys.attach(itsTable,"tantTsys");
           pwvPath.attach(itsTable,"pwvPath");
           dpwvPath.attach(itsTable,"dpwvPath");
           feffSpectrum.attach(itsTable,"feffSpectrum");
           sbgainSpectrum.attach(itsTable,"sbgainSpectrum");
           tauSpectrum.attach(itsTable,"tauSpectrum");
           tcalSpectrum.attach(itsTable,"tcalSpectrum");
           trxSpectrum.attach(itsTable,"trxSpectrum");
           tskySpectrum.attach(itsTable,"tskySpectrum");
           tsysSpectrum.attach(itsTable,"tsysSpectrum");
           tantSpectrum.attach(itsTable,"tantSpectrum");
           tantTsysSpectrum.attach(itsTable,"tantTsysSpectrum");
           pwvPathSpectrum.attach(itsTable,"pwvPathSpectrum");
           dpwvPathSpectrum.attach(itsTable,"dpwvPathSpectrum");
           numPoly.attach(itsTable,"numPoly");
           numPolyFreq.attach(itsTable,"numPolyFreq");
           timeOrigin.attach(itsTable,"timeOrigin");
           freqOrigin.attach(itsTable,"freqOrigin");
           phaseCurve.attach(itsTable,"phaseCurve");
           delayCurve.attach(itsTable,"delayCurve");
           ampliCurve.attach(itsTable,"ampliCurve");
           bandpassCurve.attach(itsTable,"bandpassCurve");
           phasediffFlag.attach(itsTable,"phasediffFlag");
           sbgainFlag.attach(itsTable,"sbgainFlag");
           tauFlag.attach(itsTable,"tauFlag");
           tcalFlag.attach(itsTable,"tcalFlag");
           trxFlag.attach(itsTable,"trxFlag");
           tskyFlag.attach(itsTable,"tskyFlag");
           tsysFlag.attach(itsTable,"tsysFlag");
           tantFlag.attach(itsTable,"tantFlag");
           tantTsysFlag.attach(itsTable,"tantTsysFlag");
           pwvPathFlag.attach(itsTable,"pwvPathFlag");
         }
        //
        //TotalPower Table
        //
         else if (tabName=="TotalPowerTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("configDescriptionId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("fieldId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("time",""));
           td.addColumn(ScalarColumnDesc<std::string> ("execBlockId",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("stateId",""));
           td.addColumn(ScalarColumnDesc<int>    ("scanNumber",""));
           td.addColumn(ScalarColumnDesc<int>    ("subscanNumber",""));
           td.addColumn(ScalarColumnDesc<int>    ("integrationNumber",""));
           td.addColumn(ArrayColumnDesc<double>  ("uvw",""));
           td.addColumn(ArrayColumnDesc<double>  ("exposure",""));
           td.addColumn(ArrayColumnDesc<std::string>  ("timeCentroid",""));
           td.addColumn(ArrayColumnDesc<double>  ("floatData",""));
           td.addColumn(ArrayColumnDesc<int>     ("flagAnt",""));
           td.addColumn(ArrayColumnDesc<int>     ("flagPol",""));
           td.addColumn(ScalarColumnDesc<bool>   ("flagRow",""));
           td.addColumn(ScalarColumnDesc<std::string> ("interval",""));
           td.addColumn(ScalarColumnDesc<int>    ("subintegrationNumber",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           configDescriptionId.attach(itsTable,"configDescriptionId");
           fieldId.attach(itsTable,"fieldId");
           time.attach(itsTable,"time");
           execBlockId.attach(itsTable,"execBlockId");
           stateId.attach(itsTable,"stateId");
           scanNumber.attach(itsTable,"scanNumber");
           subscanNumber.attach(itsTable,"subscanNumber");
           integrationNumber.attach(itsTable,"integrationNumber");
           uvw.attach(itsTable,"uvw");
           exposure.attach(itsTable,"exposure");
           timeCentroid.attach(itsTable,"timeCentroid");
           floatData.attach(itsTable,"floatData");
           flagAnt.attach(itsTable,"flagAnt");
           flagPol.attach(itsTable,"flagPol");
           flagRow.attach(itsTable,"flagRow");
           interval.attach(itsTable,"interval");
           subintegrationNumber.attach(itsTable,"subintegrationNumber");
         }
        //
        //WVMCal Table
        //
         else if (tabName=="WVMCalTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("antennaId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("spectralWindowId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<int>    ("numPoly",""));
           td.addColumn(ScalarColumnDesc<double> ("freqOrigin",""));
           td.addColumn(ArrayColumnDesc<double>  ("pathCoeff",""));
           td.addColumn(ScalarColumnDesc<std::string> ("calibrationMode",""));
           td.addColumn(ScalarColumnDesc<std::string> ("operationMode",""));
           td.addColumn(ScalarColumnDesc<double> ("wvrefModel",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           antennaId.attach(itsTable,"antennaId");
           spectralWindowId.attach(itsTable,"spectralWindowId");
           timeInterval.attach(itsTable,"timeInterval");
           numPoly.attach(itsTable,"numPoly");
           freqOrigin.attach(itsTable,"freqOrigin");
           pathCoeff.attach(itsTable,"pathCoeff");
           calibrationMode.attach(itsTable,"calibrationMode");
           operationMode.attach(itsTable,"operationMode");
           wvrefModel.attach(itsTable,"wvrefModel");
         }
        //
        //Weather Table
        //
         else if (tabName=="WeatherTable") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("stationId",""));
           td.addColumn(ScalarColumnDesc<std::string> ("timeInterval",""));
           td.addColumn(ScalarColumnDesc<double> ("pressure",""));
           td.addColumn(ScalarColumnDesc<double> ("relHumidity",""));
           td.addColumn(ScalarColumnDesc<double> ("temperature",""));
           td.addColumn(ScalarColumnDesc<double> ("windDirection",""));
           td.addColumn(ScalarColumnDesc<double> ("windSpeed",""));
           td.addColumn(ScalarColumnDesc<double> ("windMax",""));
           td.addColumn(ScalarColumnDesc<bool>   ("pressureFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("relHumidityFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("temperatureFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("windDirectionFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("windSpeedFlag",""));
           td.addColumn(ScalarColumnDesc<bool>   ("windMaxFlag",""));
           td.addColumn(ScalarColumnDesc<double> ("dewPoint",""));
           td.addColumn(ScalarColumnDesc<bool>   ("dewPointFlag",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           stationId.attach(itsTable,"stationId");
           timeInterval.attach(itsTable,"timeInterval");
           pressure.attach(itsTable,"pressure");
           relHumidity.attach(itsTable,"relHumidity");
           temperature.attach(itsTable,"temperature");
           windDirection.attach(itsTable,"windDirection");
           windSpeed.attach(itsTable,"windSpeed");
           windMax.attach(itsTable,"windMax");
           pressureFlag.attach(itsTable,"pressureFlag");
           relHumidityFlag.attach(itsTable,"relHumidityFlag");
           temperatureFlag.attach(itsTable,"temperatureFlag");
           windDirectionFlag.attach(itsTable,"windDirectionFlag");
           windSpeedFlag.attach(itsTable,"windSpeedFlag");
           windMaxFlag.attach(itsTable,"windMaxFlag");
           dewPoint.attach(itsTable,"dewPoint");
           dewPointFlag.attach(itsTable,"dewPointFlag");
         }
        //
        //ASDM Table
        //
         else if (tabName=="ASDM") {

           TableDesc td(tName,"1",TableDesc::Scratch);
           td.addColumn(ScalarColumnDesc<std::string> ("Name",""));
           td.addColumn(ScalarColumnDesc<int>    ("NumberRows",""));

           SetupNewTable newtab(tName, td, Table::New);
           StandardStMan stmanStand_1;
           newtab.bindAll (stmanStand_1);

           Table tab(newtab);
           itsTable=tab;

           Name.attach(itsTable,"Name");
           NumberRows.attach(itsTable,"NumberRows");
         }
 

    
 
}

void asdmCasaSaxHandler::startElement(const XMLCh *const /*uri*/,
		                  const XMLCh * const /*localname*/,
				  const XMLCh * const qname,
				  const Attributes & attrs)
{
	char *tagName = XMLString::transcode(qname);
	std::string eName(tagName);
	//
	//The if is necessary because all the tables are not yet implemented
	//but maybe a try/catch exception statement may be used instead
	//
	if((eName=="ScanTable")||(eName == "MainTable")||
          (eName=="AlmaCorrelatorModeTable")||(eName=="AntennaTable")||
          (eName=="ConfigDescriptionTable")||(eName=="DataDescriptionTable")||
          (eName=="ExecBlockTable")||(eName=="FeedTable")||
          (eName=="FieldTable")||(eName=="PolarizationTable")||
          (eName=="ProcessorTable")||(eName=="ReceiverTable")||
          (eName=="SBSummaryTable")||(eName=="SourceTable")||
          (eName=="SpectralWindowTable")||(eName=="StateTable")||
          (eName=="StationTable")||(eName=="SubscanTable")||
	  (eName=="SwitchCycleTable")||(eName=="CalCurveTable")||
	  (eName=="CalDataTable")||(eName=="CalPhaseTable")||
	  (eName=="CalReductionTable")||(eName=="CalSeeingTable")||
          (eName=="BeamTable")||(eName=="CalAtmosphere")||
          (eName=="CalAmpiTable")||(eName=="CalBandpassTable")||
          (eName=="AlmaRadiometerTable")||(eName=="CalDelayTable")||
	  (eName=="CalDeviceTable")||(eName=="CalFluxTable")||
          (eName=="CalFocusTable")||(eName=="CalFocusModelTable")||
          (eName=="CalGainTable")||(eName=="CalHolographyTable")||
          (eName=="CalPointingTable")||(eName=="CalPointingModelTable")||
          (eName=="CalPositionTable")||(eName=="CalPrimaryBeam")||
	  (eName=="CalWVRTable")||(eName=="DopplerTable")||
          (eName=="EphemerisTable")||(eName=="ObservationTable")||
          (eName=="FlagCmdTable")||(eName=="FocusModelTable")||
          (eName=="FocusModelIdTable")||(eName=="FreqOffsetTable")||
          (eName=="GainTrackingTable")||(eName=="HistoryTable")||
          (eName=="HolographyTable")||(eName=="pointingTable")||
          (eName=="PointingModelTable")||(eName=="SourceParameterTable")||
          (eName=="SquareLawDetectorTable")||(eName=="SysCalTable")||
          (eName=="TotalPowerTable")||(eName=="WVMCalTable")||
          (eName=="WeatherTable")||(eName=="ASDM")){
                xmlTableName=eName;
		setDescriptor(eName);
                std::string str;
                std::ifstream in; 
                in.open("taglist.txt");  
                getline(in,str);
                tagList=str;

        //When encounters a <row> I'll keep counting the current row number
        //which can then be input to the root node

 
	} else if((eName == std::string("row")||(eName=="Table"))){
                isRow=true;
                itsTable.addRow();
        //In principle, when I find <tag>, e.g. <execBlockId>
        //I only have to fill itsElement, all the work is done
        //inside characters, so an else here should suffice. 
        //What about other tags?. I have to think about it.


	} else if( !(tagList.find(eName) == std::string::npos)){
                itsElement=eName;
		flagIn=true;
		cout << endl << "in: " << eName << endl;
	} else if (eName == "EntityRef") {

        //These xml arguments seem to be standard for all EntityRef tags

		XMLCh *xmlId = XMLString::transcode("entityId");
		XMLCh *xmlPartId = XMLString::transcode("partId");
		XMLCh *xmlTypeName = XMLString::transcode("entityTypeName");
		XMLCh *xmlDocumentVersion = XMLString::transcode("documentVersion");
		char  *pId=XMLString::transcode(attrs.getValue(xmlId));
		char  *pPartId=XMLString::transcode(attrs.getValue(xmlPartId));
		char  *pTypeName=XMLString::transcode(attrs.getValue(xmlTypeName));
		char  *pDocumentVersion=XMLString::transcode(attrs.getValue(xmlDocumentVersion));
		std::string value=std::string(pId)+"   "+std::string(pPartId)+"   "+
                             std::string(pTypeName)+"   "+std::string(pDocumentVersion);
                if (currentElement=="dataOid") 
		    dataOid.put(nRow,value);
		else if (currentElement=="projectId")
		    projectId.put(nRow,value);
		else if (currentElement=="execBlockUID")
		    execBlockUID.put(nRow,value);
		else if (currentElement=="sbId")
		    sbId.put(nRow,value);
		else if (currentElement=="obsUnitSetId")
		    obsUnitSetId.put(nRow,value);

                itsEntityRef=false;
	        XMLString::release(&xmlId);
	        XMLString::release(&xmlPartId);
	        XMLString::release(&xmlTypeName);
	        XMLString::release(&xmlDocumentVersion);
        } 
	XMLString::release(&tagName);
}
//
//
//
void asdmCasaSaxHandler::endElement(const XMLCh *const /*uri*/,
		                  const XMLCh * const localname,
				  const XMLCh * const /*qname*/)
{
	char *tagName = XMLString::transcode(localname);
	std::string eName(tagName);

        //Here I will look for the end of the row
        //is at the end of the row where I can add 
        //to the row number counter.


        //First if block look for the tableName
	//In order to build de descriptor. In principle
        //a descriptor is not necessary to build the
        //Record, but it is a good idea from a structural
        //point of view. Also, it might make the code
        //more readable and easier to maintain

	if((eName=="ScanTable")||(eName=="MainTable")||
          (eName=="AlmaCorrelatorModeTable")||(eName=="AntennaTable")||
          (eName=="ConfigDescriptionTable")||(eName=="DataDescriptionTable")||
          (eName=="ExecBlockTable")||(eName=="FeedTable")||
          (eName=="FieldTable")||(eName=="PolarizationTable")||
          (eName=="ProcessorTable")||(eName=="ReceiverTable")||
          (eName=="SBSummaryTable")||(eName=="SourceTable")||
          (eName=="SpectralWindowTable")||(eName=="StateTable")||
          (eName=="StationTable")||(eName=="SubscanTable")||
	  (eName=="SwitchCycleTable")||(eName=="CalCurveTable")||
	  (eName=="CalDataTable")||(eName=="CalPhaseTable")||
	  (eName=="CalReductionTable")||(eName=="CalSeeingTable")||
          (eName=="BeamTable")||(eName=="CalAtmosphere")||
          (eName=="CalAmpiTable")||(eName=="CalBandpassTable")||
          (eName=="AlmaRadiometerTable")||(eName=="CalDelayTable")||
	  (eName=="CalDeviceTable")||(eName=="CalFluxTable")||
          (eName=="CalFocusTable")||(eName=="CalFocusModelTable")||
          (eName=="CalGainTable")||(eName=="CalHolographyTable")||
          (eName=="CalPointingTable")||(eName=="CalPointingModelTable")||
          (eName=="CalPositionTable")||(eName=="CalPrimaryBeam")||
	  (eName=="CalWVRTable")||(eName=="DopplerTable")||
          (eName=="EphemerisTable")||(eName=="ObservationTable")||
          (eName=="FlagCmdTable")||(eName=="FocusModelTable")||
          (eName=="FocusModelIdTable")||(eName=="FreqOffsetTable")||
          (eName=="GainTrackingTable")||(eName=="HistoryTable")||
          (eName=="HolographyTable")||(eName=="pointingTable")||
          (eName=="PointingModelTable")||(eName=="SourceParameterTable")||
          (eName=="SquareLawDetectorTable")||(eName=="SysCalTable")||
          (eName=="TotalPowerTable")||(eName=="WVMCalTable")||
          (eName=="WeatherTable")||(eName=="ASDM")){
		flagIn=false;
		cout << "Done with XML" << endl;
        } else if((eName == "row")||(eName=="Table")){
                ++nRow;
		isRow=false;
        }else if( !(tagList.find(eName) == std::string::npos)){
                flagIn=false;
        }
 
	XMLString::release(&tagName);

}


//This function makes most of the parsing. Because the tagnames are unique
//and have to be defined uniquely as tables columns, they have to be
//process independetly => a bif if-else block
void asdmCasaSaxHandler::characters (const XMLCh *const chars, 
		                 const unsigned int /*length*/){
	char *xmlValue = XMLString::transcode(chars);
	std::string value(xmlValue);
	if (flagIn) {

	  //Remember that the events where triggered more than once
	  //see old code

	  //
	  // The following block managed the values from the Scan table
	  //

	  //
	  //Scan Table
	  //
	  if (itsElement == "execBlockId")
  	  {
		execBlockId.put(nRow,value);
	  } else if (itsElement == std::string("scanNumber")) {
		scanNumber.put(nRow,atoi(xmlValue));
	  } else if (itsElement == "startTime") {
		startTime.put(nRow,value);
	  } else if (itsElement == "endTime") {
		endTime.put(nRow,value);
	  } else if (itsElement == "numSubScan") {
		numSubScan.put(nRow,atoi(xmlValue));
	  } else if (itsElement == "numIntent") {
		numIntent.put(nRow,atoi(xmlValue));
	  } else if (itsElement == "numField") {
		numField.put(nRow,atoi(xmlValue));
	  } else if (itsElement == "scanIntent") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
		scanIntent.put(nRow,temp);
	  } else if (itsElement == "flagRow") {
		if (value == "true") 
		    flagRow.put(nRow,true);
		else
		    flagRow.put(nRow,false);
	  } else if (itsElement == "sourceName") {
		 if (xmlTableName=="CalDataTable"){
		   Array<std::string> temp;
		   assignColumn(xmlValue,temp);
		   sourceNameAUX.put(nRow,temp);
		 }
                 else if ((xmlTableName=="CalFluxTable")||
                          (xmlTableName=="ScanTable")||
                          (xmlTableName=="SourceTable")){
		   sourceName.put(nRow,value);
                 }
	  } else if (itsElement == "fieldName") {
                 if (xmlTableName=="ScanTable") {
		   Array<std::string> temp;
		   assignColumn(xmlValue,temp);
		   fieldName.put(nRow,temp);
                 }
                 else if ((xmlTableName=="FieldTable")||
			  (xmlTableName=="SubscanTable")||
			  (xmlTableName=="CalDataTable"))
		   fieldNameAUX.put(nRow,value);
	  //
          //
          } else if(itsElement=="configDescriptionId"){
		configDescriptionId.put(nRow,value);
          } else if(itsElement=="fieldId"){
                fieldId.put(nRow,value);
          } else if (itsElement == "time") {
		time.put(nRow,value);
          } else if (itsElement == "stateId") {
		  if (xmlTableName=="StateTable")
			stateIdAUX.put(nRow,value);
		  else{
			Array<std::string> temp;
			assignColumn(xmlValue,temp);
		        stateId.put(nRow,temp);
		  }
          } else if(itsElement=="subscanNumber"){
		subscanNumber.put(nRow,atoi(xmlValue));
          } else if(itsElement=="integrationNumber"){
		integrationNumber.put(nRow,atoi(xmlValue));
          } else if(itsElement=="subintegrationNumber"){
		subintegrationNumber.put(nRow,atoi(xmlValue));
          } else if (itsElement == "uvw") {
                Array<double> temp;
		assignColumn(xmlValue,temp);
                uvw.put(nRow,temp);
          } else if (itsElement == "exposure") {
                Array<std::string> temp;
		assignColumn(xmlValue,temp);
                exposure.put(nRow,temp);
          } else if (itsElement == "timeCentroid") {
                Array<std::string> temp;
		assignColumn(xmlValue,temp);
                timeCentroid.put(nRow,temp);
          } else if (itsElement == "dataOid") {
		currentElement=itsElement;
                itsEntityRef=true;
          } else if (itsElement == "flagAnt") {
		if (xmlTableName=="MainTable"){
		    Array<int> temp;
		    assignColumn(xmlValue,temp);
		    flagAnt.put(nRow,temp);
                }
		else if (xmlTableName=="ConfigDescriptionTable"){
		    Array<bool> temp;
		    assignColumn(xmlValue,temp);
		    flagAntAUX.put(nRow,temp);
                }
          } else if (itsElement == "flagPol") {
		Array<int> temp;
		assignColumn(xmlValue,temp);
		flagPol.put(nRow,temp);
          } else if (itsElement == "flagBaseband") {
                Array<int> temp;
		assignColumn(xmlValue,temp);
		flagBaseband.put(nRow,temp);
          } else if (itsElement == "interval") {
		interval.put(nRow,value);
          } else if(itsElement=="subintegrationNumber"){
		subintegrationNumber.put(nRow,atoi(xmlValue));
          }
          //
	  //AlmaCorrelatorMode Table tags
	  //
	    else if(itsElement=="almaCorrelatorModeId") {
		almaCorrelatorModeId.put(nRow,value);
          } else if(itsElement=="numBaseband"){
		numBaseband.put(nRow,atoi(xmlValue));
 	  } else if (itsElement == "basebandIndex") {
		Array<int> temp;
		assignColumn(xmlValue,temp);
                basebandIndex.put(nRow,temp);
	  } else if(itsElement=="accumMode") {
		accumMode.put(nRow,value);
 	  } else if (itsElement == "basebandConfig") {
		Array<int> temp;
		assignColumn(xmlValue,temp);
                basebandConfig.put(nRow,temp);
          } else if(itsElement=="binMode"){
		binMode.put(nRow,atoi(xmlValue));
          } else if(itsElement=="quantization"){
		if (value == "true") 
		    quantization.put(nRow,true);
		else
		    quantization.put(nRow,false);
          } else if(itsElement=="windowFunction"){
		windowFunction.put(nRow,value);
 	  } else if (itsElement == "axesOrderArray") {
		Array<int> temp;
		assignColumn(xmlValue,temp);
                axesOrderArray.put(nRow,temp);
	  }
          //
	  //Antenna Table tags
	  //
            else if(itsElement=="antennaId"){
		if ((xmlTableName=="AntennaTable")||
                    (xmlTableName=="FeedTable")){
		    antennaId.put(nRow,value);
                } 
                else if ((xmlTableName=="ConfigDescriptionTable")||
                         (xmlTableName=="ExecBlockTable")){
		    Array<std::string> temp;
		    assignColumn(xmlValue,temp);
                    antennaIdAUX.put(nRow,temp);
                }

          } else if(itsElement=="stationId"){
		stationId.put(nRow,value);
          } else if(itsElement=="name"){
		name.put(nRow,value);
          } else if(itsElement=="type"){
		type.put(nRow,value);
          } else if(itsElement=="xPosition"){
		xPosition.put(nRow,atof(xmlValue));
          } else if(itsElement=="yPosition"){
		yPosition.put(nRow,atof(xmlValue));
          } else if(itsElement=="zPosition"){
		zPosition.put(nRow,atof(xmlValue));
          } else if(itsElement=="xOffset"){
		xOffset.put(nRow,atof(xmlValue));
          } else if(itsElement=="yOffset"){
		yOffset.put(nRow,atof(xmlValue));
          } else if(itsElement=="zOffset"){
		zOffset.put(nRow,atof(xmlValue));
          } else if(itsElement=="dishDiameter"){
		dishDiameter.put(nRow,atof(xmlValue));
          } else if(itsElement=="assocAntennaId"){
		assocAntennaId.put(nRow,value);
          } 
	  //
	  //ConfigDescription Table
	  //
            else if(itsElement=="dataDescriptionId"){
              if (xmlTableName=="ConfigDescriptionTable"){
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                dataDescriptionId.put(nRow,temp);
              } else if(xmlTableName=="DataDescriptionTable"){
		dataDescriptionIdDDT.put(nRow,value);
              }
          } else if(itsElement=="feedId"){
              if (xmlTableName=="ConfigDescriptionTable"){
		Array<int> temp;
		assignColumn(xmlValue,temp);
                feedId.put(nRow,temp);
	      } else if(xmlTableName=="FeedIdTable"){
                feedIdFT.put(nRow,atoi(xmlValue));
              }

          } else if(itsElement=="processorId"){
		processorId.put(nRow,value);
          } else if(itsElement=="switchCycleId"){
		   if(xmlTableName=="SwitchCycleTable")
                      switchCycleIdAUX.put(nRow,value);
		   else if (xmlTableName=="ConfigDescriptionTable"){
		      Array<std::string> temp;
		      assignColumn(xmlValue,temp);
                      switchCycleId.put(nRow,temp);
                   }
          } else if(itsElement=="numAntenna"){
		numAntenna.put(nRow,atoi(xmlValue));
          } else if(itsElement=="numFeed"){
		numFeed.put(nRow,atoi(xmlValue));
          } else if(itsElement=="numSubBand"){
		Array<int> temp;
		assignColumn(xmlValue,temp);
                numSubBand.put(nRow,temp);
          } else if(itsElement=="correlationMode"){
		correlationMode.put(nRow,atoi(xmlValue));
          } else if(itsElement=="atmPhaseCode"){
		atmPhaseCode.put(nRow,atoi(xmlValue));
          } else if(itsElement=="phasedArrayList"){
		Array<int> temp;
		assignColumn(xmlValue,temp);
                phasedArrayList.put(nRow,temp);
          }
	  //
	  //DataDescription Table
          //
            else if(itsElement=="polOrHoloId"){
		polOrHoloId.put(nRow,value);
          } else if(itsElement=="spectralWindowId"){
		spectralWindowId.put(nRow,value);
          }
	  //
          //ExecBlock Table
          //
            else if(itsElement=="telescopeName"){
		telescopeName.put(nRow,value);
          } else if(itsElement=="configName"){
		configName.put(nRow,value);
          } else if(itsElement=="baseRangeMin"){
		baseRangeMin.put(nRow,atof(xmlValue));
          } else if(itsElement=="baseRangeMin"){
		baseRangeMin.put(nRow,atof(xmlValue));
          } else if(itsElement=="baseRangeMax"){
		baseRangeMax.put(nRow,atof(xmlValue));
          } else if(itsElement=="baseRangeMinor"){
		baseRangeMinor.put(nRow,atof(xmlValue));
          } else if(itsElement=="baseRangeMajor"){
		baseRangeMajor.put(nRow,atof(xmlValue));
          } else if(itsElement=="basePa"){
		basePa.put(nRow,atof(xmlValue));
          } else if(itsElement=="timeInterval"){
                timeInterval.put(nRow,value);
          } else if(itsElement=="observerName"){
		observerName.put(nRow,value);
          } else if(itsElement=="observingLog"){
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
		observingLog.put(nRow,temp);
          } else if(itsElement=="schedulerMode"){
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                schedulerMode.put(nRow,temp);
          } else if(itsElement=="projectId"){
                currentElement=itsElement;
                itsEntityRef=true;
          } else if(itsElement=="siteLongitude"){
		siteLongitude.put(nRow,atof(xmlValue));
          } else if(itsElement=="siteLatitude"){
		siteLatitude.put(nRow,atof(xmlValue));
          } else if(itsElement=="siteAltitude"){
		siteAltitude.put(nRow,atof(xmlValue));
          } else if(itsElement=="execBlockUID"){
                currentElement=itsElement;
                itsEntityRef=true;
          } else if(itsElement=="aborted"){
		if (value == "true") 
		    aborted.put(nRow,true);
		else
		    aborted.put(nRow,false);
          }
	  //
	  //Feed Table
	  //
	    else if (itsElement=="receiverId"){
		    if (xmlTableName=="ReceiverTable")
			receiverIdAUX.put(nRow,atoi(xmlValue));
		    else if(xmlTableName=="FeedTable"){
			Array<int> temp;
			assignColumn(xmlValue,temp);
		        receiverId.put(nRow,temp);
		    }
          } else if (itsElement=="numReceptors"){
		numReceptors.put(nRow,atoi(xmlValue));
		cout << "Done: " << itsElement << endl;
          } else if (itsElement=="beamOffset"){
		Array<double> temp;
		assignColumn(xmlValue,temp);
		beamOffset.put(nRow,temp);
          } else if (itsElement=="focusReference"){
		Array<double> temp;
		assignColumn(xmlValue,temp);
		focusReference.put(nRow,temp);
          } else if (itsElement=="polarizationType"){
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
		polarizationType.put(nRow,temp);
          //
	  //It is not clear to me how to store the complex numbers
	  //from the table, it will be (a+ib), (a,b), or (aexp(ib))?
          //You need to number to construct the complex datatype, often
          //there is an odd number fo values in the table, so I'll use
          //double from now.
          } else if (itsElement=="polResponse"){
		Array<Complex> temp;
		assignColumn(xmlValue,temp);
		polResponse.put(nRow,temp);
          } else if (itsElement=="receptorAngle"){
		Array<double> temp;
		assignColumn(xmlValue,temp);
		receptorAngle.put(nRow,temp);
          } else if (itsElement=="beamId"){
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
		beamId.put(nRow,temp);
          } else if (itsElement=="feedNum"){
		feedNum.put(nRow,atoi(xmlValue));
          } else if (itsElement=="illumOffset"){
		illumOffset.put(nRow,atof(xmlValue));
          } else if (itsElement=="illumOffsetPa"){
		illumOffsetPa.put(nRow,atof(xmlValue));
          } else if (itsElement=="xPosition"){
		xPosition.put(nRow,atof(xmlValue));
          } else if (itsElement=="yPosition"){
		yPosition.put(nRow,atof(xmlValue));
          } else if (itsElement=="zPosition"){
		zPosition.put(nRow,atof(xmlValue));
	  } 
	  //
	  //Field Table
	  //
            else if (itsElement=="code"){
		code.put(nRow,value);
          } else if (itsElement=="numPoly"){
		numPoly.put(nRow,atoi(xmlValue));
		cout << "Done: " << itsElement << endl;
          } else if (itsElement=="delayDir"){
		Array<double> temp;
		assignColumn(xmlValue,temp);
		delayDir.put(nRow,temp);
          } else if (itsElement=="phaseDir"){
		Array<double> temp;
		assignColumn(xmlValue,temp);
		phaseDir.put(nRow,temp);
          } else if (itsElement=="referenceDir"){
		Array<double> temp;
		assignColumn(xmlValue,temp);
		referenceDir.put(nRow,temp);
          } else if (itsElement=="assocFieldId"){
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
		assocFieldId.put(nRow,temp);
          } else if (itsElement=="ephemerisId"){
		ephemerisId.put(nRow,value);
          } else if (itsElement=="sourceId"){
		sourceId.put(nRow,atoi(xmlValue));
          } else if (itsElement=="assocNature"){
                if (xmlTableName=="SpectralWindow"){
		    Array<std::string> temp;
	            assignColumn(xmlValue,temp);
		    assocNatureAUX.put(nRow,temp);
                }
                else
		    assocNature.put(nRow,value);
          }
          //
	  //Polarization Table tags
	  //
            else if (itsElement=="polarizationId"){
		polarizationId.put(nRow,value);
          } else if (itsElement=="numCorr"){
		numCorr.put(nRow,atoi(xmlValue));
          } else if (itsElement=="corrType"){
		Array<int> temp;
		assignColumn(xmlValue,temp);
		corrType.put(nRow,temp);
          } else if (itsElement=="corrProduct"){
		Array<int> temp;
		assignColumn(xmlValue,temp);
		corrProduct.put(nRow,temp);
          }
	  //
	  //Processor Table
          //
            else if (itsElement=="subType"){
		subType.put(nRow,value);
          }
	  //
	  //Receiver Table
	  //
            else if (itsElement=="numLo"){
		numLo.put(nRow,atoi(xmlValue));
          } else if (itsElement=="frequencyBand"){
		frequencyBand.put(nRow,value);
          } else if (itsElement=="freqLo"){
		Array<double> temp;
		assignColumn(xmlValue,temp);
		freqLo.put(nRow,temp);
          } else if (itsElement=="sidebandLo"){
		Array<int> temp;
		assignColumn(xmlValue,temp);
		sidebandLo.put(nRow,temp);
          } else if (itsElement=="tDewar"){
		tDewar.put(nRow,atof(xmlValue));
          } else if (itsElement=="stabilityDuration"){
		stabilityDuration.put(nRow,value);
          } else if (itsElement=="stability"){
		stability.put(nRow,atof(xmlValue));
          } else if (itsElement=="dewarName"){
		dewarName.put(nRow,value);
	  } else if (itsElement == "stabilityflag") {
		if (value == "true") 
		    stabilityflag.put(nRow,true);
		else
		    stabilityflag.put(nRow,false);
          }
	//
	//SBSummary Table
	//
            else if (itsElement=="sbId"){
                currentElement=itsElement;
                itsEntityRef=true;
          } else if (itsElement == "obsUnitSetId") {
                currentElement=itsElement;
                itsEntityRef=true;
          } else if (itsElement == "sbIntent") {
                sbIntent.put(nRow,value); 
          } else if (itsElement == "sbType") {
                sbType.put(nRow,value); 
          } else if (itsElement == "sbDuration") {
                sbDuration.put(nRow,value); 
          } else if (itsElement == "numScan") {
                numScan.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "numberRepeats") {
                numberRepeats.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "weatherConstraint") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                weatherConstraint.put(nRow,temp); 
          } else if (itsElement == "scienceGoal") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                scienceGoal.put(nRow,temp); 
          } else if (itsElement == "raCenter") {
                raCenter.put(nRow,atof(xmlValue)); 
          } else if (itsElement == "decCenter") {
                decCenter.put(nRow,atof(xmlValue)); 
          } else if (itsElement == "frequency") {
	          if (xmlTableName=="CalFluxTable"){
		     Array<double> temp;
		     assignColumn(xmlValue,temp);
                     frequencyAUX.put(nRow,temp); 
                  } else if (xmlTableName=="SBSummaryTable"){
                     frequency.put(nRow,atof(xmlValue)); 
                  }
          } else if (itsElement == "frequencyBand") {
                frequencyBand.put(nRow,value); 
          } else if (itsElement == "observingMode") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                observingMode.put(nRow,temp); 
          }
	//
	//Source Table
	//
            else if (itsElement == "numLines") {
                numLines.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "direction") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                direction.put(nRow,temp); 
          } else if (itsElement == "properMotion") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                properMotion.put(nRow,temp); 
          } else if (itsElement == "sourceParameterId") {
                sourceParameterId.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "catalog") {
                catalog.put(nRow,value); 
          } else if (itsElement == "calibrationGroup") {
                calibrationGroup.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "position") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                position.put(nRow,temp); 
          } else if (itsElement == "transition") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                transition.put(nRow,temp); 
          } else if (itsElement == "restFrequency") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                restFrequency.put(nRow,temp); 
          } else if (itsElement == "sysVel") {
                sysVel.put(nRow,sSplit_d(xmlValue)); 
          } else if (itsElement == "sourceModel") {
                sourceModel.put(nRow,value); 
          } else if (itsElement == "deltaVel") {
                deltaVel.put(nRow,atof(xmlValue)); 
          } else if (itsElement == "rangeVel") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                rangeVel.put(nRow,temp); 
          }
	//
	//SpectralWindow Table
	//
            else if (itsElement == "numChan") {
                numChan.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "refFreq") {
                refFreq.put(nRow,atof(xmlValue)); 
          } else if (itsElement == "chanFreq") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                chanFreq.put(nRow,temp); 
          } else if (itsElement == "chanWidth") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                chanWidth.put(nRow,temp); 
          } else if (itsElement == "effectiveBw") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                effectiveBw.put(nRow,temp); 
          } else if (itsElement == "resolution") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                resolution.put(nRow,temp); 
          } else if (itsElement == "totBandwidth") {
                totBandwidth.put(nRow,atof(xmlValue)); 
          } else if (itsElement == "netSideband") {
                totBandwidth.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "assocSpectralWindowId") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                assocSpectralWindowId.put(nRow,temp); 
          } else if (itsElement == "dopplerId") {
                dopplerId.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "measFreqRef") {
                measFreqRef.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "bbcNo") {
                bbcNo.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "bbcSideband") {
                bbcSideband.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "ifConvChain") {
                ifConvChain.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "freqGroup") {
                freqGroup.put(nRow,atoi(xmlValue)); 
          } else if (itsElement == "freqGroupName") {
                freqGroupName.put(nRow,value); 
          }
	//
	//State Table
	//
            else if (itsElement == "sig") {
		if (value == "true") 
		    sig.put(nRow,true);
		else
		    sig.put(nRow,false);
          } else if (itsElement == "ref") {
		if (value == "true") 
		    ref.put(nRow,true);
		else
		    ref.put(nRow,false);
          }  else if (itsElement == "calloadNum") {
                calloadNum.put(nRow,atoi(xmlValue)); 
          }  else if (itsElement == "obsMode") {
                obsMode.put(nRow,value); 
          }  else if (itsElement == "obsIntent") {
                obsIntent.put(nRow,value); 
          }  else if (itsElement == "weight") {
                weight.put(nRow,atof(xmlValue)); 
          }
	//
	//Station Table
	//All already defined
	//

	//
	//Subscan Table
	//
             else if (itsElement == "subscanIntent") {
                subscanIntent.put(nRow,value);
          }  else if (itsElement == "numberIntegration") {
                numberIntegration.put(nRow,atoi(xmlValue));
          }  else if (itsElement == "numberSubintegration") {
		Array<int> temp;
		assignColumn(xmlValue,temp);
                numberSubintegration.put(nRow,temp);
          }  else if (itsElement == "subscanMode") {
                subscanMode.put(nRow,value);
          }
	//
	//SwitchCycle Table
	//
             else if (itsElement == "numStep") {
                numStep.put(nRow,atoi(xmlValue));
          }  else if (itsElement == "weightArray") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                weightArray.put(nRow,temp);
          }  else if (itsElement == "offsetArray") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                offsetArray.put(nRow,temp);
          }  else if (itsElement == "freqOffsetArray") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                freqOffsetArray.put(nRow,temp);
          }
	//
	//CalCurve Table
	//
             else if (itsElement == "calDataId") {
                calDataId.put(nRow,value);
          }  else if (itsElement == "calReductionId") {
                calReductionId.put(nRow,value);
          }  else if (itsElement == "antennaName") {
                antennaName.put(nRow,value);
          }  else if (itsElement == "startValidTime") {
                startValidTime.put(nRow,value);
          }  else if (itsElement == "endValidTime") {
                endValidTime.put(nRow,value);
          }  else if (itsElement == "typeCurve") {
                typeCurve.put(nRow,value);
          }  else if (itsElement == "curve") {
                Array<double>  temp;
                assignColumn(xmlValue,temp);
                curve.put(nRow,temp);
          }  else if (itsElement == "frequencyRange") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                frequencyRange.put(nRow,temp);
          }  else if (itsElement == "refAntennaName") {
                refAntennaName.put(nRow,value);
          }  else if (itsElement == "receiverBand") {
                receiverBand.put(nRow,value);
          }  else if (itsElement == "timeOrigin") {
                timeOrigin.put(nRow,value);
          }
	  
	//
	//CalData Table
	//

             else if (itsElement == "scanSet") {
		Array<int> temp;
		assignColumn(xmlValue,temp);
                scanSet.put(nRow,temp);
          }  else if (itsElement == "calType") {
                calType.put(nRow,value);
          }  else if (itsElement == "startTimeObserved") {
                startTimeObserved.put(nRow,value);
          }  else if (itsElement == "endTimeObserved") {
                endTimeObserved.put(nRow,value);
          }  else if (itsElement == "calDataType") {
                calDataType.put(nRow,value);
          }  else if (itsElement == "frequencyGroup") {
                frequencyGroup.put(nRow,atoi(xmlValue));
          }  else if (itsElement == "freqGroupName") {
                freqGroupName.put(nRow,value);
          }  else if (itsElement == "fieldCode") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                fieldCode.put(nRow,temp);
          }  else if (itsElement == "sourceCode") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                sourceCode.put(nRow,temp);
          }  else if (itsElement == "assocCalDataId") {
                assocCalDataId.put(nRow,value);
          }  else if (itsElement == "assocCalNature") {
                assocCalNature.put(nRow,value);
	  }
	//
	//CalPhase Table
	//
             else if (itsElement == "basebandName") {
                basebandName.put(nRow,value);
          }  else if (itsElement == "basebandName") {
                basebandName.put(nRow,value);
          }  else if (itsElement == "numBaseline") {
                numBaseline.put(nRow,atoi(xmlValue));
          }  else if (itsElement == "antennaNames") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
                antennaNames.put(nRow,temp);
          }  else if (itsElement == "decorrelationFactor") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                decorrelationFactor.put(nRow,temp);
          }  else if (itsElement == "uncorrPhaseRms") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                uncorrPhaseRms.put(nRow,temp);
          }  else if (itsElement == "corrPhaseRms") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                corrPhaseRms.put(nRow,temp);
          }  else if (itsElement == "statPhaseRms") {
		Array<double> temp;
		assignColumn(xmlValue,temp);
                statPhaseRms.put(nRow,temp);
          }  else if (itsElement == "corrValidity") {
		Array<bool> temp;
		assignColumn(xmlValue,temp);
                corrValidity.put(nRow,temp);
          }
	//
	//CalReduction Table
	     else if (itsElement == "numApplied") {
	      numApplied.put(nRow,atoi(xmlValue));
	   } else if (itsElement == "numParam") {
	      numParam.put(nRow,atoi(xmlValue));
	   } else if (itsElement == "timeReduced") {
	      timeReduced.put(nRow,value);
	   } else if (itsElement == "calAppliedArray") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
	        calAppliedArray.put(nRow,temp);
	   } else if (itsElement == "paramSet") {
		Array<std::string> temp;
		assignColumn(xmlValue,temp);
	        paramSet.put(nRow,temp);
	   } else if (itsElement == "messages") {
	      messages.put(nRow,value);
	   } else if (itsElement == "software") {
	      software.put(nRow,value);
	   } else if (itsElement == "softwareVersion") {
	      softwareVersion.put(nRow,value);
	   } else if (itsElement == "invalidConditions") {
	      invalidConditions.put(nRow,value);
           }
	//
	//CalSeeing Table
	//
	     else if (itsElement == "numBaseLength") {
	      numBaseLength.put(nRow,atoi(xmlValue));
	   } else if (itsElement == "baseLength") {
	      Array<double> temp;
	      assignColumn(xmlValue,temp);
	      baseLength.put(nRow,temp);
	   } else if (itsElement == "seeing") {
	      seeing.put(nRow,atof(xmlValue));
	   } else if (itsElement == "seeingFrequency") {
	      seeingFrequency.put(nRow,atof(xmlValue));
	   } else if (itsElement == "seeingFreqBandwidth") {
	      seeingFreqBandwidth.put(nRow,atof(xmlValue));
	   } else if (itsElement == "exponent") {
	      exponent.put(nRow,atof(xmlValue));
           }
	//
	//CalAtmosphere Table
	//
	     else if (itsElement == "numFreq") {
	      numFreq.put(nRow,atoi(xmlValue));
	   } else if (itsElement == "frequencySpectrum") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      frequencySpectrum.put(nRow,temp);
	   } else if (itsElement == "syscalType") {
	      syscalType.put(nRow,value);
	   } else if (itsElement == "tSysSpectrum") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tSysSpectrum.put(nRow,temp);
	   } else if (itsElement == "tRecSpectrum") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tRecSpectrum.put(nRow,temp);
	   } else if (itsElement == "tAtmSpectrum") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tAtmSpectrum.put(nRow,temp);
	   } else if (itsElement == "tauSpectrum") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tauSpectrum.put(nRow,temp);
	   } else if (itsElement == "sbGainSpectrum") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      sbGainSpectrum.put(nRow,temp);
	   } else if (itsElement == "forwardEffSpectrum") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      forwardEffSpectrum.put(nRow,temp);
	   } else if (itsElement == "groundPressure") {
	      groundPressure.put(nRow,atof(xmlValue));
	   } else if (itsElement == "groundTemperature") {
	      groundTemperature.put(nRow,atof(xmlValue));
	   } else if (itsElement == "groundRelHumidity") {
	      groundRelHumidity.put(nRow,atof(xmlValue));
	   } else if (itsElement == "tSys") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tSys.put(nRow,temp);
	   } else if (itsElement == "tRec") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tRec.put(nRow,temp);
	   } else if (itsElement == "tAtm") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tAtm.put(nRow,temp);
	   } else if (itsElement == "sbGain") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      sbGain.put(nRow,temp);
	   } else if (itsElement == "forwardEfficiency") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      forwardEfficiency.put(nRow,temp);
	   } else if (itsElement == "tau") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      tau.put(nRow,temp);
           }
	//
	//CalAmpli Table
	//
	     else if (itsElement == "apertureEfficiencyError") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      apertureEfficiencyError.put(nRow,temp);
	   } else if (itsElement == "uncorrectedApertureEfficiency") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      uncorrectedApertureEfficiency.put(nRow,temp);
	   } else if (itsElement == "correctedApertureEfficiency") {
	      Array<double> temp;
              assignColumn(xmlValue,temp);
	      correctedApertureEfficiency.put(nRow,temp);
	   } else if (itsElement == "correctionValidity") {
	      Array<bool> temp;
              assignColumn(xmlValue,temp);
	      correctionValidity.put(nRow,temp);
           }
        //
        //CalBandpass Table
        //
             else if (itsElement == "freqLimits") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              freqLimits.put(nRow,temp);
           } else if (itsElement == "numPhasePoly") {
              numPhasePoly.put(nRow,atoi(xmlValue));
           } else if (itsElement == "numAmpliPoly") {
              numAmpliPoly.put(nRow,atoi(xmlValue));
           } else if (itsElement == "phaseCurve") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              phaseCurve.put(nRow,temp);
           } else if (itsElement == "ampliCurve") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              ampliCurve.put(nRow,temp);
           }
        //
        //AlmaRadiometer Table
        //
             else if (itsElement == "modeId") {
	      modeId.put(nRow,value);
           } else if (itsElement == "numBand") {
	      numBand.put(nRow,atoi(xmlValue));
           }
        //
        //CalDelay Table
        //
             else if (itsElement == "delayOffset") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              delayOffset.put(nRow,temp);
           } else if (itsElement == "delayError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              delayError.put(nRow,temp);
           } else if (itsElement == "crossDelayOffset") {
	      crossDelayOffset.put(nRow,atof(xmlValue));
           } else if (itsElement == "crossDelayOffsetError") {
	      crossDelayOffsetError.put(nRow,atof(xmlValue));
           }
        //
        //CalDevice Table
        //
             else if (itsElement == "numCalload") {
	      numCalload.put(nRow,atoi(xmlValue));
           } else if (itsElement == "noiseCal") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              noiseCal.put(nRow,temp);
           } else if (itsElement == "temperatureLoad") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              temperatureLoad.put(nRow,temp);
           } else if (itsElement == "calEff") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              calEff.put(nRow,temp);
           }
        //
        //CalFlux Table
        //
             else if (itsElement == "numStokes") {
	      numStokes.put(nRow,atoi(xmlValue));
           } else if (itsElement == "Stokes") {
              Array<int> temp;
              assignColumn(xmlValue,temp);
              Stokes.put(nRow,temp);
           } else if (itsElement == "frequencyWidth") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              frequencyWidth.put(nRow,temp);
           } else if (itsElement == "flux") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              flux.put(nRow,temp);
           } else if (itsElement == "fluxError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              fluxError.put(nRow,temp);
           } else if (itsElement == "fluxMethod") {
	      fluxMethod.put(nRow,value);
           } else if (itsElement == "size") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              size.put(nRow,temp);
           } else if (itsElement == "sizeError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              sizeError.put(nRow,temp);
           } else if (itsElement == "PA") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              PA.put(nRow,temp);
           } else if (itsElement == "PAError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              PAError.put(nRow,temp);
           }
        //
        //CalFocus Table
        //
             else if (itsElement == "offset") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              offset.put(nRow,temp);
           } else if (itsElement == "error") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              error.put(nRow,temp);
           } else if (itsElement == "method") {
	      method.put(nRow,value);
           } else if (itsElement == "pointingDirection") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              pointingDirection.put(nRow,temp);
           } else if (itsElement == "wasFixed") {
              Array<bool> temp;
              assignColumn(xmlValue,temp);
              wasFixed.put(nRow,temp);
           }
        //
        //CalFocus Table
        //
             else if (itsElement == "numCoeff") {
	      numCoeff.put(nRow,atoi(xmlValue));
           } else if (itsElement == "focusRMS") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              focusRMS.put(nRow,temp);
           } else if (itsElement == "coeffName") {
              Array<std::string> temp;
              assignColumn(xmlValue,temp);
              coeffName.put(nRow,temp);
           } else if (itsElement == "coeffFormula") {
              Array<std::string> temp;
              assignColumn(xmlValue,temp);
              coeffFormula.put(nRow,temp);
           } else if (itsElement == "coeffValue") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              coeffValue.put(nRow,temp);
           } else if (itsElement == "coeffError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              coeffError.put(nRow,temp);
           } else if (itsElement == "coeffFixed") {
              Array<bool> temp;
              assignColumn(xmlValue,temp);
              coeffFixed.put(nRow,temp);
           } else if (itsElement == "focusModel") {
	      focusModel.put(nRow,value);
           } else if (itsElement == "numSourceObs") {
	      numSourceObs.put(nRow,atoi(xmlValue));
           }
        //
        //CalGain Table
        //
             else if (itsElement == "gain") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              gain.put(nRow,temp);
           } else if (itsElement == "gainValid") {
              Array<bool> temp;
              assignColumn(xmlValue,temp);
              gainValid.put(nRow,temp);
           } else if (itsElement == "fit") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              fit.put(nRow,temp);
           } else if (itsElement == "fitWeight") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              fitWeight.put(nRow,temp);
           } else if (itsElement == "totalGainValid") {
	      if (value=="true")
                 numSourceObs.put(nRow,true);
	      else
                 numSourceObs.put(nRow,false);
           } else if (itsElement == "totalFit") {
	      totalFit.put(nRow,atof(xmlValue));
           } else if (itsElement == "totalFitWeight") {
	      totalFitWeight.put(nRow,atof(xmlValue));
           }
        //
        //CalHolography Table
        //
             else if (itsElement == "numScrew") {
	      numScrew.put(nRow,atoi(xmlValue));
           } else if (itsElement == "focusPosition") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              focusPosition.put(nRow,temp);
           } else if (itsElement == "rawRms") {
	      rawRms.put(nRow,atof(xmlValue));
           } else if (itsElement == "screwName") {
              Array<std::string> temp;
              assignColumn(xmlValue,temp);
              screwName.put(nRow,temp);
           } else if (itsElement == "screwMotion") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              screwMotion.put(nRow,temp);
           } else if (itsElement == "screwMotionError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              screwMotionError.put(nRow,temp);
           } else if (itsElement == "panelModes") {
	      panelModes.put(nRow,atoi(xmlValue));
           } else if (itsElement == "beamMapUID") {
	      beamMapUID.put(nRow,value);
           } else if (itsElement == "surfaceMapUID") {
	      surfaceMapUID.put(nRow,value);
           }
        //
        //CalPointing Table
        //
             else if (itsElement == "collError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              collError.put(nRow,temp);
           } else if (itsElement == "collOffset") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              collOffset.put(nRow,temp);
           } else if (itsElement == "pointingMethod") {
              pointingMethod.put(nRow,value);
           } else if (itsElement == "mode") {
              mode.put(nRow,value);
           } else if (itsElement == "beamWidth") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              beamWidth.put(nRow,temp);
           } else if (itsElement == "beamWidthError") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              beamWidthError.put(nRow,temp);
           } else if (itsElement == "beamPA") {
              beamPA.put(nRow,atof(xmlValue));
           } else if (itsElement == "beamPAError") {
              beamPAError.put(nRow,atof(xmlValue));
           } else if (itsElement == "peakIntensity") {
              peakIntensity.put(nRow,atof(xmlValue));
           } else if (itsElement == "peakIntensityError") {
              peakIntensityError.put(nRow,atof(xmlValue));
           }
        //
        //CalPointingModel Table
        //
             else if (itsElement == "numObs") {
              numObs.put(nRow,atoi(xmlValue));
           } else if (itsElement == "numFormula") {
              numFormula.put(nRow,atoi(xmlValue));
           } else if (itsElement == "azimuthRms") {
              azimuthRms.put(nRow,atof(xmlValue));
           } else if (itsElement == "elevationRms") {
              elevationRms.put(nRow,atof(xmlValue));
           } else if (itsElement == "skyRms") {
              skyRms.put(nRow,atof(xmlValue));
           } else if (itsElement == "coeffVal") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              coeffVal.put(nRow,temp);
           } else if (itsElement == "pointingModel") {
              pointingModel.put(nRow,value);
           }
        //
        //CalPosition Table
        //
             else if (itsElement == "positionOffset") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              positionOffset.put(nRow,temp);
           } else if (itsElement == "positionErr") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              positionErr.put(nRow,temp);
           } else if (itsElement == "delayRms") {
              delayRms.put(nRow,value);
           } else if (itsElement == "phaseRms") {
		     if (xmlTableName=="CalPositionTable")
                        phaseRms.put(nRow,atof(xmlValue));
                     else if (xmlTableName=="SeeingTable"){
			Array<int> temp;
			assignColumn(xmlValue,temp);
			phaseRmsAUX.put(nRow,temp);
                     }
           } else if (itsElement == "axesOffset") {
              axesOffset.put(nRow,atof(xmlValue));
           } else if (itsElement == "axesOffsetFixed") {
	      if (value=="true")
                 axesOffsetFixed.put(nRow,true);
	      else
                 axesOffsetFixed.put(nRow,false);
           } else if (itsElement == "axesOffsetErr") {
              axesOffsetErr.put(nRow,atof(xmlValue));
           } else if (itsElement == "positionMethod") {
              positionMethod.put(nRow,value);
           } else if (itsElement == "refAntennaNames") {
              Array<std::string> temp;
              assignColumn(xmlValue,temp);
              refAntennaNames.put(nRow,temp);
           }
        //
        //CalPrimaryBeam Table
        //
             else if (itsElement == "numPixelX") {
              numPixelX.put(nRow,atoi(xmlValue));
           } else if (itsElement == "numPixelY") {
              numPixelY.put(nRow,atoi(xmlValue));
           } else if (itsElement == "refX") {
              refX.put(nRow,atof(xmlValue));
           } else if (itsElement == "refY") {
              refY.put(nRow,atof(xmlValue));
           } else if (itsElement == "valX") {
              valX.put(nRow,atof(xmlValue));
           } else if (itsElement == "valY") {
              valY.put(nRow,atof(xmlValue));
           } else if (itsElement == "incX") {
              incX.put(nRow,atof(xmlValue));
           } else if (itsElement == "incY") {
              incY.put(nRow,atof(xmlValue));
           } else if (itsElement == "amplitude") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              amplitude.put(nRow,temp);
           } else if (itsElement == "phase") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              phase.put(nRow,temp);
           }
        //
        //CalWVR Table
        //
             else if (itsElement == "WVRMethod") {
              WVRMethod.put(nRow,value);
           } else if (itsElement == "pathCoeff") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              pathCoeff.put(nRow,temp);
           }
        //
        //Doppler Table
        //
             else if (itsElement == "transitionIndex") {
              transitionIndex.put(nRow,atoi(xmlValue));
           } else if (itsElement == "velDef") {
              velDef.put(nRow,atof(xmlValue));
           }
        //
        //Doppler Table
        //
             else if (itsElement == "ephemerisId") {
              ephemerisId.put(nRow,value);
           }
        //
        //Observation Table
        //
             else if (itsElement == "observationId") {
              observationId.put(nRow,value);
           }
        //
        //FlagCmd Table
        //
             else if (itsElement == "reason") {
              reason.put(nRow,value);
           } else if (itsElement == "level") {
              level.put(nRow,atoi(xmlValue));
           } else if (itsElement == "severity") {
              severity.put(nRow,atoi(xmlValue));
           } else if (itsElement == "applied") {
	      if (value=="true")
                 applied.put(nRow,true);
	      else
                 applied.put(nRow,false);
           } else if (itsElement == "command") {
              command.put(nRow,value);
           }
        //
        //FocusModel Table
        //
             else if (itsElement == "focusModelId") {
              focusModelId.put(nRow,value);
           } else if (itsElement == "xFocusPosition") {
              xFocusPosition.put(nRow,atof(xmlValue));
           } else if (itsElement == "yFocusPosition") {
              yFocusPosition.put(nRow,atof(xmlValue));
           } else if (itsElement == "zFocusPosition") {
              zFocusPosition.put(nRow,atof(xmlValue));
           } else if (itsElement == "focusTracking") {
              focusTracking.put(nRow,atof(xmlValue));
           } else if (itsElement == "xFocusOffset") {
              xFocusOffset.put(nRow,atof(xmlValue));
           } else if (itsElement == "yFocusOffset") {
              yFocusOffset.put(nRow,atof(xmlValue));
           } else if (itsElement == "zFocusOffset") {
              zFocusOffset.put(nRow,atof(xmlValue));
           }
        //
        //GainTracking Table
        //
             else if (itsElement == "attenuator") {
              attenuator.put(nRow,atof(xmlValue));
           } else if (itsElement == "delayoff1") {
              delayoff1.put(nRow,value);
           } else if (itsElement == "delayoff2") {
              delayoff2.put(nRow,value);
           } else if (itsElement == "phaseoff1") {
              phaseoff1.put(nRow,atof(xmlValue));
           } else if (itsElement == "phaseoff2") {
              phaseoff2.put(nRow,atof(xmlValue));
           } else if (itsElement == "rateoff1") {
              rateoff1.put(nRow,atof(xmlValue));
           } else if (itsElement == "rateoff2") {
              rateoff2.put(nRow,atof(xmlValue));
           } else if (itsElement == "samplingLevel") {
              samplingLevel.put(nRow,atof(xmlValue));
           } else if (itsElement == "phaseRefOffset") {
              phaseRefOffset.put(nRow,atof(xmlValue));
           }
        //
        //History Table
        //
             else if (itsElement == "message") {
              message.put(nRow,value);
           } else if (itsElement == "priority") {
              priority.put(nRow,value);
           } else if (itsElement == "origin") {
              origin.put(nRow,value);
           } else if (itsElement == "objectId") {
              objectId.put(nRow,value);
           } else if (itsElement == "application") {
              application.put(nRow,value);
           } else if (itsElement == "cliCommand") {
              cliCommand.put(nRow,value);
           } else if (itsElement == "appParms") {
              appParms.put(nRow,value);
           }
        //
        //Holography Table
        //
             else if (itsElement == "holographyId") {
              holographyId.put(nRow,value);
           } else if (itsElement == "distance") {
              distance.put(nRow,atof(xmlValue));
           } else if (itsElement == "focus") {
              focus.put(nRow,atof(xmlValue));
           }
        //
        //Pointing Table
        //
             else if (itsElement == "pointingModelId") {
              pointingModelId.put(nRow,atoi(xmlValue));
           } else if (itsElement == "target") {
	      Array<double> temp;
	      assignColumn(xmlValue,temp);
              target.put(nRow,temp);
           } else if (itsElement == "encoder") {
	      Array<double> temp;
	      assignColumn(xmlValue,temp);
              encoder.put(nRow,temp);
           } else if (itsElement == "pointingTracking") {
	      if (value=="true")
                 pointingTracking.put(nRow,true);
	      else
                 pointingTracking.put(nRow,false);
           } else if (itsElement == "sourceOffset") {
	      Array<double> temp;
	      assignColumn(xmlValue,temp);
              sourceOffset.put(nRow,temp);
           } else if (itsElement == "phaseTracking") {
	      if (value=="true")
                 phaseTracking.put(nRow,true);
	      else
                 phaseTracking.put(nRow,false);
           } else if (itsElement == "overTheTop") {
	      if (value=="true")
                 overTheTop.put(nRow,true);
	      else
                 overTheTop.put(nRow,false);
           }
        //
        //SourceParameter Table
        //
             else if (itsElement == "numDep") {
              numDep.put(nRow,atoi(xmlValue));
           } else if (itsElement == "stokeParameter") {
              Array<int> temp;
              assignColumn(xmlValue,temp);
              stokeParameter.put(nRow,temp);
           } else if (itsElement == "frequencyInterval") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              frequencyInterval.put(nRow,temp);
           } else if (itsElement == "fluxErr") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              fluxErr.put(nRow,temp);
           } else if (itsElement == "positionAngle") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              positionAngle.put(nRow,temp);
           } else if (itsElement == "sizeErr") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              sizeErr.put(nRow,temp);
           } else if (itsElement == "positionAngleErr") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              positionAngleErr.put(nRow,temp);
           } else if (itsElement == "depSourceParameterId") {
              Array<int> temp;
              assignColumn(xmlValue,temp);
              depSourceParameterId.put(nRow,temp);
           }
        //
        //SourceParameter Table
        //
             else if (itsElement == "squareLawDetectorId") {
              squareLawDetectorId.put(nRow,value);
           } else if (itsElement == "bandType") {
              bandType.put(nRow,value);
           }
        //
        //SourceParameter Table
        //
             else if (itsElement == "numLoad") {
              numLoad.put(nRow,atoi(xmlValue));
           } else if (itsElement == "calLoad") {
              Array<int> temp;
              assignColumn(xmlValue,temp);
              calLoad.put(nRow,temp);
           } else if (itsElement == "feff") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              feff.put(nRow,temp);
           } else if (itsElement == "aeff") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              aeff.put(nRow,temp);
           } else if (itsElement == "phaseDiff") {
              phaseDiff.put(nRow,atof(xmlValue));
           } else if (itsElement == "sbgain") {
              sbgain.put(nRow,atof(xmlValue));
           } else if (itsElement == "tcal") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tcal.put(nRow,temp);
           } else if (itsElement == "trx") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              trx.put(nRow,temp);
           } else if (itsElement == "tsky") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tsky.put(nRow,temp);
           } else if (itsElement == "tant") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tant.put(nRow,temp);
           } else if (itsElement == "tantTsys") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tantTsys.put(nRow,temp);
           } else if (itsElement == "pwvPath") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              pwvPath.put(nRow,temp);
           } else if (itsElement == "dpwvPath") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              dpwvPath.put(nRow,temp);
           } else if (itsElement == "feffSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              feffSpectrum.put(nRow,temp);
           } else if (itsElement == "sbgainSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              sbgainSpectrum.put(nRow,temp);
           } else if (itsElement == "tauSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tauSpectrum.put(nRow,temp);
           } else if (itsElement == "tcalSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tcalSpectrum.put(nRow,temp);
           } else if (itsElement == "trxSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              trxSpectrum.put(nRow,temp);
           } else if (itsElement == "tskySpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tskySpectrum.put(nRow,temp);
           } else if (itsElement == "tsysSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tsysSpectrum.put(nRow,temp);
           } else if (itsElement == "tantSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tantSpectrum.put(nRow,temp);
           } else if (itsElement == "tantTsysSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              tantTsysSpectrum.put(nRow,temp);
           } else if (itsElement == "pwvPathSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              pwvPathSpectrum.put(nRow,temp);
           } else if (itsElement == "dpwvPathSpectrum") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              dpwvPathSpectrum.put(nRow,temp);
           } else if (itsElement == "numPolyFreq") {
              numPolyFreq.put(nRow,atoi(xmlValue));
           } else if (itsElement == "freqOrigin") {
              freqOrigin.put(nRow,atof(xmlValue));
           } else if (itsElement == "delayCurve") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              delayCurve.put(nRow,temp);
           } else if (itsElement == "bandpassCurve") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              bandpassCurve.put(nRow,temp);
           } else if (itsElement == "phasediffFlag") {
	      if (value=="true")
                 phasediffFlag.put(nRow,true);
	      else
                 phasediffFlag.put(nRow,false);
           } else if (itsElement == "sbgainFlag") {
	      if (value=="true")
                 sbgainFlag.put(nRow,true);
	      else
                 sbgainFlag.put(nRow,false);
           } else if (itsElement == "tauFlag") {
	      if (value=="true")
                 tauFlag.put(nRow,true);
	      else
                 tauFlag.put(nRow,false);
           } else if (itsElement == "tcalFlag") {
	      if (value=="true")
                 tcalFlag.put(nRow,true);
	      else
                 tcalFlag.put(nRow,false);
           } else if (itsElement == "trxFlag") {
	      if (value=="true")
                 trxFlag.put(nRow,true);
	      else
                 trxFlag.put(nRow,false);
           } else if (itsElement == "tskyFlag") {
	      if (value=="true")
                 tskyFlag.put(nRow,true);
	      else
                 tskyFlag.put(nRow,false);
           } else if (itsElement == "tsysFlag") {
	      if (value=="true")
                 tsysFlag.put(nRow,true);
	      else
                 tsysFlag.put(nRow,false);
           } else if (itsElement == "tantFlag") {
	      if (value=="true")
                 tantFlag.put(nRow,true);
	      else
                 tantFlag.put(nRow,false);
           } else if (itsElement == "tantTsysFlag") {
	      if (value=="true")
                 tantTsysFlag.put(nRow,true);
	      else
                 tantTsysFlag.put(nRow,false);
           } else if (itsElement == "pwvPathFlag") {
	      if (value=="true")
                 pwvPathFlag.put(nRow,true);
	      else
                 pwvPathFlag.put(nRow,false);
           }
	//
	//TotalPower Table
	//
             else if (itsElement == "floatData") {
              Array<double> temp;
              assignColumn(xmlValue,temp);
              floatData.put(nRow,temp);
           }
	//
	//WVMCal Table
	//
             else if (itsElement == "calibrationMode") {
              calibrationMode.put(nRow,value);
           } else if (itsElement == "operationMode") {
              operationMode.put(nRow,value);
           } else if (itsElement == "wvrefModel") {
              wvrefModel.put(nRow,atof(xmlValue));
           }
        //
        //Weather Table
        //
             else if (itsElement == "pressure") {
              pressure.put(nRow,atof(xmlValue));
           } else if (itsElement == "relHumidity") {
              relHumidity.put(nRow,atof(xmlValue));
           } else if (itsElement == "windDirection") {
              windDirection.put(nRow,atof(xmlValue));
           } else if (itsElement == "windSpeed") {
              windSpeed.put(nRow,atof(xmlValue));
           } else if (itsElement == "windMax") {
              windMax.put(nRow,atof(xmlValue));
           } else if (itsElement == "pressureFlag") {
	      if (value=="true")
                 pressureFlag.put(nRow,true);
	      else
                 pressureFlag.put(nRow,false);
           } else if (itsElement == "relHumidityFlag") {
	      if (value=="true")
                 relHumidityFlag.put(nRow,true);
	      else
                 relHumidityFlag.put(nRow,false);
           } else if (itsElement == "temperatureFlag") {
	      if (value=="true")
                 temperatureFlag.put(nRow,true);
	      else
                 temperatureFlag.put(nRow,false);
           } else if (itsElement == "windDirectionFlag") {
	      if (value=="true")
                 windDirectionFlag.put(nRow,true);
	      else
                 windDirectionFlag.put(nRow,false);
           } else if (itsElement == "windSpeedFlag") {
	      if (value=="true")
                 windSpeedFlag.put(nRow,true);
	      else
                 windSpeedFlag.put(nRow,false);
           } else if (itsElement == "windMaxFlag") {
	      if (value=="true")
                 windMaxFlag.put(nRow,true);
	      else
                 windMaxFlag.put(nRow,false);
           } else if (itsElement == "dewPoint") {
              dewPoint.put(nRow,atof(xmlValue));
           } else if (itsElement == "dewPointFlag") {
	      if (value=="true")
                 dewPointFlag.put(nRow,true);
	      else
                 dewPointFlag.put(nRow,false);
           }
	//
	//ASDM Table
	//
             else if (itsElement == "Name") {
              Name.put(nRow,value);
	      cout << "value: " <<  value <<endl;
           } else if (itsElement == "NumberRows") {
              NumberRows.put(nRow,atoi(xmlValue));
	      cout << "value: " <<  value <<endl;
           }



  
        }
	XMLString::release(&xmlValue);
}

void asdmCasaSaxHandler::fatalError(const SAXParseException& exception) 
{ 
	char* message = XMLString::transcode(exception.getMessage()); 
	cerr << "Fatal Error: " << message 
		<< " at line: " << exception.getLineNumber() 
		<< endl; 
} 


}
