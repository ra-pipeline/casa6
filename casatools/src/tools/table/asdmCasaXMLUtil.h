#ifndef CASAXMLUTILS_H
#define CASAXMLUTILS_H

#include <string>

//*
//The decoding was change from the original CasaXMLUtil.
//Here I am interested in parsing ASDM XML tables, which
//have different structure. All the work is done by asdmCasaSaXHandler class
//
//P. C. Cortes, July 2007
//
namespace casacore{

class Record;
class Table;
}

namespace casa {


class asdmCasaXMLUtil {
   public :
	asdmCasaXMLUtil();
	~asdmCasaXMLUtil();
	bool toCasaRecord(casacore::Record &outRec, std::string &xml);
	bool fromCasaRecord(std::string &outXML, const casacore::Record &theRecord);
	bool readXMLFile(casacore::Table &outTab, const std::string &xmlFile, const std::string &tableName);
	bool writeXMLFile(const std::string &xmlFile, const casacore::Record &inRec);
	void setRecord(casacore::Record &aRec);
};

}
#endif
