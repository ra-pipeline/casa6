
/*
 * ALMA - Atacama Large Millimeter Array
 * (c) European Southern Observatory, 2002
 * (c) Associated Universities Inc., 2002
 * Copyright by ESO (in the framework of the ALMA collaboration),
 * Copyright by AUI (in the framework of the ALMA collaboration),
 * All rights reserved.
 * 
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 * 
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY, without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 * 
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston,
 * MA 02111-1307  USA
 *
 * Warning!
 *  -------------------------------------------------------------------- 
 * | This is generated code!  Do not modify this file.                  |
 * | If you do, all changes will be lost when the file is re-generated. |
 *  --------------------------------------------------------------------
 *
 * File PostProcessingRow.cpp
 */
 
#include <vector>
#include <set>

#include <alma/ASDM/ASDM.h>
#include <alma/ASDM/PostProcessingRow.h>
#include <alma/ASDM/PostProcessingTable.h>

#include <alma/ASDM/SpectralWindowTable.h>
#include <alma/ASDM/SpectralWindowRow.h>

#include <alma/ASDM/ExecBlockTable.h>
#include <alma/ASDM/ExecBlockRow.h>
	

using asdm::ASDM;
using asdm::PostProcessingRow;
using asdm::PostProcessingTable;

using asdm::SpectralWindowTable;
using asdm::SpectralWindowRow;

using asdm::ExecBlockTable;
using asdm::ExecBlockRow;


#include <alma/ASDM/Parser.h>

#include <alma/ASDM/EnumerationParser.h>
#include <alma/ASDM/ASDMValuesParser.h>
 
#include <alma/ASDM/InvalidArgumentException.h>

using namespace std;

namespace asdm {
	PostProcessingRow::~PostProcessingRow() {
	}

	/**
	 * Return the table to which this row belongs.
	 */
	PostProcessingTable &PostProcessingRow::getTable() const {
		return table;
	}

	bool PostProcessingRow::isAdded() const {
		return hasBeenAdded;
	}	

	void PostProcessingRow::isAdded(bool added) {
		hasBeenAdded = added;
	}
	
#ifndef WITHOUT_ACS
	using asdmIDL::PostProcessingRowIDL;
#endif
	
#ifndef WITHOUT_ACS
	/**
	 * Return this row in the form of an IDL struct.
	 * @return The values of this row as a PostProcessingRowIDL struct.
	 */
	PostProcessingRowIDL *PostProcessingRow::toIDL() const {
		PostProcessingRowIDL *x = new PostProcessingRowIDL ();
		
		// Fill the IDL structure.
	
		
	
  		
		
		
			
		x->postProcessingId = postProcessingId.toIDLTag();
			
		
	

	
  		
		
		
			
				
		x->intent = intent;
 				
 			
		
	

	
  		
		
		x->descriptionExists = descriptionExists;
		
		
			
				
		x->description = CORBA::string_dup(description.c_str());
				
 			
		
	

	
  		
		
		x->numSpectralWindowExists = numSpectralWindowExists;
		
		
			
				
		x->numSpectralWindow = numSpectralWindow;
 				
 			
		
	

	
  		
		
		x->numScanExists = numScanExists;
		
		
			
				
		x->numScan = numScan;
 				
 			
		
	

	
  		
		
		x->scanNumberExists = scanNumberExists;
		
		
			
		x->scanNumber.length(scanNumber.size());
		for (unsigned int i = 0; i < scanNumber.size(); ++i) {
			
				
			x->scanNumber[i] = scanNumber.at(i);
	 			
	 		
	 	}
			
		
	

	
  		
		
		x->calibrationStrategyExists = calibrationStrategyExists;
		
		
			
				
		x->calibrationStrategy = CORBA::string_dup(calibrationStrategy.c_str());
				
 			
		
	

	
	
		
	
  	
 		
 		
		x->execBlockIdExists = execBlockIdExists;
		
		
		
		x->execBlockId.length(execBlockId.size());
		for (unsigned int i = 0; i < execBlockId.size(); ++i) {
			
			x->execBlockId[i] = execBlockId.at(i).toIDLTag();
			
	 	}
	 	 		
  	

	
  	
 		
 		
		x->spectralWindowIdExists = spectralWindowIdExists;
		
		
		
		x->spectralWindowId.length(spectralWindowId.size());
		for (unsigned int i = 0; i < spectralWindowId.size(); ++i) {
			
			x->spectralWindowId[i] = spectralWindowId.at(i).toIDLTag();
			
	 	}
	 	 		
  	

	
		
	

	

		
		return x;
	
	}
	
	void PostProcessingRow::toIDL(asdmIDL::PostProcessingRowIDL& x) const {
		// Set the x's fields.
	
		
	
  		
		
		
			
		x.postProcessingId = postProcessingId.toIDLTag();
			
		
	

	
  		
		
		
			
				
		x.intent = intent;
 				
 			
		
	

	
  		
		
		x.descriptionExists = descriptionExists;
		
		
			
				
		x.description = CORBA::string_dup(description.c_str());
				
 			
		
	

	
  		
		
		x.numSpectralWindowExists = numSpectralWindowExists;
		
		
			
				
		x.numSpectralWindow = numSpectralWindow;
 				
 			
		
	

	
  		
		
		x.numScanExists = numScanExists;
		
		
			
				
		x.numScan = numScan;
 				
 			
		
	

	
  		
		
		x.scanNumberExists = scanNumberExists;
		
		
			
		x.scanNumber.length(scanNumber.size());
		for (unsigned int i = 0; i < scanNumber.size(); ++i) {
			
				
			x.scanNumber[i] = scanNumber.at(i);
	 			
	 		
	 	}
			
		
	

	
  		
		
		x.calibrationStrategyExists = calibrationStrategyExists;
		
		
			
				
		x.calibrationStrategy = CORBA::string_dup(calibrationStrategy.c_str());
				
 			
		
	

	
	
		
	
  	
 		
 		
		x.execBlockIdExists = execBlockIdExists;
		
		
		
		x.execBlockId.length(execBlockId.size());
		for (unsigned int i = 0; i < execBlockId.size(); ++i) {
			
			x.execBlockId[i] = execBlockId.at(i).toIDLTag();
			
	 	}
	 	 		
  	

	
  	
 		
 		
		x.spectralWindowIdExists = spectralWindowIdExists;
		
		
		
		x.spectralWindowId.length(spectralWindowId.size());
		for (unsigned int i = 0; i < spectralWindowId.size(); ++i) {
			
			x.spectralWindowId[i] = spectralWindowId.at(i).toIDLTag();
			
	 	}
	 	 		
  	

	
		
	

	

	
	}
#endif
	

#ifndef WITHOUT_ACS
	/**
	 * Fill the values of this row from the IDL struct PostProcessingRowIDL.
	 * @param x The IDL struct containing the values used to fill this row.
	 */
	void PostProcessingRow::setFromIDL (PostProcessingRowIDL x){
		try {
		// Fill the values from x.
	
		
	
		
		
			
		setPostProcessingId(Tag (x.postProcessingId));
			
 		
		
	

	
		
		
			
		setIntent(x.intent);
  			
 		
		
	

	
		
		descriptionExists = x.descriptionExists;
		if (x.descriptionExists) {
		
		
			
		setDescription(string (x.description));
			
 		
		
		}
		
	

	
		
		numSpectralWindowExists = x.numSpectralWindowExists;
		if (x.numSpectralWindowExists) {
		
		
			
		setNumSpectralWindow(x.numSpectralWindow);
  			
 		
		
		}
		
	

	
		
		numScanExists = x.numScanExists;
		if (x.numScanExists) {
		
		
			
		setNumScan(x.numScan);
  			
 		
		
		}
		
	

	
		
		scanNumberExists = x.scanNumberExists;
		if (x.scanNumberExists) {
		
		
			
		scanNumber .clear();
		for (unsigned int i = 0; i <x.scanNumber.length(); ++i) {
			
			scanNumber.push_back(x.scanNumber[i]);
  			
		}
			
  		
		
		}
		
	

	
		
		calibrationStrategyExists = x.calibrationStrategyExists;
		if (x.calibrationStrategyExists) {
		
		
			
		setCalibrationStrategy(string (x.calibrationStrategy));
			
 		
		
		}
		
	

	
	
		
	
		
		execBlockIdExists = x.execBlockIdExists;
		if (x.execBlockIdExists) {
		
		execBlockId .clear();
		for (unsigned int i = 0; i <x.execBlockId.length(); ++i) {
			
			execBlockId.push_back(Tag (x.execBlockId[i]));
			
		}
		
		}
		
  	

	
		
		spectralWindowIdExists = x.spectralWindowIdExists;
		if (x.spectralWindowIdExists) {
		
		spectralWindowId .clear();
		for (unsigned int i = 0; i <x.spectralWindowId.length(); ++i) {
			
			spectralWindowId.push_back(Tag (x.spectralWindowId[i]));
			
		}
		
		}
		
  	

	
		
	

	

		} catch (const IllegalAccessException &err) {
			throw ConversionException (err.getMessage(),"PostProcessing");
		}
	}
#endif
	
	/**
	 * Return this row in the form of an XML string.
	 * @return The values of this row as an XML string.
	 */
	string PostProcessingRow::toXML() const {
		string buf;
		buf.append("<row> \n");
		
	
		
  	
 		
		
		Parser::toXML(postProcessingId, "postProcessingId", buf);
		
		
	

  	
 		
		
			buf.append(EnumerationParser::toXML("intent", intent));
		
		
	

  	
 		
		if (descriptionExists) {
		
		
		Parser::toXML(description, "description", buf);
		
		
		}
		
	

  	
 		
		if (numSpectralWindowExists) {
		
		
		Parser::toXML(numSpectralWindow, "numSpectralWindow", buf);
		
		
		}
		
	

  	
 		
		if (numScanExists) {
		
		
		Parser::toXML(numScan, "numScan", buf);
		
		
		}
		
	

  	
 		
		if (scanNumberExists) {
		
		
		Parser::toXML(scanNumber, "scanNumber", buf);
		
		
		}
		
	

  	
 		
		if (calibrationStrategyExists) {
		
		
		Parser::toXML(calibrationStrategy, "calibrationStrategy", buf);
		
		
		}
		
	

	
	
		
  	
 		
		if (execBlockIdExists) {
		
		
		Parser::toXML(execBlockId, "execBlockId", buf);
		
		
		}
		
	

  	
 		
		if (spectralWindowIdExists) {
		
		
		Parser::toXML(spectralWindowId, "spectralWindowId", buf);
		
		
		}
		
	

	
		
	

	

		
		buf.append("</row>\n");
		return buf;
	}

	/**
	 * Fill the values of this row from an XML string 
	 * that was produced by the toXML() method.
	 * @param x The XML string being used to set the values of this row.
	 */
	void PostProcessingRow::setFromXML (string rowDoc) {
		Parser row(rowDoc);
		string s = "";
		try {
	
		
	
  		
			
	  	setPostProcessingId(Parser::getTag("postProcessingId","PostProcessing",rowDoc));
			
		
	

	
		
		
		
		intent = EnumerationParser::getPostProcessingIntent("intent","PostProcessing",rowDoc);
		
		
		
	

	
  		
        if (row.isStr("<description>")) {
			
	  		setDescription(Parser::getString("description","PostProcessing",rowDoc));
			
		}
 		
	

	
  		
        if (row.isStr("<numSpectralWindow>")) {
			
	  		setNumSpectralWindow(Parser::getInteger("numSpectralWindow","PostProcessing",rowDoc));
			
		}
 		
	

	
  		
        if (row.isStr("<numScan>")) {
			
	  		setNumScan(Parser::getInteger("numScan","PostProcessing",rowDoc));
			
		}
 		
	

	
  		
        if (row.isStr("<scanNumber>")) {
			
								
	  		setScanNumber(Parser::get1DInteger("scanNumber","PostProcessing",rowDoc));
	  			
	  		
		}
 		
	

	
  		
        if (row.isStr("<calibrationStrategy>")) {
			
	  		setCalibrationStrategy(Parser::getString("calibrationStrategy","PostProcessing",rowDoc));
			
		}
 		
	

	
	
		
	
  		
  		if (row.isStr("<execBlockId>")) {
  			setExecBlockId(Parser::get1DTag("execBlockId","PostProcessing",rowDoc));  		
  		}
  		
  	

	
  		
  		if (row.isStr("<spectralWindowId>")) {
  			setSpectralWindowId(Parser::get1DTag("spectralWindowId","PostProcessing",rowDoc));  		
  		}
  		
  	

	
		
	

	

		} catch (const IllegalAccessException &err) {
			throw ConversionException (err.getMessage(),"PostProcessing");
		}
	}
	
	void PostProcessingRow::toBin(EndianOSStream& eoss) {
	
	
	
	
		
	postProcessingId.toBin(eoss);
		
	

	
	
		
					
		eoss.writeString(CPostProcessingIntent::name(intent));
			/* eoss.writeInt(intent); */
				
		
	


	
	
	eoss.writeBoolean(descriptionExists);
	if (descriptionExists) {
	
	
	
		
						
			eoss.writeString(description);
				
		
	

	}

	eoss.writeBoolean(numSpectralWindowExists);
	if (numSpectralWindowExists) {
	
	
	
		
						
			eoss.writeInt(numSpectralWindow);
				
		
	

	}

	eoss.writeBoolean(numScanExists);
	if (numScanExists) {
	
	
	
		
						
			eoss.writeInt(numScan);
				
		
	

	}

	eoss.writeBoolean(scanNumberExists);
	if (scanNumberExists) {
	
	
	
		
		
			
		eoss.writeInt((int) scanNumber.size());
		for (unsigned int i = 0; i < scanNumber.size(); i++)
				
			eoss.writeInt(scanNumber.at(i));
				
				
						
		
	

	}

	eoss.writeBoolean(calibrationStrategyExists);
	if (calibrationStrategyExists) {
	
	
	
		
						
			eoss.writeString(calibrationStrategy);
				
		
	

	}

	eoss.writeBoolean(spectralWindowIdExists);
	if (spectralWindowIdExists) {
	
	
	
		
	Tag::toBin(spectralWindowId, eoss);
		
	

	}

	eoss.writeBoolean(execBlockIdExists);
	if (execBlockIdExists) {
	
	
	
		
	Tag::toBin(execBlockId, eoss);
		
	

	}

	}
	
void PostProcessingRow::postProcessingIdFromBin(EndianIStream& eis) {
		
	
		
		
		postProcessingId =  Tag::fromBin(eis);
		
	
	
}
void PostProcessingRow::intentFromBin(EndianIStream& eis) {
		
	
	
		
			
		intent = CPostProcessingIntent::literal(eis.readString());
			
		
	
	
}

void PostProcessingRow::descriptionFromBin(EndianIStream& eis) {
		
	descriptionExists = eis.readBoolean();
	if (descriptionExists) {
		
	
	
		
			
		description =  eis.readString();
			
		
	

	}
	
}
void PostProcessingRow::numSpectralWindowFromBin(EndianIStream& eis) {
		
	numSpectralWindowExists = eis.readBoolean();
	if (numSpectralWindowExists) {
		
	
	
		
			
		numSpectralWindow =  eis.readInt();
			
		
	

	}
	
}
void PostProcessingRow::numScanFromBin(EndianIStream& eis) {
		
	numScanExists = eis.readBoolean();
	if (numScanExists) {
		
	
	
		
			
		numScan =  eis.readInt();
			
		
	

	}
	
}
void PostProcessingRow::scanNumberFromBin(EndianIStream& eis) {
		
	scanNumberExists = eis.readBoolean();
	if (scanNumberExists) {
		
	
	
		
			
	
		scanNumber.clear();
		
		unsigned int scanNumberDim1 = eis.readInt();
		for (unsigned int  i = 0 ; i < scanNumberDim1; i++)
			
			scanNumber.push_back(eis.readInt());
			
	

		
	

	}
	
}
void PostProcessingRow::calibrationStrategyFromBin(EndianIStream& eis) {
		
	calibrationStrategyExists = eis.readBoolean();
	if (calibrationStrategyExists) {
		
	
	
		
			
		calibrationStrategy =  eis.readString();
			
		
	

	}
	
}
void PostProcessingRow::spectralWindowIdFromBin(EndianIStream& eis) {
		
	spectralWindowIdExists = eis.readBoolean();
	if (spectralWindowIdExists) {
		
	
		
		
			
	
	spectralWindowId = Tag::from1DBin(eis);	
	

		
	

	}
	
}
void PostProcessingRow::execBlockIdFromBin(EndianIStream& eis) {
		
	execBlockIdExists = eis.readBoolean();
	if (execBlockIdExists) {
		
	
		
		
			
	
	execBlockId = Tag::from1DBin(eis);	
	

		
	

	}
	
}
	
	
	PostProcessingRow* PostProcessingRow::fromBin(EndianIStream& eis, PostProcessingTable& table, const vector<string>& attributesSeq) {
		PostProcessingRow* row = new  PostProcessingRow(table);
		
		map<string, PostProcessingAttributeFromBin>::iterator iter ;
		for (unsigned int i = 0; i < attributesSeq.size(); i++) {
			iter = row->fromBinMethods.find(attributesSeq.at(i));
			if (iter != row->fromBinMethods.end()) {
				(row->*(row->fromBinMethods[ attributesSeq.at(i) ] ))(eis);			
			}
			else {
				BinaryAttributeReaderFunctor* functorP = table.getUnknownAttributeBinaryReader(attributesSeq.at(i));
				if (functorP)
					(*functorP)(eis);
				else
					throw ConversionException("There is not method to read an attribute '"+attributesSeq.at(i)+"'.", "PostProcessingTable");
			}
				
		}				
		return row;
	}

	//
	// A collection of methods to set the value of the attributes from their textual value in the XML representation
	// of one row.
	//
	
	// Convert a string into an Tag 
	void PostProcessingRow::postProcessingIdFromText(const string & s) {
		 
          
		postProcessingId = ASDMValuesParser::parse<Tag>(s);
          
		
	}
	
	
	// Convert a string into an PostProcessingIntent 
	void PostProcessingRow::intentFromText(const string & s) {
		 
          
		intent = ASDMValuesParser::parse<PostProcessingIntentMod::PostProcessingIntent>(s);
          
		
	}
	

	
	// Convert a string into an String 
	void PostProcessingRow::descriptionFromText(const string & s) {
		descriptionExists = true;
		 
          
		description = ASDMValuesParser::parse<string>(s);
          
		
	}
	
	
	// Convert a string into an int 
	void PostProcessingRow::numSpectralWindowFromText(const string & s) {
		numSpectralWindowExists = true;
		 
          
		numSpectralWindow = ASDMValuesParser::parse<int>(s);
          
		
	}
	
	
	// Convert a string into an int 
	void PostProcessingRow::numScanFromText(const string & s) {
		numScanExists = true;
		 
          
		numScan = ASDMValuesParser::parse<int>(s);
          
		
	}
	
	
	// Convert a string into an int 
	void PostProcessingRow::scanNumberFromText(const string & s) {
		scanNumberExists = true;
		 
          
		scanNumber = ASDMValuesParser::parse1D<int>(s);
          
		
	}
	
	
	// Convert a string into an String 
	void PostProcessingRow::calibrationStrategyFromText(const string & s) {
		calibrationStrategyExists = true;
		 
          
		calibrationStrategy = ASDMValuesParser::parse<string>(s);
          
		
	}
	
	
	// Convert a string into an Tag 
	void PostProcessingRow::spectralWindowIdFromText(const string & s) {
		spectralWindowIdExists = true;
		 
          
		spectralWindowId = ASDMValuesParser::parse1D<Tag>(s);
          
		
	}
	
	
	// Convert a string into an Tag 
	void PostProcessingRow::execBlockIdFromText(const string & s) {
		execBlockIdExists = true;
		 
          
		execBlockId = ASDMValuesParser::parse1D<Tag>(s);
          
		
	}
	
	
	
	void PostProcessingRow::fromText(const std::string& attributeName, const std::string&  t) {
		map<string, PostProcessingAttributeFromText>::iterator iter;
		if ((iter = fromTextMethods.find(attributeName)) == fromTextMethods.end())
			throw ConversionException("I do not know what to do with '"+attributeName+"' and its content '"+t+"' (while parsing an XML document)", "PostProcessingTable");
		(this->*(iter->second))(t);
	}
			
	////////////////////////////////////////////////
	// Intrinsic Table Attributes getters/setters //
	////////////////////////////////////////////////
	
	

	
 	/**
 	 * Get postProcessingId.
 	 * @return postProcessingId as Tag
 	 */
 	Tag PostProcessingRow::getPostProcessingId() const {
	
  		return postProcessingId;
 	}

 	/**
 	 * Set postProcessingId with the specified Tag.
 	 * @param postProcessingId The Tag value to which postProcessingId is to be set.
 	 
 	
 		
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 	
 	 */
 	void PostProcessingRow::setPostProcessingId (Tag postProcessingId)  {
  	
  	
  		if (hasBeenAdded) {
 		
			throw IllegalAccessException("postProcessingId", "PostProcessing");
		
  		}
  	
 		this->postProcessingId = postProcessingId;
	
 	}
	
	

	

	
 	/**
 	 * Get intent.
 	 * @return intent as PostProcessingIntentMod::PostProcessingIntent
 	 */
 	PostProcessingIntentMod::PostProcessingIntent PostProcessingRow::getIntent() const {
	
  		return intent;
 	}

 	/**
 	 * Set intent with the specified PostProcessingIntentMod::PostProcessingIntent.
 	 * @param intent The PostProcessingIntentMod::PostProcessingIntent value to which intent is to be set.
 	 
 	
 		
 	 */
 	void PostProcessingRow::setIntent (PostProcessingIntentMod::PostProcessingIntent intent)  {
  	
  	
  		if (hasBeenAdded) {
 		
  		}
  	
 		this->intent = intent;
	
 	}
	
	

	
	/**
	 * The attribute description is optional. Return true if this attribute exists.
	 * @return true if and only if the description attribute exists. 
	 */
	bool PostProcessingRow::isDescriptionExists() const {
		return descriptionExists;
	}
	

	
 	/**
 	 * Get description, which is optional.
 	 * @return description as std::string
 	 * @throw IllegalAccessException If description does not exist.
 	 */
 	std::string PostProcessingRow::getDescription() const  {
		if (!descriptionExists) {
			throw IllegalAccessException("description", "PostProcessing");
		}
	
  		return description;
 	}

 	/**
 	 * Set description with the specified std::string.
 	 * @param description The std::string value to which description is to be set.
 	 
 	
 	 */
 	void PostProcessingRow::setDescription (std::string description) {
	
 		this->description = description;
	
		descriptionExists = true;
	
 	}
	
	
	/**
	 * Mark description, which is an optional field, as non-existent.
	 */
	void PostProcessingRow::clearDescription () {
		descriptionExists = false;
	}
	

	
	/**
	 * The attribute numSpectralWindow is optional. Return true if this attribute exists.
	 * @return true if and only if the numSpectralWindow attribute exists. 
	 */
	bool PostProcessingRow::isNumSpectralWindowExists() const {
		return numSpectralWindowExists;
	}
	

	
 	/**
 	 * Get numSpectralWindow, which is optional.
 	 * @return numSpectralWindow as int
 	 * @throw IllegalAccessException If numSpectralWindow does not exist.
 	 */
 	int PostProcessingRow::getNumSpectralWindow() const  {
		if (!numSpectralWindowExists) {
			throw IllegalAccessException("numSpectralWindow", "PostProcessing");
		}
	
  		return numSpectralWindow;
 	}

 	/**
 	 * Set numSpectralWindow with the specified int.
 	 * @param numSpectralWindow The int value to which numSpectralWindow is to be set.
 	 
 	
 	 */
 	void PostProcessingRow::setNumSpectralWindow (int numSpectralWindow) {
	
 		this->numSpectralWindow = numSpectralWindow;
	
		numSpectralWindowExists = true;
	
 	}
	
	
	/**
	 * Mark numSpectralWindow, which is an optional field, as non-existent.
	 */
	void PostProcessingRow::clearNumSpectralWindow () {
		numSpectralWindowExists = false;
	}
	

	
	/**
	 * The attribute numScan is optional. Return true if this attribute exists.
	 * @return true if and only if the numScan attribute exists. 
	 */
	bool PostProcessingRow::isNumScanExists() const {
		return numScanExists;
	}
	

	
 	/**
 	 * Get numScan, which is optional.
 	 * @return numScan as int
 	 * @throw IllegalAccessException If numScan does not exist.
 	 */
 	int PostProcessingRow::getNumScan() const  {
		if (!numScanExists) {
			throw IllegalAccessException("numScan", "PostProcessing");
		}
	
  		return numScan;
 	}

 	/**
 	 * Set numScan with the specified int.
 	 * @param numScan The int value to which numScan is to be set.
 	 
 	
 	 */
 	void PostProcessingRow::setNumScan (int numScan) {
	
 		this->numScan = numScan;
	
		numScanExists = true;
	
 	}
	
	
	/**
	 * Mark numScan, which is an optional field, as non-existent.
	 */
	void PostProcessingRow::clearNumScan () {
		numScanExists = false;
	}
	

	
	/**
	 * The attribute scanNumber is optional. Return true if this attribute exists.
	 * @return true if and only if the scanNumber attribute exists. 
	 */
	bool PostProcessingRow::isScanNumberExists() const {
		return scanNumberExists;
	}
	

	
 	/**
 	 * Get scanNumber, which is optional.
 	 * @return scanNumber as std::vector<int >
 	 * @throw IllegalAccessException If scanNumber does not exist.
 	 */
 	std::vector<int > PostProcessingRow::getScanNumber() const  {
		if (!scanNumberExists) {
			throw IllegalAccessException("scanNumber", "PostProcessing");
		}
	
  		return scanNumber;
 	}

 	/**
 	 * Set scanNumber with the specified std::vector<int >.
 	 * @param scanNumber The std::vector<int > value to which scanNumber is to be set.
 	 
 	
 	 */
 	void PostProcessingRow::setScanNumber (std::vector<int > scanNumber) {
	
 		this->scanNumber = scanNumber;
	
		scanNumberExists = true;
	
 	}
	
	
	/**
	 * Mark scanNumber, which is an optional field, as non-existent.
	 */
	void PostProcessingRow::clearScanNumber () {
		scanNumberExists = false;
	}
	

	
	/**
	 * The attribute calibrationStrategy is optional. Return true if this attribute exists.
	 * @return true if and only if the calibrationStrategy attribute exists. 
	 */
	bool PostProcessingRow::isCalibrationStrategyExists() const {
		return calibrationStrategyExists;
	}
	

	
 	/**
 	 * Get calibrationStrategy, which is optional.
 	 * @return calibrationStrategy as std::string
 	 * @throw IllegalAccessException If calibrationStrategy does not exist.
 	 */
 	std::string PostProcessingRow::getCalibrationStrategy() const  {
		if (!calibrationStrategyExists) {
			throw IllegalAccessException("calibrationStrategy", "PostProcessing");
		}
	
  		return calibrationStrategy;
 	}

 	/**
 	 * Set calibrationStrategy with the specified std::string.
 	 * @param calibrationStrategy The std::string value to which calibrationStrategy is to be set.
 	 
 	
 	 */
 	void PostProcessingRow::setCalibrationStrategy (std::string calibrationStrategy) {
	
 		this->calibrationStrategy = calibrationStrategy;
	
		calibrationStrategyExists = true;
	
 	}
	
	
	/**
	 * Mark calibrationStrategy, which is an optional field, as non-existent.
	 */
	void PostProcessingRow::clearCalibrationStrategy () {
		calibrationStrategyExists = false;
	}
	

	
	///////////////////////////////////////////////
	// Extrinsic Table Attributes getters/setters//
	///////////////////////////////////////////////
	
	
	/**
	 * The attribute execBlockId is optional. Return true if this attribute exists.
	 * @return true if and only if the execBlockId attribute exists. 
	 */
	bool PostProcessingRow::isExecBlockIdExists() const {
		return execBlockIdExists;
	}
	

	
 	/**
 	 * Get execBlockId, which is optional.
 	 * @return execBlockId as std::vector<Tag> 
 	 * @throw IllegalAccessException If execBlockId does not exist.
 	 */
 	std::vector<Tag>  PostProcessingRow::getExecBlockId() const  {
		if (!execBlockIdExists) {
			throw IllegalAccessException("execBlockId", "PostProcessing");
		}
	
  		return execBlockId;
 	}

 	/**
 	 * Set execBlockId with the specified std::vector<Tag> .
 	 * @param execBlockId The std::vector<Tag>  value to which execBlockId is to be set.
 	 
 	
 	 */
 	void PostProcessingRow::setExecBlockId (std::vector<Tag>  execBlockId) {
	
 		this->execBlockId = execBlockId;
	
		execBlockIdExists = true;
	
 	}
	
	
	/**
	 * Mark execBlockId, which is an optional field, as non-existent.
	 */
	void PostProcessingRow::clearExecBlockId () {
		execBlockIdExists = false;
	}
	

	
	/**
	 * The attribute spectralWindowId is optional. Return true if this attribute exists.
	 * @return true if and only if the spectralWindowId attribute exists. 
	 */
	bool PostProcessingRow::isSpectralWindowIdExists() const {
		return spectralWindowIdExists;
	}
	

	
 	/**
 	 * Get spectralWindowId, which is optional.
 	 * @return spectralWindowId as std::vector<Tag> 
 	 * @throw IllegalAccessException If spectralWindowId does not exist.
 	 */
 	std::vector<Tag>  PostProcessingRow::getSpectralWindowId() const  {
		if (!spectralWindowIdExists) {
			throw IllegalAccessException("spectralWindowId", "PostProcessing");
		}
	
  		return spectralWindowId;
 	}

 	/**
 	 * Set spectralWindowId with the specified std::vector<Tag> .
 	 * @param spectralWindowId The std::vector<Tag>  value to which spectralWindowId is to be set.
 	 
 	
 	 */
 	void PostProcessingRow::setSpectralWindowId (std::vector<Tag>  spectralWindowId) {
	
 		this->spectralWindowId = spectralWindowId;
	
		spectralWindowIdExists = true;
	
 	}
	
	
	/**
	 * Mark spectralWindowId, which is an optional field, as non-existent.
	 */
	void PostProcessingRow::clearSpectralWindowId () {
		spectralWindowIdExists = false;
	}
	


	//////////////////////////////////////
	// Links Attributes getters/setters //
	//////////////////////////////////////
	
	
 		
 	/**
 	 * Set spectralWindowId[i] with the specified Tag.
 	 * @param i The index in spectralWindowId where to set the Tag value.
 	 * @param spectralWindowId The Tag value to which spectralWindowId[i] is to be set. 
 	 * @throws OutOfBoundsException
  	 */
  	void PostProcessingRow::setSpectralWindowId (int i, Tag spectralWindowId) {
  		if ((i < 0) || (i > ((int) this->spectralWindowId.size())))
  			throw OutOfBoundsException("Index out of bounds during a set operation on attribute spectralWindowId in table PostProcessingTable");
  		std::vector<Tag> ::iterator iter = this->spectralWindowId.begin();
  		int j = 0;
  		while (j < i) {
  			j++; iter++;
  		}
  		this->spectralWindowId.insert(this->spectralWindowId.erase(iter), spectralWindowId); 	
  	}
 			
	
	
	
		
/**
 * Append a Tag to spectralWindowId.
 * @param id the Tag to be appended to spectralWindowId
 */
 void PostProcessingRow::addSpectralWindowId(Tag id){
 	spectralWindowId.push_back(id);
}

/**
 * Append an array of Tag to spectralWindowId.
 * @param id an array of Tag to be appended to spectralWindowId
 */
 void PostProcessingRow::addSpectralWindowId(const std::vector<Tag> & id) {
 	for (unsigned int i=0; i < id.size(); i++)
 		spectralWindowId.push_back(id.at(i));
 }
 

 /**
  * Returns the Tag stored in spectralWindowId at position i.
  *
  */
 const Tag PostProcessingRow::getSpectralWindowId(int i) {
 	return spectralWindowId.at(i);
 }
 
 /**
  * Returns the SpectralWindowRow linked to this row via the Tag stored in spectralWindowId
  * at position i.
  */
 SpectralWindowRow* PostProcessingRow::getSpectralWindowUsingSpectralWindowId(int i) {
 	return table.getContainer().getSpectralWindow().getRowByKey(spectralWindowId.at(i));
 } 
 
 /**
  * Returns the vector of SpectralWindowRow* linked to this row via the Tags stored in spectralWindowId
  *
  */
 vector<SpectralWindowRow *> PostProcessingRow::getSpectralWindowsUsingSpectralWindowId() {
 	vector<SpectralWindowRow *> result;
 	for (unsigned int i = 0; i < spectralWindowId.size(); i++)
 		result.push_back(table.getContainer().getSpectralWindow().getRowByKey(spectralWindowId.at(i)));
 		
 	return result;
 }
  

	

	
 		
 	/**
 	 * Set execBlockId[i] with the specified Tag.
 	 * @param i The index in execBlockId where to set the Tag value.
 	 * @param execBlockId The Tag value to which execBlockId[i] is to be set. 
 	 * @throws OutOfBoundsException
  	 */
  	void PostProcessingRow::setExecBlockId (int i, Tag execBlockId) {
  		if ((i < 0) || (i > ((int) this->execBlockId.size())))
  			throw OutOfBoundsException("Index out of bounds during a set operation on attribute execBlockId in table PostProcessingTable");
  		std::vector<Tag> ::iterator iter = this->execBlockId.begin();
  		int j = 0;
  		while (j < i) {
  			j++; iter++;
  		}
  		this->execBlockId.insert(this->execBlockId.erase(iter), execBlockId); 	
  	}
 			
	
	
	
		
/**
 * Append a Tag to execBlockId.
 * @param id the Tag to be appended to execBlockId
 */
 void PostProcessingRow::addExecBlockId(Tag id){
 	execBlockId.push_back(id);
}

/**
 * Append an array of Tag to execBlockId.
 * @param id an array of Tag to be appended to execBlockId
 */
 void PostProcessingRow::addExecBlockId(const std::vector<Tag> & id) {
 	for (unsigned int i=0; i < id.size(); i++)
 		execBlockId.push_back(id.at(i));
 }
 

 /**
  * Returns the Tag stored in execBlockId at position i.
  *
  */
 const Tag PostProcessingRow::getExecBlockId(int i) {
 	return execBlockId.at(i);
 }
 
 /**
  * Returns the ExecBlockRow linked to this row via the Tag stored in execBlockId
  * at position i.
  */
 ExecBlockRow* PostProcessingRow::getExecBlockUsingExecBlockId(int i) {
 	return table.getContainer().getExecBlock().getRowByKey(execBlockId.at(i));
 } 
 
 /**
  * Returns the vector of ExecBlockRow* linked to this row via the Tags stored in execBlockId
  *
  */
 vector<ExecBlockRow *> PostProcessingRow::getExecBlocksUsingExecBlockId() {
 	vector<ExecBlockRow *> result;
 	for (unsigned int i = 0; i < execBlockId.size(); i++)
 		result.push_back(table.getContainer().getExecBlock().getRowByKey(execBlockId.at(i)));
 		
 	return result;
 }
  

	

	
	/**
	 * Create a PostProcessingRow.
	 * <p>
	 * This constructor is private because only the
	 * table can create rows.  All rows know the table
	 * to which they belong.
	 * @param table The table to which this row belongs.
	 */ 
	PostProcessingRow::PostProcessingRow (PostProcessingTable &t) : table(t) {
		hasBeenAdded = false;
		
	
	

	

	
		descriptionExists = false;
	

	
		numSpectralWindowExists = false;
	

	
		numScanExists = false;
	

	
		scanNumberExists = false;
	

	
		calibrationStrategyExists = false;
	

	
	
		execBlockIdExists = false;
	

	
		spectralWindowIdExists = false;
	

	
	
	
	

	
// This attribute is scalar and has an enumeration type. Let's initialize it to some valid value (the 1st of the enumeration).		
intent = CPostProcessingIntent::from_int(0);
	

	

	

	

	

	

	
	
	 fromBinMethods["postProcessingId"] = &PostProcessingRow::postProcessingIdFromBin; 
	 fromBinMethods["intent"] = &PostProcessingRow::intentFromBin; 
		
	
	 fromBinMethods["description"] = &PostProcessingRow::descriptionFromBin; 
	 fromBinMethods["numSpectralWindow"] = &PostProcessingRow::numSpectralWindowFromBin; 
	 fromBinMethods["numScan"] = &PostProcessingRow::numScanFromBin; 
	 fromBinMethods["scanNumber"] = &PostProcessingRow::scanNumberFromBin; 
	 fromBinMethods["calibrationStrategy"] = &PostProcessingRow::calibrationStrategyFromBin; 
	 fromBinMethods["spectralWindowId"] = &PostProcessingRow::spectralWindowIdFromBin; 
	 fromBinMethods["execBlockId"] = &PostProcessingRow::execBlockIdFromBin; 
	
	
	
	
				 
	fromTextMethods["postProcessingId"] = &PostProcessingRow::postProcessingIdFromText;
		 
	
				 
	fromTextMethods["intent"] = &PostProcessingRow::intentFromText;
		 
	

	 
				
	fromTextMethods["description"] = &PostProcessingRow::descriptionFromText;
		 	
	 
				
	fromTextMethods["numSpectralWindow"] = &PostProcessingRow::numSpectralWindowFromText;
		 	
	 
				
	fromTextMethods["numScan"] = &PostProcessingRow::numScanFromText;
		 	
	 
				
	fromTextMethods["scanNumber"] = &PostProcessingRow::scanNumberFromText;
		 	
	 
				
	fromTextMethods["calibrationStrategy"] = &PostProcessingRow::calibrationStrategyFromText;
		 	
	 
				
	fromTextMethods["spectralWindowId"] = &PostProcessingRow::spectralWindowIdFromText;
		 	
	 
				
	fromTextMethods["execBlockId"] = &PostProcessingRow::execBlockIdFromText;
		 	
		
	}
	
	PostProcessingRow::PostProcessingRow (PostProcessingTable &t, PostProcessingRow *row) : table(t) {
		hasBeenAdded = false;
		
		if (row == 0) {
	
	
	

	

	
		descriptionExists = false;
	

	
		numSpectralWindowExists = false;
	

	
		numScanExists = false;
	

	
		scanNumberExists = false;
	

	
		calibrationStrategyExists = false;
	

	
	
		execBlockIdExists = false;
	

	
		spectralWindowIdExists = false;
	
		
		}
		else {
	
		
			postProcessingId = row->postProcessingId;
		
		
		
		
			intent = row->intent;
		
		
		
		
		if (row->descriptionExists) {
			description = row->description;		
			descriptionExists = true;
		}
		else
			descriptionExists = false;
		
		if (row->numSpectralWindowExists) {
			numSpectralWindow = row->numSpectralWindow;		
			numSpectralWindowExists = true;
		}
		else
			numSpectralWindowExists = false;
		
		if (row->numScanExists) {
			numScan = row->numScan;		
			numScanExists = true;
		}
		else
			numScanExists = false;
		
		if (row->scanNumberExists) {
			scanNumber = row->scanNumber;		
			scanNumberExists = true;
		}
		else
			scanNumberExists = false;
		
		if (row->calibrationStrategyExists) {
			calibrationStrategy = row->calibrationStrategy;		
			calibrationStrategyExists = true;
		}
		else
			calibrationStrategyExists = false;
		
		if (row->spectralWindowIdExists) {
			spectralWindowId = row->spectralWindowId;		
			spectralWindowIdExists = true;
		}
		else
			spectralWindowIdExists = false;
		
		if (row->execBlockIdExists) {
			execBlockId = row->execBlockId;		
			execBlockIdExists = true;
		}
		else
			execBlockIdExists = false;
		
		}
		
		 fromBinMethods["postProcessingId"] = &PostProcessingRow::postProcessingIdFromBin; 
		 fromBinMethods["intent"] = &PostProcessingRow::intentFromBin; 
			
	
		 fromBinMethods["description"] = &PostProcessingRow::descriptionFromBin; 
		 fromBinMethods["numSpectralWindow"] = &PostProcessingRow::numSpectralWindowFromBin; 
		 fromBinMethods["numScan"] = &PostProcessingRow::numScanFromBin; 
		 fromBinMethods["scanNumber"] = &PostProcessingRow::scanNumberFromBin; 
		 fromBinMethods["calibrationStrategy"] = &PostProcessingRow::calibrationStrategyFromBin; 
		 fromBinMethods["spectralWindowId"] = &PostProcessingRow::spectralWindowIdFromBin; 
		 fromBinMethods["execBlockId"] = &PostProcessingRow::execBlockIdFromBin; 
			
	}

	
	bool PostProcessingRow::compareNoAutoInc(PostProcessingIntentMod::PostProcessingIntent intent) {
		bool result;
		result = true;
		
	
		
		result = result && (this->intent == intent);
		
		if (!result) return false;
	

		return result;
	}	
	
	
	
	bool PostProcessingRow::compareRequiredValue(PostProcessingIntentMod::PostProcessingIntent intent) {
		bool result;
		result = true;
		
	
		if (!(this->intent == intent)) return false;
	

		return result;
	}
	
	
	/**
	 * Return true if all required attributes of the value part are equal to their homologues
	 * in x and false otherwise.
	 *

	 * @param x a pointer on the PostProcessingRow whose required attributes of the value part 

	 * will be compared with those of this.
	 * @return a boolean.
	 */
	bool PostProcessingRow::equalByRequiredValue(PostProcessingRow*  x ) {
		
			
		if (this->intent != x->intent) return false;
			
		
		return true;
	}	
	
/*
	 map<string, PostProcessingAttributeFromBin> PostProcessingRow::initFromBinMethods() {
		map<string, PostProcessingAttributeFromBin> result;
		
		result["postProcessingId"] = &PostProcessingRow::postProcessingIdFromBin;
		result["intent"] = &PostProcessingRow::intentFromBin;
		
		
		result["description"] = &PostProcessingRow::descriptionFromBin;
		result["numSpectralWindow"] = &PostProcessingRow::numSpectralWindowFromBin;
		result["numScan"] = &PostProcessingRow::numScanFromBin;
		result["scanNumber"] = &PostProcessingRow::scanNumberFromBin;
		result["calibrationStrategy"] = &PostProcessingRow::calibrationStrategyFromBin;
		result["spectralWindowId"] = &PostProcessingRow::spectralWindowIdFromBin;
		result["execBlockId"] = &PostProcessingRow::execBlockIdFromBin;
			
		
		return result;	
	}
*/	
} // End namespace asdm
 
