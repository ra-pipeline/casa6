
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
 * File ModulationRow.cpp
 */
 
#include <vector>
#include <set>

#include <alma/ASDM/ASDM.h>
#include <alma/ASDM/ModulationRow.h>
#include <alma/ASDM/ModulationTable.h>

#include <alma/ASDM/AntennaTable.h>
#include <alma/ASDM/AntennaRow.h>

#include <alma/ASDM/SpectralWindowTable.h>
#include <alma/ASDM/SpectralWindowRow.h>
	

using asdm::ASDM;
using asdm::ModulationRow;
using asdm::ModulationTable;

using asdm::AntennaTable;
using asdm::AntennaRow;

using asdm::SpectralWindowTable;
using asdm::SpectralWindowRow;


#include <alma/ASDM/Parser.h>

#include <alma/ASDM/EnumerationParser.h>
#include <alma/ASDM/ASDMValuesParser.h>
 
#include <alma/ASDM/InvalidArgumentException.h>

using namespace std;

namespace asdm {
	ModulationRow::~ModulationRow() {
	}

	/**
	 * Return the table to which this row belongs.
	 */
	ModulationTable &ModulationRow::getTable() const {
		return table;
	}

	bool ModulationRow::isAdded() const {
		return hasBeenAdded;
	}	

	void ModulationRow::isAdded(bool added) {
		hasBeenAdded = added;
	}
	
#ifndef WITHOUT_ACS
	using asdmIDL::ModulationRowIDL;
#endif
	
#ifndef WITHOUT_ACS
	/**
	 * Return this row in the form of an IDL struct.
	 * @return The values of this row as a ModulationRowIDL struct.
	 */
	ModulationRowIDL *ModulationRow::toIDL() const {
		ModulationRowIDL *x = new ModulationRowIDL ();
		
		// Fill the IDL structure.
	
		
	
  		
		
		
			
				
		x->receiverId = receiverId;
 				
 			
		
	

	
  		
		
		
			
		x->timeInterval = timeInterval.toIDLArrayTimeInterval();
			
		
	

	
  		
		
		
			
		x->localOscillatorOffset = localOscillatorOffset.toIDLFrequency();
			
		
	

	
  		
		
		
			
				
		x->walsh180enabled = walsh180enabled;
 				
 			
		
	

	
  		
		
		
			
				
		x->walsh90enabled = walsh90enabled;
 				
 			
		
	

	
  		
		
		x->walsh180indexExists = walsh180indexExists;
		
		
			
				
		x->walsh180index = walsh180index;
 				
 			
		
	

	
  		
		
		x->walsh90indexExists = walsh90indexExists;
		
		
			
				
		x->walsh90index = walsh90index;
 				
 			
		
	

	
	
		
	
  	
 		
		
	 	
			
		x->antennaId = antennaId.toIDLTag();
			
	 	 		
  	

	
  	
 		
		
	 	
			
		x->spectralWindowId = spectralWindowId.toIDLTag();
			
	 	 		
  	

	
		
	

	

		
		return x;
	
	}
	
	void ModulationRow::toIDL(asdmIDL::ModulationRowIDL& x) const {
		// Set the x's fields.
	
		
	
  		
		
		
			
				
		x.receiverId = receiverId;
 				
 			
		
	

	
  		
		
		
			
		x.timeInterval = timeInterval.toIDLArrayTimeInterval();
			
		
	

	
  		
		
		
			
		x.localOscillatorOffset = localOscillatorOffset.toIDLFrequency();
			
		
	

	
  		
		
		
			
				
		x.walsh180enabled = walsh180enabled;
 				
 			
		
	

	
  		
		
		
			
				
		x.walsh90enabled = walsh90enabled;
 				
 			
		
	

	
  		
		
		x.walsh180indexExists = walsh180indexExists;
		
		
			
				
		x.walsh180index = walsh180index;
 				
 			
		
	

	
  		
		
		x.walsh90indexExists = walsh90indexExists;
		
		
			
				
		x.walsh90index = walsh90index;
 				
 			
		
	

	
	
		
	
  	
 		
		
	 	
			
		x.antennaId = antennaId.toIDLTag();
			
	 	 		
  	

	
  	
 		
		
	 	
			
		x.spectralWindowId = spectralWindowId.toIDLTag();
			
	 	 		
  	

	
		
	

	

	
	}
#endif
	

#ifndef WITHOUT_ACS
	/**
	 * Fill the values of this row from the IDL struct ModulationRowIDL.
	 * @param x The IDL struct containing the values used to fill this row.
	 */
	void ModulationRow::setFromIDL (ModulationRowIDL x){
		try {
		// Fill the values from x.
	
		
	
		
		
			
		setReceiverId(x.receiverId);
  			
 		
		
	

	
		
		
			
		setTimeInterval(ArrayTimeInterval (x.timeInterval));
			
 		
		
	

	
		
		
			
		setLocalOscillatorOffset(Frequency (x.localOscillatorOffset));
			
 		
		
	

	
		
		
			
		setWalsh180enabled(x.walsh180enabled);
  			
 		
		
	

	
		
		
			
		setWalsh90enabled(x.walsh90enabled);
  			
 		
		
	

	
		
		walsh180indexExists = x.walsh180indexExists;
		if (x.walsh180indexExists) {
		
		
			
		setWalsh180index(x.walsh180index);
  			
 		
		
		}
		
	

	
		
		walsh90indexExists = x.walsh90indexExists;
		if (x.walsh90indexExists) {
		
		
			
		setWalsh90index(x.walsh90index);
  			
 		
		
		}
		
	

	
	
		
	
		
		
			
		setAntennaId(Tag (x.antennaId));
			
 		
		
	

	
		
		
			
		setSpectralWindowId(Tag (x.spectralWindowId));
			
 		
		
	

	
		
	

	

		} catch (const IllegalAccessException &err) {
			throw ConversionException (err.getMessage(),"Modulation");
		}
	}
#endif
	
	/**
	 * Return this row in the form of an XML string.
	 * @return The values of this row as an XML string.
	 */
	string ModulationRow::toXML() const {
		string buf;
		buf.append("<row> \n");
		
	
		
  	
 		
		
		Parser::toXML(receiverId, "receiverId", buf);
		
		
	

  	
 		
		
		Parser::toXML(timeInterval, "timeInterval", buf);
		
		
	

  	
 		
		
		Parser::toXML(localOscillatorOffset, "localOscillatorOffset", buf);
		
		
	

  	
 		
		
		Parser::toXML(walsh180enabled, "walsh180enabled", buf);
		
		
	

  	
 		
		
		Parser::toXML(walsh90enabled, "walsh90enabled", buf);
		
		
	

  	
 		
		if (walsh180indexExists) {
		
		
		Parser::toXML(walsh180index, "walsh180index", buf);
		
		
		}
		
	

  	
 		
		if (walsh90indexExists) {
		
		
		Parser::toXML(walsh90index, "walsh90index", buf);
		
		
		}
		
	

	
	
		
  	
 		
		
		Parser::toXML(antennaId, "antennaId", buf);
		
		
	

  	
 		
		
		Parser::toXML(spectralWindowId, "spectralWindowId", buf);
		
		
	

	
		
	

	

		
		buf.append("</row>\n");
		return buf;
	}

	/**
	 * Fill the values of this row from an XML string 
	 * that was produced by the toXML() method.
	 * @param x The XML string being used to set the values of this row.
	 */
	void ModulationRow::setFromXML (string rowDoc) {
		Parser row(rowDoc);
		string s = "";
		try {
	
		
	
  		
			
	  	setReceiverId(Parser::getInteger("receiverId","Modulation",rowDoc));
			
		
	

	
  		
			
	  	setTimeInterval(Parser::getArrayTimeInterval("timeInterval","Modulation",rowDoc));
			
		
	

	
  		
			
	  	setLocalOscillatorOffset(Parser::getFrequency("localOscillatorOffset","Modulation",rowDoc));
			
		
	

	
  		
			
	  	setWalsh180enabled(Parser::getBoolean("walsh180enabled","Modulation",rowDoc));
			
		
	

	
  		
			
	  	setWalsh90enabled(Parser::getBoolean("walsh90enabled","Modulation",rowDoc));
			
		
	

	
  		
        if (row.isStr("<walsh180index>")) {
			
	  		setWalsh180index(Parser::getInteger("walsh180index","Modulation",rowDoc));
			
		}
 		
	

	
  		
        if (row.isStr("<walsh90index>")) {
			
	  		setWalsh90index(Parser::getInteger("walsh90index","Modulation",rowDoc));
			
		}
 		
	

	
	
		
	
  		
			
	  	setAntennaId(Parser::getTag("antennaId","Antenna",rowDoc));
			
		
	

	
  		
			
	  	setSpectralWindowId(Parser::getTag("spectralWindowId","SpectralWindow",rowDoc));
			
		
	

	
		
	

	

		} catch (const IllegalAccessException &err) {
			throw ConversionException (err.getMessage(),"Modulation");
		}
	}
	
	void ModulationRow::toBin(EndianOSStream& eoss) {
	
	
	
	
		
	antennaId.toBin(eoss);
		
	

	
	
		
						
			eoss.writeInt(receiverId);
				
		
	

	
	
		
	spectralWindowId.toBin(eoss);
		
	

	
	
		
	timeInterval.toBin(eoss);
		
	

	
	
		
	localOscillatorOffset.toBin(eoss);
		
	

	
	
		
						
			eoss.writeBoolean(walsh180enabled);
				
		
	

	
	
		
						
			eoss.writeBoolean(walsh90enabled);
				
		
	


	
	
	eoss.writeBoolean(walsh180indexExists);
	if (walsh180indexExists) {
	
	
	
		
						
			eoss.writeInt(walsh180index);
				
		
	

	}

	eoss.writeBoolean(walsh90indexExists);
	if (walsh90indexExists) {
	
	
	
		
						
			eoss.writeInt(walsh90index);
				
		
	

	}

	}
	
void ModulationRow::antennaIdFromBin(EndianIStream& eis) {
		
	
		
		
		antennaId =  Tag::fromBin(eis);
		
	
	
}
void ModulationRow::receiverIdFromBin(EndianIStream& eis) {
		
	
	
		
			
		receiverId =  eis.readInt();
			
		
	
	
}
void ModulationRow::spectralWindowIdFromBin(EndianIStream& eis) {
		
	
		
		
		spectralWindowId =  Tag::fromBin(eis);
		
	
	
}
void ModulationRow::timeIntervalFromBin(EndianIStream& eis) {
		
	
		
		
		timeInterval =  ArrayTimeInterval::fromBin(eis);
		
	
	
}
void ModulationRow::localOscillatorOffsetFromBin(EndianIStream& eis) {
		
	
		
		
		localOscillatorOffset =  Frequency::fromBin(eis);
		
	
	
}
void ModulationRow::walsh180enabledFromBin(EndianIStream& eis) {
		
	
	
		
			
		walsh180enabled =  eis.readBoolean();
			
		
	
	
}
void ModulationRow::walsh90enabledFromBin(EndianIStream& eis) {
		
	
	
		
			
		walsh90enabled =  eis.readBoolean();
			
		
	
	
}

void ModulationRow::walsh180indexFromBin(EndianIStream& eis) {
		
	walsh180indexExists = eis.readBoolean();
	if (walsh180indexExists) {
		
	
	
		
			
		walsh180index =  eis.readInt();
			
		
	

	}
	
}
void ModulationRow::walsh90indexFromBin(EndianIStream& eis) {
		
	walsh90indexExists = eis.readBoolean();
	if (walsh90indexExists) {
		
	
	
		
			
		walsh90index =  eis.readInt();
			
		
	

	}
	
}
	
	
	ModulationRow* ModulationRow::fromBin(EndianIStream& eis, ModulationTable& table, const vector<string>& attributesSeq) {
		ModulationRow* row = new  ModulationRow(table);
		
		map<string, ModulationAttributeFromBin>::iterator iter ;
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
					throw ConversionException("There is not method to read an attribute '"+attributesSeq.at(i)+"'.", "ModulationTable");
			}
				
		}				
		return row;
	}

	//
	// A collection of methods to set the value of the attributes from their textual value in the XML representation
	// of one row.
	//
	
	// Convert a string into an Tag 
	void ModulationRow::antennaIdFromText(const string & s) {
		 
          
		antennaId = ASDMValuesParser::parse<Tag>(s);
          
		
	}
	
	
	// Convert a string into an int 
	void ModulationRow::receiverIdFromText(const string & s) {
		 
          
		receiverId = ASDMValuesParser::parse<int>(s);
          
		
	}
	
	
	// Convert a string into an Tag 
	void ModulationRow::spectralWindowIdFromText(const string & s) {
		 
          
		spectralWindowId = ASDMValuesParser::parse<Tag>(s);
          
		
	}
	
	
	// Convert a string into an ArrayTimeInterval 
	void ModulationRow::timeIntervalFromText(const string & s) {
		 
          
		timeInterval = ASDMValuesParser::parse<ArrayTimeInterval>(s);
          
		
	}
	
	
	// Convert a string into an Frequency 
	void ModulationRow::localOscillatorOffsetFromText(const string & s) {
		 
          
		localOscillatorOffset = ASDMValuesParser::parse<Frequency>(s);
          
		
	}
	
	
	// Convert a string into an boolean 
	void ModulationRow::walsh180enabledFromText(const string & s) {
		 
          
		walsh180enabled = ASDMValuesParser::parse<bool>(s);
          
		
	}
	
	
	// Convert a string into an boolean 
	void ModulationRow::walsh90enabledFromText(const string & s) {
		 
          
		walsh90enabled = ASDMValuesParser::parse<bool>(s);
          
		
	}
	

	
	// Convert a string into an int 
	void ModulationRow::walsh180indexFromText(const string & s) {
		walsh180indexExists = true;
		 
          
		walsh180index = ASDMValuesParser::parse<int>(s);
          
		
	}
	
	
	// Convert a string into an int 
	void ModulationRow::walsh90indexFromText(const string & s) {
		walsh90indexExists = true;
		 
          
		walsh90index = ASDMValuesParser::parse<int>(s);
          
		
	}
	
	
	
	void ModulationRow::fromText(const std::string& attributeName, const std::string&  t) {
		map<string, ModulationAttributeFromText>::iterator iter;
		if ((iter = fromTextMethods.find(attributeName)) == fromTextMethods.end())
			throw ConversionException("I do not know what to do with '"+attributeName+"' and its content '"+t+"' (while parsing an XML document)", "ModulationTable");
		(this->*(iter->second))(t);
	}
			
	////////////////////////////////////////////////
	// Intrinsic Table Attributes getters/setters //
	////////////////////////////////////////////////
	
	

	
 	/**
 	 * Get receiverId.
 	 * @return receiverId as int
 	 */
 	int ModulationRow::getReceiverId() const {
	
  		return receiverId;
 	}

 	/**
 	 * Set receiverId with the specified int.
 	 * @param receiverId The int value to which receiverId is to be set.
 	 
 	
 		
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 	
 	 */
 	void ModulationRow::setReceiverId (int receiverId)  {
  	
  	
  		if (hasBeenAdded) {
 		
			throw IllegalAccessException("receiverId", "Modulation");
		
  		}
  	
 		this->receiverId = receiverId;
	
 	}
	
	

	

	
 	/**
 	 * Get timeInterval.
 	 * @return timeInterval as ArrayTimeInterval
 	 */
 	ArrayTimeInterval ModulationRow::getTimeInterval() const {
	
  		return timeInterval;
 	}

 	/**
 	 * Set timeInterval with the specified ArrayTimeInterval.
 	 * @param timeInterval The ArrayTimeInterval value to which timeInterval is to be set.
 	 
 	
 		
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 	
 	 */
 	void ModulationRow::setTimeInterval (ArrayTimeInterval timeInterval)  {
  	
  	
  		if (hasBeenAdded) {
 		
			throw IllegalAccessException("timeInterval", "Modulation");
		
  		}
  	
 		this->timeInterval = timeInterval;
	
 	}
	
	

	

	
 	/**
 	 * Get localOscillatorOffset.
 	 * @return localOscillatorOffset as Frequency
 	 */
 	Frequency ModulationRow::getLocalOscillatorOffset() const {
	
  		return localOscillatorOffset;
 	}

 	/**
 	 * Set localOscillatorOffset with the specified Frequency.
 	 * @param localOscillatorOffset The Frequency value to which localOscillatorOffset is to be set.
 	 
 	
 		
 	 */
 	void ModulationRow::setLocalOscillatorOffset (Frequency localOscillatorOffset)  {
  	
  	
  		if (hasBeenAdded) {
 		
  		}
  	
 		this->localOscillatorOffset = localOscillatorOffset;
	
 	}
	
	

	

	
 	/**
 	 * Get walsh180enabled.
 	 * @return walsh180enabled as bool
 	 */
 	bool ModulationRow::getWalsh180enabled() const {
	
  		return walsh180enabled;
 	}

 	/**
 	 * Set walsh180enabled with the specified bool.
 	 * @param walsh180enabled The bool value to which walsh180enabled is to be set.
 	 
 	
 		
 	 */
 	void ModulationRow::setWalsh180enabled (bool walsh180enabled)  {
  	
  	
  		if (hasBeenAdded) {
 		
  		}
  	
 		this->walsh180enabled = walsh180enabled;
	
 	}
	
	

	

	
 	/**
 	 * Get walsh90enabled.
 	 * @return walsh90enabled as bool
 	 */
 	bool ModulationRow::getWalsh90enabled() const {
	
  		return walsh90enabled;
 	}

 	/**
 	 * Set walsh90enabled with the specified bool.
 	 * @param walsh90enabled The bool value to which walsh90enabled is to be set.
 	 
 	
 		
 	 */
 	void ModulationRow::setWalsh90enabled (bool walsh90enabled)  {
  	
  	
  		if (hasBeenAdded) {
 		
  		}
  	
 		this->walsh90enabled = walsh90enabled;
	
 	}
	
	

	
	/**
	 * The attribute walsh180index is optional. Return true if this attribute exists.
	 * @return true if and only if the walsh180index attribute exists. 
	 */
	bool ModulationRow::isWalsh180indexExists() const {
		return walsh180indexExists;
	}
	

	
 	/**
 	 * Get walsh180index, which is optional.
 	 * @return walsh180index as int
 	 * @throw IllegalAccessException If walsh180index does not exist.
 	 */
 	int ModulationRow::getWalsh180index() const  {
		if (!walsh180indexExists) {
			throw IllegalAccessException("walsh180index", "Modulation");
		}
	
  		return walsh180index;
 	}

 	/**
 	 * Set walsh180index with the specified int.
 	 * @param walsh180index The int value to which walsh180index is to be set.
 	 
 	
 	 */
 	void ModulationRow::setWalsh180index (int walsh180index) {
	
 		this->walsh180index = walsh180index;
	
		walsh180indexExists = true;
	
 	}
	
	
	/**
	 * Mark walsh180index, which is an optional field, as non-existent.
	 */
	void ModulationRow::clearWalsh180index () {
		walsh180indexExists = false;
	}
	

	
	/**
	 * The attribute walsh90index is optional. Return true if this attribute exists.
	 * @return true if and only if the walsh90index attribute exists. 
	 */
	bool ModulationRow::isWalsh90indexExists() const {
		return walsh90indexExists;
	}
	

	
 	/**
 	 * Get walsh90index, which is optional.
 	 * @return walsh90index as int
 	 * @throw IllegalAccessException If walsh90index does not exist.
 	 */
 	int ModulationRow::getWalsh90index() const  {
		if (!walsh90indexExists) {
			throw IllegalAccessException("walsh90index", "Modulation");
		}
	
  		return walsh90index;
 	}

 	/**
 	 * Set walsh90index with the specified int.
 	 * @param walsh90index The int value to which walsh90index is to be set.
 	 
 	
 	 */
 	void ModulationRow::setWalsh90index (int walsh90index) {
	
 		this->walsh90index = walsh90index;
	
		walsh90indexExists = true;
	
 	}
	
	
	/**
	 * Mark walsh90index, which is an optional field, as non-existent.
	 */
	void ModulationRow::clearWalsh90index () {
		walsh90indexExists = false;
	}
	

	
	///////////////////////////////////////////////
	// Extrinsic Table Attributes getters/setters//
	///////////////////////////////////////////////
	
	

	
 	/**
 	 * Get antennaId.
 	 * @return antennaId as Tag
 	 */
 	Tag ModulationRow::getAntennaId() const {
	
  		return antennaId;
 	}

 	/**
 	 * Set antennaId with the specified Tag.
 	 * @param antennaId The Tag value to which antennaId is to be set.
 	 
 	
 		
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 	
 	 */
 	void ModulationRow::setAntennaId (Tag antennaId)  {
  	
  	
  		if (hasBeenAdded) {
 		
			throw IllegalAccessException("antennaId", "Modulation");
		
  		}
  	
 		this->antennaId = antennaId;
	
 	}
	
	

	

	
 	/**
 	 * Get spectralWindowId.
 	 * @return spectralWindowId as Tag
 	 */
 	Tag ModulationRow::getSpectralWindowId() const {
	
  		return spectralWindowId;
 	}

 	/**
 	 * Set spectralWindowId with the specified Tag.
 	 * @param spectralWindowId The Tag value to which spectralWindowId is to be set.
 	 
 	
 		
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 	
 	 */
 	void ModulationRow::setSpectralWindowId (Tag spectralWindowId)  {
  	
  	
  		if (hasBeenAdded) {
 		
			throw IllegalAccessException("spectralWindowId", "Modulation");
		
  		}
  	
 		this->spectralWindowId = spectralWindowId;
	
 	}
	
	


	//////////////////////////////////////
	// Links Attributes getters/setters //
	//////////////////////////////////////
	
	
	
	
		

	/**
	 * Returns the pointer to the row in the Antenna table having Antenna.antennaId == antennaId
	 * @return a AntennaRow*
	 * 
	 
	 */
	 AntennaRow* ModulationRow::getAntennaUsingAntennaId() {
	 
	 	return table.getContainer().getAntenna().getRowByKey(antennaId);
	 }
	 

	

	
	
	
		

	/**
	 * Returns the pointer to the row in the SpectralWindow table having SpectralWindow.spectralWindowId == spectralWindowId
	 * @return a SpectralWindowRow*
	 * 
	 
	 */
	 SpectralWindowRow* ModulationRow::getSpectralWindowUsingSpectralWindowId() {
	 
	 	return table.getContainer().getSpectralWindow().getRowByKey(spectralWindowId);
	 }
	 

	

	
	/**
	 * Create a ModulationRow.
	 * <p>
	 * This constructor is private because only the
	 * table can create rows.  All rows know the table
	 * to which they belong.
	 * @param table The table to which this row belongs.
	 */ 
	ModulationRow::ModulationRow (ModulationTable &t) : table(t) {
		hasBeenAdded = false;
		
	
	

	

	

	

	

	
		walsh180indexExists = false;
	

	
		walsh90indexExists = false;
	

	
	

	

	
	
	
	

	

	

	

	

	

	

	
	
	 fromBinMethods["antennaId"] = &ModulationRow::antennaIdFromBin; 
	 fromBinMethods["receiverId"] = &ModulationRow::receiverIdFromBin; 
	 fromBinMethods["spectralWindowId"] = &ModulationRow::spectralWindowIdFromBin; 
	 fromBinMethods["timeInterval"] = &ModulationRow::timeIntervalFromBin; 
	 fromBinMethods["localOscillatorOffset"] = &ModulationRow::localOscillatorOffsetFromBin; 
	 fromBinMethods["walsh180enabled"] = &ModulationRow::walsh180enabledFromBin; 
	 fromBinMethods["walsh90enabled"] = &ModulationRow::walsh90enabledFromBin; 
		
	
	 fromBinMethods["walsh180index"] = &ModulationRow::walsh180indexFromBin; 
	 fromBinMethods["walsh90index"] = &ModulationRow::walsh90indexFromBin; 
	
	
	
	
				 
	fromTextMethods["antennaId"] = &ModulationRow::antennaIdFromText;
		 
	
				 
	fromTextMethods["receiverId"] = &ModulationRow::receiverIdFromText;
		 
	
				 
	fromTextMethods["spectralWindowId"] = &ModulationRow::spectralWindowIdFromText;
		 
	
				 
	fromTextMethods["timeInterval"] = &ModulationRow::timeIntervalFromText;
		 
	
				 
	fromTextMethods["localOscillatorOffset"] = &ModulationRow::localOscillatorOffsetFromText;
		 
	
				 
	fromTextMethods["walsh180enabled"] = &ModulationRow::walsh180enabledFromText;
		 
	
				 
	fromTextMethods["walsh90enabled"] = &ModulationRow::walsh90enabledFromText;
		 
	

	 
				
	fromTextMethods["walsh180index"] = &ModulationRow::walsh180indexFromText;
		 	
	 
				
	fromTextMethods["walsh90index"] = &ModulationRow::walsh90indexFromText;
		 	
		
	}
	
	ModulationRow::ModulationRow (ModulationTable &t, ModulationRow *row) : table(t) {
		hasBeenAdded = false;
		
		if (row == 0) {
	
	
	

	

	

	

	

	
		walsh180indexExists = false;
	

	
		walsh90indexExists = false;
	

	
	

	
		
		}
		else {
	
		
			antennaId = row->antennaId;
		
			receiverId = row->receiverId;
		
			spectralWindowId = row->spectralWindowId;
		
			timeInterval = row->timeInterval;
		
		
		
		
			localOscillatorOffset = row->localOscillatorOffset;
		
			walsh180enabled = row->walsh180enabled;
		
			walsh90enabled = row->walsh90enabled;
		
		
		
		
		if (row->walsh180indexExists) {
			walsh180index = row->walsh180index;		
			walsh180indexExists = true;
		}
		else
			walsh180indexExists = false;
		
		if (row->walsh90indexExists) {
			walsh90index = row->walsh90index;		
			walsh90indexExists = true;
		}
		else
			walsh90indexExists = false;
		
		}
		
		 fromBinMethods["antennaId"] = &ModulationRow::antennaIdFromBin; 
		 fromBinMethods["receiverId"] = &ModulationRow::receiverIdFromBin; 
		 fromBinMethods["spectralWindowId"] = &ModulationRow::spectralWindowIdFromBin; 
		 fromBinMethods["timeInterval"] = &ModulationRow::timeIntervalFromBin; 
		 fromBinMethods["localOscillatorOffset"] = &ModulationRow::localOscillatorOffsetFromBin; 
		 fromBinMethods["walsh180enabled"] = &ModulationRow::walsh180enabledFromBin; 
		 fromBinMethods["walsh90enabled"] = &ModulationRow::walsh90enabledFromBin; 
			
	
		 fromBinMethods["walsh180index"] = &ModulationRow::walsh180indexFromBin; 
		 fromBinMethods["walsh90index"] = &ModulationRow::walsh90indexFromBin; 
			
	}

	
	bool ModulationRow::compareNoAutoInc(Tag antennaId, int receiverId, Tag spectralWindowId, ArrayTimeInterval timeInterval, Frequency localOscillatorOffset, bool walsh180enabled, bool walsh90enabled) {
		bool result;
		result = true;
		
	
		
		result = result && (this->antennaId == antennaId);
		
		if (!result) return false;
	

	
		
		result = result && (this->receiverId == receiverId);
		
		if (!result) return false;
	

	
		
		result = result && (this->spectralWindowId == spectralWindowId);
		
		if (!result) return false;
	

	
		
		result = result && (this->timeInterval.overlaps(timeInterval));
		
		if (!result) return false;
	

	
		
		result = result && (this->localOscillatorOffset == localOscillatorOffset);
		
		if (!result) return false;
	

	
		
		result = result && (this->walsh180enabled == walsh180enabled);
		
		if (!result) return false;
	

	
		
		result = result && (this->walsh90enabled == walsh90enabled);
		
		if (!result) return false;
	

		return result;
	}	
	
	
	
	bool ModulationRow::compareRequiredValue(Frequency localOscillatorOffset, bool walsh180enabled, bool walsh90enabled) {
		bool result;
		result = true;
		
	
		if (!(this->localOscillatorOffset == localOscillatorOffset)) return false;
	

	
		if (!(this->walsh180enabled == walsh180enabled)) return false;
	

	
		if (!(this->walsh90enabled == walsh90enabled)) return false;
	

		return result;
	}
	
	
	/**
	 * Return true if all required attributes of the value part are equal to their homologues
	 * in x and false otherwise.
	 *

	 * @param x a pointer on the ModulationRow whose required attributes of the value part 

	 * will be compared with those of this.
	 * @return a boolean.
	 */
	bool ModulationRow::equalByRequiredValue(ModulationRow*  x ) {
		
			
		if (this->localOscillatorOffset != x->localOscillatorOffset) return false;
			
		if (this->walsh180enabled != x->walsh180enabled) return false;
			
		if (this->walsh90enabled != x->walsh90enabled) return false;
			
		
		return true;
	}	
	
/*
	 map<string, ModulationAttributeFromBin> ModulationRow::initFromBinMethods() {
		map<string, ModulationAttributeFromBin> result;
		
		result["antennaId"] = &ModulationRow::antennaIdFromBin;
		result["receiverId"] = &ModulationRow::receiverIdFromBin;
		result["spectralWindowId"] = &ModulationRow::spectralWindowIdFromBin;
		result["timeInterval"] = &ModulationRow::timeIntervalFromBin;
		result["localOscillatorOffset"] = &ModulationRow::localOscillatorOffsetFromBin;
		result["walsh180enabled"] = &ModulationRow::walsh180enabledFromBin;
		result["walsh90enabled"] = &ModulationRow::walsh90enabledFromBin;
		
		
		result["walsh180index"] = &ModulationRow::walsh180indexFromBin;
		result["walsh90index"] = &ModulationRow::walsh90indexFromBin;
			
		
		return result;	
	}
*/	
} // End namespace asdm
 
