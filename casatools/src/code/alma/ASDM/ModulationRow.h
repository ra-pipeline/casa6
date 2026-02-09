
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
 * File ModulationRow.h
 */
 
#ifndef ModulationRow_CLASS
#define ModulationRow_CLASS

#include <vector>
#include <string>
#include <set>

#ifndef WITHOUT_ACS
#include <asdmIDLC.h>
#endif






	 
#include <alma/ASDM/ArrayTimeInterval.h>
	

	 
#include <alma/ASDM/Frequency.h>
	

	 
#include <alma/ASDM/Tag.h>
	




	

	

	

	

	

	

	



#include <alma/ASDM/ConversionException.h>
#include <alma/ASDM/NoSuchRow.h>
#include <alma/ASDM/IllegalAccessException.h>

#include <alma/ASDM/RowTransformer.h>
//#include <alma/ASDM/TableStreamReader.h>

/*\file Modulation.h
    \brief Generated from model's revision "-1", branch ""
*/

namespace asdm {

//class asdm::ModulationTable;


// class asdm::AntennaRow;
class AntennaRow;

// class asdm::SpectralWindowRow;
class SpectralWindowRow;
	

class ModulationRow;
typedef void (ModulationRow::*ModulationAttributeFromBin) (EndianIStream& eis);
typedef void (ModulationRow::*ModulationAttributeFromText) (const std::string& s);

/**
 * The ModulationRow class is a row of a ModulationTable.
 * 
 * Generated from model's revision "-1", branch ""
 *
 */
class ModulationRow {
friend class asdm::ModulationTable;
friend class asdm::RowTransformer<ModulationRow>;
//friend class asdm::TableStreamReader<ModulationTable, ModulationRow>;

public:

	virtual ~ModulationRow();

	/**
	 * Return the table to which this row belongs.
	 */
	ModulationTable &getTable() const;
	
	/**
	 * Has this row been added to its table ?
	 * @return true if and only if it has been added.
	 */
	bool isAdded() const;
		
	////////////////////////////////
	// Intrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute receiverId
	
	
	

	
 	/**
 	 * Get receiverId.
 	 * @return receiverId as int
 	 */
 	int getReceiverId() const;
	
 
 	
 	
 	/**
 	 * Set receiverId with the specified int.
 	 * @param receiverId The int value to which receiverId is to be set.
 	 
 		
 			
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 		
 	 */
 	void setReceiverId (int receiverId);
  		
	
	
	


	
	// ===> Attribute timeInterval
	
	
	

	
 	/**
 	 * Get timeInterval.
 	 * @return timeInterval as ArrayTimeInterval
 	 */
 	ArrayTimeInterval getTimeInterval() const;
	
 
 	
 	
 	/**
 	 * Set timeInterval with the specified ArrayTimeInterval.
 	 * @param timeInterval The ArrayTimeInterval value to which timeInterval is to be set.
 	 
 		
 			
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 		
 	 */
 	void setTimeInterval (ArrayTimeInterval timeInterval);
  		
	
	
	


	
	// ===> Attribute localOscillatorOffset
	
	
	

	
 	/**
 	 * Get localOscillatorOffset.
 	 * @return localOscillatorOffset as Frequency
 	 */
 	Frequency getLocalOscillatorOffset() const;
	
 
 	
 	
 	/**
 	 * Set localOscillatorOffset with the specified Frequency.
 	 * @param localOscillatorOffset The Frequency value to which localOscillatorOffset is to be set.
 	 
 		
 			
 	 */
 	void setLocalOscillatorOffset (Frequency localOscillatorOffset);
  		
	
	
	


	
	// ===> Attribute walsh180enabled
	
	
	

	
 	/**
 	 * Get walsh180enabled.
 	 * @return walsh180enabled as bool
 	 */
 	bool getWalsh180enabled() const;
	
 
 	
 	
 	/**
 	 * Set walsh180enabled with the specified bool.
 	 * @param walsh180enabled The bool value to which walsh180enabled is to be set.
 	 
 		
 			
 	 */
 	void setWalsh180enabled (bool walsh180enabled);
  		
	
	
	


	
	// ===> Attribute walsh90enabled
	
	
	

	
 	/**
 	 * Get walsh90enabled.
 	 * @return walsh90enabled as bool
 	 */
 	bool getWalsh90enabled() const;
	
 
 	
 	
 	/**
 	 * Set walsh90enabled with the specified bool.
 	 * @param walsh90enabled The bool value to which walsh90enabled is to be set.
 	 
 		
 			
 	 */
 	void setWalsh90enabled (bool walsh90enabled);
  		
	
	
	


	
	// ===> Attribute walsh180index, which is optional
	
	
	
	/**
	 * The attribute walsh180index is optional. Return true if this attribute exists.
	 * @return true if and only if the walsh180index attribute exists. 
	 */
	bool isWalsh180indexExists() const;
	

	
 	/**
 	 * Get walsh180index, which is optional.
 	 * @return walsh180index as int
 	 * @throws IllegalAccessException If walsh180index does not exist.
 	 */
 	int getWalsh180index() const;
	
 
 	
 	
 	/**
 	 * Set walsh180index with the specified int.
 	 * @param walsh180index The int value to which walsh180index is to be set.
 	 
 		
 	 */
 	void setWalsh180index (int walsh180index);
		
	
	
	
	/**
	 * Mark walsh180index, which is an optional field, as non-existent.
	 */
	void clearWalsh180index ();
	


	
	// ===> Attribute walsh90index, which is optional
	
	
	
	/**
	 * The attribute walsh90index is optional. Return true if this attribute exists.
	 * @return true if and only if the walsh90index attribute exists. 
	 */
	bool isWalsh90indexExists() const;
	

	
 	/**
 	 * Get walsh90index, which is optional.
 	 * @return walsh90index as int
 	 * @throws IllegalAccessException If walsh90index does not exist.
 	 */
 	int getWalsh90index() const;
	
 
 	
 	
 	/**
 	 * Set walsh90index with the specified int.
 	 * @param walsh90index The int value to which walsh90index is to be set.
 	 
 		
 	 */
 	void setWalsh90index (int walsh90index);
		
	
	
	
	/**
	 * Mark walsh90index, which is an optional field, as non-existent.
	 */
	void clearWalsh90index ();
	


	////////////////////////////////
	// Extrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute antennaId
	
	
	

	
 	/**
 	 * Get antennaId.
 	 * @return antennaId as Tag
 	 */
 	Tag getAntennaId() const;
	
 
 	
 	
 	/**
 	 * Set antennaId with the specified Tag.
 	 * @param antennaId The Tag value to which antennaId is to be set.
 	 
 		
 			
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 		
 	 */
 	void setAntennaId (Tag antennaId);
  		
	
	
	


	
	// ===> Attribute spectralWindowId
	
	
	

	
 	/**
 	 * Get spectralWindowId.
 	 * @return spectralWindowId as Tag
 	 */
 	Tag getSpectralWindowId() const;
	
 
 	
 	
 	/**
 	 * Set spectralWindowId with the specified Tag.
 	 * @param spectralWindowId The Tag value to which spectralWindowId is to be set.
 	 
 		
 			
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 		
 	 */
 	void setSpectralWindowId (Tag spectralWindowId);
  		
	
	
	


	///////////
	// Links //
	///////////
	
	

	
		
	/**
	 * antennaId pointer to the row in the Antenna table having Antenna.antennaId == antennaId
	 * @return a AntennaRow*
	 * 
	 
	 */
	 AntennaRow* getAntennaUsingAntennaId();
	 

	

	

	
		
	/**
	 * spectralWindowId pointer to the row in the SpectralWindow table having SpectralWindow.spectralWindowId == spectralWindowId
	 * @return a SpectralWindowRow*
	 * 
	 
	 */
	 SpectralWindowRow* getSpectralWindowUsingSpectralWindowId();
	 

	

	
	
	
	/**
	 * Compare each mandatory attribute except the autoincrementable one of this ModulationRow with 
	 * the corresponding parameters and return true if there is a match and false otherwise.
	 	
	 * @param antennaId
	    
	 * @param receiverId
	    
	 * @param spectralWindowId
	    
	 * @param timeInterval
	    
	 * @param localOscillatorOffset
	    
	 * @param walsh180enabled
	    
	 * @param walsh90enabled
	    
	 */ 
	bool compareNoAutoInc(Tag antennaId, int receiverId, Tag spectralWindowId, ArrayTimeInterval timeInterval, Frequency localOscillatorOffset, bool walsh180enabled, bool walsh90enabled);
	
	

	
	/**
	 * Compare each mandatory value (i.e. not in the key) attribute  with 
	 * the corresponding parameters and return true if there is a match and false otherwise.
	 	
	 * @param localOscillatorOffset
	    
	 * @param walsh180enabled
	    
	 * @param walsh90enabled
	    
	 */ 
	bool compareRequiredValue(Frequency localOscillatorOffset, bool walsh180enabled, bool walsh90enabled); 
		 
	
	/**
	 * Return true if all required attributes of the value part are equal to their homologues
	 * in x and false otherwise.
	 *
	 * @param x a pointer on the ModulationRow whose required attributes of the value part 
	 * will be compared with those of this.
	 * @return a boolean.
	 */
	bool equalByRequiredValue(ModulationRow* x) ;
	
#ifndef WITHOUT_ACS
	/**
	 * Return this row in the form of an IDL struct.
	 * @return The values of this row as a ModulationRowIDL struct.
	 */
	asdmIDL::ModulationRowIDL *toIDL() const;
	
	/**
	 * Define the content of a ModulationRowIDL struct from the values
	 * found in this row.
	 *
	 * @param x a reference to the ModulationRowIDL struct to be set.
	 *
	 */
	 void toIDL(asdmIDL::ModulationRowIDL& x) const;
#endif
	
#ifndef WITHOUT_ACS
	/**
	 * Fill the values of this row from the IDL struct ModulationRowIDL.
	 * @param x The IDL struct containing the values used to fill this row.
	 * @throws ConversionException
	 */
	void setFromIDL (asdmIDL::ModulationRowIDL x) ;
#endif
	
	/**
	 * Return this row in the form of an XML string.
	 * @return The values of this row as an XML string.
	 */
	std::string toXML() const;

	/**
	 * Fill the values of this row from an XML string 
	 * that was produced by the toXML() method.
	 * @param rowDoc the XML string being used to set the values of this row.
	 * @throws ConversionException
	 */
	void setFromXML (std::string rowDoc) ;

	/// @cond DISPLAY_PRIVATE	
	////////////////////////////////////////////////////////////
	// binary-deserialization material from an EndianIStream  //
	////////////////////////////////////////////////////////////

	std::map<std::string, ModulationAttributeFromBin> fromBinMethods;
void antennaIdFromBin( EndianIStream& eis);
void receiverIdFromBin( EndianIStream& eis);
void spectralWindowIdFromBin( EndianIStream& eis);
void timeIntervalFromBin( EndianIStream& eis);
void localOscillatorOffsetFromBin( EndianIStream& eis);
void walsh180enabledFromBin( EndianIStream& eis);
void walsh90enabledFromBin( EndianIStream& eis);

void walsh180indexFromBin( EndianIStream& eis);
void walsh90indexFromBin( EndianIStream& eis);


	 /**
	  * Deserialize a stream of bytes read from an EndianIStream to build a PointingRow.
	  * @param eiss the EndianIStream to be read.
	  * @param table the ModulationTable to which the row built by deserialization will be parented.
	  * @param attributesSeq a vector containing the names of the attributes . The elements order defines the order 
	  * in which the attributes are written in the binary serialization.
	  */
	 static ModulationRow* fromBin(EndianIStream& eis, ModulationTable& table, const std::vector<std::string>& attributesSeq);	 
 
 	 /**
 	  * Parses a string t and assign the result of the parsing to the attribute of name attributeName.
 	  *
 	  * @param attributeName the name of the attribute whose value is going to be defined.
 	  * @param t the string to be parsed into a value given to the attribute of name attributeName.
 	  */
 	 void fromText(const std::string& attributeName, const std::string&  t);
     /// @endcond			

private:
	/**
	 * The table to which this row belongs.
	 */
	ModulationTable &table;
	/**
	 * Whether this row has been added to the table or not.
	 */
	bool hasBeenAdded;

	// This method is used by the Table class when this row is added to the table.
	void isAdded(bool added);


	/**
	 * Create a ModulationRow.
	 * <p>
	 * This constructor is private because only the
	 * table can create rows.  All rows know the table
	 * to which they belong.
	 * @param table The table to which this row belongs.
	 */ 
	ModulationRow (ModulationTable &table);

	/**
	 * Create a ModulationRow using a copy constructor mechanism.
	 * <p>
	 * Given a ModulationRow row and a ModulationTable table, the method creates a new
	 * ModulationRow owned by table. Each attribute of the created row is a copy (deep)
	 * of the corresponding attribute of row. The method does not add the created
	 * row to its table, its simply parents it to table, a call to the add method
	 * has to be done in order to get the row added (very likely after having modified
	 * some of its attributes).
	 * If row is null then the method returns a row with default values for its attributes. 
	 *
	 * This constructor is private because only the
	 * table can create rows.  All rows know the table
	 * to which they belong.
	 * @param table The table to which this row belongs.
	 * @param row  The row which is to be copied.
	 */
	 ModulationRow (ModulationTable &table, ModulationRow *row);
	 	
	////////////////////////////////
	// Intrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute receiverId
	
	

	int receiverId;

	
	
 	

	
	// ===> Attribute timeInterval
	
	

	ArrayTimeInterval timeInterval;

	
	
 	

	
	// ===> Attribute localOscillatorOffset
	
	

	Frequency localOscillatorOffset;

	
	
 	

	
	// ===> Attribute walsh180enabled
	
	

	bool walsh180enabled;

	
	
 	

	
	// ===> Attribute walsh90enabled
	
	

	bool walsh90enabled;

	
	
 	

	
	// ===> Attribute walsh180index, which is optional
	
	
	bool walsh180indexExists;
	

	int walsh180index;

	
	
 	

	
	// ===> Attribute walsh90index, which is optional
	
	
	bool walsh90indexExists;
	

	int walsh90index;

	
	
 	

	////////////////////////////////
	// Extrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute antennaId
	
	

	Tag antennaId;

	
	
 	

	
	// ===> Attribute spectralWindowId
	
	

	Tag spectralWindowId;

	
	
 	

	///////////
	// Links //
	///////////
	
	
		

	 

	

	
		

	 

	

	
/*
	////////////////////////////////////////////////////////////
	// binary-deserialization material from an EndianIStream  //
	////////////////////////////////////////////////////////////
	std::map<std::string, ModulationAttributeFromBin> fromBinMethods;
void antennaIdFromBin( EndianIStream& eis);
void receiverIdFromBin( EndianIStream& eis);
void spectralWindowIdFromBin( EndianIStream& eis);
void timeIntervalFromBin( EndianIStream& eis);
void localOscillatorOffsetFromBin( EndianIStream& eis);
void walsh180enabledFromBin( EndianIStream& eis);
void walsh90enabledFromBin( EndianIStream& eis);

void walsh180indexFromBin( EndianIStream& eis);
void walsh90indexFromBin( EndianIStream& eis);

*/
	
	///////////////////////////////////
	// text-deserialization material //
	///////////////////////////////////
	std::map<std::string, ModulationAttributeFromText> fromTextMethods;
	
void antennaIdFromText (const std::string & s);
	
	
void receiverIdFromText (const std::string & s);
	
	
void spectralWindowIdFromText (const std::string & s);
	
	
void timeIntervalFromText (const std::string & s);
	
	
void localOscillatorOffsetFromText (const std::string & s);
	
	
void walsh180enabledFromText (const std::string & s);
	
	
void walsh90enabledFromText (const std::string & s);
	

	
void walsh180indexFromText (const std::string & s);
	
	
void walsh90indexFromText (const std::string & s);
	
	
	
	/**
	 * Serialize this into a stream of bytes written to an EndianOSStream.
	 * @param eoss the EndianOSStream to be written to
	 */
	 void toBin(EndianOSStream& eoss);
	 	 
	 /**
	  * Deserialize a stream of bytes read from an EndianIStream to build a PointingRow.
	  * @param eiss the EndianIStream to be read.
	  * @param table the ModulationTable to which the row built by deserialization will be parented.
	  * @param attributesSeq a vector containing the names of the attributes . The elements order defines the order 
	  * in which the attributes are written in the binary serialization.

	 static ModulationRow* fromBin(EndianIStream& eis, ModulationTable& table, const std::vector<std::string>& attributesSeq);	 
		*/
};

} // End namespace asdm

#endif /* Modulation_CLASS */
