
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
 * File PostProcessingRow.h
 */
 
#ifndef PostProcessingRow_CLASS
#define PostProcessingRow_CLASS

#include <vector>
#include <string>
#include <set>

#ifndef WITHOUT_ACS
#include <asdmIDLC.h>
#endif






	 
#include <alma/ASDM/Tag.h>
	




	

	
#include <alma/Enumerations/CPostProcessingIntent.h>
	

	

	

	

	

	



#include <alma/ASDM/ConversionException.h>
#include <alma/ASDM/NoSuchRow.h>
#include <alma/ASDM/IllegalAccessException.h>

#include <alma/ASDM/RowTransformer.h>
//#include <alma/ASDM/TableStreamReader.h>

/*\file PostProcessing.h
    \brief Generated from model's revision "-1", branch ""
*/

namespace asdm {

//class asdm::PostProcessingTable;


// class asdm::SpectralWindowRow;
class SpectralWindowRow;

// class asdm::ExecBlockRow;
class ExecBlockRow;
	

class PostProcessingRow;
typedef void (PostProcessingRow::*PostProcessingAttributeFromBin) (EndianIStream& eis);
typedef void (PostProcessingRow::*PostProcessingAttributeFromText) (const std::string& s);

/**
 * The PostProcessingRow class is a row of a PostProcessingTable.
 * 
 * Generated from model's revision "-1", branch ""
 *
 */
class PostProcessingRow {
friend class asdm::PostProcessingTable;
friend class asdm::RowTransformer<PostProcessingRow>;
//friend class asdm::TableStreamReader<PostProcessingTable, PostProcessingRow>;

public:

	virtual ~PostProcessingRow();

	/**
	 * Return the table to which this row belongs.
	 */
	PostProcessingTable &getTable() const;
	
	/**
	 * Has this row been added to its table ?
	 * @return true if and only if it has been added.
	 */
	bool isAdded() const;
		
	////////////////////////////////
	// Intrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute postProcessingId
	
	
	

	
 	/**
 	 * Get postProcessingId.
 	 * @return postProcessingId as Tag
 	 */
 	Tag getPostProcessingId() const;
	
 
 	
 	
	
	


	
	// ===> Attribute intent
	
	
	

	
 	/**
 	 * Get intent.
 	 * @return intent as PostProcessingIntentMod::PostProcessingIntent
 	 */
 	PostProcessingIntentMod::PostProcessingIntent getIntent() const;
	
 
 	
 	
 	/**
 	 * Set intent with the specified PostProcessingIntentMod::PostProcessingIntent.
 	 * @param intent The PostProcessingIntentMod::PostProcessingIntent value to which intent is to be set.
 	 
 		
 			
 	 */
 	void setIntent (PostProcessingIntentMod::PostProcessingIntent intent);
  		
	
	
	


	
	// ===> Attribute description, which is optional
	
	
	
	/**
	 * The attribute description is optional. Return true if this attribute exists.
	 * @return true if and only if the description attribute exists. 
	 */
	bool isDescriptionExists() const;
	

	
 	/**
 	 * Get description, which is optional.
 	 * @return description as std::string
 	 * @throws IllegalAccessException If description does not exist.
 	 */
 	std::string getDescription() const;
	
 
 	
 	
 	/**
 	 * Set description with the specified std::string.
 	 * @param description The std::string value to which description is to be set.
 	 
 		
 	 */
 	void setDescription (std::string description);
		
	
	
	
	/**
	 * Mark description, which is an optional field, as non-existent.
	 */
	void clearDescription ();
	


	
	// ===> Attribute numSpectralWindow, which is optional
	
	
	
	/**
	 * The attribute numSpectralWindow is optional. Return true if this attribute exists.
	 * @return true if and only if the numSpectralWindow attribute exists. 
	 */
	bool isNumSpectralWindowExists() const;
	

	
 	/**
 	 * Get numSpectralWindow, which is optional.
 	 * @return numSpectralWindow as int
 	 * @throws IllegalAccessException If numSpectralWindow does not exist.
 	 */
 	int getNumSpectralWindow() const;
	
 
 	
 	
 	/**
 	 * Set numSpectralWindow with the specified int.
 	 * @param numSpectralWindow The int value to which numSpectralWindow is to be set.
 	 
 		
 	 */
 	void setNumSpectralWindow (int numSpectralWindow);
		
	
	
	
	/**
	 * Mark numSpectralWindow, which is an optional field, as non-existent.
	 */
	void clearNumSpectralWindow ();
	


	
	// ===> Attribute numScan, which is optional
	
	
	
	/**
	 * The attribute numScan is optional. Return true if this attribute exists.
	 * @return true if and only if the numScan attribute exists. 
	 */
	bool isNumScanExists() const;
	

	
 	/**
 	 * Get numScan, which is optional.
 	 * @return numScan as int
 	 * @throws IllegalAccessException If numScan does not exist.
 	 */
 	int getNumScan() const;
	
 
 	
 	
 	/**
 	 * Set numScan with the specified int.
 	 * @param numScan The int value to which numScan is to be set.
 	 
 		
 	 */
 	void setNumScan (int numScan);
		
	
	
	
	/**
	 * Mark numScan, which is an optional field, as non-existent.
	 */
	void clearNumScan ();
	


	
	// ===> Attribute scanNumber, which is optional
	
	
	
	/**
	 * The attribute scanNumber is optional. Return true if this attribute exists.
	 * @return true if and only if the scanNumber attribute exists. 
	 */
	bool isScanNumberExists() const;
	

	
 	/**
 	 * Get scanNumber, which is optional.
 	 * @return scanNumber as std::vector<int >
 	 * @throws IllegalAccessException If scanNumber does not exist.
 	 */
 	std::vector<int > getScanNumber() const;
	
 
 	
 	
 	/**
 	 * Set scanNumber with the specified std::vector<int >.
 	 * @param scanNumber The std::vector<int > value to which scanNumber is to be set.
 	 
 		
 	 */
 	void setScanNumber (std::vector<int > scanNumber);
		
	
	
	
	/**
	 * Mark scanNumber, which is an optional field, as non-existent.
	 */
	void clearScanNumber ();
	


	
	// ===> Attribute calibrationStrategy, which is optional
	
	
	
	/**
	 * The attribute calibrationStrategy is optional. Return true if this attribute exists.
	 * @return true if and only if the calibrationStrategy attribute exists. 
	 */
	bool isCalibrationStrategyExists() const;
	

	
 	/**
 	 * Get calibrationStrategy, which is optional.
 	 * @return calibrationStrategy as std::string
 	 * @throws IllegalAccessException If calibrationStrategy does not exist.
 	 */
 	std::string getCalibrationStrategy() const;
	
 
 	
 	
 	/**
 	 * Set calibrationStrategy with the specified std::string.
 	 * @param calibrationStrategy The std::string value to which calibrationStrategy is to be set.
 	 
 		
 	 */
 	void setCalibrationStrategy (std::string calibrationStrategy);
		
	
	
	
	/**
	 * Mark calibrationStrategy, which is an optional field, as non-existent.
	 */
	void clearCalibrationStrategy ();
	


	////////////////////////////////
	// Extrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute execBlockId, which is optional
	
	
	
	/**
	 * The attribute execBlockId is optional. Return true if this attribute exists.
	 * @return true if and only if the execBlockId attribute exists. 
	 */
	bool isExecBlockIdExists() const;
	

	
 	/**
 	 * Get execBlockId, which is optional.
 	 * @return execBlockId as std::vector<Tag> 
 	 * @throws IllegalAccessException If execBlockId does not exist.
 	 */
 	std::vector<Tag>  getExecBlockId() const;
	
 
 	
 	
 	/**
 	 * Set execBlockId with the specified std::vector<Tag> .
 	 * @param execBlockId The std::vector<Tag>  value to which execBlockId is to be set.
 	 
 		
 	 */
 	void setExecBlockId (std::vector<Tag>  execBlockId);
		
	
	
	
	/**
	 * Mark execBlockId, which is an optional field, as non-existent.
	 */
	void clearExecBlockId ();
	


	
	// ===> Attribute spectralWindowId, which is optional
	
	
	
	/**
	 * The attribute spectralWindowId is optional. Return true if this attribute exists.
	 * @return true if and only if the spectralWindowId attribute exists. 
	 */
	bool isSpectralWindowIdExists() const;
	

	
 	/**
 	 * Get spectralWindowId, which is optional.
 	 * @return spectralWindowId as std::vector<Tag> 
 	 * @throws IllegalAccessException If spectralWindowId does not exist.
 	 */
 	std::vector<Tag>  getSpectralWindowId() const;
	
 
 	
 	
 	/**
 	 * Set spectralWindowId with the specified std::vector<Tag> .
 	 * @param spectralWindowId The std::vector<Tag>  value to which spectralWindowId is to be set.
 	 
 		
 	 */
 	void setSpectralWindowId (std::vector<Tag>  spectralWindowId);
		
	
	
	
	/**
	 * Mark spectralWindowId, which is an optional field, as non-existent.
	 */
	void clearSpectralWindowId ();
	


	///////////
	// Links //
	///////////
	
	
 		
 	/**
 	 * Set spectralWindowId[i] with the specified Tag.
 	 * @param i The index in spectralWindowId where to set the Tag value.
 	 * @param spectralWindowId The Tag value to which spectralWindowId[i] is to be set. 
 	 * @throws OutOfBoundsException
  	 */
  	void setSpectralWindowId (int i, Tag spectralWindowId)  ;
 			
	

	
		 
/**
 * Append a Tag to spectralWindowId.
 * @param id the Tag to be appended to spectralWindowId
 */
 void addSpectralWindowId(Tag id); 

/**
 * Append a vector of Tag to spectralWindowId.
 * @param id an array of Tag to be appended to spectralWindowId
 */
 void addSpectralWindowId(const std::vector<Tag> & id); 
 

 /**
  * Returns the Tag stored in spectralWindowId at position i.
  * @param i the position in spectralWindowId where the Tag is retrieved.
  * @return the Tag stored at position i in spectralWindowId.
  */
 const Tag getSpectralWindowId(int i);
 
 /**
  * Returns the SpectralWindowRow linked to this row via the tag stored in spectralWindowId
  * at position i.
  * @param i the position in spectralWindowId.
  * @return a pointer on a SpectralWindowRow whose key (a Tag) is equal to the Tag stored at position
  * i in the spectralWindowId. 
  */
 SpectralWindowRow* getSpectralWindowUsingSpectralWindowId(int i); 
 
 /**
  * Returns the vector of SpectralWindowRow* linked to this row via the Tags stored in spectralWindowId
  * @return an array of pointers on SpectralWindowRow.
  */
 std::vector<SpectralWindowRow *> getSpectralWindowsUsingSpectralWindowId(); 
  

	

	
 		
 	/**
 	 * Set execBlockId[i] with the specified Tag.
 	 * @param i The index in execBlockId where to set the Tag value.
 	 * @param execBlockId The Tag value to which execBlockId[i] is to be set. 
 	 * @throws OutOfBoundsException
  	 */
  	void setExecBlockId (int i, Tag execBlockId)  ;
 			
	

	
		 
/**
 * Append a Tag to execBlockId.
 * @param id the Tag to be appended to execBlockId
 */
 void addExecBlockId(Tag id); 

/**
 * Append a vector of Tag to execBlockId.
 * @param id an array of Tag to be appended to execBlockId
 */
 void addExecBlockId(const std::vector<Tag> & id); 
 

 /**
  * Returns the Tag stored in execBlockId at position i.
  * @param i the position in execBlockId where the Tag is retrieved.
  * @return the Tag stored at position i in execBlockId.
  */
 const Tag getExecBlockId(int i);
 
 /**
  * Returns the ExecBlockRow linked to this row via the tag stored in execBlockId
  * at position i.
  * @param i the position in execBlockId.
  * @return a pointer on a ExecBlockRow whose key (a Tag) is equal to the Tag stored at position
  * i in the execBlockId. 
  */
 ExecBlockRow* getExecBlockUsingExecBlockId(int i); 
 
 /**
  * Returns the vector of ExecBlockRow* linked to this row via the Tags stored in execBlockId
  * @return an array of pointers on ExecBlockRow.
  */
 std::vector<ExecBlockRow *> getExecBlocksUsingExecBlockId(); 
  

	

	
	
	
	/**
	 * Compare each mandatory attribute except the autoincrementable one of this PostProcessingRow with 
	 * the corresponding parameters and return true if there is a match and false otherwise.
	 	
	 * @param intent
	    
	 */ 
	bool compareNoAutoInc(PostProcessingIntentMod::PostProcessingIntent intent);
	
	

	
	/**
	 * Compare each mandatory value (i.e. not in the key) attribute  with 
	 * the corresponding parameters and return true if there is a match and false otherwise.
	 	
	 * @param intent
	    
	 */ 
	bool compareRequiredValue(PostProcessingIntentMod::PostProcessingIntent intent); 
		 
	
	/**
	 * Return true if all required attributes of the value part are equal to their homologues
	 * in x and false otherwise.
	 *
	 * @param x a pointer on the PostProcessingRow whose required attributes of the value part 
	 * will be compared with those of this.
	 * @return a boolean.
	 */
	bool equalByRequiredValue(PostProcessingRow* x) ;
	
#ifndef WITHOUT_ACS
	/**
	 * Return this row in the form of an IDL struct.
	 * @return The values of this row as a PostProcessingRowIDL struct.
	 */
	asdmIDL::PostProcessingRowIDL *toIDL() const;
	
	/**
	 * Define the content of a PostProcessingRowIDL struct from the values
	 * found in this row.
	 *
	 * @param x a reference to the PostProcessingRowIDL struct to be set.
	 *
	 */
	 void toIDL(asdmIDL::PostProcessingRowIDL& x) const;
#endif
	
#ifndef WITHOUT_ACS
	/**
	 * Fill the values of this row from the IDL struct PostProcessingRowIDL.
	 * @param x The IDL struct containing the values used to fill this row.
	 * @throws ConversionException
	 */
	void setFromIDL (asdmIDL::PostProcessingRowIDL x) ;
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

	std::map<std::string, PostProcessingAttributeFromBin> fromBinMethods;
void postProcessingIdFromBin( EndianIStream& eis);
void intentFromBin( EndianIStream& eis);

void descriptionFromBin( EndianIStream& eis);
void numSpectralWindowFromBin( EndianIStream& eis);
void numScanFromBin( EndianIStream& eis);
void scanNumberFromBin( EndianIStream& eis);
void calibrationStrategyFromBin( EndianIStream& eis);
void spectralWindowIdFromBin( EndianIStream& eis);
void execBlockIdFromBin( EndianIStream& eis);


	 /**
	  * Deserialize a stream of bytes read from an EndianIStream to build a PointingRow.
	  * @param eiss the EndianIStream to be read.
	  * @param table the PostProcessingTable to which the row built by deserialization will be parented.
	  * @param attributesSeq a vector containing the names of the attributes . The elements order defines the order 
	  * in which the attributes are written in the binary serialization.
	  */
	 static PostProcessingRow* fromBin(EndianIStream& eis, PostProcessingTable& table, const std::vector<std::string>& attributesSeq);	 
 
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
	PostProcessingTable &table;
	/**
	 * Whether this row has been added to the table or not.
	 */
	bool hasBeenAdded;

	// This method is used by the Table class when this row is added to the table.
	void isAdded(bool added);


	/**
	 * Create a PostProcessingRow.
	 * <p>
	 * This constructor is private because only the
	 * table can create rows.  All rows know the table
	 * to which they belong.
	 * @param table The table to which this row belongs.
	 */ 
	PostProcessingRow (PostProcessingTable &table);

	/**
	 * Create a PostProcessingRow using a copy constructor mechanism.
	 * <p>
	 * Given a PostProcessingRow row and a PostProcessingTable table, the method creates a new
	 * PostProcessingRow owned by table. Each attribute of the created row is a copy (deep)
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
	 PostProcessingRow (PostProcessingTable &table, PostProcessingRow *row);
	 	
	////////////////////////////////
	// Intrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute postProcessingId
	
	

	Tag postProcessingId;

	
	
 	
 	/**
 	 * Set postProcessingId with the specified Tag value.
 	 * @param postProcessingId The Tag value to which postProcessingId is to be set.
		
 		
			
 	 * @throw IllegalAccessException If an attempt is made to change this field after is has been added to the table.
 	 		
 	 */
 	void setPostProcessingId (Tag postProcessingId);
  		
	

	
	// ===> Attribute intent
	
	

	PostProcessingIntentMod::PostProcessingIntent intent;

	
	
 	

	
	// ===> Attribute description, which is optional
	
	
	bool descriptionExists;
	

	std::string description;

	
	
 	

	
	// ===> Attribute numSpectralWindow, which is optional
	
	
	bool numSpectralWindowExists;
	

	int numSpectralWindow;

	
	
 	

	
	// ===> Attribute numScan, which is optional
	
	
	bool numScanExists;
	

	int numScan;

	
	
 	

	
	// ===> Attribute scanNumber, which is optional
	
	
	bool scanNumberExists;
	

	std::vector<int > scanNumber;

	
	
 	

	
	// ===> Attribute calibrationStrategy, which is optional
	
	
	bool calibrationStrategyExists;
	

	std::string calibrationStrategy;

	
	
 	

	////////////////////////////////
	// Extrinsic Table Attributes //
	////////////////////////////////
	
	
	// ===> Attribute execBlockId, which is optional
	
	
	bool execBlockIdExists;
	

	std::vector<Tag>  execBlockId;

	
	
 	

	
	// ===> Attribute spectralWindowId, which is optional
	
	
	bool spectralWindowIdExists;
	

	std::vector<Tag>  spectralWindowId;

	
	
 	

	///////////
	// Links //
	///////////
	
	
		


	

	
		


	

	
/*
	////////////////////////////////////////////////////////////
	// binary-deserialization material from an EndianIStream  //
	////////////////////////////////////////////////////////////
	std::map<std::string, PostProcessingAttributeFromBin> fromBinMethods;
void postProcessingIdFromBin( EndianIStream& eis);
void intentFromBin( EndianIStream& eis);

void descriptionFromBin( EndianIStream& eis);
void numSpectralWindowFromBin( EndianIStream& eis);
void numScanFromBin( EndianIStream& eis);
void scanNumberFromBin( EndianIStream& eis);
void calibrationStrategyFromBin( EndianIStream& eis);
void spectralWindowIdFromBin( EndianIStream& eis);
void execBlockIdFromBin( EndianIStream& eis);

*/
	
	///////////////////////////////////
	// text-deserialization material //
	///////////////////////////////////
	std::map<std::string, PostProcessingAttributeFromText> fromTextMethods;
	
void postProcessingIdFromText (const std::string & s);
	
	
void intentFromText (const std::string & s);
	

	
void descriptionFromText (const std::string & s);
	
	
void numSpectralWindowFromText (const std::string & s);
	
	
void numScanFromText (const std::string & s);
	
	
void scanNumberFromText (const std::string & s);
	
	
void calibrationStrategyFromText (const std::string & s);
	
	
void spectralWindowIdFromText (const std::string & s);
	
	
void execBlockIdFromText (const std::string & s);
	
	
	
	/**
	 * Serialize this into a stream of bytes written to an EndianOSStream.
	 * @param eoss the EndianOSStream to be written to
	 */
	 void toBin(EndianOSStream& eoss);
	 	 
	 /**
	  * Deserialize a stream of bytes read from an EndianIStream to build a PointingRow.
	  * @param eiss the EndianIStream to be read.
	  * @param table the PostProcessingTable to which the row built by deserialization will be parented.
	  * @param attributesSeq a vector containing the names of the attributes . The elements order defines the order 
	  * in which the attributes are written in the binary serialization.

	 static PostProcessingRow* fromBin(EndianIStream& eis, PostProcessingTable& table, const std::vector<std::string>& attributesSeq);	 
		*/
};

} // End namespace asdm

#endif /* PostProcessing_CLASS */
