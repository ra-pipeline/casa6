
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
 * /////////////////////////////////////////////////////////////////
 * // WARNING!  DO NOT MODIFY THIS FILE!                          //
 * //  ---------------------------------------------------------  //
 * // | This is generated code!  Do not modify this file.       | //
 * // | Any changes will be lost when the file is re-generated. | //
 * //  ---------------------------------------------------------  //
 * /////////////////////////////////////////////////////////////////
 *
 * File CPostProcessingIntent.cpp
 */
#include <sstream>
#include <alma/Enumerations/CPostProcessingIntent.h>
#include <string>
using namespace std;

int CPostProcessingIntent::version() {
	return PostProcessingIntentMod::version;
	}
	
string CPostProcessingIntent::revision () {
	return PostProcessingIntentMod::revision;
}

unsigned int CPostProcessingIntent::size() {
	return 3;
	}
	
	
const std::string& CPostProcessingIntent::sCONTINUUM = "CONTINUUM";
	
const std::string& CPostProcessingIntent::sCUBE = "CUBE";
	
const std::string& CPostProcessingIntent::sCUBE_HANNING = "CUBE_HANNING";
	
const std::vector<std::string> CPostProcessingIntent::names() {
    std::vector<std::string> enumSet;
    
    enumSet.insert(enumSet.end(), CPostProcessingIntent::sCONTINUUM);
    
    enumSet.insert(enumSet.end(), CPostProcessingIntent::sCUBE);
    
    enumSet.insert(enumSet.end(), CPostProcessingIntent::sCUBE_HANNING);
        
    return enumSet;
}

std::string CPostProcessingIntent::name(const PostProcessingIntentMod::PostProcessingIntent& f) {
    switch (f) {
    
    case PostProcessingIntentMod::CONTINUUM:
      return CPostProcessingIntent::sCONTINUUM;
    
    case PostProcessingIntentMod::CUBE:
      return CPostProcessingIntent::sCUBE;
    
    case PostProcessingIntentMod::CUBE_HANNING:
      return CPostProcessingIntent::sCUBE_HANNING;
    	
    }
    // Impossible siutation but....who knows with C++ enums
    throw badInt((int) f);
}

PostProcessingIntentMod::PostProcessingIntent CPostProcessingIntent::newPostProcessingIntent(const std::string& name) {
		
    if (name == CPostProcessingIntent::sCONTINUUM) {
        return PostProcessingIntentMod::CONTINUUM;
    }
    	
    if (name == CPostProcessingIntent::sCUBE) {
        return PostProcessingIntentMod::CUBE;
    }
    	
    if (name == CPostProcessingIntent::sCUBE_HANNING) {
        return PostProcessingIntentMod::CUBE_HANNING;
    }
    
    throw badString(name);
}

PostProcessingIntentMod::PostProcessingIntent CPostProcessingIntent::literal(const std::string& name) {
		
    if (name == CPostProcessingIntent::sCONTINUUM) {
        return PostProcessingIntentMod::CONTINUUM;
    }
    	
    if (name == CPostProcessingIntent::sCUBE) {
        return PostProcessingIntentMod::CUBE;
    }
    	
    if (name == CPostProcessingIntent::sCUBE_HANNING) {
        return PostProcessingIntentMod::CUBE_HANNING;
    }
    
    throw badString(name);
}

PostProcessingIntentMod::PostProcessingIntent CPostProcessingIntent::from_int(unsigned int i) {
	vector<string> names_ = names();
	if (i >= names_.size()) throw badInt(i);
	return newPostProcessingIntent(names_.at(i));
}

string CPostProcessingIntent::badString(const string& name) {
	return "'"+name+"' does not correspond to any literal in the enumeration 'PostProcessingIntent'.";
}

string CPostProcessingIntent::badInt(unsigned int i) {
	ostringstream oss ;
	oss << "'" << i << "' is out of range for the enumeration 'PostProcessingIntent'.";
	return oss.str();
}

namespace PostProcessingIntentMod {
	std::ostream & operator << ( std::ostream & out, const PostProcessingIntent& value) {
		out << CPostProcessingIntent::name(value);
		return out;
	}

	std::istream & operator >> ( std::istream & in , PostProcessingIntent& value ) {
		in.clear();
		string s ; 
  		in >> s;
  		try {
    		value = CPostProcessingIntent::literal(s);
  		}
  		catch (string & m) {
    		in.setstate(ios::failbit);
  		}
  		return in;
  	}
}

