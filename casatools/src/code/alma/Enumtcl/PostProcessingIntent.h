/*
 *
 * /////////////////////////////////////////////////////////////////
 * // WARNING!  DO NOT MODIFY THIS FILE!                          //
 * //  ---------------------------------------------------------  //
 * // | This is generated code using a C++ template function!   | //
 * // ! Do not modify this file.                                | //
 * // | Any changes will be lost when the file is re-generated. | //
 * //  ---------------------------------------------------------  //
 * /////////////////////////////////////////////////////////////////
 *
 */


#if     !defined(_POSTPROCESSINGINTENT_H)

#include <alma/Enumerations/CPostProcessingIntent.h>
#define _POSTPROCESSINGINTENT_H
#endif 

#if     !defined(_POSTPROCESSINGINTENT_HH)

#include <alma/Enumtcl/Enum.hpp>

template<>
 struct enum_set_traits<PostProcessingIntentMod::PostProcessingIntent> : public enum_set_traiter<PostProcessingIntentMod::PostProcessingIntent,3,PostProcessingIntentMod::CUBE_HANNING> {};

template<>
class enum_map_traits<PostProcessingIntentMod::PostProcessingIntent,void> : public enum_map_traiter<PostProcessingIntentMod::PostProcessingIntent,void> {
public:
  static bool   init_;
  static std::string typeName_;
  static std::string enumerationDesc_;
  static std::string order_;
  static std::string xsdBaseType_;
  static bool   init(){
    EnumPar<void> ep;
    m_.insert(std::pair<PostProcessingIntentMod::PostProcessingIntent,EnumPar<void> >
     (PostProcessingIntentMod::CONTINUUM,ep((int)PostProcessingIntentMod::CONTINUUM,"CONTINUUM","un-documented")));
    m_.insert(std::pair<PostProcessingIntentMod::PostProcessingIntent,EnumPar<void> >
     (PostProcessingIntentMod::CUBE,ep((int)PostProcessingIntentMod::CUBE,"CUBE","un-documented")));
    m_.insert(std::pair<PostProcessingIntentMod::PostProcessingIntent,EnumPar<void> >
     (PostProcessingIntentMod::CUBE_HANNING,ep((int)PostProcessingIntentMod::CUBE_HANNING,"CUBE_HANNING","un-documented")));
    return true;
  }
  static std::map<PostProcessingIntentMod::PostProcessingIntent,EnumPar<void> > m_;
};
#define _POSTPROCESSINGINTENT_HH
#endif
