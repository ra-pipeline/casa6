 /*******************************************************************************
 * ALMA - Atacama Large Millimeter Array
 * (c) Instituto de Estructura de la Materia, 2011
 * (in the framework of the ALMA collaboration).
 * All rights reserved.
 * 
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 * 
 * This library is distributed in the hope that it will be useful, 
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 * 
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307  USA
 *******************************************************************************/

#include <string>
#include <vector>
#include <iostream>
#include <fstream>
#include <math.h> 
#include <string.h>
#include <stdlib.h>
#include <iomanip>

using namespace std;

#include <atmosphere/ATM/ATMPercent.h>
#include <atmosphere/ATM/ATMPressure.h>
#include <atmosphere/ATM/ATMNumberDensity.h>
#include <atmosphere/ATM/ATMMassDensity.h>
#include <atmosphere/ATM/ATMTemperature.h>
#include <atmosphere/ATM/ATMLength.h>
#include <atmosphere/ATM/ATMInverseLength.h>
#include <atmosphere/ATM/ATMOpacity.h>
#include <atmosphere/ATM/ATMAngle.h>
#include <atmosphere/ATM/ATMHumidity.h>
#include <atmosphere/ATM/ATMFrequency.h>
#include <atmosphere/ATM/ATMWaterVaporRadiometer.h>
#include <atmosphere/ATM/ATMWVRMeasurement.h>
#include <atmosphere/ATM/ATMProfile.h>
#include <atmosphere/ATM/ATMSpectralGrid.h>
#include <atmosphere/ATM/ATMRefractiveIndex.h>
#include <atmosphere/ATM/ATMRefractiveIndexProfile.h>
#include <atmosphere/ATM/ATMSkyStatus.h>
using namespace atm;

int main()
{  
  unsigned int atmType = 1; // TROPICAL  // Atmospheric type (to reproduce behavior above the tropopause)
  Temperature      T( 270.0,"K" );       // Ground temperature
  Pressure         P( 560.0,"mb");       // Ground Pressure
  Humidity         H(  20.0,"%" );       // Ground Relative Humidity (indication)
  Length         Alt(  5000,"m" );       // Altitude of the site 
  Length         WVL(   2.0,"km");       // Water vapor scale height
  double         TLR=  -5.6      ;       // Tropospheric lapse rate (must be in K/km)
  Length      topAtm(  95.0,"km");       // Upper atm. boundary for calculations
  Pressure     Pstep(   5.0,"mb");       // Primary pressure step (10.0 mb)

  string namefile;
  namefile="results.txt" ;
  ofstream myfile(namefile.c_str());


  myfile<<"! SkyStatusTest: BASIC ATMOSPHERIC PARAMETERS TO GENERATE REFERENCE ATMOSPHERIC PROFILE"<<endl; 
  myfile<<"! SkyStatusTest:   "<<endl;
  myfile<<"! SkyStatusTest: Ground temperature T:         " << T.get()         << " K"    <<endl; 
  myfile<<"! SkyStatusTest: Ground pressure P:            " << P.get("mb")     << " mb"   <<endl; 
  myfile<<"! SkyStatusTest: Relative humidity rh:         " << H.get("%")      << " %"    <<endl; 
  myfile<<"! SkyStatusTest: Scale height h0:              " << WVL.get("km")   << " km"   <<endl; 
  myfile<<"! SkyStatusTest: Pressure step dp:             " << Pstep.get("mb") << " mb"   <<endl; 
  myfile<<"! SkyStatusTest: Altitude alti:                " << Alt.get()       << " m"    <<endl; 
  myfile<<"! SkyStatusTest: Attitude top atm profile atmh:" << topAtm.get("km")<< " km"   <<endl; 
  myfile<<"! SkyStatusTest: Tropospherique lapse rate:    " << TLR                << " K/km" <<endl;

  double pressureStepFactor = 1.075;
  AtmProfile myProfile( Alt, P, T, TLR, H, WVL, Pstep, pressureStepFactor,  topAtm, atmType );

  myfile<<"! SkyStatusTest: Object myProfile built with the AtmProfile CONSTRUCTOR and the above entries"<< endl; 
  myfile<<"! SkyStatusTest: Atmospheric type:             " << myProfile.getAtmosphereType() <<endl;
  myfile<<"! SkyStatusTest: Number of layers returned:  " << myProfile.getNumLayer() <<endl;
  myfile<<"! SkyStatusTest: Layer parameters:  " <<endl;
   
    
    myfile << "! SkyStatusTest: size of Temperature Profile: " << myProfile.getTemperatureProfile().size() << endl;
    myfile << "!   H0_layer  H1_layer  Layer Thickness   Pressure    Temperature             WaterVapor             O3           CO          N2O          HCl          HCN  "  << endl;
    myfile << "!      (m)       (m)          (m)           (mb)          (K)            kg m^-3        m^-3        m^-3         m^-3         m^-3         m^-3         m^-3 "  << endl;
    double alt0=Alt.get();
    double alt1=alt0;
   for(unsigned int i=0; i<myProfile.getNumLayer(); i++){
     alt1=alt0+myProfile.getLayerThickness(i).get("m");
     myfile << "!"
            << fixed << showpoint << setprecision(3) << setw(11) << alt0 
            << fixed << showpoint << setprecision(3) << setw(11) << alt1
 	    << fixed << showpoint << setprecision(3) << setw(11) << myProfile.getLayerThickness(i).get("m")  << "      "       
	    << fixed << showpoint << setprecision(3) << setw(9) << myProfile.getLayerPressure(i).get("mb")  << "    "
	    << fixed << showpoint << setprecision(3) << setw(9) << myProfile.getLayerTemperature(i).get("K") << "      "  
	    << scientific << showpoint << setprecision(5) << setw(13) << myProfile.getLayerWaterVaporMassDensity(i).get("kgm**-3")  
	    << scientific << showpoint << setprecision(5) << setw(13) << myProfile.getLayerWaterVaporNumberDensity(i).get("m**-3")  
	    << scientific << showpoint << setprecision(5) << setw(13) << myProfile.getLayerO3(i).get("m**-3")    
	    << scientific << showpoint << setprecision(5) << setw(13) << myProfile.getLayerCO(i).get("m**-3")        
	    << scientific << showpoint << setprecision(5) << setw(13) << myProfile.getLayerN2O(i).get("m**-3")
	    << scientific << showpoint << setprecision(5) << setw(13) << myProfile.getLayerHCl(i).get("m**-3")
	    << scientific << showpoint << setprecision(5) << setw(13) << myProfile.getLayerHCN(i).get("m**-3")
	    << endl;
     alt0=alt1;
   }

  myfile   << "! SkyStatusTest: First guess precipitable water vapor content: " << myProfile.getGroundWH2O().get("mm") << "mm" << endl;
  myfile   << "! SkyStatusTest: (This value is estimated from the relative humidity at ground level and the water vapor scale height)" << endl;
  myfile   << "! SkyStatusTest:   " << endl;
    
  myfile   << "! SkyStatusTest:    TEST FOR ONE SPECTRAL WINDOW WITH SEVERAL CHANNELS     " << endl;
  myfile   << "! SkyStatusTest:    =====================================================  " << endl;
  myfile   << "! SkyStatusTest:  " << endl;

  unsigned int numchan=100;
  unsigned int refchan=51;      
  Frequency reffreq(500.10,"GHz");  
  /* unsigned int numchan=50;
  unsigned int refchan=26;      
  Frequency reffreq(372.00,"GHz"); */
  Frequency chansep(0.1,"GHz");
  
  SpectralGrid spectral_band(numchan, refchan, reffreq, chansep);
  RefractiveIndexProfile refractive_index_spectrum(spectral_band, myProfile); 
  SkyStatus sky_spectrum(refractive_index_spectrum);

  sky_spectrum.setAirMass(1.0);
  sky_spectrum.setUserWH2O(0.33,"mm");

  myfile << "! SkyStatusTest: water vapor column: " << sky_spectrum.getUserWH2O().get("mm") << " mm" << endl;
  myfile << "! SkyStatusTest: Air mass          : " << sky_spectrum.getAirMass() << endl;
  myfile << "! " << endl;




  /*  myfile << "! Frequency         Sky        D_Sky_Trm     T_EBB     < --------------------------------------------------------------------------------------" <<
    " Total opacities along the atmospheric path ------------------------------------------------------------------------------" <<
    "----------------------------------------------------------------------->" << endl;
  myfile << "!   (GHz)       Transmission  (D_nu=100Hz)    (K)       Wet_CIA      Dry_CIA      H2O Line      HH16O_Lin      HH16OV2Lin        HH17O_Lin         HH18O_Lin  " <<
    "        HDO_Lin           O2_Lines           16O16O_Lin           16O2Vib_L              16O17O_Lin             16O18O_Lin                 O3_Lines   16O3_Lin   16O3_V1_L " <<
    " 16O3_V2_L  16O3_V3_L  16O16O17O  16O16O18O  16O17O16O  16O18O16O     N2O        CO        HCl        HCN" << endl;
  */
  
  myfile << "! Frequency         Sky        D_Sky_Trm     T_EBB     < -------------------------------------------------------------------------------------- Total opacities along the atmospheric path ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->" << endl;
  myfile << "!   (GHz)       Transmission  (D_nu=100Hz)    (K)       Wet_CIA    Dry_CIA     H2O Line    HH16O_Lin  HH16OV2Lin  HH17O_Lin    HH18O_Lin    HDO_Lin    O2_Lines   16O16O_Lin   16O2Vib_L  16O17O_Lin  16O18O_Lin   O3_Lines    16O3_Lin   16O3_V1_L   16O3_V2_L   16O3_V3_L   16O16O17O   16O16O18O   16O17O16O   16O18O16O       N2O         CO          HCl         HCN  " << endl;

  unsigned int numchanDF=3;
  unsigned int refchanDF=2;        
  Frequency chansepDF(0.0000005,"GHz");
  Frequency reffreqDF;
  double TransmissionVariation;
  double delta_right;
  double delta_left;


  for(unsigned int i=1; i<sky_spectrum.getNumChan(0)-1; i++){

    reffreqDF=sky_spectrum.getChanFreq(i);
    SpectralGrid spectral_bandDF(numchanDF, refchanDF, reffreqDF, chansepDF);
    RefractiveIndexProfile refractive_index_spectrumDF(spectral_bandDF, myProfile); 
    SkyStatus sky_spectrumDF(refractive_index_spectrumDF);
    delta_right=(sky_spectrumDF.getSkyTransmission(2)-sky_spectrumDF.getSkyTransmission(1)); // /sky_spectrumDF.getSkyTransmission(1);
    delta_left= (sky_spectrumDF.getSkyTransmission(0)-sky_spectrumDF.getSkyTransmission(1)); // /sky_spectrumDF.getSkyTransmission(1);;
    if(abs(delta_right)>abs(delta_left)){TransmissionVariation=delta_right;}else{TransmissionVariation=delta_left;}   
    
    //    if(int(10*sky_spectrum.getNumChan(0)/i)==10*int(sky_spectrum.getNumChan(0)/i)){cout << 10*int(sky_spectrum.getNumChan(0)/i) << "% completed" << endl;}
    
    myfile << fixed << showpoint << setprecision(7) << setw(13) << sky_spectrum.getChanFreq(i).get("GHz") 
	   << fixed << showpoint << setprecision(8) << setw(14) << sky_spectrum.getSkyTransmission(i)
	   << fixed << showpoint << setprecision(8) << setw(14) << TransmissionVariation
	   << fixed << showpoint << setprecision(4) << setw(10) << sky_spectrum.getTebbSky(i).get("K") 
	   << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getH2OContOpacity(i).get()  
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getDryContOpacity(i).get() 
 	   << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getH2OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getHH16OLinesOpacity(i).get() 
	   << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getHH16OV2LinesOpacity(i).get() 
	   << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getHH17OLinesOpacity(i).get() 
	   << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getHH18OLinesOpacity(i).get() 
	   << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getHDOLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getO2LinesOpacity(i).get() 
	   << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16OVIBLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O17OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O18OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getO3LinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16O16OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16O16OV1LinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16O16OV2LinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16O16OV3LinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16O17OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O16O18OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O17O16OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.get16O18O16OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getN2OLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getCOLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getHClLinesOpacity(i).get() 
           << fixed << showpoint << setprecision(6) << setw(12) << sky_spectrum.getHCNLinesOpacity(i).get() 
	   << endl;    
  }

  return 0;

}







