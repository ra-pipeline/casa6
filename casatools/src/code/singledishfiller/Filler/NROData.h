/*
 * NROData.h
 *
 *  Created on: May 16, 2016
 *      Author: wataru kawasaki
 */

#ifndef SINGLEDISH_FILLER_NRODATA_H_
#define SINGLEDISH_FILLER_NRODATA_H_

#include <string>

#define NRO_ARYMAX 35
#define SCNLEN_HEADER_SIZE 424

namespace casa { //# NAMESPACE CASA - BEGIN
namespace sdfiller { //# NAMESPACE SDFILLER - BEGIN

struct NRODataObsHeader {
  std::string LOFIL0;
  std::string VER0;
  std::string GROUP0;
  std::string PROJ0;
  std::string SCHED0;
  std::string OBSVR0;
  std::string LOSTM0;
  std::string LOETM0;
  int ARYNM0;
  int NSCAN0;
  std::string TITLE0;
  std::string OBJ0;
  std::string EPOCH0;
  double RA00;
  double DEC00;
  double GL00;
  double GB00;
  int NCALB0;
  int SCNCD0;
  std::string SCMOD0;
  double VEL0;
  std::string VREF0;
  std::string VDEF0;
  std::string SWMOD0;
  double FRQSW0;
  double DBEAM0;
  double MLTOF0;
  double CMTQ0;
  double CMTE0;
  double CMTSOM0;
  double CMTNODE0;
  double CMTI0;
  std::string CMTTMO0;
  double SBDX0;
  double SBDY0;
  double SBDZ10;
  double SBDZ20;
  double DAZP0;
  double DELP0;
  int CBIND0;
  int NCH0;
  int CHRANGE0[2];
  double ALCTM0;
  double IPTIM0;
  double PA0;
  std::string RX0[NRO_ARYMAX];
  double HPBW0[NRO_ARYMAX];
  double EFFA0[NRO_ARYMAX];
  double EFFB0[NRO_ARYMAX];
  double EFFL0[NRO_ARYMAX];
  double EFSS0[NRO_ARYMAX];
  double GAIN0[NRO_ARYMAX];
  std::string HORN0[NRO_ARYMAX];
  std::string POLTP0[NRO_ARYMAX];
  double POLDR0[NRO_ARYMAX];
  double POLAN0[NRO_ARYMAX];
  double DFRQ0[NRO_ARYMAX];
  std::string SIDBD0[NRO_ARYMAX];
  int REFN0[NRO_ARYMAX];
  int IPINT0[NRO_ARYMAX];
  int MULTN0[NRO_ARYMAX];
  double MLTSCF0[NRO_ARYMAX];
  std::string LAGWIN0[NRO_ARYMAX];
  double BEBW0[NRO_ARYMAX];
  double BERES0[NRO_ARYMAX];
  double CHWID0[NRO_ARYMAX];
  int ARRY0[NRO_ARYMAX];
  int NFCAL0[NRO_ARYMAX];
  double F0CAL0[NRO_ARYMAX];
  double FQCAL0[NRO_ARYMAX][10];
  double CHCAL0[NRO_ARYMAX][10];
  double CWCAL0[NRO_ARYMAX][10];
  int SCNLEN0;
  int SBIND0;
  int IBIT0;
  std::string SITE0;
  std::string TRK_TYPE;
  std::string SCAN_COORD;
  int NBEAM;
  int NPOL;
  int NSPWIN;
  int CHMAX;
  std::string VERSION;
  int16_t ARRYTB[36];
  std::string POLNAME[12];
  std::string CDMY1;
};

struct NRODataScanData {
  std::string LSFIL0;
  int ISCN0;
  std::string LAVST0;
  std::string SCNTP0;
  double DSCX0;
  double DSCY0;
  double SCX0;
  double SCY0;
  double PAZ0;
  double PEL0;
  double RAZ0;
  double REL0;
  double XX0;
  double YY0;
  std::string ARRYT0;
  float TEMP0;
  float PATM0;
  float PH200;
  float VWIND0;
  float DWIND0;
  float TAU0;
  float TSYS0;
  float BATM0;
  int LINE0;
  int IDMY1[4];
  double VRAD0;
  double FRQ00;
  double FQTRK0;
  double FQIF10;
  double ALCV0;
  double OFFCD0[2][2];
  int IDMY0;
  int IDMY2;
  double DPFRQ0;
  std::string ARRYSCN;
  std::string CDMY1;
  double SFCTR0;
  double ADOFF0;
  std::string LDATA;
};
 
} //# NAMESPACE SDFILLER - END
} //# NAMESPACE CASA - END

#endif /* SINGLEDISH_FILLER_NROOBSHEADER_H_ */
