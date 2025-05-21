##########################################################################
# test_stk_sd_SingleTargetImaging.py
#
# Copyright (C) 2018
# Associated Universities, Inc. Washington DC, USA.
#
# This script is free software; you can redistribute it and/or modify it
# under the terms of the GNU Library General Public License as published by
# the Free Software Foundation; either version 2 of the License, or (at your
# option) any later version.
#
# This library is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
# License for more details.
#
# [https://open-jira.nrao.edu/browse/CASR-598]
#
##########################################################################

################################################################################

# This script implements Single-Dish end-to-end/Stakeholder test using 
# the dataset : 
# MOUS uid://A001/X14c2/X104 
#   - Band-8, Rel-Off, Non-Eph, Single Target 
#   - 2 EBs 
#       - uid://A002/Xedbc85/Xb5b3 
#       - uid://A002/Xf3e416/X7f34
# 
# The calibration script (per EB) and imaging script have been generated using 
# the MDR QA2 script generator.
# CASA 6.5.4 Pipeline version was used for generating the scripts and the 
# initial statistics.  
#
# The detailed results of this test are output in a log file named : 
# 'test_stk_sd_SingleTargetImaging_result_<<datetime>>.log' 
#

################################################################################

import unittest
import os
import shutil
import time 
import datetime
import traceback
import glob 
from casatools import ctsys 

################################################################################


# Location of Data 
datapath = ctsys.resolve('stakeholder/alma/')



class test_stk_almaSD_mousX104(unittest.TestCase) :

    EB_dict = {'EB01': 'uid___A002_Xedbc85_Xb5b3', 
               'EB02': 'uid___A002_Xf3e416_X7f34'}

    ############################################################################
    
    @classmethod
    def setUpClass(cls) :

        for EB in cls.EB_dict.values() :
            
            existing_dir_list  = glob.glob(f'{EB}.ms*/')
            existing_file_list = glob.glob(f'{EB}.ms*')
            
            existing_name_list = [EB] + existing_dir_list + existing_file_list
            
            for name in existing_name_list :
                if os.path.exists(name) :
                    if os.path.isdir(name) : 
                        shutil.rmtree(name)
                    else : 
                        os.remove(name)

            shutil.copytree(datapath+EB, EB, symlinks=True)

        # Remove images existing from before 
        for f in glob.glob('M83_sci.spw*') :
            if os.path.exists(f) :
                try :
                    os.remove(f)
                except :
                    shutil.rmtree(f)

    ############################################################################

    @classmethod
    def tearDownClass(cls) :

        for EB in cls.EB_dict.values() :
            
            existing_dir_list  = glob.glob(f'{EB}.ms*/')
            existing_file_list = glob.glob(f'{EB}.ms*')
            
            existing_name_list = [EB] + existing_dir_list + existing_file_list
            
            for name in existing_name_list :
                if os.path.exists(name) :
                    if os.path.isdir(name) : 
                        shutil.rmtree(name)
                    else : 
                        os.remove(name)

        # Remove *.last files
        for lastfile in glob.glob('*.last') :
            if os.path.exists(lastfile) :
                os.remove(lastfile)

        # Remove images 
        for f in glob.glob('M83_sci.spw*') :
            if os.path.exists(f) :
                try :
                    os.remove(f)
                except :
                    shutil.rmtree(f)

    ############################################################################

    def test_stakeholder(self) :
        
        try:

            startTime=time.perf_counter()


            self._calibration_EB01_Xb5b3()
            #
            calib_EB01_Xb5b3_endTime=time.perf_counter()

            
            self._calibration_EB02_X7f34()
            #
            calib_EB02_X7f34_endTime=time.perf_counter()


            self._imaging_mousX104()
            #
            imaging_endTime=time.perf_counter()


            ####################################################################
            ####################################################################
            #
            #                    ***** CHECK STATS ***** 
            #
            # Begin Code to check stats of generated images/cubes by comparing 
            # against some initial values. 
            # Here these initial values were calculated using CASA 6.5.4 Pipeline. 
            #
            #===================================================================

            stats_dict = self._get_dict()
            
            ######################################## 

            datestring=datetime.datetime.today().isoformat(timespec='seconds').replace(':', '-')
            f=open('test_stk_sd_SingleTargetImaging_result_'+datestring+'.log', "w")

            f.write('\n***** E2E Stakeholder test for MOUS uid://A001/X14c2/X104 (Rel-Off, Single Target, Band-8). *****\n')
            f.write(f'\n{datestring}\n')

            f.write('\nEBs :')
            for EB in self.EB_dict.values() :
                f.write(f'\n {EB}')
            f.write('\n\n')

            ######################################## 
            
            image_file_name_list = ['M83_sci.spw17.cube.I.manual',
                                    'M83_sci.spw19.cube.I.manual',
                                    'M83_sci.spw21.cube.I.manual',
                                    'M83_sci.spw23.cube.I.manual']

            failed_test_results_list = []


            for image_file_name in image_file_name_list : 
            
                new_stats = imstat(imagename=image_file_name) 
            
                failed_test_results = []
       
                ####################
            
                f.write("\n---------------------\n")
                f.write(f"Comparison of stats for {image_file_name} :\n")   
                f.write("---------------------\n")
       
                for key in stats_dict[image_file_name].keys() :
                    
                    if key in ['maxpos', 'minpos',] :
                       
                        if stats_dict[image_file_name][key] == str(new_stats[key]) :
                            f.write(f"  Passed test for {key}.\n")
                        else : 
                            f.write(f"  FAILED test for {key}.\n")
                            failed_test_results.append(key)
           
                    elif key in ['flux', 'max', 'mean', 'medabsdevmed', 'median', 'min', 'npts', 'q1', 'q3', 'quartile', 'rms', 'sigma', 'sum', 'sumsq'] : 
       	         
                        if abs((stats_dict[image_file_name][key] - new_stats[key][0])/stats_dict[image_file_name][key]) < 0.01 :
                            f.write(f"  Passed test for {key}.\n")
                        else : 
                            f.write(f"  FAILED test for {key}.\n")
                            failed_test_results.append(key)
           
                ####################
           
                if failed_test_results == [] :
                    f.write("---------------------\n=> All stats match.\n---------------------\n\n")
                else : 
                    f.write("---------------------\n=> All stats did NOT match.\n")
                    f.write("The following do not match :\n")
                    for k in failed_test_results :
                        f.write("---\n")
                        f.write(f"Old {k} : {stats_dict[image_file_name][k]}\n")
                        f.write(f"New {k} : {new_stats[k]}\n")
                        #f.write("---\n")
                    f.write("---------------------\n\n")

                ####################

                failed_test_results_list.append(failed_test_results) 

            ########################################

            checkStats_endTime=time.perf_counter()

            ######################################## 

            times_recorded     = [startTime, calib_EB01_Xb5b3_endTime,
                                             calib_EB02_X7f34_endTime,
                                             imaging_endTime,
                                             checkStats_endTime]


            f.write('\n----------------------------------------\n\n')
            f.write('Total clock time was: '+str(datetime.timedelta(seconds=times_recorded[-1]-times_recorded[0])))
            f.write('\n\n----------------------------------------\n')

            f.write(f"\n {self.EB_dict['EB01']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[1]-times_recorded[0])))

            f.write(f"\n {self.EB_dict['EB02']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[2]-times_recorded[1])))

            f.write(f"\n Imaging : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[3]-times_recorded[2])))

            f.write(f"\n Checking Stats : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[4]-times_recorded[3])))


            f.write('\n\n----------------------------------------\n')

            f.write('\n\n\n********* End of stakeholder test for MOUS uid://A001/X14c2/X104 *********\n')

            ######################################## 

            f.close()
            
            if any(reg_result for reg_result in failed_test_results_list) :
                regstate = False
            else :
                regstate = True

            #===================================================================
            #
            # End of code to check stats of generated images/cubes. 
            #
            ####################################################################


            self.assertTrue(regstate, 
                            msg = "FAILED stakeholder test for MOUS uid://A001/X14c2/X104 (ALMA SD, Rel-Off, Single Target, Band-8)")


            ####################################################################
            ####################################################################

        except:
            formatted_traceback = traceback.format_exc()
            casalog.post("Exception running stakeholder test: %s" % str(formatted_traceback),"WARN")
            self.assertTrue(False, msg="Exception running stakeholder test: %s" % str(formatted_traceback))

    ############################################################################
    ############################################################################

        #===================================================================
        #
        # Here these initial values were calculated using 
        # CASA 6.5.4 Pipeline. 
        #
        #===================================================================


    def _get_dict(self) :

        stats_dict = {
              'M83_sci.spw17.cube.I.manual':
                  {'blc'          : '[0 0 0 0]',
                   'blcf'         : '13:37:16.519, -29.55.19.485, I, 4.903001e+11Hz',
                   'flux'         : -21.53466230055978,
                   'max'          : 19.42742156982422,
                   'maxpos'       : '[222  79   0 338]',
                   'maxposf'      : '13:36:54.033, -29.53.35.496, I, 4.906302e+11Hz',
                   'mean'         : -0.0001722351214970587,
                   'medabsdevmed' : 1.4140087366104126,
                   'median'       : -0.003345092525705695,
                   'min'          : -19.149028778076172,
                   'minpos'       : '[211  65   0 775]',
                   'minposf'      : '13:36:55.146, -29.53.53.936, I, 4.91057e+11Hz',
                   'npts'         : 24142246.0,
                   'q1'           : -1.4161862134933472,
                   'q3'           : 1.4118150472640991,
                   'quartile'     : 2.8280012607574463,
                   'rms'          : 2.1757712955637296,
                   'sigma'        : 2.175771333807708,
                   'sum'          : -4158.142673021879,
                   'sumsq'        : 114288927.35738249,
                   'trc'          : '[ 307  307    0 2047]',
                   'trcf'         : '13:36:45.438, -29.48.35.197, I, 4.922993e+11Hz'},
              'M83_sci.spw19.cube.I.manual':
                  {'blc'          : '[0 0 0 0]',
                   'blcf'         : '13:37:16.555, -29.55.19.959, I, 4.89155e+11Hz',
                   'flux'         : 1.247220245468632,
                   'max'          : 20.9669246673584,
                   'maxpos'       : '[205  57   0 134]',
                   'maxposf'      : '13:36:55.742, -29.54.04.771, I, 4.89417e+11Hz',
                   'mean'         : 1.000089684036528e-05,
                   'medabsdevmed' : 1.4302014880813658,
                   'median'       : 0.0006212764419615269,
                   'min'          : -22.676254272460938,
                   'minpos'       : '[ 68 206   0  33]',
                   'minposf'      : '13:37:09.644, -29.50.48.083, I, 4.89219e+11Hz',
                   'npts'         : 12011449.0,
                   'q1'           : -1.4303432703018188,
                   'q3'           : 1.4300626516342163,
                   'quartile'     : 2.860405921936035,
                   'rms'          : 2.270268147254996,
                   'sigma'        : 2.2702682417369586,
                   'sum'          : 120.12526235230871,
                   'sumsq'        : 61908419.01609217,
                   'trc'          : '[ 307  307    0 1023]',
                   'trcf'         : '13:36:45.402, -29.48.34.726, I, 4.91153e+11Hz'},
              'M83_sci.spw21.cube.I.manual':
                  {'blc'          : '[0 0 0 0]',
                   'blcf'         : '13:37:16.539, -29.55.19.755, I, 4.78902e+11Hz',
                   'flux'         : -72.51639891784478,
                   'max'          : 11.636042594909668,
                   'maxpos'       : '[219  83   0 716]',
                   'maxposf'      : '13:36:53.736, -29.53.27.433, I, 4.77504e+11Hz',
                   'mean'         : -0.0005933146912367185,
                   'medabsdevmed' : 0.9062008912442252,
                   'median'       : 0.0014916603686288,
                   'min'          : -12.617161750793457,
                   'minpos'       : '[193  47   0 883]',
                   'minposf'      : '13:36:56.442, -29.54.16.178, I, 4.77177e+11Hz',
                   'npts'         : 11460651.0,
                   'q1'           : -0.9052794575691223,
                   'q3'           : 0.9071231484413147,
                   'quartile'     : 1.812402606010437,
                   'rms'          : 1.3939495088543645,
                   'sigma'        : 1.3939494434008075,
                   'sum'          : -6799.77260943679,
                   'sumsq'        : 22269136.32787365,
                   'trc'          : '[ 299  299    0 1023]',
                   'trcf'         : '13:36:45.420, -29.48.34.964, I, 4.76904e+11Hz'},
              'M83_sci.spw23.cube.I.manual':
                  {'blc'          : '[0 0 0 0]',
                   'blcf'         : '13:37:16.586, -29.55.20.356, I, 4.80666e+11Hz',
                   'flux'         : -2.974779846358094,
                   'max'          : 10.577587127685547,
                   'maxpos'       : '[221  84   0  64]',
                   'maxposf'      : '13:36:53.659, -29.53.27.099, I, 4.80541e+11Hz',
                   'mean'         : -2.428192069127948e-05,
                   'medabsdevmed' : 0.8640379525022581,
                   'median'       : 0.001590452273376286,
                   'min'          : -10.262228012084961,
                   'minpos'       : '[186  38   0 813]',
                   'minposf'      : '13:36:57.288, -29.54.29.155, I, 4.79078e+11Hz',
                   'npts'         : 11533440.0,
                   'q1'           : -0.8630529642105103,
                   'q3'           : 0.8650433421134949,
                   'quartile'     : 1.7280963063240051,
                   'rms'          : 1.3275983411607797,
                   'sigma'        : 1.3275983984928539,
                   'sum'          : -280.0540753776304,
                   'sumsq'        : 20327888.16807416,
                   'trc'          : '[ 301  301    0 1023]',
                   'trcf'         : '13:36:45.374, -29.48.34.357, I, 4.78668e+11Hz'},
             }
        
        return stats_dict

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xedbc85_Xb5b3 ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.5.4 Pipeline version here.  
        # 
        # If and when a new MDR script is generated, then the new generated 
        # calibration script for this EB can simply be copy-pasted in place
        # of this code block. 
        # And just comment out these lines somewhere in the code :
        #   - Lines which check for the version of CASA 
        #   - Lines which have something like 'applyonly', because they use 
        #     the external 'analysisUtils'/aU. 
        #   - Maybe any other line, if they use 'analysisUtils'/aU 
        #
        #===================================================================


    def _calibration_EB01_Xb5b3(self) :
    
        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.18 2025/03/05 08:14:59 dpetry Exp $
        
        thesteps = []
        step_title = {0: 'Import of the ASDM',
                  1: 'listobs',
                  2: 'A priori flagging',
                  3: 'Generation of the Tsys cal table',
                  4: 'Generation of the Sky cal table',
                  5: 'Create caltable to convert the science target units from Kelvin to Jansky',
                  6: 'Do initial flagging',
                  7: 'Calibration of the data into Janskys',
                  8: 'Correction of residual atmospheric features (sdatmcor)',
                  9: 'Subtracting the baseline',
                  10: 'Split and concatenation'}
        
        #if 'applyonly' not in globals(): applyonly = False
        try:
          print('List of steps to be executed ...'+str(mysteps))
          thesteps = mysteps
        except:
          print('global variable mysteps not set.')
        if (thesteps==[]):
          thesteps = range(0,len(step_title))
          print('Executing all steps: ', thesteps)
        
        # The Python variable 'mysteps' will control which steps
        # are executed when you start the script using
        #   execfile('scriptForCalibration.py')
        # e.g. setting
        #   mysteps = [2,3,4]
        # before starting the script will make the script execute
        # only steps 2, 3, and 4
        # Setting mysteps = [] will make it execute all steps.
        
        #if applyonly != True: es = aU.stuffForScienceDataReduction()
        
        
        #if re.search('^6.5.4', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.5.4')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: M83
        #     field ids: [1]
        # CALIBRATE_BANDPASS: 
        #     field ids: ['']
        # CALIBRATE_DIFFGAIN: 
        #     field ids: ['']
        # CALIBRATE_FLUX: 
        #     field ids: ['']
        # CALIBRATE_FOCUS: 
        #     field ids: ['']
        # CALIBRATE_PHASE: 
        #     field ids: ['']
        # CALIBRATE_POINTING: J1316-3338
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: M83
        #     field ids: [1]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xedbc85_Xb5b3.ms') == False:
            importasdm('uid___A002_Xedbc85_Xb5b3', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xedbc85_Xb5b3.ms.listobs')
          listobs(vis = 'uid___A002_Xedbc85_Xb5b3.ms',
            listfile = 'uid___A002_Xedbc85_Xb5b3.ms.listobs')
          
          #if applyonly != True:
            #aU.getTPSampling(vis = 'uid___A002_Xedbc85_Xb5b3.ms', showplot = True, plotfile = 'uid___A002_Xedbc85_Xb5b3.ms.sampling.png')
            #for i in ['PM01', 'PM03']:
              #aU.getTPSampling(vis = 'uid___A002_Xedbc85_Xb5b3.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xedbc85_Xb5b3.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xedbc85_Xb5b3.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xedbc85_Xb5b3.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xedbc85_Xb5b3.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xedbc85_Xb5b3.ms.tsys')
          
          gencal(vis = 'uid___A002_Xedbc85_Xb5b3.ms',
            caltable = 'uid___A002_Xedbc85_Xb5b3.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xedbc85_Xb5b3.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xedbc85_Xb5b3.ms.tsys.plots.overlayTime/uid___A002_Xedbc85_Xb5b3.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xedbc85_Xb5b3.ms.tsys', msName='uid___A002_Xedbc85_Xb5b3.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xedbc85_Xb5b3.ms.sky')
          
          sdcal(infile = 'uid___A002_Xedbc85_Xb5b3.ms',
            outfile = 'uid___A002_Xedbc85_Xb5b3.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xedbc85_Xb5b3.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xedbc85_Xb5b3.ms.sky.plots.overlayTime/uid___A002_Xedbc85_Xb5b3.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xedbc85_Xb5b3.ms.sky', msName='uid___A002_Xedbc85_Xb5b3.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xedbc85_Xb5b3.ms',
             caltype='jyperk',
             caltable='uid___A002_Xedbc85_Xb5b3.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xedbc85_Xb5b3.ms',
            mode = 'manual',
            spw = '17:0~63;1984~2047')
          
          flagdata(vis = 'uid___A002_Xedbc85_Xb5b3.ms',
            mode = 'manual',
            spw = '19:0~31;992~1023,21:0~31;992~1023,23:0~31;992~1023')
          
          
        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xedbc85_Xb5b3.ms', tsystable = 'uid___A002_Xedbc85_Xb5b3.ms.tsys', trim = False)
          
          offfields = ['0', '1']
          
          for i in [1]:
            applycal(vis = 'uid___A002_Xedbc85_Xb5b3.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xedbc85_Xb5b3.ms.tsys', 'uid___A002_Xedbc85_Xb5b3.ms.sky', 'uid___A002_Xedbc85_Xb5b3.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xedbc85_Xb5b3.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xedbc85_Xb5b3.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xedbc85_Xb5b3.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '1',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xedbc85_Xb5b3.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xedbc85_Xb5b3.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xedbc85_Xb5b3.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xedbc85_Xb5b3.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xedbc85_Xb5b3.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xedbc85_Xb5b3.ms.cal')
          
          os.system('cp -Rf uid___A002_Xedbc85_Xb5b3.ms.bl uid___A002_Xedbc85_Xb5b3.ms.cal')

        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xf3e416_X7f34 ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.5.4 Pipeline version here.  
        # 
        # If and when a new MDR script is generated, then the new generated 
        # calibration script for this EB can simply be copy-pasted in place
        # of this code block. 
        # And just comment out these lines somewhere in the code :
        #   - Lines which check for the version of CASA 
        #   - Lines which have something like 'applyonly', because they use 
        #     the external 'analysisUtils'/aU. 
        #   - Maybe any other line, if they use 'analysisUtils'/aU 
        #
        #===================================================================


    def _calibration_EB02_X7f34(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.18 2025/03/05 08:14:59 dpetry Exp $
        
        thesteps = []
        step_title = {0: 'Import of the ASDM',
                  1: 'listobs',
                  2: 'A priori flagging',
                  3: 'Generation of the Tsys cal table',
                  4: 'Generation of the Sky cal table',
                  5: 'Create caltable to convert the science target units from Kelvin to Jansky',
                  6: 'Do initial flagging',
                  7: 'Calibration of the data into Janskys',
                  8: 'Correction of residual atmospheric features (sdatmcor)',
                  9: 'Subtracting the baseline',
                  10: 'Split and concatenation'}
        
        #if 'applyonly' not in globals(): applyonly = False
        try:
          print('List of steps to be executed ...'+str(mysteps))
          thesteps = mysteps
        except:
          print('global variable mysteps not set.')
        if (thesteps==[]):
          thesteps = range(0,len(step_title))
          print('Executing all steps: ', thesteps)
        
        # The Python variable 'mysteps' will control which steps
        # are executed when you start the script using
        #   execfile('scriptForCalibration.py')
        # e.g. setting
        #   mysteps = [2,3,4]
        # before starting the script will make the script execute
        # only steps 2, 3, and 4
        # Setting mysteps = [] will make it execute all steps.
        
        #if applyonly != True: es = aU.stuffForScienceDataReduction()
        
        
        #if re.search('^6.5.4', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.5.4')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: M83
        #     field ids: [1]
        # CALIBRATE_BANDPASS: 
        #     field ids: ['']
        # CALIBRATE_DIFFGAIN: 
        #     field ids: ['']
        # CALIBRATE_FLUX: 
        #     field ids: ['']
        # CALIBRATE_FOCUS: 
        #     field ids: ['']
        # CALIBRATE_PHASE: 
        #     field ids: ['']
        # CALIBRATE_POINTING: J1325-4301
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: M83
        #     field ids: [1]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xf3e416_X7f34.ms') == False:
            importasdm('uid___A002_Xf3e416_X7f34', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xf3e416_X7f34.ms.listobs')
          listobs(vis = 'uid___A002_Xf3e416_X7f34.ms',
            listfile = 'uid___A002_Xf3e416_X7f34.ms.listobs')
          
          #if applyonly != True:
            #aU.getTPSampling(vis = 'uid___A002_Xf3e416_X7f34.ms', showplot = True, plotfile = 'uid___A002_Xf3e416_X7f34.ms.sampling.png')
            #for i in ['PM01', 'PM02', 'PM04']:
              #aU.getTPSampling(vis = 'uid___A002_Xf3e416_X7f34.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xf3e416_X7f34.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xf3e416_X7f34.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xf3e416_X7f34.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xf3e416_X7f34.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xf3e416_X7f34.ms.tsys')
          
          gencal(vis = 'uid___A002_Xf3e416_X7f34.ms',
            caltable = 'uid___A002_Xf3e416_X7f34.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xf3e416_X7f34.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xf3e416_X7f34.ms.tsys.plots.overlayTime/uid___A002_Xf3e416_X7f34.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xf3e416_X7f34.ms.tsys', msName='uid___A002_Xf3e416_X7f34.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xf3e416_X7f34.ms.sky')
          
          sdcal(infile = 'uid___A002_Xf3e416_X7f34.ms',
            outfile = 'uid___A002_Xf3e416_X7f34.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xf3e416_X7f34.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xf3e416_X7f34.ms.sky.plots.overlayTime/uid___A002_Xf3e416_X7f34.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xf3e416_X7f34.ms.sky', msName='uid___A002_Xf3e416_X7f34.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xf3e416_X7f34.ms',
             caltype='jyperk',
             caltable='uid___A002_Xf3e416_X7f34.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xf3e416_X7f34.ms',
            mode = 'manual',
            spw = '17:0~63;1984~2047')
          
          flagdata(vis = 'uid___A002_Xf3e416_X7f34.ms',
            mode = 'manual',
            spw = '19:0~31;992~1023,21:0~31;992~1023,23:0~31;992~1023')
          
          
        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xf3e416_X7f34.ms', tsystable = 'uid___A002_Xf3e416_X7f34.ms.tsys', trim = False)
          
          offfields = ['0', '1']
          
          for i in [1]:
            applycal(vis = 'uid___A002_Xf3e416_X7f34.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xf3e416_X7f34.ms.tsys', 'uid___A002_Xf3e416_X7f34.ms.sky', 'uid___A002_Xf3e416_X7f34.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xf3e416_X7f34.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xf3e416_X7f34.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xf3e416_X7f34.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '1',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xf3e416_X7f34.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xf3e416_X7f34.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xf3e416_X7f34.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xf3e416_X7f34.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xf3e416_X7f34.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xf3e416_X7f34.ms.cal')
          
          os.system('cp -Rf uid___A002_Xf3e416_X7f34.ms.bl uid___A002_Xf3e416_X7f34.ms.cal')

        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #                      ***** IMAGING ***** 
        #
        # Beginning of imaging code for this MOUS, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.5.4 Pipeline version here.  
        # 
        # If and when a new MDR script is generated, then the new generated 
        # calibration script for this EB can simply be copy-pasted in place
        # of this code block. 
        # And just comment out these lines somewhere in the code :
        #   - Lines which check for the version of CASA 
        #   - Lines which have something like 'applyonly', because they use 
        #     the external 'analysisUtils'/aU. 
        #   - Maybe any other line, if they use 'analysisUtils'/aU 
        #
        #===================================================================


    def _imaging_mousX104(self) :

        # ALMA Data Reduction Script
        
        # SD Imaging
        # Created using $Id: almaqa2csg.py,v 2.18 2025/03/05 08:14:59 dpetry Exp $
        
        thesteps = []
        step_title = {0: 'Define the calibrated datasets',
                  1: 'Define the imaging parameters',
                  2: 'Image the Science Target',
                  3: 'Correct the brightness unit in the image header',
                  4: 'Add Restoring Beam Header Information to the Science Image',
                  5: 'Export images to fits'}
        
        #if 'applyonly' not in globals(): applyonly = False
        try:
          print('List of steps to be executed ...'+str(mysteps))
          thesteps = mysteps
        except:
          print('global variable mysteps not set.')
        if (thesteps==[]):
          thesteps = range(0,len(step_title))
          print('Executing all steps: ', thesteps)
        
        # The Python variable 'mysteps' will control which steps
        # are executed when you start the script using
        #   execfile('scriptForCalibration.py')
        # e.g. setting
        #   mysteps = [2,3,4]
        # before starting the script will make the script execute
        # only steps 2, 3, and 4
        # Setting mysteps = [] will make it execute all steps.
        
        #if re.search('^6.5.4', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.5.4')
        
        
        # Define the calibrated datasets
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          msNames = [ \
          'uid___A002_Xedbc85_Xb5b3.ms.cal', \
          'uid___A002_Xf3e416_X7f34.ms.cal', \
          ]
          
          # Time on source
          # uid___A002_Xedbc85_Xb5b3.ms = 49.4 min
          # uid___A002_Xf3e416_X7f34.ms = 46.0 min
          # Total = 95.4 min
        
        # Define the imaging parameters
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          # only the spectral windows listed below will be imaged
          spwIds = ['17', '19', '21', '23']
          
          blspwmap = {'17': '0', '19': '1', '21': '2', '23': '3'}
          
          myimagenames = {'17': '_sci.spw17.cube.I.manual',
                      '19': '_sci.spw19.cube.I.manual',
                      '21': '_sci.spw21.cube.I.manual',
                      '23': '_sci.spw23.cube.I.manual',
                      }
          
          myfields = {'1': 'M83',
                  }
          
          mymaxsizes = {'1': 271.0,
                    }
          
        
        # Image the Science Target
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          # the values below were calculated assuming fwhmfactor = 1.13
          
          theorybeam = {}
          theorybeam['17'] = 11.852118274698594 # mean freq = 491.25777732902793
          theorybeam['19'] = 11.879819277328872 # mean freq = 490.11227732904837
          theorybeam['21'] = 12.184358360181463 # mean freq = 477.8622811437458
          theorybeam['23'] = 12.13954564438261 # mean freq = 479.6262933418295
          
          # the values below were calculated assuming cell = theorybeam[spw]/9.0
          sfbeam = {}
          sfbeam['17'] = 13.259506904737302 # mean freq = 491.25777732902793
          sfbeam['19'] = 13.290271868568846 # mean freq = 490.11227732904837
          sfbeam['21'] = 13.620964735794205 # mean freq = 477.8622811437458
          sfbeam['23'] = 13.572768699262467 # mean freq = 479.6262933418295
          
          for myfieldid in myfields.keys():
          
            maxsize = mymaxsizes[myfieldid]
          
            for spw in spwIds:
          
              cell = theorybeam[spw]/9.0
              imsize = int(1.5*maxsize/cell)
          
              imsize += (imsize % 2)
          
              sdimaging(infiles = msNames,
                field = myfields[myfieldid],
                spw = blspwmap[spw],
                mode = 'channel',
                outframe = 'lsrk',
                gridfunction = 'SF',
                convsupport = 6,
                phasecenter = int(myfieldid),
                imsize = imsize,
                cell = str(cell)+'arcsec',
                overwrite = True,
                outfile = myfields[myfieldid]+myimagenames[spw])
          
          
        
        # Correct the brightness unit in the image header
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          for myfieldid in myfields.keys():
          
            for spw in spwIds:
          
              imhead(imagename = myfields[myfieldid]+myimagenames[spw],
                mode = 'put',
                hdkey = 'bunit',
                hdvalue = 'Jy/beam')
          
          
        
        # Add Restoring Beam Header Information to the Science Image
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          for myfieldid in myfields.keys():
          
            for spw in spwIds:
          
              myia = iatool()
              myia.open(myfields[myfieldid]+myimagenames[spw])
              myia.setrestoringbeam(major = str(sfbeam[spw])+'arcsec', minor = str(sfbeam[spw])+'arcsec', pa = '0deg')
              myia.done()
          
        
        # Export images to fits
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          for myfieldid in myfields.keys():
          
            for spw in spwIds:
          
              exportfits(imagename = myfields[myfieldid]+myimagenames[spw],
                fitsimage = myfields[myfieldid]+myimagenames[spw]+'.fits')

        #===================================================================
        #
        #               End of imaging code for this MOUS. 
        #
        #===================================================================

    ############################################################################
    ############################################################################




   
#def suite():
#    return [test_stk_almaSD_mousX104]


if __name__ == '__main__':
    unittest.main()
