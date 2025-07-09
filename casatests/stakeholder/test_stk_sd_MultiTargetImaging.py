
##########################################################################
# test_stk_sd_MultiTargetImaging.py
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
# [https://open-jira.nrao.edu/browse/CAS-14615]
#
##########################################################################

################################################################################

# This script implements Single-Dish end-to-end/Stakeholder test using 
# the dataset : 
# MOUS uid://A001/X1465/X2015
#   - Band-3, Abs-Off, Non-Eph, Multi Target 
#   - 7 EBs 
#       - uid://A002/Xe3a5fd/Xe38e 
#       - uid://A002/Xe3a5fd/Xea15
#       - uid://A002/Xe3a5fd/Xf14a
#       - uid://A002/Xe3a5fd/Xf767
#       - uid://A002/Xe3a5fd/X15674
#       - uid://A002/Xe3a5fd/X15ce6
#       - uid://A002/Xe3a5fd/X1636c
#
# The calibration script (per EB) and imaging script have been generated using 
# the MDR QA2 script generator.
# CASA 6.6.1 Pipeline version was used for generating the scripts and 
# CASA 6.7.2 for the initial statistics. 

################################################################################

import unittest
import os
import shutil
import time 
import datetime
import traceback
import glob 
import json 

from casatools import ctsys 
from casatools import image as iatool
from casatasks import casalog, imstat, importasdm, listobs, flagcmd, flagdata, gencal, sdcal, sdatmcor, sdbaseline, applycal, plotbandpass, tsdimaging, imhead, exportfits
from casatestutils.stakeholder import almastktestutils
from casatestutils import stats_dict
from casatestutils import generate_weblog
from casatestutils import add_to_dict
from casatasks.private.parallel.parallel_task_helper import ParallelTaskHelper
from casatestutils.imagerhelpers import TestHelpers
th = TestHelpers()

################################################################################


# Location of Data and json file 
datapath      = ctsys.resolve('stakeholder/alma/')
#
json_filepath = ctsys.resolve('stakeholder/alma/')
json_filename = 'test_stk_almaSD.json' 


test_dict = {}
class testclass_stk_almaSD_MultiTargetImaging(unittest.TestCase) :

    EB_dict = {'EB01': 'uid___A002_Xe3a5fd_Xe38e',
               'EB02': 'uid___A002_Xe3a5fd_Xea15',
               'EB03': 'uid___A002_Xe3a5fd_Xf14a',
               'EB04': 'uid___A002_Xe3a5fd_Xf767',
               'EB05': 'uid___A002_Xe3a5fd_X15674',
               'EB06': 'uid___A002_Xe3a5fd_X15ce6',
               'EB07': 'uid___A002_Xe3a5fd_X1636c'}

    output_Images_list = [ 'Ridge-W1_sci.spw17.cube.I.manual',
                           'Ridge-W1_sci.spw19.cube.I.manual',
                           'Ridge-W1_sci.spw21.cube.I.manual',
                           'Ridge-W1_sci.spw23.cube.I.manual',
                           'Ridge-W2_sci.spw17.cube.I.manual',
                           'Ridge-W2_sci.spw19.cube.I.manual',
                           'Ridge-W2_sci.spw21.cube.I.manual',
                           'Ridge-W2_sci.spw23.cube.I.manual',
                           'Ridge-W3_sci.spw17.cube.I.manual',
                           'Ridge-W3_sci.spw19.cube.I.manual',
                           'Ridge-W3_sci.spw21.cube.I.manual',
                           'Ridge-W3_sci.spw23.cube.I.manual',
                           'Ridge-W4_sci.spw17.cube.I.manual',
                           'Ridge-W4_sci.spw19.cube.I.manual',
                           'Ridge-W4_sci.spw21.cube.I.manual',
                           'Ridge-W4_sci.spw23.cube.I.manual',
                           'Ridge-W5_sci.spw17.cube.I.manual',
                           'Ridge-W5_sci.spw19.cube.I.manual',
                           'Ridge-W5_sci.spw21.cube.I.manual',
                           'Ridge-W5_sci.spw23.cube.I.manual', ]

    ############################################################################
    
    @classmethod
    def setUpClass(cls) :

        cls.parallel = False
        if ParallelTaskHelper.isMPIEnabled():
            cls.parallel = True

        for EB in cls.EB_dict.values() :

            existing_dir_list  = glob.glob(f'{EB}.ms*/')
            existing_file_list = glob.glob(f'{EB}.ms*')
            
            existing_name_list = [EB] + existing_dir_list + existing_file_list
            
            # Remove EB files and datasets existing from before. 
            for name in existing_name_list :
                if os.path.exists(name) :
                    if os.path.isdir(name) : 
                        shutil.rmtree(name)
                    else : 
                        os.remove(name)

            # Copy the EBs to current location.   
            shutil.copytree(datapath+EB, EB, symlinks=True)

        # Remove images existing from before 
        for out_image in cls.output_Images_list :
            for f in glob.glob(out_image+'*') :
                if os.path.exists(f) :
                    try :
                        os.remove(f)
                    except :
                        shutil.rmtree(f)


    def setUp(self) :
        # Other Parameters 
        self.tolerance = 0.01 # i.e. 1% tolerance in values. 
        
        # Get the statistics of the reference version saved in the json file. 
        self.refversion='6.7.2' 
        self.exp_dict_jsonfile = json_filepath + json_filename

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
        for out_image in cls.output_Images_list :
            for f in glob.glob(out_image+'*') :
                if os.path.exists(f) :
                    try :
                        os.remove(f)
                    except :
                        shutil.rmtree(f)

        generate_weblog("stk_almaSD_MultiTargetImaging",test_dict)

    ############################################################################

    def _get_dict(self) :
        self.exp_dicts = almastktestutils.read_testcase_expdicts(self.exp_dict_jsonfile, self.test_name, self.refversion) 


    def filter_report(self, report, showonlyfail=True):
        """ Function to filter the test report, the input report is expected to be a string with the newline code """

        ret = ''
        if showonlyfail:
            filter = 'Fail'
        else:
            filter = 'Pass'

        if report != '' :
            testItems = report.split('\n')
            retitems = []
            for testitem in testItems :
                if '[ check_ims ]' in testitem or '[ check_pixmask ]' in testitem or '[ check_val ]' in testitem:
                    if '( '+filter in testitem:
                        retitems.append(testitem)
            nfail = len(retitems)
            msg = str(nfail)+' individual test failure(s) '
            ret = '\n' + '\n'.join(retitems)
            ret += '\n' + msg
        return ret 

    ############################################################################

    @stats_dict(test_dict) 
    def test_stk_almaSD_MultiTargetImaging_mousX2015(self) : 
        """ 
        ALMA SD stakeholder test for Multi Target Imaging (MOUS uid://A001/X1465/X2015 - Abs-Off, Multi Target, Band-3)
        """


        self.test_name       = self._testMethodName 
        #
        self._get_dict() 
        self.exp_im_stats    = self.exp_dicts['expected_final_images_stats'] 
        self.exp_calib_stats = self.exp_dicts['expected_calibration_stats'] 


        startTime=time.perf_counter()

        # Calibration EB01 
        self._calibration_EB01_Xe38e()
        calib_EB01_Xe38e_endTime=time.perf_counter()
        
        # Calibration EB02
        self._calibration_EB02_Xea15()
        calib_EB02_Xea15_endTime=time.perf_counter()
        
        # Calibration EB03
        self._calibration_EB03_Xf14a()
        calib_EB03_Xf14a_endTime=time.perf_counter()
        
        # Calibration EB04
        self._calibration_EB04_Xf767()
        calib_EB04_Xf767_endTime=time.perf_counter()
        
        # Calibration EB05
        self._calibration_EB05_X15674()
        calib_EB05_X15674_endTime=time.perf_counter()
        
        # Calibration EB06
        self._calibration_EB06_X15ce6()
        calib_EB06_X15ce6_endTime=time.perf_counter()

        # Calibration EB07
        self._calibration_EB07_X1636c()
        calib_EB07_X1636c_endTime=time.perf_counter()

        # Imaging 
        self._imaging_mousX2015()
        imaging_endTime=time.perf_counter()


        ####################################################################
        ####################################################################
        #
        #                    ***** CHECK STATS ***** 
        #
        # Begin Code to check stats of generated images/cubes by comparing 
        # against some initial values. 
        # Here the initial values were calculated using CASA 6.7.2. 
        #
        #===================================================================

        stats_dict = self.exp_im_stats 
        
        image_file_name_list = self.output_Images_list

        new_stats_dict = {}
        for image_file_name in image_file_name_list :         
            new_stats_dict[image_file_name] = imstat(imagename=image_file_name) 

        ######################################## 

        datestring=datetime.datetime.today().isoformat(timespec='seconds').replace(':', '-')

        casalog.post(message='##########################################', priority='INFO')
        casalog.post(message='############## CHECK STATS ###############', priority='INFO')

        casalog.post(message='\n***** Image Stats Check for E2E Stakeholder test for MOUS uid://A001/X1465/X2015 (Abs-Off, Multi Target, Band-3). *****\n', priority='INFO')
        casalog.post(message=f'\n{datestring}\n', priority='INFO')

        casalog.post(message='\nEBs :', priority='INFO')
        for EB in self.EB_dict.values() :
            casalog.post(message=f'{EB}', priority='INFO')

        ######################################## 
        
        self.report_check_stats = ''
        self.failed_check_stats = ''

        for image_file_name in image_file_name_list : 

            # Initialised report as an empty dictionary.         
            test_dict[self.test_name]['Statistics Check - '+image_file_name] = {} 

            new_stats = new_stats_dict[image_file_name]
            failed_test_results = []

            # For Combined report for each image. 
            report_check_stats_currentImage = ''

            ####################

            casalog.post(message="\n---------------------\n", priority='INFO')
            casalog.post(message=f"Comparison of stats for {image_file_name} :\n", priority='INFO')   
            casalog.post(message="---------------------\n", priority='INFO')
   
            for key in stats_dict[image_file_name].keys() :
                
                if key in ['maxpos', 'minpos',] :

                    if stats_dict[image_file_name][key] == str(new_stats[key]) :
                    
                        # Setting manually to the format of th.check_val output 
                        report = "[ {} ] {} is {} ( {} : should be {}, Exact: True )\n".format('check_val', key, str(new_stats[key]), TestHelpers().verdict(True), str(stats_dict[image_file_name][key]) )
                        report_check_stats_currentImage = report_check_stats_currentImage + report 
                        
                        casalog.post(message=f"  Passed test for {key}.\n", priority='INFO')                        
                        
                    else : 
                        # Setting manually to the format of th.check_val output 
                        report = "[ {} ] {} is {} ( {} : should be {}, Exact: True )\n".format('check_val', key, str(new_stats[key]), TestHelpers().verdict(False), str(stats_dict[image_file_name][key]) )
                        report_check_stats_currentImage = report_check_stats_currentImage + report 
                        
                        casalog.post(message=f"  FAILED test for {key}.\n", priority='INFO')
                        failed_test_results.append(key)

                elif key in ['flux', 'max', 'mean', 'medabsdevmed', 'median', 'min', 'npts', 'q1', 'q3', 'quartile', 'rms', 'sigma', 'sum', 'sumsq'] : 
                   
                    status, report = th.check_val(new_stats[key], stats_dict[image_file_name][key], exact=False, epsilon=self.tolerance, valname=key)
                    report_check_stats_currentImage = report_check_stats_currentImage + report 

                    if status == True :
                        casalog.post(message=f"  Passed test for {key}.\n", priority='INFO')
                    else : 
                        casalog.post(message=f"  FAILED test for {key}.\n", priority='INFO')
                        failed_test_results.append(key)

            ####################
       
            if failed_test_results == [] :
                casalog.post(message="---------------------\n=> All stats match.\n---------------------\n\n", priority='INFO')
            else : 
                casalog.post(message="---------------------\n=> All stats did NOT match.\n", priority='INFO')
                casalog.post(message="The following do not match :\n", priority='INFO')
                for k in failed_test_results :
                    casalog.post(message="---\n", priority='INFO')
                    casalog.post(message=f"Old {k} : {stats_dict[image_file_name][k]}\n", priority='INFO')
                    casalog.post(message=f"New {k} : {new_stats[k]}\n", priority='INFO')
                    #casalog.post(message="---\n", priority='INFO')
                casalog.post(message="---------------------\n\n", priority='INFO')

            ####################

            # Added the key, value pair to report dictionary. 
            test_dict[self.test_name]['Statistics Check - '+image_file_name] = report_check_stats_currentImage 


            # Get the failed results for each image (some formatting added)  
            failed_check_stats_currentImage = self.filter_report(str(report_check_stats_currentImage)) 
            if failed_check_stats_currentImage[2] != '0' :    # format like this if more than 0 failures 
                failed_check_stats_currentImage = '\n<b><i>#. Statistics - '+image_file_name+':</i></b>'+failed_check_stats_currentImage+'\n'
            elif failed_check_stats_currentImage[2] == '0' :  # format like this if 0 failures. basically removing extra \n here. 
                failed_check_stats_currentImage = '\n<b><i>#. Statistics - '+image_file_name+':</i></b>'+failed_check_stats_currentImage[1:]+'\n'


            # Combine reports of all images into one string  
            self.report_check_stats = self.report_check_stats + report_check_stats_currentImage
            # Combine failed results of all images into one string 
            self.failed_check_stats = self.failed_check_stats + failed_check_stats_currentImage 

            ####################

        add_to_dict(self, output = test_dict, dataset = 'MOUS__uid://A001/X1465/X2015')

        self.status_check_stats = th.check_final(pstr = self.report_check_stats)      

        ########################################

        checkStats_endTime=time.perf_counter()

        ######################################## 

        times_recorded     = [startTime, calib_EB01_Xe38e_endTime,
                                         calib_EB02_Xea15_endTime,
                                         calib_EB03_Xf14a_endTime,
                                         calib_EB04_Xf767_endTime,
                                         calib_EB05_X15674_endTime,
                                         calib_EB06_X15ce6_endTime,
                                         calib_EB07_X1636c_endTime,
                                         imaging_endTime,
                                         checkStats_endTime]


        casalog.post(message='\n----------------------------------------\n\n', priority='INFO')
        casalog.post(message='Total clock time was: '+str(datetime.timedelta(seconds=times_recorded[-1]-times_recorded[0])), priority='INFO')
        casalog.post(message='\n\n----------------------------------------\n', priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB01']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[1]-times_recorded[0])), priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB02']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[2]-times_recorded[1])), priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB03']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[3]-times_recorded[2])), priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB04']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[4]-times_recorded[3])), priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB05']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[5]-times_recorded[4])), priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB06']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[6]-times_recorded[5])), priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB07']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[7]-times_recorded[6])), priority='INFO')

        casalog.post(message=f"\n Imaging : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[8]-times_recorded[7])), priority='INFO')

        casalog.post(message=f"\n Checking Stats : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[9]-times_recorded[8])), priority='INFO')


        casalog.post(message='\n\n----------------------------------------\n')

        casalog.post(message='\n\n\n********* End of stakeholder test for MOUS uid://A001/X1465/X2015 *********\n')
        casalog.post(message='##########################################', priority='INFO')
       
        #===================================================================
        #
        # End of code to check stats of generated images/cubes. 
        #
        ####################################################################


        # Combine status of all steps (i.e. calibration, imaging, checking stats, etc ...) 
        self.status_combined = all([self.status_calibration_EB01, 
                                    self.status_calibration_EB02, 
                                    self.status_calibration_EB03, 
                                    self.status_calibration_EB04, 
                                    self.status_calibration_EB05, 
                                    self.status_calibration_EB06, 
                                    self.status_calibration_EB07, 
                                    self.status_check_stats,])  
        # Combine failed string of all steps 
        self.failed_combined = (self.failed_calibration_EB01 + 
                                self.failed_calibration_EB02 + 
                                self.failed_calibration_EB03 + 
                                self.failed_calibration_EB04 + 
                                self.failed_calibration_EB05 + 
                                self.failed_calibration_EB06 + 
                                self.failed_calibration_EB07 + 
                                self.failed_check_stats)

        self.assertTrue(self.status_combined, msg = self.failed_combined)

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xe3a5fd_Xe38e ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _calibration_EB01_Xe38e(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: Ridge-W1_OFF_0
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
        # CALIBRATE_POINTING: J0529-7245
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Ridge-W1_OFF_0, Ridge-W1, Ridge-W2_OFF_0, Ridge-W2, Ridge-W3_OFF_0, Ridge-W3, Ridge-W4_OFF_0, Ridge-W4, Ridge-W5_OFF_0, Ridge-W5
        #     field ids: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xe3a5fd_Xe38e.ms') == False:
            importasdm('uid___A002_Xe3a5fd_Xe38e', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xe3a5fd_Xe38e.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB01']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB01_Xe38e"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xe3a5fd_Xe38e.ms.listobs')
          listobs(vis = 'uid___A002_Xe3a5fd_Xe38e.ms',
            listfile = 'uid___A002_Xe3a5fd_Xe38e.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xe38e.ms', showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xe38e.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xe38e.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xe38e.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xe38e.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xe3a5fd_Xe38e.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xe38e.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xe38e.ms.tsys')
          
          gencal(vis = 'uid___A002_Xe3a5fd_Xe38e.ms',
            caltable = 'uid___A002_Xe3a5fd_Xe38e.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xe38e.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xe38e.ms.tsys.plots.overlayTime/uid___A002_Xe3a5fd_Xe38e.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xe38e.ms.tsys', msName='uid___A002_Xe3a5fd_Xe38e.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xe38e.ms.sky')
          
          sdcal(infile = 'uid___A002_Xe3a5fd_Xe38e.ms',
            outfile = 'uid___A002_Xe3a5fd_Xe38e.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xe38e.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xe38e.ms.sky.plots.overlayTime/uid___A002_Xe3a5fd_Xe38e.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xe38e.ms.sky', msName='uid___A002_Xe3a5fd_Xe38e.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xe3a5fd_Xe38e.ms',
             caltype='jyperk',
             caltable='uid___A002_Xe3a5fd_Xe38e.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xe3a5fd_Xe38e.ms',
            mode = 'manual',
            spw = '19:0~63;1984~2047,21:0~63;1984~2047,23:0~63;1984~2047')
          
          

        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB01']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB01_Xe38e"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xe3a5fd_Xe38e.ms', tsystable = 'uid___A002_Xe3a5fd_Xe38e.ms.tsys', trim = False)
          
          offfields = ['0', '1', '1', '3', '3', '5', '5', '7', '7', '9', '9']
          
          for i in [2, 4, 6, 8, 10]:
            applycal(vis = 'uid___A002_Xe3a5fd_Xe38e.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xe3a5fd_Xe38e.ms.tsys', 'uid___A002_Xe3a5fd_Xe38e.ms.sky', 'uid___A002_Xe3a5fd_Xe38e.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xe38e.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xe3a5fd_Xe38e.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xe3a5fd_Xe38e.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '2,4,6,8,10',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xe3a5fd_Xe38e.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xe38e.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xe3a5fd_Xe38e.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xe3a5fd_Xe38e.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xe38e.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xe38e.ms.cal')
          
          os.system('cp -Rf uid___A002_Xe3a5fd_Xe38e.ms.bl uid___A002_Xe3a5fd_Xe38e.ms.cal')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep6 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB01']] = report
        
        self.failed_calibration_EB01 = self.filter_report(str(report)) 
        #
        if self.failed_calibration_EB01[2] != '0' :    # format like this if more than 0 failures 
            self.failed_calibration_EB01 = '\n<b><i>#. Calibration - '+self.EB_dict['EB01']+':</i></b>'+self.failed_calibration_EB01+'\n'
        elif self.failed_calibration_EB01[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_calibration_EB01 = '\n<b><i>#. Calibration - '+self.EB_dict['EB01']+':</i></b>'+self.failed_calibration_EB01[1:]+'\n'
        
        self.status_calibration_EB01 = th.check_final(pstr = report)
        
        self.assertTrue(self.status_calibration_EB01, msg = self.failed_calibration_EB01)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xe3a5fd_Xea15 ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _calibration_EB02_Xea15(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: Ridge-W1_OFF_0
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
        # CALIBRATE_POINTING: J0529-7245
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Ridge-W1_OFF_0, Ridge-W1, Ridge-W2_OFF_0, Ridge-W2, Ridge-W3_OFF_0, Ridge-W3, Ridge-W4_OFF_0, Ridge-W4, Ridge-W5_OFF_0, Ridge-W5
        #     field ids: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xe3a5fd_Xea15.ms') == False:
            importasdm('uid___A002_Xe3a5fd_Xea15', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xe3a5fd_Xea15.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB02']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB02_Xea15"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xe3a5fd_Xea15.ms.listobs')
          listobs(vis = 'uid___A002_Xe3a5fd_Xea15.ms',
            listfile = 'uid___A002_Xe3a5fd_Xea15.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xea15.ms', showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xea15.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xea15.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xea15.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xea15.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xe3a5fd_Xea15.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xea15.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xea15.ms.tsys')
          
          gencal(vis = 'uid___A002_Xe3a5fd_Xea15.ms',
            caltable = 'uid___A002_Xe3a5fd_Xea15.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xea15.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xea15.ms.tsys.plots.overlayTime/uid___A002_Xe3a5fd_Xea15.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xea15.ms.tsys', msName='uid___A002_Xe3a5fd_Xea15.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xea15.ms.sky')
          
          sdcal(infile = 'uid___A002_Xe3a5fd_Xea15.ms',
            outfile = 'uid___A002_Xe3a5fd_Xea15.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xea15.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xea15.ms.sky.plots.overlayTime/uid___A002_Xe3a5fd_Xea15.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xea15.ms.sky', msName='uid___A002_Xe3a5fd_Xea15.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xe3a5fd_Xea15.ms',
             caltype='jyperk',
             caltable='uid___A002_Xe3a5fd_Xea15.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xe3a5fd_Xea15.ms',
            mode = 'manual',
            spw = '19:0~63;1984~2047,21:0~63;1984~2047,23:0~63;1984~2047')
          
          

        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB02']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB02_Xea15"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xe3a5fd_Xea15.ms', tsystable = 'uid___A002_Xe3a5fd_Xea15.ms.tsys', trim = False)
          
          offfields = ['0', '1', '1', '3', '3', '5', '5', '7', '7', '9', '9']
          
          for i in [2, 4, 6, 8, 10]:
            applycal(vis = 'uid___A002_Xe3a5fd_Xea15.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xe3a5fd_Xea15.ms.tsys', 'uid___A002_Xe3a5fd_Xea15.ms.sky', 'uid___A002_Xe3a5fd_Xea15.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xea15.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xe3a5fd_Xea15.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xe3a5fd_Xea15.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '2,4,6,8,10',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xe3a5fd_Xea15.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xea15.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xe3a5fd_Xea15.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xe3a5fd_Xea15.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xea15.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xea15.ms.cal')
          
          os.system('cp -Rf uid___A002_Xe3a5fd_Xea15.ms.bl uid___A002_Xe3a5fd_Xea15.ms.cal')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep6 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB02']] = report
        
        self.failed_calibration_EB02 = self.filter_report(str(report)) 
        #
        if self.failed_calibration_EB02[2] != '0' :    # format like this if more than 0 failures 
            self.failed_calibration_EB02 = '\n<b><i>#. Calibration - '+self.EB_dict['EB02']+':</i></b>'+self.failed_calibration_EB02+'\n'
        elif self.failed_calibration_EB02[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_calibration_EB02 = '\n<b><i>#. Calibration - '+self.EB_dict['EB02']+':</i></b>'+self.failed_calibration_EB02[1:]+'\n'
        
        self.status_calibration_EB02 = th.check_final(pstr = report)
        
        self.assertTrue(self.status_calibration_EB02, msg = self.failed_calibration_EB02)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xe3a5fd_Xf14a ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _calibration_EB03_Xf14a(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: Ridge-W1_OFF_0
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
        # CALIBRATE_POINTING: J0529-7245
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Ridge-W1_OFF_0, Ridge-W1, Ridge-W2_OFF_0, Ridge-W2, Ridge-W3_OFF_0, Ridge-W3, Ridge-W4_OFF_0, Ridge-W4, Ridge-W5_OFF_0, Ridge-W5
        #     field ids: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xe3a5fd_Xf14a.ms') == False:
            importasdm('uid___A002_Xe3a5fd_Xf14a', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xe3a5fd_Xf14a.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB03']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB03_Xf14a"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xe3a5fd_Xf14a.ms.listobs')
          listobs(vis = 'uid___A002_Xe3a5fd_Xf14a.ms',
            listfile = 'uid___A002_Xe3a5fd_Xf14a.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xf14a.ms', showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xf14a.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xf14a.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xf14a.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xf14a.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xe3a5fd_Xf14a.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xf14a.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf14a.ms.tsys')
          
          gencal(vis = 'uid___A002_Xe3a5fd_Xf14a.ms',
            caltable = 'uid___A002_Xe3a5fd_Xf14a.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xf14a.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xf14a.ms.tsys.plots.overlayTime/uid___A002_Xe3a5fd_Xf14a.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xf14a.ms.tsys', msName='uid___A002_Xe3a5fd_Xf14a.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf14a.ms.sky')
          
          sdcal(infile = 'uid___A002_Xe3a5fd_Xf14a.ms',
            outfile = 'uid___A002_Xe3a5fd_Xf14a.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xf14a.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xf14a.ms.sky.plots.overlayTime/uid___A002_Xe3a5fd_Xf14a.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xf14a.ms.sky', msName='uid___A002_Xe3a5fd_Xf14a.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xe3a5fd_Xf14a.ms',
             caltype='jyperk',
             caltable='uid___A002_Xe3a5fd_Xf14a.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xe3a5fd_Xf14a.ms',
            mode = 'manual',
            spw = '19:0~63;1984~2047,21:0~63;1984~2047,23:0~63;1984~2047')
          
          

        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB03']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB03_Xf14a"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xe3a5fd_Xf14a.ms', tsystable = 'uid___A002_Xe3a5fd_Xf14a.ms.tsys', trim = False)
          
          offfields = ['0', '1', '1', '3', '3', '5', '5', '7', '7', '9', '9']
          
          for i in [2, 4, 6, 8, 10]:
            applycal(vis = 'uid___A002_Xe3a5fd_Xf14a.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xe3a5fd_Xf14a.ms.tsys', 'uid___A002_Xe3a5fd_Xf14a.ms.sky', 'uid___A002_Xe3a5fd_Xf14a.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xf14a.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xe3a5fd_Xf14a.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xe3a5fd_Xf14a.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '2,4,6,8,10',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xe3a5fd_Xf14a.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf14a.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xe3a5fd_Xf14a.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xe3a5fd_Xf14a.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xf14a.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf14a.ms.cal')
          
          os.system('cp -Rf uid___A002_Xe3a5fd_Xf14a.ms.bl uid___A002_Xe3a5fd_Xf14a.ms.cal')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep6 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB03']] = report
        
        self.failed_calibration_EB03 = self.filter_report(str(report)) 
        #
        if self.failed_calibration_EB03[2] != '0' :    # format like this if more than 0 failures 
            self.failed_calibration_EB03 = '\n<b><i>#. Calibration - '+self.EB_dict['EB03']+':</i></b>'+self.failed_calibration_EB03+'\n'
        elif self.failed_calibration_EB03[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_calibration_EB03 = '\n<b><i>#. Calibration - '+self.EB_dict['EB03']+':</i></b>'+self.failed_calibration_EB03[1:]+'\n'
        
        self.status_calibration_EB03 = th.check_final(pstr = report)
        
        self.assertTrue(self.status_calibration_EB03, msg = self.failed_calibration_EB03)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xe3a5fd_Xf767 ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _calibration_EB04_Xf767(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: Ridge-W1_OFF_0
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
        # CALIBRATE_POINTING: J0529-7245
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Ridge-W1_OFF_0, Ridge-W1, Ridge-W2_OFF_0, Ridge-W2, Ridge-W3_OFF_0, Ridge-W3, Ridge-W4_OFF_0, Ridge-W4, Ridge-W5_OFF_0, Ridge-W5
        #     field ids: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xe3a5fd_Xf767.ms') == False:
            importasdm('uid___A002_Xe3a5fd_Xf767', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xe3a5fd_Xf767.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB04']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB04_Xf767"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xe3a5fd_Xf767.ms.listobs')
          listobs(vis = 'uid___A002_Xe3a5fd_Xf767.ms',
            listfile = 'uid___A002_Xe3a5fd_Xf767.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xf767.ms', showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xf767.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_Xf767.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xe3a5fd_Xf767.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xf767.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xe3a5fd_Xf767.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_Xf767.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf767.ms.tsys')
          
          gencal(vis = 'uid___A002_Xe3a5fd_Xf767.ms',
            caltable = 'uid___A002_Xe3a5fd_Xf767.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xf767.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xf767.ms.tsys.plots.overlayTime/uid___A002_Xe3a5fd_Xf767.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xf767.ms.tsys', msName='uid___A002_Xe3a5fd_Xf767.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf767.ms.sky')
          
          sdcal(infile = 'uid___A002_Xe3a5fd_Xf767.ms',
            outfile = 'uid___A002_Xe3a5fd_Xf767.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_Xf767.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_Xf767.ms.sky.plots.overlayTime/uid___A002_Xe3a5fd_Xf767.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_Xf767.ms.sky', msName='uid___A002_Xe3a5fd_Xf767.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xe3a5fd_Xf767.ms',
             caltype='jyperk',
             caltable='uid___A002_Xe3a5fd_Xf767.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xe3a5fd_Xf767.ms',
            mode = 'manual',
            spw = '19:0~63;1984~2047,21:0~63;1984~2047,23:0~63;1984~2047')
          
          

        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB04']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB04_Xf767"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xe3a5fd_Xf767.ms', tsystable = 'uid___A002_Xe3a5fd_Xf767.ms.tsys', trim = False)
          
          offfields = ['0', '1', '1', '3', '3', '5', '5', '7', '7', '9', '9']
          
          for i in [2, 4, 6, 8, 10]:
            applycal(vis = 'uid___A002_Xe3a5fd_Xf767.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xe3a5fd_Xf767.ms.tsys', 'uid___A002_Xe3a5fd_Xf767.ms.sky', 'uid___A002_Xe3a5fd_Xf767.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xf767.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xe3a5fd_Xf767.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xe3a5fd_Xf767.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '2,4,6,8,10',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xe3a5fd_Xf767.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf767.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xe3a5fd_Xf767.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xe3a5fd_Xf767.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_Xf767.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_Xf767.ms.cal')
          
          os.system('cp -Rf uid___A002_Xe3a5fd_Xf767.ms.bl uid___A002_Xe3a5fd_Xf767.ms.cal')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep6 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB04']] = report
        
        self.failed_calibration_EB04 = self.filter_report(str(report)) 
        #
        if self.failed_calibration_EB04[2] != '0' :    # format like this if more than 0 failures 
            self.failed_calibration_EB04 = '\n<b><i>#. Calibration - '+self.EB_dict['EB04']+':</i></b>'+self.failed_calibration_EB04+'\n'
        elif self.failed_calibration_EB04[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_calibration_EB04 = '\n<b><i>#. Calibration - '+self.EB_dict['EB04']+':</i></b>'+self.failed_calibration_EB04[1:]+'\n'
        
        self.status_calibration_EB04 = th.check_final(pstr = report)
        
        self.assertTrue(self.status_calibration_EB04, msg = self.failed_calibration_EB04)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xe3a5fd_X15674 ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _calibration_EB05_X15674(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: Ridge-W1_OFF_0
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
        # CALIBRATE_POINTING: J0529-7245
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Ridge-W1_OFF_0, Ridge-W1, Ridge-W2_OFF_0, Ridge-W2, Ridge-W3_OFF_0, Ridge-W3, Ridge-W4_OFF_0, Ridge-W4, Ridge-W5_OFF_0, Ridge-W5
        #     field ids: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xe3a5fd_X15674.ms') == False:
            importasdm('uid___A002_Xe3a5fd_X15674', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xe3a5fd_X15674.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB05']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB05_X15674"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xe3a5fd_X15674.ms.listobs')
          listobs(vis = 'uid___A002_Xe3a5fd_X15674.ms',
            listfile = 'uid___A002_Xe3a5fd_X15674.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_X15674.ms', showplot = True, plotfile = 'uid___A002_Xe3a5fd_X15674.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_X15674.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xe3a5fd_X15674.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_X15674.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xe3a5fd_X15674.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_X15674.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15674.ms.tsys')
          
          gencal(vis = 'uid___A002_Xe3a5fd_X15674.ms',
            caltable = 'uid___A002_Xe3a5fd_X15674.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_X15674.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_X15674.ms.tsys.plots.overlayTime/uid___A002_Xe3a5fd_X15674.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_X15674.ms.tsys', msName='uid___A002_Xe3a5fd_X15674.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15674.ms.sky')
          
          sdcal(infile = 'uid___A002_Xe3a5fd_X15674.ms',
            outfile = 'uid___A002_Xe3a5fd_X15674.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_X15674.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_X15674.ms.sky.plots.overlayTime/uid___A002_Xe3a5fd_X15674.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_X15674.ms.sky', msName='uid___A002_Xe3a5fd_X15674.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xe3a5fd_X15674.ms',
             caltype='jyperk',
             caltable='uid___A002_Xe3a5fd_X15674.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xe3a5fd_X15674.ms',
            mode = 'manual',
            spw = '19:0~63;1984~2047,21:0~63;1984~2047,23:0~63;1984~2047')
          
          
    
        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB05']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB05_X15674"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xe3a5fd_X15674.ms', tsystable = 'uid___A002_Xe3a5fd_X15674.ms.tsys', trim = False)
          
          offfields = ['0', '1', '1', '3', '3', '5', '5', '7', '7', '9', '9']
          
          for i in [2, 4, 6, 8, 10]:
            applycal(vis = 'uid___A002_Xe3a5fd_X15674.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xe3a5fd_X15674.ms.tsys', 'uid___A002_Xe3a5fd_X15674.ms.sky', 'uid___A002_Xe3a5fd_X15674.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_X15674.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xe3a5fd_X15674.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xe3a5fd_X15674.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '2,4,6,8,10',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xe3a5fd_X15674.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15674.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xe3a5fd_X15674.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xe3a5fd_X15674.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_X15674.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15674.ms.cal')
          
          os.system('cp -Rf uid___A002_Xe3a5fd_X15674.ms.bl uid___A002_Xe3a5fd_X15674.ms.cal')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep6 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB05']] = report
        
        self.failed_calibration_EB05 = self.filter_report(str(report)) 
        #
        if self.failed_calibration_EB05[2] != '0' :    # format like this if more than 0 failures 
            self.failed_calibration_EB05 = '\n<b><i>#. Calibration - '+self.EB_dict['EB05']+':</i></b>'+self.failed_calibration_EB05+'\n'
        elif self.failed_calibration_EB05[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_calibration_EB05 = '\n<b><i>#. Calibration - '+self.EB_dict['EB05']+':</i></b>'+self.failed_calibration_EB05[1:]+'\n'
        
        self.status_calibration_EB05 = th.check_final(pstr = report)
        
        self.assertTrue(self.status_calibration_EB05, msg = self.failed_calibration_EB05)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xe3a5fd_X15ce6 ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _calibration_EB06_X15ce6(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: Ridge-W1_OFF_0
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
        # CALIBRATE_POINTING: J0529-7245
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Ridge-W1_OFF_0, Ridge-W1, Ridge-W2_OFF_0, Ridge-W2, Ridge-W3_OFF_0, Ridge-W3, Ridge-W4_OFF_0, Ridge-W4, Ridge-W5_OFF_0, Ridge-W5
        #     field ids: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xe3a5fd_X15ce6.ms') == False:
            importasdm('uid___A002_Xe3a5fd_X15ce6', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xe3a5fd_X15ce6.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB06']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB06_X15ce6"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xe3a5fd_X15ce6.ms.listobs')
          listobs(vis = 'uid___A002_Xe3a5fd_X15ce6.ms',
            listfile = 'uid___A002_Xe3a5fd_X15ce6.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_X15ce6.ms', showplot = True, plotfile = 'uid___A002_Xe3a5fd_X15ce6.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_X15ce6.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xe3a5fd_X15ce6.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_X15ce6.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xe3a5fd_X15ce6.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_X15ce6.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15ce6.ms.tsys')
          
          gencal(vis = 'uid___A002_Xe3a5fd_X15ce6.ms',
            caltable = 'uid___A002_Xe3a5fd_X15ce6.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_X15ce6.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_X15ce6.ms.tsys.plots.overlayTime/uid___A002_Xe3a5fd_X15ce6.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_X15ce6.ms.tsys', msName='uid___A002_Xe3a5fd_X15ce6.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15ce6.ms.sky')
          
          sdcal(infile = 'uid___A002_Xe3a5fd_X15ce6.ms',
            outfile = 'uid___A002_Xe3a5fd_X15ce6.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_X15ce6.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_X15ce6.ms.sky.plots.overlayTime/uid___A002_Xe3a5fd_X15ce6.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_X15ce6.ms.sky', msName='uid___A002_Xe3a5fd_X15ce6.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xe3a5fd_X15ce6.ms',
             caltype='jyperk',
             caltable='uid___A002_Xe3a5fd_X15ce6.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xe3a5fd_X15ce6.ms',
            mode = 'manual',
            spw = '19:0~63;1984~2047,21:0~63;1984~2047,23:0~63;1984~2047')
          
          

        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB06']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB06_X15ce6"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xe3a5fd_X15ce6.ms', tsystable = 'uid___A002_Xe3a5fd_X15ce6.ms.tsys', trim = False)
          
          offfields = ['0', '1', '1', '3', '3', '5', '5', '7', '7', '9', '9']
          
          for i in [2, 4, 6, 8, 10]:
            applycal(vis = 'uid___A002_Xe3a5fd_X15ce6.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xe3a5fd_X15ce6.ms.tsys', 'uid___A002_Xe3a5fd_X15ce6.ms.sky', 'uid___A002_Xe3a5fd_X15ce6.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_X15ce6.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xe3a5fd_X15ce6.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xe3a5fd_X15ce6.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '2,4,6,8,10',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xe3a5fd_X15ce6.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15ce6.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xe3a5fd_X15ce6.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xe3a5fd_X15ce6.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_X15ce6.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X15ce6.ms.cal')
          
          os.system('cp -Rf uid___A002_Xe3a5fd_X15ce6.ms.bl uid___A002_Xe3a5fd_X15ce6.ms.cal')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep6 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB06']] = report
        
        self.failed_calibration_EB06 = self.filter_report(str(report)) 
        #
        if self.failed_calibration_EB06[2] != '0' :    # format like this if more than 0 failures 
            self.failed_calibration_EB06 = '\n<b><i>#. Calibration - '+self.EB_dict['EB06']+':</i></b>'+self.failed_calibration_EB06+'\n'
        elif self.failed_calibration_EB06[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_calibration_EB06 = '\n<b><i>#. Calibration - '+self.EB_dict['EB06']+':</i></b>'+self.failed_calibration_EB06[1:]+'\n'
        
        self.status_calibration_EB06 = th.check_final(pstr = report)
        
        self.assertTrue(self.status_calibration_EB06, msg = self.failed_calibration_EB06)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        #===================================================================
        #
        #               End of calibration code for this EB. 
        #
        #===================================================================

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xe3a5fd_X1636c ***** 
        #
        # Beginning of calibration code for this EB, generated via 
        # MDR QA2 script generator.
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _calibration_EB07_X1636c(self) :

        # ALMA Data Reduction Script
        
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # CALIBRATE_AMPLI: 
        #     field ids: ['']
        # CALIBRATE_ATMOSPHERE: Ridge-W1_OFF_0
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
        # CALIBRATE_POINTING: J0529-7245
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Ridge-W1_OFF_0, Ridge-W1, Ridge-W2_OFF_0, Ridge-W2, Ridge-W3_OFF_0, Ridge-W3, Ridge-W4_OFF_0, Ridge-W4, Ridge-W5_OFF_0, Ridge-W5
        #     field ids: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xe3a5fd_X1636c.ms') == False:
            importasdm('uid___A002_Xe3a5fd_X1636c', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xe3a5fd_X1636c.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB07']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB07_X1636c"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xe3a5fd_X1636c.ms.listobs')
          listobs(vis = 'uid___A002_Xe3a5fd_X1636c.ms',
            listfile = 'uid___A002_Xe3a5fd_X1636c.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_X1636c.ms', showplot = True, plotfile = 'uid___A002_Xe3a5fd_X1636c.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xe3a5fd_X1636c.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xe3a5fd_X1636c.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_X1636c.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xe3a5fd_X1636c.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xe3a5fd_X1636c.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X1636c.ms.tsys')
          
          gencal(vis = 'uid___A002_Xe3a5fd_X1636c.ms',
            caltable = 'uid___A002_Xe3a5fd_X1636c.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_X1636c.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_X1636c.ms.tsys.plots.overlayTime/uid___A002_Xe3a5fd_X1636c.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_X1636c.ms.tsys', msName='uid___A002_Xe3a5fd_X1636c.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X1636c.ms.sky')
          
          sdcal(infile = 'uid___A002_Xe3a5fd_X1636c.ms',
            outfile = 'uid___A002_Xe3a5fd_X1636c.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xe3a5fd_X1636c.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xe3a5fd_X1636c.ms.sky.plots.overlayTime/uid___A002_Xe3a5fd_X1636c.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xe3a5fd_X1636c.ms.sky', msName='uid___A002_Xe3a5fd_X1636c.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xe3a5fd_X1636c.ms',
             caltype='jyperk',
             caltable='uid___A002_Xe3a5fd_X1636c.ms.jy',
             spw = '17,19,21,23')
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xe3a5fd_X1636c.ms',
            mode = 'manual',
            spw = '19:0~63;1984~2047,21:0~63;1984~2047,23:0~63;1984~2047')
          
          

        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB07']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB07_X1636c"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


        
        # Calibration of the data into Janskys
        mystep = 7
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          from casarecipes.almahelpers import tsysspwmap
          tsysmap = tsysspwmap(vis = 'uid___A002_Xe3a5fd_X1636c.ms', tsystable = 'uid___A002_Xe3a5fd_X1636c.ms.tsys', trim = False)
          
          offfields = ['0', '1', '1', '3', '3', '5', '5', '7', '7', '9', '9']
          
          for i in [2, 4, 6, 8, 10]:
            applycal(vis = 'uid___A002_Xe3a5fd_X1636c.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xe3a5fd_X1636c.ms.tsys', 'uid___A002_Xe3a5fd_X1636c.ms.sky', 'uid___A002_Xe3a5fd_X1636c.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_X1636c.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xe3a5fd_X1636c.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xe3a5fd_X1636c.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '2,4,6,8,10',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xe3a5fd_X1636c.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X1636c.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xe3a5fd_X1636c.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xe3a5fd_X1636c.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xe3a5fd_X1636c.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xe3a5fd_X1636c.ms.cal')
          
          os.system('cp -Rf uid___A002_Xe3a5fd_X1636c.ms.bl uid___A002_Xe3a5fd_X1636c.ms.cal')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep6 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB07']] = report
        
        self.failed_calibration_EB07 = self.filter_report(str(report)) 
        #
        if self.failed_calibration_EB07[2] != '0' :    # format like this if more than 0 failures 
            self.failed_calibration_EB07 = '\n<b><i>#. Calibration - '+self.EB_dict['EB07']+':</i></b>'+self.failed_calibration_EB07+'\n'
        elif self.failed_calibration_EB07[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_calibration_EB07 = '\n<b><i>#. Calibration - '+self.EB_dict['EB07']+':</i></b>'+self.failed_calibration_EB07[1:]+'\n'
        
        self.status_calibration_EB07 = th.check_final(pstr = report)
        
        self.assertTrue(self.status_calibration_EB07, msg = self.failed_calibration_EB07)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####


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
        # Generated using CASA 6.6.1 Pipeline version here.  
        # 
        # The following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code :
        #       -> Lines which check for the version of CASA 
        #       -> Lines which have something like 'applyonly', because they  
        #          use the external 'analysisUtils'/aU. 
        #       -> Maybe any other line, if they use 'analysisUtils'/aU 
        #   -> External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #       -> This does not interfere with the code, but only checks 
        #          some values. 
        #===================================================================


    def _imaging_mousX2015(self) :

        # ALMA Data Reduction Script
        
        # SD Imaging
        # Created using $Id: almaqa2csg.py,v 2.15 2024/08/23 15:17:48 dpetry Exp $
        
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
        
        #if re.search('^6.6.1', '.'.join([str(i) for i in casalith.version()[:-1]])) == None:
        #  sys.exit('ERROR: PLEASE USE THE SAME VERSION OF CASA THAT YOU USED FOR GENERATING THE SCRIPT: 6.6.1')
        
        
        # Define the calibrated datasets
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          msNames = [ \
          'uid___A002_Xe3a5fd_X15674.ms.cal', \
          'uid___A002_Xe3a5fd_X15ce6.ms.cal', \
          'uid___A002_Xe3a5fd_X1636c.ms.cal', \
          'uid___A002_Xe3a5fd_Xe38e.ms.cal', \
          'uid___A002_Xe3a5fd_Xea15.ms.cal', \
          'uid___A002_Xe3a5fd_Xf14a.ms.cal', \
          'uid___A002_Xe3a5fd_Xf767.ms.cal', \
          ]
          
          # Time on source
          # uid___A002_Xe3a5fd_X15674.ms = 81.8 min
          # uid___A002_Xe3a5fd_X15ce6.ms = 81.8 min
          # uid___A002_Xe3a5fd_X1636c.ms = 81.8 min
          # uid___A002_Xe3a5fd_Xe38e.ms = 81.8 min
          # uid___A002_Xe3a5fd_Xea15.ms = 81.8 min
          # uid___A002_Xe3a5fd_Xf14a.ms = 81.8 min
          # uid___A002_Xe3a5fd_Xf767.ms = 81.8 min
          # Total = 572.9 min
        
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
          
          myfields = {'2': 'Ridge-W1',
                      '4': 'Ridge-W2',
                      '6': 'Ridge-W3',
                      '8': 'Ridge-W4',
                      '10': 'Ridge-W5',
                      }
          
          mymaxsizes = {'2': 289.0,
                        '4': 296.0,
                        '6': 256.0,
                        '8': 255.0,
                        '10': 274.0,
                        }
          
        
        # Image the Science Target
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          import os
          
          # the values below were calculated assuming fwhmfactor = 1.13
          
          theorybeam = {}
          theorybeam['17'] = 50.55419117384688 # mean freq = 115.17235554707675
          theorybeam['19'] = 51.57029597853096 # mean freq = 112.90308053870979
          theorybeam['21'] = 56.626971017551035 # mean freq = 102.82106168921813
          theorybeam['23'] = 57.7027840385867 # mean freq = 100.90406168921812
          
          # the values below were calculated assuming cell = theorybeam[spw]/9.0
          sfbeam = {}
          sfbeam['17'] = 56.664625618360645 # mean freq = 115.17235554707675
          sfbeam['19'] = 57.76542317127163 # mean freq = 112.90308053870979
          sfbeam['21'] = 63.26688248625383 # mean freq = 102.82106168921813
          sfbeam['23'] = 64.43656229175787 # mean freq = 100.90406168921812
          
          for myfieldid in myfields.keys():
          
            maxsize = mymaxsizes[myfieldid]
          
            for spw in spwIds:
          
              cell = theorybeam[spw]/9.0
              imsize = int(1.5*maxsize/cell)
          
              imsize += (imsize % 2)
          
              tsdimaging(infiles = msNames,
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
          
              os.system('mv '+myfields[myfieldid]+myimagenames[spw]+'.image '+myfields[myfieldid]+myimagenames[spw])
          
          
        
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



if __name__ == '__main__':
    unittest.main()
