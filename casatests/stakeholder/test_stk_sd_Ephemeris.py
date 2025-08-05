
##########################################################################
# test_stk_sd_Ephemeris.py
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
# [https://open-jira.nrao.edu/browse/CAS-14631]
#
##########################################################################

################################################################################

# This script implements ALMA Single-Dish end-to-end/Stakeholder test using 
# the dataset : 
# MOUS uid://A001/X898/Xda 
#   - Band-6, Ephemeris (Venus)  
#   - 2 EBs 
#       - uid://A002/Xbadc30/X43ee 
#       - uid://A002/Xbaedce/X7694 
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
import numpy 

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
class testclass_stk_almaSD_Ephemeris(unittest.TestCase) :

    EB_dict = {'EB01': 'uid___A002_Xbadc30_X43ee', 
               'EB02': 'uid___A002_Xbaedce_X7694'}

    output_Images_list = ['Venus_sci.spw17.cube.I.manual',
                          'Venus_sci.spw19.cube.I.manual',
                          'Venus_sci.spw21.cube.I.manual',
                          'Venus_sci.spw23.cube.I.manual']


    # Obtained manually using getJyPerK task of analysisUtils 
    jyperK_forgencal_EB01_X43ee = ["MS,Antenna,Spwid,Polarization,Factor",
                                   "uid___A002_Xbadc30_X43ee.ms,PM01,17,I,43.981",
                                   "uid___A002_Xbadc30_X43ee.ms,PM01,19,I,43.971",
                                   "uid___A002_Xbadc30_X43ee.ms,PM01,21,I,43.867",
                                   "uid___A002_Xbadc30_X43ee.ms,PM01,23,I,43.858",
                                   "uid___A002_Xbadc30_X43ee.ms,PM02,17,I,43.981",
                                   "uid___A002_Xbadc30_X43ee.ms,PM02,19,I,43.971",
                                   "uid___A002_Xbadc30_X43ee.ms,PM02,21,I,43.867",
                                   "uid___A002_Xbadc30_X43ee.ms,PM02,23,I,43.858",
                                   "uid___A002_Xbadc30_X43ee.ms,PM03,17,I,43.981",
                                   "uid___A002_Xbadc30_X43ee.ms,PM03,19,I,43.971",
                                   "uid___A002_Xbadc30_X43ee.ms,PM03,21,I,43.867",
                                   "uid___A002_Xbadc30_X43ee.ms,PM03,23,I,43.858",
                                   "uid___A002_Xbadc30_X43ee.ms,PM04,17,I,43.981",
                                   "uid___A002_Xbadc30_X43ee.ms,PM04,19,I,43.971",
                                   "uid___A002_Xbadc30_X43ee.ms,PM04,21,I,43.867",
                                   "uid___A002_Xbadc30_X43ee.ms,PM04,23,I,43.858"]

    # Obtained manually using getJyPerK task of analysisUtils 
    jyperK_forgencal_EB02_X7694 = ["MS,Antenna,Spwid,Polarization,Factor",
                                   "uid___A002_Xbaedce_X7694.ms,PM01,17,I,44.922",
                                   "uid___A002_Xbaedce_X7694.ms,PM01,19,I,44.912",
                                   "uid___A002_Xbaedce_X7694.ms,PM01,21,I,44.808",
                                   "uid___A002_Xbaedce_X7694.ms,PM01,23,I,44.799",
                                   "uid___A002_Xbaedce_X7694.ms,PM02,17,I,44.922",
                                   "uid___A002_Xbaedce_X7694.ms,PM02,19,I,44.912",
                                   "uid___A002_Xbaedce_X7694.ms,PM02,21,I,44.808",
                                   "uid___A002_Xbaedce_X7694.ms,PM02,23,I,44.799",
                                   "uid___A002_Xbaedce_X7694.ms,PM03,17,I,44.922",
                                   "uid___A002_Xbaedce_X7694.ms,PM03,19,I,44.912",
                                   "uid___A002_Xbaedce_X7694.ms,PM03,21,I,44.808",
                                   "uid___A002_Xbaedce_X7694.ms,PM03,23,I,44.799",
                                   "uid___A002_Xbaedce_X7694.ms,PM04,17,I,44.922",
                                   "uid___A002_Xbaedce_X7694.ms,PM04,19,I,44.912",
                                   "uid___A002_Xbaedce_X7694.ms,PM04,21,I,44.808",
                                   "uid___A002_Xbaedce_X7694.ms,PM04,23,I,44.799"]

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

        # Create a txt file for jyperK input to gencal infile  
        f=open("jyperK_forgencal_EB01_X43ee.txt","w")
        for line in cls.jyperK_forgencal_EB01_X43ee :
            f.write(line + "\n") 
        f.close() 

        f=open("jyperK_forgencal_EB02_X7694.txt","w")
        for line in cls.jyperK_forgencal_EB02_X7694 :
            f.write(line + "\n") 
        f.close() 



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

        # Remove jyperK files created for gencal input infile 
        os.remove("jyperK_forgencal_EB01_X43ee.txt") 
        os.remove("jyperK_forgencal_EB02_X7694.txt")

        generate_weblog("stk_almaSD_Ephemeris",test_dict)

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
    def test_stk_almaSD_Ephemeris_mousXda(self) : 
        """ 
        ALMA SD stakeholder test for Ephemeris (MOUS uid://A001/X898/Xda - Ephemeris Source (Venus), Band-6)
        """


        self.test_name       = self._testMethodName 
        #
        self._get_dict() 
        self.exp_im_stats    = self.exp_dicts['expected_final_images_stats'] 
        self.exp_calib_stats = self.exp_dicts['expected_calibration_stats'] 


        startTime=time.perf_counter()
        
        # Calibration EB01 
        self._calibration_EB01_X43ee()
        calib_EB01_X43ee_endTime=time.perf_counter()
        
        # Calibration EB02 
        self._calibration_EB02_X7694()
        calib_EB02_X7694_endTime=time.perf_counter()

        # Imaging 
        self._imaging_mousXda()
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

        casalog.post(message='\n***** Image Stats Check for E2E Stakeholder test for uid://A001/X898/Xda (Ephemeris Source (Venus), Band-6). *****\n', priority='INFO')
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

        add_to_dict(self, output = test_dict, dataset = 'MOUS__uid://A001/X898/Xda')

        self.status_check_stats = th.check_final(pstr = self.report_check_stats)      

        ########################################

        checkStats_endTime=time.perf_counter()

        ######################################## 

        times_recorded     = [startTime, calib_EB01_X43ee_endTime,
                                         calib_EB02_X7694_endTime,
                                         imaging_endTime,
                                         checkStats_endTime]

        casalog.post(message='\n----------------------------------------\n\n', priority='INFO')
        casalog.post(message='Total clock time was: '+str(datetime.timedelta(seconds=times_recorded[-1]-times_recorded[0])), priority='INFO')
        casalog.post(message='\n\n----------------------------------------\n', priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB01']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[1]-times_recorded[0])), priority='INFO')

        casalog.post(message=f"\n {self.EB_dict['EB02']} Calibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[2]-times_recorded[1])), priority='INFO')

        casalog.post(message=f"\n Imaging : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[3]-times_recorded[2])), priority='INFO')

        casalog.post(message=f"\n Checking Stats : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[4]-times_recorded[3])), priority='INFO')


        casalog.post(message='\n\n----------------------------------------\n', priority='INFO')

        casalog.post(message='\n\n\n********* End of stakeholder test for MOUS uid://A001/X898/Xda *********\n', priority='INFO')
        casalog.post(message='##########################################', priority='INFO')
       
        #===================================================================
        #
        # End of code to check stats of generated images/cubes. 
        #
        ####################################################################


        # Combine status of all steps (i.e. calibration, imaging, checking stats, etc ...) 
        self.status_combined = all([self.status_calibration_EB01, 
                                    self.status_calibration_EB02, 
                                    self.status_check_stats,])  
        # Combine failed string of all steps 
        self.failed_combined = (self.failed_calibration_EB01 + 
                                self.failed_calibration_EB02 + 
                                self.failed_check_stats)

        self.assertTrue(self.status_combined, msg = self.failed_combined)

    ############################################################################
    ############################################################################


        #===================================================================
        # 
        #     ***** CALIBRATION OF EB uid___A002_Xbadc30_X43ee ***** 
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
        #   -> infile added to gencal in step 5. By default, it was unable to 
        #      retrieve the factor, and was throwing error. Now, infile is 
        #      created at the beginning of the class setup, and destroyed 
        #      at the end (tear down).   
        #
        #===================================================================


    def _calibration_EB01_X43ee(self) :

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
        # CALIBRATE_ATMOSPHERE: Venus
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
        # CALIBRATE_POINTING: J1924-2914
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Venus
        #     field ids: [1]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xbadc30_X43ee.ms') == False:
            importasdm('uid___A002_Xbadc30_X43ee', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xbadc30_X43ee.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB01']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB01_X43ee"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####



        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xbadc30_X43ee.ms.listobs')
          listobs(vis = 'uid___A002_Xbadc30_X43ee.ms',
            listfile = 'uid___A002_Xbadc30_X43ee.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xbadc30_X43ee.ms', showplot = True, plotfile = 'uid___A002_Xbadc30_X43ee.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM03', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xbadc30_X43ee.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xbadc30_X43ee.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xbadc30_X43ee.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xbadc30_X43ee.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xbadc30_X43ee.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbadc30_X43ee.ms.tsys')
          
          gencal(vis = 'uid___A002_Xbadc30_X43ee.ms',
            caltable = 'uid___A002_Xbadc30_X43ee.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xbadc30_X43ee.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xbadc30_X43ee.ms.tsys.plots.overlayTime/uid___A002_Xbadc30_X43ee.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xbadc30_X43ee.ms.tsys', msName='uid___A002_Xbadc30_X43ee.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbadc30_X43ee.ms.sky')
          
          sdcal(infile = 'uid___A002_Xbadc30_X43ee.ms',
            outfile = 'uid___A002_Xbadc30_X43ee.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xbadc30_X43ee.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xbadc30_X43ee.ms.sky.plots.overlayTime/uid___A002_Xbadc30_X43ee.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xbadc30_X43ee.ms.sky', msName='uid___A002_Xbadc30_X43ee.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xbadc30_X43ee.ms',
             caltype='jyperk',
             caltable='uid___A002_Xbadc30_X43ee.ms.jy',
             spw = '17,19,21,23',
             infile = 'jyperK_forgencal_EB01_X43ee.txt' )
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xbadc30_X43ee.ms',
            mode = 'manual',
            spw = '17:0~63;1984~2047,23:0~63;1984~2047')
          
          

        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB01']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB01_X43ee"]["exp_flags"]["flags_initial"],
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
          tsysmap = tsysspwmap(vis = 'uid___A002_Xbadc30_X43ee.ms', tsystable = 'uid___A002_Xbadc30_X43ee.ms.tsys', trim = False)
          
          offfields = ['0', '1']
          
          for i in [1]:
            applycal(vis = 'uid___A002_Xbadc30_X43ee.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xbadc30_X43ee.ms.tsys', 'uid___A002_Xbadc30_X43ee.ms.sky', 'uid___A002_Xbadc30_X43ee.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xbadc30_X43ee.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xbadc30_X43ee.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xbadc30_X43ee.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '1',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xbadc30_X43ee.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbadc30_X43ee.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xbadc30_X43ee.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xbadc30_X43ee.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xbadc30_X43ee.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbadc30_X43ee.ms.cal')
          
          os.system('cp -Rf uid___A002_Xbadc30_X43ee.ms.bl uid___A002_Xbadc30_X43ee.ms.cal')
          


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
        #     ***** CALIBRATION OF EB uid___A002_Xbaedce_X7694 ***** 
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
        #   -> infile added to gencal in step 5. By default, it was unable to 
        #      retrieve the factor, and was throwing error. Now, infile is 
        #      created at the beginning of the class setup, and destroyed 
        #      at the end (tear down).   
        #
        #===================================================================


    def _calibration_EB02_X7694(self) :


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
        # CALIBRATE_ATMOSPHERE: Venus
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
        # CALIBRATE_POINTING: J1924-2914
        #     field ids: [0]
        # CALIBRATE_POLARIZATION: 
        #     field ids: ['']
        # OBSERVE_CHECK: 
        #     field ids: ['']
        # OBSERVE_TARGET: Venus
        #     field ids: [1]
        
        
        
        # Import of the ASDM
        mystep = 0
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          if os.path.exists('uid___A002_Xbaedce_X7694.ms') == False:
            importasdm('uid___A002_Xbaedce_X7694', asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary', bdfflags=True, lazy=False, process_caldevice=False, with_pointing_correction=True)
          #if applyonly != True: es.fixForCSV2555('uid___A002_Xbaedce_X7694.ms')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB02']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["calibration_EB02_X7694"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####



        # listobs
        mystep = 1
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -rf uid___A002_Xbaedce_X7694.ms.listobs')
          listobs(vis = 'uid___A002_Xbaedce_X7694.ms',
            listfile = 'uid___A002_Xbaedce_X7694.ms.listobs')
          
          #if applyonly != True:
          #  aU.getTPSampling(vis = 'uid___A002_Xbaedce_X7694.ms', showplot = True, plotfile = 'uid___A002_Xbaedce_X7694.ms.sampling.png')
          #  for i in ['PM01', 'PM02', 'PM03', 'PM04']:
          #    aU.getTPSampling(vis = 'uid___A002_Xbaedce_X7694.ms', antenna = i, showplot = True, plotfile = 'uid___A002_Xbaedce_X7694.ms.sampling.'+i+'.png')
        
        # A priori flagging
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          
          flagcmd(vis = 'uid___A002_Xbaedce_X7694.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'plot',
            plotfile = 'uid___A002_Xbaedce_X7694.ms.flagcmd.png')
          
          flagcmd(vis = 'uid___A002_Xbaedce_X7694.ms',
            inpmode = 'table',
            useapplied = True,
            action = 'apply')
          
        
        # Generation of the Tsys cal table
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbaedce_X7694.ms.tsys')
          
          gencal(vis = 'uid___A002_Xbaedce_X7694.ms',
            caltable = 'uid___A002_Xbaedce_X7694.ms.tsys',
            caltype = 'tsys')
          
          plotbandpass(caltable='uid___A002_Xbaedce_X7694.ms.tsys', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xbaedce_X7694.ms.tsys.plots.overlayTime/uid___A002_Xbaedce_X7694.ms.tsys') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xbaedce_X7694.ms.tsys', msName='uid___A002_Xbaedce_X7694.ms', interactive=False)
          
        
        # Generation of the Sky cal table
        mystep = 4
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbaedce_X7694.ms.sky')
          
          sdcal(infile = 'uid___A002_Xbaedce_X7694.ms',
            outfile = 'uid___A002_Xbaedce_X7694.ms.sky',
            calmode = 'ps')
          
          plotbandpass(caltable='uid___A002_Xbaedce_X7694.ms.sky', overlay='time', 
            xaxis='freq', yaxis='amp', subplot=22, buildpdf=False, interactive=False,
            showatm=True,pwv='auto',chanrange='92.1875%',showfdm=True, 
            field='', figfile='uid___A002_Xbaedce_X7694.ms.sky.plots.overlayTime/uid___A002_Xbaedce_X7694.ms.sky') 
          
          #if applyonly != True: es.checkCalTable('uid___A002_Xbaedce_X7694.ms.sky', msName='uid___A002_Xbaedce_X7694.ms', interactive=False)
          
        
        # Create caltable to convert the science target units from Kelvin to Jansky
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          gencal(vis='uid___A002_Xbaedce_X7694.ms',
             caltype='jyperk',
             caltable='uid___A002_Xbaedce_X7694.ms.jy',
             spw = '17,19,21,23', 
             infile = 'jyperK_forgencal_EB02_X7694.txt' )
          
        
        # Do initial flagging
        mystep = 6
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          flagdata(vis = 'uid___A002_Xbaedce_X7694.ms',
            mode = 'manual',
            spw = '17:0~63;1984~2047,23:0~63;1984~2047')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB02']+'.ms', mode='summary', name='after-mystep6-initial_flagging')
        #
        casalog.post(message='after-mystep6-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep6 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["calibration_EB02_X7694"]["exp_flags"]["flags_initial"],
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
          tsysmap = tsysspwmap(vis = 'uid___A002_Xbaedce_X7694.ms', tsystable = 'uid___A002_Xbaedce_X7694.ms.tsys', trim = False)
          
          offfields = ['0', '1']
          
          for i in [1]:
            applycal(vis = 'uid___A002_Xbaedce_X7694.ms',
              applymode = 'calflagstrict',
              spw = '17,19,21,23',
              field = str(i),
              gaintable = ['uid___A002_Xbaedce_X7694.ms.tsys', 'uid___A002_Xbaedce_X7694.ms.sky', 'uid___A002_Xbaedce_X7694.ms.jy'],
              gainfield = ['nearest', offfields[i]],
              spwmap = tsysmap)
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xbaedce_X7694.ms', spwIds='17,19,21,23', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Correction of residual atmospheric features (sdatmcor)
        mystep = 8
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          sdatmcor(infile = 'uid___A002_Xbaedce_X7694.ms',
                   datacolumn = 'corrected',
                   outfile = 'uid___A002_Xbaedce_X7694.ms.atmcor.atmtype1',
                   overwrite = True,
                   field = '1',
                   intent = 'OBSERVE_TARGET#ON_SOURCE',
                   outputspw = '17,19,21,23',
                   gainfactor = 'uid___A002_Xbaedce_X7694.ms.jy',
                   atmtype=1)
          
        
        # Subtracting the baseline
        mystep = 9
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbaedce_X7694.ms.bl')
          
          sdbaseline(infile = 'uid___A002_Xbaedce_X7694.ms.atmcor.atmtype1',
            datacolumn = 'data',
            spw = '17,19,21,23',
            maskmode = 'auto',
            thresh = 5.0,
            avg_limit = 4,
            blfunc = 'poly',
            order = 1,
            outfile = 'uid___A002_Xbaedce_X7694.ms.bl')
          
          #if applyonly != True: es.SDcheckSpectra(msName='uid___A002_Xbaedce_X7694.ms.bl', spwIds='0,1,2,3', intent='OBSERVE_TARGET#ON_SOURCE', interactive=False)
          
          
        
        # Split and concatenation
        mystep = 10
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          os.system('rm -Rf uid___A002_Xbaedce_X7694.ms.cal')
          
          os.system('cp -Rf uid___A002_Xbaedce_X7694.ms.bl uid___A002_Xbaedce_X7694.ms.cal')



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


    def _imaging_mousXda(self) :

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
          'uid___A002_Xbadc30_X43ee.ms.cal', \
          'uid___A002_Xbaedce_X7694.ms.cal', \
          ]
          
          # Time on source
          # uid___A002_Xbadc30_X43ee.ms = 40.9 min
          # uid___A002_Xbaedce_X7694.ms = 69.2 min
          # Total = 110.1 min
        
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
          
          myfields = {'1': 'Venus',
                      }
          
          mymaxsizes = {'1': 96.0,
                        }
          
        
        # Image the Science Target
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('\nStep '+str(mystep)+' '+step_title[mystep])
        
          import os
          
          # the values below were calculated assuming fwhmfactor = 1.13
          
          theorybeam = {}
          theorybeam['17'] = 25.15320655431043 # mean freq = 231.47924570560997
          theorybeam['19'] = 25.25489053268703 # mean freq = 230.5472388697658
          theorybeam['21'] = 26.416732095580752 # mean freq = 220.40747732166378
          theorybeam['23'] = 26.528512877074842 # mean freq = 219.478766384254
          
          # the values below were calculated assuming cell = theorybeam[spw]/9.0
          sfbeam = {}
          sfbeam['17'] = 28.125554357980842 # mean freq = 231.47924570560997
          sfbeam['19'] = 28.23751380718839 # mean freq = 230.5472388697658
          sfbeam['21'] = 29.501588181124347 # mean freq = 220.40747732166378
          sfbeam['23'] = 29.624193367829747 # mean freq = 219.478766384254
          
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
                phasecenter = 'TRACKFIELD',
                specmode = 'cubesource',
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
