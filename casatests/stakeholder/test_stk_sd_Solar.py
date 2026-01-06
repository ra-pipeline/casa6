
##########################################################################
# test_stk_sd_Solar.py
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
# [https://open-jira.nrao.edu/browse/CAS-14640]
#
##########################################################################

################################################################################

# This script implements ALMA Single-Dish end-to-end/Stakeholder test using 
# the dataset : 
# MOUS uid://A001/X3571/X13f
#   - Band-3, Rel-Off, Solar (Sun_full, Sun_reg)  
#   - 1 EBs 
#       - uid://A002/X1003af4/X8ad2 
# 
# The calibration script and imaging script have been obtained from : 
# (Total-power regional mapping with full-sun - 4 scripts) 
# https://confluence.alma.cl/display/DMG/Solar+ALMA+observations#SolarALMAobservations-Total-powerregionalmappingwithfull-sun 
# https://confluence.alma.cl/pages/viewpage.action?spaceKey=MDR&title=Solar+Observations+Data+Processing 
#
# CASA 6.7.2 used for the initial execution and image statistics. 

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
from casatools import table as tbtool
from casatools import quanta as qatool
from casatasks import casalog, imstat, importasdm, listobs, flagcmd, flagdata, gencal, sdcal, sdatmcor, sdbaseline, applycal, plotbandpass, tsdimaging, imhead, exportfits, split, immath, imval
from casaplotms import plotms
from casatestutils.stakeholder import almastktestutils
from casatestutils import stats_dict
from casatestutils import generate_weblog
from casatestutils import add_to_dict
from casatasks.private.parallel.parallel_task_helper import ParallelTaskHelper
from casatestutils.imagerhelpers import TestHelpers
th = TestHelpers()
tb = tbtool()
qa = qatool()
################################################################################

# Location of Data and json file 
datapath      = ctsys.resolve('stakeholder/alma/')
#
json_filepath = ctsys.resolve('stakeholder/alma/')
json_filename = 'test_stk_almaSD.json' 



test_dict = {}
class testclass_stk_almaSD_Solar(unittest.TestCase) :

    MOUS_name = 'uid___A001_X3571_X13f' 
    EB_dict = {'EB01': 'uid___A002_X1003af4_X8ad2',}

    output_Images_list = ['member.uid___A001_X3571_X13f.fullSun-num0_sci.spw1_95916MHz.sd.TP.cont.I.manual.sd.image',
                          'member.uid___A001_X3571_X13f.regSun.scn08_num0000_sci.spw1_95916MHz.sd.TP.cont.I.manual.sd.image',
                          ]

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

        # Remove other misc files 
        misc_files_list = glob.glob(f'*{cls.MOUS_name}*') + glob.glob(f'*png') 
        for name in misc_files_list :
            if os.path.exists(name) :
                if os.path.isdir(name) : 
                    shutil.rmtree(name)
                else : 
                    os.remove(name)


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

        # Remove other misc files 
        misc_files_list = glob.glob(f'*{cls.MOUS_name}*') + glob.glob(f'*png') 
        for name in misc_files_list :
            if os.path.exists(name) :
                if os.path.isdir(name) : 
                    shutil.rmtree(name)
                else : 
                    os.remove(name)

        generate_weblog("stk_almaSD_Solar",test_dict)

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
    def test_stk_almaSD_Solar_mousX13f(self) : 
        """ 
        ALMA SD stakeholder test for Solar Full Sun and Regional Mapping (MOUS uid___A001_X3571_X13f - Rel-Off, Solar, Band-3)
        """


        self.test_name       = self._testMethodName 
        #
        self._get_dict() 
        self.exp_im_stats    = self.exp_dicts['expected_final_images_stats'] 
        self.exp_calib_stats = self.exp_dicts['expected_calibration_stats'] 


        startTime=time.perf_counter()
        
        #01 scriptForSDCalibration 
        self._01scriptForSDCalibration()
        scriptForSDCalibration_endTime=time.perf_counter()

        #02 scriptForSDFullSunImaging 
        self._02scriptForSDFullSunImaging()
        scriptForSDFullSunImaging_endTime=time.perf_counter()

        #03 scriptForSDRegImaging
        self._03scriptForSDRegImaging()
        scriptForSDRegImaging_endTime=time.perf_counter()

        #04 scriptForSDSolRegCalibration_auto
        self._04scriptForSDSolRegCalibration_auto()
        scriptForSDSolRegCalibration_auto_endTime=time.perf_counter()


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

        casalog.post(message='\n***** Image Stats Check for E2E Stakeholder test for MOUS uid___A001_X3571_X13f (Rel-Off, Solar, Band-3). *****\n', priority='INFO')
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

        add_to_dict(self, output = test_dict, dataset = 'MOUS__uid___A001_X3571_X13f')

        self.status_check_stats = th.check_final(pstr = self.report_check_stats)      

        ########################################

        checkStats_endTime=time.perf_counter()

        ######################################## 

        times_recorded     = [startTime, scriptForSDCalibration_endTime,
                                         scriptForSDFullSunImaging_endTime,
                                         scriptForSDRegImaging_endTime,
                                         scriptForSDSolRegCalibration_auto_endTime, 
                                         checkStats_endTime]

        casalog.post(message='\n----------------------------------------\n\n', priority='INFO')
        casalog.post(message='Total clock time was: '+str(datetime.timedelta(seconds=times_recorded[-1]-times_recorded[0])), priority='INFO')
        casalog.post(message='\n\n----------------------------------------\n', priority='INFO')

        casalog.post(message=f"\n scriptForSDCalibration : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[1]-times_recorded[0])), priority='INFO')

        casalog.post(message=f"\n scriptForSDFullSunImaging : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[2]-times_recorded[1])), priority='INFO')

        casalog.post(message=f"\n scriptForSDRegImaging : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[3]-times_recorded[2])), priority='INFO')

        casalog.post(message=f"\n scriptForSDSolRegCalibration_auto : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[4]-times_recorded[3])), priority='INFO')

        casalog.post(message=f"\n Checking Stats : ", priority='INFO')
        casalog.post(message=str(datetime.timedelta(seconds=times_recorded[5]-times_recorded[4])), priority='INFO')


        casalog.post(message='\n\n----------------------------------------\n', priority='INFO')

        casalog.post(message='\n\n\n********* End of stakeholder test for MOUS uid___A001_X3571_X13f *********\n', priority='INFO')
        casalog.post(message='##########################################', priority='INFO')

        #===================================================================
        #
        # End of code to check stats of generated images/cubes. 
        #
        ####################################################################

        # Combine status of all steps (i.e. calibration, imaging, checking stats, etc ...) 
        self.status_combined = all([self.status_scriptForSDCalibration, 
                                    self.status_check_stats,])  
        # Combine failed string of all steps 
        self.failed_combined = (self.failed_scriptForSDCalibration + 
                                self.failed_check_stats)

        self.assertTrue(self.status_combined, msg = self.failed_combined)

    ############################################################################
    ############################################################################

        #===================================================================
        # 
        # From : 
        # 'Total-power regional mapping with full-sun' section here :
        # https://confluence.alma.cl/display/DMG/Solar+ALMA+observations 
        #
        # Apart from specifying inputs (EB name, spws, etc ...) as per instructions 
        # on the MDR page, the following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code (if present) :
        #       -> Lines using 'analysisUtils'/aU 
        #   -> Modified/External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #
        #===================================================================

    def _01scriptForSDCalibration(self) :

        # ALMA Data Reduction Script for CASA5
        #
        # Original template by Masumi Shimojo (EA ARC)
        # Modified by Miro Barta <barta@asu.cas.cz> (EU ARC, Czech node) on 2018/07/14
        # Modified by Masumi Shimojo <masumi.shimojo@nao.ac.jp> (EA ARC) on 2020/06/24
        # Generalisation for more bands, barta@asu.cas.cz, on 2021.03.14
        # Modified for Casa6 (Python3) by Masumi Shimojo on 2023.02.16
        #          for Regional Mapping data
        #
        # Recommended CASA version: 6.0 and higher
        #-------------------------------------------
        
        #Switch for each process
        thesteps = []
        step_title = {0: 'Import of the ASDM',
                      1: 'Create the files of the observing infromation',
                      2: 'A priori flagging1',
                      3: 'Generation of the Tsys cal table',
                      4: 'Do initial flagging',
                      5: 'Calibration of the data into Kelvins',
                      6: 'Correction of the forward scattering & spillover'}
        
        # The Python variable 'mysteps' will control which steps
        # are executed when you start the script using
        #   execfile('scriptForSDCalibration.py')
        # e.g. setting
        #   mysteps = [2,3,4]# before starting the script will make the script execute
        # only steps 2, 3, and 4
        # Setting mysteps = [] will make it execute all steps.
        
        #==================================================
        #--- ASDM Directory Name
        
        # Compose the full ASDM name for this EB.
        asdm='uid___A002_X1003af4_X8ad2'
        
        #SPW for solar observations
        spwSun = '4,5,6,7'
        
        #==================================================
        #Check CASA ver.
        
        from casatools import ctsys
        version = ctsys.version_string()
        print("You are using " + version)
        if (version < '6.0.0'):
            print("YOUR VERSION OF CASA IS TOO OLD FOR THIS SCRIPT.")
            print("PLEASE UPDATE IT TO 6.0 OR HIGHER BEFORE PROCEEDING.")
        
        #==================================================
        
        # Since Cycle 5 / CASA 5.3 we _DO_ have scriptForPI.py for the SD data, too.
        # It cares about setting applyonly=True.
        
        if 'applyonly' not in globals(): applyonly = False
        
        try:
          print('List of steps to be executed ...', mysteps)
          thesteps = mysteps
        except:
          print('global variable mysteps not set.')
        
        if (thesteps==[]):
          thesteps = range(0,len(step_title))
          print('Executing all steps: ', thesteps)
                
        #==================================================
        #Parameters Setup
        
        # Measurement Set names
        mso = asdm + '.ms'
        msc = mso + '.split.cal'
        
        #--- Import libraries
        import re
        import os
        import csv
        import numpy as np
        
        #=========================================================================
        # Import of the ASDM
        mystep = 0
        
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('Step ', mystep, step_title[mystep])
        
          
          #-----Added separately to MDR script----- 
          # Added scans='1~8' parameter 
          # => Initially itself, I am importing these scans only as 
          #    otherwise the code takes too much time. 
          #    In later part of the script also where we have to specify 
          #    reg sun scan, we process only the reg sun scan number in this 
          #    range only (i.e. scan 8). 
          # Alt way : specify scans in sdcal and split below, but that also takes 
          # too much time. 
          # The generated image statistics do not change (for the image of specific 
          # full_sun or reg_sun scans). 
          # The number of visibilities changes, of course. 
          # ----- 
          
          if os.path.exists(mso) == False:
              importasdm(asdm = asdm, vis = mso, lazy = True, bdfflags=False,
                         with_pointing_correction=True,
                         asis='Antenna Station Receiver Source CalAtmosphere CalWVR CorrelatorMode SBSummary CalDevice',
                         scans='1~8')



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
                
        flags_importasdm = flagdata(vis=self.EB_dict['EB01']+'.ms', mode='summary', name='after-mystep0-importasdm')
        #
        casalog.post(message='after-mystep0-importasdm '+'flags_importasdm', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep0 = th.check_val(flags_importasdm['total'], 
                                         self.exp_calib_stats["scriptForSDCalibration"]["exp_total_vis"],
                                         exact=True, 
                                         valname='total_visibilities') 
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####

        
        #=========================================================================
        #   This shall be done _always_, regardless of the 'mysteps' selection!
        
        #--- What band are we observing (3, 5, 6, or 7)?
        
        # Observing Band not yet determined.
        oBand=-1
        
        if os.path.exists(mso) == True:
        
            tb.open(mso+'/SPECTRAL_WINDOW', nomodify=True)
            # Ref. frequencies for all SPWs
            obsFreqs = tb.getcol("REF_FREQUENCY")
            tb.close()
            # Average of ref. frequencies for science SPWs 0,1,2, and 3 = approximate
            # LO frequency, rescaled to GHz.
            freqLO=0.25*(obsFreqs[0]+obsFreqs[1]+obsFreqs[2]+obsFreqs[3])*1.0e-9
        
            # Fixed LO freqs. (in GHz) of Solar ObsMode and corresponding Bands:
            # A dictionary
            solarLOs={100.0:3, 194.0:5, 239.0:6, 346.6:7}
        
            #-- Try to identify the observing band
            for solFreq,solBand in solarLOs.items():
        
                # Calculate relative diff. to nominal solar LO frequency
                relDiff=abs(freqLO-solFreq)/solFreq
            
                # Are we within +/- 10% off the nominal LO freq?
                if (relDiff < 0.1): 
                    oBand=solBand
                    print("Your observation is in Band "+str(oBand)+".")
                    break
                 
            # This 'else' is an alternative to 'for'
            else:
                sys.exit("Error: Observing frequency not allowed in Solar ObsMode.")
            
        # ASDM has not yet been imported - we need to run 'Step 0' first
        else:
          print("Observing band and pointing parameters will be set after ASDM import.")
          print("Run the Step 0 first!")
          sys.exit('Exiting.')
                
        #=========================================================================
        # Create the files of the observing infromation
        mystep = 1
        
        if(mystep in thesteps):
            casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
            print('Step ', mystep, step_title[mystep])
        
            # Dump of the observing information
            #
            # NB: So far, as of 2018-08-06, the correct file suffix for SD data is
            # really '.listobs'. The suffix 'listobs.txt' consistent with the INT data
            # processing is NOT accepetd by the packager
        
            '''
            # To be - perhaps - used later, after packager update
            os.system('rm -rf '+ mso + '.listobs.txt')
            listobs(mso, listfile = mso + '.listobs.txt')
            '''
        
            os.system('rm -rf '+ mso + '.listobs')
            listobs(mso, listfile = mso + '.listobs')
        
        #=========================================================================
        # A priori flagging1
        mystep = 2
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('Step ', mystep, step_title[mystep])
        
        #=========================================================================
        # Generation of the Tsys cal table
        
        mystep = 3
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('Step ', mystep, step_title[mystep])
        
          os.system('rm -rf ' + mso + '.tsys')
          gencal(vis = mso, caltable = mso + '.tsys', caltype = 'tsys')
        
          os.system('rm -rf '+ mso + '.tsys.plots')
          os.system('mkdir '+ mso + '.tsys.plots')
          plotms(vis=mso+'.tsys',xaxis='freq',yaxis='tsys', gridrows=2, gridcols=2,
                  iteraxis='antenna', showgui=False,
                  plotfile=mso + '.tsys.plots/'+mso+'.tsys.plots.png')
                
        #=========================================================================
        # Do initial flagging
        mystep = 4
        
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('Step ', mystep, step_title[mystep])



        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####
        
        flags_initial = flagdata(vis=self.EB_dict['EB01']+'.ms', mode='summary', name='after-mystep4-initial_flagging')
        #
        casalog.post(message='after-mystep4-initial_flagging '+'flags_initial', priority='INFO')
        #
        # Check the total visibilities
        _, report_mystep4 = th.check_val(flags_initial['flagged'], 
                                         self.exp_calib_stats["scriptForSDCalibration"]["exp_flags"]["flags_initial"],
                                         exact=True, 
                                         valname='flags_initial')
        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####

        #=========================================================================
        # Calibration of the data into Kelvins
        
        mystep = 5
        if(mystep in thesteps):
          casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
          print('Step ', mystep, step_title[mystep])
        
        #  sdcal(mso, calmode='ps', spw='0,1,2,3', fluxunit='K',
        #        outfile=msc, outform='MS2')
        
          sdcal(infile=mso, calmode = 'ps,tsys,apply', spw=spwSun)
        
          os.system('rm -rf '+msc+'*')
          os.system('rm -rf '+msc+'*.flagversions')
          split(vis = mso,
                spw = spwSun,
                outputvis = msc,
                datacolumn = 'corrected',
                keepflags = True)
        
        #=========================================================================
        # Forward & Spillover efficiency correction
        mystep = 6
        if(mystep in thesteps):
            casalog.post('Step '+str(mystep)+' '+step_title[mystep],'INFO')
            print('Step ', mystep, step_title[mystep])
        
            # --- Correction factors (White et al, Sol Phys, 2017)
        
            if(oBand == 3):
              ampScale2=0.893  # for Band 3: 0.893
            elif (oBand == 6):
              ampScale2=1.0    # for Band 5: 1.0 - not known yet
            elif (oBand == 6):
              ampScale2=0.862  # for Band 6: 0.862
            else:
              ampScale2=1.0    # for Band 7: 1.0 - not known yet
        
        
            # Generate the scaling table.
            gencal(vis=msc,
                   caltable=msc+'.eff.tbl',
                   caltype='amp', spw='',
                   parameter=[np.sqrt(ampScale2)])
        
            # Apply scaling.
            applycal(vis=msc,
                     gaintable=msc+'.eff.tbl')


        #####--------------------------------------------------------------#####
        #####----------------Added separately to MDR script----------------#####

        report = report_mystep0 + report_mystep4 

        test_dict[self.test_name]['Calibration Check - '+self.EB_dict['EB01']] = report
        
        self.failed_scriptForSDCalibration = self.filter_report(str(report)) 
        #
        if self.failed_scriptForSDCalibration[2] != '0' :    # format like this if more than 0 failures 
            self.failed_scriptForSDCalibration = '\n<b><i>#. Calibration - '+self.EB_dict['EB01']+':</i></b>'+self.failed_scriptForSDCalibration+'\n'
        elif self.failed_scriptForSDCalibration[2] == '0' :  # format like this if 0 failures. basically removing extra \n here.  
            self.failed_scriptForSDCalibration = '\n<b><i>#. Calibration - '+self.EB_dict['EB01']+':</i></b>'+self.failed_scriptForSDCalibration[1:]+'\n'
        
        self.status_scriptForSDCalibration = th.check_final(pstr = report)
        
        self.assertTrue(self.status_scriptForSDCalibration, msg = self.failed_scriptForSDCalibration)

        #####--------------------------------------------------------------#####
        #####--------------------------------------------------------------#####

        #===================================================================
        #
        #               End of Script.
        #
        #===================================================================

    ############################################################################
    ############################################################################

        #===================================================================
        # 
        # From : 
        # 'Total-power regional mapping with full-sun' section here :
        # https://confluence.alma.cl/display/DMG/Solar+ALMA+observations 
        #
        # Apart from specifying inputs (EB name, spws, etc ...) as per instructions 
        # on the MDR page, the following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code (if present) :
        #       -> Lines using 'analysisUtils'/aU 
        #   -> Modified/External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #
        #===================================================================

    def _02scriptForSDFullSunImaging(self) :

        # ALMA Data Reduction Script for CASA5
        #
        # Original template by Masumi Shimojo (EA ARC)
        # Modified by Miro Barta <barta@asu.cas.cz> (EU ARC, Czech node) on 2018/07/14
        # Naming scheme updated to convention for Cy6+, 2019/05/14, barta@asu.cas.cz
        # Included Band7, naming scheme updated to convention for Cy7+,
        #         on 2020/07/02, masumi.shimojo@nao.ac.jp
        # Generalisation for Band 5 (and more), on 2021/03/14, barta@asu.cas.cz
        #
        #
        # 2024-03-04 Masumi Shimojo <masumi.shimojo@nao.ac.jp>, EA ARC - NAOJ
        #   "tsdimaging" task is used instead of "sdimaging" task. 
        #
        # Recommended CASA version: 6.0 and higher
        #-------------------------------------------
        
        #============================================================================
        # _SADA_: This part to be changed by data analyst
        
        # Project ID
        projectID='2022.A.00001.S'
        
        # SB name
        sbName='Sun_10_b_03_TP'
        
        # EB/ASDM uid - upper part common for entire SB.
        asdm_commonPart_ID='uid___A002_X1003af4_X8ad2'
        
        # MOUS uid - find it in AQUA as ObsUnitSet Status UID
        mousID='uid___A001_X3571_X13f'
        
        # 2nd full-sun scan 
        SecondScan = 'none' #I am not using scan '28' here, as not needed for my purpose.  
        
        # Antenna. Select that one with good Tsys for all EBs (check Tsys.plots)
        antenna='PM01'
        
        # SPW with the best Tsys values.
        spw=1 # =>5 here. 
        
        #============================================================================
        
        #============================================================================
        # 'applyonly=False' (QA2 mode) is usefull for just one thing:
        # Make the 1st image extra in the QA2 mode for fast checks. QA2 analyst
        # should set it (applyonly=False) before executing the script. If he/she forgets
        # nothing serious happens, just all the EBs are being processes which may take
        # a long time to finaly find that the, e.g., region parameter is wrongly
        # selected.
        
        if 'applyonly' not in globals(): applyonly = True
        
        #============================================================================
        
        #--- What band are we observing (3, 5, 6, or 7)?
        
        # Observing Band not yet determined.
        oBand=-1
        
        # Use the (always present) 1st EB to estimate the LO frequency
        asdm0 = asdm_commonPart_ID
        msc0 = asdm0+'.ms.split.cal'
        
        tb.open(msc0+'/SPECTRAL_WINDOW', nomodify=True)
        # Ref. frequencies for all SPWs
        obsFreqs = tb.getcol("REF_FREQUENCY")
        tb.close()
        # Average of ref. frequencies for science SPWs 0,1,2, and 3 = approx. LO freq.
        # rescaled to GHz.
        freqLO=0.25*(obsFreqs[0]+obsFreqs[1]+obsFreqs[2]+obsFreqs[3])*1.0e-9
        
        # Fixed LO freqs. (in GHz) of Solar ObsMode and corresponding Bands:
        # A dictionary
        solarLOs={100.0:3, 194.0:5, 239.0:6, 346.6:7}
        
        # Determine the observing band
        for solFreq,solBand in solarLOs.items():
        
            # Calculate relative diff. to nominal solar LO frequency
            relDiff=abs(freqLO-solFreq)/solFreq
            
            # Are we within +/- 10% off the nominal LO freq?
            if (relDiff < 0.1): 
                oBand=solBand
                print("Your observation is in Band "+str(oBand)+".")
                break
        
        # This 'else' is an alternative to 'for'
        else:
            sys.exit("Error: Observing frequency does not correspond to Solar ObsMode.")
        
        
        #--- Set imaging parameters specific for the Band
        
        if (oBand == 3):
                
            # Imaging parameters for Band 3
            cell=['6.0arcsec','6.0arcsec']
            imsize=[400,400]
            convsupport = 6
            qs_level = 7300.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[200pix,200pix],40pix]' #imstat
        
        elif (oBand==5):
            
            # Imaging parameters for Band 5
        
            # TO DO: Set the proper values, so far they are just roughly estimated
            #        by interpolation between Band 3 and 6 (MB).        
            
            cell=['3.3arcsec','3.3arcsec']
            imsize=[720,720]
            convsupport = 6
            qs_level = 6300.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[360pix,360pix],72pix]' #imstat
        
        elif (oBand==6):
            
            # Imaging parameters for Band 6
            cell=['3.0arcsec','3.0arcsec']
            imsize=[800,800]
            convsupport = 6
            qs_level = 5900.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[400pix,400pix],80pix]' #imstat
        
        else:
            # Imaging parameters for Band 7
            cell=['2.8arcsec','2.8arcsec']
            imsize=[860,860]
            convsupport = 6
            qs_level = 5500.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[430pix,430pix],86pix]' #imstat
        
        
        #--- Common parameters (not Band-specific).
        
        # Frequency for selected spw in MHz as integer
        imFreq=int(round(obsFreqs[spw]*1.0e-6))
           
        #--- Loop over calibrated EBs, do imaging for all in the list
        
        if (SecondScan == 'none'):
            rgNum = 1
        else: 
            rgNum = 2
        
        for imgNum in range(0, rgNum):
        
            asdm=asdm_commonPart_ID
            msc=asdm+'.ms.split.cal'
        
            if (imgNum == 0):
                scanNum = '6'
            else: 
                scanNum= SecondScan
        
            print('Now processing: '+msc)
        
            # Construct the image name proper for the ALMA archive
            # The SD naming convention since Cy7 (2019/20) has the following pattern: 
            # <member | group>.<m/gousID>.<sourcename>[-num#]_<intent>.
            #    <freq_info>.<obspatt>.<arrays>.<imagetype>.
            #    <pol>.<modifier>.<datatype>.<format>
            # Example:
            # member.uid___A001_X1465_X1363.Sun-num2_sci.spw1_245000MHz.sd.TP.cont.
            #    I.manual.sd.fits
            # The <format> section, i.e. the FITS-file suffix '.fits', is appended
            # later, at exportfits().
        
            sdImgName='member.'+mousID+'.fullSun-num'+str(imgNum)+'_sci.spw'+str(spw)
            sdImgName+='_'+str(imFreq)+'MHz.sd.TP.cont.I.manual.sd'
        
            print("About to create an image "+sdImgName)
        
            # Do SD imaging
            os.system('rm -rf '+sdImgName+'*')
            tsdimaging(infiles = msc,
                       spw = str(spw),
                       antenna =antenna,
                       phasecenter = 'Sun',
                       scan = scanNum,
                       field='1',
                       nchan = 1,
                       cell = cell,
                       outfile = sdImgName,
                       imsize=imsize,
                       gridfunction = 'SF',
                       convsupport = convsupport,
                       intent ='*ON_SOURCE*',
                       stokes = 'I',
                       brightnessunit='K',
                       specmode='cube',
                       outframe='lsrk')
        
            # Final image to be brightness temparature map.
            # Rescaling to Kelvins (See White et al. 2017)
            os.system('rm -rf '+sdImgName+'.rescl')
            res=imstat(sdImgName+'.image',region=region)
        
            immath(imagename=sdImgName+'.image',
                   expr = 'IM0*'+str(qs_level/res['mean'][0]),
                   outfile = sdImgName+'.rescl')
        
            # Export an image to the FITS file, append <format> section to product name.
            sdFITSname=sdImgName+'.fits'
            exportfits(imagename=sdImgName+'.rescl',fitsimage=sdFITSname)
        
            # Increment the image counter
            imgNum+=1
        
            print('ScanNum: '+str(scanNum)+' imaging finished.')
            print('')
        
        print('SB '+sbName+' imaging completed.')

        #===================================================================
        #
        #               End of Script.
        #
        #===================================================================

    ############################################################################
    ############################################################################

        #===================================================================
        # 
        # From : 
        # 'Total-power regional mapping with full-sun' section here :
        # https://confluence.alma.cl/display/DMG/Solar+ALMA+observations 
        #
        # Apart from specifying inputs (EB name, spws, etc ...) as per instructions 
        # on the MDR page, the following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code (if present) :
        #       -> Lines using 'analysisUtils'/aU 
        #   -> Modified/External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #
        #===================================================================

    def _03scriptForSDRegImaging(self) :

        import os
        import numpy as np
        import math
        #import analysisUtils as aU
        from scipy import interpolate
        
        #---------Input Parameters------------------------
        
        # Name of Calibrated MS
        asdm ='uid___A002_X1003af4_X8ad2'
        
        #--------- Measurement Set Name
        
        mso = asdm + '.ms'
        vis = mso + '.split.cal'
        
        #-----------
        
        #the directory name of ephemris for target region 
        #ephem = vis+'/FIELD/EPHEM2_Sun_reg_59872.5.tab'
        #head of output file : "member."+MOUS ID+'regSun'
        ohead = 'member.uid___A001_X3571_X13f.regSun'
        
        #Size of Fov [arcsec] (Double-Circle)
        sFoV= 15.*60. #->obtained from OT for this proposal and SchdBlock 
        
        #image size = sFoV/cell[6"(B3), 3.3"(B5), 3"(B6), 2.8"(B7)] * 1.5
        imsize= [(sFoV/6)*1.5,(sFoV/6)*1.5]  
        
        #Spectrum Window ID
        spw = 1
        
        # Antenna name
        antenna = 'PM01'
        
        # Field ID and Field namefor regional mapping
        fieldID = '2'
        
        # Scan# of Regional mapping
        scanNums = [8,] # I am choosing one scan here for simplicity, instead of  
                        # [7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26] 

        #Scan Patttern
        pattern = 'DC'         # Lis: Lissajous, DC:Double-Circle
        
        #sampling length /Band3 = 25 , Band5 = , Band6 = 15, Band7 = 12,
        samplingLength = 25     # arcseconds
        
        #-----------------------------
        ##--Scanning parameters## Don't change###
        azimuth = 0.           # degree (Do not need to change)
        elevation = 60.         # degere (Do not need to change)
        
        ##--Spec of Antenna
        areaAspectMax = 9.0
        limitFrequencyMax = 1.6 #Hz
        defaultFreqHigh = 1.0 # Hz
        limitFrequency = 1.6 # Hz
        limitAccelerationMax = math.radians(3.0) # deg/s^2
        limitVelocityMax     = math.radians(1.0) # deg/s
        timeStep = 0.048
        
        #-----------------------------
        def maxSafeScaleFactor(freq, vel, accel, limitFrequencyMax):
                return min([limitFrequencyMax / freq, limitVelocityMax / vel, math.sqrt(limitAccelerationMax / accel)])
        
        def generateCenterdPatternSpec(width, height, samplingLength, limitFrequencyMax, subPattern = "DOUBLE_CIRCLE"):
        
            width = math.radians(width/3600.)
            height = math.radians(height/3600.)
            samplingLength = math.radians(samplingLength/3600.)
        
            if (limitFrequencyMax > limitFrequency):
                limitFrequencyMax = limitFrequency
        
        	# These can also be done in two terms
            nc = 2
            # Find resolution needed
            size = max(width, height)
        
            nbig = int(math.pi*size/(2*samplingLength) + 1)
        
            # Set some limits
            if(nbig < 2):
                 nbig = 2
            elif(nbig > 500):
                print('Unreasonably large map - nbig = %d' % nbig)
                nbig = 501
        
            if subPattern == "DOUBLE_CIRCLE":
                lbig = 1
                kbig = nbig
            elif subPattern == "STAR":
                lbig = nbig - 1
                kbig = lbig + 1
            elif subPattern == "CLOVER":
                lbig = (nbig-2) / 2 + 1
                kbig = lbig*2 + 1
            elif subPattern == "LUCKY":
                lbig = (nbig-2)/3 + 1
                kbig = lbig*3 + 1
            else:
                raise Exception("Unsupported subPattern: '%s'" % str(subPattern))
        
            f_high = float(defaultFreqHigh)
            duration = kbig / f_high
            f_low = lbig / duration
        
            #print("original F_low  = %.6f" % f_low)
            #print("original F_high = %.6f" % f_high)
            print("original duration = %.6f" % duration)
        
            # Max speed is when the two circular motions add
            v_max = 2.0*math.pi*(f_low + f_high) * size/4.0
            # Similarly max acceleration is when these add.
            a_max = math.pi*math.pi*(f_low*f_low + f_high*f_high) * size
            # Check these against limits
            scale = maxSafeScaleFactor(f_high, v_max, a_max, limitFrequencyMax)
            #print("original scale = %.6f" % scale)
            # Adjust to make sure time for pattern is an integer number of TEs, round up.
            n_points = int((duration / scale) / timeStep) + 1
            scale = duration / (n_points * timeStep)
        
            print("scale = %.6f" % scale)
        
            f_high   *= scale
            f_low    *= scale
            v_max    *= scale
            a_max    *= scale*scale
            #duration /= scale
        
            #print("Max velocity:     %9.6f deg/s"   % math.degrees(v_max))
            #print("Max acceleration: %9.6f deg/s^2" % math.degrees(a_max))
            #print("generateCenteredPatternSpec() result: K = %d, L = %d, f_high = %.6f Hz, f_low = %.6f Hz, duration = %.4f s" % (kbig, lbig, f_high, f_low, duration))
        
            return duration, 3600.0*math.degrees(0.25*width), 3600.0*math.degrees(0.25*height), f_low, f_high
        #----------------------------------
        obsPar = generateCenterdPatternSpec(sFoV, sFoV, samplingLength, limitFrequencyMax, subPattern = "DOUBLE_CIRCLE")
        patDur = obsPar[0]
                
        #============================================================================
        
        #--- What band are we observing (3, 5, 6, or 7)?
        
        # Observing Band not yet determined.
        oBand=-1
        
        # Use the (always present) 1st EB to estimate the LO frequency
        msc0 = vis
        
        tb.open(msc0+'/SPECTRAL_WINDOW', nomodify=True)
        # Ref. frequencies for all SPWs
        obsFreqs = tb.getcol("REF_FREQUENCY")
        tb.close()
        # Average of ref. frequencies for science SPWs 0,1,2, and 3 = approx. LO freq.
        # rescaled to GHz.
        freqLO=0.25*(obsFreqs[0]+obsFreqs[1]+obsFreqs[2]+obsFreqs[3])*1.0e-9
        
        # Fixed LO freqs. (in GHz) of Solar ObsMode and corresponding Bands:
        # A dictionary
        solarLOs={100.0:3, 194.0:5, 239.0:6, 346.6:7}
        
        # Determine the observing band
        for solFreq,solBand in solarLOs.items():
        
            # Calculate relative diff. to nominal solar LO frequency
            relDiff=abs(freqLO-solFreq)/solFreq
            
            # Are we within +/- 10% off the nominal LO freq?
            if (relDiff < 0.1): 
                oBand=solBand
                print("Your observation is in Band "+str(oBand)+".")
                break
        
        # This 'else' is an alternative to 'for'
        else:
            sys.exit("Error: Observing frequency does not correspond to Solar ObsMode.")
        
        
        #--- Set imaging parameters specific for the Band
        
        if (oBand == 3):
                
            # Imaging parameters for Band 3
            cell=['6.0arcsec','6.0arcsec']
        #    imsize=[400,400]
            convsupport = 6
            qs_level = 7300.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[200pix,200pix],40pix]' #imstat
        
        elif (oBand==5):
            
            # Imaging parameters for Band 5
        
            # TO DO: Set the proper values, so far they are just roughly estimated
            #        by interpolation between Band 3 and 6 (MB).        
            
            cell=['3.3arcsec','3.3arcsec']
        #    imsize=[720,720]
            convsupport = 6
            qs_level = 6300.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[360pix,360pix],72pix]' #imstat
        
        elif (oBand==6):
            
            # Imaging parameters for Band 6
            cell=['3.0arcsec','3.0arcsec']
        #    imsize=[800,800]
            convsupport = 6
            qs_level = 5900.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[400pix,400pix],80pix]' #imstat
        
        else:
            # Imaging parameters for Band 7
            cell=['2.8arcsec','2.8arcsec']
        #    imsize=[860,860]
            convsupport = 6
            qs_level = 5500.0 # For immath
        
            # _SADA_: Shift the circle a bit off the center to avoid the bright areas
            # from the statistics, if needed.
            region='circle[[430pix,430pix],86pix]' #imstat
        
        
        #--- Common parameters (not Band-specific).
        
        # Frequency for selected spw in MHz as integer
        imFreq=int(round(obsFreqs[spw]*1.0e-6))
        
        
        # Actual Durations are calculated from the data obtained on 2 July 2021.
        # "Simulation" are the "original duration" calculated with "generateCenterdPatternSpec".
        #------------------
        # Actual Duration for scanning of 100" with double-circle: 11 sec
        # Simulation: original duration = 11.000000
        # ActualDuration for scanning of 200" with double-circle: 21 sec
        # Simulation: original duration = 21.000000
        # ActualDuration for scanning of 300" with double-circle: 32 sec
        # Simulation: original duration = 32.000000
        # ActualDuration for scanning of 600" with double-circle: 63 sec
        # Simulation: original duration = 63.000000
        #---------------------------------
        
        #----------------------------------
        for j in range(0, len(scanNums)):
            scanNum = scanNums[j]
            fileHead = ohead+'.scn'+'{:02d}'.format(scanNum)+'_num'


            # -----Added separately to MDR script----- #
            #
            # scanTim calculation here uses aU. 
            # So, executed this whole script once with these two lines enabled and 
            # obtained the value of scanTim :
            #scanTim = aU.computeDurationOfScan(scanNum, vis=vis, returnSubscanTimes=True)
            # Print the value : 
            #print('\n\n+++++ scanTim=',scanTim) 
            #
            # 
            # Then I use the printed value of scanTim as an input manually below. 
            #
            # Value for scan 8 which I am using in input parameters at the start of this script : 
            scanTim = (np.float64(747.3109998703003), 2, 
                       {1: [np.float64(5173436334.768), np.float64(5173437072.047)], 
                        2: [np.float64(5173437074.736), np.float64(5173437084.766999)]}, 
                       {1: '17:38:54.8~17:51:12.0', 2: '17:51:14.7~17:51:24.8'})


            imgNum = int(np.fix(scanTim[0]/patDur))
        
            for i in range(0, imgNum):
                stScanS = qa.quantity(scanTim[2][1][0]+i*patDur, 's')
                stScan = qa.time(qa.quantity(scanTim[2][1][0]+i*patDur, 's'), form='ymd',prec=8)
                edScan = qa.time(qa.quantity(scanTim[2][1][0]+(i+1)*patDur, 's'), form='ymd',prec=8)
                timerange= stScan[0]+' ~ '+edScan[0]
                outfile = fileHead + '{:04d}'.format(i)+'_sci.spw'+str(spw)+'_'+str(imFreq)+'MHz.sd.TP.cont.I.manual.sd'
                print('Now processing: ' + '{:04d}'.format(i) +'/'+'{:04d}'.format(imgNum) + ':' +timerange+':'+ outfile)
        
                os.system('rm -rf '+outfile+'*')
                tsdimaging(infiles = vis,
                           spw = str(spw),
                           antenna =antenna,
                           field = fieldID,
                           brightnessunit='K',
                           nchan = 1,
                           cell = cell,
                           outfile = outfile,
                           scan = str(scanNum),
                           imsize=imsize,
                           gridfunction = 'SF',
                           convsupport = 6,
                           intent ='*ON_SOURCE*',
                           timerange = timerange,
                           stokes = 'I',
                           specmode='cube',
                           outframe='lsrk')
        
        #===================================================================
        #
        #               End of Script.
        #
        #===================================================================

    ############################################################################
    ############################################################################

        #===================================================================
        # 
        # From : 
        # 'Total-power regional mapping with full-sun' section here :
        # https://confluence.alma.cl/display/DMG/Solar+ALMA+observations 
        #
        # Apart from specifying inputs (EB name, spws, etc ...) as per instructions 
        # on the MDR page, the following changes have been made to the MDR script :
        #   -> Commented out these lines somewhere in the code (if present) :
        #       -> Lines using 'analysisUtils'/aU 
        #   -> Modified/External codeblock(s) added have been marked as : 
        #       -----Added separately to MDR script----- 
        #
        #===================================================================

    def _04scriptForSDSolRegCalibration_auto(self) :

        import os
        import glob
        import shutil
        import numpy as np
        #import analysisUtils as aU
        from scipy import interpolate
        from datetime import datetime, timezone
        import matplotlib.pyplot as plt
        from matplotlib.dates import DateFormatter
        
        #==============Parameter Setup============================
        
        #-- Epehemris Table
        # Name of Calibrated MS
        asdm ='uid___A002_X1003af4_X8ad2'
        
        #--------- Measurement Set Name
        mso = asdm + '.ms'
        vis = mso + '.split.cal'
        ephem = vis+'/FIELD/EPHEM2_Sun_reg_59877.7.tab'
        
        #-- Calibrated Full Sun image for Flux Calibration
        FSfile1= 'member.uid___A001_X3571_X13f.fullSun-num0_sci.spw1_95916MHz.sd.TP.cont.I.manual.sd.rescl'
        
        #-- directories of the regional maps
        #"member."+MOUS ID+'regSun.scn*.image'
        orgfile = glob.glob('member.uid___A001_X3571_X13f.regSun.scn*.image')
        
        #-- Size of FoV (Diameter of double-circle pattern)
        dcDia = 15.*60.
        
        ## Don't change w/o the comments from specialits.
        #-- Threshold for seraching the Refernce point on the regional map
        thTb = 5000.
        #-- size of seraching area comparing with FoV
        safeF = 0.2
        
        #============= Search regional maps
        orgfile.sort()
        
        #============= Determining the reference point automatically
        
        #----get dimensions and create narray
        forShape = imhead(orgfile[0])
        imgsX = forShape['shape'][0]
        imgsY = forShape['shape'][1]
        strImgsX = str(imgsX-1)
        strImgsY = str(imgsY-1)
        imgNum = len(orgfile)
        imgCube = np.zeros([imgsX, imgsY, imgNum])
        
        #---- read images
        for imgCnt in range(0,len(orgfile)):
          inpfile = orgfile[imgCnt]
          imgCASA = imval(inpfile, box = '0, 0, '+strImgsX+', '+strImgsY)
          imgCube[0:,0:,imgCnt] = imgCASA['data']
        
        #---- calcuration for determining the refarance point
        mskImg = np.average(imgCube, axis=2)
        mskImg[mskImg < thTb] = 0
        mskImg[mskImg >= thTb] = 1
        stdImg = np.std(imgCube, axis=2)
        
        radFcen = np.zeros([imgsX, imgsY])
        
        for i in range(0, imgsX):
            for j in range(0,imgsY):
                radFcen[i,j] = np.sqrt(((i - imgsX/2.)*forShape['incr'][0]*3600.*180./np.pi)**2.
                                     + ((j - imgsY/2.)*forShape['incr'][1]*3600.*180./np.pi)**2.)
        
        radFcen[radFcen < dcDia/2. * safeF] = 1
        radFcen[radFcen >= dcDia/2. * safeF] = 0
        
        filStdImg = stdImg*mskImg*imgCASA['mask']*radFcen
        filStdImg[filStdImg == 0 ] = 1e8
        FCRefP = np.unravel_index(np.argmin(filStdImg),filStdImg.shape)
        
        print('####################################################')
        print('Reference Point Coordinate [Pixels in Image] X:'+str(FCRefP[0])+'  Y:'+str(FCRefP[1]))
        print('####################################################')
        
        #============= re-scaling
        #----- Read the date-obs of the Full-Sun images
        fSTime1 = imhead(FSfile1, mode='get', hdkey='date-obs')[:-7]
        #fSTime2 = imhead(FSfile2, mode='get', hdkey='date-obs')[:-7]
        fSTims1 = qa.convert(qa.quantity(fSTime1), outunit='s')['value']
        #fSTims2 = qa.convert(qa.quantity(fSTime2), outunit='s')['value']
        
        #----- Read the ephemeris of the target region
        tb.open(ephem, nomodify=True)
        epheMJ = tb.getcol("MJD")
        epheRA = tb.getcol("RA")
        epheDE = tb.getcol("DEC")
        tb.close()
        
        epheTI = qa.convert(qa.quantity(epheMJ, 'd'), outunit='s')['value']
        
        fRA = interpolate.interp1d(epheTI, epheRA, kind='cubic')
        fDE = interpolate.interp1d(epheTI, epheDE, kind='cubic')
        
        #------ Read the parameters of the reginal maps
        rCdel1 = imhead(orgfile[0], mode='get', hdkey='cdelt1')
        rCdel2 = imhead(orgfile[0], mode='get', hdkey='cdelt2')
        rCrpi1 = imhead(orgfile[0], mode='get', hdkey='crpix1')
        rCrpi2 = imhead(orgfile[0], mode='get', hdkey='crpix2')
        #rCval1 = imhead(orgfile[0], mode='get', hdkey='crval1')
        #rCval2 = imhead(orgfile[0], mode='get', hdkey='crval2')
        rBmaj1 = imhead(orgfile[0], mode='get', hdkey='bmaj')
        
        #----- Calculate the RADEC coordinate of the reference point at the full-sun images
        RefFSRA1 = fRA(fSTims1)*np.pi/180. +  (FCRefP[0] - rCrpi1) * rCdel1['value']
        RefFSDe1 = fDE(fSTims1)*np.pi/180. +  (FCRefP[1] - rCrpi2) * rCdel2['value']
        #RefFSRA1 = rCval1['value']+(FCRefP[0] - rCrpi1) * rCdel1['value']
        #RefFSDe1 = rCval2['value']+(FCRefP[1] - rCrpi2) * rCdel2['value']
        #RefFSRA2 = fRA(fSTims2)*np.pi/180. +  (FCRefP[0] - rCrpi1) * rCdel1['value']
        #RefFSDe2 = fDE(fSTims2)*np.pi/180. +  (FCRefP[1] - rCrpi2) * rCdel2['value']
        

        # -----Added separately to MDR script----- #
        #
        # RefRADEC1 calculation here uses aU. 
        # So, executed this whole script once with these two lines enabled and 
        # obtained the value of RefRADEC1 : 
        #RefRADEC1 = aU.rad2radec(ra = RefFSRA1, dec = RefFSDe1, prec=1, hmsdms=True, delimiter=',', verbose=False)
        # Print the value : 
        #print(f'\n+++++ RefRADEC1 : {RefRADEC1}')
        #
        # 
        # Then I use the printed value of RefRADEC1 as an input manually below. 
        RefRADEC1 = '13h59m30.19s,-12d09m38.9s'


        #RefRADEC2 = aU.rad2radec(ra = RefFSRA2, dec = RefFSDe2, prec=1, hmsdms=True, delimiter=',', verbose=False)        
        
        #----- Calculate the Brightness Temperature at the Refercen region in Full-Sun
        FStat1 = imstat(FSfile1, region='circle[['+RefRADEC1+']],'+str(rBmaj1['value'])+'arcsec]')
        print('circle[['+RefRADEC1+']],'+str(rBmaj1['value'])+'arcsec]')
        #FStat2 = imstat(FSfile2, region='circle[['+RefRADEC2+'],'+str(rBmaj1['value'])+'arcsec]')
        #print('circle[['+RefRADEC2+'],'+str(rBmaj1['value'])+'arcsec]')
        #BTRef = interpolate.interp1d([fSTims1,fSTims2],[FStat1['mean'][0],FStat2['mean'][0]], kind='linear')
        BTRef = FStat1['mean'][0]
        
        
        #---- setup for the summary plots
        Fimtime = [datetime.strptime(fSTime1,'%Y/%m/%d/%H:%M:%S'),datetime.strptime(fSTime1,'%Y/%m/%d/%H:%M:%S') ]
        FulSBT = [FStat1['mean'][0],FStat1['mean'][0]]
        Rimtime = []
        RorgTem = []
        RestTem = []
        CorRatV = []
        
        #======= Manipulate each regional map===============
        
        for inpfile in orgfile:
            rslfile = inpfile[:-6]+'.rescl'
            print('Now processing: [Org Map] '+inpfile+' / [Mod Map]'+rslfile)
        
        #----- Delet old file
            if os.path.exists(rslfile):
                shutil.rmtree(rslfile)
        
        #------ Get the time of the reginal maps
            rSTime = imhead(inpfile, mode='get', hdkey='date-obs')[:-7]
            rsTimD = datetime.strptime(rSTime,'%Y/%m/%d/%H:%M:%S')
            Rimtime.append(rsTimD)
        
        #------ Calculate the Brightness Temperature at the Refercen region in a Regional map
            RStat1 = imstat(inpfile, region='circle[['+str(FCRefP[0])+'pix,'+str(FCRefP[1])+'pix],'+str(rBmaj1['value'])+'arcsec]')
            RorgTem.append(RStat1['mean'][0])
        #    BTEst = BTRef(qa.convert(qa.quantity(rSTime), outunit='s')['value'])
            BTEst = BTRef
            RestTem.append(BTEst)
        
        #------ Calculate the correction ratio and apply it to the image
            CorRat = BTEst / RStat1['mean'][0]
            CorRatV.append(CorRat)
            immath(imagename=inpfile, expr = 'IM0*'+str(CorRat), outfile = rslfile)
        
        #------ Create FITS file
            if os.path.exists(inpfile[:-6]+'_rscl.fits'):
                os.remove(inpfile[:-6]+'_rscl.fits')
            exportfits(imagename = rslfile, fitsimage = inpfile[:-6]+'_rscl.fits')
        
        #========plot the averaged Brightness Temperature of the reference region=========
        
        fig = plt.figure(figsize=(8., 9.), tight_layout=True)
        ax01 = fig.add_subplot(2, 1, 1,ylabel='Ave. Brightness Temp. @ Ref. Point', title='Solar TP Regional Map/Flux Cal.: '+vis)
        ax02 = fig.add_subplot(2, 1, 2,ylabel='Correction Factor')
        
        ax01.plot(Rimtime, RorgTem, marker = 'p', color='g', label='Estimate from Tsys Cal. Only')
        ax01.plot(Rimtime, RestTem, marker = 'o', color='b', label='Estimate from Full-Sun maps')
        ax01axes = ax01.xaxis
        ax01axes.set_major_formatter(DateFormatter('%H:%M'))
        ax01.legend()
        
        ax02.plot(Rimtime, CorRatV, marker = '<', color='r')
        ax02axes = ax02.xaxis
        ax02axes.set_major_formatter(DateFormatter('%H:%M'))
        
        fig.savefig("FluxCalPlot.png")
        
        plt.close()

        #===================================================================
        #
        #               End of Script.
        #
        #===================================================================

    ############################################################################
    ############################################################################



if __name__ == '__main__':
    unittest.main()
