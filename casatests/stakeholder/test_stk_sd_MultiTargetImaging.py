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
# CASA 6.6.1 Pipeline version was used for generating the scripts and the 
# initial statistics.  
#
# The detailed results of this test are output in a log file named : 
# 'test_stk_sd_MultiTargetImaging_result_<<datetime>>.log' 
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



class test_stk_almaSD_mousX2015(unittest.TestCase) :

    EB_dict = {'EB01': 'uid___A002_Xe3a5fd_Xe38e',
               'EB02': 'uid___A002_Xe3a5fd_Xea15',
               'EB03': 'uid___A002_Xe3a5fd_Xf14a',
               'EB04': 'uid___A002_Xe3a5fd_Xf767',
               'EB05': 'uid___A002_Xe3a5fd_X15674',
               'EB06': 'uid___A002_Xe3a5fd_X15ce6',
               'EB07': 'uid___A002_Xe3a5fd_X1636c'}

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
        for f in glob.glob('Ridge-*_sci.spw*') :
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
        for f in glob.glob('Ridge-*_sci.spw*') :
            if os.path.exists(f) :
                try :
                    os.remove(f)
                except :
                    shutil.rmtree(f)

    ############################################################################

    def test_stakeholder(self) :
        
        try:

            startTime=time.perf_counter()


            self._calibration_EB01_Xe38e()
            #
            calib_EB01_Xe38e_endTime=time.perf_counter()
            

            self._calibration_EB02_Xea15()
            #
            calib_EB02_Xea15_endTime=time.perf_counter()
            

            self._calibration_EB03_Xf14a()
            #
            calib_EB03_Xf14a_endTime=time.perf_counter()
            

            self._calibration_EB04_Xf767()
            #
            calib_EB04_Xf767_endTime=time.perf_counter()
            

            self._calibration_EB05_X15674()
            #
            calib_EB05_X15674_endTime=time.perf_counter()
            
            
            self._calibration_EB06_X15ce6()
            #
            calib_EB06_X15ce6_endTime=time.perf_counter()

            
            self._calibration_EB07_X1636c()
            #
            calib_EB07_X1636c_endTime=time.perf_counter()


            self._imaging_mousX2015()
            #
            imaging_endTime=time.perf_counter()


            ####################################################################
            ####################################################################
            #
            #                    ***** CHECK STATS ***** 
            #
            # Begin Code to check stats of generated images/cubes by comparing 
            # against some initial values. 
            # Here these initial values were calculated using CASA 6.6.1 Pipeline. 
            #
            #===================================================================

            stats_dict = self._get_dict()

            ######################################## 

            datestring=datetime.datetime.today().isoformat(timespec='seconds').replace(':', '-')
            f=open('test_stk_sd_MultiTargetImaging_result_'+datestring+'.log', "w")

            f.write('\n***** E2E Stakeholder test for MOUS uid://A001/X1465/X2015 (Abs-Off, Multi Target, Band-3). *****\n')
            f.write(f'\n{datestring}\n')

            f.write('\nEBs :')
            for EB in self.EB_dict.values() :
                f.write(f'\n {EB}')
            f.write('\n\n')

            ######################################## 
            
            image_file_name_list = [ 'Ridge-W1_sci.spw17.cube.I.manual',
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

            times_recorded     = [startTime, calib_EB01_Xe38e_endTime,
                                             calib_EB02_Xea15_endTime,
                                             calib_EB03_Xf14a_endTime,
                                             calib_EB04_Xf767_endTime,
                                             calib_EB05_X15674_endTime,
                                             calib_EB06_X15ce6_endTime,
                                             calib_EB07_X1636c_endTime,
                                             imaging_endTime,
                                             checkStats_endTime]


            f.write('\n----------------------------------------\n\n')
            f.write('Total clock time was: '+str(datetime.timedelta(seconds=times_recorded[-1]-times_recorded[0])))
            f.write('\n\n----------------------------------------\n')

            f.write(f"\n {self.EB_dict['EB01']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[1]-times_recorded[0])))

            f.write(f"\n {self.EB_dict['EB02']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[2]-times_recorded[1])))

            f.write(f"\n {self.EB_dict['EB03']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[3]-times_recorded[2])))

            f.write(f"\n {self.EB_dict['EB04']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[4]-times_recorded[3])))

            f.write(f"\n {self.EB_dict['EB05']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[5]-times_recorded[4])))

            f.write(f"\n {self.EB_dict['EB06']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[6]-times_recorded[5])))

            f.write(f"\n {self.EB_dict['EB07']} Calibration : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[7]-times_recorded[6])))

            f.write(f"\n Imaging : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[8]-times_recorded[7])))

            f.write(f"\n Checking Stats : ")
            f.write(str(datetime.timedelta(seconds=times_recorded[9]-times_recorded[8])))


            f.write('\n\n----------------------------------------\n')

            f.write('\n\n\n********* End of stakeholder test for MOUS uid://A001/X1465/X2015 *********\n')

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
                            msg = "FAILED stakeholder test for MOUS uid://A001/X1465/X2015 (ALMA SD, Abs-Off, Multi Target, Band-3)")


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
        # CASA 6.6.1 Pipeline. 
        #
        #===================================================================


    def _get_dict(self) :
    
        stats_dict = {
          'Ridge-W1_sci.spw17.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:37:49.426, -69.51.53.751, I, 1.1511645e+11Hz',
               'flux'         : 688.3087297815847,
               'max'          : 113.55628204345703,
               'maxpos'       : '[  40   40    0 1892]',
               'maxposf'      : '05:37:05.915, -69.48.09.383, I, 1.151742e+11Hz',
               'mean'         : 0.12442530042504085,
               'medabsdevmed' : 1.121841661632061,
               'median'       : -0.1701631024479866,
               'min'          : -12.712857246398926,
               'minpos'       : '[  19   60    0 1965]',
               'minposf'      : '05:37:28.661, -69.46.16.957, I, 1.1517642e+11Hz',
               'npts'         : 8036352.0,
               'q1'           : -1.272884726524353,
               'q3'           : 0.9720175862312317,
               'quartile'     : 2.2449023127555847,
               'rms'          : 3.6547117360702033,
               'sigma'        : 3.65259330866682,
               'sum'          : 999925.5119213779,
               'sumsq'        : 107340893.6687015,
               'trc'          : '[  77   77    0 4095]',
               'trcf'         : '05:36:25.897, -69.44.41.250, I, 1.1524143e+11Hz'},
          'Ridge-W1_sci.spw19.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:37:49.169, -69.51.52.428, I, 1.1191e+11Hz',
               'flux'         : 5.468206794979259,
               'max'          : 1.6885122060775757,
               'maxpos'       : '[  58   17    0 1890]',
               'maxposf'      : '05:36:44.835, -69.50.15.244, I, 1.137558e+11Hz',
               'mean'         : 6.599546141509405e-05,
               'medabsdevmed' : 0.18045554985292256,
               'median'       : -0.00603482942096889,
               'min'          : -1.8656944036483765,
               'minpos'       : '[  59   27    0 1350]',
               'minposf'      : '05:36:43.744, -69.49.17.935, I, 1.132284e+11Hz',
               'npts'         : 3682560.0,
               'q1'           : -0.18303675949573517,
               'q3'           : 0.17814137041568756,
               'quartile'     : 0.36117812991142273,
               'rms'          : 0.2738628284314145,
               'sigma'        : 0.27386285766336776,
               'sum'          : 243.03224638876873,
               'sumsq'        : 276195.12574387103,
               'trc'          : '[  75   75    0 2047]',
               'trcf'         : '05:36:26.173, -69.44.42.693, I, 1.139091e+11Hz'},
          'Ridge-W1_sci.spw21.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:37:48.427, -69.51.48.622, I, 1.038265e+11Hz',
               'flux'         : -1.1973727281008193,
               'max'          : 1.0868337154388428,
               'maxpos'       : '[53 52  0 84]',
               'maxposf'      : '05:36:43.949, -69.46.21.652, I, 1.037445e+11Hz',
               'mean'         : -1.5822556119406607e-05,
               'medabsdevmed' : 0.1027814787812531,
               'median'       : -0.0011758613400161266,
               'min'          : -1.0430471897125244,
               'minpos'       : '[ 53  40   0 302]',
               'minposf'      : '05:36:43.926, -69.47.37.155, I, 1.035316e+11Hz',
               'npts'         : 3047040.0,
               'q1'           : -0.10373267531394958,
               'q3'           : 0.10184644162654877,
               'quartile'     : 0.20557911694049835,
               'rms'          : 0.15983053022139945,
               'sigma'        : 0.15983055566539262,
               'sum'          : -48.21196139807671,
               'sumsq'        : 77839.06952886682,
               'trc'          : '[  67   67    0 2047]',
               'trcf'         : '05:36:27.014, -69.44.47.084, I, 1.018274e+11Hz'},
          'Ridge-W1_sci.spw23.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:37:49.216, -69.51.52.674, I, 1.019094e+11Hz',
               'flux'         : 15.482865012361222,
               'max'          : 0.9755578637123108,
               'maxpos'       : '[ 53  16   0 116]',
               'maxposf'      : '05:36:43.440, -69.50.10.308, I, 1.017961e+11Hz',
               'mean'         : 0.00020125192386640376,
               'medabsdevmed' : 0.12354792281985283,
               'median'       : 0.007144619012251496,
               'min'          : -0.9555605053901672,
               'minpos'       : '[ 52  15   0 736]',
               'minposf'      : '05:36:44.678, -69.50.16.729, I, 1.011906e+11Hz',
               'npts'         : 3037440.0,
               'q1'           : -0.12159846723079681,
               'q3'           : 0.12609533965587616,
               'quartile'     : 0.24769380688667297,
               'rms'          : 0.18423838697162115,
               'sigma'        : 0.18423830738118355,
               'sum'          : 611.2906436287694,
               'sumsq'        : 103102.20494599185,
               'trc'          : '[  67   67    0 2047]',
               'trcf'         : '05:36:26.257, -69.44.43.129, I, 9.99103e+10Hz'},
          'Ridge-W2_sci.spw17.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:13.184, -70.10.59.346, I, 1.1511644e+11Hz',
               'flux'         : 782.2492836458521,
               'max'          : 79.50148010253906,
               'maxpos'       : '[  44   54    0 2047]',
               'maxposf'      : '05:38:24.600, -70.05.56.357, I, 1.1517891e+11Hz',
               'mean'         : 0.1414790268441531,
               'medabsdevmed' : 1.1822648346424103,
               'median'       : -0.4907027781009674,
               'min'          : -12.252054214477539,
               'minpos'       : '[  59   62    0 2713]',
               'minposf'      : '05:38:08.110, -70.05.11.347, I, 1.1519924e+11Hz',
               'npts'         : 8032256.0,
               'q1'           : -1.6335872411727905,
               'q3'           : 0.7362759709358215,
               'quartile'     : 2.369863212108612,
               'rms'          : 4.5442854768585,
               'sigma'        : 4.542082864568491,
               'sum'          : 1136395.7622431098,
               'sumsq'        : 165870347.4731494,
               'trc'          : '[  79   79    0 4095]',
               'trcf'         : '05:37:46.176, -70.03.35.611, I, 1.1524141e+11Hz'},
          'Ridge-W2_sci.spw19.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:12.945, -70.10.58.136, I, 1.1191e+11Hz',
               'flux'         : 0.5355910936225949,
               'max'          : 1.7796154022216797,
               'maxpos'       : '[ 59  60   0 425]',
               'maxposf'      : '05:38:06.568, -70.05.14.581, I, 1.12325e+11Hz',
               'mean'         : 6.4673897794481876e-06,
               'medabsdevmed' : 0.15690083493245766,
               'median'       : -0.0010177300428040326,
               'min'          : -2.0436017513275146,
               'minpos'       : '[  60   38    0 1466]',
               'minposf'      : '05:38:05.407, -70.07.20.633, I, 1.133417e+11Hz',
               'npts'         : 3680640.0,
               'q1'           : -0.15781621634960175,
               'q3'           : 0.15598064661026,
               'quartile'     : 0.31379686295986176,
               'rms'          : 0.24447084743269087,
               'sigma'        : 0.2444708805575074,
               'sum'          : 23.804133517828177,
               'sumsq'        : 219977.11273656195,
               'trc'          : '[  77   77    0 2047]',
               'trcf'         : '05:37:46.435, -70.03.36.942, I, 1.139091e+11Hz'},
          'Ridge-W2_sci.spw21.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:12.303, -70.10.54.890, I, 1.038265e+11Hz',
               'flux'         : 0.24061026572437408,
               'max'          : 1.0067288875579834,
               'maxpos'       : '[ 17  16   0 760]',
               'maxposf'      : '05:38:51.240, -70.09.14.460, I, 1.030843e+11Hz',
               'mean'         : 3.179519518022326e-06,
               'medabsdevmed' : 0.0954957939684391,
               'median'       : -0.00023405466345138848,
               'min'          : -1.1045423746109009,
               'minpos'       : '[ 53  54   0 392]',
               'minposf'      : '05:38:06.831, -70.05.15.368, I, 1.034437e+11Hz',
               'npts'         : 3047040.0,
               'q1'           : -0.09543401747941971,
               'q3'           : 0.0955495834350586,
               'quartile'     : 0.1909836009144783,
               'rms'          : 0.14825659586096193,
               'sigma'        : 0.14825662015483235,
               'sum'          : 9.688123152194748,
               'sumsq'        : 66973.99470573562,
               'trc'          : '[  69   69    0 2047]',
               'trcf'         : '05:37:47.179, -70.03.40.770, I, 1.018274e+11Hz'},
          'Ridge-W2_sci.spw23.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:13.128, -70.10.59.061, I, 1.019094e+11Hz',
               'flux'         : -5.08208903379979,
               'max'          : 1.0379104614257812,
               'maxpos'       : '[  53   16    0 1158]',
               'maxposf'      : '05:38:06.337, -70.09.16.728, I, 1.007785e+11Hz',
               'mean'         : -6.610063808665286e-05,
               'medabsdevmed' : 0.10068950380082242,
               'median'       : 0.0006698076904285699,
               'min'          : -1.0064585208892822,
               'minpos'       : '[ 53  54   0 935]',
               'minposf'      : '05:38:06.411, -70.05.13.094, I, 1.009962e+11Hz',
               'npts'         : 3035520.0,
               'q1'           : -0.1004459336400032,
               'q3'           : 0.10093268752098083,
               'quartile'     : 0.20137862116098404,
               'rms'          : 0.1557489594240173,
               'sigma'        : 0.15574897105170052,
               'sum'          : -200.6498089247965,
               'sumsq'        : 73634.84995159888,
               'trc'          : '[  69   69    0 2047]',
               'trcf'         : '05:37:46.387, -70.03.36.694, I, 9.99102e+10Hz'},
          'Ridge-W3_sci.spw17.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:18.600, -70.12.25.737, I, 1.1511644e+11Hz',
               'flux'         : 830.2742174253207,
               'max'          : 77.9714584350586,
               'maxpos'       : '[  34   27    0 2124]',
               'maxposf'      : '05:38:41.000, -70.09.54.320, I, 1.1518126e+11Hz',
               'mean'         : 0.1501649043880032,
               'medabsdevmed' : 1.2412257194519043,
               'median'       : -0.5473901033401489,
               'min'          : -12.302017211914062,
               'minpos'       : '[  38   56    0 3814]',
               'minposf'      : '05:38:36.595, -70.07.11.420, I, 1.1523284e+11Hz',
               'npts'         : 8032256.0,
               'q1'           : -1.7453374862670898,
               'q3'           : 0.7441723942756653,
               'quartile'     : 2.489509880542755,
               'rms'          : 4.7659665249489365,
               'sigma'        : 4.763600554571398,
               'sum'          : 1206162.954259965,
               'sumsq'        : 182448172.21266338,
               'trc'          : '[  67   67    0 4095]',
               'trcf'         : '05:38:04.690, -70.06.09.404, I, 1.1524141e+11Hz'},
          'Ridge-W3_sci.spw19.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:19.358, -70.12.29.566, I, 1.1191e+11Hz',
               'flux'         : 1.6442744322635525,
               'max'          : 1.9025235176086426,
               'maxpos'       : '[  55   20    0 1966]',
               'maxposf'      : '05:38:17.345, -70.10.35.123, I, 1.1383e+11Hz',
               'mean'         : 1.98550047393411e-05,
               'medabsdevmed' : 0.16633876413106918,
               'median'       : -0.0027159417513757944,
               'min'          : -1.7485207319259644,
               'minpos'       : '[  55   35    0 1276]',
               'minposf'      : '05:38:17.372, -70.09.09.173, I, 1.131561e+11Hz',
               'npts'         : 3680640.0,
               'q1'           : -0.16771477460861206,
               'q3'           : 0.16495957970619202,
               'quartile'     : 0.3326743543148041,
               'rms'          : 0.25626131846326067,
               'sigma'        : 0.25626135250613263,
               'sum'          : 73.07912464380843,
               'sumsq'        : 241707.1258056836,
               'trc'          : '[  67   67    0 2047]',
               'trcf'         : '05:38:03.962, -70.06.05.669, I, 1.139091e+11Hz'},
          'Ridge-W3_sci.spw21.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:19.403, -70.12.29.792, I, 1.038265e+11Hz',
               'flux'         : -1.008216496710398,
               'max'          : 0.9753088355064392,
               'maxpos'       : '[ 12  13   0 149]',
               'maxposf'      : '05:39:04.511, -70.11.08.158, I, 1.03681e+11Hz',
               'mean'         : -1.3322972872258543e-05,
               'medabsdevmed' : 0.09493615862447768,
               'median'       : -0.0010107160778716207,
               'min'          : -0.8778036832809448,
               'minpos'       : '[ 13  50   0 763]',
               'minposf'      : '05:39:03.204, -70.07.15.368, I, 1.030813e+11Hz',
               'npts'         : 3047040.0,
               'q1'           : -0.09557395428419113,
               'q3'           : 0.09430047869682312,
               'quartile'     : 0.18987443298101425,
               'rms'          : 0.14747994741703893,
               'sigma'        : 0.14747997101577706,
               'sum'          : -40.59563126068667,
               'sumsq'        : 66274.14042362955,
               'trc'          : '[  61   61    0 2047]',
               'trcf'         : '05:38:04.027, -70.06.06.005, I, 1.018274e+11Hz'},
          'Ridge-W3_sci.spw23.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:18.869, -70.12.27.094, I, 1.019094e+11Hz',
               'flux'         : 2.6944532325211608,
               'max'          : 1.122482419013977,
               'maxpos'       : '[ 12  11   0 188]',
               'maxposf'      : '05:39:03.700, -70.11.16.727, I, 1.017258e+11Hz',
               'mean'         : 3.50456431472164e-05,
               'medabsdevmed' : 0.10682129528140649,
               'median'       : 0.0016380134620703757,
               'min'          : -0.9708126187324524,
               'minpos'       : '[ 12  11   0 933]',
               'minposf'      : '05:39:03.700, -70.11.16.727, I, 1.009982e+11Hz',
               'npts'         : 3035520.0,
               'q1'           : -0.10630136728286743,
               'q3'           : 0.10736969113349915,
               'quartile'     : 0.21367105841636658,
               'rms'          : 0.1625784541292266,
               'sigma'        : 0.16257847713131882,
               'sum'          : 106.38175068623832,
               'sumsq'        : 80234.1171342423,
               'trc'          : '[  59   59    0 2047]',
               'trcf'         : '05:38:04.579, -70.06.08.837, I, 9.99102e+10Hz'},
          'Ridge-W4_sci.spw17.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:40:07.676, -70.14.55.736, I, 1.1511643e+11Hz',
               'flux'         : 918.8503488953592,
               'max'          : 92.51885986328125,
               'maxpos'       : '[  34   32    0 2237]',
               'maxposf'      : '05:39:30.000, -70.11.56.234, I, 1.151847e+11Hz',
               'mean'         : 0.16618495800484975,
               'medabsdevmed' : 1.2189249992370605,
               'median'       : -0.24727587401866913,
               'min'          : -13.497395515441895,
               'minpos'       : '[  55   13    0 3502]',
               'minposf'      : '05:39:06.752, -70.13.42.866, I, 1.1522331e+11Hz',
               'npts'         : 8032256.0,
               'q1'           : -1.440571904182434,
               'q3'           : 0.9996222257614136,
               'quartile'     : 2.4401941299438477,
               'rms'          : 4.191497337523925,
               'sigma'        : 4.188201842559983,
               'sum'          : 1334840.1260442024,
               'sumsq'        : 141115893.81591845,
               'trc'          : '[  67   67    0 4095]',
               'trcf'         : '05:38:53.617, -70.08.39.404, I, 1.152414e+11Hz'},
          'Ridge-W4_sci.spw19.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:40:07.302, -70.14.53.850, I, 1.119099e+11Hz',
               'flux'         : 2.8072428833404532,
               'max'          : 1.6985152959823608,
               'maxpos'       : '[  13   12    0 1218]',
               'maxposf'      : '05:39:52.586, -70.13.45.242, I, 1.130995e+11Hz',
               'mean'         : 3.388045437694244e-05,
               'medabsdevmed' : 0.1574138179421425,
               'median'       : -0.0003205573302693665,
               'min'          : -1.6403660774230957,
               'minpos'       : '[  53   12    0 1551]',
               'minposf'      : '05:39:07.414, -70.13.45.242, I, 1.134247e+11Hz',
               'npts'         : 3682560.0,
               'q1'           : -0.1575881838798523,
               'q3'           : 0.15724092721939087,
               'quartile'     : 0.31482911109924316,
               'rms'          : 0.24476948478720884,
               'sigma'        : 0.2447695156759721,
               'sum'          : 124.76680607035314,
               'sumsq'        : 220629.90549117248,
               'trc'          : '[  65   65    0 2047]',
               'trcf'         : '05:38:54.009, -70.08.41.413, I, 1.139091e+11Hz'},
          'Ridge-W4_sci.spw21.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:40:07.236, -70.14.53.516, I, 1.038265e+11Hz',
               'flux'         : -3.3922574498208506,
               'max'          : 0.9753684997558594,
               'maxpos'       : '[ 11  32   0 884]',
               'maxposf'      : '05:39:53.519, -70.11.32.320, I, 1.029632e+11Hz',
               'mean'         : -4.4351544400228533e-05,
               'medabsdevmed' : 0.09634834974713158,
               'median'       : 0.00015023052401375026,
               'min'          : -1.0295252799987793,
               'minpos'       : '[ 11  26   0 165]',
               'minposf'      : '05:39:53.531, -70.12.10.071, I, 1.036653e+11Hz',
               'npts'         : 3079680.0,
               'q1'           : -0.09634923934936523,
               'q3'           : 0.0963468924164772,
               'quartile'     : 0.19269613176584244,
               'rms'          : 0.14865187446823255,
               'sigma'        : 0.14865189198620274,
               'sum'          : -136.5885642584958,
               'sumsq'        : 68052.85856986052,
               'trc'          : '[  59   59    0 2047]',
               'trcf'         : '05:38:54.185, -70.08.42.312, I, 1.018274e+11Hz'},
          'Ridge-W4_sci.spw23.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:40:07.945, -70.14.57.093, I, 1.019094e+11Hz',
               'flux'         : -7.184825265405403,
               'max'          : 1.0331907272338867,
               'maxpos'       : '[  48   49    0 1303]',
               'maxposf'      : '05:39:07.329, -70.09.43.093, I, 1.006368e+11Hz',
               'mean'         : -9.345006983386498e-05,
               'medabsdevmed' : 0.10068747587502003,
               'median'       : 0.0012577716261148453,
               'min'          : -1.052489995956421,
               'minpos'       : '[  12   11    0 1848]',
               'minposf'      : '05:39:52.746, -70.13.46.727, I, 1.001046e+11Hz',
               'npts'         : 3035520.0,
               'q1'           : -0.0999983549118042,
               'q3'           : 0.10137487202882767,
               'quartile'     : 0.20137322694063187,
               'rms'          : 0.1560520271321045,
               'sigma'        : 0.15605202485564176,
               'sum'          : -283.6695559820938,
               'sumsq'        : 73921.69690942808,
               'trc'          : '[  59   59    0 2047]',
               'trcf'         : '05:38:53.506, -70.08.38.837, I, 9.99102e+10Hz'},
          'Ridge-W5_sci.spw17.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:39.077, -70.17.12.542, I, 1.1511644e+11Hz',
               'flux'         : 728.4604016632727,
               'max'          : 165.06845092773438,
               'maxpos'       : '[  38   36    0 2232]',
               'maxposf'      : '05:38:56.893, -70.13.50.617, I, 1.1518456e+11Hz',
               'mean'         : 0.13175067168948867,
               'medabsdevmed' : 1.2039872258901596,
               'median'       : -0.19139344990253448,
               'min'          : -13.477831840515137,
               'minpos'       : '[  17   58    0 2587]',
               'minposf'      : '05:39:20.106, -70.11.46.955, I, 1.1519539e+11Hz',
               'npts'         : 8032256.0,
               'q1'           : -1.371941089630127,
               'q3'           : 1.038266897201538,
               'quartile'     : 2.410207986831665,
               'rms'          : 4.145108520298367,
               'sigma'        : 4.143014427022046,
               'sum'          : 1058255.1231819256,
               'sumsq'        : 138009617.32175165,
               'trc'          : '[  73   73    0 4095]',
               'trcf'         : '05:38:18.254, -70.10.22.508, I, 1.1524141e+11Hz'},
          'Ridge-W5_sci.spw19.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:38.769, -70.17.10.993, I, 1.1191e+11Hz',
               'flux'         : 2.0325166553288607,
               'max'          : 1.7206673622131348,
               'maxpos'       : '[  16   57    0 1947]',
               'maxposf'      : '05:39:20.550, -70.11.44.581, I, 1.138114e+11Hz',
               'mean'         : 2.4530325540464872e-05,
               'medabsdevmed' : 0.16136690229177475,
               'median'       : -0.0008026544528547674,
               'min'          : -1.6197328567504883,
               'minpos'       : '[ 16  15   0 822]',
               'minposf'      : '05:39:20.623, -70.15.45.242, I, 1.127127e+11Hz',
               'npts'         : 3682560.0,
               'q1'           : -0.1618385910987854,
               'q3'           : 0.16087457537651062,
               'quartile'     : 0.322713166475296,
               'rms'          : 0.25061868925879066,
               'sigma'        : 0.25061872208605324,
               'sum'          : 90.33439562229432,
               'sumsq'        : 231300.58975548178,
               'trc'          : '[  71   71    0 2047]',
               'trcf'         : '05:38:18.581, -70.10.24.178, I, 1.139091e+11Hz'},
          'Ridge-W5_sci.spw21.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:39.037, -70.17.12.341, I, 1.038265e+11Hz',
               'flux'         : 0.1048928900137495,
               'max'          : 1.059672474861145,
               'maxpos'       : '[  15   14    0 1932]',
               'maxposf'      : '05:39:20.357, -70.15.44.459, I, 1.019397e+11Hz',
               'mean'         : 1.3860962640875948e-06,
               'medabsdevmed' : 0.09563704580068588,
               'median'       : -0.00023602603323524818,
               'min'          : -1.008914828300476,
               'minpos'       : '[ 14  24   0 334]',
               'minposf'      : '05:39:21.579, -70.14.41.531, I, 1.035003e+11Hz',
               'npts'         : 3047040.0,
               'q1'           : -0.0957297831773758,
               'q3'           : 0.095546655356884,
               'quartile'     : 0.1912764385342598,
               'rms'          : 0.14849794650787393,
               'sigma'        : 0.1484979708689736,
               'sum'          : 4.223490760525465,
               'sumsq'        : 67192.22950227246,
               'trc'          : '[  65   65    0 2047]',
               'trcf'         : '05:38:18.426, -70.10.23.387, I, 1.018274e+11Hz'},
          'Ridge-W5_sci.spw23.cube.I.manual':
              {'blc'          : '[0 0 0 0]',
               'blcf'         : '05:39:38.548, -70.17.09.881, I, 1.019094e+11Hz',
               'flux'         : -0.6793153538270538,
               'max'          : 1.0841050148010254,
               'maxpos'       : '[14 13  0 97]',
               'maxposf'      : '05:39:20.782, -70.15.46.727, I, 1.018147e+11Hz',
               'mean'         : -8.82998982479498e-06,
               'medabsdevmed' : 0.0988524928689003,
               'median'       : 0.0004787835932802409,
               'min'          : -1.081790804862976,
               'minpos'       : '[ 50  51   0 914]',
               'minposf'      : '05:38:35.292, -70.11.43.093, I, 1.010168e+11Hz',
               'npts'         : 3037440.0,
               'q1'           : -0.0985884740948677,
               'q3'           : 0.0991215780377388,
               'quartile'     : 0.1977100521326065,
               'rms'          : 0.15322616470247752,
               'sigma'        : 0.15322618967096108,
               'sum'          : -26.820564293425264,
               'sumsq'        : 71313.79861094299,
               'trc'          : '[  63   63    0 2047]',
               'trcf'         : '05:38:18.933, -70.10.25.980, I, 9.99102e+10Hz'},
             }
        
        return stats_dict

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





#def suite():
#    return [test_stk_almaSD_mousX2015]


if __name__ == '__main__':
    unittest.main()
