##########################################################################
# test_perf_flagdata_runtime.py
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
# [https://open-jira.nrao.edu/browse/CAS-13437 and CAS-13490]
#
#
##########################################################################
 
'''
    Background info for this performance test:
    
    A slowdown in some of the flagdata modes was reported in CAS-12879 and also reported in CAS-13384 for a EVLA MS. 
    The slowdown was merged to CASA trunk on 28 October 2020 in the commit ab7e40af4eb22cb952bf78dfa41e50d94b12f076,
    or https://open-bitbucket.nrao.edu/projects/CASA/repos/casa6/commits/ab7e40af4eb22cb952bf78dfa41e50d94b12f076.
    The slowdown was measured against the reference time in CASA-6.1.1-15-pipeline versus that of CASA-6.2.0-110 
    and for the dataset used in these tests, it was 4 times slower than in 6.1.1-15 for some modes.
    In CAS-13437 the slowdown was fixed and merged to master. The test cases in this script come
    from the several ways the ALMA pipeline runs flagdata.
    
    Slowdown was introduced to master in commit ab7e40af4eb22cb952bf78dfa41e50d94b12f076
        --> corresponding to tarball 6.2.0.43
    Slowdown was fixed in commit f8ff1d6a95a336f64873ed453e0c58248b2fd402
        --> corresponding to tarball 6.3.0.23
    
    Datasets:
    ALMA pipeline: 7m-array original MS uid___A002_Xe1f219_X6d0b.ms
        The test cases use a smaller version of the above original MS. The test MS has
        been split to have only the DATA columns and auto-correlations of scan 7, which is the
        WRAY source.

    EVLA...
    
    Criteria for failure:
        The test cases use the runtime reference from CASA-6.1.1-15-pipeline executed in
        one of the CV cluster nodes. An average was taken of the runtime in the cvpost067 node.
        If the new runtime is 20% above that of the reference in 6.1.1-15, the test
        case will fail.
    Weblogs:
        An html file is created at the end of the run, which can be displayed in a
        browser to show details of each test case. The html file has the name of
        the test script with .html extension.
    
 
'''
####    Imports     ####
import os
import shutil
import time
import logging
import unittest

from casatestutils.imagerhelpers import TestHelpers
th = TestHelpers()
from casatestutils import time_execution
from casatestutils import generate_weblog
from casatestutils import add_to_dict
from casatestutils import stats_dict
 
try:
    from casatools import ctsys
    from casatasks import casalog, flagdata
except ImportError:
    pass

dataroot = ctsys.resolve('performance/flagdata_runtime/')
#input_ms = 'uid___A002_Xe1f219_X6d0b.ms'
#input_ms = 'uid___A002_Xe1f219_X6d0b_data_autocorr.ms'
input_ms = 'uid___A002_Xe1f219_X6d0b_data_autocorr_WRAY_scan7.ms'
flags_cmd = 'uid___A002_Xe1f219_X6d0b.flagcmds.txt'

datapath = os.path.join(dataroot,input_ms)
test_dict = {}

####    Test     ####
class Test_flagdata_runtime(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        '''A class method called before tests in an individual class run'''
        # Delete the MS if already exists
        if os.path.exists(input_ms):
            shutil.rmtree(input_ms)
        # Copy the flagcmd text file only once
        if not os.path.exists(flags_cmd):
            shutil.copyfile(os.path.join(dataroot,flags_cmd), flags_cmd)
        cls.tolerance = 0.2
  
    def setUp(self):
        pstr = '{}: {}'.format(self._testMethodName,self._testMethodDoc)
        print(pstr)
        shutil.copytree(datapath, input_ms)        
 
    def tearDown(self):
        shutil.rmtree(input_ms)
        generate_weblog("flagdata_summary_runtime",test_dict)      
 
    @classmethod
    def tearDownClass(cls):
        '''A class method called after tests in an individual class have run'''
        os.remove(flags_cmd)
        shutil.rmtree(input_ms,ignore_errors=True)

 
    @stats_dict(test_dict)
    def test_flagdata_runtime_summary(self):
        '''Test the runtime of flagdata in summary mode when using an ALMA 7m-array MS. ALMA pipeline stage: hifa_importdata'''
        testname = self._testMethodName
        testdoc = self._testMethodDoc
       
        # Run a summary mode on the MS and time it
        init_time = time.time()
        summary_dict = flagdata(vis=input_ms, flagbackup=False, mode='summary')
        end_time = time.time()
        this_time = end_time - init_time
                        
        test_dict[testname]['Test Description'] = testdoc
        test_dict[testname]['runtime(s)'] = this_time
        test_dict[testname]['flags'] = summary_dict
        add_to_dict(self, output=test_dict, dataset=input_ms)

        # Reference runtime in CASA 6.1.1-15 adding 20% in seconds
#        ref_time = 100 + 100*0.2
        ref_time = 10.24 + 10.24*0.2
        (out, msg) = th.check_val_less_than(val=this_time, bound=ref_time, valname='Runtime in seconds')        
        self.assertTrue(out, msg)

    @stats_dict(test_dict)
    def test_flagdata_runtime_list(self):
        '''Test the runtime of flagdata in list mode when applying the online flags of an ALMA 7m-array MS. ALMA pipeline stage: hifa_flagdata'''
        testname = self._testMethodName
        testdoc = self._testMethodDoc
       
        # Run flagdata on the MS and time it
        init_time = time.time()
        flagdata(vis=input_ms, mode='list', inpfile=flags_cmd, tbuff=[0.048, 0.0], 
                                action='apply', flagbackup=False, savepars=False)
        end_time = time.time()
        this_time = end_time - init_time
                        
        test_dict[testname]['Test Description'] = testdoc
        test_dict[testname]['runtime(s)'] = this_time
        add_to_dict(self, output=test_dict, dataset=input_ms)

        # Average reference runtime in CASA 6.1.1-15 adding 20% in seconds
#        ref_time = 1100 + 1100*0.2
        ref_time - 140.18 + 140.18*0.2
        (out, msg) = th.check_val_less_than(val=this_time, bound=ref_time, valname='Runtime in seconds')        
        self.assertTrue(out, msg)

    @stats_dict(test_dict)
    def test_flagdata_runtime_list_summary(self):
        '''Test the runtime of flagdata calling a summary mode inside a list of an ALMA 7m-array MS. ALMA pipeline stage: hif_rawflagchans'''
        testname = self._testMethodName
        testdoc = self._testMethodDoc
       
        # Run flagdata on the MS and time it
        init_time = time.time()
        summary_dict = flagdata(vis=input_ms, mode='list', inpfile=["mode='summary' name='before'"], 
                            reason='any', action='apply', flagbackup=False, savepars=False)
        end_time = time.time()
        this_time = end_time - init_time
                        
        test_dict[testname]['Test Description'] = testdoc
        test_dict[testname]['runtime(s)'] = this_time
        test_dict[testname]['flags'] = summary_dict
        add_to_dict(self, output=test_dict, dataset=input_ms)

        # Reference runtime in CASA 6.1.1-15 adding 20% in seconds
 #       ref_time = 75 + 75*0.2
        ref_time = 10.19 + 10.19*0.2
        (out, msg) = th.check_val_less_than(val=this_time, bound=ref_time, valname='Runtime in seconds')        
        self.assertTrue(out, msg)

    @stats_dict(test_dict)
    def test_flagdata_runtime_list_banpassflag(self):
        '''Test the runtime of flagdata calling a summary mode inside a list of an ALMA 7m-array MS. ALMA pipeline stage: hifa_bandpassflag'''
        testname = self._testMethodName
        testdoc = self._testMethodDoc
       
        # Run flagdata on the MS and time it
        init_time = time.time()
        flagdata(vis=input_ms, mode='list', 
                 inpfile=["intent='CALIBRATE_BANDPASS#ON_SOURCE' spw='16' antenna='CM05' \
                 timerange='20:09:50~20:09:52' field='J1924-2914' reason='bad antenna timestamp'", 
                 "intent='CALIBRATE_BANDPASS#ON_SOURCE' spw='20' antenna='CM05' \
                 timerange='20:09:20~20:09:22' field='J1924-2914' reason='bad antenna timestamp'", 
                 "intent='CALIBRATE_BANDPASS#ON_SOURCE' spw='20' antenna='CM05' \
                 timerange='20:10:21~20:10:22' field='J1924-2914' reason='bad antenna timestamp'", 
                 "intent='CALIBRATE_BANDPASS#ON_SOURCE' spw='22' antenna='CM05' \
                 timerange='20:09:30~20:09:32' field='J1924-2914' reason='bad antenna timestamp'"], 
                 reason='any', action='apply', flagbackup=False, savepars=False)
        end_time = time.time()
        this_time = end_time - init_time
                        
        test_dict[testname]['Test Description'] = testdoc
        test_dict[testname]['runtime(s)'] = this_time
        add_to_dict(self, output=test_dict, dataset=input_ms)

        # Average reference runtime in CASA 6.1.1-15 adding 20% in seconds
#        ref_time = 71 + 71*0.2
        ref_time = 7.79 + 7.79*0.2
        (out, msg) = th.check_val_less_than(val=this_time, bound=ref_time, valname='Runtime in seconds')        
        self.assertTrue(out, msg)

 
def suite():
    return[Test_flagdata_runtime]
  
if __name__ == '__main__':
    unittest.main()
 
 
