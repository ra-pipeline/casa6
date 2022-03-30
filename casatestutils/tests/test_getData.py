# test_getData.py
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
# Input Data
#
# Instead of giving the MS name to download, you need to give the Google Drive ID,
# which can be obtained by copying the link of the file (right-click and Get link).
# The link will be a URL. Extract the ID from the URL.
# Example:
# url = https://drive.google.com/file/d/1w7imaUSNR4cwaIlEUAQXigtNNxgpW_F-/view?usp=sharing
# ID is 1w7imaUSNR4cwaIlEUAQXigtNNxgpW_F-
#
#
##########################################################################

import os
import shutil
import json
import unittest

from casatools import ctsys, msmetadata
from casatestutils.datahelpers import getData

# Input data ID of file stored in Google Drive
readme_id = '1gV22ZsafZAIlx-5hw9tZsQPaCFtLKNG5'
readme = "README"

# Input datafile with original names
mslist = ['E2E6.1.00034.S_tclean.ms','2017.1.00750.T_tclean_exe2.ms']
jsonfile = "test_stk_alma_pipeline_imaging_exp_dicts.json"


class Test_getdata(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        '''Download the MS and cfcache only once at the start of the class'''
        cls.ms1 = getData.gdown_download_and_extract(filename=mslist[0], output_path=None, keep_tar=False, quiet=False)
        #cls.ms2 = getData.gdown_download_and_extract(mslist[1], keep_tar=False, quiet=False)
        cls.alma_metrics = getData.gdown_download_file(filename=jsonfile, quiet=True)

    @classmethod
    def tearDownClass(cls):
        '''Remove the MS and cfcache only once at the end of the class'''
        if os.path.exists(cls.ms1):
            shutil.rmtree(cls.ms1)
        #if os.path.exists(cls.ms2):
            #shutil.rmtree(cls.ms2)
        if os.path.exists(cls.alma_metrics):
            os.remove(cls.alma_metrics)

    def setUp(self):
        self.myfolder = ''
        self.file = ''
        self.myjson = ''
        self.msmd = msmetadata()

    def tearDown(self):
        '''Remove file and folder after every test case'''
        if os.path.exists(self.file):
            os.remove(self.file)
        if os.path.exists(self.myfolder):
            shutil.rmtree(self.myfolder)
        if os.path.exists(self.myjson):
            os.remove(self.myjson)

    def test_get_fileid(self):
        '''Test to get MS IDs from JSON file based on MS names'''
        # Names and IDs of existing MSs in Google Drive
        # Note that the MSs are stored as tar files in Google Drive, but we
        # use the untarred name here
        #print('*** %s' % (self._testMethodName))
        ref_msidlist = ['1-EzUWjU0DlfFJoWr100dvW-_k2udyT4C','1wkxz9Kzt0jhhP0wQzQV6aBJeLdl5kno8']

        # Get IDs from JSON file and compare with reference above
        for refms, refid in zip(mslist, ref_msidlist):
            myid = getData.get_fileid(filename=refms)
            self.assertEqual(myid, refid)

    def test_download_and_verify_ms(self):
        ''' Run msmetdata to check the downloaded MS, 2017.1.00750.T_tclean_exe2.ms'''
        #print('*** %s using: %s' % (self._testMethodName, self.ms1))
        self.msmd.open(self.ms1)
        # msmd.name() returns the full path to the file
        name = os.path.basename(self.msmd.name())
        nrows = self.msmd.nrows()
        nspw = self.msmd.nspw()
        nfields = self.msmd.nfields()
        self.msmd.done()
        self.assertEqual(name, self.ms1)
        self.assertEqual(nrows, 9450)
        self.assertEqual(nspw, 1)
        self.assertEqual(nfields, 8)

    def test_download_file(self):
        ''' Download README file from GDrive and save to README.md'''
        #print(' %s %s' %(self._testMethodName, self._testMethodDoc))
        self.file = 'README.md'
        getData.gdown_download_file(fileid=readme_id, output_path=self.file, quiet=False)
        self.assertTrue(os.path.exists(self.file))

    def test_download_json_file(self):
        ''' Download json file again and compare with json downloaded from setUpClass'''
        #print('*** %s using: %s' % (self._testMethodName, self.alma_metrics))
        self.myjson = "copy_"+jsonfile
        getData.gdown_download_file(filename=jsonfile, output_path=self.myjson, quiet=False)
        # Convert both json to dictionaries for comparison
        with open(self.alma_metrics, 'r') as refd:
            ref_dict = json.load(refd)
        with open(self.myjson, 'r') as myd:
            my_dict = json.load(myd)

        self.assertDictEqual(my_dict, ref_dict)

    @unittest.skip('Not working yet')
    def test_download_folder(self):
        ''' Download folder from GDrive and list its contents'''
        print('Download folder')
        self.myfolder = getData.gdown_download_folder(myfolder_id, quiet=False)
        self.assertTrue(os.path.exists(self.myfolder))

if __name__ == '__main__':
    unittest.main()
