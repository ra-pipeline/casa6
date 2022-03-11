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
# Based on the requirements listed here:
# 
#
##########################################################################

import os
import shutil
import json
import unittest

from casatools import ctsys
from casatasks import listobs, listhistory, listpartition, tclean
from casatestutils.datahelpers import getData
from casatestutils import plotutils

##########################################################################
# Input Data
#
# Instead of giving the MS name to download, you need to give the Google Drive ID
# which can be obtained by copying the link of the file (right-click and Get link).
# The link will be a URL. Extract the ID from the URL.
# Example:
# url = https://drive.google.com/file/d/1w7imaUSNR4cwaIlEUAQXigtNNxgpW_F-/view?usp=sharing
# ID is 1w7imaUSNR4cwaIlEUAQXigtNNxgpW_F-
#
##########################################################################

# Input data IDs
msname1_id = '1w7imaUSNR4cwaIlEUAQXigtNNxgpW_F-'
cfcache_id = '1brYplE21yAftQ3ePvv1GetssKcgeRBGc'
myfolder_id = '199Ad0Sz0NAiv6pSeROQky_lE1GENBbt2'
myfile = '1gV22ZsafZAIlx-5hw9tZsQPaCFtLKNG5'

class Test_getdata(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        '''Download the MS and cfcache only once at the start of this class'''
        pass
        cls.msfile = getData.gdown_download_and_extract(msname1_id, keep_tar=False, quiet=False)
        cls.cfcache = getData.gdown_download_and_extract(cfcache_id, quiet=False)

    @classmethod
    def tearDownClass(cls):
        '''Remove the MS and cfcache only once at the end of the class'''
        pass
        if os.path.exists(cls.msfile):
            shutil.rmtree(cls.msfile)
        if os.path.exists(cls.cfcache):
            shutil.rmtree(cls.cfcache)

    def setUp(self):
        '''Download cfcache data before every test case'''
        self.listobs = ''
        self.myfolder = ''
        self.file = ''

    def tearDown(self):
        '''Remove listobs file and folder after every test case'''
        if os.path.exists(self.listobs):
            os.remove(self.listobs)
        if os.path.exists(self.file):
            os.remove(self.file)
        # if os.path.exists(self.myfolder):
        #     shutil.rmtree(self.myfolder)

    def test_data_map_json(self):
        '''Test to get MS IDs from JSON file based on MS names'''
        # Names and IDs of existing MSs in Google Drive
        mslist = ['2017.1.00750.T_tclean_exe2.ms', 'E2E6.1.00034.S_tclean.ms']
        msidlist = ['1wkxz9Kzt0jhhP0wQzQV6aBJeLdl5kno8','1-EzUWjU0DlfFJoWr100dvW-_k2udyT4C']

        # Get IDs from JSON file and compare with reference above
        for refms,refid in zip(mslist,msidlist):
            id = getData.get_msid(msname=refms)
            self.assertEqual(id,refid)

    def test_download_and_listobs(self):
        ''' Run listobs on MS vlass1.1_rowtest_6fields.ms and save list '''
        self.listobs = 'listobs.obs'
        print('Test 1 using: ',self.msfile)
        listobs(vis=self.msfile,listfile=self.listobs, overwrite=False)
        os.system('ls -1')
        self.assertTrue(os.path.exists(self.listobs))

    def test_download_listobs_and_listhistory(self):
        ''' Run listobs and listhistory on MS vlass1.1_rowtest_6fields.ms and save list'''
        self.listobs = 'listobs.obs'
        print('Test using: ', self.msfile)
        listobs(vis=self.msfile,listfile=self.listobs, overwrite=False)
        listhistory(vis=self.msfile)
        os.system('ls -1')
        self.assertTrue(os.path.exists(self.listobs))

    def test_download_file(self):
        ''' Download README file from GDrive and save to README.md'''
        self.file = 'myfile.json'
        print('Download file and save to ',self.file)
        getData.gdown_download(myfile, output_path=self.file, quiet=False)
        self.assertTrue(os.path.exists(self.file))

    @unittest.skip('Not working yet')
    def test_download_folder(self):
        ''' Download folder from GDrive and list its contents'''
        print('Download folder')
        self.myfolder = getData.gdown_download_folder(myfolder_id, quiet=False)
        self.assertTrue(os.path.exists(self.myfolder))

if __name__ == '__main__':
    unittest.main()


