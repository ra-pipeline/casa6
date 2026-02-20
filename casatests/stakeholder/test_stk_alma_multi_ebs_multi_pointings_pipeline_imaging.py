##########################################################################
##########################################################################
# test_stk_alma_multi_ebs_multi_pointings_pipeline_imaging
#
# Copyright (C) 2022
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
# [https://open-jira.nrao.edu/browse/CAS-13729]
#
#
##########################################################################

'''
Datasets (MOUS)
2017.1.00271.S (uid://A001/X1273/X2e3)
2018.1.00566.S (uid://A001/X133d/X2067)
2018.1.01255.S (uid://A001/X124e/X67)
2018.1.01284.S (uid://A001/X133d/X3ad4)



Test list with short descriptions
test_mosaic_manyebs_expts_cube: many EBs+extreme pointings(9 MSs, 95 pointings) mosaic cube imaging



Each test stores reference values in dictionaries for the metrics
to be tested and these dictionaries are stored in a single nested dictionary
in a json file located in the casatestdata repository. 
The path of json file is stored in the variable, 
       self.expdict_jsonfile  
in test_tclean_base.setUp(). 

* NOTE for updating the tests and fiducial values in json file *
When the json file is updated and its 'casa_version'
could also be updated then self.refversion in the setUp() needs to be updated to
match with the 'casa_version' as defined in the json file otherwise 
almastkteestutils.read_testcase_expdicts() print an error message.

The fudicial metric values for a specific image are stored with the following keys.
 
For the standard tests, default sets are:
    exp_im_stats, exp_mask_stats, exp_pb_stats, exp_psf_stats,
    exp_model_stats, exp_resid_stats, exp_sumwt_stats
For mosaic tests, the ones above and
    exp_wt_stats (for mosaic)
Additionally, for cube imaging (if self.parallel=True),
    exp_bmin_dict, exp_bmaj_dict, exp_pa_dict
And for mtmfs
    exp_im1_stats, exp_model1_stats, exp_resid1_stats, exp_sumwt1_stats

'''

##########################################################################
##########################################################################

# Imports #
import os
import glob
import sys
import subprocess
import unittest
import numpy
import shutil
import inspect
import scipy
import matplotlib.pyplot as pyplot
import json
import pickle
import copy

from casatestutils.imagerhelpers import TestHelpers
th = TestHelpers()
from casatestutils import generate_weblog
from casatestutils import add_to_dict
from casatestutils import stats_dict
from casatestutils.stakeholder import almastktestutils as astu


from casatools import ctsys, quanta, measures, image, vpmanager, calibrater, ms
from casatasks import casalog, delmod, imsubimage, tclean, uvsub, imhead, imsmooth, immath, widebandpbcor, immoments
from casatasks.private.parallel.parallel_task_helper import ParallelTaskHelper
from casatasks.private.imagerhelpers.parallel_imager_helper import PyParallelImagerHelper


_ia = image()
_ms = ms()
_qa = quanta()
ctsys_resolve = ctsys.resolve

# location of data
data_path = ctsys_resolve('stakeholder/alma/')

# save the dictionaries of the metrics to files (per test)
# mostly useful for the maintenance (updating the expected metric parameters based
# on the current metrics)
savemetricdict=True

#run metric test only 
# Assume the tclean image results are already available in the current directory
# Mostly for debugging purpose.
runmetrictestonly = False
## Base Test class with Utility functions
class test_tclean_base(unittest.TestCase):

    def setUp(self):
        self._myia = _ia
        self._myms = _ms
        self.epsilon = 0.01 # sets epsilon as a percentage (1%)
        self.msfile = ""
#        self.img = "tst"
        self.img_subdir = 'testdir'
        self.parallel = False
        if ParallelTaskHelper.isMPIEnabled():
            self.parallel = True
        self.expdict_jsonfile = data_path+'test_stk_alma_multi_ebs_multi_pointings_pipeline_imaging_exp_dicts.json'
        self.refversion='6.6.6-17'

    def tearDown(self):
        generate_weblog("tclean_ALMA_multi_EBs_multi_pointings",test_dict)
        print("Closing ia tool")
        self._myia.done()
        """ don't delete it all """
#        self.delData()

    def getExpdicts(self, testname):
        ''' read the json file containung exp_dicts (fiducial metric values)
        for a specific test '''
        self.exp_dicts = astu.read_testcase_expdicts(self.expdict_jsonfile, testname, self.refversion)

    # Separate functions here, for special-case tests that need their own MS.
    def prepData(self, msname=[""]):
        if msname != [""]:
            self.msfile = msname

    def delData(self, msname=[""]):
        del_files = [self.img_subdir]
        if msname != [""]:
            self.msfile=msname
        if (os.path.exists(self.msfile)):
            del_files.append(self.msfile)
        img_files = glob.glob(self.img+'*')
        del_files += img_files
        for f in del_files:
            shutil.rmtree(f)

# TESTS
##############################################
test_dict = {}
class Test_Mosaic_Multi_EBs(test_tclean_base):

    # list all the mses to be used here...
    mslist={'2017.1.00271.S':
            ['Xfd_spw16.ms', 'X4478_spw16.ms', 'X71ec_spw16.ms', 'X763a_spw16.ms', 'X7ad0_spw16.ms', 
             'X22c7_spw16.ms', 'X286d_spw16.ms', 'X2f95_spw16.ms', 'X73cd_spw16.ms']}
#['uid___A002_Xc694dd_Xfd_target.ms', 'uid___A002_Xc694dd_X4478_target.ms', 'uid___A002_Xc6c0d5_X71ec_target.ms', 
#'uid___A002_Xc6c0d5_X763a_target.ms', 'uid___A002_Xc6c0d5_X7ad0_target.ms', 'uid___A002_Xc6d2f9_X22c7_target.ms', 
#'uid___A002_Xc6d2f9_X286d_target.ms', 'uid___A002_Xc6d2f9_X2f95_target.ms', 'uid___A002_Xc6d2f9_X73cd_target.ms']
    #Test 1
    @stats_dict(test_dict)
    # @unittest.skip("")
    def test_mosaic_manyEBs_extremePts_cube(self):
        ''' Mosaic cube imaging with many EBs & extreme number of pointings  '''

        test_name = self._testMethodName
        file_name = astu.remove_prefix(test_name, 'test_')+'.iter'
        img = os.getcwd()+'/'+file_name+'1'
        
        # load fudical metric value json
        self.getExpdicts(test_name)
 
            

        vislist = [ data_path+'2017.1.00271.S_' + x for x in self.mslist['2017.1.00271.S']] 
        vislistforweblog = [ '2017.1.00271.S_' + x for x in self.mslist['2017.1.00271.S']]
        scanlist = ['7,8,11,12,15,16,19,20,23,24', \
            '7,8,11,12,15,16,19,20,23,24,27', '7,8,11,12,15,16,19,20,23,24', \
            '7,8,11,12,15,16,19,20,23,24,27', '7,8,11,12,15,16,19,20,23,24', \
            '7,8,11,12,15,16,19,20,23,24,27', \
            '7,8,11,12,15,16,19,20,23,24,27', \
            '7,8,11,12,15,16,19,20,23,24,27', \
            '7,8,11,12,15,16,19,20,23,24,27'] 

        if not runmetrictestonly:
            print("\nSTARTING: iter0 routine")

            # iter0 routine
            tclean(vis=vislist, field='Ridge_NW', \
                spw=['0', '0', '0', '0', '0', '0', '0', '0', '0'], \
                antenna=['0,1,2,3,4,5,6,7,8&', '0,1,2,3,4,5,6,7,8,9&', \
                '0,1,2,3,4,5,6,7,8,9&', '0,1,2,3,4,5,6,7,8,9&', \
                '0,1,2,3,4,5,6,7,8,9&', '0,1,2,3,4,5,6,7,8,9,10&', \
                '0,1,2,3,4,5,6,7,8,9,10&', '0,1,2,3,4,5,6,7,8,9,10&', \
                '0,1,2,3,4,5,6,7,8,9,10&'], scan=['7,8,11,12,15,16,19,20,23,24', \
                '7,8,11,12,15,16,19,20,23,24,27', '7,8,11,12,15,16,19,20,23,24', \
                '7,8,11,12,15,16,19,20,23,24,27', '7,8,11,12,15,16,19,20,23,24', \
                '7,8,11,12,15,16,19,20,23,24,27', \
                '7,8,11,12,15,16,19,20,23,24,27', \
                '7,8,11,12,15,16,19,20,23,24,27', \
                '7,8,11,12,15,16,19,20,23,24,27'], \
                intent='OBSERVE_TARGET#ON_SOURCE', datacolumn='corrected', \
                imagename=file_name+'0', imsize=[240, 288], cell=['2.2arcsec'], \
                phasecenter='ICRS 05:38:58.3583 -070.09.09.967', stokes='I', \
                specmode='cube', nchan=2043, start='110.0472045107GHz', \
                width='0.0610387MHz', outframe='LSRK', perchanweightdensity=True, \
                gridder='mosaic', mosweight=True, usepointing=False, pblimit=0.2, \
                deconvolver='hogbom', restoration=False, restoringbeam='common', \
                pbcor=False, weighting='briggsbwtaper', robust=0.5, npixels=0, \
                niter=0, threshold='0.0mJy', nsigma=0.0, interactive=False, \
                usemask='auto-multithresh', sidelobethreshold=1.25, \
                noisethreshold=5.0, lownoisethreshold=2.0, negativethreshold=0.0, \
                minbeamfrac=0.1, growiterations=75, dogrowprune=True, \
                minpercentchange=1.0, fastnoise=False, savemodel='none', \
                parallel=self.parallel)


            # move files to iter1
            print('Copying iter0 files to iter1')
            astu.copy_products(file_name+'0', file_name+'1')

            print("STARTING: iter1 routine")

            # iter1 (restart)
            tclean(vis=vislist, field='Ridge_NW', \
                spw=['0', '0', '0', '0', '0', '0', '0', '0', '0'], \
                antenna=['0,1,2,3,4,5,6,7,8&', '0,1,2,3,4,5,6,7,8,9&', \
                '0,1,2,3,4,5,6,7,8,9&', '0,1,2,3,4,5,6,7,8,9&', \
                '0,1,2,3,4,5,6,7,8,9&', '0,1,2,3,4,5,6,7,8,9,10&', \
                '0,1,2,3,4,5,6,7,8,9,10&', '0,1,2,3,4,5,6,7,8,9,10&', \
                '0,1,2,3,4,5,6,7,8,9,10&'], scan=['7,8,11,12,15,16,19,20,23,24', \
                '7,8,11,12,15,16,19,20,23,24,27', '7,8,11,12,15,16,19,20,23,24', \
                '7,8,11,12,15,16,19,20,23,24,27', '7,8,11,12,15,16,19,20,23,24', \
                '7,8,11,12,15,16,19,20,23,24,27', \
                '7,8,11,12,15,16,19,20,23,24,27', \
                '7,8,11,12,15,16,19,20,23,24,27', \
                '7,8,11,12,15,16,19,20,23,24,27'], \
                intent='OBSERVE_TARGET#ON_SOURCE', datacolumn='corrected', \
                imagename=file_name+'1', imsize=[240, 288], cell=['2.2arcsec'], \
                phasecenter='ICRS 05:38:58.3583 -070.09.09.967', stokes='I', \
                specmode='cube', nchan=2043, start='110.0472045107GHz', \
                width='0.0610387MHz', outframe='LSRK', perchanweightdensity=True, \
                gridder='mosaic', mosweight=True, usepointing=False, pblimit=0.2, \
                deconvolver='hogbom', restoration=True, restoringbeam='common', \
                pbcor=True, weighting='briggsbwtaper', robust=0.5, npixels=0, \
                niter=199999, threshold='0.43Jy', nsigma=0.0, interactive=False, \
                #niter=100, threshold='0.43Jy', nsigma=0.0, interactive=False, \
                usemask='auto-multithresh', sidelobethreshold=1.25, \
                noisethreshold=5.0, lownoisethreshold=2.0, negativethreshold=0.0, \
                minbeamfrac=0.1, growiterations=75, dogrowprune=True, \
                minpercentchange=1.0, fastnoise=False, restart=True, \
                savemodel='none', calcres=False, calcpsf=False, \
                parallel=self.parallel)
 
        else:
            print("\nSKIPPING: tclean calls assume the results are present")
        # Follows the cube mosaic imaging case of test_stk_alma_pipeline_imaging.py
        # retrieve per-channel beam statistics
        bmin_dict, bmaj_dict, pa_dict = \
            astu.cube_beam_stats(img+'.psf')

        report0 = th.checkall(imgexist = astu.image_list(img, 'mosaic'))

        # ==============MODIFY  BELOW============
        # .image report (test_mosaic_manyEBs_extremePts_cube)
        #### for now just full image stats only
        # determine the field_regions 
        # FWHM of primary beam based Alma => 89.93555060610981arcsec
        field_dir_list = astu.extract_field_centers(vislist, scanlist)
        extracted_field_regions = astu.generate_region_strings(direction_str_list=field_dir_list, 
                                                               region_type='circle', size='44.96arcsec')
        print('extracted_field_regions=', extracted_field_regions)

        im_stats_dict = astu.image_stats(img+'.image', fit_region = \
            'circle[[05:39:31.706, -70.12.18.94474], 15.3443arcsec]', field_regions = \
            extracted_field_regions)
            
        #im_stats_dict = self.image_stats(img+'.image', fit_region = \
        #    'ellipse[[11.48661818deg, -73.26292371deg], [8.2211arcsec, 7.4698arcsec], 90.00000000deg]', field_regions = \
        #    ['circle[[00:45:54.383559, -73.15.29.41306], 22.45arcsec]',
        #     'circle[[00:45:49.435664, -73.15.35.13742], 22.45arcsec]',
        #     'circle[[00:45:53.057440, -73.15.50.79016], 22.45arcsec]',
        #     'circle[[00:45:50.762696, -73.15.13.76177], 22.45arcsec]',
        #     'circle[[00:45:58.006248, -73.15.45.06040], 22.45arcsec]',
        #     'circle[[00:45:55.708764, -73.15.08.03543], 22.45arcsec]',
        #     'circle[[00:45:59.330540, -73.15.23.68133], 22.45arcsec]'])

        exp_im_stats = self.exp_dicts['exp_im_stats']


        report1 = th.checkall( \
            # checks for image and pb mask movement
            imgmask = [(img+'.image', True, [122, 275, 0, 0]), \
                      (img+'.image', False, [122, 276, 0, 0]), \
                      (img+'.image', True, [19, 145, 0, 0]), \
                      (img+'.image', False, [18, 145, 0, 0])])
            #imgmask = [(img+'.image', True, [51, 99, 0, 0]), \
            #          (img+'.image', False, [51, 100, 0, 0]), \
            #          (img+'.image', True, [9, 56, 0, 0]), \
            #          (img+'.image', False, [8, 56, 0, 0])])

        report2 = th.check_dict_vals(exp_im_stats, im_stats_dict, '.image', epsilon=self.epsilon)

        # .mask report (test_mosaic_cube)
        mask_stats_dict = astu.image_stats(img+'.mask')

        exp_mask_stats = self.exp_dicts['exp_mask_stats']

        report3 = th.check_dict_vals(exp_mask_stats, mask_stats_dict, '.mask', epsilon=self.epsilon)

        # .pb report [test1] 
        # pb is roughly rectangular and masked portion of the image is excluded automatically in ia.statistics 
        # so fit_region is set to the full image size
        pb_stats_dict = astu.image_stats(img+'.pb', fit_region = \
            'box[[0pix, 0pix], [239pix, 287pix]]')

        exp_pb_stats = self.exp_dicts['exp_pb_stats']

        report4 = th.check_dict_vals(exp_pb_stats, pb_stats_dict, '.pb', epsilon=self.epsilon)

        # .psf report [Test 1]
        psf_stats_dict = astu.image_stats(img+'.psf', fit_region = \
            'ellipse[[05h38m58.3583s, -70d09m09.9670s], [14.4766arcsec, 11.1367arcsec], 83.2450deg]')
        #    'ellipse[[11.47632032deg, -73.25823681deg], [8.7257arcsec, 8.0720arcsec], 90.00000000deg]')

        exp_psf_stats = self.exp_dicts['exp_psf_stats']

        report5 = th.check_dict_vals(exp_psf_stats, psf_stats_dict, '.psf', epsilon=self.epsilon)

        # .residual report [Test 1]
        ### fit_region and field_regions are  currently set to roughly the restoring beam size (14.4766" x 11.1367", 1.4529deg) 
        resid_stats_dict = astu.image_stats(img+'.residual', fit_region = \
            'ellipse[[05h38m58.3583s, -70d09m09.9670s], [14.4766arcsec, 11.1367arcsec], 83.2450deg]', field_regions = \
            'ellipse[[05h38m58.3583s, -70d09m09.9670s], [14.4766arcsec, 11.1367arcsec], 83.2450deg]')
             
        #    'ellipse[[11.48661818deg, -73.26292371deg], [8.2211arcsec, 7.4698arcsec], 90.00000000deg]', field_regions = \
        #    'ellipse [[11.48661818deg, -73.26292371deg], [8.2211arcsec, 7.4698arcsec], 90.00000000deg]')

        exp_resid_stats = self.exp_dicts['exp_resid_stats']

        report6 = th.check_dict_vals(exp_resid_stats, resid_stats_dict, \
            '.residual', epsilon=self.epsilon)

        # .model report [Test 1]
        model_stats_dict = astu.image_stats(img+'.model', fit_region = \
             'poly [[84.91492802deg, -70.13076964deg], [84.88723314deg, -70.15983116deg], \
              [84.90156451deg, -70.20722665deg], [84.75282378deg, -70.23218504deg], \
              [84.67399509deg, -70.22683868deg], [84.58687374deg, -70.16574688deg], \
              [84.57857999deg, -70.11062816deg], [84.59614154deg, -70.09049522deg], \
              [84.82234020deg, -70.08401958deg]]', masks=mask_stats_dict['mask'])

        exp_model_stats = self.exp_dicts['exp_model_stats']

        report7 = th.check_dict_vals(exp_model_stats, model_stats_dict, \
            '.model', epsilon=self.epsilon)

        # .sumwt report [Test 1]
        sumwt_stats_dict = astu.image_stats(img+'.sumwt')

        exp_sumwt_stats = self.exp_dicts['exp_sumwt_stats']

        report8 = th.check_dict_vals(exp_sumwt_stats, sumwt_stats_dict, \
            '.sumwt', epsilon=self.epsilon)

        # .weight report
        wt_stats_dict = astu.image_stats(img+'.weight', masks=[ \
            pb_stats_dict['pb_mask_0.2'], pb_stats_dict['pb_mask_0.5']])

        exp_wt_stats = self.exp_dicts['exp_wt_stats']

        report9 = th.check_dict_vals(exp_wt_stats, wt_stats_dict, '.weight', epsilon=self.epsilon)

        # report combination (test_mosaic_manyEBs_extremePts_cube)
        report = report0 + report1 + report2 + report3 + report4 + report5 + \
            report6 + report7 + report8 + report9

        if self.parallel:
            exp_bmin_dict = self.exp_dicts['exp_bmin_dict']
            exp_bmaj_dict = self.exp_dicts['exp_bmaj_dict']
            exp_pa_dict = self.exp_dicts['exp_pa_dict']

            report += astu.check_dict_vals_beam(exp_bmin_dict, bmin_dict, '.image bmin', epsilon=self.epsilon)
            report += astu.check_dict_vals_beam(exp_bmaj_dict, bmaj_dict, '.image bmaj', epsilon=self.epsilon)
            report += astu.check_dict_vals_beam(exp_pa_dict, pa_dict, '.image pa', epsilon=self.epsilon)

        failed = astu.filter_report(report)

        img = shutil._basename(img)
        add_to_dict(self, output=test_dict, dataset = \
           vislistforweblog)

        astu.modify_dict(test_dict, test_name, self.parallel)

        test_dict[test_name]['report'] = report
        test_dict[test_name]['images'] = []

        astu.mom8_creator(img+'.image')
        astu.mom8_creator(img+'.residual') 
        #, range_list=[0.15, 1.2])
        test_dict[test_name]['images'].extend( \
            (img+'.image.moment8.png',img+'.residual.moment8.png'))

        test_dict[test_name]['images'].append(img+'.image.profile.png')
        if savemetricdict:
        #    ### serialize ndarray in mask_stats_dcit
            mask_stats_mod_dict = copy.deepcopy(mask_stats_dict)
            mask_stats_mod_dict['mask'] = mask_stats_dict['mask'].tolist()
            pb_stats_mod_dict = copy.deepcopy(pb_stats_dict)
            pb_stats_mod_dict['pb_mask_0.2'] = pb_stats_dict['pb_mask_0.2'].tolist()
            pb_stats_mod_dict['pb_mask_0.5'] = pb_stats_dict['pb_mask_0.5'].tolist()
        ####    #create a nested dictionary containing exp dictionaries to save
            savedict = {}
            #list of stats to save
            # im_stats, mask_stats, pb_stats, psf_stats,\
            # model_stats, resid_stats, sumwt_stats]
            savedict['im_stats_dict']=im_stats_dict
            savedict['mask_stats_dict']=mask_stats_mod_dict
            savedict['pb_stats_dict']=pb_stats_mod_dict
            savedict['psf_stats_dict']=psf_stats_dict
            savedict['model_stats_dict']=model_stats_dict
            savedict['resid_stats_dict']=resid_stats_dict
            savedict['sumwt_stats_dict']=sumwt_stats_dict
            savedict['wt_stats_dict']=wt_stats_dict
            savedict['bmin_dict']=bmin_dict
            savedict['bmaj_dict']=bmaj_dict
            savedict['pa_dict']=pa_dict

            astu.save_dict_to_file(test_name, savedict, test_name+'_cur_stats')

        self.assertTrue(th.check_final(pstr = report), \
            msg = failed)

# End of Test_Mosaic_Multi_EBs
#-------------------------------------------------#

def suite():
    return [Test_Mosaic_Multi_EBs]

# Main #
if __name__ == '__main__':
    unittest.main()
