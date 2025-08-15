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
#from casatestutils.stakeholder import almastktestutils
# use local version of almastktestutils
sys.path.append('.')
import almastktestutils as astu
#from casatestutils import plotutils
import plotutils


from casatools import ctsys, quanta, measures, image, vpmanager, calibrater, ms
from casatasks import casalog, delmod, imsubimage, tclean, uvsub, imhead, imsmooth, immath, widebandpbcor, immoments#, imview
from casatasks.private.parallel.parallel_task_helper import ParallelTaskHelper
from casatasks.private.imagerhelpers.parallel_imager_helper import PyParallelImagerHelper


_ia = image()
_ms = ms()
_qa = quanta()
ctsys_resolve = ctsys.resolve

# location of data
#data_path = ctsys_resolve('stakeholder/alma/')
data_path = '/stash/users/ttsutsum/casadev/TestData/almastk/mutimstests/data' 

# save the dictionaries of the metrics to files (per test)
# mostly useful for the maintenance (updating the expected metric parameters based
# on the current metrics)
savemetricdict=True

#run metric test only 
# Assume the tclean image results are already available in the current directory
# Mostly for debugging purpose.
runmetrictestonly = True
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
        #self.expdict_jsonfile = data_path+'test_stk_alma__multiMS_multipointings_imaging_exp_dicts.json'
        self.expdict_jsonfile = '/stash/users/ttsutsum/casadev/TestData/almastk/multimstests/test20250807/new_alma_multi_ebs_multi_pts_exp_dicts.json'
        self.refversion='6.7.0.31'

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

    #move to base class for all stakeholder tests?
    def prepInputmask(self, maskname=""):
        if maskname!="":
            self.maskname=maskname
        if (os.path.exists(self.maskname)):
            shutil.rmtree(self.maskname)
        shutil.copytree(refdatapath+self.maskname, self.maskname, symlinks=True)


    #move to base class for all stakeholder tests?
    # def check_dict_vals_beam(self, exp_dict, act_dict, suffix, epsilon=0.01):
    #     """ Compares expected dictionary with actual dictionary. Useful for comparing the restoring beam.

    #         Parameters
    #         ----------
    #         exp_dict: dictionary
    #             Expected values, as key:value pairs.
    #             Keys must match between exp_dict and act_dict.
    #             Values are compared between exp_dict and act_dict. A summary
    #             line is returned with the first mismatched value, or the last
    #             successfully matched value.
    #         act_dict: dictionary
    #             Actual values to compare to exp_dict (and just the values).
    #         suffix: string
    #             For use with summary print statements.
    #     """
    #     report = ''
    #     eps = epsilon
    #     passed = True
    #     chans = 0
    #     for key in exp_dict:
    #         result = th.check_val(act_dict[key], exp_dict[key],
    #             valname=suffix+' chan'+str(chans), epsilon=eps)[1]
    #         chans += 1
    #         if 'Fail' in result:
    #             passed = False
    #             break
    #     report += th.check_val(passed, True, valname=suffix+' chan'+str(chans), exact=True)[1]

    #     return report

    # #move to base class for all stakeholder tests?
    # # replace by StkUnitTest._copy_file_or_dir ???
    # def copy_products(self, old_pname, new_pname, ignore=None):
    #     """ function to copy iter0 images to iter1 images
    #         (taken from pipeline)
    #     """
    #     imlist = glob.glob('%s.*' % old_pname)
    #     imlist = [xx for xx in imlist if ignore is None or ignore not in xx]
    #     for image_name in imlist:
    #         newname = image_name.replace(old_pname, new_pname)
    #         if image_name == old_pname + '.workdirectory':
    #             mkcmd = 'mkdir '+ newname
    #             os.system(mkcmd)
    #             self.copy_products(os.path.join(image_name, old_pname), \
    #                 os.path.join(newname, new_pname))
    #         else:
    #             shutil.copytree(image_name, newname, symlinks=True)

    # #move to base class for all stakeholder tests?
    # def cube_beam_stats(self, image):
    #     """ function to return per-channel beam statistics
    #         will be deprecated and combined into image_stats
    #         once CASA beam issue is fixed
    #     """
    #     self._myia.open(image)

    #     bmin_dict = {}; bmaj_dict = {}; pa_dict = {}
    #     beam_dict = self._myia.restoringbeam()['beams']
    #     for item in beam_dict.keys():
    #         bmin_dict[item] = beam_dict[item]['*0']['minor']['value']
    #         bmaj_dict[item] = beam_dict[item]['*0']['major']['value']
    #         pa_dict[item] = beam_dict[item]['*0']['positionangle']['value']

    #     self._myia.close()

    #     return bmin_dict, bmaj_dict, pa_dict

    # #move to base class for all stakeholder tests?
    # def image_stats(self, image, fit_region=None, field_regions=None, masks=None):
    #     """ function that takes an image file and returns a statistics
    #         dictionary
    #     """
    #     self._myia.open(image)
    #     imagename=os.path.basename(image)
    #     stats_dict = {}

    #     statistics = self._myia.statistics()
    #     # Return data chunk; transpose to make channel selection easier
    #     chunk = numpy.transpose(self._myia.getchunk(dropdeg=True))

    #     # stats returned for all images
    #     im_size = self._myia.boundingbox()['imageShape'].tolist()
    #     stats_dict['npts'] = im_size[0]*im_size[1]*im_size[3]
    #     stats_dict['npts_unmasked'] = statistics['npts'][0]
    #     stats_dict['npts_real'] = numpy.count_nonzero(~numpy.isnan(chunk))
    #     stats_dict['freq_bin'] = self._myia.summary()['incr'][3]
    #     stats_dict['start'] = float( \
    #         statistics['blcf'].split(', ')[3].split('Hz')[0])
    #     stats_dict['end'] = float( \
    #         statistics['trcf'].split(', ')[3].split('Hz')[0])
    #     stats_dict['start_delta'] = stats_dict['start']
    #     stats_dict['end_delta'] = stats_dict['end']
    #     stats_dict['nchan'] = im_size[3]


    #     # stats returned for all images except .mask
    #     if not image.endswith('.mask'):
    #         stats_dict['max_val'] = statistics['max'][0]
    #         stats_dict['max_val_pos'] = statistics['maxpos'].tolist()
    #         max_loc = [stats_dict['max_val_pos'][0], \
    #             stats_dict['max_val_pos'][1]]
    #         stats_dict['min_val'] = statistics['min'][0]
    #         stats_dict['min_val_pos'] = statistics['minpos'].tolist()
    #         stats_dict['im_rms'] = statistics['rms'][0]

    #     # stats returned if a region file is given
    #     if fit_region != None:
    #         if '_cube' in imagename:
    #             if '.pb' in imagename:
    #                 fit_region = fit_region + ', range=[%schan,%schan]'\
    #                     % (int(im_size[3]/2), int(im_size[3]/2))
    #             if '.psf' in imagename:
    #                 # using chan 1 as first because ia.fitcomponents fits
    #                 # every channel if chan=0
    #                 fit_regions = [(fit_region + ', range=[%schan,%schan]' \
    #                                % (1, 1)), \
    #                               (fit_region + ', range=[%schan,%schan]' \
    #                                % (int(im_size[3]/2), int(im_size[3]/2))), \
    #                               (fit_region + ', range=[%schan,%schan]' \
    #                                % ((im_size[3]-1), (im_size[3]-1)))]
    #                 i = 0
    #                 for region in fit_regions:
    #                     try:
    #                         fit_dict = self._myia.fitcomponents( \
    #                             region=region)['results']['component0']
    #                         stats_dict['fit_'+str(i)] = [ \
    #                             fit_dict['peak']['value'], \
    #                             fit_dict['shape']['majoraxis']['value'], \
    #                             fit_dict['shape']['minoraxis']['value']]
    #                         stats_dict['fit_loc_chan_'+str(i)] = fit_dict['spectrum']['channel']
    #                         stats_dict['fit_loc_freq_'+str(i)] = \
    #                             fit_dict['spectrum']['frequency']['m0']['value']
    #                         stats_dict['fit_pix_'+str(i)] = \
    #                             fit_dict['pixelcoords'].tolist()
    #                     except KeyError:
    #                         stats_dict['fit_'+str(i)] = [1.0, 1.0, 1.0]
    #                         stats_dict['fit_loc_chan_'+str(i)] = 1.0
    #                         stats_dict['fit_loc_freq_'+str(i)] = 1.0
    #                         stats_dict['fit_pix_'+str(i)] = [1.0, 1.0]
    #                     i += 1
    #             if '.model' in imagename:
    #                 fit_region = fit_region
    #             if '.model' not in imagename and '.pb' not in imagename and '.psf' not in imagename:
    #                 # WARN: If max value channel is 0, tool fits all channels
    #                 fit_region = fit_region + ', range=[%schan,%schan]' \
    #                     % (stats_dict['max_val_pos'][3], \
    #                     stats_dict['max_val_pos'][3])
    #         if '.psf' in imagename and '_cube' in imagename:
    #             stats_dict['regn_sum'] = self._myia.statistics( \
    #                 region=fit_regions[1])['sum'][0]
    #         else:
    #             stats_dict['regn_sum'] = self._myia.statistics( \
    #                 region=fit_region)['sum'][0]
    #         if ('image' in imagename and 'mosaic_cube_eph' not in imagename) or 'pb' in imagename or ('psf' in imagename and 'cube' not in imagename):
    #             try:
    #                 fit_dict = self._myia.fitcomponents( \
    #                     region=fit_region)['results']['component0']
    #                 stats_dict['fit'] = [fit_dict['peak']['value'], \
    #                     fit_dict['shape']['majoraxis']['value'], \
    #                     fit_dict['shape']['minoraxis']['value']]
    #                 stats_dict['fit_loc_chan'] = fit_dict['spectrum']['channel']
    #                 stats_dict['fit_loc_freq'] = fit_dict['spectrum']['frequency']['m0']['value']
    #                 stats_dict['fit_pix'] = fit_dict['pixelcoords'].tolist()
    #             except KeyError:
    #                 stats_dict['fit'] = [1.0, 1.0, 1.0]
    #                 stats_dict['fit_loc_chan'] = 1.0
    #                 stats_dict['fit_loc_freq'] = 1.0
    #                 stats_dict['fit_pix'] = [1.0, 1.0]

    #     # stats returned for .image(.tt0)
    #     if 'image' in imagename:
    #         commonbeam = self._myia.commonbeam()
    #         stats_dict['com_bmin'] = commonbeam['minor']['value']
    #         stats_dict['com_bmaj'] = commonbeam['major']['value']
    #         stats_dict['com_pa'] = commonbeam['pa']['value']
    #         if 'cube' in imagename:
    #             stats_dict['rms_per_chan'] = \
    #                 self._myia.statistics(axes=[0,1])['rms'].tolist()
    #             stats_dict['profile'] = self.cube_profile_fit( \
    #                 image, max_loc, stats_dict['nchan'])
    #         ### Commneted out as per field rms is not yet tested (TT)
    #         if 'mosaic' in imagename and field_regions != None:
    #             stats_dict['rms_per_field'] = []
    #             for region in field_regions:
    #                 stats_dict['rms_per_field'].append( \
    #                     self._myia.statistics(region=region)['rms'][0])

    #     # stats returned if not .pb(.tt0), .sumwt(.tt0), or .mask
    #     # if 'pb' not in image and 'sumwt' not in image and not image.endswith('.mask'):
    #     stats_dict['im_sum'] = statistics['sum'][0]

    #     if image.endswith('.mask'):
    #         stats_dict['mask_pix'] = numpy.count_nonzero(chunk)
    #         stats_dict['mask_regns'] = scipy.ndimage.label(chunk)[1]
    #         stats_dict['mask'] = ~numpy.array(chunk, dtype=bool)

    #     if 'pb' in imagename:
    #         pb_mask_02 = chunk>0.2
    #         pb_mask_05 = chunk>0.5
    #         if 'cube' in image:
    #             pb_02_list = []
    #             pb_05_list = []
    #             i = 0
    #             for chan in chunk:
    #                 pb_02_list.append(numpy.count_nonzero(chan*pb_mask_02[i]))
    #                 pb_05_list.append(numpy.count_nonzero(chan*pb_mask_05[i]))
    #                 i += 1
    #             stats_dict['npts_0.2'] = pb_02_list
    #             stats_dict['npts_0.5'] = pb_05_list
    #         else:
    #             stats_dict['npts_0.2'] = numpy.count_nonzero(pb_mask_02)
    #             stats_dict['npts_0.5'] = numpy.count_nonzero(pb_mask_05)
    #         if 'mosaic' in imagename:
    #             stats_dict['pb_mask_0.2'] = pb_mask_02
    #             stats_dict['pb_mask_0.5'] = pb_mask_05

    #     if 'model' in imagename or image.endswith('.alpha'):
    #         stats_dict['mask_non0'] = numpy.count_nonzero(chunk*masks)

    #     if 'weight' in imagename:
    #         if 'cube' in imagename:
    #             wt_02_list = []
    #             wt_05_list = []
    #             i = 0
    #             for chan in chunk:
    #                 wt_02_list.append(numpy.count_nonzero(chan*masks[0][i]))
    #                 wt_05_list.append(numpy.count_nonzero(chan*masks[1][i]))
    #                 i += 1
    #             stats_dict['npts_0.2'] = wt_02_list
    #             stats_dict['npts_0.5'] = wt_05_list
    #         else:
    #             stats_dict['npts_0.2'] = numpy.count_nonzero(chunk*masks[0])
    #             stats_dict['npts_0.5'] = numpy.count_nonzero(chunk*masks[1])

    #     self._myia.close()

    #     return stats_dict

    # #move to base class for all stakeholder tests?
    # def image_list(self, image, mode):
    #     """ function used to return expected imaging output files """
    #     standard = [image+'.psf', image+'.residual', image+'.image', \
    #         image+'.image.pbcor', image+'.mask', image+'.pb', image+'.model', \
    #         image+'.sumwt']
    #     mosaic = [image+'.weight']
    #     mtmfs = [image+'.alpha', image+'.alpha.error', image+'.alpha.pbcor', \
    #        image+'.psf.tt0', image+'.psf.tt1', image+'.psf.tt2', \
    #        image+'.residual.tt0', image+'.residual.tt1', image+'.image.tt0',\
    #        image+'.image.tt1', image+'.image.tt0.pbcor', image+'.image.tt1.pbcor', \
    #        image+'.mask', image+'.pb.tt0', image+'.model.tt0', image+'.model.tt1', \
    #        image+'.sumwt.tt0', image+'.sumwt.tt1', image+'.sumwt.tt2']
    #     mos_mtmfs = [image+'.weight.tt0', image+'.weight.tt1', image+'.weight.tt2']

    #     if mode == 'standard':
    #         img_list = standard
    #     if mode == 'mosaic':
    #         img_list = standard+mosaic
    #     if mode == 'mtmfs':
    #         img_list = mtmfs
    #     if mode == 'mos_mtmfs':
    #         img_list = mtmfs+mos_mtmfs

    #     return img_list

    # #move to base class for all stakeholder tests?
    # # Also replace imview with matplotlib plotting or other tools
    # def mom8_creator(self, image, range_list=[]):
    #     """ function that takes and image and turns it into a .png for
    #         weblog
    #     """
    #     immoments(imagename = image, moments = 8, outfile = image+'.moment8')
    #     #plottestutils.plot_image(imagename = image, imtype = 'moment8', trim = True)
    #     plotutils.plot_image(imname = image+'.moment8', imtype='', trim=True,  pixrange=range_list)
 
    #     #imview(raster={'file': image+'.moment8', 'range': range_list}, \
    #     #    out = {'file': image+'.moment8.png'})
    #     #subprocess.call('mogrify -trim '+image+'.moment8.png', shell=True)

    # #move to base class for all stakeholder tests?
    # def cube_profile_fit(self, image, max_loc, nchan):
    #     """ function that will retrieve a profile for cubes at the max position
    #         and create a png showing the profile plot; must be called with
    #         image already opened
    #     """
    #     pyplot.clf()
    #     box = str(max_loc[0])+','+str(max_loc[1])+','+str(max_loc[0])+','+str(max_loc[1])
    #     profile = self._myia.fitprofile(box=box)['gs']['amp'][0][0][0][0][0]
    #     X = self._myia.getchunk(blc=max_loc, trc=max_loc, axes=[0,1])[0][0][0]
    #     pyplot.title('Frequency Profile at Max Value Position')
    #     pyplot.xlabel('Channel Number')
    #     pyplot.xlim(0,(nchan+1))
    #     pyplot.ylabel('Amplitude (Jy/Beam)')
    #     pyplot.plot(X)
    #     pyplot.savefig(image+'.profile.png')
    #     pyplot.clf()

    #     return profile

    # #move to base class for all stakeholder tests?
    # def filter_report(self, report, showonlyfail=True):
    #     """ function to filter the test report, the input report is expected to be a string with the newline code """
    #     ret = ''
    #     if showonlyfail:
    #         filter='Fail'
    #     else:
    #         filter='Pass'

    #     if report!='':
    #         testItems = report.split('\n')
    #         retitems=[]
    #         for testitem in testItems:
    #             if '[ check_ims ]' in testitem or '[ check_pixmask ]' in testitem or '[ check_val ]' in testitem:
    #                 if '( '+filter in testitem:
    #                     retitems.append(testitem)
    #         nfail = len(retitems)
    #         msg = str(nfail)+' individual test failure(s) '
    #         ret = '\n' + '\n'.join(retitems)
    #         ret += '\n' + msg
    #     return ret


    # #move to base class for all stakeholder tests?
    # def save_dict_to_file(self, topkey, indict, outfilename, appendversion=True, outformat='JSON'):
    #     """ function that will save input Python dictionaries to a JSON file (default)
    #         or pickle file. topkey will be added as a top key for output (nested) dictionary
    #         and indict is stored under the key.
    #         Create a separate file with outfilename if appendversion=True casa version (based on
    #         casatasks version) will be appended to the output file name.
    #     """
    #     try:
    #         import casatasks as __casatasks
    #         casaversion = __casatasks.version_string()
    #         del __casatasks
    #     except:
    #         casaversion = ''

    #     if casaversion !='':
    #         casaversion = '_' + casaversion
    #     if type(indict) != dict:
    #         print("indict is not a dict. Saved file may not be in correct format")
    #     nestedDict={}
    #     nestedDict[topkey]=indict
    #     print("Saving %s dictionaries", len(indict))
    #     if outformat == 'pickle':
    #         # writing to pickle: note if writing this way (without protocol=2)
    #         # in casa6 and read in casa5 it will fail
    #         with open(outfilename+casaversion+'.pickle', 'wb') as outf:
    #             pickle.dump(nestedDict, outf)
    #     elif outformat== 'JSON':
    #         with open(outfilename+casaversion+'.json', 'w') as outf:
    #             json.dump(nestedDict, outf)
    #     else:
    #         print("no saving with format:", outformat)

    # #move to base class for all stakeholder tests?
    # def modify_dict(self, output=None, testname=None, parallel=None):
    #     ''' Modified test_dict constructed by casatestutils add_to_dict to include only
    #         the task commands executed and also add self.parallel value to the dictionary.
    #         The cube imaging cases usually have if-else conditional based on parallel mode is on or not
    #         to trigger different set of tclean commands.
    #         Assumption: self.parallel is used to trigger different tclean commands at iter1 step.
    #         For self.parallel=True, iter1 has two tclean commands (2nd and 3rd tclean commands within
    #         each relevante test(cube) and so in test_dict['taskcall'], 1st(iter0) and 2nd and 3rd commands
    #         are the ones acutually executed and should remove 4th (self.parallel=False) case.
    #     '''
    #     if testname in output:
    #         if 'taskcall' in output[testname] and len(output[testname]['taskcall'])==3:
    #             if parallel:
    #                 # 0,1,2th in the list are used pop last one
    #                 output[testname]['taskcall'].pop()
    #             else:
    #                 output[testname]['taskcall'].pop(1)
    #                 #output[testname]['taskcall'].pop(1)
    #         output[testname]['self.parallel']=parallel

    # #move to base class for all stakeholder tests?
    # def remove_prefix(self,string, prefix):
    #     ''' Remove a specified prefix string from string '''
    #     return string[string.startswith(prefix) and len(prefix):]

    # def extract_field_centers(self, vislist,scanlist):
    #     """
    #     Extract field centers of multi-pointing data (accept multiple MSs in a list)
    #     It will combine the field centers found in each MS and the directions are check
    #     for duplication so that only unique directions are returned.   

    #     Returns a list containing direction strings
    #     """

    #     field_dir_list = []
    #     for index, vis in enumerate(vislist):
    #         self._myms.open(vis)
    #         self._myms.msselect({'scan':scanlist[index]})
    #         fieldids = numpy.unique(self._myms.getdata(['field_id'])['field_id'])
    #         #print(f"{vis}:{len(fieldids)}")
    #         #print(fieldids)
    #         for fld in fieldids:
    #             mdir = self._myms.getfielddirmeas('PHASE_DIR', fld)
    #             dirstr = str(_qa.time(mdir['m0'], prec=9)[0]) + ',' + str(_qa.angle(mdir['m1'], prec=9)[0])
    #             if dirstr not in field_dir_list:
    #                 field_dir_list.append(dirstr)
    #         self._myms.close()
    #         return field_dir_list
    
    # def generate_region_strings(self, direction_str_list, region_type='circle', size=None, pa=0.0):
    #     """
    #     Generate region strings for the field centers extracted from the MSs.
    #     The type can be 'circle' or 'ellipse' and size is the radius or axes of the region.
    #     size : list of strings with units indicating a radius for circle or major and minor 
    #     axes for ellipse  
    #     pa : position anble for ellipse in degrees (default = 0.0 deg)
    #     Returns a list of region strings.
    #     """
    #     region_strings = []
    #     for dir_str in direction_str_list:
    #         if region_type == 'circle':
    #             if isinstance(size, list):
    #                 size = size[0]
    #             if not isinstance(size, str):
    #                 raise ValueError("For type 'circle', size should be a string with units (e.g., '0.5arcsec').")
    #             region_strings.append(f'circle[[{dir_str}], {size}]')
    #         elif region_type == 'ellipse':
    #             if len(size) != 2:
    #                 raise ValueError("For type 'ellipse', size should be a list of two values [major, minor].")
    #             region_strings.append(f'ellipse[[{dir_str}], [{size[0]}, {size[1]}], {pa}]')
    #         else:
    #             raise ValueError("Unsupported region type. Use 'circle' or 'ellipse'.")
    #     return region_strings

# TESTS
##############################################
test_dict = {}
class Test_manyEBsMosaicCube(test_tclean_base):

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
 
            

        vislist = [ '../data/2017.1.00271.S_' + x for x in self.mslist['2017.1.00271.S']] 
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
        # .image report (test_mosaic_cube)
        #### for now just full image stats only
        # determine the field_regions 
        # FWHM of primary beam based Alma => 89.93555060610981arcsec
        field_dir_list = astu.extract_field_centers(vislist, scanlist)
        extracted_field_regions = astu.generate_region_strings(direction_str_list=field_dir_list, 
                                                               region_type='circle', size='44.96arcsec')
        print('extracterd_field_regions=', extracted_field_regions)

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

        # report combination (test_mosaic_mfs)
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

# End of test_manyEBsMosaicCube
#-------------------------------------------------#

def suite():
#    return [Test_standard, Test_mosaic]
    return [Test_manyEBsMosaicCube]

# Main #
if __name__ == '__main__':
    unittest.main()
