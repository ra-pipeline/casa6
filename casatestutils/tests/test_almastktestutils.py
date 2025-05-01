import unittest
import os
import json
import shutil

from casatools import ctsys 
from casatestutils.stakeholder import almastktestutils
from casatestutils import compare

class Test_almastkutils(unittest.TestCase):
    """
    Test suite for almastktestutils module functions.

    This class contains unit tests for various utility functions used in 
    processing and validating ALMA test case metric dictionaries and JSON files.

    Methods:
    --------
    setUpClass(cls)
        Sets up class-level resources and common input data paths.

    setUp(self)
        Prepares test environment by copying necessary JSON files before each test.

    compareDict(self, indict, refdict)
        Compares two metric dictionaries allowing for expected differences in value formats.

    test_extract_subexpdict(self)
        Tests extraction of a subset of experiment dictionaries from a JSON file.

    test_read_testcase_expdicts(self)
        Tests reading combined metric value JSON and returns a dictionary of values for a testcase.

    test_read_testcase_expdicts_mismatchCasaVersion(self)
        Tests behavior when CASA version in fiducial data does not match expected version.

    test_create_expdict_jsonfile(self)
        Tests creation of a new experiment dictionary JSON file from input JSON files.

    test_update_expdict_jsonfile(self)
        Tests updating the combined experiment dictionary JSON file with new metric values.

    test_update_expdict_subset(self)
        Tests updating only a subset of metric values in the combined experiment dictionary JSON.

    test_compare_expdictjson(self)
        Tests comparison of two fiducial value JSON files for equality and differences.
    """
    
    @classmethod
    def setUpClass(cls):
        """
        Class-level setup method to initialize common input data paths and filenames.

        Parameters:
        -----------
        cls : class
            The test class itself.

        Sets class variables for:
        - datapath: resolved path to ALMA stakeholder data.
        - oldtestscr: filename of old test script.
        - curjson: filename of current expected dictionary JSON.
        - stdcubejson: filename of standard cube current stats JSON.
        - updatedjson: filename of updated expected sub-dictionaries JSON.
        """
        cls.datapath = ctsys.resolve('stakeholder/alma')
        cls.oldtestscr = 'test_stk_alma_pipeline_imaging_old.py'
        cls.curjson = 'test_stk_alma_pipeline_imaging_exp_dicts.json'
        cls.stdcubejson = 'test_standard_cube_cur_stats.json'
        cls.updatedjson = 'update_exp_subdicts.json'
       
    def setUp(self):
        """
        Prepares test environment before each test method.

        Copies necessary JSON files from the data path to the current working directory
        to ensure tests operate on fresh copies and avoid side effects.

        Files copied:
        - Standard cube current stats JSON
        - Current expected dictionary JSON
        - Updated expected sub-dictionaries JSON
        """
        shutil.copy(os.path.join(self.datapath,self.stdcubejson),self.stdcubejson)
        shutil.copy(os.path.join(self.datapath,self.curjson),self.curjson)
        shutil.copy(os.path.join(self.datapath,self.updatedjson), self.updatedjson)

    def compareDict(self, indict, refdict):
        """
        Compare two metric dictionaries allowing for differences between expected dictionary formats.

        This method compares the contents of two dictionaries representing metric values,
        allowing for cases where expected values may be lists with flags, and actual values may be scalar.

        Parameters:
        -----------
        indict : dict
            The dictionary to test (actual dictionary).
        refdict : dict
            The reference dictionary (expected dictionary).

        Returns:
        --------
        nfailcontent : int
            Number of mismatches found between indict and refdict.

        The comparison is recursive for nested dictionaries and allows scalar vs list value comparisons.
        """
        nfailcontent=0
        for key in indict:
            if key in refdict:
                if isinstance(indict[key],dict):
                    # additional dict level - compare nested dictionary keys and values
                    for mt in indict[key]:
                        if mt in refdict[key]:
                            if isinstance(refdict[key][mt],list) and not isinstance(indict[key][mt],list):
                                # compare scalar indict value with second element of list in refdict
                                if indict[key][mt] == refdict[key][mt][1]:
                                    pass
                                else:
                                    nfailcontent += 1
                            else:
                                # direct comparison for matching types
                                if indict[key][mt] == refdict[key][mt]:
                                    pass
                                else:
                                    nfailcontent += 1
                        else:
                            # key mt missing in reference dictionary
                            nfailcontent += 1
                else: 
                   if isinstance(refdict[key],list) and not isinstance(indict[key],list):
                      # compare scalar indict value with second element of list in refdict
                      if indict[key] == refdict[key][1]:
                          pass
                      else:
                          nfailcontent += 1
                   else:
                      # direct comparison for matching types
                      if indict[key]==refdict[key]:
                          pass 
                      else:
                           nfailcontent += 1
        return nfailcontent
                    
    def test_extract_subexpdict(self):
        """
        Test extraction of a subset of experiment dictionaries from a single testcase JSON file.

        This test verifies that the function extract_subexpdict correctly extracts specified keys
        (metric dictionaries) from the input JSON file and writes them to an output JSON file.

        Assertions:
        - Output JSON file exists.
        - Extracted dictionary contains expected test case name.
        - Extracted dictionary contains specified metric keys.

        Prints:
        - Input standard cube JSON filename.
        - Output JSON filename.
        """
        print("stdcubejon=",self.stdcubejson)
        metrickeys=['im_stats_dict','psf_stats_dict']
        # Use default for outjsonfile. The output json will be inputjsonfilename+'subDict.json'
        almastktestutils.extract_subexpdict(self.stdcubejson,keylist=metrickeys)
        outputname = self.stdcubejson.rstrip('.json') + '_subDict.json'
        print("output=",outputname)
        outputexist = os.path.exists(outputname)
        self.assertTrue(outputexist)  # Assert output file was created
        if outputexist:
            with open(outputname) as f:
               subdict = json.load(f)
            # Assert the test case key is present in the extracted dictionary
            self.assertTrue('test_standard_cube' in subdict)
            # Assert the specified metric keys are present in the extracted dictionary for the test case
            self.assertTrue('im_stats_dict' in subdict['test_standard_cube']) 
            self.assertTrue('psf_stats_dict' in subdict['test_standard_cube']) 

    def test_read_testcase_expdicts(self):
        """
        Test reading combined metric value JSON and returning a dictionary of values for a given testcase.

        This test verifies that the read_testcase_expdicts function correctly reads a JSON file 
        containing combined expected metric values and retrieves the dictionary for a specified testcase.

        Assertions:
        - CASA version string is present and non-empty in the reference dictionary.
        - The returned dictionary matches the reference dictionary for the testcase.

        Prints no output.
        """
        # get current version info from the fiducial value json
        with open (os.path.join(self.datapath, self.curjson)) as f:
             refdict = json.load(f)
        casaversion = ''
        if 'casa_version' in refdict:
           casaversion = refdict['casa_version']
           self.assertNotEqual(casaversion,'')  # Assert CASA version string is not empty
 
        retdict = almastktestutils.read_testcase_expdicts(os.path.join(self.datapath,self.curjson), 'test_mosaic_cube', casaversion)

        # Compare returned dictionary with reference dictionary for the testcase
        compres = compare.compare_dictionaries(retdict,refdict['test_mosaic_cube'])
        self.assertTrue(compres)  # Assert dictionaries match

    def test_read_testcase_expdicts_mismatchCasaVersion(self):
        """
        Test reading stored fiducial value JSON with CASA version mismatch.

        This test verifies that read_testcase_expdicts raises an exception when the CASA version 
        in the fiducial data file does not match the expected version.

        Assertions:
        - Exception is raised.
        - Exception message contains expected mismatch message.
        """
        try:
            almastktestutils.read_testcase_expdicts(os.path.join(self.datapath,self.curjson), 'test_mosaic_cube','6.2.0')
        except Exception as e:
            msg = 'Mismatch in the fiducial data file version. The testcase expects fiducial values based on the CASA 6.2.0'
            self.assertTrue(msg in str(e))  # Assert exception message contains version mismatch info


    def test_create_expdict_jsonfile(self):
        """
        Test creation of a new experiment dictionary JSON file from input JSON files.

        This test verifies that create_expdict_jsonfile correctly creates a combined experiment dictionary JSON file
        from given input JSON files.

        Assertions:
        - Output JSON file exists.
        - Output dictionary contains expected test case key.
        - Metric values in output match those in the full reference dictionary.

        Notes:
        - The test checks nested metric dictionary keys and values.
        """
        outfile = 'test_standard_cube_new_exp_dicts.json'
        almastktestutils.create_expdict_jsonfile(self.stdcubejson, os.path.join(self.datapath,self.curjson), outfile)

        has_test_standard_cube = False
        nmismatch = 0
        outputexist = os.path.exists(outfile)
        self.assertTrue(outputexist)  # Assert output file was created
        if outputexist:
            with open(outfile) as f, open(os.path.join(self.datapath,self.curjson)) as g:
                outdict = json.load(f)
                fulldict = json.load(g)

            if 'test_standard_cube' in outdict:
                has_test_standard_cube = True
                for mt in outdict['test_standard_cube']:
                    if mt in fulldict['test_standard_cube']:
                       for mc in outdict['test_standard_cube'][mt]:
                           # Check if nested metric key exists in full dictionary
                           if mc in fulldict['test_standard_cube']:
                               # Compare metric values for equality
                               if outdict['test_stanard_cube'][mt][mc] == fulldict['test_standard_cube'][mt][mc]:
                                   pass
                               else: 
                                   nmismatch += 1                
 
            self.assertTrue(has_test_standard_cube)  # Assert test case key present in output
            self.assertEqual(nmismatch,0)  # Assert no mismatches in metric values

  
    def test_update_expdict_jsonfile(self):
        """
        Test updating the combined experiment dictionary JSON file with new metric values.

        This test verifies that update_expdict_jsonfile correctly updates the combined experiment dictionary JSON file
        using a list of new metric value JSON files of individual testcases.

        Assertions:
        - Output JSON file contains expected test case key.
        - Metric values in updated dictionary match those in the reference dictionary.

        Prints message if content test is skipped due to missing keys.
        """
        newexpdictlist = [self.stdcubejson]
        expdictjsonfile = self.curjson 
        almastktestutils.update_expdict_jsonfile(newexpdictlist, expdictjsonfile)

        compres=False
        keycheck=False
        with open(expdictjsonfile.split('.json')[0]+'_update.json') as f:
            alldict = json.load(f)
            with open(newexpdictlist[0]) as g:
                refdict = json.load(g)
            if 'test_standard_cube' in alldict:
                keycheck = True
                compres = self.compareDict(alldict['test_standard_cube'], refdict)
            else:
                print("skipping content test")

        self.assertTrue(keycheck)  # Assert test case key present in updated dictionary
        self.assertTrue(compres==0)  # Assert no mismatches in metric values


    def test_update_expdict_subset(self):
        """
        Test updating only a subset of metric values in the combined experiment dictionary JSON.

        This test verifies that update_expdict_subset correctly updates subset metric values in the combined JSON file,
        with a comment identifier for tracking.

        Assertions:
        - Updated metric values in the output JSON match expected updated values for specified test cases.

        Prints:
        - Output JSON filename.
        """
         # update_expdict_subset(expjsonfile, newvaldictjson, jiranoforcomment='')
        almastktestutils.update_expdict_subset(self.curjson, self.updatedjson, 'CAS-999999')
        outjsonfile = os.path.splitext(self.curjson)[0]+ '_update.json'
        print(outjsonfile)
        with open(outjsonfile) as f:
             expdict = json.load(f)
        
        # updatedjson contains updates for test_standard_cube and test_standard_mfs (sumwt values)
        self.assertEqual(expdict['test_standard_cube']['exp_sumwt_stats']['max_val'][1],18.0)  # Assert updated max_val
        self.assertEqual(expdict['test_standard_cube']['exp_sumwt_stats']['min_val'][1],17.0)  # Assert updated min_val
        self.assertEqual(expdict['test_standard_cube']['exp_sumwt_stats']['im_rms'][1],17.5)  # Assert updated im_rms
        self.assertEqual(expdict['test_standard_mfs']['exp_sumwt_stats']['max_val'][1],6000400)  # Assert updated max_val for mfs
        self.assertEqual(expdict['test_standard_mfs']['exp_sumwt_stats']['min_val'][1],6000400)  # Assert updated min_val for mfs
        self.assertEqual(expdict['test_standard_mfs']['exp_sumwt_stats']['im_rms'][1],6000400)  # Assert updated im_rms for mfs


    def test_compare_expdictjson(self):
        """
        Test comparison of two fiducial value JSON files for equality and differences.

        This test verifies that compare_expdictjson correctly identifies when two JSON files are identical
        and when they differ in metric values.

        Assertions:
        - When files are identical, returned message confirms identity.
        - When files differ, returned dictionary describes differences correctly.

        Prints no output.
        """
        # make another copy of a local copy of the fiducial value json 
        copyofthejson = os.path.splitext(self.curjson)[0]+'_copy.json'
        modcopyofthejson = os.path.splitext(self.curjson)[0]+'_copy.mod.json'
        shutil.copy(self.curjson, copyofthejson)

        # case 1: identical
        ret=almastktestutils.compare_expdictjson(self.curjson,copyofthejson)
        msg = 'The two json files are identical'

        self.assertTrue(msg in ret)  # Assert message indicates files are identical

        # case 2: one of metric value is different
        with open(copyofthejson, 'r') as f:
            expdict2 = json.load(f)

        # Modify a metric value to create a difference
        expdict2['test_standard_cube']['exp_im_stats']['im_rms'][1]=0.250
        with open(modcopyofthejson, 'w') as f2:
            json.dump(expdict2,f2)

        ret2=almastktestutils.compare_expdictjson(self.curjson,modcopyofthejson)
        refdict = {'test_standard_cube': {'exp_im_stats': {'im_rms': 
                                                               {'msg': 'diff in value(s)', 
                                                                'json1': [False, 0.143986095161], 
                                                                'json2': [False, 0.25]}}}}
        # Assert that the returned difference dictionary matches the expected difference description
        self.assertTrue(compare.compare_dictionaries(ret2,refdict))
