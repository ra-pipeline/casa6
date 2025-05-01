"""almastktestutils - utility module to be used for the maintenance of 
   test_stk_alma_pipeline_imaging.py
   
   extract_expdict: extract the fiducial metrics stored with tests in the old format
                    of test_stk_alma_pipeline_imaging.py

"""
import ast
import copy
import json
import os
import sys
import shutil


def extract_expdict(testlist=None, testsrcpath=None):
    """
    Extract fiducial metric dictionaries from old test_stk_alma_pipeline_imaging.py and save them to JSON files.

    Reads the specified test file, finds the specified test functions, and extracts the 'exp_' metric
    dictionaries for each test, saving them as JSON files named <testname>_exp_dicts.json.

    Parameters
    ----------
    testlist : list[str] or None
        List of test function names to extract metrics from. If None or empty, all test_ functions are scanned.
    testsrcpath : str
        Path to the directory containing test_stk_alma_pipeline_imaging.py.

    Returns
    -------
    None

    Notes
    -----
    The function assumes the old test file stores expected metrics in variables named like exp_im_stats, etc.
    The output files are written to the current working directory.
    """
    if testlist is None:
        testlist = []
    if not os.path.exists(testsrcpath):
        raise IOError("{} not found".format(testsrcpath))

    if not testsrcpath.endswith('/'):
        testsrcpath += '/'
    oldstktestfile = testsrcpath + "test_stk_alma_pipeline_imaging.py"
    print("testcode =", oldstktestfile)
    # If no testlist provided, scan all test_ functions in the test class
    if type(testlist) == list() and len(testlist) == 0:
        print("Scan all tests in {}".format(oldstktestfile))
        sys.path.append(testsrcpath)
        from src.test_stk_alma_pipeline_imaging import Test_standard
        testlist.extend([testname for testname in dir(Test_standard) if testname.startswith('test_') is True])
    for testname in testlist:
        print("Processing {}.... ".format(testname))

        outfile = testname + '_exp_dicts.json'
        # srcdir='/export/home/murasame/casa/casa6/'
        # testdir='casatests/stakeholder/'
        # abspath = srcdir+testdir

        with open(oldstktestfile) as f:
            # Flags and string accumulators for each exp_ dictionary
            readDict = False
            exp_im_stats_str = ""
            exp_im_stats_str_end = False
            exp_mask_stats_str = ""
            exp_mask_stats_str_end = False
            exp_pb_stats_str = ""
            exp_pb_stats_str_end = False
            exp_psf_stats_str = ""
            exp_psf_stats_str_end = False
            exp_model_stats_str = ""
            exp_model_stats_str_end = False
            exp_resid_stats_str = ""
            exp_resid_stats_str_end = False
            exp_sumwt_stats_str = ""
            exp_sumwt_stats_str_end = False
            exp_wt_stats_str = ""
            exp_wt_stats_str_end = False
            exp_bmin_dict_str = ""
            exp_bmaj_dict_str = ""
            exp_pa_dict_str = ""
            exp_im1_stats_str = ""
            exp_im1_stats_str_end = False
            exp_model1_stats_str = ""
            exp_model1_stats_str_end = False
            exp_resid1_stats_str = ""
            exp_resid1_stats_str_end = False
            exp_sumwt1_stats_str = ""
            exp_sumwt1_stats_str_end = False

            for ln in f:
                # Skip comment lines
                if ln.lstrip().startswith("#"):
                    pass
                else:
                    # Find the start of the test function
                    if "def " + testname + "(" in ln:
                        print("test {} found!".format(testname))
                        readDict = True
                    # End reading when the next test function is found
                    elif 'def test_' in ln and readDict:
                        print("Finish reading {}".format(testname))
                        break

                    # Read each exp_ dictionary here (stop reading when detect "}")
                    if readDict:
                        # Each block below accumulates the dictionary string for a particular exp_ dictionary.
                        # Assumes the dictionary is defined with curly braces and possibly spans multiple lines.
                        if not len(exp_im_stats_str) and "exp_im_stats = {" in ln:
                            exp_im_stats_str = ln.lstrip("exp_im_stats = ").rstrip("\n")
                        elif len(exp_im_stats_str) and not exp_im_stats_str_end:
                            exp_im_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '').lstrip()
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_im_stats_str_end = True
                                print("Stop reading exp_im_stats")
                        elif not len(exp_mask_stats_str) and "exp_mask_stats = {" in ln:
                            exp_mask_stats_str = ln.lstrip("exp_mask_stats = ").rstrip("\n")
                        elif len(exp_mask_stats_str) and not exp_mask_stats_str_end:
                            exp_mask_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_mask_stats_str_end = True
                                print("Stop reading exp_mask_stats")
                        elif not len(exp_pb_stats_str) and "exp_pb_stats = {" in ln:
                            exp_pb_stats_str = ln.lstrip("exp_pb_stats = ").rstrip("\n")
                        elif len(exp_pb_stats_str) and not exp_pb_stats_str_end:
                            exp_pb_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_pb_stats_str_end = True
                                print("Stop reading exp_pb_stats")
                        elif not len(exp_psf_stats_str) and "exp_psf_stats = {" in ln:
                            exp_psf_stats_str = ln.lstrip("exp_psf_stats = ").rstrip("\n")
                        elif len(exp_psf_stats_str) and not exp_psf_stats_str_end:
                            exp_psf_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_psf_stats_str_end = True
                                print("Stop reading exp_psf_stats")
                        elif not len(exp_model_stats_str) and "exp_model_stats = {" in ln:
                            exp_model_stats_str = ln.lstrip("exp_model_stats = ").rstrip("\n")
                        elif len(exp_model_stats_str) and not exp_model_stats_str_end:
                            exp_model_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_model_stats_str_end = True
                                print("Stop reading exp_model_stats")
                        elif not len(exp_resid_stats_str) and "exp_resid_stats = {" in ln:
                            exp_resid_stats_str = ln.lstrip("exp_resid_stats = ").rstrip("\n")
                        elif len(exp_resid_stats_str) and not exp_resid_stats_str_end:
                            exp_resid_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_resid_stats_str_end = True
                                print("Stop reading exp_resid_stats")
                        elif not len(exp_sumwt_stats_str) and "exp_sumwt_stats = {" in ln:
                            exp_sumwt_stats_str = ln.lstrip("exp_sumwt_stats = ").rstrip("\n")
                        elif len(exp_sumwt_stats_str) and not exp_sumwt_stats_str_end:
                            exp_sumwt_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_sumwt_stats_str_end = True
                                print("Stop reading exp_sumwt_stats")
                        elif not len(exp_wt_stats_str) and "exp_wt_stats = {" in ln:
                            exp_wt_stats_str = ln.lstrip("exp_wt_stats = ").rstrip("\n")
                        elif len(exp_wt_stats_str) and not exp_wt_stats_str_end:
                            exp_wt_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_wt_stats_str_end = True
                                print("Stop reading exp_wt_stats")
                        elif not len(exp_bmin_dict_str) and "exp_bmin_dict = {" in ln:
                            exp_bmin_dict_str = ln.lstrip("exp_bmin_dict = ").rstrip("\n")
                            # elif len(exp_bmin_dict_str) and not exp_bmin_dict_str_end:
                            #    exp_bmin_dict_str+=ln.rstrip("\n").rstrip(" ").replace("\\",'')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                print("Stop reading exp_bmin_dict")
                        elif not len(exp_bmaj_dict_str) and "exp_bmaj_dict = {" in ln:
                            exp_bmaj_dict_str = ln.lstrip("exp_bmaj_dict = ").rstrip("\n")
                            # elif len(exp_bmaj_dict_str) and not exp_bmaj_dict_str_end:
                            #    exp_bmaj_dict_str+=ln.rstrip("\n").rstrip(" ").replace("\\",'')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                print("Stop reading exp_bmaj_dict")
                        elif not len(exp_pa_dict_str) and "exp_pa_dict = {" in ln:
                            exp_pa_dict_str = ln.lstrip("exp_pa_dict = ").rstrip("\n")
                            # elif len(exp_pa_dict_str) and not exp_pa_dict_str_end:
                            #    exp_pa_dict_str+=ln.rstrip("\n").rstrip(" ").replace("\\",'')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                print("Stop reading exp_pa_dict")
                        elif not len(exp_im1_stats_str) and "exp_im1_stats = {" in ln:
                            exp_im1_stats_str = ln.lstrip("exp_im1_stats = ").rstrip("\n")
                        elif len(exp_im1_stats_str) and not exp_im1_stats_str_end:
                            exp_im1_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_im1_stats_str_end = True
                                print("Stop reading exp_im1_stats")
                        elif not len(exp_model1_stats_str) and "exp_model1_stats = {" in ln:
                            exp_model1_stats_str = ln.lstrip("exp_model1_stats = ").rstrip("\n")
                        elif len(exp_model1_stats_str) and not exp_model1_stats_str_end:
                            exp_model1_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_model1_stats_str_end = True
                                print("Stop reading exp_model1_stats")
                        elif not len(exp_resid1_stats_str) and "exp_resid1_stats = {" in ln:
                            exp_resid1_stats_str = ln.lstrip("exp_resid1_stats = ").rstrip("\n")
                        elif len(exp_resid1_stats_str) and not exp_resid1_stats_str_end:
                            exp_resid1_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_resid1_stats_str_end = True
                                print("Stop reading exp_resid1_stats")
                        elif not len(exp_sumwt1_stats_str) and "exp_sumwt1_stats = {" in ln:
                            exp_sumwt1_stats_str = ln.lstrip("exp_sumwt1_stats = ").rstrip("\n")
                        elif len(exp_sumwt1_stats_str) and not exp_sumwt1_stats_str_end:
                            exp_sumwt1_stats_str += ln.rstrip("\n").rstrip(" ").replace("\\", '')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_sumwt1_stats_str_end = True
                                print("Stop reading exp_sumwt1_stats")

            # if exp_im_stats_str_end and exp_mask_stats_str_end and exp_pb_stats_str_end:
            #    print("finish reading the test")
            #    readDict=False
            #    break

        # Build output dictionary with only the available exp_ dictionaries
        outdict = {'exp_im_stats': ast.literal_eval(exp_im_stats_str),
                   'exp_mask_stats': ast.literal_eval(exp_mask_stats_str),
                   'exp_pb_stats': ast.literal_eval(exp_pb_stats_str),
                   'exp_psf_stats': ast.literal_eval(exp_psf_stats_str),
                   'exp_model_stats': ast.literal_eval(exp_model_stats_str),
                   'exp_resid_stats': ast.literal_eval(exp_resid_stats_str),
                   'exp_sumwt_stats': ast.literal_eval(exp_sumwt_stats_str)}
        # Optionally add other dictionaries depending on test name
        if 'mosaic' in testname:
            outdict['exp_wt_stats'] = ast.literal_eval(exp_wt_stats_str)
        if 'cube' in testname and not ('eph' in testname):
            outdict['exp_bmin_dict'] = ast.literal_eval(exp_bmin_dict_str)
            outdict['exp_bmaj_dict'] = ast.literal_eval(exp_bmaj_dict_str)
            outdict['exp_pa_dict'] = ast.literal_eval(exp_pa_dict_str)
        if 'mtmfs' in testname:
            outdict['exp_im1_stats'] = ast.literal_eval(exp_im1_stats_str)
            outdict['exp_model1_stats'] = ast.literal_eval(exp_model1_stats_str)
            outdict['exp_resid1_stats'] = ast.literal_eval(exp_resid1_stats_str)
            outdict['exp_sumwt1_stats'] = ast.literal_eval(exp_sumwt1_stats_str)

        outdictwithTestname = {testname: outdict}
        with open(outfile, 'w') as outf:
            json.dump(outdictwithTestname, outf, indent=4)
        print("Extracted the fudicial value dictionaries is saved in a file, ", outfile)


def extract_subexpdict(jsonfile, keylist, outjsonfile=''):
    """
    Extract a subset of metric values from a JSON file for a single test case.

    This function reads a JSON file containing metric values for a test case, and writes a new JSON file
    containing only the specified metrics (by key) in the provided keylist.

    Parameters
    ----------
    jsonfile : str
        Path to the input JSON file for a single test case (saved by savematricdict=True).
    keylist : dict
        Dictionary mapping main metric keys (e.g., 'im_stats_dict') to a list of metric names to extract.
    outjsonfile : str, optional
        Output JSON file path for the extracted dictionary. If not specified, appends '_subDict.json' to input.

    Returns
    -------
    dict
        Dictionary containing only the specified subset of metrics, with the test case name as top-level key.

    Notes
    -----
    The input JSON is assumed to have a top-level key naming the test case, and subkeys for metric dictionaries.
    """
    outdict = {}
  
    if outjsonfile == '':
         outjsonfile = jsonfile.rstrip('.json') + '_subDict.json' 
    with open(jsonfile, 'r') as f:
        indict = json.load(f)
    topkeyfound = False
    # the top key should be test case name
    topkey = list(indict.keys())[0]
    if 'test' in topkey:
        topkeyfound=True
        outdict[topkey]={}
        for k in keylist:
            if k in indict[topkey]:
               outdict[topkey][k]={}
               for metrickey in keylist:
                   if metrickey in indict[topkey][k]:
                       outdict[topkey][k].update({metrickey:indict[topkey][k][metrickey]})
            else:
               print("{} not found in the input json".format(k)) 
    else:
        print('No testcase name in the top key. Cannot process the json file')
        return False
       
    if outdict != {}:
        with open(outjsonfile, 'w') as outf:
            json.dump(outdict, outf) 
            print("Saving the sub-dictionary to {}".format(outjsonfile))
    return outdict        

def create_expdict_jsonfile(inmetricsfile, templatemetrics, outmetricsfile):
    """
    Create fiducial metric dictionaries from current run metrics and template metrics.

    Reads the current metric JSON and a template (fiducial) JSON, and writes a new JSON file
    containing the expected metrics dictionary for the test, matching the structure of the template.

    Parameters
    ----------
    inmetricsfile : str
        Path to JSON file containing the current metrics for a test case.
    templatemetrics : str
        Path to JSON file containing the template (fiducial) metrics.
    outmetricsfile : str
        Output JSON file path for the generated expected metrics dictionary.

    Returns
    -------
    None

    Notes
    -----
    The function assumes the JSON files use the test case name as the top-level key.
    """
    infiles = [inmetricsfile, templatemetrics]
    for f in infiles:
        if not os.path.exists(f):
            raise Exception("%s is not found" % f)
    outDict = {}
    isbeaminfo = False
    with open(templatemetrics, 'r') as tmplf, open(inmetricsfile, 'r') as curf, open(outmetricsfile, 'w') as outf:
        tmplFidDict = json.load(tmplf)
        curDict = json.load(curf)
        testname = list(curDict.keys())[0]
        if 'test_' in testname:
            if testname in curDict:
                outDict[testname] = {}
                subOutDict = outDict[testname]
                for expkey in tmplFidDict[testname]:
                    print("Processing expkey=", expkey)
                    if expkey != 'comment' and expkey != 'comments':
                        curkey = expkey[4:]  # name of the dict in the current metrics
                        if not curkey.endswith("_dict"):
                            curkey += "_dict"
                        else:
                            isbeaminfo = True
                        print("Processing curkey=", curkey)
                        #print("isbeaminfo=", isbeaminfo)
                        if curkey in curDict[testname]:
                            subOutDict[expkey] = {}
                            if isbeaminfo:
                                subOutDict[expkey] = curDict[testname][curkey]
                            else:
                                # loop through each metric inside the particular exp_ dict
                                for metrickey in tmplFidDict[testname][expkey]:
                                    # check to see if the metric exist in the input (current) metric dict
                                    if metrickey in curDict[testname][curkey]:
                                        #print("expkey={}, metrickey={}, metricbool={}".format(expkey, metrickey,
                                        #                                                  tmplFidDict[testname][expkey][
                                        #                                                      metrickey][0]))
                                        subOutDict[expkey][metrickey] = [tmplFidDict[testname][expkey][metrickey][0],
                                                                     curDict[testname][curkey][metrickey]]
                                    else:  # metric does not exist in input cur metric dicts
                                        raise Exception(
                                            "Missing the metric key={} in {}. Check the input file".format(metrickey,
                                                                                                       inmetricsfile))
                        else:
                            if curkey == 'bmin_dict' or curkey == 'bmaj_dict' or curkey == 'pa_dict':
                                print("Missing key={} in {}. The input json is probably made from serial run"
                                  .format(curkey, inmetricsfile))
                            else:
                                raise Exception("Missing key={} in {}. Check the input file".format(curkey, inmetricsfile))

                json.dump(outDict, outf)
            else:
                raise Exception(
                    "{} does not contain test name {} as a top level key. Please modify the input file".format(
                        inmetricsfile, testname))
        else:
            raise Exception(
                "{} does not contain a test name in the top key. Please modify the input file".format(tmplFidDict))


def create_combined_expdict_jsonfile(jsonlist, outjson, casaversion):
    """
    Combine multiple exp_dict JSON files into a single file for ALMA stakeholder tests.

    Reads multiple JSON files, each containing metrics for a test case, and writes a single
    JSON file containing all test cases, with a top-level 'casa_version' key.

    Parameters
    ----------
    jsonlist : list[str]
        List of paths to JSON files to combine.
    outjson : str
        Path for the combined output JSON file.
    casaversion : str
        CASA version string to include in the output dictionary.

    Returns
    -------
    None

    Notes
    -----
    Each input JSON should have the test case name as the top-level key.
    """
    import copy
    outdict = {'casa_version': casaversion}
    with open(outjson, 'w') as outf:
        for jsonfile in jsonlist:
            try:
                with open(jsonfile, 'r') as inf:
                    testdict = json.load(inf)
                    if type(testdict) is dict:
                        testname = list(testdict.keys())[0]
                        if 'test_' in testname:
                            # check the version info of the test results
                            if 'casa_version' in testdict[testname]:
                                casaversionused = testdict['casa_version']
                                if casaversionused != casaversion:
                                    print('casa_version for {} is different from expected casaversion: {}'
                                          .format(casaversionused, casaversion))
                            else:
                                print("No casa_version info in the input dictionary. Skip the check.")
                            outdict[testname] = copy.deepcopy(testdict[testname])
            except RuntimeError:
                print("Errors in reading the input json file. Check the input")
        if outdict != {}:
            json.dump(outdict, outf)
        else:
            print("Error occured. No outfile is wriiten.")


def read_expdict_jsonfile(jsonfilename=None):
    """
    Read the JSON file containing the fiducial metrics parameter values for all tests.

    Parameters
    ----------
    jsonfilename : str
        Path to the JSON file to read.

    Returns
    -------
    dict
        Dictionary of all test case expected metrics.
    """
    try:
        with open(jsonfilename, 'r') as fexp:
            return json.load(fexp)
    except RuntimeError:
        print("Error occurred in reading the json file for fiducial values")


def read_testcase_expdicts(jsonfilename, testcasename, version):
    """
    Read the expected metrics dictionary for a specific test case and version from a JSON file.

    Parameters
    ----------
    jsonfilename : str
        Path to the JSON file containing all test expected metrics.
    testcasename : str
        Name of the test case to extract.
    version : str
        CASA version string to check against the version in the file.

    Returns
    -------
    dict
        Dictionary of expected metrics for the specified test case.

    Raises
    ------
    SystemError
        If the CASA version in the file does not match the requested version.
    Exception
        If the test case is not found in the file.
    """
    try:
        with open(jsonfilename, 'r') as fexp:
            alltestdicts = json.load(fexp)
            # check a CASA version that exp_dicts based on
            if version != '':
                if 'casa_version' in alltestdicts.keys():
                    if version != alltestdicts['casa_version']:
                        raise SystemError('Mismatch in the fiducial data file version. The testcase expects fiducial '
                                          'values based on the CASA {} '.format(version))
            if testcasename in alltestdicts:
                return alltestdicts[testcasename]
            else:
                raise Exception("key {} is not found in {} exp_dicts".format(testcasename, jsonfilename))
    except RuntimeError:
        print("Error occurred in reading the json file for fiducial values")


def update_expdict_jsonfile(newexpdictlist, jsonfilename):
    """
    Update the combined exp_dict JSON file with new metric values for specified test cases.

    Converts current metrics parameter values stored in per-test JSON files to the exp_dict JSON structure,
    updating only the specified test cases. The output will be a new JSON file named jsonfilename+"_update.json".

    Parameters
    ----------
    newexpdictlist : list[str]
        List of JSON files produced by running save_to_dict() inside each stakeholder testcase.
        Only the test cases in this list will be updated.
    jsonfilename : str
        Path to the current JSON file containing all the fiducial metrics values.

    Returns
    -------
    None

    Notes
    -----
    The function deep-copies the original dictionary and only updates the provided test cases.
    """
    import copy
    tmplFidDict = read_expdict_jsonfile(jsonfilename)
    newjsonfile = jsonfilename.split(".json")[0] + "_update.json"
    with open(newjsonfile, 'w') as outf:
        outDict = copy.deepcopy(tmplFidDict)
        isbeaminfo = False
        for inmetricsfile in newexpdictlist:  # read current values for each testscase
            with open(inmetricsfile, 'r') as curf:
                curDict = json.load(curf)
                testname = list(curDict.keys())[0]
                if 'test_' in testname:
                    if testname in tmplFidDict:
                        outDict[testname] = {}
                        subOutDict = outDict[testname]
                        for expkey in tmplFidDict[testname]:
                            print("Processing expkey=", expkey)
                            if expkey != 'comment' and expkey != 'comments':
                                curkey = expkey[4:]  # name of the dict in the current metrics
                                if not curkey.endswith("_dict"):
                                    curkey += "_dict"
                                else:
                                    isbeaminfo = True
                                print("Processing curkey=", curkey)
                                if curkey in curDict[testname]:
                                    subOutDict[expkey] = {}
                                    if isbeaminfo:
                                        subOutDict[expkey] = curDict[testname][curkey]
                                    else:
                                        # loop through each metric inside the particular exp_ dict
                                        for metrickey in tmplFidDict[testname][expkey]:
                                            # check to see if the metric exist in the input (current) metric dict
                                            if metrickey in curDict[testname][curkey]:
                                              #  print("expkey={}, metrickey={}, metricbool={}".format(expkey, metrickey,
                                              #                                                    tmplFidDict[testname][
                                              #                                                        expkey][
                                              #                                                        metrickey][0]))
                                                subOutDict[expkey][metrickey] = [
                                                    tmplFidDict[testname][expkey][metrickey][0],
                                                    curDict[testname][curkey][metrickey]]
                                            else:  # metric does not exist in input cur metric dicts
                                                raise Exception("Missing the metric key={} in {}. Check the input file".
                                                                format(metrickey, inmetricsfile))
                                else:
                                    if curkey == 'bmin_dict' or curkey == 'bmaj_dict' or curkey == 'pa_dict':
                                        print("Missing key={} in {}. The input json is probably made from serial run"
                                              .format(curkey, inmetricsfile))
                                    else:
                                        raise Exception(
                                            "Missing key={} in {}. Check the input file".format(curkey, inmetricsfile))
                        # end for-loop
                        json.dump(outDict, outf)
                    else:
                        raise Exception("{} does not contain test name {} as a top level key." +
                                        "Please modify the input file".format(inmetricsfile, testname))
                else:
                    raise Exception("{} does not contain a test name in the top key." +
                                    "Please modify the input file".format(tmplFidDict))


def update_expdict_subset(expjsonfile, newvaldictjson, jiranoforcomment=''):
    """
    Replace selected metric values in the combined expdicts JSON file with new values.

    The updated JSON file will be named with the input base file name plus "_update.json", and is saved
    in the current working directory. Optionally, a JIRA ticket number can be added to the comment field.

    Parameters
    ----------
    expjsonfile : str
        Path to the current combined expdicts JSON file (e.g. test_stk_alma_pipeline_imaging_exp_dicts.json).
        Note: a copy of the file will be made in the current working directory.
    newvaldictjson : str
        Path to JSON file containing metric values to be updated (should match the nested structure of expjsonfile).
    jiranoforcomment : str, optional
        JIRA ticket number or comment string to be inserted as 'comment' under the relevant testcase section.
        The names of updated metrics are also added to the comment.

    Returns
    -------
    bool
        True if all values were replaced successfully, False otherwise.

    Notes
    -----
    The function assumes both JSON files use the test case name as the top-level key, and that metric values
    are stored as lists (e.g., [T/F/tol, val]).
    """
    allreplaced = False
    basename = os.path.basename(expjsonfile) 
    expjsonname = basename.split('.json')[0]
    outjsonfile = expjsonname+'_update.json'
    shutil.copy(expjsonfile, outjsonfile)

    with open(outjsonfile, 'r') as f:
        outdict = json.load(f)
    with open(newvaldictjson, 'r') as newvf:
        valdict = json.load(newvf)
 
    testcases =  list(valdict.keys())
    for tc in testcases: 
        comment = 'Updated'
        if jiranoforcomment != '':
            comment += ' for '+jiranoforcomment
        comment +=': ' 
        if tc in outdict: # testcase name
            for k in valdict[tc]:
                expk = 'exp_'+k.rstrip('_dict')
                if expk in outdict[tc]:
                    comment += ' '+expk + ' ['
                    for mtk in valdict[tc][k]:
                        if mtk in outdict[tc][expk]:
                            # exp metrics should in a list (e.g. [T/F/tol, val]
                            if type(outdict[tc][expk][mtk])==list:
                                # Only change val part not comparison type (True/False/tol)
                                outdict[tc][expk][mtk][1]=valdict[tc][k][mtk]
                                comment += mtk+','
                                allreplaced = True
                            else:
                                print("Expecting a list for the matric value ([T/F/tal, val]",format(mtk))
                                allreplaced = False
                        else:
                            print("{} is not found in the combined json. Skip this".format(mtk))
                            allreplaced = False 
                    comment = comment.rstrip(',') + ']'
                
                else:
                    print("{} is not found in the combined json. Skip this".format(expk))
                    #print("outdict[tc].keys()=", outdict[tc].keys())
                    allreplaced = False 
                    return False
            outdict[tc]['comment']=comment 
        else:
            print("The testcase {} not found in the combined json. Check the input".format(tc))
            return False 
   
    if allreplaced:
        print("Writing to the updated values in {}".format(outjsonfile))
        with open(outjsonfile, 'w+') as outf:
            json.dump(outdict,outf)
        return True
    else:
        return False
                
def compare_expdictjson(newjson, oldjson):
    """
    Compare two exp_dict JSON files and report differences.

    Used to check whether updating of exp_dicts JSON file is done properly.

    Parameters
    ----------
    newjson : str
        Path to the new exp_dict JSON file.
    oldjson : str
        Path to the old exp_dict JSON file.

    Returns
    -------
    str or dict
        "The two json files are identical" if no differences, or a dictionary describing the differences.

    Notes
    -----
    The comparison is recursive and reports differences at each key level, including value and threshold type.
    """
    with open(oldjson, 'r') as fold, open(newjson, 'r') as fnew:
        newdict = json.load(fnew)
        olddict = json.load(fold)

        if newdict == olddict:
            return "The two json files are identical"
        else:
            # level 0 (testcase level)
            newkey0list = list(newdict.keys())
            oldkey0list = list(olddict.keys())
            newonlykey0 = set(newkey0list).difference(oldkey0list)
            oldonlykey0 = set(oldkey0list).difference(newkey0list)
            commonkey0 = set(newkey0list).intersection(oldkey0list)
            finaldiffdict = {}
            for key0 in commonkey0:
                # do for each testcase, extract set of metrics  for each image type
                if isinstance(newdict[key0], dict) and isinstance(olddict[key0], dict):
                    newkey1list = list(newdict[key0].keys())
                    oldkey1list = list(olddict[key0].keys())
                    newonlykey1 = set(newkey1list).difference(oldkey1list)
                    oldonlykey1 = set(oldkey1list).difference(newkey1list)
                    commonkey1 = set(newkey1list).intersection(oldkey1list)
                    for key1 in commonkey1:
                        if key1!='comment':
                            newkey2list = list(newdict[key0][key1].keys())
                            oldkey2list = list(olddict[key0][key1].keys())
                            newonlykey2 = set(newkey2list).difference(oldkey2list)
                            oldonlykey2 = set(oldkey2list).difference(newkey2list)
                            commonkey2 = set(newkey2list).intersection(oldkey2list)
                            # Comparison of the values and test threshold type
                            diffkey2dict = {}
                            for key2 in commonkey2:  # a list containing [thres. type, []]
                                if isinstance(olddict[key0][key1][key2], list):
                                    if olddict[key0][key1][key2][1] != newdict[key0][key1][key2][1]:
                                        if key2 not in diffkey2dict:
                                            diffkey2dict[key2] = {}
                                        diffkey2dict[key2]['msg'] = 'diff in value(s)'
                                        diffkey2dict[key2]['json1'] = newdict[key0][key1][key2]
                                        diffkey2dict[key2]['json2'] = olddict[key0][key1][key2]
                                    if olddict[key0][key1][key2][0] != newdict[key0][key1][key2][0]:
                                        if 'msg' in diffkey2dict[key2]:
                                            diffkey2dict[key2]['msg'] += ' and threshold type'
                                        else:
                                            diffkey2dict[key2]['msg'] = 'diff in threshold type'
                                            diffkey2dict[key2]['json1'] = newdict[key0][key1][key2][0]
                                            diffkey2dict[key2]['json2'] = olddict[key0][key1][key2][0]
                                else:
                                    # non metric values (possibly comments or version info)
                                    if olddict[key0][key1][key2] != newdict[key0][key1][key2]:
                                        diffkey2dict[key2] = \
                                            'json1: {}, json2: {}'.format(newdict[key0][key1][key2],
                                                                          olddict[key0][key1][key2])

                            if diffkey2dict != dict():
                                if key0 not in finaldiffdict:
                                    finaldiffdict[key0] = {}
                                if key1 not in finaldiffdict:
                                    finaldiffdict[key0][key1] = {}
                                finaldiffdict[key0][key1] = copy.deepcopy(diffkey2dict)
                            if newonlykey2 != set():
                                finaldiffdict[key0][key1]['metric keys only in json1'] = newonlykey2
                            if oldonlykey2 != set():
                                finaldiffdict[key0][key1]['metric keys only in json2'] = oldonlykey2
                        if newonlykey1 != set():
                            finaldiffdict[key0]['metric dict only in json1'] = newonlykey1
                        if oldonlykey1 != set():
                            finaldiffdict[key0]['metric dict only in json2'] = oldonlykey1
                else:
                    if newdict[key0] != olddict[key0]:
                        finaldiffdict[key0] = 'diff info json1: {}, json2: {}'.format(newdict[key0], olddict[key0])
            if newonlykey0 != set():
                finaldiffdict['testcase(s)/other info only in json1'] = newonlykey0
            if oldonlykey0 != set():
                finaldiffdict['testcase(s)/other info  only in json2'] = oldonlykey0
        return finaldiffdict
