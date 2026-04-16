"""almastktestutils - utility module to be used for the maintenance of
test_stk_alma_pipeline_imaging.py

extract_expdict: extract the fiducial metrics stored with tests in the old format
                 of test_stk_alma_pipeline_imaging.py

"""

import ast
import copy
import glob
import json
import numpy
import os
import pickle
import scipy
import subprocess
import sys
import shutil
import matplotlib.pyplot as pyplot
from casatasks import casalog, immoments
from casatools import image, ms, quanta
from casatestutils.imagerhelpers import TestHelpers
th = TestHelpers()
from casatestutils import plotutils

_myia = image()
_myms = ms()
_myqa = quanta()


def extract_expdict(testlist=None, testsrcpath=None):
    """Read old test_alma_stk_pipeline_imaging.py and extract
    exp dictionaries of the specific test and save to a json file
    """
    if testlist is None:
        testlist = []
    if not os.path.exists(testsrcpath):
        raise IOError(f"{testsrcpath} not found")

    if not testsrcpath.endswith("/"):
        testsrcpath += "/"
    oldstktestfile = testsrcpath + "test_stk_alma_pipeline_imaging.py"
    print("testcode =", oldstktestfile)
    if isinstance(testlist, list) and len(testlist) == 0:
        print(f"Scan all tests in {oldstktestfile}")
        sys.path.append(testsrcpath)
        from src.test_stk_alma_pipeline_imaging import Test_standard

        testlist.extend(
            [
                testname
                for testname in dir(Test_standard)
                if testname.startswith("test_") is True
            ]
        )
    for testname in testlist:
        print(f"Processing {testname}.... ")

        outfile = testname + "_exp_dicts.json"
        # srcdir='/export/home/murasame/casa/casa6/'
        # testdir='casatests/stakeholder/'
        # abspath = srcdir+testdir

        with open(oldstktestfile) as f:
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
                # skip the comment lines
                if ln.lstrip().startswith("#"):
                    pass
                else:
                    if "def " + testname + "(" in ln:
                        print(f"test {testname} found!")
                        readDict = True
                    elif "def test_" in ln and readDict:
                        print(f"Finish reading {testname}")
                        break

                    # read each exp_ dictionary here (stop reading when detect "}"
                    if readDict:
                        if not exp_im_stats_str and "exp_im_stats = {" in ln:
                            exp_im_stats_str = ln.lstrip("exp_im_stats = ").rstrip("\n")
                        elif exp_im_stats_str and not exp_im_stats_str_end:
                            exp_im_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "").lstrip()
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_im_stats_str_end = True
                                print("Stop reading exp_im_stats")
                        elif not exp_mask_stats_str and "exp_mask_stats = {" in ln:
                            exp_mask_stats_str = ln.lstrip("exp_mask_stats = ").rstrip(
                                "\n"
                            )
                        elif exp_mask_stats_str and not exp_mask_stats_str_end:
                            exp_mask_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_mask_stats_str_end = True
                                print("Stop reading exp_mask_stats")
                        elif not exp_pb_stats_str and "exp_pb_stats = {" in ln:
                            exp_pb_stats_str = ln.lstrip("exp_pb_stats = ").rstrip("\n")
                        elif exp_pb_stats_str and not exp_pb_stats_str_end:
                            exp_pb_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_pb_stats_str_end = True
                                print("Stop reading exp_pb_stats")
                        elif not exp_psf_stats_str and "exp_psf_stats = {" in ln:
                            exp_psf_stats_str = ln.lstrip("exp_psf_stats = ").rstrip(
                                "\n"
                            )
                        elif exp_psf_stats_str and not exp_psf_stats_str_end:
                            exp_psf_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_psf_stats_str_end = True
                                print("Stop reading exp_psf_stats")
                        elif not exp_model_stats_str and "exp_model_stats = {" in ln:
                            exp_model_stats_str = ln.lstrip(
                                "exp_model_stats = "
                            ).rstrip("\n")
                        elif exp_model_stats_str and not exp_model_stats_str_end:
                            exp_model_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_model_stats_str_end = True
                                print("Stop reading exp_model_stats")
                        elif not exp_resid_stats_str and "exp_resid_stats = {" in ln:
                            exp_resid_stats_str = ln.lstrip(
                                "exp_resid_stats = "
                            ).rstrip("\n")
                        elif exp_resid_stats_str and not exp_resid_stats_str_end:
                            exp_resid_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_resid_stats_str_end = True
                                print("Stop reading exp_resid_stats")
                        elif not exp_sumwt_stats_str and "exp_sumwt_stats = {" in ln:
                            exp_sumwt_stats_str = ln.lstrip(
                                "exp_sumwt_stats = "
                            ).rstrip("\n")
                        elif exp_sumwt_stats_str and not exp_sumwt_stats_str_end:
                            exp_sumwt_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_sumwt_stats_str_end = True
                                print("Stop reading exp_sumwt_stats")
                        elif not exp_wt_stats_str and "exp_wt_stats = {" in ln:
                            exp_wt_stats_str = ln.lstrip("exp_wt_stats = ").rstrip("\n")
                        elif exp_wt_stats_str and not exp_wt_stats_str_end:
                            exp_wt_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_wt_stats_str_end = True
                                print("Stop reading exp_wt_stats")
                        elif not exp_bmin_dict_str and "exp_bmin_dict = {" in ln:
                            exp_bmin_dict_str = ln.lstrip("exp_bmin_dict = ").rstrip(
                                "\n"
                            )
                            # elif len(exp_bmin_dict_str) and not exp_bmin_dict_str_end:
                            #    exp_bmin_dict_str+=ln.rstrip("\n").rstrip(" ").replace("\\",'')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                print("Stop reading exp_bmin_dict")
                        elif not exp_bmaj_dict_str and "exp_bmaj_dict = {" in ln:
                            exp_bmaj_dict_str = ln.lstrip("exp_bmaj_dict = ").rstrip(
                                "\n"
                            )
                            # elif len(exp_bmaj_dict_str) and not exp_bmaj_dict_str_end:
                            #    exp_bmaj_dict_str+=ln.rstrip("\n").rstrip(" ").replace("\\",'')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                print("Stop reading exp_bmaj_dict")
                        elif not exp_pa_dict_str and "exp_pa_dict = {" in ln:
                            exp_pa_dict_str = ln.lstrip("exp_pa_dict = ").rstrip("\n")
                            # elif len(exp_pa_dict_str) and not exp_pa_dict_str_end:
                            #    exp_pa_dict_str+=ln.rstrip("\n").rstrip(" ").replace("\\",'')
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                print("Stop reading exp_pa_dict")
                        elif not exp_im1_stats_str and "exp_im1_stats = {" in ln:
                            exp_im1_stats_str = ln.lstrip("exp_im1_stats = ").rstrip(
                                "\n"
                            )
                        elif exp_im1_stats_str and not exp_im1_stats_str_end:
                            exp_im1_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_im1_stats_str_end = True
                                print("Stop reading exp_im1_stats")
                        elif not exp_model1_stats_str and "exp_model1_stats = {" in ln:
                            exp_model1_stats_str = ln.lstrip(
                                "exp_model1_stats = "
                            ).rstrip("\n")
                        elif exp_model1_stats_str and not exp_model1_stats_str_end:
                            exp_model1_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_model1_stats_str_end = True
                                print("Stop reading exp_model1_stats")
                        elif not exp_resid1_stats_str and "exp_resid1_stats = {" in ln:
                            exp_resid1_stats_str = ln.lstrip(
                                "exp_resid1_stats = "
                            ).rstrip("\n")
                        elif exp_resid1_stats_str and not exp_resid1_stats_str_end:
                            exp_resid1_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_resid1_stats_str_end = True
                                print("Stop reading exp_resid1_stats")
                        elif not exp_sumwt1_stats_str and "exp_sumwt1_stats = {" in ln:
                            exp_sumwt1_stats_str = ln.lstrip(
                                "exp_sumwt1_stats = "
                            ).rstrip("\n")
                        elif exp_sumwt1_stats_str and not exp_sumwt1_stats_str_end:
                            exp_sumwt1_stats_str += (
                                ln.rstrip("\n").rstrip(" ").replace("\\", "")
                            )
                            if ln.rstrip("\n").rstrip().endswith("}"):
                                exp_sumwt1_stats_str_end = True
                                print("Stop reading exp_sumwt1_stats")

            # if exp_im_stats_str_end and exp_mask_stats_str_end and exp_pb_stats_str_end:
            #    print("finish reading the test")
            #    readDict=False
            #    break

        outdict = {
            "exp_im_stats": ast.literal_eval(exp_im_stats_str),
            "exp_mask_stats": ast.literal_eval(exp_mask_stats_str),
            "exp_pb_stats": ast.literal_eval(exp_pb_stats_str),
            "exp_psf_stats": ast.literal_eval(exp_psf_stats_str),
            "exp_model_stats": ast.literal_eval(exp_model_stats_str),
            "exp_resid_stats": ast.literal_eval(exp_resid_stats_str),
            "exp_sumwt_stats": ast.literal_eval(exp_sumwt_stats_str),
        }
        if "mosaic" in testname:
            outdict["exp_wt_stats"] = ast.literal_eval(exp_wt_stats_str)
        if "cube" in testname and not ("eph" in testname):
            outdict["exp_bmin_dict"] = ast.literal_eval(exp_bmin_dict_str)
            outdict["exp_bmaj_dict"] = ast.literal_eval(exp_bmaj_dict_str)
            outdict["exp_pa_dict"] = ast.literal_eval(exp_pa_dict_str)
        if "mtmfs" in testname:
            outdict["exp_im1_stats"] = ast.literal_eval(exp_im1_stats_str)
            outdict["exp_model1_stats"] = ast.literal_eval(exp_model1_stats_str)
            outdict["exp_resid1_stats"] = ast.literal_eval(exp_resid1_stats_str)
            outdict["exp_sumwt1_stats"] = ast.literal_eval(exp_sumwt1_stats_str)

        outdictwithTestname = {testname: outdict}
        with open(outfile, "w") as outf:
            json.dump(outdictwithTestname, outf, indent=4)
        print(
            "Extracted the fudicial value dictionaries is saved in a file, ",
            outfile,
        )


def extract_subexpdict(jsonfile, keylist, outjsonfile=""):
    """
    Extract subset of metric values from a json file contains current metric values
    from a single testcase by specifying metric names and output a new json file contains
    only the specfied subset of the metrics.

    jsonfile: json file for a single testcase (saved by savematricdict=True in
             test_stk_alma_pipeline_imaging,py)
    keylist: a dictionary contains main_metric_key('eg. im_stats_dict..') with a list of
    metric names to be extracted
    returns a dictionary only contains the main stats category key
    and metric (key+its value(s))
    outjsonfile: output json file containing the extracted dictionary (with top level key
                 word = testcase name)
    """
    outdict = {}

    if outjsonfile == "":
        outjsonfile = jsonfile.rstrip(".json") + "_subDict.json"
    with open(jsonfile, "r") as f:
        indict = json.load(f)
    topkeyfound = False
    # the top key should be test case name
    topkey = list(indict.keys())[0]
    if "test" in topkey:
        topkeyfound = True
        outdict[topkey] = {}
        for k in keylist:
            if k in indict[topkey]:
                outdict[topkey][k] = {}
                for metrickey in keylist:
                    if metrickey in indict[topkey][k]:
                        outdict[topkey][k].update(
                            {metrickey: indict[topkey][k][metrickey]}
                        )
            else:
                print("f{k} not found in the input json")
    else:
        print("No testcase name in the top key. Cannot process the json file")
        return False

    if outdict:
        with open(outjsonfile, "w") as outf:
            json.dump(outdict, outf)
            print(f"Saving the sub-dictionary to {outjsonfile}")
    return outdict


def create_expdict_jsonfile(inmetricsfile, templatemetrics, outmetricsfile):
    """
    create the fiducial metric dictionaries
    from the corresponding metric dictionaries of the current
    run saved as a json file and also returned as a dictionary
    """
    infiles = [inmetricsfile, templatemetrics]
    for f in infiles:
        if not os.path.exists(f):
            raise Exception(f"{f} is not found")
    outDict = {}
    with open(templatemetrics, "r") as tmplf, open(inmetricsfile, "r") as curf, open(
        outmetricsfile, "w"
    ) as outf:
        tmplFidDict = json.load(tmplf)
        curDict = json.load(curf)
        testname = list(curDict.keys())[0]
        if "test_" in testname:
            if testname in curDict:
                outDict[testname] = {}
                subOutDict = outDict[testname]
                for expkey in tmplFidDict[testname]:
                    print("Processing expkey=", expkey)
                    if expkey != "comment" and expkey != "comments":
                        curkey = expkey[4:]  # name of the dict in the current metrics
                        isbeaminfo = False
                        if not curkey.endswith("_dict"):
                            curkey += "_dict"
                        else:
                            isbeaminfo = True
                        print("Processing curkey=", curkey)
                        # print("isbeaminfo=", isbeaminfo)
                        if curkey in curDict[testname]:
                            subOutDict[expkey] = {}
                            if isbeaminfo:
                                subOutDict[expkey] = curDict[testname][curkey]
                            else:
                                # loop through each metric inside the particular exp_ dict
                                for metrickey in tmplFidDict[testname][expkey]:
                                    # check to see if the metric exist in the input (current) metric dict
                                    if metrickey in curDict[testname][curkey]:
                                        # print("expkey={}, metrickey={}, metricbool={}".format(expkey, metrickey,
                                        #                                                  tmplFidDict[testname][expkey][
                                        #                                                      metrickey][0]))
                                        subOutDict[expkey][metrickey] = [
                                            tmplFidDict[testname][expkey][metrickey][0],
                                            curDict[testname][curkey][metrickey],
                                        ]
                                    else:  # metric does not exist in input cur metric dicts
                                        raise Exception(
                                            f"Missing the metric key={metrickey} in {inmetricsfile}. Check the input file."
                                        )
                        else:
                            if (
                                curkey == "bmin_dict"
                                or curkey == "bmaj_dict"
                                or curkey == "pa_dict"
                            ):
                                print(
                                    f"Missing key={curkey} in {inmetricsfile}. The input json is probably made from serial run"
                                )
                            else:
                                raise Exception(
                                    f"Missing key={curkey} in {inmetricsfile}. Check the input file."
                                )

                json.dump(outDict, outf, indent=4)
            else:
                raise Exception(
                    f"{inmetricsfile} does not contain test name {testname} as a top level key. Please modify the input file."
                )
        else:
            raise Exception(
                f"{tmplFidDict} does not contain a test name in the top key. Please modify the input file."
            )


def create_combined_expdict_jsonfile(jsonlist, outjson, casaversion):
    """
    make a single json to be used in alma stakeholder tests
    """
    outdict = {"casa_version": casaversion}
    with open(outjson, "w") as outf:
        for jsonfile in jsonlist:
            try:
                with open(jsonfile, "r") as inf:
                    testdict = json.load(inf)
                    if isinstance(testdict, dict):
                        testname = list(testdict.keys())[0]
                        if "test_" in testname:
                            # check the version info of the test results
                            if "casa_version" in testdict[testname]:
                                casaversionused = testdict["casa_version"]
                                if casaversionused != casaversion:
                                    print(
                                        f"casa_version for {casaversionused} is different from expected casaversion: {casaversion}"
                                    )
                            else:
                                print(
                                    "No casa_version info in the input dictionary. Skip the check."
                                )
                            outdict[testname] = copy.deepcopy(testdict[testname])
            except RuntimeError:
                print("Errors in reading the input json file. Check the input")
        if outdict:
            json.dump(outdict, outf)
        else:
            print("Error occured. No outfile is wriiten.")


def read_expdict_jsonfile(jsonfilename=None):
    """read the json file containing the fiducial metrics parameter values for all tests"""
    try:
        with open(jsonfilename, "r") as fexp:
            return json.load(fexp)
    except RuntimeError:
        print("Error occurred in reading the json file for fiducial values")


def read_testcase_expdicts(jsonfilename, testcasename, version):
    try:
        with open(jsonfilename, "r") as fexp:
            alltestdicts = json.load(fexp)
            # check a CASA version that exp_dicts based on
            if version != "":
                if "casa_version" in alltestdicts.keys():
                    if version != alltestdicts["casa_version"]:
                        raise SystemError(
                            f"Mismatch in the fiducial data file version. The testcase expects fiducial "
                            "values based on the CASA {version} "
                        )
            if testcasename in alltestdicts:
                return alltestdicts[testcasename]
            else:
                raise Exception(
                    f"key {testcasename} is not found in {jsonfilename} exp_dicts"
                )
    except RuntimeError:
        print("Error occurred in reading the json file for fiducial values")


def update_expdict_jsonfile(newexpdictlist, jsonfilename):
    """Convert current metrics parameter values stored in json per test to the exp_dict json.
    The output will be an updated json file named jsonfilename+"_update"

    newexpdictlist: a list of name of json files, which are produced by running
    save_to_dict() inside each stakeholder testcase or can be produced. The list can
    consist of only the testcases that need to be updated and the exp_dicts for other
    testcases not in the list won't be modified and copy to the new json as is.

    jsonfilename: current json file contains all the fiducial metrics values

    """
    tmplFidDict = read_expdict_jsonfile(jsonfilename)
    newjsonfile = jsonfilename.split(".json")[0] + "_update.json"
    outDict = copy.deepcopy(tmplFidDict)

    for inmetricsfile in newexpdictlist:  # read current values for each testscase
        with open(inmetricsfile, "r") as curf:
            curDict = json.load(curf)
            testname = list(curDict.keys())[0]
            if "test_" in testname:
                if testname in tmplFidDict:
                    outDict[testname] = {}
                    subOutDict = outDict[testname]
                    for expkey in tmplFidDict[testname]:
                        print("Processing expkey=", expkey)
                        if expkey != "comment" and expkey != "comments":
                            curkey = expkey[
                                4:
                            ]  # name of the dict in the current metrics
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
                                                tmplFidDict[testname][expkey][
                                                    metrickey
                                                ][0],
                                                curDict[testname][curkey][metrickey],
                                            ]
                                        else:  # metric does not exist in input cur metric dicts
                                            raise Exception(
                                                f"Missing the metric key={metrickey} in {inmetricsfile}. Check the input file"
                                            )
                            else:
                                if (
                                    curkey == "bmin_dict"
                                    or curkey == "bmaj_dict"
                                    or curkey == "pa_dict"
                                ):
                                    print(
                                        f"Missing key={curkey} in {inmetricsfile}. The input json is probably made from serial run."
                                    )
                                else:
                                    raise Exception(
                                        f"Missing key={curkey} in {inmetricsfile}. Check the input file."
                                    )
                    # end for-loop
                    json.dump(outDict, outf)
                else:
                    raise Exception(
                        f"{inmetricsfile} does not contain test name {testname} as a top level key."
                        + "Please modify the input file."
                    )
            else:
                raise Exception(
                    f"{tmplFidDict} does not contain a test name in the top key."
                    + "Please modify the input file."
                )
    with open(newjsonfile, "w") as outf:
        json.dump(outDict, outf, indent=4)


def update_expdict_subset(expjsonfile, newvaldictjson, jiranoforcomment=""):
    """
    Replace selected metric values in combined (for all ALMA stk testcases) expdicts json
    with new values. The updated json file will be named input base file name with "_update.json"
    and is saved in the current working directory.
    expjsonfile: current combined exp json file (i.e. test_stk_alma_pipeline_imaging_exp_dicts.json)
                 Note: a copy of the file will be made in the current working directory
    newvaldictjson: metric values to be updated (need to put in the same nested dictionary
                structure as the expjsonfile with only relevant keys
    jiranoforcomment (optional): releant JIRA ticket number to be inserted as 'comment'
    under the sub-dictionary section of the relevant testcase. The updated matrics names
    are also added to the comment section.
    """
    allreplaced = False
    basename = os.path.basename(expjsonfile)
    expjsonname = basename.split(".json")[0]
    outjsonfile = expjsonname + "_update.json"
    shutil.copy(expjsonfile, outjsonfile)

    with open(outjsonfile, "r") as f:
        outdict = json.load(f)
    with open(newvaldictjson, "r") as newvf:
        valdict = json.load(newvf)

    testcases = list(valdict.keys())
    for tc in testcases:
        comment = "Updated"
        if jiranoforcomment != "":
            comment += " for " + jiranoforcomment
        comment += ": "
        if tc in outdict:  # testcase name
            for k in valdict[tc]:
                expk = "exp_" + k.rstrip("_dict")
                if expk in outdict[tc]:
                    comment += " " + expk + " ["
                    for mtk in valdict[tc][k]:
                        if mtk in outdict[tc][expk]:
                            # exp metrics should in a list (e.g. [T/F/tol, val]
                            if isinstance(outdict[tc][expk][mtk], list):
                                # Only change val part not comparison type (True/False/tol)
                                outdict[tc][expk][mtk][1] = valdict[tc][k][mtk]
                                comment += mtk + ","
                                allreplaced = True
                            else:
                                print(
                                    "Expecting a list for the matric value ([T/F/tal, val]",
                                    format(mtk),
                                )
                                allreplaced = False
                        else:
                            print(
                                f"{mtk} is not found in the combined json. Skip this."
                            )
                            allreplaced = False
                    comment = comment.rstrip(",") + "]"

                else:
                    print(f"{expk} is not found in the combined json. Skip this.")
                    # print("outdict[tc].keys()=", outdict[tc].keys())
                    allreplaced = False
                    return False
            outdict[tc]["comment"] = comment
        else:
            print(f"The testcase {tc} not found in the combined json. Check the input.")
            return False

    if allreplaced:
        print(f"Writing to the updated values in {outjsonfile}")
        with open(outjsonfile, "w+") as outf:
            json.dump(outdict, outf)
        return True
    else:
        return False


def compare_expdictjson(newjson, oldjson):
    """
    compare the two exp dicts - used to check updating of exp_dicts json file
    is done properly...
    """
    with open(oldjson, "r") as fold, open(newjson, "r") as fnew:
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
                        if key1 != "comment":
                            newkey2list = list(newdict[key0][key1].keys())
                            oldkey2list = list(olddict[key0][key1].keys())
                            newonlykey2 = set(newkey2list).difference(oldkey2list)
                            oldonlykey2 = set(oldkey2list).difference(newkey2list)
                            commonkey2 = set(newkey2list).intersection(oldkey2list)
                            # Comparison of the values and test threshold type
                            diffkey2dict = {}
                            for (
                                key2
                            ) in commonkey2:  # a list containing [thres. type, []]
                                if isinstance(olddict[key0][key1][key2], list):
                                    if (
                                        olddict[key0][key1][key2][1]
                                        != newdict[key0][key1][key2][1]
                                    ):
                                        if key2 not in diffkey2dict:
                                            diffkey2dict[key2] = {}
                                        diffkey2dict[key2]["msg"] = "diff in value(s)"
                                        diffkey2dict[key2]["json1"] = newdict[key0][
                                            key1
                                        ][key2]
                                        diffkey2dict[key2]["json2"] = olddict[key0][
                                            key1
                                        ][key2]
                                    if (
                                        olddict[key0][key1][key2][0]
                                        != newdict[key0][key1][key2][0]
                                    ):
                                        if "msg" in diffkey2dict[key2]:
                                            diffkey2dict[key2][
                                                "msg"
                                            ] += " and threshold type"
                                        else:
                                            diffkey2dict[key2][
                                                "msg"
                                            ] = "diff in threshold type"
                                            diffkey2dict[key2]["json1"] = newdict[key0][
                                                key1
                                            ][key2][0]
                                            diffkey2dict[key2]["json2"] = olddict[key0][
                                                key1
                                            ][key2][0]
                                else:
                                    # non metric values (possibly comments or version info)
                                    if (
                                        olddict[key0][key1][key2]
                                        != newdict[key0][key1][key2]
                                    ):
                                        diffkey2dict[key2] = (
                                            "json1: {}, json2: {}".format(
                                                newdict[key0][key1][key2],
                                                olddict[key0][key1][key2],
                                            )
                                        )

                            if diffkey2dict != dict():
                                if key0 not in finaldiffdict:
                                    finaldiffdict[key0] = {}
                                if key1 not in finaldiffdict:
                                    finaldiffdict[key0][key1] = {}
                                finaldiffdict[key0][key1] = copy.deepcopy(diffkey2dict)
                            if newonlykey2 != set():
                                finaldiffdict[key0][key1][
                                    "metric keys only in json1"
                                ] = newonlykey2
                            if oldonlykey2 != set():
                                finaldiffdict[key0][key1][
                                    "metric keys only in json2"
                                ] = oldonlykey2
                        if newonlykey1 != set():
                            finaldiffdict[key0][
                                "metric dict only in json1"
                            ] = newonlykey1
                        if oldonlykey1 != set():
                            finaldiffdict[key0][
                                "metric dict only in json2"
                            ] = oldonlykey1
                else:
                    if newdict[key0] != olddict[key0]:
                        finaldiffdict[key0] = "diff info json1: {}, json2: {}".format(
                            newdict[key0], olddict[key0]
                        )
            if newonlykey0 != set():
                finaldiffdict["testcase(s)/other info only in json1"] = newonlykey0
            if oldonlykey0 != set():
                finaldiffdict["testcase(s)/other info  only in json2"] = oldonlykey0
        return finaldiffdict

def generate_fidicial_metric_json(metricfilelist, metric_keys_json, casa_version, outputjsonfile):
    """
    Generate a template json file to store the fidicial metric values for ALMA stakeholder tests
    to be used to create a ALMA stakeholder test like fiducial metric json file from scratch.
    The output json will contain the metric keys based meteric_keys_json and the corresponding values
    from jsons in metricfilelist will be used to fill the metric values part. Only the metrics listed 
    in the metric_keys_json will be included in the output json file. The metric values are initialized
    to None. If the new metrics are in the actual run metrics json, the metric_key_json file need to be
    modified to include these new metrics.
    metricfilelist: a list of json files generated by running ALMA stakeholder test script on
        specific testcase. The top level key should be testcase name from the script.
    metric_keys_json: a json file containing metric keys with tolerance values. The file can be 
        generated by running print_metric_dict_keys() function or manually created. Should contains
        all the metrics for each image statistics type (e.g. exp_im_stats for *.image statistics, etc).
        metric_keys expected to have some variations but most of the metrics are common across
        testcases.
    casa_version: CASA version that the fidicial metric based on. If None, the current CASA version 
        will be used.
    outputjsonfile: output json file name.
    """
    if casa_version == None:
        casa_version = casalog.version().split()[2]

    json_content = {
        "casa_version": casa_version, # version that the fidicial metric based on 
    }
    with open(metric_keys_json, 'r') as fkeys:
        metrickeys = json.load(fkeys)
    for metricfile in metricfilelist:
        if not os.path.exists(metricfile):
            raise Exception(f"{metricfile} is not found")
        with open(metricfile, 'r') as f:
            metricdict = json.load(f)
            testname = list(metricdict.keys())[0]
            if 'test_' in testname: 
                json_content[testname] = {}
                main_content = json_content[testname]
                # read the metric keys from the metric_keys_json file
                #with open(metric_keys_json, 'r') as fkeys:
                #    metrickeys = json.load(fkeys)
                for im_key in metrickeys:
                    if im_key.endswith('_dict'):
                        if not im_key[4:] in metricdict[testname]:
                            metric_value = None
                            print(f"Image key {im_key[4:]} not found in {metricfile}. Initializing to None.")
                        else:
                            stats_key = f"{im_key[4:]}" if im_key.startswith('exp_') else f"{im_key}" 
                            metric_value = metricdict[testname][stats_key]
                        main_content[im_key] = metric_value
                    else:
                        subim_key = f"{im_key[4:]}_dict" if im_key.startswith('exp_') else f"{im_key}_dict" # remove exp_ from the key
                        main_content[im_key] = {}

                    for metrickey in metrickeys[im_key]:
                        if not metrickey in metricdict[testname][subim_key]:
                            metric_value = None
                            print(f"Metric {metrickey} not found in {metricfile} for {subim_key}. Initializing to None.")
                        else:
                            metric_value = metricdict[testname][subim_key][metrickey]
                        main_content[im_key][metrickey] = [metrickeys[im_key][metrickey], metric_value]
            else:
                raise Exception(f"{metricfile} does not contain a test name in the top key. Please modify the input file.")
    with open(outputjsonfile, 'w') as f:
        json.dump(json_content, f, indent=4)

def print_metric_dict_keys(expjsonfile, testcasename, savetojson=False):
    """
    print the expdict dictionary keys along with the torelance parameter (value or T/F)
    from the expdict json file for a given testcase. Optinally save to the output to a json file
    containing the metric keys and their tolerance values.
    Expected expjsonfile format:
    {
        "testcase_name": {
            "exp_im_stats": { # image stats type 
                "metric1": [tolerance_type, value or list of values],
                "metric2": [tolerance_type, value or list of values],

    """
    try:
        with open(expjsonfile, 'r') as fexp:
            alltestdicts = json.load(fexp)
            outputdict ={}
            if testcasename in alltestdicts:
                testdict = alltestdicts[testcasename]
                for im_key in testdict:
                    if im_key in ['comment', 'exp_bmin_dict', 'exp_bmaj_dict', 'exp_pa_dict']:
                        print(f"{im_key}:")
                        if savetojson:
                            if im_key not in outputdict:
                                outputdict[im_key] = {}
                    elif isinstance(testdict[im_key], dict):
                        print(f"{im_key}:")
                        for met_key in testdict[im_key]:
                            if isinstance(testdict[im_key][met_key], dict):
                                print(f"  {met_key} has unexpected dictionary values.")
                            else:
                                if isinstance(testdict[im_key][met_key], list):
                                    print(f"  {met_key}: {testdict[im_key][met_key][0]}")
                                    if savetojson:
                                        if im_key not in outputdict:
                                            outputdict[im_key] = {}
                                        outputdict[im_key][met_key] = testdict[im_key][met_key][0]
                                else:
                                    print(f" Metric {met_key} should be a list with tolerance type and value(s). " )
                    else:
                        print(f"{im_key} does not contain a dictionary of metrics.")
            else:
                raise Exception(f"key {testcasename} is not found in {expjsonfile} exp_dicts")
    except RuntimeError:
        print("Error occurred in reading the json file for fiducial values")
    if savetojson:
        if outputdict:
            outjsonfile = expjsonfile.split('.json')[0] + '_' + testcasename + '_metric_keys.json'
            with open(outjsonfile, 'w') as outf:
                json.dump(outputdict, outf, indent=4)
            print(f"Saved the metric keys and tolerance values to {outjsonfile}")
        else:
            print("No metric keys found to save to a json file.")

################################################################
# Utility functions for the ALMA stekefholder test scripts
# which are originally defined in test_stk_alma_pipeline_imaging.py
################################################################
 
def check_dict_vals_beam(exp_dict, act_dict, suffix, epsilon=0.01):
    """ Compares expected dictionary with actual dictionary. Useful for comparing the restoring beam.

        Parameters
        ----------
        exp_dict: dictionary
            Expected values, as key:value pairs.
            Keys must match between exp_dict and act_dict.
            Values are compared between exp_dict and act_dict. A summary
            line is returned with the first mismatched value, or the last
            successfully matched value.
        act_dict: dictionary
            Actual values to compare to exp_dict (and just the values).
        suffix: string
            For use with summary print statements.
    """
    report = ''
    eps = epsilon
    passed = True
    chans = 0
    for key in exp_dict:
        result = th.check_val(act_dict[key], exp_dict[key],
            valname=suffix+' chan'+str(chans), epsilon=eps)[1]
        chans += 1
        if 'Fail' in result:
            passed = False
            break
    report += th.check_val(passed, True, valname=suffix+' chan'+str(chans), exact=True)[1]

    return report

def copy_products(old_pname, new_pname, ignore=None):
    """ function to copy iter0 images to iter1 images
        (taken from pipeline)
    """
    imlist = glob.glob('%s.*' % old_pname)
    imlist = [xx for xx in imlist if ignore is None or ignore not in xx]
    for image_name in imlist:
        newname = image_name.replace(old_pname, new_pname)
        if image_name == old_pname + '.workdirectory':
            mkcmd = 'mkdir '+ newname
            os.system(mkcmd)
            copy_products(os.path.join(image_name, old_pname), \
                os.path.join(newname, new_pname))
        else:
            shutil.copytree(image_name, newname, symlinks=True)

def cube_beam_stats(image):
    """ function to return per-channel beam statistics
        will be deprecated and combined into image_stats
        once CASA beam issue is fixed
    """
    _myia.open(image)

    bmin_dict = {}; bmaj_dict = {}; pa_dict = {}
    beam_dict = _myia.restoringbeam()['beams']
    for item in beam_dict.keys():
        bmin_dict[item] = beam_dict[item]['*0']['minor']['value']
        bmaj_dict[item] = beam_dict[item]['*0']['major']['value']
        pa_dict[item] = beam_dict[item]['*0']['positionangle']['value']

    _myia.close()

    return bmin_dict, bmaj_dict, pa_dict

def image_stats(image, fit_region=None, field_regions=None, masks=None):
    """ function that takes an image file and returns a statistics
        dictionary
    """
    _myia.open(image)
    imagename=os.path.basename(image)
    stats_dict = {}

    statistics = _myia.statistics()
    imshape = _myia.shape()
    npol = imshape[2]
    statisticsperpol={}
    if npol > 1:
        _rg = rgtool()
        stokes = list(_myia.coordsys().torecord()['stokes1']['stokes'])
        for pol in stokes:
            statisticsperpol[pol] = _myia.statistics(region= \
                _rg.box([0,0,stokes.index(pol),0],[imshape[0]-1, imshape[1]-1, stokes.index(pol), 0]))
    # Return data chunk; transpose to make channel selection easier
    chunk = numpy.transpose(_myia.getchunk(dropdeg=True))

    # stats returned for all images
    im_size = _myia.boundingbox()['imageShape'].tolist()
    #stats_dict['npts'] = im_size[0]*im_size[1]*im_size[3]
    stats_dict['npts'] = im_size[0]*im_size[1]*im_size[2]*im_size[3]
    stats_dict['npts_unmasked'] = statistics['npts'][0]
    stats_dict['npts_real'] = numpy.count_nonzero(~numpy.isnan(chunk))
    stats_dict['freq_bin'] = _myia.summary()['incr'][3]
    stats_dict['start'] = float( \
        statistics['blcf'].split(', ')[3].split('Hz')[0])
    stats_dict['end'] = float( \
        statistics['trcf'].split(', ')[3].split('Hz')[0])
    stats_dict['start_delta'] = stats_dict['start']
    stats_dict['end_delta'] = stats_dict['end']
    stats_dict['nchan'] = im_size[3]
    
    # stats returned for all images except .mask
    if not image.endswith('.mask'):
        stats_dict['max_val'] = statistics['max'][0]
        stats_dict['max_val_pos'] = statistics['maxpos'].tolist()
        max_loc = [stats_dict['max_val_pos'][0], \
            stats_dict['max_val_pos'][1]]
        stats_dict['min_val'] = statistics['min'][0]
        stats_dict['min_val_pos'] = statistics['minpos'].tolist()
        stats_dict['im_rms'] = statistics['rms'][0]
    # per polarization values
        if npol > 1:
            # this is duplicated info but for completeness...
            for pol in stokes:
                maxkey = 'max_val_'+pol
                maxposkey = 'max_val_pos_' + pol
                minkey = 'min_val_'+pol
                minposkey = 'min_val_pos_' + pol 
                rmskey = 'im_rms_'+pol
                stats_dict[maxkey] = statisticsperpol[pol]['max'][0]
                stats_dict[maxposkey] = statisticsperpol[pol]['maxpos'].tolist()
                stats_dict[minkey] = statisticsperpol[pol]['min'][0]
                stats_dict[minposkey] = statisticsperpol[pol]['minpos'].tolist()
                stats_dict[rmskey] = statisticsperpol[pol]['rms'][0]


    # stats returned if a region file is given
    if fit_region is not None:
        if '_cube' in imagename:
            if '.pb' in imagename:
                fit_region = fit_region + ', range=[%schan,%schan]'\
                    % (int(im_size[3]/2), int(im_size[3]/2))
            if '.psf' in imagename:
                # using chan 1 as first because ia.fitcomponents fits
                # every channel if chan=0
                fit_regions = [(fit_region + ', range=[%schan,%schan]' \
                                % (1, 1)), \
                                (fit_region + ', range=[%schan,%schan]' \
                                % (int(im_size[3]/2), int(im_size[3]/2))), \
                                (fit_region + ', range=[%schan,%schan]' \
                                % ((im_size[3]-1), (im_size[3]-1)))]
                i = 0
                for region in fit_regions:
                    try:
                        fit_dict = _myia.fitcomponents( \
                            region=region)['results']['component0']
                        stats_dict['fit_'+str(i)] = [ \
                            fit_dict['peak']['value'], \
                            fit_dict['shape']['majoraxis']['value'], \
                            fit_dict['shape']['minoraxis']['value']]
                        stats_dict['fit_loc_chan_'+str(i)] = fit_dict['spectrum']['channel']
                        stats_dict['fit_loc_freq_'+str(i)] = \
                            fit_dict['spectrum']['frequency']['m0']['value']
                        stats_dict['fit_pix_'+str(i)] = \
                            fit_dict['pixelcoords'].tolist()
                    except KeyError:
                        stats_dict['fit_'+str(i)] = [1.0, 1.0, 1.0]
                        stats_dict['fit_loc_chan_'+str(i)] = 1.0
                        stats_dict['fit_loc_freq_'+str(i)] = 1.0
                        stats_dict['fit_pix_'+str(i)] = [1.0, 1.0]
                    i += 1
            if '.model' in imagename:
                fit_region = fit_region
            if '.model' not in imagename and '.pb' not in imagename and '.psf' not in imagename:
                # WARN: If max value channel is 0, tool fits all channels
                fit_region = fit_region + ', range=[%schan,%schan]' \
                    % (stats_dict['max_val_pos'][3], \
                    stats_dict['max_val_pos'][3])
        if '.psf' in imagename and '_cube' in imagename:
            stats_dict['regn_sum'] = _myia.statistics( \
                region=fit_regions[1])['sum'][0]
        else:
            stats_dict['regn_sum'] = _myia.statistics( \
                region=fit_region)['sum'][0]
            if npol > 1:
                for pol in stokes:
                    regnsumkey = 'regn_sum_'+pol
                    per_pol_region = fit_region+f' corr=[{pol}]'
                    stats_dict[regnsumkey] = _myia.statistics( \
                    region=per_pol_region)['sum'][0]
        if ('image' in imagename and 'mosaic_cube_eph' not in imagename) or 'pb' in imagename or ('psf' in imagename and 'cube' not in imagename):
            try:
                
                fit_dict = _myia.fitcomponents( \
                    region=fit_region)['results']['component0']
                stats_dict['fit'] = [fit_dict['peak']['value'], \
                    fit_dict['shape']['majoraxis']['value'], \
                    fit_dict['shape']['minoraxis']['value']]
                stats_dict['fit_loc_chan'] = fit_dict['spectrum']['channel']
                stats_dict['fit_loc_freq'] = fit_dict['spectrum']['frequency']['m0']['value']
                stats_dict['fit_pix'] = fit_dict['pixelcoords'].tolist()
                if npol > 1 and not 'pb' in imagename: # mulitple polarization case (skip Stokes V)
                    for pol in stokes:
                        if pol == 'V':
                            continue
                        per_pol_region = fit_region + f' corr=[{pol}]'
                        fit_dict = _myia.fitcomponents( \
                            region=per_pol_region)['results']['component0']
                        fitky = 'fit_' + pol
                        fitlocchanky = 'fit_loc_chan_' + pol
                        fitlocfreqky = 'fit_loc_freq_' + pol
                        fitpixky = 'fit_pix_' + pol
                        stats_dict[fitky] = [fit_dict['peak']['value'], \
                            fit_dict['shape']['majoraxis']['value'], \
                            fit_dict['shape']['minoraxis']['value']]
                        stats_dict[fitlocchanky] = fit_dict['spectrum']['channel']
                        stats_dict[fitlocfreqky] = fit_dict['spectrum']['frequency']['m0']['value']
                        stats_dict[fitpixky] = fit_dict['pixelcoords'].tolist()
            except KeyError:
                stats_dict['fit'] = [1.0, 1.0, 1.0]
                stats_dict['fit_loc_chan'] = 1.0
                stats_dict['fit_loc_freq'] = 1.0
                stats_dict['fit_pix'] = [1.0, 1.0]

    # stats returned for .image(.tt0)
    if 'image' in imagename:
        commonbeam = _myia.commonbeam()
        stats_dict['com_bmin'] = commonbeam['minor']['value']
        stats_dict['com_bmaj'] = commonbeam['major']['value']
        stats_dict['com_pa'] = commonbeam['pa']['value']
        if 'cube' in imagename:
            stats_dict['rms_per_chan'] = \
                _myia.statistics(axes=[0,1])['rms'].tolist()
            stats_dict['profile'] = cube_profile_fit( \
                image, max_loc, stats_dict['nchan'])
        if 'mosaic' in imagename:
            stats_dict['rms_per_field'] = []
            for region in field_regions:
                stats_dict['rms_per_field'].append( \
                    _myia.statistics(region=region)['rms'][0])


    # stats returned if not .pb(.tt0), .sumwt(.tt0), or .mask
    # if 'pb' not in image and 'sumwt' not in image and not image.endswith('.mask'):
    stats_dict['im_sum'] = statistics['sum'][0]
    if npol > 1:
        for pol in stokes:
            imsumkey = 'im_sum_'+pol
            stats_dict[imsumkey] = statisticsperpol[pol]['sum'][0]

    if image.endswith('.mask'):
        stats_dict['mask_pix'] = numpy.count_nonzero(chunk)
        stats_dict['mask_regns'] = scipy.ndimage.label(chunk)[1]
        stats_dict['mask'] = ~numpy.array(chunk, dtype=bool)

    if 'pb' in imagename:
        pb_mask_02 = chunk>0.2
        pb_mask_05 = chunk>0.5
        if 'cube' in image:
            pb_02_list = []
            pb_05_list = []
            i = 0
            for chan in chunk:
                pb_02_list.append(numpy.count_nonzero(chan*pb_mask_02[i]))
                pb_05_list.append(numpy.count_nonzero(chan*pb_mask_05[i]))
                i += 1
            stats_dict['npts_0.2'] = pb_02_list
            stats_dict['npts_0.5'] = pb_05_list
        else:
            stats_dict['npts_0.2'] = numpy.count_nonzero(pb_mask_02)
            stats_dict['npts_0.5'] = numpy.count_nonzero(pb_mask_05)
        if 'mosaic' in imagename:
            stats_dict['pb_mask_0.2'] = pb_mask_02
            stats_dict['pb_mask_0.5'] = pb_mask_05

    if 'model' in imagename or image.endswith('.alpha'):
        stats_dict['mask_non0'] = numpy.count_nonzero(chunk*masks)

    if 'weight' in imagename:
        if 'cube' in imagename:
            wt_02_list = []
            wt_05_list = []
            i = 0
            for chan in chunk:
                wt_02_list.append(numpy.count_nonzero(chan*masks[0][i]))
                wt_05_list.append(numpy.count_nonzero(chan*masks[1][i]))
                i += 1
            stats_dict['npts_0.2'] = wt_02_list
            stats_dict['npts_0.5'] = wt_05_list
        else:
            stats_dict['npts_0.2'] = numpy.count_nonzero(chunk*masks[0])
            stats_dict['npts_0.5'] = numpy.count_nonzero(chunk*masks[1])

    _myia.close()

    return stats_dict

def image_list(image, mode):
    """ function used to return expected imaging output files """
    standard = [image+'.psf', image+'.residual', image+'.image', \
        image+'.image.pbcor', image+'.mask', image+'.pb', image+'.model', \
        image+'.sumwt']
    mosaic = [image+'.weight']
    mtmfs = [image+'.alpha', image+'.alpha.error', \
        image+'.psf.tt0', image+'.psf.tt1', image+'.psf.tt2', \
        image+'.residual.tt0', image+'.residual.tt1', image+'.image.tt0',\
        image+'.image.tt1', image+'.image.tt0.pbcor', image+'.image.tt1.pbcor', \
        image+'.mask', image+'.pb.tt0', image+'.model.tt0', image+'.model.tt1', \
        image+'.sumwt.tt0', image+'.sumwt.tt1', image+'.sumwt.tt2']
    mos_mtmfs = [image+'.weight.tt0', image+'.weight.tt1', image+'.weight.tt2']

    if mode == 'standard':
        img_list = standard
    elif mode == 'mosaic':
        img_list = standard+mosaic
    elif mode == 'mtmfs':
        img_list = mtmfs
    elif mode == 'mos_mtmfs':
        img_list = mtmfs+mos_mtmfs
    else:
        raise ValueError(f'Unknown mode: {mode}')

    return img_list


def mom8_creator(image, range_list=[]):
    """ function that takes and image and turns it into a .png for
        weblog
    """
    immoments(imagename = image, moments = 8, outfile = image+'.moment8')
    plotutils.plot_image(imname = image+'.moment8', imtype='', trim=True,  pixrange=range_list)

def mom_creator(image, moment, stokes, axis, range_list, outfile):
    """ function that takes an image with stokes and axis specfication 
        and turns it into a .png for weblog
    """
    immoments(imagename = image, moments = list(moment), axis = axis, outfile = outfile)
    plotutils.plot_image(outfile, trim=True, pixrange=range_list)

def cube_profile_fit(image, max_loc, nchan):
    """ function that will retrieve a profile for cubes at the max position
        and create a png showing the profile plot; must be called with
        image already opened
    """
    pyplot.clf()
    box = str(max_loc[0])+','+str(max_loc[1])+','+str(max_loc[0])+','+str(max_loc[1])
    profile = _myia.fitprofile(box=box)['gs']['amp'][0][0][0][0][0]
    X = _myia.getchunk(blc=max_loc, trc=max_loc, axes=[0,1])[0][0][0]
    pyplot.title('Frequency Profile at Max Value Position')
    pyplot.xlabel('Channel Number')
    pyplot.xlim(0,(nchan+1))
    pyplot.ylabel('Amplitude (Jy/Beam)')
    pyplot.plot(X)
    pyplot.savefig(image+'.profile.png')
    pyplot.clf()

    return profile

def filter_report(report, showonlyfail=True):
    """ function to filter the test report, the input report is expected to be a string with the newline code """
    ret = ''
    if showonlyfail:
        filter='Fail'
    else:
        filter='Pass'

    if report!='':
        testItems = report.split('\n')
        retitems=[]
        for testitem in testItems:
            if '[ check_ims ]' in testitem or '[ check_pixmask ]' in testitem or '[ check_val ]' in testitem:
                if '( '+filter in testitem:
                    retitems.append(testitem)
        nfail = len(retitems)
        msg = str(nfail)+' individual test failure(s) '
        ret = '\n' + '\n'.join(retitems)
        ret += '\n' + msg
    return ret

def convert_numpy_int(obj):
    if isinstance(obj, numpy.integer):  # Check if the object is a numpy integer
        return int(obj)  # Convert to standard Python int
    raise TypeError(f'Object of type {type(obj)} is not JSON serializable')



def save_dict_to_file(topkey, indict, outfilename, appendversion=True, outformat='JSON'):
    """ function that will save input Python dictionaries to a JSON file (default)
        or pickle file. topkey will be added as a top key for output (nested) dictionary
        and indict is stored under the key.
        Create a separate file with outfilename if appendversion=True casa version (based on
        casatasks version) will be appended to the output file name.
    """
    try:
        import casatasks as __casatasks
        casaversion = __casatasks.version_string()
        del __casatasks
    except:
        casaversion = ''

    if casaversion !='':
        casaversion = '_' + casaversion
    if not isinstance(indict, dict):
        print("indict is not a dict. Saved file may not be in correct format")
    nestedDict={}
    nestedDict[topkey]=indict
    print("Saving %s dictionaries", len(indict))
    if outformat == 'pickle':
        # writing to pickle: note if writing this way (without protocol=2)
        # in casa6 and read in casa5 it will fail
        with open(outfilename+casaversion+'.pickle', 'wb') as outf:
            pickle.dump(nestedDict, outf)
    elif outformat== 'JSON':
        with open(outfilename+casaversion+'.json', 'w') as outf:
            # ensure np.int64 is converted to int
            json.dump(nestedDict, outf, default=convert_numpy_int)
    else:
        print("no saving with format:", outformat)

def modify_dict(output=None, testname=None, parallel=None):
    ''' Modified test_dict constructed by casatestutils add_to_dict to include only
        the task commands executed and also add self.parallel value to the dictionary.
        The cube imaging cases usually have if-else conditional based on parallel mode is on or not
        to trigger different set of tclean commands.
        Assumption: self.parallel is used to trigger different tclean commands at iter1 step.
        For self.parallel=True, iter1 has two tclean commands (2nd and 3rd tclean commands within
        each relevante test(cube) and so in test_dict['taskcall'], 1st(iter0) and 2nd and 3rd commands
        are the ones acutually executed and should remove 4th (self.parallel=False) case.
    '''
    if testname in output:
        if 'taskcall' in output[testname] and len(output[testname]['taskcall'])==3:
            if parallel:
                # 0,1,2th in the list are used pop last one
                output[testname]['taskcall'].pop()
            else:
                output[testname]['taskcall'].pop(1)
                #output[testname]['taskcall'].pop(1)
        output[testname]['self.parallel']=parallel

def remove_prefix(string, prefix):
    ''' Remove a specified prefix string from string '''
    return string[string.startswith(prefix) and len(prefix):]


def extract_field_centers(vislist, scanlist):
    """
    Extract field centers of multi-pointing data (accept multiple MSs in a list)
    It will combine the field centers found in each MS and the directions are check
    for duplication so that only unique directions are returned.   

    Returns a list containing direction strings
     """

    field_dir_list = []
    for index, vis in enumerate(vislist):
        _myms.open(vis)
        _myms.msselect({'scan':scanlist[index]})
        fieldids = numpy.unique(_myms.getdata(['field_id'])['field_id'])
        #print(f"{vis}:{len(fieldids)}")
        #print(fieldids)
        for fld in fieldids:
            mdir = _myms.getfielddirmeas('PHASE_DIR', fld)
            dirstr = str(_myqa.time(mdir['m0'], prec=9)[0]) + ',' + str(_myqa.angle(mdir['m1'], prec=9)[0])
            if dirstr not in field_dir_list:
                field_dir_list.append(dirstr)
        _myms.close()
    return field_dir_list

def generate_region_strings(direction_str_list, region_type='circle', size=None, pa=0.0):
    """
    Generate region strings for the field centers extracted from the MSs.
    The type can be 'circle' or 'ellipse' and size is the radius or axes of the region.
    size : list of strings with units indicating a radius for circle or major and minor 
    axes for ellipse  
    pa : position anble for ellipse in degrees (default = 0.0 deg)
    Returns a list of region strings.
    """
    region_strings = []
    for dir_str in direction_str_list:
        if region_type == 'circle':
            if isinstance(size, list):
                size = size[0]
            if not isinstance(size, str):
                raise ValueError("For type 'circle', size should be a string with units (e.g., '0.5arcsec').")
            region_strings.append(f'circle[[{dir_str}], {size}]')
        elif region_type == 'ellipse':
            if len(size) != 2:
                raise ValueError("For type 'ellipse', size should be a list of two values [major, minor].")
            region_strings.append(f'ellipse[[{dir_str}], [{size[0]}, {size[1]}], {pa}]')
        else:
            raise ValueError("Unsupported region type. Use 'circle' or 'ellipse'.")
    return region_strings
