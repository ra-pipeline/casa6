#########################################################################
# test_task_bandpass.py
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
#
# Based on the requirements listed in casadocs found here:
# https://casadocs.readthedocs.io/en/stable/api/tt/casatasks.calibration.bandpass.html
#
##########################################################################
import os
import shutil
import numpy as np
import unittest

from casatools import ctsys, table
from casatasks import bandpass, flagdata
from casatestutils import testhelper as th

""" Python unit tests for the bandpass task

These tests will only verify if the bandpass calibration
tables created for an MS and an MMS agree. These are
not full unit tests for the bandpass task.
"""

datapath = ctsys.resolve("unittest/bandpass/")

# Pick up alternative data directory to run tests on MMSs
testmms = False
if "TEST_DATADIR" in os.environ:
    DATADIR = str(os.environ.get("TEST_DATADIR")) + "/bandpass/"
    if os.path.isdir(DATADIR):
        testmms = True
        datapath = DATADIR
    else:
        print("WARN: directory " + DATADIR + " does not exist")

print("bandpass tests will use data from " + datapath)


def fetch_cparam(caltable):
    tb = table()

    tb.open(caltable)
    # ant1 = tb.getcol("ANTENNA1")
    ant2 = tb.getcol("ANTENNA2")
    cparam = tb.getcol("CPARAM")
    flags = tb.getcol("FLAG")
    tb.close()
    refant = np.unique(ant2)[0]
    return cparam, flags, refant


def fetch_bandpass_for_ant(caltable, ant):
    tb = table()

    tb.open(caltable)
    ant1 = tb.getcol("ANTENNA1")
    cparam = tb.getcol("CPARAM")
    flags = tb.getcol("FLAG")
    snr = tb.getcol("SNR")
    tb.close()
    ant_sele = ant1 == ant
    return cparam[:, :, ant_sele], snr[:, :, ant_sele]


def wrap_to_pi(angle):
    return (angle + np.pi) % (2 * np.pi) - np.pi


def compare_to_tol(value_1, flag_1, value_2, flag_2, tol):
    # Tolerances evaluated in RMSes
    with np.errstate(invalid="ignore"):
        raw_comp = np.abs((value_1 - value_2) / value_1)
    flag_sel = np.logical_and(~flag_1, ~flag_2)
    finite_sel = np.isfinite(raw_comp)
    full_sel = np.logical_and(flag_sel, finite_sel)
    n_valid = np.sum(full_sel)

    if n_valid == 0:
        max_diff = 0
        rms = 0
    else:
        max_diff = np.max(raw_comp[full_sel])
        rms = np.sqrt(np.mean(np.square(raw_comp[full_sel])))

    passed = rms < tol
    return passed, max_diff, rms


def compare_bpass_tables(bpass_1, bpass_2, amp_tol, phase_tol):

    cparam_1, flag_1, refant_1 = fetch_cparam(bpass_1)
    cparam_2, flag_2, refant_2 = fetch_cparam(bpass_2)

    refant_1_phase = np.angle(cparam_1[:, :, refant_1])
    refant_2_phase = np.angle(cparam_2[:, :, refant_2])

    if cparam_1.size != cparam_2.size:
        msg = f"Different sized for the solved bandpasses in {bpass_1} and {bpass_2}"
        return False, msg

    failed = []
    passed = True
    max_amp_diff = -1e34
    max_pha_diff = -1e34
    max_amp_rms = -1e34
    max_pha_rms = -1e34

    for ant_id in range(cparam_1.shape[2]):
        for ipol in range(cparam_1.shape[0]):
            amp_1 = np.abs(cparam_1[ipol, :, ant_id])
            amp_2 = np.abs(cparam_2[ipol, :, ant_id])
            pha_1 = wrap_to_pi(
                np.angle(cparam_1[ipol, :, ant_id]) - refant_1_phase[ipol, :]
            )
            pha_2 = wrap_to_pi(
                np.angle(cparam_2[ipol, :, ant_id]) - refant_2_phase[ipol, :]
            )
            amp_close, amp_diff, amp_rms = compare_to_tol(
                amp_1, flag_1[ipol, :, ant_id], amp_2, flag_2[ipol, :, ant_id], amp_tol
            )
            pha_close, pha_diff, pha_rms = compare_to_tol(
                pha_1,
                flag_1[ipol, :, ant_id],
                pha_2,
                flag_2[ipol, :, ant_id],
                phase_tol,
            )
            this_ant_pol_passed = amp_close and pha_close
            if not this_ant_pol_passed:
                failed.append(
                    f"ant={ant_id}, pol={ipol}, amp_diff={amp_diff:.3e}, phase_diff={pha_diff:.3e}"
                )
            passed = passed and this_ant_pol_passed
            max_amp_diff = np.max((max_amp_diff, amp_diff))
            max_pha_diff = np.max((max_pha_diff, pha_diff))
            max_amp_rms = np.max((max_amp_rms, amp_rms))
            max_pha_rms = np.max((max_pha_rms, pha_rms))

    max_diff = [max_amp_diff, max_pha_diff]
    max_rms = [max_amp_rms, max_pha_rms]

    msg = f"Comparison between {bpass_1} and {bpass_2} failed for\n: {'; '.join(failed)}\n\nMax amp diff = {max_amp_diff:.3e}, Max phase diff = {max_pha_diff:.3e}\nMax amp RMS = {max_amp_rms:.3e}, Max phase RMS = {max_pha_rms:.3e}\n"

    return passed, msg, max_diff, max_rms


def make_caltable_name(root, solmode):
    if solmode == "":
        caltable = os.path.join(datapath, f"{root}-L2.bpass")
    elif solmode == "R":
        caltable = os.path.join(datapath, f"{root}-L2R.bpass")
    else:
        caltable = os.path.join(datapath, f"{root}-{solmode}.bpass")
    return caltable


# Base class which defines setUp functions
# for importing different data sets
class test_base(unittest.TestCase):

    def cleanUp(self):
        shutil.rmtree(self.msfile, ignore_errors=True)
        os.system("rm -rf " + self.msfile + ".bcal")

    def setUp_ngc5921(self):

        # Input names
        prefix = "ngc5921"
        self.msfile = prefix + ".ms"
        #        if testmms:
        #            self.msfile = prefix + '.mms'

        self.reffile = os.path.join(datapath, prefix)
        self.cleanUp()

        fpath = os.path.join(datapath, self.msfile)
        if os.path.lexists(fpath):
            shutil.copytree(fpath, self.msfile)
        else:
            self.fail("Data does not exist -> " + fpath)

    def setUp_ngc4826(self):

        # Input names
        prefix = "ngc4826"
        self.msfile = prefix + ".ms"
        #        if testmms:
        #            self.msfile = prefix + '.mms'

        self.reffile = os.path.join(datapath, prefix)
        self.cleanUp()

        fpath = os.path.join(datapath, self.msfile)
        if os.path.lexists(fpath):
            shutil.copytree(fpath, self.msfile)
        else:
            self.fail("Data does not exist -> " + fpath)


class bandpass1_test(test_base):

    def setUp(self):
        self.setUp_ngc5921()

    def tearDown(self):
        if os.path.lexists(self.msfile):
            shutil.rmtree(self.msfile)

        os.system("rm -rf ngc5921*.bcal")

    def test1a(self):
        """Bandpass 1a: Create bandpass table using field=0"""
        msbcal = self.msfile + ".bcal"
        reference = self.reffile + ".ref1a.bcal"
        bandpass(
            vis=self.msfile,
            caltable=msbcal,
            field="0",
            uvrange=">0.0",
            bandtype="B",
            solint="inf",
            combine="scan",
            refant="VA15",
        )
        self.assertTrue(os.path.exists(msbcal))

        # Compare the calibration tables
        self.assertTrue(th.compTables(msbcal, reference, ["WEIGHT"]))

    def test_returnDict(self):
        """Test that the return value is a dictionary"""
        msbcal = self.msfile + ".bcal"
        res = bandpass(vis=self.msfile, caltable=msbcal)
        self.assertTrue(type(res) == dict)

    def test_dictOutputFlagged(self):
        """Test that when an spw is flagged the final data counts are zero"""
        # Flag the spw
        flagdata(vis=self.msfile, spw="0")
        # Run bandpass
        msbcal = self.msfile + ".bcal"
        res = bandpass(vis=self.msfile, caltable=msbcal)
        toCheck = ["above_minblperant", "above_minsnr", "data_unflagged"]

        for i in toCheck:
            self.assertTrue(np.all(res["solvestats"]["spw0"][i] == 0))
        self.assertTrue(np.all(res["solvestats"]["spw0"]["expected"] > 0))

    def test_dictOutputAntennaFlag(self):
        """Test that preflagging antennas shows in the output dict"""
        # Flag the antenna
        flagdata(vis=self.msfile, antenna="0")
        # Run bandpass
        msbcal = self.msfile + ".bcal"
        res = bandpass(vis=self.msfile, caltable=msbcal)
        toCheck = [
            "above_minblperant",
            "above_minsnr",
            "data_unflagged",
            "used_as_refant",
        ]

        for i in toCheck:
            self.assertTrue(np.all(res["solvestats"]["spw0"]["ant0"][i] == 0))
        self.assertTrue(np.all(res["solvestats"]["spw0"]["ant0"]["expected"] > 0))

    def test_dictBelowMinBl(self):
        """Test that results will reflect ants excluded due to missing baselines"""
        flagdata(vis=self.msfile, antenna="0~24")
        msbcal = self.msfile + ".bcal"
        res = bandpass(vis=self.msfile, caltable=msbcal)

        for i in range(25, 28):
            ant = "ant" + str(i)
            self.assertTrue(
                np.all(res["solvestats"]["spw0"][ant]["above_minblperant"] == 0)
            )


class bandpass2_test(test_base):

    def setUp(self):
        self.setUp_ngc4826()

    def tearDown(self):
        if os.path.lexists(self.msfile):
            shutil.rmtree(self.msfile)

        os.system("rm -rf ngc4826*.bcal")

    def test1b(self):
        """Bandpass 1b: Create cal tables for the MS and MMS split by spws"""
        msbcal = self.msfile + ".bcal"
        reference = self.reffile + ".ref1b.bcal"
        bandpass(
            vis=self.msfile,
            caltable=msbcal,
            uvrange=">0.0",
            field="0",
            spw="0",
            bandtype="B",
            solint="inf",
            combine="scan",
            refant="ANT5",
        )
        self.assertTrue(os.path.exists(msbcal))

        # Compare the calibration tables
        self.assertTrue(th.compTables(msbcal, reference, ["WEIGHT"]))


class bandpass_solmodes(unittest.TestCase):

    def cleanUp(self):
        # shutil.rmtree(self.msfile, ignore_errors=True)
        # os.system('rm -rf '+self.msfile+'.bcal')

        pass

    def setUp(self):
        pass

    def tearDown(self):
        pass

    def test_bandpassRecoverability(self):
        # This test is run with a high SNR and no visibility outliers
        snr = 1000
        n_ant = 27
        # With some margin
        expected_amp_rms = 2 / snr / (n_ant - 1)
        # Why the phase RMS needs to be significantly higher is not
        # well understood
        expected_phase_rms = 3 / snr

        ms_name = os.path.join(datapath, f"flat_bp_out_snr_{snr}.ms")
        ref_caltable = os.path.join(datapath, f"flat_bp_out_snr_{snr}.bpass")

        solmodes = ["", "R", "L1", "L1R"]

        for solmode in solmodes:
            caltable = make_caltable_name("results-no-outliers", solmode)

            bandpass(vis=ms_name, caltable=caltable, refant="ea10", solmode=solmode)
            passed, msg, max_diff, max_rms = compare_bpass_tables(
                ref_caltable, caltable, expected_amp_rms, expected_phase_rms
            )
            self.assertTrue(passed, msg)

    def test_bandpassNumericalStability(self):
        expected_amp_rms = 5e-6
        expected_phase_rms = 5e-6
        solmodes = ["", "R", "L1", "L1R"]

        for solmode in solmodes:
            created_caltable = make_caltable_name("results-no-outliers", solmode)
            reference_caltable = make_caltable_name("reference", solmode)

            passed, msg, max_diff, max_rms = compare_bpass_tables(
                reference_caltable,
                created_caltable,
                expected_amp_rms,
                expected_phase_rms,
            )
            self.assertTrue(passed, msg)
        return

    def test_bandpassRobustExclusion(self):
        # This test is run at modest SNR and with a hot channel to a
        # few baselines of antenna 2. This test focus on the
        # SNR of the solution for the hot channel
        hot_channel = 32
        hot_ant = 2
        ms_name = os.path.join(datapath, f"hot-chan-32-ant-2.ms")
        ref_caltable = os.path.join(datapath, f"hot-chan-32-ant-2.bpass")

        snrs = []
        solmodes = ["", "R", "L1", "L1R"]
        for solmode in solmodes:
            created_caltable = make_caltable_name("results-vis-outliers", solmode)
            bandpass(
                vis=ms_name, caltable=created_caltable, refant="ea10", solmode=solmode
            )
            new_bp, new_snr = fetch_bandpass_for_ant(created_caltable, hot_ant)
            ref_bp, ref_snr = fetch_bandpass_for_ant(ref_caltable, hot_ant)
            snrs.append(np.mean(new_snr[:, hot_channel, 0]))

        sorted_solmodes = np.array(solmodes)[np.argsort(snrs)]
        expected_sorted_solmodes = np.array(["", "L1", "R", "L1R"])
        self.assertTrue(
            np.all(sorted_solmodes == expected_sorted_solmodes),
            "SNR order for the different solmodes is not what was expected! \nexpected={expected_sorted_solmodes}\ngotten={sorted_solmodes}",
        )


if __name__ == "__main__":
    unittest.main()
