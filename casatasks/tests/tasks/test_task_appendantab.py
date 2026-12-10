#########################################################################
# test_task_appendantab.py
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
#
#
##########################################################################
import os
import shutil
import unittest
from unittest.mock import patch

import numpy as np

from casatestutils import testhelper as th

from casatasks import appendantab, split
from casatools import ctsys, table, msmetadata

tb = table()

datapath = ctsys.resolve("unittest/appendantab")

# input data
evn_data = "idi1.ms"
evn_antab = os.path.join(datapath, "n14c3.antab")
append_data = "appendedData.ms"
evn_ref = os.path.join(datapath, "appendantab_test.ms")
data_copy = "dataCopy.ms"

vla_vis = os.path.join(datapath, "tf042b1_try2.ms")
vla_copy = "vla_copy.ms"
corrected_overwrite = "corrected_overwrite.ms"
ref_overwrite = os.path.join(datapath, "vla_appendantab_overwrite_ref.ms")
vla_antab = os.path.join(datapath, "VLBA_7GHZ_GAINS.ANTAB")


def compareGains(table, ref):
    # Compare the gain values
    print("-----------------------------")
    gains = []
    tb.open(table + "/GAIN_CURVE")
    for i in range(tb.nrows()):
        gains.extend(tb.getcell("GAIN", i))
    time_new = tb.getcol("TIME")
    tb.close()

    ref_gains = []
    tb.open(ref + "/GAIN_CURVE")
    for i in range(tb.nrows()):
        cur = tb.getcell("GAIN", i)
        ref_gains.extend(tb.getcell("GAIN", i))
    time_orig = tb.getcol("TIME")
    interval_orig = tb.getcol("INTERVAL")
    tb.close()

    if len(ref_gains) != len(gains):
        return False

    for i in range(len(gains)):
        # print("COMP: ", ref_gains[i]- gains[i])
        # print("TRUTH: ", np.isclose(ref_gains[i], gains[i], atol=1e-6))
        if not np.all(np.isclose(ref_gains[i], gains[i])):
            print("REF AND REAL DIFFER: ", ref_gains[i], gains[i])
            return False

    return True


class appendantab_test(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        pass

    def setUp(self):
        if os.path.exists(data_copy):
            shutil.rmtree(data_copy)
        shutil.copytree(os.path.join(datapath, evn_data), data_copy)

        if os.path.exists(vla_copy):
            shutil.rmtree(vla_copy)
        shutil.copytree(vla_vis, vla_copy)

    def tearDown(self):
        if os.path.exists(data_copy):
            shutil.rmtree(data_copy)

        if os.path.exists(vla_copy):
            shutil.rmtree(vla_copy)

        if os.path.exists(append_data):
            shutil.rmtree(append_data)

        if os.path.exists("secondAppend.ms"):
            shutil.rmtree("secondAppend.ms")

    @classmethod
    def tearDownClass(cls):
        if os.path.exists(data_copy):
            shutil.rmtree(data_copy)

        if os.path.exists(append_data):
            shutil.rmtree(append_data)

        if os.path.exists(corrected_overwrite):
            shutil.rmtree(corrected_overwrite)

    def test_appendAll(self):
        """Test appending both the GAIN_CURVE and SYSCAL tables"""
        appendantab(
            vis=data_copy,
            outvis=append_data,
            antab=evn_antab,
            overwrite=False,
            append_tsys=True,
            append_gc=True,
        )

        # compare to ref syscal and gain_curve table
        self.assertTrue(th.compTables(evn_ref + "/SYSCAL", append_data + "/SYSCAL", []))
        self.assertTrue(compareGains(append_data, evn_ref))

    def test_appendGainCurve(self):
        """Test appending just the GAIN_CURVE table"""
        appendantab(
            vis=data_copy,
            outvis=append_data,
            antab=evn_antab,
            overwrite=False,
            append_tsys=False,
            append_gc=True,
        )

        # make sure SYSCAL wasn't created
        self.assertFalse(os.path.exists(append_data + "/SYSCAL"))
        self.assertTrue(compareGains(append_data, evn_ref))
        self.assertTrue(
            th.compTables(
                evn_ref + "/GAIN_CURVE", append_data + "/GAIN_CURVE", ["GAIN"]
            )
        )

    def test_appendSysCal(self):
        """Test appending just the SYSCAL table"""
        appendantab(
            vis=data_copy,
            outvis=append_data,
            antab=evn_antab,
            overwrite=False,
            append_tsys=True,
            append_gc=False,
        )

        # make sure GAIN_CURVE wasn't created
        self.assertFalse(os.path.exists(append_data + "/GAIN_CURVE"))

        # compare to ref SYSCAL table
        self.assertTrue(th.compTables(evn_ref + "/SYSCAL", append_data + "/SYSCAL", []))

    def test_appendToExistingSyscal(self):
        """Test that the task appends data to an existing SYSCAL table"""
        appendantab(
            vis=data_copy,
            outvis=append_data,
            antab=evn_antab,
            overwrite=False,
            append_tsys=True,
            append_gc=False,
        )
        # Get the number of rows added
        tb.open(append_data + "/SYSCAL", nomodify=False)
        first_run = tb.nrows()

        # Change the syscal table so some antenna times dont match
        time = tb.getcol("TIME")
        time[-10:] = -1
        tb.putcol("TIME", time)
        tb.close()

        appendantab(
            vis=append_data,
            outvis="secondAppend.ms",
            antab=evn_antab,
            overwrite=False,
            append_tsys=True,
            append_gc=False,
        )
        # Get the number of rows after consecutive runs
        tb.open("secondAppend.ms/SYSCAL")
        next_run = tb.nrows()
        tb.close()

        self.assertTrue(next_run > first_run)

    def test_appendToExistingGainCurve(self):
        """Test that the task appends data to an existing GAIN_CURVE table"""
        appendantab(
            vis=data_copy,
            outvis=append_data,
            antab=evn_antab,
            overwrite=False,
            append_tsys=False,
            append_gc=True,
        )
        # Get the number of rows added
        tb.open(append_data + "/GAIN_CURVE", nomodify=False)
        first_run = tb.nrows()

        # Change the syscal table so some antenna times dont match
        time = tb.getcol("TIME")
        time[-10:] = -1
        tb.putcol("TIME", time)
        tb.close()

        appendantab(
            vis=append_data,
            outvis="secondAppend.ms",
            antab=evn_antab,
            overwrite=False,
            append_tsys=False,
            append_gc=True,
        )
        # Get the number of rows after consecutive runs
        tb.open("secondAppend.ms/GAIN_CURVE")
        next_run = tb.nrows()
        tb.close()

        self.assertTrue(next_run > first_run)

    def test_Overwrite(self):

        # Test using the data on ticket
        appendantab(
            vis=vla_copy,
            outvis=corrected_overwrite,
            antab=vla_antab,
            overwrite=True,
            append_tsys=False,
            append_gc=True,
        )

        # Check that the antenna values are correct across all spws
        tb.open(ref_overwrite + "/GAIN_CURVE")
        sens_ref = tb.getcol("SENSITIVITY")
        gain_ref = tb.getcol("GAIN")
        tb.close()

        tb.open(corrected_overwrite + "/GAIN_CURVE")
        sens = tb.getcol("SENSITIVITY")
        gain = tb.getcol("GAIN")
        tb.close()

        self.assertTrue(np.all(sens == sens_ref))
        self.assertTrue(np.all(gain == gain_ref))

    def test_singlePol(self):
        """
        Test using single polarization data.
        The test creates the single polarization data using split.
        split does not copy the GAIN_CURVE table, so we first run
        appendantab using overwrite=False. Before CAS-14827, appendantab
        would write a SENSITIVITY column with shape (2,N) regardless
        of the number of polarizations available in the MS. In this case,
        the GAIN_CURVE table needs to be modified to remove the second
        polarization (a single polarization data set would have a GAIN_CURVE table
        with a [1,Nant] array for the SENSITIVITY column). After CAS-14827
        appendantab cosistently creates a GAIN_CURVE table with SENSITIVITY
        having the expected shape from importfitsidi.
        """

        singlepolvis = "single_pol.ms"
        outvis1 = "single_pol_antab.ms"
        outvis2 = "single_pol_antab_1col.ms"

        # LCP DPFU values from the ANTAB file.
        expected = {
            "PT": {0: 0.038, 1: 0.038, 2: 0.079, 3: 0.079},
            "OV": {0: 0.107, 1: 0.107, 2: 0.123, 3: 0.123},
            "FD": {0: 0.096, 1: 0.096, 2: 0.130, 3: 0.130},
            "LA": {0: 0.097, 1: 0.097, 2: 0.217, 3: 0.217},
        }

        if os.path.exists(outvis1):
            shutil.rmtree(outvis1)
        if os.path.exists(outvis2):
            shutil.rmtree(outvis2)
        if os.path.exists(singlepolvis):
            shutil.rmtree(singlepolvis)

        split(vla_copy, singlepolvis, correlation="LL", datacolumn="DATA")

        appendantab(
            vis=singlepolvis,
            outvis=outvis1,
            antab=vla_antab,
            overwrite=False,
            append_tsys=False,
            append_gc=True,
        )

        # Change the GAIN_CURVE to have the expected shape.
        tb.close()
        tb.open(f"{outvis1}/GAIN_CURVE", nomodify=False)
        sens = tb.getcol("SENSITIVITY")
        # This is left here in case someone wanted to test against
        # CASA pre-CAS-14827 (e.g., make sure the test fails before the fix).
        if len(sens) > 1:
            col = 1
        else:
            col = 0
        tb.putcol(
            "SENSITIVITY", np.array([sens[col]])
        )  # Keep LCP value if two are available.
        tb.close()

        # Now test an equivalent case as that reported in CAS-14827
        # Overwriting the GAIN_CURVE table from an ANTAB file in a
        # single polarization MS.
        appendantab(
            vis=outvis1,
            outvis=outvis2,
            antab=vla_antab,
            overwrite=True,
            append_tsys=False,
            append_gc=True,
        )

        tb.open(f"{outvis2}/GAIN_CURVE")
        sens2 = tb.getcol("SENSITIVITY")
        antid2 = tb.getcol("ANTENNA_ID")
        spwid2 = tb.getcol("SPECTRAL_WINDOW_ID")
        tb.close()

        # The overwritten table should only have the LL values in it.
        self.assertTrue(sens2.shape == (1, 36))

        msmd = msmetadata()
        msmd.open(outvis1)
        for k, v in expected.items():
            antid = msmd.antennaids(k)
            for spw, exp_sens in v.items():
                mask = (antid2 == antid) & (spwid2 == spw)
                self.assertTrue(np.isclose(sens2[0][mask][0], exp_sens))

        # Clean up.
        if os.path.exists(outvis1):
            shutil.rmtree(outvis1)
        if os.path.exists(outvis2):
            shutil.rmtree(outvis2)
        if os.path.exists(singlepolvis):
            shutil.rmtree(singlepolvis)

    def test_FT(self):
        """
        Test for FT keyword in system temperature table.
        """
        scale = 0.8
        antennas = ["BD", "ON", "WB"]
        modified_antab_file = evn_antab + "FTmod"

        # Modify ANTAB file to have FT != 1.0
        # for ``antennas``.
        shutil.copy2(evn_antab, modified_antab_file)
        with open(modified_antab_file, "r") as file:
            lines = file.readlines()
        with open(modified_antab_file, "w") as file:
            for line in lines:
                if line.startswith("TSYS") and any(a in line for a in antennas):
                    split = line.split(" ")
                    for i, s in enumerate(split):
                        if "FT" in s:
                            split[i] = f"FT={scale}"
                    file.write(" ".join(split))
                else:
                    file.write(line)

        # Generate table with FT != 1.0
        outvis = data_copy + ".ftmod"
        appendantab(
            vis=data_copy,
            outvis=outvis,
            antab=modified_antab_file,
            overwrite=True,
            append_tsys=True,
            append_gc=False,
        )

        # Apply inverse scaling (FT).
        msmd = msmetadata()
        msmd.open(outvis)
        antids = msmd.antennaids(antennas)
        msmd.close()

        tb.open(outvis + "/SYSCAL", nomodify=False)
        tsys = tb.getcol("TSYS")
        ant = tb.getcol("ANTENNA_ID")
        tsys[:, np.isin(ant, antids)] /= scale
        tb.putcol("TSYS", tsys)
        tb.close()

        self.assertTrue(
            th.compTables(
                evn_ref + "/SYSCAL",
                outvis + "/SYSCAL",
                [],
            )
        )

        # Clean up.
        if os.path.exists(outvis):
            shutil.rmtree(outvis)


if __name__ == "__main__":
    unittest.main()
