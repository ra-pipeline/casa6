#########################################################################
# test_task_exportantab.py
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
# CASR ticket: https://open-jira.nrao.edu/browse/CASR-682
# CAS ticket: https://open-jira.nrao.edu/browse/CAS-14893
#
# Based on the requirements listed in casadocs found here:
# https://casadocs.readthedocs.io/en/stable/api/tt/casatasks.calibration.exportantab.html
#
##########################################################################
import os
import sys
import shutil
import unittest

from casatools import ctsys, msmetadata, table
from casatasks import exportantab, appendantab, split
from casatasks.private import task_exportantab

datapath = ctsys.resolve("unittest/exportantab/")


msmd = msmetadata()
tb = table()


class ExportANTABUtils_tests(unittest.TestCase):

    vis = "ba160d.split.test.ms"
    antab = "test.antab"

    @classmethod
    def setUpClass(cls):
        shutil.copytree(os.path.join(datapath, cls.vis), cls.vis)

    @classmethod
    def tearDownClass(cls):
        if os.path.exists(cls.vis):
            shutil.rmtree(cls.vis)

    def test_split_antenna_input(self):
        antenna = "BR,FD,8;7,3; 4,  6"
        expected = ["BR", "FD", "8", "7", "3", "4", "6"]
        output = task_exportantab._split_antenna_input(antenna)
        self.assertEqual(
            output,
            expected,
            msg="_split_antenna_input output does not match expectation",
        )

    def test_parse_antenna(self):
        antenna = "BR,FD,8;7,3"
        expected_antenna_ids = [0, 1, 3, 7, 8]
        expected_antenna_names = ["BR", "FD", "KP", "OV", "PT"]

        msmd.open(self.vis)
        output = task_exportantab._parse_antenna(msmd, antenna)
        msmd.close()

        self.assertEqual(
            output["antenna_ids"],
            expected_antenna_ids,
            msg="_parse_antenna antenna_ids output does not match expectation",
        )
        self.assertEqual(
            output["antenna_names"],
            expected_antenna_names,
            msg="_parse_antenna antenna_names output does not match expectation",
        )

    def test_parse_spws(self):
        expected_spws = [0, 1, 2, 3]

        msmd.open(self.vis)
        output = task_exportantab._parse_spws(msmd)
        msmd.close()

        self.assertEqual(
            output["spw_ids"].tolist(),
            expected_spws,
            msg="_parse_spws output does not match expectation",
        )

        expected_spws = [0, 1]
        outputvis = "parse_spw.ms"
        split(vis=self.vis, outputvis=outputvis, datacolumn="DATA", spw="1,3")
        msmd.open(outputvis)
        output = task_exportantab._parse_spws(msmd)
        msmd.close()
        # Clean up.
        if os.path.exists(outputvis):
            shutil.rmtree(outputvis)

        self.assertEqual(
            output["spw_ids"].tolist(),
            expected_spws,
            msg="_parse_spws output does not match expectation after split",
        )

    def test_parse_polarization(self):
        expected = ["R", "L"]

        output = task_exportantab._parse_polarization(self.vis)

        self.assertEqual(output.tolist(), expected)

        expected = ["L"]
        outputvis = "parse_spw.ms"
        split(vis=self.vis, outputvis=outputvis, datacolumn="DATA", correlation="LL")
        output = task_exportantab._parse_polarization(outputvis)
        # Clean up.
        if os.path.exists(outputvis):
            shutil.rmtree(outputvis)

        self.assertEqual(output.tolist(), expected)


class ExportANTAB_tests(unittest.TestCase):

    vis = "ba160d.split.test.ms"
    antab = "test.antab"

    def setUp(self):
        shutil.copytree(os.path.join(datapath, self.vis), self.vis)

    def tearDown(self):
        if os.path.exists(self.vis):
            shutil.rmtree(self.vis)
        if os.path.exists(self.antab):
            os.remove(self.antab)

    def test_invalid_mode(self):
        with self.assertRaises(ValueError, msg="No exception raised for invalid mode"):
            exportantab(vis=self.vis, antab=self.antab, mode="invalid")

    def test_antab_write_permissions(self):
        with self.assertRaises(
            (PermissionError, OSError),
            msg="No exception raised for antab pointing to file without write permissions",
        ):
            exportantab(vis=self.vis, antab=f"/{self.antab}")

    def test_antab_write_inexistent_path(self):
        with self.assertRaises(
            FileNotFoundError,
            msg="No exception raised for antab pointing to a directory that does not exist",
        ):
            exportantab(vis=self.vis, antab=f"i_do_not_exist/{self.antab}")

    def test_antab_no_gain_curve(self):
        if os.path.exists(f"{self.vis}/GAIN_CURVE"):
            shutil.rmtree(f"{self.vis}/GAIN_CURVE")
        with self.assertRaises(
            ValueError,
            msg="No exception raised when trying to export a gain curve that does not exist",
        ):
            exportantab(vis=self.vis, antab=self.antab, write_gc=True)

    def test_antab_no_syscal(self):
        if os.path.exists(f"{self.vis}/SYSCAL"):
            shutil.rmtree(f"{self.vis}/SYSCAL")
        with self.assertRaises(
            RuntimeError,
            msg="No exception raised when trying to export a system temperature that does not exist",
        ):
            exportantab(vis=self.vis, antab=self.antab, write_tsys=True)

    def test_antab_overwrite(self):
        unexpected = "I'm not empty anymore!"
        with open(self.antab, "w") as out:
            out.write(unexpected)

        with open(self.antab, "r") as inp:
            lines = inp.readlines()
        self.assertEqual([unexpected], lines, msg="This test is meaningless")

        exportantab(vis=self.vis, antab=self.antab, overwrite=True)
        with open(self.antab, "r") as inp:
            antab_lines = inp.readlines()
        self.assertNotEqual([unexpected], antab_lines, msg="Overwrite did not work")

        with self.assertRaises(
            IOError, msg="No exception raised when trying to overwrite an existing file"
        ):
            exportantab(vis=self.vis, antab=self.antab, overwrite=False)

    def test_antab_antenna(self):
        antenna = "BR, FD, PT"
        exportantab(vis=self.vis, antab=self.antab, overwrite=True, antenna=antenna)
        with open(self.antab, "r") as inp:
            antab_lines = inp.readlines()

        found_antennas = []
        for line in antab_lines:
            if line.startswith("! Antenna"):
                print(line)
                found_antennas.append(line.split(" ")[2])
        self.assertEqual(
            antenna, ", ".join(found_antennas), msg="Antenna selection failed"
        )

        with self.assertRaises(
            RuntimeError, msg="No exception raised for invalid antenna selection"
        ):
            exportantab(vis=self.vis, antab=self.antab, overwrite=True, antenna="ngGBT")

    def test_antab_split_mode(self):
        expected_files = [f"{self.antab}.tsys", f"{self.antab}.gc"]
        exportantab(vis=self.vis, antab=self.antab, mode="split")

        for file in expected_files:
            self.assertTrue(os.path.exists(file))
            # Clean up.
            os.remove(file)

    def test_antab_antenna_mode(self):

        msmd.open(self.vis)
        antenna_dict = task_exportantab._parse_antenna(msmd, "")
        msmd.close()
        expected_files = [
            f"{self.antab}.{antenna}" for antenna in antenna_dict["antenna_names"]
        ]

        exportantab(vis=self.vis, antab=self.antab, mode="antenna")

        for file in expected_files:
            self.assertTrue(os.path.exists(file))
            # Clean up.
            os.remove(file)

    def test_antab_splitantenna_mode(self):

        msmd.open(self.vis)
        antenna_dict = task_exportantab._parse_antenna(msmd, "")
        msmd.close()
        expected_files = [
            f"{self.antab}.{t}.{antenna}"
            for t in ["tsys", "gc"]
            for antenna in antenna_dict["antenna_names"]
        ]

        exportantab(vis=self.vis, antab=self.antab, mode="split-antenna")

        for file in expected_files:
            self.assertTrue(os.path.exists(file))
            # Clean up.
            os.remove(file)

    def test_exportantab(self):
        expected = {
            "PT": {
                "INDEX": "TSYS PT FT = 1.0 INDEX='R1', 'R2', 'R3', 'R4', 'L1', 'L2', 'L3', 'L4'\n",
                "GAIN": "GAIN PT ALTAZ DPFU = 0.12,0.11 FREQ = 14915.75,15035.75 POLY = 1,-0.0001604 / ! SPW=0\n",
                "TSYS1": "179 04:08:43.00 76.47 73.16 75.58 85.44 46.94 38.65 48.43 54.89\n",
            },
            "BR": {
                "INDEX": "TSYS BR FT = 1.0 INDEX='R1', 'R2', 'R3', 'R4', 'L1', 'L2', 'L3', 'L4'\n",
                "GAIN": "GAIN BR ALTAZ DPFU = 0.11,0.10 FREQ = 14915.75,15035.75 POLY = 1,-0.0005401 / ! SPW=0\n",
                "TSYS1": "179 04:08:43.00 128.85 129.51 136.71 143.16 170.13 172.12 186.75 194.69\n",
            },
        }

        exportantab(vis=self.vis, antab=self.antab)

        with open(self.antab, "r") as out:
            lines = out.readlines()
        lines_iter = iter(lines)

        antenna = ""
        gain1 = False
        tsys1 = False
        for line in lines_iter:
            if line.startswith("! Antenna"):
                antenna = line.split(" ")[2]
                gain1 = True
            if antenna in expected.keys():
                if line.startswith(f"GAIN {antenna}") and gain1:
                    self.assertEqual(line, expected[antenna]["GAIN"])
                    gain1 = False
                if line.startswith(f"TSYS {antenna}"):
                    tsys1 = True
                    next(lines_iter, None)
                    next(lines_iter, None)
                    continue
                if tsys1:
                    self.assertEqual(line, expected[antenna]["TSYS1"])
                    tsys1 = False

    def test_roundtrip(self):
        outvis = "test.ms"
        exportantab(vis=self.vis, antab=self.antab)
        appendantab(vis=self.vis, outvis=outvis, antab=self.antab)
        if os.path.exists(outvis):
            shutil.rmtree(outvis)


if __name__ == "__main__":
    unittest.main()
