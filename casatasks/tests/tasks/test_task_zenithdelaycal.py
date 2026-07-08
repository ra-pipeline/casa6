#########################################################################
# test_task_fringefit.py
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
# https://casadocs.readthedocs.io/en/stable/api/tt/casatasks.calibration.zenithdelaycal.html
#
##########################################################################
import os
import sys
import shutil
import unittest
import numpy as np

from casatools import ms, ctsys, table
from casatasks import zenithdelaycal, applycal, rmtables

tblocal = table()

datapath = ctsys.resolve("unittest/zenithdelaycal/")


class ZenithDelayCal_tests(unittest.TestCase):
    prefix = "ba160d"
    msfile = prefix + ".split.single.ms"
    mbdtable = prefix + ".mbd"
    caltable = prefix + ".zen"
    refant = "PT"
    nant = 3  # Number of antennas in msfile.

    reference_caltable = os.path.join(
        datapath, f"zenithdelaycal_reference/{prefix}.zen"
    )

    def setUp(self):
        shutil.copytree(os.path.join(datapath, self.msfile), self.msfile)
        shutil.copytree(os.path.join(datapath, self.mbdtable), self.mbdtable)

    def tearDown(self):
        rmtables([self.msfile, self.mbdtable, self.caltable])

    def test_defaults(self):
        """
        Test solver with default arguments.
        """
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
        )

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol("FPARAM")
        tblocal.close()
        # Convert to ns for testing.
        fp *= 1e9
        # Load expected caltable.
        reference_caltable = os.path.join(
            datapath, f"zenithdelaycal_reference/{self.prefix}.zen"
        )
        tblocal.open(reference_caltable)
        fp_expected = tblocal.getcol("FPARAM")
        tblocal.close()
        fp_expected *= 1e9
        # Compare tables.
        self.assertTrue(np.all(np.isclose(fp, fp_expected)))
        # Second order atmos term is zero.
        self.assertTrue(np.all(fp[2, :, :] == 0.0))
        # First and second order clock terms are zero.
        self.assertTrue(np.all(fp[[4, 5, 7, 8], :, :] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3, 4, 5], 0, :] == fp[[6, 7, 8], 0, :]))

    def test_clock_linear(self):
        """
        Linear polynomial for clock term.
        """
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
            clock_polynomial_order=1,
        )

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol("FPARAM")
        tblocal.close()
        fp *= 1e9
        # Load expected caltable.
        reference_caltable = os.path.join(
            datapath, f"zenithdelaycal_reference/{self.prefix}.zen.c1"
        )
        tblocal.open(reference_caltable)
        fp_expected = tblocal.getcol("FPARAM")
        tblocal.close()
        fp_expected *= 1e9
        # Compare tables.
        self.assertTrue(np.all(np.isclose(fp, fp_expected)))
        # Second order atmos term is zero.
        self.assertTrue(np.all(fp[2, :, :] == 0.0))
        # Second order clock terms are zero.
        self.assertTrue(np.all(fp[[5, 8], :, :] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3, 4, 5], 0, :] == fp[[6, 7, 8], 0, :]))

    def test_clock_quadratic(self):
        """
        Quadratic polynomial for clock term.
        """
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
            clock_polynomial_order=2,
        )

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol("FPARAM")
        tblocal.close()
        fp *= 1e9
        # Load expected caltable.
        reference_caltable = os.path.join(
            datapath, f"zenithdelaycal_reference/{self.prefix}.zen.c2"
        )
        tblocal.open(reference_caltable)
        fp_expected = tblocal.getcol("FPARAM")
        tblocal.close()
        fp_expected *= 1e9
        # Compare tables.
        self.assertTrue(np.all(np.isclose(fp, fp_expected)))
        # Second order atmos term is zero.
        self.assertTrue(np.all(fp[2, :, :] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3, 4, 5], 0, :] == fp[[6, 7, 8], 0, :]))

    def test_atmos_const(self):
        """
        Constant offset for atmospheric term.
        """
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
            atmospheric_polynomial_order=0,
        )

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol("FPARAM")
        tblocal.close()
        fp *= 1e9
        # Load expected caltable.
        reference_caltable = os.path.join(
            datapath, f"zenithdelaycal_reference/{self.prefix}.zen.a0"
        )
        tblocal.open(reference_caltable)
        fp_expected = tblocal.getcol("FPARAM")
        tblocal.close()
        fp_expected *= 1e9
        # Compare tables.
        self.assertTrue(np.all(np.isclose(fp, fp_expected)))
        # First and second order atmos terms are zero.
        self.assertTrue(np.all(fp[[1, 2], :, :] == 0.0))
        # First and second order clock terms are zero.
        self.assertTrue(np.all(fp[[4, 5, 7, 8], :, :] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3, 4, 5], 0, :] == fp[[6, 7, 8], 0, :]))

    def test_plot_files(self):
        """
        Check that plot files are generated when requested.
        """
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
            plot_delay_solution=True,
        )

        self.assertTrue(os.path.exists("zenithdelaycal_delay_plot_ant_PT.png"))

        # Cleanup.
        for filename in os.listdir("."):
            if filename.endswith(".png"):
                full_path = os.path.join(".", filename)
                os.remove(full_path)

    def test_antenna_selection(self):
        """
        Check that antenna selection restricts the output.
        """
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
            antenna="0," + self.refant,
        )

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol("FPARAM")
        tblocal.close()
        self.assertEqual(fp.shape, (9, 1, 2))

    def test_airmass_model(self):
        """
        Check that airmass model is applied.
        """
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
            atmospheric_delay_model="secant cubed",
        )

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol("FPARAM")
        am = tblocal.getkeyword("AMassMod")
        tblocal.close()
        fp *= 1e9
        # Load expected caltable.
        reference_caltable = os.path.join(
            datapath, f"zenithdelaycal_reference/{self.prefix}.zen.secant_cubed"
        )
        tblocal.open(reference_caltable)
        fp_expected = tblocal.getcol("FPARAM")
        tblocal.close()
        fp_expected *= 1e9
        # Compare tables.
        self.assertTrue(np.all(np.isclose(fp, fp_expected)))
        self.assertEqual(fp.shape, (9, 1, self.nant))
        self.assertTrue(np.all(fp[2, 0, :] == 0.0))
        self.assertTrue(am == "secant cubed", "Airmass model is not secant cubed")

    def test_field_selection(self):

        # vhd = vishead(self.msfile, mode="list", listitems="field")
        # The above returns all fields in the original MS...
        # fields = ",".join(vhd["field"][0][1:-2])
        field = "J2253+16"
        zenithdelaycal(
            self.msfile,
            caltable=self.caltable,
            mbdtable=self.mbdtable,
            refant=self.refant,
            field=field,
        )


class ZenithDelayCal_applycal_tests(unittest.TestCase):
    """
    Tests for applycal.
    """

    prefix = "ba160d"
    msfile = prefix + ".split.single.ms"
    mbdtable = prefix + ".mbd"
    caltable = prefix + ".zen"
    refant = "PT"

    def setUp(self):
        shutil.copytree(os.path.join(datapath, self.msfile), self.msfile)
        shutil.copytree(
            os.path.join(datapath, f"zenithdelaycal_reference/{self.caltable}"),
            self.caltable,
        )

    def tearDown(self):
        rmtables([self.msfile, self.caltable])

    def test_applycal_zenithdelaycal(self):

        applycal(self.msfile, gaintable=self.caltable, spwmap=[0] * 4, flagbackup=False)

        # Compare delay in data and corrected.
        tblocal.open(self.msfile)
        data = tblocal.getcol("DATA")
        corr = tblocal.getcol("CORRECTED_DATA")
        desc = tblocal.getcol("DATA_DESC_ID")
        tblocal.close()
        nspw = len(set(desc))  # # SPWs
        nchn = data.shape[1]  # # channels
        # Compute a time average of the visibilities.
        raw_spec = np.zeros((nspw, nchn), dtype=complex)
        cor_spec = np.zeros((nspw, nchn), dtype=complex)
        for i in range(4):
            mask = desc == i
            raw_spec[i, :] = np.average(data[0, :, mask], axis=0)
            cor_spec[i, :] = np.average(corr[0, :, mask], axis=0)
        raw_phase = np.angle(raw_spec).flatten()
        cor_phase = np.angle(cor_spec).flatten()
        # Fir a straight line to compare the slopes.
        x = np.arange(nspw * nchn)
        # Ignore edge channels.
        s = slice(2, -2)
        pfit_raw = np.polyfit(x[s], raw_phase[s], 1)
        pfit_cor = np.polyfit(x[s], cor_phase[s], 1)
        # Compare!
        # Corrected delay is less than in data.
        self.assertTrue(
            abs(pfit_cor[0]) < abs(pfit_raw[0]), "Corrected delay is larger than raw."
        )
        # Test for an absolute value of the delay.
        self.assertTrue(
            abs(pfit_cor[0]) < 2e-2, "Corrected delay is greater than 2e-2 deg."
        )


unittest.addModuleCleanup(ZenithDelayCal_tests.tearDown)
unittest.addModuleCleanup(ZenithDelayCal_applycal_tests.tearDown)


if __name__ == "__main__":
    unittest.main()
