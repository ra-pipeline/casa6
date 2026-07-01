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
from casatasks import zenithdelaycal, applycal, vishead

tblocal = table()

datapath = ctsys.resolve('unittest/zenithdelaycal/')


class ZenithDelayCal_tests(unittest.TestCase):
    prefix = "BA160B"
    msfile = prefix + ".test_split.MS"
    mbdtable = prefix + ".mbd"
    caltable = prefix + ".zen"
    refant = "PT"

    def setUp(self):
        shutil.copytree(os.path.join(datapath, self.msfile), self.msfile)
        shutil.copytree(os.path.join(datapath, self.mbdtable), self.mbdtable)

    def tearDown(self):
        shutil.rmtree(self.msfile)
        shutil.rmtree(self.mbdtable)
        shutil.rmtree(self.caltable)

    def test_defaults(self):
        """
        Test solver with default arguments.
        """
        zenithdelaycal(self.msfile, 
                       caltable=self.caltable, 
                       mbdtable=self.mbdtable, 
                       refant=self.refant)

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol('FPARAM')
        tblocal.close()
        self.assertAlmostEqual(fp[0,0,0], -5.0662640749266075e-11)
        self.assertAlmostEqual(fp[1,0,0], 1.422743114997977e-14)
        # Second order atmos term is zero.
        self.assertTrue(np.all(fp[2,:,:] == 0.0))
        # First and second order clock terms are zero.
        self.assertTrue(np.all(fp[[4,5,7,8],:,:] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3,4,5],0,:] == fp[[6,7,8],0,:]))

    def test_clock_linear(self):
        """
        Linear polynomial for clock term.
        """
        zenithdelaycal(self.msfile,
                       caltable=self.caltable,
                       mbdtable=self.mbdtable,
                       refant=self.refant,
                       clock_polynomial_order=1,)

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol('FPARAM')
        tblocal.close()
        self.assertAlmostEqual(fp[0,0,0], -7.162025833507002e-11)
        self.assertAlmostEqual(fp[1,0,0], 6.716763918061114e-14)
        self.assertAlmostEqual(fp[4,0,0], -1.0883988480446527e-13)
        # Second order atmos term is zero.
        self.assertTrue(np.all(fp[2,:,:] == 0.0))
        # Second order clock terms are zero.
        self.assertTrue(np.all(fp[[5,8],:,:] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3,4,5],0,:] == fp[[6,7,8],0,:]))

    def test_clock_quadratic(self):
        """
        Quadratic polynomial for clock term.
        """
        zenithdelaycal(self.msfile,
                       caltable=self.caltable,
                       mbdtable=self.mbdtable,
                       refant=self.refant,
                       clock_polynomial_order=2,)

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol('FPARAM')
        tblocal.close()
        self.assertAlmostEqual(fp[0,0,0], -7.079081765226647e-11)
        self.assertAlmostEqual(fp[1,0,0], 6.620500995297915e-14)
        self.assertAlmostEqual(fp[3,0,0], 1.9271534368314747e-10)
        self.assertAlmostEqual(fp[4,0,0], -1.0297439848516374e-13)
        self.assertAlmostEqual(fp[5,0,0], -3.961638338179178e-19)
        # Second order atmos term is zero.
        self.assertTrue(np.all(fp[2,:,:] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3,4,5],0,:] == fp[[6,7,8],0,:]))

    def test_atmos_const(self):
        """
        Constant offset for atmospheric term.
        """
        zenithdelaycal(self.msfile,
                       caltable=self.caltable,
                       mbdtable=self.mbdtable,
                       refant=self.refant,
                       atmospheric_polynomial_order=0,)

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol('FPARAM')
        tblocal.close()
        self.assertAlmostEqual(fp[0,0,0], -4.127745367732416e-11)
        # First and second order atmos terms are zero.
        self.assertTrue(np.all(fp[[1,2],:,:] == 0.0))
        # First and second order clock terms are zero.
        self.assertTrue(np.all(fp[[4,5,7,8],:,:] == 0.0))
        # Clock for pol1 is the same as for pol0.
        # This might break once we solve for both pols.
        self.assertTrue(np.all(fp[[3,4,5],0,:] == fp[[6,7,8],0,:]))

    def test_plot_files(self):
        """
        Check that plot files are generated when requested.
        """
        zenithdelaycal(self.msfile,
                       caltable=self.caltable,
                       mbdtable=self.mbdtable,
                       refant=self.refant,
                       plot_delay_solution=True,)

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
        zenithdelaycal(self.msfile,
                       caltable=self.caltable,
                       mbdtable=self.mbdtable,
                       refant=self.refant,
                       antenna="0," + self.refant)

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol('FPARAM')
        tblocal.close()
        self.assertEqual(fp.shape, (9, 1, 2))

    def test_airmass_model(self):
        """
        Check that airmass model is applied.
        """
        zenithdelaycal(self.msfile,
                       caltable=self.caltable,
                       mbdtable=self.mbdtable,
                       refant=self.refant,
                       atmospheric_delay_model="secant cubed",)

        self.assertTrue(os.path.exists(self.caltable))
        tblocal.open(self.caltable)
        fp = tblocal.getcol('FPARAM')
        am = tblocal.getkeyword("AMassMod")
        tblocal.close()
        self.assertEqual(fp.shape, (9, 1, 7))
        self.assertAlmostEqual(fp[0,0,0], -2.6606297460346484e-12)
        self.assertAlmostEqual(fp[1,0,0], 7.994511195964738e-18)
        self.assertTrue(np.all(fp[2,0,:] == 0.0))
        self.assertTrue(am == "secant cubed")

    def test_field_selection(self):
        
        vhd = vishead(self.msfile, mode="list", listitems="field")
        fields = ",".join(vhd["field"][0][1:-2])
        zenithdelaycal(self.msfile,
                       caltable=self.caltable,
                       mbdtable=self.mbdtable,
                       refant=self.refant,
                       field=fields,)


class ZenithDelayCal_applycal_tests(unittest.TestCase):
    """
    Tests for applycal.
    """
    
    prefix = "BA160B"
    msfile = prefix + ".test_split.MS"
    mbdtable = prefix + ".mbd"
    caltable = prefix + ".zen"
    refant = "PT"

    def setUp(self):
        shutil.copytree(os.path.join(datapath, self.msfile), self.msfile)
        shutil.copytree(os.path.join(datapath, self.caltable), self.caltable)

    def tearDown(self):
        shutil.rmtree(self.msfile)
        shutil.rmtree(self.caltable)

    def test_applycal_zenithdelaycal(self):

        applycal(self.msfile, gaintable=self.caltable, spwmap=[0]*4)


if __name__ == '__main__':
    unittest.main()
