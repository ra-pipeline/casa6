##########################################################################
"""
Test suite for the `check` module in `casatestutils`.

This suite tests various functionalities provided by the `check` class, including:
- Verification of plot file creation and size constraints.
- Validation of pixel values within CASA images, including single slices, multiple slices, and slice ranges.
- Handling of error cases such as missing reference values.

The tests utilize CASA tools for data handling and plotting, ensuring that the `check` utilities behave as expected
across different scenarios and data inputs.
"""

import csv
import fnmatch
import matplotlib.pyplot as plt
import numpy as np
import os
import shutil
import sys
import unittest

from casatools import ctsys
import casatools
tb = casatools.table()
from casaplotms import plotms
from casatestutils import check
from casaplotms import plotmstool as pm

# Paths for data
datapath = ctsys.resolve("unittest/plotms/")
tinyim = ctsys.resolve("unittest/imsmooth/tiny.im")


class plotms_test_base(unittest.TestCase):
    """
    Base test class providing utility methods and setup for plotms-related tests.

    Attributes:
        outputDir (str): Directory for output files, unique per process ID.
        plotfile_jpg (str): Default path for plot output.
        display (str): Environment DISPLAY variable, used to check GUI availability.
        testms (str): Name of the test measurement set.
        ms (str): Full path to the measurement set in the output directory.
    """

    outputDir="/tmp/" + str(os.getpid()) + "/"
    plotfile_jpg = "/tmp/myplot.jpg"
    display = os.environ.get("DISPLAY")
    testms  = "pm_ngc5921.ms"
    ms = os.path.join(outputDir, testms)


# ------------------------------------------------------------------------------

    def checkPlotfile(self, plotfileName, minSize, maxSize=None):
        """
        Check that the plot file exists and its size is within expected bounds.

        Args:
            plotfileName (str): Path to the plot file.
            minSize (int): Minimum expected file size in bytes.
            maxSize (int, optional): Maximum expected file size in bytes.
        """
        self.assertTrue(os.path.isfile(plotfileName), "Plot was not created")
        plotSize = os.path.getsize(plotfileName)
        print(plotfileName, 'file size is', plotSize)
        self.assertGreater(plotSize, minSize)
        if maxSize:
            self.assertLess(plotSize, maxSize)

    def checkDisplay(self):
        """
        Verify that the DISPLAY environment variable is set.

        Raises:
            AssertionError: If DISPLAY is not set, indicating GUI cannot be used.
        """
        self.assertGreater(len(self.display), 0, 'DISPLAY not set, cannot run test')

    def removePlotfile(self, plotfile=None):
        """
        Remove the specified plot file if it exists.

        Args:
            plotfile (str, optional): Path to the plot file to remove. Defaults to self.plotfile_jpg.
        """
        try:
            if not plotfile:
                plotfile = self.plotfile_jpg
            os.remove(plotfile)
        except OSError:  # "No such file or directory"
            pass

    def cleanUp(self):
        """
        Remove the output directory and its contents if it exists.
        """
        if os.path.exists(self.outputDir):
            shutil.rmtree(self.outputDir)

    def setUpData(self):
        """
        Prepare the measurement set data by copying it from the unittest data path to the output directory.

        This ensures that tests operate on a fresh copy of the data.
        """
        if not os.path.exists(self.ms):
            shutil.copytree(os.path.join(datapath, self.testms),
                self.ms, symlinks=True)

    def tearDownData(self):
        """
        Clean up data and reset plotms filename after tests.
        """
        self.cleanUp()
        pm.setPlotMSFilename("")
# ------------------------------------------------------------------------------
 
class test_check(plotms_test_base):
    ''' Test check class from casatestutils'''

    def setUp(self):
        """
        Set up test environment before each test method.

        Ensures that DISPLAY is set, prepares data, and initializes the check object.
        """
        self.checkDisplay()
        self.setUpData()
        self.ch = check.Check()

    def tearDown(self):
        """
        Clean up after each test method.
        """
        self.tearDownData()

    def test_check_plotfile_minsize(self):
        """
        Test Check Basic plot with minsize.

        Verifies that a plot file is successfully created and its size exceeds the specified minimum threshold.
        """
        self.plotfile_jpg = os.path.join(self.outputDir, "testBasic01.jpg")
        self.removePlotfile()
        # Generate plot without GUI, with high resolution
        plotms(vis=self.ms, plotfile=self.plotfile_jpg, showgui=False, highres=True)
        # Check that plot file exists and is above minimum size
        self.assertTrue(self.ch.check_plotfile(self.plotfile_jpg, 190000))

    def test_check_plotfile_maxsize(self):
        """
        Test Check Basic plot with maxsize.

        Verifies that a plot file is created and its size does not exceed the specified maximum threshold.
        """
        self.plotfile_jpg = os.path.join(self.outputDir, "testBasic01.jpg")
        self.removePlotfile()
        # Generate plot without GUI, with high resolution
        plotms(vis=self.ms, plotfile=self.plotfile_jpg, showgui=False, highres=True)
        # Print file size for debugging purposes
        print(os.path.getsize(self.plotfile_jpg))
        # Check that plot file exists and is below maximum size
        self.assertTrue(self.ch.check_plotfile(self.plotfile_jpg, 0,max_size=223000))

    def test_check_plotfile_bad_maxsize(self):
        """
        Test Check Basic plot with bad maxsize.

        Verifies that the check fails when the maximum size threshold is set below the actual file size.
        """
        self.plotfile_jpg = os.path.join(self.outputDir, "testBasic01.jpg")
        self.removePlotfile()
        # Generate plot without GUI, with high resolution
        plotms(vis=self.ms, plotfile=self.plotfile_jpg, showgui=False, highres=True)
        # Check that plot file fails the max size check when max_size is unrealistically low
        self.assertFalse(self.ch.check_plotfile(self.plotfile_jpg, 0,max_size=1))

    def test_check_pixels(self):
        """
        Test Check Pixels from single image slice.

        Opens a CASA image, extracts the first slice, and verifies that the pixel values match the reference slice.

        This validates the check_pixels method for a single slice location.
        """
        # Open Image, get first slice, return first slice matches itself
        tb.open(tinyim)
        image = tb.getcol('map')
        tb.close()

        ref = image[0]

        # Check pixels at location '0' against the reference slice with specified tolerances
        self.assertTrue(self.ch.check_pixels(imagename=tinyim, loc='0', refval=ref, rtol=1e-05, atol=1e-08))

    def test_check_pixels_multi(self):
        """
        Test Check Pixels from single image multiple slices.

        Opens a CASA image, extracts multiple slices, and verifies that the pixel values match the reference slices.

        This validates the check_pixels method for multiple slice locations.
        """
        # Open Image, get first slice, return first slice matches itself
        tb.open(tinyim)
        image = tb.getcol('map')
        tb.close()

        ref = image[tuple([0,1])]

        # Check pixels at locations '0,1' against the reference slices with specified tolerances
        self.assertTrue(self.ch.check_pixels(imagename=tinyim, loc='0,1', refval=ref, rtol=1e-05, atol=1e-08))

    def test_check_pixels_slice(self):
        """
        Test Check Pixels from single image slice range.

        Opens a CASA image, extracts a slice range, and verifies that the pixel values match the reference slice range.

        This validates the check_pixels method for slice ranges.
        """
        # Open Image, get first slice, return first slice matches itself
        tb.open(tinyim)
        image = tb.getcol('map')
        tb.close()

        ref = image[tuple([slice(0,2)])]

        # Check pixels at location '0:2' (slice range) against the reference slice range with specified tolerances
        self.assertTrue(self.ch.check_pixels(imagename=tinyim, loc='0:2', refval=ref, rtol=1e-05, atol=1e-08))

    def test_check_pixels_exception_noref(self):
        """
        Test Check Pixels throws exception for no ref.

        Verifies that the check_pixels method raises an exception when no reference value is provided,
        which is required for pixel comparison.
        """
        with self.assertRaises(Exception):
            self.ch.check_pixels(imagename=tinyim, loc='0', rtol=1e-05, atol=1e-08)


if __name__ == '__main__':
    unittest.main()
