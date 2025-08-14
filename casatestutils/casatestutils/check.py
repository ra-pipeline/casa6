"""
CASA Regression Test Check Utilities

This script provides the `Check` class, which contains utility methods for verifying the existence and size of plot files and for comparing pixel values in CASA images to reference values. It is intended for use in automated regression and unit tests for CASA tasks.
"""

import os
import numpy

import casatools

tb = casatools.table()


class Check(object):
    """
    Utility class for checking image files and pixel values in CASA regression tests.

    Provides methods to validate plot file sizes and compare pixel values in images to reference values.
    """

    def __init__(self):
        """
        Initialize a Check instance with default values.
        """
        self.val = False
        self.plotSize = ""

    def check_plotfile(self, plotfileName, min_size, max_size=None):
        """
        Check if a plot file exists and its size is within the specified range.

        Args:
            plotfileName (str): Name of the plotted image file.
            min_size (int): Minimum allowed file size in bytes.
            max_size (int, optional): Maximum allowed file size in bytes.

        Returns:
            bool: True if file exists, is larger than min_size, and (if max_size is given) smaller than max_size.
        """
        if os.path.isfile(plotfileName):
            self.plotSize = os.path.getsize(plotfileName)
            print(f"{plotfileName} file size is: {self.plotSize}")
            if self.plotSize > min_size:
                self.val = True
            if max_size is not None:
                if not self.plotSize < max_size:
                    self.val = False
        return self.val

    def check_pixels(
        self, imagename="", loc=None, refval=None, rtol=1e-05, atol=1e-08
    ):
        """
        Check that selected pixels in an image match a reference value within a tolerance.

        Args:
            imagename (str): Input image file name.
            loc (str): Index of the image to compare to refval, in string list format (e.g., "20,30,2:4").
            refval (float or array-like): Reference value(s) to compare the selected pixel(s) to.
            rtol (float): Relative tolerance for numpy.isclose.
            atol (float): Absolute tolerance for numpy.isclose.

        Returns:
            bool: True if the shape and value of the refval and selected pixel(s) match within tolerance.
        """
        if not isinstance(loc, str):
            raise TypeError(
                'Please give target location in string list format "20,30,2:4"'
            )
        if os.path.exists(imagename):
            tb.open(imagename)
            image = tb.getcol("map")
            tb.close()
            if type(refval) is not type(None):
                index = []
                to_slice = loc.split(",")
                for item in to_slice:
                    if ":" not in item:
                        index.append(int(item))
                    else:
                        item_split = item.split(":")
                        index.append(
                            slice(int(item_split[0]), int(item_split[1]))
                        )
                selected_slice = image[tuple(index)]
                if numpy.shape(selected_slice) != numpy.shape(refval):
                    raise Exception(
                        "Please check that the shape of the reference and selected slice are the same"
                    )
                isequal = numpy.isclose(
                    selected_slice, refval, rtol=rtol, atol=atol
                )
                print(
                    "For pixel value check the obtained value was {}. The expected value was {} with a tolerance of {}. test success = {}.".format(
                        selected_slice, refval, atol, numpy.all(isequal == True)
                    )
                )
                return numpy.all(isequal == True)
            else:
                raise Exception(
                    "Please provide a refernce value to compare against"
                )
        else:
            raise Exception("{} Does Not Exist".format(imagename))
