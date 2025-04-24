import os
import numpy

import casatools
tb = casatools.table()


class Check(object):
    """
    Utility class for validating CASA test outputs.

    Provides methods to verify that generated plot files meet expected size constraints
    and that image pixel values match reference values within given tolerances.
    """

    def __init__(self):
        """
        Initialize a Check instance.

        Sets the initial validation flag to False and clears stored plot size.
        """
        self.val = False
        self.plotSize = ''

    def check_plotfile(self, plotfileName, min_size, max_size=None):
        """
        Check size of a plotfile against specified thresholds.

        Parameters:
            plotfileName (str): Path to the plot file to check.
            min_size (int): Minimum acceptable file size in bytes.
            max_size (int, optional): Maximum acceptable file size in bytes. If None, no upper limit is enforced.

        Returns:
            bool: True if the file exists and its size is greater than min_size and (if provided) less than max_size; False otherwise.

        Side effects:
            - Updates self.plotSize with the actual file size.
            - Sets self.val to reflect the pass/fail result.
        """
        # Verify that the plot file exists before checking size
        if os.path.isfile(plotfileName):
            self.plotSize = os.path.getsize(plotfileName) # Return the size, in bytes, of path.
            print('{} file size is: {}'.format(plotfileName, self.plotSize))
            if self.plotSize > min_size:
                self.val = True
            if max_size is not None:
                if not self.plotSize < max_size:
                    self.val = False

        return self.val

    def check_pixels(self, imagename='', loc=None, refval=None, rtol=1e-05, atol=1e-08):
        """
        Compare selected pixel values in a CASA image to a reference value.

        Parameters:
            imagename (str): Path to the CASA image table.
            loc (str): Comma-separated indices and slices (e.g., "x,y", "x:y", or "x,y,z:w").
            refval (array-like or scalar): Reference pixel value(s) to compare.
            rtol (float): Relative tolerance for comparison (numpy.isclose).
            atol (float): Absolute tolerance for comparison (numpy.isclose).

        Returns:
            bool: True if the selected pixel slice matches refval in shape and all values are within tolerances; False otherwise.

        Raises:
            TypeError: If loc is not provided as a string.
            Exception: If imagename does not exist, refval is None, or shapes mismatch.
        """
        # Validate parameter type for loc
        if not isinstance(loc, str):
            raise TypeError('Please give target location in string list format "20,30,2:4"')
        if os.path.exists(imagename):
            # Open CASA image as a table to read pixel data
            tb.open(imagename)
            image = tb.getcol('map')
            tb.close()
            if type(refval) is not type(None):
                # Parse loc string into integer indices and slice objects
                index = []
                to_slice = loc.split(',')
                for item in to_slice:
                    if ':' not in item:
                        index.append(int(item))
                    else:
                        item_split = item.split(':')
                        index.append(slice(int(item_split[0]), int(item_split[1])))
                selected_slice = image[tuple(index)]
                if numpy.shape(selected_slice) != numpy.shape(refval):
                    raise Exception('Please check that the shape of the reference and selected slice are the same')
                # Compare extracted pixels to reference within tolerances
                isequal = numpy.isclose(selected_slice, refval, rtol=rtol, atol=atol)
                print("For pixel value check the obtained value was {}. The expected value was {} with a tolerance of {}. test success = {}.".format(selected_slice, refval, atol, numpy.all(isequal == True)))
                return numpy.all(isequal == True)
            else:
                raise Exception('Please provide a refernce value to compare against')
        else:
            raise Exception('{} Does Not Exist'.format(imagename))
