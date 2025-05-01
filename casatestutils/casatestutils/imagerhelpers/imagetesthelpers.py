
##################################       Imports        ##################################
############################################################################################

import os
import sys
import time
from functools import wraps
import fnmatch
import logging
import filecmp
import unittest
import pickle
import numbers
import operator
import subprocess
import numpy
import six

logging.debug("Importing CASAtools")
import casatools
logging.debug("Importing CASAtasks")
import casatasks
_cb = casatools.calibrater()
_tb = casatools.table()
_tbt = casatools.table()
_ia  = casatools.image()
_cb = casatools.calibrater()
from casatasks import casalog
from casatasks.private.imagerhelpers.summary_minor import SummaryMinor

casampi_imported = False
import importlib
_casampi_spec = importlib.util.find_spec('casampi')
if _casampi_spec:
    # don't catch import error from casampi if it is found in the system modules
    from casampi.MPIEnvironment import MPIEnvironment
    casampi_imported = True
else:
    casalog.post('casampi not available - not testing MPIEnvironment stuff', 'WARN')

def tclean_param_names():
    from casatasks.tclean import _tclean_t
    return _tclean_t.__code__.co_varnames[:_tclean_t.__code__.co_argcount]
def decon_param_names():
    from casatasks.deconvolve import _deconvolve_t
    return _deconvolve_t.__code__.co_varnames[:_deconvolve_t.__code__.co_argcount]
def sdint_param_names():
    from casatasks.sdintimaging import _sdintimaging_t
    return _sdintimaging_t.__code__.co_varnames[:_sdintimaging_t.__code__.co_argcount]

############################################################################################
##################################       imagerhelpers       ###############################
############################################################################################
class TestHelpers:
    """
    A helper class for image and measurement set operations, providing utility functions for
    manipulating, checking, and validating CASA images and measurement sets, especially for
    regression and unit testing of imaging tasks.

    This class includes methods for:
        - Managing model columns and keywords in measurement sets
        - Retrieving statistics and pixel values from images
        - Checking image existence, keywords, and history
        - Comparing images and validating cube beams
        - Checking task return dictionaries for expected structure and values
        - Handling CASA-specific summary information from imaging tasks
        - Writing files and merging parallel cube results

    Many methods are tailored for CASA's imaging and calibration workflow.
    """

    # For comparison with keywords added by tclean in its output images
    if casampi_imported:
        num_mpi_procs = 1 + len(MPIEnvironment.mpi_server_rank_list())
    else:
        num_mpi_procs = 1

    def delmodels(self, msname: str = "", modcol: str = 'nochange'):
        """
        Remove on-the-fly (OTF) model keywords and optionally manipulate the MODEL_DATA column of a measurement set.

        This function is used to clean up measurement sets before or after imaging tasks, by removing
        persistent model keywords and optionally deleting or resetting the MODEL_DATA column.

        Parameters
        ----------
        msname : str, optional
            Name of the measurement set to operate on.
        modcol : str, optional
            Specifies what to do with the MODEL_DATA column:
                - 'nochange': Do nothing to the column (default)
                - 'delete': Remove the MODEL_DATA column
                - 'reset0': Set all values in MODEL_DATA to zero
                - 'reset1': Set all values in MODEL_DATA to one

        Returns
        -------
        None

        Notes
        -----
        This method calls other helper methods for each operation.
        Removes any extra OTF model keywords that sometimes persist in the SOURCE subtable.
        If modcol is set to 'delete', deletes the MODEL_DATA column.
        If modcol is set to 'reset0' or 'reset1', resets all values in the MODEL_DATA column to 0 or 1, respectively.
        """
        TestHelpers().delmodkeywords(msname)  # Remove extra OTF model keywords that sometimes persist
        if modcol == 'delete':
            TestHelpers().delmodelcol(msname)  # Delete the MODEL_DATA column
        if modcol == 'reset0':
            TestHelpers().resetmodelcol(msname, 0.0)  # Set model column to zero
        if modcol == 'reset1':
            TestHelpers().resetmodelcol(msname, 1.0)  # Set model column to one

    def delmodkeywords(self, msname: str = ""):
        """
        Remove all keywords from the SOURCE subtable of a measurement set.

        This is often needed to clean up old model keywords that may persist and interfere with
        subsequent imaging or calibration tasks.
        Removes all keywords in the SOURCE subtable, regardless of their names.

        Parameters
        ----------
        msname : str, optional
            Name of the measurement set from which to remove SOURCE keywords.

        Returns
        -------
        None

        Notes
        -----
        Sometimes OTF model keywords persist in the SOURCE subtable after imaging or calibration.
        This function ensures the SOURCE subtable is free of such leftover keywords.
        """
        _tb.open(msname + '/SOURCE', nomodify=False)
        keys = _tb.getkeywords()
        for key in keys:
            _tb.removekeyword(key)
        _tb.close()

    def resetmodelcol(self, msname: str = "", val: float = 0.0):
        """
        Set all values in the MODEL_DATA column of a measurement set to a specified value.

        If the MODEL_DATA column does not exist, it will be created by opening and closing the calibrater tool.

        Parameters
        ----------
        msname : str, optional
            Name of the measurement set to modify.
        val : float, optional
            Value to set (real part, imaginary is always 0.0).

        Returns
        -------
        None

        Notes
        -----
        Useful for resetting models before imaging or calibration.
        The imaginary part is always set to 0.0.
        If MODEL_DATA does not exist, it is created by opening and closing the calibrater tool.
        """
        _tb.open(msname, nomodify=False)
        hasmodcol = (_tb.colnames()).count('MODEL_DATA') > 0
        if not hasmodcol:
            # Opening and closing calibrater ensures MODEL_DATA is created if missing
            _cb.open(msname)
            _cb.close()
        hasmodcol = (_tb.colnames()).count('MODEL_DATA') > 0
        if hasmodcol:
            dat = _tb.getcol('MODEL_DATA')
            dat.fill(complex(val, 0.0))
            _tb.putcol('MODEL_DATA', dat)
        _tb.close()



    def delmodelcol(self, msname: str = ""):
        """
        Remove the MODEL_DATA column from a measurement set, if it exists.

        Parameters
        ----------
        msname : str, optional
            Name of the measurement set to modify.

        Returns
        -------
        None

        Notes
        -----
        Deletes the MODEL_DATA column if present. No effect if the column does not exist.
        """
        _tb.open(msname, nomodify=False)
        hasmodcol = (_tb.colnames()).count('MODEL_DATA') > 0
        if hasmodcol:
            _tb.removecols('MODEL_DATA')
        _tb.close()

    def get_coordsys(self, imname: str):
        """
        Retrieve the coordinate system record from a CASA image.

        Parameters
        ----------
        imname : str
            Name of the CASA image.

        Returns
        -------
        csys_rec : dict
            The coordinate system record as a Python dictionary.

        Notes
        -----
        This is often used to inspect axes, reference frames, and spectral parameters.
        Useful for checking axis order, spectral reference frame, channel spacing, and other WCS info.
        """
        try:
            _ia.open(imname)
            csys = _ia.coordsys()
            csys_rec = csys.torecord()
            csys.done()
        finally:
            _ia.close()
        return csys_rec
    def check_spec_frame(self, imname: str, frame: str, crval: float = 0.0, cdelt: float = 0.0):
        """
        Check that a CASA image has the expected spectral reference frame and optionally
        the expected CRVAL (reference value) and CDELT (increment).

        Parameters
        ----------
        imname : str
            Name of the CASA image.
        frame : str
            Expected spectral reference frame (e.g., 'LSRK', 'TOPO').
        crval : float, optional
            Expected reference value for the spectral axis (default: 0.0, disables check).
        cdelt : float, optional
            Expected increment for the spectral axis (default: 0.0, disables check).

        Returns
        -------
        pstr : str
            A descriptive string summarizing the test and whether it passed or failed.

        Notes
        -----
        This is useful for verifying spectral axis setup after regridding or imaging.
        """
        testname = "check_spec_frame"
        pstr = ""
        if os.path.exists(imname):
            res = True
            expcrval = ""
            expcdelt = ""
            thecrval = ""
            thecdelt = ""
            coordsys = TestHelpers().get_coordsys(imname)
            baseframe = coordsys['spectral2']['system']
            basecrval = coordsys['spectral2']['wcs']['crval']
            basecdelt = coordsys['spectral2']['wcs']['cdelt']
            if baseframe != frame:
                res = False
            else:
                res = True
                if crval != 0.0:
                    # Check CRVAL, relative error
                    if abs(basecrval - crval) / abs(crval) > 1.0e-6:
                        res = False
                    thecrval = " with crval " + str(basecrval)
                    expcrval = " with expected crval " + str(crval)
                else:
                    # Skip the crval test if not specified
                    thecrval = ""
                    expcrval = ""
                if cdelt != 0.0:
                    # Check CDELT, relative error
                    if abs(basecdelt - cdelt) / abs(cdelt) > 1.0e-6:
                        res = False
                    thecdelt = " with cdelt " + str(basecdelt)
                    expcdelt = " with expected cdelt " + str(cdelt)
                else:
                    thecdelt = ""
            thecorrectans = frame + expcrval + expcdelt
            pstr = "[" + testname + "] " + imname + ": Spec frame is " + \
                str(baseframe) + thecrval + thecdelt + " (" + \
                TestHelpers().verdict(res) + " : should be " + thecorrectans + " )"
            print(pstr)
            pstr = pstr + "\n"
        return pstr

    def check_model(self, msname: str = ""):
        """
        Check for the presence and content of the MODEL_DATA column and model-related keywords in a measurement set.

        Parameters
        ----------
        msname : str, optional
            Name of the measurement set to check.

        Returns
        -------
        hasmodcol : bool
            True if the MODEL_DATA column exists.
        modsum : float
            The sum of all MODEL_DATA values (if present; else 0.0).
        hasvirmod : bool
            True if model-related keywords are present in the SOURCE subtable or the main table.

        Notes
        -----
        Useful for validating the state of a measurement set before or after modeling/calibration.
        Checks both the presence of the MODEL_DATA column and the presence of model keywords
        in the SOURCE subtable and the main table. The sum of MODEL_DATA is returned for further tests.
        """
        logging.debug("Executing: check_model(msname={})".format(msname))
        hasmodcol = False
        modsum = 0.0
        hasvirmod = False
        _tb.open(msname)
        hasmodcol = (_tb.colnames()).count('MODEL_DATA') > 0
        if hasmodcol:
            model_data = _tb.getcol('MODEL_DATA')
            modsum = model_data.sum()
        _tb.close()
        _tb.open(msname + '/SOURCE')
        keys = _tb.getkeywords()
        if len(keys) > 0:
            hasvirmod = True
        _tb.close()
        _tb.open(msname)
        keys = _tb.getkeywords()
        for key in keys:
            if key.count("model_") > 0:
                hasvirmod = True
        _tb.close()
        logging.info("MS Name: {}, modelcol= {},  modsum = {}, virmod = {}".format(msname, hasmodcol, modsum, hasvirmod))
        return hasmodcol, modsum, hasvirmod

    def get_max(self, imname: str):
        """
        Get the maximum value and its position from a CASA image.

        Parameters
        ----------
        imname : str
            Name of the CASA image.

        Returns
        -------
        maxval : float or numpy.ndarray
            The maximum value found in the image.
        maxpos : numpy.ndarray
            The pixel position(s) where the maximum occurs.

        Notes
        -----
        The statistics tool is used to compute these values.
        Returns both the value and the pixel position as given by the CASA image tool.
        """
        logging.debug("Executing: get_max(imname={})".format(imname))
        _ia.open(imname)
        stat = _ia.statistics()
        _ia.close()
        logging.debug("stat['max'] = {}".format(stat['max']))
        logging.debug("stat['maxpos'] = {}".format(stat['maxpos']))
        return stat['max'], stat['maxpos']

    def get_pix(self, imname: str, pos):
        """
        Get the value of a pixel at a specified position in a CASA image.

        Parameters
        ----------
        imname : str
            Name of the CASA image.
        pos : list or tuple
            The pixel coordinates (e.g., [x, y, z, ...]) to retrieve.

        Returns
        -------
        value : float or None
            The pixel value at the specified position, or None if not found.

        Notes
        -----
        Uses the CASA image tool's pixelvalue() method. Returns None if the position is out of bounds.
        """
        _ia.open(imname)
        apos = _ia.pixelvalue(pos)
        _ia.close()
        if apos == {}:
            return None
        else:
            return apos['value']['value']

    def get_pixmask(self, imname: str, pos):
        """
        Get the mask value at a specified pixel position in a CASA image.

        Parameters
        ----------
        imname : str
            Name of the CASA image.
        pos : list or tuple
            The pixel coordinates (e.g., [x, y, z, ...]) to retrieve.

        Returns
        -------
        maskval : bool or None
            The mask value (True/False) at the specified position, or None if not found.

        Notes
        -----
        Uses the CASA image tool's pixelvalue() method.
        Returns None if the position is invalid or out of bounds.
        """
        _ia.open(imname)
        apos = _ia.pixelvalue(pos)
        _ia.close()
        if apos == {}:
            return None
        else:
            return apos['mask']

    def check_beam_compare(self, image1: str, image2: str, op=operator.le):
        """
        Compare the cube beam areas of two images channel-by-channel using a specified operator.

        Parameters
        ----------
        image1 : str
            Name of the first CASA image (reference).
        image2 : str
            Name of the second CASA image (comparison).
        op : callable, optional
            Comparison operator, e.g., operator.le (default) for less-than-or-equal.

        Returns
        -------
        result : bool
            True if the comparison holds for all channels, otherwise False.

        Notes
        -----
        The comparison is done on the beam area ('arcsec2') for each channel.
        Returns True if the operator holds for all channel beam areas, otherwise False.
        """
        _ia.open(image1)
        nchan = _ia.shape()[3]
        beam1 = numpy.zeros(nchan)
        for k in range(nchan):
            beam1[k] = _ia.beamarea(k, 0)['arcsec2']
        _ia.close()
        _ia.open(image2)
        if nchan != _ia.shape()[3]:
            return False
        beam2 = numpy.zeros(nchan)
        for k in range(nchan):
            beam2[k] = _ia.beamarea(k, 0)['arcsec2']
        _ia.close()
        return numpy.all(op(beam1, beam2))

    def image_exists(self, imname: str):
        """
        Check if a CASA image exists on disk.

        Parameters
        ----------
        imname : str
            Name of the image.

        Returns
        -------
        exists : bool
            True if the image exists, False otherwise.
        """
        return os.path.exists(imname)

    def exists(self, imname: str):
        """
        Check if a file (image or otherwise) exists on disk.
        Provided for uniformity with other helper scripts.

        Parameters
        ----------
        imname : str
            Name of the file or image.

        Returns
        -------
        exists : bool
            True if the file/image exists, False otherwise.
        """
        return os.path.exists(imname)

    def _get_summary_minor_keys(self, sm):
        """
        Extract channel, stokes, and number of cycles from a summaryminor dictionary.

        Parameters
        ----------
        sm : dict
            The summaryminor dictionary (typically from tclean/deconvolve output).

        Returns
        -------
        chans : list
            List of channel keys.
        stokes : list
            List of stokes keys.
        ncycles : int
            Number of cycles for the first channel/stokes combination.
        """
        chans = list(sm.keys())
        stokes = list(sm[chans[0]].keys())
        ncycles = len(sm[chans[0]][stokes[0]]['iterDone'])
        return chans, stokes, ncycles

    def _get_chanstoke_withiters_cycle0(self, summ):
        """
        Find the first channel/stokes index in the summaryminor dictionary that has iterations done.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve, containing 'summaryminor'.

        Returns
        -------
        ret : tuple
            (chan, stoke) tuple for the first channel/stokes combination with iterations > 0.
            If none found, returns the first channel/stokes.

        Notes
        -----
        This is used for extracting the first nonzero result for validation.
        """
        if 'summaryminor' in summ:
            sm = summ['summaryminor'][0] # 0: just look at the first field of the multifield images
            chans, stokes, ncycles = self._get_summary_minor_keys(sm)
            uss = True if self.checkKeyInNestedDict('startIterDone', sm) == None else False
            #uss = SummaryMinor.useSmallSummaryminor() # Temporary CAS-13683 workaround
            ret = (chans[0], stokes[0])
            prev_chan = None
            for chan in chans:
                for stoke in stokes:
                    tmp_iterdone = sm[chan][stoke]['iterDone'][0]
                    if uss and (prev_chan != None):
                        # horible hackaround of CAS-13683 to deal with not have access to 'startIterDone'
                        # get the number of iterations done for just this channel
                        prev_iterdone = sm[prev_chan][stoke]['iterDone'][0]
                        if (prev_iterdone <= tmp_iterdone):
                            tmp_iterdone -= prev_iterdone
                    if (tmp_iterdone > 0):
                        return (chan, stoke)
                prev_chan = chan
            return ret
        else:
            return None

    def _get_chanstoke_withiters_cycleN(self, summ):
        """
        Finds the last channel/stokes/cycle index in the summaryminor dictionary that has iterations done.

        This is used to maintain consistency with historical tests, always returning the last
        channel/stokes/cycle with nonzero iterations. In the future, this could be replaced by
        returning the channel/stokes/cycle with the largest peak residual.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve, containing 'summaryminor'.

        Returns
        -------
        ret : tuple
            (chan, stoke, cycle) tuple for the last channel/stokes/cycle combination with iterations > 0.
            If none found, returns (first channel, first stoke, 0).
        """
        if 'summaryminor' in summ:
            sm = summ['summaryminor'][0] # 0: just look at the first field of the multifield images
            chans, stokes, ncycles = self._get_summary_minor_keys(sm)
            uss = True if self.checkKeyInNestedDict('startIterDone', sm) == None else False
            #uss = SummaryMinor.useSmallSummaryminor() # Temporary CAS-13683 workaround
            ret = (chans[0], stokes[0], 0) # 0: cycle 0
            prev_chan = None
            for chan in chans:
                for stoke in stokes:
                    for cycle in range(ncycles):
                        tmp_iterdone = sm[chan][stoke]['iterDone'][cycle]
                        if uss and (prev_chan != None):
                            # horible hackaround of CAS-13683 to deal with not have access to 'startIterDone'
                            # get the number of iterations done for just this channel
                            prev_iterdone = sm[prev_chan][stoke]['iterDone'][cycle]
                            if (prev_iterdone <= tmp_iterdone):
                                tmp_iterdone -= prev_iterdone
                        if (tmp_iterdone > 0):
                            ret = (chan, stoke, cycle)
                prev_chan = chan
            return ret
        else:
            return None

    def get_peak_res(self, summ):
        """
        Get the peak residual value for the last channel/stokes/cycle that actually performed iterations.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve, containing 'summaryminor'.

        Returns
        -------
        peakres : float or None
            The peak residual value, or None if not found.

        Notes
        -----
        Used for validating the stopping condition of deconvolution.
        """
        peakres = None
        if 'summaryminor' in summ:
            idx = self._get_chanstoke_withiters_cycleN(summ)
            peakres = summ['summaryminor'][0][idx[0]][idx[1]]['peakRes'][idx[2]]
        else:
            casalog.post("Error! no 'summaryminor' in tclean return value "+str(summ)[:2000], "SEVERE", "TestHelpers")
        return peakres

    def check_peak_res(self, summ, correctres, epsilon=0.05):
        """
        Check that the peak residual in the result dictionary matches the expected value within a tolerance.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve.
        correctres : float or None
            The expected peak residual value, or None if not applicable.
        epsilon : float, optional
            Relative tolerance for the comparison (default: 0.05).

        Returns
        -------
        out : bool
            True if the check passes, False otherwise.
        peakres : float or None
            The measured peak residual value.
        """
        peakres = TestHelpers().get_peak_res(summ)
        out = True
        if correctres == None and peakres != None:
            out = False
            return out,peakres
        if correctres != None and peakres == None:
            out = False
            return out,peakres
        if out==True and peakres != None:
            if abs(correctres - peakres)/abs(correctres) > epsilon:
                out=False
                return out,peakres
        return out,peakres

    def get_mod_flux(self, summ):
        """
        Get the model flux value for the last channel/stokes/cycle that actually performed iterations.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve, containing 'summaryminor'.

        Returns
        -------
        modflux : float or None
            The model flux value, or None if not found.
        """
        modflux = None
        if 'summaryminor' in summ:
            idx = self._get_chanstoke_withiters_cycleN(summ)
            modflux = summ['summaryminor'][0][idx[0]][idx[1]]['modelFlux'][idx[2]]
        return modflux

    def check_mod_flux(self, summ, correctmod, epsilon=0.05):
        """
        Check that the model flux in the result dictionary matches the expected value within a tolerance.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve.
        correctmod : float or None
            The expected model flux value, or None if not applicable.
        epsilon : float, optional
            Relative tolerance for the comparison (default: 0.05).

        Returns
        -------
        out : bool
            True if the check passes, False otherwise.
        modflux : float or None
            The measured model flux value.
        """
        modflux = TestHelpers().get_mod_flux(summ)
        out = True
        if correctmod == None and modflux != None:
            out = False
            return out,modflux
        if correctmod != None and modflux == None:
            out = False
            return out,modflux
        if out==True and modflux != None:
            if abs(correctmod - modflux)/abs(correctmod) > epsilon:
                out=False
                return out,modflux
        return out,modflux

    def get_first_cycle_thresh(self, summ):
        """
        Get the cycle threshold for the first minor cycle and channel/stokes that actually did iterations.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve, containing 'summaryminor'.

        Returns
        -------
        cycleThresh : float or None
            The cycle threshold value, or None if not found.
        """
        cycleThresh = None
        if 'summaryminor' in summ:
            idx = self._get_chanstoke_withiters_cycle0(summ)
            cycleThresh = summ['summaryminor'][0][idx[0]][idx[1]]['cycleThresh'][0]
        return cycleThresh

    def check_chanvals(self, msname, vallist, epsilon=0.05):
        """
        Check multiple channel values in the MODEL_DATA column of a measurement set against given conditions.

        Parameters
        ----------
        msname : str
            Name of the measurement set.
        vallist : list of tuples
            List of (channumber, relation, value) tuples, e.g., (10, ">", 1.0).
        epsilon : float, optional
            Tolerance for "==" relation (default: 0.05).

        Returns
        -------
        pstr : str
            String summarizing the results of all checks.

        Notes
        -----
        Supported relations: ">", "==", "<". For "==", values are compared within relative epsilon.
        """
        testname = "check_chanvals"
        pstr = ""
        for val in vallist:
            if len(val) == 3:
                thisval = TestHelpers().check_modelchan(msname, val[0])
                # Apply the specified relation for the value check
                if val[1] == ">":
                    ok = thisval > val[2]
                elif val[1] == "==":
                    ok = abs((thisval - val[2]) / val[2]) < epsilon
                elif val[1] == "<":
                    ok = thisval < val[2]
                else:
                    ok = False
                pstr = pstr + "[" + testname + "] Chan " + str(val[0]) + "  is " + str(thisval) + " (" + self.verdict(ok) + " : should be " + str(val[1]) + str(val[2]) + ")\n"
        print(pstr)
        return pstr

    def check_modelchan(self, msname: str = "", chan: int = 0):
        """
        Compute the mean value of the MODEL_DATA column for a specific channel in a measurement set.

        Parameters
        ----------
        msname : str, optional
            Name of the measurement set.
        chan : int, optional
            Channel index to extract.

        Returns
        -------
        modsum : float
            The mean value of the MODEL_DATA for the specified channel, or 0.0 if not present.

        Notes
        -----
        If the MODEL_DATA column is not present, returns 0.0.
        """
        _tb.open(msname)
        hasmodcol = (_tb.colnames()).count('MODEL_DATA') > 0
        modsum = 0.0
        if hasmodcol:
            dat = _tb.getcol('MODEL_DATA')[:, chan, :]
            modsum = dat.mean()
        _tb.close()
        return modsum

    def get_iter_done(self, summ):
        """
        Retrieve the number of iterations done from a result dictionary.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve.

        Returns
        -------
        iters : int or None
            The number of iterations performed, or None if not present.

        Notes
        -----
        Returns the value of the 'iterdone' key if present, otherwise None.
        """
        # AW:  This can be reduced down for readability but putting in a fix for CAS-13182
        iters = None
        if 'iterdone' in summ:
            iters = summ['iterdone']
        return iters

    # delmodkeywords is already documented above, so we don't need to repeat here.

    # resetmodelcol is already documented above, so we don't need to repeat here.

    # delmodels is already documented above, so we don't need to repeat here.

    def verdict(self, boolval: bool):
        """
        Return the string 'Pass' if the boolean value is True, otherwise return 'Fail'.

        Parameters
        ----------
        boolval : bool
            The boolean value to check.

        Returns
        -------
        verdict : str
            'Pass' if True, 'Fail' if False.

        Notes
        -----
        Used for producing standardized pass/fail strings in test output.
        """
        return "Pass" if boolval else "Fail"

    ############################################################################################
    ##############################       imagerhelpers: Checks       ###########################
    ############################################################################################

    def check_ret(self, summ, correctres, correctmod, epsilon=0.05, testname="check_ret"):
        """
        Check that the returned result dictionary from tclean/deconvolve contains the expected
        peak residual and model flux values within a specified tolerance.

        Parameters
        ----------
        summ : dict
            The result dictionary from tclean/deconvolve.
        correctres : float
            The expected peak residual value.
        correctmod : float
            The expected model flux value.
        epsilon : float, optional
            Relative tolerance for value comparisons (default: 0.05).
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        tuple
            (bool, str): Tuple of pass/fail status and formatted report string.

        Notes
        -----
        Calls check_peak_res and check_mod_flux to validate the respective values.
        Returns False if either check fails, along with a report string.
        """
        pstr = ''
        retres, peakres = TestHelpers().check_peak_res(summ, correctres, epsilon)
        retmod, modflux = TestHelpers().check_mod_flux(summ, correctmod, epsilon)
        pstr_peak = "[ {} ] PeakRes is  {}  ( {} : should be  {}, Epsilon: {} + )\n".format(testname, str(peakres), TestHelpers().verdict(retres), str(correctres), str(epsilon))
        pstr_mod  = "[ {} ] Modflux is  {}  ( {} : should be  {}, Epsilon: {} + )\n".format(testname, str(modflux), TestHelpers().verdict(retmod), str(correctmod), str(epsilon))
        pstr = pstr_peak + pstr_mod
        logging.info(pstr)
        if retres == False or retmod == False:
            return False, pstr
        else:
            return True, pstr

    def check_ret_structure(self, summ, testname = "check_ret_structure"):
        """Check the return dictionary structure - no value checks 
           
           Check against predifined keys and determine if it is a full summary or reduced version.
          
           Returns: a tuple (summary_type, isconformant, message)
                    1st element: summary_type: string -  'full', 'reduced', 'undefined'
                    2nd element: isconformant: boolean - True/False
                    3ed element: message: string - '' or info about missing keys

        """
        refkeys = ['cleanstate',
                   'cyclefactor',
                   'cycleiterdone',
                   'cycleniter',
                   'cyclethreshold',
                   'interactiveiterdone',
                   'interactivemode',
                   'interactiveniter',
                   'interactivethreshold',
                   'iterdone',
                   'loopgain',
                   'maxpsffraction',
                   'maxpsfsidelobe',
                   'minpsffraction',
                   'niter',
                   'nmajordone',
                   'nsigma',
                   'stopcode',
                   'summarymajor',
                   'summaryminor',
                   'threshold',
                   'stopDescription']
        # sub-keys for summaryminor
        refsubkeys =  ['startIterDone',
                       'iterDone',
                       'startPeakRes',
                       'peakRes',
                       'startModelFlux',
                       'modelFlux',
                       'startPeakResNM',
                       'peakResNM',
                       'cycleThresh',
                       'cycleStartIters',
                       'masksum',
                       'mpiServer',
                       'stopCode']
        # reduced version of sub-keys for summaryminor
        refshortsubkeys=['iterDone', 'peakRes', 'modelFlux', 'cycleThresh']

        summtype = 'not dictionary'
 
        if isinstance(summ,dict):       
           # case for deconvolve 
           if 'summarymajor' in summ and isinstance(summ['summarymajor'], numpy.ndarray):
               if len(summ['summarymajor'])==0:
                   refkeys.remove('stopDescription')
           message='' 
           missingkeys = [elm for elm in refkeys if elm not in summ]
           extrakeys = [elm for elm in summ if elm not in refkeys]
 
           if 'summaryminor' in summ:
               try:
                   chk = summ['summaryminor'][0][0][0]             
                   if 'startIterDone' in chk:
                       summtype = 'full'
                       missingsubkeys = [elm for elm in refsubkeys if elm not in chk]
                       extrasubkeys = [elm for elm in chk if elm not in refsubkeys]
                   else:
                       summtype = 'reduced'
                       missingsubkeys = [elm for elm in refshortsubkeys if elm not in chk]
                       extrasubkeys = [elm for elm in chk if elm not in refshortsubkeys]
                   if len(missingsubkeys) != 0 or len(missingkeys) != 0:
                       isconform = False
                   else:
                       isconform = True

                   if len(missingkeys) > 0:
                       message += 'Misssing key(s):'+str(missingkeys)
                   if len(extrakeys) > 0:
                       message += 'Extra key(s):'+str(extrakeys)
                   if len(missingsubkeys) > 0:
                       message += 'Missing summaryminor key(s):'+str(missingsubkeys)
                   if len(extrasubkeys) > 0:
                       message += 'Extra summaryminor key(s):'+str(extrasubkeys)
                   return (summtype, isconform, message)
               except:
                   print('len(summ_minor)=',len(summ['summaryminor']))
                   if len(summ['summaryminor'][0])==0:
                      # probably exited before deconvolution
                      return('undefined', True, 'no minor cylcle information')
                   else:
                      chk = 'Return dictionary deos not have expected summaryminor structure'
                      return ('undefined',False,chk)
        else:
            #not dictionary
            return ('not dictionary', F, '')
 
        
    def check_val(self, val, correctval, valname='Value', exact=False, epsilon=0.05, testname = "check_val"):
        """Check that a value is equal to a reference value using a tolerance or not. 
           
            Parameters
            ----------
            val: float
                Value should be a number to compare with a reference given in 'correctval'
            correctval: float
                Reference value to be compared with "value"
            valname: string
                The name of the parameter that identifies "value". (optional)
            exact: Bool
                If False, it will compare within the tolerance given by "epsilon"
            epsilon: Float
                Default is 0.05. It is only used if "exact" is False
            testname: string
                This function name

            Return
            ----------
            (out, pstr): (Bool,string)
                It returns a tuple with a Bool and a string. When the comparison of val and correctval does not
                succed it returns False and a string saying:
                
                [ check_val ] beam_major is 4.845038414001465 ( Fail : should be 5.035, Epsilon: 0.01)
            -----
  
        """

        pstr = ''
        out = True
        try:
            if numpy.isnan(val) or numpy.isinf(val):
                out = False
            if correctval == None and val != None:
                out = False
            if correctval != None and val == None:
                out = False
            if out==True and val != None:
                if exact==True:
                    if correctval != val:
                        out = False
                else:
                    if abs(correctval - val)/abs(correctval) > epsilon:
                        out=False
            if exact == True:
                pstr = "[ {} ] {} is {} ( {} : should be {}, Exact: True )\n".format(testname, valname, str(val), TestHelpers().verdict(out), str(correctval) )
            else:
                pstr = "[ {} ] {} is {} ( {} : should be {}, Epsilon: {})\n".format(testname, valname, str(val), TestHelpers().verdict(out), str(correctval), str(epsilon) )
            logging.info(pstr)
            return out, pstr
        except TypeError:
            casalog.post("Error! TypeError for val "+str(val)+", correctval "+str(correctval), "SEVERE", "TestHelpers")
            raise

    def check_val_less_than(self, val, bound, valname='Value', testname="check_val_less_than"):
        """
        Check that a value is less than a specified bound.

        Parameters
        ----------
        val : float
            The value to check.
        bound : float
            The upper bound.
        valname : str, optional
            Name of the value (for reporting).
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        out : bool
            True if val < bound, False otherwise.
        pstr : str
            Formatted string summarizing the result.
        """
        pstr = ''
        out = True
        # Check for NaN or inf values, and for None bound/value cases
        if numpy.isnan(val) or numpy.isinf(val):
            out = False
        if bound is None and val is not None:
            out = False
        if bound is not None and val is None:
            out = False
        if out == True and val is not None:
            if val > bound:
                out = False
        pstr = "[ {} ] {} is {} ( {} : should be less than {} )\n".format(testname, valname, str(val), TestHelpers().verdict(out), str(bound))
        logging.info(pstr)
        return out, pstr

    def check_val_greater_than(self, val, bound, valname='Value', testname="check_val_greater_than"):
        """
        Check that a value is greater than a specified bound.

        Parameters
        ----------
        val : float
            The value to check.
        bound : float
            The lower bound.
        valname : str, optional
            Name of the value (for reporting).
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        out : bool
            True if val > bound, False otherwise.
        pstr : str
            Formatted string summarizing the result.
        """
        pstr = ''
        out = True
        # Check for NaN or inf values, and for None bound/value cases
        if numpy.isnan(val) or numpy.isinf(val):
            out = False
        if bound is None and val is not None:
            out = False
        if bound is not None and val is None:
            out = False
        if out == True and val is not None:
            if val < bound:
                out = False
        pstr = "[ {} ] {} is {} ( {} : should be greater than {} )\n".format(testname, valname, str(val), TestHelpers().verdict(out), str(bound))
        logging.info(pstr)
        return out, pstr

    def check_list_vals(self, list1, list2, test, epsilon=None):
        """ compares 2 lists and returns if they are equivalent (within error) 
        """
        report = ''
        if len(list1) == len(list2):
            exact = (epsilon is None)
            i = 0
            while i < len(list1):
                result, pstr = self.check_val(list1[i], list2[i], \
                    valname=test+' index '+str(i), exact=exact, epsilon=epsilon)
                if result == False:
                    report += pstr
                    #report = pstr
                    #break
                i += 1
        else:
            result = False

        return result, report

    def check_dict_vals(self, exp_dict, act_dict, suffix, epsilon=0.01):
        """ Compares expected dictionary with actual dictionary.

            Parameters
            ----------
            exp_dict: dictionary
                Expected values, as key:value pairs.
                Values must be lists, where
                val[0] is "True" for an exact match, or a float for a non-exact
                epsilon for check_val(). Default is input epsilon.
                val[1] is either a value to check_val() against or a list to
                check_list_vals() against.
            act_dict: dictionary
                Actual values to compare to exp_dict (and just the values).
                Keys must match between exp_dict and act_dict.
            suffix: string
                For use with summary print statements.

            Notes
            -----
            Each exp_dict key:value pair does not need to match in
            exactness or listedness. One value could be exact, and
            the next relative to epsilon. One value could be a list,
            and the next an integer.

            Notes
            -----
            Example exp_dict
            {
                'end': [True, 2203765e5],
                'start': [False, 220257e5], # uses default epsilon value
                'start_delta': [0.01, 2202527e5],
            }
        """
        report = ''
        passed = True
        chans = 0
        for key in exp_dict:

            # convert the expected value in exp_dict[key] to its own dictionary
            exp_val = exp_dict[key]
            v = {
                'val': exp_val[1],
                'exact': False,
                'epsilon': epsilon,
            }
            if type(exp_val[0]) == bool:
                v['exact'] = exp_val[0]
            else:
                v['epsilon'] = exp_val[0]
            if v['val'] == 0.0: # special case for "0"
                v['exact'] = True
            if v['exact'] == True:
                v['epsilon'] = None

            # evaluate the expected value against the actual value
            if type(v['val']) == list:
                result, pstr = self.check_list_vals(act_dict[key], 
                    v['val'], test=suffix+' '+key, epsilon=v['epsilon'])
                report += self.check_val(result, True, \
                    valname=suffix+' '+key, exact=True)[1]
                report += pstr
            else:
                report += self.check_val(act_dict[key], \
                    v['val'], exact=v['exact'], epsilon=v['epsilon'],
                    valname=suffix+' '+key)[1]

        return report

    def check_ims(self, imlist, truth, testname="check_ims"):
        """
        Check if all images in a list exist or do not exist on disk, as expected.

        Parameters
        ----------
        imlist : list
            List of image names to check.
        truth : bool
            Expected existence: True if images should exist, False if they should not.
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        pstr : str
            String summarizing the existence check results.

        Notes
        -----
        Uses image_exists() to check each image in the list.
        """
        pstr = ''
        imex = []
        out = True
        for imname in imlist:
            ondisk = TestHelpers().image_exists(imname)
            imex.append(ondisk)
            if ondisk != truth:
                out = False
        pstr = "[ {} ] Image made : {} =  {} ( {} : should all be {} )\n".format(testname, str(imlist), str(imex), TestHelpers().verdict(out), str(truth))
        logging.info(pstr)
        return pstr

    def check_keywords(self, imlist, testname="check_keywords", check_misc=True):
        """
        Keyword related checks (presence/absence of records and entries in these records,
        in the keywords of the image table).
        :param imlist: names of the images produced by a test execution.
        :returns: the usual (test_imager_helper) string with success/error messages.
        """
        # Keeping the general approach. This is fragile!
        # accumulator of error strings
        pstr = ''
        for imname in imlist:
            if os.path.exists(imname):
                issues = TestHelpers().check_im_keywords(imname, check_misc=check_misc)
                if issues:
                    pstr += '[{0}] {1}: {2}'.format(testname, imname, issues)
        if not pstr:
            pstr += ('All expected keywords in imageinfo, miscinfo, and coords found. '
                     '({})\n'.format(testname, TestHelpers().verdict(False)))
        return pstr

    def check_im_keywords(self, imname, check_misc=True, check_extended=True):
        """
        Checks several lists of expected and forbidden keywords and entries of these
        keywords.
        Forbidden keywords lists introduced with CAS-9231 (prevent duplication of
        TELESCOP and OBJECT).
        Note that if imname is the top level of a refconcat image, there's no table to open
        to look for its keywords. In these cases nothing is checked. We would not have the
        'imageinfo' keywords, only the MiscInfo that goes in imageconcat.json and I'm not
        sure yet how that one is supposed to behave.
        Tests should check the 'getNParts() from imname' to make sure the components of
        the refconcat image exist, have the expected keywords, etc.
        :param imname: image name (output image from tclean)
        :param check_misc: whether to check miscinfo in addition to imageinfo'
        :param check_extended: can leave enabled for images other than .tt?, .alpha, etc.
        :returns: the usual (test_imager_helper) string with success/error messages.
        Errors marked with '(Fail' as per self.verdict().
        """
        try:
            _tbt.open(imname)
            keys = _tbt.getkeywords()
        except RuntimeError as exc:
            if os.path.isfile(os.path.join(os.path.abspath(imname), 'imageconcat.json')):
                # Looks like a refconcat image, nothing to check
                #return ''
                # make a bit more informative
                pstr = 'Looks like it is a refconcat image. Skipping the imageinfo keywords check.\n'
                return pstr
            else:
                pstr = 'Cannot open image table to check keywords: {0}\n'.format(imname)
                return pstr
        finally:
            _tbt.close()
        pstr = ''
        if len(keys) <= 0:
            pstr += ('No keywords found ({0})\n'.format(TestHelpers().verdict(False)))
            return pstr
        # Records that need to be present
        imageinfo = 'imageinfo'
        miscinfo = 'miscinfo'
        coords = 'coords'
        mandatory_recs = [imageinfo, coords]
        if check_misc:
            mandatory_recs.append(miscinfo)
        for rec in mandatory_recs:
            if rec not in keys:
                pstr += ('{0} record not found ({1})\n'.format(rec, TestHelpers().verdict(False)))
        if len(pstr) > 0:
            return pstr
        mandatory_imageinfo = ['objectname', 'imagetype']
        pstr += TestHelpers().check_expected_entries(mandatory_imageinfo, imageinfo, keys)
        if check_misc:
            if check_extended:
                # basic miscinfo and 'TcleanProcessingInfo' as per CAS-12204
                mandatory_miscinfo = ['INSTRUME', 'distance',
                                      'mpiprocs', 'chnchnks', 'memreq', 'memavail']
                pstr += TestHelpers().check_expected_entries(mandatory_miscinfo, miscinfo, keys)
            forbidden_miscinfo = ['OBJECT', 'TELESCOP']
            pstr += TestHelpers().check_forbidden_entries(forbidden_miscinfo, miscinfo, keys)
        mandatory_coords = ['telescope']
        pstr += TestHelpers().check_expected_entries(mandatory_coords, coords, keys)
        return pstr

    def check_expected_entries(self, entries, record, keys):
        """
        Check for the presence and non-emptiness of expected entries in a given record of image keywords.

        Parameters
        ----------
        entries : list
            List of expected entry names.
        record : str
            Name of the record (e.g., 'imageinfo', 'miscinfo', 'coords').
        keys : dict
            Dictionary of keyword records from the image.

        Returns
        -------
        pstr : str
            String summarizing missing or empty entries.

        Notes
        -----
        Also checks that 'mpiprocs' matches the expected number of MPI processes.
        """
        pstr = ''
        for entry in entries:
            if entry not in keys[record]:
                pstr += ('entry {0} not found in record {1} ({2})\n'.format(entry, record, TestHelpers().verdict(False)))
            else:
                # TODO: many tests leave 'distance' empty. Assume that's acceptable...
                if entry != 'distance' and not keys[record][entry]:
                    pstr += ('entry {0} is found in record {1} but it is empty ({2})\n'.format(entry, record, TestHelpers().verdict(False)))

                # ensure mpiprocs is correct. Other keywords added in CAS-12204 have more
                # variable values (memavail, memreq, etc.) and cannot be compared here.
                if entry == 'mpiprocs':
                    if keys[record][entry] != self.num_mpi_procs:
                        pstr += ('mpiprocs is not as expected. It is {} but it should be {}, ({})'.
                                 format(keys[record][entry], self.num_mpi_procs, TestHelpers().verdict(False)))
        return pstr

    def check_forbidden_entries(self, entries, record, keys):
        """
        Check that forbidden entries are not present in a given record of image keywords.

        Parameters
        ----------
        entries : list
            List of forbidden entry names.
        record : str
            Name of the record (e.g., 'imageinfo', 'miscinfo', 'coords').
        keys : dict
            Dictionary of keyword records from the image.

        Returns
        -------
        pstr : str
            String summarizing any forbidden entries found.
        """
        pstr = ''
        for entry in entries:
            if entry in keys[record]:
                pstr += ('entry {0} should not be in record {1} ({2})\n'.format(entry, record, TestHelpers().verdict(False)))
        return pstr

    def check_history(self, imlist, testname="check_history"):
        """
        Checks presence of the logtable and rows with history information (task name,
        CASA version, all task parameters, etc.).

        :param imlist: names of the images produced by a test execution.
        :param testname: name to use in the checks report string
        :returns: the usual (test_imager_helper) string with success/error messages.
        """
        pstr = ''
        for imname in imlist:
            if os.path.exists(imname):
                issues = TestHelpers().check_im_history(imname)
                if issues:
                    pstr += '[{0}] {1}: {2}'.format(testname, imname, issues)
        if not pstr:
            pstr += ('[{}] All expected history entries found. ({})\n'.
                     format(testname, TestHelpers().verdict(True)))
        return pstr

    def check_im_history(self, imname):
        """
        Check the history records in an image, ensuring the taskname, CASA version, and
        full list of parameters is found (all the same number of times).

        :param imname: image name (output image from tclean)
        :returns: the usual (test_imager_helper) string with success/error messages.
        Errors are marked with the tag '(Fail' as per self.verdict().
        """
        import itertools

        ia_open = False
        try:
            _ia.open(imname)
            ia_open = True
            history = _ia.history(list=False)
        except RuntimeError as exc:
            pstr = ('Cannot retrieve history subtable from image: {}. Error: {}'.
                    format(imname, exc))
            return pstr
        finally:
            if ia_open:
                _ia.close()

        # build up a list of parameter names (to be evaluated as necessary)
        task_param_names = {
            "tclean": tclean_param_names,
            "deconvolve": decon_param_names,
            "sdintimaging": sdint_param_names
        }

        pstr = ''
        ncallsdict = {}
        ncallsdict['tclean']       = sum(line.startswith('taskname=tclean') for line in history)
        ncallsdict['deconvolve']   = sum(line == 'taskname=deconvolve' for line in history)
        ncallsdict['sdintimaging'] = sum(line == 'taskname=sdintimaging' for line in history)
        ncalls                     = ncallsdict['tclean'] + ncallsdict['deconvolve'] + ncallsdict['sdintimaging']
        nversions = sum(line.startswith('version:') for line in history)
        if ncalls < 1:
            pstr += ('No calls to cleaning tasks were found in history. ({})\n'.
                     format(TestHelpers().verdict(False)))
        if nversions < 1:
            pstr += ('No CASA version was found in history. ({})\n'.
                     format(TestHelpers().verdict(False)))
        # allow for impbcor history which puts one version line in some tests
        if ncalls != nversions and not nversions == ncalls+1:
            pstr += ('The number of taskname entries ({}) and CASA version entries ({}) do '
                     'not match. ({})\n'.format(ncalls, nversions,
                                                TestHelpers().verdict(False)))

        # check parameter names for cleaning tasks
        histories = TestHelpers().split_histories_by_task(history)
        for tname in ['tclean', 'deconvolve', 'sdintimaging']:
            ntcalls = ncallsdict[tname]
            if ntcalls == 0:
                continue

            # get task parameters and history to be checked
            if tname == 'tclean':
                tclean_keys = list(filter(lambda line: line.startswith("taskname=tclean"), histories.keys()))
                hist = list(itertools.chain.from_iterable([histories[k] for k in tclean_keys])) # concat all tclean* histories into one long list of lines
                pnames = tclean_param_names()
            else:
                hist = histories['taskname='+tname]
                if callable(task_param_names[tname]): # lazy evaluation of parameter names, since deconvolve doesn't exist in my branch yet
                    task_param_names[tname] = task_param_names[tname]()
                pnames = task_param_names[tname]

            # check parameters
            for param in pnames:
                nparval = sum('=' in line and line.split('=')[0].strip() == param for
                              line in hist)
                if nparval < 1:
                    pstr += ('No entries for {} parameter {} found in history. ({})'
                             '.'.format(tname, param, TestHelpers().verdict(False)))
                if nparval != ntcalls:
                    pstr += ("The number of history entries for parameter '{}' ({}) and task "
                             "calls ({}) do not match ({}).".
                             format(param, nparval, ntcalls, TestHelpers().verdict(False)))
        return pstr

    def split_histories_by_task(self, history):
        """
        Split a list of history log strings into groups by task name.

        Parameters
        ----------
        history : list of str
            The lines from the CASA image history log.

        Returns
        -------
        dict
            Dictionary where keys are "taskname=*" lines and values are lists of lines for that task.

        Notes
        -----
        This allows for separate analysis of history entries for each CASA task.
        """
        ret = {}
        task_line = ""
        for line in history:
            if line.startswith("taskname="):
                task_line = line
            if task_line not in ret:
                ret[task_line] = []
            ret[task_line].append(line)
        return ret

    def check_pix_val(self, imname, theval=0, thepos=[0, 0, 0, 0], exact=False, epsilon=0.05, testname="check_pix_val"):
        """
        Check that the pixel value at a specified position in an image matches the expected value.

        Parameters
        ----------
        imname : str
            Name of the CASA image.
        theval : float, optional
            Expected value at the specified pixel position.
        thepos : list or tuple, optional
            Pixel coordinates to check.
        exact : bool, optional
            If True, require exact match; if False, allow difference within epsilon.
        epsilon : float, optional
            Allowed relative tolerance for approximate comparison (default: 0.05).
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        pstr : str
            Formatted string summarizing the result.

        Notes
        -----
        Handles NaN/inf and None values robustly.
        If the expected value is near zero, uses absolute epsilon.
        """
        pstr = ''
        readval = TestHelpers().get_pix(imname, thepos)
        res = True
        if readval is None:
            res = False
        elif numpy.isnan(readval) or numpy.isinf(readval):
            res = False
        else:
            if abs(theval) > epsilon:
                if not exact:
                    # Use relative tolerance for approximate comparison
                    if abs(readval - theval)/abs(theval) > epsilon:
                        res = False
                    else:
                        res = True
                else:
                    # Require exact match
                    if abs(readval - theval) > 0.0:
                        res = False
                    else:
                        res = True
            else:
                # If expected value is very small, use absolute tolerance
                if abs(readval - theval) > epsilon:
                    res = False
                else:
                    res = True
        pstr = "[ {} ] {} : Value is {} at {} ( {} : should be {} , Epsilon: {})\n".format(testname, imname, str(readval), str(thepos), TestHelpers().verdict(res), str(theval), str(epsilon))
        logging.info(pstr)
        return pstr

    def check_pixmask(self, imname, theval=True, thepos=[0, 0, 0, 0], testname="check_pixmask"):
        """
        Check that the mask value at a specified pixel position matches the expected value.

        Parameters
        ----------
        imname : str
            Name of the CASA image.
        theval : bool, optional
            Expected mask value (True/False).
        thepos : list or tuple, optional
            Pixel coordinates to check.
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        pstr : str
            Formatted string summarizing the result.

        Notes
        -----
        Checks for NaN/inf and ensures the value is of boolean type.
        """
        pstr = ''
        readval = TestHelpers().get_pixmask(imname, thepos)
        res = True
        if readval is None:
            res = False
        elif numpy.isnan(readval) or numpy.isinf(readval) or type(readval) != bool:
            res = False
        else:
            if readval == theval:
                res = True
            else:
                res = False
        pstr = "[ {} ] {} : Mask is {} at {} ( {} : should be {} )\n".format(testname, imname, str(readval), str(thepos), TestHelpers().verdict(res), str(theval))
        logging.info(pstr)
        return pstr

    def check_ref_freq(self, imname, theval=0, epsilon=0.05, testname="check_ref_freq"):
        """
        Check that the reference frequency of an image matches the expected value within a tolerance.

        Parameters
        ----------
        imname : str
            Name of the CASA image.
        theval : float, optional
            Expected reference frequency value (default: 0).
        epsilon : float, optional
            Relative tolerance for the comparison (default: 0.05).
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        pstr : str
            Formatted string summarizing the result.

        Notes
        -----
        Compares the reference frequency from the image coordinate system to the expected value.
        """
        pstr = ''
        retres = True
        _ia.open(imname)
        csys = _ia.coordsys()
        _ia.done()
        reffreq = csys.referencevalue()['numeric'][3]
        csys.done()
        if  abs(reffreq - theval)/theval > epsilon:
            retres = False
        else:
            retres = True
        pstr = "[ {} ] Ref-Freq is {} ( {} : should be {} )\n".format(testname, str(reffreq), TestHelpers().verdict(retres), str(theval))
        logging.info(pstr)
        return pstr

    def check_imexist(self, imgexist, check_keywords_misc=True):
        """
        Run checks to verify that all images in the list exist, have the expected keywords, and contain history information.

        Parameters
        ----------
        imgexist : list or None
            List of image names expected to exist.
        check_keywords_misc : bool, optional
            Whether to check miscinfo keywords in image headers.

        Returns
        -------
        pstr : str
            Combined string report of all existence, keyword, and history checks.

        Notes
        -----
        This function chains together checks for image existence, keywords, and history.
        """
        pstr = ''
        if imgexist != None:
            if type(imgexist) == list:
                pstr += TestHelpers().check_ims(imgexist, True)
                #print("pstr after checkims = {}".format(pstr))
                pstr += TestHelpers().check_keywords(imgexist, check_misc=check_keywords_misc)
                #print("pstr after check_keywords = {}".format(pstr))
                pstr += TestHelpers().check_history(imgexist)
                #print("pstr after check_history = {}".format(pstr))
        return pstr

    def check_imexistnot(self, imgexistnot):
        """
        Run checks to verify that all images in the list do NOT exist on disk.

        Parameters
        ----------
        imgexistnot : list or None
            List of image names expected NOT to exist.

        Returns
        -------
        pstr : str
            Combined string report of all non-existence checks.
        """
        pstr = ''
        if imgexistnot != None:
            if type(imgexistnot) == list:
                pstr += TestHelpers().check_ims(imgexistnot, False)
        return pstr

    def check_imval(self, imgval, epsilon=0.05):
        """
        Check that specified pixel values in images are approximately equal to expected values.

        Parameters
        ----------
        imgval : list or None
            List of tuples (imagename, value, position) to check pixel values (approximate).
        epsilon : float, optional
            Allowed relative tolerance for approximate comparison (default: 0.05).

        Returns
        -------
        pstr : str
            Combined string report of all pixel value checks.
        """
        pstr = ''
        if imgval != None:
            if type(imgval) == list:
                for ii in imgval:
                    if type(ii) == tuple and len(ii) == 3:
                        pstr += TestHelpers().check_pix_val(ii[0], ii[1], ii[2], epsilon=epsilon)
        return pstr

    def check_imvalexact(self, imgvalexact, epsilon=0.05):
        """
        Check that specified pixel values in images are exactly equal to expected values (within epsilon).

        Parameters
        ----------
        imgvalexact : list or None
            List of tuples (imagename, value, position) to check pixel values (exact).
        epsilon : float, optional
            Allowed absolute tolerance for exact comparison (default: 0.05).

        Returns
        -------
        pstr : str
            Combined string report of all exact pixel value checks.
        """
        pstr = ''
        if imgvalexact != None:
            if type(imgvalexact) == list:
                for ii in imgvalexact:
                    if type(ii) == tuple and len(ii) == 3:
                        pstr += TestHelpers().check_pix_val(ii[0], ii[1], ii[2], exact=True, epsilon=epsilon)
        return pstr

    def check_immask(self, imgmask):
        """
        Check that specified mask values in images match the expected values.

        Parameters
        ----------
        imgmask : list or None
            List of tuples (imagename, value, position) to check mask values.

        Returns
        -------
        pstr : str
            Combined string report of all mask value checks.
        """
        pstr = ''
        if imgmask != None:
            if type(imgmask) == list:
                for ii in imgmask:
                    if type(ii) == tuple and len(ii) == 3:
                        pstr += TestHelpers().check_pixmask(ii[0], ii[1], ii[2])
        return pstr

    def check_tabcache(self, tabcache, testname="check_tabcache"):
        """
        Check if there are any open tables in the CASA table cache after a run.

        Parameters
        ----------
        tabcache : bool
            If True, perform the check; if False, skip.
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        pstr : str
            String reporting whether open tables were found.
        """
        pstr = ''
        if tabcache == True:
            opentabs = _tb.showcache()
            if len(opentabs) > 0:
                pstr += "["+ testname +"] " + TestHelpers().verdict(False) + ": Found open tables after run \n"
        return pstr

    def check_stopcode(self, stopcode, ret, testname="check_stopcode"):
        """
        Check that the stopcode in the result dictionary matches the expected value.

        Parameters
        ----------
        stopcode : int or None
            Expected stop code value.
        ret : dict
            Result dictionary containing 'stopcode' key.
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        pstr : str
            String reporting the stopcode check.
        """
        pstr = ''
        if stopcode != None:
            if type(stopcode) == int:
                stopstr = "["+ testname +"] Stopcode is " + str(ret['stopcode']) + " (" + TestHelpers().verdict(ret['stopcode'] == stopcode)  +  " : should be " + str(stopcode) + ")\n"
                print(stopstr)
                pstr += stopstr
        return pstr

    def check_reffreq(self, reffreq, epsilon=0.05):
        """
        Check that the reference frequencies for a list of images match expected values within a tolerance.

        Parameters
        ----------
        reffreq : list or None
            List of tuples (imagename, reffreq) to check reference frequency.
        epsilon : float, optional
            Relative tolerance for the comparison (default: 0.05).

        Returns
        -------
        pstr : str
            Combined string report of all reference frequency checks.
        """
        pstr = ''
        if reffreq != None:
            if type(reffreq) == list:
                for ii in reffreq:
                    if type(ii) == tuple and len(ii) == 2:
                        pstr += TestHelpers().check_ref_freq(ii[0], ii[1], epsilon=epsilon)
        return pstr

    def check_tfmask(self, tfmask, testname="check_tfmask"):
        """
        Check that the mask name for each image matches the expected mask name.

        Parameters
        ----------
        tfmask : list or None
            List of tuples (imagename, maskname) to check mask names.
        testname : str, optional
            Name of the test (for reporting).

        Returns
        -------
        pstr : str
            Combined string report of all mask name checks.
        """
        pstr = ''
        if tfmask != None:
            if type(tfmask) == list:
                for ii in tfmask:
                    if type(ii) == tuple and len(ii) == 2:
                        _ia.open(ii[0])
                        mname = _ia.maskhandler('get')
                        mreport = "[" + testname + "]  T/F mask name for " + ii[0] +  " is : " + str(mname)
                        if mname==ii[1]:
                            mreport = mreport + " ("+TestHelpers().verdict(True) +" : should be " + str(ii[1]) + ") \n"
                        else:
                            mreport = mreport + " ("+TestHelpers().verdict(False) +" : should be " + str(ii[1]) + ") \n"
                        _ia.close()
                        pstr += mreport
            print(pstr)
        return pstr


    def get_log_length(self):
        """
        Get the size (in bytes) of the current CASA log file.

        Returns
        -------
        int
            Size of the log file in bytes.
        """
        return os.path.getsize(casalog.logfile())

    def check_logs(self, start, expected, testname="check_logs"):
        """ Test that there are log lines that match the expected regex strings (one line per expected string). """
        # Example usage:
        # logstart = test_helper.get_log_length()
        # tclean(...)
        # report = test_helper.check_logs(logstart, expected=[ r"-+ Run Minor Cycle Iterations  -+" ])
        import re

        # read all lines from the logfile that are relevant to this test
        lines = []
        with open(casalog.logfile(), 'r') as f:
            f.seek(start)
            lines = f.readlines()
        # casalog.post("Searching through " + str(len(lines)) + " log lines", "SEVERE") # debugging

        # find expected matches
        unmet = []
        for i in range(len(expected)):
            expectation = re.compile(expected[i])
            # casalog.post("expected["+str(i)+"]: "+expected[i], "SEVERE") # debugging
            found = -1
            for j in range(len(lines)):
                if (expectation.search(lines[j]) != None):
                    found = j
                    break
                else:
                    pass
                    # casalog.post("  X: " + lines[j].rstrip(), "SEVERE") # debugging
            if (found == -1):
                unmet.append(expected[i])
                # casalog.post("  expectation not met", "SEVERE") # debugging
            else:
                del lines[found]
                # casalog.post("  expectation met by line: " + lines[found].rstrip(), "SEVERE") # debugging

        # check that all expectations were met
        if (len(unmet) == 0):
            return "[ {} ]: found {} matching log lines (Pass)\n".format(testname, len(expected))
        else:
            return "[ {} ]: found {} out of {} matching log lines (Fail, unmet expectations: {})\n".format(testname, len(expected)-len(unmet), len(expected), ", ".join(unmet))

    def checkall(self, ret=None, peakres=None, modflux=None, iterdone=None, nmajordone=None, imgexist=None, imgexistnot=None, imgval=None, imgvalexact=None, imgmask=None, tabcache=True, stopcode=None, reffreq=None, firstcyclethresh=None, epsilon=0.05, tfmask=None, check_keywords_misc=True):
        """
        Run all major result and file/image checks for a test in a single call.

        Parameters
        ----------
        ret : dict, optional
            Result dictionary from tclean/deconvolve or similar tasks.
        peakres : float, optional
            Expected value for peak residual.
        modflux : float, optional
            Expected value for model flux.
        iterdone : int, optional
            Expected number of iterations done.
        nmajordone : int, optional
            Expected number of major cycles done.
        imgexist : list, optional
            List of image names expected to exist.
        imgexistnot : list, optional
            List of image names expected NOT to exist.
        imgval : list, optional
            List of tuples (imagename, value, position) to check pixel values (approximate).
        imgvalexact : list, optional
            List of tuples (imagename, value, position) to check pixel values (exact).
        imgmask : list, optional
            List of tuples to check mask value.
        tabcache : bool, optional
            Whether to check for open table cache after run.
        stopcode : int, optional
            Expected stop code in result dictionary.
        reffreq : list, optional
            List of tuples (imagename, reffreq) to check reference frequency.
        firstcyclethresh : float, optional
            Expected value for initial cycle threshold.
        epsilon : float, optional
            Relative tolerance for value comparisons (default: 0.05).
        tfmask : list, optional
            List of tuples (imagename, maskname) to check mask names.
        check_keywords_misc : bool, optional
            Whether to check miscinfo keywords in image headers.

        Returns
        -------
        pstr : str
            Combined string report of all checks performed.

        Notes
        -----
        This method is designed to be called from regression/unit test scripts for summary checking.
        """
        pstr = "[ checkall ] \n"
        if ret is not None and type(ret) == dict and len(ret) != 0:
            try:
                pstr = "[ check_ret_structure ] "
                summtype, isconform, emsg = TestHelpers().check_ret_structure(ret)
                if isconform:
                    msg = ' ( Pass : found all expected keys '
                    if len(emsg):
                        msg += ' : ' + emsg
                    msg += ' ) '
                else:
                    msg = ' ( Failed : some keys are missing ' + emsg + ' ) '
                message = 'Return dictionary struture check: type=' + summtype + msg
                pstr = pstr + message + "\n"
                if peakres is not None:
                    out, message = TestHelpers().check_val(val=TestHelpers().get_peak_res(ret), correctval=peakres, valname="peak res", epsilon=epsilon)
                    pstr = pstr + message
                if modflux is not None:
                    out, message = TestHelpers().check_val(val=TestHelpers().get_mod_flux(ret), correctval=modflux, valname="mod flux", epsilon=epsilon)
                    pstr = pstr + message
                if iterdone is not None:
                    out, message = TestHelpers().check_val(val=ret['iterdone'], correctval=iterdone, valname="iterdone", exact=True)
                    pstr = pstr + message
                if nmajordone is not None:
                    out, message = TestHelpers().check_val(val=ret['nmajordone'], correctval=nmajordone, valname="nmajordone", exact=True)
                    pstr = pstr + message
                if firstcyclethresh is not None:
                    out, message = TestHelpers().check_val(val=TestHelpers().get_first_cycle_thresh(ret), correctval=firstcyclethresh, valname='initial cyclethreshold', epsilon=epsilon)
                    pstr = pstr + message
            except Exception as e:
                logging.info(ret)
                raise
        logging.info("Epsilon: {}".format(epsilon))
        # Run image and mask existence/value checks, table cache, stopcode, reffreq, tfmask
        pstr += TestHelpers().check_imexist(imgexist, check_keywords_misc=check_keywords_misc)
        pstr += TestHelpers().check_imexistnot(imgexistnot)
        pstr += TestHelpers().check_imval(imgval, epsilon=epsilon)
        pstr += TestHelpers().check_imvalexact(imgvalexact, epsilon=epsilon)
        pstr += TestHelpers().check_immask(imgmask)
        pstr += TestHelpers().check_tabcache(tabcache)
        pstr += TestHelpers().check_stopcode(stopcode, ret)
        pstr += TestHelpers().check_reffreq(reffreq, epsilon=epsilon)
        pstr += TestHelpers().check_tfmask(tfmask)
        return pstr

    def check_final(self, pstr=""):
        """
        Post the test result string to the CASA logger and determine if any checks failed.

        Parameters
        ----------
        pstr : str, optional
            The string containing the results of previous checks.

        Returns
        -------
        bool
            True if all checks passed, False if any lines contain "(Fail".
        """
        import re
        casalog.post(pstr, 'INFO')
        if len(re.findall(r"\(.?Fail", pstr)) > 0:
            return False
        return True

    def extract_failing_lines(self, pstr=""):
        """
        Extract all lines from a result string that indicate a failed check.

        Parameters
        ----------
        pstr : str, optional
            The string containing the results of previous checks.

        Returns
        -------
        str
            All lines containing "(Fail", joined by OS line separator.
        """
        import re
        ret = []
        for match in re.findall(r"(.*\(.?Fail.*)", pstr):
            ret.append(match)
        return os.linesep.join(ret)
        
    def write_file(self, filename: str, str_text: str):
        """
        Save a string to a text file, overwriting if it already exists.

        Parameters
        ----------
        filename : str
            The path to the file to write.
        str_text : str
            The text to write into the file.

        Returns
        -------
        None

        Notes
        -----
        If the file already exists, it is deleted before writing.
        """
        inp = filename
        cmd = str_text
        # Remove file first if it exists to avoid appending
        if os.path.exists(inp):
            os.remove(inp)
        # Save to a file
        with open(inp, 'w') as f:
            f.write(cmd)
        f.close()
        return

    def mergeParaCubeResults(self, ret=None, parlist=[]):
        """
        Merge results from parallel cube imaging runs into a single dictionary.

        Used when tclean or similar tasks are run in parallel (e.g., MPI, Dask), and each node
        returns a sub-dictionary. This function merges the results for keys of interest as
        specified in parlist.

        Parameters
        ----------
        ret : dict, optional
            The return dictionary from a parallel imaging run (keyed by node).
        parlist : list of str, optional
            List of parameter names to merge (e.g., ['iterdone', 'nmajordone', 'peakres', 'modflux', 'stopcode']).

        Returns
        -------
        mergedret : dict
            The merged result dictionary.

        Notes
        -----
        For 'iterdone', the values are summed across all nodes.
        For 'nmajordone', the maximum value is taken across all nodes.
        For 'peakres' and 'modflux', the 'summaryminor' from the last node with nonempty summaryminor is used.
        For 'stopcode', the value from node1 is used.
        If ret is not a parallel cube result dictionary, it is returned as-is.
        """
        if ret is not None and isinstance(ret, dict):
            if list(ret.keys())[0].count('node'):
                mergedret = {}
                nodenames = list(ret.keys())
                # Must be parallel cube results
                if parlist.count('iterdone'):
                    retIterdone = 0
                    for inode in nodenames:
                        # Sum up iterdone from each node
                        retIterdone += ret[inode][int(inode.strip('node'))]['iterdone']
                    mergedret['iterdone'] = retIterdone
                if parlist.count('nmajordone'):
                    retNmajordone = 0
                    for inode in nodenames:
                        # Take the maximum nmajordone across nodes
                        retNmajordone = max(ret[inode][int(inode.strip('node'))]['nmajordone'], retNmajordone)
                    mergedret['nmajordone'] = retNmajordone
                if parlist.count('peakres'):
                    if 'summaryminor' not in mergedret:
                        for inode in nodenames:
                            nodeid = int(inode.strip('node'))
                            if len(ret[inode][nodeid]['summaryminor']) != 0:
                                lastnode = inode
                                lastid = nodeid
                        mergedret['summaryminor'] = ret[lastnode][lastid]['summaryminor']
                if parlist.count('modflux'):
                    if 'summaryminor' not in mergedret:
                        for inode in nodenames:
                            nodeid = int(inode.strip('node'))
                            if len(ret[inode][nodeid]['summaryminor']) != 0:
                                lastnode = inode
                                lastid = nodeid
                        mergedret['summaryminor'] = ret[lastnode][lastid]['summaryminor']
                if parlist.count('stopcode'):
                    # Use stopcode from node1
                    mergedret['stopcode'] = ret['node1'][1]['stopcode']
            else:
                mergedret = ret
        else:
            mergedret = ret
        return mergedret

    def checkKeyInNestedDict(self, k, d):
        """
        Recursively check if a specific key exists in a nested dictionary.

        Parameters
        ----------
        k : str
            The key to look for.
        d : dict
            The dictionary to search.

        Returns
        -------
        value : object or None
            The value corresponding to the first occurrence of the key, or None if not found.

        Notes
        -----
        Only the first match is returned; does not search all branches.
        Recurses into nested dictionaries until the key is found or all branches are exhausted.
        """
        if k in d:
            return d[k]
        for v in d.values():
            if isinstance(v, dict):
                return self.checkKeyInNestedDict(k, v)
        return None

    def check_mask(self, mname: str = ''):
        """
        Compute the sum of the mask values in a CASA image mask.

        Parameters
        ----------
        mname : str, optional
            Name of the mask image.

        Returns
        -------
        ss : float
            The sum of the mask values, or -1 if the mask does not exist.

        Notes
        -----
        Returns the sum of all mask pixel values. If the mask does not exist, returns -1.
        """
        if os.path.exists(mname):
            _ia.open(mname)
            ss = _ia.statistics()['sum']
            _ia.close()
        else:
            ss = -1
        return ss

    def fill_mask(self, mname: str = '', val: float = 0.0):
        """
        Fill all values in a mask image with a specified value.

        Parameters
        ----------
        mname : str, optional
            Name of the mask image.
        val : float, optional
            Value to assign to all mask pixels.

        Returns
        -------
        None

        Notes
        -----
        All mask pixels are set to the given value, overwriting any previous values.
        """
        _ia.open(mname)
        pix = _ia.getchunk()
        pix.fill(val)
        _ia.putchunk(pix)
        _ia.close()
