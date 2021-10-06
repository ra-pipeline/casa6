##########################################################################
# Test of the ATM ('atmosphere') CASA tool
#
# Copyright (C) 2021 European Southern Obervatory, ALMA partnership
# Copyright (C) 2021 Associated Universities, Inc. Washington DC, USA.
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
# Test added initially in CAS-8450
#
# Based on the requirements listed in casadocs found here:
# https://casadocs.readthedocs.io/en/latest/api/tt/casatools.atmosphere.html
# And the scripts found in the CASA5 repository under
# gcwrap/tools/atmosphere/scripts/
# Based also on the general description and examples from the old plone page:
# https://casa.nrao.edu/casadocs-devel/stable/global-tool-list/tool_atmosphere/about
#
##########################################################################
import unittest
import numpy

data_subdir = 'unittest/atmosphere'
try:
    # CASA 6
    from casatools import atmosphere, ctsys, quanta
    atmtool = atmosphere()
    qatool = quanta()
    datapath = ctsys.resolve(data_subdir)
except ImportError:
    # CASA 5
    import casac
    atmtool = casac.atmosphere()
    qatool = casac.quanta()
    datapath = os.environ.get('CASAPATH').split()[0] + '/casatestdata/' + subdir


# TODOs
# task simobserve, with thermalnoise=tsys-atm
# # ,mode='tsys-atm'"+\
#                               ",pground='560mbar',altitude='5000m'"+\
#                               ",waterheight='2km',relhum=20,pwv="+str(user_pwv)+"mm)"
# -> goes to simulator tool .setnoise, with mode='tsys-atm' / cal-corruptor

# - test_simobserve - function _get_atmsky, to produce tsky, tau0 and cross-compare against MS data noise  (introduced by the simulator.setnoise() with 'CalCorruptor'
# ---> similar or same use pattern as the "test with spectral data"  from AtmosphereTest.py
# functions _calc_alma_noise(), _get_atmsky()

# task_plotweather: like the test of initspectralwindow + initatmprofile (but + getGroundWH2O(, +getSpectralWindow) , then with setUserWH2O and getDrOpacitySpec + getWetOpacitySpec

# task_plotbandpass: initatm (with altitude=5059m + initspectralwindow+setuserWH20
#    P = 563.0
#    H = 20.0
#    T = 273.0
# +getNumChan, getTebbSky, getDry/WetOpacitySpec, +getTebbSkySpec, +getChanFreq
#
# ---> also similar pipeline/extern/findContinuum,

# -> pipeline/hifa/heuristics/atm.py

def check_atm_ret_profile(obj, prof):
    obj.assertTrue(isinstance(prof, tuple))
    obj.assertTrue(len(prof), 2)
    obj.assertTrue(isinstance(prof[0], str))
    obj.assertTrue(isinstance(prof[1], dict))


def check_atm_ret_empty_profile(obj, prof):
    check_atm_ret_profile(obj, prof)  # + all units present, + all values 0


def check_atm_multi_ret_profile(obj, multi_ret, nlayers=19):
    """
    Checks all the return values from getProfile()
    getProfile() returns this many things (text description followed by individual variables:
    (prof_dsc, thick, temp, h2o_mass, h2o_num, press, o3, co, n2o) = atmtool.getProfile()
    """
    prof_dsc = multi_ret[0]
    obj.assertTrue(isinstance(prof_dsc, str))
    obj.assertTrue('Number of layers returned: {}'.format(nlayers) in prof_dsc)
    obj.assertEqual(nlayers + 2, prof_dsc.count('\n'))

    (thick, temp, h2o_mass, h2o_num, press, o3, co, n2o) = multi_ret[1:]
    for pvar in (thick, temp, h2o_mass, h2o_num, press, o3, co, n2o):
        obj.assertTrue(isinstance(pvar, dict))
        obj.assertTrue('unit' in pvar)
        obj.assertTrue(isinstance(pvar['unit'], str))
        obj.assertTrue('value' in pvar)
        obj.assertTrue(isinstance(pvar['value'], numpy.ndarray))
        obj.assertEqual((nlayers, ), pvar['value'].shape)


def check_empty_quantity(obj, quantity):
    """
    An 'empty' quantity is:
       {'unit': '', 'value': array([], dtype=float64)},
    returned by some functions when not correctly initialized, parameterized, etc.

    :param obj: unittest object that can run assert functions
    :param quantity: quantity object (dict) to check
    """
    obj.assertTrue(isinstance(quantity, dict))
    obj.assertEqual(quantity['unit'], '')
    obj.assertTrue(isinstance(quantity['value'], numpy.ndarray))
    obj.assertEqual(quantity['value'].shape, (0,))


def check_quantity_scalar(obj, quantity, unit, val, places=3):
    """
    Checks the units and value. Uses unittest's assert functions to produce a test
    failure if the checks fail.
    The value is check up to a given number of decimal places, using the assertAlmostEqual
    'places' parameter.

    :param obj: unittest object that can run assert functions
    :param quantity: quantity object to check
    :param unit: expected unit of the quantity
    :param val: expected value of the quantity
    :param places: how many decimal places to compare against the value, as in
    assertAlmostEuqal
    """
    obj.assertTrue(isinstance(quantity, dict))
    obj.assertEqual(quantity['unit'], 'neper')
    obj.assertTrue(isinstance(quantity['value'], numpy.ndarray))
    obj.assertEqual(quantity['value'].shape, (1,))
    obj.assertAlmostEqual(quantity['value'][0], 0.01112248, places=3)


class atm_functions_test(unittest.TestCase):
    """ borrows from old tools/atmosphere/scripts/AtmosphereTest.py"""

    # close() and done() equivalent
    #
    # updateAtmProfile()
    def test_set_skybackgroundtemperature(self):
        res = atmtool.setSkyBackgroundTemperature(qatool.quantity(2.73, 'K'))
        self.assertEqual(res, False)

    def test_const_atm(self):
        alt = qatool.quantity(2550., 'm')
        tmp = qatool.quantity(270.32, 'K')
        pre = qatool.quantity(73585., 'Pa')
        mxA = qatool.quantity(45000., 'm')
        hum = 20.0
        wvl = qatool.quantity(-0.0056, 'K/m')
        dpr = qatool.quantity(500., 'Pa')
        dpm = 1.5
        h0 = qatool.quantity(2000., 'm')
        att = 1
        atm = atmtool.initAtmProfile(alt, tmp, pre, mxA, hum, wvl, dpr, dpm, h0, att)
        # returns a string with human readable info + dict of
        # quantities passed to the init function (except two of the
        # quantities, the 'hum', and 'dpm' which are in the text
        # description but not in the dictionary)

    def test_get_groundWH2(self):
        wh2o = atmtool.getGroundWH2O()
        self.assertEqual(wh2o['unit'], 'mm')
        self.assertAlmostEqual(wh2o['value'][0], 1.57051973, places=5)

    def test_get_profile(self):
        prof = atmtool.getProfile()

    def test_init_spectral_window(self):
        nbands = 1
        fC = qatool.quantity(88., 'GHz')
        fW = qatool.quantity(.5, 'GHz')
        fR = qatool.quantity(.5, 'GHz')
        prof = atmtool.initSpectralWindow(nbands, fC, fW, fR)

    def test_get_opacity(self):
        foo = atmtool.getDryOpacity()
        wet = atmtool.getWetOpacity()
        wet['value'][0]
        wet['unit']

    def test_get_abs_coeff(self):
        foo = atmtool.getAbsH2OLines(0, 0)
        foo['value'][0]
        h2o_1 = atmtool.getAbsH2OLines(1, 0)
        h2o_1['value'][0]
        h2o_2 = atmtool.getAbsH2OLines(2, 0)
        h2o_2['value'][0]

    def test_sky_brightness(self):
        atmtool.setAirMass(1.51)
        atmtool.setSkyBackgroundTemperature(qatool.quantity(2.73, 'K'))
        atmtool.setUserWH2O(qatool.quantity(4.05, 'mm'))
        # print "SkyBrightness =", , " TEBB"
        tebb = atmtool.getTebbSky()
        tebb['value'][0]
        unit = atmtool.getTebbSky()['unit']

    # double-check: pipeline/h/tasks/common/atmutil.py:get_transmission()
    # double-check: also exercised in pipeline/hifa/heuristics/atm.py
    # double-check: Also exercised in pipeline/hif/tasks/tclean/plot_spectra.py
    def test_spectral_data(self):
        nb = 2
        fC = qatool.quantity([88., 90.], 'GHz')
        fW = qatool.quantity([.5, .5], 'GHz')
        fR = qatool.quantity([.125, .125], 'GHz')

        atmtool.initSpectralWindow(nb, fC, fW, fR)
        n = atmtool.getNumChan(0)
        # print nb, " bands ", n, "channels(s)"
        # print "Test: Opacity getOpacitySpec"
        for s in range(atmtool.getNumSpectralWindows()):
            # print "band", s
            for i in range(n):
                # print " - dryOpacity ",
                dry = atmtool.getDryOpacitySpec(s)[1][i]
                # " wet Opacity ",
                wet = atmtool.getWetOpacitySpec(s)[1]
                wet['value'][i]
                wet['unit']

        # print "Test of SkyBrightness calculations"
        atmtool.setAirMass(1.51)
        atmtool.setSkyBackgroundTemperature(qatool.quantity(2.73, 'K'))
        atmtool.setUserWH2O(qatool.quantity(4.05, 'mm'))
        unit = atmtool.getTebbSky()['unit']
        for s in range(atmtool.getNumSpectralWindows()):
            for i in range(n):
                # print "Band",
                s
                # " channel ",
                i
                # "TebbSky = ",
                tebb = atmtool.getTebbSky(i, s)
                tebb['value'][0]


class atm_uninit_functions_test(unittest.TestCase):
    """ borrows from old tools/atmosphere/scripts/AtmosphereTest.py"""

    @classmethod
    def setUpClass(cls):
        pass

    def test_uninit_add_spectralwindow(self):
        with self.assertRaises(TypeError):
            res = atmtool.addSpectralWindow({'fail init'})

        res = atmtool.addSpectralWindow(qatool.quantity(-1, 'GHz'))
        self.assertTrue(res)

    def test_uninit_close(self):
        res = atmtool.close()
        self.assertTrue(res)

    def test_uninit_done(self):
        res = atmtool.done()
        self.assertTrue(res)

    # The following get functions should produce Exceptions RuntimeError with message
    # like "Spectral window is not defined yet" when the tool is not correctly initialized
    def test_uninit_get_abscolines(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsCOLines(0)

    def test_uninit_get_absdrycont(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsDryCont(0)

    def test_uninit_get_absh2ocont(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsH2OCont(0)

    def test_uninit_get_absh2olines(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsH2OLines(0)

    def test_uninit_get_absn2olines(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsN2OLines(0)

    def test_uninit_get_abso2lines(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsO2Lines(0)

    def test_uninit_get_abso3lines(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsO3Lines(0)

    def test_uninit_get_abstotaldry(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsTotalDry(0)

    def test_uninit_get_abstotalwet(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAbsTotalWet(0)

    def test_uninit_get_airmass(self):
        airmass = atmtool.getAirMass()
        self.assertEqual(airmass, -1)

    def test_uninit_get_atmversion(self):
        res = atmtool.getAtmVersion()
        self.assertTrue(isinstance(res, str))
        self.assertTrue('ATM-' in res)

    def test_uninit_get_averagetebbsky(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAverageTebbSky(0)

    def test_uninit_get_averagetrjsky(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getAverageTrjSky(0)

    def test_uninit_get_bandwidth(self):
        bandw = atmtool.getBandwidth()
        check_empty_quantity(self, bandw)

    def test_uninit_get_basicatmparms(self):
        res = atmtool.getBasicAtmParms()
        print('basic: {}'.format(res))
        # TODO: dict with parameters, all 0, with their right units

    def test_uninit_get_colinesopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getCOLinesOpacity()

    def test_uninit_get_colinespathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getCOLinesPathLength()

    def test_uninit_get_chanfreq(self):
        freq = atmtool.getChanFreq()
        check_empty_quantity(self, freq)

    def test_uninit_get_channum(self):
        num = atmtool.getChanNum('')
        self.assertEqual(num, -1)

    def test_uninit_get_chansep(self):
        sep = atmtool.getChanSep()
        check_empty_quantity(self, sep)

    def test_uninit_get_dispersivepathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getDispersivePathLength()

    def test_uninit_get_dispersivephasedelay(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getDispersivePhaseDelay()

    def test_uninit_get_dispersivewetpathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getDispersiveWetPathLength()

    def test_uninit_get_dispersivewetphasedelay(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getDispersiveWetPhaseDelay()

    def test_uninit_get_drycontopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getDryContOpacity()

    def test_uninit_get_dryopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getDryOpacity()

    def test_uninit_get_dryopacityspec(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getDryOpacitySpec()

    def test_uninit_get_groundwh2o(self):
        wh20 = atmtool.getGroundWH2O()
        check_empty_quantity(self, wh20)

    def test_uninit_get_geth2ocontopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getH2OContOpacity()

    def test_uninit_get_geth2olinesopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getH2OContOpacity()

    def test_uninit_get_getmaxfreq(self):
        maxfreq = atmtool.getMaxFreq()
        check_empty_quantity(self, maxfreq)

    def test_uninit_get_getminfreq(self):
        maxfreq = atmtool.getMinFreq()
        check_empty_quantity(self, maxfreq)

    def test_uninit_get_n2olinesopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getN2OLinesOpacity()

    def test_uninit_get_n2olinespathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getN2OLinesPathLength()

    def test_uninit_get_nondispersivedrypathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getNonDispersiveDryPathLength()

    def test_uninit_get_get_nondispersivedryphasedelay(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getNonDispersiveDryPhaseDelay()

    def test_uninit_get_nondispersivepathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getNonDispersivePathLength()

    def test_uninit_get_get_nondispersivephasedelay(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getNonDispersivePhaseDelay()

    def test_uninit_get_nondispersivewetpathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getNonDispersiveWetPathLength()

    def test_uninit_get_get_nondispersivewetphasedelay(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getNonDispersiveWetPhaseDelay()

    def test_uninit_get_numchan(self):
        nchan = atmtool.getNumChan()
        self.assertEqual(nchan, -1)

    def test_uninit_get_numlayers(self):
        nlayers = atmtool.getNumLayers()
        self.assertEqual(nlayers, -1)

    def test_uninit_get_numspectralwindows(self):
        nspw = atmtool.getNumSpectralWindows()
        self.assertEqual(nspw, -1)

    def test_uninit_get_o2linesopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getO2LinesOpacity()

    def test_uninit_get_o2linespathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getO2LinesPathLength()

    def test_uninit_get_o3linesopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getO3LinesOpacity()

    def test_uninit_get_o3linespathlength(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getO3LinesPathLength()

    def test_uninit_get_profile(self):
        prof = atmtool.getProfile()
        check_atm_ret_empty_profile(self, prof)

    def test_uninit_get_refchan(self):
        rchan = atmtool.getRefChan()
        self.assertEqual(rchan, -1)

    def test_uninit_get_refFreq(self):
        rfreq = atmtool.getRefFreq()
        check_empty_quantity(self, rfreq)

    def test_uninit_get_skybackgroundtemperature(self):
        temp = atmtool.getSkyBackgroundTemperature()
        check_empty_quantity(self, temp)

    def test_uninit_get_spectralwindow(self):
        spw = atmtool.getSpectralWindow()
        check_empty_quantity(self, spw)

    def test_uninit_get_tebbsky(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getTebbSky()

    def test_uninit_get_tebbskySpec(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getTebbSkySpec()

    def test_uninit_get_trjsky(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getTrjSky()

    def test_uninit_get_trjskyspec(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getTrjSkySpec()

    def test_uninit_get_userwh20(self):
        wh2o = atmtool.getUserWH2O()
        check_empty_quantity(self, wh2o)

    def test_uninit_get_wetopacity(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getWetOpacity()

    def test_uninit_get_wetopacityspec(self):
        with self.assertRaises(RuntimeError):
            res = atmtool.getWetOpacitySpec()

    def test_uninit_init_atmprofile(self):
        # This function should not perform a proper / successful initialization, as
        # the other functions of this test class expect an united atm tool
        with self.assertRaises(TypeError):
            res = atmtool.initAtmProfile(1)

    def test_uninit_init_spectralwindow(self):
        # This function should not perform a proper / successful initialization, as
        # the other functions of this test class expect an united atm tool, and uninited
        # spectral windows
        with self.assertRaises(RuntimeError):
            res = atmtool.initSpectralWindow({'fail init'})

        m1ghz = qatool.quantity(-1, 'GHz')
        with self.assertRaises(RuntimeError):
            res = atmtool.initSpectralWindow(-1, m1ghz, m1ghz, m1ghz)

    def test_uninit_list_atmospheretypes(self):
        atm_types = atmtool.listAtmosphereTypes()
        self.assertTrue(isinstance(atm_types, list))
        self.assertTrue(len(atm_types), 5)
        for item in atm_types:
            self.assertTrue(isinstance(item, str))

    def test_uninit_set_airmass(self):
        res = atmtool.setAirMass(-1)
        self.assertEqual(res, False)

    def test_uninit_set_skybackgroundtemperature(self):
        with self.assertRaises(TypeError):
            res = atmtool.setSkyBackgroundTemperature(-1)

        res = atmtool.setSkyBackgroundTemperature(qatool.quantity(-1.3, 'K'))
        self.assertEqual(res, False)

        res = atmtool.setSkyBackgroundTemperature(qatool.quantity(2.73, 'K'))
        self.assertEqual(res, True)

    def test_uninit_set_userwh2o(self):
        with self.assertRaises(TypeError):
            res = atmtool.setUserWH2O(-1)

        res = atmtool.setUserWH2O(qatool.quantity(1.5, 'mm'))
        self.assertEqual(res, False)

        res = atmtool.setUserWH2O(qatool.quantity(-1.5, 'mm'))
        self.assertEqual(res, False)

    def test_uninit_update_atmprofile(self):
        # Note this function should not perform a proper / successful initialization, as
        # the other functions of this test class expect an united atm tool
        with self.assertRaises(TypeError):
            res = atmtool.updateAtmProfile(1)


class atm_type_test(unittest.TestCase):
    """ borrows from old tools/atmosphere/scripts/AtmosphereTest.py, AtmosphereTypeTest.py,
    and AtmTypeTest.py"""

    alt = qatool.quantity(2550., 'm')
    tmp = qatool.quantity(270.32, 'K')
    pre = qatool.quantity(73585., 'Pa')
    mxA = qatool.quantity(45000., 'm')
    hum = 20.0
    wvl = qatool.quantity(-0.0056, 'K/m')
    dpr = qatool.quantity(500., 'Pa')
    dpm = 1.5
    h0 = qatool.quantity(2000., 'm')

    def test_atmosphere_type(self):
        supported_types = ['1 - TROPICAL', '2 - MIDLATSUMMER', '3 - MIDLATWINTER',
                           '4 - SUBARTSUMMER', '5 - SUBARTWINTER']
        types = atmtool.listAtmosphereTypes()
        self.assertEqual(types, supported_types)

    def test_atmtpe_tropical(self):
        """ init """
        att = 1
        myatm = atmtool.initAtmProfile(self.alt, self.tmp, self.pre, self.mxA, self.hum,
                                       self.wvl, self.dpr, self.dpm, self.h0, self.att)
        params = atmtool.getBasicAtmParms()
        # test for type params[0]
        # Ground temperature T:         270.32 K
        # Ground pressure P:            735.85 mb
        # Relative humidity rh:         20 %
        # Scale height h0:              2 km
        # Pressure step dp:             5 mb
        # Altitude alti:                2550 m
        # Attitude top atm profile:     45 km
        # Pressure step factor:         1.5
        # Tropospheric lapse rate:      -5.6 K/km
        # Atmospheric type:             TROPICAL
        # User-defined temperature profile: OFF

    def test_atmtpe_midlatsummer(self):
        att = 2
        myatm = atmtool.initAtmProfile(self.alt, self.tmp, self.pre, self.mxA, self.hum,
                                       self.wvl, self.dpr, self.dpm, self.h0, self.att)
        params = atmtool.getBasicAtmParms()
        pass

    def test_atmtpe_midlatwinter(self):
        att = 3
        myatm = atmtool.initAtmProfile(self.alt, self.tmp, self.pre, self.mxA, self.hum,
                                       self.wvl, self.dpr, self.dpm, self.h0, self.att)
        params = atmtool.getBasicAtmParms()
        pass

    def test_atmtpe_subartsummer(self):
        att = 4
        myatm = atmtool.initAtmProfile(self.alt, self.tmp, self.pre, self.mxA, self.hum,
                                       self.wvl, self.dpr, self.dpm, self.h0, self.att)
        params = atmtool.getBasicAtmParms()
        pass

    def test_atmtpe_subartwinter(self):
        att = 5
        myatm = atmtool.initAtmProfile(self.alt, self.tmp, self.pre, self.mxA, self.hum,
                                       self.wvl, self.dpr, self.dpm, self.h0, self.att)
        params = atmtool.getBasicAtmParms()
        pass


class atm_profile_test(unittest.TestCase):
    """ borrows from old tools/atmosphere/scripts/AtmProfileTest.py"""

    def test_init_profile(self):
        """ init """
        atmtool.initAtmProfile(dP=qatool.quantity(5.0, 'mbar'), dPm=1.1)
        prof = atmtool.getProfile()
        # + getNumLayers, getNumSpectralWindows, getNumChan per spw, etc.


class atm_refractive_index_test(unittest.TestCase):
    """ borrows from old tools/atmosphere/scripts/RefractiveIndexProfileTest.py"""
    def test_a(self):
        """ init """
        pass


class atm_sky_status_test(unittest.TestCase):
    """ borrows from old tools/atmosphere/scripts/SkyStatusTest.py"""

    def test_a(self):
        """ init """
        pass


class atm_spectral_grid_test(unittest.TestCase):
    """ borrows from old tools/atmosphere/scripts/SpectralGridTest.py"""

    def test_a(self):
        """ init """
        pass


class atm_examples_test(unittest.TestCase):
    """
    Based on the examples included in the old plone page:
    https://casa.nrao.edu/casadocs-devel/stable/global-tool-list/tool_atmosphere/examples
    (not included at the moment in the new casadocs)
    """

    def test_minimum_execution(self):
        """ Minimum execution -
        Default atmospheric profile, obtain opacities of wet and dry components in 100GHz."""
        prof = atmtool.initAtmProfile()
        check_atm_ret_profile(self, prof)

        nchan = atmtool.initSpectralWindow(1, "100GHz", "500kHz", "0Hz")
        self.assertEqual(nchan, 1)

        dry_opacity = atmtool.getDryOpacity(0, 0)
        self.assertAlmostEqual(0.011222539883521659, dry_opacity, places=3)

        wet_opacity = atmtool.getWetOpacity(0, 0)
        check_quantity_scalar(self, wet_opacity, unit='neper', val=0.01112248, places=3)

    def test_define_atm_profile(self):
        prof = atmtool.initAtmProfile(humidity=20.0, temperature="273K", altitude="5059m",
                                      pressure="563mbar", atmType=3)

        check_atm_ret_profile(self, prof)

        # getProfile returns this many things (text description followed by indiv variables):
        # (prof_dsc, thick, temp, h2o_mass, h2o_num, press, o3, co, n2o) = atmtool.getProfile
        multi_ret = atmtool.getProfile()
        check_atm_multi_ret_profile(self, multi_ret)

    def test_define_atm_profile_user_temperatures(self):
        # construct by user defined temperature profile
        atm_altitudes = [5100.0, 6000.0, 8000.0, 11000.0, 15000.0]  # meter
        atm_temperature = [266.08, 267.02, 256.32, 234.54, 213.34]  # Kelvin
        out = atmtool.initAtmProfile(humidity=20.0, temperature="273K", altitude="5059m", pressure="563mbar", atmType=3, layerBoundaries=atm_altitudes, layerTemperature=atm_temperature)
        print(out)

    def test_setup_spectral_windows(self):
        nchan0 = atmtool.initSpectralWindow(1, fCenter="100GHz", fWidth="1.5GHz", fRes="15MHz")
        print(nchan0)

        atmtool.addSpectralWindow(fCenter="200GHz", fWidth="50MHz", fRes="10MHz")
        spw1 = atmtool.getSpectralWindow(1)
        print(spw1)

    def test_get_atmospheric_transmission(self):
        out = atmtool.initAtmProfile()
        nchan0 = atmtool.initSpectralWindow(1, fCenter="100GHz", fWidth="1.5GHz", fRes="15MHz")
        atmtool.setUserWH2O("1.7mm")
        dry_opacity = atmtool.getDryOpacitySpec(0)
        print(dry_opacity)
        wet_opacity = atmtool.getWetOpacitySpec(0)

        dry = atmtool.getDryOpacitySpec(0)[1]
        wet = atmtool.getWetOpacitySpec(0)[1]['value']
        airmass = 1.5
        transmission = numpy.exp(-airmass*(dry+wet))
        print(transmission)


def suite():
    return [atm_functions_test,
            atm_uninit_functions_test,
            atm_type_test,
            atm_profile_test,
            atm_refractive_index_test,
            atm_sky_status_test,
            atm_spectral_grid_test,
            atm_examples_test]


if __name__ == '__main__':
    unittest.main()
