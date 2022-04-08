########################################################################
# test_tool_image_beamarea.py
#
# Copyright (C) 2018
# Associated Universities, Inc. Washington DC, USA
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
# CAS-12700
#
# Based on the requirements listed in casadocs found here:
# https://casadocs.readthedocs.io/en/stable/api/tt/casatools.image.html#casatools.image.image.beamarea
#
##########################################################################

import os
import shutil
import unittest
import numpy as np

from casatools import image

# ctsys_resolve = ctsys.resolve


# datapath = 'unittest/ia_transpose/'

class ia_beamarea_test(unittest.TestCase):
    
    def setUp(self):
        pass

    def tearDown(self):
        pass

    def test_exceptions(self):
        """Test various exception cases"""
        def __test_exception(method_parms, expected_msg):
            res = None
            with self.assertRaises(RuntimeError) as cm:
                res = ia.beamarea(**method_parms)
            print('res', res)
            got_exception = cm.exception
            pos = str(got_exception).find(expected_msg)
            self.assertNotEqual(
                    pos, -1, msg=f'Unexpected exception was thrown: {got_exception}'
                )
            
        
        ia = image()
        # no beam
        ia.fromshape('', [200,200,4,10])
        __test_exception({},
                'This image has no beam(s). The setrestoringbeam() method may be '
                'used to set its beam(s).'
            ) 
        # channel too high
        ia.setrestoringbeam(
                major='3arcmin', minor='1arcmin', pa='40deg', channel=0,
                polarization=0
            )
        parms = {}
        parms['channel'] = 15
        parms['polarization'] = 0
        __test_exception(
                parms,
                'This image only has 10 channels, so a channel value less than '
                'or equal to 9 must be specified.'
            ) 
        parms['channel'] = 8
        parms['polarization'] = 5
        __test_exception(
                parms,
                'This image only has 4 polarizations, so a polarization value '
                'less than or equal  to 3 must be specified.'
            ) 
        parms['channel'] = -1
        parms['polarization'] = 0
        __test_exception(
                parms,
                'In the case of a multibeam image, either both channel and '
                'polarization must be non-negative, or both must be negative.'
            ) 
        parms['channel'] = 0
        parms['polarization'] = -1
        __test_exception(
                parms,
                'In the case of a multibeam image, either both channel and '
                'polarization must be non-negative, or both must be negative.'
            ) 
        ia.done()        

    def test_single_beam(self):
        """Test getting area for a single beam"""
        ia = image()
        ia.fromshape('', [200,200,4,10])
        ia.setrestoringbeam(major='3arcmin', minor='1arcmin', pa='40deg')
        expec = ia.beamarea()
        for chan in (-1, 3, 13):
            for stokes in (-1, 3, 13):
                got = ia.beamarea(channel=chan, polarization=stokes)
                for k in ('arcsec2', 'pixels'):
                    self.assertEqual(got[k], expec[k])
        ia.done()

    def test_multi_beams(self):
        """Test getting the area for multiple beams"""
        ia = image()
        # polarization axis before spectral axis
        ia.fromshape('', [200,200,4,10])
        ia.setrestoringbeam(
                major='3arcmin', minor='1arcmin', pa='40deg', channel=0,
                polarization=0
            )
        ia.setrestoringbeam(
                major='5arcmin', minor='4arcmin', pa='40deg', channel=3,
                polarization=1
            )
        got = ia.beamarea()
        f = np.pi/(4*np.log(2))
        expec_pix = np.full([4, 10], f*3*1)
        expec_pix[1, 3] = f*5*4
        expec_as2 = 3600*expec_pix
        self.assertTrue(np.allclose(got['pixels'], expec_pix))
        self.assertTrue(np.allclose(got['arcsec2'], expec_as2))
        for i in range(4):
            for j in range(10):
                expec_pix = f*5*4 if i == 1 and j == 3 else f*3*1
                expec_as2 = 3600*expec_pix
                got = ia.beamarea(channel=j, polarization=i)
                self.assertTrue(np.isclose(got['pixels'], expec_pix))
                self.assertTrue(np.isclose(got['arcsec2'], expec_as2))
        ia.done()

        # spectral axis before polarization axis
        ia.fromshape('', [200,200,10,4])
        ia.setrestoringbeam(
                major='3arcmin', minor='1arcmin', pa='40deg', channel=0,
                polarization=0
            )
        ia.setrestoringbeam(
                major='5arcmin', minor='4arcmin', pa='40deg', channel=3,
                polarization=1
            )
        got = ia.beamarea()
        expec_pix = np.full([10, 4], f*3*1)
        expec_pix[3, 1] = f*5*4
        expec_as2 = 3600*expec_pix
        self.assertTrue(np.allclose(got['pixels'], expec_pix))
        self.assertTrue(np.allclose(got['arcsec2'], expec_as2))
        for i in range(10):
            for j in range(4):
                expec_pix = f*5*4 if i == 3 and j == 1 else f*3*1
                expec_as2 = 3600*expec_pix
                got = ia.beamarea(channel=i, polarization=j)
                self.assertTrue(np.isclose(got['pixels'], expec_pix))
                self.assertTrue(np.isclose(got['arcsec2'], expec_as2))
        ia.done()


if __name__ == '__main__':
    unittest.main()
