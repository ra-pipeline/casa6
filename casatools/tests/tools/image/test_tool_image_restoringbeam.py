########################################################################
# test_tool_image_restoringbeam.py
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
# https://casadocs.readthedocs.io/en/stable/api/tt/casatools.image.html#casatools.image.image.restoringbeam
#
##########################################################################

import os
import shutil
import unittest
import numpy as np

from casatools import image, quanta

class ia_restoringbeam_test(unittest.TestCase):
    
    __ia = image()
    __qa = quanta()

    def setUp(self):
        pass

    def tearDown(self):
        self.__ia.done()

    def test_exceptions(self):
        """Test various exception cases"""
        def __test_exception(method_parms, expected_msg):
            res = None
            with self.assertRaises(RuntimeError) as cm:
                res = ia.restoringbeam(**method_parms)
            got_exception = cm.exception
            pos = str(got_exception).find(expected_msg)
            self.assertNotEqual(
                pos, -1, msg=f'Unexpected exception was thrown: {got_exception}'
            )
            
        
        ia = self.__ia
        ia.fromshape('', [200,200,4,10])
        # mbret='matrix' tests
        # mbret='matrix' without per-plane beams
        parms = {}
        parms['mbret'] = 'm'
        __test_exception(
            parms,
            'mbret=\'matrix\' only makes sense if the image has per-plane '
            'beams. This image does not.'
        ) 
        ia.setrestoringbeam(major='3arcmin', minor='1arcmin', pa='40deg')
        __test_exception(
            parms,
            'mbret=\'matrix\' only makes sense if the image has per-plane '
            'beams. This image does not.'
        ) 
        ia.setrestoringbeam(remove=True)
        ia.setrestoringbeam(
            major='3arcmin', minor='1arcmin', pa='40deg', channel=0,
            polarization=0
        )
        parms['channel'] = 0
        __test_exception(
            parms,
            'mbret=\'matrix\' only makes sense if both channel and '
            'polarization are negative'
        ) 
        parms = {}
        parms['polarization'] = 0
        parms['mbret'] = 'm'
        __test_exception(
            parms,
            'mbret=\'matrix\' only makes sense if both channel and '
            'polarization are negative'
        ) 
        # mbret='list' and image has per-plane beam tests tests
        # no channel axis, but channel specified
        ia.fromshape("", [20, 20, 4])
        ia.setrestoringbeam(
            major='3arcmin', minor='1arcmin', pa='40deg', channel=0,
            polarization=0
        )
        parms = {}
        parms['channel'] = 0
        parms['polarization'] = 0
        ia.fromshape("", [20, 20, 10])
        ia.setrestoringbeam(
            major='3arcmin', minor='1arcmin', pa='40deg', channel=0,
            polarization=0
        )
        parms = {}
        parms['channel'] = 0
        parms['polarization'] = 0
        # channel too high
        parms = {}
        parms['channel'] = 15
        parms['polarization'] = 0
        __test_exception(
            parms,
            'channel value specified as 15 must be less than the number of '
            'channels in the image, which is 10.'
        ) 
        ia.fromshape("", [20, 20, 4, 10])
        ia.setrestoringbeam(
            major='3arcmin', minor='1arcmin', pa='40deg', channel=0,
            polarization=0
        )
        parms = {}
        parms['channel'] = 8
        parms['polarization'] = 5
        __test_exception(
            parms,
            'polarization value must be less than the number of polarization '
            'planes in the image, which is 4'
        ) 
        parms['channel'] = -1
        parms['polarization'] = 0
        __test_exception(
            parms,
            'Exception: In the case of an image with both a nondegenerate '
            'spectral axis and a nondegenerate polarization axis either both '
            'channel and polarization must be positive, or both must be '
            'negative.'
        ) 
        parms['channel'] = 0
        parms['polarization'] = -1
        __test_exception(
            parms,
            'Exception: In the case of an image with both a nondegenerate '
            'spectral axis and a nondegenerate polarization axis either both '
            'channel and polarization must be positive, or both must be '
            'negative.'
        )
        parms = {}
        parms['mbret'] = 'bogus'
        __test_exception(
            parms,
            'Unsupported mbret value bogus'
        )
        ia.done()


    def test_empty_return(self):
        """
        Test that an empty dictionary is returned if mbret='list' and the image
        has no beam(s)
        """
        ia = self.__ia
        ia.fromshape("", [20, 20, 4, 5])
        self.assertEquals(
            ia.restoringbeam(), {},
            'Empty dictionary was not returned but should have been'
        )
        ia.done()

    def test_single_beam(self):
        """
        Test that a single global beam is always returned if mbret='list', no
        matter what the values of channel and polarization are
        """
        ia = self.__ia
        qa = self.__qa
        ia.fromshape("", [20, 20, 4, 5])
        bmaj = qa.quantity('5arcsec')
        bmin = qa.quantity('4arcsec')
        bpa = qa.quantity('40deg')
        ia.setrestoringbeam(major=bmaj, minor=bmin, pa=bpa)
        for c in range(-2, 10):
            for p in range(-2, 10):
                beam = ia.restoringbeam(channel=c, polarization=p)
                self.assertEquals(
                    beam['major'], bmaj, 'returned beam major axis incorrect'
                )
                self.assertEquals(
                    beam['minor'], bmin, 'returned beam minor axis incorrect'
                )
                self.assertEquals(
                    beam['positionangle'], bpa,
                    'returned beam position angle incorrect'
                )
        ia.done()

    def test_per_plane_beams_list_mode(self):
        """
        Test retrieving beams for an image with per-plane beams using mode='list'
        """
        # test specifying specific channel/polarization pair returns correct beam
        ia = self.__ia
        qa = self.__qa
        ia.fromshape("", [20, 20, 4, 5])
        bmaj0 = qa.quantity('5arcsec')
        bmin0 = qa.quantity('4arcsec')
        bpa0 = qa.quantity('40deg')
        ia.setrestoringbeam(
            major=bmaj0, minor=bmin0, pa=bpa0, channel=0, polarization=0
        )
        bmaj1 = qa.quantity('7arcsec')
        bmin1 = qa.quantity('6arcsec')
        bpa1 = qa.quantity('50deg')
        ia.setrestoringbeam(
            major=bmaj1, minor=bmin1, pa=bpa1, channel=3, polarization=2
        )
        for c in range(5):
            for p in range(4):
                if c == 3 and p == 2:
                    bmaje = bmaj1
                    bmine = bmin1
                    bpae = bpa1
                else:
                    bmaje = bmaj0
                    bmine = bmin0
                    bpae = bpa0
                ret = ia.restoringbeam(channel=c, polarization=p)
                emsg = (
                    f'Incorrect beam returned for channel={c}, polarization={p}'
                )
                self.assertEquals(ret['major'], bmaje, emsg)
                self.assertEquals(ret['minor'], bmine, emsg)
                self.assertEquals(ret['positionangle'], bpae, emsg)
        ia.done()
        # Test polarization can be anything if channel is non-negative if stokes
        # axis doesn't exist or is degenerate
        for shape in ([20, 20, 5], [20, 20, 5, 1]):
            ia.fromshape("", shape)
            ia.setrestoringbeam(
                major=bmaj0, minor=bmin0, pa=bpa0, channel=0, polarization=0
            )
            ia.setrestoringbeam(
                major=bmaj1, minor=bmin1, pa=bpa1, channel=3, polarization=0
            )
            for c in range(5):
                for p in range(-2, 10):
                    if c == 3:
                        bmaje = bmaj1
                        bmine = bmin1
                        bpae = bpa1
                    else:
                        bmaje = bmaj0
                        bmine = bmin0
                        bpae = bpa0
                    ret = ia.restoringbeam(channel=c, polarization=p)
                    emsg = (
                        f'Incorrect beam returned for channel={c}, '
                        f'polarization={p}'
                    )
                    self.assertEquals(ret['major'], bmaje, emsg)
                    self.assertEquals(ret['minor'], bmine, emsg)
                    self.assertEquals(ret['positionangle'], bpae, emsg)
            ia.done()
        # Test channel can be anything if polarization is non-negative and
        # if spectral axis doesn't exist or is degenerate
        for shape in ([20, 20, 4], [20, 20, 4, 1]):
            ia.fromshape("", shape)
            ia.setrestoringbeam(
                major=bmaj0, minor=bmin0, pa=bpa0, channel=0, polarization=0
            )
            ia.setrestoringbeam(
                major=bmaj1, minor=bmin1, pa=bpa1, channel=0, polarization=2
            )
            for c in range(-2, 10):
                for p in range(4):
                    if p == 2:
                        bmaje = bmaj1
                        bmine = bmin1
                        bpae = bpa1
                    else:
                        bmaje = bmaj0
                        bmine = bmin0
                        bpae = bpa0
                    ret = ia.restoringbeam(channel=c, polarization=p)
                    emsg = (
                        f'Incorrect beam returned for channel={c}, '
                        f'polarization={p}'
                    )
                    self.assertEquals(ret['major'], bmaje, emsg)
                    self.assertEquals(ret['minor'], bmine, emsg)
                    self.assertEquals(ret['positionangle'], bpae, emsg)
            ia.done()
        # test both channel and polarization negative return the expected
        # dictionary 
        # polarization axis non-extant or degenerate
        for shape in ([20, 20, 5], [20, 20, 5, 1]):
            ia.fromshape("", shape)
            ia.setrestoringbeam(
                major=bmaj0, minor=bmin0, pa=bpa0, channel=0, polarization=0
            )
            ia.setrestoringbeam(
                major=bmaj1, minor=bmin1, pa=bpa1, channel=3, polarization=0
            )
            ret = ia.restoringbeam(channel=-1, polarization=-1)
            emsg = (
                'Incorrect dictionary returned for both channel and '
                'polarization negative'
            )
            self.assertEqual(ret['nChannels'], 5, emsg)
            self.assertEqual(ret['nStokes'], 1, emsg)
            for c in range(5):
                if c == 3:
                    bmaje = bmaj1
                    bmine = bmin1
                    bpae = bpa1
                else:
                    bmaje = bmaj0
                    bmine = bmin0
                    bpae = bpa0
                subrec = ret['beams'][f'*{c}']['*0']
                self.assertEquals(subrec['major'], bmaje, emsg)
                self.assertEquals(subrec['minor'], bmine, emsg)
                self.assertEquals(subrec['positionangle'], bpae, emsg)
            ia.done()

        # spectral axis non-extant or degenerate
        for shape in ([20, 20, 4], [20, 20, 4, 1]):
            ia.fromshape("", shape)
            ia.setrestoringbeam(
                major=bmaj0, minor=bmin0, pa=bpa0, channel=0, polarization=0
            )
            ia.setrestoringbeam(
                major=bmaj1, minor=bmin1, pa=bpa1, channel=0, polarization=2
            )
            ret = ia.restoringbeam(channel=-1, polarization=-1)
            self.assertEqual(ret['nChannels'], 1, emsg)
            self.assertEqual(ret['nStokes'], 4, emsg)
            for p in range(4):
                if p == 2:
                    bmaje = bmaj1
                    bmine = bmin1
                    bpae = bpa1
                else:
                    bmaje = bmaj0
                    bmine = bmin0
                    bpae = bpa0
                subrec = ret['beams']['*0'][f'*{p}']
                self.assertEquals(subrec['major'], bmaje, emsg)
                self.assertEquals(subrec['minor'], bmine, emsg)
                self.assertEquals(subrec['positionangle'], bpae, emsg)
            ia.done()

        # nStokes and nChannels both > 1
        ia.fromshape("", [20, 20, 4, 5])
        ia.setrestoringbeam(
            major=bmaj0, minor=bmin0, pa=bpa0, channel=0, polarization=0
        )
        ia.setrestoringbeam(
            major=bmaj1, minor=bmin1, pa=bpa1, channel=3, polarization=2
        )
        ret = ia.restoringbeam(channel=-1, polarization=-1)
        self.assertEqual(ret['nChannels'], 5, emsg)
        self.assertEqual(ret['nStokes'], 4, emsg)
        for c in range(5):
            for p in range(4):
                if c == 3 and p == 2:
                    bmaje = bmaj1
                    bmine = bmin1
                    bpae = bpa1
                else:
                    bmaje = bmaj0
                    bmine = bmin0
                    bpae = bpa0
                subrec = ret['beams'][f'*{c}'][f'*{p}']
                self.assertEquals(subrec['major'], bmaje, emsg)
                self.assertEquals(subrec['minor'], bmine, emsg)
                self.assertEquals(subrec['positionangle'], bpae, emsg)
        ia.done()

    def test_per_plane_beams_matrix_mode(self):
        """
        Test retrieving beams for an image with per-plane beams using
        mode='matrix' and channel and polarization both negative
        """
        # alternate the axes ordering
        ia = self.__ia
        qa = self.__qa
        bmaj0 = qa.quantity('5arcsec')
        bmin0 = qa.quantity('4arcsec')
        bpa0 = qa.quantity('40deg')
        bmaj1 = qa.quantity('7arcsec')
        bmin1 = qa.quantity('6arcsec')
        bpa1 = qa.quantity('50deg')
        ns = 4
        nc = 5
        for shape in ([20, 20, ns, nc], [20, 20, nc, ns]):
            ia.fromshape("", shape)
            ia.setrestoringbeam(
                major=bmaj0, minor=bmin0, pa=bpa0, channel=0, polarization=0
            )
            ia.setrestoringbeam(
                major=bmaj1, minor=bmin1, pa=bpa1, channel=3, polarization=2
            )
            ret = ia.restoringbeam(mbret='matrix')
            self.assertEquals(ret['nChannels'], nc, 'Wrong number of channels')
            self.assertEquals(
                ret['nStokes'], ns, 'Wrong number of polarizations'
            )
            bmaje = np.full(shape[2:], bmaj0['value'])
            bmine = np.full(shape[2:], bmin0['value'])
            bpae = np.full(shape[2:], bpa0['value'])
            if shape[2] == nc:
                bmaje[3, 2] = bmaj1['value']
                bmine[3, 2] = bmin1['value']
                bpae[3, 2] = bpa1['value']
            else:
                bmaje[2, 3] = bmaj1['value']
                bmine[2, 3] = bmin1['value']
                bpae[2, 3] = bpa1['value']
            bmaje = qa.quantity(bmaje, bmaj0['unit'], keepshape=True)
            bmine = qa.quantity(bmine, bmin0['unit'], keepshape=True)
            bpae = qa.quantity(bpae, bpa0['unit'], keepshape=True)
            self.assertTrue(
                (ret['major']['value'] == bmaje['value']).all(),
                f'Incorrect major axis, got {ret["major"]}, expected {bmaje}'
            )
            self.assertEquals(
                ret['major']['unit'], bmaje['unit'],
                f'Incorrect major axis, got {ret["major"]}, expected {bmaje}'
            )
            self.assertTrue(
                (ret['minor']['value'] == bmine['value']).all(),
                f'Incorrect minor axis, got {ret["minor"]}, expected {bmine}'
            )
            self.assertEquals(
                ret['minor']['unit'], bmine['unit'],
                f'Incorrect mainor axis, got {ret["major"]}, expected {bmine}'
            )
            self.assertTrue(
                (ret['pa']['value'] == bpae['value']).all(),
                f'Incorrect pa, got {ret["pa"]}, expected {bpae}'
            )
            self.assertEquals(
                ret['pa']['unit'], bpae['unit'],
                f'Incorrect pa, got {ret["pa"]}, expected {bpae}'
            )


if __name__ == '__main__':
    unittest.main()
