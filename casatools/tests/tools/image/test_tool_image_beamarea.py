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
        ia.done()        



if __name__ == '__main__':
    unittest.main()
