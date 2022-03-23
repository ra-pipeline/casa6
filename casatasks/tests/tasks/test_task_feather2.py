#########################################################################
# test_task_exportfits.py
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
# https://casadocs.readthedocs.io/en/stable/api/tt/casatasks.imaging.feather2.html
#
##########################################################################
import os
import numpy
import sys
import shutil
import unittest

from casatools import image
from casatasks import feather2

class feather2_test(unittest.TestCase):
    
    high = 'high.im'
    low = 'low.im'
    feather = 'feather.im'
    ia = image()
    def setUp(self):
        pass

    def tearDown(self):
        self.ia.done(remove=True)
        for d in (self.high, self.low, self.feather):
            if os.path.exists(d):
                shutil.rmtree(d)

    def __assertRaises(self, failure_msg, expected_msg):
        with self.assertRaises(RuntimeError, msg=failure_msg) as cm:
            feather2(
                    imagename=self.feather, highres=self.high,
                    lowres=self.low
                )
        the_exception = cm.exception
        pos = str(the_exception).find(expected_msg)
        self.assertNotEqual(
                pos, -1, 
                msg='Unexpected exception was thrown: {0}'.format(str(the_exception))
            )

    def test_input_exceptions(self):
        """
        test various cases which will throw exceptions if input images do not
        meet necesssary criteria
        """
        high_maj = '1arcsec'
        high_min = '0.75arcsec'
        high_pa = '30deg'
        low_maj = '20arcsec'
        low_min = '16arcsec'
        low_pa = '110deg'
        _ia = self.ia
        for imname in (self.high, self.low):
            _ia.fromshape(imname, [100,100,1,1])
            csys = _ia.coordsys()
            inc = csys.increment()['numeric']
            inc[0:2] = 0.004
            csys.setincrement(inc)
            _ia.setcoordsys(csys.torecord())
            _ia.setbrightnessunit('Jy/beam')
            if imname == self.high:
                ma = high_maj
                mi = high_min
                pa = high_pa
            else:
                ma = low_maj
                mi = low_min
                pa = low_pa
            _ia.setrestoringbeam(major=ma, minor=mi, pa=pa)
            _ia.done()
        for imname in (self.high, self.low):
            print('ba')
            # check the absence of restoring beam info throws exception
            _ia.open(imname)
            beam = _ia.restoringbeam()
            _ia.setrestoringbeam(remove=True)
            self.__assertRaises(
                    f'Exception not raised in the absence of beam for {imname}',
                    f'{imname} has no restoring beam but it must'
                )
            _ia.setrestoringbeam(beam=beam)
            # check the absence of brightness unit info throws exception
            _ia.setbrightnessunit('')
            self.__assertRaises(
                    'Exception not raised in case with non-extant brightness unit',
                    f'{imname} has no brightness unit but it must be Jy/beam'
                )
            _ia.setbrightnessunit('K')
            self.__assertRaises(
                    'Exception not raise in case when bunit != Jy/beam',
                    f'{imname} has brightness unit of K but it must be Jy/beam'
                )
            _ia.setbrightnessunit('Jy/beam')
            _ia.done()
 
if __name__ == '__main__':
    unittest.main()
