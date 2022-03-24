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
    high_tmp = 'high.tmp'
    low_tmp = 'low.tmp'
    ia = image()
    def setUp(self):
        pass

    def tearDown(self):
        self.ia.done(remove=True)
        for d in (
                self.high, self.low, self.feather, self.high_tmp, self.low_tmp
            ):
            if os.path.exists(d):
                shutil.rmtree(d)

    def __assertRaises(self, failure_msg, expected_msg, high, low):
        with self.assertRaises(RuntimeError, msg=failure_msg) as cm:
            feather2(
                    imagename=self.feather, highres=high,
                    lowres=low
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
        def_shape = [100, 100, 1, 1]

        def __create_basic(imname, shape):
            _ia.fromshape(imname, shape)
            csys = _ia.coordsys()
            inc = csys.increment()['numeric']
            inc[0:2] = 0.004
            csys.setincrement(inc)
            _ia.setcoordsys(csys.torecord())
            _ia.setbrightnessunit('Jy/beam')

        def __create_high(imname=self.high, shape=def_shape):
            __create_basic(imname, shape)
            _ia.setrestoringbeam(
                    major='1arcsec', minor='0.75arcsec', pa='30deg'
                )
            _ia.done()

        def __create_low(imname=self.low, shape=def_shape):
            __create_basic(imname, shape)
            _ia.setrestoringbeam(
                    major='20arcsec', minor='16arcsec', pa='110deg'
                )
            _ia.done()

        _ia = self.ia
        __create_high()
        __create_low()
        for imname in (self.high, self.low):
            # check the absence of restoring beam info throws exception
            _ia.open(imname)
            beam = _ia.restoringbeam()
            _ia.setrestoringbeam(remove=True)
            self.__assertRaises(
                    f'Exception not raised in the absence of beam for {imname}',
                    f'{imname} has no restoring beam but it must',
                    self.high, self.low
                )
            _ia.setrestoringbeam(beam=beam)
            # check the absence of brightness unit info throws exception
            _ia.setbrightnessunit('')
            self.__assertRaises(
                    'Exception not raised in case with non-extant brightness unit',
                    f'{imname} has no brightness unit but it must be Jy/beam',
                    self.high, self.low
                )
            # check the brightness unit != Jy/beam throws exception
            _ia.setbrightnessunit('K')
            self.__assertRaises(
                    'Exception not raise in case when bunit != Jy/beam',
                    f'{imname} has brightness unit of K but it must be Jy/beam',
                    self.high, self.low
                )
            _ia.setbrightnessunit('Jy/beam')
            _ia.done()
        # test wrong number of dimensions throws execption
        __create_high(self.high_tmp, [100, 100, 1, 1, 1])
        self.__assertRaises(
                'Exception not raise in case of ndim > 4',
                f'Only images of 2, 3, or 4 dimensions are supported',
                self.high_tmp, self.low
            )
        __create_low(self.low_tmp, [100, 100, 1, 1, 1])
        self.__assertRaises(
                'Exception not raise in case of ndim > 4',
                f'Only images of 2, 3, or 4 dimensions are supported',
                self.high, self.low_tmp
            )
        for imname in (self.high_tmp, self.low_tmp):
            _ia.open(imname)
            _ia.done(remove=True)
        # test one dimensional image throws execption
        __create_high(self.high_tmp, [100])
        self.__assertRaises(
                'Exception not raised in case of ndim > 4',
                f'Only images of 2, 3, or 4 dimensions are supported',
                self.high_tmp, self.low
            )
        __create_low(self.low_tmp, [100])
        self.__assertRaises(
                'Exception not raised in case of ndim == 1',
                f'Only images of 2, 3, or 4 dimensions are supported',
                self.high, self.low_tmp
            )
        for imname in (self.high_tmp, self.low_tmp):
            _ia.open(imname)
            _ia.done(remove=True)
        # test different dimensions throws exception
        __create_high(self.high_tmp, [100, 100, 1])
        __create_low(self.low_tmp, [100, 100, 1, 1])
        self.__assertRaises(
                'Exception not raised in the case of different dimensionalities',
                f'high.tmp and low.tmp do not have the same shape but they must',
                self.high_tmp, self.low_tmp
            )
        for imname in (self.high_tmp, self.low_tmp):
            _ia.open(imname)
            _ia.done(remove=True)
        # test same dimensions but different shapes throws exception
        __create_high(self.high_tmp, [100, 101, 1, 1])
        __create_low(self.low_tmp, [100, 100, 1, 1])
        self.__assertRaises(
                'Exception not raised in the case of different dimensionalities',
                f'high.tmp and low.tmp do not have the same shape but they must',
                self.high_tmp, self.low_tmp
            )


if __name__ == '__main__':
    unittest.main()
