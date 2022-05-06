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
# Based on the requirements listed in casadocs found here:
# https://casadocs.readthedocs.io/en/stable/api/tt/casatools.quanta.html#casatools.quanta.quanta.convert
#
##########################################################################

import os
import shutil
import unittest
import numpy as np

from casatools import quanta

class qa_convert_test(unittest.TestCase):
    
    __qa = quanta()

    def setUp(self):
        pass

    def tearDown(self):
        self.__qa.done()

    def test_exceptions(self):
        """Test various exception cases"""
        qa = self.__qa
        def __test_exception(method_parms, expected_msg):
            with self.assertRaises(RuntimeError) as cm:
                res = qa.convert(**method_parms)
            got_exception = cm.exception
            pos = str(got_exception).find(expected_msg)
            self.assertNotEqual(
                pos, -1, msg=f'{got_exception}'
            )
       # bogus unit
        parms = {}
        parms['v'] = qa.quantity('5kg')
        parms['outunit'] = 'bogus'
        __test_exception(
            parms,
            'Error in QuantumHolder::fromString with input string "bogus": '
            'Illegal input units or format\n in converting quantity'
        )
 

    def test_value_as_string(self):
        """Test specifying value as a string"""
        qa = self.__qa
        for ks in (True, False):
            res = qa.quantity('5kg', keepshape=ks)
            self.assertEqual(res, {'value': 5, 'unit': 'kg'})
            # test unitname is ignored in this case
            res = qa.quantity('5kg', 'pc', keepshape=ks)
            self.assertEqual(res, {'value': 5, 'unit': 'kg'})


    def test_valid(self):
        """Test specifying the quantity as a scalar"""
        qa = self.__qa        
        # v is string
        res = qa.convert('5kg', 'g')
        self.assertEqual(
            res, {'value': 5000, 'unit': 'g'}, 'incorrect conversion'
        )
        # v is quantity with scalar value
        res = qa.convert(qa.quantity('5kg'), 'g')
        self.assertEqual(
            res, {'value': 5000, 'unit': 'g'}, 'incorrect conversion'
        )
        # v is quantity with vector of values
        x = [5, 9.25, 8]
        res = qa.convert(qa.quantity(x, 'kg'), 'g')
        self.assertEqual(res['unit'], 'g', 'incorrect conversion')
        self.assertTrue((res['value']/1000 == x).all(), 'incorrect conversion') 
        # v is a multi-dimensional array
        x = np.random.random([5, 2, 8, 9])
        res = qa.convert(qa.quantity(x, 'kg', keepshape=True), 'g')
        self.assertEqual(res['unit'], 'g', 'incorrect conversion')
        self.assertTrue(
            np.isclose(res['value']/1000, x).all(), 'incorrect conversion'
        )


if __name__ == '__main__':
    unittest.main()
