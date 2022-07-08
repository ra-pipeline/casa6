# test_plotutils.py
#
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
##########################################################################

import os
import shutil
import unittest

from casatools import ctsys
from casatestutils import plotutils

class Test_plotutils(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.datapath = ctsys.resolve('unittest/tclean/')

    def setUp(self):
        self.msfile = ''
        self.img = ''

    def tearDown(self):
        #if os.path.exists(self.img):
        #    os.system('rm -rf '+self.img+'*')
        if os.path.exists(self.msfile):
            shutil.rmtree(self.msfile)

    def test_plot_image_residual(self):
        '''Test plottuils: create .png from residual image'''

        # Give full name of image, including the image qualifier (.residual)
        self.img = 'venus_sf_ephem_test.residual'
        shutil.copytree(self.datapath + self.img, self.img)
        # Use default imtype parameter
        plotutils.plot_image(imname=self.img)
        self.assertTrue(os.path.exists(self.img + '.png'))

    def test_plot_tclean_products(self):
        '''Test plotutils: create .png from all tclean image products'''
        try:
            from casatasks import tclean
            self.msfile = 'refim_point.ms'
            self.img = 'tstplot'
            shutil.copytree(self.datapath + self.msfile, self.msfile)
            tclean(vis=self.msfile, imagename=self.img, imsize=[100,120], cell='8.0arcsec', niter=10, deconvolver='mtmfs',
                   nterms=1, interactive=0, parallel=False)
            imglist = ['.psf.tt0', '.residual.tt0', '.image.tt0', '.model.tt0']
            for itype in imglist:
                #plotutils.plot_image(imname=self.img, imtype=itype, trim=True)
                plotutils.plot_image(imname=self.img, imtype=itype, trim=True, pixrange=[-0.5,0.5])
                self.assertTrue(os.path.exists(self.img + itype + '.png'))
        except ImportError:
            print('rror: Cannot import tclean')

if __name__ == '__main__':
    unittest.main()


