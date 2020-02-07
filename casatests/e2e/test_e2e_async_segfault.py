CASA6 = False
try:
    import casatools
    from casatasks import casalog, exportuvfits, exportfits, importuvfits

    # imview, plotcal
    CASA6 = True
    # Parallelization control
        #TODO
except ImportError:
    from __main__ import *
    from tasks import *
    from taskinit import *


import os
import shutil
import unittest
import traceback
import time

if CASA6:
    datapath = casatools.ctsys.resolve('fits-import-export/input/')
else:
    pass

class regression_async_segfault_test(unittest.TestCase):

    def setUp(self):
        my_ms = "test.ms"
        my_clean_image = "test.clean.image"


        shutil.copytree(datapath + my_ms, my_ms, symlinks=True)
        shutil.copytree(datapath + my_clean_image, my_clean_image, symlinks=True)


    def tearDown(self):

        os.system("rm -rf test.uvfits")
        os.system("rm -rf test-reimport.ms")
        os.system("rm -rf test.fits")
        os.system("rm -rf test.clean.image")
        os.system("rm -rf test.ms")


    def test_regression(self):
        '''Test of the occurence of a segfault in the fits file handling in tasks with async==false'''
        failmsg = ''
        passed = False
        try:
            # test occurence of segfault in fits file handling when async==False
            exportuvfits(vis='test.ms', fitsfile='test.uvfits', datacolumn = 'data')
            exportfits(fitsimage='test.fits', imagename='test.clean.image')
            importuvfits(vis='test-reimport.ms', fitsfile='test.uvfits')
            passed = True

        except:
            passed = False
            formatted_traceback = traceback.format_exc()
            failmsg="Exception running regression: { }".format(str(formatted_traceback))
            casalog.post("Exception running regression: %s" % str(formatted_traceback),"WARN") 
        self.assertTrue(passed, msg=failmsg)

def suite():
    return [regression_async_segfault_test]

from casatasks.private.casa_transition import is_CASA6
if is_CASA6:
    if __name__ == '__main__':
        unittest.main()
