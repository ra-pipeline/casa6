import os
import numpy
import sys
import shutil
import unittest

import numpy as np

#datapath = 'regression/unittest/uvfits/'
#datapath2 = 'regression/unittest/exportuvfits/'

from casatasks.private.casa_transition import *

if is_CASA6:
    from casatasks import exportuvfits, importuvfits
    from casatools import ctsys
    from casatools import ms as mstool
    from casatools import msmetadata as msmdtool
    from casatools import table
    from casatools import quanta
    ctsys_resolve = ctsys.resolve
    ctsys_resolve2 = ctsys.resolve
    # datapath = ctsys.resolve('regression/unittest/exportuvfits')
else:
    from tasks import *
    from taskinit import *
    import casac
    from __main__ import *
    quanta = qatool
    table = tbtool
    casa_stack_rethrow = stack_frame_find().get('__rethrow_casa_exceptions', False)
    is_CASA6 = False
    if os.path.exists(os.environ.get('CASAPATH').split()[0] + '/data/casa-data-req'):
        data_root = os.environ.get('CASAPATH').split()[0] + '/data/casa-data-req'
    else:
        data_root = os.environ.get('CASAPATH').split()[0] + '/casa-data-req'
    dp = data_root + '/visibilities/other'
    def ctsys_resolve(apath):
        return os.path.join(dp, apath)

datapath = ctsys_resolve(os.path.join('visibilities','other'))
 
'''
Unit tests for UVFITS I/O tasks.

Features tested:
  0. Can multiple spws with the same # of channels be exported to UVFITS
     using padwithflags?
  1. When that UVFITS file is read back in, is its data still correct?
'''


def check_eq(val, expval, tol=None):
    """Checks that val matches expval within tol."""
    try:
        if tol:
            are_eq = abs(val - expval) < tol
        else:
            are_eq = val == expval
        if hasattr(are_eq, 'all'):
            are_eq = are_eq.all()
        if not are_eq:
            raise ValueError('!=')
    except ValueError:
        raise ValueError("%r != %r" % (val, expval))


class exportuvfits_test(unittest.TestCase):
    # 06/13/2010: This seemed to be the only MS in the regression repo
    # that is a good test of padwithflag.
    inpms = 'cvel/input/ANTEN_sort_hann_for_cvel_reg.ms'

    origms = 'start.ms'               # Just a copy of inpms
    fitsfile = 'hanningsmoothed.UVF'
    msfromfits = 'end.ms'
    
    records = {}
    need_to_initialize = True    # Do once, at start.
    do_teardown        = False   # Do once, after initializing and filling records.
                                 # Its value here should not really matter.
    cas_5492 = "CAS-5492.uvfits"    
    cas_11860 = 'cas-11860.uvfits'
    cas_11860_r = 'cas-11860_reimported.ms'

    uvfits_test_ms = 'uvfits_test.ms'
    cas_3307 = 'cas-3307.ms'

    def setUp(self):
        self.qa = quanta( )
        #pass
        #if self.need_to_initialize:
        #    self.initialize()

    #def initialize(self):
        # The realization that need_to_initialize needs to be
        # a class variable more or less came from
        # http://www.gossamer-threads.com/lists/python/dev/776699
    #    self.__class__.need_to_initialize = False

    #    if not os.path.exists(self.origms):
            # Copying is technically unnecessary for split,
            # but self.self.origms is shared by other tests, so making
            # it readonly might break them.
    #        shutil.copytree(datapath + self.inpms, self.origms)

    #    if os.path.exists(self.fitsfile):
    #        os.remove(self.fitsfile)

     #   try:
     #       exportuvfits(self.origms, self.fitsfile, padwithflags=True)
     #       self.records['exported'] = os.path.exists(self.fitsfile)

      #      if self.records['exported']:
      #          importuvfits(self.fitsfile, self.msfromfits)
     #   except Exception, e:
     #       print "Error exporting or importing uv data"
     #       raise e


    def tearDown(self):
        for f in [self.cas_5492, self.cas_11860]:
            if os.path.exists(f):
                os.remove(f)
        for f in [self.uvfits_test_ms, self.cas_3307, self.cas_11860_r]:
            if os.path.exists(f):
                shutil.rmtree(f)
        if self.do_teardown:
            self.qa.done( )
            shutil.rmtree(self.origms)
            shutil.rmtree(self.msfromfits)
            os.remove(self.fitsfile)
            self.do_teardown = False

    #def test_sts(self):
    #    """Subtables, time avg. without correlation selection"""
    #    self.check_subtables('', [(4, 1)])
        
    #def test_data(self):
    #    """DATA[2],   time avg. without correlation selection"""
    #    check_eq(self.records['']['data'],
    #             numpy.array([[ 0.14428490-0.03145669j],
    #                          [-0.00379944+0.00710297j],
    #                          [-0.00381106-0.00066403j],
    #                          [ 0.14404297-0.04763794j]]),
    #             0.0001)
        
    #def test_wt(self):
    #    """WEIGHT[5], time avg. without correlation selection"""
    #    check_eq(self.records['']['weight'],
    #             numpy.array([143596.34375, 410221.34375,
    #                          122627.1640625, 349320.625]),
    #             1.0)
    
    def test_export_overwrite(self):
        """CAS-5492: test the overwrite parameter when exporting MSes to uvfits"""
        msname = self.uvfits_test_ms
        shutil.copytree(os.path.join(datapath, msname), msname)
        fitsname = self.cas_5492
        res = exportuvfits(fitsfile=fitsname, vis=msname)
        if is_CASA6:
            self.assertTrue(res == None)
        else:
            self.assertTrue(res)
    
        # fail because overwrite=False
        if is_CASA6 or casa_stack_rethrow:
            self.assertRaises(Exception, exportuvfits, vis=msname, fitsfile=fitsname, overwrite=False)
        else:
            self.assertFalse(exportuvfits(vis=msname, fitsfile=fitsname, overwrite=False))
        # succeed because overwrite=True
        res = exportuvfits(fitsfile=fitsname, vis=msname, overwrite=True)
        if is_CASA6:
            self.assertTrue(res == None)
        else:
            self.assertTrue(res)
 
    def test_syspower(self):
        """
            CAS-11860 test exporting SYSPOWER table. Test exports and then re-imports and checks that
            values in the reimported SYSPOWER table are correct
        """
        msname = self.cas_3307
        shutil.copytree(os.path.join(datapath, msname), msname)
        fitsname = self.cas_11860
        res = exportuvfits(fitsfile=fitsname, vis=msname)
        if is_CASA6:
            self.assertTrue(res == None)
        else:
            self.assertTrue(res)
        # reimport
        msname2 = self.cas_11860_r
        importuvfits(fitsfile=fitsname, vis=msname2)
        # compare
        sys_orig = table()
        sys_got = table()
        self.assertTrue(sys_orig.open(msname + '/SYSPOWER'), 'Unable to open original SYSPOWER table')
        self.assertTrue(sys_got.open(msname2 + '/SYSPOWER'), 'Unable to open got SYSPOWER table')
        orig_cols = sys_orig.colnames()
        orig_cols.sort()
        got_cols = sys_got.colnames()
        got_cols.sort()
        self.assertTrue(got_cols == orig_cols, 'Column names differ')
        time_orig = sys_orig.getcol('TIME')
        time_got = sys_got.getcol('TIME')
        self.assertTrue((time_got == time_orig).all(), 'TIME columns not equal') 
        interval_orig = sys_orig.getcol('INTERVAL')
        interval_got = sys_got.getcol('INTERVAL')
        self.assertTrue(np.isclose(interval_got, interval_orig).all(), 'INTERVAL columns not equal') 
        ant_orig = sys_orig.getcol('ANTENNA_ID')
        ant_expec = []
        # because exportuvfits will renumber antennas when there are gaps in the original MS based on atnenaa name, fun
        for ant in ant_orig:
            if ant == 0:
                new_ant = 1
            elif ant == 1:
                new_ant = 4
            elif ant == 2:
                new_ant = 9
            elif ant == 3:
                new_ant = 12
            else:
                self.assertRaises(Exception, "bad antenna " + str(ant) + " found")
            ant_expec.append(new_ant)
        ant_got = sys_got.getcol('ANTENNA_ID')
        self.assertTrue((ant_got == ant_expec).all(), 'ANTENNA_ID columns not equal') 
        feed_orig = sys_orig.getcol('FEED_ID')
        feed_got = sys_got.getcol('FEED_ID')
        self.assertTrue((feed_got == feed_orig).all(), 'FEED_ID columns not equal') 
        spw_orig = sys_orig.getcol('SPECTRAL_WINDOW_ID')
        spw_got = sys_got.getcol('SPECTRAL_WINDOW_ID')
        self.assertTrue((spw_got == spw_orig).all(), 'SPECTRAL_WINDOW_ID columns not equal') 
        diff_orig = sys_orig.getcol('SWITCHED_DIFF')
        diff_got = sys_got.getcol('SWITCHED_DIFF')
        self.assertTrue(np.isclose(diff_got, diff_orig).all(), 'SWITCHED_DIFF columns not equal') 
        sum_orig = sys_orig.getcol('SWITCHED_SUM')
        sum_got = sys_got.getcol('SWITCHED_SUM')
        self.assertTrue(np.isclose(sum_got, sum_orig).all(), 'SWITCHED_SUM columns not equal') 
        gain_orig = sys_orig.getcol('REQUANTIZER_GAIN')
        gain_got = sys_got.getcol('REQUANTIZER_GAIN')
        self.assertTrue(np.isclose(gain_got, gain_orig).all(), 'REQUANTIZER_GAIN columns not equal') 
        


def suite():
    return [exportuvfits_test]        

if __name__ == '__main__':
    unittest.main()
