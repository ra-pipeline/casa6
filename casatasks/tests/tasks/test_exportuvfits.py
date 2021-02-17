from __future__ import absolute_import
from __future__ import print_function
import os
import shutil
import unittest
import math
import numpy as np
import numbers

try:
    from casatools import ctsys, table, msmetadata
    from casatasks import exportuvfits, importuvfits
    _tb = table()
    ctsys_resolve = ctsys.resolve
    _msmd = msmetadata()
    is_CASA6 = True
except ImportError:
    from tasks import *
    from taskinit import *
    import casac
    from __main__ import *
    table = tbtool
    _tb = tbtool()
    _msmd = msmdtool()
    is_CASA6 = False
    from casa_stack_manip import stack_frame_find
    casa_stack_rethrow = stack_frame_find().get('__rethrow_casa_exceptions', False)

    data_root = os.environ.get('CASAPATH').split()[0] + '/casatestdata/'
    def ctsys_resolve(apath):
        return os.path.join(data_root, apath)

datapath = 'unittest/exportuvfits/'

class exportuvfits_test(unittest.TestCase):

    def setUp(self):
        self.datapath = ctsys_resolve(datapath)
    
    def tearDown(self):
        self.assertTrue(len(_tb.showcache()) == 0)
        # make sure directory is clean as per verification test requirement
        cwd = os.getcwd()
        for filename in os.listdir(cwd):
            file_path = os.path.join(cwd, filename)
            try:
                if os.path.isfile(file_path) or os.path.islink(file_path):
                    os.unlink(file_path)
                elif os.path.isdir(file_path):
                    # CASA 5 tests need this directory
                    if filename != 'xml':
                        shutil.rmtree(file_path)
            except Exception as e:
                print('Failed to delete %s. Reason: %s' % (file_path, e))

    def test_export_overwrite(self):
        """CAS-5492: test the overwrite parameter when exporting MSes to uvfits"""
        msname = "uvfits_test.ms" 
        shutil.copytree(os.path.join(self.datapath, msname), msname)
        fitsname = "CAS-5492.uvfits"
        res = exportuvfits(vis=msname, fitsfile=fitsname)
        if is_CASA6:
            self.assertTrue(res == None, "Failed exportuvfits")
        else:
            self.assertTrue(res, "Failed exportuvfits")
        # fail because overwrite=False.
        # CASA 6 throws an exception, CASA 5 returns False
        if is_CASA6 or casa_stack_rethrow:
            self.assertRaises(
                Exception, exportuvfits, vis=msname, fitsfile=fitsname, overwrite=False,
                msg="exportuvfits succeeded but should have failed because "
                + "overwrite=False"
            )
        else:
            self.assertFalse(
                exportuvfits(vis=msname, fitsfile=fitsname, overwrite=False),
                "exportuvfits succeeded but should have failed because "
                + "overwrite=False"
            )
        # succeed because overwrite=True
        res = exportuvfits(vis=msname, fitsfile=fitsname, overwrite=True)
        if is_CASA6:
            self.assertTrue(
                res == None,
                "exportuvfits failed but should have succeeded because "
                + "overwrite=True"
            )
        else:
            self.assertTrue(
                res,
                "exportuvfits failed but should have succeeded because "
                + "overwrite=True"
            )
        
    def test_no_rest_freqs(self):
        """CAS-11514: test exporting an MS with no rest frequencies in the SOURCE table"""
        msname = "rest_freq_test.ms"
        shutil.copytree(os.path.join(self.datapath, msname), msname)
        fitsname = "no_rest_freqs.uvfits"
        res = exportuvfits(vis=msname, fitsfile=fitsname)
        if is_CASA6:
            self.assertTrue(res == None, "Failed exportuvfits with no rest freqs")
        else:
            self.assertTrue(res, "Failed exportuvfits with no rest freqs")
        # import and check the rest freqs
        # importuvfits doesn't return anything, so we cannot test the
        # return value for success
        msname = "imported_no_restfreqs.ms"
        importuvfits(fitsfile=fitsname, vis=msname)
        _msmd.open(msname)
        restfreqs = _msmd.restfreqs()
        _msmd.done()
        expec = {
            '0': {
                'type': 'frequency', 'm0': {'value': 0.0, 'unit': 'Hz'},
                'refer': 'LSRK'
            }
        }
        self.assertEqual(
            restfreqs, expec, "Got wrong restfreqs from re-imported dataset"
        )

    def test_no_source_table(self):
        """CAS-11514: test exporting an MS with no rest frequencies in the SOURCE table"""
        msname = "no_source_table.ms"
        shutil.copytree(os.path.join(self.datapath, msname), msname)
        fitsname = "no_source_table.uvfits"
        res = exportuvfits(vis=msname, fitsfile=fitsname)
        if is_CASA6:
            self.assertTrue(res == None, "Failed exportuvfits with no SOURCE table")
        else:
            self.assertTrue(res, "Failed exportuvfits with no SOURCE table")
            
    def test_syspower(self):
        """
            CAS-11860 test exporting SYSPOWER table. Test exports and then re-imports and checks that
            values in the reimported SYSPOWER table are correct
        """
        cas_11860 = 'cas-11860.uvfits'
        cas_11860_r = 'cas-11860_reimported.ms'
        cas_11860_m = '3C286_syspower_CAS-11860.ms'

        msname = cas_11860_m
        shutil.copytree(os.path.join(self.datapath, msname), msname)
        fitsname = cas_11860
        res = exportuvfits(fitsfile=fitsname, vis=msname)
        if is_CASA6:
            self.assertTrue(res == None)
        else:
            self.assertTrue(res)
        # reimport
        msname2 = cas_11860_r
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
        sys_orig.close()
        sys_got.close()

def suite():
    return [exportuvfits_test]        

if __name__ == '__main__':
    unittest.main()
