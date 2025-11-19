import shutil
import unittest
import numpy as np
import os

from casatasks import pccor

# Useful variables that define default (def_), alternative (alt_) and bad (bad_) values for use in the tests
def_ms = 'removed_antenna_and_spw.ms'

def_scan = '177'
alt_scan = '188'
bad_scan = '2000'

def_range = '2011/09/16/21:36:00~21:37:00'
bad_timerange = '2015/09/16/21:36:00~21:37:00'

def_refant = 'LA'
bad_ant = 'FD'

bad_spw = 0

missing_param = 'none'

def run_pccor(vis=def_ms, missing_pc_data='use fringefit', refant=def_refant, scan=def_scan, timerange=def_range,
              ff_table=missing_param, antenna=missing_param, spw=missing_param):

    # use_dict = {}
    # for key, value in locals().items():
    #     if value is not None:
    #         use_dict[key] = value
    # ret_dict = pccor(**use_dict)

    ret_dict = pccor(
        vis,
        'pccor_test_.pccor',
        refant,
        timerange=timerange,
        scan=scan,
        missing_pc_data=missing_pc_data,
        ff_table=ff_table,
        antenna=antenna,
        spw=spw
    )
    return ret_dict


class pccor_test(unittest.TestCase):

    def setUp(self):
        return

    def TearDown(self):
        return

    def test_missingPhaseCalSubtable(self):
        try:
            passed = False
            run_pccor('no_phase_cal.ms')
        except RuntimeError:
            passed = True

        self.assertTrue(passed, 'pccor must throw an exception if no PHASE_CAL subtable is present')

    def test_missingPcDataIgnore(self):
        ret_data = run_pccor(missing_pc_data='ignore')
        ant_key = 'ant_FD'
        spw_key = 'spw_0'
        try:
            passed = False
            pccor_sol = ret_data[ant_key][spw_key]
        except KeyError:
            passed = True
        self.assertTrue(passed, f'pccor must not provide data for {ant_key}, {spw_key} when missing_pc_data is '
                                f'set to ignore')

    def test_missingPcDataUseFringefit(self):
        ret_data = run_pccor(missing_pc_data='use fringefit')
        ant_key = 'ant_FD'
        spw_key = 'spw_0'

        pccor_sol = ret_data[ant_key][spw_key]
        passed = pccor_sol['delay'].shape == (2, 1)
        self.assertTrue(passed, f'pccor must provide a single delay solution in time for {ant_key} {spw_key} when '
                                f'missing_pc_data is set to use fringefit')

        passed = np.all(pccor_sol['delay'] == pccor_sol['ff_delay'][:, np.newaxis])
        self.assertTrue(passed, 'pccor delay solution must be equal to fringefit solution when missing_pc_data is '
                                'set to use fringefit')

        passed = np.all(pccor_sol['phase'] == pccor_sol['ff_phase'][:, np.newaxis])
        self.assertTrue(passed, 'pccor phase solution must be equal to fringefit solution when missing_pc_data is'
                                ' set to use fringefit')
        return

    def test_missingPcDataForRefant(self):
        try:
            passed = False
            run_pccor(refant=bad_ant)
        except RuntimeError:
            passed = True
        self.assertTrue(passed, 'pccor must throw RuntimeError when there is no refant pc data')
        return

    def test_parseAntenna(self):
        return

    def test_parseSpw(self):
        return

    def test_parseScanAndTimerange(self):
        return

    def test_provideFringeFitTable(self):

        return


if __name__ == '__main__':
    unittest.main()