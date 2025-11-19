import shutil
import unittest
import numpy as np
import os

from casatasks import pccor


def run_pccor(msname, missing='use fringefit'):
    ret_dict = pccor(
        msname,
        'pccor_test_.pccor',
        'LA',
        timerange='2011/09/16/21:36:00~21:37:00',
        missing_pc_data=missing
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
        ret_data = run_pccor('removed_antenna_and_spw.ms', missing='ignore')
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
        ret_data = run_pccor('removed_antenna_and_spw.ms', missing='use fringefit')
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
        self.assertTrue(passed, 'pccor phasesolution must be equal to fringefit solution when missing_pc_data is'
                                ' set to use fringefit')
        return

    def test_missingPcDataForRefant(self):
        return

    def test_removingAnAntenna(self):
        return

    def test_provideFringeFitTable(self):
        return


if __name__ == '__main__':
    unittest.main()