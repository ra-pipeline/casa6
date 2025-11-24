import shutil
import unittest
import numpy as np
import os

from casatasks import pccor, fringefit

# Useful variables that define default (def_), alternative (alt_) and bad (bad_) values for use in the tests
def_ms = 'removed_antenna_and_spw.ms'
no_phase_cal_ms = 'no_phase_cal.ms'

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
            run_pccor(no_phase_cal_ms)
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
        ret_dict = run_pccor(antenna=f'!{bad_ant}')
        try:
            passed = False
            ant_dict = ret_dict[f'ant_{bad_ant}']
        except KeyError:
            passed = True
        self.assertTrue(passed, 'Return dict must not contain data for an excluded antenna')

        try:
            run_pccor(antenna=f'!{def_refant}')
            passed = False
        except RuntimeError:
            passed = True
        self.assertTrue(passed, 'pccor must throw RuntimeError if refant is excluded from processing antennas')

        ant_list = ['LA', 'FD', 'MK']
        ret_dict = run_pccor(antenna=f','.join(ant_list))
        if len(ret_dict.keys()) == len(ant_list):
            n_correct = 0
            for ant in ant_list:
                if f'ant_{ant}' in ret_dict.keys():
                    n_correct += 1
            passed = n_correct == len(ant_list)
        else:
            passed = False
        self.assertTrue(passed, 'Return dict must contain all, and only the antennas specified in the input')

        try:
            run_pccor(antenna=f'!LA, FD')
            passed = False
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must throw ValueError if user mixes excluding and adding antennas')

        try:
            passed = False
            ant_list.append('30m')
            run_pccor(antenna=f','.join(ant_list))
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must throw ValueError if user wants to use a non existent antenna')

    def test_parseSpw(self):
        ret_dict = run_pccor(spw=f'!{bad_spw}')
        n_correct = 0
        for ant_key , ant_dict in ret_dict.items():
            try:
                ant_dict[f'spw_{bad_spw}']
            except KeyError:
                n_correct += 1

        passed = n_correct == len(ret_dict.keys())
        self.assertTrue(passed, 'Return dict must not contain data for an excluded SPW')

        spw_list = ['0', '2', '3']
        ret_dict = run_pccor(spw=f','.join(spw_list))
        n_correct = 0
        for ant_key , ant_dict in ret_dict.items():
            n_valid_spw = 0
            for spw in spw_list:
                try:
                    spw_dict = ant_dict[f'spw_{spw}']
                    n_valid_spw += 1
                except KeyError:
                    pass
            if n_valid_spw == len(spw_list):
                n_correct += 1
        passed = n_correct == len(ret_dict.keys())
        self.assertTrue(passed, 'Return dict must contain all, and only the SPWs specified in the input')

        try:
            run_pccor(spw=f'!0, 2')
            passed = False
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must throw ValueError if user mixes excluding and adding SPWs')

        try:
            run_pccor(spw='6')
            passed = False
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must throw ValueError if user wants to use a non existent SPW')
        return

    def test_parseScanAndTimerange(self):
        try:
            passed = False
            run_pccor(timerange=bad_timerange)
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must raise ValueError if timerange is outside observed times')

        try:
            passed = False
            run_pccor(timerange=def_range, scan=alt_scan)
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must raise ValueError if timerange is incompatible with scan')

        try:
            passed = False
            run_pccor(scan=bad_scan)
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must raise ValueError if scan is not present in data')

        try:
            passed = False
            run_pccor(scan='32e')
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must raise ValueError if scan is not a valid integer')

        try:
            passed = False
            run_pccor(timerange='asdrubal')
        except ValueError:
            passed = True
        self.assertTrue(passed, 'pccor must raise ValueError if timerange is not a valid time range')


    def test_provideFringeFitTable(self):

        return


if __name__ == '__main__':
    unittest.main()