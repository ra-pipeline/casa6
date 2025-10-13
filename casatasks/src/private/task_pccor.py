import numpy as np
import math
import time
from casatools import table, measures, calibrater

#########################################################
# Constants and ms table buffer
#########################################################
tb_obj = table()
twopi = 2 * np.pi
nanosec = 1e-9
day = 86400
rad2deg = 180 / np.pi
lnbr = '\n'
pol_str = np.array(
    ["0", "I", "Q", "U", "V", "RR", "RL", "LR", "LL", "XX", "XY", "YX", "YY"]
)


#########################################################
# Utilities (timing, printing, phase_wrapping, etc)
#########################################################
def time_function(func, args):
    start = time.time()
    results = func(*args)
    stop = time.time()
    print(f'{func.__name__} took {stop - start:.4f} s')
    return results


def print_statistics(array, name):
    mini = np.nanmin(array)
    maxi = np.nanmax(array)
    mean = np.nanmean(array)
    print(f'{name}: mean = {mean}, min = {mini}, max = {maxi}')


def print_dict(ledict, godeep=False, print_str=True, label=None, tab=3):
    if label is None:
        outstr = f'Dictionaire contains:{lnbr}'
    else:
        outstr = f'{label} contains:{lnbr}'

    ident = tab * ' '
    maxlen = 0
    for key in ledict.keys():
        if len(key) > maxlen:
            maxlen = len(key)

    for key, value in ledict.items():
        if isinstance(value, dict):
            if godeep:
                outstr += ident + print_dict(value, godeep=godeep, print_str=False, label=key, tab=tab + 3)
            else:
                outstr += f'{ident}{key:{maxlen}s} -> (dict){lnbr}'
        else:
            outstr += f'{ident}{key:{maxlen}s} -> '
            if isinstance(value, np.ndarray):
                outstr += f'{value.shape}, ({value.dtype}){lnbr}'
            elif isinstance(value, list):
                outstr += f'{value[0]}, ..., {value[-1]}'
            else:
                outstr += f'{value}{lnbr}'
    if print_str:
        print(outstr)
    return outstr


def phase_wrapping(phase):
    """
    Wraps phase to the -pi to pi interval
    Args:
        phase: phase to be wrapped

    Returns:
    Phase wrapped to the -pi to pi interval
    """
    return (phase + np.pi) % twopi - np.pi


#########################################################
# Mainly obsolete routines
#########################################################
def get_pulse_cal_data(msname):
    # Extract pulse cal measurements from PHASE_CAL subtable
    # NB: row length is not rectangular over spws, antennas, time, etc.!
    tb_obj.open(msname + '/PHASE_CAL')
    tquery = 'TIME > 0.0'  # everything
    st = tb_obj.query(query=tquery)
    ant1_id = st.getcol('ANTENNA_ID')
    spw_id = st.getcol('SPECTRAL_WINDOW_ID')
    pc_times = st.getcol('TIME')
    tone_freq = st.getcol('TONE_FREQUENCY')  # [pol,chan,row]
    phase_cal = st.getcol('PHASE_CAL')  # [pol,chan,row]
    cable_cal = st.getcol('CABLE_CAL')  # [row]
    st.close()
    print_statistics(phase_cal, 'phase_cal')
    print_statistics(np.abs(phase_cal), 'phase_cal amp')
    print_statistics(np.angle(phase_cal), 'phase_cal phase')
    print_statistics(cable_cal, 'cable_cal')

    tb_obj.close()
    pc_data = {
        "antenna_1_id": ant1_id,
        "spw_id": spw_id,
        "times": pc_times,
        "tone_frequencies": tone_freq,
        "phase_cal": phase_cal,
        "cable_cal": cable_cal,
        "n_antennas": len(np.unique(ant1_id)),
        "n_pol": tone_freq.shape[0],
        "n_tones": tone_freq.shape[1]
    }
    return pc_data


def get_fringe_fit_solutions(ff_table):
    # Extract fringefit solutions to which we'll register
    tb_obj.open(ff_table)
    ant1 = tb_obj.getcol('ANTENNA1')
    ant2 = tb_obj.getcol('ANTENNA2')  # should be =refant
    times = tb_obj.getcol('TIME')

    spw_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    solve = tb_obj.getcol('FPARAM')
    tb_obj.close()
    tb_obj.open(f'{ff_table}/SPECTRAL_WINDOW')
    freqs = tb_obj.getcol('CHAN_FREQ')[0, :]  # mpc solution frequencies (1 per spw)
    tb_obj.close()

    refants = np.unique(ant2)
    if refants.shape[0] != 1:
        print('WARNING: Multiple reference antenas in Fringe Fit Table')
    refant = refants[0]

    ff_data = {
        'antenna_1': ant1,
        'antenna_2': ant2,
        'spw_id': spw_id,
        'solutions': solve,
        'frequencies': freqs,
        'reference_antenna': refant,
        'n_spw': len(np.unique(spw_id))
    }
    return ff_data


def get_antenna_phase_and_delay(ispw, iant, pc_data, ms_scan_times, ff_data):
    ant_data_dict = {}
    # a mask to select ispw and iant only
    spw_ant_selection = np.logical_and(pc_data['spw_id'] == ispw,
                                       pc_data["antenna_1_id"] == iant)
    selected_times = pc_data['times'][spw_ant_selection]
    ntimes = len(selected_times)

    ant_data_dict['times'] = selected_times
    ant_data_dict['fields'] = np.zeros(ntimes, dtype=int)
    ant_data_dict['scans'] = np.full(ntimes, -1, dtype=int)

    for itime in range(ntimes):
        iscan, field = get_scan_and_field_for_time(selected_times[itime], ms_scan_times)
        ant_data_dict['scans'][itime] = iscan
        ant_data_dict['fields'][itime] = field

    ant_data_dict['phase'] = np.zeros((2, 1, ntimes))
    ant_data_dict['delay'] = np.zeros((2, 1, ntimes))

    # NB: for higher accuracy, the tone frequencies should be converted
    # to GEO (same as ff table) before offsetting by the ff solution
    # frequencies
    # (this means np.polyfit below will need to be per-row....)
    # (or maybe do polyfit in TOPO, and shift afterward
    # _to a common GEO freq_?)
    # NB:  the following phases may have explicit cycles, if near +/-180
    # ...need to unwind these before the fit!

    # rel frequencies;  npol x nfreq
    relative_freq = pc_data["tone_frequencies"][:, :, spw_ant_selection][:, :, 0]
    relative_freq -= ff_data['frequencies'][ispw]
    # npol x nfreq x ntime, in cycles
    cycles = np.angle(pc_data['phase_cal'][:, :, spw_ant_selection]) / twopi

    for ipol in range(pc_data['n_pol']):
        # fit all times, en masse (assumes stationary GEO freq,
        # which is wrong)
        polygon_solution = np.polyfit(relative_freq[ipol, :], cycles[ipol, :, :], 1)
        # in rad
        ant_data_dict['phase'][ipol, 0, :] = polygon_solution[1, :] * twopi
        # in nsec
        ant_data_dict['delay'][ipol, 0, :] = polygon_solution[0, :] / 1e-9

    return ant_data_dict


def get_refant_phase_and_delay(spw_data_dict, refant, sol_times):
    # Calculate refant's pccor phase and delay in ff time range
    refant_data_dict = spw_data_dict[refant]
    time_selection = np.logical_and(refant_data_dict['times'] > sol_times['start'],
                                    refant_data_dict['times'] < sol_times['end'])
    spw_data_dict['refant_mean_phase'] = \
        np.mean(refant_data_dict['phase'][:, :, time_selection], axis=2, keepdims=True)
    spw_data_dict['refant_mean_delay'] = \
        np.mean(refant_data_dict['delay'][:, :, time_selection], axis=2, keepdims=True)


def align_antenna_pc_phase_and_ff_solutions(ispw, iant, spw_data_dict, ff_data, sol_times, verbose=True):
    # Alignment is done in place so no need for returning data dict?
    # (refant's info to remain unchanged)
    if iant == ff_data['reference_antenna']:
        return
    else:
        # align iant (rel to refant)  w/ ff solution
        ant_data_dict = spw_data_dict[iant]
        time_selection = np.logical_and(ant_data_dict['times'] > sol_times['start'],
                                        ant_data_dict['times'] < sol_times['end'])

        # this iant's apparent pccor phase and delay
        pc_mean_phase = np.mean(ant_data_dict['phase'][:, :, time_selection], axis=2, keepdims=True)
        pc_mean_delay = np.mean(ant_data_dict['delay'][:, :, time_selection], axis=2, keepdims=True)

        # this iant's ff solution (relative to refant)
        ff_data_selection = np.logical_and(ff_data['spw_id'] == ispw,
                                           ff_data['antenna_1'] == iant)
        ff_mean_phase = ff_data['solutions'][0::4, :, ff_data_selection]  # in rad
        ff_mean_delay = ff_data['solutions'][1::4, :, ff_data_selection]  # in nsec

        # calculate offset required to make pccor (refant'd) phase delay match ff
        # add to mean_phase to match ff_mean_phase
        delta_phase = ff_mean_phase - (pc_mean_phase - spw_data_dict['refant_mean_phase'])
        # add to mean_delay to match ff_mean_delay
        delta_delay = ff_mean_delay - (pc_mean_delay - spw_data_dict['refant_mean_delay'])
        if verbose:
            print(ispw, iant, delta_phase[:, 0, 0] * rad2deg, delta_delay[:, 0, 0])

        # apply the offsets to all times
        ant_data_dict['phase'] += delta_phase
        ant_data_dict['delay'] += delta_delay


def write_pccor_caltable(msname, pccor_dict, output_table_name):
    # Create output caltable
    cb = calibrater()
    cb.open(msname, False, False, False)
    cb.createcaltable(output_table_name, 'Float', 'Fringe Jones', True)
    cb.close()
    tb_obj.open(msname + '.pccor', nomodify=False)

    refant = pccor_dict['reference_antenna']
    startrow = 0
    # Fill it with pccor dict
    for ispw in range(pccor_dict['n_spw']):
        for iant in range(pccor_dict['n_antennas']):
            # Add this ispw's, iant's results to caltable (incl. refant)

            ant_data_dict = pccor_dict[ispw][iant]
            ntimes = len(ant_data_dict['times'])
            fpar_shape = (8, 1, ntimes)
            fpar = np.zeros(fpar_shape)  # fringefit FPARAM column
            fpar[0::4, :, :] = ant_data_dict['phase']
            fpar[1::4, :, :] = ant_data_dict['delay']

            tb_obj.addrows(ntimes)
            tb_obj.putcol('TIME', ant_data_dict['times'], startrow, ntimes)
            tb_obj.putcol('SPECTRAL_WINDOW_ID', [ispw] * ntimes, startrow, ntimes)
            tb_obj.putcol('ANTENNA1', [iant] * ntimes, startrow, ntimes)
            #  Q: should ANTENNA2 be -1, since solutions _not_ referenced
            tb_obj.putcol('ANTENNA2', [refant] * ntimes, startrow, ntimes)
            tb_obj.putcol('FIELD_ID', ant_data_dict['fields'], startrow, ntimes)
            tb_obj.putcol('OBSERVATION_ID', [0] * ntimes, startrow, ntimes)
            tb_obj.putcol('SCAN_NUMBER', ant_data_dict['scans'], startrow, ntimes)
            tb_obj.putcol('SNR', np.full(fpar_shape, 999.0), startrow, ntimes)
            tb_obj.putcol('WEIGHT', np.ones(fpar_shape), startrow, ntimes)
            tb_obj.putcol('FLAG', np.full(fpar_shape, False, dtype=bool), startrow, ntimes)
            tb_obj.putcol('FPARAM', fpar, startrow, ntimes)
            startrow += ntimes  # for next pass

    tb_obj.close()


def get_scan_and_field_for_time(time_value, ms_scan_times):
    sel = time_value >= ms_scan_times['times'][:, 0]
    return ms_scan_times['scans'][sel][-1], ms_scan_times['fields'][sel][-1]


def get_scan_times(msname):
    tb_obj.open(msname)
    times = tb_obj.getcol('TIME')
    scans = tb_obj.getcol('SCAN_NUMBER')
    field_ids = tb_obj.getcol('FIELD_ID')
    tb_obj.close()

    scan = 0
    ltimes = []
    lfields = []
    lscans = []
    for i_vis in range(times.shape[0]):
        if scans[i_vis] != scan:
            scan = scans[i_vis]
            ltimes.append(times[i_vis])
            lfields.append(field_ids[i_vis])
            lscans.append(scan)

    fields = np.array(lfields)
    unq_scans = np.array(lscans)
    scan_times = np.zeros((unq_scans.shape[0],2))

    scan_times[:, 0] = ltimes
    scan_times[0:-1, 1] = scan_times[1:, 0]
    scan_times[-1, -1] = times[-1]

    ms_scan_times = {
        "scans": unq_scans,
        "fields": np.array(fields),
        "times": np.array(scan_times)
    }
    return ms_scan_times


def compute_pulse_cal_correction(msname, ff_table, start_time, duration):
    pc_data = get_pulse_cal_data(msname)
    ff_data = get_fringe_fit_solutions(ff_table)
    solution_times = get_solution_times(start_time, duration)
    ms_scan_times = time_function(get_scan_times, [msname])

    nant = pc_data['n_antennas']
    nspw = ff_data['n_spw']
    refant = ff_data['reference_antenna']

    pccor_dict = {
        'n_antennas': nant,
        'n_spw': nspw,
        'reference_antenna': refant
    }

    for ispw in range(nspw):
        spw_data_dict = {}
        for iant in range(nant):
            spw_data_dict[iant] = \
                get_antenna_phase_and_delay(ispw, iant, pc_data, ms_scan_times, ff_data)

        get_refant_phase_and_delay(spw_data_dict, refant, solution_times)

        # Now align pulse cal phases with ff solution
        for iant in range(nant):
            align_antenna_pc_phase_and_ff_solutions(ispw, iant, spw_data_dict, ff_data, solution_times)

        pccor_dict[ispw] = spw_data_dict

    return pccor_dict


#########################################################
# Second go at implementation
#########################################################
def get_meta_data(msname, sol_times, user_refant):
    tb_obj.open(msname + '/PHASE_CAL')
    ant_id = tb_obj.getcol('ANTENNA_ID')
    spw_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    pc_times = tb_obj.getcol('TIME')
    tone_freq = tb_obj.getcol('TONE_FREQUENCY')  # [n_pol, n_tone, n_row]
    phase_cal = tb_obj.getcol('PHASE_CAL')  # [n_pol, n_tone, n_row]
    cable_cal = tb_obj.getcol('CABLE_CAL')  # [n_row]
    tb_obj.close()

    tb_obj.open(msname + '/ANTENNA')
    ant_names = tb_obj.getcol('NAME')
    tb_obj.close()

    tb_obj.open(msname + '/SPECTRAL_WINDOW')
    freq_axes = tb_obj.getcol('CHAN_FREQ')
    chan_width = tb_obj.getcol('CHAN_WIDTH')
    ref_frequencies = tb_obj.getcol('REF_FREQUENCY')
    tot_bandwidth = tb_obj.getcol('TOTAL_BANDWIDTH')
    tb_obj.close()

    tb_obj.open(msname + '/POLARIZATION')
    pol_ids = tb_obj.getcol('CORR_TYPE')
    tb_obj.close()

    unq_ant = np.unique(ant_id)
    unq_spw = np.unique(spw_id)

    # Here add antenna parsing
    ant_list = unq_ant

    # Here add spw parsing
    spw_list = unq_spw

    try:
        refant_id = int(user_refant)
    except ValueError:
        try:
            refant_id = np.arange(unq_ant.shape[0])[ant_names == user_refant.upper()][0]
        except IndexError:
            raise Exception(f'Cannot recover {user_refant} as an antenna name or index')

    if refant_id not in ant_list:
        raise Exception(f'Cannot recover {user_refant} as a valid antenna index')
    else:
        process_list = ant_list.tolist()
        process_list.remove(refant_id)

    pc_dict = {
        'spw_list': spw_list,
        'ant_list': ant_list,
        'process_list': process_list,
        'n_pol': tone_freq.shape[0],
        'n_tones': tone_freq.shape[1],
        'n_spw': unq_spw.shape[0],
        'n_ant': unq_ant.shape[0],
        'antenna_names': ant_names,
        'refant_id': refant_id,
        'refant_key': f'ant_{ant_names[refant_id]}',
        'correlation_axis': np.squeeze(pol_str[pol_ids])
    }

    time_selection = np.logical_and(pc_times >= sol_times['start'], pc_times <= sol_times['end'])

    for spw in spw_list:
        freq_axis = freq_axes[:, spw]
        ref_freq = ref_frequencies[spw]
        chanbw = chan_width[0, spw]  # This assumes all channels are equal within an IF, reasonable?
        closest_chan = np.argmin(np.abs(freq_axis - ref_freq))
        ref_chan = closest_chan + (freq_axis[closest_chan] - ref_freq) / chanbw

        spw_dict = {
            'frequency_axis': freq_axis,
            'reference_frequency': ref_freq,
            'reference_channel': ref_chan,
            'total_bandwidth': tot_bandwidth[spw],
            'channel_width': chanbw
        }
        spw_selection = spw_id == spw
        for ant in ant_list:
            ant_selection = ant_id == ant
            full_selection = np.logical_and(time_selection, spw_selection, ant_selection)
            time_avg_pc_data = np.mean(phase_cal[:, :, full_selection], axis=-1)
            time_avg_tones = np.mean(tone_freq[:, :, full_selection], axis=-1)
            time_avg_phase = np.angle(time_avg_pc_data)
            delta_freq = time_avg_tones[:, -1] - time_avg_tones[:, 0]  # [n_pol]
            pc_delta_phase = phase_wrapping(time_avg_phase[:, -1] - time_avg_phase[:, 0])  # [n_pol]
            pc_delays = pc_delta_phase / delta_freq / twopi  # [n_pol]

            spw_dict[f'ant_{ant_names[ant]}'] = {
                'amplitude': np.abs(time_avg_pc_data),  # [n_pol, n_tone]
                'phase': np.angle(time_avg_pc_data),  # [n_pol, n_tone]
                'cable_delay': np.mean(cable_cal[full_selection]),  # [None]
                'tone_frequencies': np.mean(tone_freq[:, :, full_selection], axis=-1),  # [n_pol, n_tone]
                'pc_2_delta_frequency': delta_freq,  # [n_pol]
                'pc_2_tones_delay': pc_delays  # [n_pol]
            }
        pc_dict[f'spw_{spw}'] = spw_dict

    return pc_dict


def get_metadata_2(msname, user_refant):
    tb_obj.open(msname + '/ANTENNA')
    ant_names = tb_obj.getcol('NAME')
    ant_id = np.arange(ant_names.shape[0])
    tb_obj.close()

    tb_obj.open(msname + '/SPECTRAL_WINDOW')
    freq_axes = tb_obj.getcol('CHAN_FREQ')
    chan_width = tb_obj.getcol('CHAN_WIDTH')
    ref_frequencies = tb_obj.getcol('REF_FREQUENCY')
    tot_bandwidth = tb_obj.getcol('TOTAL_BANDWIDTH')
    spw_id = np.arange(ref_frequencies.shape[0])
    tb_obj.close()

    tb_obj.open(msname + '/POLARIZATION')
    pol_ids = tb_obj.getcol('CORR_TYPE')
    tb_obj.close()

    # Here add antenna parsing
    ant_list = ant_id

    # Here add spw parsing
    spw_list = spw_id

    try:
        refant_id = int(user_refant)
    except ValueError:
        try:
            refant_id = ant_id[ant_names == user_refant.upper()][0]
        except IndexError:
            raise Exception(f'Cannot recover {user_refant} as an antenna name or index')

    if refant_id not in ant_list:
        raise Exception(f'Cannot recover {user_refant} as a valid antenna index')
    else:
        process_list = ant_list.tolist()
        process_list.remove(refant_id)

    metadata_dict = {
        'ant_list': ant_list,
        'spw_list': spw_list,
        'process_list': process_list,
        'n_spw': spw_id.shape[0],
        'n_ant': ant_id.shape[0],
        'antenna_names': ant_names,
        'refant_id': refant_id,
        'refant_key': f'ant_{ant_names[refant_id]}',
        'correlation_axis': np.squeeze(pol_str[pol_ids])
    }

    for i_spw in spw_list:
        freq_axis = freq_axes[:, i_spw]
        ref_freq = ref_frequencies[i_spw]
        chanbw = chan_width[0, i_spw]  # This assumes all channels are equal within an IF, reasonable?
        closest_chan = np.argmin(np.abs(freq_axis - ref_freq))
        ref_chan = closest_chan + (freq_axis[closest_chan] - ref_freq) / chanbw

        spw_key = get_spw_key(i_spw)
        metadata_dict[spw_key] = {
            'frequency_axis': freq_axis,
            'reference_frequency': ref_freq,
            'reference_channel': ref_chan,
            'total_bandwidth': tot_bandwidth[i_spw],
            'channel_width': chanbw
        }
    return metadata_dict


def get_ant_key(i_ant, ant_names):
    return f'ant_{ant_names[i_ant]}'


def get_spw_key(i_spw):
    return f'spw_{i_spw}'


def get_pulse_cal_data_2(msname, metadata, sol_times):
    tb_obj.open(msname + '/PHASE_CAL')
    ant_id = tb_obj.getcol('ANTENNA_ID')
    spw_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    pc_times = tb_obj.getcol('TIME')
    tone_freq = tb_obj.getcol('TONE_FREQUENCY')  # [n_pol, n_tone, n_row]
    phase_cal = tb_obj.getcol('PHASE_CAL')  # [n_pol, n_tone, n_row]
    cable_cal = tb_obj.getcol('CABLE_CAL')  # [n_row]
    print_array(np.unique(cable_cal), 'cable cal')
    tb_obj.close()

    pc_dict = {
        'n_pol': tone_freq.shape[0],
        'n_tones': tone_freq.shape[1],
    }

    for i_ant in metadata['ant_list']:
        ant_dict = {}
        ant_key = get_ant_key(i_ant, metadata['antenna_names'])
        ant_selection = ant_id == i_ant
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)
            spw_selection = spw_id == i_spw
            full_selection = np.logical_and(spw_selection, ant_selection)

            times = pc_times[full_selection]
            complex_data = phase_cal[:, :, full_selection]
            phases = np.angle(complex_data)
            these_tones = tone_freq[:, :, full_selection]
            # assumes largest and smallest frequency are last and first tone respectively
            delta_phase = phases[:, -1, :] - phases[:, 0, :]
            delta_freq = these_tones[:, -1, :] - these_tones[:, 0, :]
            delays = delta_phase / delta_freq / twopi

            time_selection = np.logical_and(times >= sol_times['start'], times <= sol_times['end'])
            sol_delay = np.mean(delays[:, time_selection], axis=1)
            sol_phases = np.angle(np.mean(complex_data[:, :, time_selection], axis=2))

            ant_dict[spw_key] = {
                'time': times, # [n_times]
                'phase': phases, # [n_pol, n_tone, n_times]
                'amplitude': np.absolute(complex_data), # [n_pol, n_tone, n_times]
                'tone': these_tones, # [n_pol, n_tone, n_times]
                'cable_cal': cable_cal[full_selection], # [n_times]
                'delay': delays, # [n_pol, n_times]
                'solution_phase': sol_phases, # [n_pol, n_tone]
                'solution_delay': sol_delay # [n_pol]
            }
        pc_dict[ant_key] = ant_dict

    return pc_dict


def print_array(array, name):
    print(f'{name}: {array.shape}, {array.dtype}')
    print(array)


def get_delay_from_ff_table(ff_table, sol_times, metadata):
    tb_obj.open(ff_table)
    ant1 = tb_obj.getcol('ANTENNA1')
    ant2 = tb_obj.getcol('ANTENNA2')  # should be =refant
    times = tb_obj.getcol('TIME')
    spw_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    ff_solution = tb_obj.getcol('FPARAM')
    tb_obj.close()
    tb_obj.open(f'{ff_table}/SPECTRAL_WINDOW')
    freqs = tb_obj.getcol('CHAN_FREQ')[0, :]  # mpc solution frequencies (1 per spw)
    tb_obj.close()

    ant_names = metadata["antenna_names"]

    # Ref ant checks
    ff_refant = np.unique(ant2)
    if ff_refant.shape[0] > 1:
        raise Exception('Multiple reference antennas not supported in fringe fit table')
    ff_refant = ff_refant[0]
    if ff_refant != metadata['refant_id']:
        raise Exception(f'Different reference antenna between pccor ({ant_names[metadata["refant_id"]]}) and '
                        f'fringe fit data ({ant_names[ff_refant]})')
    # Time check
    unq_times = np.unique(times)
    valid_times = np.logical_and(unq_times > sol_times['start'], unq_times <= sol_times['end'])
    if np.sum(valid_times) < 0:
        raise Exception('Fringe fit solutions not available for specified times')

    ff_data = {}
    for i_ant in metadata['ant_list']:
        ant_key = get_ant_key(i_ant, ant_names)
        ant_dict = {}
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)
            selection = np.logical_and(ant1 == i_ant, spw_id == i_spw)
            selected_time = times[selection]
            this_solution = ff_solution[:, 0, selection]
            if selected_time.shape[0] != 1:
                raise Exception('Expected a single fringe fit solution for the time interval')

            # Delay in Fringe fit table is in nanosec
            ff_delay = 1e-9 * this_solution[1::4, 0]
            ff_phase = this_solution[0::4, 0]

            ant_dict[spw_key] = {
                'frequency': freqs[i_spw], # scalar
                'time': selected_time, # [n_time]
                'phase': ff_phase,  # [n_pol]
                'delay': ff_delay,  # [n_pol]
            }

        ff_data[ant_key] = ant_dict

    return ff_data


def align_all_pc_delays_to_ff_solution(metadata, pc_data, ff_data, scan_times, cablecal_correction):
    exit_dict = {}
    refant_key = metadata['refant_key']
    for i_ant in metadata['ant_list']:
        ant_key = get_ant_key(i_ant, metadata['antenna_names'])
        ant_dict = {}
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)
            ant_dict[spw_key] = align_ant_spw_to_ff_selection(pc_data[ant_key][spw_key], ff_data[ant_key][spw_key],
                                                              scan_times, pc_data[refant_key][spw_key],
                                                              cablecal_correction)
        exit_dict[ant_key] = ant_dict
    return exit_dict


def align_ant_spw_to_ff_selection(pc_data, ff_data, scan_times, refant_pc_data, cablecal_correction):
    ff_freq = ff_data['frequency']
    tone1_freq = pc_data['tone'][:, 0, :]
    delta_freq = ff_freq - tone1_freq

    final_delay = pc_data['delay'] + ff_data['delay'][:, np.newaxis] - (pc_data['solution_delay'][:, np.newaxis] -
                                                                        refant_pc_data['solution_delay'][:, np.newaxis])
    if cablecal_correction:
        final_delay += pc_data['cable_cal']
    final_phase = pc_data['phase'][:, 0, :] + twopi * delta_freq * final_delay

    times = pc_data['time']
    # Scans and field Ids need to be properly filled
    scans = np.zeros_like(times)
    field_id = np.zeros_like(times)
    for i_time, atime in enumerate(times):
        scans[i_time], field_id[i_time] = get_scan_and_field_for_time(atime, scan_times)

    out_dict = {
        'time': times,  # [n_time]
        'scan': scans,  # [n_time]
        'field_id': field_id,  # [n_time]
        'phase': final_phase,  # [n_pol, n_time]
        'delay': final_delay,  # [n_pol, n_time]
    }
    return out_dict


def create_pccor_caltable(msname, metadata, output_dict, cal_table_name):
    cb = calibrater()
    cb.open(msname, False, False, False)
    cb.createcaltable(cal_table_name, 'Float', 'Fringe Jones', True)
    cb.close()

    refant_id = metadata['refant_id']
    startrow = 0
    tb_obj.open(cal_table_name, nomodify=False)
    for i_ant in metadata['ant_list']:
        ant_key = get_ant_key(i_ant, metadata['antenna_names'])
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)
            out_data = output_dict[ant_key][spw_key]
            ntimes = out_data['time'].shape[0]

            fpar = np.zeros((8,1, ntimes))
            snr = np.full_like(fpar, 999.0)
            weight = np.ones_like(fpar)
            flags = np.zeros_like(fpar, dtype=bool)

            # Phase
            fpar[0::4, 0, :] = out_data['phase'][:, :]
            # Delay in nanosec in table
            fpar[1::4, 0, :] = out_data['delay'][:, :] / 1e-9

            tb_obj.addrows(ntimes)
            tb_obj.putcol('TIME', out_data['time'], startrow, ntimes)
            tb_obj.putcol('SPECTRAL_WINDOW_ID', [i_spw] * ntimes, startrow, ntimes)
            tb_obj.putcol('ANTENNA1', [i_ant] * ntimes, startrow, ntimes)
            tb_obj.putcol('ANTENNA2', [refant_id] * ntimes, startrow, ntimes)
            tb_obj.putcol('FIELD_ID', out_data['field_id'], startrow, ntimes)
            tb_obj.putcol('OBSERVATION_ID', [0] * ntimes, startrow, ntimes)
            tb_obj.putcol('SCAN_NUMBER', out_data['scan'], startrow, ntimes)
            tb_obj.putcol('SNR', snr, startrow, ntimes)
            tb_obj.putcol('WEIGHT', weight, startrow, ntimes)
            tb_obj.putcol('FLAG', flags, startrow, ntimes)
            tb_obj.putcol('FPARAM', fpar, startrow, ntimes)
            startrow += ntimes

    tb_obj.close()


def get_ddi_for_spw(msname, spw):
    tb_obj.open(msname + '/DATA_DESCRIPTION')
    spwd_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    spw_selection = spwd_id == spw
    ddis = np.arange(spwd_id.shape[0])[spw_selection]
    return ddis


def get_visibilities(msname, sol_times, antenna, refant, spw):
    valid_ddis = get_ddi_for_spw(msname, spw)
    tb_obj.open(msname)
    query = f'TIME >= {sol_times["start"]} && TIME <= {sol_times["end"]}'
    st = tb_obj.query(query=query)
    raw_vis = st.getcol('DATA')
    ant_1 = st.getcol('ANTENNA1')
    ant_2 = st.getcol('ANTENNA2')
    weight = st.getcol("WEIGHT")
    flag = st.getcol("FLAG")
    vis_time = st.getcol("TIME")
    vis_ddi = st.getcol("DATA_DESC_ID")
    st.close()
    tb_obj.close()

    ddi_selection = np.full_like(ant_1, False)
    for ddi in valid_ddis:
        ddi_selection = np.logical_or(vis_ddi == ddi, ddi_selection)
    ant_1_selection = np.logical_or(ant_1 == antenna, ant_2 == antenna)
    ant_2_selection = np.logical_or(ant_1 == refant, ant_2 == refant)
    baseline_selection = np.logical_and(ant_1_selection, ant_2_selection)
    final_selection = np.logical_and(baseline_selection, ddi_selection)

    vis_dict = {
        'time': vis_time[final_selection],
        'vis': raw_vis[:, :, final_selection],  # [n_corr, n_chan, n_time]
        'weight': weight[:, final_selection],  # [n_corr,  n_time]
        'flag': flag[:, :, final_selection]
    }

    return vis_dict


def estimate_delays_fft_lstsq(vis, chan_width, padding_factor=2):
    """
    Based on AIPS's AFRFI.FOR
    :param vis: complex visibilities array, Assumes single corr
    :param chan_width: Chan width in Herz
    :param padding_factor: Padding factor for zero padding of the FFT
    :return: estimated delay rate, and estimate phase at first point in the spectrum
    """
    n_chan = vis.shape[0]
    k_coeff = np.log(n_chan * padding_factor) / np.log(2)
    k_integer = math.ceil(k_coeff)
    padded_size = k_integer ** 2
    padded_vis = np.zeros(padded_size, dtype=complex)
    padded_vis[:n_chan] = vis

    fft_vis = np.fft.ifft(padded_vis)
    fft_amp = np.absolute(fft_vis)
    fft_phase = np.angle(fft_vis)

    i_max_amp = np.argmax(fft_amp)
    max_amp = fft_amp[i_max_amp] / n_chan
    max_amp_phase = fft_phase[i_max_amp]
    phase_rate = i_max_amp / 2.0 / n_chan
    if i_max_amp >= n_chan:
        phase_rate -= 1.0
    phase_rate *= 2 * n_chan

    base_rate = phase_rate
    nrate = 5
    rate_step = 1.0 / nrate
    coeff = (np.pi / 2) * (1 - 1.0 / n_chan)
    twopp = twopi / (2.0 * n_chan)
    min_sum_amp_diff = 1e10
    min_data_diff_irate = -1
    for irate in range(1, nrate + 4):
        delta_rate = (irate - 2) * rate_step - 0.5
        phase_rate = base_rate + delta_rate
        estimated_phase = max_amp_phase - coeff * delta_rate
        max_amp_propagated = max_amp * np.exp(1j * ((twopp * phase_rate * np.arange(n_chan)) + estimated_phase))
        sum_amp_diff = np.sum(np.abs(vis - max_amp_propagated) ** 2)

        if sum_amp_diff < min_sum_amp_diff:
            min_data_diff_irate = irate
            min_sum_amp_diff = sum_amp_diff

    delta_rate = (min_data_diff_irate - 2) * rate_step - 0.5
    phase_rate = base_rate + delta_rate
    estimated_phase = max_amp_phase - coeff * delta_rate

    # Numpy version
    matrix = np.zeros([3, 3])
    vector = np.zeros([3])
    letwopp = np.arange(n_chan) * twopp
    chan_arg = letwopp * phase_rate + estimated_phase
    chan_sin_arg = np.sin(chan_arg)
    chan_cos_arg = np.cos(chan_arg)

    vector[0] = np.sum(vis.real * chan_cos_arg + vis.imag * chan_sin_arg)
    vector[1] = max_amp * np.sum(letwopp * ((vis.imag * chan_cos_arg) - (vis.real * chan_sin_arg)))
    vector[2] = max_amp * np.sum((vis.imag * chan_cos_arg) - (vis.real * chan_sin_arg))

    matrix[0, 0] = np.sum(chan_cos_arg ** 2 + chan_sin_arg ** 2)

    matrix[0, 1] = max_amp * np.sum(letwopp * ((chan_cos_arg * chan_sin_arg) - (chan_sin_arg * chan_cos_arg)))
    matrix[1, 1] = max_amp ** 2 * np.sum(letwopp ** 2 * (chan_sin_arg ** 2 + chan_cos_arg ** 2))

    matrix[0, 2] = max_amp * np.sum(chan_cos_arg * chan_sin_arg - chan_sin_arg * chan_cos_arg)
    matrix[1, 2] = max_amp ** 2 * np.sum(letwopp * (chan_sin_arg ** 2 + chan_cos_arg ** 2))
    matrix[2, 2] = max_amp ** 2 * np.sum(chan_sin_arg ** 2 + chan_cos_arg ** 2)

    answer, residuals, rank, singulars = np.linalg.lstsq(matrix, vector)

    fitted_amp = max_amp + answer[0]
    fitted_phase = estimated_phase + answer[2]
    fitted_delay = (phase_rate + answer[1]) / 2 / n_chan / chan_width

    return fitted_amp, fitted_phase, fitted_delay


def compute_delays_from_visibilities_2tones(i_ant, metadata_dict, sol_times, msname, accepted_correlations=('RR', 'LL')):
    ant_name = metadata_dict["antenna_names"][i_ant]
    ant_key = f'ant_{ant_name}'
    print(f'Processing antenna: {ant_name}')

    refant_key = metadata_dict['refant_key']
    corr_axis = metadata_dict['correlation_axis']

    # Fetch Visibilities in convenient format
    time_avg_vis = {}
    for i_spw in metadata_dict['spw_list']:
        spw_key = f'spw_{i_spw}'
        vis_data = get_visibilities(msname, sol_times, i_ant, metadata_dict['refant_id'], i_spw)

        if vis_data['weight'].ndim == 2:
            weights = np.zeros_like(vis_data['vis'])
            weights[:, :, :] = vis_data['weight'][:, np.newaxis, :]
        elif vis_data['weight'].ndim == 3:
            weights = vis_data['weight']
        else:
            vis_shape = vis_data["vis"].shape
            wei_shape = [vis_shape[0], vis_shape[2]]
            raise Exception(
                f'Unexpected weight shape, expected {vis_shape} or {wei_shape} got {vis_data["weight"].shape}')

        time_avg_vis[spw_key] = np.average(vis_data['vis'], weights=weights, axis=2)

    n_all_tones = 2 * metadata_dict['spw_list'].shape[0]

    vis_delay_dict = {}
    # Estimate single band and multiband delays
    for i_corr, correlation in enumerate(corr_axis):
        tone_axis = np.zeros(n_all_tones)
        phasor_axis = np.zeros(n_all_tones, dtype=complex)
        if correlation not in accepted_correlations:
            continue

        if correlation[0] == 'R':
            i_pol_ant = 0
        else:
            i_pol_ant = 1
        if correlation[1] == 'R':
            i_pol_refant = 0
        else:
            i_pol_refant = 1

        corr_delays = {}
        j_spw = 0
        for i_spw in metadata_dict['spw_list']:
            spw_key = f'spw_{i_spw}'

            chan_width = metadata_dict[spw_key]['channel_width']
            ref_freq = metadata_dict[spw_key]['reference_frequency']
            ref_chan = metadata_dict[spw_key]['reference_channel']

            pc_data = metadata_dict[spw_key][ant_key]
            tone_freq = pc_data['tone_frequencies']
            pc_phase = pc_data['phase']
            pc_refant_phase = metadata_dict[spw_key][refant_key]['phase']

            ssb_amp, ssb_zero_phase, ssb_delay = estimate_delays_fft_lstsq(time_avg_vis[spw_key][i_corr, :], chan_width)
            corr_delays[spw_key] = {
                'phase': ssb_zero_phase,
                'delay': ssb_delay
            }

            # First Tone:
            i_tone = 0
            first_tone_freq = tone_freq[i_pol_ant, i_tone]
            tone_if_freq = first_tone_freq - ref_freq
            # This phase shift looks a little dubious, please check!
            phase_at_ref_chan = ssb_zero_phase + twopi * ssb_delay * (tone_if_freq - ref_chan * chan_width)
            phase_correction = phase_at_ref_chan - pc_phase[i_pol_ant, i_tone] + pc_refant_phase[i_pol_refant, i_tone]
            phasor_axis[2 * j_spw] = np.cos(phase_correction) + 1.0j * np.sin(phase_correction)
            tone_axis[2 * j_spw] = tone_freq[i_pol_ant, i_tone]

            # Second Tone:
            i_tone = -1
            phase_at_ref_chan += twopi * ssb_delay * (tone_freq[i_pol_ant, i_tone] - first_tone_freq)
            phase_correction = phase_at_ref_chan - pc_phase[i_pol_ant, i_tone] + pc_refant_phase[i_pol_refant, i_tone]
            phasor_axis[2 * j_spw] = np.cos(phase_correction) + 1.0j * np.sin(phase_correction)
            tone_axis[2 * j_spw + 1] = tone_freq[i_pol_ant, i_tone]

            j_spw += 1

        # Solve multiband delay akin to AFRF!
        multiband_delay = estimate_multiband_delay(phasor_axis, tone_axis)

        # Adjust delays with multiband delay and refant delay
        for i_spw in metadata_dict['spw_list']:
            spw_key = f'spw_{i_spw}'
            pc_refant_delay = metadata_dict[spw_key][refant_key]['pc_2_tones_delay']
            corr_delays[spw_key]['delay'] += pc_refant_delay[i_pol_refant] - multiband_delay

        # Correct sb delays for multiband delay before exiting
        corr_delays['mb_delay'] = multiband_delay
        vis_delay_dict[correlation] = corr_delays
    return vis_delay_dict


def estimate_multiband_delay(phasor, tone_axis, padding_factor=2):
    fstep = 0.5 / tone_axis[-1]

    n_tones = phasor.shape[0]
    k_coeff = np.log(n_tones * padding_factor) / np.log(2)
    k_integer = math.ceil(k_coeff)
    padded_size = k_integer ** 2
    padded_phasor = np.zeros(padded_size, dtype=complex)
    padded_phasor[:n_tones] = phasor

    fft_vis = np.fft.ifft(padded_phasor)
    fft_amp = np.absolute(fft_vis)
    fft_phase = np.angle(fft_vis)

    i_max_amp = np.argmax(fft_amp)
    max_amp = fft_amp[i_max_amp] / n_tones
    max_amp_phase = fft_phase[i_max_amp]
    phase_rate = i_max_amp * fstep

    matrix = np.zeros([3, 3])
    vector = np.zeros([3])

    dtone_axis = twopi * (tone_axis - tone_axis[0])
    arg = dtone_axis * phase_rate + max_amp_phase

    tone_cos_arg = np.cos(arg)
    tone_sin_arg = np.sin(arg)

    vector[0] = np.sum(phasor.real * tone_cos_arg + phasor.imag * tone_sin_arg)
    vector[1] = max_amp * np.sum(dtone_axis * ((phasor.imag * tone_cos_arg) - (phasor.real * tone_sin_arg)))
    vector[2] = max_amp * np.sum((phasor.imag * tone_cos_arg) - (phasor.real * tone_sin_arg))

    matrix[0, 0] = np.sum(tone_cos_arg ** 2 + tone_sin_arg ** 2)

    matrix[0, 1] = max_amp * np.sum(dtone_axis * ((tone_cos_arg * tone_sin_arg) - (tone_sin_arg * tone_cos_arg)))
    matrix[1, 1] = max_amp ** 2 * np.sum(dtone_axis ** 2 * (tone_sin_arg ** 2 + tone_cos_arg ** 2))

    matrix[0, 2] = max_amp * np.sum(tone_cos_arg * tone_sin_arg - tone_sin_arg * tone_cos_arg)
    matrix[1, 2] = max_amp ** 2 * np.sum(dtone_axis * (tone_sin_arg ** 2 + tone_cos_arg ** 2))
    matrix[2, 2] = max_amp ** 2 * np.sum(tone_sin_arg ** 2 + tone_cos_arg ** 2)

    answer, residuals, rank, singulars = np.linalg.lstsq(matrix, vector)

    # fitted_amp = max_amp + answer[0]
    # fitted_phase = max_amp_phase + answer[2]
    fitted_delay = phase_rate + answer[1]

    return fitted_delay


def get_solution_times(start_time, duration):
    # solution is assumed to be in seconds for the time being
    me = measures()
    t0 = me.epoch('UTC', start_time)
    t0_sec = t0['m0']['value'] * day
    solution_times = {
        'start': t0_sec,
        'end': t0_sec + duration,
        'duration': duration
    }
    return solution_times


def write_pccor_table(msname, sol_times, metadata_dict, vis_delay_dict, pccor_caltable, cable_correction):
    cb = calibrater()
    cb.open(msname, False, False, False)
    cb.createcaltable(pccor_caltable, 'Float', 'Fringe Jones', True)
    cb.close()
    tb_obj.open(pccor_caltable, nomodify=False)

    refant_id = metadata_dict["refant_id"]
    fpar_shape = (8, 1, 1)
    ntimes = 1
    fpar = np.zeros(fpar_shape)
    table_time = sol_times['start'] + sol_times['duration'] / 2.
    corrs = ['RR', 'LL']
    field_id = 0  # GET FROM METADATA
    scan_id = 0  # GET FROM METADATA
    startrow = 0
    for i_spw in range(metadata_dict['n_spw']):
        spw_key = f'spw_{i_spw}'
        ref_freq = metadata_dict[spw_key]['reference_frequency']
        for i_ant, ant_name in enumerate(metadata_dict["antenna_names"]):
            ant_key = f'ant_{ant_name}'

            if i_ant in metadata_dict['ant_list'] and i_spw in metadata_dict['spw_list']:
                pc_delays = metadata_dict[spw_key][ant_key]['pc_2_tones_delay']
                pc_delta_freq = metadata_dict[spw_key][ant_key]['pc_2_delta_frequency']
                pc_tone_freq = metadata_dict[spw_key][ant_key]['tone_frequencies']
                cable_delay = metadata_dict[spw_key][ant_key]['cable_delay']
                pc_phase = metadata_dict[spw_key][ant_key]['phase']
                spw_0_tone1_freq = metadata_dict['spw_0'][ant_key]['tone_frequencies'][:, 0]
                if i_ant == refant_id:
                    vis_delays = None
                else:
                    vis_delays = vis_delay_dict[ant_key]

                for i_pol in range(metadata_dict['n_pol']):
                    first_tone_to_ref = pc_tone_freq[i_pol, 0] - ref_freq
                    if i_ant == refant_id:
                        delay = pc_delays[i_pol]
                        extra_delay = 0
                    else:
                        extra_delay = - vis_delays[corrs[i_pol]]['mb_delay']
                        vis_delay = vis_delays[corrs[i_pol]][spw_key]['delay']
                        n_twopi = round((-vis_delay - pc_delays[i_pol]) * pc_delta_freq[i_pol])
                        delay = pc_delays[i_pol] + n_twopi / pc_delta_freq[i_pol]

                    if cable_correction:
                        extra_delay += cable_delay

                    phase = pc_phase[i_pol, 0] - twopi * ((delay + extra_delay) * first_tone_to_ref -
                                                          extra_delay * (pc_tone_freq[i_pol, 0] -
                                                                         spw_0_tone1_freq[i_pol]))
                    fpar[4 * i_pol, :, :] = phase
                    fpar[4 * i_pol + 1, :, :] = delay + extra_delay

                flagged = np.full(fpar_shape, False, dtype=bool)

            else:
                fpar[:, :, :] = np.nan
                flagged = np.full(fpar_shape, True, dtype=bool)

            tb_obj.addrows(ntimes)
            tb_obj.putcol('TIME', [table_time] * ntimes, startrow, ntimes)
            tb_obj.putcol('SPECTRAL_WINDOW_ID', [i_spw] * ntimes, startrow, ntimes)
            tb_obj.putcol('ANTENNA1', [i_ant] * ntimes, startrow, ntimes)
            tb_obj.putcol('ANTENNA2', [refant_id] * ntimes, startrow, ntimes)
            tb_obj.putcol('FIELD_ID', [field_id] * ntimes, startrow, ntimes)
            tb_obj.putcol('OBSERVATION_ID', [0] * ntimes, startrow, ntimes)
            tb_obj.putcol('SCAN_NUMBER', [scan_id] * ntimes, startrow, ntimes)
            tb_obj.putcol('SNR', np.full(fpar_shape, 999.0), startrow, ntimes)
            tb_obj.putcol('WEIGHT', np.ones(fpar_shape), startrow, ntimes)
            tb_obj.putcol('FLAG', flagged, startrow, ntimes)
            tb_obj.putcol('FPARAM', fpar, startrow, ntimes)
            startrow += 1

    tb_obj.close()


def pccor_old(vis, ff_table, start_time, duration, refant, pccor_caltable):
    # msname = 'BM303W.ms'
    # start_time = '2011/09/16/21:36:00'
    # duration = 60
    # ff_table = msname+'.mpc'
    # output_table_name = msname+'.pccor'
    sol_times = get_solution_times(start_time, duration)
    metadata_dict = get_meta_data(vis, sol_times, refant)
    # vis_dict = get_visibilities(vis, sol_times, 0, 4, 0)
    # print_dict(metadata_dict, True)

    # process_reference_antenna_2tones(metadata_dict, sol_times, vis)

    # for i_spw in range(1):
    #     for i_ant in range(1):
    #         process_one_antenna_2tones(i_spw, i_ant, metadata_dict, sol_times, vis)
    vis_delays = {}
    for i_ant in metadata_dict['process_list']:
        ant_key = f'ant_{metadata_dict["antenna_names"][i_ant]}'
        ant_vis_delays = time_function(compute_delays_from_visibilities_2tones, (i_ant, metadata_dict, sol_times, vis))
        vis_delays[ant_key] = ant_vis_delays

    time_function(write_pccor_table, (vis, sol_times, metadata_dict, vis_delays, pccor_caltable, True))
    print_dict(metadata_dict, True)

    # MISSING:
    # Relate visibility delays to pulse delays
    # Write a caltable

    # print_dict(pc_data_dict, True)
    # pccor_dict = compute_pulse_cal_correction(vis, ff_table, start_time, duration)
    # write_pccor_caltable(vis, pccor_dict, pccor_caltable)
    # return pccor_dict
    return metadata_dict


def pccor(vis, ff_table, start_time, duration, refant, pccor_caltable, cablecal_correction):
    sol_times = time_function(get_solution_times, (start_time, duration))
    scan_times = time_function(get_scan_times, [vis])
    metadata = time_function(get_metadata_2, (vis, refant))
    pc_data = time_function(get_pulse_cal_data_2, (vis, metadata, sol_times))

    if ff_table is None:
        raise Exception('Rough fringe fit version not yet implemented')
    else:
        ff_data = time_function(get_delay_from_ff_table, (ff_table, sol_times, metadata))

    output_dict = time_function(align_all_pc_delays_to_ff_solution, (metadata, pc_data, ff_data, scan_times,
                                                                     cablecal_correction))

    time_function(create_pccor_caltable, (vis, metadata, output_dict, pccor_caltable))
    return output_dict
