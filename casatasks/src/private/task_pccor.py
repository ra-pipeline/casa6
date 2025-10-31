from errno import ESRCH

import numpy as np
import math
import time
from casatools import table, measures, calibrater
from casatasks import fringefit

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


def print_array(array, name):
    print(f'{name}: {array.shape}, {array.dtype}')
    print(array)


#########################################################
# Rough fringe fit routines, not sure if they will be used
#########################################################
def get_ddi_for_spw(msname, spw):
    tb_obj.open(msname + '/DATA_DESCRIPTION')
    spwd_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    spw_selection = spwd_id == spw
    ddis = np.arange(spwd_id.shape[0])[spw_selection]
    return ddis


def get_visibilities(msname, sol_times, antenna, refant, spw):
    valid_ddis = get_ddi_for_spw(msname, spw)
    tb_obj.open(msname)
    query = f'TIME >= {sol_times["start"]} && TIME <= {sol_times["stop"]}'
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


def rough_one_spw_fringe_fit(vis, chan_width, padding_factor=10):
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


def compute_delays_from_visibilities_2tones(i_ant, metadata_dict, sol_times, msname,
                                            accepted_correlations=('RR', 'LL')):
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

            ssb_amp, ssb_zero_phase, ssb_delay = rough_one_spw_fringe_fit(time_avg_vis[spw_key][i_corr, :], chan_width)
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


def estimate_phase_and_delays_from_visibilities(metadata):
    # Assumes we are working with VLBA data
    accepted_correlations = ['RR', 'LL']
    corr_axis = metadata['correlation_axis']
    msname = metadata['msname']
    sol_times = metadata['solution_times']

    ff_data = {}
    for i_ant in metadata['ant_list']:
        ant_key = get_ant_key(i_ant, metadata['antenna_names'])
        ant_dict = {}
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)
            vis_data = get_visibilities(msname, sol_times, i_ant, metadata['refant_id'], i_spw)
            if vis_data['weight'].ndim == 2:
                weights = np.zeros_like(vis_data['vis'])
                weights[:, :, :] = vis_data['weight'][:, np.newaxis, :]
            elif vis_data['weight'].ndim == 3:
                weights = vis_data['weight']
            else:
                vis_shape = vis_data["vis"].shape
                wei_shape = [vis_shape[0], vis_shape[2]]
                raise Exception(f'Unexpected weight shape, expected {vis_shape} or '
                                f'{wei_shape} got {vis_data["weight"].shape}')
            time_avg_vis = np.average(vis_data['vis'], weights=weights, axis=2)
            ref_freq = metadata[spw_key]['reference_frequency']
            chan_width = metadata[spw_key]['channel_width']
            phase = np.zeros(2)
            delay = np.zeros(2)
            for i_corr, correlation in enumerate(corr_axis):
                if correlation not in accepted_correlations:
                    continue
                if correlation[0] == 'R':
                    i_pol = 0
                else:
                    i_pol = 1
                _, phase[i_pol], delay[i_pol] = rough_one_spw_fringe_fit(time_avg_vis[i_corr, :], chan_width)

            ant_dict[spw_key] = {
                'frequency': ref_freq,  # scalar
                'time': sol_times['start'],  # [n_time]
                'phase': phase,  # [n_pol]
                'delay': delay,  # [n_pol]
            }
        ff_data[ant_key] = ant_dict

    # REFERENCE PHASE AND DELAYS TO REFANT
    refant_key = metadata["refant_key"]
    refant_dict = ff_data[refant_key]

    for i_ant in metadata['ant_list']:
        ant_key = get_ant_key(i_ant, metadata['antenna_names'])
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)

            ff_data[ant_key][spw_key]['delay'] -= refant_dict[spw_key]['delay']
            ff_data[ant_key][spw_key]['phase']  = phase_wrapping(ff_data[ant_key][spw_key]['phase'] -
                                                                 refant_dict[spw_key]['phase'])

    return ff_data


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


#########################################################
# Current implementation
#########################################################
def execute_casa_fringefit(metadata):
    def adapt_parameter_for_fringefit_call(parameter):
        if parameter == 'none':
            return ''
        else:
            return parameter

    msname = metadata['msname']
    user_inp = metadata['user_inputs']
    ff_tbl_name = msname+'.mpc'

    ff_args = (
        msname,  # msname parameter
        ff_tbl_name,  # Output cal table name
        '',  # Field
        '',  # spw
        '',  # intent
        True,  # selectdata
        adapt_parameter_for_fringefit_call(user_inp['timerange']),  # timerange
        '',  # uvrange
        '',  # antenna
        adapt_parameter_for_fringefit_call(user_inp['scan']),  # scan
        '',  # observation
        '',  # msselect
        'inf',  # solint
        '',  # combine
        adapt_parameter_for_fringefit_call(user_inp['refant']),  # refant
        3.0,  # minsnr
        True,  # zerorates
        True,  # globalsolve
        100,  # niter
        [-1e6, 1e6],  # delaywindow
        [-1e6, 1e6],  # ratewindow
        False,  # append
        False,  # corrdepflags
        'none',  # corrcomb
        False,  # docallib
        '',  # callib
        '',  # gaintable
        '',  # gainfield
        '',  # interp
        '',  # spwmap
        [True, True, False],  # paramactive
        True,  # concatspws
        False,  # parang
    )
    fringefit(*ff_args)
    return get_delay_from_ff_table(ff_tbl_name, metadata)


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
    scan_times = np.zeros((unq_scans.shape[0], 2))

    scan_times[:, 0] = ltimes
    scan_times[0:-1, 1] = scan_times[1:, 0]
    scan_times[-1, -1] = times[-1]

    ms_scan_times = {
        "scans": unq_scans,
        "fields": np.array(fields),
        "times": np.array(scan_times)
    }
    return ms_scan_times


def get_ant_id(user_ant, ant_names, ant_ids=None):
    if ant_ids is None:
        ant_ids = np.arange(ant_names.shape[0])
    try:
        this_ant_id = ant_ids[ant_names == user_ant][0]
    except IndexError:
        raise Exception(f'{user_ant} is not a valid antenna name')
    return this_ant_id


def parse_antenna(user_antenna, ant_names):
    ant_ids = np.arange(ant_names.shape[0])
    if user_antenna == "none":
        ant_list = ant_ids
    else:
        if '!' in user_antenna:
            ant_list = ant_ids.tolist()
            user_ant_list = user_antenna.split(',')
            for user_ant in user_ant_list:
                if user_ant[0].strip() == '!':
                    rm_id = get_ant_id(user_ant[1:].strip(), ant_names, ant_ids)
                    ant_list.remove(rm_id)
                else:
                    raise Exception(
                        f"Mixing of antennas to include and antennas to exclude in the same list is not allowed")
        else:
            user_ant_list = user_antenna.split(',')
            ant_list = []
            for user_ant in user_ant_list:
                ant_list.append(get_ant_id(user_ant.strip(), ant_names, ant_ids))
    return np.array(ant_list)


def parse_spw(user_spw, spw_ids):
    if user_spw == "none":
        spw_list = spw_ids
    else:
        if '!' in user_spw:
            spw_list = spw_ids.tolist()
            user_spw_list = user_spw.split(',')
            for user_spw in user_spw_list:
                if user_spw[0].strip() == '!':
                    rm_id = int(user_spw[1:].strip())
                    spw_list.remove(rm_id)
                else:
                    raise Exception(
                        f"Mixing of SPWs to include and SPWs to exclude in the same list is not allowed")
        elif '~' in user_spw:
            spw_wrds = user_spw.split("~")
            fi_spw = int(spw_wrds[0])
            la_spw = int(spw_wrds[1])
            if fi_spw < 0:
                fi_spw = 0
                print('WARNING: First SPW set to a negative number setting it to 0')
            if la_spw > spw_ids[-1]:
                la_spw = spw_ids[-1]
                print(f'WARNING: last SPW set to a number larger than the last SPW in MS, setting it to {la_spw}')
            spw_list = np.arange(fi_spw, la_spw+1)
        else:
            spw_list = []
            user_spw_list = user_spw.split(',')
            for user_spw in user_spw_list:
                spw_list.append(int(user_spw.strip()))
    return np.array(spw_list)


def parse_scan(user_scan, scan_times):
    try:
        int_scan = int(user_scan)
    except ValueError:
        raise Exception(f'{user_scan} is not a valid single scan number')
    if int_scan in scan_times["scans"]:
        start, stop = scan_times["times"][int_scan == scan_times["scans"]][0]
    else:
        raise Exception(f'Selected scan {int_scan} is not present in the ms')
    return start, stop


def parse_timerange(user_timerange):
    me = measures()
    split_user_range = user_timerange.split('~')
    start = me.epoch('UTC', split_user_range[0])['m0']['value']*day
    if '/' in split_user_range[1]:
        stop = me.epoch('UTC', split_user_range[1])['m0']['value']*day
    else:
        slash_split_date = split_user_range[0].split('/')[0:3]
        slash_split_date.append(split_user_range[1])
        stop = me.epoch('UTC', '/'.join(slash_split_date))['m0']['value']*day
    return start, stop


def get_solution_times_from_scan_and_timerange(user_scan, user_timerange, scan_times):
    if user_scan == "none" and user_timerange == "none":
        raise Exception('Scan and timerange cannot be both undefined')
    elif user_scan != "none" and user_timerange == "none":
        start, stop = parse_scan(user_scan, scan_times)
    elif user_scan == "none" and user_timerange != "none":
        start, stop = parse_timerange(user_timerange)
    else:
        scan_start, scan_stop = parse_scan(user_scan, scan_times)
        start, stop = parse_timerange(user_timerange)
        if stop < scan_start or start > scan_stop:
            raise Exception('timerange is incompatible with scan times')

    duration = stop-start
    if duration > 180:
        print('WARNING: time range for solution might be too long')

    if stop < scan_times['times'][0, 0] or start > scan_times['times'][-1, -1]:
        raise Exception('Timerange is outside observation times')

    sol_times = {
        'start': start,
        'stop': stop,
        'duration': duration
    }
    return sol_times


def parse_and_get_metadata(user_inp_par):
    msname = user_inp_par['vis']

    # fetch metadata from ms
    tb_obj.open(msname + '/ANTENNA')
    ant_names = tb_obj.getcol('NAME')
    tb_obj.close()

    tb_obj.open(msname + '/SPECTRAL_WINDOW')
    freq_axes = tb_obj.getcol('CHAN_FREQ')
    chan_width = tb_obj.getcol('CHAN_WIDTH')
    ref_frequencies = tb_obj.getcol('REF_FREQUENCY')
    tot_bandwidth = tb_obj.getcol('TOTAL_BANDWIDTH')
    spw_ids = np.arange(ref_frequencies.shape[0])
    tb_obj.close()

    tb_obj.open(msname + '/POLARIZATION')
    pol_ids = tb_obj.getcol('CORR_TYPE')
    tb_obj.close()

    # Antenna parsing
    ant_list = parse_antenna(user_inp_par['antenna'], ant_names)
    refant_id = get_ant_id(user_inp_par['refant'], ant_names)
    if refant_id not in ant_list:
        raise Exception('Reference antenna must be included in processing antennas in PCCOR')

    # SPW parsing
    spw_list = parse_spw(user_inp_par['spw'], spw_ids)

    # Get scan times
    scan_times = get_scan_times(msname)

    sol_times = get_solution_times_from_scan_and_timerange(user_inp_par['scan'], user_inp_par['timerange'],
                                                           scan_times)

    metadata_dict = {
        'ant_list': ant_list,
        'spw_list': spw_list,
        'n_spw': spw_list.shape[0],
        'n_ant': ant_list.shape[0],
        'antenna_names': ant_names,
        'refant_id': refant_id,
        'refant_key': f'ant_{ant_names[refant_id]}',
        'correlation_axis': np.squeeze(pol_str[pol_ids]),
        'msname': msname,
        'user_inputs': user_inp_par,
        'scan_times': scan_times,
        'solution_times': sol_times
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


def get_pulse_cal_data(metadata):
    msname = metadata['msname']
    sol_times = metadata['solution_times']
    tb_obj.open(msname + '/PHASE_CAL')
    ant_id = tb_obj.getcol('ANTENNA_ID')
    spw_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    pc_times = tb_obj.getcol('TIME')
    tone_freq = tb_obj.getcol('TONE_FREQUENCY')  # [n_pol, n_tone, n_row]
    phase_cal = tb_obj.getcol('PHASE_CAL')  # [n_pol, n_tone, n_row]
    cable_cal = tb_obj.getcol('CABLE_CAL')  # [n_row]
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

            time_selection = np.logical_and(times >= sol_times['start'], times <= sol_times["stop"])
            sol_delay = np.mean(delays[:, time_selection], axis=1)
            sol_phases = np.angle(np.mean(complex_data[:, :, time_selection], axis=2))

            ant_dict[spw_key] = {
                'time': times,  # [n_times]
                'phase': phases,  # [n_pol, n_tone, n_times]
                'amplitude': np.absolute(complex_data),  # [n_pol, n_tone, n_times]
                'tone': these_tones,  # [n_pol, n_tone, n_times]
                'cable_cal': cable_cal[full_selection],  # [n_times]
                'delay': delays,  # [n_pol, n_times]
                'solution_phase': sol_phases,  # [n_pol, n_tone]
                'solution_delay': sol_delay  # [n_pol]
            }
        pc_dict[ant_key] = ant_dict

    return pc_dict


def get_delay_from_ff_table(ff_table, metadata):
    sol_times = metadata['solution_times']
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
    valid_times = np.logical_and(unq_times > sol_times['start'], unq_times <= sol_times["stop"])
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
                'frequency': freqs[i_spw],  # scalar
                'time': selected_time,  # [n_time]
                'phase': ff_phase,  # [n_pol]
                'delay': ff_delay,  # [n_pol]
            }

        ff_data[ant_key] = ant_dict

    return ff_data


def align_all_pc_delays_to_ff_solution(metadata, pc_data, ff_data, cablecal_correction):
    exit_dict = {}
    refant_key = metadata['refant_key']
    for i_ant in metadata['ant_list']:
        ant_key = get_ant_key(i_ant, metadata['antenna_names'])
        ant_dict = {}
        # lowest_freq_tone = pc_data[ant_key][get_spw_key(np.min(metadata['spw_list']))]['tone'][:, 0, :]
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)
            ant_dict[spw_key] = align_one_ant_spw_to_ff_selection(pc_data[ant_key][spw_key],
                                                                  ff_data[ant_key][spw_key],
                                                                  metadata['scan_times'], pc_data[refant_key][spw_key],
                                                                  cablecal_correction)
        exit_dict[ant_key] = ant_dict
    return exit_dict


def align_one_ant_spw_to_ff_selection(pc_data, ff_data, scan_times, refant_pc_data,
                                      cablecal_correction):
    ff_freq = ff_data['frequency']
    tone1_freq = pc_data['tone'][:, 0, :]
    delta_freq = tone1_freq - ff_freq

    final_delay = pc_data['delay'] + ff_data['delay'][:, np.newaxis] - (pc_data['solution_delay'][:, np.newaxis] -
                                                                        refant_pc_data['solution_delay'][:, np.newaxis])
    if cablecal_correction:
        addel = pc_data['cable_cal']
    else:
        addel = 0
    final_delay += addel

    # Original state
    # final_phase = pc_data['phase'][:, 0, :] + twopi * delta_freq * final_delay
    # First test
    # final_phase = pc_data['phase'][:, 0, :] + twopi * delta_freq * final_delay - ff_data['phase'][:, np.newaxis]
    # Second test
    # final_phase = twopi * delta_freq * final_delay - ff_data['phase'][:, np.newaxis]
    # third test (AIPS like)
    # final_phase = - pc_data['phase'][:, 0, :] - twopi * ( final_delay * delta_freq - addel * (tone1_freq - lowest_freq_tone) )
    # fourth test
    # final_phase = ff_data['phase'][:, np.newaxis] + twopi * delta_freq * final_delay
    # Fifth
    final_phase = ff_data['phase'][:, np.newaxis] + pc_data['phase'][:, 0, :] - pc_data['solution_phase'][:, 0, np.newaxis]

    final_phase = phase_wrapping(final_phase)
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
        'ff_phase': ff_data['phase'],  # [n_pol]
        'ff_delay': ff_data['delay'],  # [n_pol]
        'pc_mean_phase': pc_data['solution_phase'],  # [n_pol, n_tone]
        'pc_mean_delay': pc_data['solution_delay'],  # [n_pol]
        'pc_refant_phase': refant_pc_data['solution_phase'],  # [n_pol, n_tone]
        'pc_refant_delay': refant_pc_data['solution_delay'],  # [n_pol]
    }
    return out_dict


def create_pccor_caltable(metadata, output_dict, cal_table_name):
    cb = calibrater()
    cb.open(metadata['msname'], False, False, False)
    cb.createcaltable(cal_table_name, 'Float', 'Fringe Jones', True)
    cb.close()

    key_list = ['time', 'delay', 'phase', 'scan', 'field_id', 'antenna', 'spw_id']
    unordered_dict = {}
    for key in key_list:
        unordered_dict[key] = []

    for i_ant in metadata['ant_list']:
        ant_key = get_ant_key(i_ant, metadata['antenna_names'])
        for i_spw in metadata['spw_list']:
            spw_key = get_spw_key(i_spw)
            out_data = output_dict[ant_key][spw_key]
            for key in key_list:
                if key == 'antenna':
                    unordered_dict[key].append(np.full_like(out_data['time'], i_ant, dtype=int))
                elif key == 'spw_id':
                    unordered_dict[key].append(np.full_like(out_data['time'], i_spw, dtype=int))
                else:
                    unordered_dict[key].append(out_data[key])

    for key in key_list:
        if unordered_dict[key][0].ndim == 2:
            unordered_dict[key] = np.concatenate(unordered_dict[key], axis=1)
        else:
            unordered_dict[key] = np.concatenate(unordered_dict[key])

    sorted_order = np.lexsort((unordered_dict['antenna'], unordered_dict['spw_id'], unordered_dict['time']))
    sorted_time = unordered_dict['time'][sorted_order]
    sorted_spw_id = unordered_dict['spw_id'][sorted_order]
    sorted_antenna = unordered_dict['antenna'][sorted_order]
    sorted_field_id = unordered_dict['field_id'][sorted_order]
    sorted_scan = unordered_dict['scan'][sorted_order]
    refant_id = metadata['refant_id']

    n_times = sorted_time.shape[0]
    n_pol = 2
    fparam = np.zeros((8, 1, n_times))
    for i_pol in range(n_pol):
        fparam[4 * i_pol, 0, :] = unordered_dict['phase'][i_pol, sorted_order]
        # delay in table needs to be in nano sec
        fparam[4 * i_pol + 1, 0, :] = unordered_dict['delay'][i_pol, sorted_order] * 1e9

    snr = np.full_like(fparam, 999.0)
    weight = np.ones_like(fparam)
    flags = np.zeros_like(fparam)

    tb_obj.open(cal_table_name, nomodify=False)
    tb_obj.addrows(n_times)
    tb_obj.putcol('TIME', sorted_time)
    tb_obj.putcol('SPECTRAL_WINDOW_ID', sorted_spw_id)
    tb_obj.putcol('ANTENNA1', sorted_antenna)
    tb_obj.putcol('ANTENNA2', [refant_id] * n_times)
    tb_obj.putcol('FIELD_ID', sorted_field_id)
    tb_obj.putcol('OBSERVATION_ID', [0] * n_times)
    tb_obj.putcol('SCAN_NUMBER', sorted_scan)
    tb_obj.putcol('SNR', snr)
    tb_obj.putcol('WEIGHT', weight)
    tb_obj.putcol('FLAG', flags)
    tb_obj.putcol('FPARAM', fparam)
    tb_obj.close()


def get_solution_times(start_time, duration):
    # duration is assumed to be in seconds for the time being
    me = measures()
    t0 = me.epoch('UTC', start_time)
    t0_sec = t0['m0']['value'] * day
    solution_times = {
        'start': t0_sec,
        "stop": t0_sec + duration,
        'duration': duration
    }
    return solution_times


def pccor(vis, pccor_caltable, refant, timerange, scan, spw, antenna, cablecal_correction, ff_table):
    metadata = parse_and_get_metadata(locals())
    pc_data = get_pulse_cal_data(metadata)

    if ff_table == 'none':
        # ff_data = estimate_phase_and_delays_from_visibilities(metadata)
        ff_data = execute_casa_fringefit(metadata)
    else:
        ff_data = get_delay_from_ff_table(ff_table, metadata)

    output_dict = align_all_pc_delays_to_ff_solution(metadata, pc_data, ff_data, cablecal_correction)

    create_pccor_caltable(metadata, output_dict, pccor_caltable)
    return output_dict
