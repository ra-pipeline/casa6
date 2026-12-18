import numpy as np
import math
from casatools import table, measures, calibrater, quanta
from casatasks import fringefit, casalog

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
# Keyword to be fetched from fringefit caltable to decide if delays are in sec or nanosec.
caltable_version_keyword = "CalTableVersion"


#########################################################
# Utilities (timing, printing, phase_wrapping, etc)
#########################################################
def _pccor_print_dict(ledict, godeep=False, print_str=True, label=None, tab=3):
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
                outstr += ident + _pccor_print_dict(value, godeep=godeep, print_str=False, label=key, tab=tab + 3)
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


def _pccor_phase_wrapping(phase):
    """
    Wraps phase to the -pi to pi interval
    Args:
        phase: phase to be wrapped

    Returns:
    Phase wrapped to the -pi to pi interval
    """
    return (phase + np.pi) % twopi - np.pi


def _pccor_print_array(array, name):
    print(f'{name}: {array.shape}, {array.dtype}')
    print(array)


def _pccor_get_ant_key(ant_id, ant_names):
    """
    Return appropriate antenna key for the given antenna ID
    :param ant_id: Antenna ID
    :param ant_names: list of antenna names
    :return: antenna key
    """
    return f'ant_{ant_names[ant_id]}'


def _pccor_get_spw_key(spw_id):
    """
    Return appropriate spw key for spw_id
    :param spw_id: SPW ID (int)
    :return: SPW key
    """
    return f'spw_{spw_id}'


def _pccor_get_ant_id(user_ant, ant_names, ant_ids=None):
    """
    Get antenna ID from name
    :param user_ant: User provided antenna name
    :param ant_names: List of antenna names
    :param ant_ids: optional list of antenna IDs
    :return: antenna ID for user antenna
    """
    if ant_ids is None:
        ant_ids = np.arange(ant_names.shape[0])
    try:
        this_ant_id = ant_ids[ant_names == user_ant][0]
    except IndexError:
        raise ValueError(f'Antenna {user_ant} is not available in this dataset')
    return this_ant_id


def _pccor_unwrap_tone_phase(tone):
    """
    Unwrap the phases of a tone if it happens to go through a wrapping
    :param tone: Single pol, tone array over time
    :return: phase unwrapped tone
    """
    phase_jumps = np.diff(tone)
    wrap_points = np.abs(phase_jumps) >= np.pi    
    indices = np.arange(phase_jumps.shape[0]) + 1
    wrap_indices = indices[wrap_points]
    unwrapped = np.copy(tone)
    for idx in wrap_indices:
        shift = phase_jumps[idx-1]
        if shift < 0:
            unwrapped[idx:] += twopi
        else:
            unwrapped[idx:] -= twopi
    return unwrapped


#########################################################
# Rough fringe fit routines, not currently used, but might be useful in the future
#########################################################
def _pccor_get_ddi_for_spw(msname, spw):
    """
    From MSes metadata derive the DDI for a particular SPW
    :param msname: MS name on disk
    :param spw: Selected SPW
    :return: DDIs for the desired SPW
    """
    tb_obj.open(msname + '/DATA_DESCRIPTION')
    spwd_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    spw_selection = spwd_id == spw
    ddis = np.arange(spwd_id.shape[0])[spw_selection]
    return ddis


def _pccor_get_visibilities(msname, sol_times, antenna, refant, spw):
    """
    Get visibilities from the MS for the selected time, antenna&refant baseline and SPW
    :param msname: Name of the MS on disk
    :param sol_times: time interval over which to fetch data
    :param antenna: Antenna for which to fetch data
    :param refant: Reference antenna for selecting baseline
    :param spw: SPW for which to fetch data
    :return: Dictionary containg visibilities, weights and flags over the selected time, baseline and SPW.
    """
    valid_ddis = _pccor_get_ddi_for_spw(msname, spw)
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


def _pccor_rough_one_spw_fringe_fit(vis, chan_width, padding_factor=10):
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


def _pccor_estimate_phase_and_delays_from_visibilities(metadata):
    """
    Perform a rough fringe to selected antennas and SPWs
    :param metadata: parsed metadata
    :return: Dictionary containing rough fringe fit derived phase and delay solutions
    """
    # Assumes we are working with VLBA data
    accepted_correlations = ['RR', 'LL']
    corr_axis = metadata['correlation_axis']
    msname = metadata['msname']
    sol_times = metadata['solution_times']

    ff_data = {}
    for i_ant in metadata['ant_list']:
        ant_key = _pccor_get_ant_key(i_ant, metadata['antenna_names'])
        ant_dict = {}
        for i_spw in metadata['spw_list']:
            spw_key = _pccor_get_spw_key(i_spw)
            vis_data = _pccor_get_visibilities(msname, sol_times, i_ant, metadata['refant_id'], i_spw)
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
                _, phase[i_pol], delay[i_pol] = _pccor_rough_one_spw_fringe_fit(time_avg_vis[i_corr, :], chan_width)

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
        ant_key = _pccor_get_ant_key(i_ant, metadata['antenna_names'])
        for i_spw in metadata['spw_list']:
            spw_key = _pccor_get_spw_key(i_spw)

            ff_data[ant_key][spw_key]['delay'] -= refant_dict[spw_key]['delay']
            ff_data[ant_key][spw_key]['phase']  = _pccor_phase_wrapping(ff_data[ant_key][spw_key]['phase'] -
                                                                        refant_dict[spw_key]['phase'])

    return ff_data


def _pccor_estimate_multiband_delay(phasor, tone_axis, padding_factor=2):
    """
    Estimate multiband delay across several spectral windows
    :param phasor: Amplitude=1 complex array describing phases
    :param tone_axis: Axis containing tone frequencies
    :param padding_factor: FFT padding factor
    :return: estimated multiband delay
    """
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
# Parsing and initialization
#########################################################
def _pccor_parse_antenna(user_antenna, ant_names):
    """
    Parse user's selection of antennas
    :param user_antenna: user typed antenna selection criteria
    :param ant_names: MS fetched list of antenna names
    :return: list with selected antennas
    """
    ant_ids = np.arange(ant_names.shape[0])
    if user_antenna == "none":
        ant_list = ant_ids
    else:
        if '!' in user_antenna:
            ant_list = ant_ids.tolist()
            user_ant_list = user_antenna.split(',')
            for user_ant in user_ant_list:
                if user_ant[0].strip() == '!':
                    rm_id = _pccor_get_ant_id(user_ant[1:].strip(), ant_names, ant_ids)
                    ant_list.remove(rm_id)
                else:
                    raise ValueError(
                        f"Mixing of antennas to include and antennas to exclude in the same list is not allowed")
        else:
            user_ant_list = user_antenna.split(',')
            ant_list = []
            for user_ant in user_ant_list:
                ant_list.append(_pccor_get_ant_id(user_ant.strip(), ant_names, ant_ids))
    return np.array(ant_list)


def _pccor_parse_spw(user_spw, spw_ids):
    """
    Parse user's selection of spectral windows
    :param user_spw: user typed spectral window selection criteria
    :param spw_ids: MSes Spectral windows
    :return: list with selected spectral windows
    """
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
                    raise ValueError(
                        f"Mixing of SPWs to include and SPWs to exclude in the same list is not allowed")
        elif '~' in user_spw:
            spw_wrds = user_spw.split("~")
            fi_spw = int(spw_wrds[0])
            la_spw = int(spw_wrds[1])
            if fi_spw < 0:
                fi_spw = 0
                casalog.post('First SPW set to a negative number setting it to 0', 'WARN')
            if la_spw > spw_ids[-1]:
                la_spw = spw_ids[-1]
                casalog.post(f'last SPW set to a number larger than the last SPW in MS, setting it to {la_spw}', 'WARN')
            spw_list = np.arange(fi_spw, la_spw+1)
        else:
            spw_list = []
            wrong_spw = False
            user_spw_list = user_spw.split(',')
            for user_spw in user_spw_list:
                try:
                    int_spw = int(user_spw.strip())
                    if int_spw in spw_ids:
                        spw_list.append(int_spw)
                    else:
                        wrong_spw = True
                        casalog.post(f'{user_spw.strip()} is not a valid SPW')
                except ValueError:
                    wrong_spw = True
                    casalog.post(f'{user_spw.strip()} is not a valid SPW')
            if wrong_spw:
                raise ValueError(f'{user_spw} is not a valid SPW specification')

    return np.array(spw_list)


def _pccor_parse_scan(user_scan, scan_times):
    """
    Parse user typed scan parameter
    :param user_scan: user typed scan parameter
    :param scan_times: Dictionary containing scan times
    :return: start and stop times for user scan in MJD in seconds
    """
    try:
        int_scan = int(user_scan)
    except ValueError:
        raise ValueError(f'{user_scan} is not a valid single scan number')
    if int_scan in scan_times["scans"]:
        start, stop = scan_times["times"][int_scan == scan_times["scans"]][0]
    else:
        raise ValueError(f'Selected scan {int_scan} is not present in the ms')
    return start, stop


def _pccor_parse_timerange(user_timerange, scan_times):
    """
    Parse user typed timerange parameter
    :param user_timerange: user typed time range parameter
    :param scan_times: Dictionary containing scan times
    :return: start and stop times in MJD in seconds
    """
    me = measures()
    split_user_range = user_timerange.split('~')
    if len(split_user_range) != 2:
        raise ValueError('timerange must contain one and only one <~> to separate start and finish times')

    qa = quanta()
    if '/' in split_user_range[0]:
        first_date = '/'.join(split_user_range[0].split('/')[0:3])
        start_str = split_user_range[0]
    else:
        first_scan_time = [scan_times['times'][0][0]]
        first_scan_time_ymd = qa.time(qa.quantity(v=first_scan_time, unitname='s'), form='ymd')[0]
        first_date = '/'.join(first_scan_time_ymd.split('/')[0:3])
        start_str = f'{first_date}/{split_user_range[0]}'

    try:
        start = me.epoch('UTC', start_str)['m0']['value']*day
    except KeyError:
        raise ValueError('Start time in timerange is invalid')

    if '/' in split_user_range[1]:
        stop_str = split_user_range[1]
    else:
        stop_str = f'{first_date}/{split_user_range[1]}'

    try:
        stop = me.epoch('UTC', stop_str)['m0']['value'] * day
    except KeyError:
        raise ValueError('Stop time in timerange is invalid')

    return start, stop


def _pccor_parse_solution_times_from_scan_and_timerange(user_scan, user_timerange, scan_times):
    """
    parse user's time selection parameters
    :param user_scan: User typed scan
    :param user_timerange: user typed timerange
    :param scan_times: Dictionary containing scan times
    :return: Dictionary with solution start and stop times in MJD in seconds
    """
    if user_scan == "none" and user_timerange == "none":
        raise ValueError('Scan and timerange cannot be both undefined')
    elif user_scan != "none" and user_timerange == "none":
        start, stop = _pccor_parse_scan(user_scan, scan_times)
    elif user_scan == "none" and user_timerange != "none":
        start, stop = _pccor_parse_timerange(user_timerange, scan_times)
    else:
        scan_start, scan_stop = _pccor_parse_scan(user_scan, scan_times)
        start, stop = _pccor_parse_timerange(user_timerange, scan_times)
        if stop < scan_start or start > scan_stop:
            raise ValueError('timerange is incompatible with scan times')

    duration = stop-start
    if duration > 180:
        casalog.post('WARNING: time range for solution might be too long')

    if stop < scan_times['times'][0, 0] or start > scan_times['times'][-1, -1]:
        raise ValueError('Timerange is outside observation times')

    sol_times = {
        'start': start,
        'stop': stop,
        'duration': duration
    }
    return sol_times


#########################################################
# Fetching data from MS and Cal table
#########################################################
def _pccor_parse_and_get_metadata(user_inp_par):
    """
    Call parsing functions and produce a execution metadata dictionary
    :param user_inp_par: Dictionary with user inputs
    :return: Parsed metadata dictionary
    """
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
    ant_list = _pccor_parse_antenna(user_inp_par['antenna'], ant_names)
    refant_id = _pccor_get_ant_id(user_inp_par['refant'], ant_names)
    if refant_id not in ant_list:
        raise RuntimeError('Reference antenna must be included in processing antennas in PCCOR')

    # SPW parsing
    spw_list = _pccor_parse_spw(user_inp_par['spw'], spw_ids)

    # Get scan times
    scan_times = _pccor_get_scan_times(msname)

    sol_times = _pccor_parse_solution_times_from_scan_and_timerange(user_inp_par['scan'], user_inp_par['timerange'],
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
        'solution_times': sol_times,
        'fallback_to_fringefit': user_inp_par['fallback_to_fringefit']
    }

    for i_spw in spw_list:
        freq_axis = freq_axes[:, i_spw]
        ref_freq = ref_frequencies[i_spw]
        chanbw = chan_width[0, i_spw]  # This assumes all channels are equal within an IF, reasonable?
        closest_chan = np.argmin(np.abs(freq_axis - ref_freq))
        ref_chan = closest_chan + (freq_axis[closest_chan] - ref_freq) / chanbw

        spw_key = _pccor_get_spw_key(i_spw)
        metadata_dict[spw_key] = {
            'frequency_axis': freq_axis,
            'reference_frequency': ref_freq,
            'reference_channel': ref_chan,
            'total_bandwidth': tot_bandwidth[i_spw],
            'channel_width': chanbw
        }
    return metadata_dict


def _pccor_get_pulse_cal_data(metadata):
    """
    Extract pulse cal data from the MS::PHASE_CAL table paying attention to missing data.
    :param metadata: Parsed metadata
    :return: Dictionary containing time resolved phases and 2 tone delays, average phase and delays at solution times
    as well as relevant tone metadata.
    """
    msname = metadata['msname']
    sol_times = metadata['solution_times']

    try:
        tb_obj.open(msname + '/PHASE_CAL')
        ant_id = tb_obj.getcol('ANTENNA_ID')
        spw_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
        pc_times = tb_obj.getcol('TIME')
        tone_freq = tb_obj.getcol('TONE_FREQUENCY')  # [n_pol, n_tone, n_row]
        phase_cal = tb_obj.getcol('PHASE_CAL')  # [n_pol, n_tone, n_row]
        cable_cal = tb_obj.getcol('CABLE_CAL')  # [n_row]
        tb_obj.close()
    except RuntimeError:
        msg = f'{msname} does not contain a PHASE_CAL subtable'
        raise RuntimeError(msg)

    n_pol = tone_freq.shape[0]
    n_tones = tone_freq.shape[1]
    pc_dict = {
        'n_pol': n_pol,
        'n_tones': n_tones
    }

    error = False

    for i_ant in metadata['ant_list']:
        ant_dict = {}
        ant_key = _pccor_get_ant_key(i_ant, metadata['antenna_names'])
        ant_selection = ant_id == i_ant
        is_refant = ant_key == metadata['refant_key']
        for i_spw in metadata['spw_list']:
            spw_key = _pccor_get_spw_key(i_spw)
            spw_selection = spw_id == i_spw
            full_selection = np.logical_and(spw_selection, ant_selection)

            n_data = np.sum(full_selection)
            if n_data == 0 and is_refant:
                msg = (f'No pulse cal data for {metadata["antenna_names"][i_ant]} antenna, spw {i_spw}, '
                       f'which is the reference antenna no solutions possible for this SPW')
                casalog.post(msg, 'SEVERE')
                error = True
                skip = True
                times = []
                phases = []
                these_tones = []
                delays = []
                complex_data = []

            elif n_data == 0 and not metadata['fallback_to_fringefit']:
                msg = (f'No pulse cal data for {metadata["antenna_names"][i_ant]} antenna, spw {i_spw}, no '
                       'solutions will be provided for this antenna and SPW')
                casalog.post(msg, 'WARN')

                times = []
                phases = []
                these_tones = []
                delays = []
                complex_data = []
                skip = True
            elif n_data == 0 and metadata['fallback_to_fringefit']:
                msg = (f'No pulse cal data for {metadata["antenna_names"][i_ant]} antenna, spw {i_spw}, using '
                       f'fringe fit solution as a backup')
                casalog.post(msg, 'WARN')

                # Copying first time stamp to provide a solution time
                times = np.full(1, pc_times[0])
                # Filling data with blank info
                complex_data = np.zeros((n_pol, n_tones, 1), dtype=complex)
                these_tones = np.ones((n_pol, n_tones, 1))
                these_tones[:, -1, 0] = 2
                skip = False
            else:
                times = pc_times[full_selection]
                complex_data = phase_cal[:, :, full_selection]
                these_tones = tone_freq[:, :, full_selection]
                skip = False

            # Compute average phase and delay during solution interval
            if skip:
                sol_delay = np.zeros(n_pol)
                sol_phases = np.zeros(n_pol)
            else:
                orig_phases = np.angle(complex_data)
                # phase unwrapping happens here, has to be done
                # independently for each antenna, polarization and
                # tone
                phases = np.full_like(orig_phases, 0)
                for i_pol in range(n_pol):
                    for i_tone in range(n_tones):
                        phases[i_pol, i_tone, :] = _pccor_unwrap_tone_phase(orig_phases[i_pol, i_tone, :])
                        
                # assumes largest and smallest frequency are last and
                # first tone respectively
                delta_phase = phases[:, -1, :] - phases[:, 0, :]
                delta_freq = these_tones[:, -1, :] - these_tones[:, 0, :]
                delays = delta_phase / delta_freq / twopi

                time_selection = np.logical_and(times >= sol_times['start'], times <= sol_times["stop"])
                n_sol_data = np.sum(time_selection)
                if n_sol_data == 0 and ant_key == metadata['refant_key']:
                    msg = (f'Missing pulse cal data during solution interval for reference antenna in spw '
                           f'{i_spw}')
                    casalog.post(msg, 'SEVERE')
                    error = True
                elif n_sol_data == 0 and not skip:
                    if not metadata['fallback_to_fringefit']:
                        msg = (f'No pulse data available for {metadata["antenna_names"][i_ant]} antenna, spw '
                               f'{i_spw}, during selected time range for fringe fit solution, no solutions will be '
                               f'provided for this antenna and SPW')
                        casalog.post(msg, 'WARN')
                        skip = True
                    else:
                        pass
                    sol_delay = np.zeros(n_pol)
                    sol_phases = np.zeros((n_pol, 1))
                else:
                    sol_delay = np.mean(delays[:, time_selection], axis=1)
                    sol_phases = np.angle(np.mean(complex_data[:, :, time_selection], axis=2))

            ant_dict[spw_key] = {
                'skip': skip,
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

    if error:
        msg = (f'Missing pulse cal data for the reference antenna ({metadata["refant_key"].split("_")[1]}) '
               f'nothing to do.')
        raise RuntimeError(msg)
    return pc_dict


def _pccor_get_delay_and_phase_from_ff_table(ff_table, metadata, pc_data):
    """
    Get delay and phase solutions from a fringe fit cal table.
    :param ff_table: Fringe fit cal table
    :param metadata: Parsed metadata
    :param pc_data: Dictionary containing pulse cal data
    :return: Dictionary containing fringe fit phase and delay solutions
    """
    sol_times = metadata['solution_times']
    tb_obj.open(ff_table)
    ant1 = tb_obj.getcol('ANTENNA1')
    ant2 = tb_obj.getcol('ANTENNA2')  # should be =refant
    times = tb_obj.getcol('TIME')
    spw_id = tb_obj.getcol('SPECTRAL_WINDOW_ID')
    ff_solution = tb_obj.getcol('FPARAM')
    keyword_names = tb_obj.keywordnames()
    if caltable_version_keyword in keyword_names:
        caltable_version = tb_obj.getkeyword(caltable_version_keyword)
    else:
        caltable_version = "1.0"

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
    if np.sum(valid_times) <= 0:
        raise RuntimeError('Fringe fit solutions not available for specified times')

    # Delay in Fringe fit table might be in nanosec depending on cal table version
    if caltable_version == "2.0":
        delay_scaling_factor = 1.0
    elif caltable_version == "1.0":
        delay_scaling_factor = 1e-9
    else:
        raise RuntimeError(f'Unsupported fringefit caltable version: {caltable_version}')

    ff_data = {}
    for i_ant in metadata['ant_list']:
        ant_key = _pccor_get_ant_key(i_ant, ant_names)
        ant_dict = {}
        for i_spw in metadata['spw_list']:
            spw_key = _pccor_get_spw_key(i_spw)
            if pc_data[ant_key][spw_key]['skip']:
                continue
            selection = np.logical_and(ant1 == i_ant, spw_id == i_spw)
            selected_time = times[selection]
            this_solution = ff_solution[:, 0, selection]
            if selected_time.shape[0] != 1:
                raise Exception('Expected a single fringe fit solution for the time interval')

            ff_delay = delay_scaling_factor * this_solution[1::4, 0]
            ff_phase = this_solution[0::4, 0]

            ant_dict[spw_key] = {
                'frequency': freqs[i_spw],  # scalar
                'time': selected_time,  # [n_time]
                'phase': ff_phase,  # [n_pol]
                'delay': ff_delay,  # [n_pol]
            }

        ff_data[ant_key] = ant_dict

    return ff_data


def _pccor_get_scan_and_field_for_time(time_value, ms_scan_times):
    """
    Get scan and field id for a given time value
    :param time_value: MJD time in seconds.
    :param ms_scan_times: Dictionnary with the scans, associated time ranges and field Ids.
    :return: Scan number and Field_id for time.
    """
    sel = time_value >= ms_scan_times['times'][:, 0]
    if np.sum(sel) > 0:
        return ms_scan_times['scans'][sel][-1], ms_scan_times['fields'][sel][-1]
    else:
        return np.nan, np.nan


def _pccor_get_scan_times(msname):
    """
    Goes through the MS building a list of time ranges and field Ids for all scans
    :param msname: name of the MS.
    :return: Dictionnary with the scans, associated time ranges and field Ids.
    """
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


#########################################################
# Actual computations
#########################################################
def _pccor_execute_casa_fringefit(metadata, pc_data):
    """
    Execute CASA's fringe fit to produce a fringe fit cal table with solutions for the selected timerange
    :param metadata: Parsed metadata
    :param pc_data: Dictionary containing pulse cal data
    :return: Dictionnary containing the Fringe fit solutions extracted from the fringe fit cal table.
    """
    def _adapt_parameter_for_fringefit_call(parameter):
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
        _adapt_parameter_for_fringefit_call(user_inp['timerange']),  # timerange
        '',  # uvrange
        '',  # antenna
        _adapt_parameter_for_fringefit_call(user_inp['scan']),  # scan
        '',  # observation
        '',  # msselect
        'inf',  # solint
        '',  # combine
        _adapt_parameter_for_fringefit_call(user_inp['refant']),  # refant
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
    casalog.origin('pccor')
    return _pccor_get_delay_and_phase_from_ff_table(ff_tbl_name, metadata, pc_data)


def _pccor_align_all_pc_delays_to_ff_solution(metadata, pc_data, ff_data, cablecal_correction):
    """
    Call the function for aligning pulse cal derived phase and delays for all antennas and SPWs
    :param metadata: Parse metadata
    :param pc_data: pulse cal data dict with all antennas and spws
    :param ff_data: Extracted fringe fit solutions dict with all antennas and spws
    :param cablecal_correction: Apply cable cal delay to solution
    :return: Dictionary containing solution for all antennas and spws
    """
    exit_dict = {}
    refant_key = metadata['refant_key']
    for i_ant in metadata['ant_list']:
        ant_key = _pccor_get_ant_key(i_ant, metadata['antenna_names'])
        ant_dict = {}
        # lowest_freq_tone = pc_data[ant_key][get_spw_key(np.min(metadata['spw_list']))]['tone'][:, 0, :]
        for i_spw in metadata['spw_list']:
            spw_key = _pccor_get_spw_key(i_spw)
            if not pc_data[ant_key][spw_key]['skip'] and not pc_data[refant_key][spw_key]['skip']:
                ant_dict[spw_key] = _pccor_align_one_ant_spw_to_ff_selection(pc_data[ant_key][spw_key],
                                                                             ff_data[ant_key][spw_key],
                                                                             metadata['scan_times'],
                                                                             pc_data[refant_key][spw_key],
                                                                             cablecal_correction)
        exit_dict[ant_key] = ant_dict
    return exit_dict


def _pccor_align_one_ant_spw_to_ff_selection(pc_data, ff_data, scan_times, refant_pc_data,
                                             cablecal_correction):
    """
    Align the phase and delays derived from the pulse cal table to a reference fringe solution taking into account the
    refant phases and delays for a single antenna and SPW
    :param pc_data: Extracted pulse cal data dict for this antenna and spw
    :param ff_data: Extracted fringe fit solutions dict for this antenna and spw
    :param scan_times: Scan times to determine to which scan and fields solutions belong
    :param refant_pc_data: Reference antenna pulse cal data
    :param cablecal_correction: Apply cable cal delay to solution
    :return: Dictionary containing solution for this antenna and SPW.
    """

    # This means pc_data is missing, hence we need to make the change to the times so that they reflect the time of the
    # fringefit solution which will be the actual solution

    if pc_data['time'].shape == tuple([1]) and pc_data['delay'][0, 0] == 0:
        times = ff_data['time']
        final_delay = np.zeros_like(pc_data['delay'])
        final_phase = np.zeros_like(pc_data['delay'])
        for i_pol in range(2):
            final_delay[i_pol, 0] = ff_data['delay'][i_pol]
            final_phase[i_pol, 0] = ff_data['phase'][i_pol]

    else:
        times = pc_data['time']
        final_delay = (pc_data['delay'] + ff_data['delay'][:, np.newaxis] -
                       (pc_data['solution_delay'][:, np.newaxis] - refant_pc_data['solution_delay'][:, np.newaxis]))
        if cablecal_correction:
            addel = pc_data['cable_cal']
        else:
            addel = 0
        final_delay += addel

        final_phase = (ff_data['phase'][:, np.newaxis] + pc_data['phase'][:, 0, :] -
                       pc_data['solution_phase'][:, 0, np.newaxis])

    final_phase = _pccor_phase_wrapping(final_phase)

    # Scans and field Ids need to be properly filled
    scans = np.zeros_like(times)
    field_id = np.zeros_like(times)
    for i_time, atime in enumerate(times):
        scans[i_time], field_id[i_time] = _pccor_get_scan_and_field_for_time(atime, scan_times)

    out_dict = {
        'time': times,  # [n_time]
        'scan': scans,  # [n_time]
        'field_id': field_id,  # [n_time]
        'phase': final_phase,  # [n_pol, n_time]
        'delay': final_delay,  # [n_pol, n_time]
        'ff_phase': _pccor_phase_wrapping(ff_data['phase']),  # [n_pol]
        'ff_delay': ff_data['delay'],  # [n_pol]
        'pc_mean_phase': pc_data['solution_phase'],  # [n_pol, n_tone]
        'pc_mean_delay': pc_data['solution_delay'],  # [n_pol]
        'pc_refant_phase': refant_pc_data['solution_phase'],  # [n_pol, n_tone]
        'pc_refant_delay': refant_pc_data['solution_delay'],  # [n_pol]
    }
    return out_dict


def _pccor_create_pccor_caltable(metadata, output_dict, cal_table_name):
    """
    Take solutions from a dictionary and save them to a fringe fit like cal table
    :param metadata: Parsed metadata
    :param output_dict: Output dictionary with all the pccor solutions
    :param cal_table_name: Name of the call to put the pccor solutions
    :return: None
    """
    cb = calibrater()
    cb.open(metadata['msname'], False, False, False)
    cb.createcaltable(cal_table_name, 'Float', 'Fringe Jones', True)
    cb.close()

    key_list = ['time', 'delay', 'phase', 'scan', 'field_id', 'antenna', 'spw_id']
    unordered_dict = {}
    for key in key_list:
        unordered_dict[key] = []

    for i_ant in metadata['ant_list']:
        ant_key = _pccor_get_ant_key(i_ant, metadata['antenna_names'])
        for i_spw in metadata['spw_list']:
            spw_key = _pccor_get_spw_key(i_spw)
            try:
                out_data = output_dict[ant_key][spw_key]
                for key in key_list:
                    if key == 'antenna':
                        unordered_dict[key].append(np.full_like(out_data['time'], i_ant, dtype=int))
                    elif key == 'spw_id':
                        unordered_dict[key].append(np.full_like(out_data['time'], i_spw, dtype=int))
                    else:
                        unordered_dict[key].append(out_data[key])
            except KeyError:  # No data for antenna and spw combination
                pass

    for key in key_list:
        if unordered_dict[key][0].ndim == 2:
            unordered_dict[key] = np.concatenate(unordered_dict[key], axis=1)
        else:
            unordered_dict[key] = np.concatenate(unordered_dict[key])

    sorted_order = np.lexsort((unordered_dict['antenna'], unordered_dict['spw_id'], unordered_dict['time']))
    sorted_dict = {}
    for key, item in unordered_dict.items():
        if item.ndim == 2:
            sorted_dict[key] = item[:, sorted_order]
        else:
            sorted_dict[key] = item[sorted_order]

    valid_solutions = np.isfinite(sorted_dict['scan'])
    for key, item in sorted_dict.items():
        if item.ndim == 2:
            sorted_dict[key] = item[:, valid_solutions]
        else:
            sorted_dict[key] = item[valid_solutions]

    refant_id = metadata['refant_id']
    n_pol = 2
    n_times = sorted_dict['time'].shape[0]

    fparam = np.zeros((8, 1, n_times))
    for i_pol in range(n_pol):
        fparam[4 * i_pol, 0, :] = sorted_dict['phase'][i_pol, :]
        fparam[4 * i_pol + 1, 0, :] = sorted_dict['delay'][i_pol, :]

    snr = np.full_like(fparam, 999.0)
    weight = np.ones_like(fparam)
    flags = np.zeros_like(fparam)

    tb_obj.open(cal_table_name, nomodify=False)
    tb_obj.putkeyword(caltable_version_keyword, "2.0")
    tb_obj.addrows(n_times)
    tb_obj.putcol('TIME', sorted_dict['time'])
    tb_obj.putcol('SPECTRAL_WINDOW_ID', sorted_dict['spw_id'])
    tb_obj.putcol('ANTENNA1', sorted_dict['antenna'])
    tb_obj.putcol('ANTENNA2', [refant_id] * n_times)
    tb_obj.putcol('FIELD_ID', sorted_dict['field_id'])
    tb_obj.putcol('OBSERVATION_ID', [0] * n_times)
    tb_obj.putcol('SCAN_NUMBER', sorted_dict['scan'])
    tb_obj.putcol('SNR', snr)
    tb_obj.putcol('WEIGHT', weight)
    tb_obj.putcol('FLAG', flags)
    tb_obj.putcol('FPARAM', fparam)
    tb_obj.close()


#########################################################
# Main routine
#########################################################
def pccor(vis, pccor_caltable, refant, timerange, scan, spw, antenna, cablecal_correction, ff_table):
    """
    Produce time resolved Pulse Cal CORrections (pccor) for phase and delay for VLBA data, at least one between
    timerange and scan must be defined.
    :param vis: MS name
    :param pccor_caltable: Output fringe fit like cal table
    :param refant: Reference antenna to be used
    :param timerange: Time range over which to compute fringe fit solution
    :param scan: Scan over which to compute fringe fit solution
    :param spw: Select spectral windows for which to compute pccor solutions
    :param antenna: Select antenns for which to compute pccor solutions
    :param cablecal_correction: Apply cable cal corrections?
    :param ff_table: (Option for experts) Use a precomputed fringe fit solution
    :return: Output dictionary containing the fringe fit solutions
    """
    casalog.origin('pccor')
    fallback_to_fringefit = True
    metadata = _pccor_parse_and_get_metadata(locals())
    pc_data = _pccor_get_pulse_cal_data(metadata)

    if ff_table == 'none':
        # This is the route to execute the local rough fringe fit
        # ff_data = estimate_phase_and_delays_from_visibilities(metadata)
        ff_data = _pccor_execute_casa_fringefit(metadata, pc_data)
    else:
        ff_data = _pccor_get_delay_and_phase_from_ff_table(ff_table, metadata, pc_data)

    output_dict = _pccor_align_all_pc_delays_to_ff_solution(metadata, pc_data, ff_data, cablecal_correction)

    _pccor_create_pccor_caltable(metadata, output_dict, pccor_caltable)
    return output_dict
