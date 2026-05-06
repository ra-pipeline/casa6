import numpy as np
from scipy.optimize import least_squares

from astropy.time import Time
from astropy import units as u
from astropy.coordinates import SkyCoord, EarthLocation, AltAz

from casatools import msmetadata, quanta, calibrater
from casatools import table as casa_table
from casatasks import casalog

_qa = quanta()
oneday = 86400
pol_str = np.array(
    ["0", "I", "Q", "U", "V", "RR", "RL", "LR", "LL", "XX", "XY", "YX", "YY"]
)


#########################################################
# CASA table IO
#########################################################
def _pull_columns_from_casa_table(path_to_table, columns):
    output = {}
    mytb = casa_table()
    mytb.open(path_to_table)
    for column in columns:
        output[column] = mytb.getcol(column)
    return output


def _build_antenna_info_dict(vis):
    raw_ant_info = _pull_columns_from_casa_table(
        f"{vis}::ANTENNA", ["NAME", "POSITION"]
    )

    ant_name = raw_ant_info["NAME"]
    ant_dict = {}
    for ant_id, name in enumerate(ant_name):
        this_ant = {
            "id": ant_id,
            "name": name,
            "position": raw_ant_info["POSITION"][:, ant_id],
        }
        ant_dict[ant_id] = this_ant
    return ant_dict


def _build_field_info_dict(vis):
    raw_field_info = _pull_columns_from_casa_table(
        f"{vis}::FIELD", ["PHASE_DIR", "NAME"]
    )
    field_name = raw_field_info["NAME"]
    field_dict = {}
    for field_id, name in enumerate(field_name):
        this_field = {
            "id": field_id,
            "name": name,
            "phase_dir": raw_field_info["PHASE_DIR"][:, 0, field_id],
        }
        field_dict[field_id] = this_field
    return field_dict


def _get_polarization_info(vis):
    corr_codes = _pull_columns_from_casa_table(f"{vis}::POLARIZATION", ["CORR_TYPE"])
    corr_str = pol_str[corr_codes]

    if corr_str[0] == "RR" and corr_str[-1] == "LL":
        pol_axis = np.array(["R", "L"])
    elif corr_str[0] == "LL" and corr_str[-1] == "RR":
        pol_axis = np.array(["L", "R"])
    elif corr_str[0] == "XX" and corr_str[-1] == "YY":
        pol_axis = np.array(["X", "Y"])
    elif corr_str[0] == "YY" and corr_str[-1] == "XX":
        pol_axis = np.array(["Y", "X"])
    else:
        raise ValueError(f"Unrecognized correlation types: {corr_str}")
    return pol_axis


def _build_mbd_data_dict(mbd_table, ant_dict):
    raw_mbd_info = _pull_columns_from_casa_table(
        mbd_table, ["TIME", "FPARAM", "FIELD_ID", "FLAG", "ANTENNA1", "ANTENNA2"]
    )
    ant_1 = raw_mbd_info["ANTENNA1"]

    mbd_data_dict = {}
    for ant_id, ant_info in ant_dict.items():
        ant_sel = ant_1 == ant_id
        this_time = raw_mbd_info["TIME"][ant_sel]
        this_field_id = raw_mbd_info["FIELD_ID"][ant_sel]
        this_refant = raw_mbd_info["ANTENNA2"][ant_sel]
        this_mbd = raw_mbd_info["FPARAM"][0::4, 0, ant_sel]
        this_flag = raw_mbd_info["FLAG"][0::4, 0, ant_sel]

        this_ant_mbd = {
            "ant_info": ant_info,
            "time": this_time / oneday,
            "field_id": this_field_id,
            "refant": this_refant,
            "delay": this_mbd,
            "flag": this_flag,
        }
        mbd_data_dict[ant_id] = this_ant_mbd

    return mbd_data_dict


#########################################################
# Data transformation
#########################################################
def _match_delays_to_elevation(mbd_data_dict, field_dict):
    for ant_id, ant_mbd_info in mbd_data_dict.items():
        # pull info out
        ant_info = ant_mbd_info["ant_info"]
        ant_pos = ant_info["position"]
        field_ids = ant_mbd_info["field_id"]
        n_values = field_ids.shape[0]
        ra_dec = np.zeros((2, n_values))
        for i_field, field_id in enumerate(field_ids):
            ra_dec[:, i_field] = field_dict[field_id]["phase_dir"]

        # Create appropriate Astropy objects
        ap_times = Time(ant_mbd_info["time"], format="mjd")
        ant_location = EarthLocation.from_geocentric(*ant_pos, unit="m")
        phase_centers = SkyCoord(
            ra_dec[0, :] * u.rad, ra_dec[1, :] * u.rad, frame="fk5"
        )
        altaz = phase_centers.transform_to(
            AltAz(obstime=ap_times, location=ant_location)
        )

        # Add pointing info back to mbd_data_dict
        ant_mbd_info["fk5_radec"] = ra_dec
        ant_mbd_info["azimuth"] = altaz.az.rad
        ant_mbd_info["elevation"] = altaz.alt.rad

    return mbd_data_dict


def _build_linalg_solving_matrix(
    full_mbd_data_dict, clock_poly_order, atmos_poly_order, pol_selection
):
    n_ant = len(full_mbd_data_dict.keys())
    line_len = (atmos_poly_order + 1) * n_ant + (clock_poly_order + 1) * (n_ant - 1)

    # First pass to get some basic info
    for ant_id, ant_mbd in full_mbd_data_dict.items():
        pass


#########################################################
# Helper functions
#########################################################
def _antenna_parameter_slices(
    antennas, clock_poly_order, atmos_poly_order, ncorr=2, force_clock_corr_offset=True
):
    """
    Slices to map antenna parameters to the vector of zenith delay solutions.
    """

    cpi = [clock_poly_order + 1, 1 if force_clock_corr_offset else clock_poly_order + 1]
    api = atmos_poly_order + 1
    slices = {}
    for i, ant in enumerate(antennas):
        slices[ant] = {}
        ant_start = i * (np.sum(cpi) + api)
        for nc in range(ncorr):
            clock_start = ant_start + cpi[0] * nc
            clock_stop = clock_start + cpi[nc]
            slices[ant][f"clock{nc}"] = slice(clock_start, clock_stop)
        slices[ant]["atmos"] = slice(clock_stop, clock_stop + api)

    return slices


def _make_mbd_cost_key(ant, refant, corr):
    """
    Unique label for each combination of antenna1, antenna2 and correlation.
    """

    return rf"{ant}r{refant}c{corr}"


def _compute_el(vis, times, fields):
    """
    Compute antenna/station elevation as a function of time.

    :param vis: Name of the input visibility file.
    :param times: Array of times, in s, at which the multi band delays where observed.
    :param fields: Array of field names used to compute multi band delays.
    """

    mytb = casa_table()

    # Extract field directions and names.
    mytb.open(f"{vis}/FIELD")
    field_phase = mytb.getcol("PHASE_DIR")
    field_name = mytb.getcol("NAME")
    mytb.close()

    # Extract antenna/station names and locations.
    mytb.open(f"{vis}/ANTENNA")
    antenna_position = mytb.getcol("POSITION")
    antenna_name = mytb.getcol("NAME")
    mytb.close()

    # Clean up.
    mytb = None

    # Create astropy SkyCoord and EarthLocation objects
    # to compute elevations.
    sources = {}
    for fn, fp in zip(field_name, field_phase.T[:, 0]):
        sources[fn] = SkyCoord(fp[0] * u.rad, fp[1] * u.rad, frame="fk5")

    stations = {}
    for an, ap in zip(antenna_name, antenna_position.T):
        stations[an] = EarthLocation.from_geocentric(*ap, unit="m")

    # Make vector of station elevation for each solution.
    el = np.zeros((len(times), len(stations)), dtype=float)

    for i, field in enumerate(fields):
        mask = fields == field
        source_name = field_name[field]
        time = Time(times[mask] / 24.0 / 3600.0, format="mjd")
        source = sources[source_name]
        for j, s in enumerate(stations):
            altaz = source.transform_to(AltAz(obstime=time, location=stations[s]))
            el[mask, j] = altaz.alt.rad

    return el


def _prepare_data(vis, caltable, antennas=None, ncorr=2):
    """
    Extracts and formats the data required to find zenith delays.
    """

    mytb = casa_table()

    mytb.open(caltable)
    mbd_data = mytb.getcol("FPARAM")
    mbd_time = mytb.getcol("TIME")
    mbd_field = mytb.getcol("FIELD_ID")
    mbd_flag = mytb.getcol("FLAG")
    mbd_ant1 = mytb.getcol("ANTENNA1")
    mbd_ant2 = mytb.getcol("ANTENNA2")
    mytb.close()

    print(mbd_data.shape)
    # Clean up.
    del mytb

    # The current implementation of the fringefit caltable
    # contains (March 26, 2026, from George M.):
    # Each cell in the FPARAM column contains 8 values:
    # [phase0, delay0, rate0, dispdelay0,
    #  phase1, delay1, rate1, dispdelay1]
    # where 0 and 1 refer to 0th and 1st polarizations.
    # The phase is in radians, delay in nsec, rate in s/s (unitless),
    # dispdelay in uHz (I think).

    # Columns with multi band delay solutions.
    mbd_cols = [1, 5][:ncorr]

    el = _compute_el(vis, mbd_time, mbd_field)
    print(el)

    # Organize data into dictionaries.
    mbd = {}
    refants = {}
    time = {}
    flag = {}
    ndata = {}
    elevation = {}
    elevation_ref = {}

    # This needs to be handled properly.
    # E.g., if the user provides antenna names or antenna ids.
    if antennas is None:
        antennas = list(set(mbd_ant1))

    print(antennas)

    for i, ant in enumerate(antennas):
        mask = mbd_ant1 == ant
        refants[ant] = list(set(mbd_ant2[mask]))
        for refant in refants[ant]:
            refmask = mask & (mbd_ant2 == refant)
            for c, col in enumerate(mbd_cols):
                lbl = _make_mbd_cost_key(ant, refant, c)
                flags = mbd_flag[col, 0, refmask]
                # Avoid all flagged.
                if np.all(flags):
                    continue
                mbd[lbl] = mbd_data[col, 0, refmask][~flags]
                flag[lbl] = flags
                time[lbl] = mbd_time[refmask][~flags]
                ndata[lbl] = len(mbd[lbl])
                elevation[lbl] = el[refmask, i][~flags]
                elevation_ref[lbl] = el[refmask, refant][~flags]

    _antennas = list(
        set([int(k[: k.index("r")]) for k in mbd.keys()]).union(set(mbd_ant2))
    )

    output = {
        "antenna": _antennas,
        "mbd": mbd,
        "time": time,
        "flag": flag,
        "elevation": elevation,
        "elevation_ref": elevation_ref,
        "ndata": ndata,
        "refants": refants,
    }

    return output


def _get_start_time(vis):
    """
    Returns the observation start time in s.
    """

    msmd = msmetadata()
    msmd.open(vis)
    time = msmd.timerangeforobs(0)
    msmd.close()
    msmd = None

    return _qa.convert(time["begin"]["m0"], "s")["value"]


def _parse_slices(x, parm_slices, time0, ncorr=2, force_clock_corr_offset=True):
    """
    Put the least squares solutions into a dictionary.
    """
    nant = len(parm_slices)
    table = {
        "Antenna": np.array(list(parm_slices.keys())),
        "Time": np.array([time0] * nant),
        "Clock00": np.zeros(nant, dtype=float),
        "Clock01": np.zeros(nant, dtype=float),
        "Clock02": np.zeros(nant, dtype=float),
        "Clock10": np.zeros(nant, dtype=float),
        "Clock11": np.zeros(nant, dtype=float),
        "Clock12": np.zeros(nant, dtype=float),
        "Atmos0": np.zeros(nant, dtype=float),
        "Atmos1": np.zeros(nant, dtype=float),
        "Atmos2": np.zeros(nant, dtype=float),
    }
    for i, v in enumerate(parm_slices.values()):
        atmos_coeffs = x[v["atmos"]]
        for j, vv in enumerate(atmos_coeffs):
            table[f"Atmos{j}"][i] = vv
        for c in range(ncorr):
            if force_clock_corr_offset:
                clock_coeffs = x[v["clock0"]]
                clock_coeffs[0] += x[v["clock1"]][0]
            else:
                clock_coeffs = x[v[f"clock{c}"]]
            for j, vv in enumerate(clock_coeffs):
                table[f"Clock{c}{j}"][i] = vv

    # Sort.
    p = np.argsort(table["Antenna"])
    for k, v in table.items():
        table[k] = v[p]

    return table


def _create_output_caltable(vis, caltable, solution):
    """
    Create a calibration table with the results from the zenith delay calibration.
    """

    cb = calibrater()
    cb.open(vis, False, False, False)
    cb.createcaltable(caltable, "Float", "K Jones", True)
    cb.close()
    cb = None

    # There's one solution, fparams, per antenna.
    n_ant = len(solution["Antenna"])

    fparam = np.empty((9, 1, n_ant), dtype=float)
    # Clock0, Clock1, Atmos, all with ns in tne numerator
    # since fringefit produces delays in ns.
    # Clock01/Clock11/Atmos1 : ns/s
    # Clock02/Clock12/Atmos2 : ns/s/s

    colnames = [
        "Clock00",
        "Clock01",
        "Clock02",
        "Clock10",
        "Clock11",
        "Clock12",
        "Atmos0",
        "Atmos1",
        "Atmos2",
    ]
    for r, k in enumerate(colnames):
        fparam[r, 0, :] = solution[k]

    tb_obj = casa_table()
    tb_obj.open(caltable, nomodify=False)
    tb_obj.addrows(n_ant)
    tb_obj.putcol("TIME", solution["Time"])
    tb_obj.putcol("FPARAM", fparam)
    tb_obj.putcol("ANTENNA1", solution["Antenna"])
    tb_obj.putcol("SPECTRAL_WINDOW_ID", [0] * n_ant)
    tb_obj.putcol("OBSERVATION_ID", [0] * n_ant)
    tb_obj.putcol("SNR", np.full_like(fparam, 999.0))
    tb_obj.putcol("WEIGHT", np.ones_like(fparam))
    tb_obj.putcol("FLAG", np.zeros_like(fparam))
    tb_obj.close()
    tb_obj = None


#########################################################
# Model functions
#########################################################


def _multi_band_delay(time, clock_coeffs, atm_coeffs, elevation, time0):
    """
    Model describing the multi band delay.
    """

    return _clock(time - time0, clock_coeffs) + _atmo(
        time - time0, atm_coeffs, elevation
    )


def _clock(time, coeffs):
    """
    Polynomial describing the clock delay as a function of time.
    """
    p = np.polynomial.Polynomial(coeffs)
    return p(time)


def _atmo(time, coeffs, elevation):
    """
    Polynomial describing the atmospheric delay as a function of time.

    Parameters
    ----------
    time : array
        Array of times, relative to the start of the observation in MJD.
    coeffs : array
        Coefficients for the polynomial describing the time dependence.
        Must be provided in the order expected by `numpy.polynomial.Polynomial`.
    elevation : array
        Antenna elevations in radians.
    """
    p = np.polynomial.Polynomial(coeffs)
    return p(time) / np.sin(elevation)


def _mbd_cost(
    fit_pars,
    ants,
    mbd,
    time,
    elevation,
    elevation_ref,
    clock_poly_order,
    atmos_poly_order,
    ndata,
    ref_ants,
    pars_map,
    time0,
    clock_ref=False,
    ncorr=2,
    force_clock_corr_offset=True,
):
    """
    Cost function for the multi band delay.

    .. math::

        MBD=clock-atmos*airmass

    Parameters
    ----------
    fit_pars : array
        Vector of best fit parameters.
        For each antenna, the first `clock_poly_order+1` items are the coefficients
        of the polynomial model used to describe the clock offset as a function of time, and the
        following `atm_poly_order+1` items are the coefficients of the polynomial used to describe
        the atmosphere as a function of time.
    ants : list
        Antennas to select.
    mbd : array
        Multi-band delay values.
    time : array
        Time, in MJD.
    elevation : array
        Elevation, in radians.
    clock_poly_order : int
        Degree of the polynomial used to describe the clock offset as a function of time.
    atmos_poly_order : int
        Degree of the polynomial used to describe the zenith delay as a function of time.
    ndata : dict
        Number of data points per antenna1&antenna2 pair.
    ref_ants : dict
        Reference antennas for each antenna.
    pars_map : dict
        Dictionary mapping entries in `fit_pars` to antenna parameters.
    time0 : float
        Reference time for the solutions. Usually, the start of the observation in s.
    clock_ref : bool
        Fit a clock term for the reference antenna.
    ncorr : int
        Number of correlation products.
    force_clock_corr_offset : bool
        Force the clock term for correlation 1 to be the same as that for correlation 0 with an offset.
    """

    # Residual value.
    res = np.zeros(np.sum(list(ndata.values())), dtype=float)

    s = 0
    for i, ant in enumerate(ants):
        atmos_coeffs = fit_pars[pars_map[ant]["atmos"]]
        for c in range(ncorr):
            this_clock = f"clock{c}"
            if not force_clock_corr_offset:
                clock_coeffs = fit_pars[pars_map[ant][this_clock]]
            else:
                clock_coeffs = fit_pars[pars_map[ant]["clock0"]]
                clock_coeffs[0] += fit_pars[pars_map[ant][this_clock]][0]
            # Turn off clock fitting.
            if clock_poly_order == -1:
                clock_coeffs = [0]

            for refant in ref_ants[ant]:
                lbl = _make_mbd_cost_key(ant, refant, c)

                # If there's no entry for this ant1,ant2,corr combination,
                # then there's no data for it.
                if lbl not in ndata.keys():
                    continue

                mbd_i = _multi_band_delay(
                    time[lbl], clock_coeffs, atmos_coeffs, elevation[lbl], time0
                )

                if clock_ref:
                    clock_coeffs_ref = fit_pars[pars_map[refant][this_clock]]
                else:
                    clock_coeffs_ref = [0]
                atmos_coeffs_ref = fit_pars[pars_map[refant]["atmos"]]
                mbd_j = _multi_band_delay(
                    time[lbl],
                    clock_coeffs_ref,
                    atmos_coeffs_ref,
                    elevation_ref[lbl],
                    time0,
                )

                mbd_ij = mbd_i - mbd_j
                res_ij = mbd_ij - mbd[lbl]
                res[s : s + ndata[lbl]] = res_ij
                s += ndata[lbl]

    return res


def _print_dict_types(le_dict, ident=0, ident_size=3, label=None):
    spc = " "
    if label is not None:
        print(f"Contents in {label}:")
    for key, value in le_dict.items():
        line = f"{ident*ident_size*spc}{str(key):15s} => {type(value).__name__}"
        if isinstance(value, dict):
            print(f"{line} [{len(value.keys())}]:")
            _print_dict_types(value, ident + 1)
        elif isinstance(value, (list, tuple)):
            if len(value) > 1:
                print(f"{line}: [{len(value)}] = [{value[0]}...{value[-1]}]")
            elif len(value) == 1:
                print(f"{line}= [{value[0]}]")
            else:
                print(f"{line}= []")
        elif isinstance(value, np.ndarray):
            print(f"{line}: {value.shape}")
        else:
            print(f"{line} = {value}")


#########################################################
# Main routine
#########################################################
def zenithdelaycal(
    vis: str,
    caltable: str,
    refant: str,
    mbdtable: str,
    timerange: str,
    antenna: str,
    scan: str,
    spw: str,
    polarization_selection: str,
    clock_poly_order: int,
    atmos_poly_order: int,
    fitting_loss: str,
    f_scale: float,
    max_nfev: int,
):
    """
    Zenith delay and clock error calibration.

    :param vis: Name of input visibility file.
    :param caltable: Name of output calibration table.
    :param mbdtable: Calibration table with multi band delay solutions. If none is provided
    it will use fringefit to produce one.
    :param clock_poly_order: Degree of the polynomial used to describe the time dependency of the clock. -1 turns off the clock fitting.
    :param atmos_poly_order: Degree of the polynomial used to describe the time dependency of the zenith delay.
    :param loss: Loss function used by the least squares solver. See `scipy.optimize_least_squares` for details and possible options.
    :param f_scale: Damping factor. See `scipy.optimize_least_squares` for details.
    :param max_nfev: Maximum number of function evaluations. See `scipy.optimize_least_squares` for details.
    :param ncorr: Number of correlations.
    :param force_clock_corr_offset: Force the clock term of correlation 1 to be the same as for correlation 0 with an offset.

    :return: Output dictionary containing polynomial coefficients for
    zenith delay and clock error as a function of time.
    """
    ncorr = 2
    force_clock_corr_offset = True
    casalog.origin("zenithdelaycal")

    #    if mbdtable is None:
    #        fringefit()

    ant_dict = _build_antenna_info_dict(vis)
    field_dict = _build_field_info_dict(vis)
    mbd_data_dict = _build_mbd_data_dict(mbdtable, ant_dict)
    pol_axis = _get_polarization_info(vis)

    full_mbd_data_dict = _match_delays_to_elevation(mbd_data_dict, field_dict)

    # mbd_data = _prepare_data(vis, mbdtable, antennas=antenna, ncorr=ncorr)
    #
    # _print_dict_types(mbd_data)

    # time0 = _get_start_time(vis)
    #
    # parm_slices = _antenna_parameter_slices(
    #     mbd_data["antenna"],
    #     clock_poly_order,
    #     atmos_poly_order,
    #     ncorr=ncorr,
    #     force_clock_corr_offset=force_clock_corr_offset,
    # )
    #
    # # Starting point for the least squares solution.
    # x0_template = [1e-9, 1e-13, 1e-15]
    # if not force_clock_corr_offset:
    #     x0 = (
    #         x0_template[: clock_poly_order + 1] * ncorr
    #         + x0_template[: atmos_poly_order + 1]
    #     ) * len(mbd_data["antenna"])
    # else:
    #     x0 = (
    #         x0_template[: clock_poly_order + 1]
    #         + (ncorr - 1) * [0]
    #         + x0_template[: atmos_poly_order + 1]
    #     ) * len(mbd_data["antenna"])
    #
    # args = (
    #     mbd_data["antenna"],
    #     mbd_data["mbd"],
    #     mbd_data["time"],
    #     mbd_data["elevation"],
    #     mbd_data["elevation_ref"],
    #     clock_poly_order,
    #     atmos_poly_order,
    #     mbd_data["ndata"],
    #     mbd_data["refants"],
    #     parm_slices,
    #     time0,
    # )
    # kwargs = {
    #     "ncorr": ncorr,
    #     "force_clock_corr_offset": force_clock_corr_offset,
    # }
    #
    # # Find solutions using least squares.
    # res = least_squares(
    #     _mbd_cost,
    #     x0,
    #     args=args,
    #     kwargs=kwargs,
    #     loss=fitting_loss,
    #     f_scale=f_scale,
    #     max_nfev=max_nfev,
    # )
    #
    # output_dict = {
    #     "solution": _parse_slices(
    #         res.x,
    #         parm_slices,
    #         time0,
    #         ncorr=ncorr,
    #         force_clock_corr_offset=force_clock_corr_offset,
    #     ),
    #     "least_squares_return": res,
    # }
    #
    # _create_output_caltable(vis, caltable, output_dict["solution"])
    output_dict = {}
    return output_dict
