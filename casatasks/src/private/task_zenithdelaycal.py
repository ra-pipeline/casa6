import numpy as np
from numpy.linalg import lstsq, pinv

from casatools import measures, calibrater, msmetadata
from casatools import table as casa_table
from casatasks import casalog

oneday = 86400
onehour = 3600
rad2deg = 180 / np.pi
pol_str = np.array(
    ["0", "I", "Q", "U", "V", "RR", "RL", "LR", "LL", "XX", "XY", "YX", "YY"]
)
max_poly_order = 2


#########################################################
# Zenith elevation models
#########################################################
def _cosecant_model(elevation: np.ndarray):
    """
    Airmass model using 1/sin(elevation)
    :param elevation: Elevation in radians
    """
    return 1 / np.sin(elevation)


def _cosecant_cube_model(elevation: np.ndarray):
    """
    Airmass model using 1/sin(elevation)**3
    :param elevation: Elevation in radians
    """
    return _cosecant_model(elevation) ** 3


delay_models = {
    "secant": _cosecant_model,
    "secant cubed": _cosecant_cube_model,
}


#########################################################
# User input parsing
#########################################################
def _parse_and_build_input_dict(user_input_dict: dict):
    """
    Parse user input
    :param user_input_dict: Dictionary with user input
    :return: Dictionary with parsed user input
    """
    pol_axis = _get_polarization_info(user_input_dict["vis"])
    obs_start_time = _get_initial_time_vsm(user_input_dict["vis"])
    first_time, last_time = _parse_timerange(
        obs_start_time, user_input_dict["timerange"]
    )

    atm_poly_order, clk_poly_order, dis_poly_order = _parse_polynomial_orders(
        user_input_dict["atmospheric_polynomial_order"],
        user_input_dict["clock_polynomial_order"],
        user_input_dict["dispersive_polynomial_order"],
    )

    input_dict = {
        "ms_name": user_input_dict["vis"],
        "cal_table": user_input_dict["caltable"],
        "mbd_table": user_input_dict["mbdtable"],
        "clk_poly_order": clk_poly_order,
        "atm_poly_order": atm_poly_order,
        "dis_poly_order": dis_poly_order,
        "plot_delays": user_input_dict["plot_delay_solution"],
        "pol_axis": pol_axis,
        "pol_selection": _parse_polarization_selection(
            user_input_dict["polarization"], pol_axis
        ),
        "elevation_minimum": _parse_elevation_minimum(
            user_input_dict["elevation_minimum"]
        ),
        "elevation_model": _parse_delay_elevation_models(
            user_input_dict["atmospheric_delay_model"]
        ),
        "elevation_model_name": user_input_dict["atmospheric_delay_model"],
        "first_time": first_time,
        "last_time": last_time,
        "plot_delay_solution": user_input_dict["plot_delay_solution"],
        "per_pol_clk": user_input_dict["per_pol_clock"],
        "to_parse": {
            "refant": user_input_dict["refant"],
            "antenna": user_input_dict["antenna"],
            "spw": user_input_dict["spw"],
            "field": user_input_dict["field"],
            "scan": user_input_dict["scan"],
        },
    }
    return input_dict


def _parse_polynomial_orders(
    user_atm_poly_order: int, user_clk_poly_order: int, user_dis_poly_order: int
):
    """
    Validates the input polynomial orders. The orders can be between -1 (no fit) and `max_poly_order`.
    :param user_atm_poly_order: Order of the polynomial to describe the time evolution of the atmospheric zenith delay
    :param user_clk_poly_order: Order of the polynomial to describe the time evolution of the clock delay
    :param user_dis_poly_order: Order of the polynomial to describe the time evolution of the dispersive delay
    :return: Tuple with the order of the polynomials for the atmosphere, clock and dispersion
    """

    error_msg = []

    def _check_poly_order(user_poly_order, label):
        if user_poly_order < -1 or user_poly_order > max_poly_order:
            error_msg.append(
                f"{label.capitalize()} polynomial order has to be between -1 and {max_poly_order}"
            )

    _check_poly_order(user_atm_poly_order, "atmospheric")
    _check_poly_order(user_clk_poly_order, "clock")
    _check_poly_order(user_dis_poly_order, "dispersive delay")

    if user_clk_poly_order == -1 and user_atm_poly_order == -1:
        error_msg.append(
            "At least the clock or atmospheric polynomial is required for a fit"
        )
    if len(error_msg) > 0:
        raise ValueError("\n".join(error_msg))
    else:
        return user_atm_poly_order, user_clk_poly_order, user_dis_poly_order


def _parse_polarization_selection(user_pol: str, pol_axis: np.ndarray):
    """
    Parse user selection for polarization
    :param user_pol: User polarization selection
    :param pol_axis: Possible values for the polarization(s)
    :return: Array with indices of the selected polarization(s)
    """
    all_selected = np.arange(2, dtype=int)
    user_pol = user_pol.upper()
    possible_values = f", possible values are: {pol_axis[0]}, {pol_axis[1]} or all"
    if user_pol == "ALL":
        return all_selected
    elif len(user_pol) > 1:
        raise ValueError(
            f"Unrecognized polarization selection '{user_pol}'{possible_values}"
        )
    else:
        pol_selection = pol_axis == user_pol
        if np.sum(pol_selection) == 0:
            raise ValueError(
                f"{user_pol} polarization is not present in fringe fit table, possible values: {possible_values}"
            )
        else:
            return all_selected[pol_selection]


def _parse_elevation_minimum(user_elevation_minimum: float):
    """
    Parse the user provided minimum elevation
    :param user_elevation_minimum: Minimum elevation to consider, in degrees
    """
    if user_elevation_minimum < 0:
        raise ValueError("Elevation minimum cannot be negative.")
    elif user_elevation_minimum >= 90:
        raise ValueError("Elevation minimum >= 90 degrees excludes all data.")
    elif user_elevation_minimum < 10:
        casalog.post(
            "WARNING: Using elevations below 10 degrees may bias results to higher zenith delay values."
        )
    else:  # elevation > 10 <= 90
        pass
    return user_elevation_minimum / rad2deg


def _parse_delay_elevation_models(user_delay_elevation_model: str):
    """
    Parse the user input for the airmass model
    :param user_delay_elevation_model: User input for the airmass model
    :return: Function implementing the selected airmass model
    """
    delay_model_list = list(delay_models.keys())
    if user_delay_elevation_model not in delay_model_list:
        raise ValueError(
            f"{user_delay_elevation_model} is not a valid atmospheric delay model, valid options are:\n"
            f"{delay_model_list}"
        )
    else:
        return delay_models[user_delay_elevation_model]


def _parse_timerange(initial_time: float, user_timerange: str):
    """
    Parse the user provided time range
    :param initial_time: Start time of the observation
    :param user_timerange: User provided selection for the time range
    :return: Tuple with the selected start and end times, in days
    """
    if user_timerange == "none":  # user has not typed anything
        first_time = initial_time
        last_time = np.inf
    else:
        me = measures()
        split_user_range = user_timerange.split("~")
        if len(split_user_range) != 2:
            raise ValueError(
                "timerange must contain one and only one <~> to separate start and finish times"
            )

        qa = quanta()
        if "/" in split_user_range[0]:
            first_date = "/".join(split_user_range[0].split("/")[0:3])
            start_str = split_user_range[0]
        else:
            first_scan_time = [initial_time]
            first_scan_time_ymd = qa.time(
                qa.quantity(v=first_scan_time, unitname="s"), form="ymd"
            )[0]
            first_date = "/".join(first_scan_time_ymd.split("/")[0:3])
            start_str = f"{first_date}/{split_user_range[0]}"

        try:
            first_time = me.epoch("UTC", start_str)["m0"]["value"] * oneday
        except KeyError:
            raise ValueError("Start time in timerange is invalid")

        if "/" in split_user_range[1]:
            stop_str = split_user_range[1]
        else:
            stop_str = f"{first_date}/{split_user_range[1]}"

        try:
            last_time = me.epoch("UTC", stop_str)["m0"]["value"] * oneday
        except KeyError:
            raise ValueError("Stop time in timerange is invalid")

    return first_time, last_time


def _parse_user_list_selection_to_ids(
    prog_names: np.ndarray,
    prog_ids: np.ndarray,
    user_selection: str,
    selection_type: str,
):
    """
    Convert a user selection to an array of IDs
    :param prog_names: Names of the items being selected from
    :param prog_ids: IDs of the items being selected from
    :param user_selection: User selected values
    :param selection_type: Table on which the selection is being made
    :return: Array with IDs of the selected items
    """
    if user_selection == "none":
        selected_ids = prog_ids
    else:
        if "!" in user_selection:
            selected_ids = prog_ids.tolist()
            user_ant_list = user_selection.split(",")
            for user_ant in user_ant_list:
                stripped = user_ant.strip()
                if stripped[0] == "!":
                    rm_id = _get_id_from_name(
                        stripped[1:], prog_names, prog_ids, selection_type
                    )
                    selected_ids.remove(rm_id)
                else:
                    raise ValueError(
                        f"Mixing of {selection_type}s to include and {selection_type}s to exclude "
                        "in the same list is not allowed"
                    )
        else:
            user_ant_list = user_selection.split(",")
            selected_ids = []
            for user_ant in user_ant_list:
                selected_ids.append(
                    _get_id_from_name(
                        user_ant.strip(), prog_names, prog_ids, selection_type
                    )
                )

    return np.sort(selected_ids)


def _parse_antennas(ant_names: np.ndarray, user_antenna: str):
    """
    Parse user input for antenna selection
    :param ant_names: Antenna names
    :param user_antenna: User antenna selection
    :return: Array with IDs of the selected antennas
    """
    ant_ids = np.arange(ant_names.shape[0])
    return _parse_user_list_selection_to_ids(
        ant_names, ant_ids, user_antenna, "antenna"
    )


#########################################################
# CASA table IO
#########################################################
def _get_id_from_name(
    user_item: str, prog_names: np.ndarray, prog_ids: np.ndarray, selection_type: str
):
    """
    Get ID from name
    :param user_item: User provided item name
    :param prog_names: List of names
    :param prog_ids: List of IDs
    :return: ID for user item
    """
    not_found_msg = (
        f"{selection_type.capitalize()} {user_item} is not available in this dataset"
    )
    try:
        this_id = int(user_item)
        if this_id not in prog_ids:
            raise ValueError(not_found_msg)
    except ValueError:
        try:
            this_id = prog_ids[prog_names == user_item][0]
        except IndexError:
            raise ValueError(not_found_msg)
    return this_id


def _pull_columns_from_casa_table(path_to_table: str, columns: list):
    """
    Extract columns from a CASA table
    :param path_to_table: Path to the CASA table
    :param columns: Columns to extract
    :return: Columns in the CASA table
    """
    output = {}
    mytb = casa_table()
    mytb.open(path_to_table)
    for column in columns:
        try:
            output[column] = mytb.getcol(column)
        except Exception as e:
            str_e = str(e)
            if "column" in str_e and "does not exist" in str_e:
                print("Available columns are:")
                print(mytb.colnames())
            raise e
    return output


def _build_antenna_info_dict(input_dict: dict):
    """
    Build a dictionary with antenna information for the user selected antennas
    :param input_dict: Dictionary with parsed user inputs
    :return: Dictionary with antenna IDs, names, positions, reference antenna, and number of antennas
    """
    ms_name = input_dict["ms_name"]
    user_refant = input_dict["to_parse"]["refant"]
    user_antenna = input_dict["to_parse"]["antenna"]
    raw_ant_info = _pull_columns_from_casa_table(
        f"{ms_name}::ANTENNA", ["NAME", "POSITION"]
    )
    try:
        user_refant_id = int(user_refant)
    except ValueError:
        user_refant_id = None

    ant_names = raw_ant_info["NAME"]
    selected_antenna_ids = _parse_antennas(ant_names, user_antenna)
    selected_antenna_names = {}

    ant_idx = 0
    ant_dict = {}
    for ant_id, name in enumerate(ant_names):
        if name == user_refant:
            user_refant_id = ant_id
        if ant_id == user_refant_id:
            user_refant_name = name
        if ant_id in selected_antenna_ids:
            this_ant = {
                "id": ant_id,
                "name": name,
                "position": raw_ant_info["POSITION"][:, ant_id],
                "index": ant_idx,
            }
            ant_dict[ant_id] = this_ant
            ant_idx += 1
            selected_antenna_names[name] = ant_id
    ant_dict["user_refant_id"] = user_refant_id
    ant_dict["user_refant_name"] = user_refant_name
    ant_dict["selected_antenna_ids"] = selected_antenna_ids
    ant_dict["selected_antenna_names"] = selected_antenna_names
    ant_dict["n_ant"] = ant_idx

    if user_refant_id is None:
        raise ValueError(f"Refant: {user_refant} is not present in the dataset.")
    elif user_refant_id < 0 or user_refant_id >= len(ant_names):
        raise ValueError(f"Refant: {user_refant} is not a valid antenna ID.")
    elif user_refant_id not in selected_antenna_ids:
        raise ValueError(f"Refant: {user_refant} is not amongst the selected antennas.")
    else:
        # Else here means we are most probably safe with the refant ID.
        pass

    return ant_dict


def _build_field_info_dict(input_dict: dict):
    """
    Build a dictionary with field information for the user selected fields
    :param input_dict: Dictionary with parsed user inputs
    :return: Dictionary with field IDs, names and phase directions
    """
    ms_name = input_dict["ms_name"]
    raw_field_info = _pull_columns_from_casa_table(
        f"{ms_name}::FIELD", ["PHASE_DIR", "NAME"]
    )
    field_names = raw_field_info["NAME"]
    field_ids = np.arange(field_names.shape[0])
    selected_field_ids = _parse_user_list_selection_to_ids(
        field_names, field_ids, input_dict["to_parse"]["field"], "field"
    )
    field_dict = {
        "selected_field_ids": selected_field_ids,
    }
    for field_id, name in enumerate(field_names):
        if field_id in selected_field_ids:
            this_field = {
                "id": field_id,
                "name": name,
                "phase_dir": raw_field_info["PHASE_DIR"][:, 0, field_id],
            }
            field_dict[str(field_id)] = this_field
    return field_dict


def _build_spw_info_dict(input_dict: dict, unq_spws_in_data: np.ndarray):
    """
    Build a dictionary with SPW information for the user selected SPWs
    :param input_dict: Dictionary with parsed user inputs
    :param unq_spws_in_data: Unique spectral windows in the data
    :return: Dictionary with SPW frequencies, first channel and reference, bandwidths, IDs, and names
    """
    mbd_table = input_dict["mbd_table"]
    raw_spw_info = _pull_columns_from_casa_table(
        f"{mbd_table}::SPECTRAL_WINDOW",
        ["CHAN_FREQ", "EFFECTIVE_BW", "REF_FREQUENCY", "NAME"],
    )
    # Down select spw info to what will be used
    selected_spw_ids = _parse_user_list_selection_to_ids(
        raw_spw_info["NAME"], unq_spws_in_data, input_dict["to_parse"]["spw"], "SPW"
    )
    ref_freqs = raw_spw_info["REF_FREQUENCY"][selected_spw_ids]
    rep_freqs = raw_spw_info["CHAN_FREQ"][0, selected_spw_ids]
    bandwidths = raw_spw_info["EFFECTIVE_BW"][0, selected_spw_ids]
    spw_names = raw_spw_info["NAME"][selected_spw_ids]
    spw_indices = np.arange(spw_names.shape[0])

    return {
        "rep_freqs": rep_freqs,
        "ref_freqs": ref_freqs,
        "bandwidths": bandwidths,
        "selected_spw_ids": selected_spw_ids,
        "spw_names": spw_names,
        "indices": spw_indices,
    }


def _build_list_of_selected_scans(
    input_dict: dict,
    data_scans: np.ndarray,
):
    """
    Build an array with the IDs of the user selected scans
    :param input_dict: Dictionary with parsed user inputs
    :param data_scans: Scans in the data
    :return: Array with scan IDs
    """
    user_scan = input_dict["to_parse"]["scan"]
    selected_scans = _parse_user_list_selection_to_ids(
        data_scans, data_scans, user_scan, "scan"
    )
    return selected_scans


def _get_polarization_info(ms_name: str):
    """
    Retrieve available polarizations in the input MS
    :param ms_name: Path to the MS
    :return: Array with polarization names
    """
    corr_codes = _pull_columns_from_casa_table(
        f"{ms_name}::POLARIZATION", ["CORR_TYPE"]
    )["CORR_TYPE"]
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


def _sanity_check_on_data_selection(
    n_cals: int,
    n_ant: int,
    n_pol: int,
    n_spw: int,
    n_field_ids: int,
    n_scans: int,
):
    """
    Validate user inputs to avoid an empty selection
    :param n_cals: Number of sources selected
    :param n_ant: Number of antennas selected
    :param n_pol: Number of polarizations selected
    :param n_spw: Number of SPWs selected
    :param n_field_ids: Number of fields selected
    :param n_scans: Number of scans selected
    """
    error = False
    err_msg = []
    if n_cals == 0:
        error = True
        err_msg.append("Time range selection excludes all data.")
    if n_ant == 0:
        error = True
        err_msg.append("Antenna selection excludes all data.")
    if n_pol == 0:
        error = True
        err_msg.append("Polarization selection excludes all data.")
    if n_spw == 0:
        error = True
        err_msg.append("Spectral window selection excludes all data.")
    if n_field_ids == 0:
        error = True
        err_msg.append("Field selection excludes all data.")
    if n_scans == 0:
        error = True
        err_msg.append("Scan selection excludes all data.")
    if error:
        raise RuntimeError("\n".join(err_msg))
    else:
        pass


def _build_mbd_data_dict(
    input_dict: dict,
    data_dict: dict,
):
    """
    Build a dictionary with data from the multi band delay (MBD) calibration table given the user selection
    :param input_dict: Dictionary with user inputs
    :param data_dict: Dictionary with the data
    :return: Updated `data_dict` with the MBD data
    """
    fparam_len = 4
    mbd_table = input_dict["mbd_table"]
    raw_mbd_info = _pull_columns_from_casa_table(
        mbd_table,
        [
            "TIME",
            "FPARAM",
            "FIELD_ID",
            "FLAG",
            "ANTENNA1",
            "ANTENNA2",
            "SPECTRAL_WINDOW_ID",
            "SCAN_NUMBER",
        ],
    )
    mbd_antenna_names = _pull_columns_from_casa_table(f"{mbd_table}::ANTENNA", ["NAME"])
    raw_mbd_info["ANTENNA_NAMES"] = mbd_antenna_names["NAME"]

    # Add test here to check if tables have delays in seconds or in NanoSeconds
    delays_in_nanoseconds = True

    unq_times = np.unique(raw_mbd_info["TIME"])
    spw_dict = _build_spw_info_dict(
        input_dict, np.sort(np.unique(raw_mbd_info["SPECTRAL_WINDOW_ID"]))
    )

    # Retrieve selections
    selected_spw_ids = spw_dict["selected_spw_ids"]
    selected_times = unq_times[
        np.logical_and(
            unq_times >= input_dict["first_time"], unq_times <= input_dict["last_time"]
        )
    ]
    selected_field_ids = data_dict["field_info"]["selected_field_ids"]
    selected_scans = _build_list_of_selected_scans(
        input_dict, np.sort(np.unique(raw_mbd_info["SCAN_NUMBER"]))
    )

    ant_dict = data_dict["ant_info"]
    pol_selection = input_dict["pol_selection"]
    n_ant = ant_dict["n_ant"]
    n_pol = pol_selection.shape[0]
    n_spw = len(selected_spw_ids)

    _sanity_check_on_data_selection(
        selected_times.shape[0],
        n_ant,
        n_pol,
        n_spw,
        selected_field_ids.shape[0],
        selected_scans.shape[0],
    )

    full_selected_fparam = []
    full_selected_flags = []
    full_selected_refant_ids = []
    full_selected_field_ids = []
    full_selected_times = []
    full_selected_el = []

    me = measures()
    msmd = msmetadata()

    msmd.open(input_dict["ms_name"])

    for i_cal, cal_time in enumerate(selected_times):
        time_sel = raw_mbd_info["TIME"] == cal_time
        this_field_ids = raw_mbd_info["FIELD_ID"][time_sel]
        this_scans = raw_mbd_info["SCAN_NUMBER"][time_sel]

        unq_fields_in_cal = np.unique(this_field_ids)
        unq_scans_in_cal = np.unique(this_scans)
        if unq_fields_in_cal.shape[0] > 1 or unq_scans_in_cal.shape[0] > 1:
            raise RuntimeError(
                f"Fringefit solution at MJD={cal_time / oneday} has more than one field or scan!"
            )

        this_field_id = unq_fields_in_cal[0]
        this_scan = unq_scans_in_cal[0]
        if this_field_id in selected_field_ids and this_scan in selected_scans:
            this_ant_ids = raw_mbd_info["ANTENNA1"][time_sel]
            this_refant_ids = raw_mbd_info["ANTENNA2"][time_sel]
            this_fparam = raw_mbd_info["FPARAM"][:, 0, time_sel]
            this_flags = raw_mbd_info["FLAG"][:, 0, time_sel]
            this_spw_ids = raw_mbd_info["SPECTRAL_WINDOW_ID"][time_sel]

            this_selected_fparam = np.full((n_ant, n_spw, fparam_len, n_pol), np.nan)
            this_selected_flags = np.full((n_ant, n_spw, fparam_len, n_pol), False)
            this_selected_refant_ids = np.full((n_ant, n_spw), -1)
            this_selected_el = np.full((n_ant), -1.0)

            me.doframe(me.epoch("mjd", f"{cal_time}s"))

            for i_datum in range(this_ant_ids.shape[0]):
                ant_id = this_ant_ids[i_datum]
                ant_name = raw_mbd_info["ANTENNA_NAMES"][ant_id]
                spw_id = this_spw_ids[i_datum]
                if (
                    ant_name in ant_dict["selected_antenna_names"]
                    and spw_id in selected_spw_ids
                ):
                    i_spw = spw_dict["indices"][spw_id]
                    ant_id_ms = ant_dict["selected_antenna_names"][
                        ant_name
                    ]  # ID of ANTENNA1 in the MS.
                    i_ant = ant_dict[ant_id_ms]["index"]  # Index of ANTENNA1 in the MS.
                    ref_ant_name = raw_mbd_info["ANTENNA_NAMES"][
                        this_refant_ids[i_datum]
                    ]
                    this_selected_refant_ids[i_ant, i_spw] = ant_dict[
                        "selected_antenna_names"
                    ][ref_ant_name]

                    me.doframe(msmd.antennaposition(ant_name))
                    azel = me.measure(msmd.phasecenter(this_field_id), "azel")
                    this_selected_el[i_ant] = azel["m1"]["value"]

                    for i_pol, pol_id in enumerate(pol_selection):
                        i_first = fparam_len * pol_id
                        i_last = i_first + fparam_len
                        this_selected_fparam[i_ant, i_spw, :, i_pol] = this_fparam[
                            i_first:i_last, i_datum
                        ]

                        this_selected_flags[i_ant, i_spw, :, i_pol] = this_flags[
                            i_first:i_last, i_datum
                        ]
                else:
                    pass
            full_selected_fparam.append(this_selected_fparam)
            full_selected_flags.append(this_selected_flags)
            full_selected_refant_ids.append(this_selected_refant_ids)
            full_selected_field_ids.append(this_field_id)
            full_selected_times.append(cal_time)
            full_selected_el.append(this_selected_el)
        else:
            continue

    if len(full_selected_fparam) == 0:  # or any of the other lists!
        raise RuntimeError("Combination of selections excludes all data.")

    data_dict.update(
        {
            "time": np.array(full_selected_times),
            "field_id": np.array(full_selected_field_ids),
            "refant_id": np.array(full_selected_refant_ids),
            "spw_info": spw_dict,
            "antenna_elevations": np.array(full_selected_el),
        }
    )

    if delays_in_nanoseconds:
        sel_dict = {"phase": [0, 1.0], "delay": [1, 1e-9], "dispersive": [3, 1.0]}
    else:
        sel_dict = {"phase": [0, 1.0], "delay": [1, 1.0], "dispersive": [3, 1.0]}

    full_selected_fparam = np.array(full_selected_fparam)
    full_selected_flags = np.array(full_selected_flags)
    for label, params in sel_dict.items():
        i_pos, unit_fac = params
        data_dict[label] = unit_fac * full_selected_fparam[:, :, :, i_pos, :]
        data_dict[f"{label}_flag"] = full_selected_flags[:, :, :, i_pos, :]
    return data_dict


def _get_initial_time_vsm(ms_name: str):
    """
    Get the start time of the MS
    :param ms_name: Path to the MS
    :return: Start time in seconds
    """
    mytb = casa_table()
    mytb.open(ms_name)
    initial_time = mytb.getcol("TIME", nrow=1)[0]
    return initial_time


def _build_master_data_dict(input_dict: dict):
    """
    Build the data dict including antenna, field, elevation and multi band delay information
    :param input_dict: Dictionary with parsed user inputs
    :return: Input dictionary without "to_parse" item, and dictionary with data
    """
    data_dict = _build_mbd_data_dict(
        input_dict,
        {
            "ant_info": _build_antenna_info_dict(input_dict),
            "field_info": _build_field_info_dict(input_dict),
        },
    )

    # Remove remaining parsing as it has been done now
    input_dict.pop("to_parse")
    return input_dict, data_dict  # _match_delays_to_elevation(data_dict)


def _build_caltable(input_dict: dict, data_dict: dict, result_dict: dict):
    """
    Create a casatable of type ZENITHDELAY
    :param input_dict: Dictionary with parsed user inputs
    """

    # Create empty caltable.
    cb = calibrater()
    cb.open(input_dict["ms_name"], False, False, False)
    cb.createcaltable(input_dict["cal_table"], "Float", "ZenithDelayJones", True)
    cb.close()
    cb = None

    ant_dict = data_dict["ant_info"]
    n_ant = ant_dict["n_ant"]

    # One solution, 9 parameters, per antenna.
    # There's a single "channel".
    fparam = np.empty((9, 1, n_ant), dtype=float)
    antennas = np.empty(n_ant, dtype=int)

    # Loop over antennas filling fparam.
    for i, ant_id in enumerate(ant_dict["selected_antenna_ids"]):
        ant_info = ant_dict[ant_id]
        ant_key = f"ant_{ant_info['name']}"
        this_fparam = np.hstack(
            (
                result_dict[ant_key]["atmos_poly"],
                result_dict[ant_key]["clock0_poly"],
                result_dict[ant_key]["clock1_poly"],
            )
        )
        fparam[:, 0, i] = this_fparam
        antennas[i] = ant_id

    tb_obj = casa_table()
    tb_obj.open(input_dict["cal_table"], nomodify=False)
    tb_obj.addrows(n_ant)
    tb_obj.putcol("TIME", [data_dict["ref_time"]] * n_ant)
    tb_obj.putcol("FPARAM", fparam)
    tb_obj.putcol("ANTENNA1", antennas)
    tb_obj.putcol("ANTENNA2", [data_dict["refant_id"][0][0][0]] * n_ant)
    tb_obj.putcol("SPECTRAL_WINDOW_ID", [0] * n_ant)
    tb_obj.putcol("OBSERVATION_ID", [0] * n_ant)
    tb_obj.putcol("PARAMERR", np.ones_like(fparam))
    tb_obj.putcol("SNR", np.full_like(fparam, 999.0))
    tb_obj.putcol("WEIGHT", np.ones_like(fparam))
    tb_obj.putcol("FLAG", np.zeros_like(fparam))
    tb_obj.putcol("INTERVAL", [1.0] * n_ant)
    tb_obj.putkeyword("AMassMod", value=input_dict["elevation_model_name"])
    tb_obj.putkeyword("RefTime", value=data_dict["ref_time"])
    tb_obj.close()
    tb_obj = None


#########################################################
# Data transformation
#########################################################
def _get_ant_first_indices(
    i_ant: int,
    atmos_poly_order: int,
    clock_poly_order: int,
    i_user_refant: int,
    n_ant: int,
):
    """
    Get indices of the first element for the atmospheric zenith and clock delays for an antenna in the matrix used to solve for them
    :param i_ant: Antenna index
    :param atmos_poly_order: Order of the polynomial used to describe the time evolution of the atmospheric zenith delay
    :param clock_poly_order: Order of the polynomial used to describe the time evolution of the clock delay
    :param i_user_refant: Index of the user selected reference antenna
    :param n_ant: Number of selected antennas
    """
    ant_atm_f_idx = i_ant * (atmos_poly_order + 1)
    if i_ant == i_user_refant:
        ant_clk_f_idx = None
    else:
        if i_ant < i_user_refant:
            clk_id = i_ant
        else:
            clk_id = i_ant - 1
        ant_clk_f_idx = n_ant * (atmos_poly_order + 1) + clk_id * (clock_poly_order + 1)
    return ant_atm_f_idx, ant_clk_f_idx


def _fill_system_line_no_dispersion(
    line_len: int,
    line_time: float,
    ant_atm_f_idx: int,
    ant_clk_f_idx: int,
    refant_atm_f_idx: int,
    refant_clk_f_idx: int,
    atmos_poly_order: int,
    clock_poly_order: int,
    ant_el_fac: float,
    refant_el_fac: float,
    _: float,  # Dummy parameter for interface compatibility
):
    """
    Fill the elements in a row of the matrix used to solve for the atmospheric zenith delay and clock for an antenna
    :param line_len: Number of elements in a row
    :param line_time: Row time
    :param ant_atm_f_idx: Index of the first element of the polynomial used to describe the time evolution of the atmospheric zenith delay for this antenna
    :param ant_clk_f_idx: Index of the first element of the polynomial used to describe the time evolution of the clock delay for this antenna
    :param refant_atm_f_idx: Index of the first element of the polynomial used to describe the time evolution of the atmospheric zenith delay for the reference antenna
    :param refant_clk_f_idx: Index of the first element of the polynomial used to describe the time evolution of the clock delay for the reference antenna
    :param atmos_poly_order: Order of the polynomial used to describe the time evolution of the atmospheric zenith delay
    :param clock_poly_order: Order of the polynomial used to describe the time evolution of the clock delay
    :param ant_el_fac: Airmass for this antenna at this time
    :param refant_el_fac: Airmass for the reference antenna at this time
    :return: Array with the row for an antenna
    """
    sys_line = np.zeros(line_len)
    for i_order in range(atmos_poly_order + 1):
        sys_line[ant_atm_f_idx + i_order] = ant_el_fac * line_time**i_order
        sys_line[refant_atm_f_idx + i_order] = -refant_el_fac * line_time**i_order
    if ant_clk_f_idx is not None:
        for i_order in range(clock_poly_order + 1):
            sys_line[ant_clk_f_idx + i_order] = +(line_time**i_order)
        if refant_clk_f_idx is not None:
            for i_order in range(clock_poly_order + 1):
                sys_line[refant_clk_f_idx + i_order] = -(line_time**i_order)
    return sys_line


def _build_linalg_solving_matrix(input_dict: dict, data_dict: dict):
    """
    Build the matrix and vector used to solve for the atmospheric zenith and clock delays for all selected antennas
    :param input_dict: Dictionary with user inputs
    :param data_dict: Dictionary with data
    :return: `data_dict` updated with the matrix and vector
    """
    per_pol_clk = input_dict["per_pol_clk"]
    clk_poly_order = input_dict["clk_poly_order"]
    atm_poly_order = input_dict["atm_poly_order"]
    elevation_model = input_dict["elevation_model"]
    elevation_minimum = input_dict["elevation_minimum"]

    ant_dict = data_dict["ant_info"]
    user_refant_id = ant_dict["user_refant_id"]

    spw_info = data_dict["spw_info"]
    delays = data_dict["delay"]
    flags = data_dict["delay_flag"]
    ant_el = data_dict["antenna_elevations"]
    refant_ids = data_dict["refant_id"]
    times = data_dict["time"]
    ref_time = times[0]
    # Reference times to the first time
    times -= ref_time
    n_pol = delays.shape[3]
    n_spw = delays.shape[2]
    n_ant = delays.shape[1]

    # Matrix is ordered as:
    # atm_0_a1 (atm_1_a1*t (atm_2_a1*t2)) ... atm_0_an (atm_1_an*t (atm_2_an*t2))
    # And then:
    # clk_0_a1 (clk_1_a1*t (clk_2_a1*t2)) ... clk_0_an (clk_1_an*t (clk_2_an*t2))
    # Finally, the terms for the second clock, if solving for two clock terms.
    # The clock polynomial however has no position for the user_refant as it has a 0 clock by default.
    dispersion_fit = False
    if dispersion_fit:
        raise RuntimeError("Not yet implemented")
    else:
        line_len = (atm_poly_order + 1) * n_ant + (clk_poly_order + 1) * (n_ant - 1) * (
            2 - int(not per_pol_clk)
        )
        line_builder = _fill_system_line_no_dispersion
    i_user_refant = ant_dict[user_refant_id]["index"]

    system = []
    vector = []
    system_tags = []
    for i_time, time in enumerate(times):
        for i_ant in range(n_ant):
            # not worth going through if elevation is invalid
            if ant_el[i_time, i_ant] > elevation_minimum:
                ant_el_fac = elevation_model(ant_el[i_time, i_ant])
                ant_atm_f_idx, ant_clk_f_idx = _get_ant_first_indices(
                    i_ant, atm_poly_order, clk_poly_order, i_user_refant, n_ant
                )
                for i_spw in range(n_spw):
                    i_refant = ant_dict[refant_ids[i_time, i_ant, i_spw]]["index"]
                    # negative refant marks missing data, i_ant == i_refant means antenna is its own refant
                    # and hence this line does not add anything to the solve as 0 = 0 is not useful.
                    if (
                        i_refant >= 0
                        and i_refant != i_ant
                        and ant_el[i_time, i_refant] > elevation_minimum
                    ):
                        refant_el_fac = elevation_model(ant_el[i_time, i_refant])
                        refant_atm_f_idx, refant_clk_f_idx = _get_ant_first_indices(
                            i_refant,
                            atm_poly_order,
                            clk_poly_order,
                            i_user_refant,
                            n_ant,
                        )
                        freq = spw_info["rep_freqs"][i_spw]
                        for i_pol in range(n_pol):
                            if not flags[i_time, i_ant, i_spw, i_pol]:
                                sys_line = line_builder(
                                    line_len,
                                    time,
                                    ant_atm_f_idx,
                                    (
                                        None
                                        if ant_clk_f_idx is None
                                        else ant_clk_f_idx
                                        + ((n_ant - 1) * (clk_poly_order + 1))
                                        * i_pol
                                        * int(per_pol_clk)
                                    ),
                                    refant_atm_f_idx,
                                    (
                                        None
                                        if refant_clk_f_idx is None
                                        else refant_clk_f_idx
                                        + ((n_ant - 1) * (clk_poly_order + 1))
                                        * i_pol
                                        * int(per_pol_clk)
                                    ),
                                    atm_poly_order,
                                    clk_poly_order,
                                    ant_el_fac,
                                    refant_el_fac,
                                    freq,
                                )

                                system.append(sys_line)
                                vector.append(delays[i_time, i_ant, i_spw, i_pol])
                                system_tags.append([i_time, i_ant, i_spw, i_pol])

    if len(vector) == 0:  # or any of the other lists
        raise RuntimeError(
            "Elevation limits or flags have excluded all possible data for a fit"
        )
    data_dict.update(
        {
            "system": np.array(system),
            "vector": np.array(vector),
            "ref_time": ref_time,
            "system_tags": np.array(system_tags),
        }
    )

    return data_dict


#########################################################
# Fitting and output dict creation
#########################################################
def _compute_phase_at_ref_time(
    input_dict: dict,
    data_dict: dict,
    i_ant: int,
    atm_poly: np.ndarray,
    clk0_poly: np.ndarray,
    clk1_poly: np.ndarray,
    dsp_poly: np.ndarray,
):
    """
    Compute the phases at the reference time for antenna with index `i_ant`
    :param input_dict: Dictionary with user inputs
    :param data_dict: Dictionary with data
    :param i_ant: Antenna index
    :param atm_poly: Coefficients describing the time evolution of the atmospheric zenith delay
    :param clk0_poly: Coefficients describing the time evolution of the clock for polarization 0
    :param clk1_poly: Coefficients describing the time evolution of the clock for polarization 1
    :param dsp_poly: Coefficients describing the time evolution of the dispersive delay
    :return: Phase at reference time in radians and wrapped
    """
    twopi = 2 * np.pi
    elevation_model = input_dict["elevation_model"]
    all_clk_poly = {0: clk0_poly, 1: clk1_poly}
    spw_info = data_dict["spw_info"]
    selected_spws = spw_info["selected_spw_ids"]
    ant_el = data_dict["antenna_elevations"]
    ref_time = data_dict["ref_time"]
    full_times = data_dict["time"]
    i_reftime = np.where(np.abs(full_times - 0) < 1e-16)[0][0]
    ant_phases = data_dict["phase"][:, i_ant, :, :]
    ant_phase_flags = data_dict["phase_flag"][:, i_ant, :, :]
    n_spw = ant_phases.shape[1]
    n_pol = ant_phases.shape[2]
    out_phase = np.zeros([n_spw, n_pol])
    for i_spw in range(n_spw):
        frequency = spw_info["rep_freqs"][selected_spws[i_spw]]
        # VVV when units are clear this factor should be corrected.
        dsp_fac = 1.0
        for i_pol in range(n_pol):
            clk_poly = all_clk_poly[i_pol]
            if ant_phase_flags[i_reftime, i_spw, i_pol]:
                # phase at reftime is flagged
                i_time = None
                for j_time in range(full_times.shape[0]):
                    if not ant_phase_flags[j_time, i_spw, i_pol]:
                        i_time = j_time
                        break
                if i_time is None:
                    out_phase[i_spw, i_pol] = np.nan
                else:
                    delta_t = full_times[i_time] - ref_time
                    phase_at_ref = ant_phases[i_time, i_spw, i_pol]
                    el_fac = elevation_model(ant_el[i_time, i_ant])
                    for i_order in range(max_poly_order + 1):
                        phase_at_ref += (
                            clk_poly[i_order]
                            + atm_poly[i_order] * el_fac
                            + dsp_poly[i_order] * el_fac * dsp_fac
                        ) * (delta_t**i_order * twopi * frequency)
                    out_phase[i_spw, i_pol] = phase_at_ref

            else:
                out_phase[i_spw, i_pol] = ant_phases[i_reftime, i_spw, i_pol]

    # Phase wrapping to within two pi
    out_phase = (out_phase + np.pi) % twopi - np.pi
    return out_phase


def _fit_delays_using_np_linalg(
    input_dict: dict,
    data_dict: dict,
):
    """
    Solve a linear equation to find the polynomials describing the time evolution of the atmospheric zenith delay and clock
    :param input_dict: Dictionary with user inputs
    :param data_dict: Dictionary with data
    :return: Dictionary with the polynomial coefficients
    """
    system = data_dict["system"]
    vector = data_dict["vector"]
    ant_dict = data_dict["ant_info"]
    system_coeffs, _, _, _ = lstsq(system, vector)
    n_ant = ant_dict["n_ant"]

    covariance = pinv(system.T @ system)
    estimates = system @ system_coeffs
    dof = system.shape[0] - system.shape[1]
    errors = vector - estimates
    sigma2 = np.sum(errors**2.0) / dof
    standard_error = np.sqrt(np.diag(sigma2 * covariance))
    residual_rms = np.linalg.norm(estimates - vector) / system.shape[0]
    clk_poly_order = input_dict["clk_poly_order"]
    atm_poly_order = input_dict["atm_poly_order"]
    per_pol_clk = input_dict["per_pol_clk"]

    result_dict = {
        "residuals_rms": residual_rms,
        "reference_time": data_dict["ref_time"],
        "system_coeffs": system_coeffs,
        "standard_error": standard_error,
    }
    i_user_refant = ant_dict[ant_dict["user_refant_id"]]["index"]
    for ant_id in ant_dict["selected_antenna_ids"]:
        ant_info = ant_dict[ant_id]
        i_ant = ant_info["index"]
        atm_poly = np.zeros(max_poly_order + 1)
        clk0_poly = np.zeros(max_poly_order + 1)
        clk1_poly = np.zeros(max_poly_order + 1)
        atm_poly_se = np.zeros(max_poly_order + 1)
        clk0_poly_se = np.zeros(max_poly_order + 1)
        clk1_poly_se = np.zeros(max_poly_order + 1)
        dsp_poly = np.zeros(max_poly_order + 1)
        ant_atm_f_idx, ant_clk_f_idx = _get_ant_first_indices(
            i_ant, atm_poly_order, clk_poly_order, i_user_refant, n_ant
        )
        atm_poly[: atm_poly_order + 1] = system_coeffs[
            ant_atm_f_idx : ant_atm_f_idx + atm_poly_order + 1
        ]
        atm_poly_se[: atm_poly_order + 1] = standard_error[
            ant_atm_f_idx : ant_atm_f_idx + atm_poly_order + 1
        ]
        if ant_clk_f_idx is not None:
            clk0_poly[: clk_poly_order + 1] = system_coeffs[
                ant_clk_f_idx : ant_clk_f_idx + clk_poly_order + 1
            ]
            clk0_poly_se[: clk_poly_order + 1] = standard_error[
                ant_clk_f_idx : ant_clk_f_idx + clk_poly_order + 1
            ]
            clk1_off = 0
            if per_pol_clk:
                clk1_off = (n_ant - 1) * (clk_poly_order + 1)
            clk1_poly[: clk_poly_order + 1] = system_coeffs[
                ant_clk_f_idx + clk1_off : ant_clk_f_idx + clk1_off + clk_poly_order + 1
            ]
            clk1_poly_se[: clk_poly_order + 1] = standard_error[
                ant_clk_f_idx + clk1_off : ant_clk_f_idx + clk1_off + clk_poly_order + 1
            ]

        phase_at_ref_time = _compute_phase_at_ref_time(
            input_dict, data_dict, i_ant, atm_poly, clk0_poly, clk1_poly, dsp_poly
        )
        ant_key = f"ant_{ant_info['name']}"
        result_dict[ant_key] = {
            "id": ant_id,
            "name": ant_info["name"],
            "atmos_poly": atm_poly,
            "clock0_poly": clk0_poly,
            "clock1_poly": clk1_poly,
            "dispe_poly": dsp_poly,
            "atmos_poly_stderr": atm_poly_se,
            "clock0_poly_stderr": clk0_poly_se,
            "clock1_poly_stderr": clk1_poly_se,
            "index": i_ant,
            "phase": phase_at_ref_time,
        }

    return result_dict


#########################################################
# Visualization
#########################################################
def _compute_delays_from_fit(
    times: np.ndarray,
    ant_el: np.ndarray,
    atmos_poly: np.ndarray,
    clock_poly: np.ndarray,
    refant_atmos_poly: np.ndarray,
    refant_el: np.ndarray,
    elevation_model,
):
    """
    Compute the delays given the results of the separation of the multi band delays into an atmospheric and clock terms
    :param times: Array with times at which to evaluate the delays
    :param ant_el: Antenna elevation in radians
    :param atmos_poly: Coefficients describing the time evolution of the atmospheric zenith delay
    :param clock_poly: Coefficients describing the time evolution of the clock
    :param refant_atmos_poly: Coefficients describing the time evolution of the atmospheric zenith delay for the reference antenna
    :param refant_el: Elevation of the reference antenna in radians
    :param elevation_model: Function describing the airmass
    """
    delay_model = np.zeros_like(times)
    elevation_coeffs = elevation_model(ant_el)
    refant_el_coeffs = elevation_model(refant_el)
    for i_order, atm_coeff in enumerate(atmos_poly):
        delay_model += (
            atm_coeff * elevation_coeffs - refant_atmos_poly[i_order] * refant_el_coeffs
        ) * times**i_order
    for i_order, clock_coeff in enumerate(clock_poly):
        delay_model += clock_coeff * times**i_order
    return delay_model


def _compute_lims(
    data: np.ndarray, margin: float = 0.05, symmetrical_lims: bool = False
):
    """
    Compute axis limits for visualization
    :param data: Data for which to find the axis limits
    :param margin: Fraction of the data range to use as a margin on both ends
    :param symmetrical_lims: Use symmetrical limits
    :return: List with axis limits
    """
    dat_max = float(np.nanmax(data))
    dat_min = float(np.nanmin(data))
    if symmetrical_lims:
        max_lim = float(np.max([np.abs(dat_max), np.abs(dat_min)]))
        dat_min = -max_lim
        dat_max = max_lim
    if dat_min == dat_max:
        dat_min -= margin
        dat_max += margin

    dat_range = dat_max - dat_min
    lims = [
        dat_min - margin * dat_range,
        dat_max + margin * dat_range,
    ]
    return lims


def _plot_fit_against_data(input_dict: dict, data_dict: dict, result_dict: dict):
    """
    Produce a plot of the multi band delay input and model for each antenna.
    One separate plot per antenna is produced with the delay as a function of time and elevation
    :param input_dict: Dictionary with parsed user inputs
    :param data_dict: Dictionary with data
    :param result_dict: Dictionary with solutions
    """
    if not input_dict["plot_delay_solution"]:
        return

    from matplotlib import pyplot as plt
    from mpl_toolkits.axes_grid1 import make_axes_locatable

    data_marker = "x"
    model_marker = "."
    residual_marker = "+"
    plot_margin = 0.05
    xlabels = ["Time since reference time [h]", "Antenna Elevation [deg]"]
    ylabel = "Delay [ns]"
    res_label = "Residuals [ns]"
    titles = ["Delays vs Time for ", "Delays vs Elevation for "]
    colors = ["red", "blue"]
    model_color = "black"

    full_delays = 1e9 * data_dict["delay"]
    full_flags = data_dict["delay_flag"]
    times = data_dict["time"]
    elevations = data_dict["antenna_elevations"]
    pol_axis = input_dict["pol_axis"]

    time_in_hours = times / onehour
    x_lims = [_compute_lims(time_in_hours, plot_margin), [-5, 95]]

    system_tags = data_dict["system_tags"]
    full_modeled_delays = 1e9 * (data_dict["system"] @ result_dict["system_coeffs"])
    n_spw = full_delays.shape[2]
    ant_dict = data_dict["ant_info"]
    spw_dict = data_dict["spw_info"]

    for ant_id in ant_dict["selected_antenna_ids"]:
        ant_info = ant_dict[ant_id]
        fig, axes = plt.subplots(n_spw, 2, figsize=(7, 3.5 * n_spw), squeeze=False)
        ant_name = ant_info["name"]
        ant_key = f"ant_{ant_name}"
        i_ant = ant_info["index"]
        this_ant_el = elevations[:, i_ant]

        for i_spw, spw_id in enumerate(spw_dict["selected_spw_ids"]):
            this_meas_delays = full_delays[:, i_ant, i_spw, :]
            valid_data_sel = ~full_flags[:, i_ant, i_spw, :]
            this_mod_delays = np.zeros_like(this_meas_delays)

            if np.any(valid_data_sel):
                ax_y_lim = _compute_lims(
                    this_meas_delays[valid_data_sel], margin=plot_margin
                )
            else:
                ax_y_lim = None

            mod_selec = np.logical_and(
                system_tags[:, 1] == i_ant, system_tags[:, 2] == i_spw
            )
            for i_datum, delay_val in enumerate(full_modeled_delays[mod_selec]):
                i_time = system_tags[mod_selec, :][i_datum, 0]
                i_pol = system_tags[mod_selec, :][i_datum, 3]
                this_mod_delays[i_time, i_pol] += delay_val

            residuals = this_meas_delays - this_mod_delays
            if np.any(valid_data_sel):
                res_ax_ylim = _compute_lims(
                    2 * residuals[valid_data_sel],
                    margin=plot_margin,
                    symmetrical_lims=True,
                )
            else:
                res_ax_ylim = None

            xdata = [time_in_hours, this_ant_el * rad2deg]
            for i_ax in range(2):
                this_ax = axes[i_spw, i_ax]
                this_ax.set_ylabel(ylabel)
                # this_ax.set_xlabel(xlabels[i_ax])
                this_ax.set_title(f"{titles[i_ax]} SPW = {spw_id}")
                this_ax.set_ylim(ax_y_lim)
                this_ax.set_xlim(x_lims[i_ax])

                # Residuals box
                divider = make_axes_locatable(this_ax)
                ax_res = divider.append_axes("bottom", size="30%", pad=0)
                this_ax.figure.add_axes(ax_res)

                ax_res.set_ylim(res_ax_ylim)
                ax_res.set_xlim(x_lims[i_ax])

                for i_pol, pol_lbl in enumerate(pol_axis):
                    this_ax.plot(
                        xdata[i_ax][valid_data_sel[:, i_pol]],
                        this_meas_delays[valid_data_sel[:, i_pol], i_pol],
                        label=f"{pol_lbl} data",
                        ls="",
                        marker=data_marker,
                        color=colors[i_pol],
                    )
                    this_ax.plot(
                        xdata[i_ax][valid_data_sel[:, i_pol]],
                        this_mod_delays[valid_data_sel[:, i_pol], i_pol],
                        label=f"{pol_lbl} model",
                        ls="",
                        marker=model_marker,
                        color=colors[i_pol],
                    )
                    ax_res.plot(
                        xdata[i_ax][valid_data_sel[:, i_pol]],
                        residuals[valid_data_sel[:, i_pol], i_pol],
                        label=f"{pol_lbl} residuals",
                        ls="",
                        marker=residual_marker,
                        color=colors[i_pol],
                    )
                    ax_res.set_ylabel(res_label)
                    ax_res.axhline(0, color=model_color, ls="--")
                    ax_res.set_ylabel("Res. [ns]")
                    ax_res.set_xlabel(xlabels[i_ax])
                    this_ax.legend(fontsize=5)

        fig.suptitle(f"Zenith delay calibration solutions for {ant_name}")
        fig.tight_layout()
        plt.savefig(f"zenithdelaycal_delay_plot_{ant_key}.png", dpi=300)
        plt.close(fig)


def _print_dict_types(
    le_dict: dict,
    ident: int = 0,
    ident_size: int = 3,
    label: str = None,
    expand_arrays: bool = False,
):
    """
    Print contents of `le_dict`
    """
    spc = " "
    if label is not None:
        print(f"Contents in {label}:")
    for key, value in le_dict.items():
        line = f"{ident * ident_size * spc}{str(key):15s} => {type(value).__name__}"
        if isinstance(value, dict):
            print(f"{line} [{len(value.keys())}]:")
            _print_dict_types(
                value,
                ident + 1,
                expand_arrays=expand_arrays,
                ident_size=ident_size,
                label=None,
            )
        elif isinstance(value, (list, tuple)):
            if len(value) > 1:
                print(f"{line}: [{len(value)}] = [{value[0]}...{value[-1]}]")
            elif len(value) == 1:
                print(f"{line}= [{value[0]}]")
            else:
                print(f"{line}= []")
        elif isinstance(value, np.ndarray):
            this_line = f"{line}: {value.shape}"
            if expand_arrays:
                this_line += f" = {value}"
            print(this_line)
        else:
            print(f"{line} = {value}")


def _log_delays(result_dict) -> None:
    """
    Print best fit results to the casalogger.

    :param result_dict: Dictionary with zenithdelaycal results.
    """

    casalog.origin("zenithdelaycal")

    conversion_factors = {
        "mm": 3e11,
        "mm/day": 3e11 * 24 * 3600,
        "mm/day/day": 3e11 * 24 * 3600 * 24 * 3600,
    }
    terms = ["atmos", "clock0", "clock1"]

    for k, v in result_dict.items():
        if k.startswith("ant"):
            for p in terms:
                for f, (u, c) in enumerate(conversion_factors.items()):
                    msg = f"{k} {p} t^{f}  {v[f"{p}_poly"][f]*c:.2f} ({v[f"{p}_poly_stderr"][f]*c:.2f}) {u}"
                    casalog.post(msg, priority="INFO")


def zenithdelaycal(
    vis: str,
    caltable: str,
    refant: str,
    mbdtable: str,
    field: str,
    timerange: str,
    antenna: str,
    scan: str,
    spw: str,
    polarization: str,
    elevation_minimum: float,
    clock_polynomial_order: int,
    atmospheric_polynomial_order: int,
    dispersive_polynomial_order: int,
    atmospheric_delay_model: str,
    plot_delay_solution: bool,
    per_pol_clock: bool,
):
    """
    Atmospheric zenith delay and clock separation
    :param vis: Name of input visibility file
    :param caltable: Name of output calibration table
    :param mbdtable: Calibration table with multi band delay solutions
    :param field: Field selection
    :param timerange: Time selection
    :param antenna: Antenna selection
    :param scan: Scan selection
    :param spw: Spectral window selection
    :param polarization: Polarization selection
    :param elevation_minimum: Minimum elevation to consider, in degrees
    :param clock_polynomial_order: Degree of the polynomial used to describe the time dependency of the clock. -1 turns off the clock fitting
    :param atmospheric_polynomial_order: Degree of the polynomial used to describe the time dependency of the atmospheric zenith delay
    :param dispersive_polynomial_order: Degree of the polynomial used to describe the time dependency of the dispersive delay (not implemented)
    :param atmospheric_delay_model: Model used to evaluate the airmass
    :param plot_delay_solution: Generate delay solution plots. The plots are saved to disk
    :param per_clock_pol: Compute a clock delay for each polarization
    :return: Output dictionary containing polynomial coefficients for
    zenith delay and clock error as a function of time.
    """
    dispersion_fit = False

    # Basic initialization
    casalog.origin("zenithdelaycal")
    input_parameters = _parse_and_build_input_dict(locals())

    # Data fetching
    input_parameters, data_dict = _build_master_data_dict(input_parameters)

    # Data fitting
    data_dict = _build_linalg_solving_matrix(input_parameters, data_dict)
    result_dict = _fit_delays_using_np_linalg(input_parameters, data_dict)

    _build_caltable(input_parameters, data_dict, result_dict)

    # Result reporting and visualization
    # _print_dict_types(result_dict, expand_arrays=True)
    _log_delays(result_dict)
    _plot_fit_against_data(input_parameters, data_dict, result_dict)

    return result_dict
