import re
import numpy as np
from pathlib import Path

from casatools import msmetadata, quanta, table

GAIN_CURVE_TYPES = {
    "POWER(ZA)": "ALTAZ",
    "POWER(EL)": "ELEV",
}


INT_TO_STOKES = {
    0: "Undefined",
    1: "I",
    2: "Q",
    3: "U",
    4: "V",
    5: "RR",
    6: "RL",
    7: "LR",
    8: "LL",
    9: "XX",
    10: "XY",
    11: "YX",
    12: "YY",
}

WRITE_MODES = ["interleave", "split", "antenna", "split-antenna"]


def _parse_inputs(
    vis: str,
    antab: str,
    overwrite: bool = False,
    write_tsys: bool = True,
    write_gc: bool = True,
    antenna: str = "",
    mode: str = "interleave",
) -> dict:
    """
    Organizes and parses the inputs into a dictionary.
    """
    input_dict = {}
    input_dict["vis"] = vis
    input_dict["antab"] = antab
    input_dict["overwrite"] = overwrite
    input_dict["write_tsys"] = write_tsys
    input_dict["write_gc"] = write_gc
    input_dict["antenna"] = antenna
    input_dict["mode"] = mode

    input_dict["pol_names"] = _parse_polarization(vis)
    parsed_vis_metadata = _parse_vis_metadata(
        vis=input_dict["vis"], antenna=input_dict["antenna"]
    )
    input_dict["antenna_ids"] = parsed_vis_metadata["antenna"]["antenna_ids"]
    input_dict["antenna_names"] = parsed_vis_metadata["antenna"]["antenna_names"]
    input_dict["spw_ids"] = parsed_vis_metadata["spw"]["spw_ids"]
    input_dict["nspws"] = parsed_vis_metadata["spw"]["nspws"]
    input_dict["spw_nu_min"] = parsed_vis_metadata["spw"]["spw_nu_min"]
    input_dict["spw_nu_max"] = parsed_vis_metadata["spw"]["spw_nu_max"]

    return input_dict


def _split_antenna_input(antenna: str = "") -> list:
    """
    Split a comma or semicolon separated string.

    Examples
    --------
    >>> _split_antenna_input("BR,FD,8;7,3")
    ["BR","FD","8","7","3"]
    """
    return re.split(r",|;", antenna.replace(" ", ""))


def _parse_vis_metadata(vis: str, antenna: str = "") -> dict:
    """
    Extract SPW and antenna information from the metadata of a MS.
    """

    # msmd is owned by this function.
    # It should be open and closed here.
    msmd = msmetadata()
    msmd.open(vis)
    antenna_dict = _parse_antenna(msmd=msmd, antenna=antenna)
    spw_dict = _parse_spws(msmd=msmd)
    msmd.close()
    msmd = None

    vis_dict = {
        "antenna": antenna_dict,
        "spw": spw_dict,
    }

    return vis_dict


def _parse_antenna(msmd: str, antenna: str = "") -> dict:
    """
    Parse a list of antennas into a dict of antenna IDs and names.

    Examples
    --------
    >>> _parse_antenna(msmd, "BR,FD,8;7,3")
    {"antenna_ids: [0,1,3,7,8],
     "antenna_names: ["BR","FD","KP","OV","PT"]
    }
    """
    antenna_ids = msmd.antennaids()
    # Keep vis open since we will use it.
    # msmd.close()

    _antenna_id_list = []

    if antenna == "":
        _antenna_id_list = antenna_ids
    else:
        input_antenna_list = _split_antenna_input(antenna)
        # Names -> IDs
        input_antenna_list_names = list(filter(str.isalpha, input_antenna_list))
        _antenna_id_list.extend(msmd.antennaids(input_antenna_list_names))
        # IDs -> IDs (exclude IDs not present in vis)
        input_antenna_list_ids = list(
            map(int, filter(str.isdecimal, input_antenna_list))
        )
        _antenna_id_list.extend(list(set(input_antenna_list_ids) & set(antenna_ids)))

    # Remove duplicates.
    antenna_id_list = list(set(_antenna_id_list))

    # Get names.
    antenna_names_list = msmd.antennanames(antenna_id_list)

    antenna_dict = {"antenna_ids": antenna_id_list, "antenna_names": antenna_names_list}

    return antenna_dict


def _parse_spws(msmd) -> dict:
    """
    Create a dictionary with SPW IDs, frequency edges (MHz) and number of SPWs.
    """

    nspw = msmd.nspw(includewvr=False)
    spw_ids = np.arange(0, nspw)
    spw_nu_min = np.empty(nspw, dtype=float)
    spw_nu_max = np.empty(nspw, dtype=float)
    for i, spw_id in enumerate(spw_ids):
        nu = msmd.chanfreqs(spw=spw_id, unit="MHz")
        spw_nu_min[i] = min(nu)
        spw_nu_max[i] = max(nu)

    spw_dict = {
        "spw_ids": spw_ids,
        "spw_nu_min": spw_nu_min,
        "spw_nu_max": spw_nu_max,
        "nspws": nspw,
    }

    return spw_dict


def _parse_polarization(vis: str) -> np.ndarray:
    """
    Makes an array of polarization names from the CORR_TYPE
    column of the POLARIZATION subtable. The array only contains
    a letter specifying the polarization type (e.g., "L" for
    left circular polarizaton), and does not include cross
    products (e.g., "RL" or "LR").

    Examples
    --------
    _parse_polarization(vis)
    >>> ["R", "L"]
    """

    tb_obj = table()
    tb_obj.open(f"{vis}/POLARIZATION")
    corr_types = tb_obj.getcol("CORR_TYPE")
    tb_obj.close()
    tb_obj = None
    vis_pols = np.array([INT_TO_STOKES[c[0]] for c in corr_types])
    pol_names = np.array([vp[0] for vp in vis_pols if len(set(vp)) == 1])
    return pol_names


def _validate_inputs(input_dict: dict) -> None:
    """
    Sanity checks on parsed user inputs.

    Raises
    ------
    ValueError
        If both write_tsys and write_gc are False.
        If write_tsys=True but there is no SYSCAL table in vis.
        If write_gc=True but there is no GAIN_CAL table in vis.
    RuntimeError
        If the antenna selection is null.
    IOError
        If the output antab file exists and overwrite=False.
    """

    # Check that there's something to do.
    if not input_dict["write_gc"] and not input_dict["write_tsys"]:
        raise ValueError(
            f"No output requested (write_tsys={input_dict['write_tsys']} and write_gc={input_dict['write_gc']})"
        )

    # Check that there are antennas selected.
    if len(input_dict["antenna_ids"]) == 0:
        raise RuntimeError(f"No antennas selected.")

    # Check that the requested data exists.
    if input_dict["write_gc"] and not Path(f"{input_dict['vis']}/GAIN_CURVE").is_dir():
        raise ValueError(
            f"Requested gain curve, but input vis does not have a GAIN_CURVE table."
        )
    if input_dict["write_tsys"] and not Path(f"{input_dict['vis']}/SYSCAL").is_dir():
        raise ValueError(
            f"Requested system temperature, but input vis does not have a SYSCAL table."
        )

    antab_path = Path(input_dict["antab"])
    if antab_path.is_file() and not input_dict["overwrite"]:
        raise IOError(
            f"ANTAB file ({input_dict['antab']}) exists and overwrite=False, cannot write output ANTAB. Set overwrite=True to overwrite."
        )
    elif antab_path.is_file() and input_dict["overwrite"]:
        # Remove an existing file.
        antab_path.unlink()
    # Check that antab is writable.
    with open(antab_path, "a") as out:
        pass
    antab_path.unlink()

    # Check that mode is known.
    if input_dict["mode"] not in WRITE_MODES:
        raise ValueError(
            f"Unknown mode ({input_dict['mode']}). Available modes {', '.join(WRITE_MODES)})"
        )


def _parse_data(input_dict: dict) -> dict:
    """
    Parse the contents of the SYSCAL and GAIN_CURVE tables.
    """
    data_dict = {}
    data_dict["syscal"] = _parse_syscal(
        vis=input_dict["vis"],
        antenna_ids=input_dict["antenna_ids"],
        antenna_names=input_dict["antenna_names"],
        nspws=input_dict["nspws"],
        spw_ids=input_dict["spw_ids"],
    )
    data_dict["gain_curve"] = _parse_gain_curve(
        vis=input_dict["vis"],
        antenna_ids=input_dict["antenna_ids"],
        antenna_names=input_dict["antenna_names"],
        nspws=input_dict["nspws"],
        spw_ids=input_dict["spw_ids"],
        spw_nu_min=input_dict["spw_nu_min"],
        spw_nu_max=input_dict["spw_nu_max"],
    )
    return data_dict


def _parse_syscal(
    vis: str, antenna_ids: list, antenna_names: list, nspws: int, spw_ids: list
) -> dict:
    """
    Parse the contents of the SYSCAL table.
    """
    # Read values from SYSCAL table.
    tb_obj = table()
    tb_obj.open(f"{vis}/SYSCAL")
    syscal_columns = tb_obj.colnames()
    syscal_mjd = tb_obj.getcol("TIME")
    syscal_mjd_unit = tb_obj.getcolkeyword("TIME", "QuantumUnits")[0]
    syscal_ant_id = tb_obj.getcol("ANTENNA_ID")
    syscal_spw_id = tb_obj.getcol("SPECTRAL_WINDOW_ID")
    syscal_tsys = tb_obj.getcol("TSYS")
    if "TSYS_FLAG" in syscal_columns:
        syscal_tsys_flag = tb_obj.getcol("TSYS_FLAG")
    else:
        syscal_tsys_flag = np.zeros_like(syscal_tsys, dtype=int)
    syscal_tsys_shape = tb_obj.getcolshapestring(columnname="TSYS")
    tb_obj.close()
    tb_obj = None

    # Are all the rows the same shape?
    homogeneous = len(set(syscal_tsys_shape)) == 1
    if homogeneous:
        syscal_tsys_shape = tuple(
            map(int, next(iter(set(syscal_tsys_shape))).strip("[]").split(","))
        )
    else:
        raise NotImplementedError("TSYS column is not homogeneous.")

    syscal_dict = {k: {} for k in antenna_names}

    for i, (antid, antname) in enumerate(zip(antenna_ids, antenna_names)):
        this_ant = syscal_ant_id == antid
        nrows = this_ant.sum()
        if nrows == 0:
            print(f"No system temperature for antenna {antname} (id: {antid})")
            continue
        # Only keep unique time stamps.
        syscal_ant_mjd = np.array(sorted(set(syscal_mjd[this_ant])))
        ntimes = len(syscal_ant_mjd)
        if ntimes == 0:
            raise print("No data for antenna {antname} (id: {antid})")
            continue

        datetime_dict = _time_to_dict(syscal_ant_mjd, unit=syscal_mjd_unit)

        # Check that there is data for every spw.
        if ntimes * nspws == nrows:
            # Store time in the ANTAB hh:mm:ss.ss format.
            syscal_dict[antname]["yearday"] = datetime_dict["yearday"]
            this_ant_hour = datetime_dict["hour"]
            this_ant_min = datetime_dict["min"]
            this_ant_s = datetime_dict["s"]
            syscal_dict[antname]["time"] = np.array(
                [
                    f"{hh:02}:{mm:02}:{ss:05.2f}"
                    for hh, mm, ss in zip(this_ant_hour, this_ant_min, this_ant_s)
                ]
            )
            # Store system temperature in an
            # array of shape [Ntime,Nspw,Npol].
            syscal_dict[antname]["tsys"] = np.empty(
                (
                    ntimes,
                    nspws,
                )
                + syscal_tsys_shape,
                dtype=float,
            )
            syscal_dict[antname]["flag"] = np.empty(
                (
                    ntimes,
                    nspws,
                )
                + syscal_tsys_shape,
                dtype=float,
            )
            for j, spwid in enumerate(spw_ids):
                for k in range(syscal_tsys_shape[0]):
                    syscal_dict[antname]["tsys"][:, j, k] = syscal_tsys[
                        k, this_ant & (syscal_spw_id == spwid)
                    ]
                    syscal_dict[antname]["flag"][:, j, k] = syscal_tsys_flag[
                        k, this_ant & (syscal_spw_id == spwid)
                    ]
                    # task_appendantab does not flag invalid values (<0 or 999.9).
                    # It does the change 999.9 -> -999.9, so anything negative should be invalid.
                    # Here, we'll flag those values, though this is not strictly necessary (if kept
                    # as they are, they should be considered invalid by the AIPS definition).
                    syscal_dict[antname]["flag"][
                        syscal_dict[antname]["tsys"][:, j, k] < 0, j, k
                    ] = 1
        else:
            raise NotImplementedError("Not all spws have data.")

    return syscal_dict


def _parse_gain_curve(
    vis: str,
    antenna_ids: list,
    antenna_names: list,
    nspws: int,
    spw_ids: list,
    spw_nu_min: list,
    spw_nu_max: list,
) -> dict:
    """
    Parse the contents of the GAIN_CURVE table.
    """
    # Read values from GAIN_CURVE table.
    tb_obj = table()
    tb_obj.open(f"{vis}/GAIN_CURVE")
    gc_mjd = tb_obj.getcol("TIME")
    gc_mjd_unit = tb_obj.getcolkeyword("TIME", "QuantumUnits")[0]
    gc_ant_id = tb_obj.getcol("ANTENNA_ID")
    gc_spw_id = tb_obj.getcol("SPECTRAL_WINDOW_ID")
    gc_type = tb_obj.getcol("TYPE")
    gc_numpoly = tb_obj.getcol("NUM_POLY")
    gc_gain = tb_obj.getvarcol("GAIN")
    gc_dpfu = tb_obj.getcol("SENSITIVITY")
    tb_obj.close()
    tb_obj = None

    gc_dict = {k: {} for k in antenna_names}

    for i, (antid, antname) in enumerate(zip(antenna_ids, antenna_names)):
        this_ant = gc_ant_id == antid
        nrows = this_ant.sum()
        if nrows == 0:
            print(f"No system temperature for antenna {antname} (id: {antid})")
            continue
        gc_ant_mjd = gc_mjd[this_ant]
        ntimes = len(set(gc_ant_mjd))
        if ntimes == 0:
            print("No data for antenna {antname} (id: {antid})")
            continue

        if ntimes * nspws == nrows:

            gc_dict[antname]["dpfu"] = gc_dpfu[:, this_ant].T
            gc_dict[antname]["nu_min"] = spw_nu_min[gc_spw_id[this_ant]]
            gc_dict[antname]["nu_max"] = spw_nu_max[gc_spw_id[this_ant]]
            _type = np.empty(nrows, dtype="<U9")
            for j, t in enumerate(gc_type[this_ant]):
                try:
                    _type[j] = GAIN_CURVE_TYPES[t]
                except KeyError as e:
                    raise ValueError(f"GAIN_CURVE TYPE not supported ({t}).")
            gc_dict[antname]["type"] = _type

            # Parse the gain curve polynomials.
            this_ant_rows = np.where(this_ant)[0]
            gc = []
            for row in this_ant_rows:
                _gc = gc_gain[f"r{row + 1}"]
                gc.append(_gc)
            gc_dict[antname]["poly"] = gc

    return gc_dict


def _time_to_dict(time, unit="s") -> dict:
    """
    Converts an array of MJD to a time tuple of arrays.
    """
    qa = quanta()
    q = qa.quantity(time, unitname=unit)
    keys = ["yearday", "hour", "min", "s", "sec", "msec"]
    dtypes = [int, int, int, float, int, int]
    datetime_dict = {k: np.empty(len(time), dtype=int) for k, d in zip(keys, dtypes)}
    for i, t in enumerate(q["value"]):
        sd = qa.splitdate({"value": t, "unit": q["unit"]})
        for k in datetime_dict.keys():
            datetime_dict[k][i] = sd[k]

    return datetime_dict


# Using numpy is ~100 faster than quantity.
# However, there are differences in the results.
# Trust casacore.
# def mjd_to_datetime(mjd, unit="s"):
#    """
#    """
#    mjd_epoch = np.datetime64("1858-11-17")
#    mjd_int = np.array(mjd, dtype=int)
#    delta = mjd_int.astype(f"timedelta64[{unit}]")
#    return mjd_epoch + delta
#
#
# def datetime_to_dict(datetime) -> dict:
#    """
#    """
#
#    # We always need the day of the year.
#    days = (datetime - datetime.astype('datetime64[Y]')).astype("timedelta64[D]") + 1
#    # And the hours.
#    hours = (datetime - datetime.astype('datetime64[D]')).astype("timedelta64[h]")
#    minutes = (datetime - datetime.astype('datetime64[h]')).astype("timedelta64[m]")
#    seconds = (datetime - datetime.astype('datetime64[m]')).astype("timedelta64[s]")
#    milliseconds = (datetime - datetime.astype('datetime64[s]')).astype("timedelta64[ms]")
#
#    time_dict = {"doy": days,
#                 "hours": hours,
#                 "minutes": minutes,
#                 "seconds": seconds,
#                 "milliseconds": milliseconds,
#    }
#
#    return time_dict


def _make_header(vis: str) -> list:
    """
    Header for the resulting ANTAB file(s).
    """
    header = [
        "! Generated by CASA exportantab\n",
        f"! from {vis}\n",
        "! If you find any issues, please submit a bug report.\n",
    ]

    return header


def _make_tsys_index(pol_names, spw_ids) -> str:
    """
    Creates an INDEX row given spectral windows and polarizations.
    """
    _index = []
    for p in pol_names:
        for s in spw_ids:
            # ANTAB uses AIPS IF numbering IF = SPW + 1
            _index.append(f"'{p}{s + 1}'")
    return ", ".join(_index)


def _make_tsys_antab(
    syscal_dict: dict, pol_names: np.ndarray, spw_ids: np.ndarray
) -> dict:
    """
    Creates a list of lines for the TSYS group for each antenna.
    """
    tsys_antab = {}
    for antenna in syscal_dict.keys():
        tsys_antab[antenna] = []
        tsys_antab[antenna].append(f"! TSYS for {antenna}\n")
        index = _make_tsys_index(pol_names, spw_ids)
        tsys_antab[antenna].append(f"TSYS {antenna} FT = 1.0\n")
        tsys_antab[antenna].append(f"INDEX={index}\n")
        tsys_antab[antenna].append("/\n")
        for row, tsys in enumerate(syscal_dict[antenna]["tsys"]):
            yearday = syscal_dict[antenna]["yearday"][row]
            time = syscal_dict[antenna]["time"][row]
            tsys_vals = " ".join(format(x, ".2f") for x in tsys.T.flatten())
            tsys_antab[antenna].append(f"{yearday} {time} {tsys_vals}\n")
        tsys_antab[antenna].append("/\n")

    return tsys_antab


def _make_gc_antab(gc_dict: dict, spw_ids: np.ndarray, pol_names: np.ndarray) -> dict:
    """
    Creates a list of lines for the GAIN group for each antenna.
    """
    gc_antab = {}
    for antenna in gc_dict.keys():
        gc_antab[antenna] = []
        gc_antab[antenna].append(f"! GAIN for {antenna}\n")
        for i, dpfu in enumerate(gc_dict[antenna]["dpfu"]):
            gctype = gc_dict[antenna]["type"][i]
            _dpfu = ",".join(format(x, ".2f") for x in dpfu)
            nu_min = gc_dict[antenna]["nu_min"][i]
            nu_max = gc_dict[antenna]["nu_max"][i]
            freq = f"{nu_min:.2f},{nu_max:.2f}"
            poly = f",".join(
                format(x[0], ".4g") for x in gc_dict[antenna]["poly"][i][0]
            )
            comment = f"SPW={spw_ids[i]}"
            line = f"GAIN {antenna} {gctype} DPFU = {_dpfu} FREQ = {freq} POLY = {poly} / ! {comment}\n"
            gc_antab[antenna].append(line)
        gc_antab[antenna].append("/\n")

    return gc_antab


def _write_antab(
    antab: str, header: list, tsys_antab: dict, gc_antab: dict, mode: str = "interleave"
) -> None:
    """ """
    if mode == "interleave":
        with open(antab, "w") as out:
            for line in header:
                out.write(line)
        _write_antab_interleaved(antab=antab, tsys_antab=tsys_antab, gc_antab=gc_antab)
    elif mode == "split":
        _write_antab_split(
            antab=antab, tsys_antab=tsys_antab, gc_antab=gc_antab, header=header
        )
    elif mode == "antenna":
        _write_antab_antenna(
            antab=antab, tsys_antab=tsys_antab, gc_antab=gc_antab, header=header
        )
    elif mode == "split-antenna":
        _write_antab_splitantenna(
            antab=antab, tsys_antab=tsys_antab, gc_antab=gc_antab, header=header
        )


def _write_antab_interleaved(antab: str, tsys_antab: dict, gc_antab: dict) -> None:
    """
    Write SYSCAL and GAIN_CURVE to a single ANTAB file.
    """
    if tsys_antab is not None:
        antennas = tsys_antab.keys()
    else:
        antennas = gc_antab.keys()

    with open(antab, "a") as out:
        for antenna in antennas:
            out.write(f"! Antenna {antenna} {'#' * 64}\n")
            if gc_antab is not None:
                for gc_line in gc_antab[antenna]:
                    out.write(gc_line)
            if tsys_antab is not None:
                for tsys_line in tsys_antab[antenna]:
                    out.write(tsys_line)


def _write_antab_split(
    antab: str, tsys_antab: dict, gc_antab: dict, header: list
) -> None:
    """
    Write SYSCAL and/or GAIN_CURVE to separate ANTAB files.
    """
    if tsys_antab is not None:
        antennas = tsys_antab.keys()
        antab_tsys_filename = f"{antab}.tsys"
        with open(antab_tsys_filename, "w") as out:
            for line in header:
                out.write(line)
            for antenna in antennas:
                out.write(f"! Antenna {antenna} {'#' * 64}\n")
                for tsys_line in tsys_antab[antenna]:
                    out.write(tsys_line)

    if gc_antab is not None:
        antennas = gc_antab.keys()
        antab_gc_filename = f"{antab}.gc"
        with open(antab_gc_filename, "w") as out:
            for line in header:
                out.write(line)
            for antenna in antennas:
                out.write(f"! Antenna {antenna} {'#' * 64}\n")
                for gc_line in gc_antab[antenna]:
                    out.write(gc_line)


def _write_antab_antenna(
    antab: str, tsys_antab: dict, gc_antab: dict, header: list
) -> None:
    """
    Write SYSCAL and GAIN_CURVE to one file for each antenna.
    """
    if tsys_antab is not None:
        antennas = tsys_antab.keys()
    else:
        antennas = gc_antab.keys()

    for antenna in antennas:
        antab_filename = f"{antab}.{antenna}"
        with open(antab_filename, "w") as out:
            for line in header:
                out.write(line)
            out.write(f"! Antenna {antenna} {'#' * 64}\n")
            if gc_antab is not None:
                for gc_line in gc_antab[antenna]:
                    out.write(gc_line)
            if tsys_antab is not None:
                for tsys_line in tsys_antab[antenna]:
                    out.write(tsys_line)


def _write_antab_splitantenna(
    antab: str, tsys_antab: dict, gc_antab: dict, header: list
) -> None:
    """
    Write SYSCAL and GAIN_CURVE to separate files for each antenna.
    """
    if tsys_antab is not None:
        antennas = tsys_antab.keys()
        for antenna in antennas:
            antab_filename = f"{antab}.tsys.{antenna}"
            with open(antab_filename, "w") as out:
                for line in header:
                    out.write(line)
                out.write(f"! Antenna {antenna} {'#' * 64}\n")
                for tsys_line in tsys_antab[antenna]:
                    out.write(tsys_line)

    if gc_antab is not None:
        antennas = gc_antab.keys()
        for antenna in antennas:
            antab_filename = f"{antab}.gc.{antenna}"
            with open(antab_filename, "a") as out:
                out.write(f"! Antenna {antenna} {'#' * 64}\n")
                for gc_line in gc_antab[antenna]:
                    out.write(gc_line)


def _write_data(
    antab: str,
    vis: str,
    syscal_dict: dict,
    gc_dict: dict,
    pol_names: list,
    spw_ids: list,
    write_tsys: bool = True,
    write_gc: bool = True,
    overwrite: bool = False,
    mode: str = "interleave",
) -> None:
    """
    Organizes the system temperature and gain curve dictionaries into
    dictionaries with lists of strings representing the lines of the output
    ANTAB file(s) and writes them to disk.
    """
    antab_output = []
    header = _make_header(vis)
    if write_tsys:
        tsys_antab = _make_tsys_antab(
            syscal_dict=syscal_dict, pol_names=pol_names, spw_ids=spw_ids
        )
    else:
        tsys_antab = None
    if write_gc:
        gc_antab = _make_gc_antab(gc_dict=gc_dict, pol_names=pol_names, spw_ids=spw_ids)
    else:
        gc_antab = None

    _write_antab(
        antab=antab, header=header, tsys_antab=tsys_antab, gc_antab=gc_antab, mode=mode
    )

    return tsys_antab


def exportantab(
    vis: str,
    antab: str,
    overwrite: bool,
    write_tsys: bool,
    write_gc: bool,
    antenna: str,
    mode: str,
) -> None:
    """
    Export system temperature and gain curve to ANTAB format.
    """

    input_dict = _parse_inputs(
        vis, antab, overwrite, write_tsys, write_gc, antenna, mode
    )
    _validate_inputs(input_dict)
    data_dict = _parse_data(input_dict)
    tsys_antab = _write_data(
        antab=input_dict["antab"],
        vis=input_dict["vis"],
        syscal_dict=data_dict["syscal"],
        gc_dict=data_dict["gain_curve"],
        pol_names=input_dict["pol_names"],
        spw_ids=input_dict["spw_ids"],
        write_tsys=input_dict["write_tsys"],
        write_gc=input_dict["write_gc"],
        overwrite=input_dict["overwrite"],
        mode=input_dict["mode"],
    )
