import os
import warnings
import numpy as np

from casatasks import casalog
from casatools import calibrater
from . import correct_ant_posns as getantposns
from .jyperk import gen_factor_via_web_api, JyPerKReader4File

_cb = calibrater()

def getjyperkalma(
    vis = None,
    caltable =None, #outfile #+
    infile = 'None', #csv? final resort +
    endpoint = 'asdm', #+
    timeout: int = 180, #+
    retry: int = 3, #+
    retry_wait_time: int = 5, #+
    #parameter: None=None, # not need?
    spw = None, #not need?
    pol = None,
    backup_hosts = [], #+
    uniform = None,
):
    """
    Generate Jy/K calibration table.

    Parameters
    ----------
    vis : str
        MeasurementSet path
    caltable : str
        Output calibration table
    spw : str
        Spectral window selection
    infile : str or None
        Jy/K factor file. If None, query Web API.
    endpoint : str
        Jy/K DB endpoint: 'asdm', 'interpolation', or 'model-fit'
    timeout : int
        Web API timeout [sec]
    retry : int
        Number of retries for Web API
    retry_wait_time : int
        Wait time between retries [sec]
    uniform : bool
        Passed to specifycal
    """

        # validate arguments
    if (caltable == ''):
        raise ValueError('A caltable name must be specified')

    caltype = 'jyperk'

    if caltype == 'jyperk' and endpoint not in ['asdm', 'interpolation', 'model-fit']:
        raise ValueError('When the caltype is jyperk, endpoint must be one of asdm, interpolation or model-fit')

    if not ((type(vis) == str) and (os.path.exists(vis))):
        raise ValueError('Visibility data set not found - please verify the name')
    
    if not os.path.exists(vis):
        raise ValueError(f"Visibility data not found: {vis}")

    if endpoint not in ['asdm', 'interpolation', 'model-fit']:
        raise ValueError("endpoint must be 'asdm', 'interpolation', or 'model-fit'")

    try:
        # don't need scr col for this
        _cb.open(filename=vis, compress=False, addcorr=False, addmodel=False)

        specifycal_input_list = _gen_specifycal_input(
            vis=vis,
            spw=spw,
            endpoint=endpoint,
            infile=infile,
            timeout=timeout,
            retry=retry,
            retry_wait_time=retry_wait_time,
            backup_hosts=backup_hosts
        )
        for selection, param in specifycal_input_list:
            pol = _convert_to_pol_selection(polspec=selection['pol'])
            _cb.specifycal(caltable=caltable, time='', spw=selection['spw'],
                        caltype='amp', antenna=selection['antenna'], pol=pol,
                        parameter=param, infile='', uniform=uniform
                        )

    except UserWarning as instance:
        casalog.post('*** UserWarning *** %s' % instance, 'WARN')

    finally:
        _cb.close()


# Helpers
# --------------------------------------------------------------------

def _gen_specifycal_input(
    vis = None,
    spw = None,
    infile = 'None',
    endpoint = 'asdm',
    timeout = 180,
    retry = 3,
    retry_wait_time = 5,
    backup_hosts = [],
):
    """
    Yield (selection, parameter) pairs for specifycal.
    """

    factors = _get_jyperk_factors_with_fallback(
        vis=vis,
        spw=spw,
        infile=infile,
        endpoint=endpoint,
        timeout=timeout,
        retry=retry,
        retry_wait_time=retry_wait_time,
        backup_hosts=backup_hosts,
    )

    vis_key = os.path.basename(vis)
    factors = _extract_valid_factor(factors, vis_key)

    if not factors:
        raise RuntimeError("No valid Jy/K factors found for this MS")

    for factor in factors:
        selection = {
            'vis': factor[0],
            'antenna': factor[1],
            'spw': factor[2],
            'pol': factor[3],
        }

        # Jy/K → amplitude correction
        param = 1.0 / np.sqrt(float(factor[4]))

        yield selection, param

def _get_jyperk_factors_with_fallback(
    vis,
    spw,
    infile,
    endpoint,
    timeout,
    retry,
    retry_wait_time,
    backup_hosts,
):
    """
    Query Jy/K factors in the following order:
      1) JYPERKDB_URL (if available)
      2) backup_hosts (explicit task-side base URLs)
      3) infile
    """

    # --------------------------------------------------
    # 1. Environment variable (read-only check)
    # --------------------------------------------------
    env_url = os.environ.get("JYPERKDB_URL")
    if env_url:
        casalog.post(
            f"Trying Jy/K DB via JYPERKDB_URL={env_url}",
            "INFO"
        )
        try:
            factors = gen_factor_via_web_api(
                vis,
                spw=spw,
                endpoint=endpoint,
                timeout=timeout,
                retry=retry,
                retry_wait_time=retry_wait_time,
            )
            if factors:
                return factors
        except Exception as exc:
            casalog.post(
                f"Failed Jy/K DB via JYPERKDB_URL: {exc}",
                "WARN"
            )
    else:
        casalog.post(
                f"Failed Jy/K DB via JYPERKDB_URL.",
                "WARN"
            )

    # --------------------------------------------------
    # 2. Backup hosts (task-controlled base_url)
    # --------------------------------------------------
    if backup_hosts:
        for host in backup_hosts:
            casalog.post(
                f"Trying Jy/K DB backup host: {host}",
                "INFO"
            )
            try:
                factors = gen_factor_via_web_api(
                    vis,
                    spw=spw,
                    endpoint=endpoint,
                    timeout=timeout,
                    retry=retry,
                    retry_wait_time=retry_wait_time,
                    base_url=host,
                )
                if factors:
                    return factors
            except Exception as exc:
                casalog.post(
                    f"Failed Jy/K DB backup host {host}: {exc}",
                    "WARN"
                )

    # --------------------------------------------------
    # 3. Infile fallback
    # --------------------------------------------------
    if infile:
        casalog.post(
            f"Reading Jy/K factors from file: {infile}",
            "INFO"
        )
        reader = JyPerKReader4File(infile)
        return reader.get()

    # --------------------------------------------------
    # Nothing worked
    # --------------------------------------------------
    raise RuntimeError(
        "No Jy/K factors available: JYPERKDB_URL, backup_hosts, and infile all failed"
    )

def _extract_valid_factor(factors, vis_key):
    """Filter factors belonging to this MS."""
    return [f for f in factors if f[0] == vis_key]


def _convert_to_pol_selection(polspec: str) -> str:
    """
    Convert Jy/K polarization label to CASA pol selection.
    """
    if polspec in ('I', ''):
        return ''
    elif polspec in ('XX', 'YY', 'RR', 'LL'):
        return polspec[0]
    else:
        return ''
