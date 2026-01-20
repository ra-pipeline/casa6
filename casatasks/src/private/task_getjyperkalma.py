import os
import warnings
import numpy as np

from casatasks import casalog
from casatools import calibrater
from . import correct_ant_posns as getantposns
from .jyperk import gen_factor_via_web_api, JyPerKReader4File
from .eop import generate_eop

_cb = calibrater()

def getjyperkalma(
    vis: str, #+
    caltable: str, #outfile #+
    spw: str = '*', #not need?
    pol: int | None = None,
    infile: str | None = None, #csv? final resort +
    endpoint: str = 'asdm', #+
    timeout: int = 180, #+
    retry: int = 3, #+
    retry_wait_time: int = 5, #+
    parameter: None=None, # not need?
    backup_hosts = [], #+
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
            retry_wait_time=retry_wait_time
        )
        for selection, param in specifycal_input_list:
            pol = _convert_to_pol_selection(polspec=selection['pol'])
            _cb.specifycal(caltable=caltable, time='', spw=selection['spw'],
                        caltype='amp', antenna=selection['antenna'], pol=pol,
                        parameter=param, infile='', uniform=uniform)

    except UserWarning as instance:
        casalog.post('*** UserWarning *** %s' % instance, 'WARN')

    finally:
        _cb.close()


# --------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------

def _gen_specifycal_input(
    vis: str,
    spw: str,
    infile: str | None,
    endpoint: str,
    timeout: int,
    retry: int,
    retry_wait_time: int,
):
    """
    Yield (selection, parameter) pairs for specifycal.
    """

    if infile:
        reader = JyPerKReader4File(infile)
        factors = reader.get()
    else:
        factors = gen_factor_via_web_api(
            vis,
            spw=spw,
            endpoint=endpoint,
            timeout=timeout,
            retry=retry,
            retry_wait_time=retry_wait_time,
        )

    vis_key = os.path.basename(vis)
    factors = _extract_valid_factor(factors, vis_key)

    if not factors:
        raise RuntimeError("No Jy/K factors found for this MS")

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
