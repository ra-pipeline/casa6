#############################
## This is a private reference example of using CNGI to implement the hanning smooth task.
## It is NOT published as a public CASA task
##
## Can be deleted when no longer useful
#############################

import numpy as np
# from .mstools import write_history
from casatasks import casalog
import xarray
from .cngi_io import read_ms, write_ms, ms_selection


def hanningsmooth_cngi(vis, outputvis=None, keepmms=None, field=None, spw=None, scan=None, antenna=None, correlation=None,
                   timerange=None, intent=None, array=None, uvrange=None, observation=None, feed=None, datacolumn=None):
    """
    Hanning smooth frequency channel data to remove Gibbs ringing
    """
    if (outputvis is None) or (len(outputvis) == 0):
        outputvis = vis[:vis.rindex('.')] + '_out.ms'

    if (datacolumn is None) or (len(datacolumn) == 0) or ('all' in datacolumn.lower()):
        datacolumns = ['DATA', 'MODEL', 'CORRECTED', 'FLOAT_DATA', 'LAG_DATA']
    else:
        datacolumns = datacolumn.upper().split(',')

    casalog.origin('hanningsmooth_cngi')

    # open the MS
    # TBD: add FEED to the selection criteria
    mxds = read_ms(vis, subtables=False, chunks=[1,2], expand=False, spw=spw, field=field, time=timerange, baseline=antenna, scan=scan,
                   scanintent=intent, array=array, uvdist=uvrange, observation=observation, polarization=correlation)

    # extract just the main table partitions by DDI
    xds_list = [kk for kk in mxds.attrs if kk.startswith('xds')]

    datacolumns = [dc for dc in datacolumns if (len(xds_list) > 0) and (dc in mxds.attrs[xds_list[0]].data_vars)]
    if (len(xds_list) == 0) or (len(datacolumns) == 0):
        casalog.post("No visibility data found in selection, exiting", 'WARN')
        return
    else:
        # do this to preserve behavior of original hanningsmooth
        if (datacolumn is not None) and (datacolumn.upper() == 'CORRECTED') and (datacolumn.upper() not in mxds.attrs[xds_list[0]].data_vars):
            casalog.post('Input CORRECTED_DATA does not exist. Will use DATA', 'WARN')
            datacolumns = ['DATA']
        casalog.post('Will use datacolumn = %s' % ', '.join(datacolumns), 'DEBUG')
        casalog.post('Apply Hanning smoothing on data')

    # loop over each DDI and do the hanning smooth on each datacolumn
    window = xarray.DataArray(np.array([0.25, 0.5, 0.25]), dims=['window'])  # xarray.DataArray(np.hanning(3), dims=['window'])
    for xn in xds_list:
        xds = mxds.attrs[xn]
        for dc in datacolumns:
            # flag the data if possible
            flagged_xda = xds[dc].where(xds['FLAG'] == 0) if 'FLAG' in xds.data_vars else xds[dc]

            # create rolling window view of dataset along channel dimension
            rolling_xda = flagged_xda.rolling(dim={'chan': 3}, min_periods=1, center=True).construct('window')

            # apply chan smoothing to compatible variables
            xds[dc] = rolling_xda.dot(window).astype(xds[dc].dtype)  # .chunk({'chan':32})

        mxds.attrs[xn] = xds

    # write the MS to a new output file
    # this will trigger the DAG
    write_ms(mxds, outputvis, infile=vis, subtables=False, modcols=datacolumns, verbose=False)

    # 'DATA', 'FLAG'

    # Write history to output MS, not the input ms.
    # try:
    #    param_names = hanningsmooth.__code__.co_varnames[:hanningsmooth.__code__.co_argcount]
    #    vars = locals()
    #    param_vals = [vars[p] for p in param_names]
    #    casalog.post('Updating the history in the output', 'DEBUG1')
    #    write_history(mslocal, outputvis, 'hanningsmooth', param_names, param_vals, casalog)
    # except Exception as instance:
    #    casalog.post("*** Error \'%s\' updating HISTORY" % (instance),'WARN')


