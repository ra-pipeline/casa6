#  CASA Next Generation Infrastructure
#  Copyright (C) 2021 AUI, Inc. Washington DC, USA
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

#################################
# Helper File
#
# Not exposed in API
#
#################################
import os
from numcodecs import Blosc
import pandas as pd
import xarray
import numpy as np
from itertools import cycle
import warnings
import time
import dask.array
import dask.delayed
from casacore import tables
from casatools import table as tb

warnings.filterwarnings('ignore', category=FutureWarning)

# TODO: python-casacore dependency is needed here
# Problems with the table tool:
#     - inflates data sizes by reading everything as 64-bit float / 128-bit complex,
#     - segfaults when used in dask delayed objects with non-locking reads
#     - row access not available, segfaults on column access for some test data



########################################################
# helper for reading time columns to datetime format
# pandas datetimes are referenced against a 0 of 1970-01-01
# CASA's modified julian day reference time is (of course) 1858-11-17
# this requires a correction of 3506716800 seconds which is hardcoded to save time
def convert_time(rawtimes):
    correction = 3506716800.0
    return pd.to_datetime(np.array(rawtimes) - correction, unit='s').values
    #dt = pd.to_datetime(np.atleast_1d(rawtimes) - correction, unit='s').values
    #if len(np.array(rawtimes).shape) == 0: dt = dt[0]
    #return dt


##################################################################
# copies mxds and replaces specified vis partition with new xds
def mxds_copier(mxds, vis, xds):
    txds = mxds.copy()
    txds.attrs[vis] = xds
    return txds


##################################################################
# takes a list of visibility xarray datasets and packages them as a dataset of datasets
# xds_list is a list of tuples (name, xds)
def vis_xds_packager(xds_list):
    mxds = xarray.Dataset(attrs=dict(xds_list))

    coords = {}
    if 'ANTENNA' in mxds.attrs:
        coords['antenna_ids'] = mxds.ANTENNA.d0.values
        coords['antennas'] = xarray.DataArray(mxds.ANTENNA.NAME.values, dims=['antenna_ids'])
    if 'FIELD' in mxds.attrs:
        coords['field_ids'] = mxds.FIELD.d0.values
        coords['fields'] = xarray.DataArray(mxds.FIELD.NAME.values, dims=['field_ids'])
    if 'FEED' in mxds.attrs:
        coords['feed_ids'] = mxds.FEED.feed_id.values
    if 'OBSERVATION' in mxds.attrs:
        coords['observation_ids'] = mxds.OBSERVATION.d0.values
        coords['observations'] = xarray.DataArray(mxds.OBSERVATION.PROJECT.values, dims=['observation_ids'])
    if 'POLARIZATION' in mxds.attrs:
        coords['polarization_ids'] = mxds.POLARIZATION.d0.values
    if 'SOURCE' in mxds.attrs:
        coords['source_ids'] = mxds.SOURCE.source_id.values
        coords['sources'] = xarray.DataArray(mxds.SOURCE.NAME.values, dims=['source_ids'])
    if 'SPECTRAL_WINDOW' in mxds.attrs:
        coords['spw_ids'] = mxds.SPECTRAL_WINDOW.d0.values
    if 'STATE' in mxds.attrs:
        coords['state_ids'] = mxds.STATE.d0.values

    mxds = mxds.assign_coords(coords)

    return mxds



##################################################################
# read casacore table format in to memory
##################################################################
def read_simple_table(infile, subtable='', timecols=None, ignore=None):
    if timecols is None: timecols = []
    if ignore is None: ignore = []

    tb_tool = tables.table(os.path.join(infile, subtable), readonly=True, lockoptions={'option': 'usernoread'}, ack=False)
    if tb_tool.nrows() == 0:
        tb_tool.close()
        return xarray.Dataset()

    # save table and column keywords so they can be added as attributes later
    kwd = tb_tool.getkeywords()
    attrs = dict([(kk.lower(), kwd[kk]) for kk in kwd if kk.upper() not in os.listdir(infile)])
    for col in tb_tool.colnames():
        kwd = tb_tool.getcolkeywords(col)
        attrs.update(dict([('%s_%s' % (col.lower(), kk.lower()), kwd[kk]) for kk in kwd]))

    dims = ['d%i' % ii for ii in range(20)]
    cols = tb_tool.colnames()
    mvars, mcoords, xds = {}, {}, xarray.Dataset()

    tr = tb_tool.row(ignore, exclude=True)[:]

    # extract data for each col
    for col in cols:
        if (col in ignore) or (not tb_tool.iscelldefined(col,0)): continue
        if tb_tool.coldatatype(col) == 'record': continue   # not supported

        try:
            data = np.stack([rr[col] for rr in tr])
            if isinstance(tr[0][col], dict):
                data = np.stack([rr[col]['array'].reshape(rr[col]['shape']) if len(rr[col]['array']) > 0 else np.array(['']) for rr in tr])
        except:
            # sometimes the columns are variable, so we need to standardize to the largest sizes
            if len(np.unique([isinstance(rr[col], dict) for rr in tr])) > 1: continue   # can't deal with this case
            mshape = np.array(np.max([np.array(rr[col]).shape for rr in tr], axis=0))
            data = np.stack([np.pad(rr[col] if len(rr[col]) > 0 else np.array(rr[col]).reshape(np.arange(len(mshape))*0),
                                    [(0, ss) for ss in mshape - np.array(rr[col]).shape], 'constant', constant_values=np.nan) for rr in tr])

        if len(data) == 0: continue
        if col in timecols: convert_time(data)
        if col.upper().endswith('_ID'):
            mcoords[col.lower()] = xarray.DataArray(data, dims=['d%i_%i' % (di, ds) for di, ds in enumerate(np.array(data).shape)])
        else:
            mvars[col.upper()] = xarray.DataArray(data, dims=['d%i_%i'%(di,ds) for di, ds in enumerate(np.array(data).shape)])

    xds = xarray.Dataset(mvars, coords=mcoords)
    xds = xds.rename(dict([(dv, dims[di]) for di, dv in enumerate(xds.dims)]))
    attrs['bad_cols'] = list(np.setdiff1d([dv.lower() for dv in tb_tool.colnames()], [dv.lower() for dv in list(xds.data_vars)+list(xds.coords)]))
    xds = xds.assign_attrs(attrs)
    tb_tool.close()

    return xds




#######################################################
# helper function extract data chunk for each col
# this is fed to dask.delayed
def read_col_chunk(ts_taql, col, cshape, tidxs, bidxs, didxs, d1, d2):
    ts_tb = tables.taql(ts_taql)
    if (len(cshape) == 2) or (col == 'UVW'):  # all the scalars and UVW
        data = np.array(ts_tb.getcol(col, 0, -1))
    elif len(cshape) == 3:  # WEIGHT, SIGMA
        data = ts_tb.getcolslice(col, d1[0], d1[1], [], 0, -1)
    elif len(cshape) == 4:  # DATA and FLAG
        data = ts_tb.getcolslice(col, (d1[0], d2[0]), (d1[1], d2[1]), [], 0, -1)

    # full data is the maximum of the data shape and chunk shape dimensions
    fulldata = np.full(cshape, np.nan, dtype=data.dtype)
    if len(didxs) > 0: fulldata[tidxs[didxs], bidxs[didxs]] = data[didxs]
    ts_tb.close()
    return fulldata



#####################################################################
def read_main_table(infile, subsel=0, ignore=None, chunks=(400, 200, 100, 2)):
    if ignore is None: ignore = []

    # select just the specified ddi
    tb_tool = tables.taql('select * from %s where DATA_DESC_ID = %i' % (infile, subsel))
    if tb_tool.nrows() == 0:
        tb_tool.close()
        return xarray.Dataset()

    # save table and column keywords so they can be added as attributes later
    kwd = tb_tool.getkeywords()
    attrs = dict([(kk.lower(), kwd[kk]) for kk in kwd if kk.upper() not in os.listdir(infile)])
    for col in tb_tool.colnames():
        kwd = tb_tool.getcolkeywords(col)
        attrs.update(dict([('%s_%s' % (col.lower(), kk.lower()), kwd[kk]) for kk in kwd]))

    # main table uses time x (antenna1,antenna2)
    ant1, ant2 = tb_tool.getcol('ANTENNA1',0,-1), tb_tool.getcol('ANTENNA2', 0, -1)
    baselines = np.array([str(ll[0]).zfill(3)+'_'+str(ll[1]).zfill(3) for ll in np.unique(np.hstack([ant1[:,None], ant2[:,None]]), axis=0)])

    dims, cols = ['time','baseline','chan','pol'], tb_tool.colnames()
    tvars, mcoords, xds = {}, {}, xarray.Dataset()

    cshapes = [np.array(tb_tool.getcell(col,0)).shape for col in cols if tb_tool.iscelldefined(col,0)]
    chan_cnt, pol_cnt = [(cc[0],cc[1]) for cc in cshapes if len(cc) == 2][0]

    ts_tb = tables.taql('select DISTINCT TIME from %s where DATA_DESC_ID = %i' % (infile, subsel))
    utimes = np.unique(ts_tb.getcol('TIME',0,-1))
    tol = np.diff(utimes).min()/4  # add a tol around the time ranges returned by taql
    ts_tb.close()

    # loop over time chunks
    for tc in range(0, len(utimes), chunks[0]):
        times = (utimes[tc]-tol, utimes[min(len(utimes)-1, tc+chunks[0]-1)]+tol)
        ctlen = min(len(utimes), tc+chunks[0]) - tc  # chunk time length
        bvars = {}

        # loop over baseline chunks
        for bc in range(0, len(baselines), chunks[1]):
            blines = (baselines[bc], baselines[min(len(baselines)-1, bc+chunks[1]-1)])
            cblen = min(len(baselines) - bc, chunks[1])

            # read the specified chunk of data
            #def read_chunk(infile, subsel, times, blines, chans, pols):
            dtql = 'DATA_DESC_ID = %i' % subsel
            ttql = 'TIME BETWEEN %f and %f' % times
            atql = 'ANTENNA1 BETWEEN %i and %i' % (int(blines[0].split('_')[0]), int(blines[1].split('_')[0]))
            ts_taql = 'select * from %s where %s AND %s AND %s' % (infile, dtql, ttql, atql)
            ts_tb = tables.taql(ts_taql)

            tidxs = np.searchsorted(utimes, ts_tb.getcol('TIME', 0, -1)) - tc
            ts_ant1, ts_ant2 = ts_tb.getcol('ANTENNA1', 0, -1), ts_tb.getcol('ANTENNA2', 0, -1)
            ts_bases = [str(ll[0]).zfill(3) + '_' + str(ll[1]).zfill(3) for ll in np.hstack([ts_ant1[:, None], ts_ant2[:, None]])]
            bidxs = np.searchsorted(baselines, ts_bases) - bc

            # some antenna 2's will be out of bounds for this chunk, store rows that are in bounds
            didxs = np.where((bidxs >= 0) & (bidxs < min(chunks[1], len(baselines)-bc)))[0]

            # loop over each column and create delayed dask arrays
            for col in cols:
                if (col in ignore + ['TIME']) or (not tb_tool.iscelldefined(col, 0)): continue
                if col not in bvars: bvars[col] = []

                cdata = tb_tool.getcol(col, 0, 1)[0]
                if len(cdata.shape) == 0:
                    delayed_array = dask.delayed(read_col_chunk)(ts_taql, col, (ctlen, cblen), tidxs, bidxs, didxs, None, None)
                    bvars[col] += [dask.array.from_delayed(delayed_array, (ctlen, cblen), cdata.dtype)]

                elif col == 'UVW':
                    delayed_array = dask.delayed(read_col_chunk)(ts_taql, col, (ctlen, cblen, 3), tidxs, bidxs, didxs, None, None)
                    bvars[col] += [dask.array.from_delayed(delayed_array, (ctlen, cblen, 3), cdata.dtype)]

                elif len(cdata.shape) == 1:
                    pol_list = []
                    dd = 2 if cdata.shape == chan_cnt else 3
                    for pc in range(0, cdata.shape[0], chunks[dd]):
                        pols = (pc, min(cdata.shape[0], pc + chunks[dd]) - 1)
                        cshape = (ctlen, cblen,) + (pols[1]-pols[0]+1,)
                        delayed_array = dask.delayed(read_col_chunk)(ts_taql, col, cshape, tidxs, bidxs, didxs, pols, None)
                        pol_list += [dask.array.from_delayed(delayed_array, cshape, cdata.dtype)]
                    bvars[col] += [dask.array.concatenate(pol_list, axis=2)]

                elif len(cdata.shape) == 2:
                    chan_list = []
                    for cc in range(0, cdata.shape[0], chunks[2]):
                        chans = (cc, min(cdata.shape[0],cc+chunks[2])-1)
                        pol_list = []
                        for pc in range(0, cdata.shape[1], chunks[3]):
                            pols = (pc, min(cdata.shape[1], pc+chunks[3])-1)
                            cshape = (ctlen, cblen,) + (chans[1]-chans[0]+1, pols[1]-pols[0]+1)
                            delayed_array= dask.delayed(read_col_chunk)(ts_taql, col, cshape, tidxs, bidxs, didxs, chans, pols)
                            pol_list += [dask.array.from_delayed(delayed_array, cshape, cdata.dtype)]
                        chan_list += [dask.array.concatenate(pol_list, axis=3)]
                    bvars[col] += [dask.array.concatenate(chan_list, axis=2)]
            ts_tb.close()

        # now concat all the dask chunks from each baseline
        for kk in bvars.keys():
            if len(bvars[kk]) == 0: continue
            if kk not in tvars: tvars[kk] = []
            tvars[kk] += [dask.array.concatenate(bvars[kk], axis=1)]

    # now concat all the dask chunks from each time to make the xds
    mvars = {}
    for kk in tvars.keys():
        if kk == 'UVW':
            mvars[kk.upper()] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:2] + ['uvw_index'])
        elif len(tvars[kk][0].shape) == 3 and (tvars[kk][0].shape[-1] == pol_cnt):
            mvars[kk.upper()] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:2] + ['pol'])
        elif len(tvars[kk][0].shape) == 3 and (tvars[kk][0].shape[-1] == chan_cnt):
            mvars[kk.upper()] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:2] + ['chan'])
        else:
            mvars[kk.upper()] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:len(tvars[kk][0].shape)])

    mcoords['time'] = xarray.DataArray(convert_time(utimes), dims=['time'])
    mcoords['baseline'] = xarray.DataArray(np.arange(len(baselines)), dims=['baseline'])
    xds = xarray.Dataset(mvars, coords=mcoords).assign_attrs(attrs)
    tb_tool.close()

    return xds



#####################################################################
def read_pointing_table(infile, chunks=(100, 100, 20, 20)):
    tb_tool = tables.taql('select * from %s' % infile)
    if tb_tool.nrows() == 0:
        tb_tool.close()
        return xarray.Dataset()

    # save table and column keywords so they can be added as attributes later
    kwd = tb_tool.getkeywords()
    attrs = dict([(kk.lower(), kwd[kk]) for kk in kwd if kk.upper() not in os.listdir(infile)])
    for col in tb_tool.colnames():
        kwd = tb_tool.getcolkeywords(col)
        attrs.update(dict([('%s_%s' % (col.lower(), kk.lower()), kwd[kk]) for kk in kwd]))

    # pointing table uses time x antenna_id
    baselines = np.unique(tb_tool.getcol('ANTENNA_ID',0,-1))

    dims, cols = ['time','antenna_id','d2','d3'], tb_tool.colnames()
    tvars, mcoords, xds = {}, {}, xarray.Dataset()

    ts_tb = tables.taql('select DISTINCT TIME from %s' % infile)
    utimes = np.unique(ts_tb.getcol('TIME',0,-1))
    tol = np.diff(utimes).min()/4  # add a tol around the time ranges returned by taql
    ts_tb.close()

    # loop over time chunks
    for tc in range(0, len(utimes), chunks[0]):
        times = (utimes[tc]-tol, utimes[min(len(utimes)-1, tc+chunks[0]-1)]+tol)
        ctlen = min(len(utimes), tc+chunks[0]) - tc  # chunk time length
        bvars = {}

        # loop over antenna_id chunks
        for bc in range(0, len(baselines), chunks[1]):
            blines = (baselines[bc], baselines[min(len(baselines)-1, bc+chunks[1]-1)])
            cblen = min(len(baselines) - bc, chunks[1])

            # read the specified chunk of data
            ttql = 'TIME BETWEEN %f and %f' % times
            atql = 'ANTENNA_ID BETWEEN %i and %i' % blines
            ts_taql = 'select * from %s where %s AND %s' % (infile, ttql, atql)
            ts_tb = tables.taql(ts_taql)

            tidxs = np.searchsorted(utimes, ts_tb.getcol('TIME', 0, -1)) - tc
            bidxs = np.searchsorted(baselines, ts_tb.getcol('ANTENNA_ID', 0, -1)) - bc
            didxs = np.arange(len(bidxs))

            # loop over each column and create delayed dask arrays
            for col in cols:
                if (col in ['TIME', 'ANTENNA_ID']) or (not tb_tool.iscelldefined(col, 0)): continue
                if col not in bvars: bvars[col] = []

                cdata = tb_tool.getcol(col, 0, 1)[0]
                if isinstance(cdata, str): cdata = np.array(cdata)
                if len(cdata.shape) == 0:
                    delayed_array = dask.delayed(read_col_chunk)(ts_taql, col, (ctlen, cblen), tidxs, bidxs, didxs, None, None)
                    bvars[col] += [dask.array.from_delayed(delayed_array, (ctlen, cblen), cdata.dtype)]

                elif len(cdata.shape) == 2:
                    d1_list = []
                    for cc in range(0, cdata.shape[0], chunks[2]):
                        d1s = (cc, min(cdata.shape[0],cc+chunks[2])-1)
                        d2_list = []
                        for pc in range(0, cdata.shape[1], chunks[3]):
                            d2s = (pc, min(cdata.shape[1], pc+chunks[3])-1)
                            cshape = (ctlen, cblen,) + (d1s[1]-d1s[0]+1, d2s[1]-d2s[0]+1)
                            delayed_array= dask.delayed(read_col_chunk)(ts_taql, col, cshape, tidxs, bidxs, didxs, d1s, d2s)
                            d2_list += [dask.array.from_delayed(delayed_array, cshape, cdata.dtype)]
                        d1_list += [dask.array.concatenate(d2_list, axis=3)]
                    bvars[col] += [dask.array.concatenate(d1_list, axis=2)]
            ts_tb.close()

        # now concat all the dask chunks from each baseline
        for kk in bvars.keys():
            if len(bvars[kk]) == 0: continue
            if kk not in tvars: tvars[kk] = []
            tvars[kk] += [dask.array.concatenate(bvars[kk], axis=1)]

    # now concat all the dask chunks from each time to make the xds
    mvars = {}
    for kk in tvars.keys():
        mvars[kk.upper()] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:len(tvars[kk][0].shape)])

    mcoords['time'] = xarray.DataArray(convert_time(utimes), dims=['time'])
    mcoords['antenna_id'] = xarray.DataArray(np.arange(len(baselines)), dims=['antenna_id'])
    xds = xarray.Dataset(mvars, coords=mcoords).assign_attrs(attrs)
    tb_tool.close()

    return xds




#####################################################################
def read_ms(infile, ddis=None, ignore=None, chunks=(400, 400, 64, 2)):
    """
    Read legacy format MS to xarray Visibility Dataset

    The MS is partitioned by DDI, which guarantees a fixed data shape per partition. This results in separate xarray
    dataset (xds) partitions contained within a main xds (mxds).

    Parameters
    ----------
    infile : str
        Input MS filename
    ddis : int or list
        Specific DDIs to read. DDI's are integer values, or use 'global' string for subtables. Leave as None to read entire MS
    ignore : str or list
        Subtables to ignore (case sensitive and generally all uppercase). This is useful if a particular subtable is causing errors
        or is very large and slowing down reads. Default is None
    chunks: 4-D tuple of ints
        Shape of desired chunking in the form of (time, baseline, channel, polarization). Larger values reduce the number of chunks and
        speed up the reads at the cost of more memory. Chunk size is the product of the four numbers. Default is (400, 400, 64, 2). None
        disables re-chunking and returns native chunk size from table row reads

    Returns
    -------
    xarray.core.dataset.Dataset
      Main xarray dataset of datasets for this visibility set
    """
    import warnings
    warnings.filterwarnings('ignore', category=FutureWarning)

    if ignore is None: ignore = []
    ignore = list(np.atleast_1d(ignore))

    # parse filename to use
    infile = os.path.expanduser(infile)

    # we need the spectral window, polarization, and data description tables for processing the main table
    spw_xds = read_simple_table(os.path.join(infile,'SPECTRAL_WINDOW'))
    pol_xds = read_simple_table(os.path.join(infile,'POLARIZATION'))
    ddi_xds = read_simple_table(os.path.join(infile,'DATA_DESCRIPTION'))

    # let's assume that each DATA_DESC_ID (ddi) is a fixed shape that may differ from others
    # form a list of ddis to process, each will be placed it in its own xarray dataset and partition
    if ddis is None:
        ddis = list(ddi_xds['d0'].values) + ['global']
    else:
        ddis = np.atleast_1d(ddis)
    xds_list = []

    ignorecols = ['FLAG_CATEGORY', 'FLAG_ROW', 'DATA_DESC_ID']

    ####################################################################
    # process each selected DDI from the input MS, assume a fixed shape within the ddi (should always be true)
    # each DDI is written to its own subdirectory under the parent folder
    for ddi in ddis:
        if ddi == 'global': continue  # handled afterwards
        ddi = int(ddi)

        xds = read_main_table(infile, subsel=ddi, ignore=ignorecols, chunks=chunks)
        if len(xds.dims) == 0: continue

        # convert and append the ANTENNA1 and ANTENNA2 columns separately so we can squash the unnecessary time dimension
        xds = xds.assign({'ANTENNA1': xds.ANTENNA1.max(axis=0), 'ANTENNA2': xds.ANTENNA2.max(axis=0)})

        # add in relevant data grouping, spw and polarization attributes
        attrs = {}
        for dv in spw_xds.data_vars:
            attrs[dv.lower()] = spw_xds[dv].values[ddi_xds['spectral_window_id'].values[ddi]]
            attrs[dv.lower()] = int(attrs[dv.lower()]) if type(attrs[dv.lower()]) is np.bool_ else attrs[dv.lower()]  # convert bools
        for dv in pol_xds.data_vars:
            attrs[dv.lower()] = pol_xds[dv].values[ddi_xds['polarization_id'].values[ddi]]
            attrs[dv.lower()] = int(attrs[dv.lower()]) if type(attrs[dv.lower()]) is np.bool_ else attrs[dv.lower()]  # convert bools

        # grab the channel frequency values from the spw table data and pol idxs from the polarization table, add spw and pol ids
        chan = attrs.pop('chan_freq')[:len(xds.chan)]
        pol = attrs.pop('corr_type')[:len(xds.pol)]

        # truncate per-chan values to the actual number of channels and move to coordinates
        chan_width = xarray.DataArray(dask.array.from_array(attrs.pop('chan_width')[:len(xds.chan)]), dims=['chan'])
        effective_bw = xarray.DataArray(dask.array.from_array(attrs.pop('effective_bw')[:len(xds.chan)]), dims=['chan'])
        resolution = xarray.DataArray(dask.array.from_array(attrs.pop('resolution')[:len(xds.chan)]), dims=['chan'])

        coords = {'chan': chan, 'pol': pol, 'spw_id': [ddi_xds['spectral_window_id'].values[ddi]], 'pol_id': [ddi_xds['polarization_id'].values[ddi]],
                  'chan_width': chan_width, 'effective_bw': effective_bw, 'resolution': resolution}
        xds = xds.assign_coords(coords).assign_attrs(attrs)
        xds_list += [('xds' + str(ddi), xds)]

    # read other subtables
    skip_tables = ['DATA_DESCRIPTION', 'SORTED_TABLE']
    subtables = sorted([tt for tt in os.listdir(infile) if os.path.isdir(os.path.join(infile, tt)) and tt not in skip_tables])
    if 'global' in ddis:
        for ii, subtable in enumerate(subtables):
            if subtable == 'POINTING':  # expand the dimensions of the pointing table
                sxds = read_pointing_table(os.path.join(infile, subtable), chunks=chunks[:2]+(20,20))
            else:
                sxds = read_simple_table(infile, subtable=subtable, timecols=['TIME'], ignore=ignorecols)
            if len(sxds.dims) != 0: xds_list += [(subtable, sxds)]

    # build the master xds to return
    mxds = vis_xds_packager(xds_list)
    return mxds








########################################################################################################
##
## Graveyard of great ideas
##
########################################################################################################


# xds = read_simple_table(infile, timecols=['TIME'], taql='select * from %s where DATA_DESC_ID = %i' % (infile, ddi), chunks=rowsize)

# expand the rows to time x baseline dimensions
#dtypes = dict([(dv, xds[dv].dtype) for dv in xds.data_vars])
#baseline = pd.MultiIndex.from_arrays([xds.ANTENNA1.values, xds.ANTENNA2.values], names=('antenna1', 'antenna2'))
#tbi = pd.MultiIndex.from_arrays([xds.TIME.values, baseline.values], names=('time', 'baseline'))
#xds = xds.assign_coords(coords={'d0': tbi})
#xds = xds.unstack('d0').transpose('time', 'baseline', ...)

# unstack makes everything a float, so we need to reset to the proper type
#for dv in xds.data_vars:
#    xds[dv] = xds[dv].astype(dtypes[dv])

# figure out real dimension names - msv3 4-dim cols are all time,baseline,chan,pol
# 3-dim cols all have pol in the third channel except for uvw
#dim_map = dict([(xds[dv].dims[2], 'chan') for dv in xds.data_vars if xds[dv].ndim == 4])
#dim_map.update(dict([(xds[dv].dims[3], 'pol') for dv in xds.data_vars if xds[dv].ndim == 4]))
#dim_map.update(dict([(xds[dv].dims[2], 'uvw_index') if dv=='UVW' else (xds[dv].dims[2], 'pol') for dv in xds.data_vars if xds[dv].ndim == 3]))
#xds = xds.rename(dim_map)




# ##################################################################
# def read_table_chunk(taql, col, timecols, ridx, chunks):
#     """
#     delayed function to read a chunk of data from table in parallel
#     the data shape must be fixed and cannot be variable
#     """
#     tb_tool = tables.taql(taql)
#
#     try:
#         data = tb_tool.getcol(col, ridx, chunks if chunks is not None else -1) #.transpose()
#         if isinstance(data, dict):
#             data = np.array(data['array']).reshape(data['shape']) if len(data['array']) > 0 else np.array([''])
#     except:
#         # sometimes the columns are variable, so we need to standardize to the largest sizes
#         # find the max dimensionality of this col, then pad the data to the maximum size of each dimension
#         data = tb_tool.getvarcol(col, ridx, chunks if chunks is not None else -1)
#         mdms = np.max([data[rr].shape for rr in data.keys()], axis=0)
#         data = np.array([np.pad(data[rr], np.stack((mdms * 0, mdms - data[rr].shape), -1)) for rr in data.keys()])[:,0] #[..., 0]
#         #data = data.transpose((0,) + tuple(np.arange(data.ndim)[::-1][:-1]))
#
#     if col in timecols: data = convert_time(data)
#
#     tb_tool.close()
#     return data
#
#
# ##############################################################
# def read_simple_table(infile, timecols=None, ignore=None, taql=None, chunks=None):
#     """
#     read a generic casacore table to xarray dataset
#
#     chunks - None reads data to memory as numpy arrays, int will batch by rows and delay with dask arrays
#     """
#     if timecols is None: timecols = []
#     if ignore is None: ignore = []
#     timecols = list(np.atleast_1d(timecols))
#     ignore = list(np.atleast_1d(ignore))
#
#     if taql is None: taql = 'select * from %s' % infile
#     tb_tool = tables.taql(taql)
#
#     nrows = tb_tool.nrows()
#     if nrows == 0:
#         tb_tool.close()
#         return xarray.Dataset()
#
#     # save table and column keywords so they can be added as attributes later
#     kwd = tb_tool.getkeywords()
#     attrs = dict([(kk.lower(), kwd[kk]) for kk in kwd if kk.upper() not in os.listdir(infile)])
#     for col in tb_tool.colnames():
#         kwd = tb_tool.getcolkeywords(col)
#         attrs.update(dict([('%s_%s' % (col.lower(), kk.lower()), kwd[kk]) for kk in kwd]))
#
#     dims = ['d%i' % ii for ii in range(20)]  # pre-define more than enough dimension placeholders
#     cols = tb_tool.colnames()
#     ignore = ignore + [col for col in cols if (not tb_tool.iscelldefined(col,0)) or (tb_tool.coldatatype(col) == 'record')]
#     cdata = dict([(col, tb_tool.getcol(col, 0, 1) if col not in timecols else convert_time(tb_tool.getcol(col,0,1))) for col in cols if col not in ignore])
#     cvars = dict((col, []) for col in cdata.keys())
#     mvars, mcoords, xds = {}, {}, xarray.Dataset()
#
#     tb_tool.close()
#
#     # process the table in chunks of table rows
#     for ridx in range(0, nrows, chunks if chunks is not None else nrows):
#         # extract data for each col
#         for col in cdata.keys():
#             if chunks is not None:
#                 data = dask.delayed(read_table_chunk)(taql, col, timecols, ridx, chunks)
#                 cvars[col] += [dask.array.from_delayed(data, (min(chunks,nrows-ridx),)+cdata[col].shape[1:], cdata[col].dtype)]
#             else:
#                 data = read_table_chunk(taql, col, timecols, ridx, chunks)
#                 if col.upper().endswith('_ID'):
#                     mcoords[col.lower()] = xarray.DataArray(data, dims=['d%i_%i' % (di, ds) for di, ds in enumerate(data.shape)])
#                 else:
#                     mvars[col.upper()] = xarray.DataArray(data, dims=['d%i_%i' % (di, ds) for di, ds in enumerate(np.array(data).shape)])
#
#     if chunks is not None:
#         for col in cdata.keys():
#             mvars[col.upper()] = xarray.DataArray(dask.array.concatenate(cvars[col], axis=0), dims=['d%i_%i'%(di,ds) for di, ds in enumerate((nrows,)+cdata[col].shape[1:])])
#
#     xds = xarray.Dataset(mvars, coords=mcoords)
#     xds = xds.rename(dict([(dv, dims[di]) for di, dv in enumerate(xds.dims)]))
#     bad_cols = list(np.setdiff1d([dv.lower() for dv in cols], [dv.lower() for dv in list(xds.data_vars)+list(xds.coords)]))
#     if len(bad_cols) > 0: attrs['bad_cols'] = bad_cols
#     xds = xds.assign_attrs(attrs)
#     return xds
#
