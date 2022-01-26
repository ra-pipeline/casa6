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
import warnings, time, os, psutil, multiprocessing, logging
import numpy as np
#from casatools import table as tb
from casatools import ms

try:
    import pandas as pd
    import xarray, dask, dask.array, dask.delayed, dask.distributed
except:
    print('#### ERROR - dask and/or xarray dependencies are missing ####')

try:
    from casacore import tables
except:
    print('#### ERROR - python-casacore not found, must be manually installed by user ####')

warnings.filterwarnings('ignore', category=FutureWarning)

# TODO: python-casacore dependency is needed here
# Problems with the table tool:
#     - inflates data sizes by reading everything as 64-bit float / 128-bit complex,
#     - segfaults when used in dask delayed objects with non-locking reads
#     - row access not available, segfaults on column access for some test data


########################################################
# helper function to initialize the processing environment
def initialize_processing(threads=True, distributed=False):
    # setup multiprocessing environment
    cores = multiprocessing.cpu_count()
    memory_limit = (psutil.virtual_memory().available / (1024 ** 2)) * 0.8
    dask.config.set({"distributed.scheduler.allowed-failures": 10})
    dask.config.set({"distributed.scheduler.work-stealing": False})
    dask.config.set({"distributed.scheduler.unknown-task-duration": '5m'})
    dask.config.set({"distributed.worker.memory.pause": False})
    dask.config.set({"distributed.worker.memory.terminate": False})
    client = None

    if threads and not distributed:
        dask.config.set(scheduler='threads')
    elif not threads and not distributed:
        dask.config.set(scheduler='processes')
    elif threads and distributed:
        cluster = dask.distributed.LocalCluster(n_workers=cores, threads_per_worker=1, processes=False, memory_limit=str(round(memory_limit))+'MB', silence_logs=logging.ERROR)
        client = dask.distributed.Client(cluster)
    elif not threads and distributed:
        cluster = dask.distributed.LocalCluster(n_workers=cores, threads_per_worker=1, processes=True, memory_limit=str(round(memory_limit/cores))+'MB', silence_logs=logging.ERROR)
        client = dask.distributed.Client(cluster)
    return client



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

def revert_time(datetimes):
    return (datetimes.astype(float) / 10**9) + 3506716800.0


########################################################################################
# translates MS selection parameters into corresponding row indices and channel indices
def ms_selection(infile, selection, ddi=None):
    ridxs, cmap = None, None

    mstool = ms()
    mstool.open(infile)

    if ddi is not None:
        mstool.selectinit(datadescid=ddi)

    if (mstool.nrow(True) > 0) and (selection is not None) and (len(selection) > 0):
        mstool.msselect(selection)

        if 'spw' in selection:
            cmap = {}
            chanranges = mstool.msselectedindices()['channel']
            for cr in chanranges:
                if cr[0] not in cmap: cmap[cr[0]] = []
                cmap[cr[0]] = np.concatenate((cmap[cr[0]], list(range(cr[1], cr[2]+1, cr[3]))), axis=0).astype(int)

    if mstool.nrow(True) == 0:
        ridxs = []
    else:
        ridxs = mstool.range('rows')['rows']

    mstool.close()

    return ridxs, cmap


#######################################################################################
# return a dictionary of table attributes created from keywords and column descriptions
def extract_table_attributes(infile):
    tb_tool = tables.table(infile, readonly=True, lockoptions={'option': 'usernoread'}, ack=False)
    kwd = tb_tool.getkeywords()
    attrs = dict([(kk, kwd[kk]) for kk in kwd if kk not in os.listdir(infile)])
    cols = tb_tool.colnames()
    column_descriptions = {}
    for col in cols:
        column_descriptions[col] = tb_tool.getcoldesc(col)
    attrs['column_descriptions'] = column_descriptions
    tb_tool.close()
    return attrs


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
        coords['antenna_ids'] = mxds.ANTENNA.row.values
        coords['antennas'] = xarray.DataArray(mxds.ANTENNA.NAME.values, dims=['antenna_ids'])
    if 'FIELD' in mxds.attrs:
        coords['field_ids'] = mxds.FIELD.row.values
        coords['fields'] = xarray.DataArray(mxds.FIELD.NAME.values, dims=['field_ids'])
    if 'FEED' in mxds.attrs:
        coords['feed_ids'] = mxds.FEED.FEED_ID.values
    if 'OBSERVATION' in mxds.attrs:
        coords['observation_ids'] = mxds.OBSERVATION.row.values
        coords['observations'] = xarray.DataArray(mxds.OBSERVATION.PROJECT.values, dims=['observation_ids'])
    if 'POLARIZATION' in mxds.attrs:
        coords['polarization_ids'] = mxds.POLARIZATION.row.values
    if 'SOURCE' in mxds.attrs:
        coords['source_ids'] = mxds.SOURCE.SOURCE_ID.values
        coords['sources'] = xarray.DataArray(mxds.SOURCE.NAME.values, dims=['source_ids'])
    if 'SPECTRAL_WINDOW' in mxds.attrs:
        coords['spw_ids'] = mxds.SPECTRAL_WINDOW.row.values
    if 'STATE' in mxds.attrs:
        coords['state_ids'] = mxds.STATE.row.values

    mxds = mxds.assign_coords(coords)

    return mxds


##################################################################
def expand_mxds():
    pass

##################################################################
def flatten_mxds(mxds):
    nan_int = np.array([np.nan]).astype('int32')[0]
    for pp in mxds.attrs:
        if 'row' in mxds.attrs[pp]: continue
        txds = mxds.attrs[pp].copy()

        # flatten the time x baseline dimensions of main table
        if ('time' in txds.dims) and ('baseline' in txds.dims):
            txds['TIME'] = xarray.DataArray(txds.time.values, dims=['time']).chunk({'time': txds.chunks['time'][0]})
            txds = txds.stack({'row': ('time', 'baseline')}).transpose('row', ...)
            txds = txds.where((txds.STATE_ID != nan_int) & (txds.FIELD_ID != nan_int), drop=True).unify_chunks()

        # flatten the time x antenna_id dimensions of pointing table
        if ('time' in txds.dims) and ('antenna_id' in txds.dims):
            txds['TIME'] = xarray.DataArray(txds.time.values, dims=['time']).chunk({'time': txds.chunks['time'][0]})
            txds['ANTENNA_ID'] = xarray.DataArray(txds.antenna_id.values, dims=['antenna_id']).chunk({'antenna_id': txds.chunks['antenna_id'][0]})
            txds = txds.stack({'row': ('time', 'antenna_id')}).transpose('row', ...)
            txds = txds.where(txds.INTERVAL != np.nan, drop=True).unify_chunks()

        # restore data types after flattening
        for dv in list(txds.data_vars) + list(txds.coords):
            if dv not in mxds.attrs[pp]: continue
            txds[dv] = txds[dv].astype(mxds.attrs[pp][dv].dtype)

        mxds.attrs[pp] = txds

    return mxds


##################################################################
# read casacore table format in to memory
##################################################################
def read_generic_table(infile, subtable='', timecols=None, ignore=None):
    """
    read generic casacore table format to xarray dataset loaded in memory
    """
    if timecols is None: timecols = []
    if ignore is None: ignore = []

    infile = os.path.expanduser(infile)
    assert os.path.isdir(infile), "invalid input filename to read_generic_table"

    tb_tool = tables.table(os.path.join(infile, subtable), readonly=True, lockoptions={'option': 'usernoread'}, ack=False)
    if tb_tool.nrows() == 0:
        tb_tool.close()
        return xarray.Dataset()

    dims = ['row'] + ['d%i' % ii for ii in range(1,20)]
    cols = tb_tool.colnames()
    ctype = dict([(col, tb_tool.getcell(col, 0)) for col in cols if (col not in ignore) and (tb_tool.iscelldefined(col,0))])
    mvars, mcoords, xds = {}, {}, xarray.Dataset()

    tr = tb_tool.row(ignore, exclude=True)[:]

    # extract data for each col
    for col in ctype.keys():
        if tb_tool.coldatatype(col) == 'record': continue   # not supported

        try:
            data = np.stack([rr[col] for rr in tr]) #.astype(ctype[col].dtype)
            if isinstance(tr[0][col], dict):
                data = np.stack([rr[col]['array'].reshape(rr[col]['shape']) if len(rr[col]['array']) > 0 else np.array(['']) for rr in tr])
        except:
            # sometimes the columns are variable, so we need to standardize to the largest sizes
            if len(np.unique([isinstance(rr[col], dict) for rr in tr])) > 1: continue   # can't deal with this case
            mshape = np.array(max([np.array(rr[col]).shape for rr in tr]))
            try:
                data = np.stack([np.pad(rr[col] if len(rr[col]) > 0 else np.array(rr[col]).reshape(np.arange(len(mshape))*0),
                                        [(0, ss) for ss in mshape - np.array(rr[col]).shape], 'constant', constant_values=np.array([np.nan]).astype(np.array(ctype[col]).dtype)[0]) for rr in tr])
            except:
                data = []

        if len(data) == 0: continue
        if col in timecols: convert_time(data)
        if col.endswith('_ID'):
            mcoords[col] = xarray.DataArray(data, dims=['d%i_%i' % (di, ds) for di, ds in enumerate(np.array(data).shape)])
        else:
            mvars[col] = xarray.DataArray(data, dims=['d%i_%i'%(di,ds) for di, ds in enumerate(np.array(data).shape)])

    xds = xarray.Dataset(mvars, coords=mcoords)
    xds = xds.rename(dict([(dv, dims[di]) for di, dv in enumerate(xds.dims)]))
    attrs = extract_table_attributes(os.path.join(infile, subtable))
    attrs['bad_cols'] = list(np.setdiff1d([dv for dv in tb_tool.colnames()], [dv for dv in list(xds.data_vars)+list(xds.coords)]))
    xds = xds.assign_attrs(attrs)
    tb_tool.close()

    return xds



##################################################################
# Summarize the contents of an MS directory in casacore table format
def describe_ms(infile):
    infile = os.path.expanduser(infile)  # does nothing if $HOME is unknown
    assert os.path.isdir(infile), "invalid input filename to describe_ms"
    if not infile.endswith('/'): infile = infile + '/'


    # as part of MSv3 conversion, these columns in the main table are no longer needed
    ignorecols = ['FLAG_CATEGORY', 'FLAG_ROW', 'SIGMA', 'WEIGHT_SPECTRUM', 'DATA_DESC_ID']

    # figure out characteristics of main table from select subtables (must all be present)
    spw_xds = read_generic_table(infile, subtable='SPECTRAL_WINDOW', ignore=ignorecols)
    pol_xds = read_generic_table(infile, subtable='POLARIZATION', ignore=ignorecols)
    ddi_xds = read_generic_table(infile, subtable='DATA_DESCRIPTION', ignore=ignorecols)
    ddis = list(ddi_xds.row.values)

    summary = pd.DataFrame([])
    spw_ids = ddi_xds.SPECTRAL_WINDOW_ID.values
    pol_ids = ddi_xds.POLARIZATION_ID.values
    chans = spw_xds.NUM_CHAN.values
    pols = pol_xds.NUM_CORR.values

    for ddi in ddis:
        print('processing ddi %i of %i' % (ddi + 1, len(ddis)), end='\r')
        sorted_table = tables.taql('select * from %s where DATA_DESC_ID = %i' % (infile, ddi))
        sdf = {'ddi': ddi, 'spw_id': spw_ids[ddi], 'pol_id': pol_ids[ddi], 'rows': sorted_table.nrows(),
               'times': len(np.unique(sorted_table.getcol('TIME'))),
               'baselines': len(np.unique(np.hstack([sorted_table.getcol(rr)[:, None] for rr in ['ANTENNA1', 'ANTENNA2']]), axis=0)),
               'chans': chans[spw_ids[ddi]],
               'pols': pols[pol_ids[ddi]]}
        sdf['size_MB'] = np.ceil((sdf['times'] * sdf['baselines'] * sdf['chans'] * sdf['pols'] * 9) / 1024 ** 2).astype(int)
        summary = pd.concat([summary, pd.DataFrame(sdf, index=[str(ddi)])], axis=0, sort=False)
        sorted_table.close()
    print(' ' * 50, end='\r')

    return summary.set_index('ddi').sort_index()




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
            mvars[kk] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:2] + ['uvw_index'])
        elif len(tvars[kk][0].shape) == 3 and (tvars[kk][0].shape[-1] == pol_cnt):
            mvars[kk] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:2] + ['pol'])
        elif len(tvars[kk][0].shape) == 3 and (tvars[kk][0].shape[-1] == chan_cnt):
            mvars[kk] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:2] + ['chan'])
        else:
            mvars[kk] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:len(tvars[kk][0].shape)])

    mcoords['time'] = xarray.DataArray(convert_time(utimes), dims=['time'])
    mcoords['baseline'] = xarray.DataArray(np.arange(len(baselines)), dims=['baseline'])
    attrs = extract_table_attributes(infile)
    xds = xarray.Dataset(mvars, coords=mcoords).assign_attrs(attrs)
    tb_tool.close()

    return xds


#####################################################################
def read_pointing_table(infile, chunks=(100, 100, 20, 20)):
    tb_tool = tables.taql('select * from %s' % infile)
    if tb_tool.nrows() == 0:
        tb_tool.close()
        return xarray.Dataset()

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
        mvars[kk] = xarray.DataArray(dask.array.concatenate(tvars[kk], axis=0), dims=dims[:len(tvars[kk][0].shape)])

    mcoords['time'] = xarray.DataArray(convert_time(utimes), dims=['time'])
    mcoords['antenna_id'] = xarray.DataArray(np.arange(len(baselines)), dims=['antenna_id'])
    attrs = extract_table_attributes(infile)
    xds = xarray.Dataset(mvars, coords=mcoords).assign_attrs(attrs)
    tb_tool.close()

    return xds



#######################################################
# helper function extract data chunk for each col
# this is fed to dask.delayed
def read_flat_col_chunk(infile, col, cshape, ridxs, cstart, pstart):
    tb_tool = tables.table(infile, readonly=True, lockoptions={'option': 'usernoread'}, ack=False)
    rgrps = [(rr[0], rr[-1]) for rr in np.split(ridxs, np.where(np.diff(ridxs) > 1)[0]+1)]
    try:
        if (len(cshape) == 1) or (col == 'UVW'):  # all the scalars and UVW
            data = np.concatenate([tb_tool.getcol(col, rr[0], rr[1]-rr[0]+1) for rr in rgrps], axis=0)
        elif len(cshape) == 2:  # WEIGHT, SIGMA
            data = np.concatenate([tb_tool.getcolslice(col, pstart, pstart + cshape[1] - 1, [], rr[0], rr[1]-rr[0]+1) for rr in rgrps], axis=0)
        elif len(cshape) == 3:  # DATA and FLAG
            data = np.concatenate([tb_tool.getcolslice(col, (cstart, pstart), (cstart+cshape[1]-1, pstart+cshape[2]-1), [], rr[0], rr[1]-rr[0]+1) for rr in rgrps], axis=0)
    except:
        print('ERROR reading chunk: ', col, cshape, cstart, pstart)
    tb_tool.close()
    return data


##############################################################
def read_flat_main_table(infile, ddi, rowidxs=None, chunks=(40000, 64, 2)):

    # select just the specified ddi
    ts_taql = 'select * from %s where DATA_DESC_ID = %i' % (infile, ddi)
    tb_tool = tables.taql(ts_taql)

    if (rowidxs is None): rowidxs = np.arange(tb_tool.nrows())
    nrows = len(rowidxs)
    if nrows == 0:
        tb_tool.close()
        return xarray.Dataset()

    cols = tb_tool.colnames()
    ignore = [col for col in cols if (not tb_tool.iscelldefined(col,0)) or (tb_tool.coldatatype(col) == 'record')]
    ignoretypes = [tb_tool.coldatatype(col) for col in ignore]
    cdata = dict([(col, tb_tool.getcol(col, 0, 1)) for col in cols if col not in ignore])
    chan_cnt, pol_cnt = [(cdata[cc].shape[1], cdata[cc].shape[2]) for cc in cdata if len(cdata[cc].shape) == 3][0]
    mvars, mcoords, bvars, xds = {}, {}, {}, xarray.Dataset()

    tb_tool.close()

    # loop over row chunks
    for rc in range(0, nrows, chunks[0]):
        crlen = min(chunks[0], nrows - rc)  # chunk row length
        rcidxs = rowidxs[rc:rc+chunks[0]]

        # loop over each column and create delayed dask arrays
        for col in cdata.keys():
            if col not in bvars: bvars[col] = []

            if len(cdata[col].shape) == 1:
                delayed_array = dask.delayed(read_flat_col_chunk)(infile, col, (crlen,), rcidxs, None, None)
                bvars[col] += [dask.array.from_delayed(delayed_array, (crlen,), cdata[col].dtype)]

            elif col == 'UVW':
                delayed_array = dask.delayed(read_flat_col_chunk)(infile, col, (crlen, 3), rcidxs, None, None)
                bvars[col] += [dask.array.from_delayed(delayed_array, (crlen, 3), cdata[col].dtype)]

            elif len(cdata[col].shape) == 2:
                pol_list = []
                dd = 1 if cdata[col].shape[1] == chan_cnt else 2
                for pc in range(0, cdata[col].shape[1], chunks[dd]):
                    plen = min(chunks[dd], cdata[col].shape[1] - pc)
                    delayed_array = dask.delayed(read_flat_col_chunk)(infile, col, (crlen, plen), rcidxs, None, pc)
                    pol_list += [dask.array.from_delayed(delayed_array, (crlen, plen), cdata[col].dtype)]
                bvars[col] += [dask.array.concatenate(pol_list, axis=1)]

            elif len(cdata[col].shape) == 3:
                chan_list = []
                for cc in range(0, chan_cnt, chunks[1]):
                    clen = min(chunks[1], chan_cnt - cc)
                    pol_list = []
                    for pc in range(0, cdata[col].shape[2], chunks[2]):
                        plen = min(chunks[2], cdata[col].shape[2] - pc)
                        delayed_array = dask.delayed(read_flat_col_chunk)(infile, col, (crlen, clen, plen), rcidxs, cc, pc)
                        pol_list += [dask.array.from_delayed(delayed_array, (crlen, clen, plen), cdata[col].dtype)]
                    chan_list += [dask.array.concatenate(pol_list, axis=2)]
                bvars[col] += [dask.array.concatenate(chan_list, axis=1)]

    # now concat all the dask chunks from each time to make the xds
    mvars = {}
    for kk in bvars.keys():
        if kk == 'UVW':
            mvars[kk] = xarray.DataArray(dask.array.concatenate(bvars[kk], axis=0), dims=['row','uvw_index'])
        elif len(bvars[kk][0].shape) == 2 and (bvars[kk][0].shape[-1] == pol_cnt):
            mvars[kk] = xarray.DataArray(dask.array.concatenate(bvars[kk], axis=0), dims=['row','pol'])
        elif len(bvars[kk][0].shape) == 2 and (bvars[kk][0].shape[-1] == chan_cnt):
            mvars[kk] = xarray.DataArray(dask.array.concatenate(bvars[kk], axis=0), dims=['row','chan'])
        else:
            mvars[kk] = xarray.DataArray(dask.array.concatenate(bvars[kk], axis=0), dims=['row','chan','pol'][:len(bvars[kk][0].shape)])

    mvars['TIME'] = xarray.DataArray(convert_time(mvars['TIME'].values), dims=['row']).chunk({'row':chunks[0]})
    attrs = extract_table_attributes(infile)
    attrs['bad_cols'] = ignore
    xds = xarray.Dataset(mvars, coords=mcoords).assign_attrs(attrs)
    return xds


#####################################################################
def read_ms(infile, ddis=None, expand=False, chunks=(22000, 512, 2), spw=None, field=None, times=None, baseline=None, scan=None, scanintent=None, array=None, uvdist=None, observation=None, polarization=None):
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
    expand : bool
        Whether or not to return the original flat row structure of the MS (False) or expand the rows to time x baseline dimensions (True).
        Expanding the rows allows for easier indexing and parallelization across time and baseline dimensions, at the cost of some conversion
        time. Default False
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

    if expand and (len(chunks) == 3):
        chunks = (int(chunks[0]**0.5), int(chunks[0]**0.5), chunks[1], chunks[2])

    # parse filename to use
    infile = os.path.expanduser(infile)
    assert os.path.isdir(infile), "invalid input filename to read_ms"

    # we need the spectral window, polarization, and data description tables for processing the main table
    spw_xds = read_generic_table(os.path.join(infile,'SPECTRAL_WINDOW'))
    pol_xds = read_generic_table(os.path.join(infile,'POLARIZATION'))
    ddi_xds = read_generic_table(os.path.join(infile,'DATA_DESCRIPTION'))

    # let's assume that each DATA_DESC_ID (ddi) is a fixed shape that may differ from others
    # form a list of ddis to process, each will be placed it in its own xarray dataset and partition
    if ddis is None:
        ddis = list(ddi_xds['row'].values) + ['global']
    else:
        ddis = np.atleast_1d(ddis)

    # build the selection structure
    selection = {}
    if (field is not None) and (len(field) > 0): selection['field'] = field
    #if (spw is not None) and (len(spw) > 0): selection['spw'] = spw
    if (scan is not None) and (len(scan) > 0): selection['scan'] = scan
    if (baseline is not None) and (len(baseline) > 0): selection['baseline'] = baseline
    if (times is not None) and (len(times) > 0): selection['time'] = times
    if (scanintent is not None) and (len(scanintent) > 0): selection['scanintent'] = scanintent
    if (uvdist is not None) and (len(uvdist) > 0): selection['uvdist'] = uvdist
    if (polarization is not None) and (len(polarization) > 0): selection['polarization'] = polarization
    if (array is not None) and (len(array) > 0): selection['array'] = array
    if (observation is not None) and (len(observation) > 0): selection['observation'] = observation

    # if an SPW selection is being made, we may be eliminating DDI's
    spws, pols = ddi_xds.SPECTRAL_WINDOW_ID.values, ddi_xds.POLARIZATION_ID.values
    chanmap = ms_selection(infile, {'spw':spw})[1] if spw is not None else None
    if chanmap is not None:
        ddis = [ddi for ddi in ddis if (ddi == 'global') or (ddi_xds.row[ddi].SPECTRAL_WINDOW_ID in [kk for kk in chanmap.keys()])]
    xds_list = []

    ####################################################################
    # process each selected DDI from the input MS, assume a fixed shape within the ddi (should always be true)
    # each DDI is written to its own subdirectory under the parent folder
    for ddi in ddis:
        if ddi == 'global': continue  # handled afterwards
        ddi = int(ddi)

        rowidxs = ms_selection(infile, selection, ddi)[0]
        chanidxs = chanmap[spws[ddi]] if chanmap is not None else None
        if ((rowidxs is not None) and (len(rowidxs) == 0)) or ((chanidxs is not None) and (len(chanidxs) == 0)): continue

        if expand:
            xds = read_main_table(infile, subsel=ddi, ignore=[], chunks=chunks)
        else:
            xds = read_flat_main_table(infile, ddi, rowidxs=rowidxs, chunks=chunks)

        if len(xds.dims) == 0: continue

        # convert and append the ANTENNA1 and ANTENNA2 columns separately so we can squash the unnecessary time dimension
        if expand:
            xds = xds.assign({'ANTENNA1': xds.ANTENNA1.max(axis=0), 'ANTENNA2': xds.ANTENNA2.max(axis=0)})

        # grab the channel frequency values from the spw table data and pol idxs from the polarization table, add spw and pol ids
        chan = spw_xds.CHAN_FREQ.values[spws[ddi]]
        pol = pol_xds.CORR_TYPE.values[pols[ddi]]

        coords = {'chan': chan, 'pol': pol, 'spw_id': [ddi_xds['SPECTRAL_WINDOW_ID'].values[ddi]], 'pol_id': [ddi_xds['POLARIZATION_ID'].values[ddi]]}
        xds = xds.assign_coords(coords) #.assign_attrs(attrs)

        # filter by channel selection
        if (chanidxs is not None) and (len(chanidxs) < len(xds.chan)):
            xds = xds.isel(chan=chanidxs)

        xds_list += [('xds' + str(ddi), xds)]

    # read other subtables
    xds_list += [('SPECTRAL_WINDOW', spw_xds), ('POLARIZATION', pol_xds), ('DATA_DESCRIPTION', ddi_xds)]
    skip_tables = ['SORTED_TABLE', 'SPECTRAL_WINDOW', 'POLARIZATION', 'DATA_DESCRIPTION']
    subtables = sorted([tt for tt in os.listdir(infile) if os.path.isdir(os.path.join(infile, tt)) and tt not in skip_tables])
    if 'global' in ddis:
        for ii, subtable in enumerate(subtables):
            if subtable == 'POINTING':  # expand the dimensions of the pointing table
                pointing_chunks = list(chunks)[:2]+[20,20] if len(chunks) == 4 else [int(chunks[0]**0.5), int(chunks[0]**0.5), 20, 20]
                sxds = read_pointing_table(os.path.join(infile, subtable), chunks=tuple(pointing_chunks))
            else:
                sxds = read_generic_table(infile, subtable=subtable, timecols=['TIME'], ignore=[])
            if len(sxds.dims) != 0: xds_list += [(subtable, sxds)]

    # build the master xds to return
    mxds = vis_xds_packager(xds_list)
    return mxds




############################################################################################
## write functions
############################################################################################

# translate numpy dtypes to casacore type strings
def type_converter(npdtype):
    cctype = 'bad'
    if (npdtype == 'int64') or (npdtype == 'int32'):
        cctype = 'int'
    elif npdtype == 'bool':
        cctype = 'bool'
    elif npdtype == 'float32':
        cctype = 'float'
    elif (npdtype == 'float64') or (npdtype == 'datetime64[ns]'):
        cctype = 'double'
    elif npdtype == 'complex64':
        cctype = 'complex'
    elif npdtype == 'complex128':
        cctype = 'dcomplex'
    elif str(npdtype).startswith('<U'):
        cctype = 'string'

    return cctype



##############################################
def create_table(outfile, xds, max_rows, cols=None, generic=False):
    if os.path.isdir(outfile):
        os.system('rm -fr %s' % outfile)

    if cols is None: cols = list(set(list(xds.data_vars) + list(xds.attrs['column_descriptions'].keys())) if 'column_descriptions' in xds.attrs else list(xds.data_vars))
    tabledesc = {}
    for col in cols:
        if 'column_descriptions' in xds.attrs:
            coldesc = xds.attrs['column_descriptions'][col]
        else:
            coldesc = {'valueType': type_converter(xds[col].dtype)}
            if generic or (col == 'UVW'):  # will be statically shaped even if not originally
                coldesc = {'shape':tuple(np.clip(xds[col].shape[1:], 1, None))}
            elif xds[col].ndim > 1: # make variably shaped
                coldesc = {'ndim': xds[col].ndim-1}
            coldesc['name'] = col
            coldesc['desc'] = col
        tabledesc[col] = coldesc

    if generic:
        tb_tool = tables.table(outfile, tabledesc=tabledesc, nrow=max_rows, readonly=False, lockoptions={'option': 'permanentwait'}, ack=False)
    else:
        tb_tool = tables.default_ms(outfile, tabledesc)
        tb_tool.addrows(max_rows)

    if 'DATA_DESC_ID' in cols:
        tb_tool.putcol('DATA_DESC_ID', np.zeros((max_rows), dtype='int32')-1, 0, max_rows)

    existing_keywords = tb_tool.getkeywords()
    for attr in xds.attrs:
        if attr in ['bad_cols', 'bad_types', 'column_descriptions'] + list(existing_keywords.keys()): continue
        tb_tool.putkeyword(attr, xds.attrs[attr])

    tb_tool.close()



###################################
def write_generic_table(xds, outfile, subtable='', infile=None, cols=None):
    """
    Write generic xds contents back to casacore table format on disk

    Parameters
    ----------
    xds : xarray.Dataset
        Source xarray dataset data
    outfile : str
        Destination filename (or parent main table if writing subtable)
    subtable : str
        Name of the subtable being written, triggers special MS logic and disables infile.  Default ''
        for normal generic writes
    infile : str
        Original source filename. If provided, the source will be copied to the destination first and
        then the contents of the xds added/overwritten second. This may be faster than transferring
        the entire contents through the xds.  Default None creates new file from xds contents only.
    cols : str or list
        List of cols that were modified and need to be written. It is much faster to just copy the
        original MS (using infile) then write just them modified column(s) to it. Default None writes
        the entire xds (slower)
    """
    outfile = os.path.expanduser(outfile)
    if cols is None: cols = list(xds.data_vars) + [cc for cc in xds.coords if cc not in xds.dims]
    cols = list(np.atleast_1d(cols))

    if (infile is not None) and (len(subtable) == 0):
        os.system('rm -fr %s' % os.path.join(outfile, subtable))
        os.system('cp -r %s %s' % (os.path.join(os.path.expanduser(infile), subtable), os.path.join(outfile, subtable)))
    elif infile is None:
        create_table(os.path.join(outfile, subtable), xds, xds.row.shape[0], cols=cols, generic=True)

    tb_tool = tables.table(os.path.join(outfile, subtable), readonly=False, lockoptions={'option': 'permanentwait'}, ack=False)
    try:
        for dv in cols:
            if np.prod(xds[dv].shape) == 0: continue
            values = xds[dv].values if xds[dv].dtype != 'datetime64[ns]' else revert_time(xds[dv].values)
            tb_tool.putcol(dv, values, 0, values.shape[0], 1)
    except:
        print("ERROR: exception in write generic table - %s, %s, %s, %s" % (outfile, dv, str(values.shape), tb_tool.nrows()))

    # now we have to add this subtable to the main table keywords (assuming a main table already exists)
    if len(subtable) > 0:
        main_tbl = tables.table(outfile, readonly=False, lockoptions={'option': 'permanentwait'}, ack=False)
        main_tbl.putkeyword(subtable, tb_tool, makesubrecord=True)
        main_tbl.close()
    tb_tool.close()



###################################
def write_main_table_slice(xda, outfile, ddi, col, full_shape, start_row=0, start_chan=0, start_pol=0):
    """
    Write an xds row chunk to the corresponding main table slice
    """
    # trigger the DAG for this chunk and return values while the table is unlocked
    values = xda.compute().values
    if xda.dtype == 'datetime64[ns]':
        values = revert_time(values)

    tb_tool = tables.table(outfile, readonly=False, lockoptions={'option': 'permanentwait'}, ack=False)
    tbs = tables.taql('select * from $tb_tool where DATA_DESC_ID = %i' % ddi)
    if tbs.nrows() == 0:  # this DDI has not been started yet
        tbs = tables.taql('select * from $tb_tool where DATA_DESC_ID = -1')

    #try:
    if (values.ndim == 1) or (col == 'UVW'):  # scalar columns
        tbs.putcol(col, values, start_row, len(values))
    elif values.ndim == 2: # WEIGHT, SIGMA etc
        if not tbs.iscelldefined(col, start_row): tbs.putcell(col, start_row+np.arange(len(values)), np.zeros((full_shape)))
        tbs.putcolslice(col, values, start_pol, start_pol+values.shape[1]-1, [], start_row, len(values), 1)
    else: # DATA, FLAG etc
        if not tbs.iscelldefined(col, start_row): tbs.putcell(col, start_row+np.arange(len(values)), np.zeros((full_shape)))
        tbs.putcolslice(col, values, (start_chan, start_pol), (start_chan+values.shape[1]-1, start_pol+values.shape[2]-1), [], start_row, len(values), 1)
    #except:
    #    print("ERROR: write exception - %s, %s, %s" % (col, str(values.shape), str(start_row)))

    tbs.close()
    tb_tool.close()



###################################
def write_ms(mxds, outfile, infile=None, portions=None, verbose=False, client=None):
    """
    Write ms format xds contents back to casacore table format on disk

    Parameters
    ----------
    mxds : xarray.Dataset
        Source multi-xarray dataset (originally created by read_ms)
    outfile : str
        Destination filename
    infile : str
        Original source filename. If provided, the source will be copied to the destination first and
        then the contents of the xds added/overwritten second. This may be faster than transferring
        the entire contents through the xds, but wont work if selections are made (tiled storage manager cant
        remove rows).  Default None creates new file from xds contents only.
    portions : tuple or list of tuples
        Tuple of (partition, cols) indicating what data should be written. Use ('xds0', None) to write all
        of the DDI 0 xds partition, use ('xds1', ['DATA']) to write just the data column of the DDI 1 xds,
        use (['xds0', 'xds1'], 'DATA') to write the data column of both DDI 1 and 2 partitions, etc.
        Make a list of tuples for different partition/column combinations. Default None writes entire MS.
    verbose : bool
        Whether or not to print output progress. Since writes will typically execute the DAG, if something is
        going to go wrong, it will be here.  Default False
    """
    outfile = os.path.expanduser(outfile)
    if verbose: print('initializing output...')

    start = time.time()
    if portions is None: portions = [(None, None)]
    portions = [portions] if type(portions) == tuple else portions

    mxds = flatten_mxds(mxds)

    if infile is not None:
        os.system('rm -fr %s' % outfile)
        os.system('cp -r %s %s' % (os.path.expanduser(infile), outfile))

    # create an empty main table with enough space for all desired xds partitions
    # the first selected xds partition will be passed to create_table to provide a definition of columns and table keywords
    # we first need to add in additional keywords for the selected subtables that will be written as well
    else:
        xds_list = list(set([partition for portion in portions for partition in np.atleast_1d(portion[0] if portion[0] is not None else list(mxds.attrs.keys())) if partition.startswith('xds')]))
        cols = list(set([partition for portion in portions for partition in np.atleast_1d(portion[1]) if (portion[0] is not None) and ('xds' in ''.join(portion[0]))]))
        if (None in cols) or (len(cols) == 0): cols = None
        if (cols is not None) and ('DATA_DESC_ID' not in cols): cols = ['DATA_DESC_ID'] + cols
        max_rows = np.sum([mxds.attrs[xx].row.shape[0] for xx in xds_list])
        create_table(outfile, mxds.attrs[xds_list[0]], max_rows=max_rows, cols=cols, generic=False)

    delayed_writes = []
    for portion in portions:
        partitions = np.atleast_1d(portion[0] if portion[0] is not None else list(mxds.attrs.keys()))
        if 'global' in partitions: partitions = list(set(list(partitions) + [kk for kk in mxds.attrs.keys() if not kk.startswith('xds')]))
        for partition in partitions:
            if partition not in mxds.attrs.keys(): continue
            txds = mxds.attrs[partition].copy().unify_chunks()
            ddi = int(partition[3:]) if partition.startswith('xds') else None
            cols = list(np.atleast_1d(portion[1])) if (portion[1] is not None) else None

            # since the whole premise of xds ms partitioning is based on the DDI, it always needs to be there
            if (ddi is not None) and ('DATA_DESC_ID' not in txds.data_vars):
                txds['DATA_DESC_ID'] = xarray.DataArray(np.zeros((txds.row.shape[0],), dtype='int32')+ddi, dims=['row']).chunk({'row': txds.chunks['row'][0]})

            # write subtable
            if ddi is None:
                delayed_writes += [dask.delayed(write_generic_table)(txds, outfile, partition, infile=infile, cols=cols)]
                continue

            # serial write entire DDI column first so subsequent delayed writes can find their spot
            if infile is None:
                if verbose: print('setting up DDI %i...' % ddi)
                write_main_table_slice(txds['DATA_DESC_ID'], outfile, -1, 'DATA_DESC_ID', None, 0)

            # write each chunk of each column, triggering the DAG along the way
            chunks = txds.chunks
            start_row = 0
            cols = txds.data_vars if cols is None else cols
            for rr in chunks['row']:
                for col in cols:
                    if (col in ['DATA_DESC_ID']) or (col not in txds): continue
                    # write out scalar data for this chunk of rows
                    if (txds[col].ndim == 1) or (col.upper() == 'UVW'):
                        xda = txds[col].isel(row=slice(start_row, start_row+rr))
                        delayed_writes += [dask.delayed(write_main_table_slice)(xda, outfile, ddi=ddi, col=col, full_shape=None, start_row=start_row)]
                    # WEIGHT, etc
                    elif (txds[col].ndim == 2) and ('pol' in txds[col].dims):
                        start_pol = 0
                        for pp in chunks['pol']:
                            xda = txds[col].isel(row=slice(start_row, start_row + rr), pol=slice(start_pol, start_pol + pp))
                            delayed_writes += [dask.delayed(write_main_table_slice)(xda, outfile, ddi=ddi, col=col, full_shape=txds[col].shape[1:], start_row=start_row, start_pol=start_pol)]
                            start_pol += pp
                    # non-standard stuff with channel in last dim
                    elif (txds[col].ndim == 2) and ('chan' in txds[col].dims):
                        start_chan = 0
                        for cc in chunks['chan']:
                            xda = txds[col].isel(row=slice(start_row, start_row + rr), chan=slice(start_chan, start_chan + cc))
                            delayed_writes += [dask.delayed(write_main_table_slice)(xda, outfile, ddi=ddi, col=col, full_shape=txds[col].shape[1:], start_row=start_row, start_pol=start_chan)] # not a mistake
                            start_chan += cc
                    # DATA, FLAG, etc
                    else:
                        start_chan = 0
                        for cc in chunks['chan']:
                            start_pol = 0
                            for pp in chunks['pol']:
                                xda = txds[col].isel(row=slice(start_row, start_row + rr), chan=slice(start_chan, start_chan + cc), pol=slice(start_pol, start_pol + pp))
                                delayed_writes += [dask.delayed(write_main_table_slice)(xda, outfile, ddi=ddi, col=col, full_shape=txds[col].shape[1:], start_row=start_row, start_chan=start_chan, start_pol=start_pol)]
                                start_pol += pp
                            start_chan += cc
                start_row += rr

    if verbose: print('triggering DAG...')
    if client is None:
        zs = dask.compute(delayed_writes)
    else:
        zs = client.compute(delayed_writes)

    if verbose: print('execution time %0.2f sec' % (time.time() - start))






########################################################################################################
##
## Graveyard of great ideas
##
########################################################################################################

#os.system('rm -fr data/test_out.ms')
#mxds = read_ms('data/M100_full.ms', expand=True, chunks=(400, 200, 100, 2))
#write_ms(mxds, 'data/test_out.ms')
#describe_ms('data/test_out.ms')

#os.system('rm -fr data/test_out.ms')
#mxds = read_ms('data/M100_full.ms', expand=False, chunks=(40000, 64, 2))
#write_ms(mxds, 'data/test_out.ms')
#describe_ms('data/test_out.ms')

#mxds = read_ms('data/M100_full.ms', expand=True, chunks=(400, 200, 100, 2))
#mxds2 = read_ms('data/test_out.ms', expand=True, chunks=(400, 200, 100, 2))
#np.nanmax(np.abs(mxds.xds0.DATA - mxds2.xds0.DATA))

#write_ms(mxds, 'data/test_out.ms')
#write_ms(mxds, 'data/test_out.ms', portions=(['xds0', 'xds1', 'SPECTRAL_WINDOW', 'POLARIZATION', 'DATA_DESCRIPTION'], None))
#write_ms(mxds, 'data/test_out.ms', portions=(['xds0', 'SPECTRAL_WINDOW', 'POLARIZATION', 'DATA_DESCRIPTION'], None))
#write_ms(mxds, 'data/test_out.ms', portions=('SOURCE', None))

#tb_tool = tables.table('data/test_out.ms', readonly=True, lockoptions={'option': 'usernoread'}, ack=False)
#tb_tool.nrows()

#describe_ms('data/test_out.ms')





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

