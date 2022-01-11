"""
Write xarray datasets to casacore format files on disk
"""

def xdswrite(xds, outfile, infile=None, mode='auto', cols=None, append=False, start_row=0, portions=None, verbose=False):
    """
    Write xarray dataset to ms, image, or generic casacore table format on disk

    Parameters
    ----------
    xds : xarray.core.dataset.Dataset
        Source xarray dataset or multi-xarray dataset of datasets if writing MS's
    outfile : str
        Destination filename
    infile : str
        Original source filename. If provided, the source will be copied to the destination first and
        then the contents of the xds added/overwritten second. This may be faster than transferring
        the entire contents through the xds.  Default None creates new file from xds contents only.
    mode : str
        Type of data to write ('ms', 'image', 'generic', 'auto'). Default 'auto' attempts to guess by looking at the outfile extension
    cols : str or list
        ('generic' mode only) List of cols that were modified and need to be written. It is faster to copy the original MS (using infile) and just writing
        the modified column(s) to it. Default None writes the entire xds (slower)
    append : bool
        ('generic' mode only) If true, add xds contents to existing file on disk. Otherwise delete outfile and start fresh.
        When infile is set, append is ignored. Default is False.
    start_row : int
        ('generic' mode only) If appending data, setting the start row will offset the write to the desired location. Default 0.
    portions : tuple or list of tuples
        ('ms' mode only) Tuple of (partition, cols) indicating what data should be written. Use ('xds0', None) to write all
        of the DDI 0 xds partition, use ('xds1', ['DATA']) to write just the data column of the DDI 1 xds,
        use (['xds0', 'xds1'], 'DATA') to write the data column of both DDI 1 and 2 partitions, etc.
        Make a list of tuples for different partition/column combinations. Default None writes entire MS.
    verbose : bool
        ('ms' and 'image' modes only) Whether or not to print output progress. Since writes will typically execute the DAG, if something is
        going to go wrong, it will be here.  Default False
    """
    from casatasks import casalog
    from .cngi_io import write_generic_table, write_ms

    casalog.origin('xdswrite')

    # temp: pass xds in as list to get around type checking
    xds = xds[0]

    if infile == '': infile = None
    if cols == '': cols = None
    if portions == []: portions = None

    if mode == 'auto':
        mode = 'ms' if outfile[outfile.rindex('.'):] == '.ms' else mode
        mode = 'image' if outfile[outfile.rindex('.'):] in ['.im', '.image'] else mode
        mode = 'generic' if mode == 'auto' else mode
    if mode not in ['ms', 'image', 'generic']:
        casalog.post('Invalid mode, aborting...', 'WARN')
        return None

    casalog.post('opening %s in mode %s' % (infile, mode), 'INFO')
    if mode == 'ms':
        #casalog.post('creating delayed object with chunks=%s' % chunks, 'INFO')
        xds = write_ms(xds, outfile, infile, portions, verbose)
    elif mode == 'image':
        casalog.post('image type is not supported yet', 'WARN')
    elif mode == 'generic':
        #casalog.post('loading table to memory', 'INFO')
        xds = write_generic_table(xds, outfile, infile, cols=cols, append=append, start_row=start_row)
