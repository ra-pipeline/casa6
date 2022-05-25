"""
Write xarray datasets to casacore format files on disk
"""

def xdswrite(xds, outfile, mode='auto', cols=[], infile='', subtables=False, verbose=False):
    """
    Write xarray dataset to ms, image, or generic casacore table format on disk

    Parameters
    ----------
    xds : list of one xarray.core.dataset.Dataset
        Source xarray dataset or multi-xarray dataset of datasets if writing MS's. Must be in a list to hide from parameter checking.
    outfile : str
        Destination filename
    mode : str
        Type of data to write ('ms', 'image', 'generic', 'auto'). Default 'auto' attempts to guess by looking at the outfile extension
    cols : list
        In 'generic' mode, only write these specific columns (Default [] writes all). In 'ms' mode, these are the columns that were modified
        (Default []). In 'image' mode, this is the name of data_var to write out (Default ['IMAGE']).
    infile : str
        ('ms' mode only) Original source filename. If provided, OS system copy subtables to the destination. This is faster than
        transferring the entire contents through the xds via the subtables parameter.
    subtables : bool
        ('ms' mode only) Also write subtables from mxds. Default of False only writes mxds attributes that begin with xdsN to the MS main table.
        Setting to True will write all other mxds attributes to subtables of the main table.  This is probably going to be SLOW!
        Use infile instead whenever possible.
    verbose : bool
        ('ms' and 'image' modes only) Whether or not to print output progress. Since writes will typically execute the DAG, if something is
        going to go wrong, it will be here.  Default False
    """
    from casatasks import casalog
    from .cngi_io import write_generic_table, write_ms, write_image

    casalog.origin('xdswrite')

    # temp: pass xds in as list to get around type checking
    xds = xds[0]

    if infile == '': infile = None

    if mode == 'auto':
        mode = 'ms' if outfile[outfile.rindex('.'):] == '.ms' else mode
        mode = 'image' if outfile[outfile.rindex('.'):] in ['.im', '.image'] else mode
        mode = 'generic' if mode == 'auto' else mode
    if mode not in ['ms', 'image', 'generic']:
        casalog.post('Invalid mode, aborting...', 'WARN')
        return None

    casalog.post('opening %s in mode %s' % (infile, mode), 'INFO')
    if mode == 'ms':
        casalog.post('writing xds to MS format', 'INFO')
        write_ms(xds, outfile, infile=infile, subtables=subtables, modcols=cols, verbose=verbose, execute=True)
    elif mode == 'image':
        casalog.post('writing xds to Image format', 'INFO')
        write_image(xds, outfile, portion=cols[0] if len(cols) > 0 else 'IMAGE', masks=True, history=True, verbose=verbose, execute=True)
    elif mode == 'generic':
        casalog.post('writing xds to generic casacore table', 'INFO')
        write_generic_table(xds, outfile, subtable='', cols=cols if len(cols) > 0 else None, verbose=verbose)
