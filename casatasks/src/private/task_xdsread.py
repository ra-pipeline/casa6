"""
Open casacore format files as xarray datasets (xds)
"""

def xdsread(infile, mode='auto', timecols='TIME', expand=False, ddis=None, chunks=None):
    """
    Read ms, image, or generic table data into xarray dataset

    Parameters
    ----------
    infile : str
        Input filename
    mode : str
        Type of data to open ('ms', 'image', 'generic', 'auto'). Default 'auto' attempts to guess by looking at the file extension
    timecols : str or list
        ('generic' mode only) Column names to convert to datetime type.  Default 'TIME'
    expand : bool
        ('ms' mode only) Whether or not to expand the row structure into time x baseline dimensions. This is useful for operations across
        either time or baseline, but adds some IO overhead.  Default False keeps original row structure
    ddis = int or list
        ('ms' mode only) Specific DDIs to read. DDI's are integer values, or use 'global' string for subtables. Leave as None to
        read entire MS
    chunks: 4-D tuple of ints
        ('ms' and 'image' modes only) Shape of desired chunking in the form of (row, channel, polarization) or
        (time, baseline, channel, polarization). Larger values reduce the number of chunks and speed up the reads at the cost of more memory.
        Chunk size is the product of the numbers. Default is (40000, 64, 2).

    Returns
    -------
        xarray.core.dataset.Dataset
    """
    from casatasks import casalog
    from .cngi_io import read_generic_table, read_ms

    casalog.origin('xdsread')

    if (ddis == '') or (ddis == []): ddis = None
    if chunks is None: chunks = (40000, 64, 2)

    if mode == 'auto':
        mode = 'ms' if infile[infile.rindex('.'):] == '.ms' else mode
        mode = 'image' if infile[infile.rindex('.'):] in ['.im', '.image'] else mode
        mode = 'generic' if mode == 'auto' else mode
    if mode not in ['ms', 'image', 'generic']:
        casalog.post('Invalid mode, aborting...', 'WARN')
        return None

    casalog.post('opening %s in mode %s' % (infile, mode), 'INFO')
    xds = None
    if mode == 'ms':
        casalog.post('creating delayed object with chunks=%s' % str(chunks), 'INFO')
        xds = read_ms(infile, ddis=ddis, ignore=None, expand=expand, chunks=chunks)
    elif mode == 'image':
        casalog.post('image type is not supported yet', 'WARN')
    elif mode == 'generic':
        casalog.post('loading table to memory', 'INFO')
        xds = read_generic_table(infile, timecols=timecols)

    return xds