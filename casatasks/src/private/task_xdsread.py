"""
Open casacore format files as xarray datasets (xds)
"""

def xdsread(infile, mode='auto', subtables=False, timecols='TIME', expand=False, chunks=[]):
    """
    Read ms, image, or generic table data into xarray dataset

    Parameters
    ----------
    infile : str
        Input filename
    mode : str
        Type of data to open ('ms', 'image', 'generic', 'auto'). Default 'auto' attempts to guess by looking at the file extension
    subtables : bool
        ('generic' and 'ms' mode only) Also read and include subtables along with main table contents. Default False will omit subtables (faster)
    timecols : str or list
        ('generic' mode only) Column names to convert to datetime type.  Default 'TIME'
    expand : bool
        ('ms' mode only) Whether or not to expand the row structure into time x baseline dimensions. This is useful for operations across
        either time or baseline, but adds some IO overhead.  Default False keeps original row structure
    chunks: tuple of ints
        ('ms' and 'image' modes only) Shape of desired chunking (i.e. (row, chan, pol) ) depending on mode
        Larger values reduce the number of chunks and speed up the reads at the cost of more memory.
        Chunk size is the product of the numbers. Default of [] sets a shape based on mode.

    Returns
    -------
        xarray.core.dataset.Dataset
    """
    from casatasks import casalog
    from .cngi_io import read_generic_table, read_ms, read_image

    casalog.origin('xdsread')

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
        if (chunks is None) or (len(chunks) == 0):
            if expand:
                chunks = (150, 150, 512, 2)
            else:
                chunks = (22000, 512, 2)
        casalog.post('reading delayed MS with chunks=%s' % str(chunks), 'INFO')
        xds = read_ms(infile, rowmap=None, subtables=subtables, expand=expand, chunks=chunks)
    elif mode == 'image':
        if (chunks is None) or (len(chunks) == 0): chunks=(1000, 1000, 1, 4)
        casalog.post('reading delayed Image with chunks=%s' % str(chunks), 'INFO')
        xds = read_image(infile, masks=True, history=True, chunks=chunks, verbose=False)
    elif mode == 'generic':
        casalog.post('loading generic table to memory', 'INFO')
        xds = read_generic_table(infile, subtables=subtables, timecols=timecols, ignore=None)

    return xds