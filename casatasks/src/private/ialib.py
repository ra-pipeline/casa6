from __future__ import absolute_import

import os
from stat import S_ISDIR, ST_MODE

from casatools import ctsys, image, regionmanager
import numpy as np
import dask.array as da

from .. import casalog
from . import cvt

locimage = image

def _getvestr():
    return 'version: ' + ctsys.version_info( )

def write_image_history(myia, tname, param_names, param_vals, myclog=None):
    """
    Update image attached to image tool with the parameters that task tname was called with.

    myia - attached image tool or image name (string)
    tname - name of the calling task.
    param_names - list of parameter names.
    param_vals - list of parameter values (in the same order as param_names).
    myclog - a casalog instance (optional)
    """

    if is_CASA6:
        param_names = cvt.as_list(param_names)
        param_vals = cvt.as_list(param_vals)

    myia_is_string = type(myia) == str
    if myia_is_string:
        if not myia:
            # empty string
            return
        _ia = locimage()
        _ia.open(myia)
    elif not hasattr(myia, 'sethistory'):
        return False
    else:
        _ia = myia
    try:
        if not myclog and hasattr(casalog, 'post'):
            myclog = casalog
    except Exception as instance:
        # There's no logger to complain to, and I don't want to exit
        # just because of that.
        pass
    try:
        vestr = _getvestr()
        _ia.sethistory(tname, vestr)

        # Write the arguments.
        s = tname + "("
        n = len(param_names)
        for argnum in range(n):
            s += str(param_names[argnum]) + "="
            val = param_vals[argnum]
            sval = str(val)
            if len(sval) > 300:
                s += "..."
            else:
                if type(val) == str:
                    s += '"'
                s += sval
                if type(val) == str:
                    s += '"'
            if argnum < n-1:
                s += ", "
        s += ")" 
        _ia.sethistory(tname, s)
    except Exception as instance:
        if hasattr(myclog, 'post'):
            myclog.post("*** Error \"%s\" updating HISTORY of " % (instance),
                        'SEVERE')
        return False
    finally:
        if myia_is_string:
            _ia.done()
    return True

def get_created_images(outfile, target_time):
    dirpath = os.path.dirname(outfile)
    if not dirpath:
        dirpath = "."
    base = os.path.basename(outfile)
    # get all entries in the directory w/ stats
    entries = []
    for fn in os.listdir(dirpath):
        if os.path.basename(fn).startswith(base):
            entries.append((os.stat(fn), fn))
    # leave only directories, insert creation date
    entries = ((stat.st_mtime, path)
        for stat, path in entries if S_ISDIR(stat[ST_MODE]))
    # reverse sort by time
    zz = sorted(entries)
    zz.reverse()
    created_images = []
    for mdate, path in zz:
        # kludge because all of a sudden, some mdates are less than time.time() value
        # that was gotten before these files were created on OSX. Weird.
        if mdate < target_time - 1:
            break
        if os.path.basename(path).startswith(base):
            created_images.append(path)
    return created_images

def pixels_to_da(myia, chunksize):
    """
    Convert casa 6 image pixel values to dask array
    myia - attached image tool
    chunksize - chunk size of the output dask array
    return - dask array of image pixel values
    """
    shape = myia.shape()
    ndim = len(shape)
    if ndim == 2 or np.prod(shape) <= 2e7:
        # should easily fit in memory
        return da.from_array(myia.getchunk(), chunks=chunksize)
    else:
        # too big to reliably load all pixels into memory at once, so
        # read in one channel/stokes at a time
        # I cannot figure out a general way to set portions of the
        # dask array that is independent of the dimensions of the
        # image, so I'm afraid it will have to be done based
        # on the number of dimensions. Yuck.
        if ndim > 4:
            raise RuntimeError('Cannot handle large images with >4 dimensions yet')
        blc = ndim * [0]
        trc = shape.copy()
        _rg = regionmanager()
        if ndim == 3:
            x = concat_planes(myia, 2, blc, trc)
            return da.rechunk(x, chunksize)
        else:
            # ndim is 4
            outer_da_list = []
            for i in range(shape[2]):
                blc[2] = i
                trc[2] = i
                outer_da_list.append(concat_planes(myia, 3, blc, trc))
            x = da.concatenate(outer_da_list, axis=2)
            return da.rechunk(x, chunksize)

def concat_planes(myia, axis, blc, trc):
    """
    Concatenate image planes into a dask array along the specified axis
    myia - attached image tool
    blc, trc set the limits of the axes along which concatenation does not occur.
    blc trc should have length equal to the number of image dimensions, blc[axis]
    and trc[axis] will be updated by this function
    """
    shape = myia.shape()
    _rg = regionmanager()
    da_list = []
    for i in range(shape[axis]):
        blc[axis] = i
        trc[axis] = i
        reg = _rg.box(blc, trc)
        da_list.append(da.from_array(myia.getregion(region=reg)))
    return da.concatenate(da_list, axis=axis)

def da_to_pixels(arr, myia):
    """
    place the values of a dask array into an image
    arr - the dask array from which to put values
    myia - the attached image tool to which to put values
    returns - True if successful
    dask array and image must have the same shape
    """
    shape = myia.shape()
    if not (arr.shape == shape).all():
        raise RuntimeError('dask array and image must have the same shape')
    ndim = len(shape)
    if ndim > 4:
        raise RuntimeError('More than 4 image dimensions are currently not supported')
    blc = ndim * [0]
    trc = shape.copy()
    _rg = regionmanager()
    if ndim == 2 or np.prod(shape) <= 2e7:
        # should easily fit in memory
        myia.putchunk(arr.compute())
    elif ndim == 3:
        nplanes = max(1, int(2e7/(shape[0]*shape[1])))
        for i in range(0, shape[2], nplanes):
            remaining = shape[2] - i
            nplanes = min(nplanes, remaining)
            blc[2] = i
            trc[2] = i + nplanes - 1
            reg = _rg.box(blc, trc)
            myia.putregion(arr[:, :, i: i+nplanes].compute(), region=reg)
    else:
        # ndim must be 4
        outer = 2
        inner = 3
        if shape[2] > shape[3]:
            outer = 3
            inner = 2
        nplanes = max(1, int(2e7/(shape[0]*shape[1])))
        for i in range(shape[outer]):
            blc[outer] = i
            trc[outer] = i
            for j in range(0, shape[inner], nplanes):
                remaining = shape[inner] - j
                xplanes = min(nplanes, remaining)
                blc[inner] = j
                trc[inner] = j + xplanes - 1
                reg = _rg.box(blc, trc)
                if inner == 2:
                    parr = arr[:, :, j: j+xplanes, i: i+1]
                else:
                    # inner must be 3
                    parr = arr[:, :, i: i+1, j: j+xplanes]
                myia.putregion(parr.compute(), region=reg)
    return True

