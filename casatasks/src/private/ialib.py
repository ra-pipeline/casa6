
import os
import numpy as np
from stat import S_ISDIR, ST_MODE

from casatools import image
from casatools import coordsys
from casatools import ctsys
from casatools import quanta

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


def regrid_sky_to_finer_grid(input_image: str, output_image:str = '', scale_factor: float = 2.0, method: str = 'linear'):
    """
    Regrids a CASA image onto a finer pixel grid using casatools.image.

    Parameters:
    -----------
    input_image : str
        Path to the input CASA image on disk
    scale_factor : float
        Factor by which to increase spatial resolution (e.g., 2.0 cuts pixel
        sizes in half and doubles image dimensions in pixels).
    method : str
        Interpolation method ('linear', 'cubic', or 'nearest').

    return an image tool attached to regridded image
    """
    ib=False
    try:
        ia=locimage()
        ia.open(input_image)

        #Extract Coordinate System and Shape
        csys = ia.coordsys()
        shape = list(ia.shape())

        # Retrieve direction axes and current coordinate properties
        direction_axes = csys.findcoordinate('direction')['pixel']
        increments = csys.increment()['numeric']
        refpix = csys.referencepixel()['numeric']

        # convert increment, reference pixel, and image shape
        for axis in direction_axes:
            increments[axis] = increments[axis] / scale_factor
            refpix[axis] = refpix[axis] * scale_factor
            shape[axis] = int(shape[axis] * scale_factor)

        csys.setincrement(increments)
        csys.setreferencepixel(refpix)

        # Perform regridding to the modified coordinate system
        ib = ia.regrid(
            outfile=output_image,
            shape=shape,
            csys=csys.torecord(),
            axes=direction_axes,
            method=method,
            overwrite=True
        )




    finally:
        # Clean up image and coordinate system tool references
        csys.done()
        ia.done()
        return ib
def regrid_sky_to_csys_shape(input_image: str, output_image: str, shape: np.ndarray, csys: dict, method: str = 'linear'):
    """
    Regrid sky part of input image to the new shape and coordinates provided.
    If output shape and csys record have non overlapping region in input_image, then those
    regions will be masked

    Parameters
    ----------
    input_image : str or casatools.image
        input image to be regridded
    output_image : str
        This is the output image name
    shape:  the shape of output image
    csys: coordinate system of output image (should have the same axes as input image)
         dictionary (usually generated by ia.coordsys())
    method : str, optional
        type of interpolation ('nearest', 'linear', 'cubic')
        DESCRIPTION. The default is 'linear'.

    Returns
    -------
    None
    """
    try:
        if(type(input_image)==image):
            ia=input_image
        else:
            ia=locimage()
            ia.open(input_image)
        orig_csys = ia.coordsys()
        direction_axes = orig_csys.findcoordinate('direction')['pixel']
        orig_csys.done()
        ib=ia.regrid(outfile=output_image, csys=csys, shape=shape, axes=direction_axes,
                     method=method,overwrite=True)
    finally:
        if(type(input_image)==str):
            ia.done()
        return ib

def test_conv_kernel_size(input_image:str, beam: dict) -> float :
    """
    test if convolution kernel required to reach target resolution is subpixel

    Parameters
    ----------
    input_image : str
        DESCRIPTION.
    beam : dict
        should contain elements 'major', 'minor' and 'pa'

    Returns
    -------
    float
     image increment ratio of  min axis of kernel divided
    """
    factor=0.0
    try:
        qa=quanta()
        ia=locimage()
        ia.open(input_image)
        
        if('JY/BEAM' not in ia.brightnessunit().upper() ):
            ia.done()
            return 0
        imbeamrec=ia.commonbeam()
        source=[qa.tos(imbeamrec['major']), qa.tos(imbeamrec['minor']), qa.tos(imbeamrec['pa'])]
        #print(f'source={source}, beam={beam}')
        res=ia.deconvolvefrombeam(source=beam, beam=source)
        #print(res, ' val ', qa.convert(res['fit']['minor'], 'rad')['value'])
        if(not res['fit']['success']):
            ia.done()
            return 0
        csys=ia.coordsys()
        incr=min(np.abs(csys.increment()['numeric'][1]),np.abs(csys.increment()['numeric'][0]) )
        dirunits=csys.units()[0]
        factor=incr/qa.convert(res['fit']['minor'], dirunits)['value']
        ia.done()
        csys.done()
        return factor
    except Exception:
        if(('ia' in locals()) and (type(ia)==image)):
            ia.done()
        if(('csys' in locals()) and (type(csys)==coordsys)): 
            csys.done()
        return 0.0
    return factor

