from __future__ import absolute_import
import os

from casatasks.private.casa_transition import is_CASA6
from casatools import image, quanta
from casatasks import casalog

def feather2(
    imagename=None, highres=None, lowres=None, sdfactor=None, 
    # effdishdiam=None, lowpassfiltersd=None
):
    """
    Feathering: Combine two images using the Fourier Addition:
        
    The algorithm converts each image to the gridded visibility
    plane, combines them, and reconverts them into an combined
    image.  The images must have a well-defined beam shape (clean beam),
    given in the image, in order for feathering to work well.
    The two images must be on the same grid and have the same
    flux density normalization scale.

    Keyword arguments:
    imagename -- Name of output feathered image
                 default: none; example: imagename='orion_combined'
    highres -- Name of high resolution (interferometer) image
               default: none; example: imagename='orion_vla.im'
               This image is often a clean image obtained from synthesis
               observations.
    lowres -- Name of low resolution (single dish) image
              default: none; example: imagename='orion_gbt.im'
              This image is often a image from a single-dish observations
              or a clean image obtained from a lower resolution synthesis
              observations.
    """
    casalog.origin('feather2')
    _ia = image()
    _ia.open(highres)
    highres_shape = _ia.shape()
    highres_csys = _ia.coordsys()
    _ia.done()
    _ia.open(lowres)
    lowres_shape = _ia.shape()
    lowres_csys = _ia.coordsys()
    _ia.done()
    lowres_coordtypes = lowres_csys.axiscoordinatetypes()
    highres_coordtypes = highres_csys.axiscoordinatetypes()
    try:
        if not (
            (len(highres_shape) == len(lowres_shape))
            and (highres_shape == lowres_shape).all()
        ):
            raise RuntimeError(
                highres + ' and ' + lowres
                + ' do not have the same shape but they must'
            )
        if not (
            (lowres_csys.names() == highres_csys.names()).all()
            and (highres_coordtypes == lowres_coordtypes).all() 
        ):
            raise RuntimeError(
                highres + ' and ' + lowres + ' do not have the same coordinate '
                + 'axes in same order but they must'
            )
    finally:
        highres_csys.done()
        lowres_csys.done()
    pix0 = numpy.zeros([len(highres_shape)])
    pix1 = highres_shape - 1
    pix2 = (highres_shape/2).astype(int)
    _ia1 = image()
    _ia.open(highres)
    _ia1.open(lowres)
    highres_units = _ia.coordsys().units()
    lowres_units = _ia1.coordsys().units()
    _qa = quanta()
    try:
        for p in (pix0, pix1, pix2):
            highres_world = _ia.toworld(p)['numeric']
            lowres_world = _ia1.toworld(p)['numeric']
            for i in len(p):
                if highres_units[i] == lowres_units[i]:
                    if highres_world[i] != lowres_world[i]:
                        raise RuntimeError(
                            highres + ' and ' + lowres + ' do not have coincident '
                            + ' coordinate systems but they must'
                        )
                else:
                    lowres_qa = _qa.quantity(lowres_world[i], lowres_units[i])
                    x = _qa.convert(lowres_qa, highres_units[i])['value']
                    if x != highres_world[i]:
                        raise RuntimeError(
                            highres + ' and ' + lowres + ' do not have coincident '
                            + ' coordinate systems but they must'
                        )
    finally:
        _ia.done()
        _ia1.done()

    # stuff pixel values into dask arrays. The axes along which the FFT is
    # applied must have only one chunk.
    dir_axes = [
        index for index, coord in enumerate(highres_coordtypes)
        if coord == 'Direction'
    ]
    ndirs = len(dir_axes)
    if ndirs != 2:
        raise RuntimeError(
            'Wrong number of direction axes. Must be 2 but found ' + str(ndirs)
        )
    chunksize = highres_shape
    for i in range(len(highres_shape)):
        if i not in ndirs:
            chunksize[i] = 1
    _ia.open(highres)
    _ia1.open(lowres)
    try:
        if np.prod(highres_shape) <= 2e7:
            # should easily fit in memory
            highres_pix = da.fromarray(_ia.getchunk(), chunks=chunksize)
            lowres_pix = da.fromarray(_ia1.getchunk(), chunks=chunksize)
        else:
            # too big to reliably load all pixels into memory at once, so
            # read in one channel/stokes at a time
            reg_shape = highres_shape[:]
            for i in range(len(reg_shape)):
                if i not in ndirs:
                    reg_shape[i] = 1
            nloops = np.prod(reg_shape)
            for i in range(nloops):
                blc = np.zeros([len(reg_shape)])


    finally:
        _ia.done()
        _ia1.done()

    
