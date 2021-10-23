from __future__ import absolute_import
import os

from casatasks.private.casa_transition import is_CASA6
from casatools import image, quanta, table
from casatasks import casalog
import numpy as np
import dask.array as da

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
    highres_beam = _ia.restoringbeam()
    highres_bunit = _ia.brightnessunit()
    if not highres_beam:
        raise(highres + ' has no restoring beam but it must')
    highres_shape = _ia.shape()
    highres_csys = _ia.coordsys()
    _ia.done()
    ndim = len(highres_shape) 
    _ia.open(lowres)
    lowres_shape = _ia.shape()
    lowres_csys = _ia.coordsys()
    lowres_beam = _ia.restoringbeam()
    _ia.done()
    lowres_coordtypes = lowres_csys.axiscoordinatetypes()
    highres_coordtypes = highres_csys.axiscoordinatetypes()
    try:
        if ndim not in [2, 3, 4]:
            raise RuntimeError('Only images of 2, 3, or 4 dimensions are supported')
        if not lowres_beam:
            raise RuntimeError(lowres + ' has no restoring beam but it must')
        if 'major' not in lowres_beam:
            raise RuntimeError(lowres + ' cannot have multiple beams')
        if not (
            (ndim == len(lowres_shape))
            and (highres_shape == lowres_shape).all()
        ):
            raise RuntimeError(
                highres + ' and ' + lowres
                + ' do not have the same shape but they must'
            )
        if not (
            (lowres_csys.names() == highres_csys.names())
            and (highres_coordtypes == lowres_coordtypes) 
        ):
            raise RuntimeError(
                highres + ' and ' + lowres + ' do not have the same coordinate '
                + 'axes in same order but they must'
            )
    finally:
        highres_csys.done()
        lowres_csys.done()
    pix0 = np.zeros([len(highres_shape)])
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
            print('p', p)
            highres_world = _ia.toworld(p)['numeric']
            lowres_world = _ia1.toworld(p)['numeric']
            for i in range(ndim):
                if highres_units[i] == lowres_units[i]:
                    if highres_world[i] != lowres_world[i]:
                        print('if block high_res', highres_world[i], 'low_res', lowres_world[i])
                        raise RuntimeError(
                            highres + ' and ' + lowres + ' do not have coincident '
                            + 'coordinate systems but they must'
                        )
                else:
                    lowres_qa = _qa.quantity(lowres_world[i], lowres_units[i])
                    x = _qa.convert(lowres_qa, highres_units[i])['value']
                    if x != highres_world[i]:
                        print('if block', highres_world[i], x)
                        raise RuntimeError(
                            highres + ' and ' + lowres + ' do not have coincident '
                            + 'coordinate systems but they must'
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
    # Forcing dir_axes to a pre-defined value is the only way to make slicing relatively simple
    if dir_axes != [0, 1]:
        raise RuntimeError(
            'Direction axes must be axes 0 and 1, please run ia.transpose() or task '
            + 'imtrans to transpose the images so the direction axes are 0 and 1'
        )
    chunksize = highres_shape.copy()
    for i in range(ndim):
        if i not in dir_axes:
            chunksize[i] = 1
    _ia.open(highres)
    _ia1.open(lowres)
    try:
        if ndim == 2 or np.prod(highres_shape) <= 1e8:
            # should easily fit in memory
            highres_pix = da.from_array(_ia.getchunk(), chunks=chunksize)
            lowres_pix = da.from_array(_ia1.getchunk(), chunks=chunksize)
        else:
            # too big to reliably load all pixels into memory at once, so
            # read in one channel/stokes at a time
            highres_pix = da.from_delayed(0.0, shape, chunks=chunksize)
            lowres_pix = da.from_delayed(0.0, shape, chunks=chunksize)
            # I cannot figure out a general way to set portions of the
            # dask array that is independent of the dimensions of the
            # image, so I'm afraid it will have to be done based
            # on the number of dimensions. Yuck.
            blc = ndim * [0]
            trc = highres_shape.copy()
            if ndim == 3:
                for i in range(highres_shape[2]):
                    blc[2] = i
                    trc[2] = i
                    reg = _rg.box(blc, trc)
                    highres_pix[:, :, i] = _ia.getregion(region=reg)
                    lowres_pix[:, :, i] = _ia1.getregion(region=reg)
            else:
                # ndim = 4
                for i in range(highres_shape[2]):
                    blc[2] = i
                    trc[2] = i
                    for j in range(highres_shape[3]):
                        blc[3] = j
                        trc[3] = j
                        reg = _rg.box(blc, trc)
                        highres_pix[:, :, i, j] = _ia.getregion(region=reg)
                        lowres_pix[:, :, i, j] = _ia1.getregion(region=reg)
        print('c highres_shape', highres_shape)
        highres_fft = da.fft.fft2(highres_pix, axes=[0, 1])
        lowres_fft = da.fft.fft2(lowres_pix, axes=[0, 1])
        highres_csys = _ia.coordsys()
        as2 = 'arcsec2'
        if 'major' in highres_beam:
            # both images have a single beam
            beam_ratio = _ia.beamarea()[as2]/_ia1.beamarea()[as2]
        else:
            # per-plane beams
            spectral = -1
            stokes = -1
            if 'Spectral' in lowres_coordtypes:
                spectral = lowres_coordtypes.index('Spectral')
            if 'Stokes' in lowres_coordtypes:
                stokes = lowres_coordtypes.index('Stokes')
            if spectral == -1 and stokes == -1:
                raise RuntimeError(
                    'Cannot find neither spectral nor stokes axes in an image '
                    + 'that has per-plane beams. Something is inconsistent'
                )
            beam_ratio = da.zeros(lowres_shape)
            lowres_beamarea = _ia1.beamarea()[as2]
            nchan = highres_beam['nChannels']
            nstokes = highres_beam['nStokes']
            if ndim == 3:
                if spectral > 0:
                    # spectral axis number must be 2
                    for i in range(nhan):
                        beam_ratio[:, :, i] = _ia.beamarea(channel=i)[as2]
                else:
                    # has stokes axis and no spectral axis
                    for i in range(nstokes):
                        beam_ratio[:, :, i] = _ia.beamarea(stokes=i)[as2]
            else:
                # ndim = 4
                if spectral < 0 or stokes < 0:
                    raise RuntimeError(
                        'Cannot find one of either the spectral or stokes axis '
                        + 'in a 4-d image'
                    )
                spectral_is_first = spectral == 2
                sub_da_shape = highres_shape.copy()
                sub_da_shape[2: 4] = 1
                outer_da_list =  []
                for i in range(nchan):
                    inner_da_list = []
                    for j in range(nstokes):
                        if spectral_is_first:
                            # stokes must equal 3
                            x = np.full(
                                sub_da_shape,
                                _ia.beamarea(channel=i, polarization=j)[as2]
                            )
                        else:
                            # stokes axis must be 2, chan axis must be 3
                            x = np.full(
                                sub_da_shape,
                                _ia.beamarea(channel=j, polarization=i)[as2]
                            )
                        inner_da_list.append(da.from_array(x))
                    y = da.concatenate(inner_da_list, axis=stokes)
                    outer_da_list.append(y)
                beam_ratio = da.concatenate(outer_da_list, axis=spectral)
                beam_ratio = da.rechunk(beam_ratio, chunksize)
            beam_ratio /= lowres_beamarea
        combined_fft = highres_fft + beam_ratio*lowres_fft
        final = da.fft.ifft2(combined_fft, axes=[0, 1])

        _ia.fromshape(imagename, shape=highres_shape, csys=highres_csys.torecord())
        _ia.setbrightnessunit(highres_bunit)
        if ndim == 2 or np.prod(highres_shape) <= 1e8:
            # should easily fit in memory
            x = da.real(final).compute()
            print('type(x)', type(x))
            print('x shape', x.shape, 'image shape', _ia.shape())
            _ia.putchunk(x)
        _ia.done()
        _tb = table()
        _tb.open(highres)
        imageinfo = _tb.getkeyword('imageinfo')
        _tb.open(imagename, nomodify=False)
        _tb.putkeyword('imageinfo', imageinfo)
        _tb.done()
    finally:
        _ia.done()
        _ia1.done()
        highres_csys.done()
        
