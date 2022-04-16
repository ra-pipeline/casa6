from __future__ import absolute_import
import os

from casatasks.private.casa_transition import is_CASA6
from casatools import image, quanta, table
from casatasks import casalog

from .ialib import pixels_to_da, da_to_pixels

import numpy as np
import dask.array as da

def feather2(
    imagename=None, highres=None, lowres=None, sdweight=None, 
    # effdishdiam=None,
    # lowpassfiltersd=None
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
    sdweight -- weight to give single dish image relative to interferometer
                image
    """
    high = {}
    low = {}
    try:
        casalog.origin('feather2')
        high = __check_image(highres)
        low = __check_image(lowres)
        __comp_images(high, low)
        beam_area_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa = __do_beam_quants(high, low)
        # The axes along which the FFT is applied must have only one chunk.
        chunksize = high['shape'].copy()
        chunksize[2:] = 1
        high['fft'] = __da_fft(high['ia'], chunksize)
        low['fft'] = __da_fft(low['ia'], chunksize)
        w = __do_w(
                shape=low['shape'], inc=abs(low['inc'][0]), bmaj=low_bmaj,
                bmin=low_bmin, sinpa=low_sin_pa, cospa=low_cos_pa
            )
        one_minus_w = 1 - w
        numer = one_minus_w*high['fft'] + sdweight*beam_area_ratio*low['fft']
        denom = one_minus_w + sdweight*w
        feather = __da_ifft(numer/denom)
    finally:
        for d in (high, low):
            if 'ia' in d:
                d['ia'].done()
            if 'csys' in d:
                d['csys'].done()

    """
    try:
        combined_fft = highres_fft + beam_ratio*lowres_fft
        final = da.fft.ifft2(combined_fft, axes=[0, 1])
        _ia.fromshape(imagename, shape=highres_shape, csys=highres_csys.torecord())
        _ia.setbrightnessunit(highres_bunit)
        da_to_pixels(da.real(final), _ia)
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
    """

def __check_image(imagename):
    # various image checks
    _ia = image()
    _ia.open(imagename)
    beam = _ia.restoringbeam()
    if not beam:
        raise RuntimeError(f'{imagename} has no restoring beam but it must')
    bunit = _ia.brightnessunit()
    if bunit != 'Jy/beam':
        if bunit:
            msg = (
                    f'{imagename} has brightness unit of {bunit} but it must '
                    'be Jy/beam'
                )
        else:
            msg = f'{imagename} has no brightness unit but it must be Jy/beam'
        raise RuntimeError(msg)
    shape = _ia.shape()
    ndim = len(shape)
    if ndim not in (2, 3, 4):
        raise RuntimeError('Only images of 2, 3, or 4 dimensions are supported')
    csys = _ia.coordsys()
    ctypes = csys.axiscoordinatetypes()
    cunit = csys.units()
    dir_axes = [
            index for index, coord in enumerate(ctypes)
            if coord == 'Direction'
        ]
    ndirs = len(dir_axes)
    if ndirs != 2:
        raise RuntimeError(
                f'Wrong number of direction axes in {imagename}. Must be 2 but '
                'found {ndirs}'
            )
    # Forcing dir_axes to a pre-defined value is the only way to make
    # slicing relatively simple
    if dir_axes != [0, 1]:
        raise RuntimeError(
                f'Direction axes in {imagename} must be axes 0 and 1, please '
                'run ia.transpose() or task imtrans to transpose the images so '
                'the direction axes are 0 and 1'
            )
    if shape[0] != shape[1]:
        raise RuntimeError(
                f'Direction axes in {imagename} must have the same number of '
                'pixels'
            )
    if shape[0] % 2 != 0:
        raise RuntimeError(
                f'Direction axes in {imagename} must have an even number of '
                'pixels '
            )
    inc = abs(csys.increment()['numeric'][0])
    _qa = quanta()
    inc_qa = qa.quantity(inc, cunit[0])
    inc = qa.convert(inc_qa, 'rad')['value']
    if abs(inc[0]) != abs(inc[1]):
        raise RuntimeError(
                f'Direction coordinate pixels in {imagename} must be square '
            )
    # inc is numerical value of direction pixel width in radians
    ret = {
            'name': imagename, 'ia': _ia, 'beam': beam, 'bunit': bunit,
            'shape': shape, 'ndim': ndim, 'csys': csys, 'ctypes': ctypes,
            'cunit': cunit, 'inc': inc 
        }
    return ret

def __comp_images(high, low):
    if (
        (high['ndim'] == low['ndim'])
        and (high['shape'] == low['shape']).all()
    ):
        shape = high['shape']
    else:
        raise RuntimeError(
                f'{high["name"]} and {low["name"]} do not have the same shape'
                ' but they must'
            )
    if not (
        low['csys'].names() == high['csys'].names()
        and high['ctypes'] == low['ctypes'] 
    ):
        raise RuntimeError(
                f'{high["name"]} and {low["name"]} do not have the same'
                ' coordinate axes in same order but they must'
            )
    # pixel coord origin
    pix0 = np.zeros([len(shape)])
    # max pixel coord value
    pix1 = shape - 1
    # center pixel coord value
    pix2 = (shape/2).astype(int)
    _qa = quanta()
    emsg = (
            f'{high["name"]} and {low["name"]} do not have coincident '
            'coordinate systems but they must'
       )
    for p in (pix0, pix1, pix2):
        high_world = high['ia'].toworld(p)['numeric']
        low_world = low['ia'].toworld(p)['numeric']
        for i in range(high['ndim']):
            if high['cunit'][i] == low['cunit'][i]:
                if high_world[i] != low_world[i]:
                    raise RuntimeError(emsg)
            else:
                low_qa = _qa.quantity(low_world[i], low['cunit'][i])
                x = _qa.convert(low_qa, high['cunit'][i])['value']
                if x != high_world[i]:
                    raise RuntimeError(emsg)


def __da_fft(ia, chunksize):
    """
    ia = open image tool
    return a dask array containing the fft'ed pixel values
    """
    pix = pixels_to_da(ia, chunksize)
    axes = (0, 1)
    fft = da.fft.fftshift(
        da.fft.fft2(
            da.fft.ifftshift(pix, axes=axes), axes=axes
        ), axes=axes
    )
    return fft


def _da_ifft(pix):
    return da.fft.ifftshift(da.ifft.fft2(da.fft.fftshift(pix), axes=[0, 1]))


def __do_beam_quants(high, low):
    """
    return beam_area_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa
    beam_area_ratio: compute and return the beam ratio as either a scalar if
        both beams are global "classical" beams, or a dask array if at least
        one image has per-plane beams
    low_bmaj: low resolution image beam major axis in radians. If low resolution
        image has a single beam, then this quantity will be a scalar, else a
        dask array of shape of the input images. Needed to compute w.
    low_bmin: low resolution image beam minor axis in radians. If low resolution
        image has a single beam, then this quantity will be a scalar, else a
        dask array of shape of the input images. Needed to compute w.
    low_sin_pa: low resolution image sine of beam position angle. If low
        resolution image has a single beam, then this quantity will be a scalar,
        else a dask array of shape of the input images. Needed to compute w.
    low_cos_pa: low resolution image cosine of beam position angle. If low
        resolution image has a single beam, then this quantity will be a scalar,
        else a dask array of shape of the input images. Needed to compute w.
    """
    as2 = 'arcsec2'
    high_single_beam = 'major' in high['beam']
    low_single_beam = 'major' in low['beam']
    # high_beam_area = high['ia'].beamarea()[as2] if high_single_beam else None
    # low_beam_area = low['ia'].beamarea()[as2] if low_single_beam else None
    beam_ratio = high['ia'].beamarea()[as2]/low['ia'].beamarea()[as2]
    if low_single_beam:
        low_bmaj, low_bmin, low_sin_pa, low_cos_pa = __beam_parts(low['beam'])
        if high_single_beam and low_single_beam:
            # both images have a single beam
            # return scalars
            return beam_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa
    else:
        low_beams = low['ia'].restoringbeam(-1, -1)
    # else at least on image has per-plane beams
    # add degenerate axes to fill the direction axes positions
    beam_ratio = da.from_array(beam_ratio[np.newaxis, np.newaxis])
    # ndim = len(low['shape'])
    # beam_array_shape = ndim * [1]
    # beam_array_shape[2:] = low['shape'][2:]
    beam_array_shape = beam_ratio.shape
    ctypes = high['ctypes']
    spectral = ctypes.index('Spectral') if 'Spectral' in ctypes else -1
    stokes = ctypes.index('Stokes') if 'Stokes' in ctypes else -1
    if spectral == -1 and stokes == -1:
        raise RuntimeError(
            'Can find neither spectral nor stokes axes in an image '
            'that has per-plane beams. Something is inconsistent'
        )
    # if both have per-plane beams, it doesn't matter which is used
    # for multi_beam
    multi_beam = low['beam'] if high_single_beam else high['beam']
    nchan = multi_beam['nChannels']
    nstokes = multi_beam['nStokes']
    if not low_single_beam:
        low_bmaj = np.zeros(beam_array_shape)
        low_bmin = np.zeros(beam_array_shape)
        low_sin_pa = np.zeros(beam_array_shape)
        low_cos_pa = np.zeros(beam_array_shape)
    ha = high_beam_area
    la = low_beam_area
    if ndim == 3:
        has_spectral = spectral > 0
        n = nchan if has_spectral else nstokes
        chan = 0
        stokes = 0
        for i in range(n):
            if has_spectral:
                chan = i
            else:
                stokes = i
            if not high_beam_area:
                # ha = high['ia'].beamarea(channel=chan, polarization=stokes)[as2]
            if not low_beam_area:
                # la = low['ia'].beamarea(channel=chan, polarization=stokes)[as2]
                # beam_ratio[:, :, i] = ha/la
                (
                        low_bmaj[:, :, i], low_bmin[:,:,i], low_sin_pa[:,:,i], low_cos_pa[:,:,i]
                    ) = __beam_parts(low_beams[f'*{i}'])
    else:
        # ndim must be 4
        if spectral < 0 or stokes < 0:
            raise RuntimeError(
                'Cannot find one of either the spectral or stokes axis '
                'in a 4-d image'
            )
        spectral_is_first = spectral == 2
        for i in range(nchan):
            for j in range(nstokes):
                chan = i if spectral_is_first else j
                stokes = j if spectral_is_first else i
                if not high_beam_area:
                    # ha = high['ia'].beamarea(channel=chan, polarization=stokes)[as2]
                if not low_beam_area:
                    # la = low['ia'].beamarea(channel=chan, polarization=stokes)[as2]
                    (
                        low_bmaj[:, :, i,j], low_bmin[:,:,i,j],
                        low_sin_pa[:,:,i,j], low_cos_pa[:,:,i,j]
                    ) = __beam_parts(low_beams[f'*{chan}'][f'*{stokes}'])
                # beam_ratio[:,:,i,j] = ha/la
    # beam_ratio = da.from_array(beam_ratio)
    low_bmaj = da.from_array(low_bmaj)
    low_bmin = da.from_array(low_bmin)
    low_sin_pa = da.from_array(low_sin_pa)
    low_cos_pa = da.from_array(low_cos_pa)
    return beam_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa 


def __do_w(shape, inc, bmaj, bmin, sin_pa, cos_pa):
    """
    the beam-related input parameters should be all dask arrays or all scalars
    inc should be the direction pixel width in radians
    """
    u, v = __create_uv_array(shape, inc)
    c = -np.pi*np.pi/(4*np.log(2))
    t1 = bmaj*(u*sin_pa - v*cos_pa)
    t2 = bmin*(u*cos_pa + v*sin_pa)
    earg = c*(t1*t1 + t2*t2)
    # don't compute the expensive exponential when its value
    # is essentially 0
    w = da.where(earg > -20, da.exp(earg), 0)
    chunksize = len(shape) * [1]
    chunksize[:2] = shape[:2]
    w = w.rechunk(chunksize)
    return w


def __create_uv_array(shape, inc):
    """ 
    inc should be the direction pixel width in radians
    """
    chunksize = len(shape) * [1] 
    u_shape = chunksize.copy()
    u_shape[0] = shape[0]
    v_shape = chunksize.copy()
    v_shape[1] = shape[1]
    limit = 1/(2*inc)
    u = da.linspace(-limit, limit, shape[0], endpoint=False)
    u = u.reshape(u_shape)
    v = u.copy().reshape(v_shape)
    return u, v


def __beam_parts(beam):
    """
    for computation of w
    """
    _qa = quanta()
    bmaj_rad = _qa.convert(_qa.quantity(beam['major']), 'rad')['value']
    bmin_rad = _qa.convert(_qa.quantity(beam['minor']), 'rad')['value']
    bpa_rad = _qa.convert(_qa.quantity(beam['positionangle']), 'rad')['value']
    sin_bpa = np.sin(bpa_rad)
    cos_bpa = np.cos(bpa_rad)
    return bmaj_rad, bmin_rad, sin_bpa, cos_bpa

