from __future__ import absolute_import
import os

from casatasks.private.casa_transition import is_CASA6
from casatools import image, quanta, table 
from casatasks import casalog, xdsread, xdswrite 

from .cngi_io import read_image, write_image

# from .ialib import pixels_to_da, da_to_pixels

import numpy as np
import dask.array as da
import math

# import xarray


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
    ia = None
    try:
        casalog.origin('feather2')
        high = __check_image(highres)
        low = __check_image(lowres)
        __comp_images(high, low)
        beam_area_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa = __do_beam_quants(high, low)
        # The axes along which the FFT is applied must have only one chunk.
        chunksize = high['shape'].copy()
        # chunksize needs to be 5-D for cngi
        chunksize = np.append(chunksize, [1])
        chunksize[2:] = 1
        chunksize[3] = 4
        chunksize = tuple(chunksize)
        high['fft'], base_xds = __da_fft(high['ia'], chunksize)
        # persist() because we need to use this for the feather image caclulation
        # and the return dict
        high['fft'] = high['fft'].persist()
        low['fft'] = __da_fft(low['ia'], chunksize)[0].persist()
        w = __do_w(
            shape=low['shape'], inc=abs(low['inc'][0]), bmaj=low_bmaj,
            bmin=low_bmin, sinpa=low_sin_pa, cospa=low_cos_pa
        )
        # one_minus_w needed for return struct as well, so persist()
        one_minus_w = (1 - w).persist()
        one_minus_w_high_fft = (one_minus_w*high['fft'])
        s_bar_low_fft = sdweight*beam_area_ratio*low['fft']
        numer = one_minus_w_high_fft + s_bar_low_fft
        # S*w needed for return struct as well, so persist()
        sdweight_times_w = (sdweight*w).persist()
        denom = one_minus_w + sdweight_times_w
        # term to be ifft'ed is used in return struct, so persist()
        fourier_term = (numer/denom).persist()
        # convert back to single precision
        feather_da = __da_ifft(fourier_term).astype('float32')
        feather_xds = base_xds.copy(data={'IMAGE': feather_da})
        write_image(
            feather_xds, imagename, portion='IMAGE', masks=False,
            history=True, verbose=False, execute=True
        )
        # uvscale is uv distance scale in wavelenghts/pixel
        uvscale = 1/(high['inc'][0]*high['shape'][0])
        return __create_return_struct(
            uvscale, high, low, sdweight, beam_area_ratio,
            one_minus_w, sdweight_times_w, fourier_term
        )
    finally:
        for d in (high, low):
            if 'ia' in d:
                d['ia'].done()
            if 'csys' in d:
                d['csys'].done()
        if ia:
            ia.done()


def __check_image(imagename):
    # various image checks
    _ia = image()
    _ia.open(imagename)
    beam = _ia.restoringbeam()
    if not beam:
        raise RuntimeError(f'{imagename} has no restoring beam but it must')
    beamarea = _ia.beamarea()['pixels']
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
            f'found {ndirs}'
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
    inc = abs(csys.increment()['numeric'])
    _qa = quanta()
    inc_qa = _qa.quantity(inc, cunit[0])
    inc = _qa.convert(inc_qa, 'rad')['value']
    if abs(inc[0]) != abs(inc[1]):
        raise RuntimeError(
            f'Direction coordinate pixels in {imagename} must be square '
        )
    # inc is numerical value of direction pixel width in radians
    ret = {
        'name': imagename, 'ia': _ia, 'beam': beam, 'beamarea': beamarea,
        'bunit': bunit, 'shape': shape, 'ndim': ndim, 'csys': csys,
        'ctypes': ctypes, 'cunit': cunit, 'inc': inc 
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
    # pix = pixels_to_da(ia, chunksize)
    # modify __da_fft to take an image name raather than image tool
    xds = read_image(ia.name(), masks=False, history=False, chunks=chunksize, verbose=False) 
    axes = (0, 1)
    fft = da.fft.fftshift(
        da.fft.fft2(
            da.fft.ifftshift(xds.IMAGE, axes=axes), axes=axes
        ), axes=axes
    )
    return fft, xds


def __da_ifft(pix):
    myifft = da.fft.ifftshift(da.fft.ifft2(da.fft.fftshift(pix), axes=[0, 1]))
    imagmax = da.max(da.absolute(da.imag(myifft)))
    if imagmax > 1e-10:
        raise RuntimeError(
            'ifft result should be real, but the maximum imaginary value is '
            f'{imagmax}'
        )
    return da.real(myifft)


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
    high_single_beam = 'major' in high['beam']
    low_single_beam = 'major' in low['beam']
    beam_ratio = high['beamarea']/low['beamarea']
    if low_single_beam:
        low_bmaj, low_bmin, low_sin_pa, low_cos_pa = __beam_parts(low['beam'])
        if high_single_beam and low_single_beam:
            # both images have a single beam
            # return scalars
            return beam_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa
    else:
        low_beams = low['ia'].restoringbeam(-1, -1, mbret='matrix')
        _qa = quanta()
        low_bmaj = da.from_array(
            _qa.convert(_qa.quantity(low_beams['major']), 'rad')['value']
        )
        low_bmin = da.from_array(
            _qa.convert(_qa.quantity(low_beams['minor']), 'rad')['value']
        )
        pa_rad = da.from_array(
            _qa.convert(_qa.quantity(low_beams['pa']), 'rad')['value']
        )
        low_sin_pa = da.sin(pa_rad)
        low_cos_pa = da.cos(pa_rad)
    # else at least on image has per-plane beams
    # add degenerate axes to fill the direction axes positions
    # persist it because it needs to be used also in the return data
    # struct computation
    beam_ratio = da.from_array(beam_ratio[np.newaxis, np.newaxis]).persist()
    return beam_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa 


def __do_w(shape, inc, bmaj, bmin, sinpa, cospa):
    """
    the beam-related input parameters should be all dask arrays or all scalars
    inc should be the direction pixel width in radians
    """
    u, v = __create_uv_array(shape, inc)
    c = -np.pi*np.pi/(4*np.log(2))
    t1 = bmaj*(u*sinpa - v*cospa)
    t2 = bmin*(u*cospa + v*sinpa)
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
    bmaj and bmin in radians are returned
    """
    _qa = quanta()
    bmaj_rad = _qa.convert(_qa.quantity(beam['major']), 'rad')['value']
    bmin_rad = _qa.convert(_qa.quantity(beam['minor']), 'rad')['value']
    bpa_rad = _qa.convert(_qa.quantity(beam['positionangle']), 'rad')['value']
    _qa.done()
    sin_bpa = math.sin(bpa_rad)
    cos_bpa = math.cos(bpa_rad)
    return bmaj_rad, bmin_rad, sin_bpa, cos_bpa


def __create_return_struct(
    uvscale, high, low, sdweight, beam_area_ratio, one_minus_w,
    sdweight_times_w, fourier_term
):
    """
    scale is the uv distance scale in wavelengths/pixel
    the beamareas are in pixels
    """
    shape = high['shape']
    ndim = len(shape)
    distance_matrix = __make_distance_matrix(shape[0], shape[1], ndim)
    # annular width in pixels
    annular_width = 5
    ann = lambda inner, outer: da.logical_and(
        distance_matrix >= inner, distance_matrix < outer
    ).persist()
    max_r = min(int(shape[0]/2), int(shape[1]/2)) - annular_width
    ret = {}
    ret['uvdist radii pixels'] = [
        (r, r + annular_width) for r in range(0, max_r, annular_width)
    ]
    ret['uvdist radii wavelengths'] = [
        (r*uvscale, uvscale*(r + annular_width))
        for r in range(0, max_r, annular_width)
    ]
    ann_masks = [
        ann(r, r + annular_width) for r in range(0, max_r, annular_width)
    ]
    ret['n pixels'] = np.array([ da.sum(m).compute() for m in ann_masks ])
    # in order to get broadcasting correct
    if ndim == 2:
        npix = ret['n pixels']
    elif ndim == 3:
        npix = ret['n pixels'][:, None]
    elif ndim == 4:
        npix = ret['n pixels'][:, None, None]
    ndim = len(shape)
    # high_fft_flux = (high['fft']/high['beamarea']).persist()
    high_fft_rings = [ da.absolute(m*high['fft']) for m in ann_masks ]
    # can't use mean instead of sum here, buecause mean will use all pixels
    # in plane, not just the ones in the annuli
    ret['high res fft amp per pix avg'] = np.array(
        [ da.sum(hfr, axis=[0, 1]).compute() for hfr in high_fft_rings ]
    )/npix
    # low_fft_flux = (low['fft']/low['beamarea']).persist()
    low_fft_rings = [
        da.absolute(m*sdweight*beam_area_ratio*low['fft']) for m in ann_masks
    ]
    ret['sdweight*(beam area ratio)*(low res fft amp per pix avg)'] = np.array(
        [ da.sum(lfr, axis=[0, 1]).compute() for lfr in low_fft_rings ]
    )/npix
    ret['1-w per pix avg'] = np.array(
        [ da.sum(m*one_minus_w, axis=[0, 1]) for m in ann_masks ]
    )/npix
    ret['sdweight*w per pix avg'] = np.array(
        [ da.sum(m*sdweight_times_w, axis=[0, 1]) for m in ann_masks ]
    )/npix
    ret['amp fourier term per pix avg'] = np.array(
        [ da.sum(m*da.absolute(fourier_term), axis=[0, 1]) for m in ann_masks ]
    )/npix
    return ret
    
        
def __make_distance_matrix(height, width, ndim):
    """
    makes the matrix of distances in pixel units used to make the annular bins for
    return to the user
    return persisted da
    """
    center = (int(height/2), int(width/2))
    x, y = np.ogrid[:height, :width]
    dx = x - center[0]
    dy = y - center[1]
    if ndim == 2:
        return da.from_array(np.sqrt(dx*dx + dy*dy)).persist()
    elif ndim == 3:
        da.from_array(np.sqrt(dx*dx + dy*dy)).reshape([height, width, 1]).persist()
    elif ndim == 4:
        return da.from_array(np.sqrt(dx*dx + dy*dy)).reshape([height, width, 1, 1]).persist()
    raise RuntimeError('unhandled number of dimensions')

