from __future__ import absolute_import
import os

from casatools import image, quanta, regionmanager, table 
from casatasks import casalog 

import dask, dask.array as da, math, numpy as np, time, xarray, zarr

start = None
__first_read = None
__feather_read_write_queue = None
# __feather_read_lock = None
__first_write = None
# __feather_read_queue = None


def feather2(
    imagename, highres, lowres, sdweight, dozarr 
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
    dozarr -- convert images to zarr and use zarr files for parallel processing
    """
    global start
    start = time.time()
    global __first_read
    __first_read = True
    global __feather_read_write_queue
    # __feather_read_write_queue = {}
    __feather_read_write_queue = []
    global __first_write
    __first_write = True
    global __feather_write_queue
    __feather_write_queue = []
    global __feather_write_count
    __feather_write_count = 0
    # global __feather_read_lock
    #__feather_read_lock = False
    # global __feather_read_queue
    # __feather_read_queue = []
    high = {}
    low = {}
    ia = None
    try:
        casalog.origin('feather2')
        high = __check_image(highres)
        low = __check_image(lowres)
        __comp_images(high, low)
        print(f'compute beam area ratio at {time.time()-start}')
        beam_area_ratio, low_bmaj, low_bmin, low_sin_pa, low_cos_pa = __do_beam_quants(high, low)
        # The axes along which the FFT is applied must have only one chunk.
        shape = high['shape']
        chunksize = get_processing_chunksize(shape)
        print(f'using chunksize {chunksize}')
        if dozarr:
            high['zarr'] = highres.strip(os.path.sep) + '.zarr'
            print(f'create {high["zarr"]} at {time.time()-start}')
            image_to_zarr(highres, high['zarr'], shape)
            high_pixels = da.from_zarr(high['zarr'], chunks=chunksize)
            low['zarr'] = lowres.strip(os.path.sep) + '.zarr'
            print(f'create {low["zarr"]} at {time.time()-start}')
            image_to_zarr(lowres, low['zarr'], shape)
            low_pixels = da.from_zarr(low['zarr'], chunks=chunksize)
        else:
            high_xds = image_to_xds(highres, history=False, chunks=chunksize)
            high_pixels = high_xds.IMAGE
            low_xds = image_to_xds(lowres, history=False, chunks=chunksize)
            low_pixels = low_xds.IMAGE
        print(f'compute high fft at {time.time()-start}')
        high['fft'] = __da_fft(high_pixels)
        print(f'compute low fft at {time.time()-start}')
        low['fft'] = __da_fft(low_pixels)
        print(f'compute w at {time.time()-start}')
        w = __do_w(
            shape=shape, inc=abs(low['inc'][0]), bmaj=low_bmaj,
            bmin=low_bmin, sinpa=low_sin_pa, cospa=low_cos_pa
        )
        print(f'compute 1-w at {time.time()-start}')
        one_minus_w = (1 - w)

        print(f'compute feather at {time.time()-start}')
        # convert back to single precision
        feather_da = __da_ifft(
            (one_minus_w*high['fft'] + sdweight*beam_area_ratio*low['fft'])
            /(one_minus_w + sdweight*w)
        )
        if dozarr:
            zarr_out = imagename.strip(os.path.sep) + '.zarr'
            # this end point allows parallel processing to do parallel I/O to
            # zarr file
            feather_da.to_zarr(zarr_out, overwrite=True)
            # once that's done, extract from zarr and place in output image
            print(f'begin zarr_to_image at {time.time()-start}')
            zarr_to_image(zarr_out, imagename, shape)
        else:
            print(f'set feather xds at {time.time()-start}')
            feather_xds = high_xds.copy(data={'IMAGE': feather_da})
            print(f'write image at {time.time()-start}')
            xds_to_image(
                feather_xds, imagename, portion='IMAGE', masks=False,
                history=True, verbose=False, execute=True
            )
        print(f'finished at at {time.time()-start}')
        """
        # uvscale is uv distance scale in wavelenghts/pixel
        uvscale = 1/(high['inc'][0]*high['shape'][0])
        return __create_return_struct(
            uvscale, high, low, sdweight, beam_area_ratio,
            one_minus_w, sdweight_times_w, fourier_term
        )
        """
    finally:
        for d in (high, low):
            if 'ia' in d:
                d['ia'].done()
            if 'csys' in d:
                d['csys'].done()
        if ia:
            ia.done()


def compute_chunksize(shape, r):
    """
    r is the maximum size in pixels allowed for a chunk
    TODO currently assumes pixel values are single precision (4 byte)
    floats, modify to take a numeric type and compute based on that
    """
    chunksize = (len(shape)) * [1]
    chunksize[:2] = shape[:2]
    # integer division, r is the number of channel, polarization
    # planes a single chunk can hold
    r = max(1, r//(shape[0]*shape[1]))
    if r > 1:
        for i in (2, 3):
            if len(shape) > i:
                p = min(shape[i], r)
                chunksize[i] = p
                # integer division
                r = r//p
                if r == 1:
                    break
            else:
                break
    return tuple(chunksize)


def get_processing_chunksize(shape):
    return compute_chunksize(shape, 33_554_432)


def get_io_chunksize(shape):
    return compute_chunksize(shape, 268_435_456)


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


def __da_fft(darr):
    """
    ia = open image tool
    return a dask array containing the fft'ed pixel values
    """
    axes = (0, 1)
    fft = da.fft.fftshift(
        da.fft.fft2(
            da.fft.ifftshift(darr, axes=axes), axes=axes
        ), axes=axes
    )
    return fft


def __da_ifft(pix):
    print(f'start da.fft.ifft at {time.time() - start}')
    myifft = da.fft.ifftshift(da.fft.ifft2(da.fft.fftshift(pix), axes=[0, 1]))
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
    # beam_ratio = da.from_array(beam_ratio[np.newaxis, np.newaxis]).persist()
    beam_ratio = da.from_array(beam_ratio[np.newaxis, np.newaxis])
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


def __create_return_struct_old(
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
    
        
def __create_return_struct(
    uvscale, high, low, sdweight, beam_area_ratio, one_minus_w,
    sdweight_times_w, fourier_term
):
    """
    scale is the uv distance scale in wavelengths/pixel
    the beamareas are in pixels
    """
    ret = {}
    def uvdist_radii_pixels(min_pix_dist, max_pix_dist, annular_width):
        """
        Returns a list of two element tuples representing the inner annulus
        radius and the outer annular radius in pixels from min_pix_dist to
        max_pix_dist in increments of annular width
        """
        return [
            (r, r + annular_width)
            for r in range(min_pix_dist, max_pix_dist, annular_width)
        ]

    ret['uvdist radii pixels'] = uvdist_radii_pixels

    def uvdist_radii_wavelengths(min_pix_dist, max_pix_dist, annular_width):
        """
        Returns a list of two element tuples representing the inner annulus
        radius and the outer annular radius in pixels from min_pix_dist to
        max_pix_dist in increments of annular width
        """
    ret['uvdist radii wavelengths'] = [
        (r*uvscale, uvscale*(r + annular_width))
        for r in range(0, max_r, annular_width)
    ]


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
    newaxes = [i for i in range(2, ndim)]
    return da.from_array(np.expand_dims(np.sqrt(dx*dx + dy*dy), axis=newaxes))


##################################################################################################
##
## Images
## Copied and modified from Ryan's code in cngi_io
##################################################################################################

###################################

def __casa_type_to_np_dtype(casa_type):
    if casa_type == 'float':
        return np.float32
    if casa_type == 'double':
        return np.float64
    if casa_type == 'complex':
        return np.complex64
    if casa_type == 'dcomplex':
        return np.complex128


# local helper
__feather_read_count = None
__feather_read_light = None
__feather_total_read_count = None

def read_image_chunk_complex(infile, shapes, starts):
    global __first_read
    global start
    global __feather_read_count
    global __feather_read_queue
    global __feather_read_light
    global __feather_write_queue
    global __feather_total_read_count
    my_id = time.time()
    if __first_read:
        __first_read = False
        __feather_read_count = 0
        __feather_read_queue = []
        __feather_read_light = True
        __feather_total_read_count = 0
        print(f'first read at {time.time() - start}')
    __feather_read_queue.append(my_id)
    tb_tool = table()
    while (
        __feather_read_queue[0] != my_id
        or (
            not __feather_read_light and (
                len(__feather_write_queue) > 0 or __first_write
            )
        )
    ):
        time.sleep(0.05)
    tb_tool.open(infile, nomodify=True, lockoptions={'option': 'usernoread'})
    data = tb_tool.getcellslice(tb_tool.colnames()[0], 0, starts, np.array(starts) + np.array(shapes) - 1)
    tb_tool.close()
    __feather_read_count += 1
    if __feather_read_count == 18:
        __feather_read_light = False
        __feather_read_count = 0
    __feather_read_queue.pop(0);
    __feather_total_read_count += 1
    print(f'read {__feather_total_read_count} at {round(time.time() - start, 0)}')
    return data


def read_image_chunk(infile, shapes, starts):
    global start
    global __feather_read_write_queue
    global __feather_total_read_count
    global __first_read
    if __first_read:
        __first_read = False
        __feather_total_read_count = 0
    my_id = time.time()
    __feather_read_write_queue.append(my_id)
    tb_tool = table()
    trc = np.array(starts) + np.array(shapes) - 1
    rg = regionmanager()
    reg = rg.box(starts, trc)
    _ia = image()
    while __feather_read_write_queue[0] != my_id:
        time.sleep(0.05)
    # tb_tool.open(infile, nomodify=True, lockoptions={'option': 'usernoread'})
    # data = tb_tool.getcellslice(tb_tool.colnames()[0], 0, starts, np.array(starts) + np.array(shapes) - 1)
    # tb_tool.close()
    print(f'open image {infile}')
    res = _ia.open(infile)
    print(f'open image res {res}')
    print(f'get region')
    data = _ia.getregion(region=reg)
    print('got region, now close')
    _ia.close()
    print('image closed')
    __feather_read_write_queue.pop(0);
    __feather_total_read_count += 1
    print(f'end chunk read {__feather_total_read_count} at {round(time.time() - start, 0)}')
    return data


def image_to_xarray(infile, dimorder, chunks):
    print('in image_to_xarray')
    return xarray.DataArray(read_image_array(infile, chunks), dims=dimorder)


def image_to_zarr(infile, outfile, shape):
    # chunks = list(get_io_chunksize(shape))
    chunks = list(get_io_chunksize(shape))
    pixels = read_image_array(infile, chunks)
    print(f'pixels {pixels} d')
    pixels.to_zarr(outfile, overwrite=True)


###################################
# local helper
def read_image_array(infile, chunks):
    tb_tool = table()
    tb_tool.open(infile, nomodify=True, lockoptions={'option': 'usernoread'})
    print(f'read_image_array file {tb_tool.name()}')
    cshape = eval(tb_tool.getcolshapestring(tb_tool.colnames()[0])[0])
    print(f'cshape {cshape} chunks {chunks}')
    # ndim = len(cshape)
    # origin = np.repeat(0, ndim)
    # cdata = tb_tool.getcellslice(tb_tool.colnames()[0], 0, origin, origin)
    prec_type = __casa_type_to_np_dtype(
        tb_tool.coldatatype(tb_tool.colnames()[0])
    )
    tb_tool.close()
    # prec_type = cdata.dtype
    print(f'prec_type {prec_type}')
    # expand the actual data shape to the full 5 possible dims
    full_shape = cshape + [1 for rr in range(5) if rr >= len(cshape)]
    print(f'full_shape {full_shape}')
    # full_chunks = chunks[::-1] + [1 for rr in range(5) if rr >= len(chunks)]
    full_chunks = chunks + [1 for rr in range(5) if rr >= len(chunks)]
    print(f'full chunks in read_image_array {full_chunks}')
    d0slices = []
    for d0 in range(0, full_shape[0], full_chunks[0]):
        d0len = min(full_chunks[0], full_shape[0] - d0)
        d1slices = []

        for d1 in range(0, full_shape[1], full_chunks[1]):
            d1len = min(full_chunks[1], full_shape[1] - d1)
            d2slices = []

            for d2 in range(0, full_shape[2], full_chunks[2]):
                d2len = min(full_chunks[2], full_shape[2] - d2)
                d3slices = []

                for d3 in range(0, full_shape[3], full_chunks[3]):
                    d3len = min(full_chunks[3], full_shape[3] - d3)
                    d4slices = []

                    for d4 in range(0, full_shape[4], full_chunks[4]):
                        d4len = min(full_chunks[4], full_shape[4] - d4)
                        shapes = tuple([d0len, d1len, d2len, d3len, d4len][:len(cshape)])
                        starts = [d0, d1, d2, d3, d4][:len(cshape)]
                        delayed_array = dask.delayed(read_image_chunk)(infile, shapes, starts)
                        d4slices += [dask.array.from_delayed(delayed_array, shapes, prec_type)]
                    d3slices += [dask.array.concatenate(d4slices, axis=4)] if len(cshape) > 4 else d4slices
                d2slices += [dask.array.concatenate(d3slices, axis=3)] if len(cshape) > 3 else d3slices
            d1slices += [dask.array.concatenate(d2slices, axis=2)] if len(cshape) > 2 else d2slices
        d0slices += [dask.array.concatenate(d1slices, axis=1)] if len(cshape) > 1 else d1slices
    return dask.array.concatenate(d0slices, axis=0)


#############################################################################
##
## read_image() - read an image from casacore format to delayed xds
##
#############################################################################
def image_to_xds(infile, masks=True, history=True, chunks=None, verbose=False):
    """
    Read casacore format Image to xarray Image Dataset format

    Parameters
    ----------
    infile : str
        Input image filename (.image or .fits format)
    masks : bool
        Also read image masks as additional image data_vars. Default is True
    history : bool
        Also read history log table. Default is True
    chunks: tuple or list
        Can be used to set a specific chunk shape (with a tuple of ints), or to control the optimization used for automatic chunking (with a list of ints).
        A TUPLE of ints in the form of (l, m, chan, pol, component) will use a fixed chunk shape. A LIST or numpy array of ints in the form of [idx1, etc]
        will trigger auto-chunking optimized for the given indices, with l=0, m=1, chan=2, pol=3, component=4. Default None uses auto-chunking with a best
        fit across all dimensions (probably sub-optimal for most cases).

    Returns
    -------
    xarray.core.dataset.Dataset
        new xarray Datasets of Image data contents
    """
    infile = os.path.expanduser(infile)
    print(f'chunks at begin of read_image {chunks}')
    # IA = ia()
    IA = image()
    # QA = qa()
    QA = quanta()
    rc = IA.open(infile)
    csys = IA.coordsys()
    ims = IA.shape()  # image shape
    attrs = extract_table_attributes(infile)
    if verbose: print('opening %s with shape %s' % (infile, str(ims)))

    # construct a mapping of dimension names to image indices
    diraxes = [aa.lower().replace(' ', '_') for cc in attrs['coords'].items() if (cc[0][:-1] in ['direction', 'linear']) and len(cc[1]['axes']) >= 2 for aa in cc[1]['axes']]
    dimmap = [(coord[:-1]+str(ii), ci) for coord in attrs['coords'] if coord[:-1] in ['direction', 'stokes', 'spectral', 'linear'] for ii,ci in enumerate(attrs['coords']['pixelmap%s' % coord[-1]])]
    dimmap = [(rr[0].replace('stokes0','pol').replace('spectral0','chan').replace('direction0','l').replace('direction1','m'), rr[1]) for rr in dimmap]
    if ('linear0' in np.vstack(dimmap)[:,0]) and ('linear1' in np.vstack(dimmap)[:,0]):
        dimmap = [(rr[0].replace('linear0', 'l').replace('linear1', 'm'), rr[1]) for rr in dimmap]
    dimmap = [(rr[0].replace('linear0', 'component'), rr[1]) for rr in dimmap if rr[1] >= 0]
    dimmap = dict([(diraxes[int(rr[0][-1])], rr[1]) if rr[0].startswith('linear') or rr[0].startswith('direction') else rr for rr in dimmap])

    # compute world coordinates for spherical dimensions
    sphr_dims = [dimmap['l'], dimmap['m']] if ('l' in dimmap) and ('m' in dimmap) else []
    coord_idxs = np.mgrid[[range(ims[dd]) if dd in sphr_dims else range(1) for dd in range(len(ims))]].reshape(len(ims), -1)
    coord_world = csys.toworldmany(coord_idxs.astype(float))['numeric'][sphr_dims].reshape((-1,) + tuple(ims[sphr_dims]))
    coords = dict([(diraxes[di], (['l', 'm'], coord_world[di])) for di, dd in enumerate(sphr_dims)])

    # compute world coordinates for cartesian dimensions
    for dm in dimmap.items():
        if dm[0] in ['l', 'm']: continue
        coord_idxs = np.mgrid[[range(ims[dd]) if dd == dm[1] else range(1) for dd in range(len(ims))]].reshape(len(ims), -1)
        coord_world = csys.toworldmany(coord_idxs.astype(float))['numeric'][dm[1]].reshape(-1,)
        coords.update({dm[0]: coord_world})

    # assign values to l, m coords based on incr and refpix in metadata
    if len(sphr_dims) > 0:
        sphr_coord = [coord for coord in attrs['coords'] if coord.startswith('direction')]
        sphr_coord = [coord for coord in attrs['coords'] if coord.startswith('linear')][0] if len(sphr_coord) == 0 else sphr_coord[0]
        coords['l'] = np.arange(-attrs['coords'][sphr_coord]['crpix'][0], ims[0]-attrs['coords'][sphr_coord]['crpix'][0]) * attrs['coords'][sphr_coord]['cdelt'][0]
        coords['m'] = np.arange(-attrs['coords'][sphr_coord]['crpix'][1], ims[1]-attrs['coords'][sphr_coord]['crpix'][1]) * attrs['coords'][sphr_coord]['cdelt'][1]

    rc = csys.done()
    rc = IA.close()

    orig_chunks = chunks[:]
    # determine chunking based on type of value passed in
    dimorder = [dd for rr in range(5) for dd in dimmap if (dimmap[dd] is not None) and (dimmap[dd] == rr)]
    if type(chunks) is tuple:  # specific chunk values are given in (l, m, chan, pol) order, rearrange to match the actual data order
        chunks = list(np.array(chunks + (9999999,))[[['l', 'm', 'chan', 'pol', 'component'].index(rr) for rr in dimorder]])
    elif chunks is None:
        chunks = optimal_chunking(didxs=None, chunk_size='auto', data_shape=ims)
    else:  # indices for auto-chunking to optimize are given in (l, m, chan, pol) order, rearrange to match the actual data order
        # print('list comp', dimmap[['l', 'm', 'chan', 'pol', 'component']])
        chunks = [dimmap[['l', 'm', 'chan', 'pol', 'component'][cc]] for cc in chunks if ['l', 'm', 'chan', 'pol', 'component'][cc] in dimmap]
        chunks = optimal_chunking(didxs=chunks, chunk_size='auto', data_shape=ims)
    if verbose: print('chunk shape set to %s' % str(chunks))

    # wrap the actual image data reads in dask delayed calls returned as an xarray dataarray
    xds = xarray.Dataset(coords=coords)
    # xda = read_image_array(infile, dimorder, list(chunks))
    xda = image_to_xarray(infile, dimorder, list(orig_chunks))
    xda = xda.rename('IMAGE')
    xds[xda.name] = xda

    # add mask(s) alongside image data
    if masks and 'masks' in attrs:
        for ii, mask in enumerate(list(attrs['masks'].keys())):
            if not os.path.isdir(os.path.join(infile, mask)): continue
            xda = image_to_xarray(os.path.join(infile, mask), dimorder, list(orig_chunks))
            xda = xda.rename('IMAGE_%s' % mask)
            xds[xda.name] = xda
            attrs[mask+'_column_descriptions'] = extract_table_attributes(os.path.join(infile, mask))['column_descriptions']

    # if also loading history, put it as another xds in the attrs
    if history and os.path.isdir(os.path.join(infile, 'logtable')):
        attrs['history'] = read_generic_table(os.path.join(infile, 'logtable'))

    if 'coords' in attrs: attrs['icoords'] = attrs.pop('coords')  # rename coord table keyword to avoid confusion with xds coords
    xds = xds.assign_attrs(attrs)

    return xds



########################################
# local helper

__feather_write_queue = None
__feather_write_count = None
__total_write_count = None

def write_image_slice_complex(xda, outfile, col, starts):
    """
    Write image xda chunk to the corresponding image table slice
    """
    global __first_write
    global start
    global __feather_read_queue
    global __feather_read_light
    global __feather_write_count
    global __feather_write_queue
    global __total_write_count
    my_id = time.time()
    __feather_write_queue.append(my_id)
    if __first_write:
        __first_write = False
        __total_write_count = 0
        print(f'first write at {time.time() - start}')
    # trigger the DAG for this chunk and return values while the table is unlocked
    values = xda.compute().values
    incr = len(values.shape) * [1]
    trc = np.array(starts) + np.array(values.shape) - 1
    # avoid thread collisions that CASA seems to have but that python-casacore
    # appears not to have
    tb_tool = table()
    while (
        __feather_write_queue[0] != my_id
        or (__feather_read_light and len(__feather_read_queue) > 0)
    ):
        time.sleep(0.05)
    tb_tool.open(outfile, nomodify=False, lockoptions={'option': 'permanentwait'})
    tb_tool.putcellslice(col, 0, values, blc=starts, trc=trc, incr=incr)
    tb_tool.close()
    __feather_write_count += 1
    if __feather_write_count == 8:
        __feather_read_light = True
        __feather_write_count = 0
    __total_write_count += 1
    print(f'write count {__total_write_count} at {round(time.time() - start)} seconds')
    __feather_write_queue.pop(0)


def write_image_slice(xda, outfile, col, starts):
    """
    Write image xda chunk to the corresponding image table slice
    """
    global start
    global __feather_write_count
    global __feather_read_write_queue
    global __total_write_count
    global __first_write
    my_id = time.time()
    __feather_read_write_queue.append(my_id)
    if __first_write:
        __first_write = False
        __total_write_count = 0
        print(f'first write at {time.time() - start}')
    # trigger the DAG for this chunk and return values while the table is unlocked
    values = xda.compute().values
    incr = len(values.shape) * [1]
    trc = np.array(starts) + np.array(values.shape) - 1
    # avoid thread collisions that CASA seems to have but that python-casacore
    # appears not to have
    rg = regionmanager()
    reg = rg.box(starts, trc)
    ia = image()
    # tb_tool = table()
    while __feather_read_write_queue[0] != my_id:
        time.sleep(0.1)
    ia.open(outfile)
    ia.putregion(values, region=reg)
    ia.close()
    # tb_tool.open(outfile, nomodify=False, lockoptions={'option': 'permanentwait'})
    # tb_tool.putcellslice(col, 0, values, blc=starts, trc=trc, incr=incr)
    # tb_tool.close()
    __feather_write_count += 1
    __total_write_count += 1
    print(f'write count {__total_write_count} at {round(time.time() - start)} seconds')
    __feather_read_write_queue.pop(0)


######################################################################################################
##
## write_image() - write xds to casacore format image on disk
##
######################################################################################################
def xds_to_image(xds, outfile, portion='IMAGE', masks=True, history=True, verbose=False, execute=True):
    """
    Read casacore format Image to xarray Image Dataset format

    Parameters
    ----------
    xds : xarray.Dataset
        Image xarray dataset to write
    outfile : str
        Output image filename (.image format)
    portion : str
        Name of the data_var in the xds that corresponds to the image data. Default 'IMAGE'
    masks : bool
        Also write the masks to the output. Can be used instead of infile parameter. Default True
    history : bool
        Also write the history log file to the output. Can be used instead of infile paramter. Default True
    verbose : bool
        Whether or not to print output progress. Since writes will typically execute the DAG, if something is
        going to go wrong, it will be here.  Default False
    execute : bool
        Whether or not to actually execute the DAG, or just return it with write steps appended. Default True will execute it
    """
    outfile = os.path.expanduser(outfile)
    start = time.time()
    #xds = xds.copy()

    # initialize list of column names and xda's to be written. The column names are not the same as the data_var names
    cols = [list(xds.attrs['column_descriptions'].keys())[0] if 'column_descriptions' in xds.attrs else list(xds.data_vars.keys())[0]]
    xda_list = [xds[portion]]
    subtable_list = ['']
    if 'icoords' in xds.attrs: xds.attrs['coords'] = xds.attrs.pop('icoords')  # rename back for proper table keyword creation

    # initialize output table (must do it this way since create_table mysteriously throws image tool errors when subsequently opened)
    IA = image()
    imtype = 'd' if xds[portion].dtype == 'float64' else 'c' if xds[portion].dtype == 'complex64' else 'cd' if xds[portion].dtype == 'complex128' else 'f'
    IA.fromshape(outfile, list(xds[portion].shape), csys=xds.attrs['coords'], overwrite=True, log=False, type=imtype)
    IA.close()
    # write image history to logfile subtable (not delayed)
    if history and ('history' in xds.attrs):
        if verbose: print('writing history log...')
        write_generic_table(xds.history, outfile, subtable='logtable')

    # add masks to the list of xda's to be written
    if masks and ('masks' in xds.attrs):
        for mask in xds.masks:
            if verbose: print('writing %s...' % mask)
            mask_var = '%s_%s' % (portion, mask)
            if (mask + '_column_descriptions' not in xds.attrs) or (mask_var not in xds): continue
            cols += [list(xds.attrs[mask+'_column_descriptions'].keys())[0]]
            xda_list += [xds[mask_var]]
            subtable_list += [mask]
            xds.attrs['masks'][mask]['mask'] = 'Table: %s' % os.path.abspath(os.path.join(outfile, mask))
            xds.attrs[mask+'_column_descriptions'][cols[-1]]['shape'] = list(xds[mask_var].transpose().shape)
            txds = xarray.Dataset({mask_var: xds[mask_var]}).assign_attrs({'column_descriptions': xds.attrs[mask+'_column_descriptions']})
            create_table(os.path.join(outfile, mask), txds, max_rows=1, infile=None, cols=[cols[-1]], generic=True)

    # write xds attribute to output table keywords
    # tb_tool = tables.table(outfile, readonly=False, lockoptions={'option': 'permanentwait'}, ack=False)
    tb_tool = table()
    # tb_tool.open(outfile, readonly=False, lockoptions={'option': 'permanentwait'}, ack=False)
    tb_tool.open(outfile, nomodify=False, lockoptions={'option': 'permanentwait'})
    for attr in xds.attrs:
        if (attr in ['bad_cols', 'bad_types', 'column_descriptions', 'history', 'subtables', 'info']) or attr.endswith('column_descriptions'): continue
        tb_tool.putkeyword(attr, xds.attrs[attr])
    if 'info' in xds.attrs: tb_tool.putinfo(xds.attrs['info'])
    tb_tool.close()

    # write each xda transposed to disk
    # chunks = [rr[0] for rr in xds[portion].chunks][::-1]
    chunks = [rr[0] for rr in xds[portion].chunks]
    # cshapes = xds[portion].shape[::-1]
    cshapes = xds[portion].shape
    # dims = xds[portion].dims[::-1]
    dims = xds[portion].dims
    delayed_writes = []
    for ii, xda in enumerate(xda_list):
        for d0 in range(0, cshapes[0], chunks[0]):
            d0len = min(chunks[0], cshapes[0] - d0)

            for d1 in range(0, cshapes[1] if len(cshapes) > 1 else 1, chunks[1] if len(chunks) > 1 else 1):
                d1len = min(chunks[1], cshapes[1] - d1) if len(cshapes) > 1 else 0

                for d2 in range(0, cshapes[2] if len(cshapes) > 2 else 1, chunks[2] if len(chunks) > 2 else 1):
                    d2len = min(chunks[2], cshapes[2] - d2) if len(cshapes) > 2 else 0

                    for d3 in range(0, cshapes[3] if len(cshapes) > 3 else 1, chunks[3] if len(chunks) > 3 else 1):
                        d3len = min(chunks[3], cshapes[3] - d3) if len(cshapes) > 3 else 0

                        for d4 in range(0, cshapes[4] if len(cshapes) > 4 else 1, chunks[4] if len(chunks) > 4 else 1):
                            d4len = min(chunks[4], cshapes[4] - d4) if len(cshapes) > 4 else 0

                            starts = [d0, d1, d2, d3, d4][:len(cshapes)]
                            slices = [slice(d0, d0+d0len), slice(d1, d1+d1len), slice(d2, d2+d2len), slice(d3, d3+d3len), slice(d4, d4+d4len)]
                            # txda = xda.transpose().isel(dict(zip(dims, slices)), missing_dims='ignore')
                            txda = xda.isel(dict(zip(dims, slices)), missing_dims='ignore')
                            delayed_writes += [
                                dask.delayed(write_image_slice)(
                                    txda, os.path.join(outfile,
                                    subtable_list[ii]), col=cols[ii],
                                    starts=starts
                                )
                            ]

    if execute:
        if verbose: print('triggering DAG...')
        zs = dask.compute(delayed_writes)
        if verbose: print('execution time %0.2f sec' % (time.time() - start))
    else:
        if verbose: print('returning delayed task list')
        return delayed_writes


def zarr_to_image(zarr_file, imagename, cshapes):
    chunks = get_io_chunksize(cshapes)
    incr = len(cshapes) * [1]
    z = zarr.open(zarr_file, mode='r')
    tb_tool = table()
    tb_tool.open(imagename, nomodify=False, lockoptions={'option': 'permanentwait'})
    for d0 in range(0, cshapes[0], chunks[0]):
        d0len = min(chunks[0], cshapes[0] - d0)

        for d1 in range(0, cshapes[1] if len(cshapes) > 1 else 1, chunks[1] if len(chunks) > 1 else 1):
            d1len = min(chunks[1], cshapes[1] - d1) if len(cshapes) > 1 else 0

            for d2 in range(0, cshapes[2] if len(cshapes) > 2 else 1, chunks[2] if len(chunks) > 2 else 1):
                d2len = min(chunks[2], cshapes[2] - d2) if len(cshapes) > 2 else 0

                for d3 in range(0, cshapes[3] if len(cshapes) > 3 else 1, chunks[3] if len(chunks) > 3 else 1):
                    d3len = min(chunks[3], cshapes[3] - d3) if len(cshapes) > 3 else 0

                    for d4 in range(0, cshapes[4] if len(cshapes) > 4 else 1, chunks[4] if len(chunks) > 4 else 1):
                        d4len = min(chunks[4], cshapes[4] - d4) if len(cshapes) > 4 else 0

                        starts = [d0, d1, d2, d3, d4][:len(cshapes)]
                        slices = (slice(d0, d0+d0len), slice(d1, d1+d1len), slice(d2, d2+d2len), slice(d3, d3+d3len), slice(d4, d4+d4len))[:len(cshapes)]
                        zslice = z[slices]
                        trc = np.array(starts) + np.array(zslice.shape) - 1
                        print(f'slices {slices}')
                        tb_tool.putcellslice('map', 0, zslice, blc=starts, trc=trc, incr=incr)
                        # write_image_slice(zslice, imagename, 'map', starts=starts)
    tb_tool.close()



####################################
# local helper - return a dictionary of table attributes created from keywords and column descriptions
def extract_table_attributes(infile):
    tb_tool = table()
    tb_tool.open(infile, nomodify=True, lockoptions={'option': 'usernoread'})
    kwd = tb_tool.getkeywords()
    attrs = dict([(kk, kwd[kk]) for kk in kwd if kk not in os.listdir(infile)])
    cols = tb_tool.colnames()
    column_descriptions = {} 
    for col in cols:
        column_descriptions[col] = tb_tool.getcoldesc(col)
    attrs['column_descriptions'] = column_descriptions
    attrs['info'] = tb_tool.info()
    tb_tool.close()
    return attrs

