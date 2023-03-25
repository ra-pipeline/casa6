from numba import jit
import numpy as np
import scipy.optimize as opt
from scipy.interpolate import *
from scipy import ndimage
import scipy
import os
import pylab as pl

plt = pl
import pdb

from math import *

from typing import Tuple, List, Union, Optional
import casatools
import time

ms = casatools.ms()
tb = casatools.table()
me = casatools.measures()
qa = casatools.quanta()
ia = casatools.image()
im = casatools.imager()


def func2(x, a, b, c):
    return a * x * x + b * x + c


def interpol(ms, pol, channel, minuval, maxuval, step, doFlag=True):
    MS = ms
    tb.done()
    tb.open(MS)
    uvw = tb.getcol('UVW')
    u = uvw[0]
    v = uvw[1]
    minval = minuval
    maxval = maxuval

    npoint = int(np.sqrt(len(v)))
    tdata = tb.getcol('DATA')
    if (doFlag):
        flg = tb.getcol('FLAG')
    tb.done()

    data_0 = tdata[pol][channel]
    # print( 'length of data! ', len(data_0))
    u = u[flg[pol, channel, :] == False]
    v = v[flg[pol, channel, :] == False]
    data_0 = np.abs(data_0)
    data_0 = data_0[flg[pol, channel, :] == False]
    # print( minval)
    # print( maxval)

    # print( step)

    # TXI = np.linspace(maxval, minval, step)
    # TYI = np.linspace(minval, maxval, step)
    # print TYI
    XI, YI = np.mgrid[minval:maxval:step, minval:maxval:step]
    grid = griddata((u, v), data_0, (XI, YI), method='nearest')
    A = np.zeros([npoint, npoint])
    # mirror flip over the x-axis
    if (A.shape == grid.shape):
        A[:, ::-1] = grid
    else:
        A[:-1, -1:0:-1] = grid

    # print (A)
    # print (A.shape)
    A = np.rot90(A)
    # A = np.rot90(A)
    # A = np.rot90(A)
    # print( 'interpolation complete')
    plt.imshow(A)
    return A


def gradient(grid):
    grad = np.array(np.gradient(grid))

    return grad


def get_info(grid):
    return np.mean(grid), np.std(grid), np.max(grid), np.min(grid)


def locate_von(grid, radius=1, scale=0.3):
    flagpoints = []
    gridpoints = []
    npoints = len(grid)
    gradients = gradient(grid.data)
    du = gradients[0]
    dv = gradients[1]
    th = np.sqrt(np.max(du) * np.max(du) + np.max(dv) * np.max(dv))

    scale = th * scale
    radius = int(radius)
    for i in range(int(radius), int(npoints - radius)):
        for j in range(int(radius), int(npoints - radius)):
            if (grid.mask[i, j] == False):
                du_up = du[i + radius][j]
                du_down = du[i - radius][j]
                dv_up = dv[i][j + radius]
                dv_down = dv[i][j - radius]

                if ((np.abs(du_up) > scale) or (np.abs(du_down) > scale) or (np.abs(dv_up) > scale) or (
                        np.abs(dv_down) > scale)):
                    if ((np.sign(du_up) == -1 * np.sign(du_down)) or (np.sign(dv_up) == -1 * np.sign(dv_down))):
                        flagpoints.append(grid[i][j])
                        gridpoints.append((i, j))

    return flagpoints, gridpoints


#############################
# mark plane with radial method
def selfmarkplane_radial(a, f, w, sigma):
    npoints = int(a.shape[0] / 2)
    radamp = np.zeros(npoints)
    radamp2 = np.zeros(npoints)
    radwght = np.zeros(npoints)
    xval = np.array(range(npoints), dtype='float')

    diff = a
    diff[f] = 0.0

    for k in range(360):
        for r in range(npoints):
            x = int(r * np.cos(k * np.pi / 180.))
            y = int(r * np.sin(k * np.pi / 180.))
            if (np.abs(diff[x + npoints, y + npoints]) > 0.0):
                radamp[r] += np.abs(diff[x + npoints, y + npoints])
                radamp2[r] += np.abs(diff[x + npoints, y + npoints]) * np.abs(diff[x + npoints, y + npoints])
                radwght[r] += 1
    radamp[radwght != 0] = radamp[radwght != 0] / radwght[radwght != 0]
    radamp2[radwght != 0] = radamp2[radwght != 0] / radwght[radwght != 0]
    # wei debugging cas-13324
    sig = np.sqrt(np.abs(radamp2 - radamp * radamp))
    xvalnz = xval[sig != 0.0]
    if (len(xvalnz) == 0):
        # print('no non zero for this chan and pol')
        return;
    signz = sig[sig != 0.0]
    sig = np.interp(xval, xvalnz, signz)
    xvalnz = xval[radamp != 0]
    radampnz = radamp[radamp != 0]
    fitnz = opt.curve_fit(func2, xvalnz, radampnz)
    radfit = func2(xval, fitnz[0][0], fitnz[0][1], fitnz[0][2])

    for y in range(npoints * 2):
        for x in range(npoints * 2):
            # sweep over all points
            # if points are not already flagged
            if (not f[x, y]):
                r = int(np.sqrt((y - npoints) * (y - npoints) + (x - npoints) * (x - npoints)))

                if (r < npoints and np.abs(diff[x, y]) > (radfit[r] + sigma * sig[r])):
                    a[x, y] = 0
                    w[x, y] = 0
                    f[x, y] = True


# mark plane with itself through vectorization implementation
def selfmarkplane_radial_vectorized(a, f, w, sigma):
    npoints = a.shape[0] // 2

    abs_diff = np.abs(a)
    abs_diff = np.where(f, 0.0, abs_diff)

    diff_squared = abs_diff ** 2

    radians = np.arange(360) * np.pi / 180.
    radii = np.arange(npoints)

    x_matrix = np.outer(np.cos(radians), radii).astype(int)
    y_matrix = np.outer(np.sin(radians), radii).astype(int)

    x_matrix_plus_npoints = x_matrix + npoints
    y_matrix_plus_npoints = y_matrix + npoints
    abs_diff[x_matrix_plus_npoints, y_matrix_plus_npoints]
    radamp = np.sum(abs_diff[x_matrix_plus_npoints, y_matrix_plus_npoints], axis=0)
    radamp2 = np.sum(diff_squared[x_matrix_plus_npoints, y_matrix_plus_npoints], axis=0)
    radwght = np.sum(abs_diff[x_matrix_plus_npoints, y_matrix_plus_npoints] != 0, axis=0)

    radwghtnz_indices = radwght != 0
    radwghtnz = radwght[radwghtnz_indices]
    radamp[radwghtnz_indices] /= radwghtnz
    radamp2[radwghtnz_indices] /= radwghtnz
    # wei debugging cas-13324
    sig = np.sqrt(np.abs(radamp2 - radamp ** 2))
    signz_indices = sig != 0.0
    xval = np.arange(npoints).astype(float)
    xvalnz = xval[signz_indices]
    if (len(xvalnz) == 0):
        # print('no non zero for this chan and pol')
        return;

    signz = sig[signz_indices]
    sig = np.interp(xval, xvalnz, signz)

    radampnz_indices = radamp != 0
    xvalnz = xval[radampnz_indices]
    radampnz = radamp[radampnz_indices]
    fitnz = opt.curve_fit(func2, xvalnz, radampnz)

    radfit = func2(xval, fitnz[0][0], fitnz[0][1], fitnz[0][2])

    fz_indices = np.argwhere(f[:a.shape[0], :a.shape[0]] == 0)
    fz_indices_x = fz_indices[:, 0]
    fz_indices_y = fz_indices[:, 1]
    r_vals = np.sqrt((fz_indices_x - npoints) ** 2 + (fz_indices_y - npoints) ** 2).astype(int)
    r_vals_capped = np.clip(r_vals, None, npoints - 1)  # needed since np.logical_and does not short circuit
    zero_indices = np.logical_and(r_vals < npoints, abs_diff[fz_indices_x, fz_indices_y] > (
                radfit[r_vals_capped] + sigma * sig[r_vals_capped]))
    final_fz_indices_x = fz_indices_x[zero_indices]
    final_fz_indices_y = fz_indices_y[zero_indices]
    a[final_fz_indices_x, final_fz_indices_y] = 0
    w[final_fz_indices_x, final_fz_indices_y] = 0
    f[final_fz_indices_x, final_fz_indices_y] = True


def flagViaBin_radial(binnedvis="", improveImp=True, sigma=5):
    tb.open(binnedvis, nomodify=False)
    msuvbinkey = tb.getkeyword('MSUVBIN')

    # msuvbinkey.keys()
    # Out[5]: dict_keys(['csys', 'nchan', 'npol', 'numvis', 'nx', 'ny', 'sumweight'])

    nx = msuvbinkey['nx']
    ny = msuvbinkey['ny']
    npoints = min(nx, ny)

    nchan = msuvbinkey['nchan']

    for c in range(nchan):

        dat = tb.getcolslice('DATA', [0, c], [1, c], [1, 1])
        flg = tb.getcolslice('FLAG', [0, c], [1, c], [1, 1])
        wgt = tb.getcolslice('WEIGHT_SPECTRUM', [0, c], [1, c], [1, 1])

        of = np.sum(flg[:, 0, :])

        for k in range(2):

            a = dat[k, 0, :].reshape([npoints, npoints])
            f = flg[k, 0, :].reshape([npoints, npoints])
            w = wgt[k, 0, :].reshape([npoints, npoints])

            if not improveImp:
                selfmarkplane_radial(a, f, w, sigma)
            else:
                selfmarkplane_radial_vectorized(a, f, w, sigma)

        tb.putcolslice('DATA', dat, [0, c], [1, c])
        tb.putcolslice('FLAG', flg, [0, c], [1, c])
        tb.putcolslice('WEIGHT_SPECTRUM', wgt, [0, c], [1, c])

    tb.clearlocks()
    tb.done()


# mark plane with
def meanregion(a, af, x, y, supp, ignorepoint=False):
    if (ignorepoint):
        f = np.array(af, copy=True)
        f[x, y] = True
    else:
        f = af
    if (len(af) == 0):
        f = np.abs(a) != 0.0
        f = f == False
    nx, ny = a.shape
    minx = x - supp if ((x - supp) > 0) else 0
    xsub = supp - (minx - x - supp)
    miny = y - supp if ((y - supp) > 0) else 0
    ysub = supp - (miny - y - supp)
    maxx = x + supp if ((x + supp) < (nx - 1)) else nx - 1
    maxy = y + supp if ((y + supp) < (ny - 1)) else ny - 1

    #    print 'minx etc', minx, maxx, miny, maxy
    npoin = np.sum(f[minx:maxx, miny:maxy] == False)
    fcopy = np.array(f[minx:maxx, miny:maxy], copy=True)
    meanval = 0.0;
    stdval = 0.0
    if (npoin > 5):

        acopy = np.abs(a[minx:maxx, miny:maxy])

        meanval = np.mean(acopy[fcopy == False])

        medianval = np.median(acopy[fcopy == False])
        if (meanval > 3 * medianval):
            acopy[acopy > 4 * medianval] = 0.0
            fcopy[acopy > 4 * medianval] = True
            meanval = np.mean(acopy[fcopy == False])

        stdval = np.std(acopy[fcopy == False])

    return npoin, meanval, stdval, xsub, ysub, np.abs(a[minx:maxx, miny:maxy]), fcopy


@jit(nopython=True, nogil=True, cache=True)
def _mean_median_numba(data, flags):
    """Compute median of non-flagged values in `data`."""
    values = np.empty(data.size, data.dtype)
    n = np.int64(0)
    for idx in np.ndindex(data.shape):
        if not flags[idx]:
            values[n] = data[idx]
            n += 1
    if n == 0:
        return np.nan, np.nan, np.nan
    else:
        return np.median(values[:n]), np.mean(values[:n]), np.std(values[:n])


def selfmarkplane_regionalMean(a, f, w, sizeRegion, sigma, ignorPoint):
    npoints = a.shape[0] // 2
    diff = np.abs(a)
    diff = np.where(f, 0.0, diff)

    for y in range(npoints * 2):
        for x in range(npoints * 2):
            if (not f[x, y]):
                npoin, meanval, stdval, xsub, ysub, areg, freg = meanregion(diff, f, x, y, sizeRegion, ignorPoint)
                if (npoin > 5 and np.abs(diff[x, y]) > np.abs(meanval + sigma * stdval)):
                    a[x, y] = 0
                    w[x, y] = 0
                    f[x, y] = True


@jit(nopython=True, nogil=True, cache=True)
def selfmarkplane_regionalMean_withNumba(a, f, w, sizeRegion, sigma, ignorPoint):
    npoints = a.shape[0] // 2
    diff = np.where(f, 0.0, np.abs(a))
    nx, ny = diff.shape

    for y in range(npoints * 2):
        for x in range(npoints * 2):
            # deep copy
            if (not f[x, y]):
                af = f.copy()
                # af = np.array(f, copy=True)
                if ignorPoint:
                    af[x, y] = True

                minx = x - sizeRegion if ((x - sizeRegion) > 0) else 0
                xsub = sizeRegion - (minx - x - sizeRegion)
                miny = y - sizeRegion if ((y - sizeRegion) > 0) else 0
                ysub = sizeRegion - (miny - y - sizeRegion)
                maxx = x + sizeRegion if ((x + sizeRegion) < (nx - 1)) else nx - 1
                maxy = y + sizeRegion if ((y + sizeRegion) < (ny - 1)) else ny - 1

                f_extract = af[minx:maxx, miny:maxy]
                diff_extract = diff[minx:maxx, miny:maxy]
                # np_weiDebug = np.sum(f_extract==False)
                npoin = np.int64(0)
                for idx1 in np.ndindex(f_extract.shape):
                    if f_extract[idx1] == False:
                        npoin = npoin + 1

                meanval_numba = 0.0

                if (npoin > 5):

                    # numba implementation for fast performance
                    medianval_numba, meanval_numba, stdval_numba = _mean_median_numba(diff_extract, f_extract)
                    if (meanval_numba > 3 * medianval_numba):
                        for idx in np.ndindex(diff_extract.shape):
                            if diff_extract[idx] > 4 * medianval_numba:
                                diff_extract[idx] = 0.0
                                f_extract[idx] = True
                        medianval_numba, meanval_numba, stdval_numba2 = _mean_median_numba(diff_extract, f_extract)

                if (npoin > 5 and np.abs(diff[x, y]) > np.abs(meanval_numba + sigma * stdval_numba)):
                    a[x, y] = 0
                    w[x, y] = 0
                    f[x, y] = True


def flagViaBin_regionalMean(binnedvis="", improveImp=True, sizeRegion=20, sigma=5, ignorPoint=True):
    tb.open(binnedvis, nomodify=False)
    msuvbinkey = tb.getkeyword('MSUVBIN')

    nx = msuvbinkey['nx']
    ny = msuvbinkey['ny']
    npoints = min(nx, ny)

    nchan = msuvbinkey['nchan']
    npol = msuvbinkey['npol']

    for c in range(nchan):
        tic = time.time()
        dat = tb.getcolslice('DATA', [0, c], [1, c], [1, 1])
        flg = tb.getcolslice('FLAG', [0, c], [1, c], [1, 1])
        wgt = tb.getcolslice('WEIGHT_SPECTRUM', [0, c], [1, c], [1, 1])
        of = np.sum(flg[:, 0, :])

        for k in range(npol):

            a = dat[k, 0, :].reshape([npoints, npoints])
            f = flg[k, 0, :].reshape([npoints, npoints])
            w = wgt[k, 0, :].reshape([npoints, npoints])

            if improveImp:
                selfmarkplane_regionalMean_withNumba(a, f, w, sizeRegion, sigma, ignorPoint)
            else:
                selfmarkplane_regionalMean(a, f, w, sizeRegion, sigma, ignorPoint)

    tb.clearlocks()
    tb.done()


def selfmarkplane_gradient(dat, f, radius=1,scale=0.3):
    a = np.ma.array(np.abs(dat), mask=f)
    flgp, gridp = locate_von(a, radius,scale)

    for k in range(len(gridp)):
        (x, y) = gridp[k]
        dat[x, y] = 0.0
        f[x, y] = True


def selfmarkplane_gradient_vectorized(dat, f, radius=1, scales=0.3):
    abs_dat = np.where(f, 0.0, np.abs(dat))
    npoints = len(abs_dat)

    gradients = np.gradient(abs_dat)

    du = gradients[0]
    dv = gradients[1]
    th = np.sqrt(np.max(du) * np.max(du) + np.max(dv) * np.max(dv))
    scale = th * scales
    radius = int(radius)

    x = np.linspace(0, npoints - 1, npoints)
    y = np.linspace(0, npoints - 1, npoints)
    x_index_array, y_index_array = np.meshgrid(x, y)
    x_index_array = x_index_array.astype(int)
    y_index_array = y_index_array.astype(int)

    x_index_array_right = np.where(x_index_array + radius > npoints - 1, npoints - 1, x_index_array + radius).astype(
        int)
    x_index_array_left = np.where(x_index_array - radius < 0, 0, x_index_array - radius).astype(int)
    y_index_array_up = np.where(y_index_array + radius > npoints - 1, npoints - 1, y_index_array + radius).astype(int)
    y_index_array_down = np.where(y_index_array - radius < 0, 0, y_index_array - radius).astype(int)

    condition1 = np.logical_or(abs_dat[y_index_array, x_index_array_right] > scale,
                               abs_dat[y_index_array, x_index_array_left] > scale)
    condition1 = np.logical_or(condition1, abs_dat[y_index_array_up, x_index_array] > scale)
    condition1 = np.logical_or(condition1, abs_dat[y_index_array_down, x_index_array] > scale)

    condition2 = np.logical_or(
        np.sign(abs_dat[y_index_array_up, x_index_array]) == -1 * np.sign(abs_dat[y_index_array_down, x_index_array]),
        np.sign(abs_dat[y_index_array, x_index_array_left]) == -1 * np.sign(
            abs_dat[y_index_array, x_index_array_right]))

    condition = np.logical_and(condition1, condition2)

    dat = np.where(condition, gradients, dat)
    f = np.where(condition, True, f)


def flagViaBin_gradient(binnedvis="", improveImp=True, radius=1, sigma=0.3):
    tb.open(binnedvis, nomodify=False)
    msuvbinkey = tb.getkeyword('MSUVBIN')
    # msuvbinkey.keys()
    # Out[5]: dict_keys(['csys', 'nchan', 'npol', 'numvis', 'nx', 'ny', 'sumweight'])

    nx = msuvbinkey['nx']
    ny = msuvbinkey['ny']
    npol = msuvbinkey['npol']

    flg = tb.getcol('FLAG')
    dat = tb.getcol('DATA')
    wgt = tb.getcol('WEIGHT_SPECTRUM')
    for k in range(npol):
        a = dat[k, 0, :].reshape([ny, nx])
        f = flg[k, 0, :].reshape([ny, nx])
        w = wgt[k, 0, :].reshape([ny, nx])

        if improveImp:
            selfmarkplane_gradient_vectorized(a, f, radius, sigma)
        else:
            selfmarkplane_gradient(a, f, radius, sigma)

    tb.putcol('DATA', dat)
    tb.putcol('FLAG', flg)
    tb.putcol('WEIGHT_SPECTRUM', wgt)

    tb.clearlocks()
    tb.done()


def selfmarkplane_median(dat, f, templ, sigma):
    a = np.ma.array(np.abs(dat), mask=f)
    meda = np.ma.median(a)
    medt = np.ma.median(np.ma.array(templ, mask=a.mask))
    rms = np.ma.std(np.ma.array(templ, mask=a.mask)) * meda / medt
    diff = np.ma.abs(a - templ * meda / medt)
    f[diff > sigma * rms] = True
    dat[f] = 0.0


def selfmarkplane_median_vectorized(dat, f, templ, sigma):
    # Suppress/hide the warning
    np.seterr(invalid='ignore')
    abs_dat = np.where(f, 0.0, np.abs(dat))
    meda = np.median(abs_dat)
    medt = np.where(f, 0.0, np.median(templ))
    rms = np.where(f, 0.0, np.std(templ) * meda / medt)
    diff = np.abs(abs_dat - templ * meda / medt)
    f = np.where(diff > sigma * rms, True, f)
    dat = np.where(f, 0, dat)


def flagViaBin_median(binnedvis="", improveImp=True, sigma=5):
    tb.open(binnedvis, nomodify=False)
    msuvbinkey = tb.getkeyword('MSUVBIN')
    # msuvbinkey.keys()
    # Out[5]: dict_keys(['csys', 'nchan', 'npol', 'numvis', 'nx', 'ny', 'sumweight'])

    nx = msuvbinkey['nx']
    ny = msuvbinkey['ny']
    nchan = msuvbinkey['nchan']
    npol = msuvbinkey['npol']

    uvw = tb.getcol('UVW')
    tb.clearlocks()
    tb.done()
    minu = np.min(uvw[0, :])
    maxu = np.max(uvw[0, :])
    step = uvw[0, 1] - uvw[0, 0]

    templ = np.zeros([2, ny, nx])

    templ[0, :, :] = interpol('Template.ms', 0, 0, minu, maxu, step)
    templ[1, :, :] = interpol('Template.ms', 1, 0, minu, maxu, step)

    for c in range(nchan):
        tic = time.time()
        dat = tb.getcolslice('DATA', [0, c], [1, c], [1, 1])
        flg = tb.getcolslice('FLAG', [0, c], [1, c], [1, 1])
        of = np.sum(flg[:, npol, :])

        for k in range(npol):
            a = dat[k, 0, :].reshape([ny, nx])
            f = flg[k, 0, :].reshape([ny, nx])
            if not improveImp:
                selfmarkplane_median(a, f, templ[k, :, :], sigma)
            else:
                selfmarkplane_median_vectorized(a, f, templ[k, :, :], sigma)

        tb.putcolslice('DATA', dat, [0, c], [1, c])
        tb.putcolslice('FLAG', flg, [0, c], [1, c])

    tb.clearlocks()
    tb.done()


# @saveparams2last(multibackup=True)
def msuvbinflag(
        ######## binned ms
        binnedvis, #= 'thegridded_from_msuvbin.ms',
        ######## flagging algorithm option
        method, #= 'radial','RegionalMean','Gradient'
        sigma, #=0.5
        sizeRegion, #=20
        radius, #=1.0
        ignorPoint #= True
) -> None:

    if method == 'radial':
        tic = time.time()
        flagViaBin_radial(binnedvis=binnedvis, sigma=5)
        toc = time.time()
        print("MSuvbinflag radial method Running time :", toc - tic)
    elif method == 'regionalMean':
        tic = time.time()
        flagViaBin_regionalMean(binnedvis=binnedvis, sizeRegion=20, sigma=5,ignorPoint=True)
        toc = time.time()
        print("MSuvbinflag other method Running time:", toc - tic)
    elif method == 'gradient':
        tic = time.time()
        flagViaBin_gradient(binnedvis=binnedvis,  radius=1, sigma=0.3)
        toc = time.time()
        print("MSuvbinflag pead method Running time:", toc - tic)
    elif method == 'median':
        tic = time.time()
        flagViaBin_median(binnedvis=binnedvis,  sigma=5)
        toc = time.time()
        print("MSuvbinflag median method Running time:", toc - tic)
    else:
        print("wrong method input.")
    return
