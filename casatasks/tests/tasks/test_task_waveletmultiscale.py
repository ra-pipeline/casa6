"""Integration tests for the LibRA waveletmultiscale port.

Synthetic images require no external test data. Kernel and mask invariants are
tested separately by tWaveletMSCleaner.
"""
import os
import shutil
import tempfile
import unittest

import numpy as np
from casatasks import deconvolve, tclean
from casatools import image, ctsys


class WaveletMultiscaleTest(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.TemporaryDirectory(prefix='waveletmultiscale-')
        self.addCleanup(self.work.cleanup)

    def images(self, name, shape=(64, 64, 1, 1)):
        prefix = os.path.join(self.work.name, name)
        x, y = np.indices(shape[:2])
        psf = np.exp(-((x-shape[0]//2)**2 + (y-shape[1]//2)**2)/8.0)
        pixels = np.broadcast_to(psf[:, :, None, None], shape).astype(np.float32).copy()
        for suffix in ('.psf', '.residual'):
            ia = image()
            try:
                ia.fromarray(outfile=prefix+suffix, pixels=pixels)
                ia.setbrightnessunit('Jy/beam')
            finally:
                ia.done()
        return prefix

    def read(self, name):
        ia = image()
        try:
            ia.open(name)
            return ia.getchunk()
        finally:
            ia.done()

    def run_clean(self, name, algorithm='waveletmultiscale', **kwargs):
        return deconvolve(imagename=name, deconvolver=algorithm, niter=5,
                          gain=0.1, restoration=False, **kwargs)

    def test_point_scale_matches_multiscale(self):
        wave = self.images('wave')
        standard = self.images('standard')
        self.run_clean(wave, scales=[0], waveletweights=[1.0])
        self.run_clean(standard, algorithm='multiscale', scales=[0])
        for suffix in ('.model', '.residual'):
            np.testing.assert_allclose(self.read(wave+suffix), self.read(standard+suffix), atol=1e-6)
        self.assertGreater(self.read(wave+'.model').max(), 0)
        self.assertLess(self.read(wave+'.residual').max(), 1)

    def test_default_scales_and_weights(self):
        wave = self.images('default')
        self.run_clean(wave)
        self.assertGreater(self.read(wave+'.model').max(), 0)

    def test_weighted_multiscale_cube_and_odd_axis(self):
        wave = self.images('cube', (65, 64, 1, 2))
        self.run_clean(wave, scales=[0, 3, 8], waveletweights=[1, 0.8, 0.6])
        model = self.read(wave+'.model')
        residual = self.read(wave+'.residual')
        self.assertTrue(np.isfinite(model).all())
        self.assertTrue(np.isfinite(residual).all())
        for channel in range(2):
            self.assertGreater(model[:, :, 0, channel].max(), 0)
            self.assertLess(residual[:, :, 0, channel].max(), 1)

    def test_tclean_measurement_set(self):
        data = os.environ.get('CASATESTDATA')
        source = (os.path.join(data, 'measurementset/vla/refim_point.ms') if data
                  else ctsys.resolve('measurementset/vla/refim_point.ms'))
        if not os.path.isdir(source):
            self.skipTest('refim_point.ms is not installed in the CASA data path')
        vis = os.path.join(self.work.name, 'point.ms')
        shutil.copytree(source, vis)
        for family in ('dog', 'dob', 'meyer'):
            prefix = os.path.join(self.work.name, 'tclean_'+family)
            result = tclean(vis=vis, imagename=prefix, imsize=64, cell='8arcsec',
                            deconvolver='waveletmultiscale', scales=[0, 3, 8],
                            waveletweights=[1, 0.8, 0.6], wavelettype=family, niter=5,
                            restoration=False, parallel=False)
            self.assertIsInstance(result, dict)
            self.assertTrue(np.isfinite(self.read(prefix+'.residual')).all())
            self.assertGreater(self.read(prefix+'.model').max(), 0)

    def test_extended_gaussian_is_not_cleaned_as_a_point(self):
        # A Gaussian atom with a delta PSF should be selected and recovered in
        # one minor-cycle step; the former point-only kernels fail this test.
        prefix = self.images('extended', (128, 128, 1, 1))
        x, y = np.indices((128, 128))
        radius2 = (x-64)**2 + (y-64)**2
        gaussian = np.where(radius2 <= 40**2, np.exp(-radius2/128.0), 0)
        gaussian /= gaussian.sum()
        delta = np.zeros((128, 128), dtype=np.float32)
        delta[64, 64] = 1
        for suffix, values in (('.psf', delta), ('.residual', gaussian)):
            ia = image()
            try:
                ia.open(prefix+suffix)
                ia.putchunk(values[:, :, None, None].astype(np.float32))
            finally:
                ia.done()
        deconvolve(imagename=prefix, deconvolver='waveletmultiscale',
                   scales=[0, 3, 8], niter=1, gain=0.2,
                   restoration=False, smallscalebias=0)
        model = self.read(prefix+'.model')[:, :, 0, 0]
        np.testing.assert_allclose(model, 0.2*gaussian, atol=2e-6)
        self.assertGreater(model[72, 64], 0)

    def test_alternative_families_recover_periodic_atoms(self):
        for family in ('dob', 'meyer'):
            for nx, ny in ((64, 65), (65, 64)):
                with self.subTest(family=family, shape=(nx, ny)):
                    prefix = self.images(f'{family}{nx}', (nx, ny, 1, 1))
                    fx, fy = np.meshgrid(np.fft.fftfreq(nx), np.fft.fftfreq(ny), indexing='ij')
                    radius = np.hypot(fx, fy)
                    def lowpass(scale):
                        if family == 'dob':
                            return (radius <= 1 / scale).astype(float)
                        t = np.clip(3 * radius * scale - 1, 0, 1)
                        nu = 35*t**4 - 84*t**5 + 70*t**6 - 20*t**7
                        return np.cos(np.pi/2 * nu)
                    hi, lo = lowpass(6), lowpass(12)
                    spectrum = lo-hi if family == 'dob' else -np.sqrt(np.maximum(hi**2-lo**2, 0))
                    atom = np.fft.fftshift(np.fft.ifft2(spectrum).real)
                    truth = -np.roll(atom, (19, -23), axis=(0, 1))
                    psf = np.zeros_like(truth)
                    psf[nx//2, ny//2] = 1
                    for suffix, values in (('.psf', psf), ('.residual', truth)):
                        ia = image()
                        try:
                            ia.open(prefix+suffix)
                            ia.putchunk(values[:, :, None, None].astype(np.float32))
                        finally:
                            ia.done()
                    deconvolve(imagename=prefix, deconvolver='waveletmultiscale',
                               wavelettype=family, scales=[3, 6, 12],
                               waveletweights=[1e-6, 1, 1e-6], niter=2, gain=0.2,
                               restoration=False)
                    np.testing.assert_allclose(self.read(prefix+'.model')[:, :, 0, 0],
                                               0.36*truth, atol=3e-6)
                    np.testing.assert_allclose(self.read(prefix+'.residual')[:, :, 0, 0],
                                               0.64*truth, atol=3e-6)

    def test_zero_scale_is_complementary_band(self):
        for family in ('dog', 'dob', 'meyer'):
            with self.subTest(family=family):
                n = 129
                prefix = self.images('finest_'+family, (n, n, 1, 1))
                delta = np.zeros((n, n))
                delta[n//2, n//2] = 1
                if family == 'dog':
                    x, y = np.indices((n, n))
                    r2 = (x-n//2)**2 + (y-n//2)**2
                    low = np.where(r2 <= 15**2, np.exp(-r2/18), 0)
                    low /= low.sum()
                    truth = low-delta
                else:
                    f = np.fft.fftfreq(n)
                    radius = np.hypot(f[:, None], f[None, :])
                    if family == 'dob':
                        low = (radius <= 1/3).astype(float)
                        spectrum = low-1
                    else:
                        t = np.clip(9*radius-1, 0, 1)
                        nu = t**4*(35-84*t+70*t*t-20*t**3)
                        low = np.cos(np.pi/2*nu)
                        spectrum = -np.sqrt(np.maximum(0, 1-low*low))
                    truth = np.fft.fftshift(np.fft.ifft2(spectrum).real)
                self.assertAlmostEqual(truth.sum(), 0, places=6)
                for suffix, values in (('.psf', delta), ('.residual', truth)):
                    ia = image()
                    try:
                        ia.open(prefix+suffix)
                        ia.putchunk(values[:, :, None, None].astype(np.float32))
                    finally:
                        ia.done()
                deconvolve(imagename=prefix, deconvolver='waveletmultiscale',
                           wavelettype=family, scales=[0, 3],
                           waveletweights=[1, 1e-6], niter=2, gain=0.2,
                           restoration=False)
                model = self.read(prefix+'.model')[:, :, 0, 0]
                np.testing.assert_allclose(model, 0.36*truth, atol=3e-6)
                np.testing.assert_allclose(self.read(prefix+'.residual')[:, :, 0, 0],
                                           0.64*truth, atol=3e-6)
                self.assertAlmostEqual(float(model.sum()), 0, places=5)

    def test_reject_invalid_wavelet_family(self):
        with self.assertRaisesRegex(Exception, 'wavelettype'):
            self.run_clean(self.images('badfamily'), wavelettype='unknown')

    def test_reject_invalid_weights(self):
        for i, weights in enumerate(([1], [1, -1], [1, float('nan')])):
            with self.subTest(weights=weights):
                wave = self.images('badweights'+str(i))
                with self.assertRaisesRegex(Exception, 'waveletweights'):
                    self.run_clean(wave, scales=[0, 3], waveletweights=weights)

    def test_reject_invalid_scales(self):
        for i, scales in enumerate(([3, 0], [0, 3, 3], [-1, 3])):
            with self.subTest(scales=scales):
                wave = self.images('badscales'+str(i))
                with self.assertRaisesRegex(Exception, 'scales must'):
                    self.run_clean(wave, scales=scales)


if __name__ == '__main__':
    unittest.main()
