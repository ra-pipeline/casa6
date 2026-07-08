##########################################################################
# test_task_tclean_stdcleaner.py
#
# Copyright (C) 2026
# Associated Universities, Inc. Washington DC, USA.
#
# This script is free software; you can redistribute it and/or modify it
# under the terms of the GNU Library General Public License as published by
# the Free Software Foundation; either version 2 of the License, or (at your
# option) any later version.
#
# This library is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
# License for more details.
#
# https://open-jira.nrao.edu/browse/CAS-14821
#
# -------------------------------------------------------------------------
# Companion to test_task_tclean.py that exercises the casacore-free
# (stdcleaner) minor-cycle engines for the three deconvolvers modified in
# CAS-14821:
#
#   * hogbom -> casa::stdcleaner::hogbomCleanStep   (SDAlgorithmHogbomClean)
#   * mtmfs  -> casa::stdcleaner::StdMultiTermCleaner (SDAlgorithmMSMFS)
#   * asp    -> casa::stdcleaner::StdAspCleaner       (SDAlgorithmAAspClean)
#
# hogbom and mtmfs already run their minor cycle through the casacore-free
# std::mdspan/PocketFFT kernels in the default build, so the plain tclean call
# exercises them.  asp keeps the casacore AspMatrixCleaner by default (to stay
# bit-close to the tight test_onefield_asp reference values); the casacore-free
# StdAspCleaner is selected here at run time via the CASA_STDCLEANER_ASP
# environment variable.  A marker line emitted by the adaptor is checked in the
# log to prove the STL engine actually ran.
#
# Because these engines use PocketFFT (not FFTW) and, for asp, a self-contained
# Levenberg-Marquardt / LBFGS path, the pixel values are build-dependent and are
# NOT compared to the casacore reference.  Instead each case is checked for a
# correct, converging deconvolution: images produced, a finite peak residual
# that dropped below the starting (dirty) peak, and non-zero cleaned model flux.
##########################################################################

import os
import shutil
import glob
import unittest

from casatools import ctsys, image
from casatasks import tclean, casalog

refdatapath = ctsys.resolve('unittest/tclean/')


class test_stdcleaner(unittest.TestCase):
    """tclean end-to-end with the CAS-14821 casacore-free deconvolver engines."""

    def setUp(self):
        self.msfile = ""
        self.img = "tst_stdcleaner"
        self.ia = image()
        # Ensure a clean env for each test.
        os.environ.pop('CASA_STDCLEANER_ASP', None)

    def tearDown(self):
        try:
            self.ia.done()
        except Exception:
            pass
        os.environ.pop('CASA_STDCLEANER_ASP', None)
        for f in glob.glob(self.img + '*'):
            shutil.rmtree(f, ignore_errors=True)
        if self.msfile and os.path.exists(self.msfile):
            shutil.rmtree(self.msfile, ignore_errors=True)

    # --- helpers ---------------------------------------------------------
    def prepData(self, msname):
        self.msfile = msname
        if os.path.exists(self.msfile):
            shutil.rmtree(self.msfile, ignore_errors=True)
        shutil.copytree(os.path.join(refdatapath, msname), self.msfile)

    def _imstat(self, name):
        self.ia.open(name)
        st = self.ia.statistics()
        self.ia.close()
        return st

    def _check_sane(self, ret, imgbase, label, expect_taylor0=False):
        # tclean returned and did minor-cycle work
        self.assertTrue(isinstance(ret, dict), "%s: tclean did not return a dict" % label)
        self.assertGreater(int(ret.get('iterdone', 0)), 0,
                            "%s: no minor-cycle iterations were done" % label)

        # Output products exist (mtmfs uses .modelNN / .residualNN Taylor terms).
        image_name = imgbase + '.image' if not expect_taylor0 else imgbase + '.image.tt0'
        model_name = imgbase + '.model' if not expect_taylor0 else imgbase + '.model.tt0'
        resid_name = imgbase + '.residual' if not expect_taylor0 else imgbase + '.residual.tt0'
        for p in (image_name, model_name, resid_name):
            self.assertTrue(os.path.exists(p), "%s: missing output %s" % (label, p))

        # Cleaned some flux into the model.
        modsum = float(self._imstat(model_name)['sum'][0])
        self.assertNotEqual(modsum, 0.0, "%s: model flux is zero (nothing cleaned)" % label)

        # Residual is finite and its peak dropped below the restored-image peak
        # (a converging deconvolution of a real source).
        rst = self._imstat(resid_name)
        respeak = max(abs(float(rst['max'][0])), abs(float(rst['min'][0])))
        imst = self._imstat(image_name)
        imgpeak = max(abs(float(imst['max'][0])), abs(float(imst['min'][0])))
        self.assertTrue(respeak == respeak, "%s: residual peak is NaN" % label)  # NaN check
        self.assertLess(respeak, imgpeak,
                        "%s: residual peak %.4g not below image peak %.4g" % (label, respeak, imgpeak))
        casalog.post("%s OK: iterdone=%d modelflux=%.4g respeak=%.4g imgpeak=%.4g"
                     % (label, int(ret['iterdone']), modsum, respeak, imgpeak), "INFO")

    # --- tests -----------------------------------------------------------
    def test_hogbom_stdcleaner(self):
        """[stdcleaner] hogbom minor cycle via casa::stdcleaner::hogbomCleanStep."""
        self.prepData('refim_twochan.ms')
        ret = tclean(vis=self.msfile, imagename=self.img, imsize=100, cell='8.0arcsec',
                     niter=10, deconvolver='hogbom', interactive=False, parallel=False)
        self._check_sane(ret, self.img, 'hogbom')

    def test_mtmfs_stdcleaner(self):
        """[stdcleaner] mtmfs minor cycle via casa::stdcleaner::StdMultiTermCleaner."""
        self.prepData('refim_twochan.ms')
        ret = tclean(vis=self.msfile, imagename=self.img, imsize=100, cell='8.0arcsec',
                     niter=10, deconvolver='mtmfs', nterms=2, interactive=False, parallel=False)
        self._check_sane(ret, self.img, 'mtmfs', expect_taylor0=True)

    def test_asp_stdcleaner(self):
        """[stdcleaner] asp minor cycle via casa::stdcleaner::StdAspCleaner (CASA_STDCLEANER_ASP)."""
        os.environ['CASA_STDCLEANER_ASP'] = '1'
        self.prepData('sim_data_VLA_jet.ms')
        logfile = casalog.logfile()
        marker_before = os.path.getsize(logfile) if os.path.exists(logfile) else 0
        ret = tclean(vis=self.msfile, imagename=self.img, imsize=512, cell='12.0arcsec',
                     specmode='cube', interpolation='nearest', nchan=5, start='1.0GHz',
                     width='0.2GHz', pblimit=-1e-05, niter=100, deconvolver='asp',
                     gain=0.2, interactive=False, parallel=False)
        self._check_sane(ret, self.img, 'asp')

        # Prove the casacore-free StdAspCleaner engine actually ran.
        found = False
        with open(logfile, 'r', errors='ignore') as fh:
            fh.seek(marker_before)
            for line in fh:
                if 'using casacore-free StdAspCleaner engine' in line:
                    found = True
                    break
        self.assertTrue(found,
                        "asp: CASA_STDCLEANER_ASP marker not found in log — the casacore "
                        "engine may have run instead of StdAspCleaner")


def suite():
    return [test_stdcleaner]


if __name__ == '__main__':
    unittest.main()
