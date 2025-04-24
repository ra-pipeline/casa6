#*******************************************************************************
# ALMA - Atacama Large Millimeter Array
# Copyright (c) NAOJ - National Astronomical Observatory of Japan, 2011
# (in the framework of the ALMA collaboration).
# All rights reserved.
# 
# This library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
# 
# This library is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
# Lesser General Public License for more details.
# 
# You should have received a copy of the GNU Lesser General Public
# License along with this library; if not, write to the Free Software
# Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307  USA
#*******************************************************************************
from scipy.interpolate import interp1d
import numpy
import string

import casatools
_tb = casatools.table()

scaling={'GHz':1.0e-9,
         'MHz':1.0e-6,
         'kHz':1.0e-3,
         'Hz':1.0}

#
# fillTsys( filename, specif, tsysif, mode )
# 
# high level function to fill Tsys on spectral data
#
# Tsys is processed along the following three steps:
#   1. average within scan
#   2. if possible, linearly interpolate in time.
#   3. interpolate in frequency with specified mode if necessary
#
def fillTsys( filename, specif, tsysif=None, mode='linear', extrap=False, skipaveragedspw=True ):
    """
    high level function to fill Tsys on spectral data
    
    Tsys is processed along the following three steps:
       1. average within scan
       2. if possible, linearly interpolate in time.
       3. interpolate in frequency with specified mode

    filename -- input filename
    specif -- IFNO for spectral data
    tsysif -- IFNO for calibration (Tsys) data
              default: None (try to find automatically)
              options: any integer
    mode -- interpolation mode along frequency axis
            default: 'linear'
            options: 'linear',,'nearest','zero',
                     'slinear','quadratic','cubic'
                     any integer specifying an order of
                     spline interpolation
    extrap -- whether enable extrapolation or not
              default: False
              options: True, False
    skipaveragedspw -- whether fill Tsys for channel averaged spws or not
              default: True
              options: True, False
    """
    if tsysif is None or specif != tsysif:
        filler = TsysFiller( filename=filename, specif=specif, tsysif=tsysif, extrap=extrap, skip_channelaveraged=skipaveragedspw )
        polnos = filler.getPolarizations()
        for pol in polnos:
            filler.setPolarization( pol )
            filler.fillScanAveragedTsys( mode=mode )
        del filler
    else:
        filler = SimpleTsysFiller( filename=filename, ifno=specif, skip_channelaveraged=skipaveragedspw )
        polnos = filler.getPolarizations()
        for pol in polnos:
            filler.setPolarization( pol )
            filler.fillScanAveragedTsys()
        del filler

#
# Utility functions
#
def interpolateInFrequency( a, b, x, mode='linear' ):
    """
    Interpolate 1d array 'b', which is based on axis 'a',
    to 'x'.

    Inputs:
       a -- base axis (1-d array)
       b -- base array (1-d array)
       x -- transfer axis (1-d array)
       mode -- interpolation mode
               default: 'linear'
               options: 'linear','nearest','zero',
                        'slinear','quadratic','cubic'

    Returns:
       interpolated 1d array
    """
    flipped = False
    if a[1] < a[0]:
        flipped = True
        a = a[::-1]
        b = b[::-1]
        x = x[::-1]
    f = interp1d( a, b, kind=mode )
    y = f( x )
    if flipped:
        y = y[::-1]
    return y

def interpolateInTime( t1, y1, t2, y2, t ):
    """
    Linearly interpolate between y1 and y2, which are defined
    at t1 and t2 respectively, to t, where t1 <= t <= t2.

    Inputs:
       t1, t2 -- base time stamp
       y1, y2 -- the value at t1 and t2
                 (either scalar or conformed numpy array)
       t -- transfer time stamp

    Returns:
       interpolated value
    """
    if t == t1:
        return y1
    elif t == t2:
        return y2
    else:
        dt1 = t - t1
        dt2 = t2 - t
        y = ( y2 * dt1 + y1 * dt2 ) / ( dt1 + dt2 )
        return y

#
# base class for TsysFiller
#
class TsysFillerBase(object):
    """
    Base class for filling TSYS (system temperature) data in CASA spectral tables.

    Opens the input table and provides methods to select data by IFNO, polarization,
    beam, scan, and to close the table upon object deletion.
    """
    def __init__(self, filename):
        """
        Initialize TsysFillerBase.

        Opens the CASA table at the given filename for modification and initializes
        selection parameters (polno, beamno).
        """
        self.filename = filename.rstrip('/')
        self.polno = None
        self.beamno = None
        self.table = casatools.table()
        self.table.open(self.filename, nomodify=False)

    def __del__(self):
        """
        Destructor: close the opened CASA table if still open.
        """
        if self.table is not None:
            self.table.close()

    def _select(self, ifno, polno=None, beamno=None, scanno=None, srctype=None, exclude=False):
        """
        Select rows from the spectral table matching given criteria.

        Parameters:
            ifno (int): IF number to filter.
            polno (int, optional): Polarization number.
            beamno (int, optional): Beam number.
            scanno (int, optional): Scan number.
            srctype (int or list, optional): SRCTYPE value(s) to include or exclude.
            exclude (bool): If True, exclude srctype values instead of including.

        Returns:
            table: A new CASA table object filtered by the given TAQL expression.
        """
        taql = 'IFNO==%s' % (ifno)
        if polno is not None:
            taql += ' && POLNO==%s' % (polno)
        if beamno is not None:
            taql += ' && BEAMNO==%s' % (beamno)
        if scanno is not None:
            taql += ' && SCANNO==%s' % (scanno)
        if srctype is not None:
            try:
                st = list(srctype)
            except:
                st = [srctype]
            if exclude:
                logi = 'NOT IN'
            else:
                logi = 'IN'
            taql += ' && SRCTYPE %s %s' % (logi, st)
        return self.table.query(taql)

    def setPolarization(self, polno):
        """
        Set the polarization number for subsequent TSYS operations.

        Parameters:
            polno (int): Polarization index to process.
        """
        self.polno = polno

    def setBeam(self, beamno):
        """
        Set the beam number for subsequent TSYS operations.

        Parameters:
            beamno (int): Beam index to process.
        """
        self.beamno = beamno

    def getScanAveragedTsys(self, ifno, scannos):
        """
        Compute scan-averaged TSYS values for each scan.

        Parameters:
            ifno (int): IF number for which to average.
            scannos (list[int]): List of scan numbers.

        Returns:
            list[array or None]: Mean TSYS spectrum per scan; None if no data.
        """
        ret = []
        for scan in scannos:
            tbsel = self._select(ifno=ifno, polno=self.polno, beamno=self.beamno, scanno=scan, srctype=[10,11], exclude=False)
            tsys = tbsel.getcol('TSYS')
            tbsel.close()
            if tsys.size > 0:
                ret.append(tsys.mean(axis=1))
            else:
                ret.append(None)
        return ret

    def getScanAveragedTsysTime(self, ifno, scannos):
        """
        Compute average time (midpoint) of each scan.

        Parameters:
            ifno (int): IF number.
            scannos (list[int]): List of scan numbers.

        Returns:
            list[float or None]: Mean timestamp per scan; None if no samples.
        """
        ret = []
        for scan in scannos:
            tbsel = self._select(ifno=ifno, polno=self.polno, beamno=self.beamno, scanno=scan, srctype=[10,11], exclude=False)
            t = tbsel.getcol('TIME')
            tbsel.close()
            if t.size > 0:
                ret.append(t.mean())
            else:
                ret.append(None)
        return ret

    def _search(self, tcol, t, startpos=0):
        """
        Find the smallest index where tcol[index] > t.

        Parameters:
            tcol (array): 1D array of time values.
            t (float): Target time.
            startpos (int): Optional start index for search.

        Returns:
            int: Index of first value exceeding t, or -1 if none found.
        """
        n = len(tcol)
        idx = min(n-1, max(0, startpos))
        if tcol[idx] > t:
            idx = 0
        while (idx < n and tcol[idx] < t):
            idx += 1
        if idx == n:
            idx = -1
        return idx


#
# class SimpleTsysFiller
#
# Working class to fill TSYS columns for spectral data and
# its channel averaged data. It assumes that IFNO for target
# and for ATM cal are the same so that no interpolation in
# frequency is needed.
#
class SimpleTsysFiller(TsysFillerBase):
    """
    Fills scan-averaged TSYS data for spectral tables without frequency interpolation.

    Inherits from TsysFillerBase. Averages TSYS values within each scan,
    performs time interpolation, and writes results into the TSYS column
    of the spectral table (and channel-averaged table if enabled).
    """
    def __init__(self, filename, ifno, skip_channelaveraged=False):
        """
        Initialize SimpleTsysFiller.

        Parameters:
            filename (str): Path to the spectral table.
            ifno (int): IF number to process.
            skip_channelaveraged (bool): If True, skip channel-averaged SPWs.
        """
        super(SimpleTsysFiller, self).__init__(filename)
        self.ifno = ifno
        print('IFNO to be processed: {}'.format(self.ifno))
        self.skip_channelaveraged = skip_channelaveraged
        if skip_channelaveraged is True:
            print('SimpleTsysFiller: skip channel averaged spws ({})'.format(self.ifno + 1))

    def getPolarizations(self):
        """
        Retrieve unique polarization indices in the table (excluding TSYS rows).

        Returns:
            array[int]: Sorted list of POLNO values.
        """
        tsel = self._select(ifno=self.ifno, srctype=[10,11], exclude=True)
        pols = numpy.unique(tsel.getcol('POLNO'))
        tsel.close()
        return pols

    def fillScanAveragedTsys(self):
        """
        Fill the TSYS column with scan-averaged and time-interpolated TSYS values.

        Steps:
            1. Select calibration vs observation rows by SRCTYPE.
            2. Compute unique scan numbers and their average TSYS spectra.
            3. Interpolate TSYS in time for each observation row.
            4. Write TSYS values into both spectral and (optionally) channel-averaged columns.
        """
        # Log the current polarization and beam being processed
        print('POLNO={},BEAMNO={}'.format(self.polno, self.beamno if self.beamno is not None else 'all'))
        srctype = [10,11]
        stab = self._select(ifno=self.ifno, polno=self.polno, beamno=self.beamno, srctype=srctype, exclude=True)
        ttab = self._select(ifno=self.ifno, polno=self.polno, beamno=self.beamno, srctype=srctype, exclude=False)
        # assume IFNO for channel averaged data is (IFNO for sp data)+1
        tptab = self._select(ifno=self.ifno+1, polno=self.polno, beamno=self.beamno, srctype=srctype, exclude=True)

        # get scan numbers for calibration scan (Tsys)
        calscans = numpy.unique(ttab.getcol('SCANNO'))
        calscans.sort()
        nscan = len(calscans)
        print('nscan = {}'.format(nscan))

        # get scan averaged Tsys and time
        atsys = self.getScanAveragedTsys(self.ifno, calscans)
        caltime = self.getScanAveragedTsysTime(self.ifno, calscans)

        # warning
        if len(caltime) == 1:
            print('WARN: There is only one ATM cal session. No temporal interpolation will be done.')

        # process all rows
        nrow = stab.nrows()
        cleat = 0
        for irow in xrange(nrow):
            t = stab.getcell('TIME', irow)
            if t < caltime[0]:
                tsys = atsys[0]
            elif t > caltime[nscan-1]:
                tsys = atsys[nscan-1]
            else:
                idx = self._search(caltime, t, cleat)
                cleat = max(0, idx-1)
                if caltime[idx] == t:
                    tsys = atsys[idx]
                else:
                    t0 = caltime[idx-1]
                    t1 = caltime[idx]
                    tsys0 = atsys[idx-1]
                    tsys1 = atsys[idx]
                    tsys = interpolateInTime(t0, tsys0, t1, tsys1, t)
            stab.putcell('TSYS', irow, tsys)
            if self.skip_channelaveraged is False and tptab.nrows() > 0:
                tptab.putcell('TSYS', irow, numpy.median(tsys))
        stab.close()
        ttab.close()
        tptab.close()
#
# class TsysFiller
#
# Working class to fill TSYS columns for spectral data and
# its channel averaged data.
#
# Basic Usage:
#    filler = TsysFiller( filename, specif, tsysif )
#    polnos = filler.getPolarizations()
#    for pol in polnos:
#        filler.setPolarization( pol )
#        filler.fillScanAveragedTsys( mode=mode )
# 
class TsysFiller(TsysFillerBase):
    """
    Advanced TSYS filler with frequency and time interpolation support.

    Extends TsysFillerBase. Automatically determines calibration IF,
    checks frequency coverage, and interpolates TSYS values in both
    time and frequency before populating the TSYS column.
    """
    def __init__(self, filename, specif, tsysif=None, extrap=False, skip_channelaveraged=False):
        """
        Initialize TsysFiller.

        Parameters:
            filename (str): Path to the spectral table.
            specif (int): IF number for target data.
            tsysif (int, optional): IF number for TSYS calibration; auto-determined if None.
            extrap (bool): Allow frequency extrapolation if True.
            skip_channelaveraged (bool): Skip channel-averaged SPWs if True.
        """
        super(TsysFiller, self).__init__(filename)
        self.polno = None
        self.beamno = 0
        self.specif = specif
        self.abcsp = self._constructAbcissa(self.specif)
        self.extend = extrap
        self.skip_channelaveraged = skip_channelaveraged
        if skip_channelaveraged is True:
            print('TsysFiller: skip channel averaged spws ({})'.format(self.specif + 1))
        if tsysif is None:
            self.tsysif = None
            self.abctsys = None
            self._setupTsysConfig()
        else:
            self.tsysif = tsysif
            self.abctsys = self._constructAbcissa(self.tsysif)
            # Check frequency coverage between TSYS and spectral IFs
            if not self.extend and not self.__checkCoverage(self.abctsys, self.abcsp):
                raise Exception("Invalid specification of SPW for Tsys: it must cover SPW for target")
        if not self.extend:
            self.extend = self.__checkChannels(self.abctsys, self.abcsp)
        print('spectral IFNO {}: corresponding Tsys IFNO is {}'.format(self.specif, self.tsysif))

    def _setupTsysConfig(self):
        """
        Determine the appropriate TSYS IF and its frequency abcissa for interpolation.

        Scans FREQUENCIES table keywords and selects IFNO covering target spectrum.
        """
        ftab = self.table.getkeyword('FREQUENCIES').split()[-1]
        ifnos = numpy.unique(self.table.getcol('IFNO'))
        nif = len(ifnos)
        for i in xrange(nif):
            tbsel = self.table.query('IFNO==%s' % (i))
            if tbsel.nrows() == 0:
                continue
            nchan = len(tbsel.getcell('SPECTRA', 0))
            if nchan == 1:
                continue
            else:
                abc = self._constructAbcissa(i)
                # Check if this IF covers the spectral IF
                if self.__checkCoverage(abc, self.abcsp):
                    self.tsysif = i
                    self.abctsys = abc
                    break

    def __checkCoverage(self, a, b):
        """
        Verify that frequency range 'a' fully covers range 'b'.

        Accounts for minor frame mismatch tolerances.
        """
        ea = self.__edge(a)
        eb = self.__edge(b)
        # This is workaround for the issue that frequency coverage doesn't match in LSRK frame although it exactly match in TOPO.
        ret = (ea[0] < eb[0] and ea[1] > eb[1]) \
              or (abs((ea[0]-eb[0])/ea[0]) < 1.0e-5 and abs((ea[1]-eb[1])/ea[1]) < 1.0e-5)
        return ret

    def __checkChannels(self, a, b):
        """
        Check if spectral channels require extension based on abcissa edges.

        Returns True if channel endpoints lie outside the calibration range.
        """
        return (a.min() > b.min() or a.max() < b.max())

    def __edge(self, abc):
        """
        Compute left/right frequency edges for an abcissa array.

        Returns a tuple (min_edge, max_edge).
        """
        incr = abs(abc[1] - abc[0])
        ledge = min(abc) - 0.5 * incr
        redge = max(abc) + 0.5 * incr
        if ledge > redge:
            return (redge, ledge)
        else:
            return (ledge, redge)

    def _constructAbcissa(self, ifno):
        """
        Build the frequency array (REFVAL + increment*index) for a given IFNO.

        Reads REFPIX, REFVAL, and INCREMENT from the FREQUENCIES table.
        """
        ftab = self.table.getkeyword('FREQUENCIES').split()[-1]
        tbsel = self.table.query('IFNO==%s' % (ifno))
        nchan = len(tbsel.getcell('SPECTRA', 0))
        fid = tbsel.getcell('FREQ_ID', 0)
        tbsel.close()
        del tbsel
        _tb.open(ftab)
        refpix = _tb.getcell('REFPIX', fid)
        refval = _tb.getcell('REFVAL', fid)
        increment = _tb.getcell('INCREMENT', fid)
        _tb.close()
        fstart = refval - refpix * increment
        fend = refval + (nchan - 1 - refpix + 0.5) * increment
        return numpy.arange(fstart, fend, increment)

    def getPolarizations(self):
        """
        Retrieve unique polarization indices from the spectral table (excluding TSYS rows).

        Returns:
            array[int]: Sorted list of POLNO values.
        """
        tsel = self._select(ifno=self.specif, srctype=[10,11], exclude=True)
        pols = numpy.unique(tsel.getcol('POLNO'))
        tsel.close()
        return pols

    def getSpecAbcissa(self, unit='GHz'):
        """
        Return the spectral frequency abcissa in the requested unit.

        Parameters:
            unit (str): Desired frequency unit (e.g., 'GHz', 'MHz').

        Returns:
            array: Frequency values converted to the specified unit using table keywords.
        """
        # Non-trivial logic: frequency conversion using scaling dictionary and table metadata
        abc = self.abcsp
        if unit in scaling:
            return abc * scaling[unit]
        else:
            return abc