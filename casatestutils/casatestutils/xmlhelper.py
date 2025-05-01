"""
Module xmlhelper: Parse SDM XML tables into CASA-compatible flag command dictionaries.

Provides:
- readXML(): Read and parse Flag.xml, Antenna.xml, and SpectralWindow.xml from an SDM directory.

The function constructs:
  * an antenna lookup map (antennaId → name),
  * a spectral window lookup map (spwId → index/name),
  * a detailed flagdict mapping each flag index to:
      - id, mode, antenna, timerange, reason,
      - time (MJD seconds), interval (MJD seconds),
      - CASA flag command string,
      - type ('FLAG'/'UNFLAG'), applied (bool), level (int), severity (int).

spwmode:
  0 - no SPW selection (flag all)
  1 - use SPW names
 -1 - use SPW indices (row numbers in SpectralWindow.xml)
polmode:
  0 - no polarization selection (flag all correlations)
  1 - use polarizationType strings from Flag.xml

The function constructs:
* spwmode (int): current SPW selection mode.
* polmode (int): current polarization selection mode.
"""

import os
from casatools import quanta

qa_ = quanta( )

def readXML(sdmfile, mytbuff):
    """
    Read SDM XML files and parse into a CASA-flagcmd dictionary.

    Parameters:
        sdmfile (str): Path to the SDM directory containing Flag.xml, Antenna.xml, and SpectralWindow.xml.
        mytbuff (float): Time padding in seconds applied before and after each flag interval.

    Internal variables:
        spwmode (int): SPW selection mode (0: none, 1: by name, -1: by index).
        polmode (int): Polarization mode (0: none, 1: by polarizationType).

    Returns:
        dict[int, dict[str, Any]]: Dictionary where each key is a unique flag index (int),
        and the corresponding value is a dictionary describing a single flag. Each flag dictionary contains:

            - 'id' (str): Unique identifier from Flag.xml.
            - 'mode' (str): Always 'online'; indicates flag was applied during observation.
            - 'antenna' (str): Comma-separated antenna names to which the flag applies.
            - 'timerange' (str): Time range in CASA format, e.g., 'YYYY/MM/DD/HH:MM:SS~YYYY/MM/DD/HH:MM:SS'.
            - 'reason' (str): Reason for the flag, with spaces replaced by underscores.
            - 'time' (float): Midpoint time of the flag interval in MJD seconds.
            - 'interval' (float): Duration of the flag interval in MJD seconds.
            - 'command' (str): CASA-compatible flagcmd string with antenna, time, SPW, and correlation.
            - 'type' (str): Always 'FLAG' (reserved for future extension).
            - 'applied' (bool): Set to False; indicates not yet applied to data.
            - 'level' (int): Always 0 (reserved for future severity classification).
            - 'severity' (int): Always 0 (reserved for future severity classification).

    Update history:
      - 2011-11-02: Support new SDM Flag.xml format.
      - 2012-02-14: Added spectral window ID and name handling.
      - 2012-02-21: Added polarizationType and auto-correlation support.
    """
    # Define SPW and polarization selection modes (see module docstring for values)
    spwmode = 1
    polmode = 1

    # Load XML DOM parser for reading XML files
    try:
        from xml.dom import minidom
    except ImportError as e:
        print('failed to load xml.dom.minidom:\n%s' % e)
        exit(1)

    # Validate that mytbuff (time buffer) is provided as a float
    if type(mytbuff) != float:
        print('Found incorrect type for tbuff')
        exit(1)
#        mytbuff = 1.0

    # Verify existence of required XML files in the SDM directory
    flagexist = os.access(sdmfile + '/Flag.xml', os.F_OK)
    antexist = os.access(sdmfile + '/Antenna.xml', os.F_OK)
    spwexist = os.access(sdmfile + '/SpectralWindow.xml', os.F_OK)
    if not flagexist:
        print('Cannot open ' + sdmfile + '/Flag.xml')
        exit(1)
    if not antexist:
        print('Cannot open ' + sdmfile + '/Antenna.xml')
        exit(1)
    if not spwexist:
        print('Cannot open ' + sdmfile + '/SpectralWindow.xml')

    # Parse Antenna.xml to build antenna ID→name map
    xmlants = minidom.parse(sdmfile + '/Antenna.xml')
    antdict = {}
    rowlist = xmlants.getElementsByTagName('row')
    for rownode in rowlist:
        rowname = rownode.getElementsByTagName('name')
        ant = str(rowname[0].childNodes[0].nodeValue)
        rowid = rownode.getElementsByTagName('antennaId')
        # CAS-4532: remove spaces between content and tags
        antid = str(rowid[0].childNodes[0].nodeValue).strip()
        antdict[antid] = ant
    print('Found ' + str(rowlist.length) + ' antennas in Antenna.xml')

    # Parse SpectralWindow.xml to build SPW ID→name/index map
    if spwexist:
        xmlspws = minidom.parse(sdmfile + '/SpectralWindow.xml')
        spwdict = {}
        rowlist = xmlspws.getElementsByTagName('row')
        ispw = 0
        for rownode in rowlist:
            rowid = rownode.getElementsByTagName('spectralWindowId')
            # CAS-4532: remove spaces between content and tags
            spwid = str(rowid[0].childNodes[0].nodeValue).strip()
            spwdict[spwid] = {}
            spwdict[spwid]['index'] = ispw
            # SMC: 6/3/2012 ALMA SDM does not have name
            if rownode.getElementsByTagName('name'):
                rowname = rownode.getElementsByTagName('name')
                spw = str(rowname[0].childNodes[0].nodeValue)
                spwdict[spwid]['name'] = spw
            else:
                spwmode = -1
                
#            rowid = rownode.getElementsByTagName('spectralWindowId')
#            spwid = str(rowid[0].childNodes[0].nodeValue)
#            spwdict[spwid] = {}
#            spwdict[spwid]['index'] = ispw
            ispw += 1
        print('Found ' + str(rowlist.length) + ' spw in SpectralWindow.xml')

    # report chosen spw and pol modes
    if spwmode > 0:
        print('Will construct spw flags using names')
    elif spwmode < 0:
        print('Will construct spw flags using table indices')
    else:
        print('')
    #
    if polmode == 0:
        print('Will not set polarization dependent flags (flag all corrs)')
    else:
        print('Will construct polarization flags using polarizationType')

    # Parse Flag.xml to build flag entries
    xmlflags = minidom.parse(sdmfile + '/Flag.xml')
    flagdict = {}
    rowlist = xmlflags.getElementsByTagName('row')
    nrows = rowlist.length
    newsdm = -1
    newspw = -1
    newpol = -1
    # Iterate over each <row> entry in Flag.xml to extract flag data
    for fid in range(nrows):
        rownode = rowlist[fid]
        rowfid = rownode.getElementsByTagName('flagId')
        fidstr = str(rowfid[0].childNodes[0].nodeValue)
        flagdict[fid] = {}
        flagdict[fid]['id'] = fidstr
        rowid = rownode.getElementsByTagName('antennaId')
        antid = rowid[0].childNodes[0].nodeValue
        # check if there is a numAntenna specified (new format)
        rownant = rownode.getElementsByTagName('numAntenna')
        antname = ''
        if rownant.__len__() > 0:
            xid = antid.split()
            nant = int(rownant[0].childNodes[0].nodeValue)
            if newsdm < 0:
                print('Found numAntenna=' + str(nant) + ' must be a new style SDM')
            newsdm = 1
            # CAS-4698. Flag auto-correlations when there is
            # only one antenna
            if nant == 1:
                aid = xid[2]
                ana = antdict[aid]
                if antname == '':
                    antname = ana+'&&*'
                else:
                    antname += ',' + ana
                    
            elif nant > 1:
                for ia in range(nant):
                    aid = xid[2 + ia]
                    ana = antdict[aid]
                    if antname == '':
                        antname = ana
                    else:
                        antname += ',' + ana
            else:
            # numAntenna = 0 means flag all antennas
                antname = ''
        else:
            if newsdm < 0:
                print('No numAntenna entry found, must be an old style SDM')
            newsdm = 0
            nant = 1
            aid = antid
            ana = antdict[aid]
            antname = ana
        # Extract and pad start/end time nodes, convert nanoseconds to MJD seconds
        rowstart = rownode.getElementsByTagName('startTime')
        start = int(rowstart[0].childNodes[0].nodeValue)
        startmjds = float(start) * 1.0E-9 - mytbuff
        t = qa_.quantity(startmjds, 's')
        starttime = qa_.time(t, form='ymd', prec=9)[0]
        rowend = rownode.getElementsByTagName('endTime')
        end = int(rowend[0].childNodes[0].nodeValue)
        endmjds = float(end) * 1.0E-9 + mytbuff
        t = qa_.quantity(endmjds, 's')
        endtime = qa_.time(t, form='ymd', prec=9)[0]
        # time and interval for FLAG_CMD use
        times = 0.5 * (startmjds + endmjds)
        intervs = endmjds - startmjds
        flagdict[fid]['time'] = times
        flagdict[fid]['interval'] = intervs
        # reasons
        rowreason = rownode.getElementsByTagName('reason')
        reas = str(rowreason[0].childNodes[0].nodeValue)
        # Replace any white space with underscores
        reason = reas.replace(' ','_')
    # NEW SDM ADDITIONS 2011-11-01
        rownspw = rownode.getElementsByTagName('numSpectralWindow')
        spwstring = ''
        if spwmode != 0 and rownspw.__len__() > 0:
            nspw = int(rownspw[0].childNodes[0].nodeValue)
        # has a new-style spw specification
            if newspw < 0:
                if not spwexist:
                    print('Cannot open ' + sdmfile + '/SpectralWindow.xml')
                    exit(1)
                print('Found SpectralWindow=' + str(nspw) + ' must be a new style SDM')
            newspw = 1
            if nspw > 0:
                rowspwid = \
                    rownode.getElementsByTagName('spectralWindowId')
                spwids = rowspwid[0].childNodes[0].nodeValue
                xspw = spwids.split()
                for isp in range(nspw):
                    spid = str(xspw[2 + isp])
                    if spwmode > 0:
                        spstr = spwdict[spid]['name']
                    else:
                        spstr = str(spwdict[spid]['index'])
                    if spwstring == '':
                        spwstring = spstr
                    else:
                        spwstring += ',' + spstr
        polstring = ''
        rownpol = rownode.getElementsByTagName('numPolarizationType')
        if polmode != 0 and rownpol.__len__() > 0:
            npol = int(rownpol[0].childNodes[0].nodeValue)
        # has a new-style pol specification
            if newpol < 0:
                print('Found numPolarizationType=' + str(npol) + ' must be a new style SDM')
            newpol = 1
            if npol > 0:
                rowpolid = \
                    rownode.getElementsByTagName('polarizationType')
                polids = rowpolid[0].childNodes[0].nodeValue
                xpol = polids.split()
                for ipol in range(npol):
                    polid = str(xpol[2 + ipol])
                    if polstring == '':
                        polstring = polid
                    else:
                        polstring += ',' + polid
    #
        # Construct antenna name and timerange and reason strings
        flagdict[fid]['antenna'] = antname
        timestr = starttime + '~' + endtime
        flagdict[fid]['timerange'] = timestr
        flagdict[fid]['reason'] = reason
        # Construct the CASA flagcmd string based on antenna, timerange, SPW, and polarization
        cmd = "antenna='" + antname + "' timerange='" + timestr + "'"
        if spwstring != '':
            cmd += " spw='" + spwstring + "'"
            flagdict[fid]['spw'] = spwstring
#        if polstring != '':
#            cmd += " poln='" + polstring + "'"
#            flagdict[fid]['poln'] = polstring
        if polstring != '':
            # Write the poln translation in correlation
            if polstring.count('R')>0:
                if polstring.count('L')>0:
                    corr = 'RR,RL,LR,LL'
                else:
                    corr = 'RR,RL,LR'
            elif polstring.count('L')>0:
                corr = 'LL,LR,RL'
            elif polstring.count('X')>0:
                if polstring.count('Y')>0:
                    corr = 'XX,XY,YX,YY'
                else:
                    corr = 'XX,XY,YX'
            elif polstring.count('Y')>0:
                corr = 'YY,YX,XY'

            cmd += " correlation='" + corr + "'"
#            flagdict[fid]['poln'] = polstring
        flagdict[fid]['command'] = cmd
    #
        flagdict[fid]['type'] = 'FLAG'
        flagdict[fid]['applied'] = False
        flagdict[fid]['level'] = 0
        flagdict[fid]['severity'] = 0
        flagdict[fid]['mode'] = 'online'

    flags = {}
    if rowlist.length > 0:
        flags = flagdict
        print('Found ' + str(rowlist.length) + ' flags in Flag.xml')
    else:
        print('No valid flags found in Flag.xml')

    # return the dictionary for later use
    return flags

