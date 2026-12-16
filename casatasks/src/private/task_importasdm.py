import os
import shutil

from casatasks import casalog
from casatools import table, agentflagger, ms, imager, measures, msmetadata, sdm
from .mstools import write_history
from . import flaghelper as fh
from . import convertephem as ce
from .parallel.parallel_data_helper import ParallelDataHelper

_tb = table()

def _parse_spws(spws):
    result = []

    if spws is not None:
        if isinstance(spws,int):
            result = [spws]
        elif isinstance(spws,str):
            result = _parse_spws_string(spws)
        else:
            # if it's iterable, do each one individually
            # this will catch lists, tuples, and numpy arrays, and other things that might work
            try:
                for item in iter(spws):
                    # but more than one depth isn't allowed. this is either an integer or a string
                    if isinstance(item, int):
                        result.append(item)
                    elif isinstance(item, str):
                        result = result + _parse_spws_string(item)
                    else:
                        raise Exception("spws iterable elements must consist of only strings or integers")
            except TypeError:
                raise Exception("spws argument must be an integer, string, or an iterable object (list, tuple, array)") from None

    # the only time a negative value is allowed here is if it's the only value and its -1
    # tuples can have a -1 as the second value, but that's handled below, there the -1 is added during the parsing, not by the user
    if len(result) == 1:
        if result[0] < -1:
            raise Exception("spws argument must not contain any negative values except -1")
    else:
        for item in result:
            if (not isinstance(item, tuple)) and (item < 0):
                raise Exception("negative spws elements are not allowed except when -1 is the only element")

    # extract tuples from the list, they should all be end-of-list selections to be gathered into one and handed off to
    # the tool to turn into a full list using the asdm info

    # if there are any tuples they are ranges involving the end, i.e. (start,-1)
    # if there are more of them then  they all overlap and all of them
    # are contained in the minimum start value through the end
    minStart = None
    for item in result:
        if isinstance(item, tuple):
            # this should never happen
            if len(item) != 2 or item[1] != -1:
                raise Exception(f"spws parsing, internal error, this should never happen. Badly formed end of range tuple : {item}")
            if minStart is None:
                minStart = item[0]
            else:
                minStart = min(minStart, item[0])
    if minStart is not None:
        # there are tuples
        newResult = []
        for item in result:
            if not isinstance(item, tuple):
                newResult.append(item)
        newResult.append(minStart)
        newResult.append(-1)
        
        result = newResult
            
    return result

def _parse_spws_string(spws_str):
    result = []
    if len(spws_str) > 0:
        if spws_str.find(",") >= 0:
            split_spws_str = spws_str.split(',')
            for spws_item in split_spws_str:
                result = result + _parse_spws_string(spws_item)
        else:
            if spws_str.find("~") >= 0:
                spws_range_parts = spws_str.split("~")
                if len(spws_range_parts) != 2:
                    raise Exception("spws range elements can not contain more than one '~'")
                first = _parse_spws_int(spws_range_parts[0])
                last = _parse_spws_int(spws_range_parts[1])
                if first is None:
                    first = 0
                if last is None:
                    # use -1 here and that is used by the tool to set it to the end of the range
                    last = -1
                if last == -1:
                    # this is a special case for the tool
                    # put it in result as a tuple to be handled at the end
                    result = [(first,last)]
                else:
                    if (first<=last) :
                        result = list(range(first, (last+1)))
                    else:
                        result = list(range(last,(first+1)))
            else:
                result = _parse_spws_int(spws_str)
                if result is not None:
                    result = [result]
    return result

def _parse_spws_int(spws_str):
    # spws_str is known to not contain any commas or range indicators
    # it can be either empty or an integer value
    # this returns None if spws_str is empty or it returns an integer using spws_str
    # an exception is raised if spws_str is not empty and it contains more than digits
    # after striping the leading and trailing whitespace
    result = None
    if len(spws_str) > 0:
        # after stripping any leading and trailing whitespace, what remains must be only digit
        # special case, it equals "-1" translate that to -1, additional checks happen above
        if spws_str == "-1":
            result = -1
        else:
            spws_str_stripped = spws_str.strip()
            if not spws_str_stripped.isdigit():
                raise Exception("the individual parts of spws must contain only digits")
            result = int(spws_str_stripped)
            
    return result

def importasdm(
    asdm=None,
    vis=None,
    createmms=None,
    separationaxis=None,
    numsubms=None,    
    corr_mode=None,
    srt=None,
    time_sampling=None,
    ocorr_mode=None,
    compression=None,
    lazy=None,
    asis=None,
    wvr_corrected_data=None,
    scans=None,
    ignore_time=None,
    process_syspower=None,
    process_caldevice=None,
    process_pointing=None,
    process_flags=None,
    tbuff=None,
    applyflags=None,
    savecmds=None,
    outfile=None,
    flagbackup=None,
    verbose=None,
    overwrite=None,
    bdfflags=None,
    with_pointing_correction=None,
    convert_ephem2geo=None,
    polyephem_tabtimestep=None,
    use_durations=None,
    spws=None
    ):
    """Convert an ALMA Science Data Model observation into a CASA visibility file (MS) or single-dish data format (Scantable).
           The conversion of the ALMA SDM archive format into a measurement set.  This version
           is under development and is geared to handling many spectral windows of different
           shapes.

           Keyword arguments:
           asdm -- Name of input ASDM file (directory)
               default: none; example: asdm='ExecBlock3'

       vis       -- Root ms or scantable name, note a prefix (.ms or .asap) is NOT appended to this name
           default: none
           
       createmms  -- Create a Multi-MS
           default: False
           
       corr_mode -- correlation mode to be considered on input. Could
            be one or more of the following, ao, co, ac, or all
           default: all

       srt       -- spectral resolution type. Could be one or more of
                    the following, fr, ca, bw, or all
           default: all

       time_sampling -- specifies the time sampling, INTEGRATION and/or
                            SUBINTEGRATION. could be one or more of the following
                            i, si, or all.
           default: all

       ocorr_mode    -- output data for correlation mode AUTO_ONLY 
                            (ao) or CROSS_ONLY (co) or CROSS_AND_AUTO (ca)
           default: ca

       compression  -- produces comrpressed columns in the resulting measurement set.
                 default: False

       lazy         -- Make the MS DATA column read the ASDM Binary data directly
                       (faster import, smaller MS)
                 default: False

       asis         --  creates verbatim copies of the ASDM tables in 
                        the output measurement set. The value given to
                    this option must be a list of table names separated
                    by space characters; the wildcard character '*' is 
                            allowed in table names.

       wvr_corrected_data -- specifies which values are considered in the 
                      ASDM binary data to fill the DATA column in 
                      the MAIN table of the MS. Expected values for 
                      this option are 'no' for the uncorrected data 
                      (this is the default), 'yes' for the corrected
                      data and 'both' for corrected and uncorrected 
                      data. In the latter case, two measurement sets
                      are created, one containing the uncorrected 
                      data and the other one, whose name is suffixed
                      by '-wvr-corrected', containing the corrected 
                      data.

       scans --  processes only the scans specified in the option's value. This value is a semicolon 
                 separated list of scan specifications. A scan specification consists in an exec bock index 
                 followed by the character ':' followed by a comma separated list of scan indexes or scan 
                 index ranges. A scan index is relative to the exec block it belongs to. Scan indexes are 
                 1-based while exec blocks's are 0-based. "0:1" or "2:2~6" or "0:1,1:2~6,8;2:,3:24~30" "1,2" 
                 are valid values for the option. "3:" alone will be interpreted as 'all the scans of the 
                 exec block#3'. An scan index or a scan index range not preceded by an exec block index will
                 be interpreted as 'all the scans with such indexes in all the exec blocks'.  By default 
                 all the scans are considered.

       ignore_time -- All the rows of the tables Feed, History, Pointing, Source, SysCal, CalDevice, SysPower,
                      and Weather are processed independently of the time range of the selected exec block / scan.

       process_syspower -- The SysPower table is processed if and only if this parameter is set to True.
              default: True

       process_caldevice -- The CalDevice table is processed if and only if this parameter is set to True.
              default: True

       process_pointing -- The Pointing table is processed if and only if this parameter is set to True.
                       If the parameter is set to False the resulting MS will have an empty POINTING table.
              default: True

       process_flags -- Process the online flags and save them to the FLAG_CMD sub-table.
              default: True

            &gt;&gt;&gt; process_flags expandable parameter
                 tbuff -- Time padding buffer (in seconds).
                    default: 0.0

                 applyflags -- Apply the online flags to the MS.
                    default: False

                 savecmds -- Save the online flags to an ASCII file.
                    default: False
                    
                 outfile -- Filename to save the online flags.
                    default: ''

       flagbackup -- Backup the FLAG column in the .flagversions.
              default: True

       verbose     -- produce log output as asdm2MS is being run.

       overwrite -- Over write an existing MS.

       bdfflags -- Set the MS FLAG column according to the ASDM _binary_ flags
                   default: false

       with_pointing_correction -- add (ASDM::Pointing::encoder - ASDM::Pointing::pointingDirection)
                 to the value to be written in MS::Pointing::direction 
                   default: false

       convert_ephem2geo -- if True, convert any attached ephemerides to the GEO reference frame

       polyephem_tabtimestep -- Timestep (days) for the tabulation of polynomial ephemerides. A value <= 0 disables tabulation.
                   Presently, VLA data can contain polynomial ephemerides. ALMA data uses tabulated values.
                   default: 0.

       use_durations -- if True, use any actualDurations values to fill the EXPOSURE column, 
                        if False or none available use the same value as the INTERVAL column.
                        default : False

       spws -- used to select data based on the filled SPECTRAL_WINDOW_ID. spws can be either a string, a single
              integer, a list of strings, or a list of individual integers. The argument is parsed here into a list
              of single integers which are then passed on to the sdm tool where they are converted into equivalent
              spectralWindowId tag values and used as part of the data selection to determine which Main table rows 
              are filled. All of the spectral windows associated with each Main table row that is filled are filled
              (which may include spws that were not explicitly selected). A empty value selects all spectral windows.
              A value of -1 or "-1" selects all spectral windows. Strings first parsed to individual spectral windows
              by splitting on commas and recognizing ranges and < and > symbols. The value of the an invidual string
              (after splitting by ",") may include a "~" to indicate range. "2~6" is all spectral windows in the range
              of 2 through 6, inclusive. "~5" is all spectral windows from 0 through 5, inclusive and "5~" is all
              spectral windows from 5 through the maximum that will be filled for the ASDM to be filled. Apart from
              the "~" all other characters must be digits and are evaluated as integers.

        """

    # Python script
    
    casalog.origin('importasdm')

    # fill in empty vis parameter
    if vis is None or type(vis) is str and len(vis) == 0:
        vis = asdm+".ms"

    # make local sdm tool - CASA6 only, CASA5 uses asdm2MS executable
    sdmlocal = sdm(asdm)

    # make agentflagger tool local
    aflocal = agentflagger()

    # make table tool local
    tblocal = table()

    viso = ''
    visoc = ''  # for the wvr corrected version, if needed
    if len(vis) > 0:
        viso = vis
        tmps = vis.rstrip('.ms')
        if tmps == vis:
            visoc = vis + '-wvr-corrected'
        else:
            visoc = tmps + '-wvr-corrected.ms'
    else:
        viso = asdm.rstrip("/") + '.ms'
        visoc = asdm.rstrip("/") + '-wvr-corrected.ms'
        vis = asdm.rstrip("/")

    # Compression
    if compression:
               # viso = viso + '.compressed'
        viso = viso.rstrip('.ms') + '.compressed.ms'
        visoc = visoc.rstrip('.ms') + '.compressed.ms'

    vistoproc = [] # the output MSs to post-process
    if wvr_corrected_data == 'no' or wvr_corrected_data == 'both':
        vistoproc.append(viso)
    if (wvr_corrected_data == 'yes' or wvr_corrected_data == 'both'):
        vistoproc.append(visoc)

    for ff in vistoproc:
        if not overwrite and os.path.exists(ff):
            raise Exception('You have specified an existing MS and have indicated you do not wish to overwrite it: %s'%ff)

    # If viso+".flagversions" then process differently depending on the value of overwrite..
    #
    if flagbackup:
        for myviso in vistoproc:
            dotFlagversion = myviso + '.flagversions'
            if os.path.exists(dotFlagversion):
                if overwrite:
                    casalog.post("Found '" + dotFlagversion
                                 + "' . It'll be deleted before running the filler."
                                 )
                    os.system('rm -rf %s' % dotFlagversion)
                else:
                    casalog.post("Found '%s' but can't overwrite it." % dotFlagversion)
                    raise Exception("Found '%s' but can't overwrite it." % dotFlagversion)

    # Make outfile always a list
    if isinstance(outfile, str):
        if outfile == '':
            outfile = []
        else:
            noutfile = [outfile]
            outfile = noutfile

    if savecmds:
        if len(outfile) == 0:
            # Create default names for the online flags
            for myviso in vistoproc:
                outfile.append(myviso.replace('.ms','_cmd.txt'))
        elif len(outfile) != len(vistoproc):
            casalog.post('List of outfile names does not match list of MSs','WARN')
            casalog.post('Will save online flags to temporary filenames', 'WARN')
            outfile = []
            for myviso in vistoproc:
                online_file = myviso.replace('.ms','_TEMP_cmd.txt')
                outfile.append(online_file)

        if not overwrite:
            for of in outfile:
                if os.path.exists(of):
                    raise RuntimeError("Cannot overwrite online flags file '%s'; overwrite is set to False."% of)


    if (polyephem_tabtimestep!=None) and (type(polyephem_tabtimestep)==int or type(polyephem_tabtimestep)==float):
        if polyephem_tabtimestep>0:
            casalog.post('Will tabulate all attached polynomial ephemerides with a time step of '
                         +str(polyephem_tabtimestep)+' days.')
            if polyephem_tabtimestep>1.:
                casalog.post('A tabulation timestep of <= 1 days is recommended.', 'WARN')
            # one more addition to the asdm2MS execution string


    spwids = []
    try:
        spwids = _parse_spws(spws)
    except Exception as instance:
        raise RuntimeError(f'There was a problem parsing the spws value : {instance}')

    try:
        exitcode = sdmlocal.toms( vis, createmms, separationaxis, numsubms, corr_mode, srt, time_sampling,
                                    ocorr_mode, compression, lazy, asis, wvr_corrected_data, scans,
                                    ignore_time, process_syspower, process_caldevice, process_pointing,
                                    process_flags, tbuff, applyflags, savecmds, outfile, flagbackup,
                                    verbose, overwrite, bdfflags,
                                    with_pointing_correction, convert_ephem2geo,
                                    polyephem_tabtimestep, use_durations, spwids )

        if exitcode != True:
            casalog.post("initial creation of the measurement set failed", 'SEVERE')
            raise Exception('ASDM conversion error. Please check if it is a valid ASDM and that data/alma/asdm is up to date.')
    except Exception as instance:
        # I think an exception is more likely than a non-zero error code and will often involve a partial fill into the MS
        casalog.post("initial creation of the measurementset failed", 'SEVERE')
        casalog.post("Note: if an MS exists then additional steps usually done after that initial (partial) fill were not completed", 'SEVERE')
        casalog.post("The MS should only be used for looking into why the fill failed, it should not be used for any additional processing", 'SEVERE')
        raise Exception('ASDM conversion error. Check the logs for additional details.') from instance

    # if the produces MS is empty, log that and do not continue as there's nothing more to do here
    # check the first element in vistoproc that exists
    for vischeck in vistoproc:
        if os.path.exists(vischeck):
            try:
                checktab = table()
                checktab.open(vischeck)
                nrows = checktab.nrows()
                checktab.close()
                if nrows == 0:
                    casalog.post("The data selection criteria resulted in an empty filled MS", 'WARN')
                    return
                break
            except Exception as instance:
                # this is unexpected
                casalog.post("the created MS exists but could not be opened, this is unexpected and SEVERE", 'SEVERE')
                raise Exception('ASDM conversion error. Checkthe logs for additional details.') from instance

    

    #
    # Possibly remove the name of the measurement set expected to contain the corrected data from the list of of produced measurement
    # sets if it appears the filler did not find any corrected data.
    #
    if not os.path.exists(visoc):
        vistoproc = [myviso for myviso in vistoproc if myviso != visoc]

    if convert_ephem2geo:
        for myviso in vistoproc:
            ce.convert2geo(myviso, '*') # convert any attached ephemerides to GEO

    for myviso in vistoproc:
        theephemfields = ce.findattachedephemfields(myviso,field='*')
        if len(theephemfields)>0:
            # until asdm2MS or sdm.toms  does this internally: recalc the UVW coordinates for ephem fields
            imt = imager()
            imt.open(myviso, usescratch=False)
            imt.calcuvw(theephemfields, refcode='J2000', reuse=False)
            imt.close()

        if len(theephemfields)>0:
            # also set the direction column in the SOURCE table
            tblocal.open(myviso+'/FIELD', nomodify=False)
            sourceids = tblocal.getcol('SOURCE_ID')
            ftimes = tblocal.getcol('TIME')
            ftimekw = tblocal.getcolkeywords('TIME')
            tmpa = tblocal.getcol('PHASE_DIR')
            origphasedir = tmpa

            affectedsids = []
            thesamplefields = []
            for fld in theephemfields: # determine all source ids used by the ephem fields
                if not (sourceids[fld] in affectedsids): # this source id wasn't handled yet
                    affectedsids.append(sourceids[fld])
                    thesamplefields.append(fld)
                    # need to temporarily change the offset (not all mosaics have an element at (0,0))
                    tmpa[0][0][fld]=0.
                    tmpa[1][0][fld]=0.
                #endif
            #endfor
            tblocal.putcol('PHASE_DIR', tmpa)
            tblocal.close()

            tblocal.open(myviso+'/SOURCE')
            sourceposref = tblocal.getcolkeywords('DIRECTION')['MEASINFO']['Ref']
            tblocal.close()

            directions = []
            melocal = measures()
            msmdlocal = msmetadata()
            msmdlocal.open(myviso)

            for fld in thesamplefields:
                thedirmeas = msmdlocal.phasecenter(fld)
                if thedirmeas['refer']!=sourceposref:
                    casalog.post('Ephemeris is in '+thedirmeas['refer']+' instead of '+sourceposref
                                 +' frame.\nEntry in SOURCE table will be converted to '+sourceposref, 'WARN')
                    melocal.doframe(thedirmeas)
                    thedirmeas = melocal.measure(thedirmeas, sourceposref)

                directions.append([thedirmeas['m0']['value'], thedirmeas['m1']['value']])
                thetime = melocal.epoch(v0=str(ftimes[fld])+'s', rf=ftimekw['MEASINFO']['Ref'])
                casalog.post("Will set SOURCE direction for SOURCE_ID "+str(sourceids[fld])
                             +" to ephemeris phase center for time "+str(thetime['m0']['value'])+" "+thetime['m0']['unit']+" "+thetime['refer'])
            #endfor
            msmdlocal.close()

            # restore original PHASE_DIR
            tblocal.open(myviso+'/FIELD', nomodify=False)
            tblocal.putcol('PHASE_DIR', origphasedir)
            tblocal.close()

            # write source directions
            tblocal.open(myviso+'/SOURCE', nomodify=False)
            ssourceids = tblocal.getcol('SOURCE_ID')
            sdirs = tblocal.getcol('DIRECTION')
            for row in range(0,len(ssourceids)):
                for i in range(0,len(affectedsids)):
                    if ssourceids[row]==affectedsids[i]:
                        sdirs[0][row] = directions[i][0]
                        sdirs[1][row] = directions[i][1]
                        break
                #endfor
            #endfor
            tblocal.putcol('DIRECTION', sdirs) # write back corrected directions
            tblocal.close()

        #end if
    #end for

    ##############################################################################################3
    # CAS-7369 - Create an output Multi-MS (MMS)
    if createmms:
        fpars = { }
        # Get the default parameters of partition
        import inspect
        from casatasks import partition as pt
        for k,v in inspect.signature(pt).parameters.items( ):
            fpars[k] = v.default

        # Call the cluster for each MS
        for myviso in vistoproc:
            casalog.origin('importasdm')

            # Move original MS to tempdir
            tempname = myviso+'.temp.ms'
            outputmms = myviso
            shutil.move(myviso, tempname)

            # Get the proper column
            datacolumn = 'DATA'
            dcols = ['DATA', 'FLOAT_DATA']
            _tb.open(tempname)
            for dc in dcols:
                if dc in _tb.colnames( ):
                    datacolumn = dc
                    break
            _tb.close( )

            fpars['datacolumn'] = datacolumn

            casalog.post('Will create a Multi-MS for: '+myviso)

            fpars['vis'] =  tempname
            fpars['flagbackup'] =  False
            fpars['outputvis'] = outputmms
            fpars['separationaxis'] = separationaxis
            fpars['numsubms'] = numsubms

            # Run partition only at the MPIServers
            pdh = ParallelDataHelper('partition', fpars)

            # Get a cluster
            pdh.setupCluster(thistask='partition')
            try:
                pdh.go()

                # Remove original MS
                shutil.rmtree(tempname)

            except Exception as instance:
                # Restore MS in case of error in MMS creation
                shutil.move(tempname, myviso)
                raise

        casalog.origin('importasdm')

    # Create a .flagversions for the MS or MMS
    if flagbackup:
        for myviso in vistoproc:
            if os.path.exists(myviso):
                aflocal.open(myviso)
                aflocal.saveflagversion('Original',
                        comment='Original flags at import into CASA',
                        merge='save')
                aflocal.done()

    # Importasdm Flag Parsing
    if os.access(asdm + '/Flag.xml', os.F_OK):
        # Find Flag.xml
        casalog.post('Found Flag.xml in SDM')

        # Find Antenna.xml
        if os.access(asdm + '/Antenna.xml', os.F_OK):
            casalog.post('Found Antenna.xml in SDM')

        else:
            raise Exception('Failed to find Antenna.xml in SDM')

        # Find SpectralWindow.xml
        if os.access(asdm + '/SpectralWindow.xml', os.F_OK):
            casalog.post('Found SpectralWindow.xml in SDM')

        else:
            raise Exception('Failed to find SpectralWindow.xml in SDM')

        #
        # Parse Flag.xml into flag dictionary
        #
        if process_flags:
            flagcmds = fh.parseXML(asdm, float(tbuff))
            onlinekeys = flagcmds.keys()
            nflags = onlinekeys.__len__()

            # Apply flags to the MS
            if nflags > 0:
                idx = 0
                for myviso in vistoproc:
                    if applyflags:
                        # Open the MS and attach it to the tool
                        aflocal.open(myviso)
                        # Select the data
                        aflocal.selectdata()
                        # Setup the agent's parameters
                        fh.parseAgents(aflocal, flagcmds, [], True, True, '')
                        # Initialize the agents
                        aflocal.init()
                        # Run the tool
                        aflocal.run(True, True)
                        casalog.post('Applied %s flag commands to %s'%(nflags,myviso))
                        # Destroy the tool and de-attach the MS
                        aflocal.done()
                        # Save to FLAG_CMD table. APPLIED is set to True.
                        fh.writeFlagCommands(myviso, flagcmds, True, '', '', True)
                    else:
                        casalog.post('Will not apply flags to %s (apply_flags=False), use flagcmd to apply'%myviso)

                        # Write to FLAG_CMD, APPLIED is set to False
                        fh.writeFlagCommands(myviso, flagcmds, False, '', '', True)

                    # Save the flag cmds to an ASCII file
                    if savecmds:
                        # Save to standard filename
                        fh.writeFlagCommands(myviso, flagcmds, False, '', outfile[idx], False)
                        casalog.post('Saved %s flag commands to %s'%(nflags,outfile[idx]))
                        idx += 1

            else:
                casalog.post('There are no flag commands to process')

    else:
        casalog.post('There is no Flag.xml in ASDM', 'WARN')


    # CAS-7369. HISTORY should be written after createmms is tested
    #
    # Populate the HISTORY table of the MS with information about the context in which it's been created
    #
    try:
        mslocal = ms()
        param_names = importasdm.__code__.co_varnames[:importasdm.__code__.co_argcount]
        vars = locals( )
        param_vals = [vars[p] for p in param_names]

        for myviso in vistoproc:
            write_history(mslocal, myviso, 'importasdm', param_names, param_vals, casalog)

    except Exception as instance:
        casalog.post("*** Error \'%s\' updating HISTORY" % (instance),'WARN')
    finally:
        if mslocal:
            mslocal = None
