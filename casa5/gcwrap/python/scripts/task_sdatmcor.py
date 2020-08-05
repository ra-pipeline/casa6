import re
import numpy

# from Script
import os
import pylab as pl

from casatasks.private.casa_transition import is_CASA6
if is_CASA6:
    from casatasks import casalog
    from casatools import quanta, ms, table, msmetadata
    from .mstools import write_history
    from .parallel.parallel_data_helper import ParallelDataHelper
    from .update_spw import update_spwchan
    from . import sdutil

    # CAS-13088
    from casatools import atmosphere

    msmd = msmetadata( )
    tb = table() 
    qa = quanta()
    at=atmosphere()

else:
    import sdutil
    from taskinit import mttool, mstool, tbtool, casalog, qa
    from mstools import write_history
    from parallel.parallel_data_helper import ParallelDataHelper
    from update_spw import update_spwchan

    # CAS-13088
    from taskinit import msmdtool as msmetadata
    from casac import casac

    msmd = msmetadata()
    tb = tbtool()
    at = casac.atmosphere()

def sdatmcor(
        infile,
        datacolumn,
        outfile,
        field,
        spw,
        scan,
        antenna,
        correlation,
        timerange,   
        intent,  
        observation,
        feed,        
        msselect, 
        outputspw,
        dtem_dh,
        h0,
        atmtype,
        atmdetail,
        altitude,
        temperature,
        pressure,
        humidity,
        PWV,
        dp,
        dpm,
        layerboundaries,
        layertemperature,
        debug  ):
    print( "****************************************************" )
    print( " SDATMCOR::  based Script =  'atmcor_20200602.py'      " )
    print( "****************************************************" )

    print( "== specified args. ===")
    print( 'infile      =',infile )
    print( 'datacolumn  =', datacolumn )
    print( 'outfile     =', outfile )
    print( 'field       =', field )
    print( 'spw         =', spw )
    print( 'scan        =', scan )
    print( 'antenna     =', antenna )
    print( 'correlation =', correlation )
    print( 'timerange   =', timerange )
    print( 'intent      =', intent )
    print( 'observation =', observation )
    print( 'feed        =', feed )
    print( 'msselect    =', msselect )
    print( 'outputspw   =', outputspw )
    print( 'dtem_dh     =', dtem_dh )
    print( 'h0          =', h0 )
    print( 'atmtype     =', atmtype )
    print( 'atmdetail   =', atmdetail )

    print( 'altitude    =', altitude )
    print( 'temperature =', temperature )
    print( 'pressure    =', pressure )
    print( 'humidity    =', humidity )
    print( 'PWV         =', PWV )
    print( 'dp          =', dp )
    print( 'dpm         =', dpm )
    print( 'layerboundaries (doubleArray)  =', layerboundaries )
    print( 'layertemperature (doubleArray) =', layertemperature )

#
# File Handling
#
    # infile     
    infile_without_ext = os.path.splitext(os.path.basename(infile))[0]
    infile_ext         = os.path.splitext(os.path.basename(infile))[1]
    infile = [infile_without_ext,infile_ext]
    print( "mod infile =", infile)
    # outfile     
    outfile_without_ext = os.path.splitext(os.path.basename(outfile))[0]
    outfile_ext         = os.path.splitext(os.path.basename(outfile))[1]
    outfile = [outfile_without_ext,outfile_ext]
    print( "mod outfile=", outfile)

#
# Unit Conversion
#
    dtem_dh     = form_value_unit( dtem_dh, ['K/km'])
    h0          = form_value_unit( h0, ['km'])

    altitude    = form_value_unit( altitude, ['m'])
    temperature = form_value_unit( temperature, ['K'])
    pressure    = form_value_unit( pressure, ['mbar','hPa'])
    humidity    = form_value_unit( humidity, ['%'])
    PWV         = form_value_unit( PWV, ['mm'])
    dp          = form_value_unit( dp,  ['mbar','hPa']) # Note: No Unit is requested. asssuming simply a float num ? #
    dpm         = dpm   

#
# Ceall calc Function
#
    return calc_sdatmcor(
        infile, datacolumn, outfile,
        field, spw, scan, antenna, correlation, timerange, intent, observation, feed, msselect,
        outputspw,
        dtem_dh, h0, atmtype,
        atmdetail,
        altitude, temperature, pressure, humidity, PWV, dp, dpm,
        layerboundaries,
        layertemperature, 
        debug )

#
# Subroutines 
#
def form_value_unit( data, base_unit):

    if data == '': 
        msg = "INFO::No parameter. use Default."
        print(msg)
        return '' ## in future, at where DEFAULT should be given ? ## 

    ext_unit= qa.getunit(data)
    if ext_unit in base_unit:
        return qa.getvalue(data)[0]
    elif ext_unit == '':
        msg = "INFO::No unit specified. Using '%s'" % base_unit
        print(msg)
        casalog.post(msg)
        return data
    else:  
        msg = "FATAL:: Unexpected Unit ('%s'). Aborted." % ext_unit
        print(msg)
        casalog.post(msg)
        raise Exception

def set_float_param(in_arg, def_para):
        if in_arg !='':
            return float(in_arg)
        else:
            return  def_para

def set_int_param(in_arg, def_para):
        if in_arg !='':
            return int(in_arg)
        else:
            return  def_para

def set_any_param(in_arg, def_para):
        if in_arg !='':
            return in_arg
        else:
            return def_para

def set_floatquantity_param(in_arg, def_para, unit):
        if in_arg !='':
            return  qa.quantity(float(in_arg), unit)
        else:
            return  def_para


#
# Sum Method (Replaced to C++ in future)
#
def calc_sdatmcor(
        p_infile,
        p_datacolumn,
        p_outfile,     
        p_field,
        p_spw,
        p_scan,
        p_antenna,
        p_correlation,  
        p_timerange,   
        p_intent,      
        p_observation, 
        p_feed,        
        p_msselect,    
        a_outputspw,
        a_dtem_dh,
        a_h0,
        a_atmtype,
        a_atmdetail,
        a_altitude,
        a_temperature,
        a_pressure,
        a_humidity,
        a_PWV,
        a_dp,
        a_dpm,
        a_layerboundaries,
        a_layertemperature,
        debug ):

    print( "*****************************" )
    print( "**   calc_sdatmcor::       **" )
    print( "*****************************" )
    print( 'infile      =', p_infile )
    print( 'datacolumn  =', p_datacolumn )
    print( 'outfile     =', p_outfile )
    print( 'field       =', p_field )
    print( 'spw         =', p_spw )
    print( 'scan        =', p_scan )
    print( 'antenna     =', p_antenna )
    print( 'correlation =', p_correlation )
    print( 'timerange   =', p_timerange )
    print( 'intent      =', p_intent )
    print( 'observation =', p_observation )
    print( 'feed        =', p_feed )
    print( 'msselect    =', p_msselect )
    print( 'outputspw   =', a_outputspw )
    print( 'dtem_dh     =', a_dtem_dh )
    print( 'h0          =', a_h0 )
    print( 'atmtype     =', a_atmtype )
    print( 'atmdetail   =', a_atmdetail )

    print( 'altitude    =', a_altitude )
    print( 'temperature =', a_temperature )
    print( 'pressure    =', a_pressure )
    print( 'humidity    =', a_humidity )
    print( 'PWV         =', a_PWV )
    print( 'dp          =', a_dp )
    print( 'dpm         =', a_dpm )
    # reserved #
    print( 'layerboundaries   =', a_layerboundaries )
    print( 'layertemperature  =', a_layertemperature )

    print( 'debug       =', debug )
    print( "*****************************" )

    # debug flags  #
    # debugOption =['skipCorrection', 'skipTaskExec','doShowTime' ]
    skipTaskExec   = False  # skip execution in do_sdatmcor() until official test code is ready
    skipCorrection = False  # skip Correction procedure in the script, to save time.
    doShowTime     = False

    if( 'skipTaskExec' in debug ):
        skipTaskExec = True

    if( 'skipCorrection' in debug ):
        skipCorrection = True

    if( 'doShowTime' in debug ):
        doShowTime = True

    #--------------------------------------
    #   Inside Constant for ATM (from Org)
    #-------------------------------------
    atmtype = 2       ### atmType parameter for at (1: tropical, 2: mid lat summer, 3: mid lat winter, etc)
    maxalt = 120      ### maxAltitude parameter for at (km)
    lapserate = -5.6  ### dTem_dh parameter for at (lapse rate; K/km)
    scaleht = 2.0     ### h0 parameter for at (water scale height; km)

    dosmooth = False  ### convolve dTa* spectra with [0.25, 0.5, 0.25] to mimic Hanning spectral response;
                      ### set to True if spectral averaging was not employed for the spw
    dp = 10.0   ### initATMProfile DEFAULT ###
    dpm = 1.2   ### initATMProfile DEFAULT ###

    # subparameter
    atmdetail = False

    # other constant 
    antenna = 1
    altitude = 5703

    #---------------------------
    #  Data Selection
    #    (Action  TBD ) 
    #---------------------------
    # field #
    # spw #
    # scan #

    # antenna #
    antenna = set_int_param(p_antenna, antenna)

    # correlation #
    # timerange #
    # intent #
    # observation #
    # feed #
    # msselect #

    #---------------------------
    #  ATM related parameters 
    #---------------------------
    # outputspw #
    #   => see inside #

    # atmtype #
    atmtype = set_int_param(a_atmtype, atmtype)

    # atmdetail #
    atmdetail = set_any_param(a_atmtype, atmdetail)

    #-------------------------------------
    #  Sub Parameter Section
    #-------------------------------------

    #   - altitude
    #   - temperature
    #   - pressure
    #   - humidity
    #   - PWV
    #   - dp
    #   - dpm 
    #   - layerboundaries
    #   - layertemperature

    #xxxxxxxxxxxx
    # TENTATIVE
    #  - skip task execution while UnitTest is incomplete.
    #xxxxxxxxxxxx
    if(skipTaskExec is True):
        print( '-------  Task Execution is skipped.' )
        return True

    #----------------------------
    #  File name section
    #----------------------------
    
    # infile #
    ebuid = p_infile[0]  ### CAS-13088 TENTATIVE The Arg must have a filename WITHOUT extension### 
    ebext = p_infile[1] ### CAS-13088 TENTATIVE , given Extension  ###
    if(ebext == '' ):
        ebext = '.ms'

    # default file format (original style) #
    rawms = '%s%s' % (ebuid,ebext) 
    calms = '%s%s' % (ebuid,ebext)            ### name of MS in which (standard-)calibrated spectra are stored
    corms = '%s.ms.atm%d' % (ebuid, atmtype)  ### name of MS in which corrected spectra are to be written

    # datacolumn (XML fills default) ,to UPPER CASE #
    datacolumn = p_datacolumn.upper()

    # outfile (4-Aug, working) ##
    outfile = p_outfile[0] 
    outext  = p_outfile[1]
    if outfile == '':
        corms = '%s.ms.atm%d' % (ebuid, atmtype)   # use same mane as infile
    elif outext == '' :
        corms = '%s.ms.atm%d' % (outfile, atmtype)   # use same mane as infile +'.ms'
    else:
        corms = '%s%s.atm%d' % (outfile, outext,atmtype) # use specified outfile name.ext + atm.n 
    # check #
    print ( "- default MS file (rawms) = ", rawms )
    print ( "- default MS file (calms) = ", calms )
    print ( "- default MS file (corms) = ", corms )

    '''
    ebuid = infile  ### CAS-13088 TENTATIVE The Arg must have a filename WITHOUT extension### 
    datacolumn = 'CORRECTED_DATA'

    spwid = 19        ### ID of SPW to be corrected

    iant = 1          ### antenna ID to get pointing direction (antenna having mount issues should be avoided)

    dosmooth = False  ### convolve dTa* spectra with [0.25, 0.5, 0.25] to mimic Hanning spectral response;
                      ### set to True if spectral averaging was not employed for the spw

    atmtype = 2       ### atmType parameter for at (1: tropical, 2: mid lat summer, 3: mid lat winter, etc)
    maxalt = 120      ### maxAltitude parameter for at (km)
    lapserate = -5.6  ### dTem_dh parameter for at (lapse rate; K/km)
    scaleht = 2.0     ### h0 parameter for at (water scale height; km)

    rawms = '%s.ms' :% ebuid
    calms = '%s.ms' % ebuid                   ### name of MS in which (standard-)calibrated spectra are stored
    corms = '%s.ms.atm%d' % (ebuid, atmtype)  ### name of MS in which corrected spectra are to be written
    '''

    #----------
    # Clean
    #----------
    os.system('rm -rf %s' % corms)
    os.system('cp -r %s %s' % (calms, corms))

    # normalized spectral response for Hanning window, FWHM=10
    hanning = [  -0.00098041, -0.00202866, -0.00265951, -0.00222265,
     0.00000000,  0.00465696,  0.01217214,  0.02260546,  0.03556241,
     0.05017949,  0.06519771,  0.07911911,  0.09042184,  0.09779662,
     0.10035898,  0.09779662,  0.09042184,  0.07911911,  0.06519771,
     0.05017949,  0.03556241,  0.02260546,  0.01217214,  0.00465696,
     0.00000000, -0.00222265, -0.00265951, -0.00202866, -0.00098041]

    ################################################################
    ### Get metadata
    ################################################################
    chanfreqs = {}

    print("- msmd.open(rawms)",rawms)

    msmd.open(rawms)
    tmonsource = msmd.timesforintent('OBSERVE_TARGET#ON_SOURCE')
    tmoffsource = msmd.timesforintent('OBSERVE_TARGET#OFF_SOURCE')
    fdmspws = msmd.fdmspws()
    tdmspws = msmd.tdmspws()
    intentspws = msmd.spwsforintent('OBSERVE_TARGET#ON_SOURCE')
    spws = list(set(intentspws) & (set(fdmspws) | set(tdmspws)))
    spwnames = msmd.namesforspws(spws)

    print("- for spwid in spws: set chanfreqs[spwid]")

    for spwid in spws:
        chanfreqs[spwid] = msmd.chanfreqs(spw=spwid)
    msmd.close()

    bnd = (pl.diff(tmoffsource)>1)
    w1 = pl.append([True], bnd)
    w2 = pl.append(bnd, [True])
    tmoffsource = (tmoffsource[w1]+tmoffsource[w2])/2.  ### midpoint of OFF subscan

    ddis = {}

    print( "- opening MS." )

    msmd.open(calms)
    for spwid in spws:
        ddis[spwid] = msmd.datadescids(spw=spwid)[0]
    msmd.close()

    nchanperbb = [0, 0, 0, 0]
    bbprs = {}

    for i, spwid in enumerate(spws):
        bbp = int(spwnames[i].split('#')[2][3])-1
        bbprs[spwid] = bbp
        nchanperbb[bbp] += len(chanfreqs[spwid])

    print( "- opening POINTING.")

    tb.open(os.path.join(rawms, 'POINTING'))

    #+
    # Data Query (on Pointing Table) 
    #-
    querytext= 'ANTENNA_ID==%s' % antenna
    subtb = tb.query(querytext)  # ARG modified #

    tmpointing = subtb.getcol('TIME')
    elev = subtb.getcol('DIRECTION').squeeze()[1]
    subtb.close()
    tb.close()
 
    ################################################################
    ### Get atmospheric parameters for ATM
    ################################################################
    tb.open(os.path.join(rawms, 'ASDM_CALWVR'))
    pwv = tb.query('%.3f<=startValidTime && startValidTime<=%.3f' % (tmonsource.min(), tmonsource.max())).getcol('water')
    tb.close()
    pwv = pl.median(pwv)

    tb.open(os.path.join(rawms, 'ASDM_CALATMOSPHERE'))
    subtb = tb.query('%.3f<=startValidTime && startValidTime<=%.3f' % (tmonsource.min(), tmonsource.max()))

    tground = pl.median(subtb.getcol('groundTemperature'))
    pground = pl.median(subtb.getcol('groundPressure'))
    hground = pl.median(subtb.getcol('groundRelHumidity'))

    subtb.close()
    tb.close()

    print( 'median PWV = %fm, T = %fK, P = %fPa, H = %f%%' % (pwv, tground, pground, hground) )

    ##############
    # prepare SPW
    ##############

    # set processing SPW, (not output_SPW)  # 
    if ( p_spw == ''  ):
        None                      # use calculated 'spws' above
    else:
        spws_list = p_spw.split(',')      # convert to List #
        spws = [int(s) for s in spws_list]  # convert to list[int]
    
    print( '- start processing %s ...' % ebuid )
    print( ' - spws ', spws, ' are used.' )

    # set Output SPW    
    if ( a_outputspw == ''  ):
        outspws = spws                    # use calculated 'spws' above
    else:
        outspws_list = a_outputspw.split(',')     # convert to List #
        outspws = [int(s) for s in outspws_list]  # convert to list[int]
    print( outspws )    # This is the expected outputspw 
 
    ################################################################
    ### Looping over spws
    ################################################################

    tb.open(corms, nomodify=False)
    for spwid in spws:

        print( 'Processing spw %d ...' % spwid )

        istdm = False
        nchan = len(chanfreqs[spwid])
#       fcenter = (chanfreqs[spwid][nchan/2-1]+chanfreqs[spwid][nchan/2])/2.             ## PY2
        fcenter = (chanfreqs[spwid][int(nchan/2)-1]+chanfreqs[spwid][int(nchan/2)])/2.   ## PY3
        chansep = (chanfreqs[spwid][-1]-chanfreqs[spwid][0])/(nchan-1)

        if nchanperbb[bbprs[spwid]] in [128, 256]:

            print ('Spw %d seems to be TDM-like. More accurate Hanning smoothing is applied.  istdm=True' % spwid )

            # ATM model is calculated for finer spectral resolution (5x original),
            # convolved with Hanning spectral response with FWHM=10,
            # then resampled to the original channel freqs

            istdm = True
            nchan *= 5
            chansep /= 5.
            chanfreqs_high = chanfreqs[spwid][0] + chansep * pl.arange(nchan)
#           fcenter = (chanfreqs_high[nchan/2-1]+chanfreqs_high[nchan/2])/2.              ## PY"
            fcenter = (chanfreqs_high[int(nchan/2)-1]+chanfreqs_high[int(nchan/2)])/2.    ## PY3

        ################################################################
        ### Set parameters for ATM and obtain zenith opacity
        ### caveat: median values are used for calibrating the entire execution
        ################################################################

        print( "- Set parameters for ATM and obtain zenith opacity" )

        # set tunable params with Unit #
        t_humidity = hground
        t_pwv      = pwv
        t_atmtype  = atmtype

        # Default [ const var. to Quantity ]
        t_temperature = qa.quantity(tground, 'K')
        t_altitude    = qa.quantity(altitude, 'm')       ### this number seems Task constant at the moment. ##
        t_pressure    = qa.quantity(pground, 'Pa')
        t_maxAltitude = qa.quantity(maxalt, 'km')
        t_h0          = qa.quantity(scaleht, 'km')
        t_dtem_dh     = qa.quantity(lapserate, 'K/km')

        t_pwv         = qa.quantity(pwv, 'm')

        t_dp = qa.quantity(dp, 'mbar')  # type=quantity
        t_dpm = dpm                        # type=scolar

        #
        # Change value, if spoecified (t_xxx must be set.)
        #

        t_temperature = set_floatquantity_param(a_temperature, t_temperature, 'K')
        t_altitude    = set_floatquantity_param(a_altitude, t_altitude, 'm')
        t_pressure    = set_floatquantity_param(a_pressure, t_pressure, 'Pa')
        t_h0          = set_floatquantity_param(a_h0, t_h0, 'km')
        t_dtem_dh     = set_floatquantity_param(a_dtem_dh, t_dtem_dh, 'K/km')
 
        t_humidity     = set_floatquantity_param(a_humidity, t_humidity, '%')
        t_pwv          = set_floatquantity_param(a_PWV, t_pwv, 'mm' )

        t_dp   = set_floatquantity_param(a_dp, t_dp, 'mbar' )
        t_dpm  = set_float_param(a_dpm, t_dpm)

        # print to confirm #
        print( " initATMProfile  Parameters (thease are the default at the moment.) " )
        print( " > humidity    =%s" % t_humidity)
        print( " > pwv         =%s" % t_pwv)
        print( " > atmType     =%s" % t_atmtype)

        print( " > temperature =%s" % t_temperature)
        print( " > altitude    =%s" % t_altitude)
        print( " > pressure    =%s" % t_pressure)
        print( " > maxAltitude =%s" % t_maxAltitude)
        print( " > h0          =%s" % t_h0)
        print( " > dTem_dh     =%s" % t_dtem_dh)
        print( " > temperature =%s" % t_temperature)

        #
        # Argument copy if specified
        #

        '''
            Planning to change p_arg to List var =[ available, value ,(unit) ] for example.

        '''

        # initATMProfile #
        at.initAtmProfile(
            humidity = t_humidity, 
            temperature = t_temperature, 
            altitude = t_altitude, 
            pressure = t_pressure, 
            atmType = atmtype, 
            maxAltitude = t_maxAltitude, 
            h0 = t_h0, 
            dTem_dh = t_dtem_dh)

        # Spectral Window #       
        at.initSpectralWindow(1, qa.quantity(fcenter, 'Hz'), 
            qa.quantity(nchan*chansep, 'Hz'), 
            qa.quantity(chansep, 'Hz'))

        # H2O ? #
        at.setUserWH2O(t_pwv )

        #---

        """
        # Original # 
        at.initAtmProfile(humidity=hground, temperature=qa.quantity(tground, 'K'), altitude=qa.quantity(5073, 'm'), pressure=qa.quantity(pground, 'Pa'), atmType=atmtype, maxAltitude=qa.quantity(maxalt, 'km'), h0=qa.quantity(scaleht, 'km'), dTem_dh=qa.quantity(lapserate, 'K/km'))
        at.initSpectralWindow(1, qa.quantity(fcenter, 'Hz'), qa.quantity(nchan*chansep, 'Hz'), qa.quantity(chansep, 'Hz'))
        at.setUserWH2O(qa.quantity(pwv, 'm'))
        """

        #+
        # Debug
        #-
        if(skipCorrection is True):
            print( '-------   Correction will be skipped.' )
            continue

        ################################################################
        ### Calculate and apply correction values
        ################################################################

        print( "- Calculate and apply correction values" )

        subtb = tb.query('DATA_DESC_ID in %s' % ddis[spwid])
        tmdata = subtb.getcol('TIME')
        data = subtb.getcol(datacolumn)
        npol = data.shape[0]

        if nchanperbb[bbprs[spwid]]*npol in [256, 8192]:
            print ('Spw %d in BB_%d (total Nchan within BB is %d, sp avg likely not applied).  dosmooth=True' % (spwid, bbprs[spwid]+1, nchanperbb[bbprs[spwid]]*npol) )
            dosmooth = True
        else:
            print ('Spw %d in BB_%d (total Nchan within BB is %d, sp avg likely applied).  dosmooth=False' % (spwid, bbprs[spwid]+1, nchanperbb[bbprs[spwid]]*npol) )
            dosmooth = False

        print( "- for loop" )

        cdata = data.copy()
        for i, t in enumerate(tmdata):

            # debug option for task. #
            if(doShowTime is True):
                print ( " i,t = ", i,t)

            dt = tmoffsource - t
            if (dt<0).sum()==0 or (dt>0).sum()==0:  ### any data before first OFF or after last OFF are disregarded
                continue

            dtoff0 = dt[dt<0].max()
            dtoff1 = dt[dt>0].min()
            eon, eoff0, eoff1 = pl.interp([t, t+dtoff0, t+dtoff1], tmpointing, elev)
            eoff = (dtoff1*eoff0 - dtoff0*eoff1)/(dtoff1-dtoff0)

            at.setAirMass(1/pl.cos(pl.pi/2.-eon))
            tskyon = at.getTrjSkySpec()[1]['value']

            at.setAirMass(1/pl.cos(pl.pi/2.-eoff))
            tskyoff = at.getTrjSkySpec()[1]['value']
            tau0 = at.getDryOpacitySpec()[1] + at.getWetOpacitySpec()[1]['value']
            tauoff = tau0/pl.cos(pl.pi/2.-eoff)

            dTa = (tskyon-tskyoff) * pl.exp(tauoff)
            if istdm:
                dTa = pl.convolve(dTa, hanning, 'same')
                dTa = pl.interp(chanfreqs[spwid], chanfreqs_high, dTa)
            elif dosmooth:
                dTa = pl.convolve(dTa, [0.25, 0.5, 0.25], 'same')

            for ipol in range(npol):
                cdata[ipol, :, i] -= dTa

        subtb.putcol(datacolumn, cdata)
        subtb.close()

    tb.close()

    # finish #
    print( "- terminating." )
    return True


"""
Revision History


"""
# END
