import re
import numpy

from casatasks.private.casa_transition import is_CASA6
if is_CASA6:
    from casatasks import casalog
    from casatools import quanta, ms, table, mstransformer
    from .mstools import write_history
    from .parallel.parallel_data_helper import ParallelDataHelper
    from .update_spw import update_spwchan
    from . import sdutil

    qa = quanta()  # to make compatible CASA6 / CASA5

else:
    from taskinit import mttool as mstransformer
    from taskinit import mstool as ms
    from taskinit import tbtool as table
    from taskinit import qatool as quanta
    from mstools import write_history
    from parallel.parallel_data_helper import ParallelDataHelper


def sdatmcor(
        infile,
        datacolumn,   
        outfile,      # moved from #
        field,
        spw,
        scan,
        antenna,
        correlation,  # NEW #
        timerange,    # moved from #
        intent,       # NEW #
        observation,  # NEW #
        feed,         # NEW #
        msselect,     # NEW # 
        outputspw,
        dtem_dh,
        h0,
        atmtype,
        atmdetail,
        altitude,
        temperature,
        pressure,
        humidty,
        PWV,
        dp,
        dpm,
        layerboundaries, 
        layertemperature ):

    # TENTATIVE (to stop warning)
    print( 'infile=',infile )
    print( 'datacolumn=', datacolumn )
    print( 'outfile=', outfile )
    print( 'field=', field )
    print( 'spw=', spw )
    print( 'scan=', scan )
    print( 'antenna=', antenna )
    print( '[N] correlation=', correlation )
    print( 'timerange=', timerange )
    print( '[N] intent=', intent )
    print( '[N] observation=', observation )
    print( '[N] feed=', feed )
    print( '[N] msselect=', msselect )

    print( '[A] outputspw=', outputspw )
    print( '[A] dtem_dh =', dtem_dh )
    print( '[A] h0 =', h0 )
    print( '[A] atmtype =', atmtype )
    print( '[A] atmdetail =', atmdetail )
    print( '[A] altitude =', altitude )
    print( '[A] temperature =', temperature )
    print( '[A] pressure =', pressure )
    print( '[A] humidty =', humidty )
    print( '[A] PWV =', PWV )
    print( '[A] dp =', dp )
    print( '[A] dpmi =', dpm )
    print( '[A] layerboundaries (doubleArray)  =', layerboundaries )
    print( '[A] layertemperature (doubleArray) =', layertemperature )

    print( "************************************************" )
    print( "**** Task SDATMCOR main body is to be here. ****" )
    print( "************************************************" )

    return True

def add_history(
        casalog,
        infile,
        datacolumn,
        field,
        spw,
        timerange,
        scan,
        timebin,
        timespan,
        antenna,
        correlation,   ## ADDED ##
        intent,        ## ADDED ##
        observation,   ## ADDED ## 
#        feed,          ## ADDED ##
#        msselect,      ## ADDED ## 
        outfile):

    """ partly revised for CASA6 """
    mslocal = ms()
    # Write history to output MS, not the input ms.
    try:
        code_object = sdatmcor.__code__                             # CASA6
        # CASA6
        param_names = code_object.co_varnames[:code_object.co_argcount]
        local_vals = locals()                                            # CASA6
        param_vals = [local_vals.get(p, None)
                      for p in param_names]      # CASA6
        write_history(mslocal, outfile, 'sdatmcor', param_names,
                      param_vals, casalog)

    except Exception as instance:
        casalog.post("*** Error \'%s\' updating HISTORY" % (instance),
                     'WARN')
        return False

    mslocal = None

    return True
# END
