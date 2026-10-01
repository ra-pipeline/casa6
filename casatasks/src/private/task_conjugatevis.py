import os

from casatasks import casalog
from casatools import table as tbtool
from casatools import ms as mstool
from .mstools import write_history

def conjugatevis(vis,spwlist=[],outputvis="",overwrite=False):
    r"""
    Change the sign of the phases in all visibility columns

    Keyword arguments:
    vis -- Name of input visibility file
        default: none; example='3C273XC1.ms'
    spwlist -- Select spectral window
        default: [] all spws will be conjugated; example: spw=[1,2]
    outputvis -- name of output visibility file
        default: 'conjugated_'+vis; example= 'conjugated.ms'
    overwrite -- Overwrite the outputvis if it exists
        default=False; example: overwrite=True

    """

    #Python script

    _tb = tbtool()
        
    try:
        casalog.origin('conjugatevis')
        myddlist = []
        _tb.open(vis+r"/SPECTRAL_WINDOW")
        maxspw = _tb.nrows()-1
        _tb.close()
        if (type(spwlist)==type(1)):
            spwlist = [spwlist]
        elif(spwlist==None or spwlist==[] or spwlist==""):
            spwlist = []
            casalog.post("Will conjugate visibilities for all spws.", 'INFO')
        if not spwlist==[]:
            try:
                _tb.open(vis+r"/DATA_DESCRIPTION")
                for k in spwlist:
                    if (k<-1 or k>maxspw):
                        raise RuntimeError("Error: max valid spw id is "+str(maxspw))
                    else:
                        for j in range(0,_tb.nrows()):
                            if(_tb.getcell(r"SPECTRAL_WINDOW_ID",j)==k and not (j in myddlist)):
                                myddlist = myddlist + [j]
                #end for k
                _tb.close()
                casalog.post(f"DATA_DESC_IDs to process: {myddlist}", 'INFO')
            except Exception as exc:
                raise RuntimeError(f"Error reading DATA_DESCRIPTION table: {exc}")
        #endif
        outname = f"conjugated_{vis}"
        if not (outputvis==""):
            if((type(outputvis)!=str) or (len(outputvis.split()) < 1)):
                raise ValueError('parameter outputvis is invalid')
            outname = outputvis
        if not overwrite and os.path.exists(outname):
            raise RuntimeError(f"outputvis {outname} exists and you did not permit overwrite")
        os.system(f"rm -rf {outname}")
        os.system(f"cp -R {vis} {outname}")
        _tb.open(outname, nomodify=False)
        if _tb.iswritable():
            if(spwlist==[]):
                for colname in [ 'DATA', 'CORRECTED_DATA', 'FLOAT_DATA' ]:
                    if colname in _tb.colnames():
                        casalog.post('Conjugating '+str(colname), 'INFO')
                        for i in range(0,_tb.nrows()):
                            a = _tb.getcell(colname, i)
                            a = a.conjugate()
                            _tb.putcell(colname, i, a)
            else:
                for colname in [ 'DATA', 'CORRECTED_DATA', 'FLOAT_DATA' ]:
                    if colname in _tb.colnames():
                        casalog.post(f"Conjugating {colname}", 'INFO')
                        for i in range(0,_tb.nrows()):
                            if(_tb.getcell("DATA_DESC_ID",i) in myddlist):
                                a = _tb.getcell(colname, i)
                                a = a.conjugate()
                                _tb.putcell(colname, i, a)
            #endif
            _tb.flush()
            _tb.close()
            casalog.post(f"Created {outname}", 'INFO')
        else:
            _tb.close()
            casalog.post(f"Cannot write to output MS {outname}", 'WARN')

        # Write history to output MS 
        try:
            param_names = conjugatevis.__code__.co_varnames[:conjugatevis.__code__.co_argcount]
            local_vars = locals()
            param_vals = [local_vars[p] for p in param_names]
            
            write_history(mstool(), outname, 'conjugatevis', param_names,
                          param_vals, casalog)

        except Exception as instance:
            casalog.post(f"Error '{instance}' updating HISTORY", 'WARN')

    finally:
        _tb.close()
