################################################
# Make only PSF 
#
# 
#
################################################

from __future__ import absolute_import
from __future__ import print_function

import os
import shutil
import numpy
import copy
import time

# get is_CASA6 and is_python3
from casatasks.private.casa_transition import *
if is_CASA6:
    from casatasks import casalog

    from casatasks.private.imagerhelpers.imager_base import PySynthesisImager
    from casatasks.private.imagerhelpers.imager_parallel_continuum import PyParallelContSynthesisImager
    from casatasks.private.imagerhelpers.imager_parallel_cube import PyParallelCubeSynthesisImager
    from casatasks.private.imagerhelpers.input_parameters import ImagerParameters
else:
    from taskinit import *

    from imagerhelpers.imager_base import PySynthesisImager
    from imagerhelpers.imager_parallel_continuum import PyParallelContSynthesisImager
    from imagerhelpers.imager_parallel_cube import PyParallelCubeSynthesisImager
    from imagerhelpers.input_parameters import ImagerParameters

def makepsf(
    ####### Data Selection
    vis,#='', 
    selectdata,
    field,#='', 
    spw,#='',
    timerange,#='',
    uvrange,#='',
    antenna,#='',
    scan,#='',
    observation,#='',
    intent,#='',
    datacolumn,#='corrected',

    ####### Image definition
    imagename,#='',
    imsize,#=[100,100],
    cell,#=['1.0arcsec','1.0arcsec'],
    phasecenter,#='J2000 19:59:28.500 +40.44.01.50',
    stokes,#='I',
    projection,#='SIN',
    startmodel,#='',

    ## Spectral parameters
    specmode,#='mfs',
    reffreq,#='',
    nchan,#=1,
    start,#='',
    width,#='',
    outframe,#='LSRK',
    veltype,#='',
    restfreq,#=[''],
    interpolation,#='',
    perchanweightdensity, #=''
    
    ####### Gridding parameters
    gridder,#='ft',
    facets,#=1,
    psfphasecenter,#='',
    chanchunks,#=1,
    wprojplanes,#=1,

    ##### Weighting
    weighting,#='natural',
    robust,#=0.5,
    noise,#0.0Jy
    npixels,#=0,
    uvtaper,#=[],
    
    ####### State parameters
    parallel):#=False):
  
    ### Move these checks elsewhere ? 
    inpparams=locals().copy()
    ###now deal with parameters which are not the same name 
    inpparams['msname']= inpparams.pop('vis')
    inpparams['timestr']= inpparams.pop('timerange')
    inpparams['uvdist']= inpparams.pop('uvrange')
    inpparams['obs']= inpparams.pop('observation')
    inpparams['state']= inpparams.pop('intent')
    
    if specmode=='cont':
        specmode='mfs'
    if specmode=='cont':
        specmode='mfs'
        inpparams['specmode']='mfs'

    #####################################################
    #### Construct ImagerParameters object
    #####################################################
    imager = None
    paramList = None

    # Put all parameters into dictionaries and check them.
    ##make a dictionary of parameters that ImagerParameters take
    if is_python3:
        defparm=dict(list(zip(ImagerParameters.__init__.__code__.co_varnames[1:], ImagerParameters.__init__.__defaults__)))
    else:
        defparm=dict(zip(ImagerParameters.__init__.__func__.__code__.co_varnames[1:], ImagerParameters.__init__.func_defaults))
        
    ###assign values to the ones passed to makepsf and if not defined yet in makepsf...
    ###assign them the default value of the constructor
    bparm={k:  inpparams[k] if k in inpparams else defparm[k]  for k in defparm.keys()}
    paramList=ImagerParameters(**bparm)
    
    pcube=False
    concattype=''
    if parallel==True and specmode!='mfs':
        pcube=True
        parallel=False
        
    ## Setup Imager objects, for different parallelization schemes.
    imagerInst=PySynthesisImager
    if parallel==False and pcube==False:
         imager = PySynthesisImager(params=paramList)
         imagerInst=PySynthesisImager
    elif parallel==True:
         imager = PyParallelContSynthesisImager(params=paramList)
         imagerInst=PyParallelContSynthesisImager
    elif pcube==True:
         imager = PyParallelCubeSynthesisImager(params=paramList)
         imagerInst=PyParallelCubeSynthesisImager
         # virtualconcat type - changed from virtualmove to virtualcopy 2016-07-20
         #using ia.imageconcat now the name changed to copyvirtual 2019-08-12
         concattype='copyvirtual'
    else:
         print('Invalid parallel combination in doClean.')
         return False
    
    retrec={}
    try:
         ## Init major cycle elements
         t0=time.time()
         imager.initializeImagers()

         imager.initializeNormalizers()
         imager.setWeighting()
         t1=time.time();
         casalog.post("***Time for initializing imager and normalizers: "+"%.2f"%(t1-t0)+" sec", "INFO3", "task_makepsf")

         ####now is the time to check estimated memory
         imager.estimatememory()
            
         ## Make PSF
         t0=time.time();
             
         imager.makePSF()
         if((psfphasecenter != '') and (gridder=='mosaic')):
             print("doing with different phasecenter psf")
             imager.unlockimages(0)
             psfParameters=paramList.getAllPars()
             psfParameters['phasecenter']=psfphasecenter
             psfParamList=ImagerParameters(**psfParameters)
             psfimager=imagerInst(params=psfParamList)
             psfimager.initializeImagers()
             psfimager.setWeighting()
             psfimager.makeImage('psf', psfParameters['imagename']+'.psf')
         t1=time.time();
         casalog.post("***Time for making PSF: "+"%.2f"%(t1-t0)+" sec", "INFO3", "task_makepsf");
            
         imager.deleteTools()
        
         if (pcube):
             print("running concatImages ...")
             casalog.post("Running virtualconcat (type=%s) of sub-cubes" % concattype,"INFO2", "task_makepsf")
             imager.concatImages(type=concattype)
    
    except Exception as e:
         #print 'Exception : ' + str(e)
         casalog.post('Exception from task_makepsf : ' + str(e), "SEVERE", "task_makepsf")
         if imager != None:
             imager.deleteTools() 

         larg = list(e.args)
         larg[0] = 'Exception from task_makepsf : ' + str(larg[0])
         e.args = tuple(larg)
         raise
    
    return retrec


##################################################
