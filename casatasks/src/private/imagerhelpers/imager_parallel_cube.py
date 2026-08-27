import os
import math
import shutil
import string
import time
import re
import copy

from casatools import synthesisutils, synthesisimager
from casatools import image as imageanalysis
from casatools import msmetadata
from casatasks import casalog

from .imager_base import PySynthesisImager
from .parallel_imager_helper import PyParallelImagerHelper

# Floor (in channels, per edge) for widening each subcube data selection when
# perchanweightdensity=True. The actual pad is max(this, estimated Doppler swing)
# so large-epoch multi-EB datasets, whose swing can exceed this floor, are still
# covered. See _estimate_swing_pad_chans and BriggsCubeWeightor::estimateSwingChanPad.
_WEIGHT_DENSITY_PAD_FLOOR_CHANS = 16

'''
An implementation of parallel cube imaging, using synthesisxxxx tools.

Major and minor cycles are parallelized across frequency, by running separate
PySynthesisImagers independently per frequency chunk.
Iteration control is not synchronized,  interactive mask drawing can't be done.
Reference concatenation of all the image products is done at the end.

There are N PySynthesisImager objects, each with their own 
synthesisimager, deconvolvers, normalizers and iterbot. 
   
'''

#############################################
# Parallelize both the major and minor cycle for Cube imaging
# Run a separate instance of PySynthesisImager on each node.
#### ( later, use the live-object interface of ImStore to reference-break the cubes )
#### For nprocesses > nnodes, run the whole 'clean' loop multiple times. 
#############################################
class PyParallelCubeSynthesisImager():

    def __init__(self,params=None):

        self.params=params

        allselpars = params.getSelPars()
        allimagepars = params.getImagePars()
        self.allinimagepars = copy.deepcopy(allimagepars)
        self.allgridpars = params.getGridPars()
        self.allnormpars = params.getNormPars()
        self.weightpars = params.getWeightPars()
        self.decpars = params.getDecPars()
        self.iterpars = params.getIterPars()
        alldataimpars={}
         
        self.PH = PyParallelImagerHelper()
        self.NN = self.PH.NN
        self.NF = len(allimagepars.keys())
        self.listOfNodes = self.PH.getNodeList();
        ## Partition both data and image coords the same way.
        #self.allselpars = self.PH.partitionCubeDataSelection(allselpars)
        #self.allimpars = self.PH.partitionCubeDeconvolution(allimagepars)

        # to define final image coordinates, run selecdata and definemage
        self.SItool = synthesisimager()
        # casalog.post("allselpars="+allselpars)
        origspw={}
        for mss in sorted( allselpars.keys() ): 
#            if(self.allimpars['0']['specmode']=='cubedata'):
#                self.allselpars[mss]['outframe']='Undefined'
            origspw[mss]={'spw':allselpars[mss]['spw']}
            self.SItool.selectdata( allselpars[mss] )
        for fid in sorted( allimagepars.keys() ):
            self.SItool.defineimage( allimagepars[fid], self.allgridpars[fid] )
            # insert coordsys record in imagepars 
            # partionCubeSelection works per field ...
            allimagepars[fid]['csys'] = self.SItool.getcsys()
            if allimagepars[fid]['nchan'] == -1:
                allimagepars[fid]['nchan'] = self.SItool.updatenchan()
            alldataimpars[fid] = self.PH.partitionCubeSelection(allselpars,allimagepars[fid])

        # if there are more nodes than nchan, there would be node(s)
        # that do not get any subcubes and causes an error. So
        # to avoid this, reduces the number of nodes actually uses.
        # Variable nchans among the fields are not supported yet in parallel mode
        fid0nchan = allimagepars['0']['nchan']
        nnodes = len(self.listOfNodes)
        if nnodes > fid0nchan:
           self.modifiedListOfNodes = self.listOfNodes[0:fid0nchan]
           casalog.post("Nchan = "+str(fid0nchan)+", Will use only "+str(len(self.modifiedListOfNodes))+" nodes out of "+str(nnodes), "WARN");
        else:
           self.modifiedListOfNodes = self.listOfNodes[:]

        #casalog.post("********************** " + alldataimpars.keys())
        #for kk in alldataimpars.keys():
        #    casalog.post("KEY : ", kk , " --->", alldataimpars[kk].keys())
            
        # reorganize allselpars and allimpars for partitioned data        
        synu = synthesisutils()
        self.allselpars={}
        self.allimpars={}
        # Cache of (msname, spwid) -> nchan to avoid reopening metadata per node
        nchan_cache = {}
        # Effective per-edge channel padding for weight-density widening. Use the
        # larger of the floor and the estimated Doppler swing across all EBs.
        weight_density_pad = _WEIGHT_DENSITY_PAD_FLOOR_CHANS
        if self.weightpars.get('perchanweightdensity', False):
            weight_density_pad = max(_WEIGHT_DENSITY_PAD_FLOOR_CHANS,
                                     self._estimate_swing_pad_chans(allselpars, origspw))
            casalog.post("Weight-density subcube padding: " + str(weight_density_pad) +
                         " channels per edge", "INFO")
        ### casalog.post("self.listOfNodes=",self.listOfNodes)
        # Repack the data/image parameters per node
        #  - internally it stores zero-based node ids
        #  
        #for ipart in self.listOfNodes:
        for ipart in self.modifiedListOfNodes:
            # convert to zero-based indexing for nodes
            nodeidx = str(ipart-1)
            tnode = str(ipart)
            selparsPerNode= {tnode:{}}
            imparsPerNode= {tnode:{}}
            for fid in allimagepars:
                ###restoring original spw selection just to allow weight density to be the same
                ###ultimately should be passed by MPI if done this way
                for mss in origspw.keys():
                    if self.weightpars.get('perchanweightdensity', False) == False:
                        alldataimpars[fid][nodeidx][mss]['spw'] = origspw[mss]['spw']
                    else:
                        # Widen the subcube channel selection so the per-node
                        # Briggs weight density matches a full-band run, without
                        # loading the entire SPW.
                        subcube_spw = alldataimpars[fid][nodeidx][mss]['spw']
                        if subcube_spw != '' and subcube_spw != '*':
                            try:
                                msname = alldataimpars[fid][nodeidx][mss]['msname']
                                pad = weight_density_pad
                                new_chunks = []
                                for chunk in subcube_spw.split(','):
                                    if ':' not in chunk:
                                        new_chunks.append(chunk)
                                        continue
                                    spwid, chans = chunk.split(':')
                                    key = (msname, int(spwid))
                                    if key not in nchan_cache:
                                        msmd = msmetadata()
                                        try:
                                            msmd.open(msname)
                                            nchan_cache[key] = msmd.nchan(int(spwid))
                                        finally:
                                            msmd.close()
                                    nchan_total = nchan_cache[key]
                                    new_chans = []
                                    for rng in chans.split(';'):
                                        if '~' in rng:
                                            s, e = map(int, rng.split('~'))
                                            new_chans.append(f"{max(0, s - pad)}~{min(nchan_total - 1, e + pad)}")
                                        else:
                                            c = int(rng)
                                            new_chans.append(f"{max(0, c - pad)}~{min(nchan_total - 1, c + pad)}")
                                    new_chunks.append(f"{spwid}:{';'.join(new_chans)}")
                                alldataimpars[fid][nodeidx][mss]['spw'] = ','.join(new_chunks)
                            except Exception as e:
                                casalog.post("Failed to pad SPW selection for weight "
                                             "density (mss=" + str(mss) + ", spw=" +
                                             str(subcube_spw) + "): " + str(e) +
                                             ". Falling back to full-SPW selection; "
                                             "beam may be discontinuous across nodes.",
                                             "SEVERE")
                                alldataimpars[fid][nodeidx][mss]['spw'] = origspw[mss]['spw']
                for ky in alldataimpars[fid][nodeidx]:
###                commenting this as it is resetting the selpars when key is not "msxxx" 
##                    selparsPerNode[tnode]={}
                    if ky.find('ms')==0:
                        # data sel per field
                        selparsPerNode[tnode][ky] = alldataimpars[fid][nodeidx][ky].copy();
                        if alldataimpars[fid][nodeidx][ky]['spw']=='-1':
                            selparsPerNode[tnode][ky]['spw']=''
                        #else:
                        ####using original spw selection for weight calculation
                        #    # remove chan selections (will be adjusted by tuneSelectData)
                        #   newspw=selparsPerNode[tnode][ky]['spw']
                        #  newspwlist = newspw.split(',')
                        #    spwsOnly = ''
                        #    for sp in newspwlist:
                        #        if spwsOnly!='': spwsOnly+=','
                        #        spwsOnly+=sp.split(':')[0]   
                        #       selparsPerNode[tnode][ky]['spw']=spwsOnly

                imparsPerNode[tnode][fid] = allimagepars[fid].copy()
                imparsPerNode[tnode][fid]['csys'] = alldataimpars[fid][nodeidx]['coordsys'].copy()
                imparsPerNode[tnode][fid]['nchan'] = alldataimpars[fid][nodeidx]['nchan']
##                imparsPerNode[tnode][fid]['imagename'] = imparsPerNode[tnode][fid]['imagename'] + '.n'+str(tnode) 
                imparsPerNode[tnode][fid]['imagename'] = self.PH.getpartimagename( imparsPerNode[tnode][fid]['imagename'], ipart )

                # skip this for now (it is not working properly, but should not affect results without this)
                #imparsPerNode[tnode][fid]=synu.updateimpars(imparsPerNode[tnode][fid])
            self.allselpars.update(selparsPerNode)
            self.allimpars.update(imparsPerNode)


            #casalog.post("****** SELPARS in init **********" + self.allselpars)
            #casalog.post("****** SELIMPARS in init **********" + self.allimpars)
        
        joblist=[]
        casa6_import_prefix = 'casatasks.private.'
        cmd_import_pars = ('from {0}imagerhelpers.input_parameters import ImagerParameters'.
                      format(casa6_import_prefix))
        cmd_import_synth = ('from {0}imagerhelpers.imager_base import PySynthesisImager'.
                     format(casa6_import_prefix))
        #### MPIInterface related changes
        #for node in range(0,self.NN):
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd(cmd_import_pars, node) )
            joblist.append( self.PH.runcmd(cmd_import_synth, node) )
        self.PH.checkJobs( joblist )

        self.exitflag={}
        joblist=[]
        #### MPIInterface related changes
        #for node in range(0,self.NN):
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("paramList = ImagerParameters()", node) )
            joblist.append( self.PH.runcmd("paramList.setSelPars("+str(self.allselpars[str(node)])+")", node) )
            joblist.append( self.PH.runcmd("paramList.setImagePars("+str(self.allimpars[str(node)])+")", node) )

            joblist.append( self.PH.runcmd("paramList.setGridPars("+str(self.allgridpars)+")", node) )
            joblist.append( self.PH.runcmd("paramList.setWeightPars("+str(self.weightpars)+")", node) )
            joblist.append( self.PH.runcmd("paramList.setDecPars("+str(self.decpars)+")", node) )
            joblist.append( self.PH.runcmd("paramList.setIterPars("+str(self.iterpars)+")", node) )
            joblist.append( self.PH.runcmd("paramList.setNormPars("+str(self.allnormpars)+")", node) )

            joblist.append( self.PH.runcmd("paramList.checkParameters()", node) )

            joblist.append( self.PH.runcmd("imager = PySynthesisImager(params=paramList)", node) )

            self.exitflag[str(node)] = False

        self.PH.checkJobs( joblist )

    @staticmethod
    def _parse_spw_ids(spwsel):
        # Extract integer spw ids from a selection string like '13' or
        # '13:5~50,15'. Returns [] for whole-ms selections ('' or '*').
        if spwsel in ('', '*'):
            return []
        ids = set()
        for chunk in str(spwsel).split(','):
            head = chunk.split(':')[0].strip()
            if head in ('', '*'):
                continue
            if '~' in head:
                try:
                    a, b = map(int, head.split('~'))
                    ids.update(range(a, b + 1))
                except ValueError:
                    continue
            else:
                try:
                    ids.add(int(head))
                except ValueError:
                    continue
        return sorted(ids)

    def _estimate_swing_pad_chans(self, allselpars, origspw):
        # Estimate the per-edge channel padding needed to cover the Doppler swing
        # across all selected EBs, mirroring
        # BriggsCubeWeightor::estimateSwingChanPad but in MS-channel units (the
        # data selection is padded, not the image template). Returns 0 when it
        # cannot be determined, so the caller falls back to the floor.
        # Note: frequencies are pooled across all selected (ms, spw); if one
        # selection spans multiple disjoint bands the swing is overestimated, but
        # the widening step clamps to [0, nchan-1] so the result stays valid.
        import math
        try:
            localmin, localmax, firsts, chanwidths = [], [], [], []
            for mss in origspw.keys():
                msname = allselpars[mss].get('msname', '')
                spwids = self._parse_spw_ids(origspw[mss]['spw'])
                if not msname or not spwids:
                    continue
                msmd = msmetadata()
                try:
                    msmd.open(msname)
                    for spwid in spwids:
                        cf = msmd.chanfreqs(spwid)
                        if len(cf) == 0:
                            continue
                        localmin.append(float(min(cf)))
                        localmax.append(float(max(cf)))
                        firsts.append(float(min(cf)))
                        if len(cf) > 1:
                            chanwidths.append(abs(float(cf[1] - cf[0])))
                finally:
                    msmd.close()
            if not localmin or not chanwidths:
                return 0
            min_freq = min(localmin)
            max_freq = max(localmax)
            min_first = min(firsts)
            swing_freq = 0.0
            first_chan_shift = 0.0
            for lmin, lmax, f in zip(localmin, localmax, firsts):
                swing_freq = max(swing_freq, abs(lmin - min_freq), abs(lmax - max_freq))
                first_chan_shift = max(first_chan_shift, abs(f - min_first))
            chanwidth = min(chanwidths)  # smallest width -> most channels (conservative)
            extrapad = 4  # matches the extrapad margin in estimateSwingChanPad
            return int(math.ceil((swing_freq + first_chan_shift) / chanwidth)) + extrapad
        except Exception as e:
            casalog.post("Could not estimate Doppler swing padding; using floor. " +
                         str(e), "WARN")
            return 0

    def initializeImagers(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.initializeImagers()", node) )
        self.PH.checkJobs( joblist )

    def initializeDeconvolvers(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.initializeDeconvolvers()", node) )
        self.PH.checkJobs( joblist )

    def initializeNormalizers(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.initializeNormalizers()", node) )
        self.PH.checkJobs( joblist )

    def setWeighting(self):
        ## Set weight parameters and accumulate weight density (natural)
        joblist=[];
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            ## Set weighting pars
            joblist.append( self.PH.runcmd("imager.setWeighting()", node ) )
        self.PH.checkJobs( joblist )


    def initializeIterationControl(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.initializeIterationControl()", node) )
        self.PH.checkJobs( joblist )

    def makePSF(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.makePSF()", node) )
        self.PH.checkJobs( joblist )

    def runMajorMinorLoops(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.runMajorMinorLoops()", node) )
        self.PH.checkJobs( joblist )

    def runMajorCycle(self, isCleanCycle=True):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            if self.exitflag[str(node)]==False:
                joblist.append( self.PH.runcmd("imager.runMajorCycle(isCleanCycle="+isCleanCycle+")", node) )
        self.PH.checkJobs( joblist )

    def runMinorCycle(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            if self.exitflag[str(node)]==False:
                joblist.append( self.PH.runcmd("imager.runMinorCycle()", node) )
        self.PH.checkJobs( joblist )

    ## Merge the results from all pieces. Maintain an 'active' list of nodes...
    def hasConverged(self):

        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            if self.exitflag[str(node)]==False:
                joblist.append( self.PH.runcmd("rest = imager.hasConverged()", node) )
        self.PH.checkJobs( joblist )

#        self.PH.runcmdcheck("rest = imager.hasConverged()")

        retval = True
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            if self.exitflag[str(node)]==False:
                rest = self.PH.pullval("rest", node )
                retval = retval and rest[node]
                self.exitflag[str(node)] = rest[node]
                casalog.post("Node " + str(node) + " converged : " + str(rest[node]) , "INFO")

        return retval

    def updateMask(self):

        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            if self.exitflag[str(node)]==False:
                joblist.append( self.PH.runcmd("maskchanged = imager.updateMask()", node) )
        self.PH.checkJobs( joblist )

#        self.PH.runcmdcheck("maskchanged = imager.updateMask()")

        retval = False
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            if self.exitflag[str(node)]==False:
                rest = self.PH.pullval("maskchanged", node )
                retval = retval or rest[node]
                casalog.post("Node " + str(node) + " maskchanged : " + str(rest[node]) , "INFO")

        return retval

    def predictModel(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.predictmodel()", node) )
        self.PH.checkJobs( joblist )

    def restoreImages(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.restoreImages()", node) )
        self.PH.checkJobs( joblist )

    def pbcorImages(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.pbcorImages()", node) )
        self.PH.checkJobs( joblist )

    def makePB(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.makePB()", node) )
        self.PH.checkJobs( joblist )

    def checkPB(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.checkPB()", node) )
        self.PH.checkJobs( joblist )

    def concatImages(self, type='copyvirtual'):
        import subprocess
        imtypes=['image','psf','model','residual','mask','pb', 'image.pbcor', 'weight', 'sumwt']
        for immod in range(0,self.NF):
            for ext in imtypes:
                subimliststr="'"
                concatimname=self.allinimagepars[str(immod)]['imagename']+'.'+ ext
                distpath = os.getcwd()
                fullconcatimname = distpath+'/'+concatimname
                #for node in self.listOfNodes:
                for node in self.modifiedListOfNodes:
                    #rootimname=self.allinimagepars[str(immod)]['imagename']+'.n'+str(node)
                    #fullimname =  self.PH.getpath(node) + '/' + rootimname 
                    fullimname = self.PH.getpartimagename( self.allinimagepars[str(immod)]['imagename']  , node )
                    if (os.path.exists(fullimname+'.'+ext)):
                        subimliststr+=fullimname+'.'+ext+' '
                subimliststr+="'"
                if subimliststr!="''":
                    # parent images need to be cleaned up for restart=T
                    if self.allinimagepars[str(immod)]['restart'] and os.path.exists(fullconcatimname):
                        try:
                            casalog.post("Cleaning up the existing "+fullconcatimname,"DEBUG")
                            shutil.rmtree(fullconcatimname)
                        except:
                            casalog.post("Cleaning up the existing file named "+fullconcatimname,"DEBUG")
                            os.remove(fullconcatimname)
                    # set tempclose = false to avoid a long accessing issue
                    #cmd = 'imageconcat inimages='+subimliststr+' outimage='+"'"+fullconcatimname+"'"+' type='+type+' tempclose=false'      
                    #ret=os.system(cmd)
                    #if ret!=0:
                    #    casalog.post("concatenation of "+concatimname+" failed","WARN")
                    iatool=imageanalysis()
                    concattool = iatool.imageconcat(outfile=fullconcatimname, mode=type, infiles=subimliststr.strip("'"), axis=-1, tempclose=False, overwrite=True)
                    if(len(concattool.shape())==0):
                        casalog.post("concatenation of "+concatimname+" failed","WARN")
                    concattool.done()
                    

    def getSummary(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("summ = imager.getSummary("+str(node)+")", node) )
        self.PH.checkJobs( joblist )

        fullsumm={}
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
             summ = self.PH.pullval("summ", node )
             fullsumm["node"+str(node)] = summ

        return fullsumm

    def deleteTools(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.deleteTools()", node) )
        self.PH.checkJobs( joblist )

    def estimatememory(self):
        joblist=[]
        #for node in self.listOfNodes:
        for node in self.modifiedListOfNodes:
            joblist.append( self.PH.runcmd("imager.estimatememory()", node) )
        self.PH.checkJobs( joblist )
#############################################
