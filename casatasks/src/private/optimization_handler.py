from casatasks.private.imagerhelpers.imager_base import PySynthesisImager
from casatools import image
_ia = image()

class SynthesisOptimizationHandler(PySynthesisImager):
    def __init__(self,params):
        super().__init__(params)
        self.initializeImagers()
        self.initializeNormalizers()
        self.setWeighting()
        self.initializeDeconvolvers()
        self.initializeIterationControl()
        self.makePSF()
        self.makePB()
        self.runMajorCycle()
        self.hasConverged()
        self.updateMask()
        self.runMinorCycle()
        
        _ia.open(self.allimpars['0']["imagename"] + ".model")
        self.x0 = _ia.getchunk()
        _ia.close()
        
    def __call__(self, x):
        #Put current model
        _ia.open(self.allimpars['0']["imagename"] + ".model")
        _ia.putchunk(x)
        _ia.close()
        #Calculate chi2
        return self.computevisibilitychi2(False, False, True)

    def gradient(self, x):
        #Put current model
        _ia.open(self.allimpars['0']["imagename"] + ".model")
        _ia.putchunk(x)
        _ia.close()
        #Calculate gradient by residual
        self.runMajorCycle()
        #Read gradient
        _ia.open(self.allimpars['0']["imagename"] + ".residual")
        toret = _ia.getchunk(x)
        _ia.close()
        return toret
    
    def finalize(self):
        self.deleteTools()


















































