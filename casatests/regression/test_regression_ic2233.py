import os
import unittest
import shutil
import sys
import datetime

CASA6 = False

try:
    from casatasks import tclean
    from casatools import image, imager, quanta, ms, regionmanager
    

    CASA6 = True
    print("In CASA6")
except ImportError:
    from __main__ import default
    from tasks import *
    from taskinit import *


if CASA6:
    casapath = ''
    datapath = ctsys.resolve("regression/ic2233/")
    print("DATAPATH: {}".format(datapath))
else:
    casapath = os.environ['CASAPATH'].split()[0]
    datapath = ""
    
class regression_ic2233_test(unittest.TestCase):

    def setUp(self):
        if not CASA6:
            default(tclean)
            
        shutil.copytree(datapath + "ic2233_1.ms", os.getcwd() + "/ic2233_1.ms")
        shutil.copy(datapath + "ic2233.lband.fits", os.getcwd() + "/ic2233.lband.fits")
        self.im = imager()
        self.ia = image()
        self.ms = ms()
        self.rg = regionmanager()

    def tearDown(self):
        shutil.rmtree(os.getcwd() + "/ic2233_1.ms")
        os.remove(os.getcwd() + "/ic2233.lband.fits")
        shutil.rmtree(os.getcwd() + "/ic2233.lband.ms")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.cf")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.image")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.mask")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.model")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.pb")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.psf")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.residual")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.sumwt")
        shutil.rmtree(os.getcwd() + "/imIC2233.awproject.weight")
        
    def test_regression(self):
    
        #self.im.open('ic2233_1.ms')
        #npix=1024
        #self.im.selectvis(spw='0', nchan=[6], start=[0], step=[1])
        #self.im.defineimage(nx=npix, ny=npix, cellx='3.0arcsec', celly='3.0arcsec', stokes="IV", spw=[0])
        #self.im.weight(type='briggs', robust=0.7)
        #self.im.setoptions(imagetilevol=-1000000);
        #self.im.setvp(dovp=bool(1), usedefaultvp=bool(1), dosquint=bool(1),
        #         parangleinc='5.0deg')
        #self.im.make('squint_corr')
        #self.im.clean(algorithm='mfhogbom', niter=1000, model=['squint_corr'], residual=['squint_corr.residual'], image=['squint_corr.restored'], threshold='0Jy')
        #self.im.done()
        
        THISHOME  = os.getcwd() + "/";
        IMSIZE    = 2048;
        #IMSIZE    = 4096;
        CELLSIZE  = "4arcsec";
        STOKES    = "IV";
        CHSTART   = 69;
        NCHAN     = 11;
        #CHSTART = 64;
        #NCHAN =  1;
        SPW   ="*:69~80";
        FIELD  = "0";
        PASTEP    = 360.0;
        NITER     = 6000;
        #IMAGE     = "imIC2233.pbm0";
        DECONVOLVER = "hogbom";
        FTMACHINE = "awproject"
        PSTERM = False;
        IMAGE     = "imIC2233."+FTMACHINE;
        REUSEREPOS = False;
        INTERACTIVE = False;
        TIMERANGE = "";"*+0:30:0";
        EPS       = 1e-5;  # Logical "zero"
        MSFILE    = THISHOME  + "ic2233.lband.ms";
        MYIMAGE   = THISHOME  + IMAGE;
        #
        #--------------------------------------------------------------
        # The objective truth!
        #
        #StokesIPeak         = 0.86263674;  # Jy/beam
        #StokesIRMS          = 0.00138958;  # Jy/beam
        #
        # The following was changed to new values on July 14, 2009
        # StokesIPeak         = 0.86230296;
        # StokesIRMS          = 0.00138973;

        # The following was changed to new values on Sept 17, 2009
        # StokesIPeak          = 0.86240315;
        # StokesIRMS           = 0.00138986;

        # The following was changed to new values on Feb 23, 2010
        # StokesIPeak          = 0.86264914
        # StokesIRMS           = 0.00138987

        # The following was changed to new values on Mar. 23, 2011
        #StokesIPeak          = 0.8555392
        #StokesIRMS           = 0.00137654

        # StokesIPeak          = 0.85550195
        # StokesIRMS           = 0.00137647

        # Change to this from the above after the change in 3rd party pkgs
        # around Jan. 1st week, 2017.  Also using tclean now for the imaging
        # instead of the old imager (im-tool).
        #StokesIPeak          =  0.85711205
        #StokesIRMS           =  0.00394761

        # Changes to ensure merge of ARD-14 with casa-master

        StokesIPeak          =  0.87293589
        StokesIRMS           =  0.00401568


        StokesIPeakPosWorld = '08:20:22.869, +44.40.38.993'; #J2000
        StokesIPeakPos      = [942,1130,0,0]; #Pixels

        #StokesVPeak         = 0.00063984;  # Jy/beam
        #StokesVRMS          = 5.07250807e-05;  # Jy/beam
        # The following was changed to new values on July 14, 2009
        # StokesVPeak         = 0.00060623;  # Jy/beam
        # StokesVRMS          = 5.06413598e-05;  # Jy/beam

        # The following was changed to new values on Sept 17, 2009
        # StokesVPeak         = 0.00061063;  # Jy/beam
        # StokesVRMS          = 5.08003759e-05;  # Jy/beam

        # The following was changed to new values on Feb 23, 2010
        # StokesVPeak         = 0.00061679   # Jy/beam
        # StokesVRMS          = 5.06523975e-05 # Jy/beam

        # The following was changed to new values on Mar. 23, 2011
        # StokesVPeak         = 0.00066234   # Jy/beam
        # StokesVRMS          = 5.26905496e-05 # Jy/beam

        # StokesVPeak         = 0.00065949   # Jy/beam
        # StokesVRMS          = 5.26994445e-05 # Jy/beam

        # Change to this from the above after the change in 3rd party pkgs
        # around Jan. 1st week, 2017.  Also using tclean now for the imaging
        # instead of the old imager (im-tool).
        # StokesVPeak         =  0.00061497
        # StokesVRMS          =  0.00012994

        # Changes after fixing the w-term in prediction.  Stokes-V looks OK,
        # but the peak and therefore the RMS has changed.
        #StokesVPeak         = 0.00145028
        #StokesVRMS          =  0.0001952

        #Changes to ensure that ARD-14 merges with casa-master
        StokesVPeak         =  0.00217099
        StokesVRMS          =  0.00019424


        StokesVPeakPosWorld = '08:11:29.219, +45.48.26.199'; #J2000
        StokesVPeakPos      = [1184,1346,1,0]; #Pixels
        #
        #--------------------------------------------------------------
        #

        #os.system("rm -rf "+MYIMAGE+"*");
        if (REUSEREPOS==False):
            if CASA6:
                #os.system("rm -rf "+THISHOME);
                #os.mkdir(THISHOME);
                #REPOSNAME = os.environ.get('CASAPATH').split()[0]
                #PREFIX    = datapath + "/data/regression/ic2233/";
                MSFILE = os.getcwd() + "/ic2233.lband.ms";
                FITSFILE  = os.getcwd() + "/ic2233.lband.fits";
                self.ms.fromfits(fitsfile=FITSFILE,msfile=MSFILE);
                self.ms.done();
            else:
                os.system("rm -rf "+THISHOME);
                os.mkdir(THISHOME);
                REPOSNAME = os.environ.get('CASAPATH').split()[0]
                PREFIX    = REPOSNAME + "/data/regression/ic2233/";
                FITSFILE  = PREFIX    + "ic2233.lband.fits";
                ms.fromfits(fitsfile=FITSFILE,msfile=MSFILE);
                ms.done();
        
        tclean(vis=MSFILE,selectdata=True,field=FIELD,spw=SPW,timerange=TIMERANGE,uvrange="",antenna="",scan="",observation="",
               intent="",datacolumn="corrected",imagename=MYIMAGE,imsize=IMSIZE,cell=CELLSIZE,phasecenter="",stokes=STOKES,projection="SIN",
               startmodel="",specmode="mfs",reffreq="",nchan=-1,start="",width="",outframe="LSRK",veltype="radio",restfreq=[],interpolation="linear",
               gridder=FTMACHINE,facets=1,chanchunks=1,wprojplanes=1,vptable="",aterm=True,psterm=PSTERM,wbawp=True,conjbeams=False,
               cfcache=MYIMAGE+".cf",computepastep=360.0,rotatepastep=5.0,pblimit=0.05,normtype="flatnoise",deconvolver=DECONVOLVER,scales=[],
               nterms=2,smallscalebias=0.6,restoration=True,restoringbeam=[],pbcor=False,outlierfile="",weighting="natural",robust=0.5,npixels=0,
               uvtaper=[],niter=NITER,gain=0.1,threshold=0.0,cycleniter=-1,cyclefactor=1.0,minpsffraction=0.05,maxpsffraction=0.8,interactive=INTERACTIVE,
               usemask="user",mask="",pbmask=0.0,restart=True,savemodel="none",
               calcres=True,calcpsf=True,parallel=False);


            #    tclean(vis=MSFILE,selectdata=True,field="0",spw="*:69~80",timerange="",uvrange="",antenna="",scan="",observation="",intent="",datacolumn="corrected",imagename=MYIMAGE,imsize=2048,cell="4arcsec",phasecenter="",stokes="IV",projection="SIN",startmodel="",specmode="mfs",reffreq="",nchan=-1,start="",width="",outframe="LSRK",veltype="radio",restfreq=[],interpolation="linear",gridder="awproject",facets=1,chanchunks=1,wprojplanes=1,vptable="",aterm=True,psterm=False,wbawp=True,conjbeams=True,cfcache="junk_newVR.cf",computepastep=360.0,rotatepastep=5.0,pblimit=0.2,normtype="flatnoise",deconvolver="hogbom",scales=[],nterms=2,smallscalebias=0.6,restoration=True,restoringbeam=[],pbcor=False,outlierfile="",weighting="natural",robust=0.5,npixels=0,uvtaper=[],niter=6000,gain=0.1,threshold=0.0,cycleniter=-1,cyclefactor=1.0,minpsffraction=0.05,maxpsffraction=0.8,interactive=True,usemask="user",mask="",pbmask=0.0,maskthreshold="",maskresolution="",nmask=0,autoadjust=False,restart=True,savemodel="none",calcres=True,calcpsf=True,parallel=False);
            
        self.ia.open(THISHOME+IMAGE+".image");
        #        ibox=ia.setboxregion(blc=[0,0,0,0],trc=[2048,2048,0,0]);
        #        vbox=ia.setboxregion(blc=[0,0,1,0],trc=[2048,2048,1,0]);
        ibox = self.rg.box(blc=[0,0,0,0],trc=[2048,2048,0,0]);
        vbox = self.rg.box(blc=[0,0,1,0],trc=[2048,2048,1,0]);
        
        istats=self.ia.statistics(region=ibox, list=True, verbose=True);
        vstats=self.ia.statistics(region=vbox, list=True, verbose=True);

        self.ia.done();
        
        dIMax    = istats["max"]-StokesIPeak;
        dIRMS    = istats["rms"]-StokesIRMS;
        dIMaxPos = istats["maxpos"]-StokesIPeakPos;
        dVMax    = vstats["max"]-StokesVPeak;
        dVRMS    = vstats["rms"]-StokesVRMS;
        dVMaxPos = vstats["maxpos"]-StokesVPeakPos;
        
        
        datestring=datetime.datetime.isoformat(datetime.datetime.today())
        outfile='ic2233.'+datestring+'.log'
        logfile=open(outfile,'w')

        print("Stokes-I Statistics:", file=logfile)
        print("-------------------------------------------------", file=logfile)
        print("Max = {}  RMS = {}".format(istats["max"],istats["rms"]), file=logfile)
        print("MaxPos = {}".format(istats["maxpos"]), file=logfile)
        print("", file=logfile)
        
        print("Stokes-V Statistics:", file=logfile)
        print("-------------------------------------------------", file=logfile)
        print("Max = {}  RMS = {}".format(vstats["max"],vstats["rms"]), file=logfile)
        print("MaxPos = {}".format(vstats["maxpos"]), file=logfile)
        print("", file=logfile)
        
        print("Stokes-I Delta-regression Statistics:", file=logfile)
        print("-------------------------------------------------", file=logfile)
        print("dMax = {}  dRMS = {}".format(dIMax, dIRMS), file=logfile)
        print("dMaxPos = {}".format(dIMaxPos), file=logfile)
        print("", file=logfile)
        print("Stokes-V Delta-regression Statistics:", file=logfile)
        print("-------------------------------------------------", file=logfile)
        print("dMax = {}  dRMS = {}".format(dVMax, dVRMS), file=logfile)
        print("dMaxPos = {}".format(dVMaxPos), file=logfile)

        logfile.close()
        
        self.assertTrue((abs(dIMax) < EPS), "{} < {}".format(abs(dIMax),EPS))
        self.assertTrue((abs(dIRMS) < EPS), "{} < {}".format(abs(dIRMS),EPS))
        self.assertTrue((abs(dVMax) < EPS), "{} < {}".format(abs(dVMax),EPS))
        self.assertTrue((abs(dVRMS) < EPS), "{} < {}".format(abs(dVRMS),EPS))
        self.assertTrue((dIMaxPos==0).all(), "Error in (dIMaxPos==0).all(): {}".format((dIMaxPos==0).all()))


def suite():
    return[regression_ic2233_test]

if __name__ == '__main__':
    unittest.main()
