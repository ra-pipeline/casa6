# from casatasks import casalog
from multiprocessing import Process, get_context
import os

def feather(
    imagename=None,highres=None,lowres=None, sdfactor=None, effdishdiam=None,
    lowpassfiltersd=None, method=None, outformat=None, ncores=None, maxmem=None 
):
    """ Feathering: Combine two images using the Fourier Addition:
    
    The algorithm converts each image to the gridded visibility
    plane, combines them, and reconverts them into an combined
    image.  The images must have a well-defined beam shape (clean beam),
    given in the image, in order for feathering to work well.
    The two images must be on the same grid and have the same
    flux density normalization scale.

    Parameter Details
    Detailed descriptions of each function parameter

    imagename (string='') - Name of output feathered image
        Default: none
        Example: imagename=’orion_combined.im’
    highres (path) - Name of high resolution (interferometer) image
        Default: none
        Example: imagename=’orion_vla.im’
    lowres (path) - Name of low resolution (single dish) image
        Default: none
        Example: imagename=’orion_gbt.im’
    sdfactor (double=1.0) - Value by which to scale the Single Dish image.
        Default: 1.0
        Basically modifying the flux scale of the SD image
    effdishdiam (double=-1.0) - New effective SingleDish diameter to use in m
        Default: -1.0 (leave as is)
        Obviously one can only reduce the dish
        effective dish diameter in feathering.
    lowpassfiltersd (bool=False) - Filter out the high spatial frequencies of the
        SD image. Used only if method=”casa”.
        Default: False
            If True the high spatial frequency in the SD image is rejected.
            Any data outside the maximum uv distance
            that the SD has illuminated is filtered
            out.
    method (string='casa') - Implementation of feather to use. Exactly one of
        “casa” or “astroviper”. If “casa”, the CASA 6 version of feather is used.
        If “astroviper”, the new astroviper version is used.
        Example: astroviper
    outformat (string='casa') - Format of output image. Exactly one of “casa;” or
        “zarr;”. Used only if method=”astroviper”; only a CASA format image will
        be written if version=”casa”.
        Example: zarr
    ncores (int=2) - Number of cores for multithreading if method=”astroviper”. Not
        used otherwise. Must be positive.
        Example: 4
    maxmem (int=8) - Maximum memory in GB to be allocated to each thread if
        version=”astroviper”. Not used otherwise. Must be positive.
        Example: 16

    """
    if os.path.exists(imagename):
        raise RuntimeError(f"{imagename} exists and will not be overwritten")
    import subprocess

    def feather(
    	imagename=None, highres=None, lowres=None, sdfactor=None, effdishdiam=None,
    	lowpassfiltersd=None, method=None, outformat=None, ncores=None, maxmem=None 
    ):
    	from multiprocessing import get_context

    	def feather_casa6(
            imagename, highres, lowres, effdishdiam, lowpassfiltersd, sdfactor
    	):
            from casatools import imager
            imFea = imager()
            try:
                imFea.setvp(dovp=True)
                imFea.setsdoptions(scale=sdfactor)
                imFea.feather(
                    image=imagename,
                    highres=highres,
                    lowres=lowres,
                    effdishdiam=effdishdiam,
                    lowpassfiltersd=lowpassfiltersd
                )
            finally:
                imFea.done()
                del imFea

    if method.lower() == "casa":
        ctx = get_context("spawn")
        p = ctx.Process(
            target=feather_casa6,
            kwargs={
                "imagename": imagename, "highres": highres, "lowres": lowres,
                "effdishdiam": effdishdiam, "lowpassfiltersd": lowpassfiltersd,
                "sdfactor": sdfactor
            }
        )
        p.start()
        p.join()

    elif method.lower() == "astroviper":
        try:
            script_dir = os.path.dirname(__file__)
            runner_path = os.path.join(script_dir, "feather_astroviper_runner.py")
            if not os.path.isfile(runner_path):
                raise RuntimeError(f"Runner script not found: {runner_path}")
            subprocess.run([
                "python3", runner_path,
                "--imagename", imagename,
                "--highres", highres,
                "--lowres", lowres,
                "--sdfactor", str(sdfactor),
                "--outformat", outformat,
                "--ncores", str(ncores),
                "--maxmem", str(maxmem)
            ], check=True)
        except subprocess.CalledProcessError as e:
            raise RuntimeError(
                f"Failed to run astroviper feather subprocess: {e}"
            )
    else:
        raise ValueError(
            f"Value method={method} not supported; method must be either "
            "'casa' or 'astroviper'"
        )

    """
    def feather_casa6(
        imagename, highres, lowres, effdishdiam, lowpassfiltersd, sdfactor
    ):
        from casatools import imager 
        imFea=imager( )
        try:
            imFea.setvp(dovp=True)
            imFea.setsdoptions(scale=sdfactor)
            imFea.feather(image=imagename,highres=highres,lowres=lowres,
                          effdishdiam=effdishdiam,  lowpassfiltersd=lowpassfiltersd)
        finally:
            imFea.done( )
            del imFea

    def feather_radps(
        imagename, highres, lowres, sdfactor, ncores, maxmem
    ):
        try:
            viper_client = None
            import traceback
            from astroviper.imaging import feather as avfeather
            from toolviper.dask.client import local_client
            log_params = {'log_level':'DEBUG'}
            worker_log_params = {'log_level':'DEBUG'}
            viper_client = local_client(
                cores=ncores, memory_limit=f"{maxmem}GiB",
                log_params=log_params, worker_log_params=worker_log_params
            )
            avfeather(
                outim={"name": imagename, "format": outformat}, highres=highres,
                lowres=lowres, sdfactor=sdfactor,
            )
        except ModuleNotFoundError as exc:
            tb = traceback.format_exc()
            raise(
                RuntimeError(
                    str(exc) + 
                    " astroviper must be installed to use this version of feather\n"
                    + tb
                )
            )
        finally:
            if viper_client:
                viper_client.shutdown()

    # run feather in a different process to avoid conflicts between cas6's casacore
    # library and xradio's/python-casacore's casacore library. Each process starts
    # with a clean memory space.
    # casalog.origin('feather')
    ctx = get_context("spawn")
    if method.lower() == "casa":
        p = ctx.Process(
            target=feather_casa6,
            kwargs={
                "imagename": imagename, "highres": highres, "lowres": lowres,
                "effdishdiam": effdishdiam,
                "lowpassfiltersd": lowpassfiltersd, "sdfactor": sdfactor
            }
        )
    elif method.lower() == "astroviper":
        p = ctx.Process(
            target=feather_radps,
            kwargs={
                "imagename": imagename, "highres": highres, "lowres": lowres,
                "sdfactor": sdfactor, "ncores": ncores, "maxmem": maxmem
            }
        )
    else:
        raise ValueError(
            f"Value method={method} not supported; method must be either "
            "'casa' or 'astroviper'"
        )
    p.start()
    p.join()
    """
