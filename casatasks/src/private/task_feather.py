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
    if method.lower() == "casa":
        from casatasks import casalog
        casalog.origin('feather')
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
    elif method.lower() == "astroviper":
        try:
            from astroviper.imaging import feather as avfeather
            from toolviper.dask.client import local_client
        except ModuleNotFoundError as e:
            raise RuntimeError(
                "Missing or incomplete install of module astroviper. "
                "This module must be installed to use astroviper.imaging.feather. "
                "The caught exception is " + str(e)
            )

        print(f"using cores={ncores} when creating local_client()")
        print(f"using memory_limit={maxmem}GiB when creating local_client()")
        viper_client = local_client(
            cores=ncores,
            memory_limit=f"{maxmem}GiB",
            log_params={"log_level": "DEBUG"},
            worker_log_params={"log_level": "DEBUG"}
        )
        try:
            zarr_file, overwrite = (
                (imagename, False) if outformat == "zarr"
                else (imagename + ".zarr.tmp", True)
            )
            avfeather(
                outim={"name": zarr_file, "overwrite": overwrite},
                highres=highres,
                lowres=lowres,
                sdfactor=sdfactor
            )
            if outformat == "casa":
                print("**** 0")
                from xradio.image import read_image, write_image
                print("***** 1")
                xds = read_image(zarr_file)
                print("***** 10")
                from toolviper.utils import logger
                print("***** 11")
                logger.info(f"write casa image {imagename}")
                print("***** 12")
                print("***** 2")
                write_image(xds, imagename, out_format="casa")
                logger.debug(f"rmeove {zarr_file}")
                print("***** 3")
                # The delete must happen after the casa image is written, because
                # values in the xds are references to values in the zarr file. So,
                # deleting the zarr file means the xds will be corrupt
                import shutil
                # DEBUG ensure next line is uncommented when when done debugging
                print("***** 4")
                shutil.rmtree(zarr_file)
                print("***** 5")
        finally:
            if viper_client:
                print("shutdown viper client")
                viper_client.shutdown()
                print("done shutdown viper client")
    
    """
           try:
            script_dir = os.path.dirname(__file__)
            runner_path = os.path.join(script_dir, "feather_astroviper_runner.py")
            if not os.path.isfile(runner_path):
                raise RuntimeError(f"Runner script not found: {runner_path}")
            import subprocess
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
    print("normal exit of casatasks.feather")
