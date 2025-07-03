import os
from casatasks import casalog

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
        """
        module_msg = (
            "Missing or incomplete install of module {}. "
            "This module must be installed to use astroviper.imaging.feather. "
            "The caught exception is {}"
        )
        try:
            from astroviper.imaging import feather as avfeather
        except ModuleNotFoundError as e: 
            raise RuntimeError(module_msg.format("astroviper", str(e)))                
        try:
            # from toolviper.dask import local_client, get_client
            import toolviper.utils.logger as logger
        except ModuleNotFoundError as e:
            raise RuntimeError(module_msg.format("toolviper", str(e)))

        print(f"using cores={ncores} when creating local_client()")
        print(f"using memory_limit={maxmem}GiB when creating local_client()")
        """
        """
        client = get_client()
        if client is not None:
            logger.info("Client already exists: " + str(client))
            logger.info("Dashboard link: " + str(client.dashboard_link))
            cluster = client.cluster
            internal_cluster = False
        else:
            # The default toolviper cluster parameters are:
            # cores = multiprocessing.cpu_count()
            # memory_limit = "".join(
            #    (str(round((psutil.virtual_memory().available / (1024**2)) / cores)), "MB")
            client = local_client(
                cores=ncores,
                memory_limit=f"{maxmem}GiB",
                log_params={"log_level": "DEBUG"},
                worker_log_params={"log_level": "DEBUG"}
            )
            print("client started")
            cluster = client.cluster
            internal_cluster = True
        """
        """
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
                logger.info(f"write casa image {imagename}")
                print("***** 12")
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
            # pass
            if internal_cluster:  # Don't close the cluster if user created it.
                logger.info("Shutting down client " + str(client))
                cluster.close()
                 print("client before shutdown()", str(client))
                client.shutdown()
                client.close()
        """
        """
        result = None
        try:
            script_dir = os.path.dirname(__file__)
            runner_path = os.path.join(script_dir, "feather_astroviper_runner.py")
            if not os.path.isfile(runner_path):
                raise RuntimeError(f"Runner script not found: {runner_path}")
            import subprocess
            subprocess.run(
                [
                    "python3", runner_path,
                    "--imagename", imagename,
                    "--highres", highres,
                    "--lowres", lowres,
                    "--sdfactor", str(sdfactor),
                    "--outformat", outformat,
                    "--ncores", str(ncores),
                    "--maxmem", str(maxmem),
                    "--subprocess"
            ], check=True, stderr=subprocess.PIPE, text=True
        )
        except subprocess.CalledProcessError as e:
            guess = (
                "The output suggests you may have an incomplete install of {}\n"
                "or that it is not installed. It must be to run astroviper.imaging.feather"
            )
            tv = "toolviper"
            av = "astroviper"
            bad_module = tv if e.stderr.count(tv) else av if e.stderr.count(tv) else None
            guess_msg = "" if bad_module is None else guess.format(bad_module)
            msg = (
                f"\n{guess_msg}Failed to run astroviper feather subprocess: {e}\n"
                f"\n{runner_path} stdout: {e.stdout}\n"
                f"\n{runner_path} stderr: {e.stderr}"
            )
            raise RuntimeError(msg)
        """
        """
        # segfaults
        try:
            from toolviper.dask import get_client
        except ModuleNotFoundError as e:
            raise RuntimeError(module_msg.format("toolviper", str(e)))
        _astroviper_feather(
            imagename, highres, lowres, sdfactor, outformat, ncores,
            maxmem, get_client()
        )
        """
        # multiprocessing works
        global feather_module_msg
        feather_module_msg = (
            "Missing or incomplete install of module {}. "
    	    "This module must be installed to use astroviper.imaging.feather. "
    	    "The caught exception is {}"
        )
        """
        try:
            from toolviper.dask import get_client
        except ModuleNotFoundError as e:
            raise RuntimeError(feather_module_msg.format("toolviper", str(e)))
        """
        from multiprocessing import Process, Queue
        q = Queue()
        p = Process(
            target=_astroviper_feather, args=(
                imagename, highres, lowres, sdfactor, outformat, ncores,
                maxmem, q
            )
        )
        p.start()
        p.join()
        result = q.get()
        if isinstance(result, Exception):
            raise result

    else:
        raise ValueError(
            f"Value method={method} not supported; method must be either "
            "'casa' or 'astroviper'"
        )


def _astroviper_feather(
    imagename, highres, lowres, sdfactor, outformat, ncores, maxmem, q=None
):
    try:
        _the_real_thing(
            imagename, highres, lowres, sdfactor, outformat, ncores,
            maxmem, q
        )
        if q:
            q.put(None)
    except Exception as e:
        if q:
            q.put(e)
    
def _the_real_thing(
    imagename, highres, lowres, sdfactor, outformat, ncores, maxmem, q
):
    try:
    	from astroviper.imaging import feather as avfeather
    except ModuleNotFoundError as e: 
        raise RuntimeError(feather_module_msg.format("astroviper", str(e)))
    import toolviper.utils.logger as logger
    """
    for var, name in zip(
        [sdfactor, ncores, maxmem], ["sdfactor", "ncores", "maxmem"]
    ):
        if var <= 0:
            raise ValueError(f"{name} must be >0")
    if outformat not in ["casa", "zarr"]:
        raise ValueError("outformat must be either casa or zarr")
    """
    import toolviper.utils.logger as logger
    # I don't think we can pass a client from one process into
    # another and expect things to work right.
    client = None
    if client:
        logger.info("Client already exists: " + str(client))
        cluster = client.cluster
        internal_cluster = False
    else:
        # The default toolviper cluster parameters are:
        # cores = multiprocessing.cpu_count()
        # memory_limit = "".join(
        #   (str(round((psutil.virtual_memory().available / (1024**2)) / cores)), "MB")
        print("*** starting client") 
        from toolviper.dask import local_client
        client = local_client(
            cores=ncores,
            memory_limit=f"{maxmem}GiB",
            log_params={"log_level": "DEBUG"},
            worker_log_params={"log_level": "DEBUG"}
        )
        print("*** client started") 
        logger.info("Started client: " + str(client))
        cluster = client.cluster
        internal_cluster = True
    logger.info("Dashboard link: " + str(client.dashboard_link))
    try:
        zarr_file, overwrite = (
            (imagename, False) if outformat == "zarr"
            else (imagename + ".zarr.tmp", True)
        )
        print("*** start av_feather")
        avfeather(
            outim={"name": zarr_file, "overwrite": overwrite},
            highres=highres,
            lowres=lowres,
            sdfactor=sdfactor
        )
        print("*** done av_feather")
        if outformat == "casa":
            from xradio.image import read_image, write_image
            xds = read_image(zarr_file)
            logger.info(f"write casa image {imagename}")
            write_image(xds, imagename, out_format="casa")
            logger.debug(f"rmeove {zarr_file}")
            # The delete must happen after the casa image is written, because
            # values in the xds are references to values in the zarr file. So,
            # deleting the zarr file means the xds will be corrupt
            import shutil
            # DEBUG ensure next line is uncommented when when done debugging
            shutil.rmtree(zarr_file)
    finally:
        if internal_cluster:  # Don't close the cluster if user created it.
            logger.info("Shutting down client " + str(client))
            cluster.close()
            client.shutdown()
            client.close()

