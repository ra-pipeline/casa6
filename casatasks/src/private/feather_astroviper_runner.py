import argparse
module_msg = (
    "Missing or incomplete install of module {}. "
    "This module must be installed to use astroviper.imaging.feather. "
    "The caught exception is {}"
)
try:
    from toolviper.dask import local_client, get_client
    import toolviper.utils.logger as logger
except ModuleNotFoundError as e:
    print("thrown in runner", str(e))
    raise RuntimeError(module_msg.format("toolviper", str(e)))

try:
    # version >=0.0.18 and < 0.0.26
    from astroviper.imaging import feather as avfeather
except ModuleNotFoundError as e:
    # version >=0.0.26
    from astroviper.distributed.imaging import feather as avfeather
except ModuleNotFoundError as e:
        raise RuntimeError(module_msg.format("astroviper", str(e)))
def astroviper_feather(
    imagename, highres, lowres, sdfactor, outformat, ncores, maxmem,
    subprocess
):
    for var, name in zip(
        [sdfactor, ncores, maxmem], ["sdfactor", "ncores", "maxmem"]
    ):
        if var <= 0:
            raise ValueError(f"{name} must be >0")
    if outformat not in ["casa", "zarr"]:
        raise ValueError("outformat must be either casa or zarr")

    logger.info(f"are we running as a subprocess? {str(subprocess)}")
    client = get_client()
    if client:
        logger.info("Client already exists: " + str(client))
        logger.info("Dashboard link: " + str(client.dashboard_link))
        cluster = client.cluster
        internal_cluster = False
    else:
        # The default toolviper cluster parameters are:
        # cores = multiprocessing.cpu_count()
        # memory_limit = "".join(
        #   (str(round((psutil.virtual_memory().available / (1024**2)) / cores)), "MB")

        client = local_client(
            cores=ncores,
            memory_limit=f"{maxmem}GiB",
            log_params={"log_level": "DEBUG"},
            worker_log_params={"log_level": "DEBUG"}
        )
        cluster = client.cluster
        internal_cluster = True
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

if __name__ == "__main__":
    """
    --imagename: str name of output image. required
    --highres: str name of high res (interferometer) input image. required
    --lowres: str name of low res (single dish) input image. required
    --sdfactor float value of scaling factor (often 1). required
    --outformat str format of output image, eitehr "casa" or "zarr". required
    --ncores int number of cores to use for parallel processing, use 1 for serial. required
    --maxmem float maximum memory constraint for each worker. required
    --subprocess bool indicates if running as a subprocess, set it if and
      only if you have launched the script as a subprocess
    """

    """
    outformat = "casa"
    imagename="my_feather_av.im"
    highres="/export/data_2/dmehring/casatestdata-sparse/image/interferometer_model.im"
    lowres="/export/data_2/dmehring/casatestdata-sparse/image/single_dish_model.im"
    method="astroviper"
    ncores = 1
    maxmem = 8
    sdfactor = 1
    """
    parser = argparse.ArgumentParser(description="Run astroviper feather process in isolation.")
    parser.add_argument("--imagename", required=True)
    parser.add_argument("--highres", required=True)
    parser.add_argument("--lowres", required=True)
    parser.add_argument("--sdfactor", type=float, required=True)
    parser.add_argument("--outformat", required=True)
    parser.add_argument("--ncores", type=int, required=True)
    parser.add_argument("--maxmem", type=float, required=True)  # in GiB
    parser.add_argument(
        '--subprocess', action='store_true',
        help="Inicates if being run as a subprocess. Pass if and only "
            "if this is being launched as a subprocess (default: False)"
    )
    args = parser.parse_args()
    imagename = args.imagename
    highres = args.highres
    lowres = args.lowres
    sdfactor = args.sdfactor
    outformat = args.outformat
    ncores = args.ncores
    maxmem = args.maxmem
    subprocess = args.subprocess
    print("*** subprocess?", subprocess)
    astroviper_feather(
        imagename, highres, lowres, sdfactor, outformat,
        ncores, maxmem, subprocess
    )
