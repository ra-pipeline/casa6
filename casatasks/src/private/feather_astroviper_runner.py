import argparse

if __name__ == "__main__":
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
    print("**** in runner")
    try:
        import sys
        print(sys.argv)
        parser = argparse.ArgumentParser(description="Run astroviper feather process in isolation.")
        parser.add_argument("--imagename", required=True)
        parser.add_argument("--highres", required=True)
        parser.add_argument("--lowres", required=True)
        parser.add_argument("--sdfactor", type=float, required=True)
        parser.add_argument("--outformat", required=True)
        parser.add_argument("--ncores", type=int, required=True)
        parser.add_argument("--maxmem", type=float, required=True)  # in GiB
        args = parser.parse_args()
        imagename = args.imagename
        highres = args.highres
        lowres = args.lowres
        sdfactor = args.sdfactor
        outformat = args.outformat
        ncores = args.ncores
        maxmem = args.maxmem
 
        print("*** imagename", imagename)
        print("*** highres", highres)
        print("*** lowres", lowres)
        print("*** sdfactor", sdfactor)
        print("*** outformat", outformat)
        print("*** ncores", ncores)
        print("*** maxmem", maxmem)
    except Exception as e:
        print(f"error parsing args {d}")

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
        from toolviper.dask import local_client, get_client
        import toolviper.utils.logger as logger
    except ModuleNotFoundError as e:
        raise RuntimeError(module_msg.format("toolviper", str(e)))

    print(f"using cores={ncores} when creating local_client()")
    print(f"using memory_limit={maxmem}GiB when creating local_client()")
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
        #   (str(round((psutil.virtual_memory().available / (1024**2)) / cores)), "MB")
        client = local_client(
            cores=ncores,
            memory_limit=f"{maxmem}GiB",
            log_params={"log_level": "DEBUG"},
            worker_log_params={"log_level": "DEBUG"}
        )
        print("client started")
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
        if internal_cluster:  # Don't close the cluster if user created it.
            logger.info("Shutting down client " + str(client))
            cluster.close()
            print("client before shutdown()", str(client))
            client.shutdown()
            client.close()
    print("normal exit of feather")


