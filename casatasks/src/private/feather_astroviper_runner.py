# feather_astroviper_runner.py
#
# This is a stand alone script for running astroviper feather.
# It is launched by task_feather.py.
# This design is necessary because one cannot import both casa6 
# modules and RADPS modules in the same python session because
# there will be collisions between casa6 casacore libraries and
# python-casacore libraries used by xradio. The only way to
# avoid that and meet the requirement that casa6 feather must
# be able to run both feather versions to launch a seperate
# subprocess that runs the RADPS version.

import argparse

try:
    from astroviper.imaging import feather as avfeather
    from toolviper.dask.client import local_client
except ModuleNotFoundError as e:
    raise ModuleNotFoundError(
        "Could not find module toolviper or astrovioper. These must be "
        "installed to run the RADPS version of feather. Message of caught "
        f"exception: {e.msg}"
    )

def main():
    parser = argparse.ArgumentParser(description="Run astroviper feather process in isolation.")
    parser.add_argument("--imagename", required=True)
    parser.add_argument("--highres", required=True)
    parser.add_argument("--lowres", required=True)
    parser.add_argument("--sdfactor", type=float, required=True)
    parser.add_argument("--outformat", required=True)
    parser.add_argument("--ncores", type=int, required=True)
    parser.add_argument("--maxmem", type=float, required=True)  # in GiB

    args = parser.parse_args()

    viper_client = local_client(
        cores=args.ncores,
        memory_limit=f"{args.maxmem}GiB",
        log_params={"log_level": "DEBUG"},
        worker_log_params={"log_level": "DEBUG"}
    )
    try:
        # FIXME remove format when astroviper upgraded, feather only writes zarr,
        # for now it is required in the current astroviper release
        zarr_file, overwrite = (
            (args.imagename, False) if args.outformat == "zarr"
            else (args.imagename + ".zarr.tmp", True)
        )
        avfeather(
            outim={"name": zarr_file, "format": "zarr", "overwrite": overwrite},
            highres=args.highres,
            lowres=args.lowres,
            sdfactor=args.sdfactor
        )
        if args.outformat == "casa":
            xds = read_image(zarr_file)
            from toolviper.utils import logger
            logger.info(f"write casa image {args.imagename}")
            from xradio.image import read_image, write_image
            write_image(xds, args.imagename, out_format="casa")
            logger.debug(f"rmeove {zarr_file}")
            # The delete must happen after the casa image is written, because
            # values in the xds are references to values in the zarr file. So,
            # deleting the zarr file means the xds will be corrupt
            import shutil
            # DEBUG ensure next line is uncommented when when done debugging
            shutil.rmtree(zarr_file)
    finally:
        viper_client.shutdown()

if __name__ == "__main__":
    main()
