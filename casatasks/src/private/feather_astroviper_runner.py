# feather_astroviper_runner.py
import argparse
from astroviper.imaging import feather as avfeather
from toolviper.dask.client import local_client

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
        """
        print( 
            f'avfeather(outim={{"name": {args.imagename}, "format": {args.outformat}, "overwrite": False}}, '
            f'highres={args.highres}, '
            f'lowres={args.lowres}, '
            f'sdfactor={args.sdfactor}'
        )
        """
        # remove format when astroviper upgraded, feather only writes zarr
        zarr_file, overwrite = (
            (args.imagename, False) if args.outformat == "zarr"
            else (args.outformat + ".zarr.tmp", True)
        )
        avfeather(
            outim={"name": zarr_file, "format": "zarr", "overwrite": overwrite},
            highres=args.highres,
            lowres=args.lowres,
            sdfactor=args.sdfactor
        )
        if args.outformat == "casa":
            from xradio.image import read_image, write_image
            import shutil
            xds = read_image(zarr_file)
            # FIXME uncomment when done debugging
            # shutil.rmtree(zarr_file)
            write_image(xds, args.imagename, out_format="casa")
    finally:
        viper_client.shutdown()

if __name__ == "__main__":
    main()
