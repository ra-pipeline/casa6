"""Script to extract and print the telescope (observatory) name from a CASA measurement set.

This script uses the CASA task `listobs` to generate a summary file from a measurement set,
then parses that file to find and display the telescope name associated with the observation.

Usage:
    python getTelescope.py -i <input_measurement_set>

The script requires the CASA environment to be properly set up and accessible.
"""

from casatasks import listobs
import casatools
import sys
import os
import argparse

def get_observation_name(data):
    """
    Extract and print the telescope (observatory) name from a CASA measurement set.

    Parameters
    ----------
    data : str
        The path to the input measurement set (CASA dataset).

    Returns
    -------
    None

    Notes
    -----
    This function runs the CASA `listobs` task to generate a summary file named
    "getTelescope.out". It then reads through this file to find the line containing
    "Observation:" which typically includes the telescope name. After extraction,
    the temporary summary file is removed to keep the workspace clean.
    """
    # Use listobs to create a summary file of the measurement set metadata
    listobs(vis=data, listfile="getTelescope.out")
    # Open the generated summary file and search for the telescope name line
    with open ("getTelescope.out", "r") as fout:
        for line in fout:
            if "Observation:" in line:
                print("--------")
                print(line)
                print("Dataset: ", data)
                print("--------")

    # Remove the temporary summary file to avoid clutter
    os.remove("getTelescope.out")

if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", help='name of input table to read', required=True)

    args, unknownArgs = parser.parse_known_args()
    print(args)
    
    input_table = ''
    if args.input is not None:
        input_table = args.input
    else:
        print('Please provide the name of a dataset')
        sys.exit()

    try:
        get_observation_name(input_table)
    except:
        print('Cannot get the name of Observatory')
        traceback.print_exc()
