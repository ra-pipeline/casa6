from casatasks import listobs
import casatools
import sys
import os
import argparse
import traceback

def get_observation_name(data):
    """
    Runs the CASA 'listobs' task on the provided dataset and prints lines containing the observation name.

    This function generates a temporary file 'getTelescope.out' by running 'listobs' on the input dataset.
    It then searches for lines containing 'Observation:' in the output file, prints them along with the dataset name,
    and finally removes the temporary output file.

    Args:
        data (str): The path to the input dataset (visibility table) to analyze.
    """
    listobs(vis=data, listfile="getTelescope.out")
    # check for the Telescope used here
    with open("getTelescope.out", "r") as fout:
        for line in fout:
            if "Observation:" in line:
                print("--------")
                print(line)
                print("Dataset: ", data)
                print("--------")

    os.remove("getTelescope.out")


"""
Command-line interface for extracting the observation name from a CASA dataset.

This script accepts an input table (CASA visibility dataset) via the '-i' or '--input' argument,
and prints the observation name(s) found in the dataset using the get_observation_name function.
If the input is missing or an error occurs, an error message is printed.
"""

if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-i", "--input", help="name of input table to read", required=True
    )

    args, unknownArgs = parser.parse_known_args()
    print(args)

    input_table = ""
    if args.input is not None:
        input_table = args.input
    else:
        print("Please provide the name of a dataset")
        sys.exit()

    try:
        get_observation_name(input_table)
    except Exception:
        print("Cannot get the name of Observatory")
        traceback.print_exc()
