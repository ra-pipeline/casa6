"""Module for selecting rows from a CASA table using TAQL and saving the selection to a new table.

This script allows users to select a limited number of rows from a CASA table using the Table Query Language (TAQL)
and save the resulting selection to a new output table. It is useful for extracting subsets of data from large tables
for further analysis or testing.

TAQL Documentation:
https://casacore.github.io/casacore-notes/199.html
https://casa.nrao.edu/docs/CasaRef/table.taql.html
https://casa.nrao.edu/aips2_docs/notes/199/node3.html

Usage:
    Run the script with an input table name and optionally specify output table name and number of rows to select.
"""

import argparse
import os
import traceback
from casatools import table
############################################################
##
##
## TAQL Documentation:
## https://casacore.github.io/casacore-notes/199.html
## https://casa.nrao.edu/docs/CasaRef/table.taql.html
## https://casa.nrao.edu/aips2_docs/notes/199/node3.html
##
##
############################################################

def set_taql_query(itable, otable = None, lrows='2', overwrite = False):
    '''Select the limit of rows to keep from an input table and copy them to an output table

    Parameters:
    -----------
    itable : str
        Name of the input CASA table to select rows from.
    otable : str, optional
        Name of the output table to create. If None, defaults to input table basename + '_OUT'.
    lrows : str or int, optional
        Number of rows to select from the input table. Default is '2'.
    overwrite : bool, optional
        Whether to overwrite the output table if it already exists. Default is False.

    Returns:
    --------
    None
        The function creates a new CASA table containing the selected rows.

    Notes:
    ------
    This function uses the Table Query Language (TAQL) to select rows from the input table.
    It copies the selection to a new table if the selection is non-empty.
    If the output table exists and overwrite is False, the function will not overwrite it.

    TAQL Documentation:
    https://casacore.github.io/casacore-notes/199.html
    https://casa.nrao.edu/docs/CasaRef/table.taql.html
    https://casa.nrao.edu/aips2_docs/notes/199/node3.html
    '''

    if otable is None:
        otable = os.path.basename(itable) + '_OUT'

    tb=table()
    
    # TaQL query command 
    selq="SELECT from "+itable+" LIMIT "+ str(lrows)
    #selq="SELECT from "+msfile+" WHERE FLAG_ROW==TRUE && NOT ALL(FLAG)==TRUE LIMIT 10"
    
    # Open the table
    try:
        tb.open(itable, nomodify=True)
        print('Running TaQL selection on {}'.format(itable))
        print('Original table has {} rows'.format(tb.nrows()))
    
        # Query the table. It returns an instance of the tb tool
        seltbl = tb.taql(selq)
        nrow = seltbl.nrows()
        print('Selection has {} rows'.format(nrow))
        
        if (nrow > 0):
            if os.path.exists(otable) and overwrite == False:
                print('ERROR: Output table {} already exist. Will not overwrite it'.format(otable))
                return
                #os.system('rm -rf '+outtable)
                
            print('Saving selection to {}'.format(otable))
            out = seltbl.copy(otable,deep=True,valuecopy=True)
            out.close() 
        else:
            print('ERROR: {} has {} rows. Will not write to {}'.format(itable,nrow, otable))
            return
    #        seltbl.flush()
               
    finally:
        tb.close()
        seltbl.close()
        del seltbl

if __name__ == "__main__":
    
    # Parse command-line arguments
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", help='name of input table to read select from', required=True)
    parser.add_argument("-o", "--output",help='name of output table to create', required=False)
    parser.add_argument("-n", "--nrows",help="number of rows to save in output", required=False)
     
    args, unknownArgs = parser.parse_known_args()
    print(args)
    
    # Assign input table from arguments; exit if not provided
    input_table = ''
    if args.input is not None:
        input_table = args.input
    else:
        print('Please provide the name of a CASA table')
        import sys
        sys.exit()
    
    # Set default output table name if not provided
    output_table = os.path.basename(input_table) + '_OUT'
    if args.output is not None:
        output_table = args.output
         
    # Set default number of rows to select if not provided
    limit_rows = '2'
    if args.nrows is not None:
        limit_rows = str(args.nrows)
             
    # Attempt to run the selection; print traceback on failure
    try:
        set_taql_query(input_table, output_table, limit_rows)
    except:
        print('Cannot create output TaQL table')
        traceback.print_exc()
