import os
import sys
import math
import shutil
import string
import time
import numpy as np
import math

from casatools import table
# Most of this helper file is about table operations. The ms and image tools are used
# only for a couple of functions (for which there might be a better place)
from casatools import ms, image

tb_local = table()
tb_local2 = table()
ms_local = ms()
image_local = image()

"""
A set of common helper functions for unit tests in CASA:

Provides:
    - compTables: compare two CASA tables column-by-column with numeric or structural tolerance.
    - compVarColTables: compare a variable column between two CASA tables.
    - DictDiffer: a class to compute and categorize differences between Python dictionaries.
    - verifyMS: function to verify the structure of spectral windows and channels in a Measurement Set.
    - createInput: save a string command into a test input file.
    - calculateHanning: perform Hanning smoothing over data arrays.
    - getTileShape: extract tile shape for a column from data manager metadata.
    - checkwithtaql: run TAQL query and report number of selected rows.
    - compImages / compMS: compare image or visibility statistics (e.g., flux, rms, mean, amp).
"""

def phasediffabsdeg(c1, c2):
    """
    Compute the absolute phase difference between two complex numbers in degrees.

    This function calculates the difference in phase angles between two complex numbers
    and returns the result in degrees. If either input is a real number (i.e., has no
    imaginary component), it returns zero, as the phase difference of real numbers is always zero.

    Args:
        c1 (complex): The first complex number.
        c2 (complex): The second complex number.

    Returns:
        float: The absolute phase difference between `c1` and `c2` in degrees. Returns 0.0
               if either input is a real number.

    Raises:
        ValueError: If the inputs are not valid complex numbers.
    """
    try:
        a = c1.imag
        a = c2.imag
    except:
        print("Phase difference of real numbers is always zero.")
        return 0.

    a = math.atan2(c1.imag, c1.real)
    b = math.atan2(c2.imag, c2.real)
    diff = abs(a-b)
    if diff>np.pi:
        diff = 2*np.pi - diff
    return diff/np.pi*180. # (degrees)

def compTables(referencetab, testtab, excludecols, tolerance=0.001, mode="percentage", startrow = 0, nrow = -1, rowincr = 1):
    """
    Compares columns from two tables and verifies if they match within specified tolerances.

    This function compares corresponding columns in two tables (`referencetab` and `testtab`)
    while ignoring columns listed in `excludecols`. It evaluates the differences based on the
    specified `mode` (e.g., "percentage", "absolute", "phaseabsdeg") and tolerance. It checks
    data types like float, int, string, and list/array, and reports discrepancies.

    Args:
        referencetab (str): Path to the reference table file.
        testtab (str): Path to the test table file.
        excludecols (list of str): List of column names to exclude from comparison.
        tolerance (float, optional): Tolerance level for comparison. Default is 0.001.
        mode (str, optional): Comparison mode. Can be "percentage", "absolute", or "phaseabsdeg". Default is "percentage".
        startrow (int, optional): Starting row index for comparison. Default is 0.
        nrow (int, optional): Number of rows to compare. Default is -1, which means all rows.
        rowincr (int, optional): Row increment for comparison. Default is 1.

    Returns:
        bool: `True` if all compared columns match within the specified tolerance, `False` otherwise.

    Notes:
        - Handles comparison of columns with different data types including lists and numpy arrays.
        - For "phaseabsdeg" mode, ensure that `phasediffabsdeg` function is defined.

    Example:
        >>> compTables('ref.tbl', 'test.tbl', ['WEIGHT'], tolerance=0.01, mode='absolute')
    """
    rval = True

    # Open the reference table
    tb_local.open(referencetab)
    cnames = tb_local.colnames()

    # Open the test table
    tb_local2.open(testtab)

    try:
        # Iterate over all columns in the reference table
        for c in cnames:
            if c in excludecols:
                continue
            
            print("\nTesting column " + c)
            
            # Get column data from both tables
            a = 0
            try:
                a = tb_local.getcol(c,startrow=startrow,nrow=nrow,rowincr=rowincr)
            except:
                rval = False
                print('Error accessing column ', c, ' in table ', referencetab)
                print(sys.exc_info()[0])
                break

            b = 0
            try:
                b = tb_local2.getcol(c,startrow=startrow,nrow=nrow,rowincr=rowincr)
            except:
                rval = False
                print('Error accessing column ', c, ' in table ', testtab)
                print(sys.exc_info()[0])
                break

            if not (len(a)==len(b)):
                print('Column ',c,' has different length in tables ', referencetab, ' and ', testtab)
                print(a)
                print(b)
                rval = False
                break
            else:
                differs = False
                # Compare values according to their data type and chosen mode
                if not (a==b).all():
                    for i in range(0,len(a)):
                        if (isinstance(a[i],float)):
                            if ((mode=="percentage") and not math.isclose(a[i], b[i], rel_tol=tolerance)) or ((mode=="absolute") and not math.isclose(a[i], b[i], abs_tol=tolerance)):
                                print("Column " + c + " differs")
                                print("Row=" + str(i))
                                print("Reference file value: " + str(a[i]))
                                print("Input file value: " + str(b[i]))
                                if (mode=="percentage"):
                                    print("Tolerance is {0}%; observed difference was {1} %".format (tolerance * 100, 100*abs(a[i]-b[i])/abs(a[i])))
                                    rval = math.isclose(a[i], b[i], rel_tol=tolerance)
                                else:
                                    print("Absolute tolerance is {0}; observed difference: {1}".format (tolerance, (abs(a[i]-b[i]))))
                                    rval = math.isclose(a[i], b[i], abs_tol=tolerance)
                                differs = True
                                break
                        elif (isinstance(a[i],int) or isinstance(a[i],np.int32)):
                            if not math.isclose(a[i], b[i], abs_tol=tolerance):
                                print("Column " + c + " differs")
                                print("Row=" + str(i))
                                print("Reference file value: " + str(a[i]))
                                print("Input file value: " + str(b[i]))
                                rval = math.isclose(a[i], b[i], abs_tol=tolerance)
                                differs = True
                                break
                        elif (isinstance(a[i],str) or isinstance(a[i],np.bool_)):
                            if not (a[i]==b[i]):
                                print("Column " + c + " differs")
                                print("Row=" + str(i))
                                print("Reference file value: " + str(a[i]))
                                print("Input file value: " + str(b[i]))
                                if (mode=="percentage"):   
                                    print("tolerance in % should be " + str(100*abs(a[i]-b[i])/abs(a[i])))
                                else:
                                    print("absolute tolerance should be " + str(abs(a[i]-b[i])))
                                differs = True
                                rval = False
                                break
                        elif (isinstance(a[i],list)) or (isinstance(a[i],np.ndarray)):
                            for j in range(0,len(a[i])):
                                if differs: break
                                if ((isinstance(a[i][j],float)) or (isinstance(a[i][j],int))):
                                    if ((mode=="percentage") and not math.isclose(a[i][j], b[i][j], rel_tol=tolerance)) or ((mode=="absolute") and not math.isclose(a[i][j], b[i][j], abs_tol=tolerance)):
                                        print("Column " + c + " differs")
                                        print("(Row,Element)=(" + str(j) + "," + str(i) + ")")
                                        print("Reference file value: " + str(a[i][j]))
                                        print("Input file value: " + str(b[i][j]))
                                        if (mode=="percentage"):
                                            print("Tolerance in % should be " + str(100*abs(a[i][j]-b[i][j])/abs(a[i][j])))
                                            rval = math.isclose(a[i], b[i], rel_tol=tolerance)
                                        else:
                                            print("Absolute tolerance should be " + str(abs(a[i][j]-b[i][j])))
                                            rval = math.isclose(a[i], b[i], abs_tol=tolerance)
                                        differs = True
                                        break
                                elif (isinstance(a[i][j],list)) or (isinstance(a[i][j],np.ndarray)):
                                    it = range(0,len(a[i][j]))
                                    if mode=="percentage":
                                        diff = np.abs(np.subtract(a[i][j], b[i][j])) > tolerance * np.abs(a[i][j])
                                        it = np.where(diff)[0]
                                    elif (mode=="absolute"):
                                        diff = np.abs(np.subtract(a[i][j], b[i][j])) > tolerance
                                        it = np.where(diff)[0]
                                    for k in it:
                                        if differs: break
                                        if ( ((mode=="percentage") and (abs(a[i][j][k]-b[i][j][k]) > tolerance*abs(a[i][j][k]))) \
                                                 or ((mode=="absolute") and (abs(a[i][j][k]-b[i][j][k]) > tolerance)) \
                                                 or ((mode=="phaseabsdeg") and (phasediffabsdeg(a[i][j][k],b[i][j][k])>tolerance)) \
                                                 ):
                                            print("Column " + c + " differs")
                                            print("(Row,Channel,Corr)=(" + str(k) + "," + str(j) + "," + str(i) + ")")
                                            print("Reference file value: " + str(a[i][j][k]))
                                            print("Input file value: " + str(b[i][j][k]))
                                            if (mode=="percentage"):
                                                print("Tolerance in % should be " + str(100*abs(a[i][j][k]-b[i][j][k])/abs(a[i][j][k])))
                                            elif (mode=="absolute"):
                                                print("Absolute tolerance should be " + str(abs(a[i][j][k]-b[i][j][k])))
                                            elif (mode=="phaseabsdeg"):
                                                print("Phase tolerance in degrees should be " + str(phasediffabsdeg(a[i][j][k],b[i][j][k])))
                                            else:
                                                print("Unknown comparison mode: ",mode)
                                            differs = True
                                            rval = False
                                            break
                        else:
                            print("Unknown data type: ",type(a[i]))
                            differs = True
                            rval = False
                            break

                if not differs: print("Column " + c + " PASSED")
    finally:
        tb_local.close()
        tb_local2.close()

    return rval


def compVarColTables(referencetab, testtab, varcol, tolerance=0.):
    """
    Compares a variable column from two tables to ensure they match within a specified tolerance.

    This function compares a specific variable column (`varcol`) from two tables (`referencetab` and `testtab`).
    It checks if the columns are variable columns and if the number of rows matches between the two tables.
    If a tolerance is provided, it verifies that the values in the column match within this tolerance.
    If no tolerance is specified, it checks for exact equality.

    Args:
        referencetab (str): Path to the reference table file.
        testtab (str): Path to the test table file.
        varcol (str): The name of the column to compare.
        tolerance (float, optional): Tolerance level for comparing numeric values. Default is 0.0, which implies exact equality.

    Returns:
        bool: `True` if the variable column matches within the specified tolerance, `False` otherwise.

    Example:
        >>> compVarColTables('ref_table.csv', 'test_table.csv', 'variable_column', tolerance=0.01)
        ERROR: Column variable_column of ref_table.csv and test_table.csv do not agree within tolerance 0.01
        False

    Notes:
        - The function assumes that both tables have the same structure and are accessible via a method to open them, retrieve column data, and check if a column is a variable column.
        - For lists or arrays within the column, the comparison is performed element-wise.
        - If `tolerance` is set to 0, the function checks for exact equality.
    """
    retval = True

    # Open the reference table
    tb_local.open(referencetab)
    cnames = tb_local.colnames()

    # Open the test table
    tb_local2.open(testtab)
    col = varcol
    # Ensure the column is variable in both tables
    if tb_local.isvarcol(col) and tb_local2.isvarcol(col):
        try:
            # Compare each row's content from both tables
            if tb_local.nrows() != tb_local2.nrows():
                print('Length of %s differ from %s, %s!=%s'%(referencetab,testtab,len(rk),len(tk)))
                retval = False
            else:
                for therow in range(tb_local.nrows()):
            
                    rdata = tb_local.getcell(col,therow)
                    tdata = tb_local2.getcell(col,therow)

                    if not rdata.all()==tdata.all():
                        if (tolerance>0.):
                            differs=False
                            for j in range(0,len(rdata)):
                                if ((isinstance(rdata[j],float)) or (isinstance(rdata[j],int))):
                                    if (abs(rdata[j]-tdata[j]) > tolerance*abs(rdata[j]+tdata[j])):
                                        differs = True
                                elif (isinstance(rdata[j],list)) or (isinstance(rdata[j],np.ndarray)):
                                    for k in range(0,len(rdata[j])):
                                        if (abs(rdata[j][k]-tdata[j][k]) > tolerance*abs(rdata[j][k]+tdata[j][k])):
                                            differs = True
                                if differs:
                                    print('ERROR: Column %s of %s and %s do not agree within tolerance %s'%(col,referencetab, testtab, tolerance))
                                    retval = False
                                    break
                        else:
                            print('ERROR: Column %s of %s and %s do not agree.'%(col,referencetab, testtab))
                            print('ERROR: First row to differ is row=%s'%therow)
                            retval = False
                            break
        finally:
            tb_local.close()
            tb_local2.close()
    
    else:
        print('Columns are not varcolumns.')
        retval = False

    if retval:
        print('Column %s of %s and %s agree'%(col,referencetab, testtab))
        
    return retval

class DictDiffer(object):
    """
    Calculate the difference between two dictionaries as:
    (1) items added
    (2) items removed
    (3) keys same in both but changed values
    (4) keys same in both and unchanged values

    Example:
        mydiff = DictDiffer(dict1, dict2)
        mydiff.changed()  # to show what has changed
    """
    def __init__(self, current_dict, past_dict):
        self.current_dict, self.past_dict = current_dict, past_dict
        self.set_current, self.set_past = set(current_dict.keys()), set(past_dict.keys())
        self.intersect = self.set_current.intersection(self.set_past)
    # Return keys that are present in the current dict but not in the past
    def added(self):
        return self.set_current - self.intersect 
    # Return keys that are present in the past dict but not in the current
    def removed(self):
        return self.set_past - self.intersect 
    # Return keys that exist in both but have different values
    def changed(self):
        return set(o for o in self.intersect if self.past_dict[o] != self.current_dict[o])            
    # Return keys that exist in both and have the same values
    def unchanged(self):
        return set(o for o in self.intersect if self.past_dict[o] == self.current_dict[o])


def verifyMS(msname, expnumspws, expnumchan, inspw, expchanfreqs=[], ignoreflags=False):
    """
    Verify the spectral window and channel structure of a Measurement Set (MS).

    Args:
        msname (str): Path to the MS.
        expnumspws (int): Expected number of spectral windows (SPWs).
        expnumchan (int): Expected number of channels in the selected SPW.
        inspw (int): Index of the SPW to examine.
        expchanfreqs (np.ndarray): Optional array of expected channel frequencies.
        ignoreflags (bool): If True, skip validation of the FLAG column.

    Returns:
        list: A list [status, message], where status is a boolean and message is an explanation.
    """
    
    msg = ''
    tb_local.open(msname+'/SPECTRAL_WINDOW')
    nc = tb_local.getcell("NUM_CHAN", inspw)
    nr = tb_local.nrows()
    cf = tb_local.getcell("CHAN_FREQ", inspw)
    tb_local.close()
    # After channel selection/average, need to know the exact row number to check,
    # ignore this check in these cases.
    if not ignoreflags:
        tb_local.open(msname)
        dimdata = tb_local.getcell("FLAG", 0)[0].size
        tb_local.close()
        
    if not (nr==expnumspws):
        msg =  "Found "+str(nr)+", expected "+str(expnumspws)+" spectral windows in "+msname
        return [False,msg]
    if not (nc == expnumchan):
        msg = "Found "+ str(nc) +", expected "+str(expnumchan)+" channels in spw "+str(inspw)+" in "+msname
        return [False,msg]
    if not ignoreflags and (dimdata != expnumchan):
        msg = "Found "+ str(dimdata) +", expected "+str(expnumchan)+" channels in FLAG column in "+msname
        return [False,msg]

    if not (len(expchanfreqs)==0):
        print("Testing channel frequencies ...")
#        print(cf)
#        print(expchanfreqs)
        if not (expchanfreqs.size == expnumchan):
            msg =  "Internal error: array of expected channel freqs should have dimension ", expnumchan
            return [False,msg]
        df = (cf - expchanfreqs)/expchanfreqs
        if not (abs(df) < 1E-8).all:
            msg = "channel frequencies in spw "+str(inspw)+" differ from expected values by (relative error) "+str(df)
            return [False,msg]

    return [True,msg]


def getChannels(msname, spwid, chanlist):
    """
    Retrieve the channel frequencies for a given SPW and channel list.

    Args:
        msname (str): Path to the MS.
        spwid (int): Spectral window ID.
        chanlist (list[int]): List of channel indices.

    Returns:
        np.ndarray: Array of channel frequencies.
    """
    try:
        try:
            tb_local.open(msname+'/SPECTRAL_WINDOW')
        except:
            print('Cannot open table '+msname+'SPECTRAL_WINDOW')
            
        cf = tb_local.getcell("CHAN_FREQ", spwid)
        
        # Get only the requested channels
        b = [cf[i] for i in chanlist]
        selchans = np.array(b)
    
    finally:
        tb_local.close()
        
    return selchans

def get_channel_freqs_widths(msname, spwid):
    """
    Retrieve the frequencies and widths of all channels in a given SPW.

    Args:
        msname (str): Path to the MS.
        spwid (int): Spectral window ID.

    Returns:
        tuple: A tuple of two np.ndarrays (frequencies, widths), one for each channel.
    """

    try:
        spw_table = os.path.join(msname, 'SPECTRAL_WINDOW')
        try:
            tb_local.open(spw_table)
        except RuntimeError:
            print('Cannot open table: {0}').format(spw_table)

        freqs = tb_local.getcell("CHAN_FREQ", spwid)
        widths = tb_local.getcell("CHAN_WIDTH", spwid)

    finally:
        tb_local.close()

    return freqs, widths

def getColDesc(table, colname):
    """
    Retrieve the column descriptor dictionary from a CASA table or MS.

    Args:
        table (str): Path to the table or MS.
        colname (str): Column name to retrieve metadata for.

    Returns:
        dict: Column descriptor, or empty dict if column does not exist.
    """
    coldesc = {}
    try:
        try:
            tb_local.open(table)
            tcols = tb_local.colnames()
            if tcols.__contains__(colname):
                coldesc = tb_local.getcoldesc(colname)
        except:
            pass                        
    finally:
        tb_local.close()
        
    return coldesc

def getVarCol(table, colname):
    """
    Return a variable-length column as a dictionary.

    Args:
        table (str): Path to the table or MS.
        colname (str): Column name to retrieve.

    Returns:
        dict: Variable-length column data.
    """
    col = {}
    try:
        try:
            tb_local.open(table)
            col = tb_local.getvarcol(colname)
        except:
            print('Cannot open table '+table)

    finally:
        tb_local.close()
        
    return col
   
def createInput(str_text, filename):
    """
    Save a given string into a text file, overwriting if it exists.

    Args:
        str_text (str): Text content to write.
        filename (str): Name of the file to write to.
    """
    inp = filename    
    cmd = str_text
    
    # remove file first
    if os.path.exists(inp):
        os.system('rm -f '+ inp)
    
    try:
        # save to a file    
        with open(inp, 'w') as f:
            f.write(cmd)
            
    finally:  
        f.close()
    
    return

def calculateHanning(dataB, data, dataA):
    """
    Perform Hanning smoothing on a 1D numeric array.

    Args:
        dataB (np.ndarray): Previous sample.
        data (np.ndarray): Current sample.
        dataA (np.ndarray): Next sample.

    Returns:
        np.ndarray: Smoothed array using Hanning coefficients.
    """
    const0 = 0.25
    const1 = 0.5
    const2 = 0.25
    S = const0 * dataB + const1 * data + const2 * dataA
    return S


def getTileShape(mydict, column='DATA'):
    """
    Get the tile shape of a specific column from a table data manager dictionary.

    Args:
        mydict (dict): Dictionary returned by tb.getdminfo().
        column (str): Column name to look up tile shape for.

    Returns:
        list[int]: Tile shape as a list of integers.
    """
    tsh = {}
    for key, value in mydict.items():
        if mydict[key]['COLUMNS'][0] == column:
            # Dictionary for requested column
            hyp = mydict[key]['SPEC']['HYPERCUBES']
            # This is the HYPERCUBES dictionary
            for hk in hyp.keys():
                tsh = hyp[hk]['TileShape']
                break
            break
    return tsh

def checkwithtaql(taqlstring):
    """
    Run a TAQL query on a temporary table and return the number of matched rows.

    Args:
        taqlstring (str): TAQL command string.

    Returns:
        int: Number of rows returned by the query.
    """
    os.system('rm -rf mynewtable.tab')
    tb_local.create('mynewtable.tab')
    tb_local.open('mynewtable.tab', nomodify=False)
    rval = tb_local.taql(taqlstring)
    tb_local.close()
    therval = rval.nrows()
    tmpname = rval.name()
    rval.close()
    os.system('rm -rf mynewtable.tab')
    os.system('rm -rf ' + tmpname)
    print("Found ", therval, " rows in selection.")
    return therval


def compcaltabnumcol(cal1, cal2, tolerance, colname1='CPARAM', colname2="CPARAM", testspw=None):
    """
    Compare numeric calibration table columns using TAQL.

    Args:
        cal1 (str): Path to reference calibration table.
        cal2 (str): Path to test calibration table.
        tolerance (float): Numeric tolerance for comparison.
        colname1 (str): Column in cal1 to compare.
        colname2 (str): Column in cal2 to compare.
        testspw (int, optional): Restrict comparison to this SPW ID.

    Returns:
        bool: True if all values are within tolerance; False otherwise.
    """
    print("Comparing column " + colname1 + " of caltable " + cal1)
    print("     with column " + colname2 + " of caltable " + cal2)
    if testspw is not None:
        print("for SPW " + str(testspw) + " only.")
    print("Discrepant row search ...")
    rval = False
    try:
        discrepantrows = -1
        if testspw is None:
            discrepantrows = checkwithtaql(
                "select from [select from " + cal1 + " orderby TIME, FIELD_ID, SPECTRAL_WINDOW_ID, ANTENNA1, ANTENNA2 ] t1, [select from " + cal2 + " orderby TIME, FIELD_ID, SPECTRAL_WINDOW_ID, ANTENNA1, ANTENNA2 ] t2 where (not all(near(t1." + colname1 + ",t2." + colname2 + ", " + str(tolerance) + ")))"
            )
        else:
            discrepantrows = checkwithtaql(
                "select from [select from " + cal1 + " where SPECTRAL_WINDOW_ID==" + str(testspw) + " orderby TIME, FIELD_ID, ANTENNA1, ANTENNA2 ] t1, [select from " + cal2 + " where SPECTRAL_WINDOW_ID==" + str(testspw) + " orderby TIME, FIELD_ID, ANTENNA1, ANTENNA2 ] t2 where (not all(near(t1." + colname1 + ",t2." + colname2 + ", " + str(tolerance) + ")))"
            )
        if discrepantrows == 0:
            print("The two columns agree.")
            rval = True
    except Exception as instance:
        print("Error: " + str(instance))

    return rval

def compmsmainnumcol(vis1, vis2, tolerance, colname1='DATA', colname2="DATA"):
    """
    Compare numeric main table columns in two Measurement Sets.

    Args:
        vis1 (str): Path to reference MS.
        vis2 (str): Path to test MS.
        tolerance (float): Numeric tolerance for comparison.
        colname1 (str): Column name in vis1.
        colname2 (str): Column name in vis2.

    Returns:
        bool: True if values are equivalent within tolerance; False otherwise.
    """
    print("Comparing column " + colname1 + " of MS " + vis1)
    print("     with column " + colname2 + " of MS " + vis2)
    print("Discrepant row search ...")
    rval = False
    try:
        discrepantrows = checkwithtaql(
            "select from [select from " + vis1 + " orderby TIME, DATA_DESC_ID, ANTENNA1, ANTENNA2 ] t1, [select from " + vis2 + " orderby TIME, DATA_DESC_ID, ANTENNA1, ANTENNA2 ] t2 where (not all(near(t1." + colname1 + ",t2." + colname2 + ", " + str(tolerance) + ")))"
        )
        if discrepantrows == 0:
            print("The two columns agree.")
            rval = True
    except Exception as instance:
        print("Error: " + str(instance))

    return rval

def compmsmainboolcol(vis1, vis2, colname1='FLAG', colname2='FLAG'):
    """
    Compare boolean columns (e.g., FLAG) between two Measurement Sets.

    Args:
        vis1 (str): Path to reference MS.
        vis2 (str): Path to test MS.
        colname1 (str): Boolean column in vis1.
        colname2 (str): Boolean column in vis2.

    Returns:
        bool: True if values are identical; False otherwise.
    """
    print("Comparing column " + colname1 + " of MS " + vis1)
    print("     with column " + colname2 + " of MS " + vis2)
    print("Discrepant row search ...")
    rval = False
    try:
        discrepantrows = checkwithtaql(
            "select from [select from " + vis1 + " orderby TIME, DATA_DESC_ID, ANTENNA1, ANTENNA2 ] t1, [select from " + vis2 + " orderby TIME, DATA_DESC_ID, ANTENNA1, ANTENNA2 ] t2 where (not all(t1." + colname1 + "==t2." + colname2 + "))"
        )
        if discrepantrows == 0:
            print("The two columns agree.")
            rval = True
    except Exception as instance:
        print("Error: " + str(instance))

    return rval

def compareSubTables(input, reference, order=None, excluded_cols=[]):
    """
    Compare all columns in two CASA sub-tables.

    Args:
        input (str): Path to the test table.
        reference (str): Path to the reference table.
        order (str, optional): Column name to use for row sorting.
        excluded_cols (list): List of column names to exclude.

    Returns:
        tuple: (bool, str) True if all columns match, else (False, column_name).
    """
    tbinput = tb_local
    tbinput.open(input)
    if order is not None:
        tbinput_sorted = tbinput.taql("SELECT * from " + input + " order by " + order)
    else:
        tbinput_sorted = tbinput

    tbreference = tb_local2
    tbreference.open(reference)
    if order is not None:
        tbreference_sorted = tbreference.taql("SELECT * from " + reference + " order by " + order)
    else:
        tbreference_sorted = tbreference

    columns = tbinput.colnames()
    for col in columns:
        if not col in excluded_cols:
            col_input = tbinput_sorted.getcol(col)
            col_reference = tbreference_sorted.getcol(col)
            if not (col_input == col_reference).all():
                tbinput.close()
                tbreference.close()
                return (False, col)

    tbinput.close()
    tbreference.close()
    if order is not None:
        tbinput_sorted.close()
        tbreference_sorted.close()

    return (True, "OK")

def getColShape(tab, col, start_row=0, nrow=1, row_inc=1):
    """
    Retrieve the shape of a column over a range of rows.

    Args:
        tab (str): Table path.
        col (str): Column name.
        start_row (int): First row index.
        nrow (int): Number of rows to read.
        row_inc (int): Row step size.

    Returns:
        list[str]: List of shape descriptions as strings.
    """
    col_shape = []
    try:
        try:
            tb_local.open(tab)
            col_shape = tb_local.getcolshapestring(col, start_row, nrow, row_inc)
        except:
            print('Cannot get shape of col %s from table %s ' % (col, tab))
    finally:
        tb_local.close()
    return col_shape

def findTemplate(testname, refimage, copy=False):
    """
    Search standard CASA regression directories for a reference dataset.

    Args:
        testname (str): Name of test case directory.
        refimage (str): Name of image or MS to find.
        copy (bool): If True, copy the dataset to the current directory.

    Returns:
        str: Full path to the located template dataset.

    Raises:
        IOError: If the dataset is not found in any location.
    """
    from os import F_OK
    try:
        datapaths = REGRESSION_DATA
    except:
        datapaths = []
    datapaths.append(os.environ.get('CASAPATH').split()[0] + "/data/")
    possibilities = list(map(lambda x: x + '/regression/' + testname + '/' + refimage, datapaths)) + \
                    list(map(lambda x: x + '/regression/' + testname + '/reference/' + refimage, datapaths))

    from itertools import dropwhile
    try:
        found = next(dropwhile(lambda x: not os.access(x, F_OK), possibilities))
    except Exception:
        raise IOError(" ERROR: " + refimage + " not found")
    if copy:
        from shutil import copytree
        print("Copying " + found)
        # msname is not passed, so copy to current directory with same name
        copytree(found, refimage)
    return found


def compImages(im0, im1, keys=['flux', 'min', 'max', 'maxpos', 'rms'], tol=1e-4, verbose=False):
    """
    Compare statistics of two CASA images using specified keys.

    Args:
        im0 (str): Path to the first image.
        im1 (str): Path to the second image.
        keys (list): List of image statistic keys to compare.
        tol (float or list): Tolerance for each key.
        verbose (bool): If True, print stats being compared.

    Returns:
        bool: True if all stats match within tolerance.
    """
    from os import F_OK
    if isinstance(tol, float):
        tol = tol + np.zeros(len(keys))
    ims = [im0, im1]
    s = []
    for i in range(2):
        if not os.access(ims[i], F_OK):
            print(ims[i] + " not found")
            return False
        image_local.open(ims[1])
        s.append(image_local.statistics())
        image_local.done()
    status = True
    for ik in range(len(keys)):
        k = keys[ik]
        s0 = s[0][k][0]
        s1 = s[1][k][0]
        if abs(s0 - s1) * 2 / (s0 + s1) > tol[ik]:
            status = False
        if verbose:
            print(("%7s: " % k), s0, s1)
    return status


def compMS(ms0, ms1, keys=['mean', 'min', 'max', 'rms'], ap="amp", tol=1e-4, verbose=False):
    """
    Compare statistics of two Measurement Sets.

    Args:
        ms0 (str): Path to first MS.
        ms1 (str): Path to second MS.
        keys (list): List of keys to compare (e.g., 'mean', 'max').
        ap (str): Column type to compare ('amp' or 'phase').
        tol (float or list): Tolerance for each key.
        verbose (bool): If True, print comparison output.

    Returns:
        bool: True if all statistics are within tolerance.
    """
    from os import F_OK
    if isinstance(tol, float):
        tol = tol + np.zeros(len(keys))
    mss = [ms0, ms1]
    s = []
    for i in range(2):
        if not os.access(mss[i], F_OK):
            print(mss[i] + " not found")
            return False
        ms_local.open(mss[1])
        stats = ms_local.statistics("DATA", ap)
        if sys.version_info >= (3, 0):
            s.append(stats[list(stats)[0]])
        else:
            s.append(stats[stats.keys()[0]])
        ms_local.done()
    status = True
    for ik in range(len(keys)):
        k = keys[ik]
        s0 = s[0][k]
        s1 = s[1][k]
        if abs(s0 - s1) * 2 / (s0 + s1) > tol[ik]:
            status = False
        if verbose:
            print(("%7s: " % k), s0, s1)
    return status


def get_table_cache():
    """
    Retrieve current table cache contents from casatools.

    Returns:
        list: Entries in the CASA table cache.
    """
    cache = tb_local.showcache()
    # print('cache = {}'.format(cache))
    return cache

class TableCacheValidator(object):
    """
    Context manager for checking whether table cache state is preserved.

    Methods:
        validate(): Check if table cache is unchanged since instantiation.
    """
    def __init__(self):
        self.original_cache = get_table_cache()

    def validate(self):
        cache = get_table_cache()
        # Check if the current cache is unchanged since instantiation
        return len(cache) == 0 or cache == self.original_cache

