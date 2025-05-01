"""
compare.py

Utility functions for comparing CASA tables, images, masks, and dictionary structures.

This module includes:
- Flexible comparison of tables, including specific variable columns.
- Custom tolerances for numeric comparisons (absolute, relative, phase-based).
- Comparison of images and masks at pixel or slice level.
- Recursive dictionary comparison for CASA metadata or parameter blocks.
- Directory comparison via file tree recursion.

Usage:
    Used in CASA regression and unit testing for numerical validation.
"""
import logging
import sys
import filecmp
import os
import numpy
import numbers
import shutil

logging.debug("Importing CASAtools")
import casatools
_tb = casatools.table()
_tb2 = casatools.table()

# Un-comment this class if needed for table cache debugging
#class TableCacheValidator(object):
#    def __init__(self):
#        self.original_cache = get_table_cache()
#    def validate(self):
#        cache = get_table_cache()
#        #print 'original {} current {}'.format(self.original_cache, cache)
#        return len(cache) == 0 or cache == self.original_cache

# Un-comment this class if needed for dictionary debugging
#class DictDiffer(object):
#    """
#    Calculate the difference between two dictionaries as:
#    (1) items added
#    (2) items removed
#    (3) keys same in both but changed values
#    (4) keys same in both and unchanged values
#    Example:
#            mydiff = DictDiffer(dict1, dict2)
#            mydiff.changed()  # to show what has changed
#    """
#    def __init__(self, current_dict, past_dict):
#        self.current_dict, self.past_dict = current_dict, past_dict
#        self.set_current, self.set_past = set(current_dict.keys()), set(past_dict.keys())
#        self.intersect = self.set_current.intersection(self.set_past)
#    def added(self):
#        return self.set_current - self.intersect 
#    def removed(self):
#        return self.set_past - self.intersect 
#    def changed(self):
#        return set(o for o in self.intersect if self.past_dict[o] != self.current_dict[o])            
#    def unchanged(self):
#        return set(o for o in self.intersect if self.past_dict[o] == self.current_dict[o])



################        ##################
################        ##################
################        ##################


def compare_CASA_var_col_tables(referencetab, testtab, varcol, tolerance=0.0):
    """
    Compare a variable column between two CASA tables within tolerance.

    This function compares individual cells in a variable-length column (e.g., weight
    spectrum, flag categories). It supports exact and approximate numeric comparisons.

    Parameters:
        referencetab (str): Path to the reference CASA table.
        testtab (str): Path to the test CASA table.
        varcol (str): Name of the variable column to compare.
        tolerance (float): Fractional tolerance for numeric differences.

    Returns:
        bool: True if all rows match within the given tolerance; False otherwise.

    Note:
        - Lists and arrays are compared element-wise.
        - Set tolerance=0.0 for strict comparison.
        - Preserves internal row and element indexing.
    """
    logging.info("Comparing Column: {} within {} and {}".format(varcol,referencetab, testtab))
    logging.debug("Executing: compare_CASA_variable_cols(referencetab={},testtab={}, varcol={}, tolerance={})".format(referencetab, testtab, varcol, tolerance))
    retval = True

    _tb.open(referencetab)
    cnames = _tb.colnames()

    _tb2.open(testtab)
    col = varcol
    if _tb.isvarcol(col) and _tb2.isvarcol(col):
        # Try to load and compare column values using numpy
        try:
            # First check
            if _tb.nrows() != _tb2.nrows():
                # Return early if a mismatch is found
                logging.error('Length of {} differ from {}, {} != {}'.format(referencetab,testtab,_tb.nrows(),_tb2.nrows()))
                retval = False
            else:
                for therow in range(_tb.nrows()):
                    rdata = _tb.getcell(col,therow)
                    tdata = _tb2.getcell(col,therow)
                    if not rdata.all()==tdata.all():
                        if (tolerance>0.):
                            differs=False
                            # Compare nested list or ndarray structures element-wise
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
            _tb.close()
            _tb2.close()

    else:
        print('Columns are not varcolumns.')
        retval = False

    if retval:
        print('Column %s of %s and %s agree'%(col,referencetab, testtab))
        
    return retval

def compare_CASA_tables(referencetab, testtab, excludecols, tolerance=0.001, mode="percentage", startrow = 0, nrow = -1, rowincr = 1):
    """
    Compare two CASA tables column by column with optional tolerance and mode.

    Parameters:
        referencetab (str): Path to the reference CASA table.
        testtab (str): Path to the test CASA table.
        excludecols (list[str]): Columns to exclude from comparison.
        tolerance (float): Permitted difference (fraction or absolute).
        mode (str): "percentage", "absolute", or "phaseabsdeg".
        startrow (int): First row index to compare.
        nrow (int): Number of rows (-1 for all).
        rowincr (int): Row increment step.

    Returns:
        bool: True if tables match within tolerance; False otherwise.
    """
    logging.info("Comparing {} to {}".format(referencetab, testtab))
    logging.debug("Executing: compare_CASA_tables(referencetab = {}, testtab = {}, excludecols = {}, tolerance={}, mode={}, startrow = {}, nrow = {}, rowincr = {})".format(referencetab, testtab, excludecols, tolerance, mode, startrow, nrow , rowincr))

    if excludecols is None:
        excludecols = []
    if not isinstance(excludecols, list):
        logging.error("excludecols not in correct format")
        raise TypeError("excludecols must be a list")
    if referencetab.endswith(".cal") or testtab.endswith(".cal"):
        logging.warning("WARNING: Will compare caltables using compare_caltables")
        return compare_caltables(referencetab, testtab, cols= excludecols, rtol=8e-7, atol=1e-8)
    ##### Begin: Tempory Fix
    if len(excludecols) == 0:
        excludecols = ["FLAG_CATEGORY"]
    else:
        excludecols.append('FLAG_CATEGORY')
    """
    #TODO: Fix Error in checking FLAG_CATEGORY
        _tb.getcol("FLAG_CATEGORY")
            SEVERE  getcol::FLAG_CATEGORY   Exception Reported: Table DataManager error: Invalid operation: TSM: no array in row 0 of column FLAG_CATEGORY in **
            RuntimeError: Table DataManager error: Invalid operation: TSM: no array in row 0 of column FLAG_CATEGORY in **
    """
    ##### End: Tempory Fix
    rval = True
    _tb.open(referencetab)
    cnames = _tb.colnames()

    _tb2.open(testtab)
    cnames2 = _tb2.colnames()
    if sorted(cnames) != sorted(cnames2):
        logging.debug("Available columns in Reference Table {}: {}".format(referencetab,cnames))
        logging.debug("Available columns in Test Table{}: {}".format(testtab,cnames2))
        return False
    for excludecol in excludecols:
        if (excludecol not in cnames) and (excludecol not in cnames2):
            logging.warning("Column {} Not in {} or {}. Will Continue without Checking against this column".format(excludecol,referencetab,testtab))
            logging.debug("Available columns in Reference Table {}: {}".format(referencetab,cnames))
            logging.debug("Available columns in Test Table{}: {}".format(testtab,cnames2))
    # Loop through each column and perform appropriate type-specific comparison
    try:
        for c in cnames:
            if c in excludecols:
                continue

            print("\nTesting column {}".format(c))

            a = 0
            try:
                a = _tb.getcol(c,startrow=startrow,nrow=nrow,rowincr=rowincr)
            except:
                rval = False
                print('Error accessing column ', c, ' in table ', referencetab)
                print(sys.exc_info()[0])
                break

            b = 0
            try:
                b = _tb2.getcol(c,startrow=startrow,nrow=nrow,rowincr=rowincr)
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
                if not (a==b).all():
                    # Compare nested list or ndarray structures element-wise
                    for i in range(0,len(a)):
                        if (isinstance(a[i],float)):
                            if ((mode=="percentage") and (abs(a[i]-b[i]) > tolerance*abs(a[i]))) or ((mode=="absolute") and (abs(a[i]-b[i]) > tolerance)):
                                print("Column " + c + " differs")
                                print("Row=" + str(i))
                                print("Reference file value: " + str(a[i]))
                                print("Input file value: " + str(b[i]))
                                if (mode=="percentage"):
                                    print("Tolerance is {0}%; observed difference was {1} %".format (tolerance * 100, 100*abs(a[i]-b[i])/abs(a[i])))
                                else:
                                    print("Absolute tolerance is {0}; observed difference: {1}".format (tolerance, (abs(a[i]-b[i]))))
                                differs = True
                                rval = False
                                # Return early if a mismatch is found
                                break
                        elif (isinstance(a[i],int) or isinstance(a[i],numpy.int32)):
                            if (abs(a[i]-b[i]) > 0):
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
                                # Return early if a mismatch is found
                                break
                        elif (isinstance(a[i],str) or isinstance(a[i],numpy.bool_)):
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
                                # Return early if a mismatch is found
                                break
                        elif (isinstance(a[i],list)) or (isinstance(a[i],numpy.ndarray)):
                            for j in range(0,len(a[i])):
                                if differs: break
                                if ((isinstance(a[i][j],float)) or (isinstance(a[i][j],int))):
                                    if ((mode=="percentage") and (abs(a[i][j]-b[i][j]) > tolerance*abs(a[i][j]))) or ((mode=="absolute") and (abs(a[i][j]-b[i][j]) > tolerance)):
                                        print("Column " + c + " differs")
                                        print("(Row,Element)=(" + str(j) + "," + str(i) + ")")
                                        print("Reference file value: " + str(a[i][j]))
                                        print("Input file value: " + str(b[i][j]))
                                        if (mode=="percentage"):
                                            print("Tolerance in % should be " + str(100*abs(a[i][j]-b[i][j])/abs(a[i][j])))
                                        else:
                                            print("Absolute tolerance should be " + str(abs(a[i][j]-b[i][j])))
                                        differs = True
                                        rval = False
                                        # Return early if a mismatch is found
                                        break
                                elif (isinstance(a[i][j],list)) or (isinstance(a[i][j],numpy.ndarray)):
                                    it = range(0,len(a[i][j]))
                                    if mode=="percentage":
                                        diff = numpy.abs(numpy.subtract(a[i][j], b[i][j])) > tolerance * numpy.abs(a[i][j])
                                        it = numpy.where(diff)[0]
                                    elif (mode=="absolute"):
                                        diff = numpy.abs(numpy.subtract(a[i][j], b[i][j])) > tolerance
                                        it = numpy.where(diff)[0]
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
                                            # Return early if a mismatch is found
                                            break
                        else:
                            print("Unknown data type: ",type(a[i]))
                            differs = True
                            rval = False
                            # Return early if a mismatch is found
                            break

                if not differs: print("Column " + c + " PASSED")
    finally:
        _tb.close()
        _tb2.close()

    logging.debug("compare_CASA_tables(referencetab = {}, testtab = {}): {}".format(referencetab,testtab, rval))
    return rval

def compare_files( file1, file2, shallow=False):
    """
    Compare two files using filecmp.cmp() with optional shallow behavior.

    Parameters:
        file1 (str): Path to the reference file.
        file2 (str): Path to the test file.
        shallow (bool): If True, only compares file metadata. If False, compares content.

    Returns:
        bool: True if files match based on criteria; False otherwise.
    """
    logging.info("Comparing {} to {}".format(file1, file2))
    logging.debug("Executing: compare_files(file1 = {}, file2 = {}, shallow = {})".format(file1, file2, shallow))
    if sys.version_info > (3,0):
        filecmp.clear_cache()
    return filecmp.cmp(file1, file2, shallow=shallow)

def compare_caltables( table1, table2, cols=None, rtol=8e-7, atol=1e-8):
    """
    Compare two CASA calibration tables numerically.

    Parameters:
        table1 (str): Reference caltable.
        table2 (str): Test caltable.
        cols (list[str]): List of columns to compare. If None, compare all.
        rtol (float): Relative tolerance for numeric comparisons.
        atol (float): Absolute tolerance for numeric comparisons.

    Returns:
        bool: True if all selected columns match; False otherwise.

    Notes:
        - Columns with non-numeric types are compared using array_equal.
        - Returns early on mismatch.
    """
    logging.info("Comparing {} to {}".format(table1, table2))
    logging.debug("Executing: compare_caltables(table1 = {}, table2 = {}, cols={}, rtol={}, atol={})".format(table1, table2, cols, rtol, atol))
    if cols is None:
        cols = []
    tableVal1 = {}
    tableVal2 = {}
    _tb.open(table1)
    colname1 = _tb.colnames()
    for col in colname1:
        # Try to load and compare column values using numpy
        try:
            tableVal1[col] = _tb.getcol(col)
        except RuntimeError:
            pass
    _tb.close()
    _tb2.open(table2)
    colname2 = _tb2.colnames()
    for col in colname2:
        # Try to load and compare column values using numpy
        try:
            tableVal2[col] = _tb2.getcol(col)
        except RuntimeError:
            pass
    _tb2.close()
    truthDict = {}
    for col in tableVal1.keys():
        logging.debug("Column: {}, dtype: {}".format(col, tableVal1[col].dtype))
        # Try to load and compare column values using numpy
        try:
            if numpy.issubdtype(tableVal1[col].dtype, numpy.number):
                truthDict[col] = numpy.isclose(tableVal1[col], tableVal2[col], rtol=rtol, atol=atol)
            else:
                # Compare Non Numeric Types
                truthDict[col] = numpy.array_equal(tableVal1[col],tableVal2[col])
        except:
            print(col, 'ERROR in determining the truth value')
            #casalog.post(message=col+': ERROR in determining the truth value')
    if len(cols) == 0:
        truths = [[x, numpy.all(truthDict[x] == True)] for x in truthDict.keys()]
    else:
        truths = [[x, numpy.all(truthDict[x] == True)] for x in cols]
    #Check that All Options are True
    for key in truthDict.keys():
        if isinstance(truthDict[key], bool):
            if not truthDict[key]:
                logging.info("{0} in caltables do not match".format(key))
                return False
        elif isinstance(truthDict[key], numpy.ndarray):
            if not numpy.all(truthDict[key]):
                return False
        else:
            logging.info('ERROR in finding truth value for Column: {}'.format(key))
            return False
    return True

def compare_dictionaries(  dictionary1, dictionary2, skipkeys = None, rtol=8e-7, atol=1e-8):
    """
    Recursively compare two dictionaries with numerical and structural checks.

    Parameters:
        dictionary1 (dict): Expected dictionary (truth).
        dictionary2 (dict): Dictionary to validate.
        skipkeys (list[str]): Keys to ignore during comparison.
        rtol (float): Relative tolerance for numerical values.
        atol (float): Absolute tolerance.

    Returns:
        bool: True if dictionaries match; False otherwise.

    Notes:
        - Supports numpy arrays, scalars, nested dicts, lists, and strings.
        - Will log mismatches with the corresponding key path.
    """
    if skipkeys is None:
        skipkeys = []
    if not isinstance(skipkeys, list):
        logging.error("skipkeys not in correct format")
        raise TypeError("skipkeys must be a list")
    key_list_1 = sorted(list(dictionary1.keys()))
    key_list_2 = sorted(list(dictionary2.keys()))
    #Checks if Keys are the same
    if key_list_1 != key_list_2:
        logging.debug("Keys Do Not Match")
        return False
    for key in key_list_1:
        if key in skipkeys:
            continue
        # Compare Numpy Arrays
        if isinstance(dictionary1[key], numpy.ndarray) and isinstance(dictionary2[key], numpy.ndarray):
            """
                For finite values, isclose uses the following equation to test whether two floating point values are equivalent.
                absolute(a - b) <= (atol + rtol * absolute(b))
            """
            if numpy.issubdtype(dictionary1[key].dtype, numpy.number) and numpy.issubdtype(dictionary2[key].dtype, numpy.number):
                if any( val == False for val in numpy.isclose(dictionary1[key], dictionary2[key], rtol=rtol, atol=atol, equal_nan=False)):
                    logging.info("{0}:{1} != {0}:{2}".format(key,dictionary1[key],dictionary2[key]))
                    return False
            else:
                if any( val == False for val in numpy.array_equal(dictionary1[key], dictionary2[key])):
                    logging.info("{0}:{1} != {0}:{2}".format(key,dictionary1[key],dictionary2[key]))
                    return False
        # Compare Strings
        elif isinstance(dictionary1[key], str) and isinstance(dictionary2[key], str):
            if (dictionary1[key] == dictionary2[key]):
                pass
            else:
                logging.info("{0}:{1} != {0}:{2}".format(key,dictionary1[key],dictionary2[key]))
                return False
        # Compare lists
        elif isinstance(dictionary1[key], list) and isinstance(dictionary2[key], list):
            if dictionary1[key] != dictionary2[key]:
                logging.info("{0}:{1} != {0}:{2}".format(key,dictionary1[key],dictionary2[key]))
                return False
        # Compare Numerics
        elif isinstance(dictionary1[key], numbers.Number) and isinstance(dictionary2[key], numbers.Number):
            """
            rel_tol is the relative tolerance :  it is the maximum allowed difference between a and b, relative to the larger absolute value of a or b.
            For example, to set a tolerance of 5%, pass rel_tol=0.05. The default tolerance is 1e-09, which assures that the two values are the same within about 9 decimal digits. rel_tol must be greater than zero.
            abs_tol is the minimum absolute tolerance : useful for comparisons near zero. abs_tol must be at least zero.
            If no errors occur, the result will be: abs(a-b) <= max(rel_tol * max(abs(a), abs(b)), abs_tol).
            """
            if not numpy.isclose(dictionary1[key],dictionary2[key],rtol = rtol, atol=atol):
                logging.info("{0}:{1} != {0}:{2}".format(key,dictionary1[key],dictionary2[key]))
                return False
        elif isinstance(dictionary1[key], dict) and isinstance(dictionary2[key], dict):
            # Recursively compare dicts inside this dict
            res = compare_dictionaries(dictionary1[key], dictionary2[key], skipkeys,
                                       rtol, atol)
            if not res:
                return res
        else:
            try:
                if dictionary1[key] != dictionary2[key]:
                    return False
            except:
                logging.error("Error in Comparing {0}:{1} != {0}:{2}".format(key,dictionary1[key],dictionary2[key]))
                return False
    return True

def compare_directories(  directory1, directory2):
    """
    Recursively compare directory contents and files for equality.

    Parameters:
        directory1 (str): Reference directory.
        directory2 (str): Directory to test.

    Returns:
        bool: True if both directory trees match exactly, including file content.
    """
    dirs_cmp = filecmp.dircmp(directory1, directory2)
    if len(dirs_cmp.left_only)>0 or len(dirs_cmp.right_only)>0 or \
        len(dirs_cmp.funny_files)>0:
        return False
    (_, mismatch, errors) =  filecmp.cmpfiles(
        directory1, directory2, dirs_cmp.common_files, shallow=False)
    if len(mismatch)>0 or len(errors)>0:
        return False
    for common_dir in dirs_cmp.common_dirs:
        new_directory1 = os.path.join(directory1, common_dir)
        new_directory2 = os.path.join(directory2, common_dir)
        if not compare_directories(new_directory1, new_directory2):
            return False
    return True

def compare_pixel_value( imagename=None, refimage=None, loc=None):
    """
    Compare two images at a given pixel location or slice.

    Parameters:
        imagename (str): Test image path.
        refimage (str): Reference image path.
        loc (str): Comma-separated index or slice, e.g. "20,30,2:4".

    Returns:
        bool: True if pixel or slice values match within tolerance; False otherwise.

    Notes:
        - Supports integer index or Python slice format.
        - Uses np.isclose with rtol=1e-5, atol=1e-8.
    """
    if imagename != None and refimage != None:
        if isinstance(loc, str):
            _tb.open(imagename)
            image1 = _tb.getcol('map')
            _tb.close()
            _tb.open(refimage)
            image2 = _tb.getcol('map')
            _tb.close()
            index = []
            to_slice = loc.split(',')
            # get index from the string array
            for item in to_slice:
                if ':' not in item:
                    index.append(int(item))
                else:
                    item_split = item.split(':')
                    index.append(slice(int(item_split[0]),int(item_split[1])))
            selected_slice1 = image1[tuple(index)]
            selected_slice2 = image2[tuple(index)]
            isequal = numpy.isclose(selected_slice1, selected_slice2, rtol=1e-05, atol=1e-08)
            return numpy.all(isequal == True)
        else:
            logging.warning('Please give target location in string list format ("20,30,2:4")')
    else:
        logging.warning('Please provide both an image and reference image')

def compare_pixel_mask( maskname='', refmask=None, refval=None, loc=None):
    """
    Compare pixel values from a mask image to a reference mask or constant.

    Parameters:
        maskname (str): File path to test mask.
        refmask (str): Optional file path to reference mask image.
        refval (np.ndarray or scalar): Optional reference value to compare slice.
        loc (str): Comma-separated pixel index or slice.

    Returns:
        bool: True if reference and test match; False otherwise.

    Notes:
        - Only one of `refmask` or `refval` should be provided.
        - Uses exact comparison for boolean masks.
    """
    if os.path.exists(maskname):
        if refmask == None and refval == None:
            logging.warning('Please select a mask or region to use for comparison')
        elif refmask != None and refval == None:
            # if comparing a refmask compare the values in the table
            if os.path.exists(refmask):
                _tb.open(maskname)
                mask1 = _tb.getcol('PagedArray')
                _tb.close()
                _tb.open(refmask)
                mask2 = _tb.getcol('PagedArray')
                _tb.close()
                return numpy.all(mask1 == mask2)
            else:
                logging.warning('Invalid refmask file name')
        elif refmask == None and refval != None:
            # If using a reference value compare the value/shape to the selected slice
            if isinstance(loc, str):
                _tb.open(maskname)
                image = _tb.getcol('PagedArray')
                _tb.close()
                index = []
                to_slice = loc.split(',')
                # get index from the string array
                for item in to_slice:
                    if ':' not in item:
                        index.append(int(item))
                    else:
                        item_split = item.split(':')
                        index.append(slice(int(item_split[0]),int(item_split[1])))
                selected_slice = image[tuple(index)]
                # return false if the shapes don't match up
                if numpy.shape(selected_slice) != numpy.shape(refval):
                    logging.warning('Please check that the shape of the reference and selected slice are the same')
                    return False
                isequal = numpy.all(selected_slice == refval)
                return isequal
            else:
                logging.warning('Please give target location in string list format ("20,30,2:4")')
        else:
            logging.warning('Please provide only a referance value or reference mask, not both')
    else:
        logging.warning('Invalid mask file name')
