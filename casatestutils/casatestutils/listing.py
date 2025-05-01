"""
listing.py

This module provides utility functions for validating the output of CASA listing tasks
(e.g., listcal, listvis) by comparing runtime results with standard reference outputs.

It includes:
    - Exact comparison of listing files.
    - Partial comparison for metadata vs floating-point values.
    - Diff-based diagnostics written to sidecar files.
    - Heterogeneous float precision control for amplitude/phase validation.
    - Output cleaning, trimming, and size reduction tools.

These functions are essential for regression testing of CASA task behavior.

Usage:
    Used in the test pipeline to automate pass/fail validation of CASA calibration and visibility
    listing tools against known-good outputs stored in the testdata repository.
"""

import os, sys, re, math, decimal

def compare(test, standard):
    """
    Compare two files line by line for exact equality.

    Args:
        test (str): Path to the test output file.
        standard (str): Path to the standard reference file.

    Returns:
        bool: True if files are byte-for-byte equal; False otherwise.

    Notes:
        Intended for strict comparison (not tolerant of small numerical differences).
    """
    # Open and read the test output file
    testFile = open(test,'r')
    testList = testFile.readlines()
    standardFile = open(standard,'r')
    standardList = standardFile.readlines()
    # Compare file contents directly
    if (testList == standardList):
        testFile.close()
        standardFile.close()
        return True
    else:
        testFile.close()
        standardFile.close()
        return False

def diffFiles(testOut, standardOut, prefix=""):
    """
    Use system 'diff' command to compare two files and write the result to a .diff file.

    Args:
        testOut (str): Test output file.
        standardOut (str): Standard reference file.
        prefix (str): Output filename prefix.

    Notes:
        Useful for human inspection when compare() or runTests() fails.
    """
    diffOut = prefix + '.diff' # diff output
    print("  - Running command line utility 'diff' on output files.")
    print("  - Writing to " + diffOut)
    # Execute the diff command and write output to a .diff file
    cmdstr = 'diff ' + standardOut + ' ' + testOut + ' > ' + diffOut
    print(cmdstr)
    os.system(cmdstr)

def runTests(test, standard, precision, prefix):
    """
    Run both metadata and float precision tests on CASA listing outputs.

    This is the main testing routine used by listing task test scripts.

    Args:
        test (str): Runtime output file.
        standard (str): Reference file to compare against.
        precision (str): Allowed float precision difference (e.g., '1e-6').
        prefix (str): Prefix used for saving diff outputs.

    Returns:
        bool: True if all checks pass; False otherwise.
    """
    # Overall status flag: assume true unless checks fail
    equal = True
    # Run non-float metadata comparison
    print("  1. Checking that metadata agree.")
    if (diffMetadata(test,standard,prefix=prefix)):
        print("  Metadata agree")
    else:
        print("  Metadata do not agree!")
        equal = False
    # Run amplitude/phase float comparison
    print("  2. Checking that data agree to within allowed imprecision...")
    print("     Allowed visibility imprecision is " + precision)
    if (diffAmpPhsFloat(test,standard,prefix,precision)):
        print("  Data agree")
    else:
        print("  Data do not agree!")
        equal = False
    return equal


def diffMetadata(testOut, standardOut, prefix=""):
    """
    Compare all non-floating-point data (metadata) from two listing files.

    Floats and whitespace are ignored. Differences are written to a .diffMetadata file.

    Args:
        testOut (str): Path to test output file.
        standardOut (str): Path to standard reference output.
        prefix (str): File prefix for output diff file.

    Returns:
        bool: True if non-float content matches; False otherwise.
    """
    diffOut = prefix + '.diffMetadata' # output
    print("  - Comparing all non-floats in listing (ignore spaces)")
    # Compile regex patterns to filter out floats, whitespace, dashes
    unwanted = ((re.compile(r"[ |]([+-]?[0-9]*\.[0-9]+)"), 'x'), # floats
                (re.compile(r' '),                          ''), # spaces
                (re.compile(r'-+'),                       '-+')) # dashes
    def filter_out_unwanted(filename, unwanted):
        """
        Given a filename and a tuple of (pattern, substitution)
        pairs, returns the lines of filename with the patterns
        replaced by the substitutions.
        """
        # Read the file and apply all regex filters to remove floats and whitespace
        fileobj = open(filename, 'r')
        newList = []
        for line in fileobj:
            filtered = line
            for pat, subst in unwanted:
                filtered = pat.sub(subst, filtered)
            newList.append(filtered)
        fileobj.close()
        return newList
    testList = filter_out_unwanted(testOut, unwanted)
    stndList = filter_out_unwanted(standardOut, unwanted)
    # If everything after filtering is equal, return True
    if testList == stndList:
        return True
    # else... do the rest
    print("  - Writing differences to ", diffOut)
    temp = sys.stdout
    sys.stdout = open(diffOut,'w') # redirect stdout
    # Print header for the diff metadata section
    printDiff('','',[standardOut,testOut]) # Print some header info
    countDiff = 0 # Count number of different lines
    nlines = min(len(testList),len(stndList))
    for linenum in range(nlines):
        if ( testList[linenum] != stndList[linenum] ):
            countDiff += 1
            print("- (line ", linenum, ") Non-float data differs:") 
            printDiff(stndList[linenum],testList[linenum])
    ndiffl = 0
    if nlines < len(stndList):
      ndiffl = len(stndList)-nlines
      print(" missing %s lines" % ndiffl) 
    if nlines == len(stndList):
      ndiffl = len(testList)-nlines
      print(" extra %s lines" % ndiffl) 
    countDiff += ndiffl
    print("")
    print("SUMMARY (diffMetadata): ")
    print(" %10i = Total number of lines with non-float differences" % countDiff) 
    # Restore stdout
    sys.stdout.close()
    sys.stdout = temp
    return False

def diffAmpPhsFloat(test, standard, prefix="", precision="1e-6"):
    """
    Compare amplitude and phase values line-by-line with precision checking.

    Parses numeric values as Amp-Phs pairs and computes the complex difference
    to determine whether the results deviate beyond a given precision.

    Args:
        test (str): Test output file.
        standard (str): Standard reference output file.
        prefix (str): Prefix used for diff output filename.
        precision (str): Float precision tolerance, e.g., '1e-6'.

    Returns:
        bool: True if all amplitude-phase pairs are within precision tolerance.
    """
    floatOut = prefix + '.diffAmpPhsFloat'  
    print("  - Comparing float content of output.")
    print("  - Writing to " + floatOut)
    temp = sys.stdout
    sys.stdout = open(floatOut,'w')
    # Read in files
    testFile = open(test,'r')
    standardFile = open(standard,'r')
    testList = testFile.readlines()
    standardList = standardFile.readlines()
    # Reg exp for matching floats
    floatPat = re.compile(r"[ |]([+-]?[0-9]*\.[0-9]+)")
    # Verify same number of lines
    if ( len(standardList) != len(testList) ):
        print("- Standard and test files do not have the same number of lines.")
        testFile.close()
        standardFile.close()
        return False
    # Initialize some variables
    equal = True     # To start, assume floats are equal
    countUnequal = 0 # Count of unequal Amp-Phs pairs
    countBigDif  = 0 # Count of Amp-Phs pairs that differ above precision
    maxAmpDiff   = 0 # Maximum difference amplitude
    precision = decimal.Decimal(precision) # Allowed precision
    # For each line, compare Amp-Phs in both files
    # Only check first 10 lines of the files for efficiency
    for linenum in range(min(10, len(testList))):
        # Extract all float numbers from each line using regex
        tFloatList = floatPat.findall(testList[linenum])
        sFloatList = floatPat.findall(standardList[linenum])
        # If float count mismatches, the lines differ
        if ( len(tFloatList) != len(sFloatList) ):
            equal = False
            print("- (line ", linenum, ") Number of floats not equal:")
            printDiff(standardList[linenum],testList[linenum])
            continue
        # Compare all Amp-Phs pairs on this line
        for i in range(len(tFloatList)//2):
            # If the Amp or Phs not exactly equal
            if ( ( tFloatList[i*2] != sFloatList[i*2] ) or 
                 ( tFloatList[i*2+1] != sFloatList[i*2+1] ) ):
                countUnequal += 1
                # Reconstruct complex numbers and compute vector difference
                tamp = decimal.Decimal(tFloatList[i*2])
                tphs_deg = decimal.Decimal(tFloatList[i*2+1])
                pi = decimal.Decimal(str(math.pi))
                tphs = tphs_deg * pi / 180
                def dcos(x): return decimal.Decimal(str(math.cos(x)))
                def dsin(x): return decimal.Decimal(str(math.sin(x)))
                tre = dcos(tphs) * tamp
                tim = dsin(tphs) * tamp
                samp = decimal.Decimal(sFloatList[i*2])
                sphs_deg = decimal.Decimal(sFloatList[i*2+1])
                sphs = sphs_deg * pi / 180
                sre = dcos(sphs) * samp
                sim = dsin(sphs) * samp
                # Estimate minimum significant digits in the numbers
                def remove_exp(x): return x.split("e")[0]
                digitPattern = re.compile(r"([0-9])")
                minSigFigs = 8
                for i in [tamp, tphs_deg, tphs, samp, sphs_deg]:
                    num1 = str(i)
                    num1 = remove_exp(num1)
                    sigFigs = digitPattern.findall(num1)
                    if (len(sigFigs) < minSigFigs): minSigFigs = len(sigFigs)
                # Compute difference of real and imaginary parts
                re_diff = (sre - tre)
                im_diff = (sim - tim)
                # Compute the amplitude of the difference
                amp_diff = str(math.sqrt( re_diff**2 + im_diff**2 ))
                amp_diff = decimal.Decimal(amp_diff)
                # If necessary, reduce amp_diff to minimum sig figs
                adTup = amp_diff.as_tuple()
                digits_adTup = len(adTup[1])
                if (digits_adTup > minSigFigs):
                    amp_diff = decimal.Decimal( (adTup[0], 
                                                 adTup[1][0:minSigFigs], 
                                                 adTup[2]+(digits_adTup-minSigFigs) ) )
                # Track the maximum observed amplitude difference
                if (amp_diff > maxAmpDiff): maxAmpDiff = amp_diff
                # Are Amp-Phs pairs equal within precision?
                if (amp_diff > precision):
                    if (countBigDif == 0): printDiff("","",[standard,test]) # Print header info
                    equal = False # test evaluates false
                    countBigDif += 1
                    print("- (line ", linenum, ") Amp,Phs differ by more than precision:") 
                    printDiff(standardList[linenum],testList[linenum])
                    print("  (Amp,Phs): (", samp,",",sphs_deg,") , (",tamp,",",tphs_deg,")")
                    print("  ( Re, Im): (", sre ,",",sim ,") , (",tre ,",",tim ,")")
                    print("  Min sig figs = ", minSigFigs)
                    print("  Difference amplitude :", amp_diff, " > ", precision)
    print("")
    print("SUMMARY (diffAmpPhsFloat): ")
    print("  %10i = Total number of Amp-Phs pair differences" % countUnequal)
    print("  %10i = Total number of differences above precision" % countBigDif)
    print("  %10f = Input precision requirement" % precision)
    print("  %10f = Largest difference amplitude" % maxAmpDiff)
    # Restore stdout
    sys.stdout.close()
    sys.stdout = temp
    # cleanup
    testFile.close()
    standardFile.close()
    return equal

def printDiff(s1, s2, filenames=[]):
    """
    Print a formatted comparison between two strings (or two files).

    Args:
        s1 (str): First string or file line.
        s2 (str): Second string or file line.
        filenames (list, optional): If given, print headers as file names.

    Used for human-readable visual diagnostics of failed comparisons.
    """
    # Print file headers if filenames are provided
    if (filenames):
        print("Printing lines with differences for comparison:")
        print("  < ", filenames[0])
        print("  > ", filenames[1])
    else:
        print("< " + s1)
        print("> " + s2)

def removeOut(outputFile):
    """
    Remove a file from disk if it exists.

    Args:
        outputFile (str): Path to file to delete.

    This is typically called before re-running a test to remove stale output.
    """
    # Remove stale test file if it already exists
    if (os.path.exists(outputFile)): 
        print("Removing old test file " + outputFile)
        os.remove(outputFile)

def resetData(msname, automate=True):
    """
    Determine whether local test data should be regenerated.

    Args:
        msname (list of str): List of MS filenames used in the test.
        automate (bool): If True, force reset without user prompt.

    Returns:
        bool: True if data should be rebuilt, False otherwise.

    Notes:
        Used by tests where MS or FITS inputs are locally converted or copied.
    """
    reset_for_test = " "
    # If running in automated mode, always refresh data
    if (automate): 
        return True
    # If any input MS file is missing, force reset
    for dataFile in msname:
        if (not os.path.exists(dataFile)): return True
    # If data exists, prompt for user direction
    while ( ( reset_for_test[0] != "y" and 
              reset_for_test[0] != "n" and 
              reset_for_test[0] != "\n" ) ):
        for dataFile in msname:
            sys.stdout.write("  " + dataFile+"\n")
        sys.stdout.write("Reset above data from scratch? y/[n]: ")
        reset_for_test = sys.stdin.readline()
    if (reset_for_test[0] == "y"): return True
    else: return False

def listcalFix(listcalOut):
    """
    Sanitize listcal output by removing header lines that vary between runs.

    Args:
        listcalOut (str): Filename of listcal output.

    Removes lines starting with "SpwID" to ignore absolute file paths.
    """
    # Move original listcal file to temporary file
    os.system('mv ' + listcalOut + ' ' + listcalOut + '.tmp')
    os.system('grep -v ^SpwID ' + listcalOut + '.tmp > ' + listcalOut)
    os.system('rm -f ' + listcalOut + '.tmp')
    return

def reduce(filename, N):
    """
    Reduce the number of lines in a listing file by keeping every Nth line.

    Args:
        filename (str): Path to input file.
        N (int): Keep every Nth line (1-based counting).

    Returns:
        list of str: Filtered lines suitable for creating a reduced-size reference.

    Usage:
        Used to shrink standard output files in the test repository.
    """
    infile = open(filename,'r')
    listing = infile.readlines()
    rangeL = range(len(listing))
    # Build a list of indices for lines to keep
    def f(x): 
        return x % (N-1) == 0
    picks = filter(f,rangeL)
    # Collect only selected lines based on modulo logic
    reducedListing = [ listing[i] for i in picks ]
    infile.close()
    return reducedListing

## #=============================================================================
## # METHOD: studyDiff
## #
## # Return: 1) the number of leading identical digits
## #         2) the order of magnitude of the difference.
## def studyDiff(sfloat, tfloat, diffDict=diffDict_template):
##     import math
##     order = 1
##     # Order of magnitude of the difference
##     diffOrd = int(round(math.log10(abs(sfloat - tfloat))))
##     # Order of magnitude of sfloat
##     ord = int(round(math.log10(abs(sfloat))+0.5))
##     # Number of digits in common, starting from left
##     digits = ord - diffOrd - 1
##     # Sign difference?
##     signDiff = ( abs(sfloat - tfloat) != abs( abs(sfloat) - abs(tfloat) ) )
##     if (signDiff): digits = 0 # correct digits
##     # Absolute difference
##     absDiff = abs(sfloat - tfloat)
##     # Relative difference
##     relDiff = abs( (sfloat - tfloat) / sfloat)
##     print("Difference order = ", diffOrd)
##     print("Digits same = ", digits)
##     print("Sign difference = ", signDiff)
##     print("Absolute difference = ", absDiff)
##     print("Relative difference = ", relDiff)
## 
##     diffDict['diffOrd'].append(diffOrd)
##     diffDict['digits'].append(digits)
##     diffDict['signDiff'].append(signDiff)
##     diffDict['absDiff'].append(absDiff)
##     diffDict['relDiff'].append(relDiff)
## 
##     return 
## 
## #=============================================================================

