# use like:
# python testrunner/run.py casatests/test.py

"""
Test runner script for executing Python test scripts and modules.

Features:
- Runs individual test scripts or test modules passed as command-line arguments.
- When no arguments are given, discovers and runs all test scripts starting with 'test_' in the script directory.
- Captures stdout and stderr from test runs and writes them to log files.
- Measures execution time for each test.
- Generates an xUnit-compatible XML report summarizing test results.
- Exits with code 0 if all tests pass, otherwise 1.

Usage:
- Run all discovered tests: `python testrunner/run.py`
- Run specific test scripts or modules: `python testrunner/run.py test_script.py [other_tests.py ...]`
"""

import os
import sys
import time
import unittest
import subprocess
import shutil
from subprocess import Popen, PIPE
import errno

# from xml.sax.saxutils import escape

# xUnit generation

xml_escape_table = {
    "&": "&amp;",
    '"': "&quot;",
    "'": "&apos;",
    ">": "&gt;",
    "<": "&lt;",
}


def xml_escape(text):
    """
    Escape special XML characters in the given text.

    Parameters:
        text (str): The input string to escape.

    Returns:
        str: The escaped string safe for XML content.
    """
    return "".join(xml_escape_table.get(c, c) for c in text)


def readfile(rf):
    """
    Read the entire content of a file.

    Parameters:
        rf (str): Path to the file to read.

    Returns:
        str: Contents of the file.
    """
    with open(rf, 'r') as f1:
        return f1.read()


def test_result_to_xml(result):
    """
    Convert a test result tuple into an xUnit XML testcase element.

    Parameters:
        result (tuple): A tuple containing (returncode, testname, run_time, teststdout, testerr).

    Returns:
        str: An XML string representing the test case and its result.
    """
    returncode, testname, run_time, teststdout, testerr = result
    testxml = '<testcase classname="' + testname + '"' \
              + ' name="full log" time="' + str(round(run_time)) + '">'
    if returncode != 0:
        # Include failure details by reading the stderr log
        testxml = testxml + '<failure>' + xml_escape(readfile(testerr)) + '</failure>'
    testxml = testxml + '</testcase>\n'
    return testxml


# support routines

def mkpath(path):
    """
    Create directories recursively if they do not exist.

    Parameters:
        path (str): The directory path to create.

    Raises:
        OSError: If directory creation fails for reasons other than existing directory.
    """
    try:
        os.makedirs(path)
    except OSError as exc:
        if exc.errno == errno.EEXIST and os.path.isdir(path):
            # Directory already exists, no action needed
            pass
        else:
            raise


pyversion = float(sys.version_info[0]) + float(sys.version_info[1]) / 10.0

if pyversion < 3:
    str_encode = str
    str_decode = str


    def pipe_decode(output):
        """
        Decode output from subprocess communication for Python 2.

        Parameters:
            output: The raw output from subprocess.

        Returns:
            str: Decoded output string.
        """
        return output
else:
    def str_encode(s):
        """
        Encode a string to bytes using the system default encoding.

        Parameters:
            s (str): The string to encode.

        Returns:
            bytes: Encoded bytes.
        """
        return bytes(s, sys.getdefaultencoding())


    def str_decode(bs):
        """
        Decode bytes to string using the system default encoding.

        Parameters:
            bs (bytes): Bytes to decode.

        Returns:
            str: Decoded string.
        """
        return bs.decode(sys.getdefaultencoding(), "strict")


    def pipe_decode(output):
        """
        Decode output from subprocess communication for Python 3.

        Parameters:
            output: The raw output from subprocess, can be bytes or tuple of bytes.

        Returns:
            str or tuple: Decoded output string or tuple of strings.
        """
        if isinstance(output, bytes) or isinstance(output, bytearray):
            return str_decode(output)
        elif isinstance(output, tuple):
            return str_decode(output[0]), str_decode(output[1])
        else:
            return "", ""

# Copy current environment variables for subprocesses
test_env = os.environ.copy()


def dump_output(working_dir, bname, out, err):
    """
    Write stdout and stderr outputs to separate log files.

    Parameters:
        working_dir (str): Directory where log files will be saved.
        bname (str): Base name for the log files.
        out (str): Standard output content.
        err (str): Standard error content.

    Returns:
        tuple: Paths to the stdout and stderr log files.
    """
    # Construct file paths for stdout and stderr logs
    stdout_path = "%s/%s-stdout.txt" % (working_dir, bname)
    stdout_fd = open(stdout_path, 'w')
    stdout_fd.write(out)
    stdout_fd.close()
    stderr_path = "%s/%s-stderr.txt" % (working_dir, bname)
    stderr_fd = open(stderr_path, 'w')
    stderr_fd.write(err)
    stderr_fd.close()
    return stdout_path, stderr_path


def run_test(tabwidth_t, test_path, working_dir):
    """
    Execute a test script and capture its output and runtime.

    Parameters:
        tabwidth_t (int): Width used for formatting output in the console.
        test_path (str): Path to the test script to run.
        working_dir (str): Directory to run the test in and save logs.

    Returns:
        tuple: (exit_code, test_label, run_time, stdout_log_path, stderr_log_path)
    """
    label = '.'.join(os.path.basename(test_path).split('.')[:-1])
    # Print test label padded with dots for alignment
    sys.stdout.write(label + '.' * (tabwidth_t - len(label)))
    sys.stdout.flush()
    starttime = time.time()
    proc = Popen([sys.executable, test_path], cwd=working_dir, env=test_env,
                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (output, error) = pipe_decode(proc.communicate())
    exit_code = proc.wait()
    # Dump captured stdout and stderr to log files
    (stdout_path, stderr_path) = dump_output(working_dir, "log", output, error)
    endtime = time.time()
    run_time = endtime - starttime
    print(" ok" if exit_code == 0 else " fail")
    return exit_code, label, run_time, stdout_path, stderr_path


# collect paths and test module names

if len(sys.argv) == 1:
    # No command-line arguments: discover and run all tests in script directory
    tests = []
    run_py = os.path.realpath(__file__)
    test_dir = os.path.dirname(run_py)
    for d1, subdirs, files in os.walk(test_dir):
        for f in files:
            if f.endswith(".py") and f.startswith("test_"):
                # Prepare working directory for test logs
                workingdir = "%s/work/%s" % (test_dir, f[:-3])
                if os.path.exists(workingdir):
                    shutil.rmtree(workingdir)
                mkpath(workingdir)
                # Add test script path and working directory as a tuple
                tests.append((os.path.abspath("%s/%s" % (d1, f)), workingdir))

    # Determine formatting width for test names in output
    testwidth = 0 if len(tests) == 0 else max(map(lambda x: len(os.path.basename(x[0])) + 3, tests))
    tabwidth = max(testwidth, 45)

    start_time = time.time()

    # Run all discovered tests
    results = list(map(lambda params: run_test(tabwidth, *params), tests))

    print('-' * (tabwidth + 8))
    passed = list(filter(lambda v: v[0] == 0, results))
    failed = list(filter(lambda v: v[0] != 0, results))

    # Construct xUnit.xml header with test counts
    testHeader = '<?xml version="1.0" encoding="UTF-8"?>' + "\n" \
                 + '<testsuite name="UnitTests" tests="' \
                 + str(len(results)) + '" errors="0"' \
                 + ' failures="' + str(len(failed)) + '" skip="0">\n'
    # Convert each test result to XML format
    xmlResults = list(map(lambda result: test_result_to_xml(result), results))
    testFooter = "\n</testsuite>"

    # Write xUnit.xml report file
    xUnit = open("xUnit.xml", "w+")
    xUnit.write(testHeader + ''.join(xmlResults) + testFooter)
    xUnit.close()

    end_time = time.time()

    print("ran %s tests in %.02f minutes, %d passed, %d failed" % (
        len(results), (end_time - start_time) / 60.0, len(passed), len(failed)))
    print("OK" if len(failed) == 0 else "FAIL")

    # Exit with status 0 if all tests passed, else 1
    sys.exit(0 if len(failed) == 0 else 1)

else:
    # Command-line arguments given: treat as test scripts or modules to run
    test_paths = set()
    test_modules = []

    for i in sys.argv[1:]:
        # note directory of each test argument for sys.path prepending
        suite_path = os.path.dirname(i)
        test_paths.add(suite_path)
        # extract module name without extension
        suite_module, xxx = os.path.splitext(os.path.basename(i))
        test_modules.append(suite_module)

    # Prepend test directories to sys.path for module discovery
    sys.path = list(test_paths) + sys.path

    # Load test suites from specified modules and run them
    suite = unittest.defaultTestLoader.loadTestsFromNames(test_modules)
    unittest.TextTestRunner().run(suite)
