"""
atlassian_helper.py
-------------------
Helpers for unpacking and locating CASA distributions in various package formats (tarball, dmg, pkg).
Provides utilities to extract, mount, and find executables and test scripts for CASA test automation pipelines.
"""

import os
import sys
import json
import datetime
import platform

from .shell_runner import ShellRunner
from .xunit import Xunit
from . import xvfb_helper

DEFAULT_TIMEOUT = 1800
class casa_test:
    def __init__(self,
                 name,
                 path,
                 test_group=None,
                 test_type=None,
                 maintainer=None,
                 email=None,
                 options=None,
                 comment=None,
                 timeout = DEFAULT_TIMEOUT):
        self.name = name
        self.path = path
        self.test_type = test_type
        self.maintainer = maintainer
        self.email = email
        self.options = options
        self.test_group = test_group
        self.comment = comment
        self.timeout = timeout

    def __eq__(self, other):
        return other is not None and \
               self.name == other.name and \
               self.path == other.path and \
               self.options == other.options

    def __hash__(self):
        return hash(('name', self.name,'path', self.path, 'options', self.options))

def run_bamboo(pkg, work_dir, fetch_tests, branch = None, test_group = None, test_list= None, test_paths = [], test_config_path=None, ncores=2, verbosity=False, pmode=None, tests_to_ignore=None, merge_target=None, default_timeout=1800, cachedir="--cachedir=/tmp/casa_test_cache"):
    """
    Executes a set of tests specified to a package, with configurations and options, similar to using the Bamboo testing framework.

    This function performs the following steps:
    1. Validates input parameters and unpacks the provided package.
    2. Sets up a virtual frame buffer for graphical operations on Linux.
    3. Fetches necessary test paths from a repository if not provided.
    4. Reads and processes a JSON configuration file to identify test scripts and their details.
    5. Filters tests based on provided lists and groups, including handling missing configurations.
    6. Runs the filtered tests, either in parallel or serial mode, depending on the specified parameters.
    7. Generates an XML report of the test results.
    8. Cleans up by stopping the virtual frame buffer.

    Args:
        pkg (str): Path to the package to be tested.
        work_dir (str): Directory where the package will be unpacked and where tests will be executed.
        branch (str, optional): Git branch to fetch test paths from. Defaults to 'master' if not provided.
        test_group (str, optional): Comma-separated string of Jira component groups to filter tests by.
        test_list (str, optional): Comma-separated string of specific test names to include in the test run.
        test_paths (list, optional): List of directories where test scripts are located.
        test_config_path (str, optional): Path to the JSON configuration file that maps test scripts to their details. Defaults to a predefined path if not provided.
        ncores (int, optional): Number of cores to use for parallel tests. Defaults to 2.
        verbosity (bool, optional): If True, prints detailed information about tests and their configurations.
        pmode (str, optional): Mode of execution ('serial', 'parallel', or 'both'). Determines whether tests run in parallel or serially.
        tests_to_ignore (list, optional): List of test names to be ignored during execution.
        merge_target (str, optional): The branch to merge into before fetching tests. Defaults to None.

    Raises:
        Exception: If required parameters `pkg` or `work_dir` are missing or if a specified test is not found.

    Example:
        run_bamboo('path/to/package', 'working/directory', branch='feature-branch', test_group='component1,component2', test_list='test1,test2', verbosity=True, pmode='parallel')

    Notes:
        - Requires helper functions: unpack_pkg, fetch_tests, run_bamboo_test, and necessary imports for JSON handling and file operations.
        - Uses Xvfb for virtual display handling on non-Mac platforms.
        - Generates an XML report of the test results using the Xunit class.
        - The working directory is cleaned and restored after test execution.
    """
    
    if test_list is not None:
        test_list = [x.strip() for x in test_list.split(',')]
    if test_group is not None:
        test_group = [x.strip() for x in test_group.split(',')]

    print ("---------------     run_bamboo     ---------------")
    print ("Test list: {}\nTest group: {}".format(test_list,test_group))

    if pkg is None:
        raise Exception("Missing pkg")
    if work_dir is None:
        raise Exception("Missing work_dir")

    # Unpack the distribution
    exec_path, casatestutils_exec_path = unpack_pkg(pkg, work_dir, work_dir + "/pkg", default_timeout)

    print("Executable path: {}\nCasatestutils Path: {}".format(exec_path, casatestutils_exec_path))

    # Start Xvfb on Linux
    xvfb = xvfb_helper.XvfbHelper()
    if sys.platform != "darwin":
        xvfb.start_virtual_frame_buffer()

    if branch == None:
        branch = "master"

    print ("run_bamboo fetch_tests branch" + branch)

    # Clone a default set of repositories to if test paths are not provided from command line
    if len(test_paths) == 0 :
        test_paths = fetch_tests(str(work_dir), branch, merge_target, test_paths)

    if test_config_path == None:
       test_config_path = work_dir + "/casasources/casa6/casatestutils/casatestutils/component_to_test_map.json"
    # Read the JSON configuration
    print ("Reading config from: " + test_config_path)
    with open(test_config_path ) as f:
      test_config = json.load(f)

    # Get the actual tests as list
    test_config_elems = test_config['testlist']

    print("Test Paths: ", test_paths)

    # Match the test names provided in the JSON file to the actual test locations.
    tests_to_run = []
    for x in test_config_elems:
        for dir in test_paths:
            for currentpath, folders, files in os.walk(dir):
                for file in files:
                    if file == (x['testScript']+".py"):
                        test_location = os.path.join(currentpath, file)
                        if verbosity:
                            print("Found: " + test_location)
                            print("Script:", x['testScript'], test_location, x['testGroup'])
                        if x['timeout'] < 1:
                            timeout = default_timeout
                        else:
                            timeout = x['timeout']

                        opts = x['testOptions']
                        opts.sort()

                        tests_to_run.append(casa_test(x['testScript'],
                                                      test_location,
                                                      x['testGroup'],
                                                      x['testType'],
                                                      x['maintainer'],
                                                      x['maintainerEmail'],
                                                      tuple(opts),
                                                      x['comment'],
                                                      timeout))

    # Filter tests by test list
    if test_list is not None and len(test_list)>0:
        print ("Test list provided. Filtering tests.")
        tmp_tests_to_run = []
        for test in test_list:
            found = False
            for t1 in tests_to_run:
                if test == t1.name:
                    tmp_tests_to_run.append(t1)
                    found = True
            if not found:
                # If there is a test in the list but no configuration, add it without any options.
                # This can be useful for testing new scripts.
                print ("Test " + test + " configuration not found. Searching for the test...")
                print ("dir: " + dir )
                # Potential test location
                for dir in test_paths:
                    # Search for files (needed for casatools and casatasks)
                    for currentpath, folders, files in os.walk(dir):
                        for file in files:
                            if file == test + ".py":
                                test_location = os.path.join(currentpath, file)
                                print("Found: " + test_location)
                                print("No JSON configuration found. Test will be added to execution list without options.")
                                tmp_tests_to_run.append(casa_test(test, test_location, "","","","","",""))
                                found = True
            if not found:
                raise Exception("Couldn't locate test: " + test)
        tests_to_run = tmp_tests_to_run

    # Filter by Jira components
    if test_group is not None and len(test_group)>0:
        print("Jira component list provided. Filtering tests.")
        tmp_tests_to_run = []
        #print(test_group)
        for jira_component in test_group:
            found = False
            for t1 in tests_to_run:
                if jira_component.lower() in [x.lower() for x in t1.test_group]:
                    tmp_tests_to_run.append(t1)
                    found = True
            # Throw an exception is user provides a component that doesn't exist
            if not found:
                print ("WARNING: No tests found for jira_component " + jira_component + ". Check the contents of " + test_config_path)
        # Remove duplicates
        tests_to_run = set(tmp_tests_to_run)

    print("Subset tests:")
    for t in tests_to_run:
        if verbosity:
            print(t.name + " : " +
                  t.path + " : " +
                  t.test_type + " : " +
                  t.maintainer + " : " +
                  t.email + " : " +
                  str(t.options) + " : " +
                  str(t.test_group) + " : " +
                  str(t.timeout) + " : " +
                  t.comment)
        else:
            print(t.name)

    # Run tests
    if tests_to_ignore is not None:
        print("\nTests to Ignore: ",tests_to_ignore )
        indices = []
        for i, t in enumerate(tests_to_run):
            if t.name in tests_to_ignore:
                indices.append(i)
        tests_to_run = [v for i,v in enumerate(tests_to_run) if i not in indices]

    for test in tests_to_run:
        r = ShellRunner()
        xunit = Xunit()
        # Skip MPI on Darwin for now
        print("Running test: {} with options: {}".format(test.name, test.options))
        if "mpi" in test.options and sys.platform != "darwin" and ( pmode == 'parallel' or pmode == 'both'):
            print(f"Running test: {test.name} in MPI mode")
            casa_exe = exec_path + "/mpicasa"
            casaopts = "-n " + str(ncores) + " " + exec_path + "/casa" + " --nogui --nologger --log2term --agg " + cachedir + " "
            assert (test != None)
            cmd = (casa_exe + " " + casaopts + " -c " + test.path).split()
            cwd = work_dir + "/" + test.name

            print("Command: " + str(cmd))

            if pmode != 'both':
                print("Working directory: " + cwd)
                print("pmode: " + str(pmode))
                output, runtime = run_bamboo_test(r, cmd, test.timeout, cwd)
                xunit.append_result(test.name, str(runtime), len(output), output)

            elif pmode == 'both':
                cwd = work_dir + "/" + test.name + '_mpi'
                output, runtime = run_bamboo_test(r, cmd, test.timeout, cwd)
                xunit.append_result(test.name+"_mpi", str(runtime), len(output), output)

                if "casampi" in test.name:
                    continue
                print("Running test: {} in Serial mode".format(test.name + "_serial"))
                print("pmode: " + str(pmode))
                casaopts = " --nogui --nologger --log2term"
                casa_exe = exec_path + "/casa"
                assert test is not None
                cmd = (casa_exe + " " + casaopts + " -c " + test.path).split()
                cwd = work_dir + "/" + test.name + '_serial'
                output, runtime = run_bamboo_test(r, cmd, test.timeout, cwd)
                xunit.append_result(test.name+"_serial", str(runtime), len(output), output)
                print("")
            print("")
        elif "mpi" not in test.options and sys.platform != "darwin" and ( pmode == 'parallel' or pmode == 'both'):
            # Special Case when you have tests in the HPC / parallel list but no mpi test option
            print("Running test: {} in Serial mode".format(test.name))
            casaopts = " --nogui --nologger --log2term"
            casa_exe = exec_path + "/casa"
            assert (test != None)
            cmd = (casa_exe + " " + casaopts + " -c " + test.path).split()
            cwd = work_dir + "/" + test.name
            output, runtime = run_bamboo_test(r, cmd, test.timeout, cwd)
            xunit.append_result(test.name, str(runtime), len(output), output)
            print("")

        elif pmode == 'serial':
            if "casampi" in test.name:
                continue
            print("Running test: {} in Serial mode".format(test.name))
            casaopts = " --nogui --nologger --log2term"
            casa_exe = exec_path + "/casa"
            assert (test != None)
            cmd = (casa_exe + " " + casaopts + " -c " + test.path).split()
            cwd = work_dir + "/" + test.name
            output, runtime = run_bamboo_test(r, cmd, test.timeout, cwd)
            xunit.append_result(test.name, str(runtime), len(output), output)
            print("")

    xunit.generateXml("suite")

    # Close Xvfb on exit
    import atexit
    @atexit.register
    def goodbye():
        print("Stopping Xvfb.")
        if sys.platform != "darwin":
            xvfb.signal_stop_virtual_frame_buffer()
        print("Xvfb stopped.")

def run_bamboo_test(r, cmd, timeout, cwd):
    print("Running cmd " + str(cmd) + "in " + cwd)
    if not os.path.exists(cwd):
        os.makedirs(cwd)
    starttime = datetime.datetime.now()
    output = r.runshell(cmd, timeout,cwd)
    endtime = datetime.datetime.now()
    runtime = endtime - starttime

    return output, runtime



def get_casatestutils_exec_path(pkg_dir):
    """
    Search for the casatestutils runtest.py script in a package directory.

    Args:
        pkg_dir (str): Path to the root of the unpacked CASA package.

    Returns:
        str: Path to runtest.py if found, otherwise '/dev/null/'.
    """
    # Since runtest is no longer part of casatestutils, this may be removed.
    for currentpath, folders, files in os.walk(pkg_dir):
        for file in files:
            # print(">>>" + os.path.join(currentpath, file))
            if currentpath.endswith("casatestutils") and file == "runtest.py":
                return os.path.join(currentpath, file)
    return "/dev/null/"


def unpack_tarball(pkg, outputdir, default_timeout=1800):
    """
    Unpack a CASA tarball package into the specified output directory.

    Args:
        pkg (str): Path to the tarball file.
        outputdir (str): Directory to extract the tarball into.
        default_timeout (int, optional): Timeout for extraction in seconds. Default is 1800.

    Returns:
        str: Path to the root of the unpacked CASA installation.
    Raises:
        RuntimeError: If a CASA distribution directory is not found after extraction.
    """
    print("Unpacking tarball: " + pkg + " to " + outputdir)
    cmd = ("tar -xf " + pkg + " -C " + outputdir).split()
    print(cmd)
    r = ShellRunner()
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())

    installpath = None

    print("Outputdir contents:" + outputdir)
    for root, dirs, files in os.walk(outputdir):
        for d in dirs:
            print(" " + d)
            if d.startswith("casa-"):
                installpath = d
                print("installpath: " + installpath)
        break

    if installpath is None:
        raise RuntimeError(
            "Couldn't find a directory that looks like a Casa distribution. Expected directory name to start with 'casa-'"
        )
    return outputdir + "/" + installpath


def unpack_dmg(pkg, work_dir, outputdir, default_timeout=1800):
    """
    Unpack a CASA .dmg package into the specified output directory (macOS only).

    Args:
        pkg (str): Path to the .dmg file.
        work_dir (str): Working directory for mounting.
        outputdir (str): Directory to extract the app into.
        default_timeout (int, optional): Timeout for extraction in seconds. Default is 1800.

    Returns:
        str: Path to the CASA.app directory in the output location.
    """
    mountpoint = work_dir + "/mnt"
    if not os.path.exists(mountpoint):
        os.makedirs(mountpoint)

    print("Unpacking dmg: " + pkg + " to " + outputdir)
    cmd = ("hdiutil attach " + pkg + " -mountpoint " + mountpoint).split()
    r = ShellRunner()
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())
    installpath = outputdir + "/CASA.app"
    cmd = ("ditto " + mountpoint + "/CASA.app " + outputdir + "/CASA.app").split()
    r = ShellRunner()
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())
    cmd = ("hdiutil detach " + mountpoint).split()
    r = ShellRunner()
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())
    return installpath


def unpack_pkg(pkg, work_dir, outputdir, default_timeout=1800):
    """
    Unpack a CASA package (tarball or dmg) and return the executable and test script paths.

    Args:
        pkg (str): Path to the package file.
        work_dir (str): Working directory for extraction/mounting.
        outputdir (str): Directory to extract the package into.
        default_timeout (int, optional): Timeout for extraction in seconds. Default is 1800.

    Returns:
        tuple: (exec_path, casatestutils_exec_path)
            exec_path (str): Path to the CASA executable directory.
            casatestutils_exec_path (str): Path to the casatestutils runtest.py script.
    Raises:
        Exception: If the OS is unknown or required paths are not found.
    """
    if not os.path.exists(outputdir):
        os.makedirs(outputdir)
    if platform.system() == "Linux":
        installpath = unpack_tarball(pkg, outputdir, default_timeout)
        print("Package root: " + installpath)
        exec_path = installpath + "/bin"
    elif platform.system() == "Darwin":
        installpath = unpack_dmg(pkg, work_dir, outputdir, default_timeout)
        print("Package root: " + installpath)
        exec_path = installpath + "/Contents/MacOS"
    else:
        raise Exception("Unknown operating system")
    if exec_path is None:
        raise Exception("Couldn't find casa executable path")
    casatestutils_exec_path = get_casatestutils_exec_path(installpath)
    if casatestutils_exec_path == None:
        raise Exception("Couldn't find casatestutils")
    return exec_path, casatestutils_exec_path