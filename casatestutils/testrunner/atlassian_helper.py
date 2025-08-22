"""
atlassian_helper.py
-------------------
Helpers for unpacking and locating CASA distributions in various package formats (tarball, dmg, pkg).
Provides utilities to extract, mount, and find executables and test scripts for CASA test automation pipelines.
"""

import os
import platform

from .shell_runner import ShellRunner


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
