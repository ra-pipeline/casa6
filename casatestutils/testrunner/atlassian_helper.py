import os
import platform

from .shell_runner import ShellRunner

def get_casatestutils_exec_path(pkg_dir):
    """
    Search for the 'runtest.py' script within the 'casatestutils' directory inside the given package directory.

    Parameters:
        pkg_dir (str): The root directory to start searching from.

    Returns:
        str: The full path to 'runtest.py' if found; otherwise, returns '/dev/null/'.

    Notes:
        This function is used to locate the casatestutils executable path, specifically the 'runtest.py' script.
        Since 'runtest' is no longer part of casatestutils, this search might be deprecated in the future.
    """
    # Walk through all directories and files starting from pkg_dir
    for currentpath, folders, files in os.walk(pkg_dir):
        for file in files:
            # Debug print statement for tracing files (commented out)
            #print(">>>" + os.path.join(currentpath, file))
            # Check if current directory ends with 'casatestutils' and contains 'runtest.py'
            if currentpath.endswith('casatestutils') and file == 'runtest.py':
                return(os.path.join(currentpath, file))
    # Return a dummy path if not found
    return "/dev/null/"

def unpack_tarball(pkg, outputdir, default_timeout=1800):
    """
    Unpack a tarball package into the specified output directory.

    Parameters:
        pkg (str): Path to the tarball package file.
        outputdir (str): Directory where the tarball will be extracted.
        default_timeout (int, optional): Timeout in seconds for shell commands. Defaults to 1800.

    Returns:
        str: The path to the extracted Casa installation directory (starting with 'casa-').

    Raises:
        RuntimeError: If a directory starting with 'casa-' is not found after extraction.

    Notes:
        Assumes that the extracted directory will start with 'casa-'.
    """
    print ("Unpacking tarball: " + pkg + " to " +  outputdir)
    # Construct the tar extraction command
    cmd = ("tar -xf " + pkg + " -C " + outputdir).split()
    print(cmd)
    r = ShellRunner()
    # Execute the tar command with the specified timeout
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())

    installpath = None

    print("Outputdir contents:" + outputdir)
    # List contents of outputdir to find the Casa directory
    for root, dirs, files in os.walk(outputdir):
        for d in dirs:
            print(" " + d)
            # Look for directory starting with 'casa-'
            if d.startswith("casa-"):
                installpath = d
                print("installpath: " + installpath)
        # Only check the top-level directories
        break

    if installpath is None:
        raise  RuntimeError("Couldn't find a directory that looks like a Casa distribution. Expected directory name to start with 'casa-'")
    return outputdir + "/" + installpath

def unpack_dmg(pkg, work_dir, outputdir, default_timeout=1800):
    """
    Unpack a macOS DMG package into the specified output directory.

    Parameters:
        pkg (str): Path to the DMG package file.
        work_dir (str): Working directory used for mounting the DMG.
        outputdir (str): Directory where the DMG contents will be copied.
        default_timeout (int, optional): Timeout in seconds for shell commands. Defaults to 1800.

    Returns:
        str: The path to the extracted Casa application directory ('CASA.app').

    Notes:
        This function mounts the DMG, copies the CASA.app bundle, and then detaches the mount.
        It assumes the presence of 'hdiutil' and 'ditto' utilities on macOS.
    """
    mountpoint = work_dir + "/mnt"
    # Create mountpoint directory if it does not exist
    if not os.path.exists(mountpoint):
        os.makedirs(mountpoint)

    print ("Unpacking dmg: " + pkg + " to " +  outputdir)
    # Attach the DMG to the mountpoint
    cmd = ("hdiutil attach " + pkg + " -mountpoint " + mountpoint).split()
    r = ShellRunner()
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())
    installpath = outputdir + "/CASA.app"
    # Copy the CASA.app bundle from the mounted image to the output directory
    cmd = ("ditto " + mountpoint + "/CASA.app " + outputdir + "/CASA.app").split()
    r = ShellRunner()
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())
    # Detach the mounted DMG
    cmd = ("hdiutil detach " + mountpoint).split()
    r = ShellRunner()
    output = r.runshell(cmd, default_timeout, cwd=os.getcwd())
    return installpath

def unpack_pkg(pkg, work_dir, outputdir, default_timeout=1800):
    """
    Unpack a Casa package depending on the operating system (Linux or macOS).

    Parameters:
        pkg (str): Path to the package file (tarball or DMG).
        work_dir (str): Working directory used for temporary operations.
        outputdir (str): Directory where the package will be unpacked.
        default_timeout (int, optional): Timeout in seconds for shell commands. Defaults to 1800.

    Returns:
        tuple: A tuple containing:
            - exec_path (str): Path to the Casa executables.
            - casatestutils_exec_path (str): Path to the casatestutils executable ('runtest.py').

    Raises:
        Exception: If the operating system is unknown or if required paths cannot be found.

    Notes:
        On Linux, expects a tarball package; on macOS, expects a DMG package.
        The function creates output directories if they do not exist.
    """
    # Ensure the output directory exists
    if not os.path.exists(outputdir):
        os.makedirs(outputdir)

    # Platform-specific unpacking logic
    if platform.system() == "Linux":
        # Unpack tarball on Linux
        installpath = unpack_tarball(pkg, outputdir, default_timeout)
        print ("Package root: " + installpath)
        exec_path = installpath + "/bin"
    elif platform.system() == "Darwin":
        # Unpack DMG on macOS
        installpath = unpack_dmg(pkg,work_dir, outputdir, default_timeout)
        print("Package root: " + installpath)
        exec_path = installpath + "/Contents/MacOS"
    else:
        # Unsupported operating system
        raise Exception("Unknown operating system")

    if exec_path is None:
        raise Exception ("Couldn't find casa executable path")

    # Locate casatestutils executable path
    casatestutils_exec_path = get_casatestutils_exec_path(installpath)
    if casatestutils_exec_path == None:
        raise Exception("Couldn't find casatestutils")

    return exec_path, casatestutils_exec_path
