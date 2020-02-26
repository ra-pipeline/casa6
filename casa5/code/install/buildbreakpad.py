import os
import sys
import subprocess
from subprocess import call as Proc
from subprocess import Popen, PIPE
import shutil

# From setup.py

pyversion = float(sys.version_info[0]) + float(sys.version_info[1]) / 10.0
if pyversion < 3:
    str_encode = str
    str_decode = str

    def pipe_decode(output):
        return output
else:
    def str_encode(s):
        return bytes(s,sys.getdefaultencoding())

    def str_decode(bs):
        return bs.decode(sys.getdefaultencoding(), "strict")

    def pipe_decode(output):
        if isinstance(output,bytes) or isinstance(output,bytearray):
            return str_decode(output)
        elif isinstance(output,tuple):
            return str_decode(output[0]),str_decode(output[1])
        else:
            return ("","")


def run_process( cmd, err, dir=".", stdin=None, env=None ):
    print("\t]=> %s (cwd: %s)" % (cmd,os.path.abspath(dir)))
    sys.stdout.flush( )
    proc = Popen( cmd, cwd=dir, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=None if env is None else dict(os.environ,**env) ) if stdin is None else Popen( cmd, cwd=dir, stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=stdin, env=None if env is None else dict(os.environ, **env) )
    out,err = pipe_decode(proc.communicate())
    exit_code = proc.wait()
    if proc.returncode != 0:
        print("failure...")
        print(err)
        sys.stdout.flush()
        sys.exit(err)
    print(out)
    return proc.returncode


# Install breakpad
binary_dir = "/tmp"
breakpad_root = binary_dir + "/breakpad"
breakpad_timestamp = "180213"
breakpad_url_at_casa = "https://casa.nrao.edu/download/devel/breakpad/"
breakpad_archive_file = "breakpad-from-google-" + breakpad_timestamp + "-patch3.tgz"
breakpad_archive_url = breakpad_url_at_casa + "/" + breakpad_archive_file
extra_env = os.environ

#install_breakpad (${Breakpad_Root} ${Breakpad_ArchiveFile} ${Breakpad_ArchiveUrl})
#if ( APPLE )
#    set (Breakpad_Library "${Breakpad_Root}/breakpad-distro/src/client/mac/build/Release/Breakpad.framework/Versions/Current/Breakpad" CACHE STRING "Full filespec for breakpad")
#    set (Breakpad_IncludeRoot "${Breakpad_Root}/breakpad-distro/src" CACHE STRING "Location of breakpad include file root")
#else ()
#    set (Breakpad_Library "${Breakpad_Root}/libbreakpad_client.a" CACHE STRING "Full filespec for libbreakpad.a")
#    set (Breakpad_IncludeRoot "${Breakpad_Root}/breakpad-distro/src" CACHE STRING "Location of breakpad include file root")
#endif ()


def download_breakpad():
    print ("Downloading breakpad")
    if not os.path.isdir(breakpad_root):
        os.makedirs(breakpad_root)
    if not os.path.isfile(breakpad_root + "/" + breakpad_archive_file):
        run_process(["curl", "-L", "-O", breakpad_archive_url], err='Breakpad download failed', dir=breakpad_root, env=extra_env)

    if not os.path.isdir(breakpad_root +"/breakpad-distro"):
        if sys.platform =='darwin':
            run_process(["tar", "xf", breakpad_archive_file], err='Extracting Breakpad tarfile failed', dir=breakpad_root, env=extra_env)
        else:
            run_process(["tar", "xf", breakpad_archive_file,'--exclude=".git"', "--overwrite"], err='Extracting Breakpad tarfile failed', dir=breakpad_root, env=extra_env)
    else:
        print ("Using existing Breakpad from " + breakpad_root +"/breakpad-distro")


def install_breakpad():
    print ("Installing breakpad")

    def configure_breakpad():
        print("Configuring breakpad")
        c_compiler = "blah"
        cxx_compiler = "blah"
        config_command = ["./configure", "CC=" + c_compiler, "CXX=" + cxx_compiler]
        if sys.platform == 'darwin':
            config_command = ["./configure"]
        run_process(config_command, err='Breakpad configure failed', dir=breakpad_root + "/breakpad-distro", env=extra_env)

    def build_breakpad():
        print("Building Breakpad...")
        # Builds breakpad on Linux but only minidump_stackwalk on Mac
        run_process("make", err='make failed', dir=breakpad_root + "/breakpad-distro", env=extra_env)
        # Build the rest of the required components on Mac
        if sys.platform == 'darwin':
            print("Building Breakpad Client")
            cmd = ['xcodebuild', '-sdk', 'macosx', 'GCC_VERSION=com.apple.compilers.llvm.clang.1_0', 'OTHER_CFLAGS=-stdlib=libc++', '"OTHER_LDFLAGS=-stdlib=libc++ -headerpad_max_install_names"']
            run_process(cmd, err='make failed', dir=breakpad_root + "/breakpad-distro/src/client/mac", env=extra_env)
            print("Building dump_syms")
            cmd = ['xcodebuild', '-sdk', 'macosx', 'GCC_VERSION=com.apple.compilers.llvm.clang.1_0', 'OTHER_CFLAGS=-stdlib=libc++', '"OTHER_LDFLAGS=-stdlib=libc++ -headerpad_max_install_names"']
            run_process(cmd, err='make failed', dir=breakpad_root + "/breakpad-distro/src/tools/mac/dump_syms", env=extra_env)
            print("Extract full paths for the libraries.")
            run_process(['perl', './fixbreakpadframeworkrefs.pl', binary_dir], err='make failed', dir=".", env=extra_env)
        else:
            print("Copy libbreakpad_client.a here")
            shutil.copyfile('./breakpad-distro/src/client/linux/libbreakpad_client.a', '.')

    if sys.platform == 'darwin':
        breakpad_dylib = breakpad_root + "/breakpad-distro/src/client/mac/build/Release/Breakpad.framework/Versions/A/Resources/breakpadUtilities.dylib"
    else:
        breakpad_dylib = breakpad_root + "/libbreakpad_client"
    if not os.path.isfile(breakpad_dylib):
        configure_breakpad()
        build_breakpad()
    else:
        print ("Using existing breakpad installation")


print(sys.platform)
download_breakpad()
install_breakpad()
