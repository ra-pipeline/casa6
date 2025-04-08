import os
import re
import sys
import shutil
import platform
import subprocess
from subprocess import call as Proc
import glob

from setuptools import setup, Extension
from distutils.command.build import build
from setuptools.command.build_ext import build_ext

from urllib import request
from shutil import copyfileobj
from distutils.dir_util import copy_tree

def compute_version():
    # If version.txt is found then use it. This would be the case if
    # building from source tarball, which is not longer a git repo.
    # Otherwise get the version using some logic on the git history and tags.
    if not os.path.exists("version.txt") :
        print("Getting version from git... ")
        with open("version.txt", "w") as version_stdout:
            proc = subprocess.Popen( [ "scripts/version" ], stdout=version_stdout, stderr=subprocess.PIPE )
            out,err = proc.communicate()
    with open("version.txt", "r") as version_stdout:
        out_version = version_stdout.readline()

    devbranchtag = out_version.split(" ")[0].strip() 
    releasetag = out_version.split(" ")[1].strip()
    dirty=""
    if (len(out_version.split(" ")) == 3): 
        print("Latest commit doesn't have a tag. Adding -dirty flag to version string.")
        dirty="+" + out_version.split(" ")[2].strip() # "+" denotes local version identifier as described in PEP440
    devbranchversion = ""
    devbranchrevision = ""
    if (devbranchtag != releasetag):
        devbranchrevision = devbranchtag.split("-")[-1]
        if (devbranchtag.startswith("CAS-")):
            devbranchversion=devbranchtag.split("-")[1] 
        else:
            devbranchversion=100
        devbranchrevision = devbranchtag.split("-")[-1]

    casatestutils_version = '%s%s' % (releasetag,dirty)
    if devbranchversion !="":
        casatestutils_version = '%sa%s.dev%s%s' % (releasetag,devbranchversion,devbranchrevision,dirty)
    print("casatestutils version: ", casatestutils_version)
    return casatestutils_version

def setup_package():

    META_DATA = dict(
        zip_safe=False,
        )

    if '--help' in sys.argv[1:] or \
      sys.argv[1] in ('--help-commands', 'egg_info', '--version'):
        pass
    else:

        META_DATA["version"] = compute_version()
      
    setup(**META_DATA)
    if os.path.exists("version.txt") and "sdist" in sys.argv:
        os.remove("version.txt")

if __name__ == '__main__':
    setup_package()