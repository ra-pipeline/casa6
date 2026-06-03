import sys
import os
import shutil
from subprocess import Popen, PIPE
import setuptools

def str_encode(s):
    return bytes(s,sys.getdefaultencoding())

def str_decode(bs):
    return bs.decode(sys.getdefaultencoding(),"strict")

def pipe_decode(output):
    if isinstance(output,bytes) or isinstance(output,bytearray):
        return str_decode(output)
    elif isinstance(output,tuple):
        return (str_decode(output[0]),str_decode(output[1]))
    else:
        return ("","")

def compute_version( ):
    proc = Popen( [ "./version" ], stdout=PIPE, stderr=PIPE )
    out,err = pipe_decode(proc.communicate( ))
    #print(out)
    devbranchtag = out.split(" ")[0].strip()
    #print(devbranchtag)
    releasetag = out.split(" ")[1].strip()
    dirty=""
    if (len(out.split(" ")) == 3):
        print("Latest commit doesn't have a tag. Adding -dirty flag to version string.")
        dirty="+" + out.split(" ")[2].strip() # "+" denotes local version identifier as described in PEP440
    #print(releasetag)
    devbranchversion = ""
    devbranchrevision = ""
    if (devbranchtag != releasetag):
        devbranchrevision = devbranchtag.split("-")[-1]
        if (devbranchtag.startswith("CAS-")):
            devbranchversion=devbranchtag.split("-")[1]
        else:
            devbranchversion=100
        devbranchrevision = devbranchtag.split("-")[-1]
    else:
        isDevBranch = False
    (major, minor, patch, feature) = releasetag.split(".")
    #print(major, minor, patch, feature, devbranchversion, devbranchrevision, dirty)
    return(int(major), int(minor), int(patch), int(feature), devbranchversion, devbranchrevision, dirty)

def get_version():
    (casatestutils_major,casatestutils_minor,casatestutils_patch,casatestutils_feature, devbranchversion, devbranchrevision, dirty) = compute_version( )
    #print(casatestutils_major, casatestutils_minor, casatestutils_patch, casatestutils_feature, devbranchversion, devbranchrevision, dirty)
    casatestutils_version = '%d.%d.%d.%d%s' % (casatestutils_major,casatestutils_minor,casatestutils_patch,casatestutils_feature,dirty)
    if devbranchversion !="":
        casatestutils_version = '%d.%d.%d.%da%s.dev%s%s' % (casatestutils_major,casatestutils_minor,casatestutils_patch,casatestutils_feature,devbranchversion,devbranchrevision,dirty)
    with open("casatestutils_version","w") as version_file:
        version_file.write(casatestutils_version + "\n")
    return casatestutils_version

def read_version():
    with open("casatestutils/casatestutils_version","r") as version_file:
        casatestutils_version = version_file.readline().strip()
    return casatestutils_version

try:
    runtest_path = os.path.join(os.getcwd(),"casatestutils","runtest.py")
    shutil.copyfile("runtest.py", runtest_path)
except Exception as e:
    #print("Error copying runtest.py to casatestutils package: ", e)
    pass

try:
    version_path = os.path.join(os.getcwd(),"casatestutils","casatestutils_version")
    shutil.copy2("casatestutils_version", version_path)
except Exception as e:
    #print("Error copying version to casatestutils package: ", e)
    pass

try:
    __version__ = get_version()
except Exception as e:
    __version__ = read_version()

with open("README.md", "r") as fh:
    long_description = fh.read()

setuptools.setup(
    version=__version__,
    packages=setuptools.find_packages(),
    long_description=long_description,
    long_description_content_type="text/markdown"
)