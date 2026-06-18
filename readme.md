# CASA

This repository contains the sources of the [CASA](https://casa.nrao.edu/) package.

CASA, the Common Astronomy Software Applications package, is the primary data processing software for the Atacama Large Millimeter/submillimeter Array [ALMA](https://www.almaobservatory.org/en/home/) and NSF's Karl G. Jansky Very Large Array [VLA](https://public.nrao.edu/visit/very-large-array/), and is frequently used also for other radio telescopes.

The CASA software can process data from both single-dish and aperture-synthesis telescopes, and one of its core functionalities is to support the data reduction and imaging pipelines for ALMA, VLA and the VLA Sky Survey [VLASS](https://public.nrao.edu/vlass/).

A full description of all the functionality is descried in the [User documentation](https://casadocs.readthedocs.io/en/stable/).

## User installation

CASA is available as Python wheels from a [PyPI repository](https://casa-pip.nrao.edu/).
These wheels are compatible with Python 3.8 and Python 3.10 in Linux and macOS platforms.

The recommended way to install CASA is using a virtual environment:
```
$: python3 -m venv myvenv
$: source myvenv/bin/activate
(myvenv) $: pip install --upgrade pip wheel
(myvenv) $: pip install casatasks
```

This will install the following Python packages:

  * [casatools](casatools/readme.md) -- the C++ tools with a minimal Python layer
  * [casatasks](casatasks/readme.md) -- a pure Python layer which provides a higher level of abstraction

However, users are free to install CASA's wheels as they like.

## Source code organization

[casatasks](casatasks/readme.md) contains the high level components that the users use for their data processing.
[casatools](casatools/readme.md) offers a lower level Python interface that is used mainly by the casatasks but can also be used by experienced users.
[casacpp](casatools/src/code) implements the low level C++ algorithms that are used by casatools.

## Developer builds

See [the CASA build guide](casa_build_guide.md).

## Testing with Viewer and PlotMS in a development environment

To test interactive clean, or Viewer and PlotMS in general, a specific variants of the wheels need to be used. This is needed so that the GRPC versions are compatible between Casatools and Viewer/PlotMS. The previous version of the build system built GRPC as part of the Casatools package but the current system uses prebuilt rpms/ports.

It is also important to note that protobuf version 3.20.x is the latest supported version. This can be installed with pip: "pip install protobuf==3.20.3".

Linux versions of PlotMS and Viewer

https://casa-pip.nrao.edu/repository/casa-test-wheel/packages/casaviewer/1.7.1/casaviewer-1.7.1-py3-none-manylinux_2_5_x86_64.manylinux1_x86_64.manylinux_2_17_x86_64.manylinux2014_x86_64.whl

https://casa-pip.nrao.edu/repository/casa-test-wheel/packages/casaplotms/1.9.1/casaplotms-1.9.1-py3-none-manylinux_2_5_x86_64.manylinux1_x86_64.manylinux_2_17_x86_64.manylinux2014_x86_64.whl


macOS version of PlotMS (Viewer is no longer built on Macs).

https://casa-pip.nrao.edu/repository/casa-test-wheel/packages/casaplotms/1.9.1/casaplotms-1.9.1-py3-none-macosx_12_0_x86_64.whl

When a feature requires both casacore and casa change
 
Making changes in Casacore 


1. Create a Casacore fork in GitHub

2. Create a Casa branch in BitBucket

3. Clone the repository and checkout your branch


git clone --recursive https://open-bitbucket.nrao.edu/scm/casa/casa6.git
cd casa6/casatools
git checkout CAS-1234


4. Create a casacore branch

cd casacore
git checkout master
git pull
git branch mycasacorefeature
git checkout mycasacorefeature


5. Make your changes in casacore

6. Make your changes in the rest of the branch

7. Test locally

8. Push the Casacore changes to your fork in GitHub

cd casa6/casacore
git remote add mycasacore https://github.com/vsuorant/casacore
git push mycasacore mycasacorefeature


9. Create a pull request in GitHub

10. Wait for the pull request to be applied (you must wait since the master submodule doesn't know about your fork, so you can't point the submodule there)

11. Update the submodule reference in your branch

cd casa6/casatools
git checkout CAS-1234
cd casacore
git checkout master
git pull
cd ..
git add casacore
git commit --amend (this will amend your latest commit. If you would rather have a separate commit, leave the --amend out)


12. Push your changes to BitBucket

git push origin CAS-1234


Switching Casacore remotes and branches

Sometimes you need or want to add more remotes for Casacore changes. To add a remote do:

git remote add mycasacore https://github.com/vsuorant/casacore
If you want to make your casacore master "track" the master in the new remote, do the following:

git fetch mycasacore
 
git checkout -B master central-casacore/master



## CASA's GUIs

The primary GUIs [casaviewer](https://open-bitbucket.nrao.edu/projects/CASA/repos/casaviewer/browse)
and [casaplotms](https://open-bitbucket.nrao.edu/projects/CASA/repos/casaplotms/browse) are available
as separate modules. These allow the GUIs to be loaded and used.

Some of the GUI tools available as part of CASA 5 are only available in the packaged tar-file based
distribution of CASA 6. The GUIs that are currently only available in the monolithic version of
CASA 6 currently includes:

  1. casabrowser
  2. casafeather
  3. casalogger
  4. casaplotserver

## Code coverage

It is possible to build CASA with coverage instrumentation enabled as part of the build, and then measure the line coverage of tests across the python binding. This procedure has been implemented as a [bamboo job](https://open-bamboo.nrao.edu/browse/CASASPECS-CMAKECOV) following CAS-14220. Here is a description of the steps required to reproduce this in a local developer build.

### Changes to casacpp cmake command

In order to enable [gcov](https://gcc.gnu.org/onlinedocs/gcc/Gcov-Intro.html) in builds, it is required to add the special option `--coverage` to gcc. The options `-shared` and `-fPIC` are also used. In addition, linking to the `gcov` library should be done. These steps can be accomplished by adding the following statements to casatools/src/code/CMakeLists.txt:
```
add_compile_options(-shared -fPIC --coverage)
link_libraries(gcov)
```
It is important to note that these options will only yield useful results if the build type is set to Debug, which turns off optimizations and lets the line-by-line coverage be calculated accurately. This can be accomplished by adding the following argument to the casacpp cmake call at $build_root/casa6/casatools/src/code:
```
-DCMAKE_BUILD_TYPE=Debug
```
These changes are exposed in the automated build scripts (of the casa-build-utils repository) via the use of a keyword `-DUSE_GCOV=ON`. This method of adding coverage instrumentation to casacpp has also been tested following the makefile build process.

### Generating reports:

In order to verify that coverage was succesfully enabled for a casa build, it can be helpful to verify that the build indeed produced the expected note files which are used to generate reports of the measurement (read more [here](https://gcc.gnu.org/onlinedocs/gcc/Gcov-Data-Files.html)). The presence of these files can be detected using shell commands such as:
```
find /my/build/directory/ -name "*.gcno" -printf "%T+ %p\n"
find /my/build/directory/ -name "*.gcda" -printf "%T+ %p\n"
```
The process of coverage measurement followed by the automated bamboo plan is first zero the counters using lcov and its related binaries, then run rests, then generate an HTML report. If trying to do this in a local build, make sure that [https://github.com/linux-test-project/lcov/releases/download/v1.16/lcov-1.16.tar.gz](lcov) has been downloaded, uncompressed, and its executables put somewhere on the PATH, like this:
```
cd /tmp
curl -L -O https://github.com/linux-test-project/lcov/releases/download/v1.16/lcov-1.16.tar.gz
tar -xzvf lcov-1.16.tar.gz
cp lcov-1.16/bin/lcov lcov-1.16/bin/gen* /home/casatest/bin/
export PATH=$PATH:/home/casatest/bin/
```
It is now possible to zero out the coverage note files, run tests, and generate an HTML report that includes the changes:
```
# zero out the note files
lcov --directory ./build --zerocounters

# run C++ unit tests, which will induce a change in the coverage note files
cd /source/casa6/casatools/src/code/build && ctest -T test --output-on-failure

# run all the python task tests, which will induce a change in the coverage note files even across the python binding!
pytest /source/casa6/casatasks/tests/tasks/

# generate a coverage report from the linked gcno+gcda files
lcov --directory ./build --capture --output-file casacpp_coverage.info --ignore-errors gcov,source,graph
genhtml casacpp_coverage.info -o casacpp_coverage.htmlreport --ignore-errors source
```
The output of this process (casacpp_coverage.htmlreport) is static HTML which can be loaded into a web browser and examined. Repeating this process after another build will yield a different report that, when compared against the previous one, can demonstrate a measurement of the change in source coverage by addition of tests.
