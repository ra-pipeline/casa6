# CASA Developer Build Guide
*Common Astronomy Software Applications*

---

## Contents

1. [Path Variables](#path-variables)
1. [Platform Prerequisites](#platform-prerequisites)
   - [RHEL 8 / Rocky Linux 8](#rhel8)
   - [Fedora 36](#fedora36)
   - [Ubuntu 22.04](#ubuntu2204)
   - [Debian 11](#debian11)
   - [macOS Intel 11/12 — MacPorts](#macos-intel)
   - [macOS ARM64 13/14 — MacPorts + Qt6](#macos-arm64-1314)
   - [macOS ARM64 26 — MacPorts + Qt6](#macos-arm64-26)
1. [Common Build Steps](#common-build-steps)
   - [Step 2 — ccache](#step2-ccache)
   - [Step 3a — libsakura](#step3a-libsakura)
   - [Step 3b — casacore](#step3b-casacore)
   - [Step 4 — casacpp](#step4-casacpp)
   - [Step 5a — casatools wheel](#step5a-casatools)
   - [Step 5b — casatasks wheel](#step5b-casatasks)
1. [Makefile Shortcut](#makefile-shortcut)
1. [Incremental Builds](#incremental-builds)
1. [Debug Builds](#debug-builds)
1. [Code Coverage Builds](#codecov-builds)

---

<a name="path-variables"></a>

## Path Variables

Define these in your shell before following any build steps. All subsequent instructions use them as placeholders.

| Variable | Purpose |
|---|---|
| `$CASAINSTALL` | Where compiled software will be installed |
| `$CASASRC` | Directory containing your git clone of the CASA6 repository |
| `$CASABUILD` | Temporary build directory (can be deleted after install) |
| `$CASATESTDIR` | Directory for running CASA tests |

```bash
# bash / zsh
export CASAINSTALL=/installation/path/
export CASASRC=/path/to/cloned/casa6/
export CASABUILD=/temporary/build/path/
export CASATESTDIR=/testdir/path/
```

```bash
# csh / tcsh
setenv CASAINSTALL /installation/path/
setenv CASASRC /path/to/cloned/casa6/
setenv CASABUILD /temporary/build/path/
setenv CASATESTDIR /testdir/path/
```

> **Note:** Run `git submodule update --init --recursive` inside `$CASASRC` before building casacore.

---

<a name="platform-prerequisites"></a>
## Platform Prerequisites

Each section below covers **Step 1 only** — installing system packages for your OS. Once done, proceed to [Common Build Steps](#common-build-steps).

---

<a name="rhel8"></a>
### RHEL 8 / Rocky Linux 8

#### Enable Additional Repositories

```bash
dnf -y install epel-release dnf-plugins-core
dnf config-manager --set-enabled powertools
```

> **Note:** On RHEL 8.5, CodeReady Builder is at `codeready-builder-for-rhel-8-x86_64-rpms`. On NRAO systems, use `nrao-rhel-8.repo` and `nrao-epel-8.repo` — both should already be installed.

#### Casacore Dependencies

```bash
sudo dnf -y install git cmake gcc-c++ gcc-gfortran gtest-devel ccache \
    readline-devel ncurses-devel blas-devel lapack-devel cfitsio-devel \
    fftw-devel wcslib-devel python3.12 python3.12-devel python3.12-numpy \
    flex bison tar curl
```

#### libsakura Dependencies

```bash
sudo dnf -y install eigen3-devel fftw-devel
```

#### CASA Build Dependencies

```bash
sudo dnf -y install java-11-openjdk-devel chrpath python3.12-wheel \
    python3.12-numpy swig pkgconf-pkg-config xerces-c-devel \
    libxml2-devel libxslt-devel gsl-devel sqlite-devel wcslib-devel \
    openmpi-devel xorg-x11-server-Xvfb
```

#### Set Python 3.12 as Default

```bash
sudo alternatives --set python /usr/bin/python3.12
sudo alternatives --set python3 /usr/bin/python3.12
```

#### Install gRPC / Protobuf

```bash
dnf -y install https://casa.nrao.edu/download/devel/grpc/el8-1.18/protobuf-3.6.1-3.el8.x86_64.rpm
dnf -y install https://casa.nrao.edu/download/devel/grpc/el8-1.18/protobuf-compiler-3.6.1-3.el8.x86_64.rpm
dnf -y install https://casa.nrao.edu/download/devel/grpc/el8-1.18/protobuf-devel-3.6.1-3.el8.x86_64.rpm
dnf -y install https://casa.nrao.edu/download/devel/grpc/el8-1.18/grpc-1.18.0-2.el8.x86_64.rpm
dnf -y install https://casa.nrao.edu/download/devel/grpc/el8-1.18/grpc-devel-1.18.0-2.el8.x86_64.rpm
dnf -y install https://casa.nrao.edu/download/devel/grpc/el8-1.18/grpc-plugins-1.18.0-2.el8.x86_64.rpm
```

➡ **Next:** [Common Build Steps](#common-build-steps)

---

<a name="fedora36"></a>
### Fedora 36

#### Casacore Dependencies

```bash
sudo dnf -y install git cmake gcc-c++ gcc-gfortran gtest-devel ccache \
    readline-devel ncurses-devel blas-devel lapack-devel cfitsio-devel \
    fftw-devel wcslib-devel python3 python3-devel python3-numpy \
    python-unversioned-command flex bison tar curl
```

#### libsakura Dependencies

```bash
sudo dnf -y install eigen3-devel fftw-devel
```

#### CASA Build Dependencies

```bash
sudo dnf -y install java-*-openjdk-devel chrpath perl-File-Fetch \
    python3-scipy python3-matplotlib python3-certifi \
    python3-pytest-xvfb python3-pytest python3-wheel python3-build \
    python3-numpy swig pkgconf-pkg-config xerces-c-devel \
    libxml2-devel libxslt-devel gsl-devel sqlite-devel \
    protobuf-compiler grpc grpc-devel grpc-plugins wcslib-devel \
    openmpi-devel xorg-x11-server-Xvfb redhat-lsb-core patchelf ImageMagick
```

➡ **Next:** [Common Build Steps](#common-build-steps)

---

<a name="ubuntu2204"></a>
### Ubuntu 22.04

#### Casacore Dependencies

```bash
sudo apt -y install git g++ cmake gfortran libreadline-dev \
    libncurses5-dev libblas-dev liblapack-dev libfftw3-dev \
    libcfitsio-dev wcslib-dev python3-numpy python-is-python3 \
    flex bison tar curl
```

#### libsakura Dependencies

```bash
sudo apt -y install libfftw3-dev libeigen3-dev
```

#### CASA Build Dependencies

```bash
sudo apt -y install default-jdk python3-scipy python3-matplotlib \
    python3-certifi python3-pytest-xvfb python3-pytest python3-wheel \
    python3-venv python3-build python3-numpy swig ccache pkg-config \
    libxerces-c-dev libxml2-dev libxslt1-dev libgsl-dev libsqlite3-dev \
    protobuf-compiler-grpc libgrpc-dev grpc-proto libgrpc++-dev \
    wcslib-dev libopenmpi-dev openmpi-bin xvfb patchelf imagemagick \
    libxml2-utils
```

> **Note:** Ubuntu 22.04 requires a virtual environment when creating the casatools wheel. This is covered in [Step 5a](#step5a-casatools).

➡ **Next:** [Common Build Steps](#common-build-steps)

---

<a name="debian11"></a>
### Debian 11

The Debian 11 prerequisites are identical to Ubuntu 22.04. Run the same three blocks:

#### Casacore Dependencies

```bash
sudo apt -y install git g++ cmake gfortran libreadline-dev \
    libncurses5-dev libblas-dev liblapack-dev libfftw3-dev \
    libcfitsio-dev wcslib-dev python3-numpy python-is-python3 \
    flex bison tar curl
```

#### libsakura Dependencies

```bash
sudo apt -y install libfftw3-dev libeigen3-dev
```

#### CASA Build Dependencies

```bash
sudo apt -y install default-jdk python3-scipy python3-matplotlib \
    python3-certifi python3-pytest-xvfb python3-pytest python3-wheel \
    python3-venv python3-build python3-numpy swig ccache pkg-config \
    libxerces-c-dev libxml2-dev libxslt1-dev libgsl-dev libsqlite3-dev \
    protobuf-compiler-grpc libgrpc-dev grpc-proto libgrpc++-dev \
    wcslib-dev libopenmpi-dev openmpi-bin xvfb patchelf imagemagick \
    libxml2-utils
```

➡ **Next:** [Common Build Steps](#common-build-steps)

---

<a name="macos-intel"></a>
### macOS Intel 11/12 — MacPorts

> **Prerequisites:** [XCode](https://developer.apple.com/xcode/) and [MacPorts](https://macports.org) must be installed first.

```bash
export PATH=/opt/local/bin:$PATH
```

#### Casacore Dependencies

```bash
sudo port install git cmake gcc12 +gfortran cfitsio wcslib
```

#### libsakura Dependencies

```bash
sudo port install fftw-3 fftw-3-single eigen3
```

#### CASA Build Dependencies

```bash
sudo port install ccache openjdk11 py38-build py38-pip py38-numpy \
    swig-python xercesc3 pkgconfig protobuf3-cpp grpc gsl \
    libxslt openmpi-clang libxml2 fftw-3 fftw-3-single
```

#### Select Default Versions

```bash
sudo port select --set python  python38
sudo port select --set python3 python38
sudo port select --set pip     pip38
sudo port select --set pip3    pip38
sudo port select --set gcc     mp-gcc12
sudo port select --set mpi     openmpi-clang-fortran
```

➡ **Next:** [Common Build Steps](#common-build-steps) — note all macOS-specific cmake flags.

---

<a name="macos-arm64-1314"></a>
### macOS ARM64 13/14 — MacPorts + Qt6

> **Prerequisites:** [XCode](https://developer.apple.com/xcode/) and [MacPorts](https://macports.org) must be installed first. Qt6/Qwt is only required if building GUIs. Tested with Python 3.10, 3.11, and 3.12.

```bash
export PATH=/opt/local/bin:$PATH
```

#### Casacore Dependencies

```bash
sudo port install git cmake gcc13 +gfortran cfitsio wcslib
```

#### libsakura Dependencies

```bash
sudo port install fftw-3 fftw-3-single eigen3
```

#### CASA Build Dependencies

```bash
sudo port install ccache openjdk11 py310-build py310-pip py310-numpy \
    swig-python xercesc3 pkgconfig protobuf3-cpp grpc gsl \
    libxslt openmpi-clang libxml2 fftw-3 fftw-3-single qt6
```

#### Select Default Versions

```bash
sudo port select --set python  python310
sudo port select --set python3 python310
sudo port select --set pip     pip310
sudo port select --set pip3    pip310
sudo port select --set gcc     mp-gcc13
sudo port select --set mpi     openmpi-clang-fortran
```

#### Add Qt6 to PATH

```bash
export PATH=/opt/local/libexec/qt6/bin:$PATH
```

#### Build Qwt 6.3.0 Manually (GUI builds only)

Download the Qwt 6.3.0 source tarball from https://sourceforge.net/projects/qwt/files/, then:

```bash
cd qwt-6.3.0

# Edit qwtconfig.pri — change QWT_INSTALL_PREFIX to /opt/local:
#   unix { QWT_INSTALL_PREFIX = /opt/local }

qmake
make
make install
qmake -set CASA_QWT_INSTALL_DATA /opt/local/qwt-6.3.0
```

> **Note:** On macOS 13 Ventura and later, add `-DCMAKE_CXX_FLAGS="-Qunused-arguments -flat_namespace"` to **all** cmake commands in the steps below.

➡ **Next:** [Common Build Steps](#common-build-steps) — note all macOS-specific cmake flags.

---

<a name="macos-arm64-26"></a>
### macOS ARM64 26 — MacPorts + Qt6

> **Prerequisites:** [XCode](https://developer.apple.com/xcode/) and [MacPorts](https://macports.org) must be installed first. Qt6/Qwt is only required if building GUIs. Tested with Python 3.12.

Add the following line to .zshrc and source the .zshrc file to update the PATH variable 
```bash
export PATH=/opt/local/bin:$PATH
```

#### Casacore Dependencies

```bash
sudo port install git cmake gcc15 +gfortran cfitsio wcslib bison
```

#### libsakura Dependencies

```bash
sudo port install fftw-3 fftw-3-single eigen3
```

#### CASA Build Dependencies

Metal is not installed by default on macOS 26 and must be installed manually.
See https://trac.macports.org/wiki/TahoeProblems for details.
Metal is not needed if you won't be building the GUIs.

```bash
xcodebuild -downloadComponent MetalToolchain
```

Metal installation is known to be buggy. If it fails, run:

```bash
sudo --user=macports xcodebuild -showComponent MetalToolchain
sudo rm -f "$(sudo --user=macports getconf DARWIN_USER_TEMP_DIR)/xcrun_db"
```

Then install the remaining dependencies:

```bash
sudo port install ccache openjdk11 py312-build py312-pip py312-numpy \
    swig-python xercesc3 pkgconfig protobuf3-cpp grpc gsl libxslt \
    openmpi-clang libxml2 fftw-3 fftw-3-single qt6
```

#### Select Default Versions

```bash
sudo port select --set python  python312
sudo port select --set python3 python312
sudo port select --set pip     pip312
sudo port select --set pip3    pip312
sudo port select --set gcc     mp-gcc15
sudo port select --set mpi     openmpi-clang-fortran
```

#### Add Qt6 to PATH

```bash
export PATH=/opt/local/libexec/qt6/bin:$PATH
```

#### Build Qwt 6.3.0 Manually (GUI builds only)

Download the Qwt 6.3.0 source tarball from https://sourceforge.net/projects/qwt/files/, then:

```bash
cd qwt-6.3.0

# Edit qtconfig.pri — change QWT_INSTALL_PREFIX to /opt/local:
#   unix { QWT_INSTALL_PREFIX = /opt/local }

qmake
make
make install
qmake -set CASA_QWT_INSTALL_DATA /opt/local/qwt-6.3.0
```

> **Note:** Add `-DCMAKE_CXX_FLAGS="-Qunused-arguments -flat_namespace"` to **all** cmake commands in the steps below.

➡ **Next:** [Common Build Steps](#common-build-steps) — note all macOS-specific cmake flags.

---

<a name="common-build-steps"></a>
## Common Build Steps

Complete these steps on **all platforms** after finishing your platform's prerequisites above.

---

<a name="step2-ccache"></a>
### Step 2 — Set Up ccache

ccache dramatically reduces compilation time on subsequent builds. Add its wrapper directory to PATH *before* the real compiler:

```bash
export PATH=/usr/lib64/ccache:$PATH   # RHEL / Fedora
export PATH=/usr/lib/ccache:$PATH     # Debian / Ubuntu
```

> **NRAO workstations:** Set `CCACHE_DIR` to a path outside your home directory (the filer is slow for this). Also set a large max size to avoid cache eviction:
> ```bash
> export CCACHE_DIR=/scratch/my_ccache
> export CCACHE_MAXSIZE=50G
> ```

---

<a name="step3a-libsakura"></a>
### Step 3a — Build libsakura

```bash
cd $CASABUILD
curl -L https://github.com/tnakazato/sakura/archive/refs/tags/libsakura-5.2.1.tar.gz | tar -xzf -

cd sakura-libsakura*/libsakura
mkdir -p build && cd $_

cmake \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DBUILD_DOC:BOOL=OFF \
    -DPYTHON_BINDING:BOOL=OFF \
    -DSIMD_ARCH=GENERIC \
    -DENABLE_TEST:BOOL=OFF \
    -S .. -B .

make install -j `getconf _NPROCESSORS_ONLN`
```

Installs libraries to `$CASAINSTALL/lib` and headers to `$CASAINSTALL/include`.

---

<a name="step3b-casacore"></a>
### Step 3b — Build casacore

#### Install Measures Data

```bash
mkdir -p $CASAINSTALL/data
curl https://www.astron.nl/iers/WSRT_Measures.ztar | tar -C $CASAINSTALL/data -xzf -

# OR link to an existing copy of the measures data, e.g. in your home ~/.casa directory
rm -rf $CASAINSTALL/data
ln -s ~/.casa/data $CASAINSTALL/data
```

#### Compile — Linux

1. This will install libraries under ` $CASAINSTALL/lib ` which are named like `libcasa_*` and header files under ` $CASAINSTALL/include `

>    NOTE: here we use a build of type "RelWithDebInfo" (with code optimization and debug line info. Other alternatives include Debug, Release, etc.

>    NOTE: The modular system allows to install casacore from other repository which is not the git submodule configured in casatools. This adds flexibility to get a customized casacore if needed. However, it is up to the developer to ensure that the version installed is the one that needs to be used for the subsequent casa C++ build. For instance, one could use a single casacore installation for several casa branches if that's practical or desired.

>    NOTE (macOS): In the macOS cmake command line we have to add '-DPRIVATE_LIBS="-framework Accelerate -lm -ldl"' as a temporary workaround until a fix can be added in casacore and used from casa. The problem is explained in [CAS-13921](https://open-jira.nrao.edu/browse/CAS-13921?focusedCommentId=199695&page=com.atlassian.jira.plugin.system.issuetabpanels:comment-tabpanel#comment-199695) (first comment, temporary workaround for an issue with LAPACK).

>    The additional linker rpath to lib/libgcc is needed for gcc 11 and 12, but not for older gcc versions (9). For gcc 9, The "-DPRIVATE_LIBS" can be set to simply -DPRIVATE_LIBS="-framework Accelerate -lm -ldl". The -rpath flag is needed in more modern versions of gcc to load libgfortran, or otherwise one would have to add that path to libgfortran in the DYLD_FALLBACK_LIBRARY_PATH environment variable.

> - macOS 13+ users: add `-DCMAKE_CXX_FLAGS="-Qunused-arguments -flat_namespace"` to the cmake command.

```bash
mkdir -p $CASABUILD/casacore && cd $_

cmake \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DDATA_DIR=$CASAINSTALL/data \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DUSE_OPENMP=ON \
    -DUSE_THREADS=ON \
    -DBUILD_FFTPACK_DEPRECATED=ON \
    -DBUILD_TESTING=ON \
    -DBUILD_PYTHON3=OFF \
    -DBUILD_DYSCO=ON \
    -DPORTABLE=ON \
    -DUSE_PCH=OFF \
    -DUseCcache=1 \
    -S $CASASRC/casatools/casacore -B .

make install -j `getconf _NPROCESSORS_ONLN`
```

#### Compile — macOS

```bash
export FC=/opt/local/bin/gfortran-mp-12   # adjust version to match your gcc port

mkdir -p $CASABUILD/casacore && cd $_

# Note: we use '/opt/local/' as location where gcc is installed (MacPorts install prefix)
cmake \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DDATA_DIR=$CASAINSTALL/data \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DUSE_OPENMP=ON \
    -DUSE_THREADS=ON \
    -DBUILD_FFTPACK_DEPRECATED=ON \
    -DBUILD_TESTING=ON \
    -DBUILD_PYTHON3=OFF \
    -DBUILD_DYSCO=ON \
    -DPORTABLE=ON \
    -DUSE_PCH=OFF \
    -DUseCcache=1 \
    -DPRIVATE_LIBS="-framework Accelerate -lm -ldl -Wl,-rpath,/opt/local/lib/libgcc/" \
    $CASASRC/casatools/casacore

make install -j `getconf _NPROCESSORS_ONLN`
```

---

<a name="step4-casacpp"></a>
### Step 4 — Build casacpp

#### Linux

```bash
mkdir $CASABUILD/casacpp && cd $_

# Add OpenMPI to PATH (not needed on Debian/Ubuntu; optional elsewhere if no MPI support needed)
export PATH=/usr/lib64/openmpi/bin/:$PATH

PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig cmake \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DPKG_CONFIG_USE_CMAKE_PREFIX_PATH=$CASAINSTALL \
    $CASASRC/casatools/src/code

make install -j `getconf _NPROCESSORS_ONLN`
```

#### macOS

> - macOS 13+ users: add `-Qunused-arguments -flat_namespace` to `-DCMAKE_CXX_FLAGS` in the cmake command.

```bash
mkdir $CASABUILD/casacpp && cd $_

# Note: we use '/opt/local/include' as location where to find the WCSLIB includes.
PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig cmake \
    -DCMAKE_CXX_FLAGS="-ffp-contract=off -isystem /opt/local/include" \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DPKG_CONFIG_USE_CMAKE_PREFIX_PATH=$CASAINSTALL \
    $CASASRC/casatools/src/code

make install -j `getconf _NPROCESSORS_ONLN`
```
>    NOTE: In the macOS cmake command line we have to add '-DCMAKE_CXX_FLAGS="-isystem /opt/local/include"' as a temporary workaround to give the include path of wcslib, until a fix can be used from casacore. This will no longer be needed once the pointer to casacore is updated to include the fix in casa (see [CAS-14246](https://open-jira.nrao.edu/browse/CAS-14246) and prior linked issues). Alternatively, before running the casacore cmake one would need to  modify the following line inside $CASASRC/casatools/casacore/casacore.pc.in.

Installs libraries named `libcasacpp_*` to `$CASAINSTALL/lib` and headers to `$CASAINSTALL/include`.

#### Run casacpp Unit Tests (Optional)

1. Go to the build directory.
```bash
cd $CASABUILD/casacpp
```
2. Export the variable CASADATA to point to the contents of the [casatestdata repository](https://open-bitbucket.nrao.edu/projects/CASA/repos/casatestdata/browse)
```bash
export CASADATA=/path/to/casatestdata
```
3. Run the tests
```bash
ctest -T test --output-on-failure    # run all tests
```
4. It is also possible to list all available tests. This command can be run from `$CASABUILD/casacpp` and will list all available tests. If it is run from within a subdirectory of it (for instance `$CASABUILD/casacpp/singledish`), then it will list the unit tests associated to that module:
```bash
ctest -N
```
5. To run an individual test:
```bash
ctest -T test -R nameOfTest
```
6. To run valgrind on a given test:
```bash
ctest -T memcheck -R nameOfTest
```
7.To run the debugger on a given test you can use the following one-liner:
```bash
gdb `ctest -V -N -R nameOfTest | grep "Test command" | sed -r 's/.*Test command:(.*)/\1/g' `
```

---

<a name="step5a-casatools"></a>
### Step 5a — Create casatools Wheel

> **Note:** Unset `PYTHONPATH` before this step if it is set, as it can interfere with the build.

#### Create a Build Virtual Environment

Required on **Rocky Linux 8, Ubuntu 22.04, and macOS**. Recommended everywhere.

```bash
mkdir $CASABUILD/casatools && cd $_
python3 -m venv build_env

# This ensures that no previous Python environment is still active
if [ "$(command -v deactivate)" ]; then deactivate; fi

. $CASABUILD/casatools/build_env/bin/activate

pip install --upgrade pip
pip install build setuptools wheel
```

#### Build the Wheel

```bash
# Remove the output directory to avoid confusion with old created wheels
rm -rf $CASAINSTALL/dist

# Rocky Linux 8, Ubuntu 22.04, macOS (with venv)
PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig \
    python3 -m build -o $CASAINSTALL/dist $CASASRC/casatools

# Ubuntu / Fedora (without venv)
PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig \
    python3 -m build -n -o $CASAINSTALL/dist $CASASRC/casatools
```

> **Portable wheels:** Add `-C="--build-option=--mod-closure"` to make a ManyLinux-compatible portable wheel. This is slower and only required if distributing the wheel to another machine.
>
> **Debugging:** Set `VERBOSE=true` for full cmake output. Set `CMAKE_BUILD_PARALLEL_LEVEL=1` for sequential output that is easier to read.

#### Convert to ManyLinux Format (Optional)

```bash
pip install --upgrade pip auditwheel patchelf

# ManyLinux 2.28
auditwheel repair \
    --exclude libglibmm-2.4.so.1 --exclude libglibmm-2.4.so.1.3.0 \
    --exclude libblas.so.3 --exclude libffi.so.6 \
    --exclude libfftw3.so.3 --exclude libfftw3f.so.3 \
    --exclude libgmp.so.10 --exclude libgnutls.so.30 \
    --exclude libgpr.so.7 --exclude libgrpc.so.7 \
    --exclude libhogweed.so.4 --exclude libhwloc.so.15 \
    --exclude libidn2.so.0 --exclude liblzma.so.5 \
    --exclude libnettle.so.6 --exclude libpcre.so.1 \
    --exclude libprofiler.so.0 --exclude libprotobuf.so.17 \
    --exclude libssl.so.1.1 --exclude libtasn1.so.6 \
    --exclude libtinfo.so.6 --exclude libunistring.so.2 \
    --exclude libunwind.so.8 --exclude libxml2.so.2 \
    --exclude libquadmath.so.0 \
    --plat=manylinux_2_28_x86_64 $CASAINSTALL/dist/casatools*.whl
```

#### Test casatools (Optional)

```bash
python3 -m venv $CASATESTDIR/test_env
if [ "$(command -v deactivate)" ]; then deactivate; fi
. $CASATESTDIR/test_env/bin/activate

pip uninstall casatools
pip install $CASAINSTALL/dist/casatools*whl
pip install casatestutils

python -m pytest $CASASRC/casatools/tests/tools/
```

---

<a name="step5b-casatasks"></a>

### Step 5b — Create casatasks Wheel

> **Note:** casatasks is not yet fully PEP-517 compatible, which is why it builds in-source rather than outputting to `$CASAINSTALL/dist` like casatools.

```bash
cd $CASASRC/casatasks
rm -rf dist
mkdir -p $HOME/.casa/data

# Switch back to the build environment (deactivate test_env if active)
if [ "$(command -v deactivate)" ]; then deactivate; fi
. $CASABUILD/casatools/build_env/bin/activate

./setup.py bdist_wheel
```

The wheel is created at `$CASASRC/casatasks/dist/`.

#### Test casatasks (Optional)

```bash
# Switch to the test environment
if [ "$(command -v deactivate)" ]; then deactivate; fi
. $CASATESTDIR/test_env/bin/activate

cd $CASASRC/casatasks
pip uninstall casatasks
pip install ./dist/casatasks*whl

cd $CASATESTDIR
python $CASASRC/casatasks/tests/run.py
```

---

<a name="makefile-shortcut"></a>

## Makefile Shortcut

> **NOTE 2026-07-01:** The Makefile process outlined below does not currently work in macOS.

To streamline the installation of the different CASA modules a Makefile has been created that does everything in one go. If you use this Makefile you don't need to follow the different steps mentioned above, since they are basically encoded in the Makefile. However you still need to install the software prerequisites steps before attempting this, following the instructions outlines above.

The Makefile allows to have a first installation of a branch of CASA with the following steps:

1. Choose a root directory where the Makefile will be downloaded. If you don't modify the Makefile (see below), this directory will also be the root directory for cloning the git code, building and installing everything.
```bash
mkdir my_casa_build
cd my_casa_build
```
1. Download the Makefile script. This script is actually of the CASA6 repository and lies at the top level. You can get the latest version with this command:
```bash
wget "https://open-bitbucket.nrao.edu/projects/CASA/repos/casa6/raw/Makefile?at=refs%2Fheads%2Fmaster" -O Makefile
```
1. Edit the Makefile to suit your needs. In particular, the most important variable is the first one: `CASA_BRANCH`. The rest have reasonable defaults that can be however modified to suite your needs. Note that the Makefile variables CASASRC, CASAINSTALL, CASABUILD, CASATESTDIR play the same role as the environmental variables mentioned in the manual steps above. They do not need to be redefined as, just modify in the Makefile if so needed. Please refer to sections above for a description of those variables.

1. Clone the git repository and build all CASA components casacore, casacpp, casatools, casatasks and casashell:

```bash
make firstcasa
```
1. Use the venv under CASAVENVDIR dir to test the installation _or_ install the wheels under `CASAINSTALL/dist` (Substitute CASAINSTALL with the value in your Makefile):
```bash
pip uninstall -y casatools casatasks
pip install CASAINSTALL/dist
```

 It is also possible to run individual steps with the `make` targets `libsakura, casacore, casacpp, casatools, casatasks, casashell`. Those steps will depend on each other, so running `make casashell` will actually run all the other ones, which might be suboptimal. There are also individual make targets that do not depend on each other: `libsakura, casacore-configure, casacore-build, casacpp-configure, casacpp-build, casatools-wheel, casatasks-wheel, casashell-wheel`, Note that all these targets are there for convenience and they basically run the different modular steps, so sometimes it might be more convenient to use the standard commands used by the build system like `cmake`, `make` and `python -m build` tools. Note that once you have build everything with the `Makefile` you can use the individual steps mentioned in previous sections to rebuild casacpp, casatools, etc, as long as you set the environmental variables to the same values in the `Makefile`.

 The target `make clean` will clean all the working and output directories and can be used to start clean from scratch.

### Available Targets

| Target | Description |
|---|---|
| `make firstcasa` | Full build: all modules from scratch |
| `make libsakura` | Build libsakura only |
| `make casacore` | Build casacore (depends on libsakura) |
| `make casacpp` | Build casacpp (depends on casacore) |
| `make casatools` | Build casatools wheel (depends on casacpp) |
| `make casatasks` | Build casatasks wheel |
| `make casashell` | Build casashell (runs all prior steps) |
| `make clean` | Remove all working and output directories |

Individual targets do not depend on each other, so `make casashell` will run all prior steps. For more control, use the cmake/make commands from the sections above directly.

---

<a name="incremental-builds"></a>

## Incremental Builds

The modular builds system uses standard cmake/make for building the casacore and casacpp modules. That means that if a change in the source code is done in any of those libraries, to recompile it is enough to do:
```bash
cd $CASABUILD/casacore   # or $CASABUILD/casacpp
make install -j `getconf _NPROCESSORS_ONLN`
```     
However, if the changes involve adding new files or directories then the cmake step needs to be re-run, using the cmake commands explained in the casacore or casaccpp section.

If the change is in casacore, then it is recommended to also run `make` in casacpp and create a new casatools wheel. If the change is in casacpp it is enough to create a new casatools wheel. Strictly speaking, creating a new casatools is not necessary if the change involves _only_ modifications of the C++ .cc files. However it is required if interface with casatools is changed, either due to changes in .h header files or template .tcc files.

If the casatools is created in a _portable_ way using the option `-C="--build-option=--mod-closure"` then the wheel itself contains a copy of the casacpp libraries and therefore the wheel needs to be recreated _always_ that there is a change in casacore or casacpp, even if the change involves only .cc files.

A new casatools wheel needs to be obviously recreated if there is a change in the tools directories, namely those under `casatools/xml, casatools/src/tools`.

Similarly, a new casatasks wheel would need to be created if there is any change under casatasks. 

### When to Rebuild the casatools Wheel

| Change made in... | Rebuild casatools wheel? |
|---|---|
| casacore `.cc` files only | Not strictly required, but recommended |
| casacore `.h` / `.tcc` files | **Yes** |
| casacpp `.cc` files only | Not strictly required |
| casacpp `.h` / `.tcc` / interface files | **Yes** |
| `casatools/xml` or `casatools/src/tools` | **Yes** |
| Portable wheel (`--mod-closure`) built | **Always** — the wheel contains copies of casacpp libs |

### Reinstall After Rebuilding

If a new casatools wheel is created and needs to be tested using casatasks then the newly created casatools wheel needs to be reinstalled in the testing environment. The same is true if a new casatasks wheel is created. Since the newly generated wheel has the same version, you need to uninstall before:

```bash
pip uninstall -y casatools
pip install $CASAINSTALL/dist/casatools*whl
```

---

<a name="debug-builds"></a>
## Debug Builds

### Verbose cmake Output

There are several options to help debug the builds. `cmake` offers a number of settings to help debugging compilation issues. The following variable influence the output of cmake:
```bash
export VERBOSE=true
```
That works both in the compilation of `casacore` and `casacpp` as well as in the creation of the `casatools` wheel (which uses `cmake` under the hood). In the case of `casacore` and `casacpp` it might be useful to build without parallelization to avoid intermingled output using simply `make install` (without `-j`), whereas in the case of `casatools` the same effect can be achieved by setting other environmental variable:
```bash
export CMAKE_BUILD_PARALLEL_LEVEL=1
```

<a name="codecov-builds"></a>
## Code Coverage Build

Enable gcov instrumentation by adding to `casatools/src/code/CMakeLists.txt`:

```cmake
add_compile_options(-shared -fPIC --coverage)
link_libraries(gcov)
```

Then add `-DCMAKE_BUILD_TYPE=Debug` to the casacpp cmake command (disables optimizations for accurate line coverage).

Verify coverage files were generated, then generate an HTML report:

```bash
# Zero out counters
lcov --directory ./build --zerocounters

# Run tests to populate coverage data
cd $CASABUILD/casacpp && ctest -T test --output-on-failure
pytest $CASASRC/casatasks/tests/tasks/

# Generate HTML report
lcov --directory ./build --capture --output-file casacpp_coverage.info \
    --ignore-errors gcov,source,graph
genhtml casacpp_coverage.info -o casacpp_coverage.htmlreport --ignore-errors source
```

lcov 1.16 can be installed manually if not available:

```bash
cd /tmp
curl -L -O https://github.com/linux-test-project/lcov/releases/download/v1.16/lcov-1.16.tar.gz
tar -xzvf lcov-1.16.tar.gz
cp lcov-1.16/bin/lcov lcov-1.16/bin/gen* /home/casatest/bin/
export PATH=$PATH:/home/casatest/bin/
```
