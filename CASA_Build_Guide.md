# CASA Developer Build Guide
*Common Astronomy Software Applications*

---

## Contents

1. [Path Variables](#path-variables)
2. [Quick User Installation](#quick-user-installation)
3. [Platform Prerequisites](#platform-prerequisites)
   - [RHEL 8 / Rocky Linux 8](#rhel-8--rocky-linux-8)
   - [Fedora 36](#fedora-36)
   - [Ubuntu 22.04](#ubuntu-2204)
   - [Debian 11](#debian-11)
   - [Manylinux2014 / RHEL 7](#manylinux2014--rhel-7)
   - [macOS Intel 11/12 — MacPorts](#macos-intel-1112--macports)
   - [macOS ARM64 13/14 — MacPorts + Qt6](#macos-arm64-1314--macports--qt6)
4. [Common Build Steps](#common-build-steps)
   - [Step 2 — ccache](#step-2--set-up-ccache)
   - [Step 3 — libsakura](#step-3a--build-libsakura)
   - [Step 3 — casacore](#step-3b--build-casacore)
   - [Step 4 — casacpp](#step-4--build-casacpp)
   - [Step 5 — casatools wheel](#step-5a--create-casatools-wheel)
   - [Step 5 — casatasks wheel](#step-5b--create-casatasks-wheel)
5. [Makefile Shortcut](#makefile-shortcut)
6. [Incremental Builds](#incremental-builds)
7. [Debug Builds](#debug-builds)

---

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

# csh / tcsh
setenv CASAINSTALL /installation/path/
setenv CASASRC /path/to/cloned/casa6/
setenv CASABUILD /temporary/build/path/
setenv CASATESTDIR /testdir/path/
```

> **Note:** Run `git submodule update --init --recursive` inside `$CASASRC` before building casacore.

---

## Quick User Installation

If you only need to *use* CASA (not build it from source), install via pip:

```bash
python3 -m venv myvenv
source myvenv/bin/activate
pip install --upgrade pip wheel
pip install casatasks
```

This installs:
- **casatools** — C++ tools with a minimal Python layer
- **casatasks** — Pure Python high-level interface

---

## Platform Prerequisites

Each section below covers **Step 1 only** — installing system packages for your OS. Once done, proceed to [Common Build Steps](#common-build-steps).

---

### RHEL 8 / Rocky Linux 8

#### Enable Additional Repositories

```bash
dnf -y install epel-release
dnf install -y dnf-plugins-core
dnf config-manager --set-enabled powertools
```

> **Note:** On RHEL 8.5, CodeReady Builder is at `codeready-builder-for-rhel-8-x86_64-rpms`. On NRAO systems, use `nrao-rhel-8.repo` and `nrao-epel-8.repo` — both should already be installed.

#### Casacore Dependencies

```bash
sudo dnf -y install git cmake gcc-c++ gcc-gfortran gtest-devel ccache \
    readline-devel ncurses-devel blas-devel lapack-devel cfitsio-devel \
    fftw-devel wcslib-devel python38 python38-devel python38-numpy \
    flex bison tar curl
```

#### libsakura Dependencies

```bash
sudo dnf -y install eigen3-devel fftw-devel
```

#### CASA Build Dependencies

```bash
dnf -y install java-1.?.0-openjdk-devel chrpath python38-wheel \
    python38-numpy swig pkgconf-pkg-config xerces-c-devel \
    libxml2-devel libxslt-devel gsl-devel sqlite-devel wcslib-devel \
    openmpi-devel xorg-x11-server-Xvfb
```

#### Set Python 3.8 as Default

```bash
sudo alternatives --set python /usr/bin/python3.8
sudo alternatives --set python3 /usr/bin/python3.8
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

> **Note:** Ubuntu 22.04 requires a virtual environment when creating the casatools wheel. This is covered in [Step 5a](#step-5a--create-casatools-wheel).

➡ **Next:** [Common Build Steps](#common-build-steps)

---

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

### Manylinux2014 / RHEL 7

> **Note:** Uses Docker image `quay.io/pypa/manylinux2014_x86_64:2022-04-24-d28e73e`

#### Update yum and Install Core Packages

```bash
yum update -y
yum install -y epel-release git cmake cmake3 gcc-c++ gcc-gfortran \
    gtest-devel ccache readline-devel ncurses-devel blas-devel \
    lapack-devel cfitsio-devel fftw-devel wcslib-devel flex bison \
    tar curl libxml2-devel libxslt-devel java-1.8.0-openjdk-devel \
    xorg-x11-server-Xvfb
yum install -y xerces-c-devel
```

#### Install Custom GSL and OpenMPI from CASA03 Repo

```bash
# GSL 2.5
yum install -y \
    https://casa.nrao.edu/download/repo/el7/x86_64/casa03-gsl-2.5-1.el7.x86_64.rpm \
    https://casa.nrao.edu/download/repo/el7/x86_64/casa03-gsl-devel-2.5-1.el7.x86_64.rpm

# Multithreaded MPI
yum install -y \
    https://casa.nrao.edu/download/repo/el7/x86_64/casa03-openmpi-1.10.4-1.el7.x86_64.rpm
```

#### Install libsakura and Utility Packages

```bash
yum install -y eigen3-devel fftw-devel man which time file tree rsync \
    bc vim wget perf cppcheck valgrind kcachegrind patch mlocate git \
    git-lfs gdb xterm screen tmux sysstat zsh ncdu numactl ncompress \
    fuse fuse-devel libffi-devel
yum groupinstall -y "Development Tools"
```

#### Install gRPC / Protobuf via Local Repo

```bash
# Set up local yum repository to resolve gRPC/protobuf dependencies
mkdir /grpc
yum --assumeyes install createrepo
createrepo /grpc
chmod -R o-w+r /grpc
echo -en '[local]\nname=localgrpc\nbaseurl=file:///grpc\nenabled=1\ngpgcheck=0' \
    > /etc/yum.repos.d/localgrpc.repo

# gRPC
dnf -y install https://cbs.centos.org/kojifiles/packages/grpc/1.20.1/1.el7/x86_64/grpc-1.20.1-1.el7.x86_64.rpm
dnf -y install https://cbs.centos.org/kojifiles/packages/grpc/1.20.1/1.el7/x86_64/grpc-devel-1.20.1-1.el7.x86_64.rpm
dnf -y install https://cbs.centos.org/kojifiles/packages/grpc/1.20.1/1.el7/x86_64/grpc-plugins-1.20.1-1.el7.x86_64.rpm

# Protobuf
dnf -y install https://cbs.centos.org/kojifiles/packages/protobuf/3.6.1/4.el7/x86_64/protobuf-3.6.1-4.el7.x86_64.rpm
dnf -y install https://cbs.centos.org/kojifiles/packages/protobuf/3.6.1/4.el7/x86_64/protobuf-compiler-3.6.1-4.el7.x86_64.rpm
dnf -y install https://cbs.centos.org/kojifiles/packages/protobuf/3.6.1/4.el7/x86_64/protobuf-devel-3.6.1-4.el7.x86_64.rpm
```

#### Build and Install Python 3.8

```bash
wget https://www.python.org/ftp/python/3.8.7/Python-3.8.7.tar.xz
tar -xJf Python-3.8.7.tar.xz
cd Python-3.8.7 && ./configure && make && make install
rm -rf Python-3.8.7 Python-3.8.7.tar.xz
scl enable devtoolset-10 bash
```

#### Set Required PATH

```bash
export PATH=/opt/casa/03/bin:/usr/lib64/ccache:/opt/rh/devtoolset-10/root/usr/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
```

➡ **Next:** [Common Build Steps](#common-build-steps) — note the manylinux-specific cmake flags called out in each step.

---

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

# Edit qtconfig.pri — change QWT_INSTALL_PREFIX to /opt/local:
#   unix { QWT_INSTALL_PREFIX = /opt/local }

qmake
make
make install
qmake -set CASA_QWT_INSTALL_DATA /opt/local/qwt-6.3.0
```

> **Note:** On macOS 13 Ventura, add `-DCMAKE_CXX_FLAGS="-Qunused-arguments -flat_namespace"` to **all** cmake commands in the steps below.

➡ **Next:** [Common Build Steps](#common-build-steps) — note all macOS-specific cmake flags.

---

## Common Build Steps

Complete these steps on **all platforms** after finishing your platform's prerequisites above.

---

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

### Step 3a — Build libsakura

```bash
cd $CASABUILD
curl -L https://github.com/tnakazato/sakura/archive/refs/tags/libsakura-5.2.1.tar.gz \
    | gunzip | tar -xvf -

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

### Step 3b — Build casacore

#### Install Measures Data

```bash
mkdir -p $CASAINSTALL/data
curl ftp://ftp.astron.nl/outgoing/Measures/WSRT_Measures.ztar \
    | tar -C $CASAINSTALL/data -xzf -
```

#### Compile — Linux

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

#### Compile — manylinux2014

```bash
mkdir -p $CASABUILD/casacore && cd $_

cmake \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DDATA_DIR=$CASAINSTALL/data \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DUSE_OPENMP=ON -DUSE_THREADS=ON \
    -DBUILD_FFTPACK_DEPRECATED=ON -DBUILD_TESTING=ON \
    -DBUILD_PYTHON3=OFF -DBUILD_DYSCO=ON \
    -DPORTABLE=ON -DUSE_PCH=OFF -DUseCcache=1 \
    -DCMAKE_CXX_FLAGS="-I /opt/casa/03/include -L /opt/casa/03/lib/ -lgsl -lgslcblas" \
    -DCMAKE_EXE_LINKER_FLAGS="-L /opt/casa/03/lib/" \
    -DCMAKE_MODULE_LINKER_FLAGS="-Wl,-rpath,-L /opt/casa/03/lib/" \
    -DCMAKE_SHARED_LINKER_FLAGS="-L /opt/casa/03/lib/" \
    $CASASRC/casatools/casacore

make install -j `getconf _NPROCESSORS_ONLN`
```

#### Compile — macOS

```bash
export FC=/opt/local/bin/gfortran-mp-12   # adjust version to match your gcc port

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
    -DPRIVATE_LIBS="-framework Accelerate -lm -ldl -Wl,-rpath,/opt/local/lib/libgcc/" \
    $CASASRC/casatools/casacore

make install -j `getconf _NPROCESSORS_ONLN`
```

> **macOS notes:**
> - `-DPRIVATE_LIBS` is a temporary workaround for a LAPACK linking issue ([CAS-13921](https://open-jira.nrao.edu/browse/CAS-13921)).
> - The `-rpath` to `lib/libgcc` is needed for gcc 11+. For gcc 9, simplify to: `-DPRIVATE_LIBS="-framework Accelerate -lm -ldl"`
> - Ventura users: add `-DCMAKE_CXX_FLAGS="-Qunused-arguments -flat_namespace"` to the cmake command.

---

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

#### manylinux2014

```bash
mkdir $CASABUILD/casacpp && cd $_

export PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig:/opt/casa/03/lib/pkgconfig

cmake \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DPKG_CONFIG_USE_CMAKE_PREFIX_PATH=$CASAINSTALL:/opt/casa/03/lib/pkgconfig \
    -DCMAKE_CXX_FLAGS="-I /opt/casa/03/include -L /opt/casa/03/lib/ -lgsl -lgslcblas -Wl,-rpath,/opt/casa/03/lib" \
    $CASASRC/casatools/src/code

make install -j `getconf _NPROCESSORS_ONLN`
```

#### macOS

```bash
mkdir $CASABUILD/casacpp && cd $_

PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig cmake \
    -DCMAKE_CXX_FLAGS="-ffp-contract=off -isystem /opt/local/include" \
    -DCMAKE_INSTALL_PREFIX=$CASAINSTALL \
    -DPKG_CONFIG_USE_CMAKE_PREFIX_PATH=$CASAINSTALL \
    $CASASRC/casatools/src/code

make install -j `getconf _NPROCESSORS_ONLN`
```

> **macOS note:** `-isystem /opt/local/include` is a temporary workaround to provide the wcslib include path ([CAS-14246](https://open-jira.nrao.edu/browse/CAS-14246)).

Installs libraries named `libcasacpp_*` to `$CASAINSTALL/lib` and headers to `$CASAINSTALL/include`.

#### Run casacpp Unit Tests (Optional)

```bash
cd $CASABUILD/casacpp
export CASADATA=/path/to/casatestdata

ctest -T test --output-on-failure    # run all tests
ctest -N                             # list all available tests
ctest -T test -R nameOfTest          # run a single test by name
ctest -T memcheck -R nameOfTest      # run valgrind on a test

# Run a test under gdb
gdb `ctest -V -N -R nameOfTest | grep "Test command" | sed -r 's/.*Test command:(.*)/\1/g'`
```

---

### Step 5a — Create casatools Wheel

> **Note:** Unset `PYTHONPATH` before this step if it is set, as it can interfere with the build.

#### Create a Build Virtual Environment

Required on **Rocky Linux 8, Ubuntu 22.04, and macOS**. Recommended everywhere.

```bash
mkdir $CASABUILD/casatools && cd $_
python3 -m venv build_env
if [ `command -v deactivate` ]; then deactivate; fi
. $CASABUILD/casatools/build_env/bin/activate
pip install build setuptools wheel
```

#### Build the Wheel

```bash
rm -rf $CASAINSTALL/dist

# Rocky Linux 8, Ubuntu 22.04, macOS (with venv)
PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig \
    python3 -m build -o $CASAINSTALL/dist $CASASRC/casatools

# Ubuntu / Fedora (without venv)
PKG_CONFIG_PATH=$CASAINSTALL/lib/pkgconfig \
    python3 -m build -n -o $CASAINSTALL/dist $CASASRC/casatools

# manylinux2014
PKG_CONFIG_PATH=/data/install/lib/pkgconfig:/opt/casa/03/lib/pkgconfig \
    python3.8 -m build -n -o /data/install/dist ..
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

# ManyLinux 2014
auditwheel repair \
    --exclude libglibmm-2.4.so.1 --exclude libglibmm-2.4.so.1.3.0 \
    --exclude libblas.so.3 --exclude libffi.so.6 \
    --exclude libfftw3.so.3 --exclude libfftw3f.so.3 \
    --exclude libfftw3_threads.so.3 --exclude libfftw3f_threads.so.3 \
    --exclude libgmodule-2.0.so.0 \
    --exclude libgpr.so.7 --exclude libgrpc.so.7 --exclude libgrpc++.so.1 \
    --exclude libgssapi_krb5.so.2 --exclude libhwloc.so.5 \
    --exclude libkeyutils.so.1 --exclude libltdl.so.7 \
    --exclude liblzma.so.5 --exclude libnuma.so.1 \
    --exclude libpcre.so.1 --exclude libprofiler.so.0 \
    --exclude libprotobuf.so.17 --exclude libquadmath.so.0 \
    --exclude libsigc-2.0.so.0 --exclude libssl.so.10 \
    --exclude libtinfo.so.5 --exclude libxml2.so.2 \
    $CASAINSTALL/dist/casatools*.whl
```

#### Test casatools (Optional)

```bash
python3 -m venv $CASATESTDIR/test_env
if [ `command -v deactivate` ]; then deactivate; fi
. $CASATESTDIR/test_env/bin/activate

pip uninstall casatools
pip install $CASAINSTALL/dist/casatools*whl
pip install casatestutils

python -m pytest $CASASRC/casatools/tests/tools/
```

---

### Step 5b — Create casatasks Wheel

```bash
cd $CASASRC/casatasks
rm -rf dist
mkdir -p $HOME/.casa/data

# Switch back to the build environment (deactivate test_env if active)
if [ `command -v deactivate` ]; then deactivate; fi
. $CASABUILD/casatools/build_env/bin/activate

./setup.py bdist_wheel
```

The wheel is created at `$CASASRC/casatasks/dist/`.

> **Note:** casatasks is not yet fully PEP-517 compatible, which is why it builds in-source rather than outputting to `$CASAINSTALL/dist` like casatools.

#### Test casatasks (Optional)

```bash
# Switch to the test environment
if [ `command -v deactivate` ]; then deactivate; fi
. $CASATESTDIR/test_env/bin/activate

cd $CASASRC/casatasks
pip uninstall casatasks
pip install ./dist/casatasks*whl

cd $CASATESTDIR
python $CASASRC/casatasks/tests/run.py
```

---

## Makefile Shortcut

A Makefile automates all build steps after prerequisites are installed.

```bash
# 1. Create a root build directory and download the Makefile
mkdir my_casa_build && cd my_casa_build
wget "https://open-bitbucket.nrao.edu/projects/CASA/repos/casa6/raw/Makefile?at=refs%2Fheads%2Fmaster" -O Makefile

# 2. Edit the Makefile — set CASA_BRANCH and adjust path variables as needed

# 3. Run the full build
make firstcasa

# 4. Install the resulting wheels
pip uninstall -y casatools casatasks
pip install CASAINSTALL/dist
```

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

## Incremental Builds

After the initial build, recompile only what changed:

### Recompile casacore or casacpp

```bash
cd $CASABUILD/casacore   # or $CASABUILD/casacpp
make install -j `getconf _NPROCESSORS_ONLN`
```

> If you added new source files or directories, re-run the cmake configure step before `make`.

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

Since the version number does not change between local rebuilds, uninstall first:

```bash
pip uninstall -y casatools
pip install $CASAINSTALL/dist/casatools*whl
```

---

## Debug Builds

### Verbose cmake Output

```bash
export VERBOSE=true
export CMAKE_BUILD_PARALLEL_LEVEL=1   # sequential output, easier to read errors
```

Both variables work for casacore, casacpp, and the casatools wheel build (which uses cmake internally).

### Code Coverage Build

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
