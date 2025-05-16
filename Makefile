##
# CASA6 Modular Makefile
#
# @file
# @version 0.1

CASA_BRANCH	        = master
CASA_REPO	      	= https://open-bitbucket.nrao.edu:/scm/casa/casa6.git
CASACORE_DATA_REPO 	= ftp://ftp.astron.nl/outgoing/Measures/WSRT_Measures.ztar

CASA_BUILD_TYPE     = RelWithDebInfo
CASACORE_BUILD_TYPE = RelWithDebInfo

LIBSAKURA_VERSION	= 5.1.3
CASASHELL_BRANCH	= master

# Number of cores used for compilation
NCORES = 22

#oooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooo
#--------------------------------------------------------------------------------------------------------
#
# Package-level dir structure
ROOT           	= $(shell pwd)

SRCDIR			= ${ROOT}/src
CASASRC        	= ${SRCDIR}/casa6
CASAINSTALL		= ${ROOT}/install
CASATESTDIR		= ${ROOT}/test
CASAVENVDIR     = ${ROOT}/venv
CASABUILD		= ${ROOT}/build

FFTW_VERSION     = 3.3.10
FFTW_REPOS          = http://www.fftw.org/fftw-${FFTW_VERSION}.tar.gz
HPG_VERSION		= v1.2.2

#INSTALLPREFIX  = ${CASAINSTALL}
#
# Common options to install artifacts of all packages in a single location
#
#INSTALLOPTS = -DCMAKE_INSTALL_PREFIX=${INSTALLPREFIX} \
#		  -DCMAKE_INSTALL_BINDIR=sbin \
#		  -DCMAKE_INSTALL_LIBDIR=lib


#--------------------------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------------------------
.ONESHELL: # Execute all make commands in the same shell. No need to end every line with \

firstcasa: init casa-clone libsakura casacore casacpp venv-build casatools casatasks casashell
casa: libsakura casacore kokkos fftw hpg casacpp venv-build casatools casatasks casashell

clean:
	rm -rf ${SRCDIR} ${CASASRC} ${CASABUILD} ${CASAINSTALL} ${CASATESTDIR} ${CASAVENVDIR}

init:
	mkdir -p  ${SRCDIR} ${CASASRC} ${CASABUILD} ${CASAINSTALL} ${CASATESTDIR} ${CASAVENVDIR}

casa-clone: init
	cd ${SRCDIR}; git clone -b ${CASA_BRANCH} --recursive ${CASA_REPO}

libsakura:
	cd ${SRCDIR};
	curl -L https://github.com/tnakazato/sakura/archive/refs/tags/libsakura-${LIBSAKURA_VERSION}.tar.gz | gunzip | tar -xvf -

	mkdir -p ${CASABUILD}/libsakura
	cd ${CASABUILD}/libsakura
	cmake  \
	-DCMAKE_INSTALL_PREFIX=${CASAINSTALL} \
	-DCMAKE_BUILD_TYPE=${CASA_BUILD_TYPE} \
	-DBUILD_DOC:BOOL=OFF \
	-DPYTHON_BINDING:BOOL=OFF \
	-DSIMD_ARCH=GENERIC \
	-DENABLE_TEST:BOOL=OFF \
	-DUseCcache=1 \
	${SRCDIR}/sakura-libsakura-${LIBSAKURA_VERSION}/libsakura/

	make install -j ${NCORES}


casacore: casacore-build casacore-configure

casacore-configure:
	cd ${CASAINSTALL}

	if [ ! -d ./data ]; then
		mkdir -p ./data
		cd ./data
		curl -L ${CASACORE_DATA_PATH} | gunzip | tar -xvf -
		cd ../
	fi

	mkdir -p ${CASABUILD}/casacore
	cd ${CASABUILD}/casacore
	cmake \
	-DCMAKE_INSTALL_PREFIX=${CASAINSTALL} \
	-DDATA_DIR=${CASAINSTALL}/data \
	-DCMAKE_BUILD_TYPE=${CASA_BUILD_TYPE} \
	-DCMAKE_BUILD_PREFIX=${CASABUILD} \
	-DUSE_OPENMP=ON \
	-DUSE_THREADS=ON \
	-DBUILD_FFTPACK_DEPRECATED=ON \
	-DBUILD_TESTING=OFF \
	-DBUILD_PYTHON3=OFF \
	-DBUILD_PYTHON=OFF \
	-DBUILD_DYSCO=ON \
	-DBUILD_PCH=OFF \
	-DPORTABLE=ON\
	-DUseCcache=1 \
	${CASASRC}/casatools/casacore


casacore-build : casacore-configure
	cd ${CASABUILD}/casacore
	make install -j ${NCORES}


kokkos:
	cd ${SRCDIR}
	git clone --branch release-candidate-3.7.02  https://github.com/kokkos/kokkos.git

	mkdir -p ${CASABUILD}/kokkos
	cd ${CASABUILD}/kokkos
	#cmake -DKokkos_ENABLE_CUDA_LAMBDA=ON  -DKokkos_ARCH_VOLTA70=ON -DKokkos_ENABLE_CUDA=ON  -DKokkos_ENABLE_OPENMP=ON -DKokkos_ENABLE_SERIAL=ON  -DCMAKE_INSTALL_PREFIX=${CASAINSTALL}  -DBUILD_SHARED_LIBS=ON ${SRCDIR}/kokkos/
	cmake -DKokkos_ENABLE_CUDA_LAMBDA=ON  -DKokkos_ARCH_HOPPER90=ON -DKokkos_ENABLE_CUDA=ON  -DKokkos_ENABLE_OPENMP=ON -DKokkos_ENABLE_SERIAL=ON  -DCMAKE_INSTALL_PREFIX=${CASAINSTALL}  -DBUILD_SHARED_LIBS=ON ${SRCDIR}/kokkos/
	make install -j ${NCORES}


###### Install FFTW for HPG ########
# turns out the --configure install avoids missing cmake errors. Not needed for HPG 1.2.2 so can ignore.
# On RHEL* machines with fftw-devel install it can't find it for libsynthesis so still useful
fftw: fftw-clone fftw-build
fftw-clone:
	cd ${SRCDIR}; \
	curl -L ${FFTW_REPOS} | tar xz
fftw-build:
	cd ${SRCDIR}/fftw-${FFTW_VERSION}; \
	./configure --enable-shared --enable-threads --enable-openmp --prefix=${CASAINSTALL}; \
	make -j ${NCORES} install
fftw-clean:
	cd ${SRCDIR}/fftw-${FFTW_VERSION}; gmake clean



hpg: hpg-clone hpg-build

hpg-clone: 
	if [ -d ${SRCDIR}/hpg ]; then rm -rf ${SRCDIR}/hpg; fi
	cd ${SRCDIR}; \
	git clone --branch ${HPG_VERSION} https://gitlab.nrao.edu/mpokorny/hpg.git

hpg-cmake:
	mkdir -p ${CASABUILD}/hpg;
	cd ${CASABUILD}/hpg; \
	cmake -DCMAKE_BUILD_TYPE=Release \
	-DHpg_USE_MIXED_PRECISION=OFF \
	-DHpg_API=11 \
	-DHpg_BUILD_TESTS=OFF \
	-DBUILD_SHARED_LIBS=ON \
	-DCMAKE_CXX_COMPILER=${CASAINSTALL}/bin/nvcc_wrapper \
	-DCMAKE_PREFIX_PATH=${CASABUILD} \
	-DCMAKE_INSTALL_PREFIX=${CASAINSTALL} \
	-DKokkos_DIR=${CASAINSTALL}/lib64/cmake/Kokkos \
	-DFFTW_ROOT_DIR=${CASAINSTALL} \
	${INSTALLOPTS} \
	${SRCDIR}/hpg;

hpg-build: hpg-cmake
	cd ${CASABUILD}/hpg; make -j ${NCORES} install

hpg-clean:
	cd ${CASABUILD}/hpg; gmake clean


casacpp: libsakura casacore casacpp-configure casacpp-build kokkos hpg

casacpp-configure:
	if [ -d ${CASABUILD}/casacpp ]; then rm -rf ${CASABUILD}/casacpp; fi

	mkdir -p ${CASABUILD}/casacpp
	cd ${CASABUILD}/casacpp
	PATH=/usr/lib64/openmpi/bin/:${PATH}
	PKG_CONFIG_PATH=${CASAINSTALL}/lib/pkgconfig cmake \
		-DCMAKE_INSTALL_PREFIX=${CASAINSTALL} \
		-DPKG_CONFIG_USE_CMAKE_PREFIX_PATH=${CASAINSTALL} \
		-DCMAKE_CXX_COMPILER_LAUNCHER=ccache \
		-DFFTW_ROOT_DIR=${CASAINSTALL} \
		${CASASRC}/casatools/src/code

casacpp-build : casacpp-configure
	cd ${CASABUILD}/casacpp
	make install -j ${NCORES}

venv-build:
	pyenv local 3.10.4
	python -m venv --system-site-packages ${CASAVENVDIR}
	source ${CASAVENVDIR}/bin/activate
	pip install numpy==1.26.4

casatools: venv-build
	deactivate # Disable any running virtual environments
	source ${CASAVENVDIR}/bin/activate

	if [ -d ${CASABUILD}/casatools ]; then rm -rf ${CASABUILD}/casatools; fi
	mkdir -p ${CASABUILD}/casatools
	cd ${CASABUILD}/casatools
	if [ -d ${CASAINSTALL}/dist ]; then rm -rf ${CASAINSTALL}/dist; fi

	pip install build
	pip install --upgrade setuptools
	pip install --upgrade wheel
	pip install --upgrade pip
	export CMAKE_BUILD_PARALLEL_LEVEL=${NCORES}

	PKG_CONFIG_PATH=${CASAINSTALL}/lib/pkgconfig python3 -m build -n -o ${CASAINSTALL}/dist ${CASASRC}/casatools

	pip uninstall -y casatools
	pip install ${CASAINSTALL}/dist/casatools*whl
	pip install casadata
	deactivate

# casatasks cannot depend on casatools
# because Make forces a recompile of casatools every time.
casatasks:
	deactivate
	source ${CASAVENVDIR}/bin/activate
	cd ${CASASRC}/casatasks

	if [ -d ./dist ]; then rm -rf ./dist; fi
	if [ -d ./build ]; then rm -rf ./build; fi

	./setup.py bdist_wheel

	pip uninstall -y casatasks
	pip install ./dist/casatasks*whl

casashell: casatasks
	deactivate
	source ${CASAVENVDIR}/bin/activate

	cd ${SRCDIR}
	if [ -d casashell ]; then rm -rf casashell; fi
	git clone -b ${CASASHELL_BRANCH} --recursive https://open-bitbucket.nrao.edu/scm/casa/casashell.git
	cd casashell/
	./setup.py bdist_wheel
	pip install ./dist/casashell*whl


# end
