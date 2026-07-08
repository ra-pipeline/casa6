# -*- mode: cmake -*-
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2022 CASA project
#
# This library is free software; you can redistribute it and/or modify it
# under the terms of the GNU Library General Public License as published by
# the Free Software Foundation; either version 2 of the License, or (at your
# option) any later version.
#
# This library is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
# License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program; if not, write to the Free Software
# Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
#
# Correspondence concerning CASA should be addressed as follows:
#        Internet email: casa-feedback@nrao.edu.

BISON_TARGET(CalLibraryGramBison CalLibrary/CalLibraryGram.yy ${CMAKE_CURRENT_BINARY_DIR}/CalLibraryGram.ycc COMPILE_FLAGS "-y -p CalLibraryGram")
FLEX_TARGET(CalLibraryGramFlex CalLibrary/CalLibraryGram.ll ${CMAKE_CURRENT_BINARY_DIR}/CalLibraryGram.lcc COMPILE_FLAGS -PCalLibraryGram)
add_flex_bison_dependency(CalLibraryGramFlex CalLibraryGramBison)

# Declare this component using the function in the top level CMakeList.txt
declare_casacpp_component("synthesis")

# We need to add the BISON and FLEX outputs to the sources.
# This overwrites the target_sources command from declare_casacpp_component
target_sources(casacpp_synthesis
  PRIVATE
   ${synthesis_library_sources}
   ${BISON_CalLibraryGramBison_OUTPUTS}
   ${FLEX_CalLibraryGramFlex_OUTPUTS}
  PUBLIC
    ${synthesis_public_headers})

# External dependencies
# directory where casacore is installed
target_link_libraries(casacpp_synthesis PUBLIC PkgConfig::CASACORE)
# Libsakura dependency
target_link_libraries(casacpp_synthesis PUBLIC PkgConfig::SAKURA)

# Optional HPG dependency
if(DEFINED hpg_FOUND AND ${hpg_FOUND})
	target_link_libraries(casacpp_synthesis PUBLIC hpg::hpg)
endif()

# FFTW dependency
target_link_libraries(casacpp_synthesis PUBLIC PkgConfig::FFTW ${FFTW_DOUBLE_THREADS_LIB})
target_link_libraries(casacpp_synthesis PUBLIC PkgConfig::FFTWF ${FFTW_FLOAT_THREADS_LIB})


# Internal dependencies
add_dependencies(casacpp_synthesis casacpp_mstransform casacpp_msvis casacpp_imageanalysis casacpp_casatools casacpp_asdmstman casacpp_stdcasa casacpp_atmosphere casacpp_protobuf_generated)
target_link_libraries(casacpp_synthesis PUBLIC casacpp_mstransform casacpp_msvis casacpp_imageanalysis casacpp_casatools casacpp_asdmstman casacpp_stdcasa casacpp_atmosphere casacpp_protobuf_generated)
# the generated protobuf headers
target_include_directories(casacpp_synthesis PRIVATE ${CMAKE_BINARY_DIR}/protobuf_generated)
# Include directory for the generated flex/bison
target_include_directories(casacpp_synthesis PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
# the top level source directory, so that we can find all the includes
target_include_directories(casacpp_synthesis PUBLIC ${CMAKE_SOURCE_DIR})

# --- STL-only, casacore-free deconvolver kernels (std::mdspan based) ---------
# These translation units are compiled as C++23 (for std::mdspan and the
# multidimensional subscript operator).  Only the kernel sources and their unit
# tests are bumped; the rest of the synthesis component keeps the project-wide
# C++ standard so that casacore headers are unaffected.  The kernels themselves
# still compile under the project default via a std::array-subscript fallback,
# so this is a semantic upgrade rather than a hard requirement.
set_source_files_properties(
    ${CMAKE_CURRENT_SOURCE_DIR}/ImagerObjects/stdcleaner/HogbomCleanStd.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/ImagerObjects/stdcleaner/StdScales.cc
    PROPERTIES COMPILE_OPTIONS "-std=c++23")

# The auto-registered C++ unit tests for the STL-only kernels use std::mdspan
# directly and therefore need C++23 as well.
if(TARGET tHogbomCleanStd)
  set_target_properties(tHogbomCleanStd PROPERTIES
      CXX_STANDARD 23 CXX_STANDARD_REQUIRED ON)
endif()
