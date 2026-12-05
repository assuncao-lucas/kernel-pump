# FindHIGHS.cmake -- this module finds the HiGHS LP/MIP solver (https://highs.dev), used through its
# C++ API (Highs.h). HiGHS is built by the same toolchain as this project (vcpkg on Windows, a source
# or distro install on Linux), so the C++ API carries no ABI risk.
#
# Input:  HIGHS_HOME (CMake variable or environment variable): an install prefix holding
#         include/highs/Highs.h and lib/, e.g. /opt/highs. Not needed with vcpkg (the "highs" manifest
#         feature, -DVCPKG_MANIFEST_FEATURES=highs) or a system-wide install.
# Output: HIGHS_FOUND, HIGHS_VERSION (when known), imported target Highs::Highs.
#
# The package config shipped by HiGHS (target highs::highs) is preferred; the manual search below is
# only a fallback for installs without it.

if (NOT HIGHS_HOME AND DEFINED ENV{HIGHS_HOME})
	set(HIGHS_HOME "$ENV{HIGHS_HOME}")
endif()
if (HIGHS_HOME)
	file(TO_CMAKE_PATH "${HIGHS_HOME}" HIGHS_HOME)
endif()

find_package(highs CONFIG QUIET HINTS ${HIGHS_HOME})

if (highs_FOUND AND TARGET highs::highs)
	set(HIGHS_VERSION "${highs_VERSION}")
	if (NOT TARGET Highs::Highs)
		add_library(Highs::Highs INTERFACE IMPORTED)
		set_target_properties(Highs::Highs PROPERTIES INTERFACE_LINK_LIBRARIES highs::highs)
	endif()
	include(FindPackageHandleStandardArgs)
	find_package_handle_standard_args(HIGHS REQUIRED_VARS highs_DIR VERSION_VAR HIGHS_VERSION)
	return()
endif()

find_path(HIGHS_INCLUDE_DIR "Highs.h"
	HINTS ${HIGHS_HOME}
	PATH_SUFFIXES include/highs highs)

find_library(HIGHS_LIBRARY
	NAMES highs libhighs
	HINTS ${HIGHS_HOME}
	PATH_SUFFIXES lib lib64)

mark_as_advanced(HIGHS_INCLUDE_DIR HIGHS_LIBRARY)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(HIGHS DEFAULT_MSG HIGHS_LIBRARY HIGHS_INCLUDE_DIR)

if (HIGHS_FOUND AND NOT TARGET Highs::Highs)
	add_library(Highs::Highs UNKNOWN IMPORTED)
	set_target_properties(Highs::Highs PROPERTIES
		IMPORTED_LOCATION "${HIGHS_LIBRARY}"
		INTERFACE_INCLUDE_DIRECTORIES "${HIGHS_INCLUDE_DIR}")
endif()
