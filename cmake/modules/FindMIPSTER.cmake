# FindMIPSTER.cmake -- this module finds the MIPster MIP solver (https://h-g-s.github.io/mipster/),
# a CBC fork that keeps CBC's C API (Cbc_C_Interface.h). Only that C API is used, so a MinGW-built
# libmipster (the official Windows binaries) links fine into an MSVC build.
#
# Input:  MIPSTER_HOME (CMake variable or environment variable): the root of an unpacked release or
#         install prefix, holding include/mipster/Cbc_C_Interface.h and lib/.
#         e.g. C:/mipster-0.3.12 (the mipster-windows-x86_64.zip release) or /usr/local.
#         MIPSTER_VARIANT (Windows releases only): avx2 (default) or generic, the CPU build to use.
#         Without MIPSTER_HOME, pkg-config (module "mipster") and the default prefixes are searched.
# Output: MIPSTER_FOUND, MIPSTER_INCLUDE_DIR, MIPSTER_LIBRARY, MIPSTER_RUNTIME_DIR (Windows: folder of
#         libmipster-0.dll and its MinGW runtime DLLs), imported target Mipster::Mipster.

if (NOT MIPSTER_HOME AND DEFINED ENV{MIPSTER_HOME})
	set(MIPSTER_HOME "$ENV{MIPSTER_HOME}")
endif()
if (MIPSTER_HOME)
	file(TO_CMAKE_PATH "${MIPSTER_HOME}" MIPSTER_HOME)
endif()
if (NOT MIPSTER_VARIANT)
	set(MIPSTER_VARIANT "avx2")
endif()

set(_mipster_hints "")
if (MIPSTER_HOME)
	list(APPEND _mipster_hints "${MIPSTER_HOME}")
else()
	find_package(PkgConfig QUIET)
	if (PKG_CONFIG_FOUND)
		pkg_check_modules(PC_MIPSTER QUIET mipster)
	endif()
endif()

find_path(MIPSTER_INCLUDE_DIR "Cbc_C_Interface.h"
	HINTS ${_mipster_hints} ${PC_MIPSTER_INCLUDE_DIRS}
	PATH_SUFFIXES include/mipster mipster)

# Windows releases ship one import library per CPU variant (lib/<variant>/libmipster.dll.a),
# Linux/macOS installs a plain lib/libmipster.{so,dylib}.
find_library(MIPSTER_LIBRARY
	NAMES mipster libmipster.dll.a libmipster
	HINTS ${_mipster_hints} ${PC_MIPSTER_LIBRARY_DIRS}
	PATH_SUFFIXES lib/${MIPSTER_VARIANT} lib lib64)

if (WIN32 AND MIPSTER_INCLUDE_DIR)
	get_filename_component(_mipster_root "${MIPSTER_INCLUDE_DIR}/../.." ABSOLUTE)
	find_path(MIPSTER_RUNTIME_DIR "libmipster-0.dll"
		HINTS "${_mipster_root}/bin/${MIPSTER_VARIANT}" "${_mipster_root}/bin"
		NO_DEFAULT_PATH)
endif()

mark_as_advanced(MIPSTER_INCLUDE_DIR MIPSTER_LIBRARY MIPSTER_RUNTIME_DIR)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(MIPSTER DEFAULT_MSG MIPSTER_LIBRARY MIPSTER_INCLUDE_DIR)

if (MIPSTER_FOUND AND NOT TARGET Mipster::Mipster)
	# UNKNOWN: on Windows the "library" is a GNU import library that MSVC's linker accepts as is.
	add_library(Mipster::Mipster UNKNOWN IMPORTED)
	set_target_properties(Mipster::Mipster PROPERTIES
		IMPORTED_LOCATION "${MIPSTER_LIBRARY}"
		INTERFACE_INCLUDE_DIRECTORIES "${MIPSTER_INCLUDE_DIR}")
	if (WIN32 AND NOT MIPSTER_RUNTIME_DIR)
		message(WARNING "MIPster: libmipster-0.dll not found next to ${MIPSTER_INCLUDE_DIR}; kp.exe will need it on PATH")
	endif()
endif()
