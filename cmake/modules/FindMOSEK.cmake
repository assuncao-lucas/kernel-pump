# FindMOSEK.cmake -- find the MOSEK Optimizer C API.
#
# Input:  MOSEK_HOME (CMake variable or environment variable), e.g. C:/Program Files/Mosek/11.2
#         or /opt/mosek/11.2. The corresponding platform SDK is under tools/platform/*.
# Output: MOSEK_FOUND, MOSEK_INCLUDE_DIR, MOSEK_LIBRARY, MOSEK_RUNTIME_LIBRARY (Windows DLL),
#         imported target Mosek::Mosek.

if (NOT MOSEK_HOME)
  if (DEFINED ENV{MOSEK_HOME})
	set(MOSEK_HOME "$ENV{MOSEK_HOME}")
  elseif (DEFINED ENV{MOSEK_ROOT_DIR})
	set(MOSEK_HOME "$ENV{MOSEK_ROOT_DIR}")
  elseif (DEFINED ENV{MOSEK_11_2_INSTALLDIR})
	set(MOSEK_HOME "$ENV{MOSEK_11_2_INSTALLDIR}")
  endif()
endif()
if (MOSEK_HOME)
  file(TO_CMAKE_PATH "${MOSEK_HOME}" MOSEK_HOME)
endif()

find_path(MOSEK_INCLUDE_DIR mosek.h
  HINTS "${MOSEK_HOME}"
  PATH_SUFFIXES h include tools/platform/win64x86/h tools/platform/linux64x86/h
				tools/platform/osx64x86/h tools/platform/osxaarch64/h)

if (WIN32)
  file(GLOB MOSEK_LIBRARY_CANDIDATES "${MOSEK_HOME}/tools/platform/*/bin/mosek64_*.lib")
  file(GLOB MOSEK_RUNTIME_CANDIDATES "${MOSEK_HOME}/tools/platform/*/bin/mosek64_*.dll")
elseif (APPLE)
  file(GLOB MOSEK_LIBRARY_CANDIDATES "${MOSEK_HOME}/tools/platform/*/bin/libmosek64*.dylib")
else()
  file(GLOB MOSEK_LIBRARY_CANDIDATES "${MOSEK_HOME}/tools/platform/*/bin/libmosek64.so*")
endif()

if (MOSEK_LIBRARY_CANDIDATES)
  list(SORT MOSEK_LIBRARY_CANDIDATES ORDER DESCENDING)
  list(GET MOSEK_LIBRARY_CANDIDATES 0 _mosek_library)
  set(MOSEK_LIBRARY "${_mosek_library}" CACHE FILEPATH "MOSEK C API library")
endif()
if (MOSEK_RUNTIME_CANDIDATES)
  list(SORT MOSEK_RUNTIME_CANDIDATES ORDER DESCENDING)
  list(GET MOSEK_RUNTIME_CANDIDATES 0 _mosek_runtime)
  set(MOSEK_RUNTIME_LIBRARY "${_mosek_runtime}" CACHE FILEPATH "MOSEK runtime DLL")
endif()

mark_as_advanced(MOSEK_INCLUDE_DIR MOSEK_LIBRARY MOSEK_RUNTIME_LIBRARY)

include(FindPackageHandleStandardArgs)
if (WIN32)
  find_package_handle_standard_args(MOSEK DEFAULT_MSG MOSEK_LIBRARY MOSEK_INCLUDE_DIR MOSEK_RUNTIME_LIBRARY)
else()
  find_package_handle_standard_args(MOSEK DEFAULT_MSG MOSEK_LIBRARY MOSEK_INCLUDE_DIR)
endif()

if (MOSEK_FOUND AND NOT TARGET Mosek::Mosek)
  if (WIN32)
	add_library(Mosek::Mosek SHARED IMPORTED)
	set_target_properties(Mosek::Mosek PROPERTIES
	  IMPORTED_IMPLIB "${MOSEK_LIBRARY}"
	  IMPORTED_LOCATION "${MOSEK_RUNTIME_LIBRARY}"
	  INTERFACE_INCLUDE_DIRECTORIES "${MOSEK_INCLUDE_DIR}")
  else()
	add_library(Mosek::Mosek UNKNOWN IMPORTED)
	set_target_properties(Mosek::Mosek PROPERTIES
	  IMPORTED_LOCATION "${MOSEK_LIBRARY}"
	  INTERFACE_INCLUDE_DIRECTORIES "${MOSEK_INCLUDE_DIR}")
  endif()
endif()
