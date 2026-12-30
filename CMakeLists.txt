# silent mode execution. Comment line below if you want the verbose mode.
add_definitions(-DSILENT_EXEC)

# Common boilerplate
cmake_minimum_required(VERSION 3.10)

set(CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules)

if (WIN32)
  # <windows.h> defines min/max macros that break std::numeric_limits<T>::max() etc.
  add_definitions(-DNOMINMAX -DWIN32_LEAN_AND_MEAN -D_CRT_SECURE_NO_WARNINGS)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Prevent in-source builds
if (${CMAKE_CURRENT_SOURCE_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  message(FATAL_ERROR "In-source builds not allowed. Please make a new directory and run CMake from there")
endif()

# Determine if this is built as a subproject (using add_subdirectory)
# or if it is the master project.
set(MASTER_PROJECT OFF)
if (CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(MASTER_PROJECT ON)
  message(STATUS "Feaspump is MASTER PROJECT")
  message(STATUS "CMake version: ${CMAKE_VERSION}")

  project(dominiqs-feaspump VERSION 1.1.0)
  set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

find_package(Git QUIET)
if (GIT_FOUND AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git")
  # # Get the current working branch
  execute_process(
    COMMAND ${GIT_EXECUTABLE} rev-parse --abbrev-ref HEAD
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE KP_GIT_BRANCH
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )

  # Get the latest abbreviated commit hash of the working branch
  execute_process(
    COMMAND ${GIT_EXECUTABLE} describe --always --dirty
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE KP_GIT_HASH
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
endif()

# Find CPLEX library
find_package(CPLEX)

# Find XPRESS library
find_package(XPRESS)

# Find SCIP library
find_package(SCIP)

# Find ORTOOLS library
find_package(ORTOOLS)

# Find GUROBI library (optional; building and linking need no license)
find_package(GUROBI)

# Find MIPSTER library (optional; MIPSTER_HOME points at a release/install prefix)
find_package(MIPSTER)

# Find HiGHS (optional; vcpkg manifest feature "highs", HIGHS_HOME, or a system install)
find_package(HIGHS)

# Find MOSEK (optional; MOSEK_HOME points at the SDK installation)
find_package(MOSEK)

# Find Threads
find_package(Threads)

# Define libkp
add_library(libkp STATIC src/feaspump.cpp src/feaspump_heuristic.cpp src/feasibility_heuristic.cpp src/submip_heuristic.cpp src/fj_heuristic.cpp src/feasopt_lp.cpp src/transformers.cpp src/ranking.cpp src/solution.cpp src/kernelpump.cpp)
target_link_libraries(libkp PUBLIC Utils::Lib fmt::fmt Prop::Lib)
add_library(Kp::Lib ALIAS libkp)

target_include_directories(libkp PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>
)
# vendored Feasibility Jump header: PRIVATE, because only src/fj_heuristic.cpp may include it
# (it declares global unscoped names; see extern/feasibilityjump/README.md)
target_include_directories(libkp PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/extern/feasibilityjump)

# Define kp executable
add_executable(kp src/main.cpp)

target_include_directories(kp PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>
)

if (APPLE)
	target_link_libraries(kp -Wl,-force_load Prop::Lib -Wl,-force_load Kp::Lib Utils::Lib fmt::fmt)
elseif (MSVC)
	target_link_libraries(kp Prop::Lib Kp::Lib Utils::Lib fmt::fmt)
	target_link_options(kp PRIVATE "/WHOLEARCHIVE:$<TARGET_FILE:Prop::Lib>" "/WHOLEARCHIVE:$<TARGET_FILE:Kp::Lib>")
else()
	target_link_libraries(kp  -Wl,--whole-archive Prop::Lib Kp::Lib -Wl,--no-whole-archive Utils::Lib fmt::fmt)
endif()


# Deal with optional dependencies
if (CPLEX_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_CPLEX=1)
  target_compile_definitions(kp PUBLIC HAS_CPLEX=1)
  target_sources(libkp PRIVATE src/cpxmodel.cpp)
  target_link_libraries(libkp PUBLIC Cplex::Cplex)
  # contract tests for the FeasibilityHeuristic interface (needs a real MIPModelI to drive KP)
  add_executable(heuristic_interface_test tests/heuristic_interface_test.cpp)
  # whole-archive, like kp: the heuristics register themselves from static initializers in libkp
  if (APPLE)
    target_link_libraries(heuristic_interface_test PRIVATE -Wl,-force_load Prop::Lib -Wl,-force_load Kp::Lib Utils::Lib fmt::fmt)
  elseif (MSVC)
    target_link_libraries(heuristic_interface_test PRIVATE Prop::Lib Kp::Lib Utils::Lib fmt::fmt)
    target_link_options(heuristic_interface_test PRIVATE "/WHOLEARCHIVE:$<TARGET_FILE:Prop::Lib>" "/WHOLEARCHIVE:$<TARGET_FILE:Kp::Lib>")
  else()
    target_link_libraries(heuristic_interface_test PRIVATE -Wl,--whole-archive Prop::Lib Kp::Lib -Wl,--no-whole-archive Utils::Lib fmt::fmt)
  endif()
endif()

if (XPRESS_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_XPRESS=1)
  target_compile_definitions(kp PUBLIC HAS_XPRESS=1)
  target_sources(libkp PRIVATE src/xprsmodel.cpp)
  target_link_libraries(libkp PUBLIC Xpress::Xpress)
endif()

if (SCIP_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_SCIP=1)
  target_compile_definitions(kp PUBLIC HAS_SCIP=1)
  target_sources(libkp PRIVATE src/scipmodel.cpp)
  target_link_libraries(libkp PUBLIC Scip::Scip)
endif()

if (ORTOOLS_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_ORTOOLS=1)
  target_compile_definitions(kp PUBLIC HAS_ORTOOLS=1)
  target_sources(libkp PRIVATE src/pdlpmodel.cpp)
  target_link_libraries(libkp PUBLIC Pdlp::Pdlp)
endif()

if (GUROBI_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_GUROBI=1)
  target_compile_definitions(kp PUBLIC HAS_GUROBI=1)
  target_sources(libkp PRIVATE src/grbmodel.cpp)
  target_link_libraries(libkp PUBLIC Gurobi::Gurobi)
  # interface tests on toy models (run with an explicit license file; see tests/grbmodel_test.cpp)
  add_executable(grbmodel_test tests/grbmodel_test.cpp)
  target_link_libraries(grbmodel_test PRIVATE Kp::Lib)
  if (WIN32 AND GUROBI_RUNTIME_LIBRARY)
    # copy the DLL next to the executable so runs do not depend on PATH
    add_custom_command(TARGET kp POST_BUILD COMMAND ${CMAKE_COMMAND} -E copy_if_different "${GUROBI_RUNTIME_LIBRARY}" "$<TARGET_FILE_DIR:kp>")
  endif()
endif()

if (MIPSTER_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_MIPSTER=1)
  target_compile_definitions(kp PUBLIC HAS_MIPSTER=1)
  target_sources(libkp PRIVATE src/mipstermodel.cpp)
  target_link_libraries(libkp PUBLIC Mipster::Mipster)
  # interface tests on toy models, compared against CPLEX when it is available (see the test)
  add_executable(mipstermodel_test tests/mipstermodel_test.cpp)
  target_link_libraries(mipstermodel_test PRIVATE Kp::Lib)
  if (WIN32 AND MIPSTER_RUNTIME_DIR)
    # copy libmipster-0.dll and its MinGW runtime DLLs next to the executables so runs do not depend on PATH
    file(GLOB MIPSTER_RUNTIME_DLLS "${MIPSTER_RUNTIME_DIR}/*.dll")
    foreach (_target kp mipstermodel_test)
      add_custom_command(TARGET ${_target} POST_BUILD COMMAND ${CMAKE_COMMAND} -E copy_if_different ${MIPSTER_RUNTIME_DLLS} "$<TARGET_FILE_DIR:${_target}>")
    endforeach()
  endif()
endif()

if (HIGHS_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_HIGHS=1)
  target_compile_definitions(kp PUBLIC HAS_HIGHS=1)
  target_sources(libkp PRIVATE src/highsmodel.cpp)
  target_link_libraries(libkp PUBLIC Highs::Highs)
  # interface tests on toy models, compared against CPLEX when it is available (see the test)
  add_executable(highsmodel_test tests/highsmodel_test.cpp)
  target_link_libraries(highsmodel_test PRIVATE Kp::Lib)
endif()

if (MOSEK_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_MOSEK=1)
  target_compile_definitions(kp PUBLIC HAS_MOSEK=1)
  target_sources(libkp PRIVATE src/mosekmodel.cpp)
  target_link_libraries(libkp PUBLIC Mosek::Mosek)
  add_executable(mosekmodel_test tests/mosekmodel_test.cpp)
  target_link_libraries(mosekmodel_test PRIVATE Kp::Lib)
  if (WIN32 AND MOSEK_RUNTIME_LIBRARY)
    foreach (_target kp mosekmodel_test)
      add_custom_command(TARGET ${_target} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different "${MOSEK_RUNTIME_LIBRARY}" "$<TARGET_FILE_DIR:${_target}>")
    endforeach()
  endif()
endif()

# Generate version.h
configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/include/kernelpump/version.h.in
  ${CMAKE_CURRENT_SOURCE_DIR}/include/kernelpump/version.h
)

# Add subprojects
if (GIT_FOUND AND MASTER_PROJECT)
  add_subdirectory(extern/fmt)
  add_subdirectory(extern/utils)
  add_subdirectory(extern/propagator)
endif()
