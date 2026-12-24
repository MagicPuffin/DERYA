cmake_minimum_required(VERSION 3.20)
project(hydro LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(ENABLE_MPI "Build p4est/libsc against real MPI (OFF = single-rank stub build)" OFF)
option(BUILD_TESTS "Build the Catch2 unit test suite" ON)
option(HYDRO_OPENMP "Use OpenMP threads" ON)

# Optimized with debug symbols by default: the integration tests are ~12x
# slower unoptimized. Debug builds go in their own tree (the "debug" preset,
# build-debug/); see docs/decisions.md, "Build trees".
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE RelWithDebInfo)
endif()

# OpenMP threads (v0.3.5, Task 29): the libraries with parallel loops link
# OpenMP::OpenMP_CXX when it is on and found; otherwise the same sources build
# serially (pragmas only). The thread count comes from OMP_NUM_THREADS.
if(HYDRO_OPENMP)
  find_package(OpenMP COMPONENTS CXX)
  if(NOT OpenMP_CXX_FOUND)
    message(WARNING "HYDRO_OPENMP is on but OpenMP was not found: building serially")
  endif()
endif()

# MPI (v0.4, Task 40): the system's, the one system package beyond the
# compiler and CMake (decisions.md, "Parallelism"); OpenMPI 4.1.6 here
# (libopenmpi-dev, docs/SETUP.md). The ENABLE_MPI=OFF build never needs it.
if(ENABLE_MPI)
  find_package(MPI REQUIRED COMPONENTS C CXX)
endif()

include(FetchContent)

# --- Catch2 (unit test framework, Tier 1) -----------------------------------
FetchContent_Declare(
  Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG        v3.7.1
)
FetchContent_MakeAvailable(Catch2)

# --- nlohmann::json (deck format) -------------------------------------------
FetchContent_Declare(
  json
  GIT_REPOSITORY https://github.com/nlohmann/json.git
  GIT_TAG        v3.11.3
)
FetchContent_MakeAvailable(json)

# --- libsc and p4est (the forest, v0.4) -------------------------------------
# decisions.md, "Mesh layout": both v2.8.8, libsc declared first, so p4est's
# CMake finds SC::SC and skips its bundled libsc submodule. 3D only, their
# tests and examples off, MPI following ENABLE_MPI.
# jansson is optional in libsc and left off; zlib is the system's if found.
set(SC_ENABLE_MPI ${ENABLE_MPI})
set(SC_BUILD_TESTING OFF)
set(SC_BUILD_EXAMPLES OFF)
set(CMAKE_DISABLE_FIND_PACKAGE_jansson ON)
FetchContent_Declare(
  libsc
  GIT_REPOSITORY https://github.com/cburstedde/libsc.git
  GIT_TAG        v2.8.8
)
FetchContent_MakeAvailable(libsc)

set(enable_p8est ON)
set(enable_p6est OFF)
set(P4EST_BUILD_TESTING OFF)
set(P4EST_BUILD_EXAMPLES OFF)
FetchContent_Declare(
  p4est
  GIT_REPOSITORY https://github.com/cburstedde/p4est.git
  GIT_TAG        v2.8.8
)
FetchContent_MakeAvailable(p4est)

add_subdirectory(src)

if(BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests/unit)
endif()
