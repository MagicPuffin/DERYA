add_executable(unit_tests
  test_main.cpp
  test_toolchain_smoke.cpp
  test_eos.cpp
  test_mesh.cpp
  test_bc.cpp
  test_hydro.cpp
  test_gradients.cpp
  test_limiter.cpp
  test_timestep.cpp
  test_driver.cpp
  test_forest.cpp
  test_blocks.cpp
  test_layouts.cpp
  test_hanging.cpp
  test_remap.cpp
  test_amr.cpp
  test_criteria.cpp
  test_partition.cpp
)
target_link_libraries(unit_tests PRIVATE Catch2::Catch2 nlohmann_json::nlohmann_json eos mesh forest bc hydro sync timestep remap amr io app)
target_compile_definitions(unit_tests PRIVATE
  ORACLE_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/oracle_data"
  DECK_DIR="${PROJECT_SOURCE_DIR}/decks"
  HYDRO_RUN_EXE="$<TARGET_FILE:hydro_run>")
# The driver test runs the hydro_run executable.
add_dependencies(unit_tests hydro_run)

include(${Catch2_SOURCE_DIR}/extras/Catch.cmake)
# One OpenMP thread per test: ctest runs several tests at once, and their
# threads would contend for the cores (libgomp's threads spin while waiting,
# so an oversubscribed run slows down many times over). The thread-count
# test sets OMP_NUM_THREADS itself for the runs it compares.
catch_discover_tests(unit_tests TEST_SPEC "~[ranks]" PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")

# Task 40: the MPI tests ("[mpi]": the sync layer, each rank's mesh) on 2, 3
# and 4 ranks, one thread each. OpenMPI counts cores as slots (2 here), so
# more ranks need --oversubscribe (HYDRO_MPIEXEC_FLAGS).
if(ENABLE_MPI)
  set(HYDRO_MPIEXEC_FLAGS "--oversubscribe" CACHE STRING "Flags for mpiexec in the MPI tests")
  separate_arguments(mpiexec_flags UNIX_COMMAND "${HYDRO_MPIEXEC_FLAGS}")
  # The Tier 3 tests (test_driver.cpp, "[ranks]") run hydro_run under
  # mpiexec, on up to 4 ranks: ctest counts 4 processors for each.
  target_compile_definitions(unit_tests PRIVATE
    HYDRO_MPIEXEC="${MPIEXEC_EXECUTABLE}"
    HYDRO_MPIEXEC_NUMPROC_FLAG="${MPIEXEC_NUMPROC_FLAG}"
    HYDRO_MPIEXEC_FLAGS="${HYDRO_MPIEXEC_FLAGS}")
  catch_discover_tests(unit_tests TEST_SPEC "[ranks]"
                       PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 4)
  foreach(ranks 2 3 4)
    add_test(NAME mpi_tests_${ranks}_ranks
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${mpiexec_flags}
                     $<TARGET_FILE:unit_tests> "[mpi]")
    set_tests_properties(mpi_tests_${ranks}_ranks PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1"
                         PROCESSORS ${ranks})
  endforeach()
endif()
