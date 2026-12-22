add_executable(unit_tests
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
  test_hanging.cpp
  test_remap.cpp
  test_amr.cpp
  test_criteria.cpp
)
target_link_libraries(unit_tests PRIVATE Catch2::Catch2WithMain nlohmann_json::nlohmann_json eos mesh forest bc hydro sync timestep remap amr io app)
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
catch_discover_tests(unit_tests PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
