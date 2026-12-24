# The MPI-aware layer (decisions.md, "Parallelism"): the only module above
# src/forest/ that calls MPI, and only with ENABLE_MPI; its header has no MPI.
add_library(sync STATIC sync.cpp)
target_include_directories(sync PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
if(ENABLE_MPI)
  target_compile_definitions(sync PRIVATE HYDRO_MPI)
  target_link_libraries(sync PRIVATE MPI::MPI_CXX)
endif()
