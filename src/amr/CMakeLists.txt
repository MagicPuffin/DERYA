add_library(amr STATIC amr.cpp criteria.cpp)
target_include_directories(amr PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(amr PUBLIC mesh bc hydro forest remap)
