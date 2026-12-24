add_library(mesh STATIC mesh.cpp)
target_include_directories(mesh PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(mesh PUBLIC sync)
