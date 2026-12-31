# The only module that includes p4est headers (decisions.md, "Mesh layout").
# Its public header stays free of them, so linking forest does not expose p4est.
add_library(forest STATIC forest.cpp layouts.cpp)
target_include_directories(forest PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(forest PUBLIC mesh PRIVATE P4EST::P4EST)
