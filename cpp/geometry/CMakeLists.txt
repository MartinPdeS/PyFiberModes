add_library(geometry_lib STATIC geometry.cpp)
target_include_directories(geometry_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(geometry_lib PUBLIC engine_lib)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE geometry_lib)
