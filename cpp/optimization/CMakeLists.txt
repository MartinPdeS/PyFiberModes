add_library(optimization_lib STATIC optimization.cpp design.cpp)
target_include_directories(optimization_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(optimization_lib PUBLIC engine_lib)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE optimization_lib)
