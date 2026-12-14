add_library(propagation_lib STATIC propagation.cpp)
target_include_directories(propagation_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE propagation_lib)
