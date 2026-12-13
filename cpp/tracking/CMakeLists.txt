add_library(tracking_lib STATIC assignment.cpp tracking.cpp)
target_include_directories(tracking_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(tracking_lib PUBLIC fields_lib spectrum_lib)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE tracking_lib)
