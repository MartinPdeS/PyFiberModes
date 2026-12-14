add_library(spectrum_lib STATIC spectrum.cpp)
target_include_directories(spectrum_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(spectrum_lib PUBLIC solver_lib Threads::Threads)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE spectrum_lib)
