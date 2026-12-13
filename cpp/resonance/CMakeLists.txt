add_library(resonance_lib STATIC resonance.cpp open_modes.cpp)
target_include_directories(resonance_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(resonance_lib PUBLIC solver_lib)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE resonance_lib)
