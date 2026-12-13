add_library(engine_lib STATIC engine.cpp)
target_include_directories(engine_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(engine_lib PUBLIC fields_lib spectrum_lib)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE engine_lib)
