add_library(fields_lib STATIC fields.cpp)
target_include_directories(fields_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(fields_lib PUBLIC solver_lib coordinates_lib)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE fields_lib)
