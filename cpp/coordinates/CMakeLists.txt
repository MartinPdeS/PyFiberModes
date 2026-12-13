add_library(coordinates_lib STATIC coordinates.cpp)
target_include_directories(coordinates_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

pybind11_add_module(coordinates interface.cpp)
target_link_libraries(coordinates PRIVATE coordinates_lib)
install(TARGETS coordinates DESTINATION PyFiberModes)
