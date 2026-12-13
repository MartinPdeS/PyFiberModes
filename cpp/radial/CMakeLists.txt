add_library(radial_lib STATIC radial.cpp)
target_include_directories(radial_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

pybind11_add_module(_radial interface.cpp)
target_link_libraries(_radial PRIVATE radial_lib)
install(TARGETS _radial DESTINATION PyFiberModes)
