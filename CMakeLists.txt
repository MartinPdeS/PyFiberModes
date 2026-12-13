cmake_minimum_required(VERSION 3.20)
if(CMAKE_HOST_APPLE AND NOT DEFINED ENV{MACOSX_DEPLOYMENT_TARGET})
    set(CMAKE_OSX_DEPLOYMENT_TARGET "15.0" CACHE STRING "Minimum macOS deployment version")
endif()
project(PyFiberModes LANGUAGES CXX Fortran)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 CONFIG REQUIRED)
find_package(Threads REQUIRED)
add_subdirectory(cpp/bessel_subroutine)
pybind11_add_module(_radial cpp/radial/interface.cpp)
pybind11_add_module(_solver
    cpp/solver/interface.cpp
    cpp/solver/field_bindings.cpp
    cpp/solver/geometry_bindings.cpp
    cpp/solver/resonance_bindings.cpp
    cpp/solver/propagation_bindings.cpp
)
target_link_libraries(_solver PRIVATE bessel_subroutine Threads::Threads)
install(TARGETS _radial _solver DESTINATION PyFiberModes)

option(PFM_NATIVE_TESTS "Build native unit tests" OFF)
if(PFM_NATIVE_TESTS)
    enable_testing()
    add_executable(test_solver tests/native/solver.cpp)
    target_include_directories(test_solver PRIVATE cpp/solver)
    target_link_libraries(test_solver PRIVATE bessel_subroutine Threads::Threads)
    add_test(NAME solver COMMAND test_solver)
    add_executable(test_radial tests/native/radial.cpp)
    target_include_directories(test_radial PRIVATE cpp/radial)
    add_test(NAME radial COMMAND test_radial)
    add_executable(test_bessel tests/native/bessel.cpp)
    target_link_libraries(test_bessel PRIVATE bessel_subroutine)
    add_test(NAME bessel COMMAND test_bessel)
endif()
