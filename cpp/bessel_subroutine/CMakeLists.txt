add_library(bessel_subroutine STATIC bessel.cpp zbesh.for machine.f90 amos_iso_c_fortran_wrapper.f90)
target_include_directories(bessel_subroutine PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(bessel_subroutine PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-frecursive>
        $<$<COMPILE_LANGUAGE:Fortran>:-std=legacy>
    )
endif()

pybind11_add_module(_bessel interface.cpp)
target_link_libraries(_bessel PRIVATE bessel_subroutine)
install(TARGETS _bessel DESTINATION PyFiberModes)

# No AMOS kernel performs I/O. Drop unused compiler runtime libraries.
if(APPLE)
    target_link_options(bessel_subroutine INTERFACE "LINKER:-dead_strip_dylibs")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_options(bessel_subroutine INTERFACE "LINKER:--as-needed")
endif()
install(FILES LICENSE README.md DESTINATION PyFiberModes/licenses/bessel_subroutine)
