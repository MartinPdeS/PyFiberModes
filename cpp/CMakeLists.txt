if(POLICY CMP0156)
    cmake_policy(SET CMP0156 NEW) # Deduplicate static libraries on supporting linkers.
endif()
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)

add_subdirectory(bessel_subroutine)
add_subdirectory(coordinates)
add_subdirectory(radial)

# Register the modal concepts in one extension so they share Python types.
pybind11_add_module(_solver interface.cpp)
add_subdirectory(solver)
add_subdirectory(fields)
add_subdirectory(spectrum)
add_subdirectory(engine)
add_subdirectory(geometry)
add_subdirectory(tracking)
add_subdirectory(optimization)
add_subdirectory(propagation)
add_subdirectory(resonance)
install(TARGETS _solver DESTINATION PyFiberModes)
