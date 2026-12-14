add_executable(test_solver solver.cpp)
target_link_libraries(test_solver PRIVATE geometry_lib tracking_lib resonance_lib optimization_lib)
add_test(NAME solver COMMAND test_solver)

add_executable(test_radial radial.cpp)
target_link_libraries(test_radial PRIVATE radial_lib)
add_test(NAME radial COMMAND test_radial)

add_executable(test_bessel bessel.cpp)
target_link_libraries(test_bessel PRIVATE bessel_subroutine)
add_test(NAME bessel COMMAND test_bessel)
