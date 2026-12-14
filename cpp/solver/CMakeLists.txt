add_library(solver_lib STATIC solver.cpp layers.cpp cutoff.cpp)
target_include_directories(solver_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(solver_lib PUBLIC bessel_subroutine)

target_sources(_solver PRIVATE interface.cpp)
target_link_libraries(_solver PRIVATE solver_lib)
