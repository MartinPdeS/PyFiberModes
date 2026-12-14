# Cylindrical Bessel functions

The AMOS source by Donald E. Amos (zbesh.for), ISO C wrappers by Joey Dumont
and Denis Gagnon, and linkage declarations come from MartinPdeS/PyMieSim,
cpp/bessel_subroutine at 54c0a57fea. The Y workspace arguments use output
intent here. Machine constants are derived from Fortran intrinsics.

Only integer orders and first derivatives are required. The C++ layer
uses the unscaled single-value ABI. Fortran writes into local scalars,
never into Python storage. NumPy owns each returned array.

The unused XERROR printing stub is omitted so the numerical code does
not pull in the Fortran I/O runtime.
