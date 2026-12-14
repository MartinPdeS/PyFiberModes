! Machine parameters queried by the double-precision AMOS routines.
double precision function d1mach(index)
    implicit none
    integer, intent(in) :: index
    double precision, parameter :: constants(5) = [tiny(1d0), huge(1d0), &
        epsilon(1d0)/radix(1d0), epsilon(1d0), log10(real(radix(1d0), kind(1d0)))]
    d1mach = constants(index)
end function

integer function i1mach(index)
    implicit none
    integer, intent(in) :: index
    select case (index)
    case (9)
        i1mach = huge(1)
    case (14)
        i1mach = digits(1d0)
    case (15)
        i1mach = minexponent(1d0)
    case (16)
        i1mach = maxexponent(1d0)
    case default
        i1mach = 0
    end select
end function
