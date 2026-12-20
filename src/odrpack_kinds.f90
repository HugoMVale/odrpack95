module odrpack_kinds
!! Real kinds and common numeric constants.

   use iso_fortran_env, only: real64
   implicit none
   private

   integer, parameter, public :: dp = real64

   real(dp), parameter, public :: negone = -1.0_dp
   real(dp), parameter, public :: zero = 0.0_dp
   real(dp), parameter, public :: half = 0.5_dp
   real(dp), parameter, public :: one = 1.0_dp
   real(dp), parameter, public :: two = 2.0_dp
   real(dp), parameter, public :: three = 3.0_dp
   real(dp), parameter, public :: eight = 8.0_dp
   real(dp), parameter, public :: ten = 10.0_dp
   real(dp), parameter, public :: fiftn = 15.0_dp
   real(dp), parameter, public :: hundred = 100.0_dp
   real(dp), parameter, public :: pi = 4*atan(one)

end module odrpack_kinds
