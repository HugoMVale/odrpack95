program test_stop_message
   !! Messages corresponding to the `info` codes.

   use odrpack, only: stop_message
   implicit none

   call check(1, "Sum of squares convergence.")
   call check(4, "Iteration limit reached.")
   call check(21, "Questionable results detected: problem is not full rank at solution. "// &
              "Sum of squares convergence.")
   call check(50000, "Fatal errors detected: `istop != 0` at last function call.")
   call check(90100, "Fatal errors detected: initial `beta` outside of bounds.")
   call check(0, "Unknown `info` code.")
   call check(-1, "Unknown `info` code.")

contains

   subroutine check(info, expected)
      integer, intent(in) :: info
      character(len=*), intent(in) :: expected

      character(len=:), allocatable :: message

      message = stop_message(info)
      ! Trailing blanks are ignored when comparing strings
      if (message /= expected .or. len(message) /= len(expected)) then
         print *, "info = ", info, ": got '", message, "', expected '", expected, "'"
         error stop "Unexpected message."
      end if

   end subroutine check

end program test_stop_message
