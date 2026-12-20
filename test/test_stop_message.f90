program test_stop_message
   !! Messages corresponding to the `info` codes.

   use odrpack, only: stop_message
   implicit none

   call check(1, "Sum of squares convergence.")
   call check(2, "Parameter convergence.")
   call check(3, "Sum of squares and parameter convergence.")
   call check(4, "Iteration limit reached.")
   call check(20, "Questionable results detected: problem is not full rank at solution.")
   call check(21, "Questionable results detected: problem is not full rank at solution. "// &
              "Sum of squares convergence.")
   call check(300, "Questionable results detected: `istop != 0` at last function call.")
   call check(4000, "Questionable results detected: user-supplied derivatives possibly not correct.")
   call check(40000, "Fatal errors detected: error in derivatives.")
   call check(50000, "Fatal errors detected: `istop != 0` at last function call.")
   call check(70000, "Fatal errors detected: `job` inconsistent with passed arguments.")
   call check(80100, "Fatal errors detected: array allocation failed for `rwork`.")
   call check(90100, "Fatal errors detected: initial `beta` outside of bounds.")

   ! Several conditions
   call check(1114, "Questionable results detected: user-supplied derivatives possibly not correct; "// &
              "`istop != 0` at last function call; problem is not full rank at solution. "// &
              "Iteration limit reached.")
   call check(11111, "Fatal errors detected: `n < 1`; `m < 1`; `np < 1` or `np > n`; `q < 1`.")
   call check(60010, "Fatal errors detected: numerical error, possibly caused by incorrectly "// &
              "specified user input, and more commonly by a poor choice of scale or weights, "// &
              "or a discontinuity in the derivatives; problem is not full rank at solution.")
   call check(70110, "Fatal errors detected: `job` inconsistent with passed arguments; "// &
              "`rwork` not present; `iwork` not present.")
   call check(70001, "Fatal errors detected: model function not given.")
   call check(71001, "Fatal errors detected: `job` inconsistent with passed arguments; "// &
              "`delta` not present; model function not given.")
   call check(91100, "Fatal errors detected: `upper(i) < lower(i)` for some `i`; "// &
              "initial `beta` outside of bounds.")

   ! Conditions that differ in the value of a digit
   call check(30010, "Fatal errors detected: `we` incorrect.")
   call check(30021, "Fatal errors detected: number of nonzero weights in `we` less than number "// &
              "of estimated parameters; `wd` incorrect.")
   call check(50300, "Fatal errors detected: derivatives with respect to `delta` computed by "// &
              "model function when fit is OLS.")

   ! Array dimensions
   call check(100001, "Fatal errors detected: incorrect dimensions of `beta`.")
   call check(108194, "Fatal errors detected: incorrect dimensions of `y`, `iwork`.")
   call check(132768, "Fatal errors detected: incorrect dimensions of `lower`.")

   ! Codes without a meaning
   call check(7, "Unknown `info` code.")
   call check(10000, "Unknown `info` code.")
   call check(100000, "Unknown `info` code.")
   call check(165536, "Unknown `info` code.")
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
