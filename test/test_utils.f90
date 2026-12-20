module test_utils
   !! Helpers shared by the tests.

   implicit none
   private

   public :: check, converged, count_lines, has_line, iwork_locations, rwork_locations

   ! Elements of the result of `iwork_locations`. The last one is the minimum length of `iwork`
   integer, parameter, public :: pos_msgb = 1, pos_msgd = 2, pos_ifix2 = 3, pos_idf = 7, &
                                 pos_nfev = 17, pos_njev = 18, pos_liwkmin = 23
   ! Elements of the result of `rwork_locations`. The last one is the minimum length of `rwork`
   integer, parameter, public :: pos_sd = 5, pos_wss = 8, pos_lrwkmin = 52

contains

   subroutine check(passed, label, info)
   !! Report a failed check and stop.

      logical, intent(in) :: passed
      character(len=*), intent(in) :: label
      integer, intent(in), optional :: info
         !! Code returned by `odr`, printed if the check failed.

      if (passed) return
      if (present(info)) then
         write (*, *) 'failed: ', label, ', info: ', info
      else
         write (*, *) 'failed: ', label
      end if
      error stop 'Test failed'

   end subroutine check

   pure logical function converged(info)
   !! Whether the fit converged, without any questionable results.

      integer, intent(in) :: info

      converged = info >= 1 .and. info <= 3

   end function converged

   integer function count_lines(unit, text) result(res)
   !! Number of lines written to a file or, if `text` is given, number of lines containing it.

      integer, intent(in) :: unit
      character(len=*), intent(in), optional :: text
      character(len=200) :: line
      integer :: ios

      rewind (unit)
      res = 0
      do
         read (unit, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (present(text)) then
            if (index(line, text) == 0) cycle
         end if
         res = res + 1
      end do

   end function count_lines

   logical function has_line(unit, text)
   !! Whether a file has a line with the given text.

      integer, intent(in) :: unit
      character(len=*), intent(in) :: text

      has_line = count_lines(unit, text) > 0

   end function has_line

   pure function iwork_locations(m, q, np) result(k)
   !! All results of `loc_iwork`, in the order of its arguments.

      use odrpack_core, only: loc_iwork
      integer, intent(in) :: m, q, np
      integer :: k(pos_liwkmin)

      call loc_iwork(m, q, np, &
                     k(1), k(2), k(3), k(4), k(5), k(6), k(7), k(8), k(9), k(10), k(11), k(12), &
                     k(13), k(14), k(15), k(16), k(17), k(18), k(19), k(20), k(21), k(22), k(23))

   end function iwork_locations

   pure function rwork_locations(n, m, q, np, ldwe, ld2we, isodr) result(k)
   !! All results of `loc_rwork`, in the order of its arguments.

      use odrpack_core, only: loc_rwork
      integer, intent(in) :: n, m, q, np, ldwe, ld2we
      logical, intent(in) :: isodr
      integer :: k(pos_lrwkmin)

      call loc_rwork(n, m, q, np, ldwe, ld2we, isodr, &
                     k(1), k(2), k(3), k(4), k(5), k(6), k(7), k(8), k(9), k(10), k(11), k(12), &
                     k(13), k(14), k(15), k(16), k(17), k(18), k(19), k(20), k(21), k(22), k(23), &
                     k(24), k(25), k(26), k(27), k(28), k(29), k(30), k(31), k(32), k(33), k(34), &
                     k(35), k(36), k(37), k(38), k(39), k(40), k(41), k(42), k(43), k(44), k(45), &
                     k(46), k(47), k(48), k(49), k(50), k(51), k(52))

   end function rwork_locations

end module test_utils
