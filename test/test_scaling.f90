module test_scaling_m

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none

contains

   pure subroutine fcn( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f = beta(1)*exp(beta(2)*x1) + beta(3)*x2

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (mod(ideval, 10) /= 0) then
         f(:, 1) = beta(1)*exp(beta(2)*xplusd(:, 1)) + beta(3)*xplusd(:, 2)
      end if

   end subroutine fcn

end module test_scaling_m

program test_scaling
   !! Check that arrays given with a leading dimension of 1 are equivalent to the full arrays
   !! with `n` identical rows. The values differ between columns. Build with array bounds
   !! checking to also detect indexing errors that do not affect the results.

   use iso_fortran_env, only: dp => real64
   use odrpack, only: odr, odrpack_model
   use test_scaling_m, only: fcn
   implicit none

   integer, parameter :: n = 12, m = 2, q = 1, np = 3
   real(dp), parameter :: scld(m) = [2.0_dp, 50.0_dp], stpd(m) = [1.0e-7_dp, 1.0e-5_dp], &
                          wd(m) = [3.0_dp, 0.5_dp]
   type(odrpack_model) :: model
   real(dp) :: x(n, m), y(n, q), delta1(n, m), deltan(n, m), beta1(np), betan(np)
   integer :: i, info1, infon, lunrpt

   model%fcn => fcn
   do i = 1, n
      x(i, 1) = 2.0_dp*(i - 1)/(n - 1)
      x(i, 2) = 1.0_dp + sin(3.0_dp*i)
      y(i, 1) = 2.0_dp*exp(0.7_dp*x(i, 1)) - 1.5_dp*x(i, 2) + 0.05_dp*sin(7.0_dp*i)
   end do

   open (newunit=lunrpt, status='scratch')

   ! The second column of X is fixed in the second fit
   do i = 1, 2
      beta1 = [1.0_dp, 0.2_dp, 0.0_dp]
      delta1 = 0.0_dp
      call odr(model, n, m, q, np, beta1, y, x, delta=delta1, &
               wd=reshape(wd, [1, 1, m]), ifixx=reshape([1, 2 - i], [1, m]), &
               stpd=reshape(stpd, [1, m]), scld=reshape(scld, [1, m]), &
               iprint=2222, lunrpt=lunrpt, lunerr=lunrpt, info=info1)

      betan = [1.0_dp, 0.2_dp, 0.0_dp]
      deltan = 0.0_dp
      call odr(model, n, m, q, np, betan, y, x, delta=deltan, &
               wd=reshape(spread(wd, 1, n), [n, 1, m]), ifixx=spread([1, 2 - i], 1, n), &
               stpd=spread(stpd, 1, n), scld=spread(scld, 1, n), &
               iprint=2222, lunrpt=lunrpt, lunerr=lunrpt, info=infon)

      call check(info1 >= 1 .and. info1 <= 3 .and. info1 == infon, 'info')
      call check(all(abs(beta1 - betan) <= 1.0e-10_dp), 'beta')
      call check(all(abs(delta1 - deltan) <= 1.0e-10_dp), 'delta')
   end do

contains

   subroutine check(passed, label)
   !! Report a failed check and stop.

      logical, intent(in) :: passed
      character(len=*), intent(in) :: label

      if (.not. passed) then
         write (*, *) 'failed: ', label, ', fit: ', i, ', info: ', info1, infon
         error stop 'Scaling regression failed'
      end if

   end subroutine check

end program test_scaling
