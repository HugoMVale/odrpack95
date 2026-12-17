module test_abnormal_stop_m

   use iso_c_binding, only: c_ptr
   use odrpack_kinds, only: dp
   implicit none

   ! Number of calls made to the model, and call at which the model asks to stop
   integer :: ncalls, stop_at

contains

   subroutine fcn( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      ncalls = ncalls + 1
      if (ncalls == stop_at) then
         istop = -1
         return
      end if

      if (mod(ideval, 10) /= 0) then
         f(:, 1) = beta(1)*exp(beta(2)*xplusd(:, 1))
      end if
      if (mod(ideval/10, 10) /= 0) then
         fjacb(:, 1, 1) = exp(beta(2)*xplusd(:, 1))
         fjacb(:, 2, 1) = beta(1)*xplusd(:, 1)*exp(beta(2)*xplusd(:, 1))
      end if
      if (mod(ideval/100, 10) /= 0) then
         fjacd(:, 1, 1) = beta(1)*beta(2)*exp(beta(2)*xplusd(:, 1))
      end if

   end subroutine fcn

end module test_abnormal_stop_m

program test_abnormal_stop
   !! Check that the results are consistent when the computations are stopped prematurely. The
   !! model asks to stop at each of its calls in turn, so that all stages are covered.

   use odrpack_kinds, only: dp
   use odrpack, only: odr, odrpack_model, workspace_dimensions
   use odrpack_core, only: loc_rwork
   use test_abnormal_stop_m, only: fcn, ncalls, stop_at
   implicit none

   integer, parameter :: n = 12, m = 1, q = 1, np = 2
   ! ODR and OLS with forward, central and user-supplied derivatives.
   integer, parameter :: jobs(6) = [00, 10, 20, 02, 12, 22]
   real(dp), parameter :: start(np) = [1.0_dp, 0.2_dp], tol = 1.0e-10_dp
   type(odrpack_model) :: model
   real(dp) :: x(n, m), y(n, q), delta(n, m), eps(n), beta(np), we(n, 1, q), wd(n, 1, m)
   real(dp) :: ss, ss_best, ss_start, wss
   real(dp), allocatable :: rwork(:)
   integer, allocatable :: iwork(:)
   integer :: i, j, info, lrwork, liwork, nstops
   logical :: isodr

   model%fcn => fcn
   do i = 1, n
      x(i, 1) = 2.0_dp*(i - 1)/(n - 1)
      y(i, 1) = 2.0_dp*exp(0.7_dp*x(i, 1)) + 0.05_dp*sin(7.0_dp*i)
      we(i, 1, 1) = 2.0_dp + sin(real(i, dp))
      wd(i, 1, 1) = 3.0_dp + cos(real(i, dp))
   end do
   ss_start = sum(we(:, 1, 1)*(start(1)*exp(start(2)*x(:, 1)) - y(:, 1))**2)

   do j = 1, size(jobs)
      isodr = mod(jobs(j), 10) == 0
      call workspace_dimensions(n, m, q, np, isodr, lrwork, liwork)
      if (allocated(rwork)) deallocate (rwork, iwork)
      allocate (rwork(lrwork), iwork(liwork))

      nstops = 0
      ss_best = ss_start
      stop_at = 0
      do
         stop_at = stop_at + 1
         ncalls = 0
         beta = start
         delta = 0.0_dp
         call odr(model, n, m, q, np, beta, y, x, delta=delta, we=we, wd=wd, &
                  job=jobs(j), iprint=0, info=info, rwork=rwork, iwork=iwork)
         if (ncalls < stop_at) exit
         ! Skip the calls made before the iterations start
         if (info /= 51000) cycle
         nstops = nstops + 1

         ! EPS is stored after DELTA
         eps = rwork(n*m + 1:n*m + n)
         call check(all(abs(beta(1)*exp(beta(2)*(x(:, 1) + delta(:, 1))) - y(:, 1) - eps) &
                        <= tol), 'beta, delta and eps')

         ss = sum(we(:, 1, 1)*eps**2)
         if (isodr) ss = ss + sum(wd(:, 1, 1)*delta(:, 1)**2)
         wss = rwork(loc_wss())
         call check(abs(wss - ss) <= tol*ss, 'sum of squares')

         ! The best point found so far is returned
         call check(ss <= ss_best*(1.0_dp + tol), 'best point')
         ss_best = ss
      end do

      call check(info >= 1 .and. info <= 3, 'convergence')
      call check(nstops > 0 .and. ss_best < 0.1_dp*ss_start, 'coverage')
   end do

contains

   subroutine check(passed, label)
   !! Report a failed check and stop.

      logical, intent(in) :: passed
      character(len=*), intent(in) :: label

      if (.not. passed) then
         write (*, *) 'failed: ', label, ', job: ', jobs(j), ', call: ', stop_at, ', info: ', info
         error stop 'Abnormal stop regression failed'
      end if

   end subroutine check

   integer function loc_wss()
   !! Location of the weighted sum of squares in `rwork`.

      integer :: l(51)

      call loc_rwork(n, m, q, np, n, 1, isodr, &
                     l(1), l(2), l(3), l(4), l(5), l(6), l(7), loc_wss, l(8), l(9), l(10), &
                     l(11), l(12), l(13), l(14), l(15), l(16), l(17), l(18), l(19), l(20), &
                     l(21), l(22), l(23), l(24), l(25), l(26), l(27), l(28), l(29), l(30), &
                     l(31), l(32), l(33), l(34), l(35), l(36), l(37), l(38), l(39), l(40), &
                     l(41), l(42), l(43), l(44), l(45), l(46), l(47), l(48), l(49), l(50), &
                     l(51))

   end function loc_wss

end program test_abnormal_stop
