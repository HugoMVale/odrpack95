module test_abnormal_stop_m

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none

   ! Number of calls made to the model, and call at which the model asks to stop
   integer :: ncalls, stop_at
   ! For the implicit model, range of calls in which function values are rejected, and whether
   ! the derivatives are made rank deficient
   integer :: reject_from = huge(1), reject_to = huge(1)
   logical :: deficient = .false.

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

   subroutine fcn_implicit( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! Circle with centre (beta(1), beta(2)) and radius beta(3).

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
         f(:, 1) = (xplusd(:, 1) - beta(1))**2 + (xplusd(:, 2) - beta(2))**2 - beta(3)**2
         if (ncalls >= reject_from .and. ncalls <= reject_to) istop = 1
      end if
      if (mod(ideval/10, 10) /= 0) then
         fjacb(:, 1, 1) = -2*(xplusd(:, 1) - beta(1))
         fjacb(:, 2, 1) = -2*(xplusd(:, 2) - beta(2))
         fjacb(:, 3, 1) = -2*beta(3)
         if (deficient) fjacb(:, 3, 1) = 0.0_dp
      end if
      if (mod(ideval/100, 10) /= 0) then
         fjacd(:, 1, 1) = 2*(xplusd(:, 1) - beta(1))
         fjacd(:, 2, 1) = 2*(xplusd(:, 2) - beta(2))
      end if

   end subroutine fcn_implicit

end module test_abnormal_stop_m

program test_abnormal_stop
   !! Check that the results are consistent when the computations are stopped prematurely. The
   !! model asks to stop at each of its calls in turn, so that all stages are covered.

   use iso_fortran_env, only: dp => real64
   use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_overflow, ieee_set_flag
   use odrpack, only: odr, odrpack_model, workspace_dimensions
   use test_abnormal_stop_m, only: fcn, fcn_implicit, ncalls, stop_at, reject_from, &
                                    reject_to, deficient
   use test_utils, only: check, converged, count_lines, rwork_locations, pos_lrwkmin, pos_sd, pos_wss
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
   integer :: i, j, info, lrwork, liwork, nstops, idx(pos_lrwkmin)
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

      idx = rwork_locations(n, m, q, np, n, 1, isodr)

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
         call check_stop(all(abs(beta(1)*exp(beta(2)*(x(:, 1) + delta(:, 1))) - y(:, 1) - eps) &
                             <= tol), 'beta, delta and eps', jobs(j), info)
         ! The predicted values, needed for a restart, are stored after X+DELTA
         call check_stop(all(abs(rwork(2*n*m + n + 1:2*n*m + 2*n) - y(:, 1) - eps) <= tol), &
                         'predicted values', jobs(j), info)

         ss = sum(we(:, 1, 1)*eps**2)
         if (isodr) ss = ss + sum(wd(:, 1, 1)*delta(:, 1)**2)
         wss = rwork(idx(pos_wss))
         call check_stop(abs(wss - ss) <= tol*ss, 'sum of squares', jobs(j), info)

         ! The best point found so far is returned
         call check_stop(ss <= ss_best*(1.0_dp + tol), 'best point', jobs(j), info)
         ss_best = ss
      end do

      call check_stop(converged(info), 'convergence', jobs(j), info)
      call check_stop(nstops > 0 .and. ss_best < 0.1_dp*ss_start, 'coverage', jobs(j), info)
   end do

   call test_implicit()

   deallocate (rwork, iwork)

contains

   subroutine test_implicit()
   !! Check that a stop also ends the sequence of penalty values used for implicit models.

      integer, parameter :: n = 30, m = 2, q = 1, np = 3
      ! Forward, central and user-supplied derivatives (with and without checking)
      integer, parameter :: jobs(4) = [01, 11, 21, 31]
      real(dp), parameter :: start(np) = [0.5_dp, -0.5_dp, 1.5_dp]
      real(dp), parameter :: tol = 1.0e-10_dp
      type(odrpack_model) :: model
      real(dp) :: x(n, m), y(n, q), delta(n, m), eps(n), beta(np), lower(np), t
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: sd(np, 2)
      logical :: overflow
      integer :: i, j, info, lrwork, liwork, lunrpt, nstops, idx(pos_lrwkmin)

      model%fcn => fcn_implicit
      do i = 1, n
         t = 8*atan(1.0_dp)*i/n
         x(i, 1) = 1.0_dp + 2*cos(t) + 0.05_dp*sin(7.0_dp*i)
         x(i, 2) = -1.0_dp + 2*sin(t) + 0.05_dp*cos(11.0_dp*i)
      end do
      y = 0.0_dp

      call workspace_dimensions(n, m, q, np, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))

      do j = 1, size(jobs)
         nstops = 0
         stop_at = 0
         do
            stop_at = stop_at + 1
            ncalls = 0
            beta = start
            delta = 0.0_dp
            open (newunit=lunrpt, status='scratch', action='readwrite')
            call odr(model, n, m, q, np, beta, y, x, delta=delta, &
                     job=jobs(j), iprint=0001, lunrpt=lunrpt, lunerr=0, info=info, &
                     rwork=rwork, iwork=iwork)
            if (ncalls < stop_at) exit
            call check_stop(ncalls == stop_at, 'calls after the stop', jobs(j), info)

            if (nstops == 0 .and. info /= 51000) then
               ! Stopped before the iterations start
               call check_stop(any(info == [52000, 53000, 54000]), 'info', jobs(j), info)
            else
               nstops = nstops + 1
               call check_stop(info == 51000, 'info', jobs(j), info)
               call check_stop(count_lines(lunrpt, 'Final summary') == 1, 'final summary', jobs(j), info)
               ! EPS is stored after DELTA
               eps = rwork(n*m + 1:n*m + n)
               call check_stop( &
                  all(abs((x(:, 1) + delta(:, 1) - beta(1))**2 &
                          + (x(:, 2) + delta(:, 2) - beta(2))**2 - beta(3)**2 - eps) <= tol), &
                  'beta, delta and eps', jobs(j), info)
               ! The predicted values are stored after X+DELTA
               call check_stop( &
                  all(abs(rwork(2*n*m + n + 1:2*n*m + 2*n) - eps) <= tol), &
                  'predicted values', jobs(j), info)
            end if
            close (lunrpt)
         end do

         call check_stop(info == 2, 'convergence', jobs(j), info)
         call check_stop(count_lines(lunrpt, 'Final summary') == 1, 'final summary', jobs(j), info)
         call check_stop(nstops > 0, 'coverage', jobs(j), info)
         close (lunrpt)
      end do

      ! Errors in the input must be reported without calling the model
      stop_at = 0
      ncalls = 0
      beta = start
      lower = start + 0.1_dp
      call odr(model, n, m, q, np, beta, y, x, job=01, iprint=0, info=info, lower=lower)
      call check_stop(info == 90100 .and. ncalls == 0, 'input error', 01, info)

      ! Numerical errors, caused by rejecting all steps. The error code must be kept, without
      ! adding the details twice. The trust region gets very small, but nothing must overflow.
      stop_at = 0
      do i = 1, 2
         deficient = i == 2
         reject_from = 20
         reject_to = huge(1)
         ncalls = 0
         beta = start
         call ieee_set_flag(ieee_overflow, .false.)
         call odr(model, n, m, q, np, beta, y, x, job=31, iprint=0, info=info)
         call ieee_get_flag(ieee_overflow, overflow)
         call check_stop(info == merge(60110, 60100, deficient), 'numerical error', 31, info)
         call check_stop(.not. overflow, 'overflow', 31, info)
      end do
      deficient = .false.

      ! The standard deviations after such an error are nearly the same with a new Jacobian (1) and with
      ! the last one (2)
      do i = 1, 2
         ncalls = 0
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=31 + 100*(i - 1), iprint=0, info=info, &
                  rwork=rwork, iwork=iwork)
         call check_stop(info == 60100, 'standard deviations, info', 31 + 100*(i - 1), info)
         idx = rwork_locations(n, m, q, np, 1, 1, .true.)
         sd(:, i) = rwork(idx(pos_sd):idx(pos_sd) + np - 1)
      end do
      call check_stop(all(abs(sd(:, 1) - sd(:, 2)) <= 5.0e-3_dp*sd(:, 2)), 'standard deviations', 31, info)

      ! The computations may recover from a numerical error with the next penalty value
      reject_to = reject_from + 110
      ncalls = 0
      beta = start
      call odr(model, n, m, q, np, beta, y, x, job=31, iprint=0, info=info)
      call check_stop(info == 2 .and. ncalls > reject_to, 'recovery', 31, info)
      reject_from = huge(1)
      reject_to = huge(1)

   end subroutine test_implicit

   subroutine check_stop(passed, label, job, info)
   !! Like `check`, but also report the circumstances of the failure.

      logical, intent(in) :: passed
      character(len=*), intent(in) :: label
      integer, intent(in) :: job, info

      if (.not. passed) write (*, *) 'job: ', job, ', stop at: ', stop_at, ', calls: ', ncalls
      call check(passed, label, info)

   end subroutine check_stop

end program test_abnormal_stop
