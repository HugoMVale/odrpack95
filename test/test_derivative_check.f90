module test_derivative_check_m

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none

   ! Number of calls made to the model, and call at which the model asks to stop
   integer :: ncalls = 0, stop_at = 0
   ! Number of evaluations of the function and of the derivatives
   integer :: nfcn = 0, njac = 0
   ! Shape of the scalar function
   integer :: shape_id = 0
   ! Errors added to the derivatives of the second response with respect to BETA(2) and X(:, 2)
   real(dp) :: error_b = 0.0_dp, error_x = 0.0_dp

contains

   pure real(dp) function g(id, t)
   !! Scalar functions used to trigger the different outcomes of the check at `t = 1`.

      integer, intent(in) :: id
      real(dp), intent(in) :: t

      select case (id)
      case (1); g = 1.0_dp
      case (2); g = 2*t
      case (3); g = abs(t - 1.0_dp)
      case (4); g = 1.0_dp + min(t - 1.0_dp, 0.0_dp)
      case (5); g = 1.0_dp + (t - 1.0_dp) + 100*(t - 1.0_dp)**2
      case (6); g = 1.0e6_dp + 2*t
      case default; g = 0.0_dp
      end select

   end function g

   subroutine fcn_scalar( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f = g(beta*x), for a single observation. Call `stop_at` asks to stop.

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      ncalls = ncalls + 1
      if (ncalls == stop_at) then
         istop = 1
         return
      end if
      f(1, 1) = g(shape_id, beta(1)*xplusd(1, 1))

   end subroutine fcn_scalar

   subroutine fcn( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f1 = beta1*exp(x1) + beta2*x2, f2 = beta1*x1 + beta2*(1 + x2)**2

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      ncalls = ncalls + 1
      if (ncalls == stop_at) then
         istop = 1
         return
      end if

      if (mod(ideval, 10) /= 0) then
         nfcn = nfcn + 1
         f(:, 1) = beta(1)*exp(xplusd(:, 1)) + beta(2)*xplusd(:, 2)
         f(:, 2) = beta(1)*xplusd(:, 1) + beta(2)*(1.0_dp + xplusd(:, 2))**2
      end if
      if (mod(ideval/10, 10) /= 0) then
         njac = njac + 1
         fjacb(:, 1, 1) = exp(xplusd(:, 1))
         fjacb(:, 2, 1) = xplusd(:, 2)
         fjacb(:, 1, 2) = xplusd(:, 1)
         fjacb(:, 2, 2) = (1.0_dp + xplusd(:, 2))**2 + error_b
      end if
      if (mod(ideval/100, 10) /= 0) then
         fjacd(:, 1, 1) = beta(1)*exp(xplusd(:, 1))
         fjacd(:, 2, 1) = beta(2)
         fjacd(:, 1, 2) = beta(1)
         fjacd(:, 2, 2) = 2*beta(2)*(1.0_dp + xplusd(:, 2)) + error_x
      end if

   end subroutine fcn

   subroutine fcn_plane( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f = beta*(x1 + 2*x2 + 3*x3), with fewer parameters than columns of X

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      f(:, 1) = beta(1)*(xplusd(:, 1) + 2*xplusd(:, 2) + 3*xplusd(:, 3))
      fjacb(:, 1, 1) = xplusd(:, 1) + 2*xplusd(:, 2) + 3*xplusd(:, 3)
      fjacd(:, 1, 1) = beta(1)
      fjacd(:, 2, 1) = 2*beta(1)
      fjacd(:, 3, 1) = 3*beta(1) + error_x

   end subroutine fcn_plane

end module test_derivative_check_m

program test_derivative_check
   !! Check the detection of errors in user-supplied derivatives.

   use iso_fortran_env, only: dp => real64
   use odrpack, only: odr, odrpack_model, workspace_dimensions
   use test_derivative_check_m, only: fcn, fcn_plane, fcn_scalar, g, ncalls, stop_at, shape_id, nfcn, njac, &
                                      error_b, error_x
   implicit none

   integer, parameter :: n = 8, m = 2, q = 2, np = 2
   real(dp), parameter :: truth(np) = [1.5_dp, -0.8_dp], start(np) = [1.2_dp, -0.5_dp]
   type(odrpack_model) :: model
   real(dp) :: x(n, m), y(n, q)

   call test_outcomes()
   call test_interrupted()
   call test_odr()
   call test_bounds()
   call test_narrow_bounds()
   call test_more_columns()
   call test_fixed_x()
   call test_counts()
   call test_odr_interrupted()

contains

   subroutine test_outcomes()
   !! Outcomes of the check of a single derivative, with respect to BETA and to X.

      integer, parameter :: full = 111

      ! Derivatives agree; both are zero
      call outcome(2, 2.0_dp, 1.0e-12_dp, full, 0)
      call outcome(1, 0.0_dp, 1.0e-12_dp, full, 1)
      call check(ncalls == 1, 'single evaluation if the derivatives agree')
      ! The smallest step would disagree, because of the limited precision of the function
      call outcome(6, 2.0_dp, 1.0e-18_dp, 1, 0)
      call outcome(6, 2.0_dp, 1.0e-18_dp, full, 0)
      ! One of the two is zero: both are close to zero, not close, or the central difference agrees
      call outcome(1, 1.0e-9_dp, 1.0e-12_dp, full, 2)
      call outcome(2, 0.0_dp, 1.0e-12_dp, full, 3)
      call outcome(3, 0.0_dp, 1.0e-12_dp, full, 1)
      call outcome(4, 0.5_dp, 1.0e-12_dp, full, 0)
      ! Correct derivative of a function with high curvature
      call outcome(5, 1.0_dp, 1.0e-6_dp, full, 0)
      ! Errors that the limited precision of the function could explain
      call outcome(6, 1.0_dp, 1.0e-8_dp, full, 5)
      ! Wrong by a small and by a large amount
      call outcome(2, 2.06_dp, 1.0e-12_dp, full, 6)
      call outcome(2, 3.0_dp, 1.0e-12_dp, full, 7)
      ! The bounds on BETA leave no room for a closer look
      call outcome(2, 0.0_dp, 1.0e-12_dp, 1, 8)
      call outcome(2, 3.0_dp, 1.0e-12_dp, 1, 8)

   end subroutine test_outcomes

   subroutine outcome(id, d, eta, interval, expected)
   !! Check one outcome. The derivative of `g` is the same for BETA and X, as both are 1. The
   !! summary flag keeps the worst result so far: 0 (correct), 1 (questionable) or 2 (wrong).

      integer, intent(in) :: id, interval, expected
      real(dp), intent(in) :: d, eta
      integer :: i, istop, k, msg, summary, nfev, flag

      stop_at = 0
      flag = 0
      if (expected >= 1) flag = 1
      if (expected >= 7) flag = 2
      do i = 1, 2
         ! The bounds do not matter for X
         if (i == 2 .and. interval < 100) exit
         do k = 0, 2
            summary = k
            call check_value(id, d, eta, i == 1, interval, msg, summary, istop, nfev)
            if (msg /= expected) write (*, *) 'shape, wrt, msg:', id, i, msg
            call check(istop == 0 .and. nfev == ncalls, 'number of evaluations')
            call check(msg == expected, 'outcome')
            call check(summary == max(k, flag), 'outcome, summary')
         end do
      end do

   end subroutine outcome

   subroutine check_value(id, d, eta, wrt_beta, interval, msg, summary, istop, nfev)
   !! Call `check_jac_value` for a scalar function.

      use odrpack_core, only: check_jac_value
      integer, intent(in) :: id, interval
      real(dp), intent(in) :: d, eta
      logical, intent(in) :: wrt_beta
      integer, intent(inout) :: summary
      integer, intent(out) :: msg, istop, nfev
      real(dp), parameter :: h0 = 5.0e-3_dp, tol = 1.0e-2_dp
      type(odrpack_model) :: scalar_model
      real(dp) :: beta(1), xplusd(1, 1), diffj, wrk1(1, 1, 1), wrk2(1, 1), wrk6(1, 1, 1)
      integer :: msgs(1, 1)

      scalar_model%fcn => fcn_scalar
      shape_id = id
      ncalls = 0
      beta = 1.0_dp
      xplusd = 1.0_dp
      msgs = -1
      nfev = 0
      istop = 0
      call check_jac_value(scalar_model, 1, 1, 1, 1, beta, xplusd, [1], reshape([1], [1, 1]), 1, &
                           eta, tol, 1, epsilon(1.0_dp), 1, 1, 1.0_dp, h0, h0, &
                           wrt_beta, g(id, 1.0_dp), d, diffj, summary, msgs, istop, nfev, &
                           wrk1, wrk2, wrk6, [interval])
      msg = msgs(1, 1)
      call check(abs(beta(1) - 1.0_dp) <= 0.0_dp .and. abs(xplusd(1, 1) - 1.0_dp) <= 0.0_dp, &
                 'point restored')

   end subroutine check_value

   subroutine test_interrupted()
   !! The check ends as soon as the model asks to stop, whatever the stage.

      real(dp), parameter :: d(2) = [3.0_dp, 0.0_dp]
      integer :: i, j, k, ntotal, msg, summary, istop, nfev

      summary = 0
      do k = 1, size(d)
         do j = 1, 2
            stop_at = 0
            call check_value(2, d(k), 1.0e-12_dp, j == 1, 111, msg, summary, istop, nfev)
            ntotal = ncalls
            do i = 1, ntotal
               stop_at = i
               call check_value(2, d(k), 1.0e-12_dp, j == 1, 111, msg, summary, istop, nfev)
               call check(istop == 1 .and. nfev == i - 1 .and. ncalls == i, 'interrupted check')
            end do
         end do
      end do
      stop_at = 0

   end subroutine test_interrupted

   subroutine set_data()
   !! Data without errors. The second column of X is zero in all rows.

      integer :: i

      model%fcn => fcn
      do i = 1, n
         x(i, 1) = 0.2_dp*i
         x(i, 2) = 0.0_dp
         y(i, 1) = truth(1)*exp(x(i, 1)) + truth(2)*x(i, 2)
         y(i, 2) = truth(1)*x(i, 1) + truth(2)*(1.0_dp + x(i, 2))**2
      end do
      error_b = 0.0_dp
      error_x = 0.0_dp
      stop_at = 0

   end subroutine set_data

   subroutine test_odr()
   !! Errors are reported for BETA and X separately, unless the parameter or column is fixed.

      real(dp) :: beta(np), scld(1, m)
      integer :: i, j, info, expected

      call set_data()
      scld = 1.0_dp

      do i = 0, 3
         error_b = merge(5.0_dp, 0.0_dp, btest(i, 0))
         error_x = merge(5.0_dp, 0.0_dp, btest(i, 1))
         expected = 40000
         if (btest(i, 0)) expected = expected + 1000
         if (btest(i, 1)) expected = expected + 100
         do j = 1, 2
            beta = start
            if (j == 1) then
               call odr(model, n, m, q, np, beta, y, x, job=20, iprint=0, info=info)
            else
               call odr(model, n, m, q, np, beta, y, x, job=20, scld=scld, iprint=0, info=info)
            end if
            if (i == 0) then
               call check(converged(info), 'correct derivatives')
               call check(all(abs(beta - truth) <= 1.0e-6_dp), 'solution')
            else
               call check(info == expected, 'wrong derivatives')
               call check(all(abs(beta - start) <= 0.0_dp), 'start unchanged')
            end if
         end do
      end do

      ! The wrong derivatives are those of the fixed parameter and column
      beta = [start(1), truth(2)]
      call odr(model, n, m, q, np, beta, y, x, job=20, ifixb=[1, 0], &
               ifixx=reshape([1, 0], [1, m]), iprint=0, info=info)
      call check(converged(info), 'wrong derivatives, fixed')
      call check(all(abs(beta - truth) <= 1.0e-6_dp), 'solution, fixed')

      ! For OLS, the derivatives with respect to X are not checked
      error_b = 0.0_dp
      beta = start
      call odr(model, n, m, q, np, beta, y, x, job=22, iprint=0, info=info)
      call check(converged(info) .and. all(abs(beta - truth) <= 1.0e-6_dp), 'OLS')

   end subroutine test_odr

   subroutine test_bounds()
   !! The check does not evaluate the model out of bounds, nor changes the starting point.

      real(dp) :: beta(np), lower(np), upper(np)
      integer :: i, info

      call set_data()
      do i = 1, 3
         ! Start at the lower bound, at the upper bound, and between narrow bounds
         lower = start - 1.0_dp
         upper = start + 1.0_dp
         if (i == 1) lower = start
         if (i == 2) upper = start
         if (i == 3) then
            lower = start - 1.0e-6_dp
            upper = start + 1.0e-6_dp
         end if
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=20, maxit=0, lower=lower, upper=upper, &
                  iprint=0, info=info)
         call check(mod(info, 1000) == 4, 'bounds, info')
         call check(all(abs(beta - start) <= 0.0_dp), 'bounds, start')
      end do

   end subroutine test_bounds

   subroutine test_narrow_bounds()
   !! The derivatives with respect to a parameter with narrow bounds are not checked (9), for
   !! any response, which is reported as questionable. The results for the other parameter are
   !! not affected.

      use odrpack_core, only: loc_iwork
      real(dp), parameter :: width = 1.0e-6_dp
      real(dp) :: beta(np), lower(np), upper(np)
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      integer :: j, k, info, lrwork, liwork, idx(23), expected(q, np)

      call set_data()
      call workspace_dimensions(n, m, q, np, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      call loc_iwork(m, q, np, &
                     idx(1), idx(2), idx(3), idx(4), idx(5), idx(6), idx(7), idx(8), idx(9), &
                     idx(10), idx(11), idx(12), idx(13), idx(14), idx(15), idx(16), idx(17), &
                     idx(18), idx(19), idx(20), idx(21), idx(22), idx(23))
      do k = 1, np
         lower = start - 1.0_dp
         upper = start + 1.0_dp
         lower(k) = start(k) - width/2
         upper(k) = start(k) + width/2
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=20, ndigit=12, maxit=0, lower=lower, upper=upper, &
                  iprint=0, info=info, rwork=rwork, iwork=iwork)
         call check(info == 1004 .and. iwork(idx(1)) == 1, 'narrow bounds, info')

         ! As X(:, 2) is zero, the derivative of the first response with respect to BETA(2) is zero
         expected = reshape([0, 0, 1, 0], [q, np])
         expected(:, k) = 9
         do j = 1, np
            call check(all(iwork(idx(1) + 1 + (j - 1)*q:idx(1) + j*q) == expected(:, j)), &
                       'narrow bounds, results')
         end do

         ! An error in the derivative with respect to BETA(2) is only found if it can be checked
         error_b = 5.0_dp
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=20, ndigit=12, maxit=0, lower=lower, upper=upper, &
                  iprint=0, info=info)
         call check(info == merge(41000, 1004, k == 1), 'narrow bounds, wrong derivative')
         error_b = 0.0_dp
      end do

   end subroutine test_narrow_bounds

   subroutine test_more_columns()
   !! The columns of X are checked even if there are more of them than parameters. The bounds on BETA
   !! do not limit these checks. An error is either a wrong or a zero derivative.

      integer, parameter :: mp = 3
      real(dp), parameter :: errors(3) = [0.0_dp, 5.0_dp, -3.0_dp]
      type(odrpack_model) :: plane
      real(dp) :: beta(1), xp(n, mp), yp(n, 1)
      integer :: i, info

      plane%fcn => fcn_plane
      do i = 1, n
         xp(i, :) = [1.0_dp*i, 2.0_dp + cos(1.0_dp*i), 2.0_dp + sin(2.0_dp*i)]
      end do
      ! The starting point is not the solution, as it depends on rounding errors if that is detected
      yp(:, 1) = xp(:, 1) + 2*xp(:, 2) + 3*xp(:, 3) + 0.1_dp
      do i = 1, size(errors)
         error_x = errors(i)
         beta = 1.0_dp
         call odr(plane, n, mp, 1, 1, beta, yp, xp, job=20, maxit=0, iprint=0, info=info)
         select case (i)
         case (1)
            call check(info == 4, 'more columns, correct derivatives')
         case (2)
            call check(info == 40100, 'more columns, wrong derivative')
         case (3)
            call check(info == 1004, 'more columns, zero derivative')
         end select
      end do
      error_x = 0.0_dp

   end subroutine test_more_columns

   subroutine test_fixed_x()
   !! The derivative with respect to an element of X is not checked if that element is fixed, so it may
   !! be zero. Fixed elements in other rows than the one checked (the first one) do not matter.

      use odrpack_core, only: loc_iwork
      integer, parameter :: mp = 3
      type(odrpack_model) :: plane
      real(dp) :: beta(1), xp(n, mp), yp(n, 1)
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      integer :: i, info, lrwork, liwork, idx(23), ifixx(n, mp)

      plane%fcn => fcn_plane
      do i = 1, n
         xp(i, :) = [1.0_dp*i, 2.0_dp + cos(1.0_dp*i), 2.0_dp + sin(2.0_dp*i)]
      end do
      yp(:, 1) = xp(:, 1) + 2*xp(:, 2) + 3*xp(:, 3) + 0.1_dp
      call workspace_dimensions(n, mp, 1, 1, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      call loc_iwork(mp, 1, 1, &
                     idx(1), idx(2), idx(3), idx(4), idx(5), idx(6), idx(7), idx(8), idx(9), &
                     idx(10), idx(11), idx(12), idx(13), idx(14), idx(15), idx(16), idx(17), &
                     idx(18), idx(19), idx(20), idx(21), idx(22), idx(23))
      error_x = -3.0_dp
      do i = 1, 2
         ifixx = 1
         ifixx(i, mp) = 0
         beta = 1.0_dp
         call odr(plane, n, mp, 1, 1, beta, yp, xp, ifixx=ifixx, job=20, maxit=0, iprint=0, info=info, &
                  rwork=rwork, iwork=iwork)
         call check(info == merge(4, 1004, i == 1), 'fixed x, info')
         call check(all(iwork(idx(2) + 1:idx(2) + mp) == [0, 0, merge(-1, 3, i == 1)]), &
                    'fixed x, results')
      end do
      error_x = 0.0_dp

   end subroutine test_fixed_x

   subroutine test_counts()
   !! The reported numbers of function and Jacobian evaluations are correct. If the starting point is
   !! close to a bound, the check needs an additional function evaluation.

      use odrpack_core, only: loc_iwork
      real(dp) :: beta(np), lower(np)
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      integer :: i, info, lrwork, liwork, idx(23)

      call set_data()
      call workspace_dimensions(n, m, q, np, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      call loc_iwork(m, q, np, &
                     idx(1), idx(2), idx(3), idx(4), idx(5), idx(6), idx(7), idx(8), idx(9), &
                     idx(10), idx(11), idx(12), idx(13), idx(14), idx(15), idx(16), idx(17), &
                     idx(18), idx(19), idx(20), idx(21), idx(22), idx(23))
      do i = 1, 2
         lower = start
         if (i == 1) lower = start - 10.0_dp
         beta = start
         nfcn = 0
         njac = 0
         call odr(model, n, m, q, np, beta, y, x, job=20, lower=lower, iprint=0, info=info, &
                  rwork=rwork, iwork=iwork)
         call check(info < 10000, 'counts, info')
         call check(iwork(idx(17)) == nfcn, 'counts, function')
         call check(iwork(idx(18)) == njac, 'counts, Jacobian')
      end do

   end subroutine test_counts

   subroutine test_odr_interrupted()
   !! A stop requested before the iterations start is reported, whatever the stage.

      real(dp) :: beta(np)
      integer :: info, k, last
      logical :: found(2:4)

      call set_data()
      found = .false.
      last = 2
      k = 0
      do
         k = k + 1
         stop_at = k
         ncalls = 0
         beta = start
         ! The starting point is at a bound, so the check needs an extra evaluation
         call odr(model, n, m, q, np, beta, y, x, job=20, maxit=0, lower=start, iprint=0, info=info)
         ! 52000: first evaluation, 53000: precision of the model, 54000: derivative check
         if (info < 52000 .or. info > 54000) exit
         call check(mod(info, 1000) == 0 .and. info/1000 - 50 >= last, 'interrupted, order')
         last = info/1000 - 50
         found(last) = .true.
         call check(ncalls == k .and. all(abs(beta - start) <= 1.0e-12_dp), 'interrupted, start')
      end do
      call check(all(found), 'interrupted, all stages')

      ! With wrong derivatives, the check needs more evaluations
      error_b = 5.0_dp
      error_x = 5.0_dp
      k = 0
      do
         k = k + 1
         stop_at = k
         ncalls = 0
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=20, maxit=0, lower=start, iprint=0, info=info)
         if (ncalls < k) exit
         call check(info == 52000 .or. info == 53000 .or. info == 54000, 'interrupted, wrong derivatives')
         call check(ncalls == k, 'interrupted, wrong derivatives, calls')
      end do
      call check(info == 41100, 'wrong derivatives, not interrupted')
      error_b = 0.0_dp
      error_x = 0.0_dp
      stop_at = 0

   end subroutine test_odr_interrupted

   pure logical function converged(info)
   !! Whether the fit converged. As X(:, 2) is zero, one derivative is zero too, which is reported
   !! as questionable (+1000) if it is checked.

      integer, intent(in) :: info

      converged = mod(info, 1000) >= 1 .and. mod(info, 1000) <= 3 .and. info/1000 <= 1

   end function converged

   subroutine check(passed, label)
   !! Report a failed check and stop.

      logical, intent(in) :: passed
      character(len=*), intent(in) :: label

      if (.not. passed) then
         write (*, *) 'failed: ', label
         error stop 'Derivative check test failed'
      end if

   end subroutine check

end program test_derivative_check
