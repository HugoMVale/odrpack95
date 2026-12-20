module test_options_m

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none

   ! Whether the derivatives with respect to X are (wrongly) returned when not requested
   logical :: always_fjacd = .false.
   ! Only values of BETA accepted by `fcn_rejected`
   real(dp), parameter :: start_rejected(2) = [1.5_dp, 0.3_dp]

contains

   subroutine fcn( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f1 = beta1*exp(beta2*x1), f2 = beta1*x1 + beta2*x2

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (mod(ideval, 10) /= 0) then
         f(:, 1) = beta(1)*exp(beta(2)*xplusd(:, 1))
         f(:, 2) = beta(1)*xplusd(:, 1) + beta(2)*xplusd(:, 2)
      end if
      if (mod(ideval/10, 10) /= 0) then
         fjacb(:, 1, 1) = exp(beta(2)*xplusd(:, 1))
         fjacb(:, 2, 1) = beta(1)*xplusd(:, 1)*exp(beta(2)*xplusd(:, 1))
         fjacb(:, 1, 2) = xplusd(:, 1)
         fjacb(:, 2, 2) = xplusd(:, 2)
      end if
      if (mod(ideval/100, 10) /= 0 .or. (always_fjacd .and. ideval == 10)) then
         fjacd(:, 1, 1) = beta(1)*beta(2)*exp(beta(2)*xplusd(:, 1))
         fjacd(:, 2, 1) = 0.0_dp
         fjacd(:, 1, 2) = beta(1)
         fjacd(:, 2, 2) = beta(2)
      end if

   end subroutine fcn

   subroutine fcn_line( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f = beta*x

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (mod(ideval, 10) /= 0) f(:, 1) = beta(1)*xplusd(:, 1)
      if (mod(ideval/10, 10) /= 0) fjacb(:, 1, 1) = xplusd(:, 1)
      if (mod(ideval/100, 10) /= 0) then
         fjacd = 0.0_dp
         fjacd(:, 1, 1) = beta(1)
      end if

   end subroutine fcn_line

   subroutine fcn_rejected( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f = (beta1 + beta2)*x, which is rank deficient. All values of beta but `start_rejected` are
   !! rejected.

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (any(abs(beta - start_rejected) > 0.0_dp)) then
         istop = 1
         return
      end if
      if (mod(ideval, 10) /= 0) f(:, 1) = (beta(1) + beta(2))*xplusd(:, 1)
      if (mod(ideval/10, 10) /= 0) then
         fjacb(:, 1, 1) = xplusd(:, 1)
         fjacb(:, 2, 1) = xplusd(:, 1)
      end if

   end subroutine fcn_rejected

   subroutine fcn_waves( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! Any number of responses: f_l = beta*cos(l*x)

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data
      integer :: l

      istop = 0
      if (mod(ideval, 10) /= 0) then
         do l = 1, q
            f(:, l) = beta(1)*cos(l*xplusd(:, 1))
         end do
      end if

   end subroutine fcn_waves

   subroutine fcn_circle( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! Implicit model: circle with centre (beta(1), beta(2)) and radius beta(3).

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (mod(ideval, 10) /= 0) then
         f(:, 1) = (xplusd(:, 1) - beta(1))**2 + (xplusd(:, 2) - beta(2))**2 - beta(3)**2
      end if

   end subroutine fcn_circle

   subroutine fcn_helix( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! Implicit model with two responses: elliptical helix with semi-axes beta(1) and beta(2).

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (mod(ideval, 10) /= 0) then
         f(:, 1) = xplusd(:, 1) - beta(1)*cos(xplusd(:, 3))
         f(:, 2) = xplusd(:, 2) - beta(2)*sin(xplusd(:, 3))
      end if

   end subroutine fcn_helix

end module test_options_m

program test_options
   !! Check the options of `odr` that are not exercised by the reference problems.

   use iso_fortran_env, only: dp => real64
   use odrpack, only: odr, odrpack_model, workspace_dimensions
   use test_options_m, only: fcn, fcn_line, fcn_rejected, fcn_waves, fcn_circle, fcn_helix, &
                             always_fjacd, start_rejected
   use test_utils, only: check, converged, count_lines, has_line, iwork_locations, rwork_locations, &
                         pos_idf, pos_ifix2, pos_sd
   implicit none

   integer, parameter :: n = 10, m = 2, q = 2, np = 2
   real(dp), parameter :: truth(np) = [2.0_dp, 0.6_dp], start(np) = [1.5_dp, 0.3_dp]
   type(odrpack_model) :: model
   real(dp) :: x(n, m), y(n, q), yexact(n, q), fjacb(n, np, q), fjacd(n, m, q)
   integer :: i, istop, lun

   model%fcn => fcn
   do i = 1, n
      x(i, 1) = 0.2_dp*i
      x(i, 2) = 1.0_dp + cos(2.0_dp*i)
   end do
   ! Use the model itself, so that the residuals are exactly zero
   call model%fcn(n, m, q, np, 1, truth, x, [1, 1], reshape([1, 1], [1, m]), 1, &
                  yexact, fjacb, fjacd, istop, model%data)
   do i = 1, n
      y(i, 1) = yexact(i, 1) + 0.05_dp*sin(7.0_dp*i)
      y(i, 2) = yexact(i, 2) + 0.05_dp*cos(5.0_dp*i)
   end do
   open (newunit=lun, status='scratch')

   call test_covariance()
   call test_degrees_of_freedom()
   call test_zero_weights()
   call test_no_iterations()
   call test_rejected_steps()
   call test_restart()
   call test_implicit()
   call test_implicit_responses()
   call test_default_scales()
   call test_unused_scales()
   call test_weights()
   call test_many_responses()
   call test_negative_ifixb()
   call test_fixed_x()
   call test_start_at_zero()
   call test_start_at_bounds()
   call test_equal_bounds()
   call test_fixed_at_bounds()
   call test_bounds_width()
   call test_steps_out_of_bounds()
   call test_steps_rounded_at_bounds()
   call test_unrequested_fjacd()
   call test_input_errors()
   call test_large_problem()
   call test_error_messages()
   call test_shape_errors()
   call test_print_levels()
   call test_report_one_observation()
   call test_report_large_numbers()
   call test_report_many_rows()
   call test_report_no_change()
   call test_report_no_freedom()
   call test_report_many_columns()
   call test_report_narrow_bounds()

   close (lun)

contains

   subroutine test_covariance()
   !! Reusing the last Jacobian gives nearly the same standard deviations; they can also be skipped.

      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: beta(np), sd(np, 3)
      integer :: k, info, lrwork, liwork, idx(52)

      call workspace_dimensions(n, m, q, np, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      idx = rwork_locations(n, m, q, np, 1, 1, .true.)
      do k = 1, 3
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=100*(k - 1), iprint=0, info=info, &
                  rwork=rwork, iwork=iwork)
         call check(converged(info), 'covariance, info')
         sd(:, k) = rwork(idx(pos_sd):idx(pos_sd) + np - 1)
      end do
      call check(all(sd(:, 1) > 0.0_dp), 'covariance, recomputed')
      call check(all(abs(sd(:, 2) - sd(:, 1)) <= 1.0e-3_dp*sd(:, 1)), 'covariance, last Jacobian')
      call check(all(abs(sd(:, 3)) <= 0.0_dp), 'covariance, skipped')

   end subroutine test_covariance

   subroutine test_degrees_of_freedom()
   !! An observation that only depends on DELTA counts as a degree of freedom.

      type(odrpack_model) :: line
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: beta(1), xl(5, 1), yl(5, 1)
      integer :: info, lrwork, liwork, idx(23)

      line%fcn => fcn_line
      xl(:, 1) = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
      yl(:, 1) = 2*xl(:, 1) + [0.0_dp, 0.1_dp, -0.1_dp, 0.05_dp, -0.02_dp]
      call workspace_dimensions(5, 1, 1, 1, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      beta = 1.0_dp
      call odr(line, 5, 1, 1, 1, beta, yl, xl, job=30, iprint=0, info=info, rwork=rwork, iwork=iwork)
      idx = iwork_locations(1, 1, 1)
      call check(converged(info), 'degrees of freedom, info')
      call check(iwork(idx(pos_idf)) == 4, 'degrees of freedom')

   end subroutine test_degrees_of_freedom

   subroutine test_zero_weights()
   !! Observations with zero weight are no degrees of freedom, also if parameters are fixed.

      integer, parameter :: jobs(4) = [0, 2, 30, 32]
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: beta(np), we(n, 1, q)
      integer :: j, k, info, lrwork, liwork, idx(23), ifixb(np)

      we = 1.0_dp
      we(n - 1:n, :, :) = 0.0_dp
      idx = iwork_locations(m, q, np)
      do j = 1, size(jobs)
         call workspace_dimensions(n, m, q, np, mod(jobs(j), 10) == 0, lrwork, liwork)
         allocate (rwork(lrwork), iwork(liwork))
         do k = 1, np
            ifixb = 1
            ifixb(k) = 0
            beta = start
            beta(k) = truth(k)
            call odr(model, n, m, q, np, beta, y, x, we=we, ifixb=ifixb, job=jobs(j), iprint=0, &
                     info=info, rwork=rwork, iwork=iwork)
            call check(converged(info), 'zero weights, info')
            call check(iwork(idx(pos_idf)) == n - 3, 'zero weights, degrees of freedom')
         end do
         deallocate (rwork, iwork)
      end do

   end subroutine test_zero_weights

   subroutine test_no_iterations()
   !! The starting point is returned if it is exact or if no iterations are allowed.

      real(dp) :: beta(np), delta(n, m)
      integer :: k, info

      do k = 0, 2
         ! With the covariance matrix from a new Jacobian, from the last one, and without it
         beta = start
         delta = 0.0_dp
         call odr(model, n, m, q, np, beta, y, x, delta=delta, job=100*k, maxit=0, iprint=0, info=info)
         call check(info == 4, 'no iterations, info')
         call check(all(abs(beta - start) <= 0.0_dp) .and. all(abs(delta) <= 0.0_dp), 'no iterations')

         beta = truth
         call odr(model, n, m, q, np, beta, yexact, x, delta=delta, job=100*k, iprint=0, info=info)
         call check(info == 1, 'exact start, info')
         call check(all(abs(beta - truth) <= 0.0_dp) .and. all(abs(delta) <= 0.0_dp), 'exact start')
      end do

   end subroutine test_no_iterations

   subroutine test_rejected_steps()
   !! If the model rejected the last step, `info` still tells that the problem is not full rank.

      type(odrpack_model) :: rejected
      real(dp) :: beta(np)
      integer :: info

      rejected%fcn => fcn_rejected
      beta = start_rejected
      call odr(rejected, n, 1, 1, np, beta, y(:, 1:1), x(:, 1:1), job=32, ndigit=14, iprint=0, &
               info=info)
      call check(info == 112, 'rejected steps, info')
      call check(all(abs(beta - start_rejected) <= 0.0_dp), 'rejected steps')

   end subroutine test_rejected_steps

   subroutine test_restart()
   !! A fit continued with the default options reaches the solution of an uninterrupted one.

      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: beta(np), ref(np), delta(n, m), beta1(np), delta1(n, m)
      integer :: k, info, lrwork, liwork, idx(23)

      ref = start
      call odr(model, n, m, q, np, ref, y, x, iprint=0, info=info)
      call check(converged(info), 'restart, reference')

      call workspace_dimensions(n, m, q, np, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      beta = start
      delta = 0.0_dp
      call odr(model, n, m, q, np, beta, y, x, delta=delta, job=0, maxit=1, iprint=0, info=info, &
               rwork=rwork, iwork=iwork)
      call check(info == 4, 'restart, first call')
      call odr(model, n, m, q, np, beta, y, x, delta=delta, job=10000, lunrpt=lun, lunerr=lun, &
               info=info, rwork=rwork, iwork=iwork)
      call check(converged(info), 'restart, second call')
      call check(all(abs(beta - ref) <= 1.0e-6_dp), 'restart, solution')

      ! New tolerances are taken into account. The fit has converged, so this takes few iterations
      call odr(model, n, m, q, np, beta, y, x, delta=delta, job=10000, partol=1.0e-4_dp, &
               sstol=1.0e-4_dp, iprint=0, info=info, rwork=rwork, iwork=iwork)
      call check(converged(info), 'restart, tolerances')
      call check(all(abs(beta - ref) <= 1.0e-6_dp), 'restart, tolerances, solution')

      ! Values of JOB with more than five digits are a restart as well
      call odr(model, n, m, q, np, beta, y, x, delta=delta, job=100000, iprint=0, info=info, &
               rwork=rwork, iwork=iwork)
      call check(converged(info), 'restart, six digits')
      call check(all(abs(beta - ref) <= 1.0e-6_dp), 'restart, six digits, solution')

      ! Without further iterations, the result is the same as for a new fit, and nothing changes
      beta = start
      delta = 0.0_dp
      call odr(model, n, m, q, np, beta, y, x, delta=delta, job=0, maxit=1, iprint=0, info=info, &
               rwork=rwork, iwork=iwork)
      call check(info == 4, 'restart without iterations, first call')
      beta1 = beta
      delta1 = delta
      idx = iwork_locations(m, q, np)
      do k = 0, 2
         ! With the covariance matrix from a new Jacobian, from the last one, and without it
         call odr(model, n, m, q, np, beta, y, x, delta=delta, job=10000 + 100*k, maxit=0, iprint=0, &
                  info=info, rwork=rwork, iwork=iwork)
         call check(info == 4, 'restart without iterations, info')
         call check(all(abs(beta - beta1) <= 0.0_dp) .and. all(abs(delta - delta1) <= 0.0_dp), &
                    'restart without iterations, solution')
         call check(all(iwork(idx(pos_ifix2):idx(pos_ifix2) + np - 1) == 1), 'restart without iterations, estimated')
      end do

   end subroutine test_restart

   subroutine test_implicit()
   !! The initial penalty does not affect the solution; few iterations are reported as such.

      integer, parameter :: nc = 20, npc = 3
      type(odrpack_model) :: circle
      real(dp) :: xc(nc, m), yc(nc, 1), beta(npc), ref(npc), we(1, 1, 1), t
      real(dp), parameter :: startc(npc) = [0.4_dp, -0.4_dp, 1.6_dp]
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: restarted(npc, 2)
      integer :: k, info, lrwork, liwork, idx(23)

      circle%fcn => fcn_circle
      do k = 1, nc
         t = 0.3_dp*k
         xc(k, 1) = 0.5_dp + 2*cos(t) + 0.02_dp*sin(5.0_dp*k)
         xc(k, 2) = -0.3_dp + 2*sin(t) + 0.02_dp*cos(3.0_dp*k)
      end do
      yc = 0.0_dp

      ! Default print options
      ref = startc
      call odr(circle, nc, m, 1, npc, ref, yc, xc, job=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 2, 'implicit, info')
      call check(all(abs(ref - [0.5_dp, -0.3_dp, 2.0_dp]) <= 0.05_dp), 'implicit, solution')

      we = 100.0_dp
      beta = startc
      call odr(circle, nc, m, 1, npc, beta, yc, xc, we=we, job=1, partol=1.0e-5_dp, &
               iprint=0, info=info)
      call check(info == 2, 'implicit, penalty, info')
      call check(all(abs(beta - ref) <= 1.0e-4_dp), 'implicit, penalty, solution')
      call check(abs(we(1, 1, 1) - 100.0_dp) <= 0.0_dp, 'implicit, penalty unchanged')

      beta = startc
      call odr(circle, nc, m, 1, npc, beta, yc, xc, job=1, maxit=1, iprint=0, info=info)
      call check(info == 4, 'implicit, iteration limit')

      ! Unlike for explicit models, zero stands for the default value
      beta = startc
      call odr(circle, nc, m, 1, npc, beta, yc, xc, job=1, maxit=0, iprint=0, info=info)
      call check(info == 2 .and. all(abs(beta - ref) <= 0.0_dp), 'implicit, default iteration limit')

      ! Values of JOB with more than five digits are a restart as well
      call workspace_dimensions(nc, m, 1, npc, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      do k = 1, 2
         beta = startc
         call odr(circle, nc, m, 1, npc, beta, yc, xc, job=1, maxit=2, iprint=0, info=info, &
                  rwork=rwork, iwork=iwork)
         call check(info == 4, 'implicit, before restart')
         call odr(circle, nc, m, 1, npc, beta, yc, xc, job=10**(3 + k) + 1, iprint=0, info=info, &
                  rwork=rwork, iwork=iwork)
         call check(info == 2, 'implicit, restart')
         restarted(:, k) = beta
      end do
      call check(all(abs(restarted(:, 1) - ref) <= 1.0e-4_dp), 'implicit, restart, solution')
      call check(all(abs(restarted(:, 2) - restarted(:, 1)) <= 0.0_dp), 'implicit, restart, six digits')

      ! All parameters are marked as estimated, with and without covariance matrix
      idx = iwork_locations(m, 1, npc)
      do k = 0, 2
         beta = startc
         call odr(circle, nc, m, 1, npc, beta, yc, xc, job=100*k + 1, iprint=0, info=info, &
                  rwork=rwork, iwork=iwork)
         call check(info == 2, 'implicit, covariance')
         call check(all(iwork(idx(pos_ifix2):idx(pos_ifix2) + npc - 1) == 1), 'implicit, estimated')
      end do

   end subroutine test_implicit

   subroutine test_implicit_responses()
   !! Implicit model with more than one response, for which the penalty is still a single value.

      integer, parameter :: nh = 15, mh = 3, qh = 2, nph = 2
      real(dp), parameter :: truthh(nph) = [2.0_dp, 1.0_dp]
      type(odrpack_model) :: helix
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: xh(nh, mh), yh(nh, qh), beta(nph), ref(nph), delta(nh, mh), xd(nh, mh), t, &
                  wd(1, mh, mh)
      integer :: k, info, lrwork, liwork

      helix%fcn => fcn_helix
      do k = 1, nh
         t = 0.4_dp*k
         xh(k, 1) = truthh(1)*cos(t) + 0.02_dp*sin(5.0_dp*k)
         xh(k, 2) = truthh(2)*sin(t) + 0.02_dp*cos(3.0_dp*k)
         xh(k, 3) = t + 0.02_dp*sin(2.0_dp*k)
      end do
      yh = 0.0_dp
      call workspace_dimensions(nh, mh, qh, nph, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))

      ref = [1.5_dp, 1.3_dp]
      delta = 0.0_dp
      call odr(helix, nh, mh, qh, nph, ref, yh, xh, delta=delta, job=1, lunrpt=lun, lunerr=lun, &
               info=info)
      call check(info == 2, 'implicit, responses, info')
      call check(all(abs(ref - truthh) <= 0.05_dp), 'implicit, responses, solution')
      ! The corrected data fulfill both equations
      xd = xh + delta
      call check(all(abs(xd(:, 1) - ref(1)*cos(xd(:, 3))) <= 1.0e-3_dp) .and. &
                 all(abs(xd(:, 2) - ref(2)*sin(xd(:, 3))) <= 1.0e-3_dp), 'implicit, responses, equations')

      ! The default weights, as a full matrix. Its size differs from the number of responses
      wd = 0.0_dp
      do k = 1, mh
         wd(1, k, k) = 1.0_dp
      end do
      beta = [1.5_dp, 1.3_dp]
      call odr(helix, nh, mh, qh, nph, beta, yh, xh, wd=wd, job=1, iprint=0, info=info)
      call check(info == 2, 'implicit, responses, weights, info', info)
      call check(all(abs(beta - ref) <= 1.0e-6_dp), 'implicit, responses, weights, solution')

      ! Continue from an incomplete fit
      beta = [1.5_dp, 1.3_dp]
      call odr(helix, nh, mh, qh, nph, beta, yh, xh, job=1, maxit=2, iprint=0, info=info, &
               rwork=rwork, iwork=iwork)
      call check(info == 4, 'implicit, responses, before restart')
      call odr(helix, nh, mh, qh, nph, beta, yh, xh, job=10001, iprint=0, info=info, &
               rwork=rwork, iwork=iwork)
      call check(info == 2, 'implicit, responses, restart')
      call check(all(abs(beta - ref) <= 1.0e-4_dp), 'implicit, responses, restart, solution')

   end subroutine test_implicit_responses

   subroutine test_default_scales()
   !! If the first scale or step is not positive, the default values are used for all elements.

      real(dp), parameter :: first(2) = [0.0_dp, -1.0_dp]
      real(dp) :: beta(np), ref(np), unset(np)
      integer :: k, info

      ref = start
      call odr(model, n, m, q, np, ref, y, x, iprint=0, info=info)
      call check(converged(info), 'default scales, reference', info)
      do k = 1, size(first)
         unset = [first(k), -2.0_dp]
         beta = start
         call odr(model, n, m, q, np, beta, y, x, sclb=unset, stpb=unset, &
                  scld=reshape(unset, [1, m]), stpd=reshape(unset, [1, m]), iprint=0, info=info)
         call check(converged(info), 'default scales, info', info)
         call check(all(abs(beta - ref) <= 0.0_dp), 'default scales, solution')
      end do

   end subroutine test_default_scales

   subroutine test_unused_scales()
   !! Invalid scales and steps are ignored if they are not needed: those of DELTA for OLS, and all
   !! steps if the derivatives are supplied by the user.

      real(dp), parameter :: bad(2) = [1.0_dp, -1.0_dp]
      real(dp) :: beta(np), ref(np), bad_d(1, m)
      integer :: info, info_ref

      bad_d = reshape(bad, [1, m])

      ref = start
      call odr(model, n, m, q, np, ref, y, x, job=2, iprint=0, info=info_ref)
      call check(converged(info_ref), 'unused scales, OLS, reference', info_ref)
      beta = start
      call odr(model, n, m, q, np, beta, y, x, job=2, scld=bad_d, stpd=bad_d, iprint=0, info=info)
      call check(info == info_ref .and. all(abs(beta - ref) <= 0.0_dp), 'unused scales, OLS', info)

      ref = start
      call odr(model, n, m, q, np, ref, y, x, job=30, iprint=0, info=info_ref)
      call check(converged(info_ref), 'unused steps, reference', info_ref)
      beta = start
      call odr(model, n, m, q, np, beta, y, x, job=30, stpb=bad, stpd=bad_d, iprint=0, info=info)
      call check(info == info_ref .and. all(abs(beta - ref) <= 0.0_dp), 'unused steps', info)

   end subroutine test_unused_scales

   subroutine test_weights()
   !! All ways of storing the same weights and scales give the same solution.

      real(dp), parameter :: we1(q, q) = reshape([2.0_dp, 0.5_dp, 0.5_dp, 1.0_dp], [q, q]), &
                             wd1(m, m) = reshape([30.0_dp, 5.0_dp, 5.0_dp, 20.0_dp], [m, m])
      real(dp) :: beta(np), ref(np), delta(n, m), dref(n, m), wen(n, q, q), wdn(n, m, m), &
                  wed(1, q, q), wdd(1, m, m)
      integer :: i, k, info

      do k = 1, n
         wen(k, :, :) = we1
         wdn(k, :, :) = wd1
      end do

      do i = 0, 10, 10
         ref = start
         dref = 0.0_dp
         call odr(model, n, m, q, np, ref, y, x, delta=dref, we=wen, wd=wdn, job=i, iprint=0, info=info)
         call check(converged(info), 'full weights, info')

         beta = start
         delta = 0.0_dp
         call odr(model, n, m, q, np, beta, y, x, delta=delta, we=wen(1:1, :, :), wd=wdn(1:1, :, :), &
                  job=i, iprint=0, info=info)
         call compare('full weights', info, beta, ref, delta, dref)

         ! The scales do not change the solution
         beta = start
         delta = 0.0_dp
         call odr(model, n, m, q, np, beta, y, x, delta=delta, we=wen(1:1, :, :), wd=wdn(1:1, :, :), &
                  scld=reshape([2.0_dp, 3.0_dp], [1, m]), sclb=[1.0_dp, 2.0_dp], &
                  job=i, iprint=0, info=info)
         call compare('full weights, scales', info, beta, ref, delta, dref)
         beta = start
         delta = 0.0_dp
         call odr(model, n, m, q, np, beta, y, x, delta=delta, we=wen, wd=wdn, &
                  scld=reshape([2.0_dp, 3.0_dp], [1, m]), job=i, iprint=0, info=info)
         call compare('full weights per observation, scales', info, beta, ref, delta, dref)
      end do

      ! Diagonal matrices
      wed = 0.0_dp
      wdd = 0.0_dp
      do k = 1, q
         wed(1, k, k) = we1(k, k)
      end do
      do k = 1, m
         wdd(1, k, k) = wd1(k, k)
      end do
      ref = start
      dref = 0.0_dp
      call odr(model, n, m, q, np, ref, y, x, delta=dref, we=wed, wd=wdd, job=0, iprint=0, info=info)
      beta = start
      delta = 0.0_dp
      call odr(model, n, m, q, np, beta, y, x, delta=delta, &
               we=reshape([we1(1, 1), we1(2, 2)], [1, 1, q]), &
               wd=reshape([wd1(1, 1), wd1(2, 2)], [1, 1, m]), job=0, iprint=0, info=info)
      call compare('diagonal weights', info, beta, ref, delta, dref)

   end subroutine test_weights

   subroutine compare(label, info, beta, ref, delta, dref)
   !! Compare a solution with the reference.

      character(len=*), intent(in) :: label
      integer, intent(in) :: info
      real(dp), intent(in) :: beta(np), ref(np), delta(n, m), dref(n, m)

      call check(converged(info), label//', info')
      call check(all(abs(beta - ref) <= 1.0e-6_dp), label//', beta')
      call check(all(abs(delta - dref) <= 1.0e-5_dp), label//', delta')

   end subroutine compare

   subroutine test_many_responses()
   !! Full matrices of weights can be used with more responses than observations.

      integer, parameter :: nw = 2, qw = 12
      type(odrpack_model) :: waves
      real(dp) :: xw(nw, 1), yw(nw, qw), beta(1), ref(1), wediag(1, 1, qw), wefull(1, qw, qw)
      integer :: k, l, info

      waves%fcn => fcn_waves
      xw(:, 1) = [0.5_dp, 1.1_dp]
      wefull = 0.0_dp
      do l = 1, qw
         yw(:, l) = 1.5_dp*cos(l*xw(:, 1)) + 0.01_dp*sin(3.0_dp*l)
         wediag(1, 1, l) = 1.0_dp + 0.1_dp*l
         wefull(1, l, l) = wediag(1, 1, l)
      end do

      do k = 0, 2, 2
         ! ODR and OLS
         ref = 1.0_dp
         call odr(waves, nw, 1, qw, 1, ref, yw, xw, we=wediag, job=k, iprint=0, info=info, &
                  lower=[-5.0_dp], upper=[5.0_dp])
         call check(converged(info), 'many responses, diagonal weights')
         beta = 1.0_dp
         call odr(waves, nw, 1, qw, 1, beta, yw, xw, we=wefull, job=k, iprint=0, info=info, &
                  lower=[-5.0_dp], upper=[5.0_dp])
         call check(converged(info), 'many responses, full weights')
         call check(all(abs(beta - ref) <= 1.0e-8_dp) .and. abs(beta(1) - 1.5_dp) < 0.1_dp, &
                    'many responses, beta')
      end do

   end subroutine test_many_responses

   subroutine test_negative_ifixb()
   !! Any nonzero value of `ifixb` means that the parameter is not fixed.

      integer, parameter :: jobs(4) = [0, 2, 20, 22]
      real(dp) :: beta(np), ref(np)
      integer :: k, info, info_ref

      do k = 1, size(jobs)
         ref = start
         call odr(model, n, m, q, np, ref, y, x, ifixb=[1, 1], job=jobs(k), iprint=0, info=info_ref)
         beta = start
         call odr(model, n, m, q, np, beta, y, x, ifixb=[1, -1], job=jobs(k), iprint=0, info=info)
         ! Zero derivatives with respect to x are reported as questionable (1000)
         call check(any(mod(info_ref, 1000) == [1, 2, 3]) .and. info == info_ref, &
                    'negative ifixb, info')
         call check(all(abs(beta - ref) <= 0.0_dp), 'negative ifixb, solution')
         ! If the first element is negative, the others do not matter
         beta = start
         call odr(model, n, m, q, np, beta, y, x, ifixb=[-1, 0], job=jobs(k), iprint=0, info=info)
         call check(info == info_ref .and. all(abs(beta - ref) <= 0.0_dp), 'negative first ifixb')
      end do

   end subroutine test_negative_ifixb

   subroutine test_fixed_x()
   !! Fixed elements of X keep DELTA at zero, even if DELTA is initialized by the user.

      integer, parameter :: jobs(4) = [1000, 1010, 1020, 1030]
      real(dp) :: beta(np), ref(np), delta(n, m), dref(n, m), xz(n, m)
      integer :: ifixx(n, m), k, info

      ! A zero in X, for which the step depends on the scale
      xz = x
      xz(3, :) = 0.0_dp

      do k = 1, size(jobs)
         ! Second column fixed
         ref = start
         dref = 0.01_dp
         call odr(model, n, m, q, np, ref, y, xz, delta=dref, ifixx=reshape([1, 0], [1, m]), &
                  scld=reshape([1.0_dp, 1.0_dp], [1, m]), job=jobs(k), iprint=0, info=info)
         call check(converged(info), 'fixed column, info')
         call check(all(abs(dref(:, 2)) <= 0.0_dp) .and. any(abs(dref(:, 1)) > 0.0_dp), 'fixed column')

         ifixx(:, 1) = 1
         ifixx(:, 2) = 0
         beta = start
         delta = 0.01_dp
         call odr(model, n, m, q, np, beta, y, xz, delta=delta, ifixx=ifixx, &
                  scld=reshape([1.0_dp, 1.0_dp], [1, m]), job=jobs(k), iprint=0, info=info)
         call check(all(abs(beta - ref) <= 1.0e-10_dp) .and. all(abs(delta - dref) <= 1.0e-10_dp), &
                    'fixed column, full array')

         ! Some elements of each column fixed
         ifixx = 1
         ifixx(2, 1) = 0
         ifixx(5:7, 2) = 0
         beta = start
         delta = 0.01_dp
         call odr(model, n, m, q, np, beta, y, xz, delta=delta, ifixx=ifixx, job=jobs(k), &
                  iprint=0, info=info)
         ! The zero derivative of the model is reported as questionable (+1000) if it is checked
         call check(converged(mod(info, 1000)), 'fixed elements, info')
         call check(all(abs(delta) <= 0.0_dp .eqv. ifixx == 0), 'fixed elements')
      end do

   end subroutine test_fixed_x

   subroutine test_start_at_zero()
   !! The precision of the model can be estimated if all its values are zero.

      type(odrpack_model) :: line
      real(dp) :: beta(1), xl(5, 1)
      integer :: j, info

      line%fcn => fcn_line
      xl(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]
      do j = 0, 2, 2
         ! ODR and OLS
         beta = 0.0_dp
         call odr(line, 5, 1, 1, 1, beta, 2*xl, xl, job=j, iprint=0, info=info)
         call check(converged(info), 'start at zero, info', info)
         call check(abs(beta(1) - 2.0_dp) <= 1.0e-6_dp, 'start at zero, solution')
      end do

   end subroutine test_start_at_zero

   subroutine test_start_at_bounds()
   !! Near the bounds, the finite difference steps are moved inwards.

      type(odrpack_model) :: line
      real(dp) :: beta(1), xl(5, 1), yl(5, 1), lower(1), upper(1)
      integer :: j, k, side, info

      line%fcn => fcn_line
      xl(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]
      do k = -1, 1, 2
         yl = 2*k*xl
         lower = 2*k - 1.0_dp
         upper = 2*k + 1.0_dp
         do side = 1, 2
            do j = 2, 12, 10
               beta = merge(lower, upper, side == 1)
               call odr(line, 5, 1, 1, 1, beta, yl, xl, job=j, lower=lower, upper=upper, &
                        iprint=0, info=info)
               call check(converged(info), 'start at bound, info')
               call check(abs(beta(1) - 2*k) <= 1.0e-6_dp, 'start at bound, solution')
            end do
         end do
      end do

   end subroutine test_start_at_bounds

   subroutine test_equal_bounds()
   !! Equal bounds are equivalent to a fixed parameter. This requires `ndigit`, as the number of
   !! digits cannot be estimated without changing the parameter.

      real(dp) :: beta(np), ref(np)
      integer :: info

      ref = start
      call odr(model, n, m, q, np, ref, y, x, ifixb=[1, 0], job=30, iprint=0, info=info)
      call check(converged(info), 'fixed parameter, info')
      beta = start
      call odr(model, n, m, q, np, beta, y, x, job=30, ndigit=12, lower=[-10.0_dp, start(2)], &
               upper=[10.0_dp, start(2)], iprint=0, info=info)
      call check(converged(info), 'equal bounds, info')
      call check(abs(beta(2) - start(2)) <= 0.0_dp .and. abs(beta(1) - ref(1)) <= 1.0e-6_dp, 'equal bounds')

   end subroutine test_equal_bounds

   subroutine test_fixed_at_bounds()
   !! The bounds of a fixed parameter can be arbitrarily close, as no derivative is needed. Those of
   !! the other parameters cannot.

      integer, parameter :: jobs(4) = [0, 10, 20, 30]
      real(dp), parameter :: width(2) = [0.0_dp, 1.0e-12_dp], far = 10.0_dp
      real(dp) :: beta(np), ref(np)
      integer :: i, j, info, info_ref

      do j = 1, size(jobs)
         ref = start
         call odr(model, n, m, q, np, ref, y, x, ifixb=[1, 0], job=jobs(j), iprint=0, info=info_ref)
         ! One derivative is zero, which is questionable if it is checked
         call check(info_ref - merge(1000, 0, jobs(j) == 20) >= 1 .and. mod(info_ref, 1000) <= 3, &
                    'fixed at bounds, reference')
         do i = 1, size(width)
            beta = start
            call odr(model, n, m, q, np, beta, y, x, ifixb=[1, 0], job=jobs(j), &
                     lower=[-far, start(2) - width(i)], upper=[far, start(2) + width(i)], &
                     iprint=0, info=info)
            call check(info == info_ref, 'fixed at bounds, info')
            call check(all(abs(beta - ref) <= 0.0_dp), 'fixed at bounds, solution')
         end do
         if (jobs(j) == 30) cycle
         beta = start
         call odr(model, n, m, q, np, beta, y, x, ifixb=[1, 0], job=jobs(j), ndigit=12, &
                  lower=[start(1), -far], upper=[start(1) + width(2), far], iprint=0, info=info)
         call check(info == 90020, 'narrow bounds with another parameter fixed')
      end do

   end subroutine test_fixed_at_bounds

   subroutine test_bounds_width()
   !! The minimum distance between the bounds is twice the default step, which follows from `ndigit`.

      integer, parameter :: digits(2) = [2, 8], jobs(3) = [0, 10, 20]
      real(dp) :: beta(np), h, width
      integer :: i, j, k, info

      do i = 1, size(digits)
         do j = 1, size(jobs)
            if (jobs(j) == 10) then
               h = 10.0_dp**(-digits(i)/3.0_dp)
            else
               h = 10.0_dp**(-digits(i)/2.0_dp - 2.0_dp)
            end if
            do k = 1, 2
               ! Slightly too narrow, and just wide enough; relative to the upper bound
               width = 2*h*merge(0.9_dp, 1.1_dp, k == 1)
               beta = start
               call odr(model, n, m, q, np, beta, y, x, job=jobs(j), ndigit=digits(i), maxit=0, &
                        lower=start, upper=start/(1.0_dp - width), iprint=0, info=info)
               if (k == 1) then
                  call check(info == 90020, 'bounds too narrow for the given precision')
               else
                  call check(mod(info, 1000) == 4, 'bounds wide enough for the given precision')
               end if
            end do
         end do
      end do

   end subroutine test_bounds_width

   subroutine test_steps_out_of_bounds()
   !! If the steps do not fit between the bounds, the fit stops at the best point found so far.

      real(dp), parameter :: lower = -1.0_dp, upper(2) = [-0.3_dp, -0.5_dp], step(2) = [0.9_dp, 0.3_dp], &
                             inside(2) = [-0.4_dp, -0.75_dp], far = 10.0_dp, &
                             startc(3) = [-1.0_dp, 0.5_dp, 2.0_dp]
      type(odrpack_model) :: line, circle
      real(dp) :: beta(1), betac(3), xl(5, 1), yl(5, 1), zero(n, 1)
      character(len=80) :: text
      integer :: i, j, k, info, ios, niter, nreports, unit

      line%fcn => fcn_line
      circle%fcn => fcn_circle
      xl(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]
      yl = -2*xl

      ! Forward and central differences, for ODR and OLS
      do i = 1, 2
         do j = 0, 2, 2
            do k = 0, 2
               ! The steps fit at the starting point, unless it is the lower bound (0), but not at the
               ! solution. This is found when computing the covariance matrix (1), or in an iteration (2)
               beta = merge(lower, inside(i), k == 0)
               call odr(line, 5, 1, 1, 1, beta, yl, xl, job=10*(i - 1) + j, stpb=step(i:i), &
                        maxit=merge(1, 50, k == 1), lower=[lower], upper=upper(i:i), iprint=0, info=info)
               call check(info == 60001, 'steps out of bounds, info')
               call check(abs(beta(1) - lower) <= 0.0_dp, 'steps out of bounds, best point')
            end do
         end do
      end do

      ! Implicit model. Increasing the penalty does not help, so the fit stops in the first iteration
      zero = 0.0_dp
      do k = 0, 2
         open (newunit=unit, status='scratch')
         betac = startc
         call odr(circle, n, m, 1, 3, betac, zero, x, job=100*k + 11, stpb=[0.3_dp, 0.01_dp, 0.01_dp], &
                  lower=[lower, -far, -far], upper=[upper(2), far, far], iprint=1, lunrpt=unit, &
                  lunerr=unit, info=info)
         call check(info == 60001, 'steps out of bounds, implicit, info')
         call check(all(abs(betac - startc) <= 0.0_dp), 'steps out of bounds, implicit, start')

         ! The final report is printed once, without repeated words
         call check(has_line(unit, 'derivatives or a poor choice of problem'), &
                    'steps out of bounds, implicit, reason')
         rewind (unit)
         nreports = 0
         do
            read (unit, '(a)', iostat=ios) text
            if (ios /= 0) exit
            if (index(text, 'NITER') > 0) then
               nreports = nreports + 1
               read (text(index(text, '=') + 1:), *) niter
            end if
         end do
         close (unit)
         call check(nreports == 1, 'steps out of bounds, implicit, report')
         call check(niter == 1, 'steps out of bounds, implicit, iterations')
      end do

   end subroutine test_steps_out_of_bounds

   subroutine test_steps_rounded_at_bounds()
   !! Central differences fit between the bounds, even if a step crosses a power of two (here, one)
   !! and the second point is rounded to the wrong side of the bound.

      integer, parameter :: nbounds = 50
      real(dp), parameter :: far = 10.0_dp
      real(dp) :: beta(1), near, xline(4, 1), yline(4, 1)
      integer :: i, info, k

      xline(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
      model%fcn => fcn_line
      do k = -1, 1, 2
         yline = 3*k*xline
         do i = 1, nbounds
            ! The step is 1e-5
            near = k*(1.0_dp - 2.0e-5_dp*i/(nbounds + 1))
            beta = near
            call odr(model, 4, 1, 1, 1, beta, yline, xline, job=12, ndigit=15, &
                     lower=[merge(near, -far, k == 1)], upper=[merge(far, near, k == 1)], &
                     iprint=0, info=info)
            call check(converged(info), 'steps rounded at bounds, info')
            call check(abs(beta(1) - 3*k) <= 1.0e-6_dp, 'steps rounded at bounds, solution')
         end do
      end do
      model%fcn => fcn

   end subroutine test_steps_rounded_at_bounds

   subroutine test_unrequested_fjacd()
   !! For OLS, a model that returns the derivatives with respect to X is rejected.

      real(dp) :: beta(np)
      integer :: k, info

      always_fjacd = .true.
      do k = 0, 1
         ! Detected in the first iteration, or when computing the covariance matrix
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=32, maxit=1 - k, iprint=1, lunrpt=lun, &
                  lunerr=lun, info=info)
         call check(info == 50300, 'unrequested derivatives')
      end do
      always_fjacd = .false.

   end subroutine test_unrequested_fjacd

   subroutine test_input_errors()
   !! Codes returned for invalid values of the arguments.

      real(dp) :: beta(np), we(1, q, q), wen(n, q, q), wd(1, m, m), wdn(n, m, m), bad(np), far(np)
      real(dp) :: bad_d(1, m), ones(n, m)
      integer :: info, k

      bad = [1.0_dp, -1.0_dp]
      bad_d = reshape(bad, [1, m])
      far = 100.0_dp
      beta = start

      ! Problem size
      call odr(model, 0, 0, -1, 0, beta, y, x, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 11111, 'n, m, np and q')

      ! Arguments required by JOB
      call odr(model, n, m, q, np, beta, y, x, job=10000, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 70110, 'restart without rwork and iwork')
      call odr(model, n, m, q, np, beta, y, x, job=1000, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 71000, 'initialized delta without delta')

      ! Scales
      call odr(model, n, m, q, np, beta, y, x, sclb=bad, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30100, 'sclb')
      call odr(model, n, m, q, np, beta, y, x, sclb=[1.0_dp, 0.0_dp], iprint=1, lunrpt=lun, &
               lunerr=lun, info=info)
      call check(info == 30100, 'sclb, zero')
      call odr(model, n, m, q, np, beta, y, x, scld=bad_d, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30200, 'scld')
      ! Zero is not allowed either, in any row
      ones = 1.0_dp
      ones(n, m) = 0.0_dp
      call odr(model, n, m, q, np, beta, y, x, scld=ones, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30200, 'scld, last row')
      call odr(model, n, m, q, np, beta, y, x, scld=spread(bad, 1, n), sclb=bad, iprint=1, &
               lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30300, 'sclb and scld')

      ! Steps
      call odr(model, n, m, q, np, beta, y, x, stpb=bad, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 31000, 'stpb')
      call odr(model, n, m, q, np, beta, y, x, stpb=[1.0_dp, 0.0_dp], iprint=1, lunrpt=lun, &
               lunerr=lun, info=info)
      call check(info == 31000, 'stpb, zero')
      call odr(model, n, m, q, np, beta, y, x, stpd=bad_d, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 32000, 'stpd')
      call odr(model, n, m, q, np, beta, y, x, stpd=ones, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 32000, 'stpd, last row')
      call odr(model, n, m, q, np, beta, y, x, stpd=ones, scld=ones, iprint=1, lunrpt=lun, &
               lunerr=lun, info=info)
      call check(info == 32200, 'stpd and scld')
      call odr(model, n, m, q, np, beta, y, x, stpb=bad, stpd=spread(bad, 1, n), sclb=bad, &
               iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 33100, 'stpb, stpd and sclb')

      ! No parameters to estimate
      call odr(model, n, m, q, np, beta, y, x, ifixb=[0, 0], iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 10010, 'ifixb')

      ! Bounds
      call odr(model, n, m, q, np, beta, y, x, lower=far, upper=-far, iprint=1, lunrpt=lun, &
               lunerr=lun, info=info)
      call check(info == 91000, 'lower > upper')
      call odr(model, n, m, q, np, beta, y, x, lower=far, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 90100, 'beta < lower')
      call odr(model, n, m, q, np, beta, y, x, lower=[1.0_dp, 5.0_dp]*far, upper=[0.5_dp, 9.0_dp]*far, &
               iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 91100, 'lower > upper and beta < lower')
      ! Errors found before checking the bounds are kept
      call odr(model, n, m, q, np, beta, y, x, sclb=bad, lower=far, iprint=1, lunrpt=lun, lunerr=lun, &
               info=info)
      call check(info == 30100, 'sclb and beta < lower')
      call odr(model, n, m, q, np, beta, y, x, stpb=bad, lower=far, upper=-far, iprint=1, lunrpt=lun, &
               lunerr=lun, info=info)
      call check(info == 31000, 'stpb and lower > upper')
      call odr(model, n, m, q, np, beta, y, x, scld=bad_d, lower=[1.0_dp, 5.0_dp]*far, &
               upper=[0.5_dp, 9.0_dp]*far, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30200, 'scld, lower > upper and beta < lower')
      do k = 0, 10, 10
         call odr(model, n, m, q, np, beta, y, x, job=k, stpb=[0.1_dp, 0.1_dp], &
                  lower=start - 0.01_dp, upper=start + 0.01_dp, iprint=1, lunrpt=lun, lunerr=lun, &
                  info=info)
         call check(info == 90020, 'bounds too narrow for the derivatives')
      end do
      call odr(model, n, m, q, np, beta, y, x, lower=start, upper=start*(1.0_dp + 1.0e-14_dp), &
               iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 90010, 'bounds too narrow for the precision of the model')

      ! Weights of EPSILON: indefinite matrices, negative values, too few nonzero values
      we(1, :, :) = reshape([1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp], [q, q])
      wen = spread(we(1, :, :), 1, n)
      call odr(model, n, m, q, np, beta, y, x, we=we, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30010, 'we, matrix')
      call odr(model, n, m, q, np, beta, y, x, we=wen, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30010, 'we, matrix per observation')
      we(1, q, q) = -1.0_dp
      call odr(model, n, m, q, np, beta, y, x, we=we, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30010, 'we, matrix with a negative diagonal element')
      call odr(model, n, m, q, np, beta, y, x, we=reshape(bad, [1, 1, q]), iprint=1, lunrpt=lun, &
               lunerr=lun, info=info)
      call check(info == 30010, 'we, diagonal')
      wen = 1.0_dp
      wen(n, 1, q) = -1.0_dp
      call odr(model, n, m, q, np, beta, y, x, we=wen(:, 1:1, :), iprint=1, lunrpt=lun, lunerr=lun, &
               info=info)
      call check(info == 30010, 'we, diagonal per observation')
      wen = 0.0_dp
      wen(1, 1, :) = 1.0_dp
      call odr(model, n, m, q, np, beta, y, x, we=wen(:, 1:1, :), iprint=1, lunrpt=lun, lunerr=lun, &
               info=info)
      call check(info == 30020, 'we, too few observations')

      ! Weights of DELTA: singular matrices and zero values
      wd = 1.0_dp
      wdn = 1.0_dp
      call odr(model, n, m, q, np, beta, y, x, wd=wd, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30001, 'wd, matrix')
      call odr(model, n, m, q, np, beta, y, x, wd=wdn, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30001, 'wd, matrix per observation')
      call odr(model, n, m, q, np, beta, y, x, wd=reshape([1.0_dp, 0.0_dp], [1, 1, m]), iprint=1, &
               lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30001, 'wd, diagonal')
      wdn(n, 1, m) = -1.0_dp
      call odr(model, n, m, q, np, beta, y, x, wd=wdn(:, 1:1, :), iprint=1, lunrpt=lun, lunerr=lun, &
               info=info)
      call check(info == 30001, 'wd, diagonal per observation')
      call odr(model, n, m, q, np, beta, y, x, we=we, wd=wd, iprint=1, lunrpt=lun, lunerr=lun, info=info)
      call check(info == 30011, 'we and wd')

      call check(all(abs(beta - start) <= 1.0e-12_dp), 'start unchanged')

   end subroutine test_input_errors

   subroutine test_large_problem()
   !! Problems whose work arrays are too large for default integers are rejected.

      integer, parameter :: nl = 100000, npl = 11000
      type(odrpack_model) :: line
      real(dp), allocatable :: xl(:, :), bl(:)
      integer :: info, lrwork, liwork

      ! 18 + 13*np + np**2 + m + m**2 + 4*n*q + 2*n*m + 2*n*q*np + 5*q + q*(np + m) + n*q**2
      call workspace_dimensions(nl, 1, 1, 10000, .false., lrwork, liwork)
      call check(lrwork == 2100840026 .and. liwork == 30021, 'large problem, largest size')
      call workspace_dimensions(nl, 1, 1, npl, .false., lrwork, liwork)
      call check(lrwork == huge(1) .and. liwork == 33021, 'large problem, size of rwork')
      call workspace_dimensions(1, 50000, 50000, 1, .true., lrwork, liwork)
      call check(lrwork == huge(1) .and. liwork == huge(1), 'large problem, size of iwork')

      line%fcn => fcn_line
      allocate (xl(nl, 1), bl(npl))
      xl = 1.0_dp
      bl = 1.0_dp
      call odr(line, nl, 1, 1, npl, bl, xl, xl, job=2, iprint=0, info=info)
      call check(info == 80100, 'large problem, info')

   end subroutine test_large_problem

   subroutine test_error_messages()
   !! Input errors are written to `lunerr` only, for explicit and implicit models.

      use odrpack_reports, only: print_error_inputs

      type(odrpack_model) :: no_model
      real(dp) :: beta(np), stpd(n, m)
      integer :: job, info, unit_err, unit_rpt

      do job = 0, 1
         ! Found while checking the values of the arguments
         open (newunit=unit_err, status='scratch')
         open (newunit=unit_rpt, status='scratch')
         beta = start
         call odr(model, n, m, q, np, beta, y, x, job=job, sclb=[1.0_dp, -1.0_dp], iprint=1, &
                  lunrpt=unit_rpt, lunerr=unit_err, info=info)
         call check(info == 30100, 'messages, value')
         call check(count_lines(unit_err) > 0, 'messages, value, lunerr')
         call check(count_lines(unit_rpt) == 0, 'messages, value, lunrpt')
         close (unit_err)
         close (unit_rpt)

         ! Found while checking the dimensions
         open (newunit=unit_err, status='scratch')
         open (newunit=unit_rpt, status='scratch')
         call odr(model, 0, m, q, np, beta, y, x, job=job, iprint=1, lunrpt=unit_rpt, &
                  lunerr=unit_err, info=info)
         call check(info == 11010, 'messages, dimension')
         call check(count_lines(unit_err) > 0, 'messages, dimension, lunerr')
         call check(count_lines(unit_rpt) == 0, 'messages, dimension, lunrpt')
         close (unit_err)
         close (unit_rpt)

         ! No messages if printing is disabled
         open (newunit=unit_err, status='scratch')
         call odr(model, n, m, q, np, beta, y, x, job=job, sclb=[1.0_dp, -1.0_dp], iprint=0, &
                  lunrpt=unit_err, lunerr=unit_err, info=info)
         call check(info == 30100 .and. count_lines(unit_err) == 0, 'messages, disabled')
         close (unit_err)
      end do

      ! Text of some messages
      open (newunit=unit_err, status='scratch')
      stpd = 1.0_dp
      stpd(n, 1) = -1.0_dp
      beta = start
      call odr(model, n, m, q, np, beta, y, x, stpd=stpd, iprint=1, lunerr=unit_err, info=info)
      call check(info == 32000, 'messages, stpd')
      call check(has_line(unit_err, ' ERROR :  STPD(I,J) <= 0 for some I'), 'messages, stpd, text')
      call check(has_line(unit_err, '(model,'), 'messages, call statement')
      close (unit_err)

      ! No model function
      open (newunit=unit_err, status='scratch')
      do job = 0, 2
         beta = start
         call odr(no_model, n, m, q, np, beta, y, x, job=job, iprint=1, lunerr=unit_err, info=info)
         call check(info == 70001 .and. all(abs(beta - start) <= 0.0_dp), 'messages, no model')
      end do
      call check(has_line(unit_err, ' ERROR :  The model function MODEL%FCN is not given.'), &
                 'messages, no model, text')
      call odr(no_model, n, m, q, np, beta, y, x, job=1000, iprint=0, info=info)
      call check(info == 71001, 'messages, no model and no delta')
      close (unit_err)

      ! A failed allocation cannot be provoked with `odr`
      open (newunit=unit_err, status='scratch')
      call print_error_inputs(unit_err, 81000, 8, 1, 0, 0, 0, n, m, q, 1, 1, 1, 1, 1, 1)
      call check(count_lines(unit_err) == 2, 'messages, allocation')
      call check(has_line(unit_err, ' ERROR :  TEMPRET could not be allocated.'), &
                 'messages, allocation, text')
      close (unit_err)

   end subroutine test_error_messages

   subroutine test_shape_errors()
   !! The code identifies the arrays with incorrect shape, whether or not messages are printed.

      ! All dimensions are wrong for every argument, unless a section is used
      real(dp) :: beta(np), a1(np + 1), a2(n + 1, m + 1), a3(n + 1, m + 1, m + 1), delta(n + 1, m + 1)
      integer :: i1(np + 1), i2(n + 1, m + 1)
      integer :: iprint, k, info, unit, nlines

      beta = start
      a1 = 1.0_dp
      a2 = 1.0_dp
      a3 = 1.0_dp
      i1 = 1
      i2 = 1

      do iprint = -1, 0
         do k = 0, 15
            open (newunit=unit, status='scratch')
            info = 0
            select case (k)
            case (0)
               call odr(model, n, m, q, np, a1, y, x, iprint=iprint, lunerr=unit, info=info)
            case (1)
               call odr(model, n, m, q, np, beta, a2, x, iprint=iprint, lunerr=unit, info=info)
            case (2)
               call odr(model, n, m, q, np, beta, y, a2, iprint=iprint, lunerr=unit, info=info)
            case (3)
               call odr(model, n, m, q, np, beta, y, x, delta=a2, iprint=iprint, lunerr=unit, info=info)
            case (4)
               call odr(model, n, m, q, np, beta, y, x, we=a3, iprint=iprint, lunerr=unit, info=info)
            case (5)
               call odr(model, n, m, q, np, beta, y, x, wd=a3, iprint=iprint, lunerr=unit, info=info)
            case (6)
               call odr(model, n, m, q, np, beta, y, x, ifixb=i1, iprint=iprint, lunerr=unit, info=info)
            case (7)
               call odr(model, n, m, q, np, beta, y, x, ifixx=i2, iprint=iprint, lunerr=unit, info=info)
            case (8)
               call odr(model, n, m, q, np, beta, y, x, stpb=a1, iprint=iprint, lunerr=unit, info=info)
            case (9)
               call odr(model, n, m, q, np, beta, y, x, stpd=a2, iprint=iprint, lunerr=unit, info=info)
            case (10)
               call odr(model, n, m, q, np, beta, y, x, sclb=a1, iprint=iprint, lunerr=unit, info=info)
            case (11)
               call odr(model, n, m, q, np, beta, y, x, scld=a2, iprint=iprint, lunerr=unit, info=info)
            case (12)
               call odr(model, n, m, q, np, beta, y, x, rwork=a1, iprint=iprint, lunerr=unit, info=info)
            case (13)
               call odr(model, n, m, q, np, beta, y, x, iwork=i1, iprint=iprint, lunerr=unit, info=info)
            case (14)
               call odr(model, n, m, q, np, beta, y, x, upper=a1, iprint=iprint, lunerr=unit, info=info)
            case (15)
               call odr(model, n, m, q, np, beta, y, x, lower=a1, iprint=iprint, lunerr=unit, info=info)
            end select
            call check(info == 100000 + 2**k, 'shape, info')
            nlines = count_lines(unit)
            call check((nlines > 0) .eqv. (iprint /= 0), 'shape, messages')
            close (unit)
         end do

         ! Several arrays
         open (newunit=unit, status='scratch')
         call odr(model, n, m, q, np, a1, y, a2, we=a3, lower=a1, iprint=iprint, lunerr=unit, info=info)
         call check(info == 100000 + 1 + 4 + 16 + 32768, 'shapes, info')
         close (unit)

         ! Only the first, the second, or the third dimension is wrong
         open (newunit=unit, status='scratch')
         delta = 0.0_dp
         call odr(model, n, m, q, np, beta, a2(:, :q), a2(:, :m), delta=delta(:, :m), we=a3(:, :q, :q), &
                  wd=a3(:, :m, :m), ifixx=i2(:, :m), stpd=a2(:, :m), scld=a2(:, :m), &
                  iprint=iprint, lunerr=unit, info=info)
         call check(info == 100000 + 2 + 4 + 8 + 16 + 32 + 128 + 512 + 2048, 'shapes, first dimension')
         call odr(model, n, m, q, np, beta, a2(:n, :), a2(:n, :), delta=delta(:n, :), we=a3(:n, :, :q), &
                  wd=a3(:n, :, :m), ifixx=i2(:n, :), stpd=a2(:n, :), scld=a2(:n, :), &
                  iprint=iprint, lunerr=unit, info=info)
         call check(info == 100000 + 2 + 4 + 8 + 16 + 32 + 128 + 512 + 2048, 'shapes, second dimension')
         call odr(model, n, m, q, np, beta, y, x, we=a3(1:1, 1:1, 1:1), wd=a3(1:1, 1:1, 1:1), &
                  iprint=iprint, lunerr=unit, info=info)
         call check(info == 100000 + 16 + 32, 'shapes, third dimension')
         close (unit)
      end do

   end subroutine test_shape_errors

   subroutine test_report_no_freedom()
   !! Confidence intervals are only printed if there are degrees of freedom.

      type(odrpack_model) :: line
      real(dp) :: beta(1)
      integer :: k, info, unit
      logical :: freedom

      line%fcn => fcn_line
      do k = 1, 2
         freedom = k == 2
         open (newunit=unit, status='scratch')
         beta = 1.0_dp
         call odr(line, k, 1, 1, 1, beta, y(:k, 1:1), x(:k, 1:1), job=2, iprint=1, lunrpt=unit, info=info)
         call check(converged(info), 'no degrees of freedom, info')
         call check(has_line(unit, '95% Confidence') .eqv. freedom, 'no degrees of freedom, heading')
         call check(has_line(unit, ' to ') .eqv. freedom, 'no degrees of freedom, interval')
         call check(has_line(unit, 'confidence intervals were not computed') .neqv. freedom, &
                    'no degrees of freedom, note')
         close (unit)
      end do

   end subroutine test_report_no_freedom

   subroutine test_print_levels()
   !! The reports do not affect the results. From level 3, they are also written to standard output.

      integer, parameter :: levels(7) = [0, 1111, 2212, 3313, 4414, 5515, 6616]
      real(dp) :: beta(np), ref(np)
      integer :: k, info, unit, nlines(size(levels))

      do k = 1, size(levels)
         open (newunit=unit, status='scratch')
         beta = start
         call odr(model, n, m, q, np, beta, y, x, iprint=levels(k), lunrpt=unit, lunerr=unit, info=info)
         if (k == 1) ref = beta
         call check(converged(info) .and. all(abs(beta - ref) <= 0.0_dp), 'print levels')

         nlines(k) = count_lines(unit)
         close (unit)
      end do
      call check(nlines(1) == 0, 'no report')
      ! Even levels give long reports. Standard output does not affect what is written to the file
      call check(nlines(2) > 0 .and. nlines(3) > nlines(2), 'short and long reports')
      call check(all(nlines([4, 6]) == nlines(2)) .and. all(nlines([5, 7]) == nlines(3)), &
                 'reports also written to standard output')

   end subroutine test_print_levels

   subroutine test_report_one_observation()
   !! The long initial report lists the first and the last observation, or the only one.

      type(odrpack_model) :: line
      real(dp) :: beta(1), xl(2, 1), yl(2, 1)
      integer :: k, nobs, info, unit, nlines(2)

      line%fcn => fcn_line
      xl(:, 1) = [1.0_dp, 2.0_dp]
      yl(:, 1) = [2.1_dp, 3.9_dp]
      do k = 0, 2, 2
         ! ODR and OLS
         do nobs = 1, 2
            open (newunit=unit, status='scratch')
            beta = 1.0_dp
            call odr(line, nobs, 1, 1, 1, beta, yl(1:nobs, :), xl(1:nobs, :), job=k, iprint=2000, &
                     lunrpt=unit, lunerr=unit, info=info)
            call check(converged(info), 'one observation, info')
            nlines(nobs) = count_lines(unit)
            close (unit)
         end do
         ! One line less for X, and one for Y
         call check(nlines(1) == nlines(2) - 2, 'one observation, report')
      end do

   end subroutine test_report_one_observation

   subroutine test_report_large_numbers()
   !! Row numbers with more than two digits, and JOB with more than five, are printed in full.

      integer, parameter :: nl = 101
      type(odrpack_model) :: line
      real(dp), allocatable :: rwork(:)
      integer, allocatable :: iwork(:)
      real(dp) :: beta(1), xl(nl, 1), yl(nl, 1)
      integer :: k, info, unit, lrwork, liwork

      line%fcn => fcn_line
      call workspace_dimensions(nl, 1, 1, 1, .true., lrwork, liwork)
      allocate (rwork(lrwork), iwork(liwork))
      do k = 99, 101
         ! The first row without zeros is checked
         xl = 0.0_dp
         xl(k:, 1) = 2.0_dp
         yl = 2*xl + 0.1_dp
         open (newunit=unit, status='scratch')
         beta = 1.0_dp
         call odr(line, nl, 1, 1, 1, beta, yl, xl, job=20, iprint=1000, lunrpt=unit, lunerr=unit, &
                  info=info, rwork=rwork, iwork=iwork)
         call check(converged(info), 'large numbers, info')
         if (k == 99) then
            call check(has_line(unit, '          DELTA(99, 1)     1.00E+00'), 'two digits, delta')
            call check(has_line(unit, '          X(99, 1)   2.00000000E+00'), 'two digits, x')
            call check(has_line(unit, '          JOB = 00020'), 'five digits, job')
         else
            call check(has_line(unit, merge('       DELTA(  100, 1)     1.00E+00', &
                                            '       DELTA(  101, 1)     1.00E+00', k == 100)), &
                       'three digits, delta')
            call check(has_line(unit, merge('       X(  100, 1)   2.00000000E+00', &
                                            '       X(  101, 1)   2.00000000E+00', k == 100)), &
                       'three digits, x')
         end if
         close (unit)
      end do

      open (newunit=unit, status='scratch')
      call odr(line, nl, 1, 1, 1, beta, yl, xl, job=100020, maxit=1, iprint=1000, lunrpt=unit, &
               lunerr=unit, info=info, rwork=rwork, iwork=iwork)
      call check(has_line(unit, '          JOB = 100020'), 'six digits, job')
      call check(has_line(unit, ' A=10 ==> fit is a restart.'), 'six digits, restart')
      close (unit)

   end subroutine test_report_large_numbers

   subroutine test_report_many_rows()
   !! Numbers of rows and degrees of freedom with more than five digits are printed in full.

      integer, parameter :: nl = 100001
      type(odrpack_model) :: line
      real(dp), allocatable :: xl(:, :), yl(:, :)
      real(dp) :: beta(1)
      integer :: k, info, unit

      allocate (xl(nl, 1), yl(nl, 1))
      line%fcn => fcn_line
      ! The last row is the first one without zeros, and is used to check the derivatives
      xl = 0.0_dp
      xl(nl, 1) = 2.0_dp
      do k = 1, nl
         yl(k, 1) = 2*xl(k, 1) + 0.01_dp*mod(k, 3)
      end do
      open (newunit=unit, status='scratch')
      beta = 1.0_dp
      call odr(line, nl, 1, 1, 1, beta, yl, xl, job=22, iprint=1002, lunrpt=unit, lunerr=unit, &
               info=info)
      call check(converged(info), 'many rows, info')
      call check(has_line(unit, '            N = 100001          (number with nonzero weight = 100001)'), &
                 'many rows, n')
      call check(has_line(unit, 'of observation 100001'), 'many rows, derivative check')
      call check(has_line(unit, '           100001'), 'many rows, index')
      call check(.not. has_line(unit, '**,') .and. .not. has_line(unit, '= **'), 'many rows, asterisks')
      close (unit)

      ! Rows without zeros count as degrees of freedom
      xl = 2.0_dp
      open (newunit=unit, status='scratch')
      beta = 1.0_dp
      call odr(line, nl, 1, 1, 1, beta, yl, xl, job=2, iprint=1, lunrpt=unit, lunerr=unit, info=info)
      call check(has_line(unit, 'Degrees of Freedom               =100000'), 'many rows, degrees of freedom')
      close (unit)

   end subroutine test_report_many_rows

   subroutine test_report_no_change()
   !! If the starting values are returned, the reason MAXIT=0 is only given if it applies.

      real(dp) :: beta(np)
      integer :: k, info, unit

      do k = 1, 2
         open (newunit=unit, status='scratch')
         beta = truth
         call odr(model, n, m, q, np, beta, merge(yexact, y, k == 1), x, job=202, maxit=2 - k, iprint=1, &
                  lunrpt=unit, lunerr=unit, info=info)
         call check(info == merge(1, 4, k == 1), 'no change, info')
         call check(has_line(unit, 'N.B. no change was made to the user supplied parameter values'), &
                    'no change, report')
         call check(has_line(unit, 'MAXIT=0') .eqv. k == 2, 'no change, reason')
         close (unit)
      end do

   end subroutine test_report_no_change

   subroutine test_report_many_columns()
   !! Column and response numbers with more than two digits are printed in full in the long initial
   !! report and in the report of the derivative check.

      integer, parameter :: mc = 100
      type(odrpack_model) :: line, waves
      real(dp) :: beta(1), xc(2, mc), yc(2, 1), yr(2, mc)
      integer :: k, info, unit

      line%fcn => fcn_line
      xc(1, :) = 1.0_dp
      xc(2, :) = 2.0_dp
      yc(:, 1) = [2.1_dp, 3.9_dp]
      do k = 0, 2, 2
         ! ODR and OLS
         open (newunit=unit, status='scratch')
         beta = 1.0_dp
         call odr(line, 2, mc, 1, 1, beta, yc, xc, job=k, iprint=2000, lunrpt=unit, lunerr=unit, &
                  info=info)
         call check(converged(info), 'many columns, info')
         call check(has_line(unit, '        1, 9   1.000E+00'), 'many columns, one digit')
         call check(has_line(unit, '        1,99   1.000E+00'), 'many columns, two digits')
         call check(has_line(unit, '       1,100   1.000E+00'), 'many columns, three digits')
         call check(has_line(unit, '       N,100   2.000E+00'), 'many columns, last row')
         close (unit)
      end do

      ! Derivative check
      open (newunit=unit, status='scratch')
      beta = 1.0_dp
      call odr(line, 2, mc, 1, 1, beta, yc, xc, job=20, iprint=1000, lunrpt=unit, lunerr=unit, &
               info=info)
      call check(has_line(unit, '          DELTA( 1,99)'), 'many columns, check, two digits')
      call check(has_line(unit, '         DELTA( 1,100)     0.00E+00'), 'many columns, check')
      call check(has_line(unit, '          X( 1,99)   1.00000000E+00'), 'many columns, x, two digits')
      call check(has_line(unit, '         X( 1,100)   1.00000000E+00'), 'many columns, x')
      close (unit)

      waves%fcn => fcn_waves
      open (newunit=unit, status='scratch')
      beta = 1.0_dp
      yr = 1.0_dp
      call odr(waves, 2, 1, mc, 1, beta, yr, xc(:, 1:1), job=20, iprint=1000, lunrpt=unit, &
               lunerr=unit, info=info)
      call check(has_line(unit, '     For response 99 of observation     1'), 'responses, two digits')
      call check(has_line(unit, '     For response 100 of observation     1'), 'responses, three digits')
      close (unit)

   end subroutine test_report_many_columns

   subroutine test_report_narrow_bounds()
   !! If the bounds are too narrow to check a derivative, this is reported, and the fit goes on.

      real(dp), parameter :: width(np) = [1.0e-6_dp, 10.0_dp]
      real(dp) :: beta(np)
      integer :: info, unit

      open (newunit=unit, status='scratch')
      beta = start
      call odr(model, n, m, q, np, beta, y, x, job=20, ndigit=12, lower=start - width, &
               upper=start + width, iprint=1001, lunrpt=unit, lunerr=unit, info=info)
      call check(info/1000 == 1 .and. converged(mod(info, 1000)), 'narrow bounds, info', info)
      call check(all(abs(beta - start) <= width), 'narrow bounds, solution')
      call check(has_line(unit, 'A=1 ==> derivatives are questionable.'), 'narrow bounds, reason')
      call check(has_line(unit, 'Small bounds (see note 9)'), 'narrow bounds, derivative check')
      close (unit)

   end subroutine test_report_narrow_bounds

end program test_options
