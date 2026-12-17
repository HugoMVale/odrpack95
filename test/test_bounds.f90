module test_bounds_m

   use iso_c_binding, only: c_null_ptr, c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none

   ! Model to be evaluated: 1 - polynomial, 2 - circle (implicit)
   integer :: setno

contains

   pure subroutine fcn( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      integer :: k

      istop = 0

      if (setno == 1) then
         ! f = beta(1) + beta(2)*x + beta(3)*x**2 + ...
         if (mod(ideval, 10) /= 0) then
            f(:, 1) = beta(1)
            do k = 2, np
               f(:, 1) = f(:, 1) + beta(k)*xplusd(:, 1)**(k - 1)
            end do
         end if
         if (mod(ideval/10, 10) /= 0) then
            fjacb(:, 1, 1) = 1.0_dp
            do k = 2, np
               fjacb(:, k, 1) = xplusd(:, 1)**(k - 1)
            end do
         end if
         if (mod(ideval/100, 10) /= 0) then
            fjacd(:, 1, 1) = beta(2)
            do k = 3, np
               fjacd(:, 1, 1) = fjacd(:, 1, 1) + (k - 1)*beta(k)*xplusd(:, 1)**(k - 2)
            end do
         end if
      else
         ! 0 = (x1 - beta(1))**2 + (x2 - beta(2))**2 - beta(3)**2
         if (mod(ideval, 10) /= 0) then
            f(:, 1) = (xplusd(:, 1) - beta(1))**2 + (xplusd(:, 2) - beta(2))**2 - beta(3)**2
         end if
         if (mod(ideval/10, 10) /= 0) then
            fjacb(:, 1, 1) = -2*(xplusd(:, 1) - beta(1))
            fjacb(:, 2, 1) = -2*(xplusd(:, 2) - beta(2))
            fjacb(:, 3, 1) = -2*beta(3)
         end if
         if (mod(ideval/100, 10) /= 0) then
            fjacd(:, 1, 1) = 2*(xplusd(:, 1) - beta(1))
            fjacd(:, 2, 1) = 2*(xplusd(:, 2) - beta(2))
         end if
      end if

   end subroutine fcn

   subroutine check(passed, label, info)
   !! Report a failed check and stop.

      logical, intent(in) :: passed
      character(len=*), intent(in) :: label
      integer, intent(in) :: info

      if (.not. passed) then
         write (*, *) 'failed: ', label, ', info: ', info
         error stop 'Bounds regression failed'
      end if

   end subroutine check

   logical function is_optimal(x, y, beta, delta, ifixb, lower, upper, isodr)
   !! Check if the solution is feasible and fulfills the first-order optimality conditions of
   !! the bounded explicit problem with unit weights.

      real(dp), intent(in) :: x(:, :), y(:, :), beta(:), delta(:, :), lower(:), upper(:)
      integer, intent(in) :: ifixb(:)
      logical, intent(in) :: isodr

      real(dp), parameter :: tol = 1.0e-5_dp
      real(dp) :: f(size(x), 1), fjacb(size(x), size(beta), 1), fjacd(size(x), 1, 1)
      real(dp) :: eps(size(x)), grad, rnorm
      integer :: k, istop, ifixx(1, 1)

      ifixx = 1
      call fcn(size(x), 1, 1, size(beta), 1, beta, x + delta, ifixb, ifixx, 111, &
               f, fjacb, fjacd, istop, c_null_ptr)
      eps = f(:, 1) - y(:, 1)
      rnorm = sqrt(sum(eps**2) + sum(delta**2))

      is_optimal = all(beta >= lower .and. beta <= upper)

      ! The errors are orthogonal to the curve
      if (isodr) then
         is_optimal = is_optimal .and. &
                      all(abs(delta(:, 1) + fjacd(:, 1, 1)*eps) <= tol*rnorm)
      end if

      ! The sum of squares can only decrease by crossing a bound
      do k = 1, size(beta)
         if (ifixb(k) == 0) cycle
         grad = sum(fjacb(:, k, 1)*eps)/(norm2(fjacb(:, k, 1))*rnorm)
         if (beta(k) > lower(k)) is_optimal = is_optimal .and. grad <= tol
         if (beta(k) < upper(k)) is_optimal = is_optimal .and. grad >= -tol
      end do

   end function is_optimal

end module test_bounds_m

program test_bounds
   !! Check that the constrained solution is found when parameters hit their bounds.

   use iso_fortran_env, only: dp => real64
   use odrpack, only: odr, odrpack_model
   use test_bounds_m, only: check, fcn, is_optimal, setno
   implicit none

   type(odrpack_model) :: model

   model%fcn => fcn

   call test_line()
   call test_far_bound()
   call test_corners()
   call test_rank_deficient()
   call test_implicit()

contains

   subroutine test_line()
   !! Straight line with the intercept limited by its upper bound. The solution is known in
   !! closed form.

      integer, parameter :: n = 25, np = 2
      integer, parameter :: derivatives(3) = [00, 10, 20] ! forward, central and user-supplied
      real(dp), parameter :: lower(np) = [0.0_dp, -5.0_dp], upper(np) = [1.0_dp, 5.0_dp]
      real(dp), parameter :: start(np, 3) = &
                             reshape([0.95_dp, -1.0_dp, 1.0_dp, -1.0_dp, 0.8_dp, -0.5_dp], [np, 3])
      real(dp) :: x(n, 1), y(n, 1), delta(n, 1), beta(np), v(n), slope(2), sxx, sxv, svv
      integer :: i, j, k, info

      setno = 1
      do i = 1, n
         x(i, 1) = 0.2_dp + 0.7_dp*(i - 1)/(n - 1)
         y(i, 1) = 1.1_dp - 1.2_dp*x(i, 1) + 0.04_dp*sin(7.0_dp*i)
      end do

      v = y(:, 1) - upper(1)
      sxx = sum(x(:, 1)**2)
      sxv = sum(x(:, 1)*v)
      svv = sum(v**2)
      slope(1) = (svv - sxx + sqrt((svv - sxx)**2 + 4*sxv**2))/(2*sxv)
      slope(2) = sxv/sxx

      ! K = 1 is ODR and K = 2 is OLS
      do k = 1, 2
         do j = 1, size(derivatives)
            do i = 1, size(start, 2)
               beta = start(:, i)
               delta = 0.0_dp
               call odr(model, n, 1, 1, np, beta, y, x, delta=delta, &
                        job=derivatives(j) + 2*(k - 1), sstol=1.0e-14_dp, &
                        iprint=0, info=info, lower=lower, upper=upper)
               call check(info >= 1 .and. info <= 3, 'line, convergence', info)
               call check(beta(1) == upper(1), 'line, intercept', info)
               call check(abs(beta(2) - slope(k)) <= 1.0e-6_dp, 'line, slope', info)
               call check(is_optimal(x, y, beta, delta, [1, 1], lower, upper, k == 1), &
                          'line, optimality', info)
            end do
         end do
      end do

   end subroutine test_line

   subroutine test_far_bound()
   !! Straight line with a bound far from the unconstrained solution. The step used to be
   !! clipped so strongly that the computations stopped with `info = 60000`.

      integer, parameter :: n = 25, np = 2
      real(dp), parameter :: lower(np) = [-5.0_dp, -20.0_dp], upper(np) = [1.0_dp, 20.0_dp]
      real(dp) :: x(n, 1), y(n, 1), delta(n, 1), beta(np)
      integer :: i, info

      setno = 1
      do i = 1, n
         x(i, 1) = 0.2_dp + 0.7_dp*(i - 1)/(n - 1)
         y(i, 1) = 5.0_dp - 1.2_dp*x(i, 1) + 0.04_dp*sin(7.0_dp*i)
      end do

      beta = [0.99_dp, -1.0_dp]
      delta = 0.0_dp
      call odr(model, n, 1, 1, np, beta, y, x, delta=delta, &
               job=0, sstol=1.0e-14_dp, maxit=200, &
               iprint=0, info=info, lower=lower, upper=upper)
      call check(info >= 1 .and. info <= 3, 'far bound, convergence', info)
      call check(is_optimal(x, y, beta, delta, [1, 1], lower, upper, .true.), &
                 'far bound, optimality', info)

   end subroutine test_far_bound

   subroutine test_corners()
   !! Cubic with strongly correlated parameters, started from every corner of boxes where none,
   !! some or all parameters are limited by their bounds. Parameters starting at the wrong bound
   !! must be released.

      integer, parameter :: n = 20, np = 4
      real(dp), parameter :: truth(np) = [1.0_dp, -2.0_dp, 0.5_dp, 1.5_dp]
      real(dp), parameter :: offset(3) = [-0.3_dp, 0.0_dp, 0.3_dp]
      real(dp), parameter :: halfwidth = 0.2_dp
      real(dp) :: x(n, 1), y(n, 1), delta(n, 1), beta(np), lower(np), upper(np), ref(np)
      integer :: i, k, corner, box, ifixb(np), job, info

      setno = 1
      do i = 1, n
         x(i, 1) = 2.0_dp*(i - 1)/(n - 1)
      end do
      y(:, 1) = truth(1) + x(:, 1)*(truth(2) + x(:, 1)*(truth(3) + x(:, 1)*truth(4)))
      do i = 1, n
         y(i, 1) = y(i, 1) + 0.02_dp*sin(7.0_dp*i)
      end do

      do box = 0, 3**np - 1
         do k = 1, np
            lower(k) = truth(k) + offset(1 + mod(box/3**(k - 1), 3)) - halfwidth
         end do
         upper = lower + 2*halfwidth

         ! JOB = 2 is OLS and JOB = 0 is ODR. In the OLS case, the solution is unique.
         do job = 0, 2, 2
            ! With and without one fixed parameter
            do k = 0, 1
               ifixb = 1
               ifixb(2) = 1 - k
               do corner = 0, 2**np - 1
                  do i = 1, np
                     beta(i) = merge(upper(i), lower(i), btest(corner, i - 1))
                  end do
                  if (k == 1) beta(2) = lower(2) + halfwidth
                  delta = 0.0_dp
                  call odr(model, n, 1, 1, np, beta, y, x, delta=delta, &
                           ifixb=ifixb, job=job + 20, sstol=1.0e-14_dp, maxit=500, &
                           iprint=0, info=info, lower=lower, upper=upper)
                  call check(info >= 1 .and. info <= 3, 'corners, convergence', info)
                  call check(is_optimal(x, y, beta, delta, ifixb, lower, upper, job == 0), &
                             'corners, optimality', info)
                  if (job == 2) then
                     if (corner == 0) ref = beta
                     call check(all(abs(beta - ref) <= 1.0e-5_dp), 'corners, uniqueness', info)
                  end if
               end do
            end do
         end do
      end do

   end subroutine test_corners

   subroutine test_rank_deficient()
   !! Cubic with X equal to 0 or 1, so that all but the first parameter are indistinguishable.
   !! The first parameter is limited by its upper bound.

      integer, parameter :: n = 10, np = 4
      real(dp), parameter :: lower(np) = -5.0_dp, upper(np) = [1.0_dp, 5.0_dp, 5.0_dp, 5.0_dp]
      real(dp) :: x(n, 1), y(n, 1), delta(n, 1), beta(np)
      integer :: i, info

      setno = 1
      do i = 1, n
         x(i, 1) = mod(i, 2)
         y(i, 1) = 1.5_dp + 2.0_dp*x(i, 1) + 0.02_dp*sin(7.0_dp*i)
      end do

      beta = [0.5_dp, 0.1_dp, 0.2_dp, 0.3_dp]
      delta = 0.0_dp
      call odr(model, n, 1, 1, np, beta, y, x, delta=delta, &
               job=22, sstol=1.0e-14_dp, iprint=0, info=info, lower=lower, upper=upper)

      ! The second digit of INFO indicates that the problem is not full rank
      call check(info >= 11 .and. info <= 13, 'rank deficient, convergence', info)
      call check(beta(1) == upper(1), 'rank deficient, bound', info)
      call check(is_optimal(x, y, beta, delta, [1, 1, 1, 1], lower, upper, .false.), &
                 'rank deficient, optimality', info)

   end subroutine test_rank_deficient

   subroutine test_implicit()
   !! Circle with the radius limited by its upper bound. The solution must be the same as with
   !! the radius fixed.

      integer, parameter :: n = 30, np = 3
      real(dp), parameter :: pi = acos(-1.0_dp)
      real(dp), parameter :: lower(np) = [-5.0_dp, -5.0_dp, 0.1_dp]
      real(dp), parameter :: upper(np) = [5.0_dp, 5.0_dp, 1.8_dp]
      real(dp) :: x(n, 2), y(n, 1), delta(n, 2), beta(np), ref(np), radius
      integer :: i, info

      setno = 2
      y = 0.0_dp
      do i = 1, n
         radius = 2.0_dp + 0.05_dp*sin(7.0_dp*i)
         x(i, 1) = 1.0_dp + radius*cos(2*pi*i/n)
         x(i, 2) = -1.0_dp + radius*sin(2*pi*i/n)
      end do

      ref = [1.0_dp, -1.0_dp, upper(3)]
      call odr(model, n, 2, 1, np, ref, y, x, ifixb=[1, 1, 0], job=1, iprint=0, info=info)
      call check(info >= 1 .and. info <= 3, 'implicit, reference', info)

      beta = [0.5_dp, -0.5_dp, 1.5_dp]
      delta = 0.0_dp
      call odr(model, n, 2, 1, np, beta, y, x, delta=delta, &
               job=1, maxit=200, iprint=0, info=info, lower=lower, upper=upper)
      call check(info >= 1 .and. info <= 3, 'implicit, convergence', info)
      call check(beta(3) == upper(3), 'implicit, radius', info)
      call check(all(abs(beta - ref) <= 1.0e-4_dp), 'implicit, centre', info)

      ! The adjusted points are on the circle
      call check(all(abs(hypot(x(:, 1) + delta(:, 1) - beta(1), &
                               x(:, 2) + delta(:, 2) - beta(2)) - beta(3)) <= 1.0e-3_dp), &
                 'implicit, model', info)

   end subroutine test_implicit

end program test_bounds
