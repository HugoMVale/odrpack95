module test_core_m

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none

contains

   pure subroutine fcn( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! f = beta(1)*x

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (mod(ideval, 10) /= 0) f(:, 1) = beta(1)*xplusd(:, 1)
      if (mod(ideval/10, 10) /= 0) fjacb(:, 1, 1) = xplusd(:, 1)
      if (mod(ideval/100, 10) /= 0) fjacd(:, 1, 1) = beta(1)

   end subroutine fcn

end module test_core_m

program test_core
   !! Unit tests of the low-level procedures. The expected values are known in closed form.

   use iso_fortran_env, only: dp => real64
   implicit none

   real(dp), parameter :: tol = 1.0e-12_dp

   call test_workspace_locations()
   call test_ppf_tstudent()
   call test_solve_trl()
   call test_esubi()
   call test_fctr()
   call test_singular_weights()
   call test_scaling()
   call test_set_ifix()
   call test_move_beta()
   call test_workspace_dimensions()
   call test_check_inputs()
   call test_narrow_bounds()
   call test_status_jacobian()
   call test_status_start()

contains

   subroutine test_workspace_locations()
   !! For invalid dimensions, all locations and minimum lengths are 1.

      use odrpack_core, only: loc_iwork, loc_rwork
      integer :: k(52)

      k = 0
      call loc_iwork(0, 1, 1, &
                     k(1), k(2), k(3), k(4), k(5), k(6), k(7), k(8), k(9), k(10), k(11), k(12), &
                     k(13), k(14), k(15), k(16), k(17), k(18), k(19), k(20), k(21), k(22), k(23))
      call check(all(k(1:23) == 1), 'loc_iwork, invalid dimensions')

      k = 0
      call loc_rwork(0, 1, 1, 1, 1, 1, .true., &
                     k(1), k(2), k(3), k(4), k(5), k(6), k(7), k(8), k(9), k(10), k(11), k(12), &
                     k(13), k(14), k(15), k(16), k(17), k(18), k(19), k(20), k(21), k(22), k(23), &
                     k(24), k(25), k(26), k(27), k(28), k(29), k(30), k(31), k(32), k(33), k(34), &
                     k(35), k(36), k(37), k(38), k(39), k(40), k(41), k(42), k(43), k(44), k(45), &
                     k(46), k(47), k(48), k(49), k(50), k(51), k(52))
      call check(all(k == 1), 'loc_rwork, invalid dimensions')

   end subroutine test_workspace_locations

   subroutine test_ppf_tstudent()
   !! Compare with the quantiles of the t distribution, and check the symmetry. From 7 degrees of
   !! freedom on, they are given by a series, whose error is proportional to `1/idf**5`.

      use odrpack_core, only: ppf_tstudent
      real(dp), parameter :: t975(6) = [12.70620474_dp, 4.30265273_dp, 3.18244631_dp, &
                                        2.77644511_dp, 2.57058184_dp, 2.44691185_dp]
      integer, parameter :: idfs(8) = [7, 8, 10, 12, 20, 30, 60, 100]
      real(dp), parameter :: t975s(8) = [2.36462425_dp, 2.30600414_dp, 2.22813885_dp, 2.17881283_dp, &
                                         2.08596345_dp, 2.04227246_dp, 2.00029782_dp, 1.98397152_dp]
      real(dp) :: error
      integer :: i, idf

      do idf = 1, size(t975)
         call check(abs(ppf_tstudent(0.975_dp, idf) - t975(idf)) <= 2.0e-8_dp, 'ppf_tstudent')
         call check(abs(ppf_tstudent(0.025_dp, idf) + t975(idf)) <= 2.0e-8_dp, 'ppf_tstudent, p < 0.5')
         call check(abs(ppf_tstudent(0.5_dp, idf)) <= tol, 'ppf_tstudent, median')
      end do
      do i = 1, size(idfs)
         error = 1.0_dp/real(idfs(i), dp)**5 + 2.0e-8_dp
         call check(abs(ppf_tstudent(0.975_dp, idfs(i)) - t975s(i)) <= error, 'ppf_tstudent, series')
         call check(abs(ppf_tstudent(0.025_dp, idfs(i)) + t975s(i)) <= error, 'ppf_tstudent, series, p < 0.5')
      end do
      call check(abs(ppf_tstudent(0.975_dp, 1000000) - 1.959966_dp) <= 1.0e-6_dp, 'ppf_tstudent, normal limit')
      call check(abs(ppf_tstudent(0.975_dp, 0)) <= 0.0_dp, 'ppf_tstudent, idf = 0')

   end subroutine test_ppf_tstudent

   subroutine test_solve_trl()
   !! Solve systems with an upper triangular matrix and with its transpose. The elements that must
   !! not be used (lower triangle, additional row of T and element of B) are very large.

      use odrpack_core, only: solve_trl
      integer, parameter :: nmax = 3, jobs(2) = [2, 4]
      real(dp), parameter :: unused = 1.0e30_dp
      real(dp) :: t(nmax + 1, nmax), a(nmax, nmax), b(nmax), x(nmax + 1)
      integer :: i, j, k, n

      b = [4.0_dp, -3.0_dp, 7.0_dp]
      do n = 1, nmax
         do k = 1, size(jobs)
            t = unused
            a = 0.0_dp
            do j = 1, n
               do i = 1, j
                  a(i, j) = merge(1.0_dp + j, i + 0.5_dp*j, i == j)
                  t(i, j) = a(i, j)
               end do
            end do
            if (jobs(k) == 4) a = transpose(a)
            x = unused
            x(1:n) = b(1:n)
            call solve_trl(n, t, nmax + 1, x(1:n), jobs(k))
            call check(all(abs(matmul(a(1:n, 1:n), x(1:n)) - b(1:n)) <= tol), 'solve_trl')
         end do
      end do

   end subroutine test_solve_trl

   subroutine test_esubi()
   !! E = WD + alpha*TT**2 for all the ways of storing WD and TT.

      use odrpack_core, only: esubi
      integer, parameter :: n = 3, m = 2
      real(dp), parameter :: alpha = 0.5_dp
      real(dp) :: wd(n, m, m), tt(n, m), e(m, m), d(m, m), t(m)
      integer :: i, j, iwd, itt, ldwd, ld2wd, ldtt

      do iwd = 1, 5
         ! Scalar, diagonal matrix, full matrix, n diagonal matrices, n full matrices
         ldwd = merge(n, 1, iwd >= 4)
         ld2wd = merge(m, 1, iwd == 3 .or. iwd == 5)
         do j = 1, m
            do i = 1, n
               wd(i, :, j) = 1.0_dp
               wd(i, j, j) = 2.0_dp + i + 10*j
               if (ld2wd == 1) wd(i, 1, j) = 2.0_dp + i + 10*j
            end do
         end do
         if (iwd == 1) wd = -3.0_dp
         do itt = 1, 3
            ! Scalar, one value per column, full array
            ldtt = merge(n, 1, itt == 3)
            tt = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], [n, m])
            if (itt == 1) tt = -2.0_dp
            do i = 1, n
               d = 0.0_dp
               do j = 1, m
                  if (iwd == 1) then
                     d(j, j) = 3.0_dp
                  elseif (ld2wd == 1) then
                     d(j, j) = wd(min(i, ldwd), 1, j)
                  else
                     d(:, j) = wd(min(i, ldwd), :, j)
                  end if
                  t(j) = abs(tt(min(i, ldtt), j))
                  d(j, j) = d(j, j) + alpha*t(j)**2
               end do
               call esubi(n, m, wd(1:ldwd, 1:ld2wd, :), ldwd, ld2wd, alpha, tt(1:ldtt, :), ldtt, i, e)
               call check(all(abs(e - d) <= tol), 'esubi')
            end do
         end do
      end do

   end subroutine test_esubi

   subroutine test_fctr()
   !! Factorize a definite, a semidefinite and an indefinite matrix.

      use odrpack_core, only: fctr
      real(dp) :: a(2, 2), b(4, 4), c(3, 3), v(4)
      integer :: info, j

      a = reshape([4.0_dp, 2.0_dp, 2.0_dp, 10.0_dp], [2, 2])
      call fctr(.false., a, 2, 2, info)
      call check(info == 0 .and. all(abs(a - reshape([2.0_dp, 0.0_dp, 1.0_dp, 3.0_dp], [2, 2])) <= tol), &
                 'fctr, definite')

      a = 1.0_dp
      call fctr(.true., a, 2, 2, info)
      call check(info == 0 .and. all(abs(a - reshape([1.0_dp, 0.0_dp, 1.0_dp, 0.0_dp], [2, 2])) <= tol), &
                 'fctr, semidefinite')

      a = 1.0_dp
      call fctr(.false., a, 2, 2, info)
      call check(info == 2, 'fctr, semidefinite not allowed')

      ! With a zero pivot in the first column
      a = reshape([0.0_dp, 0.0_dp, 0.0_dp, 4.0_dp], [2, 2])
      call fctr(.true., a, 2, 2, info)
      call check(info == 0 .and. abs(a(2, 2) - 2.0_dp) <= tol, 'fctr, zero pivot')

      a = reshape([1.0_dp, 3.0_dp, 3.0_dp, 1.0_dp], [2, 2])
      call fctr(.true., a, 2, 2, info)
      call check(info == 2, 'fctr, indefinite')

      ! Off-diagonal elements in the row of a zero pivot
      a = reshape([0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], [2, 2])
      call fctr(.true., a, 2, 2, info)
      call check(info == 2, 'fctr, indefinite with zero pivot')

      ! Rank one, with zero pivots and a zero row. All operations are exact
      v = [2.0_dp, 1.0_dp, 0.0_dp, 4.0_dp]
      do j = 1, 4
         b(:, j) = v*v(j)
      end do
      call fctr(.true., b, 4, 4, info)
      call check(info == 0 .and. all(abs(b(1, :) - v) <= 0.0_dp) .and. all(abs(b(2:, :)) <= 0.0_dp), &
                 'fctr, rank one')

      ! The remainder in the row of the zero pivot is as small as a rounding error
      c = 1.0_dp
      c(2, 3) = 1.0_dp + epsilon(1.0_dp)
      c(3, 3) = 1.0_dp + 4*epsilon(1.0_dp)
      call fctr(.true., c, 3, 3, info)
      call check(info == 0, 'fctr, rounding errors')

      ! It is small, but not as small as a rounding error
      c = 1.0_dp
      c(2, 3) = 1.001_dp
      call fctr(.true., c, 3, 3, info)
      call check(info == 3, 'fctr, remainder')

   end subroutine test_fctr

   subroutine test_singular_weights()
   !! Semidefinite matrices of any rank and scale are valid weights, but not if a diagonal element
   !! is slightly smaller. The factors are upper triangular, with a nonnegative first element.

      use odrpack_core, only: fctrw
      integer, parameter :: n = 1, m = 1, nq = 6
      real(dp) :: b(nq, nq), s(nq), wd(1, 1, m), wrk(m, m)
      real(dp), allocatable :: we(:, :, :), we1(:, :, :), wrk0(:, :)
      integer :: i, info, j, k, nnzw, nrank, q

      wd = 1.0_dp
      do k = 1, 2000
         q = 2 + mod(k, nq - 1)
         nrank = 1 + mod(k/(nq - 1), q)
         do j = 1, q
            s(j) = 10.0_dp**(mod(j*k, 7) - 3)
            do i = 1, nrank
               b(i, j) = s(j)*sin(1.0_dp*i*(j + k) + k*j)
            end do
         end do
         allocate (we(1, q, q), we1(1, q, q), wrk0(q, q))
         we(1, :, :) = matmul(transpose(b(1:nrank, 1:q)), b(1:nrank, 1:q))
         call fctrw(n, m, q, 1, .true., we, 1, q, wd, 1, 1, wrk0, wrk, we1, nnzw, info)
         call check(info == 0 .and. nnzw == n .and. we1(1, 1, 1) >= 0.0_dp, 'singular weights, status')
         do j = 1, q
            call check(all(abs(we1(1, j + 1:q, j)) <= 0.0_dp), 'singular weights, upper triangular')
            do i = 1, q
               call check(abs(dot_product(we1(1, :, i), we1(1, :, j)) - we(1, i, j)) <= tol*s(i)*s(j), &
                          'singular weights, factors')
            end do
         end do

         if (nrank < q) then
            ! The smallest eigenvalue is now negative
            do j = 1, q
               we(1, j, j) = we(1, j, j)*(1.0_dp - 1.0e-9_dp)
            end do
            call fctrw(n, m, q, 1, .true., we, 1, q, wd, 1, 1, wrk0, wrk, we1, nnzw, info)
            call check(info == 30010, 'singular weights, indefinite')
         end if
         deallocate (we, we1, wrk0)
      end do

   end subroutine test_singular_weights

   subroutine test_scaling()
   !! A negative first scale means that its absolute value applies to all elements.

      use odrpack_core, only: derstep, scale_vec
      integer, parameter :: n = 3, m = 2
      real(dp), parameter :: stpb(2) = [0.1_dp, 0.2_dp]
      real(dp) :: t(n, m), s(n, m)

      t = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], [n, m])
      call scale_vec(n, m, [-2.0_dp, 9.0_dp], 1, t, n, s, n)
      call check(all(abs(s - t/2) <= tol), 'scale_vec, scalar')
      call scale_vec(n, m, [2.0_dp, 4.0_dp], 1, t, n, s, n)
      call check(all(abs(s(:, 1) - t(:, 1)/2) <= tol) .and. all(abs(s(:, 2) - t(:, 2)/4) <= tol), &
                 'scale_vec, one value per column')
      call scale_vec(n, m, t, n, t, n, s, n)
      call check(all(abs(s - 1.0_dp) <= tol), 'scale_vec, full array')

      call check(abs(derstep(0, 2, 0.0_dp, [-4.0_dp, 9.0_dp], stpb, 10) - 0.05_dp) <= tol, 'derstep, scalar')
      call check(abs(derstep(0, 2, 0.0_dp, [4.0_dp, 8.0_dp], stpb, 10) - 0.025_dp) <= tol, 'derstep, zero')
      call check(abs(derstep(0, 2, -3.0_dp, [4.0_dp, 8.0_dp], stpb, 10) + 0.6_dp) <= tol, 'derstep, negative')

   end subroutine test_scaling

   subroutine test_set_ifix()
   !! Zero the fixed elements, given per element or per column.

      use odrpack_core, only: set_ifix
      integer, parameter :: n = 3, m = 2
      integer :: ifix(n, m)
      real(dp) :: t(n, m), s(n, m)

      t = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], [n, m])
      ifix = reshape([1, 0, 1, 0, 1, 1], [n, m])
      call set_ifix(n, m, ifix, n, t, n, s, n)
      call check(all(abs(s - t*ifix) <= 0.0_dp), 'set_ifix, per element')
      call set_ifix(n, m, [0, 1], 1, t, n, s, n)
      call check(all(abs(s(:, 1)) <= 0.0_dp) .and. all(abs(s(:, 2) - t(:, 2)) <= 0.0_dp), 'set_ifix, per column')
      call set_ifix(n, m, [-1, 0], 1, t, n, s, n)
      call check(all(abs(s - t) <= 0.0_dp), 'set_ifix, none')

   end subroutine test_set_ifix

   subroutine test_move_beta()
   !! With these settings, the relative steps are `h = 1e-5` (forward) and `hc = 1e-3` (central).

      real(dp), parameter :: h = 1.0e-5_dp, hc = 1.0e-3_dp, one = 1.0_dp, two = 2.0_dp

      ! Wide bounds: all checks are possible
      call move(one, 0.0_dp, two, -one, one, 111)
      call move(one, 0.0_dp, one, -one, one - hc, 111)
      call move(one, one, two, -one, one + hc, 111)
      ! The typical size of a zero parameter is given by its scale
      call move(0.0_dp, 0.0_dp, one, -two, hc/2, 111)
      call move(0.0_dp, 0.0_dp, one, 4*one, hc/4, 111)
      ! Too narrow for the central difference step
      call move(one, one - 10*h, one, -one, one - h, 11)
      call move(one, one, one + 10*h, -one, one + h, 11)
      ! Only wide enough for a single step
      call move(one, one - 1.5_dp*h, one, -one, one - h, 1)
      call move(-one, -one, -one + 1.5_dp*h, -one, -one + h, 1)
      ! Too narrow for any step
      call move(one, one - 0.5_dp*h, one, -one, one, 0)

   end subroutine test_move_beta

   subroutine move(start, lower, upper, ssf, expected, expected_interval)
   !! Check the result of `move_beta` for a single parameter.

      use odrpack_core, only: move_beta
      real(dp), intent(in) :: start, lower, upper, ssf, expected
      integer, intent(in) :: expected_interval
      real(dp) :: beta(1)
      integer :: interval(1)

      beta = start
      call move_beta(1, beta, [lower], [upper], [ssf], [1.0e-8_dp], 12, 1.0e-12_dp, interval)
      call check(interval(1) == expected_interval, 'move_beta, interval')
      call check(abs(beta(1) - expected) <= tol, 'move_beta, beta')

   end subroutine move

   subroutine test_workspace_dimensions()
   !! `workspace_dimensions` has its own formulas, which must agree with the layout of the arrays.

      use odrpack_core, only: loc_iwork, loc_rwork, workspace_dimensions
      integer, parameter :: sizes(5) = [1, 2, 3, 4, 17]
      integer :: i, j, k, l, n, m, q, np, lrwork, liwork, idx(52)
      logical :: isodr, equal

      equal = .true.
      do i = 1, 2*size(sizes)
         n = sizes((i + 1)/2)
         isodr = mod(i, 2) == 0
         do j = 1, size(sizes)
            m = sizes(j)
            do k = 1, size(sizes)
               q = sizes(k)
               do l = 1, size(sizes)
                  np = sizes(l)
                  call workspace_dimensions(n, m, q, np, isodr, lrwork, liwork)
                  ! The last location is the smallest acceptable length
                  call loc_iwork(m, q, np, &
                                 idx(1), idx(2), idx(3), idx(4), idx(5), idx(6), idx(7), idx(8), &
                                 idx(9), idx(10), idx(11), idx(12), idx(13), idx(14), idx(15), idx(16), &
                                 idx(17), idx(18), idx(19), idx(20), idx(21), idx(22), idx(23))
                  equal = equal .and. liwork == idx(23)
                  call loc_rwork(n, m, q, np, n, q, isodr, &
                                 idx(1), idx(2), idx(3), idx(4), idx(5), idx(6), idx(7), idx(8), &
                                 idx(9), idx(10), idx(11), idx(12), idx(13), idx(14), idx(15), idx(16), &
                                 idx(17), idx(18), idx(19), idx(20), idx(21), idx(22), idx(23), idx(24), &
                                 idx(25), idx(26), idx(27), idx(28), idx(29), idx(30), idx(31), idx(32), &
                                 idx(33), idx(34), idx(35), idx(36), idx(37), idx(38), idx(39), idx(40), &
                                 idx(41), idx(42), idx(43), idx(44), idx(45), idx(46), idx(47), idx(48), &
                                 idx(49), idx(50), idx(51), idx(52))
                  equal = equal .and. lrwork == idx(52)
               end do
            end do
         end do
      end do
      call check(equal, 'workspace_dimensions, layout')

   end subroutine test_workspace_dimensions

   subroutine test_check_inputs()
   !! Error codes of `check_inputs`. `odr` checks the problem size and the shapes of the arrays.

      integer, parameter :: n = 5

      ! Valid inputs, with the smallest and with the full leading dimensions
      call inputs(1, 1, [1, 1], 0, 0, 0)
      call inputs(n, n, [1, 1], 0, 0, 0)
      ! Some and all parameters fixed. A negative first element means that none is fixed
      call inputs(1, 1, [0, 1], 0, 0, 0)
      call inputs(1, 1, [-1, 0], 0, 0, 0)
      call inputs(1, 1, [0, 0], 0, 0, 10010)
      ! Zero in the last element of SCLD and STPD
      call inputs(1, 1, [1, 1], 1, 0, 30200)
      call inputs(n, 1, [1, 1], n, 0, 30200)
      call inputs(1, 1, [1, 1], 0, 1, 32000)
      call inputs(1, n, [1, 1], 0, n, 32000)
      call inputs(n, n, [1, 1], n, n, 32200)

   end subroutine test_check_inputs

   subroutine inputs(ldscld, ldstpd, ifixb, izero_scld, izero_stpd, expected)
   !! Check the code returned by `check_inputs`. The given row of the last column of `scld` and
   !! `stpd` is set to zero, unless it is 0.

      use odrpack_core, only: check_inputs
      integer, intent(in) :: ldscld, ldstpd, ifixb(2), izero_scld, izero_stpd, expected
      integer, parameter :: n = 5, m = 2
      real(dp) :: beta(2), big(2), scl(2), scld(ldscld, m), stpd(ldstpd, m)
      integer :: info

      beta = 1.0_dp
      big = huge(1.0_dp)
      scl = -1.0_dp
      scld = 1.0_dp
      stpd = 1.0_dp
      if (izero_scld > 0) scld(izero_scld, m) = 0.0_dp
      if (izero_stpd > 0) stpd(izero_stpd, m) = 0.0_dp
      ! The value on entry does not matter
      info = -1
      call check_inputs(n, m, 2, .true., .false., beta, ifixb, &
                        scl, scld, ldscld, scl, stpd, ldstpd, info, -big, big)
      call check(info == expected, 'check_inputs')

   end subroutine inputs

   subroutine test_narrow_bounds()
   !! The step does not fit between the bounds, in any direction.

      use odrpack_core, only: jac_cdiff, jac_fwdiff, odrpack_model
      integer, parameter :: n = 3, m = 1, np = 1, q = 1
      type(odrpack_model) :: model
      real(dp) :: beta(np), x(n, m), delta(n, m), xplusd(n, m), fn(n, q), stp(n), tt(1, m), &
                  wrk1(n, m, q), wrk2(n, q), wrk3(np), wrk6(n, np, q), &
                  fjacb(n, np, q), fjacd(n, m, q)
      integer :: i, info, istop, nfev

      call set_model(model)
      x(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp]
      delta = 0.0_dp
      tt = 1.0_dp
      do i = 1, 2
         beta = -1.0_dp
         xplusd = x
         fn = -x
         fjacb = 0.0_dp
         nfev = 0
         istop = -1
         info = 0
         if (i == 1) then
            call jac_cdiff(model, n, m, np, q, beta, x, delta, xplusd, [1], reshape([1], [1, 1]), 1, &
                           [0.3_dp], reshape([-1.0_dp], [1, 1]), 1, [1.0_dp], tt, 1, 10, fn, stp, &
                           wrk1, wrk2, wrk3, wrk6, fjacb, .false., fjacd, nfev, istop, info, &
                           [-1.0_dp], [-0.5_dp])
         else
            call jac_fwdiff(model, n, m, np, q, beta, x, delta, xplusd, [1], reshape([1], [1, 1]), 1, &
                            [0.9_dp], reshape([-1.0_dp], [1, 1]), 1, [1.0_dp], tt, 1, 10, fn, stp, &
                            wrk1, wrk2, wrk3, wrk6, fjacb, .false., fjacd, nfev, istop, info, &
                            [-1.0_dp], [-0.3_dp])
         end if
         call check(info == 60001 .and. istop == 0 .and. nfev == 0, 'narrow bounds')
      end do

   end subroutine test_narrow_bounds

   subroutine test_status_jacobian()
   !! Without errors, evaluating the Jacobian does not change `info`, which may already contain the
   !! reason for convergence or a previous error. The Jacobian is weighted in any case.

      use odrpack_core, only: eval_jac, odrpack_model
      integer, parameter :: n = 3, m = 1, np = 1, q = 1, codes(2) = [2, 60100]
      real(dp), parameter :: weight = 2.0_dp
      type(odrpack_model) :: model
      real(dp) :: beta(np), x(n, m), delta(n, m), xplusd(n, m), stp(n), tempret(n, 1), &
                  wrk1(n, m, q), wrk2(n, q), wrk3(np), wrk6(n, np, q), fjacb(n, np, q), fjacd(n, m, q)
      integer :: i, info, istop, k, nfev, njev

      call set_model(model)
      x(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp]
      delta = 0.0_dp
      do k = 1, size(codes)
         do i = 1, 3
            nfev = 0
            njev = 0
            istop = -1
            info = codes(k)
            ! User-supplied derivatives, central and forward differences
            call eval_jac(model, i == 1, i == 2, n, m, np, q, [2.0_dp], beta, [-1.0_dp], [1], &
                          reshape([1], [1, 1]), 1, x, delta, xplusd, reshape([-1.0_dp], [1, 1]), 1, &
                          [1.0_dp], reshape([1.0_dp], [1, 1]), 1, 12, 2*x, stp, wrk1, wrk2, wrk3, wrk6, &
                          tempret, fjacb, .true., fjacd, reshape([weight], [1, 1, 1]), 1, 1, njev, nfev, &
                          istop, info, [-10.0_dp], [10.0_dp])
            call check(info == codes(k) .and. istop == 0, 'eval_jac, status')
            call check(all(abs(fjacb(:, 1, 1) - weight*x(:, 1)) <= 1.0e-6_dp) .and. &
                       all(abs(fjacd - weight*2.0_dp) <= 1.0e-6_dp), 'eval_jac, derivatives')
         end do
      end do

   end subroutine test_status_jacobian

   subroutine test_status_start()
   !! The status on entry does not matter when checking the weights and the precision of the model.

      use odrpack_core, only: eta_fcn, fctrw, odrpack_model
      integer, parameter :: n = 3, m = 1, np = 1, q = 1
      type(odrpack_model) :: model
      real(dp) :: we(1, 1, 1), wd(1, 1, 1), we1(1, 1, 1), wrk(1, 1), wrk0(1, 1), x(n, m), eta, &
                  partmp(np), fjacd(n, m, q), f(n, q), fjacb(n, np, q), wrk7(-2:2, q), width
      integer :: i, info, istop, neta, nfev, nnzw

      we = 4.0_dp
      do i = 1, 2
         wd = merge(1.0_dp, 0.0_dp, i == 1)
         info = -1
         call fctrw(n, m, q, 1, .true., we, 1, 1, wd, 1, 1, wrk0, wrk, we1, nnzw, info)
         call check(info == merge(0, 30001, i == 1) .and. nnzw == n, 'fctrw, status')
      end do

      call set_model(model)
      x(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp]
      do i = 1, 2
         ! Wide bounds, and no distance between the bounds
         width = merge(1.0_dp, 0.0_dp, i == 1)
         nfev = 0
         istop = -1
         info = -1
         call eta_fcn(model, n, m, np, q, x, [2.0_dp], epsilon(1.0_dp), 1, partmp, 2*x, [1], &
                      reshape([1], [1, 1]), 1, istop, nfev, eta, neta, fjacd, f, fjacb, wrk7, info, &
                      [2.0_dp - width], [2.0_dp + width])
         call check(info == merge(0, 90010, i == 1) .and. istop == 0, 'eta_fcn, status')
      end do

   end subroutine test_status_start

   subroutine set_model(model)
   !! Set the model procedure.

      use odrpack_core, only: odrpack_model
      use test_core_m, only: fcn
      type(odrpack_model), intent(inout) :: model

      model%fcn => fcn

   end subroutine set_model

   subroutine check(passed, label)
   !! Report a failed check and stop.

      logical, intent(in) :: passed
      character(len=*), intent(in) :: label

      if (.not. passed) then
         write (*, *) 'failed: ', label
         error stop 'Core procedures test failed'
      end if

   end subroutine check

end program test_core
