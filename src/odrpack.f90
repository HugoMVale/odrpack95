module odrpack
!! Main driver routines for finding the weighted explicit or implicit orthogonal distance
!! regression (ODR) or ordinary linear or nonlinear least squares (OLS) solution.

   use odrpack_kinds, only: dp
   use odrpack_core, only: odrpack_model, workspace_dimensions
   use odrpack_reports, only: stop_message
   use iso_fortran_env, only: output_unit
   implicit none
   private

   public :: odr, odrpack_model, stop_message, workspace_dimensions

contains

   impure subroutine odr( &
      model, &
      n, m, q, np, &
      beta, &
      y, x, &
      delta, &
      we, wd, &
      ifixb, ifixx, &
      job, ndigit, taufac, &
      sstol, partol, maxit, &
      iprint, lunerr, lunrpt, &
      stpb, stpd, &
      sclb, scld, &
      rwork, iwork, &
      info, &
      lower, upper)
   !! Driver routine for finding the weighted explicit or implicit orthogonal distance
   !! regression (ODR) or ordinary linear or nonlinear least squares (OLS) solution.
      ! Authors:
      !   Boggs, Paul T.
      !     Applied and Computational Mathematics Division
      !     National Institute of Standards and Technology
      !     Gaithersburg, MD 20899
      !   Byrd, Richard H.
      !     Department of Computer Science
      !     University of Colorado, Boulder, CO 80309
      !   Rogers, Janet E.
      !     Applied and Computational Mathematics Division
      !     National Institute of Standards and Technology
      !     Boulder, CO 80303-3328
      !   Schnabel, Robert B.
      !     Department of Computer Science
      !     University of Colorado, Boulder, CO 80309
      !     and
      !     Applied and Computational Mathematics Division
      !     National Institute of Standards and Technology
      !     Boulder, CO 80303-3328
      ! Purpose:  REAL(wp) driver routine for finding the weighted explicit or implicit
      !   orthogonal distance regression (ODR) or ordinary linear or nonlinear least squares (OLS)
      !   solution (long call statement)
      ! Description:
      !   For details, see ODRPACK95 User's Reference Guide.
      ! References:
      !   Boggs, P. T., R. H. Byrd, J. R. Donaldson, and R. B. Schnabel (1989),
      !     "Algorithm 676 --- ODRPACK: Software for Weighted Orthogonal Distance Regression,"
      !     ACM Trans. Math. Software., 15(4):348-364.
      !       Boggs, P. T., R. H. Byrd, J. E. Rogers, and
      !   R. B. Schnabel (1992),
      !     "User's Reference Guide for ODRPACK Version 2.01,
      !     Software for Weighted Orthogonal Distance Regression,"
      !     National Institute of Standards and Technology
      !     Internal Report Number 92-4834.
      !  Boggs, P. T., R. H. Byrd, and R. B. Schnabel (1987),
      !    "A Stable and Efficient Algorithm for Nonlinear Orthogonal Distance Regression,"
      !    SIAM J. Sci. Stat. Comput., 8(6):1052-1078.

      use odrpack_kinds, only: negone, zero
      use odrpack_reports, only: print_header, print_error_inputs

      type(odrpack_model) :: model
         !! User-supplied model.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: m
         !! Number of columns of data in the independent variable.
      integer, intent(in) :: q
         !! Number of responses per observation.
      integer, intent(in) :: np
         !! Number of function parameters.
      real(dp), intent(inout) :: beta(:)
         !! Function parameters. `Shape: (np)`.
      real(dp), intent(in) :: y(:, :)
         !! Dependent variable. `Shape: (n, q)`. Unused when the model is implicit.
      real(dp), intent(in) :: x(:, :)
         !! Explanatory variable. `Shape: (n, m)`.
      real(dp), intent(inout), optional :: delta(:, :)
         !! Error in the `x` data. `Shape: (n, m)`. Initial guess on input and estimated value
         !! on output.
      real(dp), intent(in), optional, target :: we(:, :, :)
         !! `epsilon` weights. `Shape: ({1,n}, {1,q}, q)`. See p. 25.
      real(dp), intent(in), optional, target :: wd(:, :, :)
         !! `delta` weights. `Shape: ({1,n}, {1,m}, m)`. See p. 26.
      integer, intent(in), optional, target :: ifixb(:)
         !! Values designating whether the elements of `beta` are fixed at their input values
         !! or not. `Shape: (np)`.
      integer, intent(in), optional, target :: ifixx(:, :)
         !! Values designating whether the elements of `x` are fixed at their input values
         !! or not. `Shape: ({1,n}, m)`. See p. 27.
      integer, intent(in), optional :: job
         !! Variable controlling problem initialization and computational method.
      integer, intent(in), optional :: ndigit
         !! Number of accurate digits in the function results, as supplied by the user.
      real(dp), intent(in), optional :: taufac
         !! Factor used to compute the initial trust region diameter.
      real(dp), intent(in), optional :: sstol
         !! Sum-of-squares convergence stopping tolerance.
      real(dp), intent(in), optional :: partol
         !! Parameter convergence stopping tolerance.
      integer, intent(in), optional :: maxit
         !! Maximum number of iterations allowed. If zero, no iterations are done, except for
         !! implicit models, for which the default value (100) is used.
      integer, intent(in), optional :: iprint
         !! Print control variable.
      integer, intent(in), optional :: lunerr
         !! Logical unit number for error messages. Available options are:
         !!  `0`: No output.
         !!  `6`: Output to standard output.
         !!  `k /= 0,6`: Output to logical unit `k`.
      integer, intent(in), optional :: lunrpt
         !! Logical unit number for computation reports. Available options are:
         !!  `0`: No output.
         !!  `6`: Output to standard output.
         !!  `k /= 0,6`: Output to logical unit `k`.
      real(dp), intent(in), optional, target :: stpb(:)
         !! Relative step for computing finite difference derivatives with respect to `beta`.
         !! `Shape: (np)`.
      real(dp), intent(in), optional, target :: stpd(:, :)
         !! Relative step for computing finite difference derivatives with respect to `delta`.
         !! `Shape: ({1,n}, m)`. See p. 31.
      real(dp), intent(in), optional, target :: sclb(:)
      !! Scaling values for `beta`. `Shape: (np)`.
      real(dp), intent(in), optional, target :: scld(:, :)
         !! Scaling values for `delta`. `Shape: ({1,n}, m)`. See p. 32.
      real(dp), intent(inout), optional, target :: rwork(:)
         !! Real work space.
      integer, intent(inout), optional, target :: iwork(:)
         !! Integer work space.
      integer, intent(out), optional :: info
         !! Variable designating why the computations were stopped. If they were stopped during
         !! the iterations, the results returned are those of the best point found so far. Use
         !! `stop_message` to get the corresponding message.
      real(dp), intent(in), optional, target :: lower(:)
         !! Lower bound on `beta`. `Shape: (np)`.
      real(dp), intent(in), optional, target :: upper(:)
         !! Upper bound on `beta`. `Shape: (np)`.

      ! Local variables
      integer :: job_, ndigit_, maxit_, iprint_, lunerr_, lunrpt_, info_, lrwork, liwork, stat(3)
      integer, allocatable, target :: ifix_unset(:), iwork_local(:)
      integer, pointer :: ifixb_(:), ifixx_(:, :), iwork_(:)

      real(dp) :: taufac_, sstol_, partol_
      real(dp), allocatable :: tempret(:, :)
      real(dp), allocatable, target :: unset(:), lower_unset(:), upper_unset(:), rwork_local(:)
      real(dp), pointer :: rwork_(:), lower_(:), upper_(:), sclb_(:), scld_(:, :), stpb_(:), &
                           stpd_(:, :), we_(:, :, :), wd_(:, :, :)

      logical :: isodr, restart

      ! Set default values for optional scalar arguments. Except for JOB and the logical units,
      ! negative values stand for the defaults set later on.
      job_ = 0
      ndigit_ = -1
      taufac_ = negone
      sstol_ = negone
      partol_ = negone
      maxit_ = -1
      iprint_ = -1
      lunerr_ = 6
      lunrpt_ = 6
      if (present(job)) job_ = max(job, 0)
      if (present(ndigit)) ndigit_ = ndigit
      if (present(taufac)) taufac_ = taufac
      if (present(sstol)) sstol_ = sstol
      if (present(partol)) partol_ = partol
      if (present(maxit)) maxit_ = maxit
      if (present(iprint)) iprint_ = iprint
      if (present(lunerr)) lunerr_ = lunerr
      if (present(lunrpt)) lunrpt_ = lunrpt
      if (lunerr_ == 6) lunerr_ = output_unit
      if (lunrpt_ == 6) lunrpt_ = output_unit

      isodr = mod(job_, 10) <= 1
      restart = job_ >= 10000
      lrwork = 0
      liwork = 0

      ! Ensure the problem size is valid
      info_ = 0
      if (n < 1) info_ = info_ + 1000
      if (m < 1) info_ = info_ + 100
      if (np < 1 .or. np > n) info_ = info_ + 10
      if (q < 1) info_ = info_ + 1
      if (info_ /= 0) then
         info_ = info_ + 10000
         call finish_with_input_error()
         return
      end if

      ! Check that necessary arguments are passed for JOB
      if (mod(job_, 10000) >= 1000 .and. .not. present(delta)) info_ = info_ + 1000
      if (restart .and. .not. present(rwork)) info_ = info_ + 100
      if (restart .and. .not. present(iwork)) info_ = info_ + 10
      if (info_ /= 0) then
         info_ = info_ + 70000
         call finish_with_input_error()
         return
      end if

      ! Determine the size of the work arrays, and allocate those not provided by the user
      call workspace_dimensions(n, m, q, np, isodr, lrwork, liwork)
      stat = 0
      allocate (tempret(max(n, np), max(q, m)), stat=stat(1))
      if (.not. present(rwork)) allocate (rwork_local(lrwork), stat=stat(2))
      if (.not. present(iwork)) allocate (iwork_local(liwork), stat=stat(3))
      if (any(stat /= 0)) then
         info_ = 80000 + 1000*mod(stat(1), 10) + 100*mod(stat(2), 10) + 10*mod(stat(3), 10)
         call finish_with_input_error()
         return
      end if

      ! Check the shape of the array arguments
      call check_shape(size(beta) == np, 1)
      call check_shape(all(shape(y) == [n, q]), 2)
      call check_shape(all(shape(x) == [n, m]), 4)
      if (present(delta)) call check_shape(all(shape(delta) == [n, m]), 8)
      if (present(we)) call check_shape(any(size(we, 1) == [1, n]) .and. &
                                        any(size(we, 2) == [1, q]) .and. size(we, 3) == q, 16)
      if (present(wd)) call check_shape(any(size(wd, 1) == [1, n]) .and. &
                                        any(size(wd, 2) == [1, m]) .and. size(wd, 3) == m, 32)
      if (present(ifixb)) call check_shape(size(ifixb) == np, 64)
      if (present(ifixx)) call check_shape(any(size(ifixx, 1) == [1, n]) .and. &
                                           size(ifixx, 2) == m, 128)
      if (present(stpb)) call check_shape(size(stpb) == np, 256)
      if (present(stpd)) call check_shape(any(size(stpd, 1) == [1, n]) .and. &
                                          size(stpd, 2) == m, 512)
      if (present(sclb)) call check_shape(size(sclb) == np, 1024)
      if (present(scld)) call check_shape(any(size(scld, 1) == [1, n]) .and. &
                                          size(scld, 2) == m, 2048)
      if (present(rwork)) call check_shape(size(rwork) == lrwork, 4096)
      if (present(iwork)) call check_shape(size(iwork) == liwork, 8192)
      if (present(upper)) call check_shape(size(upper) == np, 16384)
      if (present(lower)) call check_shape(size(lower) == np, 32768)
      if (info_ /= 0) then
         info_ = info_ + 100000
         call finish_with_input_error()
         return
      end if

      ! Set default values for optional array arguments. A negative first element means that the
      ! argument was not given.
      allocate (unset(max(np, m, q)), ifix_unset(max(np, m)), lower_unset(np), upper_unset(np))
      unset = negone
      ifix_unset = 1
      ifix_unset(1) = -1
      lower_unset = -huge(zero)
      upper_unset = huge(zero)

      we_(1:1, 1:1, 1:q) => unset(1:q)
      wd_(1:1, 1:1, 1:m) => unset(1:m)
      ifixb_ => ifix_unset(1:np)
      ifixx_(1:1, 1:m) => ifix_unset(1:m)
      stpb_ => unset(1:np)
      stpd_(1:1, 1:m) => unset(1:m)
      sclb_ => unset(1:np)
      scld_(1:1, 1:m) => unset(1:m)
      lower_ => lower_unset
      upper_ => upper_unset
      if (present(we)) we_ => we
      if (present(wd)) wd_ => wd
      if (present(ifixb)) ifixb_ => ifixb
      if (present(ifixx)) ifixx_ => ifixx
      if (present(stpb)) stpb_ => stpb
      if (present(stpd)) stpd_ => stpd
      if (present(sclb)) sclb_ => sclb
      if (present(scld)) scld_ => scld
      if (present(lower)) lower_ => lower
      if (present(upper)) upper_ => upper

      ! Set up the work arrays
      if (present(rwork)) then
         rwork_ => rwork
      else
         rwork_ => rwork_local
      end if
      if (present(iwork)) then
         iwork_ => iwork
      else
         iwork_ => iwork_local
      end if
      if (.not. restart) then
         rwork_ = zero
         iwork_ = 0
         if (present(delta)) rwork_(1:n*m) = reshape(delta, [n*m])
      end if

      ! Call the driver routine
      call odrdrive( &
         model, &
         n, m, np, q, &
         beta, y, x, &
         we_, size(we_, 1), size(we_, 2), &
         wd_, size(wd_, 1), size(wd_, 2), &
         ifixb_, ifixx_, size(ifixx_, 1), &
         job_, ndigit_, taufac_, &
         sstol_, partol_, maxit_, &
         iprint_, lunerr_, lunrpt_, &
         stpb_, stpd_, size(stpd_, 1), &
         sclb_, scld_, size(scld_, 1), &
         rwork_, lrwork, tempret, iwork_, liwork, &
         info_, &
         lower_, upper_)

      if (present(delta)) delta = reshape(rwork_(1:n*m), [n, m])
      if (present(info)) info = info_

   contains

      subroutine check_shape(valid, code)
      !! Add `code` to `info_` if the shape of an argument is not valid.

         logical, intent(in) :: valid
            !! Variable designating whether the shape is valid (`.true.`) or not (`.false.`).
         integer, intent(in) :: code
            !! Power of two identifying the argument.

         if (.not. valid) info_ = info_ + code

      end subroutine check_shape

      impure subroutine finish_with_input_error()
      !! Print the error messages for `info_`, if desired, and return its value to the user.

         integer :: d(5), k
         logical :: head

         if (lunerr_ /= 0 .and. iprint_ /= 0) then
            ! Codes for invalid shapes are not made of digits
            d = 0
            if (info_ < 100000) d = [(mod(info_/10**(5 - k), 10), k=1, 5)]
            head = .true.
            call print_header(head, lunerr_)
            ! The leading dimensions are not used for the errors found here
            call print_error_inputs( &
               lunerr_, info_, d(1), d(2), d(3), d(4), d(5), &
               n, m, q, &
               1, 1, 1, 1, 1, 1, &
               lrwork, liwork)
         end if
         if (present(info)) info = info_

      end subroutine finish_with_input_error

   end subroutine odr

   impure subroutine odrdrive( &
      model, n, m, np, q, beta, y, x, &
      we, ldwe, ld2we, wd, ldwd, ld2wd, ifixb, ifixx, ldifx, &
      job, ndigit, taufac, sstol, partol, maxit, iprint, lunerr, lunrpt, &
      stpb, stpd, ldstpd, sclb, scld, ldscld, &
      rwork, lrwork, tempret, iwork, liwork, &
      info, lower, upper)
   !! Driver routine for finding the weighted explicit or implicit orthogonal distance
   !! regression (ODR) or ordinary linear or nonlinear least squares (OLS) solution.

      use odrpack_kinds, only: zero, one, three

      type(odrpack_model) :: model
         !! User-supplied model.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: m
         !! Number of columns of data in the independent variable.
      integer, intent(in) :: np
         !! Number of function parameters.
      integer, intent(in) :: q
         !! Number of responses per observation.
      real(dp), intent(inout) :: beta(np)
         !! Function parameters.
      real(dp), intent(in) :: y(n, q)
         !! Dependent variable. Unused when the model is implicit.
      real(dp), intent(in) :: x(n, m)
         !! Independent variable.
      real(dp), intent(inout) :: we(ldwe, ld2we, q)
         !! `epsilon` weights.
      integer, intent(in) :: ldwe
         !! Leading dimension of array `we`.
      integer, intent(in) :: ld2we
         !! Second dimension of array `we`.
      real(dp), intent(in) :: wd(ldwd, ld2wd, m)
         !! `delta` weights.
      integer, intent(in) :: ldwd
         !! Leading dimension of array `wd`.
      integer, intent(in) :: ld2wd
         !! Second dimension of array `wd`.
      integer, intent(in) :: ifixb(np)
         !! Values designating whether the elements of `beta` are fixed at their input
         !! values or not.
      integer, intent(in) :: ifixx(ldifx, m)
         !! Values designating whether the elements of `x` are fixed at their input values
         !! or not.
      integer, intent(in) :: ldifx
         !! Leading dimension of array `ifixx`.
      integer, intent(inout) :: job
         !! Variable controlling problem initialization and computational method.
      integer, intent(in) :: ndigit
         !! Number of accurate digits in the function results, as supplied by the user.
      real(dp), intent(in) :: taufac
         !! Factor used to compute the initial trust region diameter.
      real(dp), intent(in) :: sstol
         !! Sum-of-squares convergence stopping tolerance.
      real(dp), intent(in) :: partol
         !! User-supplied parameter convergence stopping tolerance.
      integer, intent(in) :: maxit
         !! Maximum number of iterations allowed.
      integer, intent(in) :: iprint
         !! Print control variables.
      integer, intent(in) :: lunerr
         !! Logical unit number used for error messages.
      integer, intent(in) :: lunrpt
         !! Logical unit number used for computation reports.
      real(dp), intent(in) :: stpb(np)
         !! Relative step for computing finite difference derivatives with respect to `beta`.
      real(dp), intent(in) :: stpd(ldstpd, m)
         !! Relative step for computing finite difference derivatives with respect to `delta`.
      integer, intent(in) :: ldstpd
         !! Leading dimension of array `stpd`.
      real(dp), intent(in) :: sclb(np)
         !! Scaling values for `beta`.
      real(dp), intent(in) :: scld(ldscld, m)
         !! Scaling value for `delta`.
      integer, intent(in) :: ldscld
         !! Leading dimension of array `scld`.
      real(dp), intent(inout) :: rwork(lrwork)
         !! Real work space.
      integer, intent(in) :: lrwork
         !! Length of vector `rwork`.
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.
      integer, intent(inout) :: iwork(liwork)
         !! Integer work space.
      integer, intent(in) :: liwork
         !! Length of vector `iwork`.
      integer, intent(out) :: info
         !! Variable designating why the computations were stopped.
      real(dp), intent(in) :: lower(np)
         !! Lower bound on `beta`.
      real(dp), intent(in) :: upper(np)
         !! Upper bound on `beta`.

      ! Local scalars
      real(dp), parameter :: pcheck = 1.0E3_dp, pstart = 1.0E1_dp, pfac = 1.0E1_dp
      real(dp) :: cnvtol, tstimp
      integer :: iprnti, ipr1, ipr2, ipr2f, ipr3, jobi, job1, job2, job3, &
                 maxiti, maxit1
      logical :: done, firstitr, head, implicit, printpen

      ! Local arrays
      real(dp) :: penalty(1, 1, 1)

      ! Variable Definitions (alphabetically)
      !  CNVTOL:    The convergence tolerance for implicit models.
      !  DONE:      The variable designating whether the inplicit solution has been found (TRUE)
      !             or not (FALSE).
      !  FIRSTITR:  The variable designating whether this is the first iteration (TRUE)
      !             or not (FALSE).
      !  HEAD:      The variable designating whether the heading is to be printed (TRUE)
      !             or not (FALSE).
      !  IMPLICIT:  The variable designating whether the solution is by implicit ODR (TRUE)
      !             or explicit ODR (FALSE).
      !  IPRNTI:    The print control variables.
      !  IPR1:      The 1st digit of the print control variable.
      !  IPR2:      The 2nd digit of the print control variable.
      !  IPR3:      The 3rd digit of the print control variable.
      !  IPR4:      The 4th digit of the print control variable.
      !  JOBI:      The variable controling problem initialization and computational method.
      !  JOB1:      The 1st digit of the variable JOB.
      !  JOB2:      The 2nd digit of the variable JOB.
      !  JOB3:      The 3rd digit of the variable JOB.
      !  MAXITI:    For implicit models, the number of iterations allowed for the current penalty
      !             parameter value.
      !  MAXIT1:    For implicit models, the number of iterations allowed for the next penalty
      !             parameter value.
      !  PENALTY:   The penalty parameter for an implicit model.
      !  PRINTPEN:  The value designating whether the penalty parameter is to be printed in the
      !             iteration report (TRUE) or not (FALSE).
      !  TSTIMP:    The relative change in the parameters between the initial values and the solution.

      implicit = mod(job, 10) == 1
      firstitr = .true.
      head = .true.
      printpen = .false.

      if (implicit) then
         !  Set up for implicit problem
         if (iprint >= 0) then
            ipr1 = mod(iprint, 10000)/1000
            ipr2 = mod(iprint, 1000)/100
            ipr2f = mod(iprint, 100)/10
            ipr3 = mod(iprint, 10)
         else
            ipr1 = 2
            ipr2 = 0
            ipr2f = 0
            ipr3 = 1
         end if
         iprnti = ipr1*1000 + ipr2*100 + ipr2f*10

         job3 = mod(job, 1000)/100
         job2 = mod(job, 100)/10
         job1 = mod(job, 10)
         jobi = job

         if (we(1, 1, 1) <= zero) then
            penalty(1, 1, 1) = -pstart
         else
            penalty(1, 1, 1) = -we(1, 1, 1)
         end if

         if (partol < zero) then
            cnvtol = epsilon(zero)**(one/three)
         else
            cnvtol = min(partol, one)
         end if

         if (maxit >= 1) then
            maxiti = maxit
         else
            maxiti = 100
         end if

         done = maxiti == 0
         printpen = .true.

         do while (.true.)

            call odrstart( &
               head, firstitr, printpen, &
               model, n, m, np, q, beta, y, x, &
               penalty, 1, 1, wd, ldwd, ld2wd, ifixb, ifixx, ldifx, &
               jobi, ndigit, taufac, sstol, cnvtol, maxiti, &
               iprnti, ipr3, lunerr, lunrpt, &
               stpb, stpd, ldstpd, sclb, scld, ldscld, &
               rwork, lrwork, tempret, iwork, liwork, &
               maxit1, tstimp, info, lower, upper)

            ! Stop if an error occurred or the user has stopped the computations. In the case of
            ! numerical errors (INFO=6XXXX), the next penalty parameter value may still succeed,
            ! unless the finite difference steps do not fit between the bounds (INFO=60001).
            if (done .or. (info >= 10000 .and. info/10000 /= 6) .or. info == 60001) then
               return
            else
               done = maxit1 <= 0 .or. (abs(penalty(1, 1, 1)) >= pcheck .and. tstimp <= cnvtol)
            end if

            if (done) then
               ! Error codes must not be altered
               if (info < 10000) then
                  if (tstimp <= cnvtol) then
                     info = (info/10)*10 + 2
                  else
                     info = (info/10)*10 + 4
                  end if
               end if
               jobi = 10000 + 1000 + job3*100 + job2*10 + job1
               maxiti = 0
               iprnti = ipr3
            else
               printpen = .true.
               penalty(1, 1, 1) = pfac*penalty(1, 1, 1)
               jobi = 10000 + 1000 + 000 + job2*10 + job1
               maxiti = maxit1
               iprnti = 0000 + ipr2*100 + ipr2f*10
            end if

         end do

      else
         ! Explicit problem
         call odrstart( &
            head, firstitr, printpen, &
            model, n, m, np, q, beta, y, x, &
            we, ldwe, ld2we, wd, ldwd, ld2wd, ifixb, ifixx, ldifx, &
            job, ndigit, taufac, sstol, partol, maxit, &
            iprint, 0, lunerr, lunrpt, &
            stpb, stpd, ldstpd, sclb, scld, ldscld, &
            rwork, lrwork, tempret, iwork, liwork, &
            maxit1, tstimp, info, lower, upper)
      end if

   end subroutine odrdrive

   impure subroutine odrstart( &
      head, firstitr, printpen, &
      model, n, m, np, q, beta, y, x, &
      we, ldwe, ld2we, wd, ldwd, ld2wd, ifixb, ifixx, ldifx, &
      job, ndigit, taufac, sstol, partol, maxit, &
      iprint, iprstop, lunerr, lunrpt, &
      stpb, stpd, ldstpd, sclb, scld, ldscld, &
      rwork, lrwork, tempret, iwork, liwork, &
      maxit1, tstimp, info, lower, upper)
   !! Perform error checking and initialization, and begin procedure for performing orthogonal
   !! distance regression (ODR) or ordinary linear or nonlinear least squares (OLS).

      use odrpack_kinds, only: zero, one, ten, p5 => half
      use odrpack_core, only: check_inputs, check_jac, derstep, eta_fcn, fctrw, &
                              init_work, loc_iwork, loc_rwork, move_beta, pack_vec, &
                              select_row, set_flags, scale_mat, unpack_vec
      use odrpack_reports, only: print_errors
      use blas_interfaces, only: ddot

      logical, intent(inout) :: head
         !! Variable designating whether the heading is to be printed (`.true.`)
         !! or not (`.false.`).
      logical, intent(inout) :: firstitr
         !! Variable designating whether this is the first iteration (`.true.`)
         !! or not (`.false.`).
      logical, intent(inout) :: printpen
         !! Variable designating whether the penalty parameter is to be printed in the
         !! iteration report (`.true.`) or not (`.false.`).
      type(odrpack_model) :: model
         !! User-supplied model.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: m
         !! Number of columns of data in the explanatory variable.
      integer, intent(in) :: np
         !! Number of function parameters.
      integer, intent(in) :: q
         !! Number of responses per observation.
      real(dp), intent(inout) :: beta(np)
         !! Function parameters.
      real(dp), intent(in) :: y(n, q)
         !! Dependent variable. Unused when the model is implicit.
      real(dp), intent(in) :: x(n, m)
         !! Explanatory variable.
      real(dp), intent(inout) :: we(ldwe, ld2we, q)
         !! `epsilon` weights.
      integer, intent(in) :: ldwe
         !! Leading dimension of array `we`.
      integer, intent(in) :: ld2we
         !! Second dimension of array `we`.
      real(dp), intent(in) :: wd(ldwd, ld2wd, m)
         !! `delta` weights.
      integer, intent(in) :: ldwd
         !! Leading dimension of array `wd`.
      integer, intent(in) :: ld2wd
         !! Second dimension of array `wd`.
      integer, intent(in) :: ifixb(np)
         !! Values designating whether the elements of `beta` are fixed at their input
         !! values or not.
      integer, intent(in) :: ifixx(ldifx, m)
         !! Values designating whether the elements of `x` are fixed at their input
         !! values or not.
      integer, intent(in) :: ldifx
         !! Leading dimension of array `ifixx`.
      integer, intent(inout) :: job
         !! Variable controlling problem initialization and computational method.
      integer, intent(in) :: ndigit
         !! Number of accurate digits in the function results, as supplied by the user.
      real(dp), intent(in) :: taufac
         !! Factor used to compute the initial trust region diameter.
      real(dp), intent(in) :: sstol
         !! Sum-of-squares convergence stopping tolerance.
      real(dp), intent(in) :: partol
         !! Parameter convergence stopping tolerance.
      integer, intent(in) :: maxit
         !! Maximum number of iterations allowed.
      integer, intent(in) :: iprint
         !! Print control variable.
      integer, intent(in) :: iprstop
         !! Print control variable for the final summary when the computations are stopped in
         !! function evaluation, used if the final summary is not requested by `iprint`. Error
         !! messages are printed if this or `iprint` is nonzero.
      integer, intent(in) :: lunerr
         !! Logical unit number used for error messages.
      integer, intent(in) :: lunrpt
         !! Logical unit number used for computation reports.
      real(dp), intent(in) :: stpb(np)
         !! Step size for finite difference derivatives with respect to `beta`.
      real(dp), intent(in) :: stpd(ldstpd, m)
         !! Step size for finite difference derivatives with respect to `delta`.
      integer, intent(in) :: ldstpd
         !! Leading dimension of array `stpd`.
      real(dp), intent(in) :: sclb(np)
         !! Scaling values for `beta`.
      real(dp), intent(in) :: scld(ldscld, m)
         !! Scaling values for `delta`.
      integer, intent(in) :: ldscld
         !! Leading dimension of array `scld`.
      real(dp), intent(inout), target :: rwork(lrwork)
         !! Real work space.
      integer, intent(in) :: lrwork
         !! Length of array `rwork`.
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.
      integer, intent(inout) :: iwork(liwork)
         !! Integer work space.
      integer, intent(in) :: liwork
         !! Length of array `iwork`.
      integer, intent(out) :: maxit1
         !! For implicit models, the iterations allowed for the next penalty parameter value.
      real(dp), intent(out) :: tstimp
         !! Relative change in the parameters between the initial values and the solution.
      integer, intent(inout) :: info
         !! Variable designating why the computations were stopped.
      real(dp), intent(in) :: lower(np)
         !! Lower bound for `beta`.
      real(dp), intent(in) :: upper(np)
         !! Upper bound for `beta`.

      ! Local scalars
      real(dp) :: epsmac, eta
      integer :: actrsi, alphai, betaci, betani, betasi, beta0i, boundi, deltai, &
                 deltani, deltasi, diffi, epsmaci, etai, fi, fjacbi, fjacdi, fni, fsi, &
                 idfi, int2i, iprini, iranki, istop, istopi, jobi, jpvti, k, &
                 ldtti, liwkmin, loweri, luneri, lunrpi, lrwkmin, lwrk, maxiti, msgb, &
                 msgd, neta, netai, nfev, nfevi, niteri, njev, njevi, nnzw, nnzwi, &
                 npp, nppi, nrow, nrowi, ntol, ntoli, olmavgi, omegai, partoli, pnormi, &
                 prersi, qrauxi, rcondi, rnormsi, rvari, sdi, si, ssfi, ssi, sstoli, &
                 taufaci, taui, ti, tti, ui, upperi, vcvi, we1i, wrk1i, wrk2i, wrk3i, &
                 wrk4i, wrk5i, wrk6i, wrk7i, wrki, wssi, wssdeli, wssepsi, xplusdi
      logical :: anajac, cdjac, chkjac, dovcv, implicit, initd, isodr, redoj, restart

      ! Local arrays
      real(dp) :: betaj(np)
      integer :: interval(np)
      real(dp), pointer :: beta0_(:), delta_(:, :), f_(:, :), fn_(:, :), fs_(:, :), &
                           ssf_(:), we1_(:, :, :), wrk1_(:, :, :), wrk6_(:, :, :), &
                           xplusd_(:, :)

      ! Variable Definitions (alphabetically)
      !  ACTRSI:   The location in array work of variable ACTRS.
      !  ALPHAI:   The location in array work of variable ALPHA.
      !  ANAJAC:   The variable designating whether the Jacobians are computed by finite
      !            differences (FALSE) or not (TRUE).
      !  BETACI:   The starting location in array RWORK of array BETAC.
      !  BETAJ:    The parameters to use in the derivative checking algorithm.
      !  BETANI:   The starting location in array RWORK of array BETAN.
      !  BETASI:   The starting location in array RWORK of array BETAS.
      !  BETA0I:   The starting location in array RWORK of array BETA0.
      !  CDJAC:    The variable designating whether the Jacobians are computed by central
      !            differences (TRUE) or forward differences (FALSE).
      !  CHKJAC:   The variable designating whether the user supplied Jacobians are to be
      !            checked (TRUE) or not (FALSE).
      !  DELTAI:   The starting location in array RWORK of array DELTA.
      !  DELTANI:  The starting location in array RWORK of array DELTAN.
      !  DELTASI:  The starting location in array RWORK of array DELTAS.
      !  DIFFI:    The starting location in array RWORK of array DIFF.
      !  DOVCV:    The variable designating whether the covariance matrix is to be computed
      !            (TRUE) or not (FALSE).
      !  EPSMACI:  The location in array RWORK of variable EPSMAC.
      !  ETA:      The relative noise in the function results.
      !  ETAI:     The location in array RWORK of variable ETA.
      !  FI:       The starting location in array RWORK of array F.
      !  FJACBI:   The starting location in array RWORK of array FJACB.
      !  FJACDI:   The starting location in array RWORK of array FJACD.
      !  FNI:      The starting location in array RWORK of array FN.
      !  FSI:      The starting location in array RWORK of array FS.
      !  IDFI:     The location in array iwork of variable IDF.
      !  IMPLICIT: The variable designating whether the solution is by implicit ODR (TRUE)
      !            or explicit ODR (FALSE).
      !  INITD:    The variable designating whether DELTA is to be initialized to zero (TRUE)
      !            or to the values in the first N by M elements of array RWORK (FALSE).
      !  INT2I:    The location in array IWORK of variable INT2.
      !  INTERVAL: Specifies which checks can be performed when checking derivatives based on the
      !            interval of the bound constraints.
      !  IPRINTI:  The location in array iwork of variable IPRINT.
      !  IRANKI:   The location in array IWORK of variable IRANK.
      !  ISODR:    The variable designating whether the solution is by ODR (TRUE)
      !            or by OLS (FALSE).
      !  ISTOP:    The variable designating whether there are problems computing the function
      !            at the current BETA and DELTA.
      !  ISTOPI:   The location in array IWORK of variable ISTOP.
      !  JOBI:     The location in array IWORK of variable JOB.
      !  JPVTI:    The starting location in array IWORK of array JPVT.
      !  K:        An index variable.
      !  LDTT:     The leading dimension of array TT.
      !  LDTTI:    The location in array IWORK of variable LDTT.
      !  LIWKMIN:  The minimum acceptable length of array IWORK.
      !  LUNERRI:  The location in array IWORK of variable LUNERR.
      !  LUNRPTI:  The location in array IWORK of variable LUNRPT.
      !  LRWKMIN:  The minimum acceptable length of array RWORK.
      !  LWRK:     The length of vector WRK.
      !  MAXITI:   The location in array IWORK of variable MAXIT.
      !  MSGB:     The starting location in array IWORK of array MSGB.
      !  MSGD:     The starting location in ARRAY IWORK of array MSGD.
      !  NETA:     The number of accurate digits in the function results.
      !  NETAI:    The location in array IWORK of variable NETA.
      !  NFEV:     The number of function evaluations.
      !  NFEVI:    The location in array IWORK of variable NFEV.
      !  NITERI:   The location in array IWORK of variable NITER.
      !  NJEV:     The number of Jacobian evaluations.
      !  NJEVI:    The location in array IWORK of variable NJEV.
      !  NNZW:     The number of nonzero observational error weights.
      !  NNZWI:    The location in array IWORK of variable NNZW.
      !  NPP:      The number of function parameters being estimated.
      !  NPPI:     The location in array IWORK of variable NPP.
      !  NROW:     The row number at which the derivative is to be checked.
      !  NROWI:    The location in array IWORK of variable NROW.
      !  NTOL:     The number of digits of agreement required between the numerical derivatives
      !            and the user supplied derivatives, set by DJCK.
      !  NTOLI:    The location in array IWORK of variable NTOL.
      !  OLMAVGI:  The location in array RWORK of variable OLMAVG.
      !  OMEGAI:   The starting location in array RWORK of array OMEGA.
      !  PARTOLI:  The location in array RWORK of variable PARTOL.
      !  PNORM:    The norm of the scaled estimated parameters.
      !  PNORMI:   The location in array RWORK of variable PNORM.
      !  PRERSI:   The location in array RWORK of variable PRERS.
      !  QRAUXI:   The starting location in array RWORK of array QRAUX.
      !  RCONDI:   The location in array RWORK of variable RCOND.
      !  REDOJ:    The variable designating whether the Jacobian matrix is to be recomputed for
      !            the computation of the covariance matrix (TRUE) or not (FALSE).
      !  RESTART:  The variable designating whether the call is a restart (TRUE) or not (FALSE).
      !  RNORMSI:  The location in array RWORK of variable RNORMS.
      !  RVARI:    The location in array RWORK of variable RVAR.
      !  SDI:      The starting location in array RWORK of array SD.
      !  SI:       The starting location in array RWORK of array S.
      !  SSFI:     The starting location in array RWORK of array SSF.
      !  SSI:      The starting location in array RWORK of array SS.
      !  SSTOLI:   The location in array RWORK of variable SSTOL.
      !  TAUFACI:  The location in array RWORK of variable TAUFAC.
      !  TAUI:     The location in array RWORK of variable TAU.
      !  TI:       The starting location in array RWORK of array T.
      !  TTI:      The starting location in array RWORK of array TT.
      !  UI:       The starting location in array RWORK of array U.
      !  VCVI:     The starting location in array RWORK of array VCV.
      !  WE1I:     The starting location in array RWORK of array WE1.
      !  WRKI:     The starting location in array RWORK of array WRK, equivalenced to WRK1 and WRK2.
      !  WRK1I:    The starting location in array RWORK of array WRK1.
      !  WRK2I:    The starting location in array RWORK of array WRK2.
      !  WRK3I:    The starting location in array RWORK of array WRK3.
      !  WRK4I:    The starting location in array RWORK of array WRK4.
      !  WRK5I:    The starting location in array RWORK of array WRK5.
      !  WRK6I:    The starting location in array RWORK of array WRK6.
      !  WRK7I:    The starting location in array RWORK of array WRK7.
      !  WSSI:     The location in array RWORK of variable WSS.
      !  WSSDELI:  The location in array RWORK of variable WSSDEL.
      !  WSSEPSI:  The location in array RWORK of variable WSSEPS.
      !  XPLUSDI:  The starting location in array RWORK of array XPLUSD.

      ! Initialize necessary variables
      call set_flags(job, restart, initd, dovcv, redoj, anajac, cdjac, chkjac, isodr, implicit)

      ! Get starting locations within integer workspace
      call loc_iwork(m, q, np, &
                     msgb, msgd, jpvti, istopi, &
                     nnzwi, nppi, idfi, &
                     jobi, iprini, luneri, lunrpi, &
                     nrowi, ntoli, netai, &
                     maxiti, niteri, nfevi, njevi, int2i, iranki, ldtti, &
                     boundi, liwkmin)

      ! Get starting locations within REAL work space
      call loc_rwork(n, m, q, np, ldwe, ld2we, isodr, &
                     deltai, fi, xplusdi, fni, sdi, vcvi, &
                     rvari, wssi, wssdeli, wssepsi, rcondi, etai, &
                     olmavgi, taui, alphai, actrsi, pnormi, rnormsi, prersi, &
                     partoli, sstoli, taufaci, epsmaci, &
                     beta0i, betaci, betasi, betani, si, ssi, ssfi, qrauxi, ui, &
                     fsi, fjacbi, we1i, diffi, &
                     deltasi, deltani, ti, tti, omegai, fjacdi, &
                     wrk1i, wrk2i, wrk3i, wrk4i, wrk5i, wrk6i, wrk7i, &
                     loweri, upperi, lrwkmin)

      if (isodr) then
         wrki = wrk1i
         lwrk = n*m*q + n*q
      else
         wrki = wrk2i
         lwrk = n*q
      end if

      ! Get subarray views
      beta0_(1:np) => rwork(beta0i:beta0i + np - 1)
      ssf_(1:np) => rwork(ssfi:ssfi + np - 1)
      f_(1:n, 1:q) => rwork(fi:fi + n*q - 1)
      fn_(1:n, 1:q) => rwork(fni:fni + n*q - 1)
      fs_(1:n, 1:q) => rwork(fsi:fsi + n*q - 1)
      xplusd_(1:n, 1:m) => rwork(xplusdi:xplusdi + n*m - 1)
      delta_(1:n, 1:m) => rwork(deltai:deltai + n*m - 1)
      wrk1_(1:n, 1:m, 1:q) => rwork(wrk1i:wrk1i + n*m*q - 1)
      wrk6_(1:n, 1:np, 1:q) => rwork(wrk6i:wrk6i + n*np*q - 1)
      we1_(1:ldwe, 1:ld2we, 1:q) => rwork(we1i:we1i + ldwe*ld2we*q - 1)

      ! Update the penalty parameters
      ! (WE(1,1,1) is not a user supplied array in this case)
      if (restart .and. implicit) then
         we(1, 1, 1) = max(rwork(we1i)**2, abs(we(1, 1, 1)))
         rwork(we1i) = -sqrt(abs(we(1, 1, 1)))
      end if

      if (restart) then

         ! Reset maximum number of iterations
         if (maxit >= 0) then
            iwork(maxiti) = iwork(niteri) + maxit
         else
            iwork(maxiti) = iwork(niteri) + 10
         end if

         if (iwork(niteri) < iwork(maxiti)) then
            info = 0
         end if

         if (job >= 0) iwork(jobi) = job
         if (iprint >= 0) iwork(iprini) = iprint
         if (partol >= zero .and. partol < one) rwork(partoli) = partol
         if (sstol >= zero .and. sstol < one) rwork(sstoli) = sstol

         rwork(olmavgi) = rwork(olmavgi)*iwork(niteri)

         if (implicit) then
            f_ = fn_
         else
            f_ = fn_ - y
         end if

         call scale_mat(n, q, we1_, ldwe, ld2we, f_, tempret(1:n, 1:q))
         f_ = tempret(1:n, 1:q)

         rwork(wssepsi) = sum(f_**2)
         rwork(wssi) = rwork(wssepsi) + rwork(wssdeli)

      else

         ! The block is left as soon as an error is found
         initialization: block

            ! Perform error checking
            info = 0
            call check_inputs(n, m, np, q, &
                              isodr, anajac, &
                              beta, ifixb, &
                              ldifx, ldscld, ldstpd, ldwe, ld2we, ldwd, ld2wd, &
                              lrwork, lrwkmin, liwork, liwkmin, &
                              sclb, scld, stpb, stpd, &
                              info, &
                              lower, upper)
            if (info > 0) then
               exit initialization
            end if

            ! Initialize work vectors as necessary
            rwork(n*m + n*q + 1:lrwork) = zero
            iwork = 0
            call init_work(n, m, np, &
                           rwork, lrwork, iwork, liwork, &
                           x, ifixx, ldifx, scld, ldscld, &
                           beta, sclb, &
                           sstol, partol, maxit, taufac, &
                           job, iprint, lunerr, lunrpt, &
                           lower, upper, &
                           epsmaci, sstoli, partoli, maxiti, taufaci, &
                           jobi, iprini, luneri, lunrpi, &
                           ssfi, tti, ldtti, deltai, &
                           loweri, upperi, boundi)

            iwork(msgb) = -1
            iwork(msgd) = -1
            rwork(taui) = -rwork(taufaci)

            ! Set up for parameter estimation
            ! Pull BETA's to be estimated and corresponding scale values
            ! and store in RWORK(BETACI) and RWORK(SSI), respectively
            call pack_vec(np, iwork(nppi), rwork(betaci), beta, ifixb)
            call pack_vec(np, iwork(nppi), rwork(ssi), rwork(ssfi), ifixb)
            npp = iwork(nppi)

            ! Check that WD is positive definite and WE is positive semidefinite,
            ! saving factorization of WE, and counting number of nonzero weights
            call fctrw(n, m, q, npp, &
                       isodr, &
                       we, ldwe, ld2we, wd, ldwd, ld2wd, &
                       rwork(wrk2i), rwork(wrk4i), &
                       rwork(we1i), nnzw, info)
            iwork(nnzwi) = nnzw

            if (info /= 0) then
               exit initialization
            end if

            ! Evaluate the predicted values and weighted EPSILONS at the starting point
            call unpack_vec(np, rwork(betaci), beta, ifixb)
            xplusd_ = x + delta_

            istop = 0
            call model%fcn(n, m, q, np, ldifx, beta, xplusd_, ifixb, ifixx, 002, &
                           fn_, wrk6_, wrk1_, istop, model%data)
            iwork(istopi) = istop

            if (istop == 0) then
               iwork(nfevi) = iwork(nfevi) + 1
               if (implicit) then
                  f_ = fn_
               else
                  f_ = fn_ - y
               end if
               call scale_mat(n, q, we1_, ldwe, ld2we, f_, tempret(1:n, 1:q))
               f_ = tempret(1:n, 1:q)
            else
               info = 52000
               exit initialization
            end if

            ! Compute norm of the initial estimates
            call scale_mat(npp, 1, rwork(ssi:ssi + npp - 1), &
                           npp, 1, rwork(betaci:betaci + npp - 1), tempret(1:npp, 1:1))
            rwork(wrki:wrki + npp - 1) = tempret(1:npp, 1)

            if (isodr) then
               call scale_mat(n, m, rwork(tti:tti + iwork(ldtti)*1*m - 1), &
                              iwork(ldtti), 1, delta_, tempret(1:n, 1:m))
               rwork(wrki + npp:wrki + npp + n*m - 1) = reshape(tempret(1:n, 1:m), [n*m])
               rwork(pnormi) = norm2(rwork(wrki:wrki + npp + n*m - 1))
            else
               rwork(pnormi) = norm2(rwork(wrki:wrki + npp - 1))
            end if

            ! Compute sum of squares of the weighted EPSILONS and weighted DELTAS
            rwork(wssepsi) = sum(f_**2)
            if (isodr) then
               call scale_mat(n, m, wd, ldwd, ld2wd, delta_, tempret(1:n, 1:m))
               rwork(wrki:wrki + n*m - 1) = reshape(tempret(1:n, 1:m), [n*m])
               rwork(wssdeli) = ddot(n*m, rwork(deltai), 1, rwork(wrki), 1)
            else
               rwork(wssdeli) = zero
            end if
            rwork(wssi) = rwork(wssepsi) + rwork(wssdeli)

            ! Select first row of X + DELTA that contains no zeros
            nrow = -1
            call select_row(n, m, rwork(xplusdi), nrow)
            iwork(nrowi) = nrow

            ! Set number of good digits in function results
            epsmac = rwork(epsmaci)
            if (ndigit < 2) then
               iwork(netai) = -1
               nfev = iwork(nfevi)
               call eta_fcn(model, &
                            n, m, np, q, &
                            rwork(xplusdi), beta, epsmac, nrow, &
                            rwork(betani), rwork(fni), &
                            ifixb, ifixx, ldifx, &
                            istop, nfev, eta, neta, &
                            rwork(wrk1i), rwork(wrk2i), rwork(wrk6i), rwork(wrk7i), &
                            info, &
                            lower, upper)
               iwork(istopi) = istop
               iwork(nfevi) = nfev
               if (istop /= 0 .or. info /= 0) then
                  if (info == 0) then
                     info = 53000
                  end if
                  iwork(netai) = 0
                  rwork(etai) = zero
                  exit initialization
               else
                  iwork(netai) = -neta
                  rwork(etai) = eta
               end if
            else
               neta = min(ndigit, int(p5 - log10(epsmac)))
               iwork(netai) = neta
               rwork(etai) = max(epsmac, ten**(-ndigit))
            end if

            ! Check bounds are large enough for derivative calculations. Fixed parameters need no
            ! derivatives.
            if (.not. anajac .or. chkjac) then
               do k = 1, np
                  if (ifixb(1) >= 0 .and. ifixb(k) == 0) cycle
                  if (upper(k) - abs(2*derstep(merge(1, 0, cdjac), k, upper(k), rwork(ssfi), &
                                               stpb, neta)) < lower(k)) then
                     info = 90020
                     exit initialization
                  end if
               end do
            end if

            ! Check derivatives if necessary
            if (chkjac .and. anajac) then
               ntol = -1
               nfev = iwork(nfevi)
               njev = iwork(njevi)
               neta = iwork(netai)
               eta = rwork(etai)
               epsmac = rwork(epsmaci)

               ! Ensure beta is not too close to bounds for the derivative check
               betaj = beta
               call move_beta(np, betaj, lower, upper, rwork(ssfi), stpb, neta, eta, interval)

               ! Check the derivatives
               call check_jac(model, &
                              n, m, np, q, &
                              beta, betaj, rwork(xplusdi), &
                              ifixb, ifixx, ldifx, stpb, stpd, ldstpd, &
                              rwork(ssfi), rwork(tti), iwork(ldtti), &
                              eta, neta, ntol, nrow, isodr, epsmac, &
                              rwork(fni), rwork(fjacbi), rwork(fjacdi), &
                              iwork(msgb), iwork(msgd), rwork(diffi), &
                              istop, nfev, njev, &
                              rwork(wrk1i), rwork(wrk2i), rwork(wrk6i), &
                              interval)
               iwork(istopi) = istop
               iwork(nfevi) = nfev
               iwork(njevi) = njev
               iwork(ntoli) = ntol
               if (istop /= 0) then
                  info = 54000
               elseif (iwork(msgb) /= 0 .or. iwork(msgd) /= 0) then
                  info = 40000
               end if
            else
               ! Indicate user supplied derivatives were not checked
               iwork(msgb) = -1
               iwork(msgd) = -1
            end if

         end block initialization

         ! Print appropriate error messages
         if ((info /= 0) .or. (iwork(msgb) /= -1)) then
            ! (for implicit models, IPRINT does not include the digit of the final summary)
            if (lunerr /= 0 .and. (iprint /= 0 .or. iprstop /= 0)) then
               call print_errors &
                  (info, lunerr, &
                   n, m, np, q, &
                   ldscld, ldstpd, ldwe, ld2we, ldwd, ld2wd, &
                   lrwkmin, liwkmin, &
                   rwork(fjacbi), rwork(fjacdi), &
                   rwork(diffi), iwork(msgb), isodr, iwork(msgd), &
                   rwork(xplusdi), iwork(nrowi), iwork(netai), iwork(ntoli))
            end if

            ! Set INFO to reflect errors in the user supplied Jacobians
            if (info == 40000) then
               if (iwork(msgb) == 2 .or. iwork(msgd) == 2) then
                  if (iwork(msgb) == 2) then
                     info = info + 1000
                  end if
                  if (iwork(msgd) == 2) then
                     info = info + 100
                  end if
               else
                  info = 0
               end if
            end if
            if (info /= 0) then
               return
            end if
         end if
      end if

      ! Save the initial values of BETA
      beta0_ = beta

      ! Find least squares solution
      fs_ = fn_
      call odrsolve(head, firstitr, printpen, &
                    model, n, m, np, q, job, beta, y, x, &
                    we, rwork(we1i), ldwe, ld2we, wd, ldwd, ld2wd, &
                    ifixb, ifixx, ldifx, &
                    rwork(betaci), rwork(betani), rwork(betasi), rwork(si), &
                    rwork(deltai), rwork(deltani), rwork(deltasi), &
                    rwork(loweri), rwork(upperi), &
                    rwork(ti), rwork(fi), rwork(fni), rwork(fsi), &
                    rwork(fjacbi), iwork(msgb), rwork(fjacdi), iwork(msgd), &
                    rwork(ssfi), rwork(ssi), rwork(tti), iwork(ldtti), &
                    stpb, stpd, ldstpd, &
                    rwork(xplusdi), rwork(wrki), lwrk, &
                    rwork, lrwork, tempret, iwork, liwork, info, &
                    iwork(boundi), iprstop)

      maxit1 = iwork(maxiti) - iwork(niteri)

      tstimp = zero
      do k = 1, np
         if (beta(k) == zero) then
            tstimp = max(tstimp, abs(beta(k) - beta0_(k))/ssf_(k))
         else
            tstimp = max(tstimp, abs(beta(k) - beta0_(k))/abs(beta(k)))
         end if
      end do

   end subroutine odrstart

   impure subroutine odrsolve( &
      head, firstitr, printpen, &
      model, n, m, np, q, job, beta, y, x, &
      we, we1, ldwe, ld2we, wd, ldwd, ld2wd, &
      ifixb, ifixx, ldifx, &
      betac, betan, betas, s, delta, deltan, deltas, &
      lower, upper, &
      t, f, fn, fs, fjacb, msgb, fjacd, msgd, &
      ssf, ss, tt, ldtt, stpb, stpd, ldstpd, &
      xplusd, wrk, lwrk, rwork, lrwork, tempret, iwork, liwork, info, bound, &
      iprstop)
   !! Iteratively compute least squares solution.

      use odrpack_kinds, only: zero, one
      use odrpack_core, only: access_workspace, eval_jac, pack_vec, scale_mat, set_flags, &
                              trust_region_bounded, unpack_vec, vcv_beta
      use odrpack_reports, only: print_reports
      use blas_interfaces, only: ddot

      logical, intent(inout) :: head
         !! Variable designating whether the heading is to be printed (`.true.`)
         !! or not (`.false.`).
      logical, intent(inout) :: firstitr
         !! Variable designating whether this is the first iteration (`.true.`)
         !! or not (`.false.`).
      logical, intent(inout) :: printpen
         !! Value designating whether the penalty parameter is to be printed in the iteration
         !! report (`.true.`) or not (`.false.`).
      type(odrpack_model) :: model
         !! User-supplied model.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: m
         !! Number of columns of data in the explanatory variable.
      integer, intent(in) :: np
         !! Number of function parameters.
      integer, intent(in) :: q
         !! Number of responses per observation.
      integer, intent(inout) :: job
         !! Variable controlling problem initialization and computational method.
      real(dp), intent(inout) :: beta(np)
         !! Model parameters.
      real(dp), intent(in) :: y(n, q)
         !! Dependent variable. Unused when the model is implicit.
      real(dp), intent(in) :: x(n, m)
         !! Explanatory variable.
      real(dp), intent(in) :: we(ldwe, ld2we, q)
         !! `epsilon` weights.
      real(dp), intent(in) :: we1(ldwe, ld2we, q)
         !! Square root of the `epsilon` weights.
      integer, intent(in) :: ldwe
         !! Leading dimension of arrays `we` and `we1`.
      integer, intent(in) :: ld2we
         !! Second dimension of arrays `we` and `we1`.
      real(dp), intent(in) :: wd(ldwd, ld2wd, m)
         !! `delta` weights.
      integer, intent(in) :: ldwd
         !! Leading dimension of array `wd`.
      integer, intent(in) :: ld2wd
         !! Second dimension of array `wd`.
      integer, intent(in) :: ifixb(np)
         !! Values designating whether the elements of `beta` are fixed at their input
         !! values or not.
      integer, intent(in) :: ifixx(ldifx, m)
         !! Values designating whether the elements of `x` are fixed at their input
         !! values or not.
      integer, intent(in) :: ldifx
         !! Leading dimension of array `ifixx`.
      real(dp), intent(inout) :: betac(np)
         !! Current estimated values of the unfixed `beta`s.
      real(dp), intent(out) :: betan(np)
         !! New estimated values of the unfixed `beta`s.
      real(dp), intent(inout) :: betas(np)
         !! Saved estimated values of the unfixed `beta`s.
      real(dp), intent(out) :: s(np)
         !! Step for `beta`.
      real(dp), intent(inout) :: delta(n, m)
         !! Estimated errors in the explanatory variables.
      real(dp), intent(out) :: deltan(n, m)
         !! New estimated errors in the explanatory variables.
      real(dp), intent(inout) :: deltas(n, m)
         !! Saved estimated errors in the explanatory variables.
      real(dp), intent(in) :: lower(np)
         !! Lower bound for unfixed `beta`s.
      real(dp), intent(in) :: upper(np)
         !! Upper bound for unfixed `beta`s.
      real(dp), intent(out) :: t(n, m)
         !! Step for `delta`.
      real(dp), intent(inout) :: f(n, q)
         !! Weighted estimated values of `epsilon`.
      real(dp), intent(out) :: fn(n, q)
         !! New predicted values from the function.
      real(dp), intent(out) :: fs(n, q)
         !! Saved predicted values from the function.
      real(dp), intent(out) :: fjacb(n, np, q)
         !! Jacobian with respect to `beta`.
      integer, intent(in) :: msgb(q*np + 1)
         !! Error checking results for the Jacobian with respect to `beta`.
      real(dp), intent(out) :: fjacd(n, m, q)
         !! Jacobian with respect to `delta`.
      integer, intent(in) :: msgd(q*m + 1)
         !! Error checking results for the Jacobian with respect to `delta`.
      real(dp), intent(in) :: ssf(np)
         !! Scaling values used for `beta`.
      real(dp), intent(in) :: ss(np)
         !! Scaling values used for the unfixed `beta`s.
      real(dp), intent(in) :: tt(ldtt, m)
         !! Scaling values used for `delta`.
      integer, intent(in) :: ldtt
         !! Leading dimension of array `tt`.
      real(dp), intent(in) :: stpb(np)
         !! Relative step used for computing finite difference derivatives with respect
         !! to each `beta`.
      real(dp), intent(in) :: stpd(ldstpd, m)
         !! Relative step used for computing finite difference derivatives with respect
         !! to `delta`.
      integer, intent(in) :: ldstpd
         !! Leading dimension of array `stpd`.
      real(dp), intent(out) :: xplusd(n, m)
         !! Values of `x + delta`.
      real(dp), intent(inout) :: wrk(lwrk)
         !! Work array, _equivalenced_ to `wrk1` and `wrk2`.
      integer, intent(in) :: lwrk
         !! Length of array `wrk`.
      real(dp), intent(inout), target :: rwork(lrwork)
         !! Real workspace.
      integer, intent(in) :: lrwork
         !! Length of array `rwork`.
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.
      integer, intent(inout) :: iwork(liwork)
         !! Integer workspace.
      integer, intent(in) :: liwork
         !! Length of array `iwork`.
      integer, intent(inout) :: info
         !! Variable designating why the computations were stopped.
      integer, intent(out) :: bound(np)
         !! Values designating whether the unfixed `beta`s are held at a bound.
      integer, intent(in) :: iprstop
         !! Print control variable for the final summary when the computations are stopped in
         !! function evaluation, used if the final summary is not requested by `iprint`.

      ! Local scalars
      real(dp), parameter :: p0001 = 0.00010_dp, &
                             p1 = 0.1_dp, &
                             p25 = 0.25_dp, &
                             p5 = 0.5_dp, &
                             p75 = 0.75_dp, &
                             taumin = 1.0E-100_dp
      real(dp) :: actred, actrs, alpha, cross, dirder, eta, olmavg, partol, pnorm, prered, &
                  prers, ratio, rcond, rnorm, rnormn, rnorms, rss, rvar, sstol, tau, &
                  taufac, temp, temp1, temp2, tsnorm

      integer, parameter :: ludflt = output_unit
      integer :: i, idf, int2, ipr1, ipr2, ipr2f, ipr3, irank, istop, istopc, &
                 iwrk, jpvt, l, looped, lunrpt, maxit, neta, nfev, niter, njev, &
                 nlms, nnzw, npp, npu, omega, qraux, sd, u, vcv, wrk1i, wrk2i, wrk3i, &
                 wrk4i, wrk5i, wrk6i
      logical :: access, anajac, cdjac, chkjac, cnvpar, cnvss, didvcv, dovcv, implicit, initd, &
                 intdbl, isodr, lstep, redoj, restart, shifted, stopped

      ! Local arrays
      real(dp) :: loweru(np), upperu(np), wss(3)
      real(dp), pointer :: wrk1_(:, :, :), wrk6_(:, :, :)

      ! Variable Definitions (alphabetically)
      !  ACCESS:   The variable designating whether information is to be accessed from the work
      !            arrays (TRUE) or stored in them (FALSE).
      !  ACTRED:   The actual relative reduction in the sum-of-squares.
      !  ACTRS:    The saved actual relative reduction in the sum-of-squares.
      !  ALPHA:    The Levenberg-Marquardt parameter.
      !  ANAJAC:   The variable designating whether the Jacobians are computed by finite
      !            differences (FALSE) or not (TRUE).
      !  CDJAC:    The variable designating whether the Jacobians are computed by central
      !            differences (TRUE) or by forward differences (FALSE).
      !  CHKJAC:   The variable designating whether the user supplied Jacobians are to be
      !            checked (TRUE) or not (FALSE).
      !  CNVPAR:   The variable designating whether parameter convergence was attained
      !            (TRUE) or not (FALSE).
      !  CNVSS:    The variable designating whether sum-of-squares convergence was attained
      !            (TRUE) or not (FALSE).
      !  CROSS:    The inner product of the weighted errors and their predicted change.
      !  DIDVCV:   The variable designating whether the covariance matrix was computed
      !            (TRUE) or not (FALSE).
      !  DIRDER:   The directional derivative.
      !  DOVCV:    The variable designating whether the covariance matrix should to be
      !            computed (TRUE) or not (FALSE).
      !  ETA:      The relative noise in the function results.
      !  I:        An indexing variable.
      !  IDF:      The degrees of freedom of the fit, equal to the number of observations with
      !            nonzero weighted derivatives minus the number of parameters being estimated.
      !  IMPLICIT: The variable designating whether the solution is by implicit ODR (TRUE)
      !            or explicit ODR (FALSE).
      !  INFO:     The variable designating why the computations were stopped.
      !  INITD:    The variable designating whether delta is initialized to zero (TRUE) or
      !            to the values in the first N by M elements of array work (FALSE).
      !  INT2:     The number of internal doubling steps taken.
      !  INTDBL:   The variable designating whether internal doubling is to be used (TRUE)
      !            or not (FALSE).
      !  IPR1:     The value of the 4th digit (from the right) of iprint, which controls the
      !            initial summary report.
      !  IPR2:     The value of the 3rd digit (from the right) of iprint, which controls the
      !            final iteration report.
      !  IPR2F:    The value of the 2nd digit (from the right) of iprint, which controls the
      !            frequency of the iteration reports.
      !  IPR3:     The value of the 1st digit (from the right) of iprint, which controls the
      !            final summary report.
      !  IRANK:    The rank deficiency of the Jacobian wrt BETA.
      !  ISODR:    The variable designating whether the solution is by ODR (TRUE) or
      !            OLS (FALSE).
      !  ISTOP:    The variable designating whether there are problems computing the function
      !            at the current BETA and DELTA.
      !  ISTOPC:   The variable designating whether the computations were stoped due to some
      !            numerical error within routine  DODSTP.
      !  IWRK:     An index variable.
      !  JPVT:     The starting location in IWORK of array JPVT.
      !  L:        An index variable.
      !  LOOPED:   A counter used to determine how many times the subloop has been executed,
      !            where if the count becomes large enough the computations will be stopped.
      !  LOWERU:   The lower bound for unfixed BETAs.
      !  LSTEP:    The variable designating whether a successful step has been found (TRUE)
      !            or not (FALSE).
      !  LUDFLT:   The default logical unit number, used for computation reports to the screen.
      !  LUNRPT:   The logical unit number used for computation reports.
      !  MAXIT:    The maximum number of iterations allowed.
      !  NETA:     The number of accurate digits in the function results.
      !  NFEV:     The number of function evaluations.
      !  NITER:    The number of iterations taken.
      !  NJEV:     The number of Jacobian evaluations.
      !  NLMS:     The number of Levenberg-Marquardt steps taken.
      !  NNZW:     The number of nonzero weighted observations.
      !  NPP:      The number of function parameters being estimated.
      !  NPU:      The number of unfixed parameters.
      !  OLMAVG:   The average number of Levenberg-Marquardt steps per iteration.
      !  OMEGA:    The starting location in RWORK of array OMEGA.
      !  PARTOL:   The parameter convergence stopping tolerance.
      !  PNORM:    The norm of the scaled estimated parameters.
      !  PRERED:   The predicted relative reduction in the sum-of-squares.
      !  PRERS:    The old predicted relative reduction in the sum-of-squares.
      !  QRAUX:    The starting location in array RWORK of array QRAUX.
      !  RATIO:    The ratio of the actual relative reduction to the predicted relative reduction
      !            in the sum-of-squares.
      !  RCOND:    The approximate reciprocal condition of FJACB.
      !  REDOJ:    The variable designating whether the Jacobian matrix is to be recomputed for
      !            the computation of the covariance matrix (TRUE) or not (FALSE).
      !  RESTART:  The variable designating whether the call is a restart (TRUE) or
      !            not (FALSE).
      !  RNORM:    The norm of the weighted errors.
      !  RNORMN:   The new norm of the weighted errors.
      !  RNORMS:   The saved norm of the weighted errors.
      !  RSS:      The residual sum of squares.
      !  RVAR:     The residual variance.
      !  SD:       The starting location in array work of array SD.
      !  SHIFTED:  The variable designating whether the step moves parameters onto a bound (TRUE)
      !            or not (FALSE).
      !  SSTOL:    The sum-of-squares convergence stopping tolerance.
      !  STOPPED:  The variable designating whether the computations were stopped by an error or by
      !            the user (TRUE) or not (FALSE).
      !  TAU:      The trust region diameter.
      !  TAUFAC:   The factor used to compute the initial trust region diameter.
      !  TEMP:     A temporary storage location.
      !  TEMP1:    A temporary storage location.
      !  TEMP2:    A temporary storage location.
      !  TSNORM:   The norm of the scaled step.
      !  U:        The starting location in array RWORK of array U.
      !  UPPERU:   The upper bound for unfixed BETAs.
      !  VCV:      The starting location in array RWORK of array VCV.
      !  WSS:      The sum-of-squares of the weighted EPSILONS and DELTAS, the sum-of-squares
      !            of the weighted DELTAS, and the sum-of-squares of the weighted EPSILONS.
      !  WRK1I:    The starting location in array RWORK of array WRK1.
      !  WRK2I:    The starting location in array RWORK of array WRK2.
      !  WRK3I:    The starting location in array RWORK of array WRK3.
      !  WRK4I:    The starting location in array RWORK of array WRK4.
      !  WRK5I:    The starting location in array RWORK of array WRK5.
      !  WRK6I:    The starting location in array RWORK of array WRK6.

      ! Initialize necessary variables
      access = .true.
      didvcv = .false.
      intdbl = .false.
      lstep = .true.

      call pack_vec(np, npu, loweru, lower, ifixb)
      call pack_vec(np, npu, upperu, upper, ifixb)
      call set_flags(job, restart, initd, dovcv, redoj, anajac, cdjac, chkjac, isodr, implicit)

      call access_workspace( &
         n, m, np, q, ldwe, ld2we, &
         rwork, lrwork, iwork, liwork, &
         access, isodr, &
         jpvt, omega, u, qraux, sd, vcv, &
         wrk1i, wrk2i, wrk3i, wrk4i, wrk5i, wrk6i, &
         nnzw, npp, &
         job, partol, sstol, maxit, taufac, eta, neta, &
         lunrpt, ipr1, ipr2, ipr2f, ipr3, &
         wss, rvar, idf, &
         tau, alpha, niter, nfev, njev, int2, olmavg, &
         rcond, irank, actrs, pnorm, prers, rnorms, istop)

      rnorm = sqrt(wss(1))

      ! Print initial summary if desired
      call report(1, ipr1, ifixb)

      ! Get subarray views
      wrk1_(1:n, 1:m, 1:q) => rwork(wrk1i:wrk1i + n*m*q - 1)
      wrk6_(1:n, 1:np, 1:q) => rwork(wrk6i:wrk6i + n*np*q - 1)

      stopped = .false.

      if (rnorm == zero) then
         ! Initial estimates are exact solution
         info = 1
         olmavg = zero
         istop = 0

      elseif (niter >= maxit) then
         ! Number of iterations already equals maximum permitted
         if (.not. restart) info = 4
         istop = 0

      else

         ! Initialize the pivoting in case the computations are stopped before the first step
         do i = 1, np
            iwork(jpvt + i - 1) = i
         end do

         ! Iterate until convergence, or until the computations are stopped
         iterations: do

            niter = niter + 1
            rnorms = rnorm
            looped = 0

            ! Evaluate jacobian using best estimate of function (FS)
            ! Checked derivatives still require weighting and fixed-column preparation.
            call update_jacobian(stopped)
            if (stopped) exit iterations

            ! Compute new steps while the last one failed, or could be doubled
            steps: do

               ! Compute steps S and T
               if (looped > 100) then
                  info = 60000
                  stopped = .true.
                  exit iterations
               else
                  looped = looped + 1
                  call trust_region_bounded(n, m, np, q, npp, &
                                            f, fjacb, fjacd, &
                                            wd, ldwd, ld2wd, ss, tt, ldtt, delta, &
                                            betac, loweru, upperu, &
                                            alpha, tau, eta, isodr, &
                                            rwork(wrk6i), rwork(omega), &
                                            rwork(u), rwork(qraux), iwork(jpvt), &
                                            s, t, nlms, rcond, irank, bound, shifted, &
                                            rwork(wrk1i), rwork(wrk2i), rwork(wrk3i), &
                                            rwork(wrk4i), rwork(wrk5i), wrk, lwrk, istopc)
               end if
               if (istopc /= 0) then
                  info = istopc
                  stopped = .true.
                  exit iterations
               end if
               olmavg = olmavg + nlms

               ! Compute BETAN = BETAC + S
               !         DELTAN = DELTA + T
               betan = betac + s
               if (isodr) deltan = delta + t

               ! Make sure that rounding errors do not move parameters off their bounds
               do i = 1, npu
                  if (bound(i) == 2) then
                     betan(i) = loweru(i)
                  elseif (bound(i) /= 0) then
                     betan(i) = upperu(i)
                  end if
               end do

               ! Compute norm of scaled steps S and T (TSNORM)
               tsnorm = scaled_norm(s, t)

               ! Compute scaled predicted reduction
               iwrk = 0
               do l = 1, q
                  do i = 1, n
                     iwrk = iwrk + 1
                     wrk(iwrk) = dot_product(fjacb(i, 1:npp, l), s(1:npp))
                     if (isodr) then
                        wrk(iwrk) = wrk(iwrk) + dot_product(fjacd(i, :, l), t(i, :))
                     end if
                  end do
               end do

               if (shifted) cross = dot_product(wrk(1:n*q), reshape(f, [n*q]))

               if (isodr) then
                  temp = weighted_sumsq(t)
                  if (shifted) cross = cross + ddot(n*m, delta, 1, wrk(n*q + 1), 1)
                  temp1 = ddot(n*q, wrk, 1, wrk, 1) + temp
                  temp1 = sqrt(temp1)/rnorm
               else
                  temp1 = norm2(wrk(1:n*q))/rnorm
               end if
               temp2 = sqrt(alpha)*tsnorm/rnorm
               prered = temp1**2 + temp2**2/p5

               dirder = -(temp1**2 + temp2**2)

               ! The expressions above do not hold if the step moves parameters onto a bound
               if (shifted) then
                  dirder = min(cross/rnorm**2, zero)
                  prered = max(-(2*dirder + temp1**2), zero)
               end if

               ! Evaluate predicted values at new point
               call unpack_vec(np, betan, beta, ifixb)
               xplusd = x + deltan
               istop = 0
               call model%fcn(n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, 002, &
                              fn, wrk6_, wrk1_, istop, model%data)
               if (istop == 0) then
                  nfev = nfev + 1
               end if

               if (istop < 0) then
                  ! Set INFO to indicate user has stopped the computations in FCN
                  info = 51000
                  stopped = .true.
                  exit iterations
               elseif (istop > 0) then
                  ! Set norm to indicate step should be rejected
                  rnormn = rnorm/(p1*p75)
               else
                  ! Compute norm of new weighted EPSILONS and weighted DELTAS (RNORMN)
                  call get_residuals(fn, wrk)
                  call scale_mat(n, q, we1, ldwe, ld2we, wrk, tempret(1:n, 1:q))
                  wrk(1:n*q) = reshape(tempret(1:n, 1:q), [n*q])
                  if (isodr) then
                     temp = weighted_sumsq(deltan)
                     rnormn = sqrt(ddot(n*q, wrk, 1, wrk, 1) + temp)
                  else
                     rnormn = norm2(wrk(1:n*q))
                  end if
               end if

               ! Compute scaled actual reduction
               if (p1*rnormn < rnorm) then
                  actred = one - (rnormn/rnorm)**2
               else
                  actred = -one
               end if

               ! Compute ratio of actual reduction to predicted reduction
               if (prered == zero) then
                  ratio = zero
               else
                  ratio = actred/prered
               end if

               ! Check on lack of reduction in internal doubling case
               if (intdbl .and. (ratio < p0001 .or. rnormn > rnorms)) then
                  istop = 0
                  tau = tau*p5
                  alpha = alpha/p5
                  betan(1:npp) = betas(1:npp)
                  deltan = deltas
                  fn = fs
                  actred = actrs
                  prered = prers
                  rnormn = rnorms
                  ratio = p5
               end if

               ! Update step bound
               intdbl = .false.
               if (ratio < p25) then
                  if (actred >= zero) then
                     temp = p5
                  else
                     temp = p5*dirder/(dirder + p5*actred)
                  end if
                  if (p1*rnormn >= rnorm .or. temp < p1) then
                     temp = p1
                  end if
                  tau = temp*min(tau, tsnorm/p1)
                  ! For implicit models, TAU is not used to test convergence, so it must not shrink
                  ! to zero
                  if (implicit) tau = max(tau, taumin)
                  alpha = alpha/temp
               elseif (alpha == zero) then
                  tau = tsnorm/p5
               elseif (ratio >= p75 .and. nlms <= 11) then
                  ! Step qualifies for internal doubling
                  !  - Update TAU and ALPHA
                  !  - Save information for current point
                  intdbl = .true.
                  tau = tsnorm/p5
                  alpha = alpha*p5
                  betas(1:npp) = betan(1:npp)
                  deltas = deltan
                  fs = fn
                  actrs = actred
                  prers = prered
                  rnorms = rnormn
               end if

               ! If internal doubling, skip convergence checks
               if (intdbl .and. tau > zero) then
                  int2 = int2 + 1
                  cycle steps
               end if

               ! Check acceptance
               if (ratio >= p0001) then
                  fs = fn
                  call get_residuals(fs, f)
                  call scale_mat(n, q, we1, ldwe, ld2we, f, tempret(1:n, 1:q))
                  f = tempret(1:n, 1:q)
                  betac(1:npp) = betan(1:npp)
                  delta = deltan
                  rnorm = rnormn
                  pnorm = scaled_norm(betac, delta)
                  lstep = .true.
               else
                  lstep = .false.
               end if

               ! Test convergence
               info = 0
               cnvss = rnorm == zero &
                       .or. &
                       (abs(actred) <= sstol .and. &
                        prered <= sstol .and. &
                        p5*ratio <= one)
               cnvpar = (tau <= partol*pnorm) .and. (.not. implicit)
               if (cnvss) info = 1
               if (cnvpar) info = 2
               if (cnvss .and. cnvpar) info = 3

               ! Print iteration report
               if (info /= 0 .or. lstep) then
                  if (ipr2 /= 0 .and. ipr2f /= 0 .and. lunrpt /= 0) then
                     if (ipr2f == 1 .or. mod(niter, ipr2f) == 1) then
                        call unpack_vec(np, betac, beta, ifixb)
                        wss(1) = rnorm*rnorm
                        call report(2, ipr2, ifixb)
                        firstitr = .false.
                        printpen = .false.
                     end if
                  end if
               end if

               ! Check if finished
               if (info /= 0) exit iterations
               if (lstep) exit steps

            end do steps

            if (niter >= maxit) then
               info = 4
               exit iterations
            end if

         end do iterations

      end if

      if (.not. stopped) then

         if (istop > 0) info = info + 100
         call set_solution()

         ! Compute covariance matrix of estimated parameters in upper NP by NP portion
         ! of RWORK(VCV) if requested
         if (dovcv .and. istop == 0) then

            ! Re-evaluate Jacobian at final solution, if requested
            ! Otherwise, Jacobian from beginning of last iteration will be used
            ! to compute covariance matrix
            if (redoj) call update_jacobian(stopped)

            if (.not. stopped .and. (redoj .or. niter >= 1)) then
               if (implicit) then
                  rss = weighted_sumsq(delta)
               else
                  rss = rnorm*rnorm
               end if
               call vcv_beta(n, m, np, q, npp, &
                             f, fjacb, fjacd, &
                             wd, ldwd, ld2wd, ssf, ss, tt, ldtt, delta, &
                             eta, isodr, &
                             rwork(vcv), rwork(sd), &
                             rwork(wrk6i), rwork(omega), &
                             rwork(u), rwork(qraux), iwork(jpvt), &
                             s, t, irank, rcond, rss, idf, rvar, ifixb, &
                             rwork(wrk1i), rwork(wrk2i), rwork(wrk3i), rwork(wrk4i), &
                             rwork(wrk5i), wrk, lwrk, istopc)
               if (istopc /= 0) then
                  info = istopc
               else
                  didvcv = .true.
               end if
            end if

         end if

      end if

      ! Computations were stopped - return the best point found so far. BETA, XPLUSD and F may
      ! refer to a trial point, and F may be weighted.
      if (stopped) then
         if (intdbl) then
            betac(1:npp) = betas(1:npp)
            delta = deltas
         end if
         call set_solution()
      end if

      call finalize()

   contains

      impure subroutine report(stage, level, ifix)
      !! Print the report of a given stage. From level 3, it is also written to standard output.

         integer, intent(in) :: stage
            !! Variable designating what is to be printed: initial summary (`1`), iteration
            !! report (`2`) or final summary (`3`).
         integer, intent(in) :: level
            !! Digit of the print control variable for this stage.
         integer, intent(in) :: ifix(np)
            !! Values designating whether the elements of `beta` are fixed, estimated or dropped.

         integer :: i, ncopies, lunit(2), ipr(2)

         if (level == 0 .or. lunrpt == 0) return

         ! Short (1) or long (2) report
         lunit = [lunrpt, ludflt]
         ipr(1) = merge(2, 2 - mod(level, 2), level >= 6)
         ipr(2) = merge(2, 1, level >= 5)
         ncopies = merge(2, 1, level >= 3 .and. lunrpt /= ludflt)

         do i = 1, ncopies
            call print_reports(ipr(i), lunit(i), &
                               head, printpen, firstitr, didvcv, stage, &
                               n, m, np, q, npp, nnzw, &
                               msgb, msgd, beta, y, x, delta, &
                               we, ldwe, ld2we, wd, ldwd, ld2wd, &
                               ifix, ifixx, ldifx, &
                               lower, upper, &
                               ssf, tt, ldtt, stpb, stpd, ldstpd, &
                               job, neta, taufac, sstol, partol, maxit, &
                               wss, rvar, idf, rwork(sd), &
                               niter, nfev, njev, actred, prered, &
                               tau, pnorm, alpha, f, rcond, irank, info, istop)
         end do

      end subroutine report

      impure subroutine finalize()
      !! Store the results in the work arrays, encode `info`, and print the final summary.

         integer :: i, j

         ! FN may refer to a rejected step - return the predicted values of the best point, which
         ! are also the starting point for a restart (including the next call for an implicit
         ! model)
         fn = fs

         ! Set JPVT to indicate dropped, fixed and estimated parameters
         do i = 0, np - 1
            rwork(wrk3i + i) = iwork(jpvt + i)
            iwork(jpvt + i) = -2
         end do
         if (redoj .or. niter >= 1) then
            do i = 0, npp - 1
               j = int(rwork(wrk3i + i)) - 1
               if (i <= npp - irank - 1) then
                  iwork(jpvt + j) = 1
               else
                  iwork(jpvt + j) = -1
               end if
            end do
            if (npp < np) then
               j = npp - 1
               do i = np - 1, 0, -1
                  if (ifixb(i + 1) == 0) then
                     iwork(jpvt + i) = 0
                  else
                     iwork(jpvt + i) = iwork(jpvt + j)
                     j = j - 1
                  end if
               end do
            end if
         end if

         ! Store various scalars in work arrays for return to user
         if (niter >= 1) then
            olmavg = olmavg/niter
         else
            olmavg = zero
         end if

         ! Compute weighted sums of squares for return to user
         call scale_mat(n, q, we1, ldwe, ld2we, f, wrk(1:n*q))
         wss(3) = ddot(n*q, wrk, 1, wrk, 1)
         if (isodr) then
            wss(2) = weighted_sumsq(delta)
         else
            wss(2) = zero
         end if
         wss(1) = wss(2) + wss(3)

         access = .false.
         call access_workspace( &
            n, m, np, q, ldwe, ld2we, &
            rwork, lrwork, iwork, liwork, &
            access, isodr, &
            jpvt, omega, u, qraux, sd, vcv, &
            wrk1i, wrk2i, wrk3i, wrk4i, wrk5i, wrk6i, &
            nnzw, npp, &
            job, partol, sstol, maxit, taufac, eta, neta, &
            lunrpt, ipr1, ipr2, ipr2f, ipr3, &
            wss, rvar, idf, &
            tau, alpha, niter, nfev, njev, int2, olmavg, &
            rcond, irank, actrs, pnorm, prers, rnorms, istop)

         ! Encode existance of questionable results into info
         ! (INFO > 60000 was already encoded in a previous call for an implicit model)
         if (info <= 9 .or. info == 60000) then
            if (msgb(1) == 1 .or. msgd(1) == 1) then
               info = info + 1000
            end if
            if (istop /= 0) then
               info = info + 100
            end if
            if (irank >= 1) then
               if (npp > irank) then
                  info = info + 10
               else
                  info = info + 20
               end if
            end if
         end if

         ! Print final summary
         ! For implicit models, these errors end the computations before the last call
         if (info/10000 == 5 .or. info == 60001) ipr3 = max(ipr3, iprstop)
         call report(3, ipr3, iwork(jpvt:jpvt + np - 1))

      end subroutine finalize

      subroutine set_solution()
      !! Set the values returned to the user for the best point: `beta`, unweighted `epsilon`s and
      !! `x + delta`.

         call get_residuals(fs, f)
         call unpack_vec(np, betac, beta, ifixb)
         xplusd = x + delta

      end subroutine set_solution

      subroutine update_jacobian(failed)
      !! Evaluate the weighted Jacobian at the best point found so far.

         logical, intent(out) :: failed
            !! Variable designating whether the computations must be stopped (`.true.`)
            !! or not (`.false.`).

         call eval_jac(model, &
                       anajac, cdjac, &
                       n, m, np, q, &
                       betac, beta, stpb, &
                       ifixb, ifixx, ldifx, &
                       x, delta, xplusd, stpd, ldstpd, &
                       ssf, tt, ldtt, neta, fs, &
                       t, rwork(wrk1i), rwork(wrk2i), rwork(wrk3i), rwork(wrk6i), tempret, &
                       fjacb, isodr, fjacd, we1, ldwe, ld2we, &
                       njev, nfev, istop, info, &
                       lower, upper)
         if (istop /= 0) info = 51000
         failed = istop /= 0 .or. info == 50300 .or. info == 60001

      end subroutine update_jacobian

      pure subroutine get_residuals(fval, res)
      !! Compute the unweighted `epsilon`s for given predicted values.

         real(dp), intent(in) :: fval(n, q)
            !! Predicted values.
         real(dp), intent(out) :: res(n, q)
            !! Unweighted `epsilon`s.

         if (implicit) then
            res = fval
         else
            res = fval - y
         end if

      end subroutine get_residuals

      real(dp) function scaled_norm(b, d) result(res)
      !! Compute the norm of the scaled estimated parameters, or of a step. Overwrites `wrk`.

         real(dp), intent(in) :: b(np)
            !! Values for `beta`.
         real(dp), intent(in) :: d(n, m)
            !! Values for `delta`. Not used for OLS.

         call scale_mat(npp, 1, ss, npp, 1, b, wrk(1:npp))
         if (isodr) then
            call scale_mat(n, m, tt, ldtt, 1, d, wrk(npp + 1:npp + n*m))
            res = norm2(wrk(1:npp + n*m))
         else
            res = norm2(wrk(1:npp))
         end if

      end function scaled_norm

      real(dp) function weighted_sumsq(d) result(res)
      !! Compute the weighted sum-of-squares of `d`, and store the weighted values in
      !! `wrk(n*q + 1:n*q + n*m)`.

         real(dp), intent(in) :: d(n, m)
            !! Values for `delta`.

         call scale_mat(n, m, wd, ldwd, ld2wd, d, wrk(n*q + 1:n*q + n*m))
         res = ddot(n*m, d, 1, wrk(n*q + 1), 1)

      end function weighted_sumsq

   end subroutine odrsolve

end module odrpack
