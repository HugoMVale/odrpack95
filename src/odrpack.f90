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

   type :: workspace_t
   !! Named access to the real and integer work arrays. All components point to parts of these
   !! arrays, so that their values are returned to the user, and available for a restart. The
   !! storage locations are defined by [[loc_rwork]] and [[loc_iwork]].
      ! In the case of OLS, the arrays marked with (*) share their storage with `delta`, which is
      ! zero. They must not be modified in that case.

      ! Estimated values and steps
      real(dp), pointer, contiguous :: beta0(:) => null()
         !! Initial values of `beta`. `Shape: (np)`.
      real(dp), pointer, contiguous :: betac(:) => null()
         !! Current estimated values of the unfixed `beta`s. `Shape: (np)`.
      real(dp), pointer, contiguous :: betan(:) => null()
         !! New estimated values of the unfixed `beta`s. `Shape: (np)`.
      real(dp), pointer, contiguous :: betas(:) => null()
         !! Saved estimated values of the unfixed `beta`s. `Shape: (np)`.
      real(dp), pointer, contiguous :: s(:) => null()
         !! Step for `beta`. `Shape: (np)`.
      real(dp), pointer, contiguous :: delta(:, :) => null()
         !! Estimated errors in the explanatory variables. `Shape: (n, m)`.
      real(dp), pointer, contiguous :: deltan(:, :) => null()
         !! New estimated errors in the explanatory variables (*). `Shape: (n, m)`.
      real(dp), pointer, contiguous :: deltas(:, :) => null()
         !! Saved estimated errors in the explanatory variables (*). `Shape: (n, m)`.
      real(dp), pointer, contiguous :: t(:, :) => null()
         !! Step for `delta` (*). `Shape: (n, m)`.
      real(dp), pointer, contiguous :: xplusd(:, :) => null()
         !! Values of `x + delta`. `Shape: (n, m)`.

      ! Predicted values and derivatives
      real(dp), pointer, contiguous :: f(:, :) => null()
         !! Estimated values of `epsilon`, weighted during the iterations. `Shape: (n, q)`.
      real(dp), pointer, contiguous :: fn(:, :) => null()
         !! New predicted values from the function. `Shape: (n, q)`.
      real(dp), pointer, contiguous :: fs(:, :) => null()
         !! Saved predicted values from the function. `Shape: (n, q)`.
      real(dp), pointer, contiguous :: fjacb(:, :, :) => null()
         !! Jacobian with respect to `beta`. `Shape: (n, np, q)`.
      real(dp), pointer, contiguous :: fjacd(:, :, :) => null()
         !! Jacobian with respect to `delta` (*). `Shape: (n, m, q)`.
      real(dp), pointer, contiguous :: diff(:, :) => null()
         !! Relative differences between the user-supplied and finite difference derivatives.
         !! `Shape: (q, np + m)`.
      integer, pointer, contiguous :: msgb(:) => null()
         !! Error checking results for the Jacobian with respect to `beta`. `Shape: (q*np + 1)`.
      integer, pointer, contiguous :: msgd(:) => null()
         !! Error checking results for the Jacobian with respect to `delta`. `Shape: (q*m + 1)`.

      ! Weights, scales and bounds
      real(dp), pointer, contiguous :: we1(:, :, :) => null()
         !! Square root of the `epsilon` weights. `Shape: (ldwe, ld2we, q)`.
      real(dp), pointer, contiguous :: ssf(:) => null()
         !! Scaling values used for `beta`. `Shape: (np)`.
      real(dp), pointer, contiguous :: ss(:) => null()
         !! Scaling values used for the unfixed `beta`s. `Shape: (np)`.
      real(dp), pointer, contiguous :: tt(:) => null()
         !! Scaling values used for `delta` (*), stored as an array of shape `(ldtt, m)`.
         !! `Shape: (n*m)`.
      integer, pointer :: ldtt => null()
         !! Leading dimension of array `tt`.
      real(dp), pointer, contiguous :: lower(:) => null()
         !! Lower bound on `beta`. `Shape: (np)`.
      real(dp), pointer, contiguous :: upper(:) => null()
         !! Upper bound on `beta`. `Shape: (np)`.
      integer, pointer, contiguous :: bound(:) => null()
         !! Values designating whether the unfixed `beta`s are held at a bound. `Shape: (np)`.

      ! Linear algebra and covariance matrix
      real(dp), pointer, contiguous :: omega(:, :) => null()
         !! Factorization of the matrix `omega` (*). `Shape: (q, q)`.
      real(dp), pointer, contiguous :: u(:) => null()
         !! Approximate null vector of the Jacobian with respect to `beta`. `Shape: (np)`.
      real(dp), pointer, contiguous :: qraux(:) => null()
         !! Information on the orthogonal part of the QR factorization. `Shape: (np)`.
      integer, pointer, contiguous :: jpvt(:) => null()
         !! Pivot vector during the iterations; afterwards, values designating whether the elements
         !! of `beta` are fixed, estimated or dropped. `Shape: (np)`.
      real(dp), pointer, contiguous :: vcv(:, :) => null()
         !! Covariance matrix of the estimated `beta`s, not yet multiplied by the residual variance
         !! `rvar`. `Shape: (np, np)`.
      real(dp), pointer, contiguous :: sd(:) => null()
         !! Standard deviations of the estimated `beta`s. `Shape: (np)`.

      ! Scratch arrays
      real(dp), pointer, contiguous :: wrk(:) => null()
         !! Scratch array that shares its storage with `wrk1` (only for ODR) and `wrk2`.
         !! `Shape: (n*m*q + n*q)` for ODR, `(n*q)` for OLS.
      real(dp), pointer, contiguous :: wrk1(:, :, :) => null()
         !! Scratch array (*). `Shape: (n, m, q)`.
      real(dp), pointer, contiguous :: wrk2(:, :) => null()
         !! Scratch array. `Shape: (n, q)`.
      real(dp), pointer, contiguous :: wrk3(:) => null()
         !! Scratch array. `Shape: (np)`.
      real(dp), pointer, contiguous :: wrk4(:, :) => null()
         !! Scratch array. `Shape: (m, m)`.
      real(dp), pointer, contiguous :: wrk5(:) => null()
         !! Scratch array. `Shape: (m)`.
      real(dp), pointer, contiguous :: wrk6(:, :, :) => null()
         !! Scratch array. `Shape: (n, np, q)`.
      real(dp), pointer, contiguous :: wrk7(:) => null()
         !! Scratch array. `Shape: (5*q)`.

      ! Options
      integer, pointer :: job => null()
         !! Variable controlling problem initialization and computational method.
      integer, pointer :: iprint => null()
         !! Print control variable.
      integer, pointer :: lunerr => null()
         !! Logical unit number used for error messages.
      integer, pointer :: lunrpt => null()
         !! Logical unit number used for computation reports.
      integer, pointer :: maxit => null()
         !! Maximum number of iterations allowed.
      real(dp), pointer :: taufac => null()
         !! Factor used to compute the initial trust region diameter.
      real(dp), pointer :: sstol => null()
         !! Sum-of-squares convergence stopping tolerance.
      real(dp), pointer :: partol => null()
         !! Parameter convergence stopping tolerance.

      ! Properties of the problem
      integer, pointer :: npp => null()
         !! Number of function parameters being estimated.
      integer, pointer :: nnzw => null()
         !! Number of nonzero weighted observations.
      integer, pointer :: nrow => null()
         !! Row number at which the derivatives are checked.
      integer, pointer :: ntol => null()
         !! Number of digits of agreement required between the numerical and the user-supplied
         !! derivatives.
      integer, pointer :: neta => null()
         !! Number of accurate digits in the function results. Negative if estimated.
      real(dp), pointer :: eta => null()
         !! Relative noise in the function results.
      real(dp), pointer :: epsmac => null()
         !! Machine precision.

      ! State of the iterations
      integer, pointer :: istop => null()
         !! Variable designating whether there are problems computing the function at the current
         !! `beta` and `delta`.
      integer, pointer :: niter => null()
         !! Number of iterations taken.
      integer, pointer :: nfev => null()
         !! Number of function evaluations.
      integer, pointer :: njev => null()
         !! Number of Jacobian evaluations.
      integer, pointer :: int2 => null()
         !! Number of internal doubling steps taken.
      integer, pointer :: irank => null()
         !! Rank deficiency of the Jacobian with respect to `beta`.
      integer, pointer :: idf => null()
         !! Degrees of freedom of the fit.
      real(dp), pointer, contiguous :: wss(:) => null()
         !! Sum-of-squares of the weighted `epsilon`s and `delta`s, the sum-of-squares of the
         !! weighted `delta`s, and the sum-of-squares of the weighted `epsilon`s. `Shape: (3)`.
      real(dp), pointer :: rvar => null()
         !! Residual variance.
      real(dp), pointer :: rcond => null()
         !! Approximate reciprocal condition of `fjacb`.
      real(dp), pointer :: tau => null()
         !! Trust region diameter.
      real(dp), pointer :: alpha => null()
         !! Levenberg-Marquardt parameter.
      real(dp), pointer :: olmavg => null()
         !! Average number of Levenberg-Marquardt steps per iteration.
      real(dp), pointer :: actrs => null()
         !! Saved actual relative reduction in the sum-of-squares.
      real(dp), pointer :: prers => null()
         !! Saved predicted relative reduction in the sum-of-squares.
      real(dp), pointer :: pnorm => null()
         !! Norm of the scaled estimated parameters.
      real(dp), pointer :: rnorms => null()
         !! Saved norm of the weighted errors.

      integer :: lrwkmin = 0
         !! Minimum acceptable length of the real work array.
      integer :: liwkmin = 0
         !! Minimum acceptable length of the integer work array.
   end type workspace_t

   type :: options_t
   !! Options encoded in the digits of `job` and `iprint`.
      logical :: restart
         !! Variable designating whether the call is a restart (`.true.`) or not (`.false.`).
      logical :: initd
         !! Variable designating whether `delta` is to be initialized to zero (`.true.`) or to the
         !! values already in the work space (`.false.`).
      logical :: dovcv
         !! Variable designating whether the covariance matrix is to be computed (`.true.`) or not
         !! (`.false.`).
      logical :: redoj
         !! Variable designating whether the Jacobian matrix is to be recomputed for the
         !! computation of the covariance matrix (`.true.`) or not (`.false.`).
      logical :: anajac
         !! Variable designating whether the Jacobians are supplied by the user (`.true.`) or
         !! computed by finite differences (`.false.`).
      logical :: cdjac
         !! Variable designating whether the Jacobians are computed by central differences
         !! (`.true.`) or by forward differences (`.false.`).
      logical :: chkjac
         !! Variable designating whether the user-supplied Jacobians are to be checked (`.true.`)
         !! or not (`.false.`).
      logical :: isodr
         !! Variable designating whether the solution is by ODR (`.true.`) or by OLS (`.false.`).
      logical :: implicit
         !! Variable designating whether the solution is by implicit ODR (`.true.`) or explicit
         !! ODR (`.false.`).
      integer :: print_initial
         !! Level of the initial summary.
      integer :: print_iter
         !! Level of the iteration reports.
      integer :: print_freq
         !! Number of iterations between iteration reports.
      integer :: print_final
         !! Level of the final summary.
   end type options_t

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
   !! The options and results encoded as numbers (`job`, `iprint` and `info`) are explained in
   !! `doc/index.md`. Page numbers refer to the User's Reference Guide for ODRPACK95.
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
         !! Variable controlling problem initialization and computational method, with decimal
         !! digits `EDCBA`. The default is `0`.
         !!  `A`: Explicit ODR (`0`), implicit ODR (`1`) or OLS (`2`).
         !!  `B`: Derivatives by forward (`0`) or central (`1`) finite differences, or given by the
         !!       user and checked (`2`) or not checked (`3`).
         !!  `C`: Covariance matrix from derivatives at the solution (`0`), from those of the last
         !!       iteration (`1`), or not calculated (`2`).
         !!  `D`: `delta` starts at zero (`0`) or at the values given (`1`).
         !!  `E`: New fit (`0`) or restart (`1`).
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
         !! Print control variable, with decimal digits `DCBA`. The default is `2001`. If zero,
         !! nothing is printed, not even error messages.
         !!  `A`: Final summary: none (`0`), short (`1`) or long (`2`).
         !!  `B`: Number of iterations between iteration reports.
         !!  `C`: Iteration reports: none (`0`), short (`1`) or long (`2`).
         !!  `D`: Initial summary: none (`0`), short (`1`) or long (`2`).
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
         !! Real work space. `Shape: (lrwork)`, exactly as returned by `workspace_dimensions`.
      integer, intent(inout), optional, target :: iwork(:)
         !! Integer work space. `Shape: (liwork)`, exactly as returned by `workspace_dimensions`.
      integer, intent(out), optional :: info
         !! Variable designating why the computations were stopped. If they were stopped during
         !! the iterations, the results returned are those of the best point found so far. Values
         !! from `1` to `3` mean convergence, and `4` that the iteration limit was reached. From
         !! `10` to `9999`, the last digit has the same meaning, but the results are questionable.
         !! Other values are errors. Use `stop_message` to get the corresponding message.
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
      ! Work arrays whose elements cannot be counted with a default integer are not possible
      if (lrwork == huge(1)) then
         stat(2) = 1
      elseif (.not. present(rwork)) then
         allocate (rwork_local(lrwork), stat=stat(2))
      end if
      if (liwork == huge(1)) then
         stat(3) = 1
      elseif (.not. present(iwork)) then
         allocate (iwork_local(liwork), stat=stat(3))
      end if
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
      real(dp), intent(in) :: we(ldwe, ld2we, q)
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
      integer, intent(in) :: job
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
      real(dp), intent(inout), target :: rwork(lrwork)
         !! Real work space.
      integer, intent(in) :: lrwork
         !! Length of vector `rwork`.
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.
      integer, intent(inout), target :: iwork(liwork)
         !! Integer work space.
      integer, intent(in) :: liwork
         !! Length of vector `iwork`.
      integer, intent(inout) :: info
         !! Variable designating why the computations were stopped.
      real(dp), intent(in) :: lower(np)
         !! Lower bound on `beta`.
      real(dp), intent(in) :: upper(np)
         !! Upper bound on `beta`.

      ! Local scalars
      real(dp), parameter :: pcheck = 1.0E3_dp, pstart = 1.0E1_dp, pfac = 1.0E1_dp
      real(dp) :: cnvtol, tstimp
      integer :: iprint_, maxit_, print_final
      logical :: converged, firstitr, head, last, printpen

      ! Local arrays
      real(dp) :: penalty(1, 1, q)

      type(options_t) :: opt
      type(workspace_t) :: ws

      ! Variable Definitions (alphabetically)
      !  CNVTOL:    The convergence tolerance for implicit models.
      !  CONVERGED: The variable designating whether the parameters have converged with respect to
      !             the penalty parameter (TRUE) or not (FALSE).
      !  FIRSTITR:  The variable designating whether this is the first iteration (TRUE)
      !             or not (FALSE).
      !  HEAD:      The variable designating whether the heading is to be printed (TRUE)
      !             or not (FALSE).
      !  IPRINT_:   The print control variable for implicit models, including its default value.
      !  LAST:      The variable designating whether ODRSOLVE is called for the last time, only to
      !             compute the covariance matrix and to print the final summary (TRUE), or not
      !             (FALSE).
      !  MAXIT_:    The number of iterations allowed for implicit models, for all penalty
      !             parameter values together.
      !  OPT:       The options encoded in JOB.
      !  PENALTY:   The penalty parameter for an implicit model, used instead of WE. All elements
      !             have the same value.
      !  PRINT_FINAL: The level of the final summary for implicit models.
      !  PRINTPEN:  The value designating whether the penalty parameter is to be printed in the
      !             iteration report (TRUE) or not (FALSE).
      !  TSTIMP:    The relative change in the parameters between the initial values and the
      !             solution for the current penalty parameter value.
      !  WS:        The named access to the work arrays.

      opt = decode_options(job, 0)
      head = .true.
      firstitr = .true.
      printpen = opt%implicit

      if (.not. opt%implicit) then

         call bind_workspace(ws, n, m, q, np, ldwe, ld2we, opt%isodr, rwork, iwork)
         if (opt%restart) then
            call resume(ws, n, q, y, ldwe, ld2we, opt%implicit, &
                        job, iprint, sstol, partol, maxit, tempret, info)
         else
            call initialize(ws, model, n, m, np, q, beta, y, x, &
                            we, ldwe, ld2we, wd, ldwd, ld2wd, ifixb, ifixx, ldifx, &
                            job, ndigit, taufac, sstol, partol, maxit, &
                            iprint, 0, lunerr, lunrpt, &
                            stpb, stpd, ldstpd, sclb, scld, ldscld, &
                            lrwork, liwork, tempret, info, lower, upper)
            if (info /= 0) return
         end if
         call odrsolve(head, firstitr, printpen, &
                       model, n, m, np, q, beta, y, x, &
                       we, ldwe, ld2we, wd, ldwd, ld2wd, &
                       ifixb, ifixx, ldifx, &
                       stpb, stpd, ldstpd, &
                       ws, tempret, info, 0)

      else

         ! Implicit models are solved for increasing values of the penalty parameter, each one
         ! being a restart from the previous solution. The initial summary is only printed for the
         ! first value, and the final one after the last.
         if (iprint < 0) then
            iprint_ = 2001
         else
            iprint_ = mod(iprint, 10000)
         end if
         print_final = mod(iprint_, 10)
         iprint_ = iprint_ - print_final

         if (we(1, 1, 1) <= zero) then
            penalty = -pstart
         else
            penalty = -we(1, 1, 1)
         end if

         if (partol < zero) then
            cnvtol = epsilon(zero)**(one/three)
         else
            cnvtol = min(partol, one)
         end if

         if (maxit >= 1) then
            maxit_ = maxit
         else
            maxit_ = 100
         end if

         call bind_workspace(ws, n, m, q, np, 1, 1, opt%isodr, rwork, iwork)
         if (opt%restart) then
            call resume_implicit(job, iprint_, maxit_)
         else
            call initialize(ws, model, n, m, np, q, beta, y, x, &
                            penalty, 1, 1, wd, ldwd, ld2wd, ifixb, ifixx, ldifx, &
                            job, ndigit, taufac, sstol, cnvtol, maxit_, &
                            iprint_, print_final, lunerr, lunrpt, &
                            stpb, stpd, ldstpd, sclb, scld, ldscld, &
                            lrwork, liwork, tempret, info, lower, upper)
            if (info /= 0) return
         end if

         last = .false.
         do

            call odrsolve(head, firstitr, printpen, &
                          model, n, m, np, q, beta, y, x, &
                          penalty, 1, 1, wd, ldwd, ld2wd, &
                          ifixb, ifixx, ldifx, &
                          stpb, stpd, ldstpd, &
                          ws, tempret, info, print_final)

            ! Stop if an error occurred or the user has stopped the computations. In the case of
            ! numerical errors (INFO=6XXXX), the next penalty parameter value may still succeed,
            ! unless the finite difference steps do not fit between the bounds (INFO=60001).
            if (last .or. (info >= 10000 .and. info/10000 /= 6) .or. info == 60001) return

            tstimp = relative_change()
            converged = tstimp <= cnvtol
            maxit_ = ws%maxit - ws%niter
            last = maxit_ <= 0 .or. (abs(penalty(1, 1, 1)) >= pcheck .and. converged)

            if (last) then
               ! Error codes must not be altered
               if (info < 10000) info = (info/10)*10 + merge(2, 4, converged)
               ! Compute the covariance matrix as requested, and print the final summary
               call resume_implicit(11000 + mod(job, 1000), print_final, 0)
            else
               ! Continue with the next penalty parameter value, without initial summary
               printpen = .true.
               penalty = pfac*penalty
               call resume_implicit(11000 + mod(job, 100), mod(iprint_, 1000), maxit_)
            end if

         end do

      end if

   contains

      subroutine resume_implicit(job_, iprint_, maxit_)
      !! Prepare the work space to continue an implicit fit with the current penalty parameter.

         integer, intent(in) :: job_
            !! Variable controlling problem initialization and computational method.
         integer, intent(in) :: iprint_
            !! Print control variable.
         integer, intent(in) :: maxit_
            !! Number of additional iterations allowed.

         ! The penalty parameter never decreases, not even if the user restarts the fit
         penalty = max(ws%we1(1, 1, 1)**2, abs(penalty(1, 1, 1)))
         ws%we1(1, 1, 1) = -sqrt(penalty(1, 1, 1))
         call resume(ws, n, q, y, 1, 1, opt%implicit, &
                     job_, iprint_, sstol, cnvtol, maxit_, tempret, info)

      end subroutine resume_implicit

      pure real(dp) function relative_change() result(res)
      !! Compute the largest relative change of the parameters in the last call of `odrsolve`.

         integer :: k

         res = zero
         do k = 1, np
            if (beta(k) == zero) then
               res = max(res, abs(beta(k) - ws%beta0(k))/ws%ssf(k))
            else
               res = max(res, abs(beta(k) - ws%beta0(k))/abs(beta(k)))
            end if
         end do

      end function relative_change

   end subroutine odrdrive

   impure subroutine initialize( &
      ws, model, n, m, np, q, beta, y, x, &
      we, ldwe, ld2we, wd, ldwd, ld2wd, ifixb, ifixx, ldifx, &
      job, ndigit, taufac, sstol, partol, maxit, &
      iprint, iprstop, lunerr, lunrpt, &
      stpb, stpd, ldstpd, sclb, scld, ldscld, &
      lrwork, liwork, tempret, info, lower, upper)
   !! Perform error checking and initialization for a new fit. If `info` is nonzero on return,
   !! an error was found.

      use odrpack_kinds, only: zero, ten, p5 => half
      use odrpack_core, only: check_inputs, check_jac, derstep, eta_fcn, fctrw, &
                              move_beta, pack_vec, select_row, scale_mat, unpack_vec
      use odrpack_reports, only: print_errors
      use blas_interfaces, only: ddot

      type(workspace_t), intent(in) :: ws
         !! Named access to the work arrays. Their values are updated.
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
      real(dp), intent(in) :: we(ldwe, ld2we, q)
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
      integer, intent(in) :: job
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
         !! Print control variable for the final summary, if not included in `iprint`. Error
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
      integer, intent(in) :: lrwork
         !! Length of array `rwork`.
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.
      integer, intent(in) :: liwork
         !! Length of array `iwork`.
      integer, intent(out) :: info
         !! Variable designating why the computations were stopped.
      real(dp), intent(in) :: lower(np)
         !! Lower bound for `beta`.
      real(dp), intent(in) :: upper(np)
         !! Upper bound for `beta`.

      ! Local scalars
      integer :: k

      ! Local arrays
      real(dp) :: betaj(np), wrk0(q, q)
      integer :: interval(np)

      type(options_t) :: opt

      ! Variable Definitions (alphabetically)
      !  BETAJ:    The parameters to use in the derivative checking algorithm.
      !  INTERVAL: Specifies which checks can be performed when checking derivatives based on the
      !            interval of the bound constraints.
      !  OPT:      The options encoded in JOB.
      !  WRK0:     A work array for the factorization of WE. The work space has no array of this
      !            size if Q > N.

      opt = decode_options(job, 0)

      ! The block is left as soon as an error is found
      initialization: block

         ! Perform error checking
         info = 0
         call check_inputs(n, m, np, q, &
                           opt%isodr, opt%anajac, &
                           beta, ifixb, &
                           ldifx, ldscld, ldstpd, ldwe, ld2we, ldwd, ld2wd, &
                           lrwork, ws%lrwkmin, liwork, ws%liwkmin, &
                           sclb, scld, stpb, stpd, &
                           info, &
                           lower, upper)
         if (info > 0) then
            exit initialization
         end if

         ! Initialize work space as necessary. The work arrays were set to zero in ODR, except
         ! for the initial values of DELTA
         call init_workspace(ws, n, m, np, opt%isodr, opt%initd, &
                             x, ifixx, ldifx, scld, ldscld, beta, sclb, &
                             sstol, partol, maxit, taufac, &
                             job, iprint, lunerr, lunrpt, lower, upper)

         ws%msgb(1) = -1
         ws%msgd(1) = -1
         ws%tau = -ws%taufac

         ! Set up for parameter estimation
         ! Pull BETA's to be estimated and corresponding scale values
         call pack_vec(np, ws%npp, ws%betac, beta, ifixb)
         call pack_vec(np, ws%npp, ws%ss, ws%ssf, ifixb)

         ! Check that WD is positive definite and WE is positive semidefinite,
         ! saving factorization of WE, and counting number of nonzero weights
         call fctrw(n, m, q, ws%npp, &
                    opt%isodr, &
                    we, ldwe, ld2we, wd, ldwd, ld2wd, &
                    wrk0, ws%wrk4, &
                    ws%we1, ws%nnzw, info)

         if (info /= 0) then
            exit initialization
         end if

         ! Evaluate the predicted values and weighted EPSILONS at the starting point
         call unpack_vec(np, ws%betac, beta, ifixb)
         ws%xplusd = x + ws%delta

         ws%istop = 0
         call model%fcn(n, m, q, np, ldifx, beta, ws%xplusd, ifixb, ifixx, 002, &
                        ws%fn, ws%wrk6, ws%wrk1, ws%istop, model%data)

         if (ws%istop == 0) then
            ws%nfev = ws%nfev + 1
            call weight_residuals(ws, n, q, y, ldwe, ld2we, opt%implicit, tempret)
         else
            info = 52000
            exit initialization
         end if

         ! Compute norm of the initial estimates
         call scale_mat(ws%npp, 1, ws%ss, &
                        ws%npp, 1, ws%betac, tempret(1:ws%npp, 1:1))
         ws%wrk(1:ws%npp) = tempret(1:ws%npp, 1)

         if (opt%isodr) then
            call scale_mat(n, m, ws%tt, &
                           ws%ldtt, 1, ws%delta, tempret(1:n, 1:m))
            ws%wrk(ws%npp + 1:ws%npp + n*m) = reshape(tempret(1:n, 1:m), [n*m])
            ws%pnorm = norm2(ws%wrk(1:ws%npp + n*m))
         else
            ws%pnorm = norm2(ws%wrk(1:ws%npp))
         end if

         ! Compute sum of squares of the weighted EPSILONS and weighted DELTAS
         ws%wss(3) = sum(ws%f**2)
         if (opt%isodr) then
            call scale_mat(n, m, wd, ldwd, ld2wd, ws%delta, tempret(1:n, 1:m))
            ws%wrk(1:n*m) = reshape(tempret(1:n, 1:m), [n*m])
            ws%wss(2) = ddot(n*m, ws%delta, 1, ws%wrk, 1)
         else
            ws%wss(2) = zero
         end if
         ws%wss(1) = ws%wss(3) + ws%wss(2)

         ! Select first row of X + DELTA that contains no zeros
         ws%nrow = -1
         call select_row(n, m, ws%xplusd, ws%nrow)

         ! Set number of good digits in function results
         if (ndigit < 2) then
            ws%neta = -1
            call eta_fcn(model, &
                         n, m, np, q, &
                         ws%xplusd, beta, ws%epsmac, ws%nrow, &
                         ws%betan, ws%fn, &
                         ifixb, ifixx, ldifx, &
                         ws%istop, ws%nfev, ws%eta, ws%neta, &
                         ws%wrk1, ws%wrk2, ws%wrk6, ws%wrk7, &
                         info, &
                         lower, upper)
            if (ws%istop /= 0 .or. info /= 0) then
               if (info == 0) then
                  info = 53000
               end if
               ws%neta = 0
               ws%eta = zero
               exit initialization
            else
               ws%neta = -ws%neta
            end if
         else
            ws%neta = min(ndigit, int(p5 - log10(ws%epsmac)))
            ws%eta = max(ws%epsmac, ten**(-ndigit))
         end if

         ! Check bounds are large enough for derivative calculations. Fixed parameters need no
         ! derivatives.
         if (.not. opt%anajac .or. opt%chkjac) then
            do k = 1, np
               if (ifixb(1) >= 0 .and. ifixb(k) == 0) cycle
               if (upper(k) - abs(2*derstep(merge(1, 0, opt%cdjac), k, upper(k), ws%ssf, &
                                            stpb, ws%neta)) < lower(k)) then
                  info = 90020
                  exit initialization
               end if
            end do
         end if

         ! Check derivatives if necessary
         if (opt%chkjac .and. opt%anajac) then
            ws%ntol = -1

            ! Ensure beta is not too close to bounds for the derivative check
            betaj = beta
            call move_beta(np, betaj, lower, upper, ws%ssf, stpb, ws%neta, ws%eta, interval)

            ! Check the derivatives
            call check_jac(model, &
                           n, m, np, q, &
                           beta, betaj, ws%xplusd, &
                           ifixb, ifixx, ldifx, stpb, stpd, ldstpd, &
                           ws%ssf, ws%tt, ws%ldtt, &
                           ws%eta, ws%neta, ws%ntol, ws%nrow, opt%isodr, ws%epsmac, &
                           ws%fn, ws%fjacb, ws%fjacd, &
                           ws%msgb, ws%msgd, ws%diff, &
                           ws%istop, ws%nfev, ws%njev, &
                           ws%wrk1, ws%wrk2, ws%wrk6, &
                           interval)
            if (ws%istop /= 0) then
               info = 54000
            elseif (ws%msgb(1) /= 0 .or. ws%msgd(1) /= 0) then
               info = 40000
            end if
         else
            ! Indicate user supplied derivatives were not checked
            ws%msgb(1) = -1
            ws%msgd(1) = -1
         end if

      end block initialization

      ! Print appropriate error messages
      if ((info /= 0) .or. (ws%msgb(1) /= -1)) then
         ! (for implicit models, IPRINT does not include the digit of the final summary)
         if (lunerr /= 0 .and. (iprint /= 0 .or. iprstop /= 0)) then
            call print_errors &
               (info, lunerr, &
                n, m, np, q, &
                ldscld, ldstpd, ldwe, ld2we, ldwd, ld2wd, &
                ws%lrwkmin, ws%liwkmin, &
                ws%fjacb, ws%fjacd, &
                ws%diff, ws%msgb, opt%isodr, ws%msgd, &
                ws%xplusd, ws%nrow, ws%neta, ws%ntol)
         end if

         ! Set INFO to reflect errors in the user supplied Jacobians
         if (info == 40000) then
            if (ws%msgb(1) == 2 .or. ws%msgd(1) == 2) then
               if (ws%msgb(1) == 2) then
                  info = info + 1000
               end if
               if (ws%msgd(1) == 2) then
                  info = info + 100
               end if
            else
               info = 0
            end if
         end if
      end if

   end subroutine initialize

   impure subroutine resume( &
      ws, n, q, y, ldwe, ld2we, implicit, &
      job, iprint, sstol, partol, maxit, tempret, info)
   !! Prepare the work space to continue a previous fit.

      use odrpack_kinds, only: zero, one

      type(workspace_t), intent(in) :: ws
         !! Named access to the work arrays. Their values are updated.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: q
         !! Number of responses per observation.
      real(dp), intent(in) :: y(n, q)
         !! Dependent variable. Unused when the model is implicit.
      integer, intent(in) :: ldwe
         !! Leading dimension of array `we`.
      integer, intent(in) :: ld2we
         !! Second dimension of array `we`.
      logical, intent(in) :: implicit
         !! Variable designating whether the solution is by implicit ODR (`.true.`) or explicit
         !! ODR (`.false.`).
      integer, intent(in) :: job
         !! Variable controlling problem initialization and computational method.
      integer, intent(in) :: iprint
         !! Print control variable. If negative, the previous value is kept.
      real(dp), intent(in) :: sstol
         !! Sum-of-squares convergence stopping tolerance. If not in `[0, 1)`, the previous value
         !! is kept.
      real(dp), intent(in) :: partol
         !! Parameter convergence stopping tolerance. If not in `[0, 1)`, the previous value is
         !! kept.
      integer, intent(in) :: maxit
         !! Number of additional iterations allowed. If negative, the default value (10) is used.
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.
      integer, intent(inout) :: info
         !! Variable designating why the computations were stopped. Reset to zero if further
         !! iterations are allowed.

      ! Reset maximum number of iterations
      if (maxit >= 0) then
         ws%maxit = ws%niter + maxit
      else
         ws%maxit = ws%niter + 10
      end if

      if (ws%niter < ws%maxit) info = 0

      ws%job = job
      if (iprint >= 0) ws%iprint = iprint
      if (partol >= zero .and. partol < one) ws%partol = partol
      if (sstol >= zero .and. sstol < one) ws%sstol = sstol

      ! Recover the total number of Levenberg-Marquardt steps
      ws%olmavg = ws%olmavg*ws%niter

      call weight_residuals(ws, n, q, y, ldwe, ld2we, implicit, tempret)
      ws%wss(3) = sum(ws%f**2)
      ws%wss(1) = ws%wss(3) + ws%wss(2)

   end subroutine resume

   subroutine weight_residuals(ws, n, q, y, ldwe, ld2we, implicit, tempret)
   !! Compute the weighted `epsilon`s `ws%f` for the predicted values `ws%fn`.

      use odrpack_core, only: scale_mat

      type(workspace_t), intent(in) :: ws
         !! Named access to the work arrays. Their values are updated.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: q
         !! Number of responses per observation.
      real(dp), intent(in) :: y(n, q)
         !! Dependent variable. Unused when the model is implicit.
      integer, intent(in) :: ldwe
         !! Leading dimension of array `we`.
      integer, intent(in) :: ld2we
         !! Second dimension of array `we`.
      logical, intent(in) :: implicit
         !! Variable designating whether the solution is by implicit ODR (`.true.`) or explicit
         !! ODR (`.false.`).
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.

      if (implicit) then
         ws%f = ws%fn
      else
         ws%f = ws%fn - y
      end if
      call scale_mat(n, q, ws%we1, ldwe, ld2we, ws%f, tempret(1:n, 1:q))
      ws%f = tempret(1:n, 1:q)

   end subroutine weight_residuals

   impure subroutine odrsolve( &
      head, firstitr, printpen, &
      model, n, m, np, q, beta, y, x, &
      we, ldwe, ld2we, wd, ldwd, ld2wd, &
      ifixb, ifixx, ldifx, &
      stpb, stpd, ldstpd, &
      ws, tempret, info, iprstop)
   !! Iteratively compute least squares solution.

      use odrpack_kinds, only: zero, one
      use odrpack_core, only: eval_jac, pack_vec, scale_mat, trust_region_bounded, &
                              unpack_vec, vcv_beta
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
      real(dp), intent(inout) :: beta(np)
         !! Model parameters.
      real(dp), intent(in) :: y(n, q)
         !! Dependent variable. Unused when the model is implicit.
      real(dp), intent(in) :: x(n, m)
         !! Explanatory variable.
      real(dp), intent(in) :: we(ldwe, ld2we, q)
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
      real(dp), intent(in) :: stpb(np)
         !! Relative step used for computing finite difference derivatives with respect
         !! to each `beta`.
      real(dp), intent(in) :: stpd(ldstpd, m)
         !! Relative step used for computing finite difference derivatives with respect
         !! to `delta`.
      integer, intent(in) :: ldstpd
         !! Leading dimension of array `stpd`.
      type(workspace_t), intent(in) :: ws
         !! Named access to the work arrays. Their values are updated.
      real(dp), intent(inout) :: tempret(:, :)
         !! Temporary work array for holding return values before copying to a lower rank array.
      integer, intent(inout) :: info
         !! Variable designating why the computations were stopped.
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
      real(dp) :: actred, cross, dirder, prered, ratio, rnorm, rnormn, rss, temp, temp1, temp2, &
                  tsnorm

      integer, parameter :: ludflt = output_unit
      integer :: i, istopc, iwrk, l, looped, nlms, npu
      logical :: cnvpar, cnvss, didvcv, intdbl, lstep, pivoted, shifted, stopped

      ! Local arrays
      real(dp) :: loweru(np), upperu(np)

      type(options_t) :: opt

      ! Variable Definitions (alphabetically)
      !  ACTRED:   The actual relative reduction in the sum-of-squares.
      !  CNVPAR:   The variable designating whether parameter convergence was attained
      !            (TRUE) or not (FALSE).
      !  CNVSS:    The variable designating whether sum-of-squares convergence was attained
      !            (TRUE) or not (FALSE).
      !  CROSS:    The inner product of the weighted errors and their predicted change.
      !  DIDVCV:   The variable designating whether the covariance matrix was computed
      !            (TRUE) or not (FALSE).
      !  DIRDER:   The directional derivative.
      !  INTDBL:   The variable designating whether internal doubling is to be used (TRUE)
      !            or not (FALSE).
      !  ISTOPC:   The variable designating whether the computations were stopped due to some
      !            numerical error within TRUST_REGION_BOUNDED or VCV_BETA.
      !  LOOPED:   A counter used to determine how many times the subloop has been executed,
      !            where if the count becomes large enough the computations will be stopped.
      !  LOWERU:   The lower bound for unfixed BETAs.
      !  LSTEP:    The variable designating whether a successful step has been found (TRUE)
      !            or not (FALSE).
      !  LUDFLT:   The default logical unit number, used for computation reports to the screen.
      !  NLMS:     The number of Levenberg-Marquardt steps taken.
      !  NPU:      The number of unfixed parameters.
      !  OPT:      The options encoded in JOB and IPRINT.
      !  PIVOTED:  The variable designating whether JPVT holds the pivot vector (TRUE), or the
      !            values set at the end of the previous call, if any (FALSE).
      !  PRERED:   The predicted relative reduction in the sum-of-squares.
      !  RATIO:    The ratio of the actual relative reduction to the predicted relative reduction
      !            in the sum-of-squares.
      !  RNORM:    The norm of the weighted errors.
      !  RNORMN:   The new norm of the weighted errors.
      !  RSS:      The residual sum of squares.
      !  SHIFTED:  The variable designating whether the step moves parameters onto a bound (TRUE)
      !            or not (FALSE).
      !  STOPPED:  The variable designating whether the computations were stopped by an error or by
      !            the user (TRUE) or not (FALSE).
      !  TSNORM:   The norm of the scaled step.
      !  UPPERU:   The upper bound for unfixed BETAs.

      ! Save the initial values of BETA
      ws%beta0 = beta

      ! Initialize necessary variables
      opt = decode_options(ws%job, ws%iprint)
      ws%fs = ws%fn
      didvcv = .false.
      intdbl = .false.
      lstep = .true.
      pivoted = .false.

      call pack_vec(np, npu, loweru, ws%lower, ifixb)
      call pack_vec(np, npu, upperu, ws%upper, ifixb)
      rnorm = sqrt(ws%wss(1))

      ! Print initial summary if desired
      call report(1, opt%print_initial, ifixb)

      stopped = .false.

      if (rnorm == zero) then
         ! Initial estimates are exact solution
         info = 1
         ws%olmavg = zero
         ws%istop = 0

      elseif (ws%niter >= ws%maxit) then
         ! Number of iterations already equals maximum permitted. For implicit models, this is the
         ! last call for a fit that has ended already, so INFO must be kept.
         if (.not. opt%implicit) info = 4
         ws%istop = 0

      else

         ! Initialize the pivoting in case the computations are stopped before the first step
         ws%jpvt = [(i, i=1, np)]
         pivoted = .true.

         ! Iterate until convergence, or until the computations are stopped
         iterations: do

            ws%niter = ws%niter + 1
            ws%rnorms = rnorm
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
                  call trust_region_bounded(n, m, np, q, ws%npp, &
                                            ws%f, ws%fjacb, ws%fjacd, &
                                            wd, ldwd, ld2wd, ws%ss, ws%tt, ws%ldtt, ws%delta, &
                                            ws%betac, loweru, upperu, &
                                            ws%alpha, ws%tau, ws%eta, opt%isodr, &
                                            ws%wrk6, ws%omega, &
                                            ws%u, ws%qraux, ws%jpvt, &
                                            ws%s, ws%t, nlms, ws%rcond, ws%irank, &
                                            ws%bound, shifted, &
                                            ws%wrk1, ws%wrk2, ws%wrk3, &
                                            ws%wrk4, ws%wrk5, ws%wrk, size(ws%wrk), istopc)
               end if
               if (istopc /= 0) then
                  info = istopc
                  stopped = .true.
                  exit iterations
               end if
               ws%olmavg = ws%olmavg + nlms

               ! Compute BETAN = BETAC + S
               !         DELTAN = DELTA + T
               ws%betan = ws%betac + ws%s
               if (opt%isodr) ws%deltan = ws%delta + ws%t

               ! Make sure that rounding errors do not move parameters off their bounds
               do i = 1, npu
                  if (ws%bound(i) == 2) then
                     ws%betan(i) = loweru(i)
                  elseif (ws%bound(i) /= 0) then
                     ws%betan(i) = upperu(i)
                  end if
               end do

               ! Compute norm of scaled steps S and T (TSNORM)
               tsnorm = scaled_norm(ws%s, ws%t)

               ! Compute scaled predicted reduction
               iwrk = 0
               do l = 1, q
                  do i = 1, n
                     iwrk = iwrk + 1
                     ws%wrk(iwrk) = dot_product(ws%fjacb(i, 1:ws%npp, l), ws%s(1:ws%npp))
                     if (opt%isodr) then
                        ws%wrk(iwrk) = ws%wrk(iwrk) + dot_product(ws%fjacd(i, :, l), ws%t(i, :))
                     end if
                  end do
               end do

               if (shifted) cross = dot_product(ws%wrk(1:n*q), reshape(ws%f, [n*q]))

               if (opt%isodr) then
                  temp = weighted_sumsq(ws%t)
                  if (shifted) cross = cross + ddot(n*m, ws%delta, 1, &
                                                    ws%wrk(n*q + 1:n*q + n*m), 1)
                  temp1 = ddot(n*q, ws%wrk, 1, ws%wrk, 1) + temp
                  temp1 = sqrt(temp1)/rnorm
               else
                  temp1 = norm2(ws%wrk(1:n*q))/rnorm
               end if
               temp2 = sqrt(ws%alpha)*tsnorm/rnorm
               prered = temp1**2 + temp2**2/p5

               dirder = -(temp1**2 + temp2**2)

               ! The expressions above do not hold if the step moves parameters onto a bound
               if (shifted) then
                  dirder = min(cross/rnorm**2, zero)
                  prered = max(-(2*dirder + temp1**2), zero)
               end if

               ! Evaluate predicted values at new point
               call unpack_vec(np, ws%betan, beta, ifixb)
               ws%xplusd = x + ws%deltan
               ws%istop = 0
               call model%fcn(n, m, q, np, ldifx, beta, ws%xplusd, ifixb, ifixx, 002, &
                              ws%fn, ws%wrk6, ws%wrk1, ws%istop, model%data)
               if (ws%istop == 0) then
                  ws%nfev = ws%nfev + 1
               end if

               if (ws%istop < 0) then
                  ! Set INFO to indicate user has stopped the computations in FCN
                  info = 51000
                  stopped = .true.
                  exit iterations
               elseif (ws%istop > 0) then
                  ! Set norm to indicate step should be rejected
                  rnormn = rnorm/(p1*p75)
               else
                  ! Compute norm of new weighted EPSILONS and weighted DELTAS (RNORMN)
                  call get_residuals(ws%fn, ws%wrk)
                  call scale_mat(n, q, ws%we1, ldwe, ld2we, ws%wrk, tempret(1:n, 1:q))
                  ws%wrk(1:n*q) = reshape(tempret(1:n, 1:q), [n*q])
                  if (opt%isodr) then
                     temp = weighted_sumsq(ws%deltan)
                     rnormn = sqrt(ddot(n*q, ws%wrk, 1, ws%wrk, 1) + temp)
                  else
                     rnormn = norm2(ws%wrk(1:n*q))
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
               if (intdbl .and. (ratio < p0001 .or. rnormn > ws%rnorms)) then
                  ws%istop = 0
                  ws%tau = ws%tau*p5
                  ws%alpha = ws%alpha/p5
                  ws%betan(1:ws%npp) = ws%betas(1:ws%npp)
                  ws%deltan = ws%deltas
                  ws%fn = ws%fs
                  actred = ws%actrs
                  prered = ws%prers
                  rnormn = ws%rnorms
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
                  ws%tau = temp*min(ws%tau, tsnorm/p1)
                  ! For implicit models, TAU is not used to test convergence, so it must not shrink
                  ! to zero
                  if (opt%implicit) ws%tau = max(ws%tau, taumin)
                  ws%alpha = ws%alpha/temp
               elseif (ws%alpha == zero) then
                  ws%tau = tsnorm/p5
               elseif (ratio >= p75 .and. nlms <= 11) then
                  ! Step qualifies for internal doubling
                  !  - Update TAU and ALPHA
                  !  - Save information for current point
                  intdbl = .true.
                  ws%tau = tsnorm/p5
                  ws%alpha = ws%alpha*p5
                  ws%betas(1:ws%npp) = ws%betan(1:ws%npp)
                  ws%deltas = ws%deltan
                  ws%fs = ws%fn
                  ws%actrs = actred
                  ws%prers = prered
                  ws%rnorms = rnormn
               end if

               ! If internal doubling, skip convergence checks
               if (intdbl .and. ws%tau > zero) then
                  ws%int2 = ws%int2 + 1
                  cycle steps
               end if

               ! Check acceptance
               if (ratio >= p0001) then
                  ws%fs = ws%fn
                  call get_residuals(ws%fs, ws%f)
                  call scale_mat(n, q, ws%we1, ldwe, ld2we, ws%f, tempret(1:n, 1:q))
                  ws%f = tempret(1:n, 1:q)
                  ws%betac(1:ws%npp) = ws%betan(1:ws%npp)
                  ws%delta = ws%deltan
                  rnorm = rnormn
                  ws%pnorm = scaled_norm(ws%betac, ws%delta)
                  lstep = .true.
               else
                  lstep = .false.
               end if

               ! Test convergence
               info = 0
               cnvss = rnorm == zero &
                       .or. &
                       (abs(actred) <= ws%sstol .and. &
                        prered <= ws%sstol .and. &
                        p5*ratio <= one)
               cnvpar = (ws%tau <= ws%partol*ws%pnorm) .and. (.not. opt%implicit)
               if (cnvss) info = 1
               if (cnvpar) info = 2
               if (cnvss .and. cnvpar) info = 3

               ! Print iteration report
               if (info /= 0 .or. lstep) then
                  if (opt%print_iter /= 0 .and. opt%print_freq /= 0 .and. ws%lunrpt /= 0) then
                     if (opt%print_freq == 1 .or. mod(ws%niter, opt%print_freq) == 1) then
                        call unpack_vec(np, ws%betac, beta, ifixb)
                        ws%wss(1) = rnorm*rnorm
                        call report(2, opt%print_iter, ifixb)
                        firstitr = .false.
                        printpen = .false.
                     end if
                  end if
               end if

               ! Check if finished
               if (info /= 0) exit iterations
               if (lstep) exit steps

            end do steps

            if (ws%niter >= ws%maxit) then
               info = 4
               exit iterations
            end if

         end do iterations

      end if

      if (.not. stopped) then

         call set_solution()

         ! Compute covariance matrix of estimated parameters in upper NP by NP portion
         ! of RWORK(VCV) if requested
         if (opt%dovcv .and. ws%istop == 0) then

            ! Re-evaluate Jacobian at final solution, if requested
            ! Otherwise, Jacobian from beginning of last iteration will be used
            ! to compute covariance matrix
            if (opt%redoj) call update_jacobian(stopped)

            if (.not. stopped .and. (opt%redoj .or. ws%niter >= 1)) then
               if (opt%implicit) then
                  rss = weighted_sumsq(ws%delta)
               else
                  rss = rnorm*rnorm
               end if
               call vcv_beta(n, m, np, q, ws%npp, &
                             ws%f, ws%fjacb, ws%fjacd, &
                             wd, ldwd, ld2wd, ws%ssf, ws%ss, ws%tt, ws%ldtt, ws%delta, &
                             ws%eta, opt%isodr, &
                             ws%vcv, ws%sd, &
                             ws%wrk6, ws%omega, &
                             ws%u, ws%qraux, ws%jpvt, &
                             ws%s, ws%t, ws%irank, ws%rcond, rss, ws%idf, ws%rvar, ifixb, &
                             ws%wrk1, ws%wrk2, ws%wrk3, ws%wrk4, &
                             ws%wrk5, ws%wrk, size(ws%wrk), istopc)
               pivoted = .true.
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
            ws%betac(1:ws%npp) = ws%betas(1:ws%npp)
            ws%delta = ws%deltas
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

         if (level == 0 .or. ws%lunrpt == 0) return

         ! Short (1) or long (2) report
         lunit = [ws%lunrpt, ludflt]
         ipr(1) = merge(2, 2 - mod(level, 2), level >= 6)
         ipr(2) = merge(2, 1, level >= 5)
         ncopies = merge(2, 1, level >= 3 .and. ws%lunrpt /= ludflt)

         do i = 1, ncopies
            call print_reports(ipr(i), lunit(i), &
                               head, printpen, firstitr, didvcv, stage, &
                               n, m, np, q, ws%npp, ws%nnzw, &
                               ws%msgb, ws%msgd, beta, y, x, ws%delta, &
                               we, ldwe, ld2we, wd, ldwd, ld2wd, &
                               ifix, ifixx, ldifx, &
                               ws%lower, ws%upper, &
                               ws%ssf, ws%tt, ws%ldtt, stpb, stpd, ldstpd, &
                               ws%job, ws%neta, ws%taufac, ws%sstol, ws%partol, ws%maxit, &
                               ws%wss, ws%rvar, ws%idf, ws%sd, &
                               ws%niter, ws%nfev, ws%njev, actred, prered, &
                               ws%tau, ws%pnorm, ws%alpha, ws%f, ws%rcond, ws%irank, info, ws%istop)
         end do

      end subroutine report

      impure subroutine finalize()
      !! Store the results in the work arrays, encode `info`, and print the final summary.

         integer :: i, j

         ! FN may refer to a rejected step - return the predicted values of the best point, which
         ! are also the starting point for a restart (including the next call for an implicit
         ! model)
         ws%fn = ws%fs

         ! Set JPVT to indicate dropped, fixed and estimated parameters. Without new pivot vector,
         ! the values of the previous call are still valid, if there was one.
         if (pivoted) then
            ws%wrk3 = ws%jpvt
            ws%jpvt = -2
            do i = 1, ws%npp
               j = int(ws%wrk3(i))
               if (i <= ws%npp - ws%irank) then
                  ws%jpvt(j) = 1
               else
                  ws%jpvt(j) = -1
               end if
            end do
            if (ws%npp < np) then
               j = ws%npp
               do i = np, 1, -1
                  if (ifixb(i) == 0) then
                     ws%jpvt(i) = 0
                  else
                     ws%jpvt(i) = ws%jpvt(j)
                     j = j - 1
                  end if
               end do
            end if
         elseif (.not. opt%restart) then
            ws%jpvt = -2
         end if

         ! Compute average number of Levenberg-Marquardt steps for return to user
         if (ws%niter >= 1) then
            ws%olmavg = ws%olmavg/ws%niter
         else
            ws%olmavg = zero
         end if

         ! Compute weighted sums of squares for return to user
         call scale_mat(n, q, ws%we1, ldwe, ld2we, ws%f, ws%wrk(1:n*q))
         ws%wss(3) = ddot(n*q, ws%wrk, 1, ws%wrk, 1)
         if (opt%isodr) then
            ws%wss(2) = weighted_sumsq(ws%delta)
         else
            ws%wss(2) = zero
         end if
         ws%wss(1) = ws%wss(2) + ws%wss(3)

         ! Encode existence of questionable results into info
         ! (INFO > 60000 was already encoded in a previous call for an implicit model)
         if (info <= 9 .or. info == 60000) then
            if (ws%msgb(1) == 1 .or. ws%msgd(1) == 1) then
               info = info + 1000
            end if
            if (ws%istop /= 0) then
               info = info + 100
            end if
            if (ws%irank >= 1) then
               if (ws%npp > ws%irank) then
                  info = info + 10
               else
                  info = info + 20
               end if
            end if
         end if

         ! Print final summary
         ! For implicit models, these errors end the computations before the last call
         if (info/10000 == 5 .or. info == 60001) then
            opt%print_final = max(opt%print_final, iprstop)
         end if
         call report(3, opt%print_final, ws%jpvt)

      end subroutine finalize

      subroutine set_solution()
      !! Set the values returned to the user for the best point: `beta`, unweighted `epsilon`s and
      !! `x + delta`.

         call get_residuals(ws%fs, ws%f)
         call unpack_vec(np, ws%betac, beta, ifixb)
         ws%xplusd = x + ws%delta

      end subroutine set_solution

      subroutine update_jacobian(failed)
      !! Evaluate the weighted Jacobian at the best point found so far.

         logical, intent(out) :: failed
            !! Variable designating whether the computations must be stopped (`.true.`)
            !! or not (`.false.`).

         call eval_jac(model, &
                       opt%anajac, opt%cdjac, &
                       n, m, np, q, &
                       ws%betac, beta, stpb, &
                       ifixb, ifixx, ldifx, &
                       x, ws%delta, ws%xplusd, stpd, ldstpd, &
                       ws%ssf, ws%tt, ws%ldtt, ws%neta, ws%fs, &
                       ws%t, ws%wrk1, ws%wrk2, ws%wrk3, ws%wrk6, tempret, &
                       ws%fjacb, opt%isodr, ws%fjacd, ws%we1, ldwe, ld2we, &
                       ws%njev, ws%nfev, ws%istop, info, &
                       ws%lower, ws%upper)
         if (ws%istop /= 0) info = 51000
         failed = ws%istop /= 0 .or. info == 50300 .or. info == 60001

      end subroutine update_jacobian

      pure subroutine get_residuals(fval, res)
      !! Compute the unweighted `epsilon`s for given predicted values.

         real(dp), intent(in) :: fval(n, q)
            !! Predicted values.
         real(dp), intent(out) :: res(n, q)
            !! Unweighted `epsilon`s.

         if (opt%implicit) then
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

         call scale_mat(ws%npp, 1, ws%ss, ws%npp, 1, b, ws%wrk(1:ws%npp))
         if (opt%isodr) then
            call scale_mat(n, m, ws%tt, ws%ldtt, 1, d, ws%wrk(ws%npp + 1:ws%npp + n*m))
            res = norm2(ws%wrk(1:ws%npp + n*m))
         else
            res = norm2(ws%wrk(1:ws%npp))
         end if

      end function scaled_norm

      real(dp) function weighted_sumsq(d) result(res)
      !! Compute the weighted sum-of-squares of `d`, and store the weighted values in
      !! `wrk(n*q + 1:n*q + n*m)`.

         real(dp), intent(in) :: d(n, m)
            !! Values for `delta`.

         call scale_mat(n, m, wd, ldwd, ld2wd, d, ws%wrk(n*q + 1:n*q + n*m))
         res = ddot(n*m, d, 1, ws%wrk(n*q + 1:n*q + n*m), 1)

      end function weighted_sumsq

   end subroutine odrsolve

   pure type(options_t) function decode_options(job, iprint) result(res)
   !! Decode the digits of `job` and `iprint`.

      use odrpack_core, only: set_flags

      integer, intent(in) :: job
         !! Variable controlling problem initialization and computational method.
      integer, intent(in) :: iprint
         !! Print control variable, without default values.

      call set_flags(job, res%restart, res%initd, res%dovcv, res%redoj, res%anajac, res%cdjac, &
                     res%chkjac, res%isodr, res%implicit)

      res%print_initial = mod(iprint, 10000)/1000
      res%print_iter = mod(iprint, 1000)/100
      res%print_freq = mod(iprint, 100)/10
      res%print_final = mod(iprint, 10)

   end function decode_options

   subroutine bind_workspace( &
      ws, n, m, q, np, ldwe, ld2we, isodr, rwork, iwork)
   !! Associate the components of `ws` with their storage locations in the work arrays.

      use odrpack_core, only: loc_iwork, loc_rwork

      type(workspace_t), intent(out) :: ws
         !! Named access to the work arrays.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: m
         !! Number of columns of data in the explanatory variable.
      integer, intent(in) :: q
         !! Number of responses per observation.
      integer, intent(in) :: np
         !! Number of function parameters.
      integer, intent(in) :: ldwe
         !! Leading dimension of array `we`.
      integer, intent(in) :: ld2we
         !! Second dimension of array `we`.
      logical, intent(in) :: isodr
         !! Variable designating whether the solution is by ODR (`.true.`) or by OLS (`.false.`).
      real(dp), intent(inout), target, contiguous :: rwork(:)
         !! Real work space.
      integer, intent(inout), target, contiguous :: iwork(:)
         !! Integer work space.

      ! Locations in the work arrays: each component has the name of its location, without the `i`
      integer :: msgbi, msgdi, jpvti, istopi, nnzwi, nppi, idfi, jobi, iprinti, lunerri, &
                 lunrpti, nrowi, ntoli, netai, maxiti, niteri, nfevi, njevi, int2i, iranki, &
                 ldtti, boundi
      integer :: deltai, fi, xplusdi, fni, sdi, vcvi, rvari, wssi, wssdeli, wssepsi, rcondi, &
                 etai, olmavgi, taui, alphai, actrsi, pnormi, rnormsi, prersi, partoli, sstoli, &
                 taufaci, epsmaci, beta0i, betaci, betasi, betani, si, ssi, ssfi, qrauxi, ui, &
                 fsi, fjacbi, we1i, diffi, deltasi, deltani, ti, tti, omegai, fjacdi, wrk1i, &
                 wrk2i, wrk3i, wrk4i, wrk5i, wrk6i, wrk7i, loweri, upperi

      call loc_iwork(m, q, np, msgbi, msgdi, jpvti, istopi, nnzwi, nppi, idfi, jobi, iprinti, &
                     lunerri, lunrpti, nrowi, ntoli, netai, maxiti, niteri, nfevi, njevi, &
                     int2i, iranki, ldtti, boundi, ws%liwkmin)

      call loc_rwork(n, m, q, np, ldwe, ld2we, isodr, deltai, fi, xplusdi, fni, sdi, vcvi, &
                     rvari, wssi, wssdeli, wssepsi, rcondi, etai, olmavgi, taui, alphai, &
                     actrsi, pnormi, rnormsi, prersi, partoli, sstoli, taufaci, epsmaci, &
                     beta0i, betaci, betasi, betani, si, ssi, ssfi, qrauxi, ui, fsi, fjacbi, &
                     we1i, diffi, deltasi, deltani, ti, tti, omegai, fjacdi, wrk1i, wrk2i, &
                     wrk3i, wrk4i, wrk5i, wrk6i, wrk7i, loweri, upperi, ws%lrwkmin)

      ws%msgb(1:q*np + 1) => iwork(msgbi:msgbi + q*np)
      ws%msgd(1:q*m + 1) => iwork(msgdi:msgdi + q*m)
      ws%jpvt(1:np) => iwork(jpvti:jpvti + np - 1)
      ws%istop => iwork(istopi)
      ws%nnzw => iwork(nnzwi)
      ws%npp => iwork(nppi)
      ws%idf => iwork(idfi)
      ws%job => iwork(jobi)
      ws%iprint => iwork(iprinti)
      ws%lunerr => iwork(lunerri)
      ws%lunrpt => iwork(lunrpti)
      ws%nrow => iwork(nrowi)
      ws%ntol => iwork(ntoli)
      ws%neta => iwork(netai)
      ws%maxit => iwork(maxiti)
      ws%niter => iwork(niteri)
      ws%nfev => iwork(nfevi)
      ws%njev => iwork(njevi)
      ws%int2 => iwork(int2i)
      ws%irank => iwork(iranki)
      ws%ldtt => iwork(ldtti)
      ws%bound(1:np) => iwork(boundi:boundi + np - 1)

      ws%delta(1:n, 1:m) => rwork(deltai:deltai + n*m - 1)
      ws%f(1:n, 1:q) => rwork(fi:fi + n*q - 1)
      ws%xplusd(1:n, 1:m) => rwork(xplusdi:xplusdi + n*m - 1)
      ws%fn(1:n, 1:q) => rwork(fni:fni + n*q - 1)
      ws%sd(1:np) => rwork(sdi:sdi + np - 1)
      ws%vcv(1:np, 1:np) => rwork(vcvi:vcvi + np*np - 1)
      ws%rvar => rwork(rvari)
      ws%wss(1:3) => rwork(wssi:wssi + 2)
      ws%rcond => rwork(rcondi)
      ws%eta => rwork(etai)
      ws%olmavg => rwork(olmavgi)
      ws%tau => rwork(taui)
      ws%alpha => rwork(alphai)
      ws%actrs => rwork(actrsi)
      ws%pnorm => rwork(pnormi)
      ws%rnorms => rwork(rnormsi)
      ws%prers => rwork(prersi)
      ws%partol => rwork(partoli)
      ws%sstol => rwork(sstoli)
      ws%taufac => rwork(taufaci)
      ws%epsmac => rwork(epsmaci)
      ws%beta0(1:np) => rwork(beta0i:beta0i + np - 1)
      ws%betac(1:np) => rwork(betaci:betaci + np - 1)
      ws%betas(1:np) => rwork(betasi:betasi + np - 1)
      ws%betan(1:np) => rwork(betani:betani + np - 1)
      ws%s(1:np) => rwork(si:si + np - 1)
      ws%ss(1:np) => rwork(ssi:ssi + np - 1)
      ws%ssf(1:np) => rwork(ssfi:ssfi + np - 1)
      ws%qraux(1:np) => rwork(qrauxi:qrauxi + np - 1)
      ws%u(1:np) => rwork(ui:ui + np - 1)
      ws%fs(1:n, 1:q) => rwork(fsi:fsi + n*q - 1)
      ws%fjacb(1:n, 1:np, 1:q) => rwork(fjacbi:fjacbi + n*np*q - 1)
      ws%we1(1:ldwe, 1:ld2we, 1:q) => rwork(we1i:we1i + ldwe*ld2we*q - 1)
      ws%diff(1:q, 1:np + m) => rwork(diffi:diffi + q*(np + m) - 1)
      ws%deltas(1:n, 1:m) => rwork(deltasi:deltasi + n*m - 1)
      ws%deltan(1:n, 1:m) => rwork(deltani:deltani + n*m - 1)
      ws%t(1:n, 1:m) => rwork(ti:ti + n*m - 1)
      ws%tt(1:n*m) => rwork(tti:tti + n*m - 1)
      ws%omega(1:q, 1:q) => rwork(omegai:omegai + q*q - 1)
      ws%fjacd(1:n, 1:m, 1:q) => rwork(fjacdi:fjacdi + n*m*q - 1)
      ws%wrk1(1:n, 1:m, 1:q) => rwork(wrk1i:wrk1i + n*m*q - 1)
      ws%wrk2(1:n, 1:q) => rwork(wrk2i:wrk2i + n*q - 1)
      ws%wrk3(1:np) => rwork(wrk3i:wrk3i + np - 1)
      ws%wrk4(1:m, 1:m) => rwork(wrk4i:wrk4i + m*m - 1)
      ws%wrk5(1:m) => rwork(wrk5i:wrk5i + m - 1)
      ws%wrk6(1:n, 1:np, 1:q) => rwork(wrk6i:wrk6i + n*np*q - 1)
      ws%wrk7(1:5*q) => rwork(wrk7i:wrk7i + 5*q - 1)
      ws%lower(1:np) => rwork(loweri:loweri + np - 1)
      ws%upper(1:np) => rwork(upperi:upperi + np - 1)

      if (isodr) then
         ws%wrk(1:n*m*q + n*q) => rwork(wrk1i:wrk1i + n*m*q + n*q - 1)
      else
         ws%wrk(1:n*q) => rwork(wrk2i:wrk2i + n*q - 1)
      end if

   end subroutine bind_workspace

   subroutine init_workspace( &
      ws, n, m, np, isodr, initd, &
      x, ifixx, ldifx, scld, ldscld, beta, sclb, &
      sstol, partol, maxit, taufac, &
      job, iprint, lunerr, lunrpt, lower, upper)
   !! Store the options in the work space, and set the scales and the initial `delta`.

      use odrpack_kinds, only: zero, one, two, three
      use odrpack_core, only: scale_beta, scale_delta

      type(workspace_t), intent(in) :: ws
         !! Named access to the work arrays. Their values are updated.
      integer, intent(in) :: n
         !! Number of observations.
      integer, intent(in) :: m
         !! Number of columns of data in the independent variable.
      integer, intent(in) :: np
         !! Number of function parameters.
      logical, intent(in) :: isodr
         !! Variable designating whether the solution is by ODR (`.true.`) or by OLS (`.false.`).
      logical, intent(in) :: initd
         !! Variable designating whether `delta` is to be initialized to zero (`.true.`) or to the
         !! values already in the work space (`.false.`).
      real(dp), intent(in) :: x(n, m)
         !! Independent variable.
      integer, intent(in) :: ifixx(ldifx, m)
         !! Values designating whether the elements of `x` are fixed at their input values or not.
      integer, intent(in) :: ldifx
         !! Leading dimension of array `ifixx`.
      real(dp), intent(in) :: scld(ldscld, m)
         !! Scaling values for `delta`.
      integer, intent(in) :: ldscld
         !! Leading dimension of array `scld`.
      real(dp), intent(in) :: beta(np)
         !! Function parameters.
      real(dp), intent(in) :: sclb(np)
         !! Scaling values for `beta`.
      real(dp), intent(in) :: sstol
         !! Sum-of-squares convergence stopping criteria.
      real(dp), intent(in) :: partol
         !! Parameter convergence stopping criteria.
      integer, intent(in) :: maxit
         !! Maximum number of iterations allowed.
      real(dp), intent(in) :: taufac
         !! Factor used to compute the initial trust region diameter.
      integer, intent(in) :: job
         !! Variable controlling problem initialization and computational method.
      integer, intent(in) :: iprint
         !! Print control variable.
      integer, intent(in) :: lunerr
         !! Logical unit number used for error messages.
      integer, intent(in) :: lunrpt
         !! Logical unit number used for computation reports.
      real(dp), intent(in) :: lower(np)
         !! Lower bounds for the function parameters.
      real(dp), intent(in) :: upper(np)
         !! Upper bounds for the function parameters.

      ! Local scalars
      integer :: i, j

      ! Store value of machine precision
      ws%epsmac = epsilon(zero)

      ! Set tolerance for stopping criteria based on the change in the parameters
      if (partol < zero) then
         ws%partol = ws%epsmac**(two/three)
      else
         ws%partol = min(partol, one)
      end if

      ! Set tolerance for stopping criteria based on the change in the sum of squares of the
      ! weighted observational errors
      if (sstol < zero) then
         ws%sstol = sqrt(ws%epsmac)
      else
         ws%sstol = min(sstol, one)
      end if

      ! Set factor for computing trust region diameter at first iteration
      if (taufac <= zero) then
         ws%taufac = one
      else
         ws%taufac = min(taufac, one)
      end if

      ! Set maximum number of iterations
      if (maxit < 0) then
         ws%maxit = 50
      else
         ws%maxit = maxit
      end if

      ! Store problem initialization and computational method control variable
      ws%job = max(job, 0)

      ! Set print control
      if (iprint < 0) then
         ws%iprint = 2001
      else
         ws%iprint = iprint
      end if
      ws%lunerr = lunerr
      ws%lunrpt = lunrpt

      ! Compute scaling for BETA's and DELTA's
      if (sclb(1) <= zero) then
         call scale_beta(np, beta, ws%ssf)
      else
         ws%ssf = sclb
      end if

      if (isodr) then
         if (scld(1, 1) <= zero) then
            ws%ldtt = n
            call scale_delta(n, m, x, ws%tt, ws%ldtt)
         else
            ws%ldtt = ldscld
            ws%tt(1:ldscld*m) = reshape(scld, [ldscld*m])
         end if
      end if

      ! Initialize DELTA's as necessary
      if (initd .or. .not. isodr) then
         ws%delta = zero
      elseif (ifixx(1, 1) >= 0) then
         do j = 1, m
            do i = 1, n
               if (ifixx(min(i, ldifx), j) == 0) ws%delta(i, j) = zero
            end do
         end do
      end if

      ! Store bounds. No parameters are held at a bound yet.
      ws%lower = lower
      ws%upper = upper
      ws%bound = 0

   end subroutine init_workspace

end module odrpack
