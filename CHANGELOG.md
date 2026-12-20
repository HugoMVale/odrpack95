# Changelog

Notable changes in each release, most recent first. For older releases, see the
[release page](https://github.com/HugoMVale/odrpack95/releases).

## 3.5.1 (2026-12-20)

### Fixed

* **Thread safety**: Fix data race in `stop_message_c` and in the report routines, caused by gfortran's static string-length
temporaries for deferred-length function results. Concurrent calls could return empty or truncated messages, or garbled reports. The C
API is now thread-safe. The new procedure `stop_message_sub` returns the message as an `intent(out)` argument; `stop_message` is unchanged.

## 3.5.0 (2026-12-20)

Fits that ended normally with 3.4.0 give the same parameters, unless a case listed below applies. However, `info`, the standard
deviations, the number of function evaluations and the texts of the reports can differ. Programs that check for exact values of
`info` may need to be updated.

### Changed

* **Reports**: The final report no longer shows confidence intervals if there are no degrees of freedom (e.g. `n = np`). They had a width
of zero. A note is printed instead.
* **Error codes**: If no model function is given, `odr` returns the new code `info = 70001`, also from C if `fcn` is NULL. Previously,
the program crashed. The last digit can be added to the other codes for missing arguments (e.g. `71001`).
* **Error reports**: The call statement of `odr` in the error reports shows the current first argument, `model`, instead of `fcn`.
* **Stop messages**: The messages returned by `stop_message_c` list all conditions encoded in `info`, instead of only the first
one, and cover the codes for arrays with incorrect dimensions. Some texts were corrected. Messages can be longer than before (up to
about 310 characters).
* **Internal procedures**: `access_workspace` and `init_work` were removed from `odrpack_core`, and are no longer exported by the
shared library. They were only used internally; use `loc_rwork` and `loc_iwork` to find values in the work arrays.
`get_digit` was also removed from `odrpack_capi`.
* **Internal procedures**: `eval_jac`, `jac_cdiff` and `jac_fwdiff` (in `odrpack_core`) now only change `info` if an error occurs, and
`check_jac_value` only raises `msg1`. Programs that call them directly must set these arguments to zero first.
* **Private procedures**: The modules `odrpack_core` and `odrpack_reports` are now private by default. Procedures that are not used outside
their module are no longer accessible, nor exported by the shared library: `check_jac_curv`, `check_jac_fp`, `check_jac_zero`, `fpvb`,
`fpvd`, `ppf_normal`, `trust_region` and `vevtr`, and `print_error_derivative`, `print_error_fcn`, `print_report_final`,
`print_report_initial` and `print_report_iter`. Names that these modules import, such as `dp`, must be taken from their own modules.
* **Internal procedures**: `solve_trl` (in `odrpack_core`) only solves systems with upper triangular matrices without zeros on the
diagonal (`job = 2` and `job = 4`), the only ones needed. Fits take about 5 to 13% less time if the model is fast to evaluate.
* **Internal procedures**: `check_inputs` (in `odrpack_core`), `print_errors` and `print_error_inputs` (in `odrpack_reports`) no longer
check or report array dimensions, and have fewer arguments. `odr` already checked the dimensions before calling them.
* **Internal procedures**: `set_flags` (in `odrpack_core`) was replaced by the function `decode_options`, which returns the options encoded
in `job` and `iprint` as a value of type `options_t`. `print_reports` (in `odrpack_reports`) has these options as a new argument.
* **Tests**: Many Fortran tests were added, and the existing ones simplified. `test_error_detection` was merged into the new
`test_options`, `test_solution` is much shorter, with the same 23 cases, and common procedures are in the module `test_utils`. The
tests no longer write report files to `test/`.

### Added

* **Fortran API**: `stop_message` returns the message corresponding to an `info` code. Previously, this was only possible from C,
with `stop_message_c`.
* **Installation**: Meson and CMake now also install the C header and the Fortran modules, and Meson the static library. Previously,
the installed library could not be used without the source code.
* **Documentation**: The values of `job`, `iprint` and `info` are explained in [doc/index.md](/doc/index.md). The descriptions of `vcv`
now tell that it must still be multiplied by the residual variance, and those of `rwork` and `iwork` that their sizes must be exact.
The README has an example.

### Fixed

* **Fixed parameters**: If `ifixb` had a negative element after a first element of 0 or more, the parameter was not adjusted correctly, so
`beta` was wrong (with `ifixb = [1, -1, 1]`, the second parameter kept its starting value). Any nonzero value now means that the
parameter is not fixed, as documented.
* **Error codes**: If the model rejected the last step (`istop > 0`), `info` did not tell that the problem is not full rank or that
the derivatives are questionable (e.g. 102 instead of 112, or instead of 1102).
* **Weights**: Matrices in `we` that are not positive semidefinite were accepted if a diagonal element of the factorization was zero (e.g.
`[0, 1; 1, 1]`), and the fit used other weights than those given. They are now rejected (`info = 30010`).
* **Weights**: Singular matrices in `we` with at least three rows and rank 2 or higher could be rejected (`info = 30010`) because of rounding
errors, although they are positive semidefinite. They are now accepted.
* **C API**: `stop_message_c` did not null-terminate the message if the buffer was too small.
* **Status variables**: Several internal status variables were read before being set. Depending on the compiler, valid inputs or
correct derivatives could have been rejected, or the reason for convergence lost. No such case is known.
* **BLAS interfaces**: The arguments that `drotg` and `dswap` overwrite were declared as input (in `blas_interfaces`). Depending on the
compiler, the old values could have been used after the call. No such case is known in this library.
* **CMake**: The build type given by the user (e.g. `-DCMAKE_BUILD_TYPE=Debug`) was ignored, and was always `Release`.
* **Derivative check**: A request to stop (`istop /= 0`) could be ignored if the user-supplied and numerical derivatives disagreed.
The computations now stop at once, with `info = 54000`.
* **Derivative check**: For models with more than one response, derivatives that could not be checked because of narrow bounds were
attributed to the wrong parameter and response in the report.
* **Derivative check**: Derivatives that could not be checked because of narrow bounds were reported as correct. They are now reported
as questionable, so `info` is 1000 higher for such fits (e.g. 1001 instead of 1).
* **Derivative check**: Correct derivatives could be reported as questionable, because the check went on with other step sizes after
finding one for which the derivatives agree. It now stops there, which also saves function evaluations. The relative
differences in the report can change, because they now belong to that step size.
* **Derivative check**: If `ifixx` has `n` rows, the derivatives with respect to fixed elements of `x` were also checked, and reported as
questionable if they were set to zero. They are no longer checked.
* **Derivative check**: An array was read out of bounds if `x` has more columns than there are parameters. The results were not
affected.
* **Derivative check**: Some variables were declared as output but also read. Depending on the compiler and the optimization level, the
relative differences in the report and, rarely, the outcome of the check could have been wrong. No such case is known.
* **Derivative check**: If `beta` starts close to a bound, one function evaluation was counted as a Jacobian evaluation in the report.
* **Implicit models**: If a very large number of steps in a row were rejected, the size of the trust region became zero, which caused
a division by zero. The program crashed if floating-point exceptions were trapped.
* **Implicit models**: If about 80 or more steps in a row were rejected, the fit could stop with `info = 60000` instead of going on with the
next penalty value. This was caused by rounding, and only seen in builds with FMA instructions (e.g. `-march=native`) or x87 arithmetic.
For all models, the reduction of a step that does not change the solution is now exactly zero. Rarely, `info` is 3 instead of 2.
* **Implicit models**: The standard deviations were wrong if the fit ended with a numerical error (`info = 6xxxx`), because the Jacobian
was not weighted.
* **Confidence intervals**: The 95% confidence intervals in the printed reports were slightly too wide for 7 or more degrees of freedom
(0.25% for 7, less than 0.01% from 20 on).
* **Standard deviations**: If observations have zero weight and parameters are fixed, these observations were counted as degrees of
freedom, so the residual variance, the standard deviations and the confidence intervals could be too small.
* **Weights**: If `we` holds full matrices and there are more responses than observations (`q > n`), the work arrays were written out of
bounds. The results could be wrong without any indication (e.g. `beta` returned unchanged), or the program could crash.
* **Reports**: The long initial report (e.g. `iprint = 2000`) failed if there was only one observation. Depending on the compiler, the
program crashed, or the observation was printed twice.
* **Reports**: Asterisks were printed instead of `job` if it has more than five digits, and of the number of the row at which the
derivatives are checked if it is above 99. The message for `info = 6xxxx` had a repeated word.
* **Reports**: If the internal array `tempret` could not be allocated (`info = 81000`), the message named `delta` instead. The message for
incorrect values of `stpd` had a misplaced space.
* **Reports**: Asterisks were printed instead of the column numbers of `x` and `y` above 99, in the long initial report and in the report
of the derivative check.
* **Reports**: Asterisks were printed instead of numbers that did not fit into their columns: numbers of rows, iterations, function
evaluations and degrees of freedom above 99999 (9999 for iterations in the iteration report), and numbers of parameters and columns
above 999. They are now printed in full.
* **Reports**: If the starting values were returned because they are an exact solution, or because the computations were stopped, the
final report gave `MAXIT=0` as the reason.
* **Bounds**: If `beta` was out of bounds, errors in the scales or step sizes (`info = 3xxxx`) were hidden by `info = 90100`. They are
now reported first.
* **Bounds**: Fits with equal or very close bounds on a fixed parameter were rejected (`info = 90020`), although no derivative is needed.
* **Bounds**: If `ndigit` was given, but not `stpb`, the check that the bounds are wide enough for the finite difference steps used
an undefined number of digits. Valid bounds could be rejected (`info = 90020`), or too narrow ones accepted.
* **Bounds**: If the finite difference steps did not fit between the bounds during the fit (`info = 60001`), the computations went on
with an incomplete Jacobian, and `beta` could be returned out of bounds. They now stop at once, and return the best point found.
* **Bounds**: Fits with central differences could stop with `info = 60001`, although the steps fit between the bounds, if `beta` was close to
a bound and a step crossed a power of two (e.g. `lower = 0.99999`). The cause was rounding.
* **Bounds**: If compiled for x87 (80-bit) arithmetic, a fit that reaches a bound might never end. Other builds are not affected.
* **Restart**: Values of `job` with more than five digits (e.g. `100000`) cleared the work arrays before the restart, so `beta` was
returned as zeros.
* **Work arrays**: If a problem needs more than 2147483646 elements in a work array (about 17 GB), the integer with its size overflowed
and the program crashed. `odr` now returns `info = 80100` (`rwork`) or `80010` (`iwork`), and `workspace_dimensions` the largest
integer.
* **Error messages**: For implicit models, messages about invalid inputs and the results of the derivative check were not printed if
only the final summary was requested (e.g. `iprint = 1`).
* **Error messages**: For invalid dimensions, the heading was written to `lunrpt` instead of `lunerr`, even with `lunrpt = 0`.
* **Error codes**: For arrays with incorrect dimensions, `info` was always `100000` if error messages were printed (the default),
instead of identifying the arrays (e.g. `100008` for `delta`).
* **Restart**: For explicit models, a restart without further iterations (`job >= 10000` with `maxit = 0`) returned `info = 0`. It now
returns `info = 4` (iteration limit reached), like a new fit with `maxit = 0`.
* **Parameter status**: The values in `iwork` that tell which parameters were fixed, estimated or dropped were wrong for implicit models
if the covariance matrix was not requested (e.g. `job = 201`), and for restarts without iterations or covariance matrix. The
final report could then list estimated parameters as dropped. If the computations were stopped before the first iteration, a
neighbouring element of `iwork` could be overwritten.

## 3.4.0 (2026-12-17)

Some results will differ from those of 3.3.0, in particular for fits with active bounds and for implicit models.

### Changed

* **Reference BLAS**: The bundled BLAS routines are now taken from the Reference BLAS (Netlib) and moved to `external/blas`, together
with their license (`external/LICENSE`), which is installed with the library. Results may differ in the last digits.
* **Shared library**: Only the public symbols are exported, so that the bundled BLAS routines cannot replace those of another BLAS in
a host process. On Windows, this works with both GFortran (MinGW) and LLVM Flang. With Flang, a Fortran program cannot pass the unit
number of a file it has opened to the DLL, because each has its own copy of the runtime; link statically in that case. The C API is
not affected, if files are opened with `open_file`.

### Added

* **Valgrind**: The tests and examples can be run under Valgrind with `-Dvalgrind_tests=true` (Meson), which is also done in CI.

### Fixed

* **C API**: `open_file` leaked a small block of memory in each call.
* **Bounds**: Fits with parameters limited by `lower` or `upper` could report convergence far from the constrained minimum, or
stop with `info = 60000`. The bounds are now taken into account while computing each step. Results are unchanged if no bound
interferes. ([#6](https://github.com/HugoMVale/odrpack95/issues/6))
* **Implicit models**:
  * Some fits reported convergence at a slightly wrong solution, or failed with a numerical error. Fits now usually need fewer
  model calls as well.
  * A request to stop (`istop < 0`) was ignored, and errors in the input could be lost. The computations now stop at once, with
  the corresponding `info`.
  * The error codes for numerical errors were altered (e.g., `60002` instead of `60000`). Programs that check for these exact
  values may need to be updated.
* **Stopped computations**: If the computations are stopped during the iterations, `beta`, `delta` and the values in `rwork` are
now those of the best point found so far. Previously, they could belong to different points.
([#6](https://github.com/HugoMVale/odrpack95/issues/6))
* **Restarts**: A restart could begin from the model values of a rejected step.
* **Scaling**: `scld` with a single row was indexed out of bounds for `m > 1`. This did not affect the results, but the program
aborted if array bounds checking was enabled.

## 3.3.0 (2026-10-18)

### Fixed

* The weights and fixed parameters were not applied to user-supplied derivatives in the first iteration, if the derivatives were
checked. ([#5](https://github.com/HugoMVale/odrpack95/pull/5))

### Added

* Benchmark comparing OpenBLAS with the reference BLAS.

## 3.2.0 (2026-10-07)

### Fixed

* For rank-deficient problems, the parameter to drop could be chosen incorrectly, depending on the sign of the values compared.
([#4](https://github.com/HugoMVale/odrpack95/pull/4))

## 3.1.0 (2026-05-31)

### Changed

* C API: `stop_message_c` returns more detailed messages, including the causes of errors and questionable results.
