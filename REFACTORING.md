# Simplification of `odrpack_core.f90` and `odrpack_reports.f90`

Findings of the analysis of commit `a30017e`, and progress of the work. `src/odrpack.f90` was streamlined before.

## Rules

- The `odr` API, the C API, the `info` codes, the size and layout of `rwork`/`iwork`, and the text of the reports do not change.
- Refactoring gives bit-identical results. Bug fixes are separate changes, and come first.
- One step at a time, each reviewed and committed by the maintainer.
- `linpack.f` and `external/` are not touched.
- Procedures that can be private are made private.

## Progress

Status: `todo`, `review` (done, not committed) or `done`. Line savings are estimates until a step is done.

### Bug fixes

| Id | Bug | Status | Commit |
|----|-----|--------|--------|
| B1 | Wrong degrees of freedom with zero weights and fixed parameters | done | `eb04e5c` |
| B2 | Write out of bounds if `q > n` and `we` holds full matrices | done | `562b07b` |
| B3 | Long initial report fails for `n = 1` | done | `ec8dfa0` |
| B4 | Derivatives of fixed `x` reported as questionable | done | `396a315` |
| B5 | Small errors in the printed reports | done | `b1e76e1` |
| B6 | `intent(out)` arguments that are read before they are set | done | `dec9920` |

### Refactoring

| Id | Step | Lines saved | Risk | Status | Commit |
|----|------|-------------|------|--------|--------|
| R0 | Default `private`, with an explicit list of public names | 0 | low | done | `2e69f8c` |
| R1 | Merge the `check_jac_*` helpers into `check_jac_value` | 454 | low to medium | review | |
| R2 | `print_error_inputs`: digit and message logic | ~80 | low | todo | |
| R3 | `print_report_initial`: internal helpers | ~100 | low | todo | |
| R4 | `print_report_final`: one routine to print vectors | ~60 | low | todo | |
| R5 | Core routines that are not time-critical | ~180 | low | todo | |
| R6 | Shared helpers for numerical derivatives | ~70 | medium | todo | |
| R7 | `esubi` and `lcstep` | ~75 | medium, time-critical | todo | |
| R8 | Outdated and empty comments | ~120 | none | todo | |

## Bugs

### B1: Degrees of freedom

`vcv_beta` counted the observations with a nonzero derivative in any of the `np` columns of `fjacb`. With fixed parameters,
`eval_jac` only weights the estimated columns and moves them to the front; the remaining columns keep unweighted values. Observations
with zero weight were then counted, so the residual variance and the standard deviations were too small.

Example: 10 observations, 2 of them with zero weight, 3 parameters, `beta(1)` fixed. `idf` was 8 instead of 6, and the standard
deviation of `beta(2)` was 3.92E-02 instead of 4.53E-02.

Fix: only test the first `npp` columns. In the comparison of 14,236 fits, only `idf`, `rvar` and `sd` changed, in 157 of them; `idf`
decreased each time. Test: `test_zero_weights` in `test/test_options.f90`.

### B2: Write out of bounds in `fctrw`

`initialize` passes `wrk2`, of shape `(n, q)`, as the work array `wrk0(q, q)` of `fctrw`. If `we` holds full `q` by `q` matrices and
`q > n`, the routine writes past `wrk2`: first into other work arrays, then into the bounds stored in `rwork`, and finally past the
end of `rwork`.

Example: `n = 2`, `q = 12`, `np = 1`, with bounds. The fit stops at the starting value with `info = 2`, but gives the correct solution
if the same weights are passed as a diagonal. Larger cases can crash.

Fix: a local `(q, q)` array in `initialize`. Test: `test_many_responses` in `test/test_options.f90`.

### B3: Initial report for `n = 1`

The loops `do i = 1, n, n - 1` in `print_report_initial` have a zero step if `n = 1`. With Flang the program crashes, with
`-fcheck=all` it stops with an error, and with GFortran `-O3` the only observation is printed twice. Only long reports are affected
(e.g. `iprint = 2000`).

Fix: a step of at least one. Test: `test_report_one_observation` in `test/test_options.f90`.

### B4: Derivative check with fixed `x`

If `ifixx` has `n` rows, `check_jac` does not look at it, and checks the derivative with respect to `x(nrow, j)` even if that element is
fixed. If the user returns zero for it, the derivatives are reported as questionable (`info = 1001` instead of 1). The original
ODRPACK95 does the same.

Fix: look at row `nrow` of `ifixx`. The column is then not checked at all, even if other rows are free, because the same row is used for
all columns. Test: `test_fixed_x` in `test/test_derivative_check.f90`.

### B5: Printed reports

- `JOB = *****` and `A=*` if `job` has six digits.
- `DELTA(**, 1)` and `X(**, 1)` if the row checked is above 99.
- "a poor poor choice of problem scale" for `info = 6xxxx`.

Fix: wider numbers, but only where asterisks were printed. The text for smaller numbers does not change. Test:
`test_report_large_numbers` and `test_steps_out_of_bounds` in `test/test_options.f90`.

### B6: Arguments read before they are set

`check_jac_curv` and `check_jac_fp` (`pvpstp`, `diffj`), `lcstep` (`irank`, `kpvt`, `rcond`) and `unpack_vec` (`v2`) read, or keep, the
old values of arguments declared `intent(out)`. Compilers may discard these values.

With public procedures, no wrong result was found. With private procedures (R0), GFortran `-O3` gave different results for 505 of 12000
random fits: other relative differences in the derivative check and, for about 16 fits, another outcome or course of the fit. The
cause is `check_jac_curv` and `check_jac_fp`; the other two procedures had no effect, but have the same defect.

Fix: these arguments are now `intent(inout)`. With the fix, the results with and without R0 are the same as before. Reproduce: make the
procedures private without the fix, and run `../odrpack95-harness/compare.sh b1e76e1`. There is no unit test, because the effect depends on the
compiler and the optimization level.

## Refactoring steps

### R0: Private procedures

Neither module had a `private` statement, so all procedures, and the names they import, were public.

| Module | Procedures | Public because of |
|--------|----------------|-------------------|
| `odrpack_core` | Private: `trust_region`, `vevtr`, `ppf_normal`, `check_jac_curv`, `check_jac_fp`, `check_jac_zero`, `fpvb`, `fpvd` | |
| `odrpack_core` | Public for now: `esubi`, `fctr`, `jac_cdiff`, `jac_fwdiff`, `lcstep`, `scale_vec`, `set_ifix`, `solve_trl`, `check_jac_value` | the unit tests |
| `odrpack_core` | Public: the others | other modules of the library |
| `odrpack_reports` | Private: `print_report_initial`, `print_report_iter`, `print_report_final`, `print_error_derivative`, `print_error_fcn` | |

New helpers are private. Private procedures are not listed in the `export/*.def` files; `../odrpack95-harness/defs.sh` compares these
files with the symbols of the library, for both compilers.

### R1: Derivative check

`check_jac_curv`, `check_jac_fp`, `check_jac_zero`, `fpvb` and `fpvd` passed about 20 to 30 arguments through three levels, and
repeated the same distinction between `beta` and `delta`. They are now internal procedures of `check_jac_value`, whose interface did
not change: `check_curvature`, `check_precision`, `check_zero` and `eval_at_step` (for both `fpvb` and `fpvd`). `signed_step` holds the
step size expression that was repeated eight times. Only these two make the distinction between `beta` and `delta`.

### R2 to R4: Reports

- **R2**: Conditions such as `d3 == 1 .or. d3 == 3 .or. d3 == 5 .or. d3 == 7` are bit tests. The 16 messages for incorrect array sizes
  can use the list of names that `stop_message` already has.
- **R3**: The lookups of fixed elements, scales, weights and the result of the derivative check are written out several times.
- **R4**: The same code prints `beta`, `epsilon` and `delta`, four values per line.

### R5: Core routines that are not time-critical

- `fctrw` (~60 lines): one loop over the rows, instead of one branch for each shape.
- `vcv_beta` (~40): a list of the estimated parameters, instead of two passes to restore the order.
- `set_flags` (~35) and `check_inputs` (~25): repeated conditions.
- `scale_delta` (~25): can call `scale_beta` for each column (identical results in 20,000 random cases).

### R6: Numerical derivatives

The typical size of a variable is computed in six places, and the test for fixed elements is repeated about as often.
`jac_fwdiff` and `jac_cdiff` stay separate.

### R7: `esubi` and `lcstep`

`esubi` repeats the same code for each combination of shapes. In `lcstep`, only the block that factors `E` and solves with it is
repeated. The step is dropped if it costs speed.

### R8: Comments

Some comments still refer to `DODSTP` and `wp`, or have typing errors. About 118 entries of the variable lists only say "An indexing
variable", or similar.

## What stays as it is

- **`trust_region` and `trust_region_bounded`**: not duplicates; the second one calls the first one.
- **One routine for both kinds of differences**: the treatment of the bounds differs too much.
- **`loc_rwork`, `loc_iwork`, `workspace_dimensions`**: long, but simple, and they define the layout.
- **Derived types in the core**: they would change nearly all interfaces, for little benefit.
- **Local work arrays**: possible for the small ones, but they change what users find in `rwork`.
- **Numbered formats**: changing them puts the text of the reports at risk, without benefit.
- **`solve_trl` with `job = 1` and `3`**: not used by the library, but tested.

## Verification

For each step:

1. Comparison with the previous commit: `../odrpack95-harness/compare.sh` (outside the repository). It runs 12,000 random cases and
   direct calls of some procedures, with GFortran `-O3`, GFortran `-fcheck=all` and Flang `-O2`, and compares the results, all work
   arrays and the reports bit by bit. The cases cover 92% of the lines of `odrpack_core.f90` and 98% of `odrpack_reports.f90`.
2. Meson tests with GFortran and Flang, and the commands of the CI job `runtime_checks`.
3. For R6 and R7, the run time.
