# Findings from the coverage analysis

Quirks and suspected bugs noticed while analysing the test coverage (2026-12-19, commit `2efb23a`).
Fixed items are removed from this list; the others keep their numbers.
The cases affected by a bug are left out of `test_core`, `test_derivative_check` and `test_options`; add
them together with the fix (items 5 and 15). "Confirmed" means reproduced with a small program; "by reading" means
deduced from the source only.

## Bugs

### 5. Out-of-bounds read in `solve_trl`, `job = 3` (confirmed, `-fcheck=bounds`)

The `dot_product` uses `j + 1:jn + 1`; it should be `j + 1:jn`. The library never uses `job` 1 or 3,
so this is dead code: fix it, or remove both cases.

## Quirks

8. `odrdrive`: for implicit models, `maxit = 0` is silently replaced by 100 (confirmed), while for
   explicit models it means "no iterations". `done = maxiti == 0` can therefore never be true.
9. `check_inputs`: an out-of-bounds `beta` overwrites an earlier `3xxxx` error with `90100`
   (confirmed), whereas `91000` is only set if there is no earlier error.
10. `odrstart`: the check for `90020` ignores `ifixb`, so a fixed parameter with `lower == upper` is
   rejected although no derivative is needed (by reading). Likewise, equal bounds give `90010` unless
   `ndigit` is given (confirmed), so they only work with `ndigit >= 2` and unchecked derivatives.
11. `check_jac`: evaluating the function at `betaj` increments `njev` instead of `nfev` (by reading).
12. `check_jac_value`: `interval(j) >= 10 .or. .not. iswrtb` reads `interval(j)` even if `j` is a column
    of `x`. This is out of bounds if `m > np`, unless the compiler short-circuits (by reading).
13. `check_jac_value`: when the derivatives agree, the loop does not exit, so the two other step sizes
    are evaluated as well. The original does the same; the cost is extra function evaluations.
14. `eval_jac`: `info` is `intent(out)`, but is not set on the normal path (by reading). Likewise in `jac_cdiff` and
    `jac_fwdiff`. `eval_jac` and `odrsolve` read it afterwards, and `odrsolve` relies on it keeping the convergence
    code when the Jacobian is re-evaluated at the solution. So it should be `intent(inout)`, not set to 0.
15. `solve_trl`, `job = 2`: if the first diagonal elements are zero, the corresponding unknowns are not
    zero on return, unlike for the other jobs (confirmed). The library only solves systems with nonzero
    diagonals.
16. `trust_region`: `sqrt(top*bot)` (line 275) overflows if both bounds of `alpha` are very large
    (confirmed). As a result, `test_abnormal_stop` crashes with `SIGFPE` if floating-point traps are enabled
    (`-ffpe-trap=invalid,zero`, gfortran); without traps it passes. In the part of the test where the implicit
    model rejects all steps, `tau` shrinks to about 1e-162, `top` and `bot` grow to about 1e163 and 1e160, and
    `alpha` becomes infinite. The trap occurs in `drotg`, which then computes `Inf/Inf`. Only fits that
    reject very many steps in a row are affected, and these end with `info = 60000` (plus flags) anyway.
    Possible fix: `sqrt(top)*sqrt(bot)`, which may change other results in the last digits.

## Code that cannot be reached through the public API

- Branches for a scalar (negative) scale, e.g. `abs(ss(1))`, `abs(ssf(1))`, `abs(tt(1, 1))`: `init_work`
  always expands the scales to positive arrays.
- The dimension checks in `check_inputs` (`info = 2xxxx`): `odr` rejects those inputs earlier.
- `istopc = 60000` in `lcstep` and its propagation: the matrices are positive definite by construction,
  and `dqrsl` with `job = 1000` never sets `info`.
- Allocation failures in `odr`, and `rank default` in `scale_mat`.

## Build configuration

- `codecov.yml`: `ignore` is nested under `coverage`. The documented place is the top level, so
  `linpack.f` may currently count towards the total. To be checked with Codecov's validator.
