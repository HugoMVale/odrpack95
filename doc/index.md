---
title: Options and results
---

# Options and results of `odr`

This page explains the options and the return values that are encoded as numbers, and how to read results from the work arrays. It
applies to `odr` (Fortran) and to the C API. The original
[User's Reference Guide for ODRPACK95](https://github.com/HugoMVale/odrpack95/blob/main/original/Doc/guide.pdf) gives more details on
the method. Names that differ there are `NQ` (here `q`) and `WORK` (here `rwork`).

## Method and initialization: `job`

`job` has up to five decimal digits, `EDCBA`. The default is `0`, i.e. explicit ODR with forward finite differences. For example,
`job = 20` is explicit ODR with derivatives given by the user, and `job = 12` is OLS with central finite differences.

| Digit | Value | Meaning |
|:-----:|:-----:|:--------|
| A (1) | 0 | Explicit orthogonal distance regression (ODR) |
|       | 1 | Implicit ODR |
|       | ≥ 2 | Ordinary least squares (OLS) |
| B (10) | 0 | Derivatives by forward finite differences |
|       | 1 | Derivatives by central finite differences |
|       | 2 | Derivatives given by the user, and checked |
|       | ≥ 3 | Derivatives given by the user, not checked |
| C (100) | 0 | Covariance matrix and standard deviations from derivatives calculated at the solution |
|       | 1 | Covariance matrix and standard deviations from the derivatives of the last iteration |
|       | ≥ 2 | No covariance matrix or standard deviations |
| D (1000) | 0 | `delta` starts at zero |
|       | ≥ 1 | `delta` starts at the values given by the user |
| E (10000) | 0 | New fit |
|       | ≥ 1 | Restart: continue a fit with the `rwork` and `iwork` returned by the previous call |

## Reports: `iprint`

`iprint` has up to four decimal digits, `DCBA`. The default is `2001`, i.e. a long initial and a short final summary. With `0`,
nothing is printed, not even error messages.

| Digit | Meaning |
|:-----:|:--------|
| A (1) | Level of the final summary |
| B (10) | Print an iteration report every B iterations. With 0, no iteration reports are printed |
| C (100) | Level of the iteration reports |
| D (1000) | Level of the initial summary |

| Level | Written to `lunrpt` | Also written to standard output |
|:-----:|:-------------------:|:-------------------------------:|
| 0 | - | - |
| 1 | Short | - |
| 2 | Long | - |
| 3 | Short | Short |
| 4 | Long | Short |
| 5 | Short | Long |
| 6 | Long | Long |

If `lunrpt` is standard output, the report is written only once.

## Reason for stopping: `info`

`stop_message` (`stop_message_c` in C) returns a text for each value of `info`.

### Below 10000: the fit ended

The last digit is the reason for stopping. The other digits are zero, unless the results are questionable; they are added to the last
digit. For example, `info = 1001` means convergence, but the derivatives given by the user are questionable.

| Value | Meaning |
|:-----:|:--------|
| 1 | The sum of squares has converged |
| 2 | The parameters have converged |
| 3 | Both have converged |
| 4 | Limit of iterations reached |
| + 10 | The problem is not full rank at the solution. The report tells which parameters were dropped |
| + 20 | The derivatives with respect to all parameters are zero at the solution |
| + 100 | The model rejected the last values tried (`istop > 0`) |
| + 1000 | The derivatives given by the user are possibly not correct |

### From 10000: an error was found

| Value | Meaning |
|:-----:|:--------|
| 10000 | Invalid problem size: `+ 1000` for `n < 1`, `+ 100` for `m < 1`, `+ 10` for `np < 1` or `np > n`, `+ 1` for `q < 1` |
| 30000 | Invalid values: `+ 1000` in `stpb`, `+ 2000` in `stpd`, `+ 100` in `sclb`, `+ 200` in `scld`, `+ 1` in `wd`, `+ 10` in `we`, `+ 20` if `we` has fewer nonzero weights than there are parameters to estimate |
| 40000 | Wrong derivatives: `+ 1000` with respect to `beta`, `+ 100` with respect to `x` |
| 50000 | Stopped by the model (`istop /= 0`): `+ 1000` during the iterations, `+ 2000` at the starting values, `+ 3000` while `ndigit` was estimated, `+ 4000` during the check of the derivatives |
| 50300 | The model changed `fjacd` in an OLS fit |
| 60000 | Numerical error, often caused by poor scales or weights, or by a discontinuity in the derivatives. The digits of questionable results can be added |
| 60001 | The finite difference steps did not fit between the bounds during the iterations |
| 70000 | Arguments are missing: `+ 1000` for `delta`, `+ 100` for `rwork` and `+ 10` for `iwork`, if needed for `job`; `+ 1` for the model function |
| 80000 | Arrays could not be allocated: `+ 1000` for internal arrays, `+ 100` for `rwork`, `+ 10` for `iwork`. The value added can be a multiple |
| 90000 | Invalid bounds: `+ 1000` for `upper < lower`, `+ 100` if `beta` starts outside the bounds, `+ 10` if they are too close to estimate `ndigit`, `+ 20` if they are too close for finite differences |
| 100000 | Arrays with incorrect dimensions: the sum of `1` (`beta`), `2` (`y`), `4` (`x`), `8` (`delta`), `16` (`we`), `32` (`wd`), `64` (`ifixb`), `128` (`ifixx`), `256` (`stpb`), `512` (`stpd`), `1024` (`sclb`), `2048` (`scld`), `4096` (`rwork`), `8192` (`iwork`), `16384` (`upper`) and `32768` (`lower`) |

## Results in the work arrays: `rwork` and `iwork`

The work arrays are only needed to read further results, or to restart a fit. If they are given, they must have exactly the sizes
returned by `workspace_dimensions`; larger arrays are rejected.

`loc_rwork` and `loc_iwork` (module `odrpack_core`, or `loc_rwork_c` and `loc_iwork_c` in C) return the locations of the results,
counted from 1 in Fortran and from 0 in C.
Among others, `rwork` contains:

| Name | Contents |
|:-----|:---------|
| `sd` | Standard deviations of `beta` |
| `vcv` | Covariance matrix of `beta`, **not yet multiplied by the residual variance** `rvar` |
| `rvar` | Residual variance |
| `eps` | Residuals `f(x + delta, beta) - y` |

The covariance matrix is therefore `rvar*vcv`, and `sd(j)` is equal to `sqrt(rvar*vcv(j, j))`.
