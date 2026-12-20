# odrpack

A modernized Fortran package for weighted orthogonal distance regression (ODR).

[![Test](https://github.com/HugoMVale/odrpack95/actions/workflows/test_gcc.yml/badge.svg)](https://github.com/HugoMVale/odrpack95/actions)
[![codecov](https://codecov.io/gh/HugoMVale/odrpack95/graph/badge.svg?token=iaDiXHV9P6)](https://codecov.io/gh/HugoMVale/odrpack95)
[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)

## Description

`odrpack` is a package for weighted orthogonal distance regression (ODR), also known as [errors-in-variables regression](https://en.wikipedia.org/wiki/Errors-in-variables_models).
It is designed primarily for instances when both the explanatory and response variables have significant errors.
The package implements a highly efficient algorithm for minimizing the sum of the squares of the weighted orthogonal
distances between each data point and the curve described by the model equation, subject to parameter bounds. The nonlinear
model can be either explicit or implicit. Additionally, `odrpack` can be used to solve the ordinary least squares problem where all of
the errors are attributed to the observations of the dependent variable.

<p align="center">
  <img src="doc/odr_vs_ols.svg" width="800" alt="Ordinary least squares minimizes vertical distances and is biased when x has errors; orthogonal distance regression minimizes weighted orthogonal distances and recovers the true curve.">
</p>

## History

The first version of the library, named ODRPACK, was originally released in 1989 [^1], and the
last "official" update, named ODRPACK95, dates from 2004 [^2]. The full revision history is
provided on page iv of the [User's Reference Guide for ODRPACK95](https://github.com/HugoMVale/odrpack95/blob/main/original/Doc/guide.pdf).

`odrpack` is a modernization of the ODRPACK95 code [^3], intended to make the library easier to
use and maintain. The main changes include:

* [x] Conversion from fixed-form (`.f`) to free-form (`.f90`).
* [x] Conversion from upper case to lower case.
* [x] Modularization.
* [x] Removal of `DATA` statements, labeled do loops, and (most) `goto`s.
* [x] Addition of `intent(in/out)` to all procedures.
* [x] Addition of explicit interfaces to BLAS routines.
* [x] Implementation of a C API.
* [x] Automatic code documentation with FORD.
* [x] Python bindings, available in the companion repo [odrpack-python](https://github.com/HugoMVale/odrpack-python).
* [x] Julia bindings, available in the companion repo [Odrpack.jl](https://github.com/HugoMVale/Odrpack.jl).

|    Version    | Year |   Standard   |
|:-------------:|:----:|:------------:|
|  odrpack      | 2024 | Fortran 2018 |
| ODRPACK95 1.0 | 2004 |  Fortran 95  |
|  ODRPACK 2.0  | 1992 |  FORTRAN 77  |
|  ODRPACK 1.0  | 1989 |  FORTRAN 77  |

### Differences in results

The results can differ from those of ODRPACK95 in the following cases:

* **Parameters limited by `lower` or `upper`**. ODRPACK95 computes each step as if there were no bounds, and then projects it
into the feasible region. As a result, it can report convergence far from the constrained minimum. `odrpack` takes
the bounds into account while computing the step, using an active-set method. The standard deviations and the covariance matrix
are not affected by the bounds: a parameter at a bound is still treated as free.
* **Computations stopped during the iterations** (e.g., by the user). The values returned are those of the best point found
so far, instead of those of the last point tried.

## Usage

This program fits `y = b1*exp(b2*x)` to data with errors in both `x` and `y`:

```fortran
module model_m
   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none
contains
   subroutine fcn(n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, &
                  f, fjacb, fjacd, istop, data)
      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      istop = 0
      if (mod(ideval, 10) > 0) f(:, 1) = beta(1)*exp(beta(2)*xplusd(:, 1))
   end subroutine fcn
end module model_m

program main
   use iso_fortran_env, only: dp => real64
   use odrpack, only: odr, odrpack_model, stop_message
   use model_m, only: fcn
   implicit none
   type(odrpack_model) :: model
   real(dp) :: beta(2), x(4, 1), y(4, 1)
   integer :: info

   model%fcn => fcn
   x(:, 1) = [0.982_dp, 1.998_dp, 4.978_dp, 6.01_dp]
   y(:, 1) = [2.7_dp, 7.4_dp, 148.0_dp, 403.0_dp]
   beta = [2.0_dp, 0.5_dp]  ! starting values

   call odr(model, n=4, m=1, q=1, np=2, beta=beta, y=y, x=x, iprint=0, info=info)

   print *, beta
   print *, info, stop_message(info)
end program main
```

* [Options and results](/doc/index.md) explains the options `job` and `iprint`, the values of `info`, and how to get further results
such as the standard deviations.
* The [examples](/example) show how to give derivatives, weights and bounds, and how to fit implicit and multiresponse models. There are
also [examples in C](/c/example).

## Build instructions

### Dependencies

`odrpack` depends on a small number of functions from BLAS and LINPACK.

* The build configuration files provided with the code (see further below) assume a suitable
BLAS library is locally installed. Alternatively, the subset of required BLAS functions is
available in [external/blas](/external/blas). With meson and CMake, they are used automatically if no BLAS library is
found, or if `-Dblas_option=refblas` (`-DBLAS_OPTION=refblas`) is given.

* Using OpenBLAS instead of the reference BLAS gives no significant performance gain (see the [benchmark report](/benchmark/REPORT.md)).

* The subset of required LINPACK functions is available in [src/linpack.f](/src/linpack.f) and
is already included in the build configuration files. No action is required.

### With fpm

The easiest way to build/test the code and run the examples is by means of [`fpm`](https://fpm.fortran-lang.org/).

To build the library, do:

```sh
fpm build --profile release
```

To run the tests, do:

```sh
fpm test --profile release
```

To run the provided examples, do:

```sh
fpm run --example "example_name" --profile release
```

### With meson

First, setup the build:

```sh
meson setup builddir -Dbuild_tests=true
```

To build the libraries, do:

```sh
meson compile -C builddir
```

To run the tests, do:

```sh
meson test -C builddir
```

### With CMake

First, setup the build:

```sh
cmake -B builddir -DBUILD_TESTS=ON
```

To build the libraries, do:

```sh
cmake --build builddir
```

To run the tests, do:

```sh
ctest --test-dir builddir
```

### Installation

`meson install -C builddir` or `cmake --install builddir` installs the library, the C header, the Fortran modules and the
licences. The header and the modules are placed in `include/odrpack`. To compile a program with the installed library, for example
in `/usr/local`, do:

```sh
gfortran -I/usr/local/include/odrpack program.f90 -L/usr/local/lib -lodrpack95
gcc -c -I/usr/local/include program.c && gfortran program.o -L/usr/local/lib -lodrpack95
```

* The directory of the library can have another name, such as `lib64` or `lib/x86_64-linux-gnu`.
* If the library is static and was not built with the reference BLAS, also link with the BLAS library (e.g. `-lopenblas`).
* The modules can only be used with the compiler that built the library.
* If `odrpack95` is a Meson subproject, the header, the modules and the static library are not installed.

## Licence

* The original ODRPACK95 code is [public domain](https://github.com/scipy/scipy/issues/7107#issuecomment-307378785).
* Modifications introduced in this project are covered under the MIT license.
* The BLAS routines in [external/blas](/external/blas) are taken from the Reference BLAS, which is covered under a modified BSD
license; see [external/LICENSE](/external/LICENSE).

### References

[^1]: Paul T. Boggs, Janet R. Donaldson, Richard H. Byrd, and Robert B. Schnabel. 1989. Algorithm 676: ODRPACK: software for weighted orthogonal distance regression. ACM Trans. Math. Softw. 15, 4 (Dec. 1989), 348–364. https://doi.org/10.1145/76909.76913

[^2]: Jason W. Zwolak, Paul T. Boggs, and Layne T. Watson. 2007. Algorithm 869: ODRPACK95: A weighted orthogonal distance regression code with bound constraints. ACM Trans. Math. Softw. 33, 4 (August 2007), 27–es. https://doi.org/10.1145/1268776.1268782

[^3]: Original source code from [Netlib](https://www.netlib.org/odrpack/).
