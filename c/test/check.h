#ifndef ODRPACK_TEST_CHECK_H
#define ODRPACK_TEST_CHECK_H

#include <math.h>
#include <stdio.h>

/* Minimal assertion helpers: a failed check is reported and counted, and the test goes on. */
static int n_failed = 0;

#define CHECK(cond)                                                                 \
    do {                                                                            \
        if (!(cond)) {                                                              \
            fprintf(stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); \
            n_failed++;                                                             \
        }                                                                           \
    } while (0)

/* Relative comparison, with `tol` also acting as the absolute tolerance near zero. */
#define CHECK_CLOSE(a, b, tol)                                                      \
    do {                                                                            \
        double a_ = (a), b_ = (b), tol_ = (tol);                                    \
        if (!(fabs(a_ - b_) <= tol_ * (1.0 + fabs(b_)))) {                          \
            fprintf(stderr, "%s:%d: %s = %.15g, expected %s = %.15g (tol %g)\n",    \
                    __FILE__, __LINE__, #a, a_, #b, b_, tol_);                      \
            n_failed++;                                                             \
        }                                                                           \
    } while (0)

#define CHECK_RESULT() (n_failed == 0 ? 0 : 1)

#endif
