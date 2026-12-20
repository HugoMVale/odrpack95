/*
Solutions delivered through the C interface: short and long calls, ODR and OLS, bounds, and
the pass-through of user data.
*/

#include <math.h>
#include <stdbool.h>
#include <stdlib.h>

#include "../include/odrpack/odrpack.h"
#include "check.h"

// Linear model, f = beta[0] + beta[1]*x, which counts its calls through `data`
static void fcn_linear(const int* n, const int* m, const int* q, const int* np,
                       const int* ldifx, const double beta[], const double xplusd[],
                       const int ifixb[], const int ifixx[], const int* ideval,
                       double f[], double fjacb[], double fjacd[], int* istop, void* data) {
    *istop = 0;
    if (data != NULL) {
        (*(int*)data)++;
    }
    if (*ideval % 10 > 0) {
        for (int i = 0; i < *n; i++) {
            f[i] = beta[0] + beta[1] * xplusd[i];
        }
    }
}

// Exponential model, f = beta[0]*exp(beta[1]*x), with analytic derivatives
static void fcn_exp(const int* n, const int* m, const int* q, const int* np,
                    const int* ldifx, const double beta[], const double xplusd[],
                    const int ifixb[], const int ifixx[], const int* ideval,
                    double f[], double fjacb[], double fjacd[], int* istop, void* data) {
    *istop = 0;
    if (*ideval % 10 > 0) {
        for (int i = 0; i < *n; i++) {
            f[i] = beta[0] * exp(beta[1] * xplusd[i]);
        }
    }
    if ((*ideval / 10) % 10 > 0) {
        for (int i = 0; i < *n; i++) {
            fjacb[i] = exp(beta[1] * xplusd[i]);
            fjacb[*n + i] = beta[0] * xplusd[i] * exp(beta[1] * xplusd[i]);
        }
    }
    if ((*ideval / 100) % 10 > 0) {
        for (int i = 0; i < *n; i++) {
            fjacd[i] = beta[0] * beta[1] * exp(beta[1] * xplusd[i]);
        }
    }
}

// Short call, exact linear data: the parameters are recovered and `data` reaches the model
static void test_short_linear(void) {
    int n = 5, m = 1, q = 1, np = 2;
    double x[5] = {0.0, 1.0, 2.0, 3.0, 4.0};
    double y[5] = {1.0, 3.0, 5.0, 7.0, 9.0};
    double beta[2] = {0.0, 1.0};
    int calls = 0;

    odr_short_c(fcn_linear, &calls, &n, &m, &q, &np, beta, y, x, NULL, NULL, NULL, NULL);

    CHECK_CLOSE(beta[0], 1.0, 1e-6);
    CHECK_CLOSE(beta[1], 2.0, 1e-6);
    CHECK(calls > 0);
}

// Long call, ODR and OLS, with work arrays supplied by the caller
static void test_long_linear(bool isodr) {
    int n = 5, m = 1, q = 1, np = 2;
    int ldwe = 1, ld2we = 1, ldwd = 1, ld2wd = 1, ldifx = 1, ldstpd = 1, ldscld = 1;
    double x[5] = {0.0, 1.0, 2.0, 3.0, 4.0};
    double y[5] = {1.0, 3.0, 5.0, 7.0, 9.0};
    double beta[2] = {0.0, 1.0};
    int job = isodr ? 0 : 2;
    int info = -1;
    int lrwork, liwork;

    workspace_dimensions_c(&n, &m, &q, &np, &isodr, &lrwork, &liwork);
    double* rwork = malloc(lrwork * sizeof(double));
    int* iwork = malloc(liwork * sizeof(int));
    CHECK(rwork != NULL && iwork != NULL);
    if (rwork == NULL || iwork == NULL) {
        free(rwork);
        free(iwork);
        return;
    }

    odr_long_c(fcn_linear, NULL,
               &n, &m, &q, &np, &ldwe, &ld2we, &ldwd, &ld2wd, &ldifx, &ldstpd, &ldscld,
               &lrwork, &liwork,
               beta, y, x,
               NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
               NULL, NULL, NULL,
               rwork, iwork,
               &job, NULL, NULL, NULL, NULL, NULL,
               NULL, NULL, NULL, &info);

    CHECK(info >= 1 && info <= 3);
    CHECK_CLOSE(beta[0], 1.0, 1e-6);
    CHECK_CLOSE(beta[1], 2.0, 1e-6);

    // Outputs read back through the work-array locations
    iworkidx_t iwi;
    rworkidx_t rwi;
    loc_iwork_c(&m, &q, &np, &iwi);
    loc_rwork_c(&n, &m, &q, &np, &ldwe, &ld2we, &isodr, &rwi);
    CHECK(iwork[iwi.nfev] > 0);
    CHECK(iwork[iwi.niter] >= 0);
    CHECK(rwork[rwi.wss] < 1e-8);

    free(rwork);
    free(iwork);
}

// Bounded problem with analytic derivatives (adapted from example 5): the upper bound on
// `beta[1]` is active at the solution
static void test_bounds(void) {
    int n = 4, m = 1, q = 1, np = 2;
    int ldwe = 1, ld2we = 1, ldwd = 1, ld2wd = 1, ldifx = 1, ldstpd = 1, ldscld = 1;
    double x[4] = {0.982, 1.998, 4.978, 6.01};
    double y[4] = {2.7, 7.4, 148.0, 403.0};
    double delta[4] = {0.0, 0.0, 0.0, 0.0};
    double beta[2] = {2.0, 0.5};
    double lower[2] = {0.0, 0.0};
    double upper[2] = {10.0, 0.9};
    int job = 1020;
    int maxit = 45;
    int zero = 0;
    int info = -1;

    odr_long_c(fcn_exp, NULL,
               &n, &m, &q, &np, &ldwe, &ld2we, &ldwd, &ld2wd, &ldifx, &ldstpd, &ldscld,
               &zero, &zero,
               beta, y, x,
               NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
               delta, lower, upper,
               NULL, NULL,
               &job, NULL, NULL, NULL, NULL, &maxit,
               NULL, NULL, NULL, &info);

    CHECK(info >= 1 && info <= 4);
    for (int j = 0; j < np; j++) {
        CHECK(beta[j] >= lower[j] && beta[j] <= upper[j]);
    }
    CHECK_CLOSE(beta[1], 0.9, 1e-8);

    // Same problem, through the short call
    double delta2[4] = {0.0, 0.0, 0.0, 0.0};
    double beta2[2] = {2.0, 0.5};
    odr_short_c(fcn_exp, NULL, &n, &m, &q, &np, beta2, y, x, delta2, lower, upper, &job);
    CHECK_CLOSE(beta2[0], beta[0], 1e-6);
    CHECK_CLOSE(beta2[1], beta[1], 1e-6);
}

// Invalid input is reported through `info`, not by a crash
static void test_invalid_input(void) {
    int n = 0, m = 1, q = 1, np = 2;
    int ldwe = 1, ld2we = 1, ldwd = 1, ld2wd = 1, ldifx = 1, ldstpd = 1, ldscld = 1;
    double x[2] = {0.0, 1.0}, y[2] = {0.0, 1.0}, beta[2] = {1.0, 1.0};
    int zero = 0;
    int info = 0;

    odr_long_c(fcn_linear, NULL,
               &n, &m, &q, &np, &ldwe, &ld2we, &ldwd, &ld2wd, &ldifx, &ldstpd, &ldscld,
               &zero, &zero,
               beta, y, x,
               NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
               NULL, NULL, NULL,
               NULL, NULL,
               NULL, NULL, NULL, NULL, NULL, NULL,
               NULL, NULL, NULL, &info);

    CHECK(info >= 10000 && info < 20000);  // fatal error: invalid dimensions

    n = 2;
    odr_long_c(NULL, NULL,
               &n, &m, &q, &np, &ldwe, &ld2we, &ldwd, &ld2wd, &ldifx, &ldstpd, &ldscld,
               &zero, &zero,
               beta, y, x,
               NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
               NULL, NULL, NULL,
               NULL, NULL,
               NULL, NULL, NULL, NULL, NULL, NULL,
               NULL, NULL, NULL, &info);

    CHECK(info == 70001);  // fatal error: no model function
}

int main(void) {
    test_short_linear();
    test_long_linear(true);
    test_long_linear(false);
    test_bounds();
    test_invalid_input();
    return CHECK_RESULT();
}
