/*
Work-space dimensions and locations: consistency between the C wrappers and the layout of the
structures shared with Fortran.
*/

#include <stdbool.h>

#include "../include/odrpack/odrpack.h"
#include "check.h"

// The structures hold only `int` members, as their Fortran counterparts
_Static_assert(sizeof(iworkidx_t) == 23 * sizeof(int), "unexpected layout of iworkidx_t");
_Static_assert(sizeof(rworkidx_t) == 52 * sizeof(int), "unexpected layout of rworkidx_t");

static void check_case(int n, int m, int q, int np, bool isodr) {
    int lrwork = 0, liwork = 0;
    int ldwe = n, ld2we = q;   // the largest case; the minimum length does not depend on them
    iworkidx_t iwi;
    rworkidx_t rwi;

    workspace_dimensions_c(&n, &m, &q, &np, &isodr, &lrwork, &liwork);
    loc_iwork_c(&m, &q, &np, &iwi);
    loc_rwork_c(&n, &m, &q, &np, &ldwe, &ld2we, &isodr, &rwi);

    CHECK(lrwork > 0 && liwork > 0);

    // The dimensions are consistent with the minimum lengths reported by the locators
    CHECK(liwork == iwi.liwkmin);
    CHECK(lrwork >= rwi.lrwkmin || lrwork == rwi.lrwkmin);

    // Blocks are laid out in increasing order, and fit in the arrays
    CHECK(iwi.msgb == 0);
    CHECK(iwi.msgb < iwi.msgd && iwi.msgd < iwi.ifix2 && iwi.ifix2 < iwi.istop);
    CHECK(iwi.nfev >= 0 && iwi.nfev < liwork);
    CHECK(iwi.niter >= 0 && iwi.niter < liwork);
    CHECK(iwi.bound >= 0 && iwi.bound < liwork);

    CHECK(rwi.delta == 0);
    CHECK(rwi.delta < rwi.eps && rwi.eps < rwi.xplusd && rwi.xplusd < rwi.fn);
    CHECK(rwi.wss >= 0 && rwi.wss < lrwork);
    CHECK(rwi.rcond >= 0 && rwi.rcond < lrwork);
    CHECK(rwi.upper > rwi.lower && rwi.upper < lrwork);
}

int main(void) {
    check_case(4, 1, 1, 2, true);
    check_case(4, 1, 1, 2, false);
    check_case(23, 1, 2, 5, true);
    check_case(50, 3, 2, 10, true);

    // OLS needs less real work space than ODR
    int n = 23, m = 1, q = 2, np = 5, lr_odr, li_odr, lr_ols, li_ols;
    bool odr = true, ols = false;
    workspace_dimensions_c(&n, &m, &q, &np, &odr, &lr_odr, &li_odr);
    workspace_dimensions_c(&n, &m, &q, &np, &ols, &lr_ols, &li_ols);
    CHECK(lr_ols < lr_odr);
    CHECK(li_ols == li_odr);

    return CHECK_RESULT();
}
