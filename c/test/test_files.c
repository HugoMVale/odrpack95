/*
File helpers `open_file` and `close_file`, and the report written through them.
*/

// Silence the MSVC deprecation warnings for `fopen` and `fscanf`
#if defined(_MSC_VER) && !defined(_CRT_SECURE_NO_WARNINGS)
#define _CRT_SECURE_NO_WARNINGS
#endif

#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#include "../include/odrpack/odrpack.h"
#include "check.h"

static void fcn(const int* n, const int* m, const int* q, const int* np,
                const int* ldifx, const double beta[], const double xplusd[],
                const int ifixb[], const int ifixx[], const int* ideval,
                double f[], double fjacb[], double fjacd[], int* istop, void* data) {
    *istop = 0;
    if (*ideval % 10 > 0) {
        for (int i = 0; i < *n; i++) {
            f[i] = beta[0] + beta[1] * xplusd[i];
        }
    }
}

int main(void) {
    const char* filename = "test_files_report.txt";
    int lun = 0, ierr = -1;

    // A new unit number is assigned when `lun <= 0`
    open_file(filename, &lun, &ierr);
    CHECK(ierr == 0);
    CHECK(lun != 0);  // compilers may use negative unit numbers

    // Write a computation report to the file
    int n = 5, m = 1, q = 1, np = 2;
    int ldwe = 1, ld2we = 1, ldwd = 1, ld2wd = 1, ldifx = 1, ldstpd = 1, ldscld = 1;
    double x[5] = {0.0, 1.0, 2.0, 3.0, 4.0};
    double y[5] = {1.1, 2.9, 5.2, 6.8, 9.1};
    double beta[2] = {0.0, 1.0};
    int iprint = 2002, info = -1;
    int zero = 0;

    odr_long_c(fcn, NULL,
               &n, &m, &q, &np, &ldwe, &ld2we, &ldwd, &ld2wd, &ldifx, &ldstpd, &ldscld,
               &zero, &zero,
               beta, y, x,
               NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
               NULL, NULL, NULL,
               NULL, NULL,
               NULL, NULL, NULL, NULL, NULL, NULL,
               &iprint, &lun, &lun, &info);
    CHECK(info >= 1 && info <= 3);

    close_file(&lun, &ierr);
    CHECK(ierr == 0);

    FILE* f = fopen(filename, "r");
    CHECK(f != NULL);
    if (f != NULL) {
        char line[512];
        int nlines = 0;
        while (fgets(line, sizeof(line), f) != NULL) {
            nlines++;
        }
        CHECK(nlines > 5);
        fclose(f);
        remove(filename);
    }

    // A user-supplied unit number is honored
    int lun2 = 57;
    open_file(filename, &lun2, &ierr);
    CHECK(ierr == 0);
    CHECK(lun2 == 57);
    close_file(&lun2, &ierr);
    CHECK(ierr == 0);
    remove(filename);

    // A file in a directory that does not exist cannot be opened
    int lun3 = 0;
    open_file("no_such_directory/report.txt", &lun3, &ierr);
    CHECK(ierr != 0);

    return CHECK_RESULT();
}
