#include <stdio.h>
#include <string.h>

#include "../include/odrpack/odrpack.h"
#include "check.h"

int main(void) {
    struct {
        int info;
        const char *expected;
    } cases[] = {
        {1, "Sum of squares convergence."},
        {2, "Parameter convergence."},
        {3, "Sum of squares and parameter convergence."},
        {4, "Iteration limit reached."},
        {20, "Questionable results detected: problem is not full rank at solution."},
        {21, "Questionable results detected: problem is not full rank at solution. Sum of squares convergence."},
        {300, "Questionable results detected: `istop != 0` at last function call."},
        {4000, "Questionable results detected: user-supplied derivatives possibly not correct."},
        {40000, "Fatal errors detected: error in derivatives."},
        {50000, "Fatal errors detected: `istop != 0` at last function call."},
        {60002, "Fatal errors detected: numerical error, possibly caused by incorrectly specified user input, and more commonly by a poor choice of scale or weights, or a discontinuity in the derivatives."},
        {70000, "Fatal errors detected: `job` inconsistent with passed arguments."},
        {80100, "Fatal errors detected: array allocation failed for `rwork`."},
        {90100, "Fatal errors detected: initial `beta` outside of bounds."},
        {32132132, "Unknown `info` code."},
        {0, "Unknown `info` code."},
    };
    int ncases = (int)(sizeof(cases) / sizeof(cases[0]));

    for (int i = 0; i < ncases; i++) {
        char message[512] = {0};
        stop_message_c(cases[i].info, sizeof(message), message);
        printf("Stop reason (info = %d): %s\n", cases[i].info, message);
        if (strcmp(message, cases[i].expected) != 0) {
            fprintf(stderr, "info = %d: got \"%s\", expected \"%s\"\n",
                    cases[i].info, message, cases[i].expected);
            n_failed++;
        }
    }

    // A buffer that is too small is truncated and null-terminated, not overrun
    char small[8];
    memset(small, 'x', sizeof(small));
    stop_message_c(1, 4, small);
    CHECK(small[4] == 'x');
    CHECK(strcmp(small, "Sum") == 0);

    // Nothing is written to an empty buffer
    memset(small, 'x', sizeof(small));
    stop_message_c(1, 0, small);
    CHECK(small[0] == 'x');

    return CHECK_RESULT();
}
