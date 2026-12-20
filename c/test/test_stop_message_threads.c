/*
Concurrent calls to `stop_message_c` must give the same texts as sequential calls.
*/

#include <pthread.h>
#include <string.h>

#include "../include/odrpack/odrpack.h"
#include "check.h"

#define NTHREADS 8
#define NITER 20000
#define NCODES 7
#define BUFSIZE 512

static const int codes[NCODES] = {1, 4, 1000, 10000, 20000, 51000, 100005};
static char reference[NCODES][BUFSIZE];
static int failures[NTHREADS];

static void *worker(void *arg) {
    int id = (int)(size_t)arg;
    char message[BUFSIZE];
    for (int k = 0; k < NITER; k++) {
        int c = (k + id) % NCODES;
        memset(message, 0, sizeof(message));
        stop_message_c(codes[c], sizeof(message), message);
        if (strcmp(message, reference[c]) != 0) failures[id]++;
    }
    return NULL;
}

int main(void) {
    for (int c = 0; c < NCODES; c++) {
        memset(reference[c], 0, BUFSIZE);
        stop_message_c(codes[c], BUFSIZE, reference[c]);
        CHECK(reference[c][0] != '\0');
    }

    pthread_t threads[NTHREADS];
    for (size_t t = 0; t < NTHREADS; t++) {
        pthread_create(&threads[t], NULL, worker, (void *)t);
    }
    for (int t = 0; t < NTHREADS; t++) {
        pthread_join(threads[t], NULL);
        if (failures[t] != 0) {
            fprintf(stderr, "thread %d: %d wrong messages\n", t, failures[t]);
        }
        CHECK(failures[t] == 0);
    }

    return CHECK_RESULT();
}
