/*
Concurrent calls to `stop_message_c` must give the same texts as sequential calls.
*/

#include <string.h>

#ifdef _WIN32
#include <windows.h>
typedef HANDLE thread_t;
#else
#include <pthread.h>
typedef pthread_t thread_t;
#endif

#include "../include/odrpack/odrpack.h"
#include "check.h"

#define NTHREADS 8
#define NITER 20000
#define NCODES 7
#define BUFSIZE 512

static const int codes[NCODES] = {1, 4, 1000, 10000, 20000, 51000, 100005};
static char reference[NCODES][BUFSIZE];
static int failures[NTHREADS];

static void run(int id) {
    char message[BUFSIZE];
    for (int k = 0; k < NITER; k++) {
        int c = (k + id) % NCODES;
        memset(message, 0, sizeof(message));
        stop_message_c(codes[c], sizeof(message), message);
        if (strcmp(message, reference[c]) != 0) failures[id]++;
    }
}

#ifdef _WIN32
static DWORD WINAPI worker(LPVOID arg) {
    run((int)(size_t)arg);
    return 0;
}
static void thread_start(thread_t *t, size_t id) { *t = CreateThread(NULL, 0, worker, (LPVOID)id, 0, NULL); }
static void thread_join(thread_t t) { WaitForSingleObject(t, INFINITE); CloseHandle(t); }
#else
static void *worker(void *arg) {
    run((int)(size_t)arg);
    return NULL;
}
static void thread_start(thread_t *t, size_t id) { pthread_create(t, NULL, worker, (void *)id); }
static void thread_join(thread_t t) { pthread_join(t, NULL); }
#endif

int main(void) {
    for (int c = 0; c < NCODES; c++) {
        memset(reference[c], 0, BUFSIZE);
        stop_message_c(codes[c], BUFSIZE, reference[c]);
        CHECK(reference[c][0] != '\0');
    }

    thread_t threads[NTHREADS];
    for (size_t t = 0; t < NTHREADS; t++) {
        thread_start(&threads[t], t);
    }
    for (int t = 0; t < NTHREADS; t++) {
        thread_join(threads[t]);
        if (failures[t] != 0) {
            fprintf(stderr, "thread %d: %d wrong messages\n", t, failures[t]);
        }
        CHECK(failures[t] == 0);
    }

    return CHECK_RESULT();
}
