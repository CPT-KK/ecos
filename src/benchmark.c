/*
 * ECOS Silent Benchmark - 10000 solves, results to stderr.
 */
#include <stdio.h>
#include <time.h>
#include "ecos.h"
#include "data.h"

int main(void)
{
    idxint exitflag = 0;
    pwork* mywork;
    struct timespec tstart, tend;
    double total_time;
    int i;
    const int N = 10000;
    FILE* null_out;

    /* silence stdout during benchmark */
    null_out = freopen("/dev/null", "w", stdout);
    (void)null_out;

    clock_gettime(CLOCK_MONOTONIC, &tstart);

    for (i = 0; i < N; i++) {
        mywork = ECOS_setup(n, m, p, l, ncones, q, 0,
                            Gpr, Gjc, Gir, Apr, Ajc, Air,
                            c, h, b);

        if (mywork != NULL) {
            exitflag = ECOS_solve(mywork);
            ECOS_cleanup(mywork, 0);
        }
    }

    clock_gettime(CLOCK_MONOTONIC, &tend);

    total_time = (tend.tv_sec - tstart.tv_sec) +
                 (tend.tv_nsec - tstart.tv_nsec) / 1e9;

    fprintf(stderr, "=== BASELINE BENCHMARK ===\n");
    fprintf(stderr, "Problem: n=%d m=%d p=%d\n", (int)n, (int)m, (int)p);
    fprintf(stderr, "Ran %d solves in %.6f seconds\n", N, total_time);
    fprintf(stderr, "Average time per solve: %.6f ms\n", total_time / N * 1000.0);
    fprintf(stderr, "Exitflag: %d\n", (int)exitflag);

    return 0;
}
