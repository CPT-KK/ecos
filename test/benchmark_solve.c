#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "benchmark_data/registry.h"
#include "timer.h"

typedef struct benchmark_mode {
    const char* name;
    idxint cached_pattern;
    idxint adaptive_refinement;
    idxint init_strategy;
} benchmark_mode;

static const benchmark_mode modes[] = {
    {"original_ldl", 0, 0, ECOS_INIT_MEHROTRA},
    {"cached_ldl", 1, 0, ECOS_INIT_MEHROTRA},
    {"cached_ldl_adaptive_ir", 1, 1, ECOS_INIT_MEHROTRA},
};

static const benchmark_mode central_ray_mode =
    {"central_ray_experiment", 1, 1, ECOS_INIT_CENTRAL_RAY};

static int compare_pfloat(const void* a, const void* b)
{
    const pfloat lhs = *(const pfloat*)a;
    const pfloat rhs = *(const pfloat*)b;
    return lhs < rhs ? -1 : lhs > rhs;
}

static pwork* setup_case(const benchmark_case* test_case, const benchmark_mode* mode)
{
    pwork* work = ECOS_setup(test_case->n, test_case->m, test_case->p,
        test_case->l, test_case->ncones, test_case->q, 0,
        test_case->Gpr, test_case->Gjc, test_case->Gir,
        test_case->Apr, test_case->Ajc, test_case->Air,
        test_case->c, test_case->h, test_case->b);

    if( work ){
        work->stgs->verbose = 0;
        work->stgs->adaptive_refinement = mode->adaptive_refinement;
        work->stgs->init_strategy = mode->init_strategy;
        work->KKT->use_cached_pattern = mode->cached_pattern;
    }
    return work;
}

static idxint run_case(const benchmark_case* test_case, const benchmark_mode* mode, FILE* csv)
{
    idxint i;
    idxint exitflag = ECOS_FATAL;
    pfloat* samples = (pfloat*)MALLOC(test_case->runs * sizeof(pfloat));
    pfloat pcost = ECOS_NAN;
    pfloat pres = ECOS_NAN;
    pfloat dres = ECOS_NAN;
    pfloat gap = ECOS_NAN;
    idxint sample_count = 0;
#if PROFILING > 1
    pfloat tinit = 0;
    pfloat tresidual = 0;
    pfloat tstats = 0;
    pfloat tscaling = 0;
    pfloat tkktupdate = 0;
    pfloat tlinesearch = 0;
    pfloat tfactor = 0;
    pfloat tfactor_reach = 0;
    pfloat tfactor_numeric = 0;
    pfloat tkktsolve = 0;
    pfloat tkktsolve1 = 0;
    pfloat tkktsolve2 = 0;
    pfloat tkktsolve3 = 0;
    idxint nitref1 = 0;
    idxint nitref2 = 0;
    idxint nitref3 = 0;
#endif
    timer clock;

    if( !samples ){
        return ECOS_FATAL;
    }

    for( i=0; i<test_case->runs; i++ ){
        pwork* work = setup_case(test_case, mode);
        if( !work ){
            FREE(samples);
            return ECOS_FATAL;
        }
        tic(&clock);
        exitflag = ECOS_solve(work);
        samples[i] = toc(&clock);
        pcost = work->info->pcost;
        pres = work->info->pres;
        dres = work->info->dres;
        gap = work->info->gap;
#if PROFILING > 1
        tinit = work->info->tinit;
        tresidual = work->info->tresidual;
        tstats = work->info->tstats;
        tscaling = work->info->tscaling;
        tkktupdate = work->info->tkktupdate;
        tlinesearch = work->info->tlinesearch;
        tfactor = work->info->tfactor;
        tfactor_reach = work->info->tfactor_t1;
        tfactor_numeric = work->info->tfactor_t2;
        tkktsolve = work->info->tkktsolve;
        tkktsolve1 = work->info->tkktsolve1;
        tkktsolve2 = work->info->tkktsolve2;
        tkktsolve3 = work->info->tkktsolve3;
        nitref1 = work->info->nitref1_total;
        nitref2 = work->info->nitref2_total;
        nitref3 = work->info->nitref3_total;
#endif
        ECOS_cleanup(work, 0);
        sample_count++;
        if( exitflag != test_case->expected_exit ){
            break;
        }
    }

    qsort(samples, sample_count, sizeof(pfloat), compare_pfloat);
    if( sample_count > 0 ){
        idxint p95_idx = (idxint)(0.95*(sample_count-1));
        pfloat median_us = 1e6*samples[sample_count/2];
        pfloat p95_us = 1e6*samples[p95_idx];
        printf("%-23s %-25s runs=%4d exit=%3d median=%9.3fus p95=%9.3fus "
               "pcost=% .6e pres=% .3e dres=% .3e gap=% .3e\n",
               test_case->name, mode->name, (int)sample_count, (int)exitflag,
               median_us, p95_us, pcost, pres, dres, gap);
        if( csv ){
            fprintf(csv, "%s,%s,%d,%d,%d,%d,%d,%d,%d,%.6f,%.6f,%.12e,%.12e,%.12e,%.12e\n",
                    test_case->name, mode->name,
                    (int)test_case->n, (int)test_case->m, (int)test_case->p,
                    (int)test_case->l, (int)test_case->ncones,
                    (int)sample_count, (int)exitflag,
                    median_us, p95_us, pcost, pres, dres, gap);
        }
#if PROFILING > 1
        printf("  stages(us): init=%8.3f residual=%8.3f stats=%8.3f scaling=%8.3f "
               "kkt_update=%8.3f linesearch=%8.3f\n",
               1e6*tinit, 1e6*tresidual, 1e6*tstats, 1e6*tscaling,
               1e6*tkktupdate, 1e6*tlinesearch);
        printf("  linear(us): factor=%8.3f reach=%8.3f numeric=%8.3f "
               "kkt_solve=%8.3f rhs=(%8.3f,%8.3f,%8.3f) nitref=(%d,%d,%d)\n",
               1e6*tfactor, 1e6*tfactor_reach, 1e6*tfactor_numeric, 1e6*tkktsolve,
               1e6*tkktsolve1, 1e6*tkktsolve2, 1e6*tkktsolve3,
               (int)nitref1, (int)nitref2, (int)nitref3);
#endif
    }
    if( exitflag != test_case->expected_exit ){
        fprintf(stderr, "benchmark failure: case=%s mode=%s expected=%d actual=%d\n",
                test_case->name, mode->name,
                (int)test_case->expected_exit, (int)exitflag);
    }
    FREE(samples);
    return exitflag;
}

int main(int argc, char** argv)
{
    idxint i, j, count;
    idxint failures = 0;
    idxint central_ray = 0;
    idxint mode_count = (idxint)(sizeof(modes)/sizeof(modes[0]));
    const char* csv_path = NULL;
    const benchmark_mode* selected_modes = modes;
    const benchmark_case* test_cases;
    FILE* csv = NULL;

    for( i=1; i<argc; i++ ){
        if( strcmp(argv[i], "--central-ray") == 0 ){
            central_ray = 1;
        } else if( strcmp(argv[i], "--csv") == 0 && i+1 < argc ){
            csv_path = argv[++i];
        } else {
            fprintf(stderr, "usage: %s [--central-ray] [--csv path]\n", argv[0]);
            return 2;
        }
    }
    if( central_ray ){
        selected_modes = &central_ray_mode;
        mode_count = 1;
    }
    if( csv_path ){
        csv = fopen(csv_path, "w");
        if( !csv ){
            perror(csv_path);
            return 2;
        }
        fprintf(csv, "case,mode,n,m,p,l,ncones,runs,exit,median_us,p95_us,pcost,pres,dres,gap\n");
    }

    benchmark_data_init();
    test_cases = benchmark_data_cases(&count);

    printf("ECOS solve-only benchmark: setup is outside the timed region.\n");
    for( i=0; i<count; i++ ){
        for( j=0; j<mode_count; j++ ){
            if( run_case(&test_cases[i], &selected_modes[j], csv) != test_cases[i].expected_exit ){
                failures++;
            }
        }
    }
    if( csv ){
        fclose(csv);
    }
    return failures ? 1 : 0;
}
