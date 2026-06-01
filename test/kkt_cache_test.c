#include <math.h>
#include <stdio.h>

#include "ecos.h"
#include "data.h"

typedef struct solve_result {
    idxint exitflag;
    pfloat pcost;
    pfloat pres;
    pfloat dres;
    pfloat gap;
} solve_result;

static idxint solve_data_h(idxint use_cached_pattern, solve_result* result)
{
    pwork* work = ECOS_setup(n, m, p, l, ncones, q, 0,
                             Gpr, Gjc, Gir, Apr, Ajc, Air, c, h, b);

    if( !work ){
        return 0;
    }
    if( !work->KKT->pattern_valid ||
        work->KKT->col_offset[work->KKT->PKPt->n] != work->KKT->L->jc[work->KKT->PKPt->n] ){
        ECOS_cleanup(work, 0);
        return 0;
    }

    work->stgs->verbose = 0;
    work->stgs->adaptive_refinement = 0;
    work->KKT->use_cached_pattern = use_cached_pattern;
    result->exitflag = ECOS_solve(work);
    result->pcost = work->info->pcost;
    result->pres = work->info->pres;
    result->dres = work->info->dres;
    result->gap = work->info->gap;
    ECOS_cleanup(work, 0);
    return 1;
}

static idxint close_enough(pfloat lhs, pfloat rhs, pfloat tolerance)
{
    return fabs(lhs-rhs) <= tolerance * (1.0 + fabs(lhs) + fabs(rhs));
}

int main(void)
{
    solve_result original;
    solve_result cached;

    if( !solve_data_h(0, &original) || !solve_data_h(1, &cached) ){
        fprintf(stderr, "failed to construct a compact LDL traversal cache\n");
        return 1;
    }
    if( original.exitflag != ECOS_OPTIMAL || cached.exitflag != ECOS_OPTIMAL ){
        fprintf(stderr, "unexpected solve status: original=%d cached=%d\n",
                (int)original.exitflag, (int)cached.exitflag);
        return 1;
    }
    if( !close_enough(original.pcost, cached.pcost, 1e-10) ||
        !close_enough(original.pres, cached.pres, 1e-10) ||
        !close_enough(original.dres, cached.dres, 1e-10) ||
        !close_enough(original.gap, cached.gap, 1e-10) ){
        fprintf(stderr, "cached LDL path diverged from the original numeric path\n");
        return 1;
    }

    printf("cached LDL path matches original path: pcost=% .12e pres=% .3e dres=% .3e gap=% .3e\n",
           cached.pcost, cached.pres, cached.dres, cached.gap);
    return 0;
}
