#include "benchmark_data/registry.h"
#include "benchmark_data/data_h_socp.h"

#define MEDIUM_LP_SIZE (64)
#define LARGE_LP_SIZE  (512)
#define DATA_H_SOCP_CASE (2)

static pfloat feasible_lp_Gpr[] = {-1.0};
static idxint feasible_lp_Gjc[] = {0, 1};
static idxint feasible_lp_Gir[] = {0};
static pfloat feasible_lp_c[] = {1.0};
static pfloat feasible_lp_h[] = {-1.0};

static pfloat soc_Gpr[] = {-1.0, -1.0, -1.0};
static idxint soc_Gjc[] = {0, 1, 2, 3};
static idxint soc_Gir[] = {0, 1, 2};
static pfloat soc_c[] = {1.0, 0.0, 0.0};
static pfloat soc_h[] = {0.0, 0.0, 0.0};
static idxint soc_q[] = {3};

static pfloat scaled_lp_Gpr[] = {-1e-4};
static idxint scaled_lp_Gjc[] = {0, 1};
static idxint scaled_lp_Gir[] = {0};
static pfloat scaled_lp_c[] = {1.0};
static pfloat scaled_lp_h[] = {-1e-4};

static pfloat infeasible_lp_Gpr[] = {-1.0, 1.0};
static idxint infeasible_lp_Gjc[] = {0, 2};
static idxint infeasible_lp_Gir[] = {0, 1};
static pfloat infeasible_lp_c[] = {1.0};
static pfloat infeasible_lp_h[] = {-1.0, 0.0};

static pfloat unbounded_lp_Gpr[] = {-1.0};
static idxint unbounded_lp_Gjc[] = {0, 1};
static idxint unbounded_lp_Gir[] = {0};
static pfloat unbounded_lp_c[] = {-1.0};
static pfloat unbounded_lp_h[] = {0.0};

static pfloat medium_lp_Gpr[MEDIUM_LP_SIZE];
static idxint medium_lp_Gjc[MEDIUM_LP_SIZE + 1];
static idxint medium_lp_Gir[MEDIUM_LP_SIZE];
static pfloat medium_lp_c[MEDIUM_LP_SIZE];
static pfloat medium_lp_h[MEDIUM_LP_SIZE];

static pfloat large_lp_Gpr[LARGE_LP_SIZE];
static idxint large_lp_Gjc[LARGE_LP_SIZE + 1];
static idxint large_lp_Gir[LARGE_LP_SIZE];
static pfloat large_lp_c[LARGE_LP_SIZE];
static pfloat large_lp_h[LARGE_LP_SIZE];

static benchmark_case cases[] = {
    {"small_feasible_lp", 1, 1, 0, 1, 0, NULL,
        feasible_lp_Gpr, feasible_lp_Gjc, feasible_lp_Gir, NULL, NULL, NULL,
        feasible_lp_c, feasible_lp_h, NULL, ECOS_OPTIMAL, 300},
    {"small_soc", 3, 3, 0, 0, 1, soc_q,
        soc_Gpr, soc_Gjc, soc_Gir, NULL, NULL, NULL,
        soc_c, soc_h, NULL, ECOS_OPTIMAL, 300},
    {"data_h_socp", 0, 0, 0, 0, 0, q,
        Gpr, Gjc, Gir, Apr, Ajc, Air,
        c, h, b, ECOS_OPTIMAL, 50},
    {"ill_scaled_lp", 1, 1, 0, 1, 0, NULL,
        scaled_lp_Gpr, scaled_lp_Gjc, scaled_lp_Gir, NULL, NULL, NULL,
        scaled_lp_c, scaled_lp_h, NULL, ECOS_OPTIMAL, 300},
    {"infeasible_lp", 1, 2, 0, 2, 0, NULL,
        infeasible_lp_Gpr, infeasible_lp_Gjc, infeasible_lp_Gir, NULL, NULL, NULL,
        infeasible_lp_c, infeasible_lp_h, NULL, ECOS_PINF, 300},
    {"unbounded_lp", 1, 1, 0, 1, 0, NULL,
        unbounded_lp_Gpr, unbounded_lp_Gjc, unbounded_lp_Gir, NULL, NULL, NULL,
        unbounded_lp_c, unbounded_lp_h, NULL, ECOS_DINF, 300},
    {"medium_diagonal_lp", MEDIUM_LP_SIZE, MEDIUM_LP_SIZE, 0, MEDIUM_LP_SIZE, 0, NULL,
        medium_lp_Gpr, medium_lp_Gjc, medium_lp_Gir, NULL, NULL, NULL,
        medium_lp_c, medium_lp_h, NULL, ECOS_OPTIMAL, 100},
    {"large_diagonal_lp", LARGE_LP_SIZE, LARGE_LP_SIZE, 0, LARGE_LP_SIZE, 0, NULL,
        large_lp_Gpr, large_lp_Gjc, large_lp_Gir, NULL, NULL, NULL,
        large_lp_c, large_lp_h, NULL, ECOS_OPTIMAL, 30},
};

static void init_diagonal_lp(idxint n, pfloat* Gpr, idxint* Gjc, idxint* Gir,
                             pfloat* c, pfloat* h)
{
    idxint i;
    for( i=0; i<n; i++ ){
        Gpr[i] = -1.0;
        Gjc[i] = i;
        Gir[i] = i;
        c[i] = 1.0;
        h[i] = -1.0;
    }
    Gjc[n] = n;
}

void benchmark_data_init(void)
{
    cases[DATA_H_SOCP_CASE].n = n;
    cases[DATA_H_SOCP_CASE].m = m;
    cases[DATA_H_SOCP_CASE].p = p;
    cases[DATA_H_SOCP_CASE].l = l;
    cases[DATA_H_SOCP_CASE].ncones = ncones;
    init_diagonal_lp(MEDIUM_LP_SIZE, medium_lp_Gpr, medium_lp_Gjc, medium_lp_Gir,
                     medium_lp_c, medium_lp_h);
    init_diagonal_lp(LARGE_LP_SIZE, large_lp_Gpr, large_lp_Gjc, large_lp_Gir,
                     large_lp_c, large_lp_h);
}

const benchmark_case* benchmark_data_cases(idxint* count)
{
    *count = (idxint)(sizeof(cases) / sizeof(cases[0]));
    return cases;
}
