#ifndef ECOS_BENCHMARK_REGISTRY_H
#define ECOS_BENCHMARK_REGISTRY_H

#include "ecos.h"

typedef struct benchmark_case {
    const char* name;
    idxint n;
    idxint m;
    idxint p;
    idxint l;
    idxint ncones;
    idxint* q;
    pfloat* Gpr;
    idxint* Gjc;
    idxint* Gir;
    pfloat* Apr;
    idxint* Ajc;
    idxint* Air;
    pfloat* c;
    pfloat* h;
    pfloat* b;
    idxint expected_exit;
    idxint runs;
} benchmark_case;

void benchmark_data_init(void);
const benchmark_case* benchmark_data_cases(idxint* count);

#endif
