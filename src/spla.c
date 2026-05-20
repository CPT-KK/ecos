/*
 * ECOS - Embedded Conic Solver.
 * Copyright (C) 2012-2015 A. Domahidi [domahidi@embotech.com],
 * Automatic Control Lab, ETH Zurich & embotech GmbH, Zurich, Switzerland.
 *
 * Optimized dense linear algebra with restrict qualifiers and
 * accumulator unrolling for better auto-vectorization.
 */

#include "spla.h"
#include <math.h>

/*
 * Sparse matrix-vector multiply: y = a*A*x or y += a*A*x
 */
void sparseMV(spmat* restrict A, const pfloat* restrict x,
              pfloat* restrict y, idxint a, idxint newVector)
{
    idxint i, j, col_start, col_end;
    register idxint ir_i;

    if (newVector > 0) {
        for (i = 0; i < A->m; i++) { y[i] = 0.0; }
    }

    if (A->nnz == 0) return;

    if (a > 0) {
        for (j = 0; j < A->n; j++) {
            col_start = A->jc[j];
            col_end = A->jc[j+1];
            for (i = col_start; i < col_end; i++) {
                ir_i = A->ir[i];
                y[ir_i] += A->pr[i] * x[j];
            }
        }
    } else {
        for (j = 0; j < A->n; j++) {
            col_start = A->jc[j];
            col_end = A->jc[j+1];
            for (i = col_start; i < col_end; i++) {
                ir_i = A->ir[i];
                y[ir_i] -= A->pr[i] * x[j];
            }
        }
    }
}

/*
 * Sparse matrix-transpose-vector multiply: y = -A'*x or y -= A'*x
 */
void sparseMtVm(spmat* restrict A, const pfloat* restrict x,
                pfloat* restrict y, idxint newVector, idxint skipDiagonal)
{
    idxint j, k, col_start, col_end;
    register idxint ir_k;

    if (newVector > 0) {
        for (j = 0; j < A->n; j++) { y[j] = 0.0; }
    }

    if (A->nnz == 0) return;

    if (skipDiagonal) {
        for (j = 0; j < A->n; j++) {
            col_start = A->jc[j];
            col_end = A->jc[j+1];
            for (k = col_start; k < col_end; k++) {
                ir_k = A->ir[k];
                y[j] -= (ir_k == j) ? 0.0 : A->pr[k] * x[ir_k];
            }
        }
    } else {
        for (j = 0; j < A->n; j++) {
            col_start = A->jc[j];
            col_end = A->jc[j+1];
            for (k = col_start; k < col_end; k++) {
                y[j] -= A->pr[k] * x[A->ir[k]];
            }
        }
    }
}

/*
 * Vector addition: y += x
 */
void vadd(idxint n, const pfloat* restrict x, pfloat* restrict y)
{
    idxint i;
    #pragma GCC ivdep
    for (i = 0; i < n; i++) { y[i] += x[i]; }
}

/*
 * Vector subtraction with scaling: y -= a*x
 */
void vsubscale(idxint n, pfloat a, const pfloat* restrict x,
               pfloat* restrict y)
{
    idxint i;
    #pragma GCC ivdep
    for (i = 0; i < n; i++) { y[i] -= a * x[i]; }
}

/*
 * 2-norm of a vector. Uses 4-accumulator unrolling to break dependency chain.
 */
pfloat norm2(const pfloat* restrict v, idxint n)
{
    idxint i;
    pfloat s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    idxint n4 = n & ~(idxint)3;

    for (i = 0; i < n4; i += 4) {
        s0 += v[i]   * v[i];
        s1 += v[i+1] * v[i+1];
        s2 += v[i+2] * v[i+2];
        s3 += v[i+3] * v[i+3];
    }
    for (; i < n; i++) {
        s0 += v[i] * v[i];
    }
    return sqrt((s0 + s1) + (s2 + s3));
}

/*
 * Infinity norm of a vector.
 */
pfloat norminf(const pfloat* restrict v, idxint n)
{
    idxint i;
    pfloat norm = 0.0, mv;
    for (i = 0; i < n; i++) {
        if (v[i] > norm)  norm = v[i];
        mv = -v[i];
        if (mv > norm)    norm = mv;
    }
    return norm;
}

/*
 * Dot product: z = x'*y. 4-accumulator unrolling.
 */
pfloat eddot(idxint n, const pfloat* restrict x, const pfloat* restrict y)
{
    idxint i;
    pfloat z0 = 0.0, z1 = 0.0, z2 = 0.0, z3 = 0.0;
    idxint n4 = n & ~(idxint)3;

    for (i = 0; i < n4; i += 4) {
        z0 += x[i]   * y[i];
        z1 += x[i+1] * y[i+1];
        z2 += x[i+2] * y[i+2];
        z3 += x[i+3] * y[i+3];
    }
    for (; i < n; i++) {
        z0 += x[i] * y[i];
    }
    return (z0 + z1) + (z2 + z3);
}
