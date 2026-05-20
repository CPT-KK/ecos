/*
 * ECOS - Embedded Conic Solver.
 * Copyright (C) 2012-2015 A. Domahidi [domahidi@embotech.com],
 * Automatic Control Lab, ETH Zurich & embotech GmbH, Zurich, Switzerland.
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * Sparse linear algebra library for solver, i.e. no memory manager
 * such as malloc is accessed by this module.
 */

#ifndef __SPLA_H__
#define __SPLA_H__

#include "glblopts.h"

/* Data structure for sparse matrices */
typedef struct spmat{    
   idxint* jc;
   idxint* ir;
   pfloat* pr;
   idxint n;
   idxint m;
   idxint nnz;   
} spmat;


/* SPARSE MATRIX OPERATIONS PROVIDED BY THIS MODULE -------------------- */

void sparseMV(spmat* restrict A, const pfloat* restrict x,
              pfloat* restrict y, idxint a, idxint newVector);

void sparseMtVm(spmat* restrict A, const pfloat* restrict x,
                pfloat* restrict y, idxint newVector, idxint skipDiagonal);

void vadd(idxint n, const pfloat* restrict x, pfloat* restrict y);

void vsubscale(idxint n, pfloat a, const pfloat* restrict x,
               pfloat* restrict y);

pfloat norm2(const pfloat* restrict v, idxint n);

pfloat norminf(const pfloat* restrict v, idxint n);

pfloat eddot(idxint n, const pfloat* restrict x, const pfloat* restrict y);


#endif 
