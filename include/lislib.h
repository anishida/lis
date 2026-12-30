/* Copyright (C) 2005 The Scalable Software Infrastructure Project. All rights reserved.

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:
   1. Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
   2. Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.
   3. Neither the name of the project nor the names of its contributors 
      may be used to endorse or promote products derived from this software 
      without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY THE SCALABLE SOFTWARE INFRASTRUCTURE PROJECT
   ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE SCALABLE SOFTWARE INFRASTRUCTURE
   PROJECT BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
   OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
   POSSIBILITY OF SUCH DAMAGE.
*/


#ifndef __LISLIB_H__
#define __LISLIB_H__

#include "lis.h"

/* Internal sequence budget shared by Adaptive CSR retries. */
extern LIS_INT lis_solve_sequence_bounded(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    LIS_SOLVER solver,LIS_INT *remaining);

/* Internal bounded dense QR helpers. */
extern LIS_INT lis_array_qr_limit(LIS_INT n, LIS_SCALAR *a, LIS_SCALAR *q, LIS_SCALAR *r, LIS_INT maxiter, LIS_INT *qriter, LIS_REAL *qrerr);
extern LIS_INT lis_array_hqr_limit(LIS_INT n, LIS_SCALAR *a, LIS_SCALAR *q, LIS_SCALAR *r, LIS_INT maxiter, LIS_INT *qriter, LIS_REAL *qrerr);
#include "lis_precision.h"
#include "lis_system.h"
#include "lis_vector.h"
#include "lis_matrix.h"
#include "lis_matvec.h"
#include "lis_precon.h"
#include "lis_solver.h"
#include "lis_esolver.h"
#include "lis_fortran.h"
#include "lis_io.h"
#include "lis_mpi.h"
#include "mt19937ar.h"


/* Internal binary16 preconditioner storage support. */
LIS_INT lis_half_ilu_compress(
	LIS_MATRIX_ILU L,
	LIS_MATRIX_ILU U,
	LIS_HALF_ILU *half,
	LIS_REAL *underflow_ratio);

LIS_INT lis_half_ilu_expand(
	LIS_HALF_ILU half,
	LIS_MATRIX_ILU *L,
	LIS_MATRIX_ILU *U);

LIS_INT lis_half_ilu_destroy(
	LIS_HALF_ILU half);

LIS_INT lis_half_ilu_assess(
	LIS_MATRIX_ILU L,
	LIS_MATRIX_ILU U,
	LIS_VECTOR D,
	LIS_HALF_ILU half,
	LIS_INT mode,
	LIS_INT *accepted,
	LIS_REAL *probe_error,
	LIS_REAL *probe_tolerance);

LIS_INT lis_half_ilu_psolve(
	LIS_SOLVER solver,
	LIS_VECTOR B,
	LIS_VECTOR X);

LIS_INT lis_half_ilu_psolveh(
	LIS_SOLVER solver,
	LIS_VECTOR B,
	LIS_VECTOR X);

#endif
