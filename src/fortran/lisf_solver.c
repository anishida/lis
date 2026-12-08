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

#ifdef HAVE_CONFIG_H
	#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
	#include "lis_config_win.h"
#endif
#endif

#include <stdio.h>
#include <stdlib.h>
#ifdef HAVE_MALLOC_H
        #include <malloc.h>
#endif
#include <string.h>
#include <stdarg.h>
#include <math.h>
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

/************************************************
 * lis_solver_create
 * lis_solver_destroy
 * lis_solver_set_option
 * lis_solver_get_option
 * lis_solve
 ************************************************/

#ifdef USE_FORTRAN

#undef __FUNC__
#define __FUNC__ "lis_solver_create_f"
void lis_solver_create_f(LIS_SOLVER_F *solver, LIS_INT *ierr)
{
	LIS_SOLVER s;

	LIS_DEBUG_FUNC_IN;

    *ierr = lis_solver_create(&s);
	if( *ierr )	return;

	*solver = LIS_P2V(s);
	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_destroy_f"
void lis_solver_destroy_f(LIS_SOLVER_F *solver, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_destroy((LIS_SOLVER)LIS_V2P(solver));
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_solver_set_matrix_f"
void lis_solver_set_matrix_f(LIS_MATRIX_F *A, LIS_SOLVER_F *solver, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_set_matrix((LIS_MATRIX)LIS_V2P(A), (LIS_SOLVER)LIS_V2P(solver));
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

/* Copy Fortran integer handles into a genuine C pointer array.
 * Both C setters own copies of the input vectors; this temporary
 * array can be released immediately, including on failure. */
static LIS_INT lisf_set_basis(LIS_SOLVER solver,LIS_INT nvec,
                              LIS_VECTOR_F vectors[],LIS_INT amg)
{
    LIS_VECTOR *basis=NULL;
    LIS_INT i,err;
    if(!solver || nvec<0 || (nvec>0 && !vectors))
        return LIS_ERR_ILL_ARG;
    if((size_t)nvec>((size_t)-1)/sizeof(*basis))
        return LIS_OUT_OF_MEMORY;
    if(nvec>0)
    {
        basis=(LIS_VECTOR*)lis_malloc((size_t)nvec*sizeof(*basis),
                                     "lisf_set_basis::basis");
        if(!basis)return LIS_OUT_OF_MEMORY;
        for(i=0;i<nvec;i++)basis[i]=(LIS_VECTOR)LIS_V2P(&vectors[i]);
    }
    err=amg?lis_solver_set_amg_coarse_basis(solver,nvec,basis):
            lis_solver_set_near_nullspace(solver,nvec,basis);
    lis_free(basis);
    return err;
}

void lis_solver_set_near_nullspace_f(LIS_SOLVER_F *solver,LIS_INT *nvec,
                                    LIS_VECTOR_F vectors[],LIS_INT *ierr)
{
    *ierr=lisf_set_basis((LIS_SOLVER)LIS_V2P(solver),*nvec,vectors,LIS_FALSE);
}

void lis_solver_set_amg_coarse_basis_f(LIS_SOLVER_F *solver,LIS_INT *nvec,
                                     LIS_VECTOR_F vectors[],LIS_INT *ierr)
{
    *ierr=lisf_set_basis((LIS_SOLVER)LIS_V2P(solver),*nvec,vectors,LIS_TRUE);
}

void lis_solver_set_near_nullspace_balanced_f(LIS_SOLVER_F *solver,
                                             LIS_INT *enabled,LIS_INT *ierr)
{
    *ierr=lis_solver_set_near_nullspace_balanced((LIS_SOLVER)LIS_V2P(solver),
                                               *enabled);
}

void lis_solver_set_sequence_policy_f(LIS_SOLVER_F *solver,LIS_INT *policy,
                                     LIS_INT *ierr)
{
    *ierr=lis_solver_set_sequence_policy((LIS_SOLVER)LIS_V2P(solver),*policy);
}

void lis_solver_set_sequence_precon_refresh_policy_f(LIS_SOLVER_F *solver,
    LIS_INT *policy, LIS_INT *ierr)
{
    *ierr=lis_solver_set_sequence_precon_refresh_policy((LIS_SOLVER)LIS_V2P(solver),*policy);
}

void lis_solver_get_sequence_precon_refresh_policy_f(LIS_SOLVER_F *solver,
    LIS_INT *policy, LIS_INT *ierr)
{
    *ierr=lis_solver_get_sequence_precon_refresh_policy((LIS_SOLVER)LIS_V2P(solver),policy);
}

void lis_solver_set_sequence_precon_max_age_f(LIS_SOLVER_F *solver,
    LIS_INT *max_age, LIS_INT *ierr)
{
    *ierr=lis_solver_set_sequence_precon_max_age((LIS_SOLVER)LIS_V2P(solver),*max_age);
}

void lis_solver_get_sequence_precon_max_age_f(LIS_SOLVER_F *solver,
    LIS_INT *max_age, LIS_INT *ierr)
{
    *ierr=lis_solver_get_sequence_precon_max_age((LIS_SOLVER)LIS_V2P(solver),max_age);
}

void lis_solver_set_sequence_mfamg_adaptive_f(LIS_SOLVER_F *solver,
                    LIS_INT *max_age,LIS_INT *iteration_budget,LIS_INT *ierr)
{
    *ierr=lis_solver_set_sequence_mfamg_adaptive((LIS_SOLVER)LIS_V2P(solver),
                                               *max_age,*iteration_budget);
}

void lis_solver_get_sequence_precon_age_f(LIS_SOLVER_F *solver,
                                         LIS_INT *age,LIS_INT *ierr)
{
    *ierr=lis_solver_get_sequence_precon_age((LIS_SOLVER)LIS_V2P(solver),age);
}

void lis_solve_sequence_f(LIS_MATRIX_F *A,LIS_VECTOR_F *b,LIS_VECTOR_F *x,
                         LIS_SOLVER_F *solver,LIS_INT *ierr)
{
    *ierr=lis_solve_sequence((LIS_MATRIX)LIS_V2P(A),(LIS_VECTOR)LIS_V2P(b),
                            (LIS_VECTOR)LIS_V2P(x),(LIS_SOLVER)LIS_V2P(solver));
}

/* Fortran block interfaces use integer handles, not C pointer arrays.
 * The bounded arrays are converted on the stack before entering the
 * native solvers. No additional workspace allocation is required. */
static void lisf_block_vectors(LIS_INT n,LIS_VECTOR_F b[],LIS_VECTOR_F x[],
                               LIS_VECTOR cb[],LIS_VECTOR cx[])
{
    LIS_INT i;
    for(i=0;i<n;i++)
    {
        cb[i]=(LIS_VECTOR)LIS_V2P(&b[i]);
        cx[i]=(LIS_VECTOR)LIS_V2P(&x[i]);
    }
}

void lis_solve_block_cg_f(LIS_MATRIX_F *A,LIS_INT *nrhs,
    LIS_VECTOR_F b[],LIS_VECTOR_F x[],LIS_INT *maxiter,LIS_REAL *tol,
    LIS_INT *block_steps,LIS_INT scalar_steps[],LIS_REAL relative_residual[],
    LIS_INT *ierr)
{
    LIS_VECTOR cb[LIS_BLOCK_CG_MAX_RHS],cx[LIS_BLOCK_CG_MAX_RHS];
    if(*nrhs<1 || *nrhs>LIS_BLOCK_CG_MAX_RHS || !b || !x)
    {
        *ierr=LIS_ERR_ILL_ARG;
        return;
    }
    lisf_block_vectors(*nrhs,b,x,cb,cx);
    *ierr=lis_solve_block_cg((LIS_MATRIX)LIS_V2P(A),*nrhs,cb,cx,
                           *maxiter,*tol,block_steps,scalar_steps,
                           relative_residual);
}

/* The callback is a Fortran subroutine with all arguments by reference.
 * Its integer context array belongs to the caller. The adapter context
 * is local to this synchronous solve; no global callback state. */
typedef void (*LISF_BLOCK_FGMRES_PRECON)(LIS_INT*,LIS_VECTOR_F*,
                                        LIS_VECTOR_F*,LIS_INT*,LIS_INT*);
typedef struct
{
    LISF_BLOCK_FGMRES_PRECON apply;
    LIS_INT *user_data;
} LISF_BLOCK_FGMRES_CONTEXT;

static LIS_INT lisf_block_fgmres_apply(LIS_INT direction,LIS_VECTOR v,
                                      LIS_VECTOR z,void *user_data)
{
    LISF_BLOCK_FGMRES_CONTEXT *ctx=(LISF_BLOCK_FGMRES_CONTEXT*)user_data;
    LIS_VECTOR_F fv=LIS_P2V(v),fz=LIS_P2V(z);
    LIS_INT ierr=LIS_ERR_ILL_ARG;
    ctx->apply(&direction,&fv,&fz,ctx->user_data,&ierr);
    return ierr;
}

static LIS_INT lisf_block_fgmres(LIS_MATRIX A,LIS_INT nrhs,
    LIS_VECTOR_F b[],LIS_VECTOR_F x[],LIS_INT max_directions,
    LIS_INT restart,LIS_REAL tol,LIS_BLOCK_FGMRES_PRECON precon,
    void *user_data,LIS_INT *directions,LIS_INT *block_matvecs,
    LIS_REAL relative_residual[])
{
    LIS_VECTOR cb[LIS_BLOCK_FGMRES_MAX_RHS],cx[LIS_BLOCK_FGMRES_MAX_RHS];
    if(nrhs<1 || nrhs>LIS_BLOCK_FGMRES_MAX_RHS || !b || !x)
        return LIS_ERR_ILL_ARG;
    lisf_block_vectors(nrhs,b,x,cb,cx);
    return lis_solve_block_fgmres(A,nrhs,cb,cx,max_directions,restart,tol,
                                 precon,user_data,directions,block_matvecs,
                                 relative_residual);
}

void lis_solve_block_fgmres_f(LIS_MATRIX_F *A,LIS_INT *nrhs,
    LIS_VECTOR_F b[],LIS_VECTOR_F x[],LIS_INT *max_directions,
    LIS_INT *restart,LIS_REAL *tol,LIS_INT *directions,
    LIS_INT *block_matvecs,LIS_REAL relative_residual[],LIS_INT *ierr)
{
    *ierr=lisf_block_fgmres((LIS_MATRIX)LIS_V2P(A),*nrhs,b,x,
        *max_directions,*restart,*tol,NULL,NULL,directions,block_matvecs,
        relative_residual);
}

void lis_solve_block_fgmres_with_precon_f(LIS_MATRIX_F *A,LIS_INT *nrhs,
    LIS_VECTOR_F b[],LIS_VECTOR_F x[],LIS_INT *max_directions,
    LIS_INT *restart,LIS_REAL *tol,LISF_BLOCK_FGMRES_PRECON precon,
    LIS_INT user_data[],LIS_INT *directions,LIS_INT *block_matvecs,
    LIS_REAL relative_residual[],LIS_INT *ierr)
{
    LISF_BLOCK_FGMRES_CONTEXT ctx;
    if(!precon || !user_data)
    {
        *ierr=LIS_ERR_ILL_ARG;
        return;
    }
    ctx.apply=precon;
    ctx.user_data=user_data;
    *ierr=lisf_block_fgmres((LIS_MATRIX)LIS_V2P(A),*nrhs,b,x,
        *max_directions,*restart,*tol,lisf_block_fgmres_apply,&ctx,
        directions,block_matvecs,relative_residual);
}

#undef __FUNC__
#define __FUNC__ "lis_solve_f"
void lis_solve_f(LIS_MATRIX_F *A, LIS_VECTOR_F *b, LIS_VECTOR_F *x, LIS_SOLVER_F *solver, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solve((LIS_MATRIX)LIS_V2P(A), (LIS_VECTOR)LIS_V2P(b), (LIS_VECTOR)LIS_V2P(x), (LIS_SOLVER)LIS_V2P(solver));
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_option_f"
void lis_solver_set_option_f(char *text, LIS_SOLVER_F *solver, LIS_INT *ierr, LIS_FORTRAN_CHARLEN len)
{
	char buf[1024];
	LIS_DEBUG_FUNC_IN;

	strncpy(buf,text,len);
	buf[len] = '\0';
	*ierr = lis_solver_set_option(buf,(LIS_SOLVER)LIS_V2P(solver));
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_set_optionC_f"
void lis_solver_set_optionC_f( LIS_SOLVER_F *solver, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_set_optionC((LIS_SOLVER)LIS_V2P(solver));
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_iter_f"
void lis_solver_get_iter_f(LIS_SOLVER_F *solver, LIS_INT *iter, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_iter((LIS_SOLVER)LIS_V2P(solver),iter);
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_iterex_f"
void lis_solver_get_iterex_f(LIS_SOLVER_F *solver, LIS_INT *iter, LIS_INT *iter_double, LIS_INT *iter_quad, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_iterex((LIS_SOLVER)LIS_V2P(solver),iter,iter_double,iter_quad);
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_time_f"
void lis_solver_get_time_f(LIS_SOLVER_F *solver, double *time, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_time((LIS_SOLVER)LIS_V2P(solver),time);
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_timeex_f"
void lis_solver_get_timeex_f(LIS_SOLVER_F *solver, double *time, double *itime, double *ptime, double *p_c_time, double *p_i_time, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_timeex((LIS_SOLVER)LIS_V2P(solver),time,itime,ptime,p_c_time,p_i_time);
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_residualnorm_f"
void lis_solver_get_residualnorm_f(LIS_SOLVER_F *solver, LIS_REAL *residual, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_residualnorm((LIS_SOLVER)LIS_V2P(solver),residual);
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_solver_f"
void lis_solver_get_solver_f(LIS_SOLVER_F *solver, LIS_INT *nsol, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_solver((LIS_SOLVER)LIS_V2P(solver),nsol);
	if( *ierr )	return;
	
	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_rhistory_f"
void lis_solver_get_rhistory_f(LIS_SOLVER_F *solver, LIS_VECTOR_F *v, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_rhistory((LIS_SOLVER)LIS_V2P(solver),(LIS_VECTOR)LIS_V2P(v));
	if( *ierr )	return;
	
	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_solvername_f"
void lis_solver_get_solvername_f(LIS_INT *solver, char *name, LIS_INT *ierr, LIS_FORTRAN_CHARLEN len)
{
	char buf[1024];
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_solvername(*solver, buf);
	if( *ierr )	return;	
	strncpy(name,buf,len);

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solve_kernel_f"
void lis_solve_kernel_f(LIS_MATRIX_F *A, LIS_VECTOR_F *b, LIS_VECTOR_F *x, LIS_SOLVER_F *solver, LIS_PRECON_F *precon, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solve_kernel((LIS_MATRIX)LIS_V2P(A), (LIS_VECTOR)LIS_V2P(b), (LIS_VECTOR)LIS_V2P(x), (LIS_SOLVER)LIS_V2P(solver), (LIS_PRECON)LIS_V2P(precon));
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solve_setup_f"
void lis_solve_setup_f(LIS_MATRIX_F *A, LIS_SOLVER_F *solver, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solve_setup((LIS_MATRIX)LIS_V2P(A), (LIS_SOLVER)LIS_V2P(solver));
	if( *ierr )	return;

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_precon_f"
void lis_solver_get_precon_f(LIS_SOLVER_F *solver, LIS_INT *nsol, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_precon((LIS_SOLVER)LIS_V2P(solver),nsol);
	if( *ierr )	return;	

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_preconname_f"
void lis_solver_get_preconname_f(LIS_INT *solver, char *name, LIS_INT *ierr, LIS_FORTRAN_CHARLEN len)
{
	char buf[1024];
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_preconname(*solver, buf);
	if( *ierr )	return;	
	strncpy(name,buf,len);

	LIS_DEBUG_FUNC_OUT;
	return;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_status_f"
void lis_solver_get_status_f(LIS_SOLVER_F *solver, LIS_INT *status, LIS_INT *ierr)
{
	LIS_DEBUG_FUNC_IN;

	*ierr = lis_solver_get_status((LIS_SOLVER)LIS_V2P(solver),status);
	if( *ierr )	return;	

	LIS_DEBUG_FUNC_OUT;
	return;
}

#endif
