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
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#ifdef HAVE_MALLOC_H
        #include <malloc.h>
#endif
#include <string.h>
#include <stdarg.h>
#ifdef USE_SSE2
	#include <emmintrin.h>
#endif
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"
#include "../precon/lis_mfamg_sa.h"

/* Smoothed-aggregation MFAMG either converges in some tens of iterations or
 * does not suit the matrix, so it is watched unless the user decides. */
static LIS_INT lis_solver_projected_limit(LIS_SOLVER solver)
{
	if( solver->projected_maxiter>=0 ) return solver->projected_maxiter;
	return solver->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG &&
	       solver->mfamg_smoothed_aggregation ? 300 : 0;
}

/* Internal block workspace adapter; all other builds keep the exact
 * original block API and allocate no accelerator workspace. */
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern void *lis_opencl_block_solve_begin(void);
extern void lis_opencl_block_solve_end(void *);
extern LIS_INT lis_opencl_block_solve_product(void *,LIS_MATRIX,LIS_INT,LIS_VECTOR [],LIS_VECTOR [],int);
extern int lis_opencl_block_cg_trial(void *,LIS_MATRIX,int,LIS_VECTOR [],LIS_VECTOR [],
    LIS_VECTOR [],LIS_VECTOR,const double *,int,double,int *,
    LIS_INT (*)(LIS_INT,const LIS_SCALAR *,const LIS_SCALAR *,LIS_SCALAR *),
    LIS_INT (*)(LIS_INT,LIS_SCALAR *));
#define LIS_BLOCK_WORK_BEGIN() lis_opencl_block_solve_begin()
#define LIS_BLOCK_WORK_END(t) lis_opencl_block_solve_end(t)
#define LIS_BLOCK_WORK_PRODUCT(t,a,k,x,y,p) lis_opencl_block_solve_product(t,a,k,x,y,p)
#else
#define LIS_BLOCK_WORK_BEGIN() NULL
#define LIS_BLOCK_WORK_END(t) ((void)(t))
#define LIS_BLOCK_WORK_PRODUCT(t,a,k,x,y,p) ((void)(t),lis_matvec_block(a,k,x,y))
#endif

#if defined(LIS_ENABLE_OPENCL) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_OPENCL_CG_ENABLED
extern void lis_opencl_cg_prepare(LIS_SOLVER);
extern int lis_opencl_try_cg(LIS_SOLVER solver, LIS_VECTOR r);
#endif

/***************************************
 * Preconditioned Conjugate Gradient   *
 ***************************************
 r(0)    = b - Ax(0)
 rho(-1) = 1
 p(0)    = (0,...,0)^T
 ***************************************
 for k=1,2,...
   z(k-1)    = M^-1 * r(k-1)
   rho(k-1)  = <r(k-1),z(k-1)>
   beta      = rho(k-1) / rho(k-2)
   p(k)      = z(k-1) + beta*p(k-1)
   q(k)      = A * p(k)
   dot_pq    = <p(k),q(k)>
   alpha     = rho(k-1) / dot_pq
   x(k)      = x(k-1) + alpha*p(k)
   r(k)      = r(k-1) - alpha*q(k)
 ***************************************/

#define NWORK 4
#undef __FUNC__
#define __FUNC__ "lis_cg_check_params"
LIS_INT lis_cg_check_params(LIS_SOLVER solver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cg_malloc_work"
LIS_INT lis_cg_malloc_work(LIS_SOLVER solver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;
	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_cg_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(solver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,solver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	solver->worklen = worklen;
	solver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cg"
LIS_INT lis_cg(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR x;
	LIS_VECTOR r,z,p,q;
	LIS_SCALAR alpha, beta, rho, rho_old;
	LIS_SCALAR dot_pq;
	LIS_REAL bnrm2, nrm2=1.0, tol, min_nrm2;
	LIS_INT iter,maxiter,output,conv,maxiter_noimp,noimp_count,err;
	double time,ptime;
	lis_slow_guard slow={0.0,0.0,0};
	LIS_INT slow_limit=lis_solver_projected_limit(solver);

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	x       = solver->x;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	conv    = solver->options[LIS_OPTIONS_CONV_COND];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	ptime   = 0.0;


	z       = solver->work[0];
	q       = solver->work[1];
	r       = solver->work[2];
	p       = solver->work[3];
	rho_old = (LIS_SCALAR)1.0;
	beta    = (LIS_SCALAR)0.0;

#ifdef LIS_OPENCL_CG_ENABLED
	lis_opencl_cg_prepare(solver);
#endif
	if( lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2) )
	{
		LIS_DEBUG_FUNC_OUT;
		if( solver->retcode != LIS_SUCCESS )
		{
			solver->resid = NAN;
			solver->ptime = ptime;
			return solver->retcode;
		}
		return LIS_SUCCESS;
	}
	tol     = solver->tol;

#ifdef LIS_OPENCL_CG_ENABLED
	if (lis_opencl_try_cg(solver,r))
	{
		/* certified, or given up as too slow with LIS_MAXITER */
		LIS_DEBUG_FUNC_OUT;
		return solver->retcode;
	}
#endif

	lis_vector_set_all(0.0,p);
	
	for( iter=1; iter<=maxiter; iter++ )
	{
		/* z = M^-1 * r */
		time = lis_wtime();
		err=lis_psolve(solver,r,z);
		ptime += lis_wtime() - time;
		if(err)goto callback_failure;
 
		/* rho = <r,z> */
		lis_vector_dot(r,z,&rho);

		/* beta = rho / rho_old */
		beta = rho / rho_old;

		/* p = z + beta*p       */
		lis_vector_xpay(z,beta,p);
		
		/* q = Ap */
		err=lis_matvec(A,p,q);
		if(err)goto callback_failure;
		
		/* dot_pq = <p,q> */
		lis_vector_dot(p,q,&dot_pq);

		/* breakdown check */
		if( dot_pq==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* alpha = rho / dot_pq */
		alpha = rho / dot_pq;
		
		/* x = x + alpha*p */
		lis_vector_axpy(alpha,p,x);
		
		/* r = r - alpha*q */
		lis_vector_axpy(-alpha,q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol >= nrm2 )
		{
			solver->retcode    = LIS_SUCCESS;
			solver->iter       = iter;
			solver->resid      = nrm2;
			solver->ptime      = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
		rho_old = rho;

		if( lis_slow_check(&slow,(int)iter,(double)nrm2,(double)tol,(int)slow_limit) )
		{
			solver->retcode = LIS_MAXITER;
			solver->iter = iter;
			solver->resid = nrm2;
			solver->ptime = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_MAXITER;
		}

		if ( maxiter_noimp )
		{
			if ( min_nrm2 > nrm2 )
			{
				min_nrm2 = nrm2;
				noimp_count = 0;
			}
			else if ( ++noimp_count > maxiter_noimp )
			{
				solver->retcode = LIS_MAXITER;
				solver->iter = iter;
				solver->resid = nrm2;
				solver->ptime = ptime;
				LIS_DEBUG_FUNC_OUT;
				return LIS_MAXITER;
			}
		}
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter;
	solver->resid     = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;

callback_failure:
	/* The failing USER matvec or preconditioner did not complete this
	 * iteration; report the previous relative residual and do not use
	 * the partially written output vector. */
	solver->retcode = err;
	solver->iter    = iter-1;
	if( iter==1 )
		lis_solver_get_residual[conv](r,solver,&nrm2);
	solver->resid   = nrm2;
	solver->ptime   = ptime;
	LIS_DEBUG_FUNC_OUT;
	return err;
}

#ifdef USE_QUAD_PRECISION
#undef __FUNC__
#define __FUNC__ "lis_cg_quad"
LIS_INT lis_cg_quad(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR x;
	LIS_VECTOR r,z,p,q;
	LIS_QUAD_PTR alpha, beta, rho, rho_old;
	LIS_QUAD_PTR dot_pq;
	LIS_REAL bnrm2, nrm2=1.0, tol, min_nrm2;
	LIS_INT iter,maxiter,output,conv,maxiter_noimp,noimp_count,err;
	double time,ptime;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	x       = solver->x;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	conv    = solver->options[LIS_OPTIONS_CONV_COND];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	ptime   = 0.0;

	LIS_QUAD_SCALAR_MALLOC(alpha,0,1);
	LIS_QUAD_SCALAR_MALLOC(beta,1,1);
	LIS_QUAD_SCALAR_MALLOC(rho,2,1);
	LIS_QUAD_SCALAR_MALLOC(rho_old,3,1);
	LIS_QUAD_SCALAR_MALLOC(dot_pq,4,1);
	
	z       = solver->work[0];
	q       = solver->work[1];
	r       = solver->work[2];
	p       = solver->work[3];
	rho_old.hi[0] = 1.0;
	rho_old.lo[0] = 0.0;
	beta.hi[0] = 0.0;
	beta.lo[0] = 0.0;

	if( lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2) )
	{
		LIS_DEBUG_FUNC_OUT;
		if( solver->retcode != LIS_SUCCESS )
		{
			solver->resid = NAN;
			solver->ptime = ptime;
			return solver->retcode;
		}
		return LIS_SUCCESS;
	}
	tol     = solver->tol;

	lis_vector_set_allex_nm(0.0,p);
	
	for( iter=1; iter<=maxiter; iter++ )
	{
		/* z = M^-1 * r */
		time = lis_wtime();
		err=lis_psolve(solver,r,z);
		ptime += lis_wtime() - time;
		if(err)goto callback_failure;

		/* rho = <r,z> */
		lis_vector_dotex_mmm(r,z,&rho);

		/* beta = rho / rho_old */
		lis_quad_div((LIS_QUAD *)beta.hi,(LIS_QUAD *)rho.hi,(LIS_QUAD *)rho_old.hi);

		/* p = z + beta*p       */
		lis_vector_xpayex_mmm(z,beta,p);

		/* q = Ap */
		err=lis_matvec(A,p,q);
		if(err)goto callback_failure;
		
		/* dot_pq = <p,q> */
		lis_vector_dotex_mmm(p,q,&dot_pq);

		/* breakdown check */
		if( dot_pq.hi[0]==0.0 && dot_pq.lo[0]==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* alpha = rho / dot_pq */
		lis_quad_div((LIS_QUAD *)alpha.hi,(LIS_QUAD *)rho.hi,(LIS_QUAD *)dot_pq.hi);
		
		/* x = x + alpha*p */
		lis_vector_axpyex_mmm(alpha,p,x);
		
		/* r = r - alpha*q */
		lis_quad_minus((LIS_QUAD *)alpha.hi);
		lis_vector_axpyex_mmm(alpha,q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol > nrm2 )
		{
			solver->retcode    = LIS_SUCCESS;
			solver->iter       = iter;
			solver->resid      = nrm2;
			solver->ptime      = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
		rho_old.hi[0] = rho.hi[0];
		rho_old.lo[0] = rho.lo[0];

		if ( maxiter_noimp )
		{
			if ( min_nrm2 > nrm2 )
			{
				min_nrm2 = nrm2;
				noimp_count = 0;
			}
			else if ( ++noimp_count > maxiter_noimp )
			{
				solver->retcode = LIS_MAXITER;
				solver->iter = iter;
				solver->resid = nrm2;
				solver->ptime = ptime;
				LIS_DEBUG_FUNC_OUT;
				return LIS_MAXITER;
			}
		}
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter;
	solver->resid     = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;

callback_failure:
	/* The failing USER matvec or preconditioner did not complete this
	 * iteration; report the previous relative residual and do not use
	 * the partially written output vector. */
	solver->retcode = err;
	solver->iter    = iter-1;
	if( iter==1 )
		lis_solver_get_residual[conv](r,solver,&nrm2);
	solver->resid   = nrm2;
	solver->ptime   = ptime;
	LIS_DEBUG_FUNC_OUT;
	return err;
}

#undef __FUNC__
#define __FUNC__ "lis_cg_switch"
LIS_INT lis_cg_switch(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR x;
	LIS_VECTOR r,z,p,q;
	LIS_QUAD_PTR alpha, beta, rho, rho_old;
	LIS_QUAD_PTR dot_pq;
	LIS_REAL bnrm2, nrm2, tol, tol2;
	LIS_INT iter,maxiter,output,conv;
	LIS_INT iter2,maxiter2;
	double time,ptime;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	x       = solver->x;
	maxiter  = solver->options[LIS_OPTIONS_MAXITER];
	maxiter2 = solver->options[LIS_OPTIONS_SWITCH_MAXITER];
	output   = solver->options[LIS_OPTIONS_OUTPUT];
	conv     = solver->options[LIS_OPTIONS_CONV_COND];
	tol      = solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
	tol2     = solver->params[LIS_PARAMS_SWITCH_RESID-LIS_OPTIONS_LEN];
	ptime    = 0.0;

	LIS_QUAD_SCALAR_MALLOC(alpha,0,1);
	LIS_QUAD_SCALAR_MALLOC(beta,1,1);
	LIS_QUAD_SCALAR_MALLOC(rho,2,1);
	LIS_QUAD_SCALAR_MALLOC(rho_old,3,1);
	LIS_QUAD_SCALAR_MALLOC(dot_pq,4,1);
	
	z       = solver->work[0];
	q       = solver->work[1];
	r       = solver->work[2];
	p       = solver->work[3];
	rho_old.hi[0] = 1.0;
	rho_old.lo[0] = 0.0;
	beta.hi[0] = 0.0;
	beta.lo[0] = 0.0;

	if( lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2) )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol2     = solver->tol_switch;

	lis_vector_set_allex_nm(0.0,p);
	r->precision = LIS_PRECISION_DEFAULT;
	p->precision = LIS_PRECISION_DEFAULT;
	
	for( iter=1; iter<=maxiter2; iter++ )
	{
		/* z = M^-1 * r */
		time = lis_wtime();
		lis_psolve(solver,r,z);
		ptime += lis_wtime() - time;

		/* rho = <r,z> */
		lis_vector_dot(r,z,&rho.hi[0]);

		/* beta = rho / rho_old */
		beta.hi[0] = rho.hi[0] / rho_old.hi[0];

		/* p = z + beta*p       */
		lis_vector_xpay(z,beta.hi[0],p);
		
		/* q = Ap */
		lis_matvec(A,p,q);
		
		/* dot_pq = <p,q> */
		lis_vector_dot(p,q,&dot_pq.hi[0]);

		/* breakdown check */
		if( dot_pq.hi[0]==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter;
			solver->iter2     = iter;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* alpha = rho / dot_pq */
		alpha.hi[0] = rho.hi[0] / dot_pq.hi[0];
		
		/* x = x + alpha*p */
		lis_vector_axpy(alpha.hi[0],p,x);
		
		/* r = r - alpha*q */
		lis_vector_axpy(-alpha.hi[0],q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol2 >= nrm2 )
		{
			solver->iter       = iter;
			solver->iter2      = iter;
			solver->ptime      = ptime;
			break;
		}
		rho_old.hi[0] = rho.hi[0];
	}

	r->precision = LIS_PRECISION_QUAD;
	p->precision = LIS_PRECISION_QUAD;
	
	solver->options[LIS_OPTIONS_INITGUESS_ZEROS] = LIS_FALSE;
	lis_vector_copyex_mn(x,solver->xx);
	rho_old.hi[0] = 1.0;
	beta.hi[0] = 0.0;
	lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2);
	tol     = solver->tol;

	lis_vector_set_allex_nm(0.0,p);
	
	for( iter2=iter+1; iter2<=maxiter; iter2++ )
	{
		/* z = M^-1 * r */
		time = lis_wtime();
		lis_psolve(solver,r,z);
		ptime += lis_wtime() - time;

		/* rho = <r,z> */
		lis_vector_dotex_mmm(r,z,&rho);

		/* beta = rho / rho_old */
		lis_quad_div((LIS_QUAD *)beta.hi,(LIS_QUAD *)rho.hi,(LIS_QUAD *)rho_old.hi);

		/* p = z + beta*p       */
		lis_vector_xpayex_mmm(z,beta,p);

		/* q = Ap */
		lis_matvec(A,p,q);
		
		/* dot_pq = <p,q> */
		lis_vector_dotex_mmm(p,q,&dot_pq);

		/* breakdown check */
		if( dot_pq.hi[0]==0.0 && dot_pq.lo[0]==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter2;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* alpha = rho / dot_pq */
		lis_quad_div((LIS_QUAD *)alpha.hi,(LIS_QUAD *)rho.hi,(LIS_QUAD *)dot_pq.hi);
		
		/* x = x + alpha*p */
		lis_vector_axpyex_mmm(alpha,p,x);
		
		/* r = r - alpha*q */
		lis_quad_minus((LIS_QUAD *)alpha.hi);
		lis_vector_axpyex_mmm(alpha,q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter2] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol > nrm2 )
		{
			solver->retcode    = LIS_SUCCESS;
			solver->iter       = iter2;
			solver->resid      = nrm2;
			solver->ptime      = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
		rho_old.hi[0] = rho.hi[0];
		rho_old.lo[0] = rho.lo[0];
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter2;
	solver->resid     = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;
}
#endif

/***************************************
 * Preconditioned Conjugate Orthogonal *
 * Conjugate Gradient                  *
 ***************************************
 r(0)    = b - Ax(0)
 rho(-1) = 1
 p(0)    = (0,...,0)^T
 ***************************************
 for k=1,2,...
   z(k-1)    = M^-1 * r(k-1)
   rho(k-1)  = <r(k-1)^H,z(k-1)>
   beta      = rho(k-1) / rho(k-2)
   p(k)      = z(k-1) + beta*p(k-1)
   q(k)      = A * p(k)
   dot_pq    = <p(k)^H,q(k)>
   alpha     = rho(k-1) / dot_pq
   x(k)      = x(k-1) + alpha*p(k)
   r(k)      = r(k-1) - alpha*q(k)
 ***************************************/

#define NWORK 4
#undef __FUNC__
#define __FUNC__ "lis_cocg_check_params"
LIS_INT lis_cocg_check_params(LIS_SOLVER solver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cocg_malloc_work"
LIS_INT lis_cocg_malloc_work(LIS_SOLVER solver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;
	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_cocg_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(solver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,solver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	solver->worklen = worklen;
	solver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cocg"
LIS_INT lis_cocg(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR x;
	LIS_VECTOR r,z,p,q;
	LIS_SCALAR alpha, beta, rho, rho_old;
	LIS_SCALAR dot_pq;
	LIS_REAL bnrm2, nrm2, tol, min_nrm2;
	LIS_INT err,iter,maxiter,output,conv,maxiter_noimp,noimp_count;
	double time,ptime;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	x       = solver->x;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	conv    = solver->options[LIS_OPTIONS_CONV_COND];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	ptime   = 0.0;
	iter    = 0;


	z       = solver->work[0];
	q       = solver->work[1];
	r       = solver->work[2];
	p       = solver->work[3];
	rho_old = (LIS_SCALAR)1.0;
	beta    = (LIS_SCALAR)0.0;


	if( lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2) )
	{
		if(solver->retcode!=LIS_SUCCESS)
		{
			solver->resid = NAN;
			LIS_DEBUG_FUNC_OUT;
			return solver->retcode;
		}
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol     = solver->tol;
	/* The initial helper already normalized the nonzero residual. */
	if(conv==LIS_CONV_COND_NRM2_R && isfinite(bnrm2) && bnrm2>0.0) nrm2 = 1.0;
	else lis_solver_get_residual[conv](r,solver,&nrm2);

	lis_vector_set_all(0.0,p);
	
	for( iter=1; iter<=maxiter; iter++ )
	{
		/* z = M^-1 * r */
		time = lis_wtime();
		err = lis_psolve(solver,r,z);
		ptime += lis_wtime() - time;
		if(err) goto callback_failure;

		/* rho = <r,z> */
		lis_vector_nhdot(r,z,&rho);

		/* beta = rho / rho_old */
		beta = rho / rho_old;

		/* p = z + beta*p       */
		lis_vector_xpay(z,beta,p);
		
		/* q = Ap */
		err = lis_matvec(A,p,q);
		if(err) goto callback_failure;
		
		/* dot_pq = <p,q> */
		lis_vector_nhdot(p,q,&dot_pq);

		/* breakdown check */
		if( dot_pq==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* alpha = rho / dot_pq */
		alpha = rho / dot_pq;
		
		/* x = x + alpha*p */
		lis_vector_axpy(alpha,p,x);
		
		/* r = r - alpha*q */
		lis_vector_axpy(-alpha,q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol >= nrm2 )
		{
			solver->retcode    = LIS_SUCCESS;
			solver->iter       = iter;
			solver->resid      = nrm2;
			solver->ptime      = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
		rho_old = rho;

		if ( maxiter_noimp )
		{
			if ( min_nrm2 > nrm2 )
			{
				min_nrm2 = nrm2;
				noimp_count = 0;
			}
			else if ( ++noimp_count > maxiter_noimp )
			{
				solver->retcode = LIS_MAXITER;
				solver->iter = iter;
				solver->resid = nrm2;
				solver->ptime = ptime;
				LIS_DEBUG_FUNC_OUT;
				return LIS_MAXITER;
			}
		}
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter;
	solver->resid     = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;

callback_failure:
	solver->retcode = err;
	solver->iter = iter;
	solver->ptime = ptime;
	solver->resid = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return err;
}

/***************************************
 * Preconditioned Conjugate Residual   *
 ***************************************
 r(0)    = b - Ax(0)
 p(0)    = M^-1 * r(0)
 q(0)    = Ap(0)
 z(0)    = p(0)
 ***************************************
 for k=1,2,...
   qtld(k-1) = M^-1 * q(k-1)
   rho(k-1)  = <qtld(k-1),q(k-1)>
   dot_rq    = <r(k-1),qtld(k-1)>
   alpha     = dot_rq / rho(k-1)
   x(k)      = x(k-1) + alpha*p(k-1)
   r(k)      = r(k-1) - alpha*q(k-1)
   z(k)      = z(k-1) - alpha*qtld(k-1)
   az(k)     = A * z(k)
   dot_zq    = <az(k),qtld(k-1)>
   beta      =  -dot_zq / rho(k-1)
   p(k)      = z(k)  + beta*p(k-1)
   q(k)      = az(k) + beta*q(k-1)
 ***************************************/
#undef NWORK
#define NWORK 6
#undef __FUNC__
#define __FUNC__ "lis_cr_check_params"
LIS_INT lis_cr_check_params(LIS_SOLVER solver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cr_malloc_work"
LIS_INT lis_cr_malloc_work(LIS_SOLVER solver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;
	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_cr_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(solver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,solver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	solver->worklen = worklen;
	solver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cr"
LIS_INT lis_cr(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR x;
	LIS_VECTOR r,z,p,q, qtld, az;
	LIS_SCALAR alpha, beta, rho;
	LIS_SCALAR dot_rq, dot_zq;
	LIS_REAL bnrm2, nrm2, tol, min_nrm2;
	LIS_INT err,iter,maxiter,output,conv,maxiter_noimp,noimp_count;
	double time,ptime;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	x       = solver->x;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	conv    = solver->options[LIS_OPTIONS_CONV_COND];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	ptime   = 0.0;
	iter    = 0;


	z       = solver->work[0];
	q       = solver->work[1];
	r       = solver->work[2];
	p       = solver->work[3];
	qtld    = solver->work[4];
	az      = solver->work[5];


	if( lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2) )
	{
		if(solver->retcode!=LIS_SUCCESS)
		{
			solver->resid = NAN;
			LIS_DEBUG_FUNC_OUT;
			return solver->retcode;
		}
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol     = solver->tol;
	/* The initial helper already normalized the nonzero residual. */
	if(conv==LIS_CONV_COND_NRM2_R && isfinite(bnrm2) && bnrm2>0.0) nrm2 = 1.0;
	else lis_solver_get_residual[conv](r,solver,&nrm2);

	time = lis_wtime();
	err = lis_psolve(solver,r,p);
	ptime += lis_wtime() - time;
	if(err) goto callback_failure;
	err = lis_matvec(A,p,q);
	if(err) goto callback_failure;
	lis_vector_copy(p,z);

	for( iter=1; iter<=maxiter; iter++ )
	{
		/* qtld = M^-1 * q */
		time = lis_wtime();
		err = lis_psolve(solver,q,qtld);
		ptime += lis_wtime() - time;
		if(err) goto callback_failure;

		/* rho = <qtld,q> */
		lis_vector_dot(qtld,q,&rho);

		/* breakdown check */
		if( rho==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* dot_rq = <r,qtld> */
		lis_vector_dot(r,qtld,&dot_rq);

		/* alpha = dot_rq / rho */
		alpha = dot_rq / rho;
		
		/* x = x + alpha*p */
		lis_vector_axpy(alpha,p,x);
		
		/* r = r - alpha*q */
		lis_vector_axpy(-alpha,q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol >= nrm2 )
		{
			solver->retcode    = LIS_SUCCESS;
			solver->iter       = iter;
			solver->resid      = nrm2;
			solver->ptime      = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}

		if ( maxiter_noimp )
		{
			if ( min_nrm2 > nrm2 )
			{
				min_nrm2 = nrm2;
				noimp_count = 0;
			}
			else if ( ++noimp_count > maxiter_noimp )
			{
				solver->retcode = LIS_MAXITER;
				solver->iter = iter;
				solver->resid = nrm2;
				solver->ptime = ptime;
				LIS_DEBUG_FUNC_OUT;
				return LIS_MAXITER;
			}
		}

		/* z = z - alpha*qtld       */
		lis_vector_axpy(-alpha,qtld,z);

		/* az = Az */
		err = lis_matvec(A,z,az);
		if(err) goto callback_failure;

		/* dot_zq = <az,qtld> */
		lis_vector_dot(az,qtld,&dot_zq);

		/* beta = -dot_zq / rho */
		beta = -dot_zq / rho;

		/* p = z + beta*p       */
		lis_vector_xpay(z,beta,p);
		
		/* q = az + beta*q      */
		lis_vector_xpay(az,beta,q);
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter;
	solver->resid     = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;

callback_failure:
	solver->retcode = err;
	solver->iter = iter;
	solver->ptime = ptime;
	solver->resid = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return err;
}

#ifdef USE_QUAD_PRECISION
#undef __FUNC__
#define __FUNC__ "lis_cr_quad"
LIS_INT lis_cr_quad(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR x;
	LIS_VECTOR r,z,p,q, qtld, az;
	LIS_QUAD_PTR alpha, beta, rho;
	LIS_QUAD_PTR dot_rq, dot_zq;
	LIS_REAL bnrm2, nrm2, tol, min_nrm2;
	LIS_INT iter,maxiter,output,conv,maxiter_noimp,noimp_count;
	double time,ptime;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	x       = solver->x;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	conv    = solver->options[LIS_OPTIONS_CONV_COND];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	ptime   = 0.0;

	LIS_QUAD_SCALAR_MALLOC(alpha,0,1);
	LIS_QUAD_SCALAR_MALLOC(beta,1,1);
	LIS_QUAD_SCALAR_MALLOC(rho,2,1);
	LIS_QUAD_SCALAR_MALLOC(dot_rq,3,1);
	LIS_QUAD_SCALAR_MALLOC(dot_zq,4,1);

	z       = solver->work[0];
	q       = solver->work[1];
	r       = solver->work[2];
	p       = solver->work[3];
	qtld    = solver->work[4];
	az      = solver->work[5];


	if( lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2) )
	{
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol     = solver->tol;

	time = lis_wtime();
	lis_psolve(solver,r,p);
	ptime += lis_wtime() - time;
	lis_matvec(A,p,q);
	lis_vector_copyex_mm(p,z);

	for( iter=1; iter<=maxiter; iter++ )
	{
		/* qtld = M^-1 * q */
		time = lis_wtime();
		lis_psolve(solver,q,qtld);
		ptime += lis_wtime() - time;

		/* rho = <qtld,q> */
		lis_vector_dotex_mmm(qtld,q,&rho);

		/* breakdown check */
		if( rho.hi[0]==0.0 && rho.lo[0]==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* dot_rq = <r,qtld> */
		lis_vector_dotex_mmm(r,qtld,&dot_rq);

		/* alpha = dot_rq / rho */
		lis_quad_div((LIS_QUAD *)alpha.hi,(LIS_QUAD *)dot_rq.hi,(LIS_QUAD *)rho.hi);
		
		/* x = x + alpha*p */
		lis_vector_axpyex_mmm(alpha,p,x);
		
		/* r = r - alpha*q */
		lis_quad_minus((LIS_QUAD *)alpha.hi);
		lis_vector_axpyex_mmm(alpha,q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol >= nrm2 )
		{
			solver->retcode    = LIS_SUCCESS;
			solver->iter       = iter;
			solver->resid      = nrm2;
			solver->ptime      = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}

		if ( maxiter_noimp )
		{
			if ( min_nrm2 > nrm2 )
			{
				min_nrm2 = nrm2;
				noimp_count = 0;
			}
			else if ( ++noimp_count > maxiter_noimp )
			{
				solver->retcode = LIS_MAXITER;
				solver->iter = iter;
				solver->resid = nrm2;
				solver->ptime = ptime;
				LIS_DEBUG_FUNC_OUT;
				return LIS_MAXITER;
			}
		}

		/* z = z - alpha*qtld       */
		lis_vector_axpyex_mmm(alpha,qtld,z);

		/* az = Az */
		lis_matvec(A,z,az);

		/* dot_zq = <az,qtld> */
		lis_vector_dotex_mmm(az,qtld,&dot_zq);

		/* beta = -dot_zq / rho */
		lis_quad_div((LIS_QUAD *)beta.hi,(LIS_QUAD *)dot_zq.hi,(LIS_QUAD *)rho.hi);
		lis_quad_minus((LIS_QUAD *)beta.hi);

		/* p = z + beta*p       */
		lis_vector_xpayex_mmm(z,beta,p);
		
		/* q = az + beta*q      */
		lis_vector_xpayex_mmm(az,beta,q);
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter;
	solver->resid     = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;
}
#endif

/***************************************
 * Preconditioned Conjugate Orthogonal *
 * Conjugate Residual                  *
 ***************************************
 r(0)    = b - Ax(0)
 p(0)    = M^-1 * r(0)
 q(0)    = Ap(0)
 z(0)    = p(0)
 ***************************************
 for k=1,2,...
   qtld(k-1) = M^-1 * q(k-1)
   rho(k-1)  = <qtld(k-1)^H,q(k-1)>
   dot_rq    = <r(k-1)^H,qtld(k-1)>
   alpha     = dot_rq / rho(k-1)
   x(k)      = x(k-1) + alpha*p(k-1)
   r(k)      = r(k-1) - alpha*q(k-1)
   z(k)      = z(k-1) - alpha*qtld(k-1)
   az(k)     = A * z(k)
   dot_zq    = <az(k)^H,qtld(k-1)>
   beta      =  -dot_zq / rho(k-1)
   p(k)      = z(k)  + beta*p(k-1)
   q(k)      = az(k) + beta*q(k-1)
 ***************************************/
#undef NWORK
#define NWORK 6
#undef __FUNC__
#define __FUNC__ "lis_cocr_check_params"
LIS_INT lis_cocr_check_params(LIS_SOLVER solver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cocr_malloc_work"
LIS_INT lis_cocr_malloc_work(LIS_SOLVER solver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;
	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_cr_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(solver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,solver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	solver->worklen = worklen;
	solver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_cocr"
LIS_INT lis_cocr(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR x;
	LIS_VECTOR r,z,p,q, qtld, az;
	LIS_SCALAR alpha, beta, rho;
	LIS_SCALAR dot_rq, dot_zq;
	LIS_REAL bnrm2, nrm2, tol, min_nrm2;
	LIS_INT err,iter,maxiter,output,conv,maxiter_noimp,noimp_count;
	double time,ptime;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	x       = solver->x;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	conv    = solver->options[LIS_OPTIONS_CONV_COND];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	ptime   = 0.0;
	iter    = 0;


	z       = solver->work[0];
	q       = solver->work[1];
	r       = solver->work[2];
	p       = solver->work[3];
	qtld    = solver->work[4];
	az      = solver->work[5];


	if( lis_solver_get_initial_residual(solver,NULL,NULL,r,&bnrm2) )
	{
		if(solver->retcode!=LIS_SUCCESS)
		{
			solver->resid = NAN;
			LIS_DEBUG_FUNC_OUT;
			return solver->retcode;
		}
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol     = solver->tol;
	/* The initial helper already normalized the nonzero residual. */
	if(conv==LIS_CONV_COND_NRM2_R && isfinite(bnrm2) && bnrm2>0.0) nrm2 = 1.0;
	else lis_solver_get_residual[conv](r,solver,&nrm2);

	time = lis_wtime();
	err = lis_psolve(solver,r,p);
	ptime += lis_wtime() - time;
	if(err) goto callback_failure;
	err = lis_matvec(A,p,q);
	if(err) goto callback_failure;
	lis_vector_copy(p,z);

	for( iter=1; iter<=maxiter; iter++ )
	{
		/* qtld = M^-1 * q */
		time = lis_wtime();
		err = lis_psolve(solver,q,qtld);
		ptime += lis_wtime() - time;
		if(err) goto callback_failure;

		/* rho = <qtld,q> */
		lis_vector_nhdot(qtld,q,&rho);

		/* breakdown check */
		if( rho==0.0 )
		{
			solver->retcode   = LIS_BREAKDOWN;
			solver->iter      = iter;
			solver->resid     = nrm2;
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}
		
		/* dot_rq = <r,qtld> */
		lis_vector_nhdot(r,qtld,&dot_rq);

		/* alpha = dot_rq / rho */
		alpha = dot_rq / rho;
		
		/* x = x + alpha*p */
		lis_vector_axpy(alpha,p,x);
		
		/* r = r - alpha*q */
		lis_vector_axpy(-alpha,q,r);

		/* convergence check */
		lis_solver_get_residual[conv](r,solver,&nrm2);
		if( output )
		{
			if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
			if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
		}
		
		if( tol >= nrm2 )
		{
			solver->retcode    = LIS_SUCCESS;
			solver->iter       = iter;
			solver->resid      = nrm2;
			solver->ptime      = ptime;
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}

		if ( maxiter_noimp )
		{
			if ( min_nrm2 > nrm2 )
			{
				min_nrm2 = nrm2;
				noimp_count = 0;
			}
			else if ( ++noimp_count > maxiter_noimp )
			{
				solver->retcode = LIS_MAXITER;
				solver->iter = iter;
				solver->resid = nrm2;
				solver->ptime = ptime;
				LIS_DEBUG_FUNC_OUT;
				return LIS_MAXITER;
			}
		}

		/* z = z - alpha*qtld       */
		lis_vector_axpy(-alpha,qtld,z);

		/* az = Az */
		err = lis_matvec(A,z,az);
		if(err) goto callback_failure;

		/* dot_zq = <az,qtld> */
		lis_vector_nhdot(az,qtld,&dot_zq);

		/* beta = -dot_zq / rho */
		beta = -dot_zq / rho;

		/* p = z + beta*p       */
		lis_vector_xpay(z,beta,p);
		
		/* q = az + beta*q      */
		lis_vector_xpay(az,beta,q);
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter;
	solver->resid     = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;

callback_failure:
	solver->retcode = err;
	solver->iter = iter;
	solver->ptime = ptime;
	solver->resid = nrm2;
	LIS_DEBUG_FUNC_OUT;
	return err;
}



/* Native bounded-width block CG and fixed positive diagonal PCG. No changes to the
 * scalar solver dispatch or to the persistent LIS_SOLVER lifecycle. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#define BCG_WIDTH LIS_BLOCK_CG_MAX_RHS

/* Scaled sum of squares: do not certify a nonzero tiny residual as zero. */
static LIS_INT lis_bcg_norm2(LIS_VECTOR v,LIS_REAL *norm)
{
    LIS_INT i;
    double scale=0.0,ssq=1.0,a,q;
    for(i=0;i<v->n;i++)
    {
        a=fabs(v->value[i]);
        if(!isfinite(a))return LIS_BREAKDOWN;
        if(a==0)continue;
        if(a>scale){q=scale/a;ssq=1.0+ssq*q*q;scale=a;}
        else{q=a/scale;ssq+=q*q;}
    }
    *norm=scale*sqrt(ssq);
    return isfinite((double)*norm)?LIS_SUCCESS:LIS_BREAKDOWN;
}


/* Solve H C = G by Cholesky. A relative pivot threshold detects
 * numerical rank loss without an absolute scale assumption.
 * Inputs are small row-major k-by-k matrices. */
static LIS_INT lis_bcg_small_solve(LIS_INT k,const LIS_SCALAR *h,
                                   const LIS_SCALAR *g,LIS_SCALAR *c)
{
    LIS_SCALAR l[BCG_WIDTH*BCG_WIDTH];
    LIS_INT i,j,p,q;
    double scale=0.0,d,tol;
    for(i=0;i<k*k;i++)
    {
        if(!isfinite((double)h[i]) || !isfinite((double)g[i]))
            return LIS_BREAKDOWN;
        if(fabs(h[i])>scale)scale=fabs(h[i]);
    }
    if(!(scale>0))return LIS_BREAKDOWN;
    tol=64.0*DBL_EPSILON*k;
    for(i=0;i<k;i++)
        for(j=0;j<=i;j++)
        {
            if(fabs(h[i*k+j]/scale-h[j*k+i]/scale)>tol)
                return LIS_BREAKDOWN;
            d=0.5*h[i*k+j]+0.5*h[j*k+i];
            for(p=0;p<j;p++)d-=l[i*k+p]*l[j*k+p];
            if(i==j)
            {
                if(!isfinite(d) || !(d/scale>tol))return LIS_BREAKDOWN;
                l[i*k+j]=sqrt(d);
            }
            else
            {
                l[i*k+j]=d/l[j*k+j];
                if(!isfinite((double)l[i*k+j]))return LIS_BREAKDOWN;
            }
        }
    for(q=0;q<k;q++)
    {
        for(i=0;i<k;i++)
        {
            d=g[i*k+q];
            for(j=0;j<i;j++)d-=l[i*k+j]*c[j*k+q];
            c[i*k+q]=d/l[i*k+i];
            if(!isfinite((double)c[i*k+q]))return LIS_BREAKDOWN;
        }
        for(i=k;i-->0;)
        {
            d=c[i*k+q];
            for(j=i+1;j<k;j++)d-=l[j*k+i]*c[j*k+q];
            c[i*k+q]=d/l[i*k+i];
            if(!isfinite((double)c[i*k+q]))return LIS_BREAKDOWN;
        }
    }
    return LIS_SUCCESS;
}

static LIS_INT lis_bcg_gram(LIS_INT k,LIS_VECTOR u[],LIS_VECTOR v[],
                            LIS_SCALAR *g)
{
    LIS_INT i,j,err;
    for(i=0;i<k;i++)
        for(j=0;j<k;j++)
        {
            err=lis_vector_dot(u[i],v[j],&g[i*k+j]);
            if(err)return err;
            if(!isfinite((double)g[i*k+j]))return LIS_BREAKDOWN;
        }
    return LIS_SUCCESS;
}

/* Weighted residual Gram is mathematically symmetric. Preserve the
 * existing asymmetry rejection before averaging rounding differences,
 * so the same symmetric matrix is used on both sides of small solves. */
static LIS_INT lis_bcg_symmetrize(LIS_INT k,LIS_SCALAR *g)
{
    LIS_INT i,j;
    double scale=0.0,tol=64.0*DBL_EPSILON*k;
    for(i=0;i<k*k;i++)if(fabs(g[i])>scale)scale=fabs(g[i]);
    if(!(scale>0))return LIS_BREAKDOWN;
    for(i=0;i<k;i++)for(j=0;j<i;j++)
    {
        if(fabs(g[i*k+j]/scale-g[j*k+i]/scale)>tol)return LIS_BREAKDOWN;
        g[i*k+j]=g[j*k+i]=0.5*g[i*k+j]+0.5*g[j*k+i];
    }
    return LIS_SUCCESS;
}

/* Recompute physical residuals. For a zero RHS use absolute residual. */
static LIS_INT lis_bcg_residual(void *block_workspace,LIS_MATRIX a,LIS_INT k,LIS_VECTOR b[],
    LIS_VECTOR x[],LIS_VECTOR r[],const LIS_REAL *bn,LIS_REAL *rel)
{
    LIS_INT j,err;
    LIS_REAL norm;
    err=LIS_BLOCK_WORK_PRODUCT(block_workspace,a,k,x,r,1);if(err)return err;
    for(j=0;j<k;j++)
    {
        err=lis_vector_scale(-1.0,r[j]);if(err)return err;
        err=lis_vector_axpy(1.0,b[j],r[j]);if(err)return err;
        err=lis_bcg_norm2(r[j],&norm);if(err)return err;
        rel[j]=bn[j]>0?norm/bn[j]:norm;
        if(!isfinite((double)rel[j]))return LIS_BREAKDOWN;
    }
    return LIS_SUCCESS;
}

/* One block segment. Stop when any column converges recursively or
 * the Gram solve loses rank. The caller recomputes the true residual
 * before deciding whether scalar recovery is necessary.
 * The same recurrence is reused at width one for scalar recovery. */
static LIS_INT lis_bcg_segment(void *block_workspace,LIS_MATRIX a,LIS_INT k,LIS_VECTOR x[],
    LIS_VECTOR r[],LIS_VECTOR p[],LIS_VECTOR ap[],LIS_VECTOR invdiag,const LIS_REAL *bn,
    LIS_INT budget,LIS_REAL tol,LIS_INT *steps)
{
    LIS_SCALAR g[BCG_WIDTH*BCG_WIDTH],next[BCG_WIDTH*BCG_WIDTH];
    LIS_SCALAR h[BCG_WIDTH*BCG_WIDTH],c[BCG_WIDTH*BCG_WIDTH];
    LIS_INT i,j,err;
    LIS_REAL norm,rel;
    *steps=0;
    for(j=0;j<k;j++)
    {
        err=lis_bcg_norm2(r[j],&norm);if(err)return err;
        rel=bn[j]>0?norm/bn[j]:norm;
        if(!isfinite((double)rel))return LIS_BREAKDOWN;
        if(rel<=tol)return LIS_SUCCESS;
        err=invdiag?lis_vector_pmul(invdiag,r[j],p[j]):lis_vector_copy(r[j],p[j]);
        if(err)return err;
    }
    if(!budget)return LIS_MAXITER;
    err=lis_bcg_gram(k,r,p,g);if(err)return err;
    if(invdiag){err=lis_bcg_symmetrize(k,g);if(err)return err;}
    /* Check rank of the initial residual before a block update. */
    err=lis_bcg_small_solve(k,g,g,c);if(err)return err;
    while(*steps<budget)
    {
        err=LIS_BLOCK_WORK_PRODUCT(block_workspace,a,k,p,ap,0);if(err)return err;
        err=lis_bcg_gram(k,p,ap,h);if(err)return err;
        err=lis_bcg_small_solve(k,h,g,c);if(err)return err;
        /* X <- X+P Alpha; R <- R-AP Alpha. Columns are distinct. */
        for(j=0;j<k;j++)
            for(i=0;i<k;i++)
            {
                err=lis_vector_axpy(c[i*k+j],p[i],x[j]);if(err)return err;
                err=lis_vector_axpy(-c[i*k+j],ap[i],r[j]);if(err)return err;
            }
        (*steps)++;
        for(j=0;j<k;j++)
        {
            err=lis_bcg_norm2(r[j],&norm);if(err)return err;
            rel=bn[j]>0?norm/bn[j]:norm;
            if(!isfinite((double)rel))return LIS_BREAKDOWN;
            if(rel<=tol)return LIS_SUCCESS;
        }
        if(*steps==budget)break;
        /* Z_new=M^-1 R_new. AP is no longer needed, so reuse its
         * storage for Z and then P_new without extra block vectors. */
        for(j=0;j<k;j++)
        {
            err=invdiag?lis_vector_pmul(invdiag,r[j],ap[j]):lis_vector_copy(r[j],ap[j]);
            if(err)return err;
        }
        err=lis_bcg_gram(k,r,ap,next);if(err)return err;
        if(invdiag){err=lis_bcg_symmetrize(k,next);if(err)return err;}
        /* P_new=Z_new+P (G_old^-1 G_new). */
        err=lis_bcg_small_solve(k,g,next,c);if(err)return err;
        for(j=0;j<k;j++)
        {
            for(i=0;i<k;i++)
            {
                err=lis_vector_axpy(c[i*k+j],p[i],ap[j]);if(err)return err;
            }
        }
        for(j=0;j<k;j++)
        {
            err=lis_vector_copy(ap[j],p[j]);if(err)return err;
        }
        memcpy(g,next,(size_t)k*k*sizeof(*g));
        /* Do not advance with a numerically rank deficient residual. */
        err=lis_bcg_small_solve(k,g,g,c);if(err)return err;
    }
    return LIS_MAXITER;
}

static LIS_INT lis_bcg_vector_ok(LIS_MATRIX a,LIS_VECTOR v)
{
    return v && v->label==LIS_LABEL_VECTOR && v->value &&
        v->precision==LIS_PRECISION_DEFAULT && !v->is_scaled &&
        v->n==a->n && v->gn==a->gn && v->np==a->np &&
        v->is==a->is && v->ie==a->ie && v->nprocs==1 &&
        v->comm==a->comm;
}

static LIS_INT lis_bcg_overlap(LIS_VECTOR a,LIS_VECTOR b,size_t bytes)
{
    uintptr_t x=(uintptr_t)a->value,y=(uintptr_t)b->value;
    return (x>=y ? x-y : y-x)<bytes;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_solve_block_cg_impl"
static LIS_INT lis_solve_block_cg_impl(LIS_MATRIX a,LIS_INT k,LIS_VECTOR b[],
    LIS_VECTOR x[],LIS_VECTOR invdiag,LIS_INT maxiter,LIS_REAL tol,LIS_INT *block_steps,
    LIS_INT scalar_steps[],LIS_REAL relative_residual[])
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)a;(void)k;(void)b;(void)x;(void)invdiag;(void)maxiter;(void)tol;
    (void)block_steps;(void)scalar_steps;(void)relative_residual;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"block CG/PCG requires a non-MPI real build\n");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR r[BCG_WIDTH]={0},p[BCG_WIDTH]={0},ap[BCG_WIDTH]={0};
    LIS_REAL bn[BCG_WIDTH];
    void *block_workspace=NULL;
    LIS_INT i,j,err,steps,done,remaining,ret=LIS_SUCCESS;
    size_t bytes;
    if(!a || !b || !x || !block_steps || !scalar_steps ||
       !relative_residual || k<1 || k>BCG_WIDTH || maxiter<0 ||
       !isfinite((double)tol) || !(tol>0))
        return LIS_ERR_ILL_ARG;
    if(sizeof(LIS_SCALAR)!=8 || a->nprocs!=1 ||
       a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"block CG/PCG requires unscaled real-double serial CSR\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(a->label!=LIS_LABEL_MATRIX || a->status<=LIS_MATRIX_ASSEMBLING || a->n<=0 ||
       a->n!=a->gn || (size_t)a->n>SIZE_MAX/sizeof(LIS_SCALAR))
        return LIS_ERR_ILL_ARG;
    bytes=(size_t)a->n*sizeof(LIS_SCALAR);
    for(j=0;j<k;j++)
        if(!lis_bcg_vector_ok(a,b[j]) || !lis_bcg_vector_ok(a,x[j]))
            return LIS_ERR_ILL_ARG;
    for(j=0;j<k;j++)
        for(i=0;i<k;i++)
            if(lis_bcg_overlap(x[j],b[i],bytes) ||
               (i!=j && lis_bcg_overlap(x[j],x[i],bytes)))
                return LIS_ERR_ILL_ARG;
    if(invdiag)
    {
        if(!lis_bcg_vector_ok(a,invdiag))return LIS_ERR_ILL_ARG;
        for(j=0;j<k;j++)
            if(lis_bcg_overlap(x[j],invdiag,bytes))return LIS_ERR_ILL_ARG;
        for(i=0;i<a->n;i++)
            if(!isfinite((double)invdiag->value[i]) || !(invdiag->value[i]>0))
                return LIS_ERR_ILL_ARG;
    }
    block_workspace=LIS_BLOCK_WORK_BEGIN();
    *block_steps=0;
    for(j=0;j<k;j++)
    {
        scalar_steps[j]=0;
        relative_residual[j]=HUGE_VAL;
    }
    for(j=0;j<k;j++)
    {
        err=lis_bcg_norm2(b[j],&bn[j]);if(err)goto fail;
        if(!isfinite((double)bn[j])){err=LIS_BREAKDOWN;goto fail;}
        err=lis_vector_duplicate(a,&r[j]);if(err)goto fail;
        err=lis_vector_duplicate(a,&p[j]);if(err)goto fail;
        err=lis_vector_duplicate(a,&ap[j]);if(err)goto fail;
    }
    err=lis_bcg_residual(block_workspace,a,k,b,x,r,bn,relative_residual);if(err)goto fail;
    if(k>1 && maxiter>0)
    {
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
        if(lis_opencl_block_cg_trial(block_workspace,a,k,b,x,r,invdiag,bn,maxiter,tol,
           block_steps,lis_bcg_small_solve,lis_bcg_symmetrize))err=LIS_SUCCESS;
        else
#endif
        err=lis_bcg_segment(block_workspace,a,k,x,r,p,ap,invdiag,bn,maxiter,tol,block_steps);
        if(err!=LIS_SUCCESS && err!=LIS_MAXITER && err!=LIS_BREAKDOWN)goto fail;
        err=lis_bcg_residual(block_workspace,a,k,b,x,r,bn,relative_residual);if(err)goto fail;
    }
    /* Rank loss or partial convergence: finish each remaining column
     * independently, from its current physically certified residual.
     * Each RHS spends at most maxiter total completed Krylov steps. */
    for(j=0;j<k;j++)
    {
        done=0;
        while(relative_residual[j]>tol &&
              (remaining=maxiter-*block_steps-scalar_steps[j])>0)
        {
            err=lis_bcg_segment(block_workspace,a,1,x+j,r+j,p+j,ap+j,invdiag,bn+j,
                                remaining,tol,&steps);
            scalar_steps[j]+=steps;
            if(err!=LIS_SUCCESS && err!=LIS_MAXITER && err!=LIS_BREAKDOWN)goto fail;
            done=err;
            err=lis_bcg_residual(block_workspace,a,1,b+j,x+j,r+j,bn+j,relative_residual+j);
            if(err)goto fail;
            if(done==LIS_BREAKDOWN || !steps)break;
        }
        if(relative_residual[j]>tol)
        {
            if(done==LIS_BREAKDOWN)ret=LIS_BREAKDOWN;
            else if(ret==LIS_SUCCESS)ret=LIS_MAXITER;
        }
    }
    goto cleanup;
fail:
    ret=err;
cleanup:
    LIS_BLOCK_WORK_END(block_workspace);
    for(j=0;j<k;j++)
    {
        if(ap[j])lis_vector_destroy(ap[j]);
        if(p[j])lis_vector_destroy(p[j]);
        if(r[j])lis_vector_destroy(r[j]);
    }
    return ret;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_solve_block_cg"
LIS_INT lis_solve_block_cg(LIS_MATRIX a,LIS_INT k,LIS_VECTOR b[],
    LIS_VECTOR x[],LIS_INT maxiter,LIS_REAL tol,LIS_INT *block_steps,
    LIS_INT scalar_steps[],LIS_REAL relative_residual[])
{
    return lis_solve_block_cg_impl(a,k,b,x,NULL,maxiter,tol,block_steps,
                                  scalar_steps,relative_residual);
}

#undef __FUNC__
#define __FUNC__ "lis_solve_block_pcg_diag"
LIS_INT lis_solve_block_pcg_diag(LIS_MATRIX a,LIS_INT k,LIS_VECTOR b[],
    LIS_VECTOR x[],LIS_VECTOR invdiag,LIS_INT maxiter,LIS_REAL tol,
    LIS_INT *block_steps,LIS_INT scalar_steps[],LIS_REAL relative_residual[])
{
    if(!invdiag)return LIS_ERR_ILL_ARG;
    return lis_solve_block_cg_impl(a,k,b,x,invdiag,maxiter,tol,block_steps,
                                  scalar_steps,relative_residual);
}
