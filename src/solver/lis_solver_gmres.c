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
#include <float.h>
#include <stdint.h>
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

/* Internal block workspace adapter; all other builds keep the exact
 * original block API and allocate no accelerator workspace. */
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
extern void *lis_opencl_block_solve_begin(void);
extern void lis_opencl_block_solve_end(void *);
extern LIS_INT lis_opencl_block_solve_product(void *,LIS_MATRIX,LIS_INT,LIS_VECTOR [],LIS_VECTOR [],int);
#define LIS_BLOCK_FGMRES_RESIDENT 1
extern int lis_opencl_block_fgmres_trial(void *,LIS_MATRIX,int,LIS_VECTOR [],LIS_VECTOR [],
    LIS_VECTOR [],LIS_VECTOR,const double *,int,int,double,LIS_INT *,LIS_INT *,double *,
    LIS_INT (*)(LIS_INT,LIS_INT,LIS_INT,
      LIS_SCALAR [LIS_BLOCK_FGMRES_MAX_RHS+LIS_BLOCK_FGMRES_MAX_RESTART][LIS_BLOCK_FGMRES_MAX_RESTART],
      LIS_SCALAR [LIS_BLOCK_FGMRES_MAX_RHS+LIS_BLOCK_FGMRES_MAX_RESTART][LIS_BLOCK_FGMRES_MAX_RHS],
      LIS_SCALAR [LIS_BLOCK_FGMRES_MAX_RESTART][LIS_BLOCK_FGMRES_MAX_RHS],LIS_INT *,LIS_INT *));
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
#define LIS_OPENCL_GMRES_ENABLED
extern void lis_opencl_gmres_prepare(LIS_SOLVER);
extern int lis_opencl_try_gmres(LIS_SOLVER solver,LIS_VECTOR r,int flexible);
#endif

#define NWORK 4
/************************************************
 * lis_gmres_check_params
 * lis_gmres_malloc_work
 * lis_gmres
 ************************************************/
#undef __FUNC__
#define __FUNC__ "lis_gmres_check_params"
LIS_INT lis_gmres_check_params(LIS_SOLVER solver)
{
	LIS_INT restart;

	LIS_DEBUG_FUNC_IN;

	restart = solver->options[LIS_OPTIONS_RESTART];
	if( restart<0 )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_RESTART(=%D) is less than 0\n",restart);
		return LIS_ERR_ILL_ARG;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__

static int lis_lazy_workspace_trace(LIS_SOLVER solver)
{
    const char *v=solver->krylov_lazy>=0 ? NULL : getenv("LIS_EXPERIMENTAL_TRACE");
    return (solver->options[LIS_OPTIONS_OUTPUT]&LIS_PRINT_OUT) ||
        (v && !strcmp(v,"1"));
}
/* Opt-in lazy ordinary GMRES vectors (real FP64 CPU serial/MPI-disabled).
   Same arithmetic and restart as the eager native implementation. */
static int lis186_lazy_gmres(LIS_SOLVER solver)
{
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
    const char *opt;
    int enabled;
#ifdef LIS_OPENCL_GMRES_ENABLED
    if(solver->krylov_lazy<0)return 0; /* preserve historical host legacy behavior */
#endif
    opt=solver->krylov_lazy>=0 ? NULL : getenv("LIS186_LAZY_GMRES");
    enabled=solver->krylov_lazy>=0 ? solver->krylov_lazy : (opt && !strcmp(opt,"1"));
    return solver->precision==LIS_PRECISION_DOUBLE && solver->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_GMRES && enabled;
#else
    (void)solver;return 0;
#endif
}
#define __FUNC__ "lis_gmres_malloc_work"
LIS_INT lis_gmres_malloc_work(LIS_SOLVER solver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,restart,worklen,err;
    int lazy=lis186_lazy_gmres(solver);

	LIS_DEBUG_FUNC_IN;

	restart = solver->options[LIS_OPTIONS_RESTART];
	worklen = NWORK + (restart+1);
	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_gmres_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
    memset(work,0,(size_t)worklen*sizeof(*work));
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		for(i=1;i<worklen;i++)
		{
			if(lazy && i>3)continue;
			err = lis_vector_duplicate(solver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=1;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,solver->A,&work[i]);
			if( err ) break;
			memset(work[i]->value_lo,0,solver->A->np*sizeof(LIS_SCALAR));
		}
	}
	if( i<worklen )
	{
		for(j=1;j<i;j++) if(work[j])lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		err = lis_vector_create(solver->A->comm,&work[0]);
	}
	else
	{
		err = lis_vector_createex(LIS_PRECISION_QUAD,solver->A->comm,&work[0]);
	}
	if( err )
	{
		for(j=1;j<worklen;j++) if(work[j])lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	err = lis_vector_set_size(work[0],restart+1,0);
	if( err )
	{
		lis_vector_destroy(work[0]);
		for(j=1;j<worklen;j++) if(work[j])lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	solver->worklen = worklen;
	solver->work    = work;
    if(lazy && lis_lazy_workspace_trace(solver))fprintf(stderr,"LIS186_LAZY_BEGIN restart=%d slots=%d initial_full_vectors=3\n",(int)restart,(int)worklen);


	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_gmres"
LIS_INT lis_gmres(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR b,x;
	LIS_VECTOR r,s,z,*v;
	LIS_SCALAR *h;
	LIS_SCALAR aa,bb,rr,a2,b2;
	LIS_SCALAR t;

	LIS_REAL bnrm2,nrm2,tol,min_nrm2;
	LIS_INT err,iter,maxiter,n,output,maxiter_noimp,noimp_count;
	double time,ptime;

	LIS_REAL rnorm;
	LIS_INT i,j,k,m;
	LIS_INT ii,i1,iiv,i1v,iih,jj;
	LIS_INT h_dim;
	LIS_INT cs,sn;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	b       = solver->b;
	x       = solver->x;
	n       = A->n;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	m       = solver->options[LIS_OPTIONS_RESTART];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	h_dim   = m+1;
	ptime   = 0.0;
	iter    = 0;
	nrm2    = NAN;

	s       = solver->work[0];
	r       = solver->work[1];
	z       = solver->work[2];
	v       = &solver->work[3];

	h       = (LIS_SCALAR *)lis_malloc( sizeof(LIS_SCALAR)*(h_dim+1)*(h_dim+2),"lis_gmres::h" );
	if(h==NULL)
	{
		LIS_SETERR_MEM(sizeof(LIS_SCALAR)*(h_dim+1)*(h_dim+2));
		solver->retcode = LIS_ERR_OUT_OF_MEMORY;
		solver->iter = 0;
		solver->resid = NAN;
		solver->ptime = 0.0;
		LIS_DEBUG_FUNC_OUT;
		return LIS_ERR_OUT_OF_MEMORY;
	}
	cs      = (m+1)*h_dim;
	sn      = (m+2)*h_dim;

	/* Initial residual is computed once by the checked shared helper. */
#ifdef LIS_OPENCL_GMRES_ENABLED
	lis_opencl_gmres_prepare(solver);
#endif
	if( lis_solver_get_initial_residual(solver,NULL,NULL,v[0],&bnrm2) )
	{
		lis_free(h);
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

#ifdef LIS_OPENCL_GMRES_ENABLED
	if (lis_opencl_try_gmres(solver,v[0],0))
	{
		lis_free(h);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
#endif
	if(solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R &&
		isfinite(bnrm2) && bnrm2>0.0)
		nrm2 = 1.0;
	else
	{
		lis_vector_nrm2(v[0],&nrm2);
		nrm2 *= bnrm2;
	}


	iter=0;
	while( iter<maxiter )
	{
		/* first column of V */
		/* v = r / ||r||_2 */
		lis_vector_nrm2(v[0],&rnorm);
		lis_vector_scale(1.0/rnorm,v[0]);

		/* s = ||r||_2 e_1 */
		lis_vector_set_all(0,s);
		s->value[0] = rnorm;

		i = 0;
		do
		{
			iter++;
			i++;
			ii  = i-1;
			i1  = i;
			iiv = i-1;
			i1v = i;
			iih = (i-1)*h_dim;


			/* z = M^-1 * v */
			time = lis_wtime();
			err = lis_psolve(solver,v[iiv],z);
			ptime += lis_wtime()-time;
			if(err) goto callback_failure;

			/* w = A * z */
            if(!v[i1v]){
                err=lis_vector_duplicate(A,&v[i1v]);
                if(err)goto callback_failure;
                if(lis_lazy_workspace_trace(solver))fprintf(stderr,"LIS186_LAZY_ALLOC v=%d\n",(int)i1v);
            }
			err = lis_matvec(A,z,v[i1v]);
			if(err) goto callback_failure;

			for(k=0;k<i;k++)
			{
				/* h[k,i]   = <w,v[k]>          */
				/* w        = w - h[k,i] * v[k] */
				lis_vector_dot(v[i1v],v[k],&t);
				h[k+iih] = t;
				lis_vector_axpy(-t,v[k],v[i1v]);
			}
			/* h[i+1,i] = ||w||          */
			/* v[i+1]   = w / h[i+1,i]   */
			lis_vector_nrm2(v[i1v],(LIS_REAL *)&t);
			h[i1+iih] = t;
			/* Preserve a zero Arnoldi norm for lucky breakdown handling. */
			if( t!=0.0 && t==t )
			{
				lis_vector_scale(1.0/t,v[i1v]);
			}

			for(k=1;k<=ii;k++)
			{
				jj  =  k-1;
				t   =  h[jj+iih];
				aa  =  h[jj+cs]*t;
				aa +=  h[jj+sn]*h[k+iih];
				bb  = -h[jj+sn]*t;
				bb +=  h[jj+cs]*h[k+iih];
				h[jj+iih] = aa;
				h[k+iih] = bb;
			}
			aa = h[ii+iih];
			bb = h[i1+iih];
			a2 = aa*aa;
			b2 = bb*bb;
			rr = sqrt(a2+b2);
			/* Reject a degenerate GMRES Givens rotation. */
			if( rr==0.0 || rr!=rr )
			{
				nrm2 = fabs(s->value[ii])*bnrm2;
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}
			h[ii+cs] = aa/rr;
			h[ii+sn] = bb/rr;
			s->value[i1] = -h[ii+sn]*s->value[ii];
			s->value[ii] =  h[ii+cs]*s->value[ii];

			aa  =  h[ii+cs]*h[ii+iih];
			aa +=  h[ii+sn]*h[i1+iih];
			h[ii+iih] = aa;

			/* convergence check */
			nrm2 = fabs(s->value[i1])*bnrm2;

			if( output )
			{
				if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
				if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
			}

			lis_solver_monitor_residual(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED);
			if( lis_solver_test_convergence(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED,
				tol >= nrm2) ) break;

			if (maxiter_noimp)
			{
				if (min_nrm2 > nrm2)
				{
					min_nrm2 = nrm2;
					noimp_count = 0;
				}
				else if (++noimp_count > maxiter_noimp)
				{
					solver->retcode = LIS_MAXITER;
					solver->iter = iter;
					solver->resid = nrm2;
					solver->ptime = ptime;
					lis_free(h);
					LIS_DEBUG_FUNC_OUT;
					return LIS_MAXITER;
				}
			}

		} while( i<m && iter <maxiter );

		/* Solve H * Y = S for upper Hessenberg matrix H */
		/* Guard the GMRES back substitution. */
		if( h[ii+iih]==0.0 || h[ii+iih]!=h[ii+iih] )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		s->value[ii] = s->value[ii]/h[ii+iih];
		for(k=1;k<=ii;k++)
		{
			jj = ii-k;
			t  = s->value[jj];
			for(j=jj+1;j<=ii;j++)
			{
				t -= h[jj+j*h_dim]*s->value[j];
			}
			if( h[jj+jj*h_dim]==0.0 || h[jj+jj*h_dim]!=h[jj+jj*h_dim] )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			s->value[jj] = t/h[jj+jj*h_dim];
		}
		/* z = z + y * v */
		#ifdef _OPENMP
		#pragma omp parallel for private(k)
		#endif
		for(k=0;k<n;k++)
		{
			z->value[k] = s->value[0]*v[0]->value[k];
		}
		for(j=1;j<=ii;j++)
		{
			lis_vector_axpy(s->value[j],v[j],z);
		}

		/* r = M^-1 * z */
		time = lis_wtime();
		err = lis_psolve(solver,z,r);
		ptime += lis_wtime()-time;
		if(err) goto callback_failure;

		/* x = x + r */
		lis_vector_axpy(1,r,x);

		/*
		 * Right-preconditioned GMRES advances with A M^-1.
		 * Keep the restarted Arnoldi residual in the original
		 * residual space: v[0] = b - A*x.
		 */
		nrm2 = NAN; /* True residual of the updated iterate is not yet known. */
		err = lis_matvec(A,x,z);
		if(err) goto callback_failure;
		lis_vector_xpay(b,-1.0,z);
		lis_vector_copy(z,v[0]);
		lis_vector_nrm2(v[0],&rnorm);
		nrm2 = rnorm * bnrm2;

		if( nrm2!=nrm2 || fabs(nrm2)>LIS_SCALAR_MAX )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		if( output & LIS_PRINT_MEM )
		{
			solver->rhistory[iter] = nrm2;
		}

		lis_solver_monitor_residual(
			solver,iter,nrm2,tol,
			LIS_SOLVER_RESIDUAL_TRUE);
		if( lis_solver_test_convergence(
			solver,iter,nrm2,tol,
			LIS_SOLVER_RESIDUAL_TRUE,
			tol >= nrm2) )
		{
			solver->retcode = LIS_SUCCESS;
			solver->iter    = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter+1;
	solver->resid     = nrm2;
	lis_free(h);
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;

callback_failure:
	solver->retcode = err;
	solver->iter = iter;
	solver->ptime = ptime;
	solver->resid = nrm2;
	lis_free(h);
	LIS_DEBUG_FUNC_OUT;
	return err;
}

#ifdef USE_QUAD_PRECISION
#undef __FUNC__
#define __FUNC__ "lis_gmres_quad"
LIS_INT lis_gmres_quad(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR b,x;
	LIS_VECTOR r,s,z,*v;
	LIS_QUAD *h;
	LIS_QUAD_PTR aa,bb,rr,a2,b2,t,one,tmp;
	LIS_QUAD_PTR rnorm;

	LIS_REAL bnrm2,nrm2,tol,min_nrm2;
	LIS_INT iter,maxiter,n,output,maxiter_noimp,noimp_count;
	double time,ptime;

	LIS_INT i,j,k,m;
	LIS_INT ii,i1,iiv,i1v,iih,jj;
	LIS_INT h_dim;
	LIS_INT cs,sn;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	b       = solver->b;
	x       = solver->x;
	n       = A->n;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	m       = solver->options[LIS_OPTIONS_RESTART];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	h_dim   = m+1;
	ptime   = 0.0;

	s       = solver->work[0];
	r       = solver->work[1];
	z       = solver->work[2];
	v       = &solver->work[3];

	LIS_QUAD_SCALAR_MALLOC(aa,0,1);
	LIS_QUAD_SCALAR_MALLOC(bb,1,1);
	LIS_QUAD_SCALAR_MALLOC(rr,2,1);
	LIS_QUAD_SCALAR_MALLOC(a2,3,1);
	LIS_QUAD_SCALAR_MALLOC(b2,4,1);
	LIS_QUAD_SCALAR_MALLOC(t,5,1);
	LIS_QUAD_SCALAR_MALLOC(tmp,6,1);
	LIS_QUAD_SCALAR_MALLOC(one,7,1);
	LIS_QUAD_SCALAR_MALLOC(rnorm,8,1);

	h       = (LIS_QUAD *)lis_malloc( sizeof(LIS_QUAD)*(h_dim+1)*(h_dim+2),"lis_gmres_quad::h" );
	cs      = (m+1)*h_dim;
	sn      = (m+2)*h_dim;
	one.hi[0]   = 1.0;
	one.lo[0]   = 0.0;

	/* Initial residual is computed once by the checked shared helper. */
	if( lis_solver_get_initial_residual(solver,NULL,NULL,v[0],&bnrm2) )
	{
		lis_free(h);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol     = solver->tol;


	iter=0;
	while( iter<maxiter )
	{
		/* first column of V */
		/* v = r / ||r||_2 */
		lis_vector_nrm2ex_mm(v[0],&rnorm);
		lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)one.hi,(LIS_QUAD *)rnorm.hi);
		lis_vector_scaleex_mm(tmp,v[0]);

		/* s = ||r||_2 e_1 */
		lis_vector_set_allex_nm(0.0,s);
		s->value[0]    = rnorm.hi[0];
		s->value_lo[0] = rnorm.lo[0];

		i = 0;
		do
		{
			iter++;
			i++;
			ii  = i-1;
			i1  = i;
			iiv = i-1;
			i1v = i;
			iih = (i-1)*h_dim;


			/* z = M^-1 * v */
			time = lis_wtime();
			lis_psolve(solver,v[iiv],z);
			ptime += lis_wtime()-time;

			/* w = A * z */
			lis_matvec(A,z, v[i1v]);

			for(k=0;k<i;k++)
			{
				/* h[k,i]   = <w,v[k]>          */
				/* w        = w - h[k,i] * v[k] */
				lis_vector_dotex_mmm(v[i1v],v[k],&t);
				h[k+iih].hi = t.hi[0];
				h[k+iih].lo = t.lo[0];
				lis_quad_minus((LIS_QUAD *)t.hi);
				lis_vector_axpyex_mmm(t,v[k],v[i1v]);
			}
			/* h[i+1,i] = ||w||          */
			/* v[i+1]   = w / h[i+1,i]   */
			lis_vector_nrm2ex_mm(v[i1v],&t);
			h[i1+iih].hi = t.hi[0];
			h[i1+iih].lo = t.lo[0];
			/* Preserve a zero quad Arnoldi norm for lucky breakdown handling. */
			if( (t.hi[0]!=0.0 || t.lo[0]!=0.0) && t.hi[0]==t.hi[0] && t.lo[0]==t.lo[0] )
			{
				lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)one.hi,(LIS_QUAD *)t.hi);
				lis_vector_scaleex_mm(tmp,v[i1v]);

			}
			for(k=1;k<=ii;k++)
			{
				jj  = k-1;
				t.hi[0]   =  h[jj+iih].hi;
				t.lo[0]   =  h[jj+iih].lo;
				lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[jj+cs],(LIS_QUAD *)t.hi);
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+sn],(LIS_QUAD *)&h[k+iih]);
				lis_quad_add((LIS_QUAD *)aa.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)tmp.hi);
				lis_quad_mul((LIS_QUAD *)bb.hi,(LIS_QUAD *)&h[jj+sn],(LIS_QUAD *)t.hi);
				lis_quad_minus((LIS_QUAD *)bb.hi);
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+cs],(LIS_QUAD *)&h[k+iih]);
				lis_quad_add((LIS_QUAD *)bb.hi,(LIS_QUAD *)bb.hi,(LIS_QUAD *)tmp.hi);
				h[jj+iih].hi = aa.hi[0];
				h[jj+iih].lo = aa.lo[0];
				h[k+iih].hi = bb.hi[0];
				h[k+iih].lo = bb.lo[0];
			}
			aa.hi[0] = h[ii+iih].hi;
			aa.lo[0] = h[ii+iih].lo;
			bb.hi[0] = h[i1+iih].hi;
			bb.lo[0] = h[i1+iih].lo;
			lis_quad_sqr((LIS_QUAD *)a2.hi,(LIS_QUAD *)aa.hi);
			lis_quad_sqr((LIS_QUAD *)b2.hi,(LIS_QUAD *)bb.hi);
			lis_quad_add((LIS_QUAD *)rr.hi,(LIS_QUAD *)a2.hi,(LIS_QUAD *)b2.hi);
			lis_quad_sqrt((LIS_QUAD *)rr.hi,(LIS_QUAD *)rr.hi);
			/* Reject a degenerate quad GMRES Givens rotation. */
			if( (rr.hi[0]==0.0 && rr.lo[0]==0.0) || rr.hi[0]!=rr.hi[0] || rr.lo[0]!=rr.lo[0] )
			{
				nrm2 = fabs(s->value[ii])*bnrm2;
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}
			lis_quad_div((LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)aa.hi,(LIS_QUAD *)rr.hi);
			lis_quad_div((LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)bb.hi,(LIS_QUAD *)rr.hi);
			tmp.hi[0] = s->value[ii];
			tmp.lo[0] = s->value_lo[ii];
			lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)tmp.hi);
			lis_quad_mul((LIS_QUAD *)bb.hi,(LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)tmp.hi);
			lis_quad_minus((LIS_QUAD *)aa.hi);
			s->value[i1] = aa.hi[0];
			s->value_lo[i1] = aa.lo[0];
			s->value[ii] = bb.hi[0];
			s->value_lo[ii] = bb.lo[0];

			lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)&h[ii+iih]);
			lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)&h[i1+iih]);
			lis_quad_add((LIS_QUAD *)aa.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)tmp.hi);
			h[ii+iih].hi = aa.hi[0];
			h[ii+iih].lo = aa.lo[0];

			/* convergence check */
			nrm2 = fabs(s->value[i1])*bnrm2;

			if( output )
			{
				if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
				if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
			}

			lis_solver_monitor_residual(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED);
			if( lis_solver_test_convergence(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED,
				tol >= nrm2) ) break;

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
					lis_free(h);
					LIS_DEBUG_FUNC_OUT;
					return LIS_MAXITER;
				}
			}
		} while( i<m && iter <maxiter );

		/* Solve H * Y = S for upper Hessenberg matrix H */
		tmp.hi[0] = s->value[ii];
		tmp.lo[0] = s->value_lo[ii];
		/* Guard the quad GMRES back substitution. */
		if( ((h[ii+iih]).hi==0.0 && (h[ii+iih]).lo==0.0) || (h[ii+iih]).hi!=(h[ii+iih]).hi || (h[ii+iih]).lo!=(h[ii+iih]).lo )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[ii+iih]);
		s->value[ii] = tmp.hi[0];
		s->value_lo[ii] = tmp.lo[0];
		for(k=1;k<=ii;k++)
		{
			jj = ii-k;
			t.hi[0]  = s->value[jj];
			t.lo[0]  = s->value_lo[jj];
			for(j=jj+1;j<=ii;j++)
			{
				tmp.hi[0] = s->value[j];
				tmp.lo[0] = s->value_lo[j];
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+j*h_dim]);
				lis_quad_sub((LIS_QUAD *)t.hi,(LIS_QUAD *)t.hi,(LIS_QUAD *)tmp.hi);
			}
			/* Guard the quad GMRES back substitution. */
			if( ((h[jj+jj*h_dim]).hi==0.0 && (h[jj+jj*h_dim]).lo==0.0) || (h[jj+jj*h_dim]).hi!=(h[jj+jj*h_dim]).hi || (h[jj+jj*h_dim]).lo!=(h[jj+jj*h_dim]).lo )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)t.hi,(LIS_QUAD *)&h[jj+jj*h_dim]);
			s->value[jj] = tmp.hi[0];
			s->value_lo[jj] = tmp.lo[0];
		}
		/* z = z + y * v */
		for(k=0;k<n;k++)
		{
			aa.hi[0] = s->value[0];
			aa.lo[0] = s->value_lo[0];
			bb.hi[0] = v[0]->value[k];
			bb.lo[0] = v[0]->value_lo[k];
			lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)bb.hi);
			z->value[k] = tmp.hi[0];
			z->value_lo[k] = tmp.lo[0];
		}
		for(j=1;j<=ii;j++)
		{
			aa.hi[0] = s->value[j];
			aa.lo[0] = s->value_lo[j];
			lis_vector_axpyex_mmm(aa,v[j],z);
		}
		/* r = M^-1 * z */
		time = lis_wtime();
		lis_psolve(solver,z,r);
		ptime += lis_wtime()-time;

		/* x = x + r */
		lis_vector_axpyex_mmm(one,r,x);

		/*
		 * Right-preconditioned GMRES advances with A M^-1.
		 * Replace the projected restart residual with the
		 * explicit physical residual b - A*x before accepting
		 * convergence or starting the next Krylov cycle.
		 */
		lis_matvec(A,x,v[0]);
		lis_vector_xpay(b,-1.0,v[0]);
		memset(v[0]->value_lo,0,n*sizeof(LIS_SCALAR));

		lis_solver_get_residual[0](v[0],solver,&nrm2);

		if( nrm2!=nrm2 || fabs(nrm2)>LIS_SCALAR_MAX )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		if( output & LIS_PRINT_MEM )
		{
			solver->rhistory[iter] = nrm2;
		}

		lis_solver_monitor_residual(
			solver,iter,nrm2,tol,
			LIS_SOLVER_RESIDUAL_TRUE);
		if( lis_solver_test_convergence(
			solver,iter,nrm2,tol,
			LIS_SOLVER_RESIDUAL_TRUE,
			tol >= nrm2) )
		{
			solver->retcode = LIS_SUCCESS;
			solver->iter    = iter;
			solver->iter2   = 0;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter+1;
	solver->iter2     = 0;
	solver->resid     = nrm2;
	lis_free(h);
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;
}

#undef __FUNC__
#define __FUNC__ "lis_gmres_switch"
LIS_INT lis_gmres_switch(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR b,x;
	LIS_VECTOR r,s,z,*v;
	LIS_QUAD *h;
	LIS_SCALAR *hd;
	LIS_QUAD_PTR aa,bb,rr,a2,b2,t,one,tmp;
	LIS_QUAD_PTR rnorm;
	LIS_REAL bnrm2,nrm2,tol,tol2;
	LIS_INT iter,maxiter,n,output;
	LIS_INT iter2,maxiter2,candidate;
	double time,ptime;

	LIS_INT i,j,k,m;
	LIS_INT ii,i1,iiv,i1v,iih,jj;
	LIS_INT h_dim;
	LIS_INT cs,sn;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	b       = solver->b;
	x       = solver->x;
	n       = A->n;
	maxiter  = solver->options[LIS_OPTIONS_MAXITER];
	maxiter2 = solver->options[LIS_OPTIONS_SWITCH_MAXITER];
	output   = solver->options[LIS_OPTIONS_OUTPUT];
	tol      = solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
	tol2     = solver->params[LIS_PARAMS_SWITCH_RESID-LIS_OPTIONS_LEN];
	m        = solver->options[LIS_OPTIONS_RESTART];
	h_dim    = m+1;
	ptime    = 0.0;

	s       = solver->work[0];
	r       = solver->work[1];
	z       = solver->work[2];
	v       = &solver->work[3];

	LIS_QUAD_SCALAR_MALLOC(aa,0,1);
	LIS_QUAD_SCALAR_MALLOC(bb,1,1);
	LIS_QUAD_SCALAR_MALLOC(rr,2,1);
	LIS_QUAD_SCALAR_MALLOC(a2,3,1);
	LIS_QUAD_SCALAR_MALLOC(b2,4,1);
	LIS_QUAD_SCALAR_MALLOC(t,5,1);
	LIS_QUAD_SCALAR_MALLOC(tmp,6,1);
	LIS_QUAD_SCALAR_MALLOC(one,7,1);
	LIS_QUAD_SCALAR_MALLOC(rnorm,8,1);

	h       = (LIS_QUAD *)lis_malloc( sizeof(LIS_QUAD)*(h_dim+1)*(h_dim+2),"lis_gmres_switch::h" );
	hd      = (LIS_SCALAR *)h;
	cs      = (m+1)*h_dim;
	sn      = (m+2)*h_dim;
	one.hi[0]   = 1.0;
	one.lo[0]   = 0.0;

	z->precision = LIS_PRECISION_DEFAULT;

	/* Initial residual is computed once by the checked shared helper. */
	if( lis_solver_get_initial_residual(solver,NULL,NULL,v[0],&bnrm2) )
	{
		lis_free(h);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol2     = solver->tol_switch;


	iter=0;
	while( iter<maxiter2 )
	{
		/* first column of V */
		/* v = r / ||r||_2 */
		lis_vector_nrm2(v[0],&rnorm.hi[0]);
		lis_vector_scale(1.0/rnorm.hi[0],v[0]);

		/* s = ||r||_2 e_1 */
		lis_vector_set_all(0,s);
		s->value[0] = rnorm.hi[0];

		i = 0;
		do
		{
			iter++;
			i++;
			ii  = i-1;
			i1  = i;
			iiv = i-1;
			i1v = i;
			iih = (i-1)*h_dim;


			/* z = M^-1 * v */
			time = lis_wtime();
			lis_psolve(solver,v[iiv],z);
			ptime += lis_wtime()-time;

			/* w = A * z */
			lis_matvec(A,z, v[i1v]);

			for(k=0;k<i;k++)
			{
				/* h[k,i]   = <w,v[k]>          */
				/* w        = w - h[k,i] * v[k] */
				lis_vector_dot(v[i1v],v[k],&t.hi[0]);
				hd[k+iih] = t.hi[0];
				lis_vector_axpy(-t.hi[0],v[k],v[i1v]);
			}
			/* h[i+1,i] = ||w||          */
			/* v[i+1]   = w / h[i+1,i]   */
			lis_vector_nrm2(v[i1v],&t.hi[0]);
			hd[i1+iih] = t.hi[0];
			/* Preserve a zero switch Arnoldi norm for lucky breakdown handling. */
			if( t.hi[0]!=0.0 && t.hi[0]==t.hi[0] )
			{
				lis_vector_scale(1.0/t.hi[0],v[i1v]);
			}

			for(k=1;k<=ii;k++)
			{
				jj        = k-1;
				t.hi[0]   =  hd[jj+iih];
				aa.hi[0]  =  hd[jj+cs]*t.hi[0];
				aa.hi[0] +=  hd[jj+sn]*hd[k+iih];
				bb.hi[0]  = -hd[jj+sn]*t.hi[0];
				bb.hi[0] +=  hd[jj+cs]*hd[k+iih];
				hd[jj+iih] = aa.hi[0];
				hd[k+iih] = bb.hi[0];
			}
			aa.hi[0] = hd[ii+iih];
			bb.hi[0] = hd[i1+iih];
			a2.hi[0] = aa.hi[0]*aa.hi[0];
			b2.hi[0] = bb.hi[0]*bb.hi[0];
			rr.hi[0] = sqrt(a2.hi[0]+b2.hi[0]);
			/* Reject a degenerate switch GMRES Givens rotation. */
			if( rr.hi[0]==0.0 || rr.hi[0]!=rr.hi[0] )
			{
				nrm2 = fabs(s->value[ii])*bnrm2;
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->iter2   = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}
			hd[ii+cs] = aa.hi[0]/rr.hi[0];
			hd[ii+sn] = bb.hi[0]/rr.hi[0];
			s->value[i1] = -hd[ii+sn]*s->value[ii];
			s->value[ii] =  hd[ii+cs]*s->value[ii];

			aa.hi[0]  =  hd[ii+cs]*hd[ii+iih];
			aa.hi[0] +=  hd[ii+sn]*hd[i1+iih];
			hd[ii+iih] = aa.hi[0];

			/* convergence check */
			nrm2 = fabs(s->value[i1])*bnrm2;

			if( output )
			{
				if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
				if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
			}

			lis_solver_monitor_residual(
				solver,
				iter,
				nrm2,
				tol2,
				LIS_SOLVER_RESIDUAL_PROJECTED);

			if( tol2 >= nrm2 ) break;
		} while( i<m && iter <maxiter2 );

		/* Solve H * Y = S for upper Hessenberg matrix H */
		/* Guard the switch GMRES back substitution. */
		if( hd[ii+iih]==0.0 || hd[ii+iih]!=hd[ii+iih] )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter;
			solver->iter2   = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		s->value[ii] = s->value[ii]/hd[ii+iih];
		for(k=1;k<=ii;k++)
		{
			jj = ii-k;
			t.hi[0]  = s->value[jj];
			for(j=jj+1;j<=ii;j++)
			{
				t.hi[0] -= hd[jj+j*h_dim]*s->value[j];
			}
			/* Guard the switch GMRES back substitution. */
			if( hd[jj+jj*h_dim]==0.0 || hd[jj+jj*h_dim]!=hd[jj+jj*h_dim] )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->iter2   = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			s->value[jj] = t.hi[0]/hd[jj+jj*h_dim];
		}
		/* z = z + y * v */
		for(k=0;k<n;k++)
		{
			z->value[k] = s->value[0]*v[0]->value[k];
		}
		for(j=1;j<=ii;j++)
		{
			lis_vector_axpy(s->value[j],v[j],z);
		}
		/* r = M^-1 * z */
		time = lis_wtime();
		lis_psolve(solver,z,r);
		ptime += lis_wtime()-time;

		/* x = x + r */
		lis_vector_axpy(1,r,x);

		if( tol2 >= nrm2 )
		{
			solver->iter       = iter;
			solver->iter2      = iter;
			solver->ptime      = ptime;
			break;
		}

		for(j=1;j<=i;j++)
		{
			jj = i1-j+1;
			s->value[jj-1] = -hd[jj-1+sn]*s->value[jj];
			s->value[jj]   =  hd[jj-1+cs]*s->value[jj];
		}

		for(j=0;j<=i1;j++)
		{
			t.hi[0] = s->value[j];
			if( j==0 ) t.hi[0] = t.hi[0]-1.0;
			lis_vector_axpy(t.hi[0],v[j],v[0]);
		}
	}

	/* Initial Residual */
	z->precision = LIS_PRECISION_QUAD;

	solver->options[LIS_OPTIONS_INITGUESS_ZEROS] = LIS_FALSE;
	lis_vector_copyex_mn(x,solver->xx);

	if( lis_solver_get_initial_residual(
		solver,NULL,NULL,v[0],&bnrm2) )
	{
		solver->iter  = iter;
		solver->iter2 = iter;
		solver->ptime = ptime;
		lis_free(h);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol     = solver->tol;


	iter2=iter;
	while( iter2<maxiter )
	{
		candidate = LIS_FALSE;
		/* first column of V */
		/* v = r / ||r||_2 */
		lis_vector_nrm2ex_mm(v[0],&rnorm);
		lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)one.hi,(LIS_QUAD *)rnorm.hi);
		lis_vector_scaleex_mm(tmp,v[0]);

		/* s = ||r||_2 e_1 */
		lis_vector_set_allex_nm(0.0,s);
		s->value[0]    = rnorm.hi[0];
		s->value_lo[0] = rnorm.lo[0];

		i = 0;
		do
		{
			iter2++;
			i++;
			ii  = i-1;
			i1  = i;
			iiv = i-1;
			i1v = i;
			iih = (i-1)*h_dim;


			/* z = M^-1 * v */
			time = lis_wtime();
			lis_psolve(solver,v[iiv],z);
			ptime += lis_wtime()-time;

			/* w = A * z */
			lis_matvec(A,z, v[i1v]);

			for(k=0;k<i;k++)
			{
				/* h[k,i]   = <w,v[k]>          */
				/* w        = w - h[k,i] * v[k] */
				lis_vector_dotex_mmm(v[i1v],v[k],&t);
				h[k+iih].hi = t.hi[0];
				h[k+iih].lo = t.lo[0];
				lis_quad_minus((LIS_QUAD *)t.hi);
				lis_vector_axpyex_mmm(t,v[k],v[i1v]);
			}
			/* h[i+1,i] = ||w||          */
			/* v[i+1]   = w / h[i+1,i]   */
			lis_vector_nrm2ex_mm(v[i1v],&t);
			h[i1+iih].hi = t.hi[0];
			h[i1+iih].lo = t.lo[0];
			/* Preserve a zero switch quad Arnoldi norm for lucky breakdown handling. */
			if( (t.hi[0]!=0.0 || t.lo[0]!=0.0) && t.hi[0]==t.hi[0] && t.lo[0]==t.lo[0] )
			{
				lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)one.hi,(LIS_QUAD *)t.hi);
				lis_vector_scaleex_mm(tmp,v[i1v]);
			}

			for(k=1;k<=ii;k++)
			{
				jj  = k-1;
				t.hi[0]   =  h[jj+iih].hi;
				t.lo[0]   =  h[jj+iih].lo;
				lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[jj+cs],(LIS_QUAD *)t.hi);
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+sn],(LIS_QUAD *)&h[k+iih]);
				lis_quad_add((LIS_QUAD *)aa.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)tmp.hi);
				lis_quad_mul((LIS_QUAD *)bb.hi,(LIS_QUAD *)&h[jj+sn],(LIS_QUAD *)t.hi);
				lis_quad_minus((LIS_QUAD *)bb.hi);
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+cs],(LIS_QUAD *)&h[k+iih]);
				lis_quad_add((LIS_QUAD *)bb.hi,(LIS_QUAD *)bb.hi,(LIS_QUAD *)tmp.hi);
				h[jj+iih].hi = aa.hi[0];
				h[jj+iih].lo = aa.lo[0];
				h[k+iih].hi = bb.hi[0];
				h[k+iih].lo = bb.lo[0];
			}
			aa.hi[0] = h[ii+iih].hi;
			aa.lo[0] = h[ii+iih].lo;
			bb.hi[0] = h[i1+iih].hi;
			bb.lo[0] = h[i1+iih].lo;
			lis_quad_sqr((LIS_QUAD *)a2.hi,(LIS_QUAD *)aa.hi);
			lis_quad_sqr((LIS_QUAD *)b2.hi,(LIS_QUAD *)bb.hi);
			lis_quad_add((LIS_QUAD *)rr.hi,(LIS_QUAD *)a2.hi,(LIS_QUAD *)b2.hi);
			lis_quad_sqrt((LIS_QUAD *)rr.hi,(LIS_QUAD *)rr.hi);
			/* Reject a degenerate switch quad GMRES Givens rotation. */
			if( (rr.hi[0]==0.0 && rr.lo[0]==0.0) || rr.hi[0]!=rr.hi[0] || rr.lo[0]!=rr.lo[0] )
			{
				nrm2 = fabs(s->value[ii])*bnrm2;
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter2;
				solver->iter2   = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			lis_quad_div((LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)aa.hi,(LIS_QUAD *)rr.hi);
			lis_quad_div((LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)bb.hi,(LIS_QUAD *)rr.hi);
			tmp.hi[0] = s->value[ii];
			tmp.lo[0] = s->value_lo[ii];
			lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)tmp.hi);
			lis_quad_mul((LIS_QUAD *)bb.hi,(LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)tmp.hi);
			lis_quad_minus((LIS_QUAD *)aa.hi);
			s->value[i1] = aa.hi[0];
			s->value_lo[i1] = aa.lo[0];
			s->value[ii] = bb.hi[0];
			s->value_lo[ii] = bb.lo[0];

			lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)&h[ii+iih]);
			lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)&h[i1+iih]);
			lis_quad_add((LIS_QUAD *)aa.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)tmp.hi);
			h[ii+iih].hi = aa.hi[0];
			h[ii+iih].lo = aa.lo[0];

			/* convergence check */
			nrm2 = fabs(s->value[i1])*bnrm2;

			if( output )
			{
				if( output & LIS_PRINT_MEM ) solver->rhistory[iter2] = nrm2;
				if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
			}

			lis_solver_monitor_residual(
				solver,
				iter2,
				nrm2,
				tol,
				LIS_SOLVER_RESIDUAL_PROJECTED);

			candidate = lis_solver_test_convergence(
				solver,
				iter2,
				nrm2,
				tol,
				LIS_SOLVER_RESIDUAL_PROJECTED,
				tol >= nrm2);

			if( candidate ) break;
		} while( i<m && iter2 <maxiter );

		/* Solve H * Y = S for upper Hessenberg matrix H */
		tmp.hi[0] = s->value[ii];
		tmp.lo[0] = s->value_lo[ii];
		/* Guard the switch quad GMRES back substitution. */
		if( (h[ii+iih].hi==0.0 && h[ii+iih].lo==0.0) || h[ii+iih].hi!=h[ii+iih].hi || h[ii+iih].lo!=h[ii+iih].lo )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter2;
			solver->iter2   = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[ii+iih]);
		s->value[ii] = tmp.hi[0];
		s->value_lo[ii] = tmp.lo[0];
		for(k=1;k<=ii;k++)
		{
			jj = ii-k;
			t.hi[0]  = s->value[jj];
			t.lo[0]  = s->value_lo[jj];
			for(j=jj+1;j<=ii;j++)
			{
				tmp.hi[0] = s->value[j];
				tmp.lo[0] = s->value_lo[j];
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+j*h_dim]);
				lis_quad_sub((LIS_QUAD *)t.hi,(LIS_QUAD *)t.hi,(LIS_QUAD *)tmp.hi);
			}
			/* Guard the switch quad GMRES back substitution. */
			if( (h[jj+jj*h_dim].hi==0.0 && h[jj+jj*h_dim].lo==0.0) || h[jj+jj*h_dim].hi!=h[jj+jj*h_dim].hi || h[jj+jj*h_dim].lo!=h[jj+jj*h_dim].lo )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter2;
				solver->iter2   = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)t.hi,(LIS_QUAD *)&h[jj+jj*h_dim]);
			s->value[jj] = tmp.hi[0];
			s->value_lo[jj] = tmp.lo[0];
		}
		/* z = z + y * v */
		for(k=0;k<n;k++)
		{
			aa.hi[0] = s->value[0];
			aa.lo[0] = s->value_lo[0];
			bb.hi[0] = v[0]->value[k];
			bb.lo[0] = v[0]->value_lo[k];
			lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)bb.hi);
			z->value[k] = tmp.hi[0];
			z->value_lo[k] = tmp.lo[0];
		}
		for(j=1;j<=ii;j++)
		{
			aa.hi[0] = s->value[j];
			aa.lo[0] = s->value_lo[j];
			lis_vector_axpyex_mmm(aa,v[j],z);
		}
		/* r = M^-1 * z */
		time = lis_wtime();
		lis_psolve(solver,z,r);
		ptime += lis_wtime()-time;

		/* x = x + r */
		lis_vector_axpyex_mmm(one,r,x);

		if( candidate )
		{
			/* Replace the projected candidate with b - A*x. */
			lis_matvec(A,x,v[0]);
			lis_vector_xpay(b,-1.0,v[0]);
			memset(
				v[0]->value_lo,
				0,
				n*sizeof(LIS_SCALAR));

			lis_solver_get_residual[0](
				v[0],
				solver,
				&nrm2);

			if( nrm2!=nrm2 ||
			    fabs(nrm2)>LIS_SCALAR_MAX )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter2;
				solver->iter2   = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			if( output & LIS_PRINT_MEM )
			{
				solver->rhistory[iter2] = nrm2;
			}

			lis_solver_monitor_residual(
				solver,
				iter2,
				nrm2,
				tol,
				LIS_SOLVER_RESIDUAL_TRUE);

			if( lis_solver_test_convergence(
				solver,
				iter2,
				nrm2,
				tol,
				LIS_SOLVER_RESIDUAL_TRUE,
				tol >= nrm2) )
			{
				solver->retcode = LIS_SUCCESS;
				solver->iter    = iter2;
				solver->iter2   = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_SUCCESS;
			}

			/* v[0] contains the certified TRUE residual. */
			continue;
		}

		for(j=1;j<=i;j++)
		{
			jj = i1-j+1;
			tmp.hi[0] = s->value[jj];
			tmp.lo[0] = s->value_lo[jj];
			lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj-1+sn]);
			lis_quad_mul((LIS_QUAD *)bb.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj-1+cs]);
			lis_quad_minus((LIS_QUAD *)aa.hi);
			s->value[jj-1] = aa.hi[0];
			s->value_lo[jj-1] = aa.lo[0];
			s->value[jj] = bb.hi[0];
			s->value_lo[jj] = bb.lo[0];
		}

		for(j=0;j<=i1;j++)
		{
			t.hi[0] = s->value[j];
			t.lo[0] = s->value_lo[j];
			if( j==0 )
			{
				lis_quad_sub((LIS_QUAD *)t.hi,(LIS_QUAD *)t.hi,(LIS_QUAD *)one.hi);
			}
			lis_vector_axpyex_mmm(t,v[j],v[0]);
		}
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter       = iter2+1;
	solver->iter2      = iter;
	solver->resid     = nrm2;
	lis_free(h);
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;
}
#endif

#undef NWORK
#define NWORK 4
#undef __FUNC__
#define __FUNC__ "lis_fgmres_check_params"
LIS_INT lis_fgmres_check_params(LIS_SOLVER solver)
{
	LIS_INT restart;

	LIS_DEBUG_FUNC_IN;

	restart = solver->options[LIS_OPTIONS_RESTART];
	if( restart<0 )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"Parameter LIS_OPTIONS_RESTART(=%D) is less than 0\n",restart);
		return LIS_ERR_ILL_ARG;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
/* Opt-in lazy scalar FGMRES basis, CPU real non-MPI only. No change
   to restart, arithmetic, convergence, preconditioner or default path. */
static int lis183_lazy_fgmres(LIS_SOLVER solver)
{
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
    const char *opt;
    int enabled;
#ifdef LIS_OPENCL_GMRES_ENABLED
    if(solver->krylov_lazy<0)return 0; /* preserve historical host legacy behavior */
#endif
    opt=solver->krylov_lazy>=0 ? NULL : getenv("LIS183_LAZY_FGMRES");
    enabled=solver->krylov_lazy>=0 ? solver->krylov_lazy : (opt && !strcmp(opt,"1"));
    return solver->precision==LIS_PRECISION_DOUBLE && solver->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_FGMRES && enabled;
#else
    (void)solver;return 0;
#endif
}
#define __FUNC__ "lis_fgmres_malloc_work"
LIS_INT lis_fgmres_malloc_work(LIS_SOLVER solver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,restart,worklen,err;
    int lazy=lis183_lazy_fgmres(solver);

	LIS_DEBUG_FUNC_IN;

	restart = solver->options[LIS_OPTIONS_RESTART];
	worklen = NWORK+(2*restart+1);
	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_gmres_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
    memset(work,0,(size_t)worklen*sizeof(*work));
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		for(i=1;i<worklen;i++)
		{
            if(lazy && i!=1 && i!=restart+2)continue;
			err = lis_vector_duplicate(solver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=1;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,solver->A,&work[i]);
			if( err ) break;
			memset(work[i]->value_lo,0,solver->A->np*sizeof(LIS_SCALAR));
		}
	}
	if( i<worklen )
	{
		for(j=1;j<i;j++) if(work[j])lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	if( solver->precision==LIS_PRECISION_DEFAULT )
	{
		err = lis_vector_create(solver->A->comm,&work[0]);
	}
	else
	{
		err = lis_vector_createex(LIS_PRECISION_QUAD,solver->A->comm,&work[0]);
	}
	if( err )
	{
		for(j=1;j<worklen;j++) if(work[j])lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	err = lis_vector_set_size(work[0],restart+1,0);
	if( err )
	{
		lis_vector_destroy(work[0]);
		for(j=1;j<worklen;j++) if(work[j])lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	solver->worklen = worklen;
	solver->work    = work;
    if(lazy && lis_lazy_workspace_trace(solver))fprintf(stderr,"LIS183_LAZY_BEGIN restart=%d slots=%d initial_full_vectors=2\n",(int)restart,(int)worklen);


	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_fgmres"
LIS_INT lis_fgmres(LIS_SOLVER solver)
{
    return lis_fgmres_with_stop(solver,NULL,NULL);
}

LIS_INT lis_fgmres_with_stop(LIS_SOLVER solver,LIS_FGMRES_STOP stop,void *data)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR b,x;
	LIS_VECTOR s,*z,*v;
	LIS_SCALAR *h;
	LIS_SCALAR aa,bb,rr,a2,b2;
	LIS_SCALAR t;

	LIS_REAL bnrm2,nrm2,tol,min_nrm2;
	LIS_INT err,iter,maxiter,output,maxiter_noimp,noimp_count,candidate;
     LIS_INT noimp_stop,policy_stop=LIS_FALSE;
	double time,ptime;

	LIS_REAL rnorm;
	LIS_INT i,j,k,m;
	LIS_INT ii,i1,iiv,i1v,iih,jj;
	LIS_INT h_dim;
	LIS_INT cs,sn;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	b       = solver->b;
	x       = solver->x;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	m       = solver->options[LIS_OPTIONS_RESTART];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
     noimp_stop    = LIS_FALSE;
	h_dim   = m+1;
	ptime   = 0.0;
	iter    = 0;
	nrm2    = NAN;

	s       = solver->work[0];
	z       = &solver->work[2];
	v       = &solver->work[m+2];

	h       = (LIS_SCALAR *)lis_malloc( sizeof(LIS_SCALAR)*(h_dim+1)*(h_dim+2),"lis_gmres::h" );
	if(h==NULL)
	{
		LIS_SETERR_MEM(sizeof(LIS_SCALAR)*(h_dim+1)*(h_dim+2));
		solver->retcode = LIS_ERR_OUT_OF_MEMORY;
		solver->iter = 0;
		solver->resid = NAN;
		solver->ptime = 0.0;
		LIS_DEBUG_FUNC_OUT;
		return LIS_ERR_OUT_OF_MEMORY;
	}
	cs      = (m+1)*h_dim;
	sn      = (m+2)*h_dim;

	/* Initial Residual */
#ifdef LIS_OPENCL_GMRES_ENABLED
	if (!stop) lis_opencl_gmres_prepare(solver);
#endif
	if( lis_solver_get_initial_residual(solver,NULL,NULL,v[0],&bnrm2) )
	{
		lis_free(h);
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

#ifdef LIS_OPENCL_GMRES_ENABLED
	if (!stop && lis_opencl_try_gmres(solver,v[0],1))
	{
		lis_free(h);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
#endif
	if(solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R &&
		isfinite(bnrm2) && bnrm2>0.0)
		nrm2 = 1.0;
	else
	{
		lis_vector_nrm2(v[0],&nrm2);
		rnorm = nrm2;
		nrm2 *= bnrm2;
		bnrm2 = 1.0/rnorm; /* scales v[0]; solver->bnrm stays 1/||b|| */
	}
	rnorm   = 1.0/bnrm2;

	/* solver->bnrm = 1/||r0|| for NRM2_R and 1/||b|| for NRM2_B normalizes
	 * the projected and the true residual.
	 * Explicit physical-residual certification remains authoritative.
	 */

	iter=0;
	while( iter<maxiter )
	{
		candidate = LIS_FALSE;
		/* first column of V */
		/* v = r / ||r||_2 */
		lis_vector_scale(bnrm2,v[0]);

		/* s = ||r||_2 e_1 */
		lis_vector_set_all(0,s);
		s->value[0] = rnorm;

		i = 0;
		do
		{
			iter++;
			i++;
			ii  = i-1;
			i1  = i;
			iiv = i-1;
			i1v = i;
			iih = (i-1)*h_dim;

            /* Null slots exist only in the opt-in CPU scalar path.
               Allocate before first access; retain for subsequent restart cycles. */
            if(!z[iiv]){
                err=lis_vector_duplicate(A,&z[iiv]);
                if(err)goto callback_failure;
                if(lis_lazy_workspace_trace(solver))fprintf(stderr,"LIS183_LAZY_ALLOC z=%d\n",(int)iiv);
            }
            if(!v[i1v]){
                err=lis_vector_duplicate(A,&v[i1v]);
                if(err)goto callback_failure;
                if(lis_lazy_workspace_trace(solver))fprintf(stderr,"LIS183_LAZY_ALLOC v=%d\n",(int)i1v);
            }
			/* z = M^-1 * v */
			time = lis_wtime();
			err = lis_psolve(solver,v[iiv],z[iiv]);
			ptime += lis_wtime()-time;

			if(err) goto callback_failure;

			/* w = A * z */
			err = lis_matvec(A,z[iiv], v[i1v]);
			if(err) goto callback_failure;

			for(k=0;k<i;k++)
			{
				/* h[k,i]   = <w,v[k]>          */
				/* w        = w - h[k,i] * v[k] */
				lis_vector_dot(v[i1v],v[k],&t);
				h[k+iih] = t;
				lis_vector_axpy(-t,v[k],v[i1v]);
			}
			/* h[i+1,i] = ||w||          */
			/* v[i+1]   = w / h[i+1,i]   */
			lis_vector_nrm2(v[i1v],(LIS_REAL *)&t);
			h[i1+iih] = t;
			/* Preserve a zero Arnoldi norm for lucky breakdown handling. */
			if( t!=0.0 && t==t )
			{
				lis_vector_scale(1.0/t,v[i1v]);
			}

			for(k=1;k<=ii;k++)
			{
				jj  = k-1;
				t   =  h[jj+iih];
				aa  =  h[jj+cs]*t;
				aa +=  h[jj+sn]*h[k+iih];
				bb  = -h[jj+sn]*t;
				bb +=  h[jj+cs]*h[k+iih];
				h[jj+iih] = aa;
				h[k+iih] = bb;
			}
			aa = h[ii+iih];
			bb = h[i1+iih];
			a2 = aa*aa;
			b2 = bb*bb;
			rr = sqrt(a2+b2);
			/* Reject a degenerate FGMRES Givens rotation. */
			if( rr==0.0 || rr!=rr )
			{
				nrm2 = fabs(s->value[ii]);
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}
			h[ii+cs] = aa/rr;
			h[ii+sn] = bb/rr;
			s->value[i1] = -h[ii+sn]*s->value[ii];
			s->value[ii] =  h[ii+cs]*s->value[ii];

			aa  =  h[ii+cs]*h[ii+iih];
			aa +=  h[ii+sn]*h[i1+iih];
			h[ii+iih] = aa;

			/* FGMRES supports NRM2_R: use relative projected residual units. */
			nrm2 = fabs(s->value[i1]) * solver->bnrm;

			if( output )
			{
				if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
				if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
			}

			lis_solver_monitor_residual(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED);
			candidate = lis_solver_test_convergence(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED,
				tol >= nrm2);
			if( stop ) policy_stop=stop(iter,nrm2,data)?LIS_TRUE:LIS_FALSE;
			if( candidate || policy_stop ) break;

			if (maxiter_noimp)
			{
				if (min_nrm2 > nrm2)
				{
					min_nrm2 = nrm2;
					noimp_count = 0;
				}
				else if (++noimp_count > maxiter_noimp)
				{
					/*
					 * Finish the current Krylov cycle before reporting
					 * a no-improvement stop.  Do not discard the
					 * least-squares approximation already computed.
					 */
					noimp_stop = LIS_TRUE;
					break;
				}
			}

		} while( i<m && iter <maxiter );

		/* Solve H * Y = S for upper Hessenberg matrix H */
		/* Guard the FGMRES back substitution. */
		if( h[ii+iih]==0.0 || h[ii+iih]!=h[ii+iih] )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		s->value[ii] = s->value[ii]/h[ii+iih];
		for(k=1;k<=ii;k++)
		{
			jj = ii-k;
			t  = s->value[jj];
			for(j=jj+1;j<=ii;j++)
			{
				t -= h[jj+j*h_dim]*s->value[j];
			}
			if( h[jj+jj*h_dim]==0.0 || h[jj+jj*h_dim]!=h[jj+jj*h_dim] )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			s->value[jj] = t/h[jj+jj*h_dim];
		}
		/* x = x + z * y */
		for(j=0;j<=ii;j++)
		{
			lis_vector_axpy(s->value[j],z[j],x);
		}

		/*
		 * A no-improvement decision terminates the solve, but
		 * the current Krylov approximation has now been applied.
		 */
		if( noimp_stop || (policy_stop && !candidate) )
		{
			solver->retcode = LIS_MAXITER;
			solver->iter = iter;
			solver->resid = nrm2;
			solver->ptime = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_MAXITER;
		}

				/*
		 * The projected FGMRES residual is only a convergence
		 * candidate.  Form the explicit residual of the updated
		 * iterate before accepting success.
		 */
		nrm2 = NAN; /* True residual of the updated iterate is not yet known. */
		err = lis_matvec(A,x,v[0]);
		if(err) goto callback_failure;
		lis_vector_xpay(b,-1.0,v[0]);
		lis_vector_nrm2(v[0],&rnorm);

		if( candidate )
		{
			lis_solver_get_residual[0](v[0],solver,&nrm2);

			if( nrm2!=nrm2 || fabs(nrm2)>LIS_SCALAR_MAX )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			lis_solver_monitor_residual(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_TRUE);

			if( lis_solver_test_convergence(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_TRUE,
				tol >= nrm2) )
			{
				solver->retcode    = LIS_SUCCESS;
				solver->iter       = iter;
				solver->resid      = nrm2;
				solver->ptime      = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_SUCCESS;
			}
		}

		/* A candidate at the checkpoint was explicitly rejected above. */
		if(policy_stop)
		{
			solver->retcode=LIS_MAXITER;
			solver->iter=iter;
			solver->resid=nrm2;
			solver->ptime=ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_MAXITER;
		}
		bnrm2 = 1.0/rnorm;
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter+1;
	solver->resid     = nrm2;
	lis_free(h);
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;

callback_failure:
	solver->retcode = err;
	solver->iter = iter;
	solver->ptime = ptime;
	solver->resid = nrm2;
	lis_free(h);
	LIS_DEBUG_FUNC_OUT;
	return err;
}

#ifdef USE_QUAD_PRECISION
#undef __FUNC__
#define __FUNC__ "lis_fgmres_quad"
LIS_INT lis_fgmres_quad(LIS_SOLVER solver)
{
	LIS_Comm comm;  
	LIS_MATRIX A;
	LIS_VECTOR b,x;
	LIS_VECTOR r,s,*z,*v;
	LIS_QUAD *h;
	LIS_QUAD_PTR aa,bb,rr,a2,b2,t,one,tmp;

	LIS_REAL bnrm2,nrm2,tol,min_nrm2;
	LIS_INT iter,maxiter,n,output,maxiter_noimp,noimp_count,candidate;
	double time,ptime;

	LIS_REAL rnorm;
	LIS_INT i,j,k,m;
	LIS_INT ii,i1,iiv,i1v,iih,jj;
	LIS_INT h_dim;
	LIS_INT cs,sn;

	LIS_DEBUG_FUNC_IN;

	comm = LIS_COMM_WORLD;

	A       = solver->A;
	b       = solver->b;
	x       = solver->x;
	n       = A->n;
	maxiter = solver->options[LIS_OPTIONS_MAXITER];
	output  = solver->options[LIS_OPTIONS_OUTPUT];
	m       = solver->options[LIS_OPTIONS_RESTART];
	maxiter_noimp = solver->options[LIS_OPTIONS_MAXITER_NO_IMP];
	noimp_count   = 0;
	min_nrm2      = LIS_SCALAR_MAX;
	h_dim   = m+1;
	ptime   = 0.0;

	s       = solver->work[0];
	r       = solver->work[1];
	z       = &solver->work[2];
	v       = &solver->work[m+2];

	h       = (LIS_QUAD *)lis_malloc( sizeof(LIS_QUAD)*(h_dim+1)*(h_dim+2),"lis_fgmres_quad::h" );
	cs      = (m+1)*h_dim;
	sn      = (m+2)*h_dim;

	LIS_QUAD_SCALAR_MALLOC(aa,0,1);
	LIS_QUAD_SCALAR_MALLOC(bb,1,1);
	LIS_QUAD_SCALAR_MALLOC(rr,2,1);
	LIS_QUAD_SCALAR_MALLOC(a2,3,1);
	LIS_QUAD_SCALAR_MALLOC(b2,4,1);
	LIS_QUAD_SCALAR_MALLOC(t,5,1);
	LIS_QUAD_SCALAR_MALLOC(tmp,6,1);
	LIS_QUAD_SCALAR_MALLOC(one,7,1);

	one.hi[0]   = 1.0;
	one.lo[0]   = 0.0;

	/* Initial Residual */
	if( lis_solver_get_initial_residual(solver,NULL,NULL,v[0],&bnrm2) )
	{
		lis_free(h);
		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	tol     = solver->tol;
	rnorm   = 1.0/bnrm2;


	iter=0;
	while( iter<maxiter )
	{
		candidate = LIS_FALSE;
		/* first column of V */
		/* v = r / ||r||_2 */
		lis_vector_scaleex_nm(bnrm2,v[0]);

		/* s = ||r||_2 e_1 */
		lis_vector_set_allex_nm(0.0,s);
		s->value[0]    = rnorm;
		s->value_lo[0] = 0.0;

		i = 0;
		do
		{
			iter++;
			i++;
			ii  = i-1;
			i1  = i;
			iiv = i-1;
			i1v = i;
			iih = (i-1)*h_dim;


			/* z = M^-1 * v */
			time = lis_wtime();
			lis_psolve(solver,v[iiv],z[iiv]);
			ptime += lis_wtime()-time;

			/* w = A * z */
			lis_matvec(A,z[iiv], v[i1v]);

			for(k=0;k<i;k++)
			{
				/* h[k,i]   = <w,v[k]>          */
				/* w        = w - h[k,i] * v[k] */
				lis_vector_dotex_mmm(v[i1v],v[k],&t);
				h[k+iih].hi = t.hi[0];
				h[k+iih].lo = t.lo[0];
				lis_quad_minus((LIS_QUAD *)t.hi);
				lis_vector_axpyex_mmm(t,v[k],v[i1v]);
			}
			/* h[i+1,i] = ||w||          */
			/* v[i+1]   = w / h[i+1,i]   */
			lis_vector_nrm2ex_mm(v[i1v],&t);
			h[i1+iih].hi = t.hi[0];
			h[i1+iih].lo = t.lo[0];
			/* Preserve a zero quad Arnoldi norm for lucky breakdown handling. */
			if( (t.hi[0]!=0.0 || t.lo[0]!=0.0) && t.hi[0]==t.hi[0] && t.lo[0]==t.lo[0] )
			{
				lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)one.hi,(LIS_QUAD *)t.hi);
				lis_vector_scaleex_mm(tmp,v[i1v]);

			}
			for(k=1;k<=ii;k++)
			{
				jj  = k-1;
				t.hi[0]   =  h[jj+iih].hi;
				t.lo[0]   =  h[jj+iih].lo;
				lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[jj+cs],(LIS_QUAD *)t.hi);
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+sn],(LIS_QUAD *)&h[k+iih]);
				lis_quad_add((LIS_QUAD *)aa.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)tmp.hi);
				lis_quad_mul((LIS_QUAD *)bb.hi,(LIS_QUAD *)&h[jj+sn],(LIS_QUAD *)t.hi);
				lis_quad_minus((LIS_QUAD *)bb.hi);
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+cs],(LIS_QUAD *)&h[k+iih]);
				lis_quad_add((LIS_QUAD *)bb.hi,(LIS_QUAD *)bb.hi,(LIS_QUAD *)tmp.hi);
				h[jj+iih].hi = aa.hi[0];
				h[jj+iih].lo = aa.lo[0];
				h[k+iih].hi = bb.hi[0];
				h[k+iih].lo = bb.lo[0];
			}
			aa.hi[0] = h[ii+iih].hi;
			aa.lo[0] = h[ii+iih].lo;
			bb.hi[0] = h[i1+iih].hi;
			bb.lo[0] = h[i1+iih].lo;
			lis_quad_sqr((LIS_QUAD *)a2.hi,(LIS_QUAD *)aa.hi);
			lis_quad_sqr((LIS_QUAD *)b2.hi,(LIS_QUAD *)bb.hi);
			lis_quad_add((LIS_QUAD *)rr.hi,(LIS_QUAD *)a2.hi,(LIS_QUAD *)b2.hi);
			lis_quad_sqrt((LIS_QUAD *)rr.hi,(LIS_QUAD *)rr.hi);
			/* Reject a degenerate quad FGMRES Givens rotation. */
			if( (rr.hi[0]==0.0 && rr.lo[0]==0.0) || rr.hi[0]!=rr.hi[0] || rr.lo[0]!=rr.lo[0] )
			{
				nrm2 = fabs(s->value[ii]);
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}
			lis_quad_div((LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)aa.hi,(LIS_QUAD *)rr.hi);
			lis_quad_div((LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)bb.hi,(LIS_QUAD *)rr.hi);
			tmp.hi[0] = s->value[ii];
			tmp.lo[0] = s->value_lo[ii];
			lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)tmp.hi);
			lis_quad_mul((LIS_QUAD *)bb.hi,(LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)tmp.hi);
			lis_quad_minus((LIS_QUAD *)aa.hi);
			s->value[i1] = aa.hi[0];
			s->value_lo[i1] = aa.lo[0];
			s->value[ii] = bb.hi[0];
			s->value_lo[ii] = bb.lo[0];

			lis_quad_mul((LIS_QUAD *)aa.hi,(LIS_QUAD *)&h[ii+cs],(LIS_QUAD *)&h[ii+iih]);
			lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[ii+sn],(LIS_QUAD *)&h[i1+iih]);
			lis_quad_add((LIS_QUAD *)aa.hi,(LIS_QUAD *)aa.hi,(LIS_QUAD *)tmp.hi);
			h[ii+iih].hi = aa.hi[0];
			h[ii+iih].lo = aa.lo[0];

			/* FGMRES supports NRM2_R: use relative projected residual units. */
			nrm2 = fabs(s->value[i1]) * solver->bnrm;

			if( output )
			{
				if( output & LIS_PRINT_MEM ) solver->rhistory[iter] = nrm2;
				if( output & LIS_PRINT_OUT ) lis_print_rhistory(comm,iter,nrm2);
			}

			lis_solver_monitor_residual(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED);
			candidate = lis_solver_test_convergence(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_PROJECTED,
				tol >= nrm2);
			if( candidate ) break;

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
					lis_free(h);
					LIS_DEBUG_FUNC_OUT;
					return LIS_MAXITER;
				}
			}
		} while( i<m && iter <maxiter );

		/* Solve H * Y = S for upper Hessenberg matrix H */
		tmp.hi[0] = s->value[ii];
		tmp.lo[0] = s->value_lo[ii];
		/* Guard the quad FGMRES back substitution. */
		if( ((h[ii+iih]).hi==0.0 && (h[ii+iih]).lo==0.0) || (h[ii+iih]).hi!=(h[ii+iih]).hi || (h[ii+iih]).lo!=(h[ii+iih]).lo )
		{
			solver->retcode = LIS_BREAKDOWN;
			solver->iter    = iter;
			solver->resid   = nrm2;
			solver->ptime   = ptime;
			lis_free(h);
			LIS_DEBUG_FUNC_OUT;
			return LIS_BREAKDOWN;
		}

		lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[ii+iih]);
		s->value[ii] = tmp.hi[0];
		s->value_lo[ii] = tmp.lo[0];
		for(k=1;k<=ii;k++)
		{
			jj = ii-k;
			t.hi[0]  = s->value[jj];
			t.lo[0]  = s->value_lo[jj];
			for(j=jj+1;j<=ii;j++)
			{
				tmp.hi[0] = s->value[j];
				tmp.lo[0] = s->value_lo[j];
				lis_quad_mul((LIS_QUAD *)tmp.hi,(LIS_QUAD *)tmp.hi,(LIS_QUAD *)&h[jj+j*h_dim]);
				lis_quad_sub((LIS_QUAD *)t.hi,(LIS_QUAD *)t.hi,(LIS_QUAD *)tmp.hi);
			}
			/* Guard the quad FGMRES back substitution. */
			if( ((h[jj+jj*h_dim]).hi==0.0 && (h[jj+jj*h_dim]).lo==0.0) || (h[jj+jj*h_dim]).hi!=(h[jj+jj*h_dim]).hi || (h[jj+jj*h_dim]).lo!=(h[jj+jj*h_dim]).lo )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			lis_quad_div((LIS_QUAD *)tmp.hi,(LIS_QUAD *)t.hi,(LIS_QUAD *)&h[jj+jj*h_dim]);
			s->value[jj] = tmp.hi[0];
			s->value_lo[jj] = tmp.lo[0];
		}
		/* x = x + y * z */
		for(j=0;j<=ii;j++)
		{
			aa.hi[0] = s->value[j];
			aa.lo[0] = s->value_lo[j];
			lis_vector_axpyex_mmm(aa,z[j],x);
		}

		/*
		 * The projected quad FGMRES residual is only a
		 * convergence candidate. Form the explicit residual
		 * of the updated iterate before accepting success.
		 */
		lis_matvec(A,x,v[0]);
		lis_vector_xpay(b,-1.0,v[0]);
		memset(v[0]->value_lo,0,n*sizeof(LIS_SCALAR));
		lis_vector_nrm2(v[0],&rnorm);

		if( candidate )
		{
			lis_solver_get_residual[0](v[0],solver,&nrm2);

			if( nrm2!=nrm2 || fabs(nrm2)>LIS_SCALAR_MAX )
			{
				solver->retcode = LIS_BREAKDOWN;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_BREAKDOWN;
			}

			lis_solver_monitor_residual(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_TRUE);

			if( lis_solver_test_convergence(
				solver,iter,nrm2,tol,
				LIS_SOLVER_RESIDUAL_TRUE,
				tol >= nrm2) )
			{
				solver->retcode = LIS_SUCCESS;
				solver->iter    = iter;
				solver->resid   = nrm2;
				solver->ptime   = ptime;
				lis_free(h);
				LIS_DEBUG_FUNC_OUT;
				return LIS_SUCCESS;
			}
		}

		bnrm2 = 1.0/rnorm;
	}

	solver->retcode   = LIS_MAXITER;
	solver->iter      = iter+1;
	solver->resid     = nrm2;
	lis_free(h);
	LIS_DEBUG_FUNC_OUT;
	return LIS_MAXITER;
}
#endif


/* Variable-width block Arnoldi with a separate flexible search basis.
 * Existing scalar GMRES and FGMRES remain unchanged. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#define BFG_K LIS_BLOCK_FGMRES_MAX_RHS
#define BFG_M LIS_BLOCK_FGMRES_MAX_RESTART
#define BFG_N (BFG_K+BFG_M)

/* Scaled sum of squares preserves tiny nonzero residuals. */
static LIS_INT lis_bfg_norm2(LIS_VECTOR v,LIS_REAL *norm)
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


/* Two-pass MGS. A dependent column contributes its projected
 * coefficients but does not append another orthonormal direction. */
static LIS_INT lis_bfg_orthogonalize(LIS_VECTOR w,LIS_VECTOR v[],
    LIS_INT *nv,LIS_INT capacity,LIS_SCALAR *coeff)
{
    LIS_INT i,j,pass,err;
    LIS_REAL before,after;
    LIS_SCALAR dot;
    memset(coeff,0,BFG_N*sizeof(*coeff));
    err=lis_bfg_norm2(w,&before);if(err)return err;
    if(!isfinite((double)before))return LIS_BREAKDOWN;
    for(pass=0;pass<2;pass++)
        for(i=0;i<*nv;i++)
        {
            err=lis_vector_dot(v[i],w,&dot);if(err)return err;
            if(!isfinite((double)dot))return LIS_BREAKDOWN;
            coeff[i]+=dot;
            if(!isfinite((double)coeff[i]))return LIS_BREAKDOWN;
            err=lis_vector_axpy(-dot,v[i],w);if(err)return err;
        }
    err=lis_bfg_norm2(w,&after);if(err)return err;
    if(!isfinite((double)after))return LIS_BREAKDOWN;
    if(after==0 || after<=before*(64.0*DBL_EPSILON))return LIS_SUCCESS;
    if(*nv>=capacity || *nv>=BFG_N)return LIS_ERR_ILL_ARG;
    coeff[*nv]=after;
    for(j=0;j<w->n;j++)v[*nv]->value[j]=w->value[j]/after;
    (*nv)++;
    return LIS_SUCCESS;
}

/* Rank-revealing least squares by column-pivoted Givens QR.
 * H and F are overwritten. Each RHS shares the same orthogonal
 * transformations; free components of a rank-deficient solution
 * are set to zero (a basic least-squares solution). */
static LIS_INT lis_bfg_least_squares(LIS_INT rows,LIS_INT cols,LIS_INT k,
    LIS_SCALAR h[BFG_N][BFG_M],LIS_SCALAR f[BFG_N][BFG_K],
    LIS_SCALAR y[BFG_M][BFG_K],LIS_INT perm[BFG_M],LIS_INT *rank)
{
    LIS_INT i,j,l,p,t;
    double best,norm,scale=0,a,b,c,s,u,w,threshold;
    for(j=0;j<cols;j++)
    {
        perm[j]=j;
        norm=0;
        for(i=0;i<rows;i++)norm=hypot(norm,h[i][j]);
        if(!isfinite(norm))return LIS_BREAKDOWN;
        if(norm>scale)scale=norm;
        for(l=0;l<k;l++)y[j][l]=0;
    }
    *rank=0;
    if(scale==0)return LIS_SUCCESS;
    threshold=64.0*DBL_EPSILON*(double)cols;
    for(j=0;j<cols && j<rows;j++)
    {
        best=0;p=j;
        for(l=j;l<cols;l++)
        {
            norm=0;
            for(i=j;i<rows;i++)norm=hypot(norm,h[i][l]);
            if(!isfinite(norm))return LIS_BREAKDOWN;
            if(norm>best){best=norm;p=l;}
        }
        if(!(best/scale>threshold))break;
        if(p!=j)
        {
            t=perm[j];perm[j]=perm[p];perm[p]=t;
            for(i=0;i<rows;i++)
            {u=h[i][j];h[i][j]=h[i][p];h[i][p]=u;}
        }
        for(i=rows-1;i>j;i--)
        {
            a=h[j][j];b=h[i][j];
            if(b==0)continue;
            norm=hypot(a,b);
            if(!isfinite(norm) || norm==0)return LIS_BREAKDOWN;
            c=a/norm;s=b/norm;
            h[j][j]=norm;h[i][j]=0;
            for(l=j+1;l<cols;l++)
            {
                u=h[j][l];w=h[i][l];
                h[j][l]=c*u+s*w;h[i][l]=-s*u+c*w;
            }
            for(l=0;l<k;l++)
            {
                u=f[j][l];w=f[i][l];
                f[j][l]=c*u+s*w;f[i][l]=-s*u+c*w;
            }
        }
        if(!isfinite((double)h[j][j]) || fabs(h[j][j])/scale<=threshold)
            break;
        (*rank)++;
    }
    for(l=0;l<k;l++)
        for(i=*rank;i-->0;)
        {
            u=f[i][l];
            for(j=i+1;j<*rank;j++)u-=h[i][j]*y[j][l];
            y[i][l]=u/h[i][i];
            if(!isfinite((double)y[i][l]))return LIS_BREAKDOWN;
        }
    return LIS_SUCCESS;
}

static LIS_INT lis_bfg_residual(void *block_workspace,LIS_MATRIX a,LIS_INT k,LIS_VECTOR b[],
    LIS_VECTOR x[],LIS_VECTOR r[],const LIS_REAL *bn,LIS_REAL *rel)
{
    LIS_INT i,err;
    LIS_REAL norm;
    err=LIS_BLOCK_WORK_PRODUCT(block_workspace,a,k,x,r,1);if(err)return err;
    for(i=0;i<k;i++)
    {
        err=lis_vector_scale(-1.0,r[i]);if(err)return err;
        err=lis_vector_axpy(1.0,b[i],r[i]);if(err)return err;
        err=lis_bfg_norm2(r[i],&norm);if(err)return err;
        rel[i]=bn[i]>0?norm/bn[i]:norm;
        if(!isfinite((double)rel[i]))return LIS_BREAKDOWN;
    }
    return LIS_SUCCESS;
}

static LIS_INT lis_bfg_vector_ok(LIS_MATRIX a,LIS_VECTOR v)
{
    return v && v->label==LIS_LABEL_VECTOR && v->value &&
        v->precision==LIS_PRECISION_DEFAULT && !v->is_scaled &&
        v->n==a->n && v->gn==a->gn && v->np==a->np &&
        v->is==a->is && v->ie==a->ie && v->nprocs==1 &&
        v->comm==a->comm;
}

static LIS_INT lis_bfg_overlap(LIS_VECTOR a,LIS_VECTOR b,size_t bytes)
{
    uintptr_t x=(uintptr_t)a->value,y=(uintptr_t)b->value;
    return (x>=y ? x-y : y-x)<bytes;
}
#endif

/* Experimental named fixed-diagonal callback, retained for compatibility.
 * The resident path recognizes this exact function only. A caller's
 * arbitrary callback retains its invocation order and error semantics. */
LIS_INT lis_bfg_diag_precon(LIS_INT direction,LIS_VECTOR v,LIS_VECTOR z,void *data)
{
    (void)direction;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)v;(void)z;(void)data;return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR d=(LIS_VECTOR)data;LIS_INT i;
    if(!v || !z || !d || v->label!=LIS_LABEL_VECTOR || z->label!=LIS_LABEL_VECTOR ||
       d->label!=LIS_LABEL_VECTOR || !v->value || !z->value || !d->value ||
       v->n<=0 || v->n!=d->n || v->n!=z->n ||
       v->precision!=LIS_PRECISION_DEFAULT || z->precision!=LIS_PRECISION_DEFAULT ||
       d->precision!=LIS_PRECISION_DEFAULT || sizeof(LIS_SCALAR)!=sizeof(double))
        return LIS_ERR_ILL_ARG;
    for(i=0;i<v->n;++i){
        double a=d->value[i],b=v->value[i];
        if(!isfinite(a) || a==0. || !isfinite(b*a))return LIS_BREAKDOWN;
    }
    for(i=0;i<v->n;++i)z->value[i]=d->value[i]*v->value[i];
    return LIS_SUCCESS;
#endif
}
#undef __FUNC__
#define __FUNC__ "lis_solve_block_fgmres"
LIS_INT lis_solve_block_fgmres(LIS_MATRIX a,LIS_INT k,LIS_VECTOR b[],
    LIS_VECTOR x[],LIS_INT max_directions,LIS_INT restart,LIS_REAL tol,
    LIS_BLOCK_FGMRES_PRECON precon,void *user_data,
    LIS_INT *directions,LIS_INT *block_matvecs,LIS_REAL relative_residual[])
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)a;(void)k;(void)b;(void)x;(void)max_directions;(void)restart;
    (void)tol;(void)precon;(void)user_data;(void)directions;
    (void)block_matvecs;(void)relative_residual;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"block FGMRES requires a non-MPI real build\n");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR v[BFG_N]={0},z[BFG_M]={0},r[BFG_K]={0},w[BFG_K]={0},invdiag=NULL;
    LIS_SCALAR h[BFG_N][BFG_M],f[BFG_N][BFG_K],y[BFG_M][BFG_K];
    LIS_REAL bn[BFG_K],norm;
    void *block_workspace=NULL;
    LIS_SCALAR projection[BFG_N];
    LIS_INT perm[BFG_M],i,j,q,nv,used,width,cap,rank,active,err;
    size_t bytes;
    if(!a || !b || !x || !directions || !block_matvecs ||
       !relative_residual || k<1 || k>BFG_K ||
       max_directions<0 || restart<k || restart>BFG_M ||
       !isfinite((double)tol) || !(tol>0))
        return LIS_ERR_ILL_ARG;
    if(sizeof(LIS_SCALAR)!=8 || a->nprocs!=1 ||
       a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(a->label!=LIS_LABEL_MATRIX || a->status<=LIS_MATRIX_ASSEMBLING ||
       a->n<=0 || a->n!=a->gn || (size_t)a->n>SIZE_MAX/sizeof(LIS_SCALAR))
        return LIS_ERR_ILL_ARG;
    bytes=(size_t)a->n*sizeof(LIS_SCALAR);
    for(j=0;j<k;j++)
        if(!lis_bfg_vector_ok(a,b[j]) || !lis_bfg_vector_ok(a,x[j]))
            return LIS_ERR_ILL_ARG;
    for(j=0;j<k;j++)
        for(i=0;i<k;i++)
            if(lis_bfg_overlap(x[j],b[i],bytes) ||
               (i!=j && lis_bfg_overlap(x[j],x[i],bytes)))
                return LIS_ERR_ILL_ARG;
    if(precon==lis_bfg_diag_precon){
        invdiag=(LIS_VECTOR)user_data;
        if(!lis_bfg_vector_ok(a,invdiag))return LIS_ERR_ILL_ARG;
        for(j=0;j<k;++j)if(lis_bfg_overlap(invdiag,x[j],bytes))return LIS_ERR_ILL_ARG;
        for(i=0;i<a->n;++i)if(!isfinite(invdiag->value[i]) || invdiag->value[i]==0.)return LIS_ERR_ILL_ARG;
    }
    block_workspace=LIS_BLOCK_WORK_BEGIN();
    *directions=*block_matvecs=0;
    for(j=0;j<k;j++)relative_residual[j]=HUGE_VAL;
    for(j=0;j<k;j++)
    {
        err=lis_bfg_norm2(b[j],&bn[j]);if(err)goto done;
        if(!isfinite((double)bn[j])){err=LIS_BREAKDOWN;goto done;}
        err=lis_vector_duplicate(a,&r[j]);if(err)goto done;
    }
    err=lis_bfg_residual(block_workspace,a,k,b,x,r,bn,relative_residual);if(err)goto done;
    active=0;
    for(j=0;j<k;j++)if(relative_residual[j]>tol)active++;
    if(!active){err=LIS_SUCCESS;goto done;}
    if(!max_directions){err=LIS_MAXITER;goto done;}
#ifdef LIS_BLOCK_FGMRES_RESIDENT
    if((!precon || invdiag) && active==k && lis_opencl_block_fgmres_trial(block_workspace,a,k,b,x,r,invdiag,bn,
        max_directions,restart,tol,directions,block_matvecs,relative_residual,lis_bfg_least_squares)){
        err=LIS_SUCCESS;goto done;
    }
#endif
    for(j=0;j<k;j++)
    {err=lis_vector_duplicate(a,&w[j]);if(err)goto done;}
    for(i=0;i<restart+k;i++)
    {err=lis_vector_duplicate(a,&v[i]);if(err)goto done;}
    for(i=0;i<restart;i++)
    {err=lis_vector_duplicate(a,&z[i]);if(err)goto done;}
    while(*directions<max_directions)
    {
        memset(h,0,sizeof(h));memset(f,0,sizeof(f));
        nv=0;used=0;
        cap=max_directions-*directions;
        if(cap>restart)cap=restart;
        /* Initial residual QR with dependent and converged columns
         * deflated. F contains coordinates for all unconverged RHS. */
        for(j=0;j<k;j++)
        {
            if(relative_residual[j]<=tol)continue;
            err=lis_bfg_orthogonalize(r[j],v,&nv,restart+k,projection);
            if(err)goto done;
            for(i=0;i<nv;i++)f[i][j]=projection[i];
        }
        if(!nv){err=LIS_BREAKDOWN;goto done;}
        /* Process the current frontier together. Its width cannot
         * exceed the initial rank; each column appends at most one. */
        while(used<cap && used<nv)
        {
            width=nv-used;
            if(width>cap-used)width=cap-used;
            if(width>k){err=LIS_BREAKDOWN;goto done;}
            for(q=0;q<width;q++)
            {
                if(precon)
                {
                    err=lis_vector_set_all(0,z[used+q]);if(err)goto done;
                    LIS_CALLBACK_INVOKE(err,precon(*directions+q,
                        v[used+q],z[used+q],user_data));
                }
                else err=lis_vector_copy(v[used+q],z[used+q]);
                if(err)goto done;
                err=lis_bfg_norm2(z[used+q],&norm);if(err)goto done;
                if(!isfinite((double)norm)){err=LIS_BREAKDOWN;goto done;}
            }
            err=LIS_BLOCK_WORK_PRODUCT(block_workspace,a,width,z+used,w,0);if(err)goto done;
            (*block_matvecs)++;
            for(q=0;q<width;q++)
            {
                err=lis_bfg_orthogonalize(w[q],v,&nv,restart+k,projection);
                if(err)goto done;
                for(i=0;i<nv;i++)h[i][used+q]=projection[i];
            }
            used+=width;*directions+=width;
        }
        err=lis_bfg_least_squares(nv,used,k,h,f,y,perm,&rank);if(err)goto done;
        if(!rank){err=LIS_BREAKDOWN;goto done;}
        for(j=0;j<k;j++)
        {
            if(relative_residual[j]<=tol)continue;
            for(i=0;i<rank;i++)
            {err=lis_vector_axpy(y[i][j],z[perm[i]],x[j]);if(err)goto done;}
        }
        err=lis_bfg_residual(block_workspace,a,k,b,x,r,bn,relative_residual);if(err)goto done;
        active=0;
        for(j=0;j<k;j++)if(relative_residual[j]>tol)active++;
        if(!active){err=LIS_SUCCESS;goto done;}
    }
    err=LIS_MAXITER;
done:
    LIS_BLOCK_WORK_END(block_workspace);
    for(i=0;i<BFG_M;i++)if(z[i])lis_vector_destroy(z[i]);
    for(i=0;i<BFG_N;i++)if(v[i])lis_vector_destroy(v[i]);
    for(j=0;j<BFG_K;j++)
    {
        if(w[j])lis_vector_destroy(w[j]);
        if(r[j])lis_vector_destroy(r[j]);
    }
    return err;
#endif
}
