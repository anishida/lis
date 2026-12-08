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
#include <math.h>
#include <stdint.h> /* SIZE_MAX */
#include <limits.h> /* INT_MAX, LLONG_MAX */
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

#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#define LIS_OPENCL_CSR_ENABLED
#include "lis_matvec_opencl.h"

/* A solve owns one thread-local scope; nested solves restore their parent.
 * An idle context/program cache retains no mutable solve resources.
 */
typedef struct lis_opencl_scope {
    lis_opencl_state state;
    struct lis_opencl_scope *previous;
} lis_opencl_scope;

static _Thread_local lis_opencl_scope *lis_opencl_current_scope;

/* A failed nested allocation must never borrow the parent's resources.
 * Suspension tokens require no heap allocation and nest in LIFO order. */
static _Thread_local size_t lis_opencl_suspended;
static _Thread_local char lis_opencl_suspended_token;

static int lis_opencl_requested(void)
{
    const char *enabled = getenv("LIS_OPENCL");
    return !lis_opencl_suspended && enabled && strcmp(enabled, "1") == 0 &&
        lis_opencl_generic_allowed(1,getenv("LIS_OPENCL_GENERIC_SPMV"));
}

void *lis_opencl_solve_begin(void)
{
    lis_opencl_scope *scope;
    if (!lis_opencl_requested()) {
        if (!lis_opencl_current_scope && !lis_opencl_suspended) return NULL;
        ++lis_opencl_suspended;
        return &lis_opencl_suspended_token;
    }
#ifdef LIS_OPENCL_TEST_CPU_DEVICE
    {
        const char *fail=getenv("LIS_OPENCL_TEST_SCOPE_FAIL");
        scope=fail && !strcmp(fail,"1")?NULL:calloc(1,sizeof(*scope));
    }
#else
    scope=calloc(1,sizeof(*scope));
#endif
    if (!scope) {
        ++lis_opencl_suspended;
        return &lis_opencl_suspended_token;
    }
    scope->previous = lis_opencl_current_scope;
    lis_opencl_current_scope = scope;
    return scope;
}

static void lis_opencl_report_spmv(const lis_opencl_state *state)
{
    if(lis_opencl_verbose() && state->spmv_scalar_calls)
        fprintf(stderr,"LIS OpenCL: scalar CSR SpMV launches=%zu, CSR uploads=%zu\n",
            state->spmv_scalar_calls,state->matrix_uploads);
}

void lis_opencl_solve_end(void *token)
{
    lis_opencl_scope *scope;
    if(token==&lis_opencl_suspended_token) {
        if(lis_opencl_suspended) --lis_opencl_suspended;
        return;
    }
    scope=token;
    if (lis_opencl_suspended || !scope || scope != lis_opencl_current_scope) return;
    lis_opencl_current_scope = scope->previous;
    lis_opencl_report_spmv(&scope->state);
    lis_opencl_state_release(&scope->state,1);
    free(scope);
}
void lis_opencl_finalize_cache(void) { lis_opencl_cache_clear(); }

static int lis_opencl_dispatch_csr(LIS_MATRIX A,const LIS_SCALAR *x,LIS_SCALAR *y)
{
    lis_opencl_scope *scope=lis_opencl_current_scope;
    if (!lis_opencl_requested() || A->is_splited || A->np!=A->n ||
        !lis_opencl_generic_allowed(scope!=NULL,getenv("LIS_OPENCL_GENERIC_SPMV")))
        return 0;
    return lis_opencl_csr_spmv_cached(&scope->state,A->n,A->nnz,A->ptr,A->index,A->value,x,y);
}
#endif

void lis_matvec_csr(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT	i,j;
	LIS_INT	n;
	LIS_INT	is,ie;
	LIS_INT	j0;
	LIS_INT	*jj0;
	LIS_SCALAR *vv0;
	LIS_SCALAR t0;

	n     = A->n;
#ifdef LIS_OPENCL_CSR_ENABLED
	if (lis_opencl_dispatch_csr(A, x, y)) return;
#endif
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j,is,ie,j0,t0)
		#endif
		for(i=0;i<n;i++)
		{
			t0  = A->D->value[i]*x[i];

			is = A->L->ptr[i];
			ie = A->L->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0  = A->L->index[j+0];
				t0 += A->L->value[j+ 0]*x[j0];
			}
			is = A->U->ptr[i];
			ie = A->U->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0  = A->U->index[j+0];
				t0 += A->U->value[j+ 0]*x[j0];
			}
			y[i] = t0;
		}
	}
	else
	{
		jj0 = A->index;
		vv0 = A->value;
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j,is,ie,j0,t0)
		#endif
		for(i=0;i<n;i++)
		{
			t0  = 0;

			is = A->ptr[i];
			ie = A->ptr[i+1];
			for(j=is;j<ie-0;j+=1)
			{
				j0 = jj0[j+0];
				t0 += vv0[j+ 0]*x[j0];
			}
			y[i] = t0;
		}
	}
}

#ifdef _OPENMP
/* Allocation-free serial fallback for transpose SpMV, used when the
 * OpenMP thread-private reduction buffer cannot safely be allocated. */
static void
lis_matvech_csr_serial_fallback(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
    LIS_INT i,j,js,je,jj;
    LIS_INT n=A->n,np=A->np;
    LIS_SCALAR t;
    if(A->is_splited)
    {
        for(i=0;i<np;i++) y[i]=conj(A->D->value[i])*x[i];
        for(i=0;i<n;i++)
        {
            t=x[i];
            js=A->L->ptr[i]; je=A->L->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->L->index[j];
                y[jj]+=conj(A->L->value[j])*t;
            }
            js=A->U->ptr[i]; je=A->U->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->U->index[j];
                y[jj]+=conj(A->U->value[j])*t;
            }
        }
    }
    else
    {
        for(i=0;i<np;i++) y[i]=(LIS_SCALAR)0.0;
        for(i=0;i<n;i++)
        {
            t=x[i];
            js=A->ptr[i]; je=A->ptr[i+1];
            for(j=js;j<je;j++)
            {
                jj=A->index[j];
                y[jj]+=conj(A->value[j])*t;
            }
        }
    }
}

static LIS_SCALAR *
lis_matvech_csr_thread_scratch(LIS_INT nthreads,LIS_INT np)
{
    size_t threads,rows;
    if(nthreads<=0 || np<=0) return NULL;
    threads=(size_t)nthreads;
    rows=(size_t)np;
    /* The allocation and the legacy k*np/j*np index arithmetic need
     * separate bounds: size_t may be wider than LIS_INT. */
    if(threads>SIZE_MAX/rows ||
       threads*rows>SIZE_MAX/sizeof(LIS_SCALAR) ||
       threads>(sizeof(LIS_INT)<=sizeof(int) ?
                (size_t)INT_MAX/rows : (size_t)LLONG_MAX/rows))
        return NULL;
    return (LIS_SCALAR *)lis_malloc(
        threads*rows*sizeof(LIS_SCALAR),"lis_matvech_csr::w");
}

#endif /* _OPENMP */

void lis_matvech_csr(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT i,j,js,je,jj;
	LIS_INT n,np;
	LIS_SCALAR t;
	#ifdef _OPENMP
		LIS_INT k,nprocs;
		LIS_SCALAR *w;
	#endif

	n    = A->n;
	np   = A->np;
#ifdef _OPENMP
	/* With one worker, unsplit CSR can use the existing serial scatter
	 * order without scratch allocation, memset or a parallel region.
	 * Split CSR intentionally keeps its established OpenMP path. */
	if(!A->is_splited && omp_get_max_threads()==1)
	{
		lis_matvech_csr_serial_fallback(A,x,y);
		return;
	}
#endif
	if( A->is_splited )
	{
		#ifdef _OPENMP
			nprocs = omp_get_max_threads();
			w = lis_matvech_csr_thread_scratch(nprocs,np);
			if(w==NULL)
			{
				fprintf(stderr,"LIS CSR transpose SpMV: OpenMP scratch unavailable; using serial fallback\n");
				lis_matvech_csr_serial_fallback(A,x,y);
				return;
			}
			#pragma omp parallel private(i,j,js,je,t,jj,k)
			{
				k = omp_get_thread_num();
				#pragma omp for
				for(j=0;j<nprocs;j++)
				{
					memset( &w[j*np], 0, np*sizeof(LIS_SCALAR) );
				}
				#pragma omp for 
				for(i=0; i<n; i++)
				{
					js = A->L->ptr[i];
					je = A->L->ptr[i+1];
					t = x[i];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->L->index[j];
						w[jj] += conj(A->L->value[j]) * t;
					}
					js = A->U->ptr[i];
					je = A->U->ptr[i+1];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->U->index[j];
						w[jj] += conj(A->U->value[j]) * t;
					}
				}
				#pragma omp for 
				for(i=0;i<np;i++)
				{
					t = 0.0;
					for(j=0;j<nprocs;j++)
					{
						t += w[j*np+i];
					}
					y[i] = conj(A->D->value[i]) * x[i] + t;
				}
			}
			lis_free(w);
		#else
			for(i=0; i<np; i++)
			{
				y[i] = conj(A->D->value[i]) * x[i];
			}
			for(i=0; i<n; i++)
			{
				js = A->L->ptr[i];
				je = A->L->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->L->index[j];
					y[jj] += conj(A->L->value[j]) * t;
				}
			}
			for(i=0; i<n; i++)
			{
				js = A->U->ptr[i];
				je = A->U->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->U->index[j];
					y[jj] += conj(A->U->value[j]) * t;
				}
			}
		#endif
	}
	else
	{
		#ifdef _OPENMP
			nprocs = omp_get_max_threads();
			w = lis_matvech_csr_thread_scratch(nprocs,np);
			if(w==NULL)
			{
				fprintf(stderr,"LIS CSR transpose SpMV: OpenMP scratch unavailable; using serial fallback\n");
				lis_matvech_csr_serial_fallback(A,x,y);
				return;
			}
			#pragma omp parallel private(i,j,js,je,t,jj,k)
			{
				k = omp_get_thread_num();
				#pragma omp for
				for(j=0;j<nprocs;j++)
				{
					memset( &w[j*np], 0, np*sizeof(LIS_SCALAR) );
				}
				#pragma omp for 
				for(i=0; i<n; i++)
				{
					js = A->ptr[i];
					je = A->ptr[i+1];
					t = x[i];
					for(j=js;j<je;j++)
					{
						jj  = k*np+A->index[j];
						w[jj] += conj(A->value[j]) * t;
					}
				}
				#pragma omp for 
				for(i=0;i<np;i++)
				{
					t = 0.0;
					for(j=0;j<nprocs;j++)
					{
						t += w[j*np+i];
					}
					y[i] = t;
				}
			}
			lis_free(w);
		#else
			for(i=0; i<np; i++)
			{
				y[i] = 0.0;
			}
			for(i=0; i<n; i++)
			{
				js = A->ptr[i];
				je = A->ptr[i+1];
				t = x[i];
				for(j=js;j<je;j++)
				{
					jj  = A->index[j];
					y[jj] += conj(A->value[j]) * t;
				}
			}
		#endif
	}
}


