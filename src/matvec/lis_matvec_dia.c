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
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

void lis_matvec_dia(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT i,j,is,ie,js,je,jj,ii;
	LIS_INT n,np,nnd,k;
	LIS_INT my_rank,nprocs;

	if( A->is_splited )
	{
		n      = A->n;
		np     = A->np;
		#ifdef _OPENMP
		#pragma omp parallel private(i,j,k,is,ie,jj,js,je,ii,my_rank)
		#endif
		{
			#ifdef _OPENMP
				nprocs  = omp_get_max_threads();
				my_rank = omp_get_thread_num();
			#else
				nprocs  = 1;
				my_rank = 0;
			#endif
			LIS_GET_ISIE(my_rank,nprocs,n,is,ie)

			#ifdef USE_VEC_COMP
			#pragma cdir nodep
			#pragma _NEC ivdep
			#endif
			for(i=is;i<ie;i++)
			{ 
				y[i] = A->D->value[i] * x[i];
			}
			for(j=0;j<A->L->nnd;j++)
			{
				jj = A->L->index[j];
				js = _max(is,-jj);
				#ifdef USE_MPI
					je = jj<=(np-n)?ie:_min(ie,np-jj);
				#else
					je = _min(ie,n-jj);
				#endif
				k  = is*A->L->nnd + j*(ie-is);
				ii = js-is;
				#ifdef USE_VEC_COMP
				#pragma cdir nodep
				#pragma _NEC ivdep
				#endif
				for(i=js;i<je;i++)
				{ 
					y[i] += A->L->value[k + ii] * x[jj+i];
					ii++;
				}
			}
			for(j=0;j<A->U->nnd;j++)
			{
				jj = A->U->index[j];
				js = _max(is,-jj);
				#ifdef USE_MPI
					je = jj<=(np-n)?ie:_min(ie,np-jj);
				#else
					je = _min(ie,n-jj);
				#endif
				k  = is*A->U->nnd + j*(ie-is);
				ii = js-is;
				#ifdef USE_VEC_COMP
				#pragma cdir nodep
				#pragma _NEC ivdep
				#endif
				for(i=js;i<je;i++)
				{ 
					y[i] += A->U->value[k + ii] * x[jj+i];
					ii++;
				}
			}
		}
	}
	else
	{
		n      = A->n;
		np     = A->np;
		nnd    = A->nnd;

		#ifdef _OPENMP
		#pragma omp parallel private(i,j,k,is,ie,jj,js,je,ii,my_rank)
		#endif
		{
			#ifdef _OPENMP
				nprocs  = omp_get_max_threads();
				my_rank = omp_get_thread_num();
			#else
				nprocs  = 1;
				my_rank = 0;
			#endif
			LIS_GET_ISIE(my_rank,nprocs,n,is,ie)

			#ifdef USE_VEC_COMP
			#pragma cdir nodep
			#pragma _NEC ivdep
			#endif
			for(i=is; i<ie; i++)
			{
				y[i] = 0.0;
			}
			for(j=0;j<nnd;j++)
			{
				jj = A->index[j];
				js = _max(is,-jj);
				#ifdef USE_MPI
					je = jj<=(np-n)?ie:_min(ie,np-jj);
				#else
					je = _min(ie,n-jj);
				#endif
				k  = is*nnd + j*(ie-is);
				ii = js-is;
				#ifdef USE_VEC_COMP
				#pragma cdir nodep
				#pragma _NEC ivdep
				#endif
				for(i=js;i<je;i++)
				{ 
					y[i] += A->value[k + ii] * x[jj+i];
					ii++;
				}
			}
		}
	}
}

/* z += M^H*x for the rows is,...,ie-1 of M, which is stored by diagonals */
static void lis_matvech_dia_add(LIS_INT is, LIS_INT ie, LIS_INT n, LIS_INT np, LIS_INT nnd, LIS_INT index[], LIS_SCALAR value[], LIS_SCALAR x[], LIS_SCALAR z[])
{
	LIS_INT i,j,k,js,je,jj;

	for(j=0;j<nnd;j++)
	{
		jj = index[j];
		js = _max(is,-jj);
		#ifdef USE_MPI
			je = jj<=(np-n)?ie:_min(ie,np-jj);
		#else
			je = _min(ie,n-jj);
		#endif
		k  = is*nnd + j*(ie-is) - is;
		#ifdef USE_VEC_COMP
		#pragma cdir nodep
		#pragma _NEC ivdep
		#endif
		for(i=js;i<je;i++)
		{
			z[jj+i] += conj(value[k+i]) * x[i];
		}
	}
}

void lis_matvech_dia(LIS_MATRIX A, LIS_SCALAR x[], LIS_SCALAR y[])
{
	LIS_INT i,is,ie;
	LIS_INT n,np;
	#ifdef _OPENMP
		LIS_INT j,my_rank,nprocs;
		LIS_SCALAR t,*w,*z;
	#endif

	n  = A->n;
	np = A->np;

	#ifdef _OPENMP
		nprocs = omp_get_max_threads();
		w = (LIS_SCALAR *)lis_malloc( nprocs*np*sizeof(LIS_SCALAR),"lis_matvech_dia::w" );
		#pragma omp parallel private(i,j,is,ie,t,z,my_rank)
		{
			my_rank = omp_get_thread_num();
			LIS_GET_ISIE(my_rank,nprocs,n,is,ie);
			z = &w[my_rank*np];

			#pragma omp for
			for(j=0;j<nprocs;j++)
			{
				memset( &w[j*np], 0, np*sizeof(LIS_SCALAR) );
			}
			if( A->is_splited )
			{
				for(i=is;i<ie;i++)
				{
					z[i] += conj(A->D->value[i]) * x[i];
				}
				lis_matvech_dia_add(is,ie,n,np,A->L->nnd,A->L->index,A->L->value,x,z);
				lis_matvech_dia_add(is,ie,n,np,A->U->nnd,A->U->index,A->U->value,x,z);
			}
			else
			{
				lis_matvech_dia_add(is,ie,n,np,A->nnd,A->index,A->value,x,z);
			}
			#pragma omp barrier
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
		is = 0;
		ie = n;
		for(i=0;i<np;i++)
		{
			y[i] = 0.0;
		}
		if( A->is_splited )
		{
			for(i=is;i<ie;i++)
			{
				y[i] += conj(A->D->value[i]) * x[i];
			}
			lis_matvech_dia_add(is,ie,n,np,A->L->nnd,A->L->index,A->L->value,x,y);
			lis_matvech_dia_add(is,ie,n,np,A->U->nnd,A->U->index,A->U->value,x,y);
		}
		else
		{
			lis_matvech_dia_add(is,ie,n,np,A->nnd,A->index,A->value,x,y);
		}
	#endif
}
