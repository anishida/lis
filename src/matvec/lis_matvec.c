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
extern int lis_opencl_try_block_csr(LIS_MATRIX,LIS_INT,LIS_VECTOR [],LIS_VECTOR []);
#define LIS_OPENCL_BLOCK_AVAILABLE 1
#endif

LIS_MATVEC_FUNC LIS_MATVEC  = lis_matvec;
LIS_MATVEC_FUNC LIS_MATVECH = lis_matvech;


/*
 * Generic serial USER kernels backed by LIS_MATRIX_USER_GET_ROW.
 *
 * Explicit application callbacks remain the fast path.  These helpers
 * let applications exposing complete rows avoid duplicating basic
 * matrix-vector kernels.
 *
 * LIS_PRECON_ROW_SOURCE owns only a reusable maximum-row-sized buffer;
 * it never materializes storage proportional to total matrix nnz.
 */
static LIS_INT
lis_matvec_user_rows(
	LIS_MATRIX A,
	const LIS_SCALAR *x,
	LIS_SCALAR *y)
{
#ifdef _OPENMP
	if( A->user_get_row_thread_safe && omp_get_max_threads()>1 )
	{
		LIS_INT parallel_err = LIS_SUCCESS;

#pragma omp parallel
		{
			LIS_PRECON_ROW_SOURCE row;
			LIS_INT local_err;
			LIS_INT row_ready;
			LIS_INT i,k;

			local_err = lis_precon_row_source_init_mode(A,&row,LIS_TRUE);
			row_ready = (local_err==LIS_SUCCESS);
			if( local_err )
			{
#pragma omp critical(lis_user_row_error)
				{
					if( parallel_err==LIS_SUCCESS ) parallel_err = local_err;
				}
			}

			/* Every thread in the team must encounter this worksharing region. */
#pragma omp for schedule(static)
			for(i=0;i<A->n;i++)
			{
				LIS_SCALAR sum = (LIS_SCALAR)0.0;
				if( !row_ready ) continue;
				local_err = lis_precon_row_source_get(&row,i);
				if( local_err )
				{
#pragma omp critical(lis_user_row_error)
					{
						if( parallel_err==LIS_SUCCESS ) parallel_err = local_err;
					}
					continue;
				}
				for(k=0;k<row.nnz;k++)
					sum += row.value[k] * x[row.index[k]];
				y[i] = sum;
			}
			if( row_ready ) lis_precon_row_source_destroy(&row);
		}
		return parallel_err;
	}
#endif

	{
		LIS_PRECON_ROW_SOURCE row;
		LIS_INT err;
		LIS_INT i,k;
		LIS_SCALAR sum;

		err = lis_precon_row_source_init(A,&row);
		if( err ) return err;
		for(i=0;i<A->n;i++)
		{
			err = lis_precon_row_source_get(&row,i);
			if( err )
			{
				lis_precon_row_source_destroy(&row);
				return err;
			}
			sum = (LIS_SCALAR)0.0;
			for(k=0;k<row.nnz;k++) sum += row.value[k] * x[row.index[k]];
			y[i] = sum;
		}
		lis_precon_row_source_destroy(&row);
		return LIS_SUCCESS;
	}
}

static LIS_INT
lis_matvech_user_rows(
	LIS_MATRIX A,
	const LIS_SCALAR *x,
	LIS_SCALAR *y)
{
	LIS_PRECON_ROW_SOURCE row;
	LIS_INT err;
	LIS_INT i,k;

	err = lis_precon_row_source_init(A,&row);
	if( err ) return err;

	for(i=0;i<A->n;i++)
	{
		y[i] = (LIS_SCALAR)0.0;
	}

	for(i=0;i<A->n;i++)
	{
		err = lis_precon_row_source_get(&row,i);
		if( err )
		{
			lis_precon_row_source_destroy(&row);
			return err;
		}

		for(k=0;k<row.nnz;k++)
		{
			y[row.index[k]] +=
				conj(row.value[k])
				*
				x[i];
		}
	}

	lis_precon_row_source_destroy(&row);

	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_matvec"
LIS_INT lis_matvec(LIS_MATRIX A, LIS_VECTOR X, LIS_VECTOR Y)
{
	LIS_INT err,i;
	LIS_SCALAR *x,*y;

	LIS_DEBUG_FUNC_IN;

	if( A->matrix_type==LIS_MATRIX_OPERATOR )
	{
		if( X->precision!=LIS_PRECISION_DEFAULT ||
		    Y->precision!=LIS_PRECISION_DEFAULT )
		{
			LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
			           "LIS_MATRIX_OPERATOR does not support quad precision yet\n");
			return LIS_ERR_NOT_IMPLEMENTED;
		}
		if( A->operator_scale!=NULL )
		{
		        if( A->operator_A==NULL ||
		            A->operator_work==NULL )
		        {
		                LIS_SETERR(
		                        LIS_ERR_ILL_ARG,
		                        "scaled matrix operator is not initialized\n");
		                return LIS_ERR_ILL_ARG;
		        }

		        /* work = D*x */
		        for(i=0;i<A->n;i++)
		        {
		                A->operator_work->value[i] =
		                        A->operator_scale->value[i]
		                        * X->value[i];
		        }

		        /* y = A*work */
		        err = lis_matvec(
		                A->operator_A,
		                A->operator_work,
		                Y);
		        if( err ) return err;

		        /* y = D*y */
		        for(i=0;i<A->n;i++)
		        {
		                Y->value[i] *= A->operator_scale->value[i];
		        }

		        LIS_DEBUG_FUNC_OUT;
		        return LIS_SUCCESS;
		}

		if( A->operator_A==NULL || A->operator_B==NULL ||
		    A->operator_work==NULL )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
			           "LIS_MATRIX_OPERATOR is not initialized\n");
			return LIS_ERR_ILL_ARG;
		}

		err = lis_matvec(A->operator_A,X,A->operator_work);
		if( err ) return err;
		err = lis_matvec(A->operator_B,X,Y);
		if( err ) return err;
		err = lis_vector_scale(A->operator_alpha,A->operator_work);
		if( err ) return err;
		err = lis_vector_scale(A->operator_beta,Y);
		if( err ) return err;
		err = lis_vector_axpy((LIS_SCALAR)1.0,A->operator_work,Y);
		if( err ) return err;

		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}

	if( X->precision==LIS_PRECISION_DEFAULT )
	{
		x = X->value;
		y = Y->value;

		switch( A->matrix_type )
		{
		case LIS_MATRIX_CSR:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_csr(A, x, y);
			break;
		case LIS_MATRIX_BSR:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			if( A->bnr<=4 && A->bnc<=4 )
			{
				lis_matvec_bsr_xxx[A->bnr-1][A->bnc-1](A, x, y);
			}
			else
			{
				lis_matvec_bsr(A, x, y);
			}
			break;
		case LIS_MATRIX_CSC:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_csc(A, x, y);
			break;
		case LIS_MATRIX_BSC:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_bsc(A, x, y);
			break;
		case LIS_MATRIX_MSR:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_msr(A, x, y);
			break;
		case LIS_MATRIX_ELL:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_ell(A, x, y);
			break;
		case LIS_MATRIX_DIA:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_dia(A, x, y);
			break;
		case LIS_MATRIX_JAD:
			#ifdef USE_MPI
				#ifndef USE_OVERLAP
					LIS_MATVEC_SENDRECV;
				#else
					LIS_MATVEC_REALLOC;
				#endif
			#endif
			lis_matvec_jad(A, x, y);
			break;
		case LIS_MATRIX_VBR:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_vbr(A, x, y);
			break;
		case LIS_MATRIX_DNS:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_dns(A, x, y);
			break;
		case LIS_MATRIX_COO:
			#ifdef USE_MPI
				LIS_MATVEC_SENDRECV;
			#endif
			lis_matvec_coo(A, x, y);
			break;
		case LIS_MATRIX_USER:
			if( A->user_matvec!=NULL )
			{
				LIS_CALLBACK_INVOKE(err,A->user_matvec(A->user_data,x,y));
			}
			else if( A->user_get_row!=NULL )
			{
				err = lis_callback_record(lis_matvec_user_rows(A,x,y));
			}
			else
			{
				LIS_SETERR(
					LIS_ERR_NOT_IMPLEMENTED,
					"user matvec callback and row callback are not set\n");
				return LIS_ERR_NOT_IMPLEMENTED;
			}
			if( err ) return err;
			break;
		default:
			LIS_SETERR_IMP;
			return LIS_ERR_NOT_IMPLEMENTED;
			break;
		}
	}
#ifdef USE_QUAD_PRECISION
	else
	{

		switch( A->matrix_type )
		{
		case LIS_MATRIX_CSR:
			#ifdef USE_MPI
				lis_send_recv_mp(A->commtable,X);
			#endif
			#ifndef USE_FMA2_SSE2
				lis_matvec_csr_mp(A, X, Y);
			#else
				lis_matvec_csr_mp2(A, X, Y);
			#endif
			break;
		case LIS_MATRIX_CSC:
			#ifdef USE_MPI
				lis_send_recv_mp(A->commtable,X);
			#endif
			#ifndef USE_FMA2_SSE2
				lis_matvec_csc_mp(A, X, Y);
			#else
				lis_matvec_csc_mp2(A, X, Y);
			#endif
			break;
		default:
			LIS_SETERR_IMP;
			return LIS_ERR_NOT_IMPLEMENTED;
			break;
		}
	}
#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matvech"
LIS_INT lis_matvech(LIS_MATRIX A, LIS_VECTOR X, LIS_VECTOR Y)
{
	LIS_INT err,i;
	LIS_SCALAR *x,*y;

	LIS_DEBUG_FUNC_IN;

	if( A->matrix_type==LIS_MATRIX_OPERATOR )
	{
		if( X->precision!=LIS_PRECISION_DEFAULT ||
		    Y->precision!=LIS_PRECISION_DEFAULT )
		{
			LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
			           "LIS_MATRIX_OPERATOR does not support quad precision yet\n");
			return LIS_ERR_NOT_IMPLEMENTED;
		}
		if( A->operator_scale!=NULL )
		{
		        if( A->operator_A==NULL ||
		            A->operator_work==NULL )
		        {
		                LIS_SETERR(
		                        LIS_ERR_ILL_ARG,
		                        "scaled matrix operator is not initialized\n");
		                return LIS_ERR_ILL_ARG;
		        }

		        /* work = D*x */
		        for(i=0;i<A->n;i++)
		        {
		                A->operator_work->value[i] =
#ifdef _COMPLEX
		                        conj(A->operator_scale->value[i])
#else
		                        A->operator_scale->value[i]
#endif
		                        * X->value[i];
		        }

		        /* y = A*work */
		        err = lis_matvech(
		                A->operator_A,
		                A->operator_work,
		                Y);
		        if( err ) return err;

		        /* y = D*y */
		        for(i=0;i<A->n;i++)
		        {
#ifdef _COMPLEX
		                Y->value[i] *= conj(A->operator_scale->value[i]);
#else
		                Y->value[i] *= A->operator_scale->value[i];
#endif
		        }

		        LIS_DEBUG_FUNC_OUT;
		        return LIS_SUCCESS;
		}

		if( A->operator_A==NULL || A->operator_B==NULL ||
		    A->operator_work==NULL )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,
			           "LIS_MATRIX_OPERATOR is not initialized\n");
			return LIS_ERR_ILL_ARG;
		}

		err = lis_matvech(A->operator_A,X,A->operator_work);
		if( err ) return err;
		err = lis_matvech(A->operator_B,X,Y);
		if( err ) return err;
		err = lis_vector_scale(conj(A->operator_alpha),A->operator_work);
		if( err ) return err;
		err = lis_vector_scale(conj(A->operator_beta),Y);
		if( err ) return err;
		err = lis_vector_axpy((LIS_SCALAR)1.0,A->operator_work,Y);
		if( err ) return err;

		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}


	x = X->value;
	y = Y->value;

	if( X->precision==LIS_PRECISION_DEFAULT )
	{
		switch( A->matrix_type )
		{
		case LIS_MATRIX_CSR:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_csr(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_BSR:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_bsr(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_CSC:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_csc(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_BSC:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_bsc(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_MSR:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_msr(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_ELL:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_ell(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_JAD:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_jad(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_DIA:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_dia(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_VBR:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_vbr(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_DNS:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_dns(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_COO:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			lis_matvech_coo(A, x, y);
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE;
			#endif
			break;
		case LIS_MATRIX_USER:
			if( A->user_matvech!=NULL )
			{
				LIS_CALLBACK_INVOKE(err,A->user_matvech(A->user_data,x,y));
			}
			else if( A->user_get_row!=NULL )
			{
				err = lis_callback_record(lis_matvech_user_rows(A,x,y));
			}
			else
			{
				LIS_SETERR(
					LIS_ERR_NOT_IMPLEMENTED,
					"user transpose/Hermitian matvec callback and row callback are not set\n");
				return LIS_ERR_NOT_IMPLEMENTED;
			}
			if( err ) return err;
			break;
		default:
			LIS_SETERR_IMP;
			return LIS_ERR_NOT_IMPLEMENTED;
			break;
		}
	}
#ifdef USE_QUAD_PRECISION
	else
	{
		switch( A->matrix_type )
		{
		case LIS_MATRIX_CSR:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			#ifndef USE_FMA2_SSE2
				lis_matvech_csr_mp(A, X, Y);
			#else
				lis_matvech_csr_mp2(A, X, Y);
			#endif
			#ifdef USE_MPI
				lis_reduce_mp(A->commtable,Y);
			#endif
			break;
		case LIS_MATRIX_CSC:
			#ifdef USE_MPI
				LIS_MATVEC_REDUCE0;
			#endif
			#ifndef USE_FMA2_SSE2
				lis_matvech_csc_mp(A, X, Y);
			#else
				lis_matvech_csc_mp2(A, X, Y);
			#endif
			#ifdef USE_MPI
				lis_reduce_mp(A->commtable,Y);
			#endif
			break;
		default:
			LIS_SETERR_IMP;
			return LIS_ERR_NOT_IMPLEMENTED;
			break;
		}
	}
#endif
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_matvec_block"
LIS_INT lis_matvec_block(
        LIS_MATRIX A,
        LIS_INT nvec,
        LIS_VECTOR X[],
        LIS_VECTOR Y[])
{
        LIS_INT i,err;
        LIS_INT use_user_block;

        LIS_DEBUG_FUNC_IN;

        if( nvec<0 )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "number of block vectors is negative\n");
                return LIS_ERR_ILL_ARG;
        }

        if( nvec==0 )
        {
                LIS_DEBUG_FUNC_OUT;
                return LIS_SUCCESS;
        }

        if( A==NULL || X==NULL || Y==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "invalid block matvec argument\n");
                return LIS_ERR_ILL_ARG;
        }

        for(i=0;i<nvec;i++)
        {
                if( X[i]==NULL || Y[i]==NULL )
                {
                        LIS_SETERR(
                                LIS_ERR_ILL_ARG,
                                "block matvec contains a null vector\n");
                        return LIS_ERR_ILL_ARG;
                }
        }

        /*
         * A USER matrix may provide a native block callback.
         *
         * The USER callback interface is currently default-precision.
         * If a vector requests another precision, preserve the existing
         * scalar lis_matvec() behavior through the fallback below.
         */
        use_user_block =
                A->matrix_type==LIS_MATRIX_USER &&
                A->user_matvec_block!=NULL;

        if( use_user_block )
        {
                for(i=0;i<nvec;i++)
                {
                        if( X[i]->precision!=LIS_PRECISION_DEFAULT )
                        {
                                use_user_block = LIS_FALSE;
                                break;
                        }
                }
        }

        if( use_user_block )
        {
                LIS_CALLBACK_INVOKE(err,A->user_matvec_block(A->user_data,nvec,X,Y));

                if( err ) return err;

                LIS_DEBUG_FUNC_OUT;
                return LIS_SUCCESS;
        }

#ifdef LIS_OPENCL_BLOCK_AVAILABLE
        if( lis_opencl_try_block_csr(A,nvec,X,Y) )
        {
                LIS_DEBUG_FUNC_OUT;
                return LIS_SUCCESS;
        }
#endif
        /*
         * Compatibility fallback.
         *
         * This deliberately reuses lis_matvec() so all existing matrix
         * formats, operator semantics, MPI communication, and precision
         * handling remain unchanged.
         */
        for(i=0;i<nvec;i++)
        {
                err = lis_matvec(
                        A,
                        X[i],
                        Y[i]);

                if( err ) return err;
        }

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_matvech_block"
LIS_INT lis_matvech_block(
        LIS_MATRIX A,
        LIS_INT nvec,
        LIS_VECTOR X[],
        LIS_VECTOR Y[])
{
        LIS_INT i,err;
        LIS_INT use_user_block;

        LIS_DEBUG_FUNC_IN;

        if( nvec<0 )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "number of block vectors is negative\n");
                return LIS_ERR_ILL_ARG;
        }

        if( nvec==0 )
        {
                LIS_DEBUG_FUNC_OUT;
                return LIS_SUCCESS;
        }

        if( A==NULL || X==NULL || Y==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "invalid block matvech argument\n");
                return LIS_ERR_ILL_ARG;
        }

        for(i=0;i<nvec;i++)
        {
                if( X[i]==NULL || Y[i]==NULL )
                {
                        LIS_SETERR(
                                LIS_ERR_ILL_ARG,
                                "block matvech contains a null vector\n");
                        return LIS_ERR_ILL_ARG;
                }
        }

        use_user_block =
                A->matrix_type==LIS_MATRIX_USER &&
                A->user_matvech_block!=NULL;

        if( use_user_block )
        {
                for(i=0;i<nvec;i++)
                {
                        if( X[i]->precision!=LIS_PRECISION_DEFAULT )
                        {
                                use_user_block = LIS_FALSE;
                                break;
                        }
                }
        }

        if( use_user_block )
        {
                LIS_CALLBACK_INVOKE(err,A->user_matvech_block(A->user_data,nvec,X,Y));

                if( err ) return err;

                LIS_DEBUG_FUNC_OUT;
                return LIS_SUCCESS;
        }

        for(i=0;i<nvec;i++)
        {
                err = lis_matvech(
                        A,
                        X[i],
                        Y[i]);

                if( err ) return err;
        }

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_matvec_optimize"
LIS_INT lis_matvec_optimize(LIS_MATRIX A, LIS_INT *matrix_type_maxperf)
{
  int    	   nprocs,my_rank;
  LIS_INT	   err,iter,i,matrix_type,ss,se;
  double	   time,time2,convtime;
  LIS_REAL         val;
  double	   commtime,comptime,flops,flops_maxperf;
  LIS_MATRIX       A1;
  LIS_VECTOR       X, Y;
  char             *lis_storagename2[]   = {"CSR", "CSC", "MSR", "DIA", "ELL", "JAD", "BSR", "BSC", "VBR", "COO", "DNS"};

	LIS_DEBUG_FUNC_IN;

#ifdef USE_MPI
	MPI_Comm_size(MPI_COMM_WORLD,&nprocs);
	MPI_Comm_rank(MPI_COMM_WORLD,&my_rank);
#else
	nprocs  = 1;
	my_rank = 0;
#endif

	ss = 1;
	se = 11;

	lis_vector_duplicate(A,&X);
	lis_vector_duplicate(A,&Y);
	err = lis_vector_set_all(1.0,X);

	printf("\nmeasuring matvec performance...\n");
	iter = (int)(10000000 / A->nnz) + 1; 
	flops_maxperf = 0.0;
#ifdef _LONG__LONG
	printf("number of iterations = 1e7 / %lld + 1 = %lld\n", A->nnz, iter);
#else
	printf("number of iterations = 1e7 / %d + 1 = %d\n", A->nnz, iter);
#endif
	for (matrix_type=ss;matrix_type<se;matrix_type++)
	  {
	    if ( nprocs>1 && matrix_type==9 ) continue;
	    lis_matrix_duplicate(A,&A1);
	    lis_matrix_set_type(A1,matrix_type);
	    err = lis_matrix_convert(A,A1);
	    if( err ) CHKERR(err);
		    
	    comptime = 0.0;
	    commtime = 0.0;

	    for(i=0;i<iter;i++)
	      {
#ifdef USE_MPI
		MPI_Barrier(A1->comm);
		time = lis_wtime();
		lis_send_recv(A1->commtable,X->value);
		commtime += lis_wtime() - time;
#endif
		time2 = lis_wtime();
		lis_matvec(A1,X,Y);
		comptime += lis_wtime() - time2;
	      }
	    lis_vector_nrm2(Y,&val);

	    if( my_rank==0 )
	      {
		flops = 2.0*A->nnz*iter*1.0e-6 / comptime;
#ifdef USE_MPI
#ifdef _LONG__DOUBLE
#ifdef _LONG__LONG
		printf("matrix_type = %2lld (%s), computation = %e sec, %8.3f MFLOPS, communication = %e sec, communication/computation = %3.3f\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops,commtime,commtime/comptime*100);
#else
		printf("matrix_type = %2d (%s), computation = %e sec, %8.3f MFLOPS, communication = %e sec, communication/computation = %3.3f\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops,commtime,commtime/comptime*100);
#endif
#else
#ifdef _LONG__LONG
		printf("matrix_type = %2lld (%s), computation = %e sec, %8.3f MFLOPS, communication = %e sec, communication/computation = %3.3f\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops,commtime,commtime/comptime*100);
#else
		printf("matrix_type = %2d (%s), computation = %e sec, %8.3f MFLOPS, communication = %e sec, communication/computation = %3.3f\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops,commtime,commtime/comptime*100);
#endif
#endif
#else
#ifdef _LONG__DOUBLE
#ifdef _LONG__LONG
		printf("matrix_type = %2lld (%s), computation = %e sec, %8.3f MFLOPS\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops);
#else
		printf("matrix_type = %2d (%s), computation = %e sec, %8.3f MFLOPS\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops);
#endif
#else
#ifdef _LONG__LONG
		printf("matrix_type = %2lld (%s), computation = %e sec, %8.3f MFLOPS\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops);
#else
		printf("matrix_type = %2d (%s), computation = %e sec, %8.3f MFLOPS\n",matrix_type,lis_storagename2[matrix_type-1],comptime,flops);
#endif
#endif
#endif
	      }
	    lis_matrix_destroy(A1);

	    if ( flops > flops_maxperf )
	      {
		*matrix_type_maxperf=matrix_type;
		flops_maxperf = flops;
	      }
	  }

	printf("matrix format is set to %s\n\n", lis_storagename2[*matrix_type_maxperf-1]);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
