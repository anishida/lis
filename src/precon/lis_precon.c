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
#include <math.h>
#include <limits.h>
#include <stdint.h>
#include "lislib.h"

/************************************************
 * lis_precon_init
 * lis_precon_create
 * lis_precon_destroy
 * lis_psolve
 * lis_psolveh
 ************************************************/


static LIS_INT
lis_precon_builtin_unavailable(
    LIS_SOLVER solver,
    LIS_PRECON precon)
{
    (void)solver;
    (void)precon;

    return LIS_ERR_NOT_IMPLEMENTED;
}


static LIS_INT
lis_psolve_builtin_unavailable(
    LIS_SOLVER solver,
    LIS_VECTOR b,
    LIS_VECTOR x)
{
    (void)solver;
    (void)b;
    (void)x;

    return LIS_ERR_NOT_IMPLEMENTED;
}


#include "lis_precon_kkt.inc"

LIS_PRECON_CREATE_XXX lis_precon_create_xxx[] = {
        lis_precon_create_none, lis_precon_create_jacobi, lis_precon_create_iluk,
        lis_precon_create_ssor, lis_precon_create_hybrid, lis_precon_create_is,
        lis_precon_create_sainv,lis_precon_create_saamg,  lis_precon_create_iluc,
        lis_precon_create_ilut, lis_precon_create_bjacobi,
        lis_precon_builtin_unavailable,
        lis_precon_create_mfamg,
        lis_precon_create_mfamg_ilutp,
        lis_precon_create_kkt,
        lis_precon_create_ilutras
};

/*NEH support for extended "solve_kernel" workflow*/
LIS_PRECON_PSD_CREATE_XXX lis_precon_psd_create_xxx[] = {
        lis_precon_create_none, NULL,                        lis_precon_psd_create_iluk,
        NULL,                   NULL,                        NULL,
        NULL,                   lis_precon_psd_create_saamg, NULL,
        NULL,                   NULL,
        lis_precon_builtin_unavailable,
        lis_precon_create_mfamg,
        lis_precon_builtin_unavailable,
        lis_precon_builtin_unavailable
};

/*NEH support for extended "solve_kernel" workflow*/
LIS_PRECON_PSD_UPDATE_XXX lis_precon_psd_update_xxx[] = {
        NULL,                   NULL,                        lis_precon_psd_update_iluk,
        NULL,                   NULL,                        NULL,
        NULL,                   lis_precon_psd_update_saamg, NULL,
        NULL,                   NULL,
        lis_precon_builtin_unavailable,
        lis_precon_psd_update_mfamg,
        lis_precon_builtin_unavailable,
        lis_precon_builtin_unavailable
};

LIS_PSOLVE_XXX lis_psolve_xxx[] = {
        lis_psolve_none,     lis_psolve_jacobi, lis_psolve_iluk_csr,
        lis_psolve_ssor,     lis_psolve_hybrid, lis_psolve_none,
        lis_psolve_sainv,    lis_psolve_saamg,  lis_psolve_iluc,
        lis_psolve_ilut_csr, lis_psolve_bjacobi, lis_psolve_adds,
        lis_psolve_mfamg,
        lis_psolve_mfamg_ilutp,
        lis_psolve_kkt,
        lis_psolve_ilutblk
};

LIS_PSOLVEH_XXX lis_psolveh_xxx[] = {
        lis_psolveh_none,     lis_psolveh_jacobi, lis_psolveh_iluk_csr,
        lis_psolveh_ssor,     lis_psolveh_hybrid, lis_psolveh_none,
        lis_psolveh_sainv,    lis_psolveh_saamg,  lis_psolveh_iluc,
        lis_psolveh_ilut_csr, lis_psolveh_bjacobi, lis_psolveh_adds,
        lis_psolve_builtin_unavailable,
        lis_psolve_builtin_unavailable,
        lis_psolveh_kkt,
        lis_psolveh_ilutblk
};

LIS_PRECON_REGISTER *precon_register_top = NULL;

static LIS_PRECON_PSD_CREATE_XXX
        precon_register_psd_create[LIS_PRECON_REGISTER_MAX] = {NULL};

static LIS_PRECON_PSD_UPDATE_XXX
        precon_register_psd_update[LIS_PRECON_REGISTER_MAX] = {NULL};
LIS_INT	precon_register_type = LIS_PRECON_TYPE_USERDEF;

#if defined(USE_SAAMG)
	extern char *f_data_creation_ptr;
	extern char *f_v_cycle_ptr;
	extern char *f_clear_matrix_ptr;
#endif


#undef __FUNC__
#define __FUNC__ "lis_precon_row_source_init"
LIS_INT lis_precon_row_source_init_mode(
	LIS_MATRIX A,
	LIS_PRECON_ROW_SOURCE *source,LIS_INT raw_scratch)
{
	if( A==NULL || source==NULL )
	{
		return LIS_ERR_ILL_ARG;
	}

	memset(source,0,sizeof(*source));
	source->A = A;
	source->raw_scratch=raw_scratch;

	switch( A->matrix_type )
	{
	case LIS_MATRIX_CSR:
		return LIS_SUCCESS;

	case LIS_MATRIX_OPERATOR:
		return lis_precon_operator_row_source_init(source);

	case LIS_MATRIX_USER:
		/*
		 * USER callbacks expose global column indices.  In serial
		 * mode global and local numbering coincide.  Distributed
		 * USER matrices keep the existing explicit-storage path
		 * until a direct local/halo mapping is available.
		 */
		if( A->nprocs!=1 || A->n!=A->gn )
		{
			return LIS_ERR_NOT_IMPLEMENTED;
		}
        source->batch_callback=lis_matrix_user_batch_lookup(A);
        return LIS_SUCCESS;

	default:
		return LIS_ERR_NOT_IMPLEMENTED;
	}
}


void *lis_precon_row_source_alloc(
    LIS_PRECON_ROW_SOURCE *source,size_t bytes,char *tag)
{
    return source->raw_scratch ? malloc(bytes) : lis_malloc(bytes,tag);
}

void lis_precon_row_source_release(
    LIS_PRECON_ROW_SOURCE *source,void *ptr)
{
    if(source->raw_scratch) free(ptr);
    else lis_free(ptr);
}

LIS_INT lis_precon_row_source_init(
    LIS_MATRIX A,LIS_PRECON_ROW_SOURCE *source)
{
    return lis_precon_row_source_init_mode(A,source,LIS_FALSE);
}

#undef __FUNC__
#define __FUNC__ "lis_precon_row_source_destroy"
void lis_precon_row_source_destroy(
	LIS_PRECON_ROW_SOURCE *source)
{
	if( source==NULL )
	{
		return;
	}

	if( source->index_buffer!=NULL )
	{
		lis_precon_row_source_release(source,source->index_buffer);
	}

	if( source->value_buffer!=NULL )
	{
		lis_precon_row_source_release(source,source->value_buffer);
	}
    lis_precon_row_source_release(source,source->batch_index);
    lis_precon_row_source_release(source,source->batch_value);

	lis_precon_operator_row_source_destroy(source);

	memset(source,0,sizeof(*source));
}


#undef __FUNC__
/* Two batched callbacks load up to 16 consecutive USER rows into
 * source-private scratch.  Nonsequential row access simply refreshes
 * the cache; no semantics of the legacy single-row callback change. */
static LIS_INT
lis_precon_user_batch_get(LIS_PRECON_ROW_SOURCE *source,LIS_INT local_row)
{
    LIS_MATRIX A=source->A;
    LIS_INT begin,end,nrows,needed,i,k,err;
    LIS_INT expected[17];
    LIS_INT *new_index=NULL;
    LIS_SCALAR *new_value=NULL;

    source->batch_scratch_oom=LIS_FALSE;
    if(local_row<source->batch_first ||
       local_row>=source->batch_last)
    {
        begin=local_row;
        end=A->n-begin>16 ? begin+16 : A->n;
        nrows=end-begin;
        source->batch_first=source->batch_last=0;
        memset(source->batch_offset,0,sizeof(source->batch_offset));
        LIS_CALLBACK_INVOKE(err,source->batch_callback(A->user_data,begin,end,
                    source->batch_offset,0,NULL,NULL));
        if(err) return err;
        if(source->batch_offset[0]!=0) return LIS_ERR_ILL_ARG;
        for(i=0;i<nrows;i++)
        {
            if(source->batch_offset[i]<0 ||
               source->batch_offset[i+1]<source->batch_offset[i])
                return LIS_ERR_ILL_ARG;
        }
        needed=source->batch_offset[nrows];
        memcpy(expected,source->batch_offset,
               (size_t)(nrows+1)*sizeof(LIS_INT));
        if(needed>source->batch_capacity)
        {
            if((size_t)needed>SIZE_MAX/sizeof(LIS_INT) ||
               (size_t)needed>SIZE_MAX/sizeof(LIS_SCALAR))
            {
                source->batch_scratch_oom=LIS_TRUE;
                return LIS_OUT_OF_MEMORY;
            }
            new_index=(LIS_INT *)lis_precon_row_source_alloc(
                source,(size_t)needed*sizeof(LIS_INT),
                "lis_precon_user_batch_get::index");
            new_value=(LIS_SCALAR *)lis_precon_row_source_alloc(
                source,(size_t)needed*sizeof(LIS_SCALAR),
                "lis_precon_user_batch_get::value");
            if(new_index==NULL || new_value==NULL)
            {
                lis_precon_row_source_release(source,new_index);
                lis_precon_row_source_release(source,new_value);
                source->batch_scratch_oom=LIS_TRUE;
                return LIS_OUT_OF_MEMORY;
            }
            lis_precon_row_source_release(source,source->batch_index);
            lis_precon_row_source_release(source,source->batch_value);
            source->batch_index=new_index;
            source->batch_value=new_value;
            source->batch_capacity=needed;
        }
        if(needed>0)
        {
            LIS_CALLBACK_INVOKE(err,source->batch_callback(A->user_data,begin,end,
                    source->batch_offset,source->batch_capacity,
                    source->batch_index,source->batch_value));
            if(err) return err;
            for(i=0;i<=nrows;i++)
                if(source->batch_offset[i]!=expected[i])
                    return LIS_ERR_ILL_ARG;
            for(k=0;k<needed;k++)
                if(source->batch_index[k]<0 ||
                   source->batch_index[k]>=A->n)
                    return LIS_ERR_ILL_ARG;
        }
        source->batch_first=begin;
        source->batch_last=end;
    }
    i=local_row-source->batch_first;
    source->nnz=source->batch_offset[i+1]-source->batch_offset[i];
    if(source->nnz>0)
    {
        source->index=source->batch_index+source->batch_offset[i];
        source->value=source->batch_value+source->batch_offset[i];
    }
    else
    {
        source->index=NULL;
        source->value=NULL;
    }
    return LIS_SUCCESS;
}

#define __FUNC__ "lis_precon_row_source_get"
LIS_INT lis_precon_row_source_get(
	LIS_PRECON_ROW_SOURCE *source,
	LIS_INT local_row)
{
	LIS_MATRIX A;
	LIS_INT err;
	LIS_INT needed;
	LIS_INT count;
	LIS_INT k;
	LIS_INT *new_index;
	LIS_SCALAR *new_value;

	if(
		source==NULL
		||
		source->A==NULL)
	{
		return LIS_ERR_ILL_ARG;
	}

	A = source->A;

	if(
		local_row<0
		||
		local_row>=A->n)
	{
		return LIS_ERR_ILL_ARG;
	}

    /* The one-row USER callback is mandatory. Avoid repeatedly
     * fetching 16-row windows if accesses keep jumping between distant
     * rows. This only changes the fetch strategy, not matrix values.
     *
     * Two nonlocal cache misses switch to scalar. Eight sequential row
     * requests restore batch mode, so a transient random probe does not
     * permanently penalize a subsequent matrix traversal.
     */
    if(A->matrix_type==LIS_MATRIX_USER &&
       source->batch_callback!=NULL && !source->batch_disabled)
    {
        LIS_INT sequential=LIS_FALSE;
        if(source->batch_seen)
        {
            sequential=(source->batch_previous_row<A->n-1 &&
                        local_row==source->batch_previous_row+1);
            if(sequential)
            {
                if(source->batch_linear_streak<8)
                    source->batch_linear_streak++;
                source->batch_remote_misses=0;
            }
            else
            {
                source->batch_linear_streak=0;
                if(!source->batch_prefer_scalar &&
                   (local_row<source->batch_first ||
                    local_row>=source->batch_last))
                {
                    source->batch_remote_misses++;
                    if(source->batch_remote_misses>=2)
                    {
                        source->batch_prefer_scalar=LIS_TRUE;
                        source->batch_remote_misses=0;
                    }
                }
            }
        }
        if(source->batch_prefer_scalar &&
           source->batch_linear_streak>=8)
        {
            source->batch_prefer_scalar=LIS_FALSE;
            source->batch_remote_misses=0;
            source->batch_first=source->batch_last=0;
        }
        source->batch_previous_row=local_row;
        source->batch_seen=LIS_TRUE;
    }

	source->index = NULL;
	source->value = NULL;
	source->nnz = 0;


	/*
	 * Native CSR: expose the existing row directly.
	 * No allocation and no value/index copy.
	 */
	if( A->matrix_type==LIS_MATRIX_CSR )
	{
		if( A->ptr==NULL )
		{
			return LIS_ERR_ILL_ARG;
		}

		if(
			A->ptr[local_row]<0
			||
			A->ptr[local_row+1]<A->ptr[local_row])
		{
			return LIS_ERR_ILL_ARG;
		}

		count =
			A->ptr[local_row+1]
			-
			A->ptr[local_row];

		if(
			count>0
			&&
			(
				A->index==NULL
				||
				A->value==NULL
			))
		{
			return LIS_ERR_ILL_ARG;
		}

		source->nnz = count;

		if( count>0 )
		{
			source->index =
				&A->index[A->ptr[local_row]];

			source->value =
				&A->value[A->ptr[local_row]];
		}

		return LIS_SUCCESS;
	}


	if( A->matrix_type==LIS_MATRIX_OPERATOR )
	{
		return lis_precon_operator_row_source_get(source,local_row);
	}

	if( A->matrix_type!=LIS_MATRIX_USER )
	{
		return LIS_ERR_NOT_IMPLEMENTED;
	}

	if( A->nprocs!=1 || A->n!=A->gn )
	{
		return LIS_ERR_NOT_IMPLEMENTED;
	}
    if(source->batch_callback!=NULL && !source->batch_disabled &&
       !source->batch_prefer_scalar)
    {
        err=lis_precon_user_batch_get(source,local_row);
        if(err!=LIS_OUT_OF_MEMORY || !source->batch_scratch_oom)
        {
            /* A failed application callback is not evidence of random
             * row access. In particular, repeated retries of a failed
             * batch must not silently end up on the scalar fallback. */
            if(err!=LIS_SUCCESS)
            {
                source->batch_seen=LIS_FALSE;
                source->batch_remote_misses=0;
                source->batch_linear_streak=0;
                source->batch_prefer_scalar=LIS_FALSE;
            }
            return err;
        }
        /* A failed scratch allocation must not break an otherwise valid
         * USER matrix: abandon the cache and use one-row callbacks. */
        source->batch_disabled=LIS_TRUE;
        source->batch_first=source->batch_last=0;
        source->index=NULL;
        source->value=NULL;
        source->nnz=0;
    }

	/*
	 * First callback invocation is a row-size query.
	 */
	needed = 0;

	err = lis_matrix_get_user_row(
		A,
		local_row,
		&needed,
		NULL,
		NULL);

	if( err )
	{
		return err;
	}

	if( needed<0 )
	{
		return LIS_ERR_ILL_ARG;
	}


	/*
	 * Grow only to the largest row observed so far.
	 * There is never storage proportional to total matrix nnz here.
	 */
	if( needed>source->capacity )
	{
		new_index = NULL;
		new_value = NULL;

		if( needed>0 )
		{
			new_index =
				(LIS_INT *)lis_precon_row_source_alloc(source,
					needed*sizeof(LIS_INT),
					"lis_precon_row_source_get::index");

			if( new_index==NULL )
			{
				LIS_SETERR_MEM(
					needed*sizeof(LIS_INT));

				return LIS_OUT_OF_MEMORY;
			}

			new_value =
				(LIS_SCALAR *)lis_precon_row_source_alloc(source,
					needed*sizeof(LIS_SCALAR),
					"lis_precon_row_source_get::value");

			if( new_value==NULL )
			{
				lis_precon_row_source_release(source,new_index);

				LIS_SETERR_MEM(
					needed*sizeof(LIS_SCALAR));

				return LIS_OUT_OF_MEMORY;
			}
		}

		if( source->index_buffer!=NULL )
		{
			lis_precon_row_source_release(source,source->index_buffer);
		}

		if( source->value_buffer!=NULL )
		{
			lis_precon_row_source_release(source,source->value_buffer);
		}

		source->index_buffer = new_index;
		source->value_buffer = new_value;
		source->capacity = needed;
	}


	if( needed>0 )
	{
		count = source->capacity;

		err = lis_matrix_get_user_row(
			A,
			local_row,
			&count,
			source->index_buffer,
			source->value_buffer);

		if( err )
		{
			return err;
		}

		if( count!=needed )
		{
			return LIS_ERR_ILL_ARG;
		}

		/*
		 * USER columns are global.  The current direct path is
		 * intentionally serial, therefore the same values are also
		 * valid local column indices for the ILU-family algorithms.
		 */
		for(k=0;k<count;k++)
		{
			if(
				source->index_buffer[k]<0
				||
				source->index_buffer[k]>=A->n)
			{
				return LIS_ERR_ILL_ARG;
			}
		}

		source->index =
			source->index_buffer;

		source->value =
			source->value_buffer;
	}

	source->nnz = needed;

	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_precon_row_source_count_nnz"
LIS_INT lis_precon_row_source_count_nnz(LIS_MATRIX A,LIS_INT *nnz)
{
	LIS_PRECON_ROW_SOURCE source;
	LIS_INT err,i,total=0;
	if(A==NULL || nnz==NULL) return LIS_ERR_ILL_ARG;
	if(A->matrix_type==LIS_MATRIX_CSR){ if(A->nnz<0) return LIS_ERR_ILL_ARG; *nnz=A->nnz; return LIS_SUCCESS; }
	err=lis_precon_row_source_init(A,&source); if(err) return err;
	for(i=0;i<A->n;i++){
		err=lis_precon_row_source_get(&source,i); if(err) break;
		if(source.nnz<0 || total>INT_MAX-source.nnz){ err=LIS_ERR_ILL_ARG; break; }
		total+=source.nnz;
	}
	lis_precon_row_source_destroy(&source);
	if(err) return err; *nnz=total; return LIS_SUCCESS;
}



#undef __FUNC__
LIS_REAL lis_precon_csr_row_scale(
    LIS_MATRIX A,
    LIS_INT row)
{
    LIS_INT j;
    LIS_REAL scale,t;

    scale = 0.0;

    if( A==NULL || row<0 || row>=A->n )
    {
        return scale;
    }

    if( A->is_splited &&
        A->D!=NULL &&
        A->L!=NULL &&
        A->U!=NULL )
    {
        scale = fabs(A->D->value[row]);

        for(j=A->L->ptr[row];j<A->L->ptr[row+1];j++)
        {

            t = fabs(A->L->value[j]);
            if( t>scale ) scale = t;
        }

        for(j=A->U->ptr[row];j<A->U->ptr[row+1];j++)
        {

            t = fabs(A->U->value[j]);
            if( t>scale ) scale = t;
        }
    }
    else
    {
        for(j=A->ptr[row];j<A->ptr[row+1];j++)
        {

            t = fabs(A->value[j]);
            if( t>scale ) scale = t;
        }
    }

    return scale;
}


#undef __FUNC__
#define __FUNC__ "lis_precon_check_ilu_pivot_tol"
LIS_INT lis_precon_check_ilu_pivot_tol(
	LIS_MATRIX A,
	LIS_REAL tol)
{
	LIS_INT i,j,err;
	LIS_REAL scale,t;
	LIS_PRECON_ROW_SOURCE source;

	if( tol<0.0 )
	{
		LIS_SETERR1(
			LIS_ERR_ILL_ARG,
			"ILU pivot tolerance (%e) is less than 0\n",
			(double)tol);
		return LIS_ERR_ILL_ARG;
	}

	if( tol==0.0 )
	{
		return LIS_SUCCESS;
	}

	/*
	 * USER matrices have no explicit CSR storage.  Validate their
	 * row scale directly through the row-access capability.
	 */
	if( A->matrix_type==LIS_MATRIX_USER ||
	    A->matrix_type==LIS_MATRIX_OPERATOR )
	{
		err = lis_precon_row_source_init(
			A,
			&source);

		if( err )
		{
			return err;
		}

		for(i=0;i<A->n;i++)
		{
			err = lis_precon_row_source_get(
				&source,
				i);

			if( err )
			{
				lis_precon_row_source_destroy(
					&source);

				return err;
			}

			scale = 0.0;

			for(j=0;j<source.nnz;j++)
			{
				t = fabs(
					source.value[j]);

				if( t>scale )
				{
					scale = t;
				}
			}

			if( !(scale>0.0) )
			{
				lis_precon_row_source_destroy(
					&source);

				LIS_SETERR1(
					LIS_BREAKDOWN,
					"zero row scale at row %D\n",
					i);

				return LIS_BREAKDOWN;
			}
		}

		lis_precon_row_source_destroy(
			&source);

		return LIS_SUCCESS;
	}

	/*
	 * Existing explicit-storage path.
	 */
	for(i=0;i<A->n;i++)
	{
		scale =
			lis_precon_csr_row_scale(
				A,
				i);

		if( !(scale>0.0) )
		{
			LIS_SETERR1(
				LIS_BREAKDOWN,
				"zero row scale at row %D\n",
				i);

			return LIS_BREAKDOWN;
		}
	}

	return LIS_SUCCESS;
}


LIS_SCALAR lis_precon_regularize_ilu_pivot(
    LIS_SCALAR pivot,
    LIS_REAL row_scale,
    LIS_REAL tol)
{
    LIS_REAL mag,limit;

    if( tol<=0.0 )
    {
        return pivot;
    }

    limit = tol * row_scale;
    mag   = fabs(pivot);

    if( mag < limit )
    {
        if( mag>0.0 )
        {
            pivot *= (LIS_SCALAR)(limit/mag);
        }
        else
        {
            pivot = (LIS_SCALAR)limit;
        }
    }

    return pivot;
}


#undef __FUNC__
#define __FUNC__ "lis_precon_init"
LIS_INT lis_precon_init(LIS_PRECON precon)
{

	LIS_DEBUG_FUNC_IN;

	/* Initialize all owned optional contexts, including FP32 ILUTP and KKT. */
	memset(precon,0,sizeof(struct LIS_PRECON_STRUCT));

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_set_user_data"
LIS_INT lis_precon_set_user_data(LIS_PRECON precon, void *user_data)
{
    LIS_DEBUG_FUNC_IN;

    if( precon==NULL )
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"preconditioner is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    /* The MFAMG+ILUTP built-in owns this slot. Exposing or overwriting
     * it through the public user-data API would corrupt child ownership. */
    if( precon->precon_type==LIS_PRECON_TYPE_MFAMG_ILUTP )
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                   "MFAMG_ILUTP user_data is reserved for built-in state\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    precon->user_data = user_data;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_get_user_data"
LIS_INT lis_precon_get_user_data(LIS_PRECON precon, void **user_data)
{
    LIS_DEBUG_FUNC_IN;

    if( precon==NULL )
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"preconditioner is NULL\n");
        return LIS_ERR_ILL_ARG;
    }
    if( user_data==NULL )
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"user_data output pointer is NULL\n");
        return LIS_ERR_ILL_ARG;
    }

    /* Never expose the composite's owned child/state pointer as
     * arbitrary application-controlled preconditioner user_data. */
    if( precon->precon_type==LIS_PRECON_TYPE_MFAMG_ILUTP )
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                   "MFAMG_ILUTP user_data is reserved for built-in state\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    *user_data = precon->user_data;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

/* Keep the FP32 option from silently selecting another preconditioner. */
#undef __FUNC__
#define __FUNC__ "lis_precon_validate_ilutp_mode"
static LIS_INT lis_precon_validate_ilutp_mode(LIS_SOLVER solver,LIS_INT type)
{
    if(solver->ilutp_memory.configured && solver->ilutp_memory.budget &&
       (type!=LIS_PRECON_TYPE_ILUT || solver->ilutp_enabled!=LIS_ILUTP_FP64 ||
        solver->options[LIS_OPTIONS_ADDS] || solver->ilut_ras_overlap>=0 ||
        solver->ilut_schur || solver->ilutp_full || solver->ilutp_symbolic ||
        solver->ilutp_md || solver->ilutp_reuse || !solver->ilutp_threshold ||
        solver->precon_half_mode!=LIS_PRECON_HALF_OFF))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "-ilutp_budget requires incomplete global FP64 ILUTP (-p ilut -ilutp 1), "
            "positive -ilutp_threshold, and no full/symbolic/MD/reuse, RAS/Schur/ADDS or FP16 storage\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(solver->ilutp_enabled==LIS_ILUTP_FP32 &&
       (type!=LIS_PRECON_TYPE_ILUT || solver->options[LIS_OPTIONS_ADDS]))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "-ilutp 2 requires -p ilut without additive Schwarz");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_create"
LIS_INT lis_precon_create(LIS_SOLVER solver, LIS_PRECON *precon)
{
	LIS_INT	err;
	LIS_INT	precon_type;

	LIS_DEBUG_FUNC_IN;

	*precon     = NULL;
	precon_type = solver->options[LIS_OPTIONS_PRECON];
	err=lis_precon_validate_ilutp_mode(solver,precon_type);
	if(err){LIS_DEBUG_FUNC_OUT;return err;}

	*precon = (LIS_PRECON)lis_malloc( sizeof(struct LIS_PRECON_STRUCT),"lis_precon_create::precon" );
	if( NULL==*precon )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_PRECON_STRUCT));
		return LIS_OUT_OF_MEMORY;
	}
	lis_precon_init(*precon);
	(*precon)->precon_type = precon_type;

	if( precon_type>=LIS_PRECON_TYPE_USERDEF )
	{
		(*precon)->user_destroy =
		    precon_register_top[
		        precon_type-LIS_PRECON_TYPE_USERDEF].pdestroy;
		LIS_CALLBACK_INVOKE(err,precon_register_top[precon_type-LIS_PRECON_TYPE_USERDEF].pcreate(solver,*precon));
	}
	else if( (precon_type==LIS_PRECON_TYPE_MFAMG ||
          precon_type==LIS_PRECON_TYPE_MFAMG_ILUTP ||
          precon_type==LIS_PRECON_TYPE_KKT) &&
         solver->options[LIS_OPTIONS_ADDS] )
    {
        LIS_SETERR(
            LIS_ERR_NOT_IMPLEMENTED,
            "MFAMG-based and KKT preconditioners do not support additive Schwarz\n");

        err =
            LIS_ERR_NOT_IMPLEMENTED;
    }
    else if( precon_type && solver->options[LIS_OPTIONS_ADDS] )
    {
        err =
            lis_precon_create_adds(
                solver,
                *precon);

        (*precon)->precon_type =
            LIS_PRECON_TYPE_ADDS;
    }
	else
	{
		err = lis_precon_create_xxx[precon_type](solver,*precon);
	}
	if( err )
	{
		lis_precon_destroy(*precon);
		*precon = NULL;
		return err;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_precon_psd_create"
LIS_INT lis_precon_psd_create(LIS_SOLVER solver, LIS_PRECON *precon)
{
	LIS_INT	err;
	LIS_INT	precon_type;

	LIS_DEBUG_FUNC_IN;

	*precon     = NULL;
	precon_type = solver->options[LIS_OPTIONS_PRECON];
	err=lis_precon_validate_ilutp_mode(solver,precon_type);
	if(err){LIS_DEBUG_FUNC_OUT;return err;}

	*precon = (LIS_PRECON)lis_malloc( sizeof(struct LIS_PRECON_STRUCT),"lis_precon_psd_create::precon" );
	if( NULL==*precon )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_PRECON_STRUCT));
		return LIS_OUT_OF_MEMORY;
	}
	lis_precon_init(*precon);
	(*precon)->precon_type = precon_type;

        if( precon_type>=LIS_PRECON_TYPE_USERDEF )
        {
                if( precon_register_top==NULL ||
                    precon_type>=precon_register_type )
                {
                        err = LIS_ERR_ILL_ARG;
                }
                else
                {
                        (*precon)->user_destroy =
                                precon_register_top[
                                    precon_type-LIS_PRECON_TYPE_USERDEF].pdestroy;

                        if( precon_register_psd_create[
                                precon_type-LIS_PRECON_TYPE_USERDEF] )
                        {
                                LIS_CALLBACK_INVOKE(err,precon_register_psd_create[
                                        precon_type-LIS_PRECON_TYPE_USERDEF](solver,*precon));
                        }
                        else
                        {
                                err = LIS_ERR_NOT_IMPLEMENTED;
                        }
                }
        }
	else if( precon_type && solver->options[LIS_OPTIONS_ADDS] )
	{
/*        err = lis_precon_create_adds(solver,*precon);*/
/*        (*precon)->precon_type = LIS_PRECON_TYPE_ADDS;*/
        err = LIS_ERR_NOT_IMPLEMENTED;
	}
	else
	{
        switch(precon_type) {
            case LIS_PRECON_TYPE_JACOBI:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_SSOR:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_HYBRID:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_IS:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_SAI:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_ILUC:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_ILUT:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_BJACOBI:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_ILUTRAS:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            default:
                err = lis_precon_psd_create_xxx[precon_type](solver,*precon);
        }
	}
	if( err )
	{
		lis_precon_destroy(*precon);
		*precon = NULL;
		return err;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_precon_psd_update"
LIS_INT lis_precon_psd_update(LIS_SOLVER solver, LIS_PRECON precon)
{
	LIS_INT	err;
	LIS_INT	precon_type;

	LIS_DEBUG_FUNC_IN;

    precon_type = precon->precon_type;

        if( precon_type>=LIS_PRECON_TYPE_USERDEF )
        {
                if( precon_register_top==NULL ||
                    precon_type>=precon_register_type )
                {
                        err = LIS_ERR_ILL_ARG;
                }
                else if( precon_register_psd_update[
                             precon_type-LIS_PRECON_TYPE_USERDEF] )
                {
                        LIS_CALLBACK_INVOKE(err,precon_register_psd_update[
                                precon_type-LIS_PRECON_TYPE_USERDEF](solver,precon));
                }
                else
                {
                        err = LIS_ERR_NOT_IMPLEMENTED;
                }
        }
	else if( precon_type && solver->options[LIS_OPTIONS_ADDS] )
	{
/*        err = lis_precon_create_adds(solver,*precon);*/
/*        (*precon)->precon_type = LIS_PRECON_TYPE_ADDS;*/
        err = LIS_ERR_NOT_IMPLEMENTED;
	}
	else
	{
        switch(precon_type) {
            case LIS_PRECON_TYPE_NONE:
                /* its not that its not implemented, */
                /* but there is just nothing to do here . . . */
                err=0;
                break;
            case LIS_PRECON_TYPE_JACOBI:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_SSOR:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_HYBRID:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_IS:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_SAI:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_ILUC:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_ILUT:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_BJACOBI:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_ILUTRAS:
                err = LIS_ERR_NOT_IMPLEMENTED;
                break;
            case LIS_PRECON_TYPE_KKT:
                err = lis_precon_psd_update_kkt(solver,precon);
                break;
            default:
                err = lis_precon_psd_update_xxx[precon_type](solver,precon);
        }
	}
	if( err )
	{
		lis_precon_destroy(precon);
		return err;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_create_none"
LIS_INT lis_precon_create_none(LIS_SOLVER solver, LIS_PRECON precon)
{
	LIS_DEBUG_FUNC_IN;

	precon->A       = solver->A;
	precon->is_copy = LIS_FALSE;

	LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_destroy"
LIS_INT lis_precon_destroy(LIS_PRECON precon)
{
	LIS_INT i, err = LIS_SUCCESS;
	LIS_INT mfamg_err;

	LIS_DEBUG_FUNC_IN;

	if( precon )
	{
        lis_kkt_destroy(precon->kkt);
        precon->kkt=NULL;
	    if( precon->user_destroy )
	    {
	        err = precon->user_destroy(precon);
	    }
		if( precon->precon_type==LIS_PRECON_TYPE_MFAMG_ILUTP )
		{
			mfamg_err=lis_precon_destroy_mfamg_ilutp(precon);
			if(err==LIS_SUCCESS) err=mfamg_err;
		}
		if( precon->ilut_ras )
		{
			lis_precon_ilut_ras_destroy(precon->ilut_ras);
			precon->ilut_ras=NULL;
		}
		if( precon->mfamg )
		{
			mfamg_err = lis_precon_destroy_mfamg(precon);
			if( err==LIS_SUCCESS ) err = mfamg_err;
		}
		if( precon->is_copy ) lis_matrix_destroy(precon->A);
		lis_vector_destroy(precon->Pb);
		lis_vector_destroy(precon->D);
		lis_vector_destroy(precon->temp);

		lis_ilutp_destroy_attached(precon);
		lis_free(precon->ilut_perm);
		lis_free(precon->ilutp_colperm);
		lis_free(precon->ilutp_fp32_l);
		lis_free(precon->ilutp_fp32_u);
		lis_free(precon->ilut_col_scale);
		lis_free(precon->ilut_row_scale);
		if(precon->ilut_work_b) lis_vector_destroy(precon->ilut_work_b);
		if(precon->ilut_work_x) lis_vector_destroy(precon->ilut_work_x);

		lis_half_ilu_destroy(
			precon->half);

		precon->half = NULL;

		lis_matrix_ilu_destroy(precon->L);
		lis_matrix_ilu_destroy(precon->U);
		lis_matrix_diag_destroy(precon->WD);
		lis_free2(4,precon->bptr,precon->bindex,precon->rptr,precon->rindex);
		if( precon->solver )
		{
			lis_vector_destroy(precon->solver->x);
			lis_precon_destroy(precon->solver->precon);
			lis_solver_destroy(precon->solver);
		}
#if defined(USE_SAAMG)
		lis_commtable_destroy(precon->commtable);
		if( precon->precon_type==LIS_PRECON_TYPE_SAAMG )
		{
		 ((void (*)(void *))f_clear_matrix_ptr)(&precon->level_num);
		}
#endif
		if( precon->work    )
		{
			for(i=0;i<precon->worklen;i++)
			{
				lis_vector_destroy(precon->work[i]);
			}
			lis_free(precon->work);
		}
		lis_free(precon);
	}

	LIS_DEBUG_FUNC_OUT;
	return err;
}


#undef __FUNC__
#define __FUNC__ "lis_psolve_dispatch"
LIS_INT lis_psolve_dispatch(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x)
{
        LIS_INT precon_type;
        LIS_PSOLVE_XXX psolve;

        LIS_DEBUG_FUNC_IN;

        if( solver==NULL || solver->precon==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "preconditioner is not initialized\n");
                return LIS_ERR_ILL_ARG;
        }

        precon_type =
                solver->precon->precon_type;


        if( precon_type>=LIS_PRECON_TYPE_USERDEF )
        {
                if(
                        precon_type>=precon_register_type
                        ||
                        precon_register_top==NULL)
                {
                        LIS_SETERR(
                                LIS_ERR_ILL_ARG,
                                "invalid registered preconditioner type\n");
                        return LIS_ERR_ILL_ARG;
                }

                psolve =
                        precon_register_top[
                                precon_type
                                -
                                LIS_PRECON_TYPE_USERDEF].psolve;

                if( psolve==NULL )
                {
                        LIS_SETERR(
                                LIS_ERR_NOT_IMPLEMENTED,
                                "registered preconditioner has no psolve callback\n");
                        return LIS_ERR_NOT_IMPLEMENTED;
                }
        }
        else
        {
                if(
                        precon_type<0
                        ||
                        precon_type>=LIS_PRECON_TYPE_LEN)
                {
                        LIS_SETERR(
                                LIS_ERR_ILL_ARG,
                                "invalid built-in preconditioner type\n");
                        return LIS_ERR_ILL_ARG;
                }

                psolve =
                        lis_psolve_xxx[precon_type];
        }



        if(solver->near_nullspace_balanced)
        {
                if(precon_type!=LIS_PRECON_TYPE_JACOBI ||
                   !solver->near_nullspace_coarse ||
                   !solver->near_nullspace_coarse->balanced)
                {
                        LIS_SETERR(LIS_ERR_ILL_ARG,"balanced preconditioner requires ready Jacobi coarse state\n");
                        return LIS_ERR_ILL_ARG;
                }
                return lis_solver_near_nullspace_apply(solver,b,x,psolve);
        }

        if(
                (
                    solver->options[LIS_OPTIONS_SOLVER]
                        ==
                    LIS_SOLVER_FGMRES
                    ||
                    solver->options[LIS_OPTIONS_SOLVER]
                        ==
                    LIS_SOLVER_FGCRODR
                )
                &&
                precon_type!=LIS_PRECON_TYPE_MFAMG
                && precon_type!=LIS_PRECON_TYPE_MFAMG_ILUTP
                &&
                solver->near_nullspace_coarse!=NULL
                &&
                solver->near_nullspace_coarse->ready)
        {
                LIS_INT err;

                if(precon_type>=LIS_PRECON_TYPE_USERDEF)
                        LIS_CALLBACK_INVOKE(err,lis_solver_near_nullspace_apply(solver,b,x,psolve));
                else
                        err=lis_solver_near_nullspace_apply(solver,b,x,psolve);

                if(err)
                {
                        return err;
                }
        }
        else
        {
                LIS_INT err;

                if(precon_type>=LIS_PRECON_TYPE_USERDEF)
                        LIS_CALLBACK_INVOKE(err,psolve(solver,b,x));
                else
                        err=psolve(solver,b,x);

                if(err)
                {
                        return err;
                }
        }

        /*
         * Exact right-nullspace deflation for right
         * preconditioning.
         *
         * The primal preconditioner output is a solution-space
         * correction. Applying P preserves its image under A
         * whenever A*Q=0.
         *
         * lis_psolveh_dispatch() is intentionally untouched:
         * a right nullspace does not define a left/Hermitian
         * projection.
         */
        if(
                solver->nullspace_dim>0
                &&
                (
                    solver->options[LIS_OPTIONS_SOLVER]
                        ==
                    LIS_SOLVER_GMRES
                    ||
                    solver->options[LIS_OPTIONS_SOLVER]
                        ==
                    LIS_SOLVER_FGMRES
                    ||
                    solver->options[LIS_OPTIONS_SOLVER]
                        ==
                    LIS_SOLVER_GCRODR
                    ||
                    solver->options[LIS_OPTIONS_SOLVER]
                        ==
                    LIS_SOLVER_FGCRODR
                ))
        {
                LIS_INT err;

                err =
                        lis_solver_project_nullspace(
                                solver,
                                x);

                if(err)
                {
                        return err;
                }
        }

        return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_psolveh_dispatch"
LIS_INT lis_psolveh_dispatch(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x)
{
	LIS_INT precon_type;
	LIS_PSOLVEH_XXX psolveh;

	LIS_DEBUG_FUNC_IN;

	if( solver==NULL || solver->precon==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"preconditioner is not initialized\n");
		return LIS_ERR_ILL_ARG;
	}

	precon_type = solver->precon->precon_type;
	if( precon_type>=LIS_PRECON_TYPE_USERDEF )
	{
		if( precon_type>=precon_register_type || precon_register_top==NULL )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"invalid registered preconditioner type\n");
			return LIS_ERR_ILL_ARG;
		}
		psolveh = precon_register_top[precon_type-LIS_PRECON_TYPE_USERDEF].psolveh;
		if( psolveh==NULL )
		{
			LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
			           "registered preconditioner has no psolveh callback\n");
			return LIS_ERR_NOT_IMPLEMENTED;
		}
		{
                        LIS_INT err;
                        LIS_CALLBACK_INVOKE(err,psolveh(solver,b,x));
                        return err;
                }
	}

	if( precon_type<0 || precon_type>=LIS_PRECON_TYPE_LEN )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"invalid built-in preconditioner type\n");
		return LIS_ERR_ILL_ARG;
	}
    /* The real balanced Jacobi operator is self-adjoint. */
    if(solver->near_nullspace_balanced)
        return lis_psolve_dispatch(solver,b,x);
	return lis_psolveh_xxx[precon_type](solver,b,x);
}

#undef __FUNC__
#define __FUNC__ "lis_psolve_none"
LIS_INT lis_psolve_none(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x)
{
	LIS_DEBUG_FUNC_IN;

	#ifndef USE_QUAD_PRECISION
		lis_vector_copy(b,x);
	#else
		if( solver->precision==LIS_PRECISION_DOUBLE )
		{
			lis_vector_copy(b,x);
		}
		else
		{
			lis_vector_copyex_mm(b,x);
		}
	#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_psolveh_none"
LIS_INT lis_psolveh_none(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x)
{
	LIS_DEBUG_FUNC_IN;

	#ifndef USE_QUAD_PRECISION
		lis_vector_copy(b,x);
	#else
		if( solver->precision==LIS_PRECISION_DOUBLE )
		{
			lis_vector_copy(b,x);
		}
		else
		{
			lis_vector_copyex_mm(b,x);
		}
	#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_register"
LIS_INT lis_precon_register(char *name, LIS_PRECON_CREATE_XXX pcreate,
                            LIS_PSOLVE_XXX psolve, LIS_PSOLVEH_XXX psolveh)
{
	LIS_DEBUG_FUNC_IN;

	if( name==NULL || pcreate==NULL || psolve==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,
		           "registered preconditioner requires name, pcreate and psolve\n");
		return LIS_ERR_ILL_ARG;
	}

	if( precon_register_top==NULL )
	{
		precon_register_top = (LIS_PRECON_REGISTER *)lis_malloc(
			LIS_PRECON_REGISTER_MAX*sizeof(struct LIS_PRECON_REGISTER_STRUCT),
			"lis_precon_register::precon_register_top");
		if( precon_register_top==NULL )
		{
			LIS_SETERR_MEM(
				LIS_PRECON_REGISTER_MAX*sizeof(struct LIS_PRECON_REGISTER_STRUCT));
			return LIS_OUT_OF_MEMORY;
		}
	}

	if( precon_register_type-LIS_PRECON_TYPE_USERDEF==LIS_PRECON_REGISTER_MAX )
	{
		LIS_SETERR(LIS_FAILS,"lis_precon_resister is max\n");
		return LIS_FAILS;
	}

	precon_register_top[precon_register_type-LIS_PRECON_TYPE_USERDEF].pcreate = pcreate;
	precon_register_top[precon_register_type-LIS_PRECON_TYPE_USERDEF].psolve = psolve;
	precon_register_top[precon_register_type-LIS_PRECON_TYPE_USERDEF].psolveh = psolveh;
	precon_register_top[precon_register_type-LIS_PRECON_TYPE_USERDEF].pdestroy = NULL;
        precon_register_psd_create[
                precon_register_type-LIS_PRECON_TYPE_USERDEF] = NULL;
        precon_register_psd_update[
                precon_register_type-LIS_PRECON_TYPE_USERDEF] = NULL;
	precon_register_top[precon_register_type-LIS_PRECON_TYPE_USERDEF].precon_type =
		precon_register_type;
	strncpy(precon_register_top[precon_register_type-LIS_PRECON_TYPE_USERDEF].name,
	        name,LIS_PRECONNAME_MAX);
	precon_register_top[precon_register_type-LIS_PRECON_TYPE_USERDEF]
		.name[LIS_PRECONNAME_MAX] = '\0';
	precon_register_type++;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
#undef __FUNC__
#define __FUNC__ "lis_precon_register_ex"
LIS_INT lis_precon_register_ex(char *name, LIS_PRECON_CREATE_XXX pcreate,
                               LIS_PSOLVE_XXX psolve, LIS_PSOLVEH_XXX psolveh,
                               LIS_PRECON_DESTROY_XXX pdestroy)
{
    LIS_INT err;

    LIS_DEBUG_FUNC_IN;

    err = lis_precon_register(name,pcreate,psolve,psolveh);
    if( err ) return err;

    precon_register_top[
        precon_register_type-LIS_PRECON_TYPE_USERDEF-1].pdestroy = pdestroy;

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_register_psd"
LIS_INT lis_precon_register_psd(char *name,
                                LIS_PRECON_PSD_CREATE_XXX psd_create,
                                LIS_PRECON_PSD_UPDATE_XXX psd_update)
{
        LIS_INT i;
        LIS_INT nregister;

        LIS_DEBUG_FUNC_IN;

        if( name==NULL || psd_create==NULL || psd_update==NULL )
        {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                           "PSD registration requires name, psd_create and psd_update\n");
                return LIS_ERR_ILL_ARG;
        }

        if( precon_register_top==NULL )
        {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                           "registered preconditioner not found\n");
                return LIS_ERR_ILL_ARG;
        }

        nregister = precon_register_type-LIS_PRECON_TYPE_USERDEF;

        for(i=0;i<nregister;i++)
        {
                if( strncmp(precon_register_top[i].name,
                            name,LIS_PRECONNAME_MAX)==0 )
                {
                        precon_register_psd_create[i] = psd_create;
                        precon_register_psd_update[i] = psd_update;

                        LIS_DEBUG_FUNC_OUT;
                        return LIS_SUCCESS;
                }
        }

        LIS_SETERR(LIS_ERR_ILL_ARG,
                   "registered preconditioner not found\n");
        return LIS_ERR_ILL_ARG;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_register_free"
LIS_INT lis_precon_register_free(void)
{

	LIS_DEBUG_FUNC_IN;

	if( precon_register_top )
	{
		lis_free(precon_register_top);
		precon_register_top = NULL;
	}
	precon_register_type = LIS_PRECON_TYPE_USERDEF;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
