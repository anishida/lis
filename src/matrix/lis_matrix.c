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

/************************************************
 * lis_matrix_init
 * lis_matrix_check
 * lis_matrix_create
 * lis_matrix_destroy
 * lis_matrix_duplicate
 * lis_matrix_malloc
 * lis_matrix_assemble
 * lis_matrix_is_assembled
 * lis_matrix_get_range
 * lis_matrix_get_size
 * lis_matrix_get_nnz
 * lis_matrix_mark_values_changed
 * lis_matrix_mark_structure_changed
 * lis_matrix_get_generation
 * lis_matrix_get_type
 * lis_matrix_get_option
 * lis_matrix_set_type
 * lis_matrix_set_value
 * lis_matrix_set_option
 ************************************************/

#undef __FUNC__
#define __FUNC__ "lis_matrix_init"
LIS_INT lis_matrix_init(LIS_MATRIX *Amat)
{

	LIS_DEBUG_FUNC_IN;

	memset(*Amat,0,sizeof(struct LIS_MATRIX_STRUCT));

	(*Amat)->label       = LIS_LABEL_MATRIX;
	(*Amat)->matrix_type = LIS_MATRIX_CSR;
	(*Amat)->status      = LIS_MATRIX_DECIDING_SIZE;
/*	(*Amat)->status      = LIS_MATRIX_NULL;*/
	(*Amat)->w_annz      = LIS_MATRIX_W_ANNZ;
	(*Amat)->conv_bnr    = 2;
	(*Amat)->conv_bnc    = 2;
	(*Amat)->is_destroy  = LIS_TRUE;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_check"
LIS_INT lis_matrix_check(LIS_MATRIX A, LIS_INT level)
{
	LIS_DEBUG_FUNC_IN;

	switch( level )
	{
	case LIS_MATRIX_CHECK_NULL:
		if( !lis_is_malloc(A) )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		break;
	case LIS_MATRIX_CHECK_SIZE:
		if( !lis_is_malloc(A) )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		if( A->status==LIS_MATRIX_DECIDING_SIZE )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix size is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		break;
	case LIS_MATRIX_CHECK_TYPE:
		if( !lis_is_malloc(A) )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		if( A->status==LIS_MATRIX_DECIDING_SIZE )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix size is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
        /* only want this condition satisfied for the case of non-zero number of DOFs */
        /* on the current process */
		if( A->status==LIS_MATRIX_NULL && A->n>0 )
		{
            /* as the status is actually changed from ...NULL to ...ASSEMBLING in lis_matrix_set_value, */
            /* ...NULL here really means that the components are undefined, not the type */
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix components undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		break;
	case LIS_MATRIX_CHECK_NOT_ASSEMBLED:
		if( !lis_is_malloc(A) )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		if( A->status!=LIS_MATRIX_DECIDING_SIZE && A->status!=LIS_MATRIX_NULL && A->status!=LIS_MATRIX_ASSEMBLING )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A has already been assembled\n");
			return LIS_ERR_ILL_ARG;
		}
		break;
	case LIS_MATRIX_CHECK_SET:
		if( !lis_is_malloc(A) )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		if( A->status==LIS_MATRIX_DECIDING_SIZE )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix size is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		if( A->status!=LIS_MATRIX_NULL )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A has already been assembled\n");
			return LIS_ERR_ILL_ARG;
		}
		break;
	default:
		if( !lis_is_malloc(A) )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
		if( A->status==LIS_MATRIX_DECIDING_SIZE )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix size is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
/*        if( A->status==LIS_MATRIX_NULL )*/
		if( A->status==LIS_MATRIX_NULL && A->n>0 )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix type is undefined\n");
			return LIS_ERR_ILL_ARG;
		}
/*        if( A->status<=LIS_MATRIX_ASSEMBLING )*/
		if( A->status<=LIS_MATRIX_ASSEMBLING && A->n>0 )
		{
			LIS_SETERR(LIS_ERR_ILL_ARG,"matrix A is assembling\n");
			return LIS_ERR_ILL_ARG;
		}
		break;
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_matrix_create"
LIS_INT lis_matrix_create(LIS_Comm comm, LIS_MATRIX *Amat)
{
	LIS_INT nprocs,my_rank;  
	int int_nprocs,int_my_rank;

	LIS_DEBUG_FUNC_IN;

	*Amat = NULL;


	*Amat = (LIS_MATRIX)lis_malloc( sizeof(struct LIS_MATRIX_STRUCT),"lis_matrix_create::Amat" );
	if( NULL==*Amat )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_MATRIX_STRUCT));
		return LIS_OUT_OF_MEMORY;
	}
	lis_matrix_init(Amat);

	#ifdef USE_MPI
#if _DEBUG
	printf("c_comm = %d f_comm = %d\n",MPI_COMM_WORLD,comm);
#endif
		MPI_Comm_size(comm,&int_nprocs);
		MPI_Comm_rank(comm,&int_my_rank);
		nprocs = int_nprocs;
		my_rank = int_my_rank;
	#else
		nprocs  = 1;
		my_rank = 0;
	#endif
	(*Amat)->comm        = comm;
	(*Amat)->nprocs      = nprocs;
	(*Amat)->my_rank     = my_rank;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_size"
LIS_INT lis_matrix_set_size(LIS_MATRIX Amat, LIS_INT local_n, LIS_INT global_n)
{
	LIS_INT nprocs,my_rank;
	int int_nprocs,int_my_rank;
	LIS_INT is,ie;
	LIS_INT err;
	LIS_INT *ranges;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(Amat,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	if( global_n>0 && local_n>global_n )
	{
		LIS_SETERR2(LIS_ERR_ILL_ARG,"local n(=%D) is larger than global n(=%D)\n",local_n,global_n);
		return LIS_ERR_ILL_ARG;
	}
	if( local_n<0 || global_n<0 )
	{
		LIS_SETERR2(LIS_ERR_ILL_ARG,"local n(=%D) or global n(=%D) are less than 0\n",local_n,global_n);
		return LIS_ERR_ILL_ARG;
	}
    /* actually want to allow this case for MPI, but not otherwise */
    #ifndef USE_MPI
    if( local_n==0 && global_n==0 )
    {
        LIS_SETERR2(LIS_ERR_ILL_ARG,"local n(=%D) and global n(=%D) are 0\n",local_n,global_n);
        return LIS_ERR_ILL_ARG;
    }
    #endif
	#ifdef USE_MPI
	MPI_Comm_size(Amat->comm,&int_nprocs);
	nprocs = int_nprocs;
    /* change the logic to something a little more direct, i.e., that will not */
    /* throw an error if local_n=0 . . . */
	if( global_n>0 && global_n<nprocs )
	  {
	    LIS_SETERR2(LIS_ERR_ILL_ARG,"global n(=%D) is smaller than nprocs(=%D)\n",global_n,nprocs);
	    return LIS_ERR_ILL_ARG;
	  }
	#endif

	err = lis_ranges_create(Amat->comm,&local_n,&global_n,&ranges,&is,&ie,&nprocs,&my_rank);
	if( err )
	{
		return err;
	}

	Amat->status      = LIS_MATRIX_NULL;
	if( Amat->ranges ) lis_free(Amat->ranges);
	Amat->ranges      = ranges;
	Amat->n           = local_n;
	Amat->gn          = global_n;
	Amat->np          = local_n;
	Amat->my_rank     = my_rank;
	Amat->nprocs      = nprocs;
	Amat->is          = is;
	Amat->ie          = ie;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_LU_create"
LIS_INT lis_matrix_LU_create(LIS_MATRIX A)
{
	LIS_MATRIX_CORE		L,U;

	LIS_DEBUG_FUNC_IN;

	L = NULL;
	U = NULL;

	L = (LIS_MATRIX_CORE)lis_calloc(sizeof(struct LIS_MATRIX_CORE_STRUCT),"lis_matrix_LU_create::L");
	if( L==NULL )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_MATRIX_CORE_STRUCT));
		return LIS_OUT_OF_MEMORY;
	}
	U = (LIS_MATRIX_CORE)lis_calloc(sizeof(struct LIS_MATRIX_CORE_STRUCT),"lis_matrix_LU_create::U");
	if( U==NULL )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_MATRIX_CORE_STRUCT));
		lis_free(L);
		return LIS_OUT_OF_MEMORY;
	}

	A->L = L;
	A->U = U;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_LU_destroy"
LIS_INT lis_matrix_LU_destroy(LIS_MATRIX_CORE Amat)
{
	LIS_DEBUG_FUNC_IN;

	if( Amat )
	{
		if( Amat->ptr ) lis_free( Amat->ptr );
		if( Amat->row ) lis_free( Amat->row );
		if( Amat->col ) lis_free( Amat->col );
		if( Amat->index) lis_free( Amat->index );
		if( Amat->bptr ) lis_free( Amat->bptr );
		if( Amat->bindex ) lis_free( Amat->bindex );
		if( Amat->value ) lis_free( Amat->value );
		if( Amat->work ) lis_free( Amat->work );
		lis_free(Amat);
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_DLU_destroy"
LIS_INT lis_matrix_DLU_destroy(LIS_MATRIX Amat)
{
	LIS_DEBUG_FUNC_IN;

	if( Amat )
	{
		if( Amat->D ) lis_matrix_diag_destroy(Amat->D);
		if( Amat->L ) lis_matrix_LU_destroy(Amat->L);
		if( Amat->U ) lis_matrix_LU_destroy(Amat->U);
		Amat->D = NULL;
		Amat->L = NULL;
		Amat->U = NULL;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_storage_destroy"
LIS_INT lis_matrix_storage_destroy(LIS_MATRIX Amat)
{

	LIS_DEBUG_FUNC_IN;

	if( Amat )
	{
		if( Amat->is_destroy )
		{
			/*
			 * External CSR storage is application-owned.  Keep LIS-owned
			 * auxiliary storage under normal destruction semantics.
			 */
			if( !Amat->csr_external )
			{
				if( Amat->ptr ) lis_free( Amat->ptr );
				if( Amat->index ) lis_free( Amat->index );
				if( Amat->value ) lis_free( Amat->value );
			}
			if( Amat->row ) lis_free( Amat->row );
			if( Amat->col ) lis_free( Amat->col );
			if( Amat->bptr ) lis_free( Amat->bptr );
			if( Amat->bindex ) lis_free( Amat->bindex );
			if( Amat->work ) lis_free( Amat->work );
			if( Amat->conv_row ) lis_free( Amat->conv_row );
			if( Amat->conv_col ) lis_free( Amat->conv_col );
			if( Amat->w_nnz ) lis_free( Amat->w_nnz );
			if( Amat->w_row )
			{
#if 0
				for(i=0;i<Amat->n;i++)
				{
					lis_free(Amat->w_index[i]);
					lis_free(Amat->w_value[i]);
				}
#else
				lis_free_mat(Amat);
#endif
				lis_free2(3,Amat->w_row,Amat->w_index,Amat->w_value);
			}
		}
		Amat->row       = NULL;
		Amat->col       = NULL;
		Amat->ptr       = NULL;
		Amat->index     = NULL;
		Amat->bptr      = NULL;
		Amat->bindex    = NULL;
		Amat->value     = NULL;
		Amat->work      = NULL;
		Amat->csr_external = LIS_FALSE;
		Amat->conv_row  = NULL;
		Amat->conv_col  = NULL;
		Amat->w_nnz     = NULL;
		Amat->w_row     = NULL;
		Amat->w_index   = NULL;
		Amat->w_value   = NULL;
		Amat->v_value   = NULL;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/* Keep optional USER batch callbacks outside public LIS_MATRIX_STRUCT,
 * preserving field offsets and sizeof across header versions.
 * Callback setters and matrix destruction must not race with an active solve.
 * Per-worker row sources snapshot the callback at initialization.
 */
typedef struct LIS_USER_BATCH_BINDING_STRUCT
{
    LIS_MATRIX matrix;
    LIS_MATRIX_USER_GET_ROWS_BATCH get_rows;
    struct LIS_USER_BATCH_BINDING_STRUCT *next;
} LIS_USER_BATCH_BINDING;
static LIS_USER_BATCH_BINDING *lis_user_batch_bindings=NULL;

LIS_MATRIX_USER_GET_ROWS_BATCH lis_matrix_user_batch_lookup(LIS_MATRIX A)
{
    LIS_USER_BATCH_BINDING *item;
    LIS_MATRIX_USER_GET_ROWS_BATCH result=NULL;
#ifdef _OPENMP
#pragma omp critical(lis_user_batch_binding)
#endif
    {
        for(item=lis_user_batch_bindings;item!=NULL;item=item->next)
        {
            if(item->matrix==A)
            {
                result=item->get_rows;
                break;
            }
        }
    }
    return result;
}

static void lis_matrix_user_batch_forget(LIS_MATRIX A)
{
    LIS_USER_BATCH_BINDING *item=NULL,**cursor;
#ifdef _OPENMP
#pragma omp critical(lis_user_batch_binding)
#endif
    {
        cursor=&lis_user_batch_bindings;
        while(*cursor!=NULL && (*cursor)->matrix!=A)
            cursor=&(*cursor)->next;
        if(*cursor!=NULL)
        {
            item=*cursor;
            *cursor=item->next;
        }
    }
    if(item!=NULL) lis_free(item);
}

static LIS_INT lis_matrix_user_batch_install(
    LIS_MATRIX A,LIS_MATRIX_USER_GET_ROWS_BATCH callback)
{
    LIS_USER_BATCH_BINDING *item=NULL,*old=NULL,**cursor;
    if(callback!=NULL)
    {
        item=(LIS_USER_BATCH_BINDING *)lis_malloc(
            sizeof(*item),"lis_matrix_user_batch_install");
        if(item==NULL) return LIS_OUT_OF_MEMORY;
        item->matrix=A;
        item->get_rows=callback;
    }
#ifdef _OPENMP
#pragma omp critical(lis_user_batch_binding)
#endif
    {
        cursor=&lis_user_batch_bindings;
        while(*cursor!=NULL && (*cursor)->matrix!=A)
            cursor=&(*cursor)->next;
        if(*cursor!=NULL)
        {
            old=*cursor;
            *cursor=old->next;
        }
        if(item!=NULL)
        {
            item->next=lis_user_batch_bindings;
            lis_user_batch_bindings=item;
        }
    }
    if(old!=NULL) lis_free(old);
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_destroy"
LIS_INT lis_matrix_destroy(LIS_MATRIX Amat)
{
	LIS_DEBUG_FUNC_IN;

	/* Drop the ABI-neutral binding even for application-owned descriptors. */
    if(Amat!=NULL) lis_matrix_user_batch_forget(Amat);
	if( lis_is_malloc(Amat) )
	{
		if( Amat->operator_work )
		{
			lis_vector_destroy(Amat->operator_work);
			Amat->operator_work = NULL;
		}
		Amat->operator_A = NULL;
		Amat->operator_B = NULL;
		if( !Amat->is_fallocated ) lis_matrix_storage_destroy(Amat);
		lis_matrix_DLU_destroy(Amat);
		lis_matrix_diag_destroy(Amat->WD);
		if( Amat->l2g_map ) lis_free( Amat->l2g_map );
		if( Amat->commtable ) lis_commtable_destroy( Amat->commtable );
		if( Amat->ranges ) lis_free( Amat->ranges );
		lis_free(Amat);
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_duplicate"
LIS_INT lis_matrix_duplicate(LIS_MATRIX Ain, LIS_MATRIX *Aout)
{
	LIS_INT err;
	LIS_INT nprocs;
	#ifdef USE_MPI
		LIS_INT i;
		LIS_INT *ranges;
		LIS_INT *l2g_map;
	#endif

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(Ain,LIS_MATRIX_CHECK_ALL);
	if( err ) return err;

	nprocs = Ain->nprocs;
	*Aout = NULL;

	*Aout = (LIS_MATRIX)lis_malloc( sizeof(struct LIS_MATRIX_STRUCT),"lis_matrix_duplicate::Aout" );
	if( NULL==*Aout )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_MATRIX_STRUCT));
		return LIS_OUT_OF_MEMORY;
	}
	lis_matrix_init(Aout);

	#ifdef USE_MPI
		/* Matrix-free USER and partially assembled matrices have no
		 * communication table or ghost columns. Never duplicate zero
		 * bytes or dereference missing MPI metadata. */
		if(Ain->np<Ain->n || Ain->ranges==NULL || nprocs<1 ||
		   (Ain->np>Ain->n && Ain->l2g_map==NULL))
		{
			lis_matrix_destroy(*Aout);
			*Aout=NULL;
			return LIS_ERR_ILL_ARG;
		}
		l2g_map=NULL;
		if(Ain->np>Ain->n)
		{
			l2g_map=(LIS_INT *)lis_malloc(
				(size_t)(Ain->np-Ain->n)*sizeof(LIS_INT),
				"lis_matrix_duplicate::l2g_map");
			if(l2g_map==NULL)
			{
				LIS_SETERR_MEM((size_t)(Ain->np-Ain->n)*sizeof(LIS_INT));
				lis_matrix_destroy(*Aout);
				*Aout=NULL;
				return LIS_OUT_OF_MEMORY;
			}
			memcpy(l2g_map,Ain->l2g_map,
				(size_t)(Ain->np-Ain->n)*sizeof(LIS_INT));
		}
		ranges=(LIS_INT *)lis_malloc(
			((size_t)nprocs+1)*sizeof(LIS_INT),
			"lis_matrix_duplicate::range");
		if(ranges==NULL)
		{
			LIS_SETERR_MEM(((size_t)nprocs+1)*sizeof(LIS_INT));
			if(l2g_map!=NULL)lis_free(l2g_map);
			lis_matrix_destroy(*Aout);
			*Aout=NULL;
			return LIS_OUT_OF_MEMORY;
		}
		for(i=0;i<nprocs+1;i++)ranges[i]=Ain->ranges[i];
		(*Aout)->ranges=ranges;
		(*Aout)->l2g_map=l2g_map;
	#else
		(*Aout)->ranges      = NULL;
	#endif

	(*Aout)->status      = LIS_MATRIX_NULL;
	(*Aout)->is_block    = Ain->is_block;
	(*Aout)->n           = Ain->n;
	(*Aout)->gn          = Ain->gn;
	(*Aout)->np          = Ain->np;
	(*Aout)->comm        = Ain->comm;
	(*Aout)->my_rank     = Ain->my_rank;
	(*Aout)->nprocs      = Ain->nprocs;
	(*Aout)->is          = Ain->is;
	(*Aout)->ie          = Ain->ie;
	(*Aout)->origin      = Ain->origin;
	(*Aout)->is_destroy  = Ain->is_destroy;

#ifdef USE_MPI
	if(Ain->commtable!=NULL)
	{
		err=lis_commtable_duplicateM(Ain,Aout);
		if(err)
		{
			lis_matrix_destroy(*Aout);
			*Aout=NULL;
			return err;
		}
		(*Aout)->is_comm=LIS_TRUE;
	}
	/* A USER source with no commtable has no halo to duplicate.
	 * Its target can still assemble a CSR communication table later. */
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_copy_struct"
LIS_INT lis_matrix_copy_struct(LIS_MATRIX Ain, LIS_MATRIX Aout)
{
	LIS_DEBUG_FUNC_IN;

	memcpy(Aout,Ain,sizeof(struct LIS_MATRIX_STRUCT));

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_range"
LIS_INT lis_matrix_get_range(LIS_MATRIX A, LIS_INT *is, LIS_INT *ie)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SIZE);
	if( err ) return err;

	*is = A->is;
	*ie = A->ie;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_size"
LIS_INT lis_matrix_get_size(LIS_MATRIX A, LIS_INT *local_n, LIS_INT *global_n)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SIZE);
	if( err ) return err;

	*local_n  = A->n;
	*global_n = A->gn;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_nnz"
LIS_INT lis_matrix_get_nnz(LIS_MATRIX A, LIS_INT *nnz)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SIZE);
	if( err ) return err;

	*nnz = A->nnz;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_capabilities"
LIS_INT lis_matrix_get_capabilities(
        LIS_MATRIX A,
        LIS_INT *capabilities)
{
        LIS_INT err;
        LIS_INT cap_a;
        LIS_INT cap_b;
        LIS_INT base;

        LIS_DEBUG_FUNC_IN;

        err = lis_matrix_check(
                A,
                LIS_MATRIX_CHECK_SIZE);

        if( err ) return err;

        if( capabilities==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "capabilities output pointer is NULL\n");

                return LIS_ERR_ILL_ARG;
        }

        *capabilities = 0;

        base =
                LIS_MATRIX_CAP_MATVEC
                |
                LIS_MATRIX_CAP_MATVECH
                |
                LIS_MATRIX_CAP_DIAGONAL;

        switch( A->matrix_type )
        {
        case LIS_MATRIX_CSR:
        case LIS_MATRIX_CSC:
        case LIS_MATRIX_MSR:
        case LIS_MATRIX_DIA:
        case LIS_MATRIX_ELL:
        case LIS_MATRIX_JAD:
        case LIS_MATRIX_BSR:
        case LIS_MATRIX_BSC:
        case LIS_MATRIX_VBR:
        case LIS_MATRIX_COO:
        case LIS_MATRIX_DNS:

                *capabilities = base;
                break;


        case LIS_MATRIX_USER:

                if( A->user_matvec!=NULL )
                {
                        *capabilities |=
                                LIS_MATRIX_CAP_MATVEC;
                }

                if( A->user_matvech!=NULL )
                {
                        *capabilities |=
                                LIS_MATRIX_CAP_MATVECH;
                }

                if( A->user_get_diagonal!=NULL )
                {
                        *capabilities |=
                                LIS_MATRIX_CAP_DIAGONAL;
                }

                if( A->user_get_row!=NULL )
                {
                        *capabilities |=
                                LIS_MATRIX_CAP_ROW_ACCESS;

                        if( A->user_get_row_thread_safe )
                        {
                                *capabilities |=
                                        LIS_MATRIX_CAP_ROW_THREAD_SAFE;
                        }

                        /*
                         * USER row callbacks expose global column indices.
                         * In serial, global and local numbering coincide,
                         * so row access is sufficient for generic matvec,
                         * matvech and diagonal operations.
                         */
                        if( A->nprocs==1 && A->n==A->gn )
                        {
                                *capabilities |=
                                        LIS_MATRIX_CAP_MATVEC
                                        |
                                        LIS_MATRIX_CAP_MATVECH
                                        |
                                        LIS_MATRIX_CAP_DIAGONAL;
                        }
                }

                break;


        case LIS_MATRIX_OPERATOR:

                if( A->operator_A==NULL )
                {
                        LIS_SETERR(
                                LIS_ERR_ILL_ARG,
                                "matrix operator is not initialized\n");

                        return LIS_ERR_ILL_ARG;
                }

                err = lis_matrix_get_capabilities(
                        A->operator_A,
                        &cap_a);

                if( err ) return err;

                /*
                 * Scaled operator D*A*D.
                 *
                 * Row access is intentionally not inherited because
                 * LIS_MATRIX_OPERATOR does not expose a row-access API.
                 */
                if( A->operator_scale!=NULL )
                {
                        *capabilities =
                                cap_a
                                &
                                base;

                        break;
                }

                /*
                 * Linear-combination operator alpha*A + beta*B.
                 *
                 * An operation is available only when both operands
                 * provide it. Row access is not exposed for operators.
                 */
                if( A->operator_B==NULL )
                {
                        LIS_SETERR(
                                LIS_ERR_ILL_ARG,
                                "matrix operator is not initialized\n");

                        return LIS_ERR_ILL_ARG;
                }

                err = lis_matrix_get_capabilities(
                        A->operator_B,
                        &cap_b);

                if( err ) return err;

                *capabilities =
                        cap_a
                        &
                        cap_b
                        &
                        base;

                break;


        default:

                *capabilities = 0;
                break;
        }

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_mark_values_changed"
LIS_INT lis_matrix_mark_values_changed(LIS_MATRIX A)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	A->value_generation++;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_mark_structure_changed"
LIS_INT lis_matrix_mark_structure_changed(LIS_MATRIX A)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	A->structure_generation++;
	A->value_generation++;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_generation"
LIS_INT lis_matrix_get_generation(
	LIS_MATRIX A,
	LIS_UNSIGNED_INT *structure_generation,
	LIS_UNSIGNED_INT *value_generation)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	if( structure_generation==NULL && value_generation==NULL )
	{
		LIS_SETERR(
			LIS_ERR_ILL_ARG,
			"both matrix generation output pointers are NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	if( structure_generation!=NULL )
	{
		*structure_generation = A->structure_generation;
	}

	if( value_generation!=NULL )
	{
		*value_generation = A->value_generation;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_assemble"
LIS_INT lis_matrix_assemble(LIS_MATRIX A)
{
	LIS_INT err;
	LIS_INT matrix_type;
	LIS_MATRIX B;
	LIS_UNSIGNED_INT structure_generation;
	LIS_UNSIGNED_INT value_generation;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_TYPE);
	if( err ) return err;

	matrix_type = A->matrix_type;
	if( A->status==LIS_MATRIX_ASSEMBLING )
	{
		structure_generation = A->structure_generation;
		value_generation     = A->value_generation;

		A->matrix_type = LIS_MATRIX_RCO;
		A->status      = LIS_MATRIX_RCO;
		#ifdef USE_MPI
			err = lis_matrix_g2l(A);
			if( err ) return err;
			err = lis_commtable_create(A);
			if( err ) return err;
			A->is_comm = LIS_TRUE;
		#endif
		err = lis_matrix_duplicate(A,&B);
		if( err ) return err;
		err = lis_matrix_set_type(B,matrix_type);
		if( err )
		{
			lis_matrix_destroy(B);
			return err;
		}
		err = lis_matrix_convert(A,B);
		if( err )
		{
			/* Conversion may fail after allocating only part of B.
			 * The original RCO matrix A still owns its own storage. */
			lis_matrix_destroy(B);
			return err;
		}
		lis_matrix_storage_destroy(A);
		lis_matrix_DLU_destroy(A);
		lis_matrix_diag_destroy(A->WD);
		if( A->l2g_map ) lis_free( A->l2g_map );
		if( A->commtable ) lis_commtable_destroy( A->commtable );
		if( A->ranges ) lis_free( A->ranges );
		err = lis_matrix_copy_struct(B,A);
		if( err ) return err;
		lis_free(B);

		A->structure_generation = structure_generation;
		A->value_generation     = value_generation;

		/* Conversion has already assembled B and may have allocated its
		 * JAD workspace. The shallow copy transfers ownership to A. */
		if( A->matrix_type==LIS_MATRIX_JAD && A->work==NULL )
		{
			A->work = (LIS_SCALAR *)lis_malloc(A->n*sizeof(LIS_SCALAR),"lis_matrix_assemble::A->work");
			if( A->work==NULL )
			{
				LIS_SETERR_MEM(A->n*sizeof(LIS_SCALAR));
				return LIS_OUT_OF_MEMORY;
			}
		}

		LIS_DEBUG_FUNC_OUT;
		return LIS_SUCCESS;
	}
	else if( A->status<0 && A->n>0 )
	{
		A->status      = -A->status;
		A->matrix_type = A->status;
		if( A->matrix_type==LIS_MATRIX_JAD )
		{
			A->work = (LIS_SCALAR *)lis_malloc(A->n*sizeof(LIS_SCALAR),"lis_matrix_assemble::A->work");
			if( A->work==NULL )
			{
				LIS_SETERR_MEM(A->n*sizeof(LIS_SCALAR));
				return LIS_OUT_OF_MEMORY;
			}
		}
	}
	#ifdef USE_MPI
		if( !A->is_pmat )
		{
			/* An existing communication table means the source is already
			 * in local index space, even if it has zero ghost columns
			 * and therefore no l2g_map.  Do not run g2l a second time:
			 * non-CSR matrix formats may not implement that conversion. */
			if( A->l2g_map==NULL && A->commtable==NULL )
			{
				err = lis_matrix_g2l(A);
				if( err ) return err;
			}
			if( A->commtable==NULL )			
			{
				err = lis_commtable_create(A);
				if( err ) return err;
			}
		}
	#endif
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_is_assembled"
LIS_INT lis_matrix_is_assembled(LIS_MATRIX A)
{
  if( A->status!=LIS_MATRIX_NULL ) return !LIS_SUCCESS;
  else                             return  LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_value"
LIS_INT lis_matrix_set_value(LIS_INT flag, LIS_INT i, LIS_INT j, LIS_SCALAR value, LIS_MATRIX A)
{
	LIS_INT n,gn,is,k;
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NOT_ASSEMBLED);
	if( err ) return err;

	n   = A->n;
	gn  = A->gn;
	is  = A->is;
	if( A->origin )
	{
		i--;
		j--;
	}
	if( i<0  || j<0 )
	{
		k = 0;
		if( A->origin )
		{
			i++;
			j++;
			k++;
		}
		LIS_SETERR3(LIS_ERR_ILL_ARG,"i(=%D) or j(=%D) are less than %D\n",i,j,k);
		return LIS_ERR_ILL_ARG;
	}
	if( i>=gn || j>=gn )
	{
		if( A->origin )
		{
			i++;
			j++;
		}
		LIS_SETERR3(LIS_ERR_ILL_ARG,"i(=%D) or j(=%D) are larger than global n=(%D)\n",i,j,gn);
		return LIS_ERR_ILL_ARG;
	}

	if( A->status==LIS_MATRIX_NULL )
	{
		if( A->w_nnz==NULL )
		{
			A->w_nnz = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_matrix_set_value::A->w_nnz");
			if( A->w_nnz==NULL )
			{
				LIS_SETERR_MEM(n*sizeof(LIS_INT));
				return LIS_OUT_OF_MEMORY;
			}
			for(k=0;k<n;k++) A->w_nnz[k] = A->w_annz;
		}
		err = lis_matrix_malloc_rco(n,A->w_nnz,&A->w_row,&A->w_index,&A->w_value);
		if( err )
		{
			lis_free(A->w_nnz);
			A->w_nnz = NULL;
			return err;
		}
		A->status  = LIS_MATRIX_ASSEMBLING;
		A->is_copy = LIS_TRUE;
	}
	for(k=0;k<A->w_row[i-is];k++)
	{
		if( A->w_index[i-is][k]==j ) break;
	}
	if( k<A->w_row[i-is] )
	{
		if( flag==LIS_INS_VALUE )
		{
			A->w_value[i-is][k] = value;
		}
		else
		{
			A->w_value[i-is][k] += value;
		}
	}
	else
	{
		if( A->w_nnz[i-is]==A->w_row[i-is] )
		{
			LIS_INT old_nnz,new_nnz,growth;

			old_nnz = A->w_nnz[i-is];
			growth  = old_nnz;

			if( growth<A->w_annz )
			{
				growth = A->w_annz;
			}
			if( growth<1 )
			{
				growth = 1;
			}

			if( old_nnz>=gn || growth>gn-old_nnz )
			{
				new_nnz = gn;
			}
			else
			{
				new_nnz = old_nnz + growth;
			}

			if( new_nnz<=old_nnz )
			{
				LIS_SETERR_MEM((old_nnz+1)*sizeof(LIS_SCALAR));
				return LIS_OUT_OF_MEMORY;
			}

			err = lis_matrix_realloc_rco(i-is,new_nnz,&A->w_index,&A->w_value);
			if( err )
			{
				for(k=0;k<n;k++)
				{
					lis_free(A->w_index[k]);
					lis_free(A->w_value[k]);
				}
				lis_free2(4,A->w_nnz,A->w_row,A->w_index,A->w_value);
				A->w_nnz   = NULL;
				A->w_row   = NULL;
				A->w_index = NULL;
				A->w_value = NULL;
				A->status  = LIS_MATRIX_NULL;
				return err;
			}
			A->w_nnz[i-is] = new_nnz;
		}

		k                   = A->w_row[i-is]++;
		A->w_index[i-is][k] = j;
		A->w_value[i-is][k] = value;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_matrix_psd_set_value"
LIS_INT lis_matrix_psd_set_value(LIS_INT flag, LIS_INT i, LIS_INT j, LIS_SCALAR value, LIS_MATRIX A)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

    /* presuming that the matrix is assembled */
    /* still, if not, default defined below */
    switch(A->status) {
        case LIS_MATRIX_CSR:
            err=lis_matrix_psd_set_value_csr(flag,i,j,value,A);
            if (err) return err;
            break;
        case LIS_MATRIX_CSC:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_MSR:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_DIA:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_ELL:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_JAD:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_BSR:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_BSC:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_VBR:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_COO:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        case LIS_MATRIX_DNS:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
        default:
            err = LIS_ERR_NOT_IMPLEMENTED;
            return err;
    }

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_values"
LIS_INT lis_matrix_set_values(LIS_INT flag, LIS_INT n, LIS_SCALAR value[], LIS_MATRIX A)
{
  LIS_INT i,j;
  LIS_DEBUG_FUNC_IN;

  for (i=0;i<n;i++)
    {
      for (j=0;j<n;j++)
	{
	  lis_matrix_set_value(flag, i, j, value[i*n+j], A);
	}
    }

  LIS_DEBUG_FUNC_OUT;
  return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_matrix_create_operator"
LIS_INT lis_matrix_create_operator(LIS_SCALAR alpha, LIS_MATRIX A,
                                   LIS_SCALAR beta, LIS_MATRIX B,
                                   LIS_MATRIX *C)
{
	LIS_INT err, i;
	LIS_MATRIX T;

#ifdef USE_MPI
	int mpi_err, comm_result;
#endif

	LIS_DEBUG_FUNC_IN;

	if( C==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"operator output pointer is NULL\n");
		return LIS_ERR_ILL_ARG;
	}
	*C = NULL;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
	if( err ) return err;
	err = lis_matrix_check(B,LIS_MATRIX_CHECK_ALL);
	if( err ) return err;

	if( A->gn!=B->gn || A->n!=B->n ||
	    A->is!=B->is || A->ie!=B->ie ||
	    A->nprocs!=B->nprocs )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,
		           "operator matrices A and B use incompatible distributions\n");
		return LIS_ERR_ILL_ARG;
	}

	if( (A->ranges==NULL)!=(B->ranges==NULL) )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,
		           "operator matrices A and B use incompatible ranges\n");
		return LIS_ERR_ILL_ARG;
	}
	if( A->ranges!=NULL )
	{
		for(i=0;i<=A->nprocs;i++)
		{
			if( A->ranges[i]!=B->ranges[i] )
			{
				LIS_SETERR(LIS_ERR_ILL_ARG,
				           "operator matrices A and B use different row partitions\n");
				return LIS_ERR_ILL_ARG;
			}
		}
	}

#ifdef USE_MPI
	mpi_err = MPI_Comm_compare(A->comm,B->comm,&comm_result);
	if( mpi_err!=MPI_SUCCESS ||
	    (comm_result!=MPI_IDENT && comm_result!=MPI_CONGRUENT) )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,
		           "operator matrices A and B use incompatible communicators\n");
		return LIS_ERR_ILL_ARG;
	}
#endif

	T = NULL;
	err = lis_matrix_create(A->comm,&T);
	if( err ) return err;

	err = lis_matrix_set_size(T,A->n,A->gn);
	if( err )
	{
		lis_matrix_destroy(T);
		return err;
	}

	/*
	 * X is shared by the two nested matvecs. In MPI builds each operand may
	 * require a different halo size, so the operator vector layout must be
	 * large enough for both communication tables.
	 */
	T->np  = _max(A->np,B->np);
	T->pad = _max(A->pad,B->pad);

	T->origin         = A->origin;
	T->matrix_type    = LIS_MATRIX_OPERATOR;
	T->status         = LIS_MATRIX_OPERATOR;
	T->operator_A     = A;
	T->operator_B     = B;
	T->operator_alpha = alpha;
	T->operator_beta  = beta;
	T->operator_scale = NULL;

	err = lis_vector_duplicate(T,&T->operator_work);
	if( err )
	{
		lis_matrix_destroy(T);
		return err;
	}

	*C = T;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_create_scaled_operator"
LIS_INT lis_matrix_create_scaled_operator(
        LIS_MATRIX A, LIS_VECTOR scale, LIS_MATRIX *C)
{
        LIS_INT err;
        LIS_MATRIX T;

        LIS_DEBUG_FUNC_IN;

        if( C==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "scaled operator output pointer is NULL\n");
                return LIS_ERR_ILL_ARG;
        }

        *C = NULL;

        err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
        if( err ) return err;

        if( scale==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "scaled operator requires a scaling vector\n");
                return LIS_ERR_ILL_ARG;
        }

        if( scale->n!=A->n || scale->gn!=A->gn )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "scaled operator uses an incompatible scaling vector\n");
                return LIS_ERR_ILL_ARG;
        }

        T = NULL;

        err = lis_matrix_create(A->comm,&T);
        if( err ) return err;

        err = lis_matrix_set_size(T,A->n,A->gn);
        if( err )
        {
                lis_matrix_destroy(T);
                return err;
        }

        /*
         * The scaled operator wraps A without taking ownership.
         * Preserve A's vector layout so nested matrix-free/MPI matvecs
         * can use the same local and halo dimensions.
         */
        T->np     = A->np;
        T->pad    = A->pad;
        T->origin = A->origin;

        T->matrix_type = LIS_MATRIX_OPERATOR;
        T->status      = LIS_MATRIX_OPERATOR;

        T->operator_A     = A;
        T->operator_B     = NULL;
        T->operator_alpha = (LIS_SCALAR)0.0;
        T->operator_beta  = (LIS_SCALAR)0.0;
        T->operator_scale = scale;

        err = lis_vector_duplicate(
                T,&T->operator_work);
        if( err )
        {
                lis_matrix_destroy(T);
                return err;
        }

        *C = T;

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_matrix_set_user"
LIS_INT lis_matrix_set_user(LIS_MATRIX A, void *user_data,
                            LIS_MATRIX_USER_MATVEC matvec,
                            LIS_MATRIX_USER_MATVEC matvech)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SET);
	if( err ) return err;

	/*
	 * A USER matrix may be initialized without an explicit matvec.
	 * A later row callback can provide generic serial operations.
	 * Explicit callbacks keep priority when they are present.
	 */
	A->matrix_type  = LIS_MATRIX_USER;
	A->status       = LIS_MATRIX_USER;
	A->user_data    = user_data;
	A->user_matvec  = matvec;
	A->user_matvech = matvech;
	A->user_matvec_block  = NULL;
	A->user_matvech_block = NULL;
	A->user_get_diagonal = NULL;
	A->user_get_row      = NULL;
        lis_matrix_user_batch_forget(A);
	A->user_get_row_thread_safe = LIS_FALSE;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_user_matvec_block"
LIS_INT lis_matrix_set_user_matvec_block(
        LIS_MATRIX A,
        LIS_MATRIX_USER_MATVEC_BLOCK matvec_block,
        LIS_MATRIX_USER_MATVEC_BLOCK matvech_block)
{
        LIS_INT err;

        LIS_DEBUG_FUNC_IN;

        err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
        if( err ) return err;

        if( A->matrix_type!=LIS_MATRIX_USER )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "matrix is not LIS_MATRIX_USER\n");
                return LIS_ERR_ILL_ARG;
        }

        A->user_matvec_block  = matvec_block;
        A->user_matvech_block = matvech_block;

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_user_diagonal"
LIS_INT lis_matrix_set_user_diagonal(
        LIS_MATRIX A, LIS_MATRIX_USER_GET_DIAGONAL get_diagonal)
{
        LIS_INT err;

        LIS_DEBUG_FUNC_IN;

        err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
        if( err ) return err;

        if( A->matrix_type!=LIS_MATRIX_USER )
        {
                LIS_SETERR(LIS_ERR_ILL_ARG,"matrix is not LIS_MATRIX_USER\n");
                return LIS_ERR_ILL_ARG;
        }

        A->user_get_diagonal = get_diagonal;

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_user_row"
LIS_INT lis_matrix_set_user_row(
        LIS_MATRIX A, LIS_MATRIX_USER_GET_ROW get_row)
{
        LIS_INT err;

        LIS_DEBUG_FUNC_IN;

        err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
        if( err ) return err;

        if( A->matrix_type!=LIS_MATRIX_USER )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "matrix is not LIS_MATRIX_USER\n");
                return LIS_ERR_ILL_ARG;
        }

        A->user_get_row = get_row;
        lis_matrix_user_batch_forget(A);
        /*
         * Thread safety belongs to the currently installed callback.
         * Replacing the callback always requires a new explicit opt-in.
         */
        A->user_get_row_thread_safe = LIS_FALSE;

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_user_rows_batch"
LIS_INT lis_matrix_set_user_rows_batch(
    LIS_MATRIX A,LIS_MATRIX_USER_GET_ROWS_BATCH get_rows_batch)
{
    LIS_INT err;
    LIS_DEBUG_FUNC_IN;
    err=lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
    if(err) return err;
    if(A->matrix_type!=LIS_MATRIX_USER)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"batch row callback requires USER matrix");
        return LIS_ERR_ILL_ARG;
    }
    if(get_rows_batch!=NULL && A->user_get_row==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "install single-row callback before batch-row optimization");
        return LIS_ERR_ILL_ARG;
    }
    err=lis_matrix_user_batch_install(A,get_rows_batch);
    if(err) return err;
    /* Reaffirm callback thread safety after replacing an implementation. */
    A->user_get_row_thread_safe=LIS_FALSE;
    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_user_row_thread_safe"
LIS_INT lis_matrix_set_user_row_thread_safe(
        LIS_MATRIX A, LIS_INT thread_safe)
{
        LIS_INT err;

        LIS_DEBUG_FUNC_IN;

        err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
        if( err ) return err;

        if( A->matrix_type!=LIS_MATRIX_USER ||
            (thread_safe!=LIS_FALSE && thread_safe!=LIS_TRUE) )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "invalid USER row thread-safety setting\n");
                return LIS_ERR_ILL_ARG;
        }

        if( thread_safe && A->user_get_row==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "USER row callback must be set before marking it thread-safe\n");
                return LIS_ERR_ILL_ARG;
        }

        A->user_get_row_thread_safe = thread_safe;

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_user_row"
LIS_INT lis_matrix_get_user_row(
        LIS_MATRIX A,
        LIS_INT local_row,
        LIS_INT *nnz,
        LIS_INT *cols,
        LIS_SCALAR *vals)
{
        LIS_INT err;
        LIS_INT k;
        LIS_INT capacity;
        LIS_INT query_mode;

        LIS_DEBUG_FUNC_IN;

        err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
        if( err ) return err;

        if( A->matrix_type!=LIS_MATRIX_USER )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "matrix is not LIS_MATRIX_USER\n");
                return LIS_ERR_ILL_ARG;
        }

        if( nnz==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "nnz output pointer is NULL\n");
                return LIS_ERR_ILL_ARG;
        }

        if( local_row<0 || local_row>=A->n )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "local row is outside the local matrix range\n");
                return LIS_ERR_ILL_ARG;
        }

        if( (cols==NULL)!=(vals==NULL) )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "cols and vals must either both be NULL "
                        "or both be non-NULL\n");
                return LIS_ERR_ILL_ARG;
        }

        if( A->user_get_row==NULL )
        {
                LIS_SETERR(
                        LIS_ERR_NOT_IMPLEMENTED,
                        "LIS_MATRIX_USER row callback is not set\n");
                return LIS_ERR_NOT_IMPLEMENTED;
        }

        query_mode = (cols==NULL && vals==NULL);

        if( query_mode )
        {
                capacity = 0;
        }
        else
        {
                capacity = *nnz;

                if( capacity<0 )
                {
                        LIS_SETERR(
                                LIS_ERR_ILL_ARG,
                                "row capacity is negative\n");
                        return LIS_ERR_ILL_ARG;
                }
        }

        LIS_CALLBACK_INVOKE(err,A->user_get_row(A->user_data,local_row,nnz,cols,vals));

        if( err ) return err;

        if( *nnz<0 )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "LIS_MATRIX_USER row callback returned "
                        "a negative nnz\n");
                return LIS_ERR_ILL_ARG;
        }

        if( !query_mode && *nnz>capacity )
        {
                LIS_SETERR(
                        LIS_ERR_ILL_ARG,
                        "LIS_MATRIX_USER row callback exceeded "
                        "the supplied capacity\n");
                return LIS_ERR_ILL_ARG;
        }

        if( !query_mode )
        {
                for(k=0;k<*nnz;k++)
                {
                        if( cols[k]<0 || cols[k]>=A->gn )
                        {
                                LIS_SETERR(
                                        LIS_ERR_ILL_ARG,
                                        "LIS_MATRIX_USER row callback "
                                        "returned an invalid global column\n");
                                return LIS_ERR_ILL_ARG;
                        }
                }
        }

        LIS_DEBUG_FUNC_OUT;
        return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_user_data"
LIS_INT lis_matrix_get_user_data(LIS_MATRIX A, void **user_data)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
	if( err ) return err;
	if( user_data==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"user_data output pointer is NULL\n");
		return LIS_ERR_ILL_ARG;
	}
	if( A->matrix_type!=LIS_MATRIX_USER )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"matrix is not LIS_MATRIX_USER\n");
		return LIS_ERR_ILL_ARG;
	}

	*user_data = A->user_data;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_type"
LIS_INT lis_matrix_set_type(LIS_MATRIX A, LIS_INT matrix_type)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NOT_ASSEMBLED);
	if( err ) return err;
	if( matrix_type < LIS_MATRIX_CSR || matrix_type > LIS_MATRIX_DNS )
	{
		LIS_SETERR2(LIS_ERR_ILL_ARG,"matrix_type is %D (Set between 1 to %D)\n", matrix_type, LIS_MATRIX_DNS);
		return LIS_ERR_ILL_ARG;
	}

	A->matrix_type = matrix_type;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_type"
LIS_INT lis_matrix_get_type(LIS_MATRIX A, LIS_INT *matrix_type)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	*matrix_type = A->matrix_type;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_destroyflag"
LIS_INT lis_matrix_set_destroyflag(LIS_MATRIX A, LIS_INT flag)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	if( flag )
	{
		A->is_destroy = LIS_TRUE;
	}
	else
	{
		A->is_destroy = LIS_FALSE;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_destroyflag"
LIS_INT lis_matrix_get_destroyflag(LIS_MATRIX A, LIS_INT *flag)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	*flag = A->is_destroy;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_malloc"
LIS_INT lis_matrix_malloc(LIS_MATRIX A, LIS_INT nnz_row, LIS_INT nnz[])
{
	LIS_INT n,k;
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NOT_ASSEMBLED);
	if( err ) return err;

	n   = A->n;
	if( A->w_nnz==NULL )
	{
		A->w_nnz = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_matrix_malloc::A->w_nnz");
		if( A->w_nnz==NULL )
		{
			LIS_SETERR_MEM(n*sizeof(LIS_INT));
			return LIS_OUT_OF_MEMORY;
		}
	}
	if( nnz==NULL )
	{
		A->w_annz = nnz_row;
		for(k=0;k<n;k++) A->w_nnz[k] = nnz_row;
	}
	else
	{
		for(k=0;k<n;k++) A->w_nnz[k] = nnz[k];
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_unset"
LIS_INT lis_matrix_unset(LIS_MATRIX A)
{
	LIS_INT err;

 	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SIZE);
	if( err ) return err;
	
	if( A->is_copy )
	{
		lis_matrix_storage_destroy(A);
	}
	A->row     = NULL;
	A->col     = NULL;
	A->ptr     = NULL;
	A->index   = NULL;
	A->bptr    = NULL;
	A->bindex  = NULL;
	A->value   = NULL;
	A->is_copy = LIS_FALSE;
	A->csr_external = LIS_FALSE;
	A->status  = LIS_MATRIX_NULL;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

