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
#include <limits.h>
#include <stdint.h>
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

/************************************************
 * function                    | SOM |
 *-----------------------------+-----+
 * lis_matrix_set              | o   |
 * lis_matrix_setDLU           | o   |
 * lis_matrix_malloc           | o   |
 * lis_matrix_elements_copy    | o   |
 * lis_matrix_transpose        | o   |
 * lis_matrix_split            | o   |
 * lis_matrix_merge            | o   |
 *-----------------------------+-----+-----+
 * function                    |merge|split|
 *-----------------------------+-----+-----|
 * lis_matrix_convert          | o   |     |
 * lis_matrix_copy             | o   | o   |
 * lis_matrix_get_diagonal     | o   | o   |
 * lis_matrix_shift_diagonal   | o   | o   |
 * lis_matrix_scale            | o   | o   |
 * lis_matrix_scale_symm       | o   | o   |
 * lis_matrix_normf            | o   | o   |
 * lis_matrix_sort             | o   | o   |
 * lis_matrix_solve            | xxx | o   |
 * lis_matrix_solveh           | xxx | o   |
 ************************************************/

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_csr"
LIS_INT lis_matrix_set_csr(LIS_INT nnz, LIS_INT *ptr, LIS_INT *index, LIS_SCALAR *value, LIS_MATRIX A)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

#if 0
	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SET);
	if( err ) return err;
#else
	if(lis_matrix_is_assembled(A)) {
	  LIS_DEBUG_FUNC_OUT;
	  return LIS_SUCCESS;
	}
	else {
	  err = lis_matrix_check(A,LIS_MATRIX_CHECK_SET);
	  if( err ) return err;
	}
#endif

	A->ptr         = ptr;
	A->index       = index;
	A->value       = value;
	A->is_copy     = LIS_FALSE;
	A->csr_external = LIS_FALSE;
	A->status      = -LIS_MATRIX_CSR;
	A->nnz         = nnz;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_csr_external"
LIS_INT lis_matrix_set_csr_external(
	LIS_INT nnz,
	LIS_INT *ptr,
	LIS_INT *index,
	LIS_SCALAR *value,
	LIS_MATRIX A)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SET);
	if( err ) return err;

	if( nnz<0 )
	{
		LIS_SETERR1(LIS_ERR_ILL_ARG,"nnz(=%D) is less than 0\n",nnz);
		return LIS_ERR_ILL_ARG;
	}

	if( A->n>0 && (ptr==NULL || (nnz>0 && (index==NULL || value==NULL))) )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"external CSR storage pointer is NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	A->ptr          = ptr;
	A->index        = index;
	A->value        = value;
	A->is_copy      = LIS_FALSE;
	A->csr_external = LIS_TRUE;
	A->status       = -LIS_MATRIX_CSR;
	A->matrix_type  = LIS_MATRIX_CSR;
	A->nnz          = nnz;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_set_csr_values_external"
LIS_INT lis_matrix_set_csr_values_external(
	LIS_SCALAR *value,
	LIS_MATRIX A)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_check(A,LIS_MATRIX_CHECK_NULL);
	if( err ) return err;

	if( !A->csr_external )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"matrix does not use external CSR storage\n");
		return LIS_ERR_ILL_ARG;
	}

	if( A->matrix_type!=LIS_MATRIX_CSR ||
	    (A->status!=LIS_MATRIX_CSR && A->status!=-LIS_MATRIX_CSR) )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"matrix is not CSR\n");
		return LIS_ERR_ILL_ARG;
	}

	if( A->nnz>0 && value==NULL )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"external CSR value pointer is NULL\n");
		return LIS_ERR_ILL_ARG;
	}

	if( A->is_splited || A->is_scaled )
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,
			"external CSR values cannot be replaced while matrix has derived split/scale state\n");
		return LIS_ERR_ILL_ARG;
	}

	A->value = value;

	err = lis_matrix_mark_values_changed(A);
	if( err ) return err;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_setDLU_csr"
LIS_INT lis_matrix_setDLU_csr(LIS_INT nnzl, LIS_INT nnzu, LIS_SCALAR *diag, LIS_INT *lptr, LIS_INT *lindex, LIS_SCALAR *lvalue, LIS_INT *uptr, LIS_INT *uindex, LIS_SCALAR *uvalue, LIS_MATRIX A)
{
	LIS_INT	err;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;

#if 0
	err = lis_matrix_check(A,LIS_MATRIX_CHECK_SET);
	if( err ) return err;
#else
	if(lis_matrix_is_assembled(A))  return LIS_SUCCESS;
	else {
	  err = lis_matrix_check(A,LIS_MATRIX_CHECK_SET);
	  if( err ) return err;
	}
#endif

	A->L = (LIS_MATRIX_CORE)lis_calloc(sizeof(struct LIS_MATRIX_CORE_STRUCT), "lis_matrix_setDLU_csr::A->L");
	if( A->L==NULL )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_MATRIX_CORE_STRUCT));
		return LIS_OUT_OF_MEMORY;
	}
	A->U = (LIS_MATRIX_CORE)lis_calloc(sizeof(struct LIS_MATRIX_CORE_STRUCT), "lis_matrix_setDLU_csr::A->U");
	if( A->U==NULL )
	{
		LIS_SETERR_MEM(sizeof(struct LIS_MATRIX_CORE_STRUCT));
		lis_matrix_DLU_destroy(A);
		return LIS_OUT_OF_MEMORY;
	}
	err = lis_matrix_diag_create(A->n,0,A->comm,&D);
	if( err )
	{
		lis_matrix_DLU_destroy(A);
		return err;
	}

	lis_free(D->value);
	D->value       = diag;
	A->D           = D;
	A->L->nnz      = nnzl;
	A->L->ptr      = lptr;
	A->L->index    = lindex;
	A->L->value    = lvalue;
	A->U->nnz      = nnzu;
	A->U->ptr      = uptr;
	A->U->index    = uindex;
	A->U->value    = uvalue;
	A->is_copy     = LIS_FALSE;
	A->status      = -LIS_MATRIX_CSR;
	A->is_splited  = LIS_TRUE;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_malloc_csr"
LIS_INT lis_matrix_malloc_csr(LIS_INT n, LIS_INT nnz, LIS_INT **ptr, LIS_INT **index, LIS_SCALAR **value)
{
	LIS_DEBUG_FUNC_IN;

	*ptr   = NULL;
	*index = NULL;
	*value = NULL;

	*ptr = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_malloc_csr::ptr");
	if( *ptr==NULL )
	{
		LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
		goto allocation_failed;
	}
	*index = (LIS_INT *)lis_malloc(nnz*sizeof(LIS_INT),"lis_matrix_malloc_csr::index");
	if( *index==NULL )
	{
		LIS_SETERR_MEM(nnz*sizeof(LIS_INT));
		goto allocation_failed;
	}
	*value = (LIS_SCALAR *)lis_malloc(nnz*sizeof(LIS_SCALAR),"lis_matrix_malloc_csr::value");
	if( *value==NULL )
	{
		LIS_SETERR_MEM(nnz*sizeof(LIS_SCALAR));
		goto allocation_failed;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;

allocation_failed:
	lis_free2(3,*ptr,*index,*value);
	/* Never publish dangling output pointers after partial failure. */
	*ptr   = NULL;
	*index = NULL;
	*value = NULL;
	return LIS_OUT_OF_MEMORY;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_psd_set_value_csr"
LIS_INT lis_matrix_psd_set_value_csr(LIS_INT flag, LIS_INT i, LIS_INT j, LIS_SCALAR value, LIS_MATRIX A)
{
    LIS_INT n,gn,is,ie,k,k0,k1,j_global_test,j_global;
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

    n   = A->n;
	gn  = A->gn;
    is  = A->is;
    ie  = A->ie;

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


    k0 = A->ptr[i-is];
    k1 = A->ptr[i-is+1];

    for(k=k0;k<k1;k++)
    {
        j_global_test=A->index[k]+is;
        if ( j_global_test>=is && j_global_test<ie ) {
            j_global=j_global_test;
        } else {
            j_global=A->l2g_map[A->index[k]-n];
        }

        if (j_global==j) {
            if(flag==LIS_INS_VALUE)
            {
                A->value[k]=value;
            }
            else 
            {
                A->value[k]+=value;
            }
            break;
        }
    }

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_elements_copy_csr"
LIS_INT lis_matrix_elements_copy_csr(LIS_INT n, LIS_INT *ptr, LIS_INT *index, LIS_SCALAR *value, LIS_INT *o_ptr, LIS_INT *o_index, LIS_SCALAR *o_value)
{
	LIS_INT	i,j;

	LIS_DEBUG_FUNC_IN;

	#ifdef _OPENMP
	#pragma omp parallel private(i,j)
	#endif
	{
		#ifdef _OPENMP
		#pragma omp for
		#endif
		for(i=0;i<n+1;i++)
		{
			o_ptr[i] = ptr[i];
		}
		#ifdef _OPENMP
		#pragma omp for
		#endif
		for(i=0;i<n;i++)
		{
			for(j=ptr[i];j<ptr[i+1];j++)
			{
				o_value[j]   = value[j];
				o_index[j]   = index[j];
			}
		}
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_copy_csr"
LIS_INT lis_matrix_copy_csr(LIS_MATRIX Ain, LIS_MATRIX Aout)
{
	LIS_INT err;
	LIS_INT i,n,nnz,lnnz,unnz;
	LIS_INT *ptr,*index;
	LIS_INT *lptr,*lindex;
	LIS_INT *uptr,*uindex;
	LIS_SCALAR *value,*lvalue,*uvalue,*diag;

	LIS_DEBUG_FUNC_IN;


	n       = Ain->n;

	if( Ain->is_splited )
	{
		lnnz     = Ain->L->nnz;
		unnz     = Ain->U->nnz;
		lptr     = NULL;
		lindex   = NULL;
		uptr     = NULL;
		uindex   = NULL;
		diag     = NULL;

		err = lis_matrix_malloc_csr(n,lnnz,&lptr,&lindex,&lvalue);
		if( err )
		{
			return err;
		}
		err = lis_matrix_malloc_csr(n,unnz,&uptr,&uindex,&uvalue);
		if( err )
		{
			lis_free2(7,diag,uptr,lptr,uindex,lindex,uvalue,lvalue);
			return err;
		}
		diag = (LIS_SCALAR *)lis_malloc(n*sizeof(LIS_SCALAR),"lis_matrix_copy_csr::diag");
		if( diag==NULL )
		{
			lis_free2(7,diag,uptr,lptr,uindex,lindex,uvalue,lvalue);
			return err;
		}

		#ifdef _OPENMP
		#pragma omp parallel for private(i)
		#endif
		for(i=0;i<n;i++)
		{
			diag[i] = Ain->D->value[i];
		}
		lis_matrix_elements_copy_csr(n,Ain->L->ptr,Ain->L->index,Ain->L->value,lptr,lindex,lvalue);
		lis_matrix_elements_copy_csr(n,Ain->U->ptr,Ain->U->index,Ain->U->value,uptr,uindex,uvalue);

		err = lis_matrix_setDLU_csr(lnnz,unnz,diag,lptr,lindex,lvalue,uptr,uindex,uvalue,Aout);
		if( err )
		{
			lis_free2(7,diag,uptr,lptr,uindex,lindex,uvalue,lvalue);
			return err;
		}
	}
	if( !Ain->is_splited || (Ain->is_splited && Ain->is_save) )
	{
		ptr     = NULL;
		index   = NULL;
		value   = NULL;
		nnz     = Ain->nnz;
		err = lis_matrix_malloc_csr(n,nnz,&ptr,&index,&value);
		if( err )
		{
			return err;
		}

		lis_matrix_elements_copy_csr(n,Ain->ptr,Ain->index,Ain->value,ptr,index,value);

		err = lis_matrix_set_csr(nnz,ptr,index,value,Aout);
		if( err )
		{
			lis_free2(3,ptr,index,value);
			return err;
		}
	}
	if( Ain->matrix_type==LIS_MATRIX_CSC )
	{
		Aout->matrix_type = LIS_MATRIX_CSC;
		Aout->status = -LIS_MATRIX_CSC;
		err = lis_matrix_assemble(Aout);
	}
	else
	{
		err = lis_matrix_assemble(Aout);
	}
	if( err )
	{
		lis_matrix_storage_destroy(Aout);
		return err;
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_copyDLU_csr"
LIS_INT lis_matrix_copyDLU_csr(LIS_MATRIX Ain, LIS_MATRIX_DIAG *D, LIS_MATRIX *L, LIS_MATRIX *U)
{
	LIS_INT err;
	LIS_INT i,n,np,lnnz,unnz;
	LIS_INT *lptr,*lindex;
	LIS_INT *uptr,*uindex;
	LIS_SCALAR *lvalue,*uvalue,*diag;

	LIS_DEBUG_FUNC_IN;
	
	*D = NULL;
	*L = NULL;
	*U = NULL;

	err = lis_matrix_check(Ain,LIS_MATRIX_CHECK_ALL);
	if( err ) return err;

	n       = Ain->n;
	np      = Ain->np;

	err = lis_matrix_duplicate(Ain,L);
	if( err )
	{
		return err;
	}
	err = lis_matrix_duplicate(Ain,U);
	if( err )
	{
		lis_matrix_destroy(*L);
		return err;
	}
	err = lis_matrix_diag_duplicateM(Ain,D);
	if( err )
	{
		lis_matrix_destroy(*L);
		lis_matrix_destroy(*U);
		return err;
	}
	lis_free((*D)->value);

	if( Ain->is_splited )
	{
	}
	lnnz     = Ain->L->nnz;
	unnz     = Ain->U->nnz;
	lptr     = NULL;
	lindex   = NULL;
	uptr     = NULL;
	uindex   = NULL;
	diag     = NULL;

	err = lis_matrix_malloc_csr(n,lnnz,&lptr,&lindex,&lvalue);
	if( err )
	{
		return err;
	}
	err = lis_matrix_malloc_csr(n,unnz,&uptr,&uindex,&uvalue);
	if( err )
	{
		lis_free2(7,diag,uptr,lptr,uindex,lindex,uvalue,lvalue);
		return err;
	}
	diag = (LIS_SCALAR *)lis_malloc(np*sizeof(LIS_SCALAR),"lis_matrix_copyDLU_csr::diag");
	if( diag==NULL )
	{
		lis_free2(7,diag,uptr,lptr,uindex,lindex,uvalue,lvalue);
		return err;
	}

	#ifdef _OPENMP
	#pragma omp parallel for private(i)
	#endif
	for(i=0;i<n;i++)
	{
		diag[i] = Ain->D->value[i];
	}
	lis_matrix_elements_copy_csr(n,Ain->L->ptr,Ain->L->index,Ain->L->value,lptr,lindex,lvalue);
	lis_matrix_elements_copy_csr(n,Ain->U->ptr,Ain->U->index,Ain->U->value,uptr,uindex,uvalue);

	(*D)->value = diag;
	err = lis_matrix_set_csr(lnnz,lptr,lindex,lvalue,*L);
	if( err )
	{
		lis_free2(7,diag,uptr,lptr,uindex,lindex,uvalue,lvalue);
		return err;
	}
	err = lis_matrix_set_csr(unnz,uptr,uindex,uvalue,*U);
	if( err )
	{
		lis_free2(7,diag,uptr,lptr,uindex,lindex,uvalue,lvalue);
		return err;
	}

	err = lis_matrix_assemble(*L);
	if( err )
	{
		return err;
	}
	err = lis_matrix_assemble(*U);
	if( err )
	{
		return err;
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_get_diagonal_csr"
LIS_INT lis_matrix_get_diagonal_csr(LIS_MATRIX A, LIS_SCALAR d[])
{
	LIS_INT i,j;
	LIS_INT n;

	LIS_DEBUG_FUNC_IN;

	n    = A->n;
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			d[i] = A->D->value[i];
		}
	}
	else
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			d[i] = (LIS_SCALAR)0.0;
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( i==A->index[j] )
				{
					d[i] = A->value[j];
					break;
				}
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_shift_diagonal_csr"
LIS_INT lis_matrix_shift_diagonal_csr(LIS_MATRIX A, LIS_SCALAR sigma)
{
	LIS_INT i,j;
	LIS_INT n;

	LIS_DEBUG_FUNC_IN;

	n    = A->n;
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			A->D->value[i] -= sigma;
		}
	}
	else
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( i==A->index[j] )
				{
					A->value[j] -= sigma;
					break;
				}
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_scale_csr"
LIS_INT lis_matrix_scale_csr(LIS_MATRIX A, LIS_SCALAR d[])
{
	LIS_INT i,j;
	LIS_INT n;

	LIS_DEBUG_FUNC_IN;

	n    = A->n;
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			A->D->value[i] = 1.0;
			for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
			{
				A->L->value[j] *= d[i];
			}
			for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
			{
				A->U->value[j] *= d[i];
			}
		}
	}
	else
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				A->value[j] *= d[i];
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_scale_symm_csr"
LIS_INT lis_matrix_scale_symm_csr(LIS_MATRIX A, LIS_SCALAR d[])
{
	LIS_INT i,j;
	LIS_INT n;

	LIS_DEBUG_FUNC_IN;

	n    = A->n;
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			A->D->value[i] = 1.0;
			for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
			{
				A->L->value[j] = A->L->value[j]*d[i]*d[A->L->index[j]];
			}
			for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
			{
				A->U->value[j] = A->U->value[j]*d[i]*d[A->U->index[j]];
			}
		}
	}
	else
	{
		#ifdef _OPENMP
		#pragma omp parallel for private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				A->value[j] = A->value[j]*d[i]*d[A->index[j]];
			}
		}
	}
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_normf_csr"
LIS_INT lis_matrix_normf_csr(LIS_MATRIX A, LIS_SCALAR *nrm)
{
	LIS_INT i,j;
	LIS_INT n;
	LIS_SCALAR sum;

	LIS_DEBUG_FUNC_IN;

	n    = A->n;
	sum  = (LIS_SCALAR)0;
	if( A->is_splited )
	{
		#ifdef _OPENMP
		#pragma omp parallel for reduction(+:sum) private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			sum += A->D->value[i]*A->D->value[i];
			for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
			{
				sum += A->L->value[j]*A->L->value[j];
			}
			for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
			{
				sum += A->U->value[j]*A->U->value[j];
			}
		}
	}
	else
	{
		#ifdef _OPENMP
		#pragma omp parallel for reduction(+:sum) private(i,j)
		#endif
		for(i=0; i<n; i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				sum += A->value[j]*A->value[j];
			}
		}
	}
	*nrm = sqrt(sum);
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_transpose_csr"
LIS_INT lis_matrix_transpose_csr(LIS_MATRIX Ain, LIS_MATRIX Aout)
{
	LIS_INT err;

	LIS_DEBUG_FUNC_IN;

	err = lis_matrix_convert_csr2csc(Ain,Aout);
	if( err )
	{
		return err;
	}
	Aout->matrix_type = LIS_MATRIX_CSR;
	Aout->status      = LIS_MATRIX_CSR;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_split_csr"
LIS_INT lis_matrix_split_csr(LIS_MATRIX A)
{
	LIS_INT i,j,n;
	LIS_INT nnzl,nnzu;
	LIS_INT err;
	LIS_INT *lptr,*lindex,*uptr,*uindex;
	LIS_SCALAR *lvalue,*uvalue;
	LIS_MATRIX_DIAG	D;
	#ifdef _OPENMP
		LIS_INT kl,ku;
		LIS_INT *liw,*uiw;
	#endif

	LIS_DEBUG_FUNC_IN;

	n        = A->n;
	nnzl     = 0;
	nnzu     = 0;
	D        = NULL;
	lptr     = NULL;
	lindex   = NULL;
	lvalue   = NULL;
	uptr     = NULL;
	uindex   = NULL;
	uvalue   = NULL;

	#ifdef _OPENMP
		liw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split_csr::liw");
		if( liw==NULL )
		{
			LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
			return LIS_OUT_OF_MEMORY;
		}
		uiw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split_csr::uiw");
		if( uiw==NULL )
		{
			LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
			lis_free(liw);
			return LIS_OUT_OF_MEMORY;
		}
		#pragma omp parallel for private(i)
		for(i=0;i<n+1;i++)
		{
			liw[i] = 0;
			uiw[i] = 0;
		}
		#pragma omp parallel for private(i,j)
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					liw[i+1]++;
				}
				else if( A->index[j]>i )
				{
					uiw[i+1]++;
				}
			}
		}
		for(i=0;i<n;i++)
		{
			liw[i+1] += liw[i];
			uiw[i+1] += uiw[i];
		}
		nnzl = liw[n];
		nnzu = uiw[n];
	#else
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					nnzl++;
				}
				else if( A->index[j]>i )
				{
					nnzu++;
				}
			}
		}
	#endif

	err = lis_matrix_LU_create(A);
	if( err )
	{
		return err;
	}
	err = lis_matrix_malloc_csr(n,nnzl,&lptr,&lindex,&lvalue);
	if( err )
	{
		return err;
	}
	err = lis_matrix_malloc_csr(n,nnzu,&uptr,&uindex,&uvalue);
	if( err )
	{
		lis_free2(6,lptr,lindex,lvalue,uptr,uindex,uvalue);
		return err;
	}
	err = lis_matrix_diag_duplicateM(A,&D);
	if( err )
	{
		lis_free2(6,lptr,lindex,lvalue,uptr,uindex,uvalue);
		return err;
	}

	#ifdef _OPENMP
		#pragma omp parallel for private(i)
		for(i=0;i<n+1;i++)
		{
			lptr[i] = liw[i];
			uptr[i] = uiw[i];
		}
		#pragma omp parallel for private(i,j,kl,ku)
		for(i=0;i<n;i++)
		{
			kl = lptr[i];
			ku = uptr[i];
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					lindex[kl]   = A->index[j];
					lvalue[kl]   = A->value[j];
					kl++;
				}
				else if( A->index[j]>i )
				{
					uindex[ku]   = A->index[j];
					uvalue[ku]   = A->value[j];
					ku++;
				}
				else
				{
					D->value[i] = A->value[j];
				}
			}
		}
		lis_free2(2,liw,uiw);
	#else
		nnzl = 0;
		nnzu = 0;
		lptr[0] = 0;
		uptr[0] = 0;
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					lindex[nnzl]   = A->index[j];
					lvalue[nnzl]   = A->value[j];
					nnzl++;
				}
				else if( A->index[j]>i )
				{
					uindex[nnzu]   = A->index[j];
					uvalue[nnzu]   = A->value[j];
					nnzu++;
				}
				else
				{
					D->value[i] = A->value[j];
				}
			}
			lptr[i+1] = nnzl;
			uptr[i+1] = nnzu;
		}
	#endif
	A->L->nnz     = nnzl;
	A->L->ptr     = lptr;
	A->L->index   = lindex;
	A->L->value   = lvalue;
	A->U->nnz     = nnzu;
	A->U->ptr     = uptr;
	A->U->index   = uindex;
	A->U->value   = uvalue;
	A->D          = D;
	A->is_splited = LIS_TRUE;
	
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_matrix_split_create_csr"
LIS_INT lis_matrix_split_create_csr(LIS_MATRIX A)
{
	LIS_INT i,j,n;
	LIS_INT nnzl,nnzu;
	LIS_INT err;
	LIS_INT *lptr,*lindex,*uptr,*uindex;
	LIS_SCALAR *lvalue,*uvalue;
	LIS_MATRIX_DIAG	D;
	#ifdef _OPENMP
		LIS_INT kl,ku;
		LIS_INT *liw,*uiw;
	#endif

	LIS_DEBUG_FUNC_IN;

	n        = A->n;
	nnzl     = 0;
	nnzu     = 0;
	D        = NULL;
	lptr     = NULL;
	lindex   = NULL;
	lvalue   = NULL;
	uptr     = NULL;
	uindex   = NULL;
	uvalue   = NULL;

	#ifdef _OPENMP
		liw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split_create_csr::liw");
		if( liw==NULL )
		{
			LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
			return LIS_OUT_OF_MEMORY;
		}
		uiw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split_create_csr::uiw");
		if( uiw==NULL )
		{
			LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
			lis_free(liw);
			return LIS_OUT_OF_MEMORY;
		}
		#pragma omp parallel for private(i)
		for(i=0;i<n+1;i++)
		{
			liw[i] = 0;
			uiw[i] = 0;
		}
		#pragma omp parallel for private(i,j)
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					liw[i+1]++;
				}
				else if( A->index[j]>i )
				{
					uiw[i+1]++;
				}
			}
		}
		for(i=0;i<n;i++)
		{
			liw[i+1] += liw[i];
			uiw[i+1] += uiw[i];
		}
		nnzl = liw[n];
		nnzu = uiw[n];
	#else
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					nnzl++;
				}
				else if( A->index[j]>i )
				{
					nnzu++;
				}
			}
		}
	#endif

	err = lis_matrix_LU_create(A);
	if( err )
	{
		return err;
	}
	err = lis_matrix_malloc_csr(n,nnzl,&lptr,&lindex,&lvalue);
	if( err )
	{
		return err;
	}
	err = lis_matrix_malloc_csr(n,nnzu,&uptr,&uindex,&uvalue);
	if( err )
	{
		lis_free2(6,lptr,lindex,lvalue,uptr,uindex,uvalue);
		return err;
	}
	err = lis_matrix_diag_duplicateM(A,&D);
	if( err )
	{
		lis_free2(6,lptr,lindex,lvalue,uptr,uindex,uvalue);
		return err;
	}

	#ifdef _OPENMP
		#pragma omp parallel for private(i)
		for(i=0;i<n+1;i++)
		{
			lptr[i] = liw[i];
			uptr[i] = uiw[i];
		}
		#pragma omp parallel for private(i,j,kl,ku)
		for(i=0;i<n;i++)
		{
			kl = lptr[i];
			ku = uptr[i];
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					lindex[kl]   = A->index[j];
					kl++;
				}
				else if( A->index[j]>i )
				{
					uindex[ku]   = A->index[j];
					ku++;
				}
			}
		}
		lis_free2(2,liw,uiw);
	#else
		nnzl = 0;
		nnzu = 0;
		lptr[0] = 0;
		uptr[0] = 0;
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					lindex[nnzl]   = A->index[j];
					nnzl++;
				}
				else if( A->index[j]>i )
				{
					uindex[nnzu]   = A->index[j];
					nnzu++;
				}
			}
			lptr[i+1] = nnzl;
			uptr[i+1] = nnzu;
		}
	#endif
	A->L->nnz     = nnzl;
	A->L->ptr     = lptr;
	A->L->index   = lindex;
	A->L->value   = lvalue;
	A->U->nnz     = nnzu;
	A->U->ptr     = uptr;
	A->U->index   = uindex;
	A->U->value   = uvalue;
	A->D          = D;
	A->is_splited = LIS_TRUE;
	
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_matrix_split_update_csr"
LIS_INT lis_matrix_split_update_csr(LIS_MATRIX A)
{
	LIS_INT i,j,n;
	LIS_INT nnzl,nnzu;
	LIS_INT err;
/*    LIS_INT *lptr,*uptr;*/
	#ifdef _OPENMP
		LIS_INT kl,ku;
		LIS_INT *liw,*uiw;
	#endif

	LIS_DEBUG_FUNC_IN;

	n        = A->n;
	nnzl     = 0;
	nnzu     = 0;
/*    lptr     = NULL;*/
/*    uptr     = NULL;*/

    #ifdef _OPENMP
        liw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split_update_csr::liw");
        if( liw==NULL )
        {
            LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
            return LIS_OUT_OF_MEMORY;
        }
        uiw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split_update_csr::uiw");
        if( uiw==NULL )
        {
            LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
            lis_free(liw);
            return LIS_OUT_OF_MEMORY;
        }
        #pragma omp parallel for private(i)
        for(i=0;i<n+1;i++)
        {
            liw[i] = 0;
            uiw[i] = 0;
        }
        #pragma omp parallel for private(i,j)
        for(i=0;i<n;i++)
        {
            for(j=A->ptr[i];j<A->ptr[i+1];j++)
            {
                if( A->index[j]<i )
                {
                    liw[i+1]++;
                }
                else if( A->index[j]>i )
                {
                    uiw[i+1]++;
                }
            }
        }
        for(i=0;i<n;i++)
        {
            liw[i+1] += liw[i];
            uiw[i+1] += uiw[i];
        }
    #endif

	#ifdef _OPENMP
        /*NEH I have made the changes here that I think will be necessary, */
        /*NEH but as we don't use threads, this hasn't actually been checked at all . . . */
/*	  #pragma omp parallel for private(i)*/
/*        for(i=0;i<n+1;i++)*/
/*        {*/
/*            lptr[i] = liw[i];*/
/*            uptr[i] = uiw[i];*/
/*        }*/
		#pragma omp parallel for private(i,j,kl,ku)
		for(i=0;i<n;i++)
		{
/*            kl = lptr[i];*/
/*            ku = uptr[i];*/
			kl = A->L->ptr[i];
			ku = A->U->ptr[i];
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					A->L->value[kl]   = A->value[j];
					kl++;
				}
				else if( A->index[j]>i )
				{
					A->U->value[ku]   = A->value[j];
					ku++;
				}
				else
				{
					A->D->value[i] = A->value[j];
				}
			}
		}
		lis_free2(2,liw,uiw);
	#else
		nnzl = 0;
		nnzu = 0;
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<i )
				{
					A->L->value[nnzl]   = A->value[j];
					nnzl++;
				}
				else if( A->index[j]>i )
				{
					A->U->value[nnzu]   = A->value[j];
					nnzu++;
				}
				else
				{
					A->D->value[i] = A->value[j];
				}
			}
		}
	#endif
	
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_merge_csr"
LIS_INT lis_matrix_merge_csr(LIS_MATRIX A)
{
	LIS_INT i,j,n;
	LIS_INT nnz;
	LIS_INT err;
	LIS_INT *ptr,*index;
	LIS_SCALAR *value;

	LIS_DEBUG_FUNC_IN;


	n       = A->n;
	nnz     = 0;
	ptr     = NULL;
	index   = NULL;
	value   = NULL;
	nnz     = A->L->nnz + A->U->nnz + n;

	err = lis_matrix_malloc_csr(n,nnz,&ptr,&index,&value);
	if( err )
	{
		return err;
	}

	nnz    = 0;
	ptr[0] = 0;
	for(i=0;i<n;i++)
	{
		for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
		{
			index[nnz]   = A->L->index[j];
			value[nnz]   = A->L->value[j];
			nnz++;
		}
		index[nnz]   = i;
		value[nnz]   = A->D->value[i];
		nnz++;
		for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
		{
			index[nnz]   = A->U->index[j];
			value[nnz]   = A->U->value[j];
			nnz++;
		}
		ptr[i+1] = nnz;
	}

	A->nnz        = nnz;
	A->ptr        = ptr;
	A->value      = value;
	A->index      = index;

	/* merge_csr creates new LIS-owned CSR storage. */
	A->csr_external = LIS_FALSE;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_split2_csr"
LIS_INT lis_matrix_split2_csr(LIS_MATRIX A)
{
	LIS_INT i,j,n;
	LIS_INT nnzl,nnzu;
	LIS_INT err;
	LIS_INT *lptr,*lindex,*uptr,*uindex;
	LIS_SCALAR *lvalue,*uvalue;
	#ifdef _OPENMP
		LIS_INT kl,ku;
		LIS_INT *liw,*uiw;
	#endif

	LIS_DEBUG_FUNC_IN;

	n        = A->n;
	nnzl     = 0;
	nnzu     = 0;
	lptr     = NULL;
	lindex   = NULL;
	lvalue   = NULL;
	uptr     = NULL;
	uindex   = NULL;
	uvalue   = NULL;

	#ifdef _OPENMP
		liw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split2_csr::liw");
		if( liw==NULL )
		{
			LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
			return LIS_OUT_OF_MEMORY;
		}
		uiw = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_matrix_split2_csr::uiw");
		if( uiw==NULL )
		{
			LIS_SETERR_MEM((n+1)*sizeof(LIS_INT));
			lis_free(liw);
			return LIS_OUT_OF_MEMORY;
		}
		#pragma omp parallel for private(i)
		for(i=0;i<n+1;i++)
		{
			liw[i] = 0;
			uiw[i] = 0;
		}
		#pragma omp parallel for private(i,j)
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<n )
				{
					liw[i+1]++;
				}
				else
				{
					uiw[i+1]++;
				}
			}
		}
		for(i=0;i<n;i++)
		{
			liw[i+1] += liw[i];
			uiw[i+1] += uiw[i];
		}
		nnzl = liw[n];
		nnzu = uiw[n];
	#else
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<n )
				{
					nnzl++;
				}
				else
				{
					nnzu++;
				}
			}
		}
	#endif

	err = lis_matrix_LU_create(A);
	if( err )
	{
		return err;
	}
	err = lis_matrix_malloc_csr(n,nnzl,&lptr,&lindex,&lvalue);
	if( err )
	{
		return err;
	}
	err = lis_matrix_malloc_csr(n,nnzu,&uptr,&uindex,&uvalue);
	if( err )
	{
		lis_free2(6,lptr,lindex,lvalue,uptr,uindex,uvalue);
		return err;
	}

	#ifdef _OPENMP
		#pragma omp parallel for private(i)
		for(i=0;i<n+1;i++)
		{
			lptr[i] = liw[i];
			uptr[i] = uiw[i];
		}
		#pragma omp parallel for private(i,j,kl,ku)
		for(i=0;i<n;i++)
		{
			kl = lptr[i];
			ku = uptr[i];
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<n )
				{
					lindex[kl]   = A->index[j];
					lvalue[kl]   = A->value[j];
					kl++;
				}
				else
				{
					uindex[ku]   = A->index[j];
					uvalue[ku]   = A->value[j];
					ku++;
				}
			}
		}
		lis_free2(2,liw,uiw);
	#else
		nnzl = 0;
		nnzu = 0;
		lptr[0] = 0;
		uptr[0] = 0;
		for(i=0;i<n;i++)
		{
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				if( A->index[j]<n )
				{
					lindex[nnzl]   = A->index[j];
					lvalue[nnzl]   = A->value[j];
					nnzl++;
				}
				else
				{
					uindex[nnzu]   = A->index[j];
					uvalue[nnzu]   = A->value[j];
					nnzu++;
				}
			}
			lptr[i+1] = nnzl;
			uptr[i+1] = nnzu;
		}
	#endif
	A->L->nnz     = nnzl;
	A->L->ptr     = lptr;
	A->L->index   = lindex;
	A->L->value   = lvalue;
	A->U->nnz     = nnzu;
	A->U->ptr     = uptr;
	A->U->index   = uindex;
	A->U->value   = uvalue;
	A->is_splited = LIS_TRUE;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_sort_csr"
LIS_INT lis_matrix_sort_csr(LIS_MATRIX A)
{
	LIS_INT i,n;

	LIS_DEBUG_FUNC_IN;

	if( !A->is_sorted )
	{
		n = A->n;
		if( A->is_splited )
		{
			#ifdef _OPENMP
			#pragma omp parallel for private(i)
			#endif
			for(i=0;i<n;i++)
			{
				lis_sort_id(A->L->ptr[i],A->L->ptr[i+1]-1,A->L->index,A->L->value);
				lis_sort_id(A->U->ptr[i],A->U->ptr[i+1]-1,A->U->index,A->U->value);
			}
		}
		else
		{
			#ifdef _OPENMP
			#pragma omp parallel for private(i)
			#endif
			for(i=0;i<n;i++)
			{
				lis_sort_id(A->ptr[i],A->ptr[i+1]-1,A->index,A->value);
			}
		}
		A->is_sorted = LIS_TRUE;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_solve_csr"
LIS_INT lis_matrix_solve_csr(LIS_MATRIX A, LIS_VECTOR B, LIS_VECTOR X, LIS_INT flag)
{
	LIS_INT i,j,n,jj;
	LIS_SCALAR t;
	LIS_SCALAR *b,*x;
	#ifdef _OPENMP
		LIS_INT is,ie,my_rank,nprocs;
	#endif
	#ifdef USE_QUAD_PRECISION
		LIS_QUAD w1,w2;
		LIS_SCALAR *xl;
	#endif
	LIS_QUAD_DECLAR;

	LIS_DEBUG_FUNC_IN;

	n  = A->n;
	b  = B->value;
	x  = X->value;
	#ifdef USE_QUAD_PRECISION
		xl = X->value_lo;
	#endif

	switch(flag)
	{
	case LIS_MATRIX_LOWER:
		for(i=0;i<n;i++)
		{
			t = b[i];
			for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
			{
				t -= A->L->value[j] * x[A->L->index[j]];
			}
			x[i]   = t * A->WD->value[i];
		}
		break;
	case LIS_MATRIX_UPPER:
		for(i=n-1;i>=0;i--)
		{
			t = b[i];
			for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
			{
				if( A->U->index[j]>=n ) continue;
				t -= A->U->value[j] * x[A->U->index[j]];
			}
			x[i]   = t * A->WD->value[i];
		}
		break;
	case LIS_MATRIX_SSOR:
	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			#ifdef _OPENMP
				nprocs = lis_omp_blocks(n,omp_get_max_threads());
				#pragma omp parallel for schedule(static) private(i,j,jj,t,is,ie,my_rank)
				for(my_rank=0;my_rank<nprocs;my_rank++)
				{
					LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);

					for(i=is;i<ie;i++)
					{
						t = b[i];
						for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
						{
							jj = A->L->index[j];
							if( jj<is ) continue;
							t -= A->L->value[j] * x[jj];
						}
						x[i]   = t * A->WD->value[i];
					}
					for(i=ie-1;i>=is;i--)
					{
						t = 0.0;
						for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
						{
							jj = A->U->index[j];
							if( jj<is || jj>=ie ) continue; 
							t += A->U->value[j] * x[jj];
						}
						x[i]  -= t * A->WD->value[i];
					}
				}
			#else
				for(i=0;i<n;i++)
				{
					t = b[i];
					for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
					{

						t -= A->L->value[j] * x[A->L->index[j]];
					}
					x[i]   = t * A->WD->value[i];
				}
				for(i=n-1;i>=0;i--)
				{
					t = 0.0;
					for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
					{
						if( A->U->index[j]>=n ) continue; 
						t += A->U->value[j] * x[A->U->index[j]];
					}
					x[i]  -= t * A->WD->value[i];
				}
			#endif
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			#ifdef _OPENMP
				nprocs = lis_omp_blocks(n,omp_get_max_threads());
				#ifndef USE_SSE2
					#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,w1,my_rank,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
				#else
					#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,w1,my_rank,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
				#endif
				for(my_rank=0;my_rank<nprocs;my_rank++)
				{
					LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);
					for(i=is;i<ie;i++)
					{
						w1.hi = B->value[i];
						w1.lo = B->value_lo[i];
						/* t = b[i]; */
						for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
						{
							jj = A->L->index[j];
							if( jj<is || jj>=ie ) continue;
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],-A->L->value[j]);
							#else
								LIS_QUAD_FMAD_SSE2(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],-A->L->value[j]);
							#endif
							/* t -= A->L->value[j] * x[A->L->index[j]]; */
						}
						#ifndef USE_SSE2
							LIS_QUAD_MULD(x[i],xl[i],w1.hi,w1.lo,A->WD->value[i]);
						#else
							LIS_QUAD_MULD_SSE2(x[i],xl[i],w1.hi,w1.lo,A->WD->value[i]);
						#endif
						/* x[i]   = t * A->WD->value[i]; */
					}
					for(i=ie-1;i>=is;i--)
					{
						w1.hi = 0.0;
						w1.lo = 0.0;
						/* t = 0.0; */
						for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
						{
							jj = A->U->index[j];
							if( jj<is || jj>=ie ) continue;
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],A->U->value[j]);
							#else
								LIS_QUAD_FMAD_SSE2(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],A->U->value[j]);
							#endif
							/* t += A->U->value[j] * x[A->U->index[j]]; */
						}
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[i],xl[i],x[i],xl[i],w1.hi,w1.lo,-A->WD->value[i]);
						#else
							LIS_QUAD_FMAD_SSE2(x[i],xl[i],x[i],xl[i],w1.hi,w1.lo,-A->WD->value[i]);
						#endif
						/* x[i]  -= t * A->WD->value[i]; */
					}
				}
			#else
				for(i=0;i<n;i++)
				{
					w1.hi = B->value[i];
					w1.lo = B->value_lo[i];
					/* t = b[i]; */
					for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
					{
						jj = A->L->index[j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],-A->L->value[j]);
						#else
							LIS_QUAD_FMAD_SSE2(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],-A->L->value[j]);
						#endif
						/* t -= A->L->value[j] * x[A->L->index[j]]; */
					}
					#ifndef USE_SSE2
						LIS_QUAD_MULD(x[i],xl[i],w1.hi,w1.lo,A->WD->value[i]);
					#else
						LIS_QUAD_MULD_SSE2(x[i],xl[i],w1.hi,w1.lo,A->WD->value[i]);
					#endif
					/* x[i]   = t * A->WD->value[i]; */
				}
				for(i=n-1;i>=0;i--)
				{
					w1.hi = 0.0;
					w1.lo = 0.0;
					/* t = 0.0; */
					for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
					{
						jj = A->U->index[j];
						if( jj>=n ) continue; 
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],A->U->value[j]);
						#else
							LIS_QUAD_FMAD_SSE2(w1.hi,w1.lo,w1.hi,w1.lo,x[jj],xl[jj],A->U->value[j]);
						#endif
						/* t += A->U->value[j] * x[A->U->index[j]]; */
					}
					#ifndef USE_SSE2
						LIS_QUAD_FMAD(x[i],xl[i],x[i],xl[i],w1.hi,w1.lo,-A->WD->value[i]);
					#else
						LIS_QUAD_FMAD_SSE2(x[i],xl[i],x[i],xl[i],w1.hi,w1.lo,-A->WD->value[i]);
					#endif
					/* x[i]  -= t * A->WD->value[i]; */
				}
			#endif
		}
	#endif
		break;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_solveh_csr"
LIS_INT lis_matrix_solveh_csr(LIS_MATRIX A, LIS_VECTOR B, LIS_VECTOR X, LIS_INT flag)
{
	LIS_INT i,j,jj,n;
	LIS_SCALAR t;
	LIS_SCALAR *x;
	#ifdef _OPENMP
		LIS_INT is,ie,my_rank,nprocs;
	#endif
	#ifdef USE_QUAD_PRECISION
		LIS_QUAD w1,w2;
		LIS_SCALAR *xl;
	#endif
	LIS_QUAD_DECLAR;

	LIS_DEBUG_FUNC_IN;

	n  = A->n;
	x  = X->value;
	#ifdef USE_QUAD_PRECISION
		xl = X->value_lo;
	#endif

	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			lis_vector_copy(B,X);
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			lis_vector_copyex_mm(B,X);
		}
	#endif
	switch(flag)
	{
	case LIS_MATRIX_LOWER:
		for(i=0;i<n;i++)
		{
			x[i]   = x[i] * conj(A->WD->value[i]);
			for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
			{
				x[A->U->index[j]] -= conj(A->U->value[j]) * x[i];
			}
		}
		break;
	case LIS_MATRIX_UPPER:
		for(i=n-1;i>=0;i--)
		{
			x[i]   = x[i] * conj(A->WD->value[i]);
			for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
			{
				x[A->L->index[j]] -= conj(A->L->value[j]) * x[i];
			}
		}
		break;
	case LIS_MATRIX_SSOR:
	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			#ifdef _OPENMP
				nprocs = lis_omp_blocks(n,omp_get_max_threads());
				#pragma omp parallel for schedule(static) private(i,j,jj,t,is,ie,my_rank)
				for(my_rank=0;my_rank<nprocs;my_rank++)
				{
					LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);
					for(i=is;i<ie;i++)
					{
						t   = x[i] * conj(A->WD->value[i]);
						for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
						{
							jj = A->U->index[j];
							if( jj<is || jj>=ie ) continue;
							x[jj] -= conj(A->U->value[j]) * t;
						}
					}
					for(i=ie-1;i>=is;i--)
					{
						t    = x[i] * A->WD->value[i];
						x[i] = t;
						for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
						{
							jj = A->L->index[j];
							if( jj<is ) continue;
							x[jj] -= conj(A->L->value[j]) * t;
						}
					}
				}
			#else
				for(i=0;i<n;i++)
				{
					t   = x[i] * conj(A->WD->value[i]);
					for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
					{
						x[A->U->index[j]] -= conj(A->U->value[j]) * t;
					}
				}
				for(i=n-1;i>=0;i--)
				{
					t    = x[i] * conj(A->WD->value[i]);
					x[i] = t;
					for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
					{
						x[A->L->index[j]] -= conj(A->L->value[j]) * t;
					}
				}
			#endif
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			#ifdef _OPENMP
				nprocs = lis_omp_blocks(n,omp_get_max_threads());
				#ifndef USE_SSE2
					#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,w1,my_rank,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
				#else
					#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,w1,my_rank,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
				#endif
				for(my_rank=0;my_rank<nprocs;my_rank++)
				{
					LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);
					for(i=is;i<ie;i++)
					{
						#ifndef USE_SSE2
							LIS_QUAD_MULD(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
						#else
							LIS_QUAD_MULD_SSE2(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
						#endif
						/* t   = x[i] * A->WD->value[i]; */
						for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
						{
							jj = A->U->index[j];
							if( jj<is || jj>=ie ) continue;
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->U->value[j]));
							#else
								LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->U->value[j]));
							#endif
							/* x[A->U->index[j]] -= A->U->value[j] * t; */
						}
					}
					for(i=ie-1;i>=is;i--)
					{
						#ifndef USE_SSE2
							LIS_QUAD_MULD(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
						#else
							LIS_QUAD_MULD_SSE2(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
						#endif
						x[i]  = w1.hi;
						xl[i] = w1.lo;
						/* t    = x[i] * conj(A->WD->value[i]); */
						/* x[i] = t; */
						for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
						{
							jj = A->L->index[j];
							if( jj<is || jj>=ie ) continue;
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->L->value[j]));
							#else
								LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->L->value[j]));
							#endif
							/* x[A->L->index[j]] -= conj(A->L->value[j]) * t; */
						}
					}
				}
			#else
				for(i=0;i<n;i++)
				{
					#ifndef USE_SSE2
						LIS_QUAD_MULD(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
					#else
						LIS_QUAD_MULD_SSE2(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
					#endif
					/* t   = x[i] * A->WD->value[i]; */
					for(j=A->U->ptr[i];j<A->U->ptr[i+1];j++)
					{
						jj = A->U->index[j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->U->value[j]));
						#else
							LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->U->value[j]));
						#endif
						/* x[A->U->index[j]] -= conj(A->U->value[j]) * t; */
					}
				}
				for(i=n-1;i>=0;i--)
				{
					#ifndef USE_SSE2
						LIS_QUAD_MULD(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
					#else
						LIS_QUAD_MULD_SSE2(w1.hi,w1.lo,x[i],xl[i],conj(A->WD->value[i]));
					#endif
					x[i]  = w1.hi;
					xl[i] = w1.lo;
					/* t    = x[i] * conj(A->WD->value[i]); */
					/* x[i] = t; */
					for(j=A->L->ptr[i];j<A->L->ptr[i+1];j++)
					{
						jj = A->L->index[j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->L->value[j]));
						#else
							LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],w1.hi,w1.lo,-conj(A->L->value[j]));
						#endif
						/* x[A->L->index[j]] -= conj(A->L->value[j]) * t; */
					}
				}
			#endif
		}
	#endif
		break;
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

LIS_INT lis_matrix_ordering_mc21(LIS_MATRIX A, LIS_INT *iperm)
{
	LIS_INT n,numnz,jord,i,j,k,ii,kk,in1,in2,j1;
	LIS_INT *pr,*cv,*arp,*out;

	n = A->n;
	/*
	iperm = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_matrix_ordering_mc21:iperm");
	if( iperm==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	*/
	pr = (LIS_INT *)lis_malloc(4*n*sizeof(LIS_INT),"lis_matrix_ordering_mc21:pr");
	if( pr==NULL )
	{
		LIS_SETERR_MEM(4*n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	cv  = pr + n;
	arp = pr + 2*n;
	out = pr + 3*n;

	for(i=0;i<n;i++)
	{
		arp[i]   = A->ptr[i+1] - A->ptr[i] - 1;
		cv[i]    = -1;
		iperm[i] = -1;
	}
	numnz = 0;

	for(jord=0;jord<n;)
	{
		j = jord;
		pr[j] = -1;
		for(k=0;k<=jord;k++)
		{
			in1 = arp[j];
			if( in1>=0 )
			{
				in2 = A->ptr[j+1] - 1;
				in1 = in2 - in1;
				for(ii=in1;ii<=in2;ii++)
				{
					i = A->index[ii];
					if( iperm[i]==-1 ) goto mc21_80;
				}
				arp[j] = -1;
			}
			out[j] = A->ptr[j+1] - A->ptr[j] - 1;
			for(kk=0;kk<jord;kk++)
			{
				in1 = out[j];
				if( in1>=0 )
				{
					in2 = A->ptr[j+1] - 1;
					in1 = in2 - in1;
					for(ii=in1;ii<=in2;ii++)
					{
						i = A->index[ii];
						if( cv[i]!=jord ) break;
					}
					if( cv[i]!=jord )
					{
						j1 = j;
						j = iperm[i];
						cv[i] = jord;
						pr[j] = j1;
						out[j1] = in2 - ii - 1;
						break;
					}
				}
				j = pr[j];
				if( j==-1 ) goto mc21_100;
			}
		}
mc21_80:
		iperm[i] = j;
		arp[j] = in2 - ii - 1;
		numnz = numnz + 1;
		for(k=0;k<jord;k++)
		{
			j = pr[j];
			if( j==-1 ) break;
			ii = A->ptr[j+1] - out[j] - 2;
			i = A->index[ii];
			iperm[i] = j;
		}
mc21_100:
	jord++;
	}

	if( numnz!=n )
	{
		for(i=0;i<n;i++)
		{
			arp[i] = 0;
		}
		k = 0;
		for(i=0;i<n;i++)
		{
			if( iperm[i]!=0 )
			{
				arp[j] = 1;
			}
			else
			{
				k = k + 1;
				out[k] = 1;
			}
		}
		k = 0;
		for(i=0;i<n;i++)
		{
			if( arp[i]!=0 ) continue;
			k = k + 1;
			iperm[out[k]] = i;
		}
	}
	lis_free(pr);
	return LIS_SUCCESS;
}

/* Streaming CSR union. Matrix and solver ownership remain separate. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int lis_union_valid_csr(LIS_MATRIX a)
{
    LIS_INT i,k;
    if(lis_matrix_check(a,LIS_MATRIX_CHECK_NULL)||
       a->status!=LIS_MATRIX_CSR||a->matrix_type!=LIS_MATRIX_CSR||
       a->precision!=LIS_PRECISION_DEFAULT||
       a->n<=0||a->n>=INT_MAX||a->n!=a->gn||a->is!=0||a->nprocs!=1||
       a->is_scaled||a->is_splited||a->L||a->U||a->D||a->WD||
       a->nnz<=0||!a->ptr||!a->index||!a->value||
       (size_t)a->n>=SIZE_MAX/sizeof(*a->ptr)||
       (size_t)a->nnz>SIZE_MAX/sizeof(*a->value)||
       a->ptr[0]!=0||a->ptr[a->n]!=a->nnz)return 0;
    for(i=0;i<a->n;i++) {
        if(a->ptr[i]<0||a->ptr[i]>a->ptr[i+1]||a->ptr[i+1]>a->nnz)return 0;
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
            if(a->index[k]<0||a->index[k]>=a->n||
               (k>a->ptr[i]&&a->index[k-1]>=a->index[k])||
               !isfinite((double)a->value[k]))return 0;
    }
    return 1;
}
/* Reject overlapping CSR buffers, including partially aliased external
 * input. Integer address differences avoid end-pointer overflow. */
static int lis_union_storage_overlaps(LIS_MATRIX a,LIS_MATRIX b)
{
    const void *ap[3]={a->ptr,a->index,a->value};
    const void *bp[3]={b->ptr,b->index,b->value};
    size_t al[3]={((size_t)a->n+1)*sizeof(*a->ptr),
                  (size_t)a->nnz*sizeof(*a->index),
                  (size_t)a->nnz*sizeof(*a->value)};
    size_t bl[3]={((size_t)b->n+1)*sizeof(*b->ptr),
                  (size_t)b->nnz*sizeof(*b->index),
                  (size_t)b->nnz*sizeof(*b->value)};
    int i,j;
    for(i=0;i<3;i++)for(j=0;j<3;j++) {
        uintptr_t x=(uintptr_t)ap[i],y=(uintptr_t)bp[j];
        if(x<=y ? y-x<al[i] : x-y<bl[j])return 1;
    }
    return 0;
}
static LIS_INT lis_union_merge_csr(LIS_MATRIX old,LIS_MATRIX a,LIS_INT limit,
                                  LIS_INT *ptr,LIS_INT *index,LIS_SCALAR *value)
{
    LIS_INT i,j,e,k,r,x,y,c,nz=0,n=a->n;
    if(ptr)ptr[0]=0;
    for(i=0;i<n;i++) {
        j=old?old->ptr[i]:0;e=old?old->ptr[i+1]:0;
        k=a->ptr[i];r=a->ptr[i+1];
        while(j<e||k<r) {
            x=j<e?old->index[j]:n;y=k<r?a->index[k]:n;c=x<y?x:y;
            if(nz==limit)return -1;
            if(index){index[nz]=c;value[nz]=y==c?a->value[k]:0.0;}
            nz++;if(x==c)j++;if(y==c)k++;
        }
        if(ptr)ptr[i+1]=nz;
    }
    return nz;
}
#endif
#undef __FUNC__
#define __FUNC__ "lis_matrix_csr_union_step"
LIS_INT lis_matrix_csr_union_step(LIS_MATRIX old,LIS_MATRIX current,LIS_INT limit,
                                  LIS_MATRIX *replacement,LIS_INT *added)
{
    if(!replacement||!added) {
        LIS_SETERR(LIS_ERR_ILL_ARG,"CSR union requires both output arguments");
        return LIS_ERR_ILL_ARG;
    }
    *replacement=NULL;*added=0;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)old;(void)current;(void)limit;return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX next=NULL;
    LIS_INT nz,err,i,j,k;
    LIS_INT *ptr=NULL,*index=NULL;LIS_SCALAR *value=NULL;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return LIS_ERR_NOT_IMPLEMENTED;
    if(limit<=0||!lis_union_valid_csr(current)||old==current||
       (old&&(!lis_union_valid_csr(old)||old->n!=current->n||old->csr_external||
             !old->is_destroy||old->is_fallocated||
             lis_union_storage_overlaps(old,current)))) {
        LIS_SETERR(LIS_ERR_ILL_ARG,"CSR union requires compatible, disjoint, unscaled assembled CSR and an owned retained matrix");
        return LIS_ERR_ILL_ARG;
    }
    nz=lis_union_merge_csr(old,current,limit,NULL,NULL,NULL);
    if(nz<0) {
        LIS_SETERR(LIS_OUT_OF_MEMORY,"CSR union exceeds the entry limit");
        return LIS_OUT_OF_MEMORY;
    }
    if(old&&nz==old->nnz) {
        /* Subset proven by the merge count; mutate only after validation.
         * Never wrap a generation counter and make stale factors look new. */
        if(old->value_generation==(LIS_UNSIGNED_INT)-1) {
            LIS_SETERR(LIS_ERR_ILL_ARG,"CSR union value generation exhausted");
            return LIS_ERR_ILL_ARG;
        }
        err=lis_matrix_mark_values_changed(old);if(err)return err;
        for(i=0;i<old->n;i++) {
            k=current->ptr[i];
            for(j=old->ptr[i];j<old->ptr[i+1];j++) {
                if(k<current->ptr[i+1]&&current->index[k]==old->index[j])
                    old->value[j]=current->value[k++];
                else old->value[j]=0.0;
            }
        }
        return LIS_SUCCESS;
    }
    if((size_t)current->n>=SIZE_MAX/sizeof(*ptr)||(size_t)nz>SIZE_MAX/sizeof(*value))return LIS_OUT_OF_MEMORY;
    err=lis_matrix_create(LIS_COMM_WORLD,&next);if(err)goto done;
    err=lis_matrix_set_size(next,0,current->n);if(err)goto done;
    err=lis_matrix_malloc_csr(current->n,nz,&ptr,&index,&value);if(err)goto done;
    if(lis_union_merge_csr(old,current,nz,ptr,index,value)!=nz){err=LIS_ERR_ILL_ARG;goto done;}
    err=lis_matrix_set_csr(nz,ptr,index,value,next);if(err)goto done;
    ptr=NULL;index=NULL;value=NULL;
    err=lis_matrix_assemble(next);if(err)goto done;
    next->is_sorted=LIS_TRUE;
    *added=nz-(old?old->nnz:0);*replacement=next;next=NULL;
done:
    if(next)lis_matrix_destroy(next);
    if(ptr)lis_free(ptr);if(index)lis_free(index);if(value)lis_free(value);
    return err;
#endif
}

/* Persistent source-entry -> union-entry maps for affine combinations.
 * Numeric updates use one preallocated scratch buffer, then commit. */
struct LIS_CSR_AFFINE_STRUCT
{
    LIS_INT count;
    LIS_MATRIX operands[LIS_CSR_AFFINE_MAX_TERMS],matrix;
    LIS_INT *map[LIS_CSR_AFFINE_MAX_TERMS];
    LIS_INT nnz[LIS_CSR_AFFINE_MAX_TERMS],entries,n;
    LIS_UNSIGNED_INT sg[LIS_CSR_AFFINE_MAX_TERMS],target_sg;
    LIS_SCALAR *scratch;
};

void lis_csr_affine_destroy(LIS_CSR_AFFINE p)
{
    LIS_INT k;
    if(!p)return;
    for(k=0;k<p->count;k++)lis_free(p->map[k]);
    lis_free(p->scratch);
    if(p->matrix)lis_matrix_destroy(p->matrix);
    lis_free(p);
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
/* Bounded k-way merge, first count, then build sorted CSR and maps.
 * Zero coefficients do not remove structural entries. */
static LIS_INT csr_affine_merge(LIS_CSR_AFFINE p,LIS_INT limit,
    LIS_INT *ptr,LIS_INT *index)
{
    LIS_INT i,k,col,nz=0,pos[LIS_CSR_AFFINE_MAX_TERMS],end[LIS_CSR_AFFINE_MAX_TERMS];
    if(ptr)ptr[0]=0;
    for(i=0;i<p->n;i++)
    {
        for(k=0;k<p->count;k++){
            pos[k]=p->operands[k]->ptr[i];
            end[k]=p->operands[k]->ptr[i+1];
        }
        for(;;)
        {
            col=p->n;
            for(k=0;k<p->count;k++)
                if(pos[k]<end[k] && p->operands[k]->index[pos[k]]<col)
                    col=p->operands[k]->index[pos[k]];
            if(col==p->n)break;
            if(nz==limit)return -1;
            if(index)index[nz]=col;
            for(k=0;k<p->count;k++)
                if(pos[k]<end[k] && p->operands[k]->index[pos[k]]==col)
                {
                    if(index)p->map[k][pos[k]]=nz;
                    pos[k]++;
                }
            nz++;
        }
        if(ptr)ptr[i+1]=nz;
    }
    return nz;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_csr_affine_update"
LIS_INT lis_csr_affine_update(LIS_CSR_AFFINE p,const LIS_SCALAR coefficients[])
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)p;(void)coefficients;return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX A,B;
    LIS_INT i,j,k,m,err;
    LIS_SCALAR v,alpha[LIS_CSR_AFFINE_MAX_TERMS];
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return LIS_ERR_NOT_IMPLEMENTED;
    if(!p || !coefficients)return LIS_ERR_ILL_ARG;
    A=p->matrix;
    if(!lis_union_valid_csr(A) || A->n!=p->n || A->nnz!=p->entries ||
       A->structure_generation!=p->target_sg ||
       A->value_generation==(LIS_UNSIGNED_INT)-1 ||
       A->csr_external || !A->is_destroy || A->is_fallocated)
        return LIS_ERR_ILL_ARG;
    for(k=0;k<p->count;k++)
    {
        alpha[k]=coefficients[k];
        B=p->operands[k];
        if(!isfinite((double)alpha[k]) || !lis_union_valid_csr(B) ||
           B->n!=p->n || B->nnz!=p->nnz[k] ||
           B->structure_generation!=p->sg[k] || lis_union_storage_overlaps(A,B))
            return LIS_ERR_ILL_ARG;
        /* Also detect an unannounced pattern edit, not just generation changes. */
        for(i=0;i<p->n;i++)
            for(j=B->ptr[i];j<B->ptr[i+1];j++)
            {
                m=p->map[k][j];
                if(m<A->ptr[i] || m>=A->ptr[i+1] ||
                   A->index[m]!=B->index[j])return LIS_ERR_ILL_ARG;
            }
    }
    memset(p->scratch,0,(size_t)p->entries*sizeof(*p->scratch));
    for(k=0;k<p->count;k++)
    {
        B=p->operands[k];
        if(alpha[k]==0)continue;
        /* Each input pattern is unique within rows, hence its map is
         * injective; contributions from distinct terms are ordered. */
#ifdef _OPENMP
#pragma omp parallel for private(m,v) schedule(static) if(B->nnz>=65536)
#endif
        for(j=0;j<B->nnz;j++)
        {
            m=p->map[k][j];
            v=alpha[k]*B->value[j];
            p->scratch[m]+=v;
        }
    }
    for(j=0;j<p->entries;j++)
        if(!isfinite((double)p->scratch[j]))return LIS_ERR_ILL_ARG;
    err=lis_matrix_mark_values_changed(A);if(err)return err;
    memcpy(A->value,p->scratch,(size_t)p->entries*sizeof(*A->value));
    return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_csr_affine_create"
LIS_INT lis_csr_affine_create(LIS_INT count,LIS_MATRIX operands[],
    const LIS_SCALAR coefficients[],LIS_INT entry_limit,
    LIS_CSR_AFFINE *out,LIS_MATRIX *matrix)
{
    if(!out || !matrix)return LIS_ERR_ILL_ARG;
    *out=NULL;*matrix=NULL;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)count;(void)operands;(void)coefficients;(void)entry_limit;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_CSR_AFFINE p=NULL;
    LIS_INT k,n,entries,err,*ptr=NULL,*index=NULL;
    LIS_SCALAR *value=NULL;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return LIS_ERR_NOT_IMPLEMENTED;
    if(count<=0 || count>LIS_CSR_AFFINE_MAX_TERMS || !operands ||
       !coefficients || entry_limit<=0 || !lis_union_valid_csr(operands[0]))
        return LIS_ERR_ILL_ARG;
    n=operands[0]->n;
    for(k=0;k<count;k++)
        if(!lis_union_valid_csr(operands[k]) || operands[k]->n!=n ||
           !isfinite((double)coefficients[k]))return LIS_ERR_ILL_ARG;
    p=lis_malloc(sizeof(*p),"affine CSR plan");
    if(!p)return LIS_OUT_OF_MEMORY;
    memset(p,0,sizeof(*p));p->count=count;p->n=n;
    for(k=0;k<count;k++){
        p->operands[k]=operands[k];
        p->nnz[k]=operands[k]->nnz;
        p->sg[k]=operands[k]->structure_generation;
    }
    entries=csr_affine_merge(p,entry_limit,NULL,NULL);
    if(entries<=0){err=LIS_OUT_OF_MEMORY;goto done;}
    p->entries=entries;
    if((size_t)entries>SIZE_MAX/sizeof(*value)){err=LIS_OUT_OF_MEMORY;goto done;}
    for(k=0;k<count;k++){
        p->map[k]=lis_malloc((size_t)p->nnz[k]*sizeof(*p->map[k]),"affine CSR map");
        if(!p->map[k]){err=LIS_OUT_OF_MEMORY;goto done;}
    }
    p->scratch=lis_malloc((size_t)entries*sizeof(*p->scratch),"affine CSR scratch");
    if(!p->scratch){err=LIS_OUT_OF_MEMORY;goto done;}
    err=lis_matrix_create(LIS_COMM_WORLD,&p->matrix);if(err)goto done;
    err=lis_matrix_set_size(p->matrix,0,n);if(err)goto done;
    err=lis_matrix_malloc_csr(n,entries,&ptr,&index,&value);if(err)goto done;
    if(csr_affine_merge(p,entries,ptr,index)!=entries){err=LIS_ERR_ILL_ARG;goto done;}
    memset(value,0,(size_t)entries*sizeof(*value));
    err=lis_matrix_set_csr(entries,ptr,index,value,p->matrix);if(err)goto done;
    ptr=NULL;index=NULL;value=NULL;
    err=lis_matrix_assemble(p->matrix);if(err)goto done;
    p->matrix->is_sorted=LIS_TRUE;p->target_sg=p->matrix->structure_generation;
    err=lis_csr_affine_update(p,coefficients);if(err)goto done;
    *matrix=p->matrix;*out=p;p=NULL;
done:
    lis_free(ptr);lis_free(index);lis_free(value);
    lis_csr_affine_destroy(p);
    return err;
#endif
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int robust_overlap(const void *a,size_t na,const void *b,size_t nb)
{
    uintptr_t x=(uintptr_t)a,y=(uintptr_t)b;
    if(!a || !b || !na || !nb)return 0;
    return x<=y ? y-x<na : x-y<nb;
}
static int robust_vectors_valid(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x)
{
    size_t bytes;
    LIS_INT i;
    const void *p[3];
    size_t n[3];
    if(!lis_union_valid_csr(A)||!b||!x||!b->value||!x->value||
       b->n!=A->n||x->n!=A->n||b->gn!=A->n||x->gn!=A->n||
       b->precision!=LIS_PRECISION_DEFAULT||x->precision!=LIS_PRECISION_DEFAULT)
        return 0;
    bytes=(size_t)A->n*sizeof(LIS_SCALAR);
    if(robust_overlap(b->value,bytes,x->value,bytes))return 0;
    p[0]=A->ptr;p[1]=A->index;p[2]=A->value;
    n[0]=((size_t)A->n+1)*sizeof(*A->ptr);
    n[1]=(size_t)A->nnz*sizeof(*A->index);
    n[2]=(size_t)A->nnz*sizeof(*A->value);
    for(i=0;i<3;i++)
        if(robust_overlap(b->value,bytes,p[i],n[i]) ||
           robust_overlap(x->value,bytes,p[i],n[i]))return 0;
    for(i=0;i<A->n;i++)if(!isfinite((double)b->value[i]))return 0;
    return 1;
}
/* Numeric ILUTP may require one thread. Use a conservative uniform policy
 * for these wrappers, including the symbolic and FP32 variants. */
static LIS_INT robust_ilutp_threads(LIS_SOLVER s,int owned)
{
    if(!s->ilutp_enabled)return LIS_SUCCESS;
    if(s->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_ILUT)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(owned)return lis_solver_set_num_threads(s,1);
#ifdef _OPENMP
    if((s->num_threads?s->num_threads:omp_get_max_threads())!=1)
        return LIS_ERR_NOT_IMPLEMENTED;
#endif
    return LIS_SUCCESS;
}
static int robust_numeric_status(LIS_INT status)
{
    return status==LIS_SUCCESS || status==LIS_MAXITER || status==LIS_BREAKDOWN;
}
#endif

/* Bounded stale numerical preconditioner over a separate owned snapshot.
 * Physical CSR is never padded or altered. All acceptance is against A. */
struct LIS_STRUCTURAL_REUSE_STRUCT
{
    LIS_SOLVER solver;
    LIS_MATRIX snapshot;
    LIS_INT age,max_age,entry_limit;
};

#undef __FUNC__
#define __FUNC__ "lis_structural_reuse_create"
LIS_INT lis_structural_reuse_create(LIS_INT max_age,LIS_INT entry_limit,
                                   LIS_STRUCTURAL_REUSE *out)
{
    if(!out)return LIS_ERR_ILL_ARG;
    *out=NULL;
    if(max_age<0 || entry_limit<=0)return LIS_ERR_ILL_ARG;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_STRUCTURAL_REUSE s;
    LIS_INT err;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return LIS_ERR_NOT_IMPLEMENTED;
    s=lis_malloc(sizeof(*s),"structural reuse session");
    if(!s)return LIS_OUT_OF_MEMORY;
    memset(s,0,sizeof(*s));
    s->max_age=max_age;s->entry_limit=entry_limit;
    err=lis_solver_create(&s->solver);
    if(!err)err=lis_solver_set_option("-i fgmres -p jacobi -scale none",s->solver);
    if(!err)err=lis_solver_set_sequence_policy(s->solver,LIS_SEQUENCE_POLICY_AUTO);
    if(err){if(s->solver)lis_solver_destroy(s->solver);lis_free(s);return err;}
    *out=s;
    return LIS_SUCCESS;
#endif
}

LIS_INT lis_structural_reuse_get_solver(LIS_STRUCTURAL_REUSE s,LIS_SOLVER *solver)
{
    if(!s||!solver)return LIS_ERR_ILL_ARG;
    *solver=s->solver;
    return LIS_SUCCESS;
}

LIS_INT lis_structural_reuse_reset(LIS_STRUCTURAL_REUSE s)
{
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_solver_reset_sequence(s->solver);
    if(err)return err;
    if(s->snapshot)lis_matrix_destroy(s->snapshot);
    s->snapshot=NULL;s->age=0;
    return LIS_SUCCESS;
}

void lis_structural_reuse_destroy(LIS_STRUCTURAL_REUSE s)
{
    if(!s)return;
    if(s->solver)lis_solver_destroy(s->solver);
    if(s->snapshot)lis_matrix_destroy(s->snapshot);
    lis_free(s);
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static LIS_INT structural_reuse_rebuild(LIS_STRUCTURAL_REUSE s,LIS_MATRIX A)
{
    LIS_MATRIX fresh=NULL;
    LIS_INT added,err;
    /* Construct the replacement before releasing the old usable state. */
    err=lis_matrix_csr_union_step(NULL,A,s->entry_limit,&fresh,&added);
    if(err)return err;
    if(!fresh)return LIS_ERR_ILL_ARG;
    err=lis_structural_reuse_reset(s);
    if(err){lis_matrix_destroy(fresh);return err;}
    s->snapshot=fresh;
    return LIS_SUCCESS;
}

static int structural_reuse_certified(LIS_SOLVER solver,double tol)
{
    return solver->sequence_true_residual_valid &&
           isfinite((double)solver->sequence_true_relative_residual) &&
           solver->sequence_true_relative_residual<=tol &&
           solver->retcode==LIS_SUCCESS;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_structural_reuse_solve"
LIS_INT lis_structural_reuse_solve(LIS_STRUCTURAL_REUSE s,LIS_MATRIX A,
    LIS_VECTOR b,LIS_VECTOR x,LIS_INT *action,LIS_REAL *relative_residual)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)s;(void)A;(void)b;(void)x;(void)action;(void)relative_residual;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SOLVER solver;
    LIS_INT err,which,method;
    double tol;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return LIS_ERR_NOT_IMPLEMENTED;
    if(!s || !robust_vectors_valid(A,b,x))
        return LIS_ERR_ILL_ARG;
    if(A->nnz>s->entry_limit)return LIS_OUT_OF_MEMORY;
    solver=s->solver;method=solver->options[LIS_OPTIONS_PRECON];
    tol=(double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
    if(!isfinite(tol)||tol<=0)return LIS_ERR_ILL_ARG;
    if(solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGMRES ||
       (method!=LIS_PRECON_TYPE_JACOBI && method!=LIS_PRECON_TYPE_ILUT) ||
       solver->sequence_policy!=LIS_SEQUENCE_POLICY_AUTO ||
       solver->sequence_precon_refresh_policy!=LIS_SEQUENCE_PRECON_REFRESH_SAFE ||
       solver->sequence_mfamg_max_age || solver->options[LIS_OPTIONS_ADDS] ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
       solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
       solver->nullspace_dim || solver->near_nullspace_dim ||
       solver->setup || solver->convergence || solver->monitor)
        return LIS_ERR_NOT_IMPLEMENTED;

    err=robust_ilutp_threads(solver,0);if(err)return err;

    if(!s->snapshot || s->snapshot->n!=A->n ||
       s->age>=s->max_age || !solver->sequence_precon)
    {
        err=structural_reuse_rebuild(s,A);
        if(err)return err;
        which=LIS_STRUCTURAL_REUSE_REBUILT;
    }
    else
        which=LIS_STRUCTURAL_REUSE_RETAINED;

    err=lis_solve_sequence_with_precon_matrix(A,s->snapshot,b,x,solver);
    if(err)goto hard_failure;
    /* Only numerical nonconvergence or a failed certificate is eligible
     * for a fresh-snapshot retry; never retry an unrelated API error. */
    if(which==LIS_STRUCTURAL_REUSE_RETAINED &&
       !structural_reuse_certified(solver,tol) &&
       (solver->retcode==LIS_SUCCESS || solver->retcode==LIS_MAXITER ||
        solver->retcode==LIS_BREAKDOWN))
    {
        err=structural_reuse_rebuild(s,A);if(err)goto hard_failure;
        err=lis_vector_set_all(0,x);if(err)goto hard_failure;
        which=LIS_STRUCTURAL_REUSE_RETRIED;
        err=lis_solve_sequence_with_precon_matrix(A,s->snapshot,b,x,solver);
        if(err)goto hard_failure;
    }
    if(!structural_reuse_certified(solver,tol))
    {
        if(solver->retcode==LIS_SUCCESS)solver->retcode=LIS_MAXITER;
        /* Require a fresh snapshot on the next call after any failure. */
        s->age=s->max_age;
    }
    else if(which==LIS_STRUCTURAL_REUSE_RETAINED)
        s->age++;
    if(action)*action=which;
    if(relative_residual)*relative_residual=solver->sequence_true_residual_valid?
        solver->sequence_true_relative_residual:(LIS_REAL)HUGE_VAL;
    return LIS_SUCCESS;
hard_failure:
    s->age=s->max_age;
    return err;
#endif
}

/* Ruiz infinity-norm equilibration on a private native CSR copy. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
/* Evaluate a*b*c without avoidable intermediate overflow/underflow. */
static int ruiz_product(double a,double b,double c,double *out)
{
    int ea,eb,ec;
    double ma,mb,mc,v;
    if(a==0 || b==0 || c==0){*out=0;return 1;}
    ma=frexp(a,&ea);mb=frexp(b,&eb);mc=frexp(c,&ec);
    v=scalbn(ma*(mb*mc),ea+eb+ec);
    if(!isfinite(v) || v==0)return 0;
    *out=v;
    return 1;
}

static double ruiz_norms(LIS_MATRIX A,double *row,double *col)
{
    LIS_INT i,k,j;
    double ratio=1,v;
    memset(row,0,(size_t)A->n*sizeof(*row));
    memset(col,0,(size_t)A->n*sizeof(*col));
    for(i=0;i<A->n;i++)for(k=A->ptr[i];k<A->ptr[i+1];k++)
    {
        j=A->index[k];v=fabs((double)A->value[k]);
        if(v>row[i])row[i]=v;
        if(v>col[j])col[j]=v;
    }
    for(i=0;i<A->n;i++)
    {
        if(row[i]>0)ratio=fmax(ratio,fmax(row[i],1.0/row[i]));
        if(col[i]>0)ratio=fmax(ratio,fmax(col[i],1.0/col[i]));
    }
    return ratio;
}

/* Independently evaluate original equations, with extended-range
 * accumulation where supported. Normwise and componentwise diagnostics. */
static LIS_INT robust_certify(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    double tol,LIS_REAL *relative,LIS_REAL *backward)
{
    LIS_INT i,k;
    long double rn=0,bn=0,be=0,ax,den,t,res,q;
    *relative=HUGE_VAL;
    if(backward)*backward=HUGE_VAL;
    for(i=0;i<A->n;i++)
    {
        if(!isfinite((double)x->value[i]))return LIS_BREAKDOWN;
        ax=0;den=fabsl((long double)b->value[i]);
        for(k=A->ptr[i];k<A->ptr[i+1];k++)
        {
            t=(long double)A->value[k]*(long double)x->value[A->index[k]];
            ax+=t;den+=fabsl(t);
        }
        res=fabsl((long double)b->value[i]-ax);
        if(!isfinite(res)||(backward && !isfinite(den)))return LIS_BREAKDOWN;
        rn=hypotl(rn,res);bn=hypotl(bn,(long double)b->value[i]);
        if(backward){q=den>0?res/den:res;if(q>be)be=q;}
    }
    if(!isfinite(rn)||!isfinite(bn))return LIS_BREAKDOWN;
    q=bn>0?rn/bn:rn;
    if(!isfinite(q) || !isfinite((double)q))return LIS_BREAKDOWN;
    *relative=(LIS_REAL)q;
    if(backward)*backward=(LIS_REAL)be;
    return q<=tol?LIS_SUCCESS:LIS_MAXITER;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_solve_ruiz"
LIS_INT lis_solve_ruiz(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    LIS_INT symmetric,LIS_INT max_sweeps,LIS_REAL equil_tol,
    LIS_REAL physical_tol,char *solver_options,LIS_RUIZ_REPORT *report)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)A;(void)b;(void)x;(void)symmetric;(void)max_sweeps;
    (void)equil_tol;(void)physical_tol;(void)solver_options;(void)report;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX S=NULL;
    LIS_VECTOR rhs=NULL,y=NULL;
    LIS_SOLVER solver=NULL;
    LIS_RUIZ_REPORT r;
    double *row=NULL,*col=NULL,*dr=NULL,*dc=NULL,v;
    LIS_INT i,k,step,added,err,method,precon;
    size_t bytes;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return LIS_ERR_NOT_IMPLEMENTED;
    memset(&r,0,sizeof(r));r.solver_status=LIS_ERR_ILL_ARG;
    r.norm_ratio=r.physical_residual=r.backward_error=HUGE_VAL;
    if(!report)return LIS_ERR_ILL_ARG;
    *report=r;
    if(!robust_vectors_valid(A,b,x)||
       (symmetric!=0&&symmetric!=1)||max_sweeps<1||max_sweeps>100||
       !isfinite((double)equil_tol)||equil_tol<=0||equil_tol>1||
       !isfinite((double)physical_tol)||physical_tol<=0)
        return LIS_ERR_ILL_ARG;
    bytes=(size_t)A->n*sizeof(double);
    err=lis_solver_create(&solver);if(err)goto done;
    err=lis_solver_set_option("-i fgmres -p jacobi -scale none",solver);
    if(!err&&solver_options)err=lis_solver_set_option(solver_options,solver);
    if(err)goto done;
    method=solver->options[LIS_OPTIONS_SOLVER];
    precon=solver->options[LIS_OPTIONS_PRECON];
    if((method!=LIS_SOLVER_FGMRES&&method!=LIS_SOLVER_GMRES&&
        method!=LIS_SOLVER_BICGSTAB&&!(symmetric&&method==LIS_SOLVER_CG))||
       (precon!=LIS_PRECON_TYPE_NONE&&precon!=LIS_PRECON_TYPE_JACOBI&&
        precon!=LIS_PRECON_TYPE_ILUT)||
       (method==LIS_SOLVER_CG&&precon==LIS_PRECON_TYPE_ILUT)||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE||
       solver->options[LIS_OPTIONS_ADDS]||
       !isfinite((double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN])||
       solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]<=0)
    {err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
    if(solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
       solver->setup || solver->monitor || solver->convergence ||
       solver->nullspace_dim || solver->near_nullspace_dim)
    {err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
    err=robust_ilutp_threads(solver,1);if(err)goto done;
    solver->options[LIS_OPTIONS_INITGUESS_ZEROS]=LIS_TRUE;
    err=lis_matrix_csr_union_step(NULL,A,A->nnz,&S,&added);if(err)goto done;
    row=lis_malloc(bytes,"Ruiz row norms");if(!row){err=LIS_OUT_OF_MEMORY;goto done;}
    col=lis_malloc(bytes,"Ruiz column norms");if(!col){err=LIS_OUT_OF_MEMORY;goto done;}
    dr=lis_malloc(bytes,"Ruiz row scaling");if(!dr){err=LIS_OUT_OF_MEMORY;goto done;}
    dc=lis_malloc(bytes,"Ruiz column scaling");if(!dc){err=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<A->n;i++)dr[i]=dc[i]=1;
    for(step=0;step<max_sweeps;step++)
    {
        r.norm_ratio=ruiz_norms(S,row,col);
        if(r.norm_ratio<=1+equil_tol)break;
        for(i=0;i<A->n;i++)
        {
            if(symmetric)row[i]=col[i]=fmax(row[i],col[i]);
            row[i]=row[i]>0?1/sqrt(row[i]):1;
            col[i]=col[i]>0?1/sqrt(col[i]):1;
            if(!ruiz_product(dr[i],row[i],1,&dr[i])||
               !ruiz_product(dc[i],col[i],1,&dc[i]))
            {err=LIS_BREAKDOWN;goto done;}
        }
        for(i=0;i<A->n;i++)for(k=S->ptr[i];k<S->ptr[i+1];k++)
        {
            if(!ruiz_product((double)S->value[k],row[i],col[S->index[k]],&v))
            {err=LIS_BREAKDOWN;goto done;}
            S->value[k]=v;
        }
        r.sweeps++;
    }
    r.norm_ratio=ruiz_norms(S,row,col);
    err=lis_vector_duplicate(S,&rhs);if(err)goto done;
    err=lis_vector_duplicate(S,&y);if(err)goto done;
    for(i=0;i<A->n;i++)
    {
        if(!ruiz_product((double)b->value[i],dr[i],1,&v))
        {err=LIS_BREAKDOWN;goto done;}
        rhs->value[i]=v;y->value[i]=0;
    }
    err=lis_solve(S,rhs,y,solver);
    r.solver_status=solver->retcode;r.iterations=solver->iter;
    if(!robust_numeric_status(err))goto done;
    if(!robust_numeric_status(r.solver_status)){err=r.solver_status;goto done;}
    for(i=0;i<A->n;i++)
    {
        if(!isfinite((double)y->value[i])||
           !ruiz_product((double)y->value[i],dc[i],1,&v))
        {err=LIS_BREAKDOWN;goto done;}
        y->value[i]=v;
    }
    err=robust_certify(A,b,y,(double)physical_tol,&r.physical_residual,&r.backward_error);
    if(!err)memcpy(x->value,y->value,bytes);
done:
    if(solver)lis_solver_destroy(solver);
    if(y)lis_vector_destroy(y);
    if(rhs)lis_vector_destroy(rhs);
    if(S)lis_matrix_destroy(S);
    lis_free(row);lis_free(col);lis_free(dr);lis_free(dc);
    *report=r;
    return err;
#endif
}

/* Bounded portfolio of native solves, with no modification of caller A,b
 * or x until the original equations have passed an independent certificate. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int fallback_options_supported(LIS_SOLVER s)
{
    LIS_INT method=s->options[LIS_OPTIONS_SOLVER];
    LIS_INT pc=s->options[LIS_OPTIONS_PRECON];
    return (method==LIS_SOLVER_FGMRES || method==LIS_SOLVER_GMRES ||
            method==LIS_SOLVER_BICGSTAB) &&
           (pc==LIS_PRECON_TYPE_NONE || pc==LIS_PRECON_TYPE_JACOBI ||
            pc==LIS_PRECON_TYPE_ILUT) &&
           s->options[LIS_OPTIONS_SCALE]==LIS_SCALE_NONE &&
           s->options[LIS_OPTIONS_PRECISION]==LIS_PRECISION_DOUBLE &&
           !s->options[LIS_OPTIONS_ADDS] &&
           s->precon_half_mode==LIS_PRECON_HALF_OFF &&
           !s->nullspace_dim && !s->near_nullspace_dim &&
           !s->setup && !s->monitor && !s->convergence &&
           isfinite((double)s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]) &&
           s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]>0 &&
           ((method==LIS_SOLVER_BICGSTAB) || s->options[LIS_OPTIONS_RESTART]>0);
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_solve_fallback"
LIS_INT lis_solve_fallback(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,
    LIS_INT count,const LIS_FALLBACK_STAGE stages[],LIS_INT iteration_budget,
    LIS_REAL physical_tol,LIS_FALLBACK_REPORT *report)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)A;(void)b;(void)x;(void)count;(void)stages;(void)iteration_budget;
    (void)physical_tol;(void)report;return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SOLVER solver[LIS_FALLBACK_MAX_STAGES]={NULL};
    LIS_MATRIX S=NULL;
    LIS_VECTOR rhs=NULL,y=NULL;
    LIS_INT i,k,err=LIS_MAXITER,added,cap,remaining,cert;
    size_t bytes;
    LIS_FALLBACK_ATTEMPT *a;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return LIS_ERR_NOT_IMPLEMENTED;
    if(!report)return LIS_ERR_ILL_ARG;
    memset(report,0,sizeof(*report));report->accepted_stage=-1;
    if(!robust_vectors_valid(A,b,x)||
       count<1||count>LIS_FALLBACK_MAX_STAGES||!stages||iteration_budget<=0||
       !isfinite((double)physical_tol)||physical_tol<=0)
        return LIS_ERR_ILL_ARG;
    bytes=(size_t)A->n*sizeof(LIS_SCALAR);
    /* Validate every configuration before executing any stage. */
    for(k=0;k<count;k++)
    {
        if(stages[k].maxiter<=0){err=LIS_ERR_ILL_ARG;goto done;}
        err=lis_solver_create(&solver[k]);if(err)goto done;
        err=lis_solver_set_option("-i fgmres -p jacobi -scale none",solver[k]);
        if(!err&&stages[k].options)err=lis_solver_set_option(stages[k].options,solver[k]);
        if(err)goto done;
        if(!fallback_options_supported(solver[k])){err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
        err=robust_ilutp_threads(solver[k],1);if(err)goto done;
    }
    err=lis_vector_duplicate(A,&rhs);if(err)goto done;
    err=lis_vector_duplicate(A,&y);if(err)goto done;
    remaining=iteration_budget;
    err=LIS_MAXITER;
    for(k=0;k<count && remaining>0;k++)
    {
        cap=stages[k].maxiter<remaining?stages[k].maxiter:remaining;
        a=&report->attempt[k];
        /* Reserve the entire limit even if the solver stops early. */
        report->attempts++;report->reserved_iterations+=cap;remaining-=cap;
        a->budget=cap;a->physical_residual=HUGE_VAL;
        solver[k]->options[LIS_OPTIONS_MAXITER]=cap;
        solver[k]->options[LIS_OPTIONS_INITGUESS_ZEROS]=LIS_TRUE;
        err=lis_matrix_csr_union_step(NULL,A,A->nnz,&S,&added);
        if(err){a->api_status=err;a->solver_status=err;goto done;}
        memcpy(rhs->value,b->value,bytes);
        err=lis_vector_set_all(0,y);
        if(err){a->api_status=err;a->solver_status=err;goto done;}
        err=lis_solve(S,rhs,y,solver[k]);
        a->api_status=err;a->solver_status=solver[k]->retcode;
        a->iterations=solver[k]->iter;
        /* Non-numerical API or solver errors must not be hidden. */
        if(!robust_numeric_status(err))goto done;
        if(!robust_numeric_status(a->solver_status)){err=a->solver_status;goto done;}
        cert=robust_certify(A,b,y,(double)physical_tol,&a->physical_residual,NULL);
        if(cert==LIS_SUCCESS)
        {
            memcpy(x->value,y->value,bytes);
            report->accepted_stage=k;err=LIS_SUCCESS;goto done;
        }
        err=cert;
        lis_solver_destroy(solver[k]);solver[k]=NULL;
        lis_matrix_destroy(S);S=NULL;
    }
done:
    for(k=0;k<count;k++)if(solver[k])lis_solver_destroy(solver[k]);
    if(y)lis_vector_destroy(y);
    if(rhs)lis_vector_destroy(rhs);
    if(S)lis_matrix_destroy(S);
    return err;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_solve_fallback_real64"
LIS_INT lis_solve_fallback_real64(LIS_MATRIX A,
    const double *rhs,double *solution,LIS_INT length,
    LIS_INT count,const LIS_FALLBACK_STAGE stages[],LIS_INT iteration_budget,
    LIS_REAL physical_tol,LIS_FALLBACK_REPORT *report)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)A;(void)rhs;(void)solution;(void)length;(void)count;
    (void)stages;(void)iteration_budget;(void)physical_tol;(void)report;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT err,i;
    size_t bytes,sizes[3];
    const void *storage[3];
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(!A || A->label!=LIS_LABEL_MATRIX || !lis_union_valid_csr(A) ||
       !rhs || !solution || !report || length<=0 || length!=A->n ||
       (uintmax_t)length>SIZE_MAX/sizeof(double) ||
       (uintmax_t)A->nnz>SIZE_MAX/sizeof(LIS_SCALAR) ||
       (uintmax_t)length+1>SIZE_MAX/sizeof(LIS_INT))
        return LIS_ERR_ILL_ARG;
    bytes=(size_t)length*sizeof(double);
    storage[0]=A->ptr;storage[1]=A->index;storage[2]=A->value;
    sizes[0]=((size_t)length+1)*sizeof(*A->ptr);
    sizes[1]=(size_t)A->nnz*sizeof(*A->index);
    sizes[2]=(size_t)A->nnz*sizeof(*A->value);
    for(i=0;i<3;i++)
        if(robust_overlap(rhs,bytes,storage[i],sizes[i]) ||
           robust_overlap(solution,bytes,storage[i],sizes[i]) ||
           robust_overlap(report,sizeof(*report),storage[i],sizes[i]))
            return LIS_ERR_ILL_ARG;
    if(robust_overlap(rhs,bytes,report,sizeof(*report)) ||
       robust_overlap(solution,bytes,report,sizeof(*report)))
        return LIS_ERR_ILL_ARG;
    err=lis_vector_duplicate(A,&b);if(err)goto done;
    err=lis_vector_duplicate(A,&x);if(err)goto done;
    err=lis_vector_import_real64(b,rhs,length,1);if(err)goto done;
    err=lis_solve_fallback(A,b,x,count,stages,iteration_budget,physical_tol,report);
    if(!err)
        err=lis_vector_export_real64(x,solution,length,1,LIS_VECTOR_REAL64_REJECT_LOSS);
done:
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    return err;
#endif
}
