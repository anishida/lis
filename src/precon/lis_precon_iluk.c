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


/*
 * This subroutine is made based on ITSOL.
 *
 * http://www-users.cs.umn.edu/~saad/software/ITSOL/
 *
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
#include <math.h>
#include <memory.h>
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

/************************************************
 * lis_precon_create
 * lis_precon_psd_create
 * lis_precon_psd_update
 * lis_psolve
 * lis_psolveh
 ************************************************/

LIS_INT lis_symbolic_fact_csr(LIS_SOLVER solver, LIS_PRECON precon);
LIS_INT lis_numerical_fact_csr(LIS_SOLVER solver, LIS_PRECON precon);
LIS_INT lis_symbolic_fact_bsr(LIS_SOLVER solver, LIS_PRECON precon);
LIS_INT lis_numerical_fact_bsr(LIS_SOLVER solver, LIS_PRECON precon);
LIS_INT lis_symbolic_fact_vbr(LIS_SOLVER solver, LIS_PRECON precon);
LIS_INT lis_numerical_fact_vbr(LIS_SOLVER solver, LIS_PRECON precon);



#undef __FUNC__
#define __FUNC__ "lis_precon_allocate_ilu_numeric_values"
static LIS_INT
lis_precon_allocate_ilu_numeric_values(
	LIS_MATRIX_ILU A)
{
	LIS_INT i,j,n;
	LIS_INT *created;

	if( A==NULL ||
		A->nnz==NULL ||
		A->value==NULL )
	{
		return LIS_ERR_ILL_ARG;
	}

	n = A->n;

	if( n==0 )
	{
		return LIS_SUCCESS;
	}

	created =
		(LIS_INT *)lis_malloc(
			n*sizeof(LIS_INT),
			"lis_precon_allocate_ilu_numeric_values::created");

	if( created==NULL )
	{
		LIS_SETERR_MEM(
			n*sizeof(LIS_INT));

		return LIS_OUT_OF_MEMORY;
	}

	for(i=0;i<n;i++)
	{
		created[i] = 0;
	}

	for(i=0;i<n;i++)
	{
		if( A->nnz[i]<=0 ||
			A->value[i]!=NULL )
		{
			continue;
		}

		A->value[i] =
			(LIS_SCALAR *)lis_malloc(
				A->nnz[i] *
				sizeof(LIS_SCALAR),
				"lis_precon_allocate_ilu_numeric_values::row");

		if( A->value[i]==NULL )
		{
			for(j=0;j<n;j++)
			{
				if( created[j] )
				{
					lis_free(
						A->value[j]);

					A->value[j] = NULL;
				}
			}

			lis_free(created);

			LIS_SETERR_MEM(
				A->nnz[i] *
				sizeof(LIS_SCALAR));

			return LIS_OUT_OF_MEMORY;
		}

		created[i] = 1;
	}

	lis_free(created);

	return LIS_SUCCESS;
}


static void
lis_precon_release_ilu_numeric_values(
	LIS_MATRIX_ILU A)
{
#ifndef USE_QUAD_PRECISION

	LIS_INT i;

	if( A==NULL ||
		A->value==NULL )
	{
		return;
	}

	for(i=0;i<A->n;i++)
	{
		if( A->nnz[i]>0 &&
			A->value[i]!=NULL )
		{
			lis_free(
				A->value[i]);

			A->value[i] = NULL;
		}
	}

#else

	(void)A;

#endif
}


static LIS_INT
lis_precon_prepare_half_iluk_update(
	LIS_PRECON precon)
{
	LIS_INT err;

	if( precon==NULL ||
		precon->L==NULL ||
		precon->U==NULL )
	{
		return LIS_ERR_ILL_ARG;
	}

	/*
	 * Accepted half storage may have released normal
	 * numerical L/U values in a non-quad build.
	 */
	err =
		lis_precon_allocate_ilu_numeric_values(
			precon->L);

	if( err )
	{
		return err;
	}

	err =
		lis_precon_allocate_ilu_numeric_values(
			precon->U);

	if( err )
	{
		return err;
	}

	/*
	 * The old half factors represent the previous
	 * numerical matrix state.
	 */
	if( precon->half!=NULL )
	{
		lis_half_ilu_destroy(
			precon->half);

		precon->half = NULL;
	}

	return LIS_SUCCESS;
}


static LIS_INT
lis_precon_refresh_half_iluk(
	LIS_SOLVER solver,
	LIS_PRECON precon)
{
	LIS_HALF_ILU half;
	LIS_REAL underflow;
	LIS_REAL probe_error;
	LIS_REAL probe_tolerance;
	LIS_INT accepted;
	LIS_INT err;
	LIS_INT mode;

	if( solver==NULL || precon==NULL )
	{
		return LIS_SUCCESS;
	}

	if( precon->half!=NULL )
	{
		lis_half_ilu_destroy(
			precon->half);

		precon->half = NULL;
	}

	mode = solver->precon_half_mode;

	if( mode==LIS_PRECON_HALF_OFF )
	{
		return LIS_SUCCESS;
	}

	if( precon->L==NULL ||
		precon->U==NULL ||
		precon->D==NULL ||
		precon->L->bs!=1 ||
		precon->U->bs!=1 )
	{
		return LIS_SUCCESS;
	}

	half = NULL;
	underflow = 0.0;

	err = lis_half_ilu_compress(
		precon->L,
		precon->U,
		&half,
		&underflow);

	if( err || half==NULL )
	{
		lis_half_ilu_destroy(half);
		return LIS_SUCCESS;
	}

	accepted = LIS_FALSE;
	probe_error = 0.0;
	probe_tolerance = 0.0;

	err = lis_half_ilu_assess(
		precon->L,
		precon->U,
		precon->D,
		half,
		mode,
		&accepted,
		&probe_error,
		&probe_tolerance);

	if( err || !accepted )
	{
		lis_half_ilu_destroy(half);
		return LIS_SUCCESS;
	}

	precon->half = half;

	/*
	 * Symbolic L/U remain alive because half storage borrows
	 * their pattern.  Only normal numerical values are
	 * released, and only when quad precision does not need
	 * them as a fallback representation.
	 */
	lis_precon_release_ilu_numeric_values(
		precon->L);

	lis_precon_release_ilu_numeric_values(
		precon->U);

	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_precon_create_iluk"
LIS_INT lis_precon_create_iluk(LIS_SOLVER solver, LIS_PRECON precon)
{
	LIS_INT	storage,err;
	LIS_MATRIX A,B;

	LIS_DEBUG_FUNC_IN;

	storage     = solver->options[LIS_OPTIONS_STORAGE];

	if( storage==LIS_MATRIX_BSR || storage==LIS_MATRIX_VBR )
	{
		if( solver->A->matrix_type!=storage )
		{
			err = lis_matrix_convert_self(solver);
			if( err ) return err;
		}
	}


	switch( solver->A->matrix_type )
	{
	case LIS_MATRIX_CSR:
		err = lis_symbolic_fact_csr(solver,precon);
		if( err ) return err;
		err = lis_numerical_fact_csr(solver,precon);
		if( err ) return err;
		lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_csr;
		lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_csr;
		precon->is_copy = LIS_TRUE;
		break;
	case LIS_MATRIX_BSR:
		err = lis_symbolic_fact_bsr(solver,precon);
		if( err ) return err;
		err = lis_numerical_fact_bsr(solver,precon);
		if( err ) return err;
		lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_bsr;
		lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_bsr;
		break;
	case LIS_MATRIX_VBR:
		err = lis_symbolic_fact_vbr(solver,precon);
		if( err ) return err;
		err = lis_numerical_fact_vbr(solver,precon);
		if( err ) return err;
		lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_vbr;
		lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_vbr;
		break;
	case LIS_MATRIX_OPERATOR:
	case LIS_MATRIX_USER:
		if(
			solver->A->nprocs==1
			&&
			solver->A->n==solver->A->gn)
		{
			err = lis_symbolic_fact_csr(
				solver,
				precon);

			if( err ) return err;

			err = lis_numerical_fact_csr(
				solver,
				precon);

			if( err ) return err;

			lis_psolve_xxx[LIS_PRECON_TYPE_ILU] =
				lis_psolve_iluk_csr;

			lis_psolveh_xxx[LIS_PRECON_TYPE_ILU] =
				lis_psolveh_iluk_csr;

			precon->is_copy = LIS_FALSE;

			break;
		}

		/*
		 * Distributed USER matrices retain the existing
		 * explicit conversion fallback.
		 */
		/* fall through */

	default:
		A = solver->A;
		err = lis_matrix_duplicate(A,&B);
		if( err ) return err;
		lis_matrix_set_type(B,LIS_MATRIX_CSR);
		err = lis_matrix_convert(A,B);
		if( err ) return err;
		solver->A = B;
		err = lis_symbolic_fact_csr(solver,precon);
		if( err ) return err;
		err = lis_numerical_fact_csr(solver,precon);
		if( err ) return err;
		lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_csr;
		lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_csr;
		lis_matrix_destroy(B);
		solver->A = A;
		precon->is_copy = LIS_TRUE;
		break;
	}

	err = lis_precon_refresh_half_iluk(solver,precon);
	if( err ) return err;

	LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_precon_psd_create_iluk"
LIS_INT lis_precon_psd_create_iluk(LIS_SOLVER solver, LIS_PRECON precon)
{
	LIS_INT	storage,err;
	LIS_MATRIX A,B;

	LIS_DEBUG_FUNC_IN;

	storage     = solver->options[LIS_OPTIONS_STORAGE];

	if( storage==LIS_MATRIX_BSR || storage==LIS_MATRIX_VBR )
	{
		if( solver->A->matrix_type!=storage )
		{
			err = lis_matrix_convert_self(solver);
			if( err ) return err;
		}
	}

	switch( solver->A->matrix_type )
	{
	case LIS_MATRIX_CSR:
		err = lis_symbolic_fact_csr(solver,precon);
		if( err ) return err;
        lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_csr;
        lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_csr;
        precon->is_copy = LIS_TRUE;
		break;
	case LIS_MATRIX_BSR:
/*        err = lis_symbolic_fact_bsr(solver,precon);*/
/*        if( err ) return err;*/
/*        err = lis_numerical_fact_bsr(solver,precon);*/
/*        if( err ) return err;*/
/*        lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_bsr;*/
/*        lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_bsr;*/
/*        break;*/
        err = LIS_ERR_NOT_IMPLEMENTED;
		return err;
	case LIS_MATRIX_VBR:
/*        err = lis_symbolic_fact_vbr(solver,precon);*/
/*        if( err ) return err;*/
/*        err = lis_numerical_fact_vbr(solver,precon);*/
/*        if( err ) return err;*/
/*        lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_vbr;*/
/*		lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_vbr;*/
/*        break;*/
        err = LIS_ERR_NOT_IMPLEMENTED;
		return err;
	case LIS_MATRIX_OPERATOR:
	case LIS_MATRIX_USER:
		if(
			solver->A->nprocs==1
			&&
			solver->A->n==solver->A->gn)
		{
			err = lis_symbolic_fact_csr(
				solver,
				precon);

			if( err ) return err;

			lis_psolve_xxx[LIS_PRECON_TYPE_ILU] =
				lis_psolve_iluk_csr;

			lis_psolveh_xxx[LIS_PRECON_TYPE_ILU] =
				lis_psolveh_iluk_csr;

			precon->is_copy = LIS_FALSE;

			break;
		}

		/*
		 * Distributed USER matrices retain the existing
		 * explicit conversion fallback.
		 */
		/* fall through */

	default:
		A = solver->A;
		err = lis_matrix_duplicate(A,&B);
		if( err ) return err;
		lis_matrix_set_type(B,LIS_MATRIX_CSR);
		err = lis_matrix_convert(A,B);
		if( err ) return err;
		solver->A = B;
		err = lis_symbolic_fact_csr(solver,precon);
		if( err ) return err;
		lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_csr;
		lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_csr;
		lis_matrix_destroy(B);
		solver->A = A;
		precon->is_copy = LIS_TRUE;
		break;
	}

	LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

/*NEH support for extended "solve_kernel" workflow*/
#undef __FUNC__
#define __FUNC__ "lis_precon_psd_update_iluk"
LIS_INT lis_precon_psd_update_iluk(LIS_SOLVER solver, LIS_PRECON precon)
{
/*    LIS_INT	storage,err;*/
	LIS_INT	err;
	LIS_MATRIX A;

	LIS_DEBUG_FUNC_IN;

	switch( solver->A->matrix_type )
	{
	case LIS_MATRIX_CSR:
		err = lis_precon_prepare_half_iluk_update(
			precon);

		if( err ) return err;

		err = lis_numerical_fact_csr(solver,precon);
		if( err ) return err;

		err = lis_precon_refresh_half_iluk(
			solver,
			precon);

		if( err ) return err;
		break;
	case LIS_MATRIX_OPERATOR:
	case LIS_MATRIX_USER:
		if(
			solver->A->nprocs==1
			&&
			solver->A->n==solver->A->gn)
		{
			err = lis_numerical_fact_csr(
				solver,
				precon);

			if( err ) return err;
		}

		break;

	case LIS_MATRIX_BSR:
/*        err = lis_symbolic_fact_bsr(solver,precon);*/
/*        if( err ) return err;*/
/*        err = lis_numerical_fact_bsr(solver,precon);*/
/*        if( err ) return err;*/
/*        lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_bsr;*/
/*        lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_bsr;*/
/*        break;*/
        err = LIS_ERR_NOT_IMPLEMENTED;
		return err;
	case LIS_MATRIX_VBR:
/*        err = lis_symbolic_fact_vbr(solver,precon);*/
/*        if( err ) return err;*/
/*        err = lis_numerical_fact_vbr(solver,precon);*/
/*        if( err ) return err;*/
/*        lis_psolve_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolve_iluk_vbr;*/
/*		lis_psolveh_xxx[LIS_PRECON_TYPE_ILU]  = lis_psolveh_iluk_vbr;*/
/*        break;*/
        err = LIS_ERR_NOT_IMPLEMENTED;
		return err;
	default:
/*        nothing should ever really happen here, as any undetermined matrix_type*/
/*        should have been handled in "psd_create"*/
		break;
	}

	LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_symbolic_fact_csr"
LIS_INT lis_symbolic_fact_csr(LIS_SOLVER solver, LIS_PRECON precon)
{
#ifdef _OPENMP
	LIS_INT err,row_err,get_err;
	LIS_INT	i,j,k;
	LIS_INT	n,levfill;
	LIS_INT	col,ip,it,jpiv,incl,incu,jmin,kmin;
	LIS_INT	*levls,*jbuf,*iw,**ulvl;
	LIS_INT	is,ie,my_rank,nprocs;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON_ROW_SOURCE *rows,*row;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	levfill = solver->options[LIS_OPTIONS_FILL];
	nprocs = lis_omp_blocks(n,omp_get_max_threads());

	L = U = NULL;
	D = NULL;
	ulvl = NULL;
	levls = jbuf = iw = NULL;


	err = lis_matrix_ilu_create(n,1,&L);
	if( err ) goto setup_fail;
	err = lis_matrix_ilu_create(n,1,&U);
	if( err ) goto setup_fail;
	err = lis_matrix_ilu_setCR(L);
	if( err ) goto setup_fail;
	err = lis_matrix_ilu_setCR(U);
	if( err ) goto setup_fail;
	err = lis_vector_duplicate(A,&D);
	if( err )
	{
		goto setup_fail;
	}


	ulvl   = (LIS_INT **)lis_malloc(n*sizeof(LIS_INT *),"lis_symbolic_fact_csr::ulvl");
	if( ulvl==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}
	memset(
		ulvl,
		0,
		n*sizeof(LIS_INT *));

	/* Each block owns [is,ie) in both work arrays.  Lower/upper
	 * positions are block-local, but factor column indices stay global. */
	levls   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_symbolic_fact_csr::levls");
	if( levls==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}
	jbuf   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_symbolic_fact_csr::jbuf");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}
	iw   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_symbolic_fact_csr::iw");
	if( iw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}

	rows =
		(LIS_PRECON_ROW_SOURCE *)lis_malloc(
			nprocs*sizeof(LIS_PRECON_ROW_SOURCE),
			"lis_symbolic_fact_csr::rows");

	if( rows==NULL )
	{
		LIS_SETERR_MEM(
			nprocs*sizeof(LIS_PRECON_ROW_SOURCE));

		lis_free2(
			3,
			levls,
			jbuf,
			iw);

		lis_free(ulvl);

		lis_matrix_ilu_destroy(L);
		lis_matrix_ilu_destroy(U);
		lis_vector_destroy(D);

		return LIS_OUT_OF_MEMORY;
	}

	for(j=0;j<nprocs;j++)
	{
		err = lis_precon_row_source_init(
			A,
			&rows[j]);

		if( err )
		{
			for(k=0;k<j;k++)
			{
				lis_precon_row_source_destroy(
					&rows[k]);
			}

			lis_free(rows);

			lis_free2(
				3,
				levls,
				jbuf,
				iw);

			lis_free(ulvl);

			lis_matrix_ilu_destroy(L);
			lis_matrix_ilu_destroy(U);
			lis_vector_destroy(D);

			return err;
		}
	}

	row_err = LIS_SUCCESS;

	/* Logical blocks do not depend on the number of workers granted. */
	#pragma omp parallel for schedule(static) private(i,j,k,is,ie,my_rank,incl,incu,col,jpiv,it,ip,kmin,jmin,get_err,row)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		get_err = LIS_SUCCESS;
		row = &rows[my_rank];
		LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);

		for(i=is;i<ie;i++) iw[i]=-1;

		for(i=is;i<ie;i++)
		{
			incl = 0;
			incu = i-is;

			get_err = LIS_SUCCESS;

			if( (A->matrix_type==LIS_MATRIX_USER || A->matrix_type==LIS_MATRIX_OPERATOR) )
			{
				#pragma omp critical(lis_precon_user_row_access)
				{
					get_err =
						lis_precon_row_source_get(
							row,
							i);

				}
			}
			else
			{
				get_err =
					lis_precon_row_source_get(
						row,
						i);

				if( get_err )
				{
					#pragma omp critical(lis_precon_row_error)
					{
						if( row_err==LIS_SUCCESS )
						{
							row_err = get_err;
						}
					}
				}
			}

			if( get_err )
			{
				break;
			}

			for(j=0;j<row->nnz;j++)
			{
				col = row->index[j];

				if(
					col<is
					||
					col>=ie)
				{
					continue;
				}

				if(col!=i && iw[col]!=-1) { get_err=LIS_ERR_ILL_ARG; break; }
				if( col<i )
				{
					jbuf[is+incl] = col;
					levls[is+incl] = 0;
					iw[col] = incl++;
				}
				else if( col>i )
				{
					jbuf[is+incu] = col;
					levls[is+incu] = 0;
					iw[col] = incu++;
				}
			}


			if(get_err) break;
			jpiv = -1;
			while( ++jpiv < incl )
			{
				k = jbuf[is+jpiv];
				kmin = k;
				jmin = jpiv;
				for(j=jpiv+1;j<incl;j++)
				{
					if( jbuf[is+j]<kmin )
					{
						kmin = jbuf[is+j];
						jmin = j;
					}
				}

				if( jmin!=jpiv )
				{
					jbuf[is+jpiv] = kmin;
					jbuf[is+jmin] = k;
					iw[kmin] = jpiv;
					iw[k] = jmin;
					j = levls[is+jpiv];
					levls[is+jpiv] = levls[is+jmin];
					levls[is+jmin] = j;
					k = kmin;
				}

				for(j=0;j<U->nnz[k];j++)
				{
					col = U->index[k][j];
					it = ulvl[k][j] + levls[is+jpiv]+1;
					if( it > levfill ) continue;
					ip = iw[col];
					if( ip==-1 )
					{
						if( col < i )
						{
							jbuf[is+incl] = col;
							levls[is+incl] = it;
							iw[col] = incl++;
						}
						else if( col > i )
						{
							jbuf[is+incu] = col;
							levls[is+incu] = it;
							iw[col] = incu++;
						}
					}
					else
					{
						levls[is+ip] = _min(levls[is+ip],it);
					}
				}
			}
			for(j=0;j<incl;j++) iw[jbuf[is+j]] = -1;
			for(j=i-is;j<incu;j++) iw[jbuf[is+j]] = -1;

			L->nnz[i] = incl;
			if( incl > 0 )
			{
				L->index[i] = (LIS_INT *)malloc(incl*sizeof(LIS_INT));
				L->value[i] = (LIS_SCALAR *)malloc(incl*sizeof(LIS_SCALAR));
				if(!L->index[i] || !L->value[i]) { get_err=LIS_OUT_OF_MEMORY; break; }
				memcpy(L->index[i],&jbuf[is],incl*sizeof(LIS_INT));
			}

			k = incu-(i-is);
			U->nnz[i] = k;
			if( k > 0 )
			{
				U->index[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
				U->value[i] = (LIS_SCALAR *)malloc(k*sizeof(LIS_SCALAR));
				ulvl[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
				if(!U->index[i] || !U->value[i] || !ulvl[i]) { get_err=LIS_OUT_OF_MEMORY; break; }
				memcpy(U->index[i],&jbuf[i],k*sizeof(LIS_INT));
				memcpy(ulvl[i],&levls[i],k*sizeof(LIS_INT));
			}
		}
		if(get_err)
		{
			#pragma omp critical(lis_precon_row_error)
			if(row_err==LIS_SUCCESS) row_err=get_err;
		}
	}

	for(j=0;j<nprocs;j++)
	{
		lis_precon_row_source_destroy(
			&rows[j]);
	}

	lis_free(rows);

	if( row_err )
	{
		for(i=0;i<n;i++)
		{
			if( ulvl[i]!=NULL )
			{
				free(ulvl[i]);
			}
		}

		lis_free(ulvl);

		lis_free2(
			3,
			levls,
			jbuf,
			iw);

		lis_matrix_ilu_destroy(L);
		lis_matrix_ilu_destroy(U);
		lis_vector_destroy(D);

		return row_err;
	}

	L->factor_blocks = U->factor_blocks = nprocs;
	precon->L  = L;
	precon->U  = U;
	precon->D  = D;

	lis_free2(3,levls,jbuf,iw);
	for(i=0;i<n-1;i++)
	{
		if(U->nnz[i]) free(ulvl[i]);
	}
	lis_free(ulvl);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
setup_fail:
	if(ulvl) for(i=0;i<n;i++) free(ulvl[i]);
	lis_free(ulvl);
	lis_free2(3,levls,jbuf,iw);
	lis_matrix_ilu_destroy(L);
	lis_matrix_ilu_destroy(U);
	lis_vector_destroy(D);
	return err;
#else
	LIS_INT err,get_err;
	LIS_INT	i,j,k;
	LIS_INT	n,levfill;
	LIS_INT	col,ip,it,jpiv,incl,incu,jmin,kmin;
	LIS_INT	*levls,*jbuf,*iw,**ulvl;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON_ROW_SOURCE row;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	levfill = solver->options[LIS_OPTIONS_FILL];

	L      = NULL;
	U      = NULL;
	D      = NULL;


	err = lis_matrix_ilu_create(n,1,&L);
	if( err ) return err;
	err = lis_matrix_ilu_create(n,1,&U);
	if( err ) return err;
	err = lis_matrix_ilu_setCR(L);
	if( err ) return err;
	err = lis_matrix_ilu_setCR(U);
	if( err ) return err;
	err = lis_vector_duplicate(A,&D);
	if( err )
	{
		return err;
	}


	ulvl   = (LIS_INT **)lis_malloc(n*sizeof(LIS_INT *),"lis_symbolic_fact_csr::ulvl");
	if( ulvl==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	memset(
		ulvl,
		0,
		n*sizeof(LIS_INT *));

	levls   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_symbolic_fact_csr::levls");
	if( levls==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	jbuf   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_symbolic_fact_csr::jbuf");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	iw   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_symbolic_fact_csr::iw");
	if( iw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}

	err = lis_precon_row_source_init(
		A,
		&row);

	if( err )
	{
		lis_free2(
			3,
			levls,
			jbuf,
			iw);

		lis_free(ulvl);

		lis_matrix_ilu_destroy(L);
		lis_matrix_ilu_destroy(U);
		lis_vector_destroy(D);

		return err;
	}

	for(i=0;i<n;i++) iw[i]=-1;

	for(i=0;i<n;i++)
	{
		incl = 0;
		incu = i;

		get_err =
			lis_precon_row_source_get(
				&row,
				i);

		if( get_err )
		{
			lis_precon_row_source_destroy(
				&row);

			for(k=0;k<n;k++)
			{
				if( ulvl[k]!=NULL )
				{
					free(ulvl[k]);
				}
			}

			lis_free(ulvl);

			lis_free2(
				3,
				levls,
				jbuf,
				iw);

			lis_matrix_ilu_destroy(L);
			lis_matrix_ilu_destroy(U);
			lis_vector_destroy(D);

			return get_err;
		}

		for(j=0;j<row.nnz;j++)
		{
			col = row.index[j];

			#ifdef USE_MPI
				if( col>=n ) continue;
			#endif

			if( col<i )
			{
				jbuf[incl] = col;
				levls[incl] = 0;
				iw[col] = incl++;
			}
			else if( col>i )
			{
				jbuf[incu] = col;
				levls[incu] = 0;
				iw[col] = incu++;
			}
		}


		jpiv = -1;
		while( ++jpiv < incl )
		{
			k = jbuf[jpiv];
			kmin = k;
			jmin = jpiv;
			for(j=jpiv+1;j<incl;j++)
			{
				if( jbuf[j]<kmin )
				{
					kmin = jbuf[j];
					jmin = j;
				}
			}

			if( jmin!=jpiv )
			{
				jbuf[jpiv] = kmin;
				jbuf[jmin] = k;
				iw[kmin] = jpiv;
				iw[k] = jmin;
				j = levls[jpiv];
				levls[jpiv] = levls[jmin];
				levls[jmin] = j;
				k = kmin;
			}

			for(j=0;j<U->nnz[k];j++)
			{
				col = U->index[k][j];
				it = ulvl[k][j] + levls[jpiv]+1;
				if( it > levfill ) continue;
				ip = iw[col];
				if( ip==-1 )
				{
					if( col < i )
					{
						jbuf[incl] = col;
						levls[incl] = it;
						iw[col] = incl++;
					}
					else if( col > i )
					{
						jbuf[incu] = col;
						levls[incu] = it;
						iw[col] = incu++;
					}
				}
				else
				{
					levls[ip] = _min(levls[ip],it);
				}
			}
		}
		for(j=0;j<incl;j++) iw[jbuf[j]] = -1;
		for(j=i;j<incu;j++) iw[jbuf[j]] = -1;

		L->nnz[i] = incl;
		if( incl > 0 )
		{
			L->index[i] = (LIS_INT *)malloc(incl*sizeof(LIS_INT));
			L->value[i] = (LIS_SCALAR *)malloc(incl*sizeof(LIS_SCALAR));
			memcpy(L->index[i],jbuf,incl*sizeof(LIS_INT));
		}

		k = incu-i;
		U->nnz[i] = k;
		if( k > 0 )
		{
			U->index[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
			U->value[i] = (LIS_SCALAR *)malloc(k*sizeof(LIS_SCALAR));
			ulvl[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
			memcpy(U->index[i],jbuf+i,k*sizeof(LIS_INT));
			memcpy(ulvl[i],levls+i,k*sizeof(LIS_INT));
		}
	}

	lis_precon_row_source_destroy(
		&row);

	precon->L  = L;
	precon->U  = U;
	precon->D  = D;

	lis_free2(3,levls,jbuf,iw);
	for(i=0;i<n-1;i++)
	{
		if(U->nnz[i]) free(ulvl[i]);
	}
	lis_free(ulvl);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_numerical_fact_csr"
LIS_INT lis_numerical_fact_csr(LIS_SOLVER solver, LIS_PRECON precon)
{
#ifdef _OPENMP
	LIS_INT i,j,k,err,row_err,get_err;
	LIS_INT n;
	LIS_REAL pivot_tol,row_scale,rt;
	LIS_INT	col,jpos,jrow;
	LIS_INT	*jw;
	LIS_INT	is,ie,my_rank,nprocs;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON_ROW_SOURCE *rows,*row;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	pivot_tol = solver->params[
	    LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];

	err = lis_precon_check_ilu_pivot_tol(
	    A,pivot_tol);
	if( err ) return err;
	nprocs = lis_omp_blocks(n,omp_get_max_threads());

	L = precon->L;
	U = precon->U;
	if(L->factor_blocks>0) nprocs=L->factor_blocks;
	D = precon->D;


	jw   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_numerical_fact_csr::jw");
	if( jw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}

	rows =
		(LIS_PRECON_ROW_SOURCE *)lis_malloc(
			nprocs*sizeof(LIS_PRECON_ROW_SOURCE),
			"lis_numerical_fact_csr::rows");

	if( rows==NULL )
	{
		LIS_SETERR_MEM(
			nprocs*sizeof(LIS_PRECON_ROW_SOURCE));

		lis_free(jw);

		return LIS_OUT_OF_MEMORY;
	}

	for(j=0;j<nprocs;j++)
	{
		err = lis_precon_row_source_init(
			A,
			&rows[j]);

		if( err )
		{
			for(k=0;k<j;k++)
			{
				lis_precon_row_source_destroy(
					&rows[k]);
			}

			lis_free(rows);
			lis_free(jw);

			return err;
		}
	}

	row_err = LIS_SUCCESS;

	#pragma omp parallel for schedule(static) private(i,j,k,is,ie,my_rank,col,jpos,jrow,row_scale,get_err,row,rt)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		row = &rows[my_rank];
		LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);

		for(i=is;i<ie;i++) jw[i] = -1;


		for(i=is;i<ie;i++)
		{
			for(j=0;j<L->nnz[i];j++)
			{
				col = L->index[i][j];
				jw[col] = j;
				L->value[i][j] = 0;
			}

			jw[i] = i;
			D->value[i] = 0;

			for(j=0;j<U->nnz[i];j++)
			{
				col = U->index[i][j];
				jw[col] = j;
				U->value[i][j] = 0;
			}

			get_err = LIS_SUCCESS;

			if( (A->matrix_type==LIS_MATRIX_USER || A->matrix_type==LIS_MATRIX_OPERATOR) )
			{
				#pragma omp critical(lis_precon_user_row_access)
				{
					get_err =
						lis_precon_row_source_get(
							row,
							i);

					if(
						get_err
						&&
						row_err==LIS_SUCCESS)
					{
						row_err = get_err;
					}
				}
			}
			else
			{
				get_err =
					lis_precon_row_source_get(
						row,
						i);

				if( get_err )
				{
					#pragma omp critical(lis_precon_row_error)
					{
						if( row_err==LIS_SUCCESS )
						{
							row_err = get_err;
						}
					}
				}
			}

			if( get_err )
			{
				break;
			}

			row_scale = 0.0;

			for(j=0;j<row->nnz;j++)
			{
				col = row->index[j];

				if( pivot_tol>0.0 )
				{
					rt = fabs(
						row->value[j]);

					if( rt>row_scale )
					{
						row_scale = rt;
					}
				}

				if(
					col<is
					||
					col>=ie)
				{
					continue;
				}

				jpos = jw[col];

				/* Only frozen ILUT may omit entries present in A. */
				if( jpos==-1 )
				{
					if( precon->precon_type==LIS_PRECON_TYPE_ILUT )
						continue;
					get_err=LIS_ERR_ILL_ARG;
					#pragma omp critical(lis_precon_row_error)
					{
						if( row_err==LIS_SUCCESS ) row_err=get_err;
					}
					break;
				}

				if( col<i )
				{
					L->value[i][jpos] =
						row->value[j];
				}
				else if( col==i )
				{
					D->value[i] =
						row->value[j];
				}
				else
				{
					U->value[i][jpos] =
						row->value[j];
				}
			}


			if( get_err ) break;

			for(j=0;j<L->nnz[i];j++)
			{
				jrow = L->index[i][j];
				L->value[i][j] *= D->value[jrow];

				for(k=0;k<U->nnz[jrow];k++)
				{
					col = U->index[jrow][k];
					jpos = jw[col];
					if( jpos==-1 ) continue;
					if( col<i )
					{
						L->value[i][jpos] -= L->value[i][j] * U->value[jrow][k];
					}
					else if( col==i )
					{
						D->value[i] -= L->value[i][j] * U->value[jrow][k];
					}
					else
					{
						U->value[i][jpos] -= L->value[i][j] * U->value[jrow][k];
					}
				}
			}

			for(j=0;j<L->nnz[i];j++)
			{
				col = L->index[i][j];
				jw[col] = -1;
			}
			jw[i] = -1;
			for(j=0;j<U->nnz[i];j++)
			{
				col = U->index[i][j];
				jw[col] = -1;
			}
			if( pivot_tol>0.0 )
			{
			    row_scale = row_scale;
			    D->value[i] =
			        lis_precon_regularize_ilu_pivot(
			            D->value[i],
			            row_scale,
			            pivot_tol);
			}
			D->value[i] = 1.0 / D->value[i];
		}
	}
	for(j=0;j<nprocs;j++)
	{
		lis_precon_row_source_destroy(
			&rows[j]);
	}

	lis_free(rows);

	if( row_err )
	{
		lis_free(jw);

		return row_err;
	}

	lis_free(jw);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT i,j,k,err,get_err;
	LIS_INT n;
	LIS_REAL pivot_tol,row_scale,rt;
	LIS_INT	col,jpos,jrow;
	LIS_INT	*jw;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON_ROW_SOURCE row;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	pivot_tol = solver->params[
	    LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];

	err = lis_precon_check_ilu_pivot_tol(
	    A,pivot_tol);
	if( err ) return err;

	L = precon->L;
	U = precon->U;
	D = precon->D;


	jw   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_numerical_fact_csr::jw");
	if( jw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}


	err =
		lis_precon_row_source_init(
			A,
			&row);

	if( err )
	{
		lis_free(jw);

		return err;
	}

	for(i=0;i<n;i++) jw[i] = -1;

	for(i=0;i<n;i++)
	{
		for(j=0;j<L->nnz[i];j++)
		{
			col = L->index[i][j];
			jw[col] = j;
			L->value[i][j] = 0;
		}

		jw[i] = i;
		D->value[i] = 0;

		for(j=0;j<U->nnz[i];j++)
		{
			col = U->index[i][j];
			jw[col] = j;
			U->value[i][j] = 0;
		}

		get_err =
			lis_precon_row_source_get(
				&row,
				i);

		if( get_err )
		{
			lis_precon_row_source_destroy(
				&row);

			lis_free(jw);

			return get_err;
		}

		row_scale = 0.0;

		for(j=0;j<row.nnz;j++)
		{
			col = row.index[j];

			if( pivot_tol>0.0 )
			{
				rt = fabs(
					row.value[j]);

				if( rt>row_scale )
				{
					row_scale = rt;
				}
			}

			#ifdef USE_MPI
				if( col>=n ) continue;
			#endif

			jpos = jw[col];

			/* Only frozen ILUT may omit entries present in A. */
			if( jpos==-1 )
			{
				if( precon->precon_type==LIS_PRECON_TYPE_ILUT )
					continue;
				lis_precon_row_source_destroy(&row);
				lis_free(jw);
				return LIS_ERR_ILL_ARG;
			}

			if( col<i )
			{
				L->value[i][jpos] =
					row.value[j];
			}
			else if( col==i )
			{
				D->value[i] =
					row.value[j];
			}
			else
			{
				U->value[i][jpos] =
					row.value[j];
			}
		}


		for(j=0;j<L->nnz[i];j++)
		{
			jrow = L->index[i][j];
			L->value[i][j] *= D->value[jrow];

			for(k=0;k<U->nnz[jrow];k++)
			{
				col = U->index[jrow][k];
				jpos = jw[col];
				if( jpos==-1 ) continue;
				if( col<i )
				{
					L->value[i][jpos] -= L->value[i][j] * U->value[jrow][k];
				}
				else if( col==i )
				{
					D->value[i] -= L->value[i][j] * U->value[jrow][k];
				}
				else
				{
					U->value[i][jpos] -= L->value[i][j] * U->value[jrow][k];
				}
			}
		}

		for(j=0;j<L->nnz[i];j++)
		{
			col = L->index[i][j];
			jw[col] = -1;
		}
		jw[i] = -1;
		for(j=0;j<U->nnz[i];j++)
		{
			col = U->index[i][j];
			jw[col] = -1;
		}
		if( pivot_tol>0.0 )
		{
		    row_scale = row_scale;
		    D->value[i] =
		        lis_precon_regularize_ilu_pivot(
		            D->value[i],
		            row_scale,
		            pivot_tol);
		}
		D->value[i] = 1.0 / D->value[i];
	}
	lis_precon_row_source_destroy(
		&row);

	lis_free(jw);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_psolve_iluk_csr"
LIS_INT lis_psolve_iluk_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
#ifdef _OPENMP
	LIS_INT i,j,jj,n;
	LIS_INT is,ie,my_rank,nprocs;
	LIS_SCALAR *x;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON precon;
	LIS_QUAD_DECLAR;
	#ifdef USE_QUAD_PRECISION
		LIS_SCALAR *xl;
	#endif

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;

#ifdef USE_QUAD_PRECISION
	if( precon->half!=NULL &&
		B->precision==LIS_PRECISION_DEFAULT )
#else
	if( precon->half!=NULL )
#endif
	{
		return lis_half_ilu_psolve(
			solver,
			B,
			X);
	}

	L = precon->L;
	U = precon->U;
	D = precon->D;
	x = X->value;
	#ifdef USE_QUAD_PRECISION
		xl = X->value_lo;
	#endif
	n = solver->A->n;
	/* Use the logical block count saved during factor construction. */
	nprocs = L->factor_blocks>0 ? L->factor_blocks : omp_get_max_threads();

	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			lis_vector_copy(B,X);
			#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank)
			for(my_rank=0;my_rank<nprocs;my_rank++)
			{
				LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);

				for(i=is;i<ie;i++)
				{
					for(j=0;j<L->nnz[i];j++)
					{
						jj     = L->index[i][j];
						x[i] -= L->value[i][j] * x[jj];
					}
				}
				for(i=ie-1;i>=is;i--)
				{
					for(j=0;j<U->nnz[i];j++)
					{
						jj = U->index[i][j];
						x[i] -= U->value[i][j] * x[jj];
					}
					x[i] = D->value[i]*x[i];
				}
			}
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			lis_vector_copyex_mm(B,X);
			#ifndef USE_SSE2
				#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
			#else
				#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
			#endif
			for(my_rank=0;my_rank<nprocs;my_rank++)
			{
				LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);

				for(i=is;i<ie;i++)
				{
					for(j=0;j<L->nnz[i];j++)
					{
						jj     = L->index[i][j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-L->value[i][j]);
						#else
							LIS_QUAD_FMAD_SSE2(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-L->value[i][j]);
						#endif
/*						x[i] -= L->value[i][j] * x[jj];*/
					}
				}
				for(i=ie-1;i>=is;i--)
				{
					for(j=0;j<U->nnz[i];j++)
					{
						jj = U->index[i][j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-U->value[i][j]);
						#else
							LIS_QUAD_FMAD_SSE2(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-U->value[i][j]);
						#endif
/*						x[i] -= U->value[i][j] * x[jj];*/
					}
					#ifndef USE_SSE2
						LIS_QUAD_MULD(x[i],xl[i],x[i],xl[i],D->value[i]);
					#else
						LIS_QUAD_MULD_SSE2(x[i],xl[i],x[i],xl[i],D->value[i]);
					#endif
/*					x[i] = D->value[i]*x[i];*/
				}
			}
		}
	#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT i,j,jj,n;
	LIS_SCALAR *b,*x;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON precon;
	LIS_QUAD_DECLAR;
	#ifdef USE_QUAD_PRECISION
		LIS_SCALAR *xl;
	#endif

	/*
	 *  LUx = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;

#ifdef USE_QUAD_PRECISION
	if( precon->half!=NULL &&
		B->precision==LIS_PRECISION_DEFAULT )
#else
	if( precon->half!=NULL )
#endif
	{
		return lis_half_ilu_psolve(
			solver,
			B,
			X);
	}

	L = precon->L;
	U = precon->U;
	D = precon->D;
	b = B->value;
	x = X->value;
	#ifdef USE_QUAD_PRECISION
		xl = X->value_lo;
	#endif
	n = solver->A->n;

	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			lis_vector_copy(B,X);
			for(i=0; i<n; i++)
			{
				for(j=0;j<L->nnz[i];j++)
				{
					jj     = L->index[i][j];
					x[i] -= L->value[i][j] * x[jj];
				}
			}
			for(i=n-1; i>=0; i--)
			{
				for(j=0;j<U->nnz[i];j++)
				{
					jj = U->index[i][j];
					x[i] -= U->value[i][j] * x[jj];
				}
				x[i] = D->value[i]*x[i];
			}
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			lis_vector_copy(B,X);
			for(i=0; i<n; i++)
			{
				for(j=0;j<L->nnz[i];j++)
				{
					jj     = L->index[i][j];
					#ifndef USE_SSE2
						LIS_QUAD_FMAD(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-L->value[i][j]);
					#else
						LIS_QUAD_FMAD_SSE2(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-L->value[i][j]);
					#endif
/*					x[i] -= L->value[i][j] * x[jj];*/
				}
			}
			for(i=n-1; i>=0; i--)
			{
				for(j=0;j<U->nnz[i];j++)
				{
					jj = U->index[i][j];
					#ifndef USE_SSE2
						LIS_QUAD_FMAD(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-U->value[i][j]);
					#else
						LIS_QUAD_FMAD_SSE2(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-U->value[i][j]);
					#endif
/*					x[i] -= U->value[i][j] * x[jj];*/
				}
				#ifndef USE_SSE2
					LIS_QUAD_MULD(x[i],xl[i],x[i],xl[i],D->value[i]);
				#else
					LIS_QUAD_MULD_SSE2(x[i],xl[i],x[i],xl[i],D->value[i]);
				#endif
/*				x[i] = D->value[i]*x[i];*/
			}
		}
	#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_psolveh_iluk_csr"
LIS_INT lis_psolveh_iluk_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
#ifdef _OPENMP
	LIS_INT i,j,jj,n;
	LIS_INT is,ie,my_rank,nprocs;
	LIS_SCALAR *x;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON precon;
	LIS_QUAD_DECLAR;
	#ifdef USE_QUAD_PRECISION
		LIS_SCALAR *xl;
	#endif

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;

#ifdef USE_QUAD_PRECISION
	if( precon->half!=NULL &&
		B->precision==LIS_PRECISION_DEFAULT )
#else
	if( precon->half!=NULL )
#endif
	{
		return lis_half_ilu_psolveh(
			solver,
			B,
			X);
	}

	L = precon->L;
	U = precon->U;
	D = precon->D;
	x = X->value;
	#ifdef USE_QUAD_PRECISION
		xl = X->value_lo;
	#endif
	n = solver->A->n;
	/* Use the logical block count saved during factor construction. */
	nprocs = L->factor_blocks>0 ? L->factor_blocks : omp_get_max_threads();

	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			lis_vector_copy(B,X);
			#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank)
			for(my_rank=0;my_rank<nprocs;my_rank++)
			{
				LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);

				for(i=is;i<ie;i++)
				{
					x[i] = D->value[i]*x[i];
					for(j=0;j<U->nnz[i];j++)
					{
						jj     = U->index[i][j];
						x[jj] -= conj(U->value[i][j]) * x[i];
					}
				}
				for(i=ie-1;i>=is;i--)
				{
					for(j=0;j<L->nnz[i];j++)
					{
						jj     = L->index[i][j];
						x[jj] -= conj(L->value[i][j]) * x[i];
					}
				}
			}
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			lis_vector_copyex_mm(B,X);
			#ifndef USE_SSE2
				#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
			#else
				#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
			#endif
			for(my_rank=0;my_rank<nprocs;my_rank++)
			{
				LIS_GET_OMP_BLOCK(my_rank,nprocs,n,is,ie);

				for(i=is;i<ie;i++)
				{
					#ifndef USE_SSE2
			 			LIS_QUAD_MULD(x[i],xl[i],x[i],xl[i],conj(D->value[i]));
					#else
						LIS_QUAD_MULD_SSE2(x[i],xl[i],x[i],xl[i],conj(D->value[i]));
					#endif
/*					x[i] = conj(D->value[i])*x[i];*/
					for(j=0;j<U->nnz[i];j++)
					{
						jj     = U->index[i][j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(U->value[i][j]));
						#else
							LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(U->value[i][j]));
						#endif
/*						x[jj] -= U->value[i][j] * x[i];*/
					}
				}
				for(i=ie-1;i>=is;i--)
				{
					for(j=0;j<L->nnz[i];j++)
					{
						jj     = L->index[i][j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-L->value[i][j]);
						#else
							LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-L->value[i][j]);
						#endif
/*						x[jj] -= L->value[i][j] * x[i];*/
					}
				}
			}
		}
	#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT i,j,jj,n;
	LIS_SCALAR *b,*x;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;
	LIS_PRECON precon;
	LIS_QUAD_DECLAR;
	#ifdef USE_QUAD_PRECISION
		LIS_SCALAR *xl;
	#endif


	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;

#ifdef USE_QUAD_PRECISION
	if( precon->half!=NULL &&
		B->precision==LIS_PRECISION_DEFAULT )
#else
	if( precon->half!=NULL )
#endif
	{
		return lis_half_ilu_psolveh(
			solver,
			B,
			X);
	}

	L = precon->L;
	U = precon->U;
	D = precon->D;
	b = B->value;
	x = X->value;
	#ifdef USE_QUAD_PRECISION
		xl = X->value_lo;
	#endif
	n = solver->A->n;

	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			lis_vector_copy(B,X);
			for(i=0; i<n; i++)
			{
				x[i] = conj(D->value[i])*x[i];
				for(j=0;j<U->nnz[i];j++)
				{
					jj     = U->index[i][j];
					x[jj] -= conj(U->value[i][j]) * x[i];
				}
			}
			for(i=n-1; i>=0; i--)
			{
				for(j=0;j<L->nnz[i];j++)
				{
					jj     = L->index[i][j];
					x[jj] -= conj(L->value[i][j]) * x[i];
				}
			}
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			lis_vector_copy(B,X);
			for(i=0; i<n; i++)
			{
				#ifndef USE_SSE2
					LIS_QUAD_MULD(x[i],xl[i],x[i],xl[i],conj(D->value[i]));
				#else
					LIS_QUAD_MULD_SSE2(x[i],xl[i],x[i],xl[i],conj(D->value[i]));
				#endif
/*				x[i] = conj(D->value[i]*x[i]);*/
				for(j=0;j<U->nnz[i];j++)
				{
					jj     = U->index[i][j];
					#ifndef USE_SSE2
						LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(U->value[i][j]));
					#else
						LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(U->value[i][j]));
					#endif
/*					x[jj] -= conj(U->value[i][j]) * x[i];*/
				}
			}
			for(i=n-1; i>=0; i--)
			{
				for(j=0;j<L->nnz[i];j++)
				{
					jj     = L->index[i][j];
					#ifndef USE_SSE2
						LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(L->value[i][j]));
					#else
						LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(L->value[i][j]));
					#endif
/*					x[jj] -= conj(L->value[i][j]) * x[i];*/
				}
			}
		}
	#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}


#undef __FUNC__
#define __FUNC__ "lis_symbolic_fact_bsr"
LIS_INT lis_symbolic_fact_bsr(LIS_SOLVER solver, LIS_PRECON precon)
{
#ifdef _OPENMP
	LIS_INT	err,row_err,get_err;
	LIS_INT	i,j,k,bnr,bs;
	LIS_INT	n,nr,levfill;
	LIS_INT	col,ip,it,jpiv,incl,incu,jmin,kmin;
	LIS_INT	*levls,*jbuf,*iw,**ulvl;
	LIS_INT	is,ie,my_rank,nprocs;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;
	bnr    = A->bnr;
	bs     = bnr*bnr;
	levfill = solver->options[LIS_OPTIONS_FILL];
	nprocs = omp_get_max_threads();

	L = U = NULL;
	D = NULL;
	ulvl = NULL;
	levls = jbuf = iw = NULL;


	err = lis_matrix_ilu_create(nr,bnr,&L);
	if( err ) goto setup_fail;
	err = lis_matrix_ilu_create(nr,bnr,&U);
	if( err ) goto setup_fail;
	err = lis_matrix_ilu_setCR(L);
	if( err ) goto setup_fail;
	err = lis_matrix_ilu_setCR(U);
	if( err ) goto setup_fail;
	err = lis_matrix_diag_duplicateM(A,&D);
	if( err )
	{
		goto setup_fail;
	}


	ulvl   = (LIS_INT **)lis_malloc(nr*sizeof(LIS_INT *),"lis_symbolic_fact_bsr::ulvl");
	if( ulvl==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}
	memset(ulvl,0,(size_t)nr*sizeof(*ulvl));
	/* Scratch positions are local to the block-row interval. */
	levls   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::levls");
	if( levls==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}
	jbuf   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::jbuf");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}
	iw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::iw");
	if( iw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		{ err=LIS_OUT_OF_MEMORY; goto setup_fail; }
	}

	row_err = LIS_SUCCESS;
	/* Logical blocks do not depend on the number of workers granted. */
	#pragma omp parallel for schedule(static) private(i,j,k,is,ie,my_rank,incl,incu,col,jpiv,it,ip,kmin,jmin,get_err)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		get_err = LIS_SUCCESS;
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);

		for(i=is;i<ie;i++) iw[i]=-1;

		for(i=is;i<ie;i++)
		{
			incl = 0;
			incu = i-is;

			for(j=A->bptr[i];j<A->bptr[i+1];j++)
			{
				col = A->bindex[j];
				#ifdef USE_MPI
					if( col>=nr ) continue;
				#endif
				if( col>=is && col<ie )
				{
					if(col!=i && iw[col]!=-1) { get_err=LIS_ERR_ILL_ARG; break; }
					if( col < i )
					{
						jbuf[is+incl] = col;
						levls[is+incl] = 0;
						iw[col] = incl++;
					}
					else if( col > i )
					{
						jbuf[is+incu] = col;
						levls[is+incu] = 0;
						iw[col] = incu++;
					}
				}
			}

			if(get_err) break;
			jpiv = -1;
			while( ++jpiv < incl )
			{
				k = jbuf[is+jpiv];
				kmin = k;
				jmin = jpiv;
				for(j=jpiv+1;j<incl;j++)
				{
					if( jbuf[is+j]<kmin )
					{
						kmin = jbuf[is+j];
						jmin = j;
					}
				}

				if( jmin!=jpiv )
				{
					jbuf[is+jpiv] = kmin;
					jbuf[is+jmin] = k;
					iw[kmin] = jpiv;
					iw[k] = jmin;
					j = levls[is+jpiv];
					levls[is+jpiv] = levls[is+jmin];
					levls[is+jmin] = j;
					k = kmin;
				}

				for(j=0;j<U->nnz[k];j++)
				{
					col = U->index[k][j];
					it = ulvl[k][j] + levls[is+jpiv]+1;
					if( it > levfill ) continue;
					ip = iw[col];
					if( ip==-1 )
					{
						if( col < i )
						{
							jbuf[is+incl] = col;
							levls[is+incl] = it;
							iw[col] = incl++;
						}
						else if( col > i )
						{
							jbuf[is+incu] = col;
							levls[is+incu] = it;
							iw[col] = incu++;
						}
					}
					else
					{
						levls[is+ip] = _min(levls[is+ip],it);
					}
				}
			}
			for(j=0;j<incl;j++) iw[jbuf[is+j]] = -1;
			for(j=i-is;j<incu;j++) iw[jbuf[is+j]] = -1;

			L->nnz[i] = incl;
			if( incl > 0 )
			{
				L->index[i] = (LIS_INT *)malloc(incl*sizeof(LIS_INT));
				L->value[i] = (LIS_SCALAR *)malloc(bs*incl*sizeof(LIS_SCALAR));
				if(!L->index[i] || !L->value[i]) { get_err=LIS_OUT_OF_MEMORY; break; }
				memcpy(L->index[i],&jbuf[is],incl*sizeof(LIS_INT));
			}

			k = incu-(i-is);
			U->nnz[i] = k;
			if( k > 0 )
			{
				U->index[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
				U->value[i] = (LIS_SCALAR *)malloc(bs*k*sizeof(LIS_SCALAR));
				ulvl[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
				if(!U->index[i] || !U->value[i] || !ulvl[i]) { get_err=LIS_OUT_OF_MEMORY; break; }
				memcpy(U->index[i],&jbuf[i],k*sizeof(LIS_INT));
				memcpy(ulvl[i],&levls[i],k*sizeof(LIS_INT));
			}
		}
		if(get_err)
		{
			#pragma omp critical(lis_precon_row_error)
			if(row_err==LIS_SUCCESS) row_err=get_err;
		}
	}

	if(row_err) { err=row_err; goto setup_fail; }
	L->factor_blocks = U->factor_blocks = nprocs;
	precon->L  = L;
	precon->U  = U;
	precon->WD  = D;

	lis_free2(3,levls,jbuf,iw);
	for(i=0;i<nr-1;i++)
	{
		if(U->nnz[i]) free(ulvl[i]);
	}
	lis_free(ulvl);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
setup_fail:
	if(ulvl) for(i=0;i<nr;i++) free(ulvl[i]);
	lis_free(ulvl);
	lis_free2(3,levls,jbuf,iw);
	lis_matrix_ilu_destroy(L);
	lis_matrix_ilu_destroy(U);
	lis_matrix_diag_destroy(D);
	return err;
#else
	LIS_INT	err;
	LIS_INT	i,j,k,bnr,bs;
	LIS_INT	n,nr,levfill;
	LIS_INT	col,ip,it,jpiv,incl,incu,jmin,kmin;
	LIS_INT	*levls,*jbuf,*iw,**ulvl;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;
	bnr    = A->bnr;
	bs     = bnr*bnr;
	levfill = solver->options[LIS_OPTIONS_FILL];

	L      = NULL;
	U      = NULL;


	err = lis_matrix_ilu_create(nr,bnr,&L);
	if( err ) return err;
	err = lis_matrix_ilu_create(nr,bnr,&U);
	if( err ) return err;
	err = lis_matrix_ilu_setCR(L);
	if( err ) return err;
	err = lis_matrix_ilu_setCR(U);
	if( err ) return err;
	err = lis_matrix_diag_duplicateM(A,&D);
	if( err )
	{
		return err;
	}


	ulvl   = (LIS_INT **)lis_malloc(nr*sizeof(LIS_INT *),"lis_symbolic_fact_bsr::ulvl");
	if( ulvl==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	levls   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::levls");
	if( levls==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	jbuf   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::jbuf");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	iw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::iw");
	if( iw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}

	for(i=0;i<nr;i++) iw[i]=-1;

	for(i=0;i<nr;i++)
	{
		incl = 0;
		incu = i;

		for(j=A->bptr[i];j<A->bptr[i+1];j++)
		{
			col = A->bindex[j];
			#ifdef USE_MPI
				if( col>=nr ) continue;
			#endif
			if( col < i )
			{
				jbuf[incl] = col;
				levls[incl] = 0;
				iw[col] = incl++;
			}
			else if( col > i )
			{
				jbuf[incu] = col;
				levls[incu] = 0;
				iw[col] = incu++;
			}
		}

		jpiv = -1;
		while( ++jpiv < incl )
		{
			k = jbuf[jpiv];
			kmin = k;
			jmin = jpiv;
			for(j=jpiv+1;j<incl;j++)
			{
				if( jbuf[j]<kmin )
				{
					kmin = jbuf[j];
					jmin = j;
				}
			}

			if( jmin!=jpiv )
			{
				jbuf[jpiv] = kmin;
				jbuf[jmin] = k;
				iw[kmin] = jpiv;
				iw[k] = jmin;
				j = levls[jpiv];
				levls[jpiv] = levls[jmin];
				levls[jmin] = j;
				k = kmin;
			}

			for(j=0;j<U->nnz[k];j++)
			{
				col = U->index[k][j];
				it = ulvl[k][j] + levls[jpiv]+1;
				if( it > levfill ) continue;
				ip = iw[col];
				if( ip==-1 )
				{
					if( col < i )
					{
						jbuf[incl] = col;
						levls[incl] = it;
						iw[col] = incl++;
					}
					else if( col > i )
					{
						jbuf[incu] = col;
						levls[incu] = it;
						iw[col] = incu++;
					}
				}
				else
				{
					levls[ip] = _min(levls[ip],it);
				}
			}
		}
		for(j=0;j<incl;j++) iw[jbuf[j]] = -1;
		for(j=i;j<incu;j++) iw[jbuf[j]] = -1;

		L->nnz[i] = incl;
		if( incl > 0 )
		{
			L->index[i] = (LIS_INT *)malloc(incl*sizeof(LIS_INT));
			L->value[i] = (LIS_SCALAR *)malloc(bs*incl*sizeof(LIS_SCALAR));
			memcpy(L->index[i],jbuf,incl*sizeof(LIS_INT));
		}

		k = incu-i;
		U->nnz[i] = k;
		if( k > 0 )
		{
			U->index[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
			U->value[i] = (LIS_SCALAR *)malloc(bs*k*sizeof(LIS_SCALAR));
			ulvl[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
			memcpy(U->index[i],jbuf+i,k*sizeof(LIS_INT));
			memcpy(ulvl[i],levls+i,k*sizeof(LIS_INT));
		}
	}

	precon->L  = L;
	precon->U  = U;
	precon->WD  = D;

	lis_free2(3,levls,jbuf,iw);
	for(i=0;i<nr-1;i++)
	{
		if(U->nnz[i]) free(ulvl[i]);
	}
	lis_free(ulvl);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}



#undef __FUNC__
#define __FUNC__ "lis_numerical_fact_bsr"
LIS_INT lis_numerical_fact_bsr(LIS_SOLVER solver, LIS_PRECON precon)
{
#ifdef _OPENMP
	LIS_INT	i,j,k,bnr,bs;
	LIS_INT	n,nr;
	LIS_INT	col,jpos,jrow;
	LIS_INT	*jw;
	LIS_INT	is,ie,my_rank,nprocs;
	LIS_SCALAR *buf,*bufs;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;
	bnr    = A->bnr;
	bs     = bnr*bnr;
	nprocs = omp_get_max_threads();

	L = precon->L;
	U = precon->U;
	if(L->factor_blocks>0) nprocs=L->factor_blocks;
	D = precon->WD;


	jw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_numerical_fact_bsr::jw");
	if( jw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	/* work space for one block of each thread */
	bufs = (LIS_SCALAR *)lis_malloc(nprocs*bs*sizeof(LIS_SCALAR),"lis_numerical_fact_bsr::bufs");
	if( bufs==NULL )
	{
		LIS_SETERR_MEM(nprocs*bs*sizeof(LIS_SCALAR));
		lis_free(jw);
		return LIS_OUT_OF_MEMORY;
	}

	#pragma omp parallel for schedule(static) private(i,j,k,is,ie,my_rank,col,jpos,jrow,buf)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);
		buf = &bufs[my_rank*bs];

		for(i=is;i<ie;i++) jw[i] = -1;


		for(i=is;i<ie;i++)
		{
			for(j=0;j<L->nnz[i];j++)
			{
				col = L->index[i][j];
				jw[col] = j;
				memset(&L->value[i][bs*j],0,bs*sizeof(LIS_SCALAR));
			}

			jw[i] = i;
			memset(&D->value[bs*i],0,bs*sizeof(LIS_SCALAR));

			for(j=0;j<U->nnz[i];j++)
			{
				col = U->index[i][j];
				jw[col] = j;
				memset(&U->value[i][bs*j],0,bs*sizeof(LIS_SCALAR));
			}

			for(j=A->bptr[i];j<A->bptr[i+1];j++)
			{
				col = A->bindex[j];
				#ifdef USE_MPI
					if( col>=nr ) continue;
				#endif
				if( col>=is && col<ie )
				{
					jpos = jw[col];
					if( col<i )
					{
						memcpy(&L->value[i][bs*jpos],&A->value[bs*j],bs*sizeof(LIS_SCALAR));
					}
					else if( col==i )
					{
						memcpy(&D->value[bs*i],&A->value[bs*j],bs*sizeof(LIS_SCALAR));
					}
					else
					{
						memcpy(&U->value[i][bs*jpos],&A->value[bs*j],bs*sizeof(LIS_SCALAR));
					}
				}
			}

			for(j=0;j<L->nnz[i];j++)
			{
				jrow = L->index[i][j];
				lis_array_matmat(bnr,&L->value[i][bs*j],&D->value[bs*jrow],buf,LIS_INS_VALUE);
				memcpy(&L->value[i][bs*j],buf,bs*sizeof(LIS_SCALAR));

				for(k=0;k<U->nnz[jrow];k++)
				{
					col = U->index[jrow][k];
					jpos = jw[col];
					if( jpos==-1 ) continue;
					if( col<i )
					{
						lis_array_matmat(bnr,&L->value[i][bs*j],&U->value[jrow][bs*k],&L->value[i][bs*jpos],LIS_SUB_VALUE);
					}
					else if( col==i )
					{
						lis_array_matmat(bnr,&L->value[i][bs*j],&U->value[jrow][bs*k],&D->value[bs*i],LIS_SUB_VALUE);
					}
					else
					{
						lis_array_matmat(bnr,&L->value[i][bs*j],&U->value[jrow][bs*k],&U->value[i][bs*jpos],LIS_SUB_VALUE);
					}
				}
			}

			for(j=0;j<L->nnz[i];j++)
			{
				col = L->index[i][j];
				jw[col] = -1;
			}
			jw[i] = -1;
			for(j=0;j<U->nnz[i];j++)
			{
				col = U->index[i][j];
				jw[col] = -1;
			}

			if( i==nr-1 )
			{
				switch(bnr)
				{
				case 2:
					if( n%2!=0 )
					{
						D->value[4*(nr-1)+3] = 1.0;
					}
					break;
				case 3:
					if( n%3==1 )
					{
						D->value[9*(nr-1)+4] = 1.0;
						D->value[9*(nr-1)+8] = 1.0;
					}
					else if( n%3==2 )
					{
						D->value[9*(nr-1)+8] = 1.0;
					}
					break;
				default:
					/* the padding of the last block */
					for(j=n%bnr;j>0&&j<bnr;j++)
					{
						D->value[bs*(nr-1)+j*(bnr+1)] = 1.0;
					}
					break;
				}
			}
			lis_array_ge(bnr,&D->value[bs*i]);
		}
	}
	lis_free2(2,jw,bufs);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT	i,j,k,bnr,bs;
	LIS_INT	n,nr;
	LIS_INT	col,jpos,jrow;
	LIS_INT	*jw;
	LIS_SCALAR *buf;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;
	bnr    = A->bnr;
	bs     = bnr*bnr;

	L = precon->L;
	U = precon->U;
	D = precon->WD;


	jw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_numerical_fact_bsr::jw");
	if( jw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	/* work space for one block */
	buf = (LIS_SCALAR *)lis_malloc(bs*sizeof(LIS_SCALAR),"lis_numerical_fact_bsr::buf");
	if( buf==NULL )
	{
		LIS_SETERR_MEM(bs*sizeof(LIS_SCALAR));
		lis_free(jw);
		return LIS_OUT_OF_MEMORY;
	}


	for(i=0;i<nr;i++) jw[i] = -1;

	for(i=0;i<nr;i++)
	{
		for(j=0;j<L->nnz[i];j++)
		{
			col = L->index[i][j];
			jw[col] = j;
			memset(&L->value[i][bs*j],0,bs*sizeof(LIS_SCALAR));
		}

		jw[i] = i;
		memset(&D->value[bs*i],0,bs*sizeof(LIS_SCALAR));

		for(j=0;j<U->nnz[i];j++)
		{
			col = U->index[i][j];
			jw[col] = j;
			memset(&U->value[i][bs*j],0,bs*sizeof(LIS_SCALAR));
		}

		for(j=A->bptr[i];j<A->bptr[i+1];j++)
		{
			col = A->bindex[j];
			#ifdef USE_MPI
				if( col>=nr ) continue;
			#endif
			jpos = jw[col];
			if( col<i )
			{
				memcpy(&L->value[i][bs*jpos],&A->value[bs*j],bs*sizeof(LIS_SCALAR));
			}
			else if( col==i )
			{
				memcpy(&D->value[bs*i],&A->value[bs*j],bs*sizeof(LIS_SCALAR));
			}
			else
			{
				memcpy(&U->value[i][bs*jpos],&A->value[bs*j],bs*sizeof(LIS_SCALAR));
			}
		}

		for(j=0;j<L->nnz[i];j++)
		{
			jrow = L->index[i][j];
			lis_array_matmat(bnr,&L->value[i][bs*j],&D->value[bs*jrow],buf,LIS_INS_VALUE);
			memcpy(&L->value[i][bs*j],buf,bs*sizeof(LIS_SCALAR));

			for(k=0;k<U->nnz[jrow];k++)
			{
				col = U->index[jrow][k];
				jpos = jw[col];
				if( jpos==-1 ) continue;
				if( col<i )
				{
					lis_array_matmat(bnr,&L->value[i][bs*j],&U->value[jrow][bs*k],&L->value[i][bs*jpos],LIS_SUB_VALUE);
				}
				else if( col==i )
				{
					lis_array_matmat(bnr,&L->value[i][bs*j],&U->value[jrow][bs*k],&D->value[bs*i],LIS_SUB_VALUE);
				}
				else
				{
					lis_array_matmat(bnr,&L->value[i][bs*j],&U->value[jrow][bs*k],&U->value[i][bs*jpos],LIS_SUB_VALUE);
				}
			}
		}

		for(j=0;j<L->nnz[i];j++)
		{
			col = L->index[i][j];
			jw[col] = -1;
		}
		jw[i] = -1;
		for(j=0;j<U->nnz[i];j++)
		{
			col = U->index[i][j];
			jw[col] = -1;
		}

		if( i==nr-1 )
		{
			switch(bnr)
			{
			case 2:
				if( n%2!=0 )
				{
					D->value[4*(nr-1)+3] = 1.0;
				}
				break;
			case 3:
				if( n%3==1 )
				{
					D->value[9*(nr-1)+4] = 1.0;
					D->value[9*(nr-1)+8] = 1.0;
				}
				else if( n%3==2 )
				{
					D->value[9*(nr-1)+8] = 1.0;
				}
				break;
			default:
				/* the padding of the last block */
				for(j=n%bnr;j>0&&j<bnr;j++)
				{
					D->value[bs*(nr-1)+j*(bnr+1)] = 1.0;
				}
				break;
			}
		}
		lis_array_ge(bnr,&D->value[bs*i]);
	}
	lis_free2(2,jw,buf);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}


#undef __FUNC__
#define __FUNC__ "lis_psolve_iluk_bsr"
LIS_INT lis_psolve_iluk_bsr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
#ifdef _OPENMP
	LIS_INT i,j,jj,nr,bnr,bs;
	LIS_INT is,ie,my_rank,nprocs;
	LIS_SCALAR *w,*ws;
	LIS_SCALAR *x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  LUx = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	x = X->value;
	nr = solver->A->nr;
	bnr = solver->A->bnr;
	bs  = bnr*bnr;
	nprocs = L->factor_blocks>0 ? L->factor_blocks : omp_get_max_threads();

	/* work space for one block of each thread */
	ws = (LIS_SCALAR *)lis_malloc(nprocs*bnr*sizeof(LIS_SCALAR),"lis_psolve_iluk_bsr::ws");
	if( ws==NULL )
	{
		LIS_SETERR_MEM(nprocs*bnr*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank,w)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);
		w = &ws[my_rank*bnr];

		for(i=is;i<ie;i++)
		{
			for(j=0;j<L->nnz[i];j++)
			{
				jj     = L->index[i][j];
				lis_array_matvec(bnr,&L->value[i][bs*j],&x[bnr*jj],&x[bnr*i],LIS_SUB_VALUE);
/*				x[bnr*i+0] -= L->value[i][bs*j+0]*x[bnr*jj+0] + L->value[i][bs*j+3]*x[bnr*jj+1] + L->value[i][bs*j+6]*x[bnr*jj+2];
				x[bnr*i+1] -= L->value[i][bs*j+1]*x[bnr*jj+0] + L->value[i][bs*j+4]*x[bnr*jj+1] + L->value[i][bs*j+7]*x[bnr*jj+2];
				x[bnr*i+2] -= L->value[i][bs*j+2]*x[bnr*jj+0] + L->value[i][bs*j+5]*x[bnr*jj+1] + L->value[i][bs*j+8]*x[bnr*jj+2];*/
			}
		}
		for(i=ie-1;i>=is;i--)
		{
			for(j=0;j<U->nnz[i];j++)
			{
				jj = U->index[i][j];
				lis_array_matvec(bnr,&U->value[i][bs*j],&x[bnr*jj],&x[bnr*i],LIS_SUB_VALUE);
/*				x[bnr*i+0] -= U->value[i][bs*j+0]*x[bnr*jj+0] + U->value[i][bs*j+3]*x[bnr*jj+1] + U->value[i][bs*j+6]*x[bnr*jj+2];
				x[bnr*i+1] -= U->value[i][bs*j+1]*x[bnr*jj+0] + U->value[i][bs*j+4]*x[bnr*jj+1] + U->value[i][bs*j+7]*x[bnr*jj+2];
				x[bnr*i+2] -= U->value[i][bs*j+2]*x[bnr*jj+0] + U->value[i][bs*j+5]*x[bnr*jj+1] + U->value[i][bs*j+8]*x[bnr*jj+2];*/
			}
/*			luinv(bnr,&D->value[bs*i],&x[bnr*i],w);
			memcpy(&x[bnr*i],w,bnr*sizeof(LIS_SCALAR));
			w[0] = D->value[bs*i+0]*x[bnr*i+0] + D->value[bs*i+3]*x[bnr*i+1] + D->value[bs*i+6]*x[bnr*i+2];
			w[1] = D->value[bs*i+1]*x[bnr*i+0] + D->value[bs*i+4]*x[bnr*i+1] + D->value[bs*i+7]*x[bnr*i+2];
			w[2] = D->value[bs*i+2]*x[bnr*i+0] + D->value[bs*i+5]*x[bnr*i+1] + D->value[bs*i+8]*x[bnr*i+2];
			x[bnr*i+0] = w[0];
			x[bnr*i+1] = w[1];
			x[bnr*i+2] = w[2];*/
			lis_array_matvec(bnr,&D->value[bs*i],&x[bnr*i],w,LIS_INS_VALUE);
			memcpy(&x[bnr*i],w,bnr*sizeof(LIS_SCALAR));
		}
	}
	lis_free(ws);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT i,j,jj,nr,bnr,bs;
	LIS_SCALAR *w;
	LIS_SCALAR *b,*x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  LUx = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	b = B->value;
	x = X->value;
	nr = solver->A->nr;
	bnr = solver->A->bnr;
	bs  = bnr*bnr;

	/* work space for one block */
	w = (LIS_SCALAR *)lis_malloc(bnr*sizeof(LIS_SCALAR),"lis_psolve_iluk_bsr::w");
	if( w==NULL )
	{
		LIS_SETERR_MEM(bnr*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	for(i=0; i<nr; i++)
	{
		for(j=0;j<L->nnz[i];j++)
		{
			jj     = L->index[i][j];
			lis_array_matvec(bnr,&L->value[i][bs*j],&x[bnr*jj],&x[bnr*i],LIS_SUB_VALUE);
		}
	}
	for(i=nr-1; i>=0; i--)
	{
		for(j=0;j<U->nnz[i];j++)
		{
			jj = U->index[i][j];
			lis_array_matvec(bnr,&U->value[i][bs*j],&x[bnr*jj],&x[bnr*i],LIS_SUB_VALUE);
		}
/*		luinv(bnr,&D->value[bs*i],&x[bnr*i],w);
		memcpy(&x[bnr*i],w,bnr*sizeof(LIS_SCALAR));*/
		lis_array_matvec(bnr,&D->value[bs*i],&x[bnr*i],w,LIS_INS_VALUE);
		memcpy(&x[bnr*i],w,bnr*sizeof(LIS_SCALAR));
	}
	lis_free(w);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_psolveh_iluk_bsr"
LIS_INT lis_psolveh_iluk_bsr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
#ifdef _OPENMP
	LIS_INT i,j,jj,nr,bnr,bs;
	LIS_INT is,ie,my_rank,nprocs;
	LIS_SCALAR *w,*ws;
	LIS_SCALAR *x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  LUx = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	x = X->value;
	nr = solver->A->nr;
	bnr = solver->A->bnr;
	bs  = bnr*bnr;
	nprocs = L->factor_blocks>0 ? L->factor_blocks : omp_get_max_threads();

	/* work space for one block of each thread */
	ws = (LIS_SCALAR *)lis_malloc(nprocs*bnr*sizeof(LIS_SCALAR),"lis_psolveh_iluk_bsr::ws");
	if( ws==NULL )
	{
		LIS_SETERR_MEM(nprocs*bnr*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	#pragma omp parallel for schedule(static) private(i,j,jj,is,ie,my_rank,w)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);
		w = &ws[my_rank*bnr];

		for(i=is;i<ie;i++)
		{
			lis_array_matvech(bnr,&D->value[bs*i],&x[bnr*i],w,LIS_INS_VALUE);
			memcpy(&x[bnr*i],w,bnr*sizeof(LIS_SCALAR));
			for(j=0;j<U->nnz[i];j++)
			{
				jj = U->index[i][j];
				lis_array_matvech(bnr,&U->value[i][bs*j],&x[bnr*i],&x[bnr*jj],LIS_SUB_VALUE);
			}
		}
		for(i=ie-1;i>=is;i--)
		{
			for(j=0;j<L->nnz[i];j++)
			{
				jj     = L->index[i][j];
				lis_array_matvech(bnr,&L->value[i][bs*j],&x[bnr*i],&x[bnr*jj],LIS_SUB_VALUE);
			}
		}
	}
	lis_free(ws);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT i,j,jj,nr,bnr,bs;
	LIS_SCALAR *w;
	LIS_SCALAR *b,*x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  LUx = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	b = B->value;
	x = X->value;
	nr = solver->A->nr;
	bnr = solver->A->bnr;
	bs  = bnr*bnr;

	/* work space for one block */
	w = (LIS_SCALAR *)lis_malloc(bnr*sizeof(LIS_SCALAR),"lis_psolveh_iluk_bsr::w");
	if( w==NULL )
	{
		LIS_SETERR_MEM(bnr*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	for(i=0; i<nr; i++)
	{
		lis_array_matvech(bnr,&D->value[bs*i],&x[bnr*i],w,LIS_INS_VALUE);
		memcpy(&x[bnr*i],w,bnr*sizeof(LIS_SCALAR));
		for(j=0;j<U->nnz[i];j++)
		{
			jj = U->index[i][j];
			lis_array_matvech(bnr,&U->value[i][bs*j],&x[bnr*i],&x[bnr*jj],LIS_SUB_VALUE);
		}
	}
	for(i=nr-1; i>=0; i--)
	{
		for(j=0;j<L->nnz[i];j++)
		{
			jj     = L->index[i][j];
			lis_array_matvech(bnr,&L->value[i][bs*j],&x[bnr*i],&x[bnr*jj],LIS_SUB_VALUE);
		}
/*		luinv(bnr,&D->value[bs*i],&x[bnr*i],w);
		memcpy(&x[bnr*i],w,bnr*sizeof(LIS_SCALAR));*/
	}
	lis_free(w);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_symbolic_fact_vbr"
LIS_INT lis_symbolic_fact_vbr(LIS_SOLVER solver, LIS_PRECON precon)
{
#ifdef _OPENMP
	LIS_INT	err;
	LIS_INT	i,j,k,bnr;
	LIS_INT	n,nr,levfill;
	LIS_INT	col,ip,it,jpiv,incl,incu,jmin,kmin;
	LIS_INT	*levls,*jbuf,*iw,**ulvl;
	LIS_INT	is,ie,my_rank,nprocs;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;
	bnr    = A->bnr;
	levfill = solver->options[LIS_OPTIONS_FILL];
	nprocs = omp_get_max_threads();

	L      = NULL;
	U      = NULL;


	err = lis_matrix_ilu_create(nr,bnr,&L);
	if( err ) return err;
	err = lis_matrix_ilu_create(nr,bnr,&U);
	if( err ) return err;
	err = lis_matrix_ilu_setVR(L);
	if( err ) return err;
	err = lis_matrix_ilu_setVR(U);
	if( err ) return err;
	memcpy(L->bsz,A->row,(nr+1)*sizeof(LIS_INT));
	memcpy(U->bsz,A->row,(nr+1)*sizeof(LIS_INT));
	err = lis_matrix_diag_duplicateM(A,&D);
	if( err )
	{
		return err;
	}


	ulvl   = (LIS_INT **)lis_malloc(nr*sizeof(LIS_INT *),"lis_symbolic_fact_bsr::ulvl");
	if( ulvl==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	levls   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::levls");
	if( levls==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	jbuf   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::jbuf");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	iw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::iw");
	if( iw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}

	for(i=0;i<nr;i++) iw[i]=-1;

	/* each block of rows is factorized on its own, as for BSR */
	#pragma omp parallel for schedule(static) private(i,j,k,is,ie,my_rank,incl,incu,col,jpiv,it,ip,kmin,jmin)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);
		for(i=is;i<ie;i++)
		{
			incl = is;
			incu = i;

			for(j=A->bptr[i];j<A->bptr[i+1];j++)
			{
				col = A->bindex[j];
				#ifdef USE_MPI
					if( col>=nr ) continue;
				#endif
				if( col<is || col>=ie ) continue;
				if( col < i )
				{
					jbuf[incl] = col;
					levls[incl] = 0;
					iw[col] = incl++;
				}
				else if( col > i )
				{
					jbuf[incu] = col;
					levls[incu] = 0;
					iw[col] = incu++;
				}
			}

			jpiv = is-1;
			while( ++jpiv < incl )
			{
				k = jbuf[jpiv];
				kmin = k;
				jmin = jpiv;
				for(j=jpiv+1;j<incl;j++)
				{
					if( jbuf[j]<kmin )
					{
						kmin = jbuf[j];
						jmin = j;
					}
				}

				if( jmin!=jpiv )
				{
					jbuf[jpiv] = kmin;
					jbuf[jmin] = k;
					iw[kmin] = jpiv;
					iw[k] = jmin;
					j = levls[jpiv];
					levls[jpiv] = levls[jmin];
					levls[jmin] = j;
					k = kmin;
				}

				for(j=0;j<U->nnz[k];j++)
				{
					col = U->index[k][j];
					it = ulvl[k][j] + levls[jpiv]+1;
					if( it > levfill ) continue;
					ip = iw[col];
					if( ip==-1 )
					{
						if( col < i )
						{
							jbuf[incl] = col;
							levls[incl] = it;
							iw[col] = incl++;
						}
						else if( col > i )
						{
							jbuf[incu] = col;
							levls[incu] = it;
							iw[col] = incu++;
						}
					}
					else
					{
						levls[ip] = _min(levls[ip],it);
					}
				}
			}
			for(j=is;j<incl;j++) iw[jbuf[j]] = -1;
			for(j=i;j<incu;j++) iw[jbuf[j]] = -1;

			k = incl-is;
			L->nnz[i] = k;
			if( k > 0 )
			{
				L->index[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
				L->values[i] = (LIS_SCALAR **)malloc(k*sizeof(LIS_SCALAR *));
				memcpy(L->index[i],jbuf+is,k*sizeof(LIS_INT));
				/*
				printf("i=%d L_nnz=%d\n",i,k);
				for(j=is;j<incl;j++)
				{
					printf("(%d,%d) ",j,jbuf[j]);
				}
				printf("\n");
				*/
			}

			k = incu-i;
			U->nnz[i] = k;
			if( k > 0 )
			{
				U->index[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
				U->values[i] = (LIS_SCALAR **)malloc(k*sizeof(LIS_SCALAR *));
				ulvl[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
				memcpy(U->index[i],jbuf+i,k*sizeof(LIS_INT));
				memcpy(ulvl[i],levls+i,k*sizeof(LIS_INT));
				/*
				printf("i=%d U_nnz=%d\n",i,k);
				for(j=i;j<incu;j++)
				{
					printf("(%d,%d) ",j,jbuf[j]);
				}
				printf("\n");
				*/
			}
		}
	}

	L->factor_blocks = U->factor_blocks = nprocs;
	precon->L  = L;
	precon->U  = U;
	precon->WD  = D;

	lis_free2(3,levls,jbuf,iw);
	for(i=0;i<nr-1;i++)
	{
		if(U->nnz[i]) free(ulvl[i]);
	}
	lis_free(ulvl);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT	err;
	LIS_INT	i,j,k,bnr,bs;
	LIS_INT	n,nr,levfill;
	LIS_INT	col,ip,it,jpiv,incl,incu,jmin,kmin;
	LIS_INT	*levls,*jbuf,*iw,**ulvl;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;
	bnr    = A->bnr;
	bs     = bnr*bnr;
	levfill = solver->options[LIS_OPTIONS_FILL];

	L      = NULL;
	U      = NULL;


	err = lis_matrix_ilu_create(nr,bnr,&L);
	if( err ) return err;
	err = lis_matrix_ilu_create(nr,bnr,&U);
	if( err ) return err;
	err = lis_matrix_ilu_setVR(L);
	if( err ) return err;
	err = lis_matrix_ilu_setVR(U);
	if( err ) return err;
	memcpy(L->bsz,A->row,(nr+1)*sizeof(LIS_INT));
	memcpy(U->bsz,A->row,(nr+1)*sizeof(LIS_INT));
	err = lis_matrix_diag_duplicateM(A,&D);
	if( err )
	{
		return err;
	}


	ulvl   = (LIS_INT **)lis_malloc(nr*sizeof(LIS_INT *),"lis_symbolic_fact_bsr::ulvl");
	if( ulvl==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	levls   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::levls");
	if( levls==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	jbuf   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::jbuf");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	iw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_symbolic_fact_bsr::iw");
	if( iw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}

	for(i=0;i<nr;i++) iw[i]=-1;

	for(i=0;i<nr;i++)
	{
		incl = 0;
		incu = i;

		for(j=A->bptr[i];j<A->bptr[i+1];j++)
		{
			col = A->bindex[j];
			#ifdef USE_MPI
				if( col>=nr ) continue;
			#endif
			if( col < i )
			{
				jbuf[incl] = col;
				levls[incl] = 0;
				iw[col] = incl++;
			}
			else if( col > i )
			{
				jbuf[incu] = col;
				levls[incu] = 0;
				iw[col] = incu++;
			}
		}

		jpiv = -1;
		while( ++jpiv < incl )
		{
			k = jbuf[jpiv];
			kmin = k;
			jmin = jpiv;
			for(j=jpiv+1;j<incl;j++)
			{
				if( jbuf[j]<kmin )
				{
					kmin = jbuf[j];
					jmin = j;
				}
			}

			if( jmin!=jpiv )
			{
				jbuf[jpiv] = kmin;
				jbuf[jmin] = k;
				iw[kmin] = jpiv;
				iw[k] = jmin;
				j = levls[jpiv];
				levls[jpiv] = levls[jmin];
				levls[jmin] = j;
				k = kmin;
			}

			for(j=0;j<U->nnz[k];j++)
			{
				col = U->index[k][j];
				it = ulvl[k][j] + levls[jpiv]+1;
				if( it > levfill ) continue;
				ip = iw[col];
				if( ip==-1 )
				{
					if( col < i )
					{
						jbuf[incl] = col;
						levls[incl] = it;
						iw[col] = incl++;
					}
					else if( col > i )
					{
						jbuf[incu] = col;
						levls[incu] = it;
						iw[col] = incu++;
					}
				}
				else
				{
					levls[ip] = _min(levls[ip],it);
				}
			}
		}
		for(j=0;j<incl;j++) iw[jbuf[j]] = -1;
		for(j=i;j<incu;j++) iw[jbuf[j]] = -1;

		L->nnz[i] = incl;
		if( incl > 0 )
		{
			L->index[i] = (LIS_INT *)malloc(incl*sizeof(LIS_INT));
			L->values[i] = (LIS_SCALAR **)malloc(incl*sizeof(LIS_SCALAR *));
			memcpy(L->index[i],jbuf,incl*sizeof(LIS_INT));
			/*
			printf("i=%d L_nnz=%d\n",i,incl);
			for(j=0;j<incl;j++)
			{
				printf("(%d,%d) ",j,jbuf[j]);
			}
			printf("\n");
			*/
		}

		k = incu-i;
		U->nnz[i] = k;
		if( k > 0 )
		{
			U->index[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
			U->values[i] = (LIS_SCALAR **)malloc(k*sizeof(LIS_SCALAR *));
			ulvl[i] = (LIS_INT *)malloc(k*sizeof(LIS_INT));
			memcpy(U->index[i],jbuf+i,k*sizeof(LIS_INT));
			memcpy(ulvl[i],levls+i,k*sizeof(LIS_INT));
			/*
			printf("i=%d U_nnz=%d\n",i,k);
			for(j=i;j<incu;j++)
			{
				printf("(%d,%d) ",j,jbuf[j]);
			}
			printf("\n");
			*/
		}
	}

	precon->L  = L;
	precon->U  = U;
	precon->WD  = D;

	lis_free2(3,levls,jbuf,iw);
	for(i=0;i<nr-1;i++)
	{
		if(U->nnz[i]) free(ulvl[i]);
	}
	lis_free(ulvl);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#define _DIM(bs,i)	(bs[i+1]-bs[i])

#undef __FUNC__
#define __FUNC__ "lis_numerical_fact_vbr"
LIS_INT lis_numerical_fact_vbr(LIS_SOLVER solver, LIS_PRECON precon)
{
#ifdef _OPENMP
	LIS_INT	i,j,k,dim,sz,mm,nn,kk;
	LIS_INT	n,nr;
	LIS_INT	col,jpos,jrow;
	LIS_INT	*jw,*bsz;
	LIS_INT	is,ie,my_rank,nprocs;
	LIS_SCALAR *buf,*bufs;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;
	nprocs = omp_get_max_threads();

	L = precon->L;
	U = precon->U;
	D = precon->WD;

	if(L->factor_blocks>0) nprocs=L->factor_blocks;

	bsz = A->row;


	jw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_numerical_fact_bsr::jw");
	if( jw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	/* work space for the largest block of each thread */
	bufs = (LIS_SCALAR *)lis_malloc(nprocs*D->bn*D->bn*sizeof(LIS_SCALAR),"lis_numerical_fact_vbr::bufs");
	if( bufs==NULL )
	{
		LIS_SETERR_MEM(nprocs*D->bn*D->bn*sizeof(LIS_SCALAR));
		lis_free(jw);
		return LIS_OUT_OF_MEMORY;
	}


	#pragma omp parallel for schedule(static) private(i,j,k,is,ie,my_rank,dim,sz,mm,nn,kk,col,jpos,jrow,buf)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);
		buf = &bufs[my_rank*D->bn*D->bn];

		for(i=is;i<ie;i++) jw[i] = -1;

		for(i=is;i<ie;i++)
		{
			dim = _DIM(bsz,i);
			for(j=0;j<L->nnz[i];j++)
			{
				col = L->index[i][j];
				sz  = dim*_DIM(bsz,col);
				jw[col] = j;
				L->values[i][j] = (LIS_SCALAR *)malloc(sz*sizeof(LIS_SCALAR));
				memset(L->values[i][j],0,sz*sizeof(LIS_SCALAR));
			}

			jw[i] = i;
			memset(D->v_value[i],0,dim*dim*sizeof(LIS_SCALAR));

			for(j=0;j<U->nnz[i];j++)
			{
				col = U->index[i][j];
				sz  = dim*_DIM(bsz,col);
				jw[col] = j;
				U->values[i][j] = (LIS_SCALAR *)malloc(sz*sizeof(LIS_SCALAR));
				memset(U->values[i][j],0,sz*sizeof(LIS_SCALAR));
			}

			for(j=A->bptr[i];j<A->bptr[i+1];j++)
			{
				col = A->bindex[j];
				#ifdef USE_MPI
					if( col>=nr ) continue;
				#endif
				if( col<is || col>=ie ) continue;
				sz   = _DIM(bsz,col);
				jpos = jw[col];
				if( col<i )
				{
					memcpy(L->values[i][jpos],&A->value[A->ptr[j]],dim*sz*sizeof(LIS_SCALAR));
				}
				else if( col==i )
				{
					memcpy(D->v_value[i],&A->value[A->ptr[j]],dim*sz*sizeof(LIS_SCALAR));
				}
				else
				{
					memcpy(U->values[i][jpos],&A->value[A->ptr[j]],dim*sz*sizeof(LIS_SCALAR));
				}
			}

			for(j=0;j<L->nnz[i];j++)
			{
				jrow = L->index[i][j];
				mm   = dim;
				nn   = _DIM(bsz,jrow);
				lis_array_matmat_ns(mm,nn,nn,L->values[i][j],mm,D->v_value[jrow],nn,buf,mm,LIS_INS_VALUE);
				memcpy(L->values[i][j],buf,mm*nn*sizeof(LIS_SCALAR));

				for(k=0;k<U->nnz[jrow];k++)
				{
					col = U->index[jrow][k];
					jpos = jw[col];
					if( jpos==-1 ) continue;
					if( col<i )
					{
						kk = _DIM(bsz,col);
						lis_array_matmat_ns(mm,kk,nn,L->values[i][j],mm,U->values[jrow][k],nn,L->values[i][jpos],mm,LIS_SUB_VALUE);
					}
					else if( col==i )
					{
						lis_array_matmat_ns(mm,mm,nn,L->values[i][j],mm,U->values[jrow][k],nn,D->v_value[i],mm,LIS_SUB_VALUE);
					}
					else
					{
						kk = _DIM(bsz,col);
						lis_array_matmat_ns(mm,kk,nn,L->values[i][j],mm,U->values[jrow][k],nn,U->values[i][jpos],mm,LIS_SUB_VALUE);
					}
				}
			}

			for(j=0;j<L->nnz[i];j++)
			{
				col = L->index[i][j];
				jw[col] = -1;
			}
			jw[i] = -1;
			for(j=0;j<U->nnz[i];j++)
			{
				col = U->index[i][j];
				jw[col] = -1;
			}

			lis_array_ge(dim,D->v_value[i]);
		}
	}
	lis_free2(2,jw,bufs);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT	i,j,k,dim,sz,mm,nn,kk;
	LIS_INT	n,nr;
	LIS_INT	col,jpos,jrow;
	LIS_INT	*jw,*bsz;
	LIS_SCALAR *buf;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG	D;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	nr     = A->nr;

	L = precon->L;
	U = precon->U;
	D = precon->WD;

	bsz = A->row;


	jw   = (LIS_INT *)lis_malloc(nr*sizeof(LIS_INT),"lis_numerical_fact_bsr::jw");
	if( jw==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	/* work space for the largest block */
	buf = (LIS_SCALAR *)lis_malloc(D->bn*D->bn*sizeof(LIS_SCALAR),"lis_numerical_fact_vbr::buf");
	if( buf==NULL )
	{
		LIS_SETERR_MEM(D->bn*D->bn*sizeof(LIS_SCALAR));
		lis_free(jw);
		return LIS_OUT_OF_MEMORY;
	}


	for(i=0;i<nr;i++) jw[i] = -1;

	for(i=0;i<nr;i++)
	{
		dim = _DIM(bsz,i);
		for(j=0;j<L->nnz[i];j++)
		{
			col = L->index[i][j];
			sz  = dim*_DIM(bsz,col);
			jw[col] = j;
			L->values[i][j] = (LIS_SCALAR *)malloc(sz*sizeof(LIS_SCALAR));
			memset(L->values[i][j],0,sz*sizeof(LIS_SCALAR));
		}

		jw[i] = i;
		memset(D->v_value[i],0,dim*dim*sizeof(LIS_SCALAR));

		for(j=0;j<U->nnz[i];j++)
		{
			col = U->index[i][j];
			sz  = dim*_DIM(bsz,col);
			jw[col] = j;
			U->values[i][j] = (LIS_SCALAR *)malloc(sz*sizeof(LIS_SCALAR));
			memset(U->values[i][j],0,sz*sizeof(LIS_SCALAR));
		}

		for(j=A->bptr[i];j<A->bptr[i+1];j++)
		{
			col = A->bindex[j];
			#ifdef USE_MPI
				if( col>=nr ) continue;
			#endif
			sz   = _DIM(bsz,col);
			jpos = jw[col];
			if( col<i )
			{
				memcpy(L->values[i][jpos],&A->value[A->ptr[j]],dim*sz*sizeof(LIS_SCALAR));
			}
			else if( col==i )
			{
				memcpy(D->v_value[i],&A->value[A->ptr[j]],dim*sz*sizeof(LIS_SCALAR));
			}
			else
			{
				memcpy(U->values[i][jpos],&A->value[A->ptr[j]],dim*sz*sizeof(LIS_SCALAR));
			}
		}

		for(j=0;j<L->nnz[i];j++)
		{
			jrow = L->index[i][j];
			mm   = dim;
			nn   = _DIM(bsz,jrow);
/*			printf("i=%d j=%d jrow=%d mm=%d nn=%d matmat\n",i,j,jrow,mm,nn);*/
			lis_array_matmat_ns(mm,nn,nn,L->values[i][j],mm,D->v_value[jrow],nn,buf,mm,LIS_INS_VALUE);
			memcpy(L->values[i][j],buf,mm*nn*sizeof(LIS_SCALAR));

			for(k=0;k<U->nnz[jrow];k++)
			{
				col = U->index[jrow][k];
				jpos = jw[col];
				if( jpos==-1 ) continue;
				if( col<i )
				{
					kk = _DIM(bsz,col);
					lis_array_matmat_ns(mm,kk,nn,L->values[i][j],mm,U->values[jrow][k],nn,L->values[i][jpos],mm,LIS_SUB_VALUE);
				}
				else if( col==i )
				{
					lis_array_matmat_ns(mm,mm,nn,L->values[i][j],mm,U->values[jrow][k],nn,D->v_value[i],mm,LIS_SUB_VALUE);
				}
				else
				{
					kk = _DIM(bsz,col);
					lis_array_matmat_ns(mm,kk,nn,L->values[i][j],mm,U->values[jrow][k],nn,U->values[i][jpos],mm,LIS_SUB_VALUE);
				}
			}
		}

		for(j=0;j<L->nnz[i];j++)
		{
			col = L->index[i][j];
			jw[col] = -1;
		}
		jw[i] = -1;
		for(j=0;j<U->nnz[i];j++)
		{
			col = U->index[i][j];
			jw[col] = -1;
		}

		lis_array_ge(dim,D->v_value[i]);
	}
	lis_free2(2,jw,buf);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_psolve_iluk_vbr"
LIS_INT lis_psolve_iluk_vbr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
#ifdef _OPENMP
	LIS_INT i,j,jj,nr,bnr,dim,sz,*bsz;
	LIS_INT is,ie,my_rank,nprocs;
	LIS_SCALAR *w,*ws;
	LIS_SCALAR *x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  LUx = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	x = X->value;
	nr = solver->A->nr;
	bsz = L->bsz;
	nprocs = L->factor_blocks>0 ? L->factor_blocks : omp_get_max_threads();

	/* work space for the largest block of each thread */
	ws = (LIS_SCALAR *)lis_malloc(nprocs*D->bn*sizeof(LIS_SCALAR),"lis_psolve_iluk_vbr::ws");
	if( ws==NULL )
	{
		LIS_SETERR_MEM(nprocs*D->bn*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	#pragma omp parallel for schedule(static) private(i,j,jj,bnr,dim,sz,is,ie,my_rank,w)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);
		w = &ws[my_rank*D->bn];

		for(i=is;i<ie;i++)
		{
			dim = _DIM(bsz,i);
			bnr = bsz[i];
			for(j=0;j<L->nnz[i];j++)
			{
				jj     = L->index[i][j];
				sz     = _DIM(bsz,jj);
				lis_array_matvec_ns(dim,sz,L->values[i][j],dim,&x[bsz[jj]],&x[bnr],LIS_SUB_VALUE);
			}
		}
		for(i=ie-1;i>=is;i--)
		{
			dim = _DIM(bsz,i);
			bnr = bsz[i];
			for(j=0;j<U->nnz[i];j++)
			{
				jj = U->index[i][j];
				sz = _DIM(bsz,jj);
				lis_array_matvec_ns(dim,sz,U->values[i][j],dim,&x[bsz[jj]],&x[bnr],LIS_SUB_VALUE);
			}
			lis_array_matvec_ns(dim,dim,D->v_value[i],dim,&x[bnr],w,LIS_INS_VALUE);
			memcpy(&x[bnr],w,dim*sizeof(LIS_SCALAR));
		}
	}
	lis_free(ws);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT i,j,jj,nr,bnr,dim,sz,*bsz;
	LIS_SCALAR *w;
	LIS_SCALAR *b,*x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  LUx = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	b = B->value;
	x = X->value;
	nr = solver->A->nr;
	bsz = L->bsz;

	/* work space for the largest block */
	w = (LIS_SCALAR *)lis_malloc(D->bn*sizeof(LIS_SCALAR),"lis_psolve_iluk_vbr::w");
	if( w==NULL )
	{
		LIS_SETERR_MEM(D->bn*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	for(i=0; i<nr; i++)
	{
		dim = _DIM(bsz,i);
		bnr = bsz[i];
		for(j=0;j<L->nnz[i];j++)
		{
			jj     = L->index[i][j];
			sz     = _DIM(bsz,jj);
			lis_array_matvec_ns(dim,sz,L->values[i][j],dim,&x[bsz[jj]],&x[bnr],LIS_SUB_VALUE);
		}
	}
	for(i=nr-1; i>=0; i--)
	{
		dim = _DIM(bsz,i);
		bnr = bsz[i];
		for(j=0;j<U->nnz[i];j++)
		{
			jj = U->index[i][j];
			sz = _DIM(bsz,jj);
			lis_array_matvec_ns(dim,sz,U->values[i][j],dim,&x[bsz[jj]],&x[bnr],LIS_SUB_VALUE);
		}
		lis_array_matvec_ns(dim,dim,D->v_value[i],dim,&x[bnr],w,LIS_INS_VALUE);
		memcpy(&x[bnr],w,dim*sizeof(LIS_SCALAR));
	}
	lis_free(w);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

/* y = y - A^H * x for the block A of size m x n */
static void lis_psolveh_iluk_vbr_sub(LIS_INT m, LIS_INT n, LIS_SCALAR *a, LIS_SCALAR *x, LIS_SCALAR *y)
{
	LIS_INT i,j;
	LIS_SCALAR t;

	for(j=0;j<n;j++)
	{
		t = 0.0;
		for(i=0;i<m;i++)
		{
			t += conj(a[j*m+i]) * x[i];
		}
		y[j] -= t;
	}
}

#undef __FUNC__
#define __FUNC__ "lis_psolveh_iluk_vbr"
LIS_INT lis_psolveh_iluk_vbr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
#ifdef _OPENMP
	LIS_INT i,j,jj,nr,bnr,dim,sz,*bsz;
	LIS_INT is,ie,my_rank,nprocs;
	LIS_SCALAR *w,*ws;
	LIS_SCALAR *x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  (LU)^H x = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	x = X->value;
	nr = solver->A->nr;
	bsz = L->bsz;
	nprocs = L->factor_blocks>0 ? L->factor_blocks : omp_get_max_threads();

	/* work space for the largest block of each thread */
	ws = (LIS_SCALAR *)lis_malloc(nprocs*D->bn*sizeof(LIS_SCALAR),"lis_psolveh_iluk_vbr::ws");
	if( ws==NULL )
	{
		LIS_SETERR_MEM(nprocs*D->bn*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	#pragma omp parallel for schedule(static) private(i,j,jj,bnr,dim,sz,is,ie,my_rank,w)
	for(my_rank=0;my_rank<nprocs;my_rank++)
	{
		LIS_GET_ISIE(my_rank,nprocs,nr,is,ie);
		w = &ws[my_rank*D->bn];

		for(i=is;i<ie;i++)
		{
			dim = _DIM(bsz,i);
			bnr = bsz[i];
			lis_array_matvech(dim,D->v_value[i],&x[bnr],w,LIS_INS_VALUE);
			memcpy(&x[bnr],w,dim*sizeof(LIS_SCALAR));
			for(j=0;j<U->nnz[i];j++)
			{
				jj = U->index[i][j];
				sz = _DIM(bsz,jj);
				lis_psolveh_iluk_vbr_sub(dim,sz,U->values[i][j],&x[bnr],&x[bsz[jj]]);
			}
		}
		for(i=ie-1;i>=is;i--)
		{
			dim = _DIM(bsz,i);
			bnr = bsz[i];
			for(j=0;j<L->nnz[i];j++)
			{
				jj = L->index[i][j];
				sz = _DIM(bsz,jj);
				lis_psolveh_iluk_vbr_sub(dim,sz,L->values[i][j],&x[bnr],&x[bsz[jj]]);
			}
		}
	}
	lis_free(ws);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT i,j,jj,nr,bnr,dim,sz,*bsz;
	LIS_SCALAR *w;
	LIS_SCALAR *b,*x;
	LIS_MATRIX_ILU L,U;
	LIS_MATRIX_DIAG D;
	LIS_PRECON precon;

	/*
	 *  (LU)^H x = b
	 *  LU  = (D + L*A) * (I + D^-1 * U*A)
	 */

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L = precon->L;
	U = precon->U;
	D = precon->WD;
	b = B->value;
	x = X->value;
	nr = solver->A->nr;
	bsz = L->bsz;

	/* work space for the largest block */
	w = (LIS_SCALAR *)lis_malloc(D->bn*sizeof(LIS_SCALAR),"lis_psolveh_iluk_vbr::w");
	if( w==NULL )
	{
		LIS_SETERR_MEM(D->bn*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	lis_vector_copy(B,X);
	for(i=0;i<nr;i++)
	{
		dim = _DIM(bsz,i);
		bnr = bsz[i];
		lis_array_matvech(dim,D->v_value[i],&x[bnr],w,LIS_INS_VALUE);
		memcpy(&x[bnr],w,dim*sizeof(LIS_SCALAR));
		for(j=0;j<U->nnz[i];j++)
		{
			jj = U->index[i][j];
			sz = _DIM(bsz,jj);
			lis_psolveh_iluk_vbr_sub(dim,sz,U->values[i][j],&x[bnr],&x[bsz[jj]]);
		}
	}
	for(i=nr-1;i>=0;i--)
	{
		dim = _DIM(bsz,i);
		bnr = bsz[i];
		for(j=0;j<L->nnz[i];j++)
		{
			jj = L->index[i][j];
			sz = _DIM(bsz,jj);
			lis_psolveh_iluk_vbr_sub(dim,sz,L->values[i][j],&x[bnr],&x[bsz[jj]]);
		}
	}
	lis_free(w);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}
