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

/* The Win64 MinGW bounded setup uses Windows Vista+ condition
 * variables. Set the API level before any system header is included. */
#if defined(_WIN64) && defined(__MINGW32__) && defined(_OPENMP)
#if !defined(_WIN32_WINNT) || _WIN32_WINNT < 0x0600
#undef _WIN32_WINNT
#define _WIN32_WINNT 0x0600
#endif
#endif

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
#include <stdint.h>
#include <float.h>
#include <errno.h>
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

/************************************************
 * lis_precon_create
 * lis_psolve
 * lis_psolveh
 ************************************************/

#define EBABLE_BSR	0

#include <math.h>

/* Fixed-pattern numerical refactorization is shared with ILU(k). */
LIS_INT lis_numerical_fact_csr(LIS_SOLVER solver, LIS_PRECON precon);
LIS_INT lis_ilutp_refresh_attached(LIS_SOLVER solver,LIS_PRECON precon);

/* Isolated opt-in ILUTP implementation, compiled with the ILUT module. */
#include "lis_precon_ilutp.inc"

static void
lis_precon_release_ilut_numeric_values(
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


/* Pack only numerical coefficients. The row counts and indices stay
 * in the existing ILU objects. Commit the conversion only after both
 * allocations and all conversions succeed; destruction remains safe. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#undef __FUNC__
#define __FUNC__ "lis_ilutp_pack_fp32"
static LIS_INT lis_ilutp_pack_fp32(LIS_PRECON pc)
{
    LIS_MATRIX_ILU factors[2]={pc->L,pc->U};
    float *packed[2]={NULL,NULL};
    size_t count[2]={0,0},pos;
    LIS_INT i,k,f,err=LIS_SUCCESS;
    double v;
    float w;

    if(pc->ilutp_fp32_l || pc->ilutp_fp32_u)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP FP32 conversion requires fresh factors");
        return LIS_ERR_ILL_ARG;
    }
    if(!pc->D || !pc->ilutp_colperm || sizeof(LIS_SCALAR)!=8 ||
       sizeof(float)!=4 || FLT_RADIX!=2 || FLT_MANT_DIG!=24)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP FP32 requires real-double factors and binary32 float");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    for(i=0;i<pc->D->n;i++)
        if(!isfinite((double)pc->D->value[i]) || pc->D->value[i]==0)
        {
            LIS_SETERR(LIS_BREAKDOWN,"ILUTP FP32 requires finite nonzero inverse diagonal");
            return LIS_BREAKDOWN;
        }
    for(f=0;f<2;f++)
    {
        LIS_MATRIX_ILU a=factors[f];
        if(!a || a->chunk || !a->nnz || !a->index || !a->value ||
           a->n!=pc->D->n){err=LIS_ERR_ILL_ARG;goto fail;}
        for(i=0;i<a->n;i++)
        {
            if(a->nnz[i]<0 || (size_t)a->nnz[i]>SIZE_MAX/sizeof(float)-count[f])
            {err=LIS_OUT_OF_MEMORY;goto fail;}
            if(a->nnz[i] && (!a->value[i] || !a->index[i]))
            {err=LIS_ERR_ILL_ARG;goto fail;}
            count[f]+=(size_t)a->nnz[i];
        }
        /* Allocate a sentinel even for an empty triangular factor. */
        packed[f]=(float*)lis_malloc((count[f]?count[f]:1)*sizeof(float),
                                    "lis_ilutp_pack_fp32::values");
        if(!packed[f]){err=LIS_OUT_OF_MEMORY;goto fail;}
        pos=0;
        for(i=0;i<a->n;i++)
            for(k=0;k<a->nnz[i];k++)
            {
                v=(double)a->value[i][k];
                if(!isfinite(v) || fabs(v)>FLT_MAX)
                {
                    LIS_SETERR(LIS_BREAKDOWN,
                        "ILUTP coefficient outside FP32 range; retry with -ilutp 1");
                    err=LIS_BREAKDOWN;goto fail;
                }
                /* Rounding tiny off-diagonal entries to zero is allowed,
                 * just as for numerical dropping. The diagonal stays FP64. */
                w=(float)v;
                packed[f][pos++]=w;
            }
    }
    /* Both dynamic ILUTP and legacy ILUT allocate numerical rows
     * individually with malloc. Scalar row tables are initialized to
     * NULL even for empty rows by lis_matrix_ilu_setCR. */
    for(f=0;f<2;f++)
        for(i=0;i<factors[f]->n;i++)
        {
            free(factors[f]->value[i]);
            factors[f]->value[i]=NULL;
        }
    pc->ilutp_fp32_l=packed[0];
    pc->ilutp_fp32_u=packed[1];
    return LIS_SUCCESS;
fail:
    lis_free(packed[0]);
    lis_free(packed[1]);
    return err;
}

/* Substitutions use the original index rows and packed numerical
 * coefficients. All arithmetic and the inverse diagonal remain FP64. */
#undef __FUNC__
#define __FUNC__ "lis_ilutp_fp32_apply"
static LIS_INT lis_ilutp_fp32_apply(LIS_PRECON pc,LIS_VECTOR b,
                                   LIS_VECTOR sol,LIS_INT adjoint)
{
    LIS_MATRIX_ILU L=pc->L,U=pc->U;
    LIS_INT i,k,n=L->n;
    size_t pos,upper=0,lower=0;
    LIS_SCALAR *x=sol->value,v;
    const float *lv=pc->ilutp_fp32_l,*uv=pc->ilutp_fp32_u;

    if(!lv || !uv || b->n!=n || sol->n!=n ||
       b->precision!=LIS_PRECISION_DEFAULT ||
       sol->precision!=LIS_PRECISION_DEFAULT)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP FP32 factor apply requires matching default-precision vectors");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    for(i=0;i<n;i++)
    {
        upper+=(size_t)U->nnz[i];
        lower+=(size_t)L->nnz[i];
    }
    memcpy(x,b->value,(size_t)n*sizeof(*x));
    if(!adjoint)
    {
        pos=0;
        for(i=0;i<n;i++)
        {
            v=x[i];
            for(k=0;k<L->nnz[i];k++)
                v-=(LIS_SCALAR)lv[pos++]*x[L->index[i][k]];
            x[i]=v;
        }
        pos=upper;
        for(i=n;i-->0;)
        {
            pos-=(size_t)U->nnz[i];
            v=x[i];
            for(k=0;k<U->nnz[i];k++)
                v-=(LIS_SCALAR)uv[pos+(size_t)k]*x[U->index[i][k]];
            x[i]=pc->D->value[i]*v;
        }
    }
    else
    {
        pos=0;
        for(i=0;i<n;i++)
        {
            x[i]*=pc->D->value[i];
            for(k=0;k<U->nnz[i];k++)
                x[U->index[i][k]]-=(LIS_SCALAR)uv[pos++]*x[i];
        }
        pos=lower;
        for(i=n;i-->0;)
        {
            pos-=(size_t)L->nnz[i];
            for(k=0;k<L->nnz[i];k++)
                x[L->index[i][k]]-=(LIS_SCALAR)lv[pos+(size_t)k]*x[i];
        }
    }
    /* The ordered dispatcher checks the final, rescaled output. */
    return LIS_SUCCESS;
}
#endif

static LIS_INT
lis_precon_refresh_half_ilut(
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

	if( solver==NULL ||
		precon==NULL )
	{
		return LIS_SUCCESS;
	}

	if( precon->half!=NULL )
	{
		lis_half_ilu_destroy(
			precon->half);

		precon->half = NULL;
	}

	mode =
		solver->precon_half_mode;

	if( mode==LIS_PRECON_HALF_OFF )
	{
		return LIS_SUCCESS;
	}

	if( precon->L==NULL ||
		precon->U==NULL ||
		precon->D==NULL ||
		precon->L->bs!=1 ||
		precon->U->bs!=1 ||
		precon->L->chunk || precon->U->chunk )
	{
		return LIS_SUCCESS;
	}

	half = NULL;
	underflow = 0.0;

	err =
		lis_half_ilu_compress(
			precon->L,
			precon->U,
			&half,
			&underflow);

	/*
	 * Half storage is optional.
	 * Any compression failure keeps the normal factors.
	 */
	if( err || half==NULL )
	{
		lis_half_ilu_destroy(half);
		return LIS_SUCCESS;
	}

	accepted = LIS_FALSE;
	probe_error = 0.0;
	probe_tolerance = 0.0;

	err =
		lis_half_ilu_assess(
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
	 * Non-quad builds no longer need the normal numerical
	 * L/U values after accepted binary16 storage.
	 *
	 * The symbolic pattern remains alive and is borrowed
	 * by the half representation.
	 */
	lis_precon_release_ilut_numeric_values(
		precon->L);

	lis_precon_release_ilut_numeric_values(
		precon->U);

	return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_precon_update_ilut_frozen"
LIS_INT lis_precon_update_ilut_frozen(
    LIS_SOLVER solver,
    LIS_PRECON precon)
{
    LIS_INT err,i;
    LIS_REAL pivot_magnitude;

    LIS_DEBUG_FUNC_IN;

    if( solver==NULL || precon==NULL ||
        precon->precon_type!=LIS_PRECON_TYPE_ILUT ||
        precon->L==NULL || precon->U==NULL || precon->D==NULL )
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "invalid frozen-pattern ILUT update state\n");
        return LIS_ERR_ILL_ARG;
    }

    /*
     * Accepted half storage may release normal L/U numerical values.
     * Keep the first implementation conservative: fall back to the normal
     * sequence rebuild instead of reconstructing those arrays here.
     */
    if(precon->ilutp_fp32_l || precon->ilutp_fp32_u)
        return LIS_ERR_NOT_IMPLEMENTED; /* sequence manager rebuilds */
    if(precon->ilutp_reuse)
        return lis_ilutp_refresh_attached(solver,precon);
    /* Frozen ILUT does not transport the ILUTP column permutation. */
    if(solver->ilutp_enabled || precon->ilutp_colperm ||
       solver->ilut_equil || precon->ilut_col_scale || precon->ilut_perm)
        return LIS_ERR_NOT_IMPLEMENTED;

    if( solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
        precon->half!=NULL || precon->bptr!=NULL )
    {
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    if( solver->A==NULL ||
        (solver->A->matrix_type!=LIS_MATRIX_CSR &&
         solver->A->matrix_type!=LIS_MATRIX_USER &&
         solver->A->matrix_type!=LIS_MATRIX_OPERATOR) )
    {
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    if( (solver->A->matrix_type==LIS_MATRIX_USER ||
         solver->A->matrix_type==LIS_MATRIX_OPERATOR) &&
        (solver->A->nprocs!=1 || solver->A->n!=solver->A->gn) )
    {
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    /*
     * Recompute numerical factors on the existing ILUT L/U sparsity pattern.
     * The dropped pattern is intentionally frozen; this is an opt-in
     * preconditioner refresh policy, not the default ILUT algorithm.
     */
    err = lis_numerical_fact_csr(solver,precon);
    if( err ) return err;

    /*
     * D stores reciprocals of factor diagonal pivots.
     * Reject zero and non-finite values before exposing refreshed
     * factors to the solver. A failure triggers a full rebuild.
     */
    for(i=0;i<precon->D->n;i++)
    {
        pivot_magnitude=(LIS_REAL)fabs(precon->D->value[i]);
        if(!(pivot_magnitude>0.0 &&
             pivot_magnitude<LIS_SCALAR_MAX))
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "frozen ILUT numerical update produced an invalid pivot\n");
            return LIS_ERR_ILL_ARG;
        }
    }

    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}



/*
 * Optional serial ILUT preprocessing inspired by hypre's local
 * reordering/equilibration controls. RCM is computed on the UNDIRECTED
 * sparsity graph, so it is also defined for nonsymmetric FEA matrices.
 * This is not hypre's ddPQ pivot matching or a distributed RAS solver.
 */
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
#include "lis_ilut_min_degree.inc"
#include "lis_ilut_nested_dissection.inc"
#include "lis_ilut_order_select.inc"
#include "lis_ilutp_refactor.inc"

/* Keep ordering implementation in the library; the in-tree FEA adapter
 * shares exactly the same implementation as native ordered ILUT. */
LIS_INT lis_ilut_order_select_internal(LIS_MATRIX A,LIS_INT *perm,uint64_t limit)
{
    return lis_ilut_nd_select(A,perm,limit);
}
LIS_INT lis_ilut_permute_internal(LIS_MATRIX A,LIS_MATRIX P,const LIS_INT *perm,
    const LIS_INT *inv,const LIS_SCALAR *weights,const LIS_SCALAR *colweights)
{
    return lis_ilut_md_permute(A,P,perm,inv,weights,colweights);
}
#else
/* Same private link symbols on unsupported builds; no access to inputs. */
LIS_INT lis_ilut_order_select_internal(LIS_MATRIX A,LIS_INT *perm,uint64_t limit)
{ (void)A;(void)perm;(void)limit;return LIS_ERR_NOT_IMPLEMENTED; }
LIS_INT lis_ilut_permute_internal(LIS_MATRIX A,LIS_MATRIX P,const LIS_INT *perm,
    const LIS_INT *inv,const LIS_SCALAR *weights,const LIS_SCALAR *colweights)
{ (void)A;(void)P;(void)perm;(void)inv;(void)weights;(void)colweights;return LIS_ERR_NOT_IMPLEMENTED; }
LIS_INT lis_ilutp_refresh_attached(LIS_SOLVER s,LIS_PRECON p) { (void)s;(void)p;return LIS_ERR_NOT_IMPLEMENTED; }
void lis_ilutp_destroy_attached(LIS_PRECON p) { (void)p; }
#endif

int lis_ilutp_bounded_cpu_supported_internal(void)
{
#if defined(LIS_ILUTP_BOUNDED_PARALLEL_ENABLED) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
    return sizeof(LIS_INT)==4 && sizeof(LIS_SCALAR)==8;
#else
    return 0;
#endif
}

int lis_ilutp_bounded_profile_supported_internal(void)
{
#ifdef LIS_ENABLE_OPENCL
    return 0;
#else
    return lis_ilutp_bounded_cpu_supported_internal();
#endif
}

/* Total priority among OBSERVED failures: no allocation failure or hard
 * error may be hidden by a pivot fallback or a retriable slot limit.
 * Use numeric order solely to break ties among other hard errors. */
static int lis_ilutp_bounded_error_rank(int rc)
{
    switch(rc) {
    case LIS_SUCCESS: return 0;
    case LIS_ERR_ILUTP_BUDGET: return 1;
    case LIS_ERR_NOT_IMPLEMENTED: return 2;
    case LIS_BREAKDOWN: return 4;
    case LIS_ERR_ILL_ARG: return 5;
    case LIS_OUT_OF_MEMORY: return 6;
    default: return 3;
    }
}
int lis_ilutp_bounded_preferred_error_internal(int prior,int rc)
{
    int a=lis_ilutp_bounded_error_rank(prior),b=lis_ilutp_bounded_error_rank(rc);
    return b>a || (b==a && rc<prior) ? rc : prior;
}
static LIS_INT
lis_ilut_ordered_create(LIS_SOLVER solver, LIS_PRECON precon)
{
#if defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)solver; (void)precon;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX A=solver->A, P=NULL;
    LIS_INT n=A->n, i,j,k,old,other,p,err=LIS_SUCCESS;
    LIS_INT *inv=NULL,*degree=NULL,*graphptr=NULL,*cursor=NULL;
    LIS_INT *edges=NULL,*queue=NULL,*seen=NULL;
    LIS_INT head,tail,seed,vertex,adj,ndx;
    LIS_REAL largest,absv,scale,scaled;
    LIS_SCALAR entry;
    size_t cap;
    LIS_INT *perm=NULL;
    LIS_SCALAR *weights=NULL,*colweights=NULL;
    LIS_REAL *colmax=NULL;
    int md=solver->ilutp_md;

    if(A->nprocs!=1 || A->is!=0 || A->n!=A->gn ||
       A->matrix_type!=LIS_MATRIX_CSR ||
       A->ptr==NULL || A->index==NULL || A->value==NULL ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUT RCM, row scaling, Equil and ILUTP require serial real-double CSR");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    /*
     * Edge offsets are stored in LIS_INT, not size_t. Validate both the
     * allocation sizes and the 2*nnz graph offset arithmetic before any
     * increments; this matters for 32-bit LIS_INT with very large CSR.
     */
    if(n<=0 || A->nnz<0 ||
       ((size_t)n+1)>SIZE_MAX/sizeof(LIS_INT) ||
       (size_t)n>SIZE_MAX/sizeof(LIS_SCALAR) ||
       (size_t)A->nnz>SIZE_MAX/(2*sizeof(LIS_INT)) ||
       (size_t)A->nnz > (sizeof(LIS_INT)==4 ?
                        (size_t)INT32_MAX/2 : (size_t)INT64_MAX/2))
        return LIS_ERR_ILL_ARG;
    if(A->ptr[0]!=0 || A->ptr[n]!=A->nnz)
        return LIS_ERR_ILL_ARG;

    perm=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"ILUT RCM permutation");
    inv=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"ILUT inverse permutation");
    weights=(LIS_SCALAR *)lis_malloc((size_t)n*sizeof(LIS_SCALAR),"ILUT row scales");
    if(!perm || !inv || !weights) { err=LIS_OUT_OF_MEMORY; goto cleanup; }
    /* Identity internal ordering and scaling: build from original sorted
       CSR directly. Keep the existing identity metadata and work vectors
       so column-pivot semantics and adjoint apply remain unchanged. */
    if(lis_ilutp_exp_direct(solver) && !solver->ilut_rcm &&
       !solver->ilut_row_scale && !solver->ilut_equil && !md &&
       solver->ilutp_enabled==LIS_ILUTP_FP64 && !solver->ilutp_full &&
       !solver->ilutp_symbolic && !solver->ilutp_reuse &&
       solver->precon_half_mode==LIS_PRECON_HALF_OFF &&
       sizeof(LIS_SCALAR)==8 &&
       sizeof(LIS_INT)==4) {
        int eligible=1;
        for(i=0;i<n&&eligible;i++){
            if(A->ptr[i]<0||A->ptr[i+1]<A->ptr[i]||A->ptr[i+1]>A->nnz){eligible=0;break;}
            for(k=A->ptr[i];k<A->ptr[i+1];k++){
                j=A->index[k];
                if(j<0||j>=n||!isfinite((double)A->value[k])||
                   (k>A->ptr[i]&&A->index[k-1]>=j)){eligible=0;break;}
            }
        }
        if(eligible){
            for(i=0;i<n;i++){perm[i]=i;weights[i]=1;}
            if(lis_ilutp_exp_trace(solver))fprintf(stderr,"LIS184_DIRECT_CSR n=%d nnz=%d\n",(int)n,(int)A->nnz);
            err=lis_precon_create_ilutp_csr(solver,precon);
            if(err)goto cleanup;
            goto attach;
        }
    }
    if(solver->ilut_equil)
    {
        colmax=(LIS_REAL *)lis_malloc((size_t)n*sizeof(LIS_REAL),
                                      "ILUT Equil column maxima");
        colweights=(LIS_SCALAR *)lis_malloc((size_t)n*sizeof(LIS_SCALAR),
                                            "ILUT Equil column weights");
        if(!colmax || !colweights) { err=LIS_OUT_OF_MEMORY; goto cleanup; }
        memset(colmax,0,(size_t)n*sizeof(LIS_REAL));
    }


    if(md) {
        uint64_t limit=(uint64_t)A->nnz*20;
        if(limit>INT32_MAX)limit=INT32_MAX;
        if(limit<(uint64_t)n*4)limit=(uint64_t)n*4;
        if(!solver->ilutp_enabled || !solver->ilutp_full || solver->ilutp_threshold!=0.0 || solver->ilut_rcm || solver->ilutp_full_limit<0 || !solver->ilutp_symbolic) {err=LIS_ERR_NOT_IMPLEMENTED;goto cleanup;}
        if(solver->ilutp_full_limit)limit=(uint64_t)solver->ilutp_full_limit;
        err=md==2?lis_ilut_nd_select(A,perm,limit):lis_ilut_min_degree(A,perm,limit);
        if(err)goto cleanup;
    } else if(solver->ilut_rcm)
    {
        degree=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"ILUT RCM degrees");
        graphptr=(LIS_INT *)lis_malloc(((size_t)n+1)*sizeof(LIS_INT),"ILUT RCM ptr");
        cursor=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"ILUT RCM cursor");
        queue=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"ILUT RCM queue");
        seen=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"ILUT RCM visited");
        cap=(size_t)A->nnz*2;
        edges=(LIS_INT *)lis_malloc((cap?cap:1)*sizeof(LIS_INT),"ILUT RCM edges");
        if(!degree || !graphptr || !cursor || !queue || !seen || !edges)
        { err=LIS_OUT_OF_MEMORY; goto cleanup; }
        memset(degree,0,(size_t)n*sizeof(LIS_INT));
        memset(seen,0,(size_t)n*sizeof(LIS_INT));

        for(i=0;i<n;i++)
        for(k=A->ptr[i];k<A->ptr[i+1];k++)
        {
            j=A->index[k];
            if(j<0 || j>=n) { err=LIS_ERR_ILL_ARG; goto cleanup; }
            if(i!=j) { ++degree[i]; ++degree[j]; }
        }
        graphptr[0]=0;
        for(i=0;i<n;i++)
        {
            if((size_t)degree[i] > (size_t)A->nnz*2 -
                                    (size_t)graphptr[i])
            { err=LIS_ERR_ILL_ARG; goto cleanup; }
            graphptr[i+1]=graphptr[i]+degree[i];
            cursor[i]=graphptr[i];
        }
        for(i=0;i<n;i++)
        for(k=A->ptr[i];k<A->ptr[i+1];k++)
        {
            j=A->index[k];
            if(i==j) continue;
            edges[cursor[i]++]=j;
            edges[cursor[j]++]=i;
        }
        /* Insertion sort by graph degree for deterministic RCM BFS. */
        for(i=0;i<n;i++)
        for(k=graphptr[i]+1;k<graphptr[i+1];k++)
        {
            old=edges[k];
            p=k;
            while(p>graphptr[i] &&
                  (degree[edges[p-1]]>degree[old] ||
                   (degree[edges[p-1]]==degree[old] && edges[p-1]>old)))
            {
                edges[p]=edges[p-1];
                --p;
            }
            edges[p]=old;
        }

        head=tail=0;
        while(tail<n)
        {
            seed=-1;
            for(i=0;i<n;i++)
                if(!seen[i] && (seed<0 ||
                   degree[i]<degree[seed])) seed=i;
            if(seed<0) break;
            queue[tail++]=seed;
            seen[seed]=1;
            while(head<tail)
            {
                vertex=queue[head++];
                for(ndx=graphptr[vertex];ndx<graphptr[vertex+1];ndx++)
                {
                    adj=edges[ndx];
                    if(!seen[adj])
                    {
                        seen[adj]=1;
                        queue[tail++]=adj;
                    }
                }
            }
        }
        if(tail!=n) { err=LIS_ERR_ILL_ARG; goto cleanup; }
        for(i=0;i<n;i++) perm[i]=queue[n-1-i];
    }
    else for(i=0;i<n;i++) perm[i]=i;
    for(i=0;i<n;i++) inv[perm[i]]=i;

    err=lis_matrix_create(LIS_COMM_WORLD,&P);
    if(err) goto cleanup;
    err=lis_matrix_set_size(P,0,n);
    if(err) goto cleanup;
    err=lis_matrix_set_type(P,LIS_MATRIX_CSR);
    if(err) goto cleanup;

    for(i=0;i<n;i++)
    {
        old=perm[i];
        largest=0.0;
        for(k=A->ptr[old];k<A->ptr[old+1];k++)
        {
            absv=fabs(A->value[k]);
            if(!isfinite((double)absv)) { err=LIS_ERR_ILL_ARG; goto cleanup; }
            if(absv>largest) largest=absv;
        }
        scale=1.0;
        if((solver->ilut_row_scale || solver->ilut_equil) && largest>0.0)
        {
            scale=1.0/largest;
            if(!isfinite((double)scale) || scale<=0.0) scale=1.0;
        }
        weights[i]=(LIS_SCALAR)scale;
    }

    if(solver->ilut_equil)
    {
        /* A second sparse pass obtains column maxima after row scaling. */
        for(i=0;i<n;i++)
        {
            old=perm[i];
            for(k=A->ptr[old];k<A->ptr[old+1];k++)
            {
                other=A->index[k];
                if(other<0 || other>=n) { err=LIS_ERR_ILL_ARG; goto cleanup; }
                scaled=fabs(weights[i]*A->value[k]);
                if(!isfinite((double)scaled))
                { err=LIS_ERR_ILL_ARG; goto cleanup; }
                if(scaled>colmax[inv[other]]) colmax[inv[other]]=scaled;
            }
        }
        for(i=0;i<n;i++)
        {
            scale=1.0;
            if(colmax[i]>0.0)
            {
                scale=1.0/colmax[i];
                if(!isfinite((double)scale) || scale<=0.0) scale=1.0;
            }
            colweights[i]=(LIS_SCALAR)scale;
        }
    }

    if(md) {
        err=lis_ilut_md_permute(A,P,perm,inv,weights,colweights);if(err)goto cleanup;
    } else {
    for(i=0;i<n;i++)
    {
        old=perm[i];
        for(k=A->ptr[old];k<A->ptr[old+1];k++)
        {
            other=A->index[k];
            if(other<0 || other>=n) { err=LIS_ERR_ILL_ARG; goto cleanup; }
            entry=weights[i]*A->value[k];
            if(colweights) entry*=colweights[inv[other]];
            if(!isfinite((double)entry))
            { err=LIS_ERR_ILL_ARG; goto cleanup; }
            err=lis_matrix_set_value(LIS_INS_VALUE,i,inv[other],entry,P);
            if(err) goto cleanup;
        }
    }
    err=lis_matrix_assemble(P);
    if(err) goto cleanup;
    }

    solver->A=P;
    err=solver->ilutp_enabled ?
        lis_precon_create_ilutp_csr(solver,precon) :
        lis_precon_create_ilut_csr(solver,precon);
    solver->A=A;
    if(err) goto cleanup;
attach:
    precon->ilut_perm=perm; perm=NULL;
    precon->ilut_row_scale=weights; weights=NULL;
    precon->ilut_col_scale=colweights; colweights=NULL;
    err=lis_vector_duplicate(A,&precon->ilut_work_b);
    if(err) goto cleanup;
    err=lis_vector_duplicate(A,&precon->ilut_work_x);

cleanup:
    solver->A=A;
    if(P) lis_matrix_destroy(P);
    lis_free(perm);
    lis_free(inv);
    lis_free(weights);
    lis_free(colweights);
    lis_free(colmax);
    lis_free(degree);
    lis_free(graphptr);
    lis_free(cursor);
    lis_free(edges);
    lis_free(queue);
    lis_free(seen);
    return err;
#endif
}


/* Read-only factor statistics for convergence/pivot diagnostics.
 * D stores reciprocal pivots. Packed L/U keep their symbolic nnz.
 */
LIS_INT
lis_precon_ilut_factor_stats(LIS_PRECON precon, LIS_INT *nnz_l,
                            LIS_INT *nnz_u, LIS_REAL *min_pivot,
                            LIS_REAL *max_pivot)
{
    LIS_INT i;
    LIS_REAL v;
    if(!precon || precon->precon_type!=LIS_PRECON_TYPE_ILUT ||
       !precon->L || !precon->U || !precon->D ||
       !nnz_l || !nnz_u || !min_pivot || !max_pivot)
        return LIS_ERR_ILL_ARG;
    *nnz_l=0; *nnz_u=0;
    *min_pivot=LIS_SCALAR_MAX; *max_pivot=0.0;
    for(i=0;i<precon->D->n;i++)
    {
        *nnz_l+=precon->L->nnz[i];
        *nnz_u+=precon->U->nnz[i];
#if defined(_COMPLEX) || defined(USE_COMPLEX)
        v=(LIS_REAL)cabs(precon->D->value[i]);
#else
        v=(LIS_REAL)fabs(precon->D->value[i]);
#endif
        if(!(v>0.0) || !isfinite((double)v))
            return LIS_ERR_ILL_ARG;
        v=1.0/v;
        if(v<*min_pivot) *min_pivot=v;
        if(v>*max_pivot) *max_pivot=v;
    }
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_create_ilut"
LIS_INT lis_precon_create_ilut(LIS_SOLVER solver, LIS_PRECON precon)
{
	LIS_INT	err;
	LIS_MATRIX A,B;

	LIS_DEBUG_FUNC_IN;

    if(solver->ilutp_memory.configured && solver->ilutp_memory.budget){
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"-ilutp_budget requires a non-MPI real64/int32 build\n");
        LIS_DEBUG_FUNC_OUT;
        return LIS_ERR_NOT_IMPLEMENTED;
#else
        if(sizeof(LIS_SCALAR)!=8 || sizeof(LIS_INT)!=4 || !solver->A ||
           solver->A->matrix_type!=LIS_MATRIX_CSR ||
           solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"-ilutp_budget requires real64/int32 CSR and double solver arithmetic\n");
            LIS_DEBUG_FUNC_OUT;
            return LIS_ERR_NOT_IMPLEMENTED;
        }
#endif
    }

    /* Direct packed symbolic FP32 is cold-start only. Numeric reuse
     * still requires writable FP64 numerical rows. */
    if(solver->ilutp_enabled==LIS_ILUTP_FP32)
    {
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"ILUTP FP32 requires a non-MPI real build");
        return LIS_ERR_NOT_IMPLEMENTED;
#else
        if(sizeof(LIS_SCALAR)!=8 || !solver->A ||
           solver->A->matrix_type!=LIS_MATRIX_CSR ||
           solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "ILUTP FP32 requires real-double CSR and double solver arithmetic");
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(solver->ilutp_reuse || (solver->ilutp_md && !solver->ilutp_symbolic) ||
           (solver->ilutp_symbolic && (sizeof(float)!=4 || FLT_RADIX!=2 ||
              FLT_MANT_DIG!=24 || FLT_MAX_EXP!=128)))
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "ILUTP FP32 requires binary32 symbolic storage, no numeric reuse, and symbolic LU for MD");
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(solver->ilut_ras_overlap>=0 || solver->ilut_schur ||
           solver->options[LIS_OPTIONS_ADDS])
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "ILUTP FP32 does not support RAS, Schur or additive Schwarz");
            return LIS_ERR_NOT_IMPLEMENTED;
        }
        if(solver->precon_half_mode!=LIS_PRECON_HALF_OFF)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
                "ILUTP FP32 cannot be combined with FP16 storage");
            return LIS_ERR_NOT_IMPLEMENTED;
        }
#endif
    }

    if(solver->ilutp_symbolic || solver->ilutp_md || solver->ilutp_reuse)
    {
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
        return LIS_ERR_NOT_IMPLEMENTED;
#else
        if(!solver->ilutp_symbolic || !solver->ilutp_enabled || !solver->ilutp_full ||
           solver->ilutp_threshold!=0.0 || sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8 ||
           solver->ilut_rcm || solver->ilut_row_scale || solver->ilut_equil ||
           solver->ilut_ras_overlap>=0 || solver->ilut_schur ||
           solver->A->matrix_type!=LIS_MATRIX_CSR ||
           solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DOUBLE ||
           solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
           solver->options[LIS_OPTIONS_ADDS] ||
           solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
           (solver->ilutp_reuse && !solver->ilutp_md))
            return LIS_ERR_NOT_IMPLEMENTED;
#endif
    }
	if(solver->ilut_ras_overlap>=0 || solver->ilut_schur)
	{
		if(solver->ilut_ras_overlap<0) return LIS_ERR_ILL_ARG;
		err=lis_precon_create_ilut_ras(solver,precon);
		if(err) return err;
		return LIS_SUCCESS;
	}

	if(solver->ilutp_full && !solver->ilutp_enabled)
	{
		LIS_SETERR(LIS_ERR_ILL_ARG, "-ilutp_full requires -ilutp 1");
		return LIS_ERR_ILL_ARG;
	}
	if((solver->ilut_rcm || solver->ilut_row_scale ||
        solver->ilutp_enabled || solver->ilut_equil) &&
	   solver->A->matrix_type!=LIS_MATRIX_CSR)
	{
		LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
		    "ILUT RCM, row scaling, Equil and ILUTP require serial CSR input");
		return LIS_ERR_NOT_IMPLEMENTED;
	}

	switch( solver->A->matrix_type )
	{
	case LIS_MATRIX_CSR:
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
		/* Cold-start real CSR switches from Caio's updated #314. Keep
		 * full/symbolic/packed/reuse paths on their established kernels. */
		if(solver->A->nprocs==1 && solver->A->n==solver->A->gn &&
		   solver->precon_half_mode==LIS_PRECON_HALF_OFF &&
		   solver->ilutp_enabled!=LIS_ILUTP_FP32 && !solver->ilutp_full &&
		   !solver->ilutp_full_limit && !solver->ilutp_symbolic && !solver->ilutp_md && !solver->ilutp_reuse &&
		   /* An explicit bounded ILUTP request belongs to the opt-in
		    * ordered CSR kernel, not the unrelated block cold-start path. */
		   !(solver->ilutp_enabled && lis_ilutp_exp_requested(solver)) &&
		   (solver->ilut_rcm || solver->ilut_row_scale || solver->ilut_equil || solver->ilutp_enabled) &&
		   (solver->options[LIS_OPTIONS_PRECISION]==LIS_PRECISION_DEFAULT ||
		    !(solver->ilutp_enabled || solver->ilut_row_scale || solver->ilut_equil)))
			err=lis_precon_create_ilutblk(solver,precon,0.0);
		else
#endif
		err = (solver->ilut_rcm || solver->ilut_row_scale ||
		       solver->ilutp_enabled || solver->ilut_equil) ?
			lis_ilut_ordered_create(solver,precon) :
			lis_precon_create_ilut_csr(solver,precon);

		/* lis_psolve_xxx / lis_psolveh_xxx already contain these
		 * exact CSR dispatch functions at static initialization.
		 * Do not write shared dispatch tables in worker threads. */

		break;

	case LIS_MATRIX_OPERATOR:
	case LIS_MATRIX_USER:
		if(
			solver->A->nprocs==1
			&&
			solver->A->n==solver->A->gn)
		{
			err =
				lis_precon_create_ilut_csr(
					solver,
					precon);

			break;
		}

		/*
		 * USER callbacks expose global column indices.  Direct
		 * row access currently requires serial numbering.
		 * Distributed USER matrices retain the existing explicit
		 * conversion fallback.
		 */
		/* fall through */

	default:
		A = solver->A;
		err = lis_matrix_duplicate(A,&B);
		if( err ) return err;
		lis_matrix_set_type(B,LIS_MATRIX_CSR);
		err = lis_matrix_convert(A,B);
		if( err ) { lis_matrix_destroy(B); return err; }
		solver->A = B;
		err = lis_precon_create_ilut_csr(solver,precon);
		lis_matrix_destroy(B);
		solver->A = A;
		break;
	}

	if( err ) return err;

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(solver->ilutp_enabled==LIS_ILUTP_FP32)
    {
        if(solver->ilutp_symbolic) {
            if(!precon->ilutp_fp32_l || !precon->ilutp_fp32_u ||
               !precon->ilutp_symbolic_valid)return LIS_ERR_ILL_ARG;
        } else {
            err=lis_ilutp_pack_fp32(precon);
            if(err)return err;
        }
    }
#endif

    /* Compressed ILUTP must never enter the legacy FP16 conversion. */
    if(solver->ilutp_enabled!=LIS_ILUTP_FP32)
    {
        err=lis_precon_refresh_half_ilut(solver,precon);
        if(err)return err;
    }
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    err=reuse_attach(solver,precon);if(err)return err;
#endif

	LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}



#undef __FUNC__
#define __FUNC__ "lis_precon_create_ilut_csr"
LIS_INT lis_precon_create_ilut_csr(LIS_SOLVER solver, LIS_PRECON precon)
{
	if( solver->A->matrix_type==LIS_MATRIX_CSR &&
	    solver->precon_half_mode==LIS_PRECON_HALF_OFF &&
	    !solver->ilut_rcm && !solver->ilut_row_scale &&
	    !solver->ilutp_enabled && !solver->ilut_equil )
	{
		return lis_precon_create_ilutblk(solver,precon,0.0);
	}

#ifdef _OPENMP
	LIS_INT	err;
	LIS_INT	i,j,k,jj;
	LIS_INT	is,ie,my_rank,nprocs;
	LIS_INT	n,lfil,len,matrix_nnz,row_err,get_err;
	LIS_SCALAR t,tol,m;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;

	LIS_REAL tnorm,tolnorm,pivot_tol,row_scale,rt;
	LIS_SCALAR fact,lxu,*wn,*w;
	LIS_INT	lenu,lenl,col,jpos,jrow,upos;
	LIS_INT	*jbuf,*iw;
	LIS_PRECON_ROW_SOURCE *rows,*row;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	tol    = solver->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN];
	pivot_tol = solver->params[
	    LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];

	err = lis_precon_check_ilu_pivot_tol(
	    A,pivot_tol);
	if( err ) return err;
	m      = solver->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN];
	err = lis_precon_row_source_count_nnz(
		A,
		&matrix_nnz);
	if( err ) return err;
	lfil   = (LIS_INT)((double)matrix_nnz/(2.0*n))*m;
	nprocs = omp_get_max_threads();

	L      = NULL;
	U      = NULL;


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

	w   = (LIS_SCALAR *)lis_malloc(nprocs*(n+1)*sizeof(LIS_SCALAR),"lis_precon_create_ilut_csr::w");
	if( w==NULL )
	{
		LIS_SETERR_MEM(nprocs*(n+1)*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}
	wn = (LIS_SCALAR *)lis_malloc(nprocs*n*sizeof(LIS_SCALAR),"lis_precon_create_ilut_csr::w");
	if( wn==NULL )
	{
		LIS_SETERR_MEM(nprocs*n*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	jbuf   = (LIS_INT *)lis_malloc(nprocs*n*sizeof(LIS_INT),"lis_precon_create_ilut_csr::iw");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(nprocs*n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	iw   = (LIS_INT *)lis_malloc(nprocs*n*sizeof(LIS_INT),"lis_precon_create_ilut_csr::iw");
	if( iw==NULL )
	{
		LIS_SETERR_MEM(nprocs*n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}



	rows = (LIS_PRECON_ROW_SOURCE *)lis_malloc(
		nprocs*sizeof(LIS_PRECON_ROW_SOURCE),
		"lis_precon_create_ilut_csr::rows");

	if( rows==NULL )
	{
		LIS_SETERR_MEM(
			nprocs*sizeof(LIS_PRECON_ROW_SOURCE));

		lis_free2(
			4,
			w,
			iw,
			wn,
			jbuf);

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
			while(j>0)
			{
				j--;

				lis_precon_row_source_destroy(
					&rows[j]);
			}

			lis_free(rows);

			lis_free2(
				4,
				w,
				iw,
				wn,
				jbuf);

			lis_matrix_ilu_destroy(L);
			lis_matrix_ilu_destroy(U);
			lis_vector_destroy(D);

			return err;
		}
	}

	row_err = LIS_SUCCESS;

	#pragma omp parallel private(is,ie,my_rank,i,j,k,jj,tnorm,tolnorm,len,lenu,lenl,col,t,jpos,jrow,fact,lxu,upos,get_err,row,row_scale,rt)
	{
		my_rank  = omp_get_thread_num();
		row = &rows[my_rank];
		LIS_GET_ISIE(my_rank,nprocs,n,is,ie);

		for(i=is;i<ie;i++) iw[my_rank*n+i] = -1;

		for(i=is;i<ie;i++)
		{
			get_err = LIS_SUCCESS;

			if( (A->matrix_type==LIS_MATRIX_USER || A->matrix_type==LIS_MATRIX_OPERATOR) )
			{
				/*
				 * USER row callbacks are serialized until the
				 * callback API has an explicit thread-safety
				 * capability.  Row factorization remains parallel.
				 */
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

			tnorm = 0;
			row_scale = 0.0;
			k = 0;

			for(j=0;j<row->nnz;j++)
			{
				jj = row->index[j];
				rt = fabs(row->value[j]);

				if( rt>row_scale )
				{
					row_scale = rt;
				}

				if( jj<is || jj>=ie )
				{
					continue;
				}

				tnorm += rt;
				k++;
			}

			tnorm   = tnorm / (double)k;
			tolnorm = tol * tnorm;

			lenu = 0;
			lenl = 0;

			jbuf[my_rank*n+i] = i;
			w[my_rank*n+i] = 0;
			iw[my_rank*n+i] = i;

			for(j=0;j<row->nnz;j++)
			{
				col = row->index[j];

				if( col<is || col>=ie )
				{
					continue;
				}

				t = row->value[j];

				if( col < i )
				{
					jbuf[my_rank*n+lenl] = col;
					iw[my_rank*n+col] = lenl;
					w[my_rank*n+lenl] = t;
					lenl++;
				}
				else if( col == i )
				{
					w[my_rank*n+i] = t;
				}
				else
				{
					lenu++;
					jpos = i + lenu;
					jbuf[my_rank*n+jpos] = col;
					iw[my_rank*n+col] = jpos;
					w[my_rank*n+jpos] = t;
				}
			}

			j = -1;
			len = 0;

			while( ++j < lenl )
			{
				jrow = jbuf[my_rank*n+j];
				jpos = j;
				for(k=j+1;k<lenl;k++)
				{
					if( jbuf[my_rank*n+k]<jrow )
					{
						jrow = jbuf[my_rank*n+k];
						jpos = k;
					}
				}
				if( jpos!=j )
				{
					col = jbuf[my_rank*n+j];
					jbuf[my_rank*n+j] = jbuf[my_rank*n+jpos];
					jbuf[my_rank*n+jpos] = col;
					iw[my_rank*n+jrow] = j;
					iw[my_rank*n+col] = jpos;
					t = w[my_rank*n+j];
					w[my_rank*n+j] = w[my_rank*n+jpos];
					w[my_rank*n+jpos] = t;
				}
				fact = w[my_rank*n+j] * D->value[jrow];
				w[my_rank*n+j] = fact;
				iw[my_rank*n+jrow] = -1;

				for(k=0;k<U->nnz[jrow];k++)
				{
					col = U->index[jrow][k];
					jpos = iw[my_rank*n+col];
					lxu = -fact * U->value[jrow][k];

					if( fabs(lxu) < tolnorm && jpos==-1 ) continue;
					if( col >= i )
					{
						if( jpos == -1 )
						{
							lenu++;
							upos = i + lenu;
							jbuf[my_rank*n+upos] = col;
							iw[my_rank*n+col] = upos;
							w[my_rank*n+upos] = lxu;
						}
						else
						{
							w[my_rank*n+jpos] += lxu;
						}
					}
					else
					{
						if( jpos == -1 )
						{
							jbuf[my_rank*n+lenl] = col;
							iw[my_rank*n+col] = lenl;
							w[my_rank*n+lenl] = lxu;
							lenl++;
						}
						else
						{
							w[my_rank*n+jpos] += lxu;
						}
					}
				}
			}

			iw[my_rank*n+i] = -1;
			for(j=0;j<lenu;j++)
			{
				iw[ my_rank*n+jbuf[my_rank*n+i+j+1] ] = -1;
			}

			if( pivot_tol>0.0 )
			{
			    w[my_rank*n+i] =
			        lis_precon_regularize_ilu_pivot(
			            w[my_rank*n+i],
			            row_scale,
			            pivot_tol);
			}
			D->value[i] = 1.0 / w[my_rank*n+i];


			len = _min(lfil,lenl);
			for(j=0;j<lenl;j++)
			{
				wn[my_rank*n+j] = -fabs(w[my_rank*n+j]);
				iw[my_rank*n+j] = j;
			}
			lis_sort_di(0,lenl-1,&wn[my_rank*n],&iw[my_rank*n]);
			lis_sort_i(0,len-1,&iw[my_rank*n]);
			
			L->nnz[i] = len;
			if( len>0 )
			{
				L->index[i] = (LIS_INT *)malloc(len*sizeof(LIS_INT));
				L->value[i] = (LIS_SCALAR *)malloc(len*sizeof(LIS_SCALAR));
			}
			for(j=0;j<len;j++)
			{
				jpos = iw[my_rank*n+j];
				L->index[i][j] = jbuf[my_rank*n+jpos];
				L->value[i][j] = w[my_rank*n+jpos];
			}
			for(j=0;j<lenl;j++) iw[my_rank*n+j] = -1;

			len = _min(lfil,lenu);
			for(j=0;j<lenu;j++)
			{
				wn[my_rank*n+j] = -fabs(w[my_rank*n+i+j+1]);
				iw[my_rank*n+j] = i+j+1;
			}
			lis_sort_di(0,lenu-1,&wn[my_rank*n],&iw[my_rank*n]);
			lis_sort_i(0,len-1,&iw[my_rank*n]);
			
			U->nnz[i] = len;
			if( len>0 )
			{
				U->index[i] = (LIS_INT *)malloc(len*sizeof(LIS_INT));
				U->value[i] = (LIS_SCALAR *)malloc(len*sizeof(LIS_SCALAR));
			}
			for(j=0;j<len;j++)
			{
				jpos = iw[my_rank*n+j];
				U->index[i][j] = jbuf[my_rank*n+jpos];
				U->value[i][j] = w[my_rank*n+jpos];
			}
			for(j=0;j<lenu;j++) iw[my_rank*n+j] = -1;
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
		lis_free2(
			4,
			w,
			iw,
			wn,
			jbuf);

		lis_matrix_ilu_destroy(L);
		lis_matrix_ilu_destroy(U);
		lis_vector_destroy(D);

		return row_err;
	}

	precon->L  = L;
	precon->U  = U;
	precon->D  = D;

	lis_free2(4,w,iw,wn,jbuf);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#else
	LIS_INT	err;
	LIS_INT	i,j,k;
	LIS_INT	n,lfil,len,matrix_nnz,get_err;
	LIS_SCALAR gamma,t,tol,m;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D;

	LIS_REAL tnorm,tolnorm,pivot_tol,row_scale,rt;
	LIS_SCALAR fact,lxu,*wn,*w;
	LIS_INT	lenu,lenl,col,jpos,jrow,upos;
	LIS_INT	*jbuf,*iw;
	LIS_PRECON_ROW_SOURCE row;

	LIS_DEBUG_FUNC_IN;


	A      = solver->A;
	n      = A->n;
	tol    = solver->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN];
	pivot_tol = solver->params[
	    LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];

	err = lis_precon_check_ilu_pivot_tol(
	    A,pivot_tol);
	if( err ) return err;
	m      = solver->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN];
	gamma  = solver->params[LIS_PARAMS_GAMMA-LIS_OPTIONS_LEN];
	err = lis_precon_row_source_count_nnz(
		A,
		&matrix_nnz);
	if( err ) return err;
	lfil   = (LIS_INT)(((double)matrix_nnz/(2.0*n))*m);

	L      = NULL;
	U      = NULL;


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

	w   = (LIS_SCALAR *)lis_malloc((n+1)*sizeof(LIS_SCALAR),"lis_precon_create_ilut_csr::w");
	if( w==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}
	wn = (LIS_SCALAR *)lis_malloc(n*sizeof(LIS_SCALAR),"lis_precon_create_ilut_csr::w");
	if( wn==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_SCALAR));
		return LIS_OUT_OF_MEMORY;
	}

	jbuf   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_precon_create_ilut_csr::iw");
	if( jbuf==NULL )
	{
		LIS_SETERR_MEM(n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	iw   = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_precon_create_ilut_csr::iw");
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
			4,
			w,
			iw,
			wn,
			jbuf);

		lis_matrix_ilu_destroy(L);
		lis_matrix_ilu_destroy(U);
		lis_vector_destroy(D);

		return err;
	}

	for(i=0;i<n;i++) iw[i] = -1;

	for(i=0;i<n;i++)
	{
		get_err =
			lis_precon_row_source_get(
				&row,
				i);

		if( get_err )
		{
			lis_precon_row_source_destroy(
				&row);

			lis_free2(
				4,
				w,
				iw,
				wn,
				jbuf);

			lis_matrix_ilu_destroy(L);
			lis_matrix_ilu_destroy(U);
			lis_vector_destroy(D);

			return get_err;
		}

		tnorm = 0;
		row_scale = 0.0;

		for(j=0;j<row.nnz;j++)
		{
			rt = fabs(row.value[j]);

			if( rt>row_scale )
			{
				row_scale = rt;
			}

			tnorm += rt;
		}

		tnorm   = tnorm / (double)row.nnz;
		tolnorm = tol * tnorm;

		lenu = 0;
		lenl = 0;

		jbuf[i] = i;
		w[i] = 0;
		iw[i] = i;

		for(j=0;j<row.nnz;j++)
		{
			col = row.index[j];

			#ifdef USE_MPI
				if( col>n-1 ) continue;
			#endif

			t = row.value[j];

			if( col < i )
			{
				jbuf[lenl] = col;
				iw[col] = lenl;
				w[lenl] = t;
				lenl++;
			}
			else if( col == i )
			{
				w[i] = t;
			}
			else
			{
				lenu++;
				jpos = i + lenu;
				jbuf[jpos] = col;
				iw[col] = jpos;
				w[jpos] = t;
			}
		}

		j = -1;
		len = 0;

		while( ++j < lenl )
		{
			jrow = jbuf[j];
			jpos = j;
			for(k=j+1;k<lenl;k++)
			{
				if( jbuf[k]<jrow )
				{
					jrow = jbuf[k];
					jpos = k;
				}
			}
			if( jpos!=j )
			{
				col = jbuf[j];
				jbuf[j] = jbuf[jpos];
				jbuf[jpos] = col;
				iw[jrow] = j;
				iw[col] = jpos;
				t = w[j];
				w[j] = w[jpos];
				w[jpos] = t;
			}
			fact = w[j] * D->value[jrow];
			w[j] = fact;
			iw[jrow] = -1;

			for(k=0;k<U->nnz[jrow];k++)
			{
				col = U->index[jrow][k];
				jpos = iw[col];
				lxu = -fact * U->value[jrow][k];

				if( fabs(lxu) < tolnorm && jpos==-1 ) continue;
				if( col >= i )
				{
					if( jpos == -1 )
					{
						lenu++;
						upos = i + lenu;
						jbuf[upos] = col;
						iw[col] = upos;
						w[upos] = lxu;
					}
					else
					{
						w[jpos] += lxu;
					}
				}
				else
				{
					if( jpos == -1 )
					{
						jbuf[lenl] = col;
						iw[col] = lenl;
						w[lenl] = lxu;
						lenl++;
					}
					else
					{
						w[jpos] += lxu;
					}
				}
			}
/*			for(kk=0;kk<bs;kk++)
			{
				w[bs*len+kk] = -buf_fact[kk];
			}
			jbuf[len] = jrow;
			len++;*/
		}

		iw[i] = -1;
		for(j=0;j<lenu;j++)
		{
			iw[ jbuf[i+j+1] ] = -1;
		}

		if( pivot_tol>0.0 )
		{
		    w[i] =
		        lis_precon_regularize_ilu_pivot(
		            w[i],
		            row_scale,
		            pivot_tol);
		}
		D->value[i] = 1.0 / w[i];


		len = _min(lfil,lenl);
		for(j=0;j<lenl;j++)
		{
			wn[j] = -fabs(w[j]);
			iw[j] = j;
		}
		lis_sort_di(0,lenl-1,wn,iw);
		lis_sort_i(0,len-1,iw);
		
		L->nnz[i] = len;
		if( len>0 )
		{
			L->index[i] = (LIS_INT *)malloc(len*sizeof(LIS_INT));
			L->value[i] = (LIS_SCALAR *)malloc(len*sizeof(LIS_SCALAR));
		}
		for(j=0;j<len;j++)
		{
			jpos = iw[j];
			L->index[i][j] = jbuf[jpos];
			L->value[i][j] = w[jpos];
		}
		for(j=0;j<lenl;j++) iw[j] = -1;

		len = _min(lfil,lenu);
		for(j=0;j<lenu;j++)
		{
			wn[j] = -fabs(w[i+j+1]);
			iw[j] = i+j+1;
		}
		lis_sort_di(0,lenu-1,wn,iw);
		lis_sort_i(0,len-1,iw);
		
		U->nnz[i] = len;
		if( len>0 )
		{
			U->index[i] = (LIS_INT *)malloc(len*sizeof(LIS_INT));
			U->value[i] = (LIS_SCALAR *)malloc(len*sizeof(LIS_SCALAR));
		}
		for(j=0;j<len;j++)
		{
			jpos = iw[j];
			U->index[i][j] = jbuf[jpos];
			U->value[i][j] = w[jpos];
		}
		for(j=0;j<lenu;j++) iw[j] = -1;
	}

	lis_precon_row_source_destroy(
		&row);

	precon->L  = L;
	precon->U  = U;
	precon->D  = D;

	lis_free2(4,w,iw,wn,jbuf);

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}


/* Apply in factor coordinates; no preprocessor-dependent else chains. */
/* Global factors must not enter the block-local OpenMP kernels.
 * Keep global symbolic LU and packed FP32 substitutions separate. */
#undef __FUNC__
#define __FUNC__ "lis_ilut_factor_apply"
static LIS_INT lis_ilut_factor_apply(LIS_SOLVER solver,LIS_VECTOR rhs,
                                    LIS_VECTOR sol,LIS_INT adjoint)
{
    LIS_PRECON pc=solver->precon;
    LIS_INT err;
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
    LIS_INT i,n=solver->A->n;
#endif
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(pc->ilutp_fp32_l || pc->ilutp_fp32_u)
        return lis_ilutp_fp32_apply(pc,rhs,sol,adjoint);
#endif
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(pc->ilutp_colperm && pc->ilutp_symbolic_factor && pc->ilutp_symbolic_valid) {
        LIS_INT k; LIS_SCALAR *x=sol->value; LIS_MATRIX_ILU L=pc->L,U=pc->U;
        memcpy(x,rhs->value,(size_t)n*sizeof(*x));
#if defined(_OPENMP) && !defined(USE_MPI)
        if(!adjoint && solver->ilutp_reuse>=3) {
            int ran=0;
            err=reuse_level_apply(pc,x,solver->ilutp_reuse==4,&ran);
            if(err || ran)return err;
        }
#endif
        if(!adjoint) {
            for(i=0;i<n;i++) {LIS_SCALAR v=x[i];for(k=0;k<L->nnz[i];k++) v-=L->value[i][k]*x[L->index[i][k]];x[i]=v;}
            for(i=n;i-->0;) {LIS_SCALAR v=x[i];for(k=0;k<U->nnz[i];k++) v-=U->value[i][k]*x[U->index[i][k]];x[i]=pc->D->value[i]*v;}
        } else {
            for(i=0;i<n;i++) {x[i]*=pc->D->value[i];for(k=0;k<U->nnz[i];k++) x[U->index[i][k]]-=U->value[i][k]*x[i];}
            for(i=n;i-->0;) for(k=0;k<L->nnz[i];k++) x[L->index[i][k]]-=L->value[i][k]*x[i];
        }
        return LIS_SUCCESS;
    }
#endif
    pc->ilut_apply_active=1;
    err=adjoint ? lis_psolveh_ilut_csr(solver,rhs,sol) :
                  lis_psolve_ilut_csr(solver,rhs,sol);
    pc->ilut_apply_active=0;
    return err;
}

/*
 * Solve M = D_row P A P^T in factor-space, then map back. For the
 * Hermitian-transpose solve, D_row acts on the output, not the RHS:
 * (D_row P A P^T)^H = P A^H P^T D_row.
 * Workspace ownership is per preconditioner; concurrent applies to
 * the SAME preconditioner must be externally serialized.
 */
#undef __FUNC__
#define __FUNC__ "lis_ilut_ordered_apply"
static LIS_INT
lis_ilut_ordered_apply(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X,
                       LIS_INT adjoint)
{
    LIS_PRECON pc=solver->precon;
    LIS_INT i,j,n=solver->A->n,err;
    LIS_SCALAR colscale;
    LIS_VECTOR rhs=pc->ilut_work_b,sol=pc->ilut_work_x;
    if((pc->ilutp_fp32_l || pc->ilutp_fp32_u) &&
       (!B || !X || B->n!=n || X->n!=n ||
        B->precision!=LIS_PRECISION_DEFAULT ||
        X->precision!=LIS_PRECISION_DEFAULT))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP FP32 requires matching default-precision input and output vectors");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    if(pc->ilutp_symbolic_factor && !pc->ilutp_symbolic_valid)
        return LIS_ERR_ILL_ARG;
    if(!rhs || !sol || !pc->ilut_perm || !pc->ilut_row_scale)
        return LIS_ERR_ILL_ARG;
#ifdef _OPENMP
    /* Changing OMP_NUM_THREADS after ILUTP construction must not silently
     * apply a permutation through the block-parallel ILUT kernels. */
    if(pc->ilutp_colperm && omp_get_max_threads()!=1 &&
       !(pc->ilutp_symbolic_factor && pc->ilutp_symbolic_valid))
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "ILUTP apply requires one active OpenMP thread");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
#endif

    /*
     * Factor R P A P^T C Q = L U, where C is in pre-pivot coordinates.
     * Forward: P^T C Q (LU)^-1 R P.
     * Adjoint: P^T R^H (LU)^-H Q^T C^H P.
     */
    for(i=0;i<n;i++)
    {
        j=(adjoint && pc->ilutp_colperm) ?
            pc->ilutp_colperm[i] : i;
        colscale=pc->ilut_col_scale ?
            pc->ilut_col_scale[j] : (LIS_SCALAR)1.0;
        rhs->value[i]=B->value[pc->ilut_perm[j]] *
            (adjoint ? colscale : pc->ilut_row_scale[i]);
    }
    err=lis_ilut_factor_apply(solver,rhs,sol,adjoint);
    if(err) return err;
    for(i=0;i<n;i++)
    {
        j=(!adjoint && pc->ilutp_colperm) ?
            pc->ilutp_colperm[i] : i;
        colscale=pc->ilut_col_scale ?
            pc->ilut_col_scale[j] : (LIS_SCALAR)1.0;
        X->value[pc->ilut_perm[j]] =
            sol->value[i] *
            (adjoint ? pc->ilut_row_scale[i] : colscale);
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
        if((pc->ilutp_fp32_l || pc->ilutp_fp32_u) &&
           !isfinite((double)X->value[pc->ilut_perm[j]]))
        {
            LIS_SETERR(LIS_BREAKDOWN,"ILUTP FP32 produced a nonfinite output");
            return LIS_BREAKDOWN;
        }
#endif
    }
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_psolve_ilut_csr"
LIS_INT lis_psolve_ilut_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
	/* The packed factor may only be accessed via the ordered dispatcher. */
	if(solver && solver->precon &&
	   (solver->precon->ilutp_fp32_l || solver->precon->ilutp_fp32_u) &&
	   (!solver->precon->ilut_perm || solver->precon->ilut_apply_active))
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP FP32 requires the ordered dispatcher");
		return LIS_ERR_ILL_ARG;
	}
	if(solver && solver->precon && solver->precon->ilut_ras)
		return lis_psolve_ilut_ras(solver,B,X);
	if(solver && solver->precon && solver->precon->bptr && !solver->precon->ilut_work_b)
		return lis_psolve_ilutblk(solver,B,X);
	if(solver && solver->precon && solver->precon->ilut_perm &&
	   !solver->precon->ilut_apply_active)
		return lis_ilut_ordered_apply(solver,B,X,0);
	if(solver && solver->precon && solver->precon->bptr)
		return lis_psolve_ilutblk(solver,B,X);
#ifdef _OPENMP
	LIS_INT i,j,jj,n;
	LIS_INT nprocs,my_rank,is,ie;
	LIS_SCALAR *x;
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
			nprocs = omp_get_max_threads();
			#pragma omp parallel private(i,j,jj,is,ie,my_rank)
			{
				my_rank = omp_get_thread_num();
				LIS_GET_ISIE(my_rank,nprocs,n,is,ie);
				for(i=is; i<ie; i++)
				{
					for(j=0;j<L->nnz[i];j++)
					{
						jj    = L->index[i][j];
						x[i] -= L->value[i][j] * x[jj];
					}
				}
				for(i=ie-1; i>=is; i--)
				{
					for(j=0;j<U->nnz[i];j++)
					{
						jj    = U->index[i][j];
						x[i] -= U->value[i][j] * x[jj];
					}
					x[i] = D->value[i] * x[i];
				}
			}
	#ifdef USE_QUAD_PRECISION
		}
		else
		{
			lis_vector_copyex_mm(B,X);
			nprocs = omp_get_max_threads();
			#ifndef USE_SSE2
				#pragma omp parallel private(i,j,jj,is,ie,my_rank,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
			#else
				#pragma omp parallel private(i,j,jj,is,ie,my_rank,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
			#endif
			{
				my_rank = omp_get_thread_num();
				LIS_GET_ISIE(my_rank,nprocs,n,is,ie);
				for(i=is; i<ie; i++)
				{
					for(j=0;j<L->nnz[i];j++)
					{
						jj    = L->index[i][j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-L->value[i][j]);
						#else
							LIS_QUAD_FMAD_SSE2(x[i],xl[i],x[i],xl[i],x[jj],xl[jj],-L->value[i][j]);
						#endif
/*						x[i] -= L->value[i][j] * x[jj];*/
					}
				}
				for(i=ie-1; i>=is; i--)
				{
					for(j=0;j<U->nnz[i];j++)
					{
						jj    = U->index[i][j];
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
/*					x[i] = D->value[i] * x[i];*/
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
					jj    = L->index[i][j];
					x[i] -= L->value[i][j] * x[jj];
				}
			}
			for(i=n-1; i>=0; i--)
			{
				for(j=0;j<U->nnz[i];j++)
				{
					jj    = U->index[i][j];
					x[i] -= U->value[i][j] * x[jj];
				}
				x[i] = D->value[i] * x[i];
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
#define __FUNC__ "lis_psolveh_ilut_csr"
LIS_INT lis_psolveh_ilut_csr(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
	/* The packed factor may only be accessed via the ordered dispatcher. */
	if(solver && solver->precon &&
	   (solver->precon->ilutp_fp32_l || solver->precon->ilutp_fp32_u) &&
	   (!solver->precon->ilut_perm || solver->precon->ilut_apply_active))
	{
		LIS_SETERR(LIS_ERR_ILL_ARG,"ILUTP FP32 requires the ordered dispatcher");
		return LIS_ERR_ILL_ARG;
	}
	if(solver && solver->precon && solver->precon->ilut_ras)
		return lis_psolveh_ilut_ras(solver,B,X);
	if(solver && solver->precon && solver->precon->bptr && !solver->precon->ilut_work_b)
		return lis_psolveh_ilutblk(solver,B,X);
	if(solver && solver->precon && solver->precon->ilut_perm &&
	   !solver->precon->ilut_apply_active)
		return lis_ilut_ordered_apply(solver,B,X,1);
	if(solver && solver->precon && solver->precon->bptr)
		return lis_psolveh_ilutblk(solver,B,X);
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
	nprocs = omp_get_max_threads();

	#ifdef USE_QUAD_PRECISION
		if( B->precision==LIS_PRECISION_DEFAULT )
		{
	#endif
			lis_vector_copy(B,X);
			#pragma omp parallel private(i,j,jj,is,ie,my_rank)
			{
				my_rank = omp_get_thread_num();
				LIS_GET_ISIE(my_rank,nprocs,n,is,ie);

				for(i=is;i<ie;i++)
				{
					x[i] = conj(D->value[i]*x[i]);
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
			nprocs = omp_get_max_threads();
			#ifndef USE_SSE2
				#pragma omp parallel private(i,j,jj,is,ie,my_rank,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
			#else
				#pragma omp parallel private(i,j,jj,is,ie,my_rank,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
			#endif
			{
				my_rank = omp_get_thread_num();
				LIS_GET_ISIE(my_rank,nprocs,n,is,ie);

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
/*						x[jj] -= conj(U->value[i][j]) * x[i];*/
					}
				}
				for(i=ie-1;i>=is;i--)
				{
					for(j=0;j<L->nnz[i];j++)
					{
						jj     = L->index[i][j];
						#ifndef USE_SSE2
							LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(L->value[i][j]));
						#else
							LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-conj(L->value[i][j]));
						#endif
/*						x[jj] -= conj(L->value[i][j]) * x[i];*/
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
				x[i] = D->value[i]*x[i];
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
/*				x[i] = D->value[i]*x[i];*/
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
						LIS_QUAD_FMAD(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-L->value[i][j]);
					#else
						LIS_QUAD_FMAD_SSE2(x[jj],xl[jj],x[jj],xl[jj],x[i],xl[i],-L->value[i][j]);
					#endif
/*					x[jj] -= L->value[i][j] * x[i];*/
				}
			}
		}
	#endif

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
#endif
}

