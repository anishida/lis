/* Copyright (C) 2005 The Scalable Software Infrastructure Project.
 *
 * Generic cached CSR materialization for row-backed matrices.
 */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <stdint.h>
#include <limits.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef USE_MPI
#include <mpi.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#include "lislib.h"
#include "lis_matrix_materialize.h"
#include "lis_matrix_operator.h"
#include "lis_solver_capabilities.h"

#undef __FUNC__
#define __FUNC__ "lis_matrix_materialize_csr_cached"

struct LIS_MATRIX_CSR_CACHE_STRUCT
{
    LIS_MATRIX source;
    LIS_MATRIX csr;
    uint64_t structure_stamp;
    uint64_t value_stamp;
    LIS_INT valid,force_refresh;
    /* Monotonic CSR object revision; refresh of values is not a rebuild. */
    uint64_t epoch;
};

#define LIS_MATERIALIZE_HASH_OFFSET UINT64_C(1469598103934665603)
#define LIS_MATERIALIZE_HASH_PRIME  UINT64_C(1099511628211)

static uint64_t
lis_matrix_materialize_hash_word(uint64_t hash,uint64_t value)
{
    hash^=value;
    hash*=LIS_MATERIALIZE_HASH_PRIME;
    return hash;
}

static uint64_t
lis_matrix_materialize_hash_bytes(
    uint64_t hash,
    const void *data,
    size_t size)
{
    const unsigned char *p=(const unsigned char *)data;
    size_t i;

    for(i=0;i<size;i++)
    {
        hash^=(uint64_t)p[i];
        hash*=LIS_MATERIALIZE_HASH_PRIME;
    }
    return hash;
}

static LIS_INT
lis_matrix_materialize_source_stamp(
    LIS_MATRIX A,
    uint64_t *structure_stamp,
    uint64_t *value_stamp,
    LIS_INT depth)
{
    LIS_UNSIGNED_INT sg=0,vg=0;
    uint64_t hs=LIS_MATERIALIZE_HASH_OFFSET;
    uint64_t hv=LIS_MATERIALIZE_HASH_OFFSET;
    LIS_INT err;

    if(A==NULL || structure_stamp==NULL || value_stamp==NULL || depth>64)
        return LIS_ERR_ILL_ARG;

    err=lis_matrix_get_generation(A,&sg,&vg);
    if(err) return err;

    hs=lis_matrix_materialize_hash_word(hs,(uint64_t)(uintptr_t)A);
    hs=lis_matrix_materialize_hash_word(hs,(uint64_t)A->matrix_type);
    hs=lis_matrix_materialize_hash_word(hs,(uint64_t)sg);

    hv=lis_matrix_materialize_hash_word(hv,(uint64_t)(uintptr_t)A);
    hv=lis_matrix_materialize_hash_word(hv,(uint64_t)A->matrix_type);
    hv=lis_matrix_materialize_hash_word(hv,(uint64_t)vg);

    if(A->matrix_type==LIS_MATRIX_OPERATOR)
    {
        uint64_t as,avs,bs,bvs;

        if(A->operator_A==NULL)
            return LIS_ERR_ILL_ARG;

        err=lis_matrix_materialize_source_stamp(
            A->operator_A,&as,&avs,depth+1);
        if(err) return err;
        hs=lis_matrix_materialize_hash_word(hs,as);
        hv=lis_matrix_materialize_hash_word(hv,avs);

        if(A->operator_scale!=NULL)
        {
            if(A->operator_B!=NULL || A->operator_scale->n!=A->n ||
               A->operator_scale->gn!=A->gn)
                return LIS_ERR_ILL_ARG;

            /*
             * A scale vector can be changed in place without replacing
             * its address. Fingerprint its values to invalidate cached CSR
             * even when the application has not marked the operator.
             */
            if(A->n<0 || (size_t)A->n>SIZE_MAX/sizeof(LIS_SCALAR) ||
               (A->n>0 && A->operator_scale->value==NULL))
                return LIS_ERR_ILL_ARG;
            hv=lis_matrix_materialize_hash_word(
                hv,(uint64_t)(uintptr_t)A->operator_scale);
            hv=lis_matrix_materialize_hash_bytes(
                hv,A->operator_scale->value,
                (size_t)A->n*sizeof(LIS_SCALAR));
        }
        else
        {
            if(A->operator_B==NULL)
                return LIS_ERR_ILL_ARG;

            err=lis_matrix_materialize_source_stamp(
                A->operator_B,&bs,&bvs,depth+1);
            if(err) return err;

            hs=lis_matrix_materialize_hash_word(hs,bs);
            hv=lis_matrix_materialize_hash_word(hv,bvs);
            hv=lis_matrix_materialize_hash_bytes(
                hv,&A->operator_alpha,sizeof(A->operator_alpha));
            hv=lis_matrix_materialize_hash_bytes(
                hv,&A->operator_beta,sizeof(A->operator_beta));
        }
    }

    *structure_stamp=hs;
    *value_stamp=hv;
    return LIS_SUCCESS;
}


/*
 * Concurrent row reads are only legal when every USER leaf opts in.
 * Each OpenMP worker owns a separate LIS_PRECON_ROW_SOURCE and its scratch.
 * The fallback remains serial for unsafe callbacks and small problems.
 */
/*
 * USER matrices in MPI builds need not have a communication table.
 * Allocate an independent cache-owned CSR target with the same distribution.
 */
#ifdef USE_MPI
static LIS_INT
lis_matrix_materialize_create_target(LIS_MATRIX source,LIS_MATRIX *out)
{
    LIS_INT err;
    *out=NULL;
    err=lis_matrix_create(source->comm,out);
    if(err) return err;
    err=lis_matrix_set_size(*out,source->n,source->gn);
    if(err)
    {
        lis_matrix_destroy(*out);
        *out=NULL;
    }
    return err;
}
#endif

#ifdef _OPENMP
static LIS_INT
lis_matrix_materialize_rows_parallel_safe(LIS_MATRIX A,LIS_INT depth)
{
    if(A==NULL || depth>64 || A->nprocs!=1 || A->n!=A->gn)
        return LIS_FALSE;

    switch(A->matrix_type)
    {
    case LIS_MATRIX_CSR:
        return LIS_TRUE;
    case LIS_MATRIX_USER:
        return A->user_get_row!=NULL &&
               A->user_get_row_thread_safe==LIS_TRUE;
    case LIS_MATRIX_OPERATOR:
        if(A->operator_A==NULL ||
           !lis_matrix_materialize_rows_parallel_safe(A->operator_A,depth+1))
            return LIS_FALSE;
        if(A->operator_scale!=NULL)
            return A->operator_B==NULL &&
                   A->operator_scale->value!=NULL;
        return lis_matrix_materialize_rows_parallel_safe(
            A->operator_B,depth+1);
    default:
        return LIS_FALSE;
    }
}

static LIS_INT
lis_matrix_materialize_use_parallel_rows(LIS_MATRIX A)
{
    return A!=NULL && A->n>=1024 && omp_get_max_threads()>1 &&
           !omp_in_parallel() &&
           lis_matrix_materialize_rows_parallel_safe(A,0);
}

/*
 * mode=0: count entries per row; mode=1: fill CSR.
 * On fill, row bounds must match the counted structure.
 */
static LIS_INT
lis_matrix_materialize_parallel_rows(
    LIS_MATRIX A,
    LIS_INT mode,
    LIS_INT *counts,
    const LIS_INT *ptr,
    LIS_INT *index,
    LIS_SCALAR *value)
{
    LIS_INT error=LIS_SUCCESS;

    #pragma omp parallel
    {
        LIS_PRECON_ROW_SOURCE row;
        LIS_INT i,local_error,ready;
        local_error=lis_precon_row_source_init_mode(A,&row,LIS_TRUE);
        ready=(local_error==LIS_SUCCESS);

        #pragma omp for schedule(static)
        for(i=0;i<A->n;i++)
        {
            LIS_INT k;
            if(local_error!=LIS_SUCCESS)
                continue;

            local_error=lis_precon_row_source_get(&row,i);
            if(local_error!=LIS_SUCCESS)
                continue;
            if(row.nnz<0)
            {
                local_error=LIS_ERR_ILL_ARG;
                continue;
            }
            if(mode==0)
            {
                counts[i]=row.nnz;
                continue;
            }
            if(ptr==NULL || row.nnz!=ptr[i+1]-ptr[i])
            {
                local_error=LIS_ERR_ILL_ARG;
                continue;
            }
            if(row.nnz>0 &&
               (row.index==NULL || row.value==NULL || value==NULL || index==NULL))
            {
                local_error=LIS_ERR_ILL_ARG;
                continue;
            }
            for(k=0;k<row.nnz;k++)
            {
                index[ptr[i]+k]=row.index[k];
                value[ptr[i]+k]=row.value[k];
            }
        }

        if(ready)
            lis_precon_row_source_destroy(&row);

        if(local_error!=LIS_SUCCESS)
        {
            #pragma omp critical(lis_materialize_parallel_error)
            {
                if(error==LIS_SUCCESS)
                    error=local_error;
            }
        }
    }
    return error;
}

static LIS_INT
lis_matrix_materialize_build_csr_parallel(
    LIS_MATRIX source,
    LIS_MATRIX *csr_out)
{
    LIS_MATRIX B=NULL;
    LIS_INT *counts=NULL,*ptr=NULL,*index=NULL;
    LIS_SCALAR *value=NULL;
    LIS_INT i,nnz=0,err;
    LIS_INT attached=LIS_FALSE;
    uintmax_t max_nnz=sizeof(LIS_INT)==4 ?
        (uintmax_t)INT_MAX : (uintmax_t)LLONG_MAX;

    if((uintmax_t)source->n>(uintmax_t)SIZE_MAX/sizeof(LIS_INT))
        return LIS_ERR_ILL_ARG;

    counts=(LIS_INT *)lis_malloc(
        (size_t)source->n*sizeof(LIS_INT),
        "lis_matrix_materialize_build_csr_parallel::counts");
    if(counts==NULL)
        return LIS_OUT_OF_MEMORY;

    err=lis_matrix_materialize_parallel_rows(
        source,0,counts,NULL,NULL,NULL);
    if(err) goto fail;

    for(i=0;i<source->n;i++)
    {
        if(counts[i]<0 || (uintmax_t)counts[i]>max_nnz-(uintmax_t)nnz)
        {
            err=LIS_ERR_ILL_ARG;
            goto fail;
        }
        nnz+=counts[i];
    }

#ifdef USE_MPI
    err=lis_matrix_materialize_create_target(source,&B);
#else
    /* Retain existing duplicate semantics in non-MPI builds. */
    err=lis_matrix_duplicate(source,&B);
#endif
    if(err) goto fail;

    /* The cache owns these CSR buffers even if the source does not own its data. */
    B->is_destroy=LIS_TRUE;
    err=lis_matrix_malloc_csr(source->n,nnz,&ptr,&index,&value);
    if(err) goto fail;

    ptr[0]=0;
    for(i=0;i<source->n;i++)
        ptr[i+1]=ptr[i]+counts[i];

    err=lis_matrix_materialize_parallel_rows(
        source,1,NULL,ptr,index,value);
    if(err) goto fail;

    err=lis_matrix_set_csr(nnz,ptr,index,value,B);
    if(err) goto fail;
    attached=LIS_TRUE;
    err=lis_matrix_assemble(B);
    if(err) goto fail;

    *csr_out=B;
    lis_free(counts);
    return LIS_SUCCESS;

fail:
    if(B) lis_matrix_destroy(B);
    if(ptr!=NULL && !attached)
    {
        lis_free(ptr);
        lis_free(index);
        lis_free(value);
    }
    lis_free(counts);
    return err;
}
#endif

static LIS_INT
lis_matrix_materialize_build_csr(
    LIS_MATRIX source,
    LIS_MATRIX *csr_out)
{
    LIS_PRECON_ROW_SOURCE row;
    LIS_MATRIX B=NULL;
    LIS_INT *ptr=NULL,*index=NULL;
    LIS_SCALAR *value=NULL;
    LIS_INT nnz=0,cursor=0,i,k,err;
    LIS_INT row_ready=LIS_FALSE;
    LIS_INT storage_allocated=LIS_FALSE;
    LIS_INT storage_attached=LIS_FALSE;

    if(source==NULL || csr_out==NULL)
        return LIS_ERR_ILL_ARG;
    *csr_out=NULL;

    if(source->nprocs!=1 || source->n!=source->gn)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "cached CSR materialization is serial-only\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

#ifdef _OPENMP
    if(lis_matrix_materialize_use_parallel_rows(source))
        return lis_matrix_materialize_build_csr_parallel(source,csr_out);
#endif

    err=lis_precon_row_source_count_nnz(source,&nnz);
    if(err) return err;

#ifdef USE_MPI
    err=lis_matrix_materialize_create_target(source,&B);
#else
    /* Retain existing duplicate semantics in non-MPI builds. */
    err=lis_matrix_duplicate(source,&B);
#endif
    if(err) goto fail;

    /* The cache owns these CSR buffers even if the source does not own its data. */
    B->is_destroy=LIS_TRUE;

    err=lis_matrix_malloc_csr(source->n,nnz,&ptr,&index,&value);
    if(err) goto fail;
    storage_allocated=LIS_TRUE;

    err=lis_precon_row_source_init(source,&row);
    if(err) goto fail;
    row_ready=LIS_TRUE;

    ptr[0]=0;
    for(i=0;i<source->n;i++)
    {
        err=lis_precon_row_source_get(&row,i);
        if(err) goto fail;
        if(row.nnz<0 || row.nnz>nnz-cursor)
        {
            err=LIS_ERR_ILL_ARG;
            goto fail;
        }

        for(k=0;k<row.nnz;k++)
        {
            index[cursor]=row.index[k];
            value[cursor]=row.value[k];
            cursor++;
        }
        ptr[i+1]=cursor;
    }

    if(cursor!=nnz)
    {
        err=LIS_ERR_ILL_ARG;
        goto fail;
    }

    lis_precon_row_source_destroy(&row);
    row_ready=LIS_FALSE;

    err=lis_matrix_set_csr(nnz,ptr,index,value,B);
    if(err) goto fail;
    storage_attached=LIS_TRUE;

    err=lis_matrix_assemble(B);
    if(err) goto fail;

    *csr_out=B;
    return LIS_SUCCESS;

fail:
    if(row_ready)
        lis_precon_row_source_destroy(&row);
    if(B)
        lis_matrix_destroy(B);
    if(storage_allocated && !storage_attached)
    {
        lis_free(ptr);
        lis_free(index);
        lis_free(value);
    }
    return err;
}

static LIS_INT
lis_matrix_materialize_pattern_matches(
    LIS_MATRIX source,
    LIS_MATRIX csr,
    LIS_INT *matches)
{
    LIS_PRECON_ROW_SOURCE row;
    LIS_INT i,k,p0,p1,err;

    if(source==NULL || csr==NULL || matches==NULL)
        return LIS_ERR_ILL_ARG;

    *matches=LIS_FALSE;
    if(csr->matrix_type!=LIS_MATRIX_CSR ||
       source->n!=csr->n || source->gn!=csr->gn)
        return LIS_SUCCESS;

    err=lis_precon_row_source_init(source,&row);
    if(err) return err;

    for(i=0;i<source->n;i++)
    {
        err=lis_precon_row_source_get(&row,i);
        if(err) goto done;

        p0=csr->ptr[i];
        p1=csr->ptr[i+1];
        if(row.nnz!=p1-p0)
            goto mismatch;

        for(k=0;k<row.nnz;k++)
            if(row.index[k]!=csr->index[p0+k])
                goto mismatch;
    }

    *matches=LIS_TRUE;
    err=LIS_SUCCESS;
    goto done;

mismatch:
    *matches=LIS_FALSE;
    err=LIS_SUCCESS;

done:
    lis_precon_row_source_destroy(&row);
    return err;
}

static LIS_INT
lis_matrix_materialize_refresh_values(
    LIS_MATRIX source,
    LIS_MATRIX csr)
{
    LIS_PRECON_ROW_SOURCE row;
    LIS_INT i,k,p0,err;

    /*
     * Refresh stays serial: the preceding full structural verification is
     * serial too, and benchmarks did not show a consistent OpenMP benefit.
     */
    err=lis_precon_row_source_init(source,&row);
    if(err) return err;
    for(i=0;i<source->n;i++)
    {
        err=lis_precon_row_source_get(&row,i);
        if(err) break;
        p0=csr->ptr[i];
        /* A USER callback may change between the pattern and value passes.
         * Check the current row before touching the cached CSR storage. */
        if(row.nnz!=csr->ptr[i+1]-p0)
        {
            err=LIS_ERR_ILL_ARG;
            break;
        }
        for(k=0;k<row.nnz;k++)
        {
            if(row.index[k]!=csr->index[p0+k])
            {
                err=LIS_ERR_ILL_ARG;
                break;
            }
        }
        if(err) break;
        for(k=0;k<row.nnz;k++)
            csr->value[p0+k]=row.value[k];
    }
    lis_precon_row_source_destroy(&row);
    if(err) return err;

    /*
     * A solver/preconditioner may have split this cache-owned CSR matrix
     * (for example, SSOR uses the D/L/U representation). Updating the
     * canonical CSR values does not update those derived arrays. Discard
     * them so subsequent matvecs and solves use the refreshed coefficients.
     * Keep ptr/index/value and the CSR matrix object itself allocated.
     */
    if(csr->is_splited)
    {
        err=lis_matrix_DLU_destroy(csr);
        if(err) goto done;
        csr->is_splited=LIS_FALSE;
    }
    if(csr->WD!=NULL)
    {
        lis_matrix_diag_destroy(csr->WD);
        csr->WD=NULL;
    }
    csr->use_wd=0;
    csr->is_scaled=LIS_FALSE;

    err=lis_matrix_mark_values_changed(csr);

done:
    return err;
}

LIS_INT
lis_matrix_materialize_csr_owned(
    LIS_MATRIX source,
    LIS_MATRIX *csr)
{
    if(csr==NULL) return LIS_ERR_ILL_ARG;
    *csr=NULL;
    if(source==NULL) return LIS_ERR_ILL_ARG;
    return lis_matrix_materialize_build_csr(source,csr);
}

/* A per-call proof, never stored in the cache or exposed to callers.
 * The AUTO session checks the complete row pattern before retaining the
 * Jacobi preconditioner. That exact check may be consumed only by the
 * immediately following materialization for the same source/cache/epoch.
 */
typedef struct
{
    LIS_MATRIX source;
    LIS_MATRIX csr;
    LIS_MATRIX_CSR_CACHE cache;
    uint64_t structure_stamp;
    uint64_t value_stamp;
    uint64_t epoch;
} LIS_MATRIX_PATTERN_PROOF;

static LIS_INT
lis_matrix_materialize_csr_cached_impl(
    LIS_MATRIX source,
    LIS_MATRIX_CSR_CACHE *cache_io,
    LIS_MATRIX *csr,
    LIS_INT *action,
    const LIS_MATRIX_PATTERN_PROOF *proof)
{
    LIS_MATRIX_CSR_CACHE cache;
    LIS_MATRIX fresh=NULL;
    uint64_t structure_stamp,value_stamp;
    LIS_INT matches,err;

    LIS_DEBUG_FUNC_IN;

    if(source==NULL || cache_io==NULL || csr==NULL)
        return LIS_ERR_ILL_ARG;

    *csr=NULL;
    if(action) *action=LIS_MATRIX_MATERIALIZE_REBUILD;

    err=lis_matrix_materialize_source_stamp(
        source,&structure_stamp,&value_stamp,0);
    if(err) return err;

    cache=*cache_io;

    /*
     * A proof is consumed only for the exact CSR and effective generation
     * stamps verified earlier in the SAME AUTO solve. A changed cache,
     * source, epoch or stamp fails closed rather than risking a rebuild
     * while the retained Jacobi still references the cached matrix.
     */
    if(proof!=NULL &&
       (cache==NULL || !cache->valid || cache->csr==NULL ||
        cache!=proof->cache || cache->csr!=proof->csr ||
        cache->source!=proof->source || source!=proof->source ||
        cache->epoch!=proof->epoch ||
        cache->structure_stamp!=structure_stamp ||
        cache->structure_stamp!=proof->structure_stamp ||
        cache->value_stamp==value_stamp ||
        value_stamp!=proof->value_stamp))
        return LIS_ERR_ILL_ARG;

    if(cache==NULL)
    {
        err=lis_matrix_materialize_build_csr(source,&fresh);
        if(err) return err;

        cache=(LIS_MATRIX_CSR_CACHE)lis_malloc(
            sizeof(*cache),"lis_matrix_materialize_csr_cached::cache");
        if(cache==NULL)
        {
            lis_matrix_destroy(fresh);
            return LIS_OUT_OF_MEMORY;
        }
        memset(cache,0,sizeof(*cache));
        cache->source=source;
        cache->csr=fresh;
        cache->structure_stamp=structure_stamp;
        cache->value_stamp=value_stamp;
        cache->valid=LIS_TRUE;
        cache->epoch=1;
        *cache_io=cache;
        *csr=fresh;
        return LIS_SUCCESS;
    }

    if(cache->valid && !cache->force_refresh && cache->source==source &&
       cache->structure_stamp==structure_stamp &&
       cache->value_stamp==value_stamp)
    {
        *csr=cache->csr;
        if(action) *action=LIS_MATRIX_MATERIALIZE_REUSE;
        return LIS_SUCCESS;
    }

    if(cache->valid && cache->source==source &&
       cache->structure_stamp==structure_stamp)
    {
        if(proof!=NULL)
            matches=LIS_TRUE;
        else
        {
            err=lis_matrix_materialize_pattern_matches(
                source,cache->csr,&matches);
            if(err) return err;
        }

        if(matches)
        {
            /*
             * The pattern was validated in a separate pass. If a row callback
             * fails during the value pass, invalidate the cache so the next
             * call rebuilds instead of exposing a partially refreshed CSR.
             */
            cache->valid=LIS_FALSE;
            err=lis_matrix_materialize_refresh_values(source,cache->csr);
            if(err) return err;

            cache->value_stamp=value_stamp;
            cache->force_refresh=LIS_FALSE;
            cache->valid=LIS_TRUE;
            *csr=cache->csr;
            if(action) *action=LIS_MATRIX_MATERIALIZE_VALUES;
            return LIS_SUCCESS;
        }
    }

    err=lis_matrix_materialize_build_csr(source,&fresh);
    if(err) return err;

    if(cache->csr)
        lis_matrix_destroy(cache->csr);
    cache->source=source;
    cache->csr=fresh;
    cache->structure_stamp=structure_stamp;
    cache->value_stamp=value_stamp;
    cache->valid=LIS_TRUE;
    cache->force_refresh=LIS_FALSE;
    cache->epoch++;

    *csr=fresh;
    if(action) *action=LIS_MATRIX_MATERIALIZE_REBUILD;
    return LIS_SUCCESS;
}

/* Public cache API always validates the pattern itself. Only the private
 * AUTO path can consume a scoped prior verification. */
LIS_INT
lis_matrix_materialize_csr_cached(
    LIS_MATRIX source,
    LIS_MATRIX_CSR_CACHE *cache_io,
    LIS_MATRIX *csr,
    LIS_INT *action)
{
    return lis_matrix_materialize_csr_cached_impl(
        source,cache_io,csr,action,NULL);
}

void
lis_matrix_csr_cache_destroy(
    LIS_MATRIX_CSR_CACHE cache)
{
    if(cache==NULL)
        return;

    if(cache->csr)
        lis_matrix_destroy(cache->csr);
    memset(cache,0,sizeof(*cache));
    lis_free(cache);
}


/*
 * Check whether every leaf of a USER/operator expression exposes row data
 * usable by the existing row-backed preconditioner path. This is a
 * capability query only; it does not fetch or copy matrix values.
 */
static LIS_INT
lis_matrix_policy_has_row_access(
    LIS_MATRIX A,
    LIS_INT depth)
{
    if(A==NULL || depth>64)
        return LIS_FALSE;

    if(A->nprocs!=1 || A->n!=A->gn)
        return LIS_FALSE;

    switch(A->matrix_type)
    {
    case LIS_MATRIX_CSR:
        return A->ptr!=NULL ? LIS_TRUE : LIS_FALSE;

    case LIS_MATRIX_USER:
        return A->user_get_row!=NULL ? LIS_TRUE : LIS_FALSE;

    case LIS_MATRIX_OPERATOR:
        if(A->operator_A==NULL)
            return LIS_FALSE;
        if(A->operator_scale!=NULL)
            return lis_matrix_policy_has_row_access(
                A->operator_A,depth+1);
        if(A->operator_B==NULL)
            return LIS_FALSE;
        return lis_matrix_policy_has_row_access(
                   A->operator_A,depth+1)
            && lis_matrix_policy_has_row_access(
                   A->operator_B,depth+1);

    default:
        return LIS_FALSE;
    }
}

static LIS_INT
lis_matrix_policy_has_matvec(
    LIS_MATRIX A,
    LIS_INT depth)
{
    if(A==NULL || depth>64)
        return LIS_FALSE;

    switch(A->matrix_type)
    {
    case LIS_MATRIX_CSR:
        return LIS_TRUE;

    case LIS_MATRIX_USER:
        /*
         * The generic USER row kernel provides SpMV in a single-process
         * distribution even when no explicit matvec callback was installed.
         * Do not force a CSR materialization for this supported direct path.
         */
        return (A->user_matvec!=NULL ||
                (A->user_get_row!=NULL &&
                 A->nprocs==1 && A->n==A->gn))
            ? LIS_TRUE : LIS_FALSE;

    case LIS_MATRIX_OPERATOR:
        if(A->operator_A==NULL)
            return LIS_FALSE;
        if(A->operator_scale!=NULL)
            return lis_matrix_policy_has_matvec(
                A->operator_A,depth+1);
        if(A->operator_B==NULL)
            return LIS_FALSE;
        return lis_matrix_policy_has_matvec(
                   A->operator_A,depth+1)
            && lis_matrix_policy_has_matvec(
                   A->operator_B,depth+1);

    default:
        return LIS_TRUE;
    }
}

static LIS_INT
lis_matrix_policy_direct_supported(
    LIS_MATRIX A,
    LIS_INT precon_type)
{
    LIS_INT has_matvec;

    if(A==NULL)
        return LIS_FALSE;

    if(A->matrix_type==LIS_MATRIX_USER ||
       A->matrix_type==LIS_MATRIX_OPERATOR)
        has_matvec=lis_matrix_policy_has_matvec(A,0);
    else
        return LIS_TRUE;

    if(!has_matvec)
        return LIS_FALSE;

    if(precon_type==LIS_PRECON_TYPE_NONE)
        return LIS_TRUE;

    if(precon_type==LIS_PRECON_TYPE_JACOBI)
    {
        return A->matrix_type==LIS_MATRIX_USER
            && A->user_get_diagonal!=NULL
            ? LIS_TRUE : LIS_FALSE;
    }

    if(precon_type==LIS_PRECON_TYPE_ILU ||
       precon_type==LIS_PRECON_TYPE_ILUC ||
       precon_type==LIS_PRECON_TYPE_ILUT)
    {
        return lis_matrix_policy_has_row_access(A,0);
    }

    return LIS_FALSE;
}

/*
 * Keep the decision separate from materialization: callers that own
 * persistent preconditioners can reset them before CSR storage is touched.
 */
static LIS_INT
lis_matrix_choose_solver_policy(
    LIS_MATRIX source,
    LIS_SOLVER solver,
    LIS_INT *policy)
{
    LIS_INT precon_type,nested,err;

    if(source==NULL || solver==NULL || policy==NULL)
        return LIS_ERR_ILL_ARG;

    *policy=LIS_MATRIX_POLICY_DIRECT;
    if(source->matrix_type!=LIS_MATRIX_USER &&
       source->matrix_type!=LIS_MATRIX_OPERATOR)
        return LIS_SUCCESS;

    err=lis_solver_get_effective_preconditioner(
        solver,&precon_type,&nested);
    if(err) return err;

    if(!lis_matrix_policy_direct_supported(source,precon_type))
        *policy=LIS_MATRIX_POLICY_CACHED_CSR;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_prepare_solver_matrix"
LIS_INT
lis_matrix_prepare_solver_matrix(
    LIS_MATRIX source,
    LIS_SOLVER solver,
    LIS_MATRIX_CSR_CACHE *cache,
    LIS_MATRIX *selected,
    LIS_INT *policy,
    LIS_INT *action)
{
    LIS_INT chosen,err;

    LIS_DEBUG_FUNC_IN;

    if(source==NULL || solver==NULL || selected==NULL || policy==NULL)
        return LIS_ERR_ILL_ARG;

    *selected=NULL;
    *policy=LIS_MATRIX_POLICY_DIRECT;
    if(action) *action=LIS_MATRIX_POLICY_ACTION_DIRECT;

    err=lis_matrix_choose_solver_policy(source,solver,&chosen);
    if(err) return err;

    if(chosen==LIS_MATRIX_POLICY_DIRECT)
    {
        *selected=source;
        return LIS_SUCCESS;
    }

    if(cache==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "automatic matrix policy requires a CSR cache for fallback\n");
        return LIS_ERR_ILL_ARG;
    }

    err=lis_matrix_materialize_csr_cached(
        source,cache,selected,action);
    if(err) return err;

    *policy=LIS_MATRIX_POLICY_CACHED_CSR;
    return LIS_SUCCESS;
}

/*
 * Own the solver and the optional materialized CSR as one lifetime unit.
 * selected is borrowed: it aliases source on DIRECT and cache->csr on CSR.
 */
struct LIS_MATRIX_AUTO_SESSION_STRUCT
{
    LIS_SOLVER solver;
    LIS_MATRIX_CSR_CACHE cache;
    LIS_MATRIX source; /* borrowed; never dereferenced after its lifetime */
    uint64_t structure_stamp;
    uint64_t value_stamp;
    uint64_t selected_csr_epoch;
    LIS_INT selected_policy;
    LIS_INT has_selection;
    LIS_MATRIX_CSR_CACHE precon_cache;
    LIS_MATRIX precon_source;
    uint64_t precon_structure_stamp,precon_value_stamp;
    uint64_t precon_csr_epoch;
    LIS_INT paired;
    LIS_VECTOR array_b, array_x; /* owned by the session */
    size_t array_bytes,array_limit;
    LIS_INT array_has_report,trial_active;
    LIS_AUTO_REAL64_REPORT array_report;
};

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_create"
LIS_INT
lis_matrix_auto_session_create(LIS_MATRIX_AUTO_SESSION *session_out)
{
    LIS_MATRIX_AUTO_SESSION session;
    LIS_INT err;

    if(session_out==NULL)
        return LIS_ERR_ILL_ARG;
    *session_out=NULL;

    session=(LIS_MATRIX_AUTO_SESSION)lis_malloc(
        sizeof(*session),"lis_matrix_auto_session_create::session");
    if(session==NULL)
        return LIS_OUT_OF_MEMORY;
    memset(session,0,sizeof(*session));

    err=lis_solver_create(&session->solver);
    if(err) goto fail;
    err=lis_solver_set_sequence_policy(
        session->solver,LIS_SEQUENCE_POLICY_AUTO);
    if(err) goto fail;

    *session_out=session;
    return LIS_SUCCESS;

fail:
    if(session->solver) lis_solver_destroy(session->solver);
    lis_free(session);
    return err;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_get_solver"
LIS_INT
lis_matrix_auto_session_get_solver(
    LIS_MATRIX_AUTO_SESSION session,
    LIS_SOLVER *solver)
{
    if(session==NULL || solver==NULL || session->solver==NULL)
        return LIS_ERR_ILL_ARG;
    *solver=session->solver;
    return LIS_SUCCESS;
}

/*
 * The only opt-in value-refresh fast path currently supported for cached
 * CSR is Jacobi. Its diagonal vector is independently owned and can be
 * recomputed by lis_precon_update_jacobi().  Other preconditioners may
 * retain borrowed CSR/DLU pointers, so they must be reset before refresh.
 *
 * Verify the *actual* CSR row pattern before retaining any preconditioner:
 * stale or incorrectly published source generations must not allow a
 * rebuild to free cache storage while a preconditioner still exists.
 */
static LIS_INT
lis_matrix_auto_session_can_refresh_jacobi(
    LIS_MATRIX_AUTO_SESSION session,
    LIS_MATRIX source,
    uint64_t structure_stamp,
    uint64_t value_stamp)
{
    LIS_SOLVER solver=session->solver;
    LIS_MATRIX csr;
    LIS_UNSIGNED_INT sg,vg;
    LIS_INT nsolver;

    if(!session->has_selection || session->cache==NULL ||
       !session->cache->valid || session->cache->csr==NULL ||
       session->source!=source ||
       session->cache->source!=source ||
       session->selected_policy!=LIS_MATRIX_POLICY_CACHED_CSR ||
       session->structure_stamp!=structure_stamp ||
       session->value_stamp==value_stamp ||
       session->selected_csr_epoch!=session->cache->epoch ||
       solver->sequence_precon_refresh_policy!=
           LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC ||
       solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_JACOBI ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT ||
       solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
       solver->nullspace_dim!=0 ||
       solver->left_nullspace_dim!=0 ||
       solver->near_nullspace_dim!=0 ||
       solver->sequence_precon==NULL ||
       solver->sequence_precon_type!=LIS_PRECON_TYPE_JACOBI ||
       solver->sequence_precon->D==NULL)
        return LIS_FALSE;

    nsolver=solver->options[LIS_OPTIONS_SOLVER];
    if(nsolver!=LIS_SOLVER_GMRES && nsolver!=LIS_SOLVER_FGMRES)
        return LIS_FALSE;

    csr=session->cache->csr;
    if(csr->matrix_type!=LIS_MATRIX_CSR ||
       csr->is_splited || csr->WD!=NULL || csr->use_wd ||
       csr->is_scaled || solver->sequence_precon_matrix!=csr ||
       solver->sequence_precon_matrix_type!=LIS_MATRIX_CSR ||
       solver->sequence_precon_is_scaled)
        return LIS_FALSE;

    if(lis_matrix_get_generation(csr,&sg,&vg)!=LIS_SUCCESS)
        return LIS_FALSE;
    return solver->sequence_precon_structure_generation==sg &&
           solver->sequence_precon_value_generation==vg;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_solve"
LIS_INT
lis_matrix_auto_session_solve(
    LIS_MATRIX_AUTO_SESSION session,
    LIS_MATRIX source,
    LIS_VECTOR b,
    LIS_VECTOR x,
    LIS_INT *policy,
    LIS_INT *action)
{
    LIS_MATRIX selected=NULL;
    uint64_t structure_stamp,value_stamp;
    LIS_INT desired_policy,chosen_policy,chosen_action,err,reset_err;
    LIS_INT must_reset=LIS_FALSE;
    LIS_INT keep_jacobi=LIS_FALSE;
    LIS_INT pattern_matches=LIS_FALSE;
    LIS_MATRIX_PATTERN_PROOF proof;

    memset(&proof,0,sizeof(proof));
    if(session==NULL || session->solver==NULL ||
       source==NULL || b==NULL || x==NULL)
        return LIS_ERR_ILL_ARG;

    /* Leaving paired mode must retire state before either cache is touched. */
    if(session->paired)
    {
        err=lis_matrix_auto_session_reset(session);
        if(err) return err;
    }

    /* The outputs are committed only after a successful solve. */
    err=lis_matrix_choose_solver_policy(
        source,session->solver,&desired_policy);
    if(err) return err;

    err=lis_matrix_materialize_source_stamp(
        source,&structure_stamp,&value_stamp,0);
    if(err) return err;

    if(session->has_selection)
    {
        must_reset=
            session->source!=source ||
            session->selected_policy!=desired_policy ||
            session->structure_stamp!=structure_stamp ||
            session->value_stamp!=value_stamp;

        if(!must_reset &&
           session->selected_policy==LIS_MATRIX_POLICY_CACHED_CSR)
        {
            must_reset=session->cache==NULL ||
                !session->cache->valid ||
                session->cache->source!=source ||
                session->selected_csr_epoch!=session->cache->epoch;
        }
    }

    /*
     * Only a verified value-only change on an explicitly opted-in Jacobi
     * session may keep its independently owned diagonal preconditioner.
     */
    if(must_reset && desired_policy==LIS_MATRIX_POLICY_CACHED_CSR &&
       lis_matrix_auto_session_can_refresh_jacobi(
           session,source,structure_stamp,value_stamp))
    {
        err=lis_matrix_materialize_pattern_matches(
            source,session->cache->csr,&pattern_matches);
        if(err) goto fail;
        keep_jacobi=pattern_matches;
        if(keep_jacobi)
        {
            proof.source=source;
            proof.cache=session->cache;
            proof.csr=session->cache->csr;
            proof.epoch=session->cache->epoch;
            proof.structure_stamp=structure_stamp;
            proof.value_stamp=value_stamp;
        }
    }

    /* Reset before the cache can modify or free borrowed CSR storage. */
    if(must_reset && !keep_jacobi)
    {
        err=lis_solver_reset_sequence(session->solver);
        if(err) return err;
        session->has_selection=LIS_FALSE;
        session->source=NULL;
    }

    chosen_policy=LIS_MATRIX_POLICY_DIRECT;
    chosen_action=LIS_MATRIX_POLICY_ACTION_DIRECT;
    if(keep_jacobi)
    {
        /* The policy was already selected and the pattern verified above.
         * Consume that one-call proof, rather than re-reading all rows.
         */
        err=lis_matrix_materialize_csr_cached_impl(
            source,&session->cache,&selected,&chosen_action,&proof);
        chosen_policy=LIS_MATRIX_POLICY_CACHED_CSR;
    }
    else
    {
        err=lis_matrix_prepare_solver_matrix(
            source,session->solver,&session->cache,&selected,
            &chosen_policy,&chosen_action);
    }
    if(err) goto fail;

    /* A cache rebuild is a new object, even if malloc recycles an address. */
    if(session->has_selection &&
       chosen_policy==LIS_MATRIX_POLICY_CACHED_CSR &&
       (session->cache==NULL ||
        session->cache->epoch!=session->selected_csr_epoch ||
        (chosen_action!=LIS_MATRIX_MATERIALIZE_REUSE &&
         !(keep_jacobi &&
           chosen_action==LIS_MATRIX_MATERIALIZE_VALUES))))
    {
        err=lis_solver_reset_sequence(session->solver);
        if(err) goto fail;
        session->has_selection=LIS_FALSE;
    }

    err=lis_solve_sequence(selected,b,x,session->solver);
    if(err) goto fail;

    session->source=source;
    session->selected_policy=chosen_policy;
    session->selected_csr_epoch=
        chosen_policy==LIS_MATRIX_POLICY_CACHED_CSR ?
            session->cache->epoch : 0;
    session->structure_stamp=structure_stamp;
    session->value_stamp=value_stamp;
    session->has_selection=LIS_TRUE;

    if(policy) *policy=chosen_policy;
    if(action) *action=chosen_action;
    return LIS_SUCCESS;

fail:
    /*
     * A failed refresh can leave CSR values partially updated. Release
     * persistent state before marking the cache unusable; the next attempt
     * must rebuild from the source.
     */
    reset_err=lis_solver_reset_sequence(session->solver);
    if(session->cache) session->cache->valid=LIS_FALSE;
    session->has_selection=LIS_FALSE;
    session->source=NULL;
    if(reset_err) return reset_err;
    return err;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_solve_real64"
LIS_INT
lis_matrix_auto_session_solve_real64(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX source,
    const double *rhs,double *solution,LIS_INT length,
    LIS_INT *policy,LIS_INT *action)
{
    LIS_AUTO_REAL64_REPORT *r;
    LIS_INT err;
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE)
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT status,chosen_policy,chosen_action;
    LIS_SOLVER solver;
    size_t need;
    uintmax_t slots;
#endif

    if(!session || !session->solver)return LIS_ERR_ILL_ARG;
    r=&session->array_report;
    memset(r,0,sizeof(*r));
    r->struct_size=(uint32_t)sizeof(*r);
    r->version=LIS_AUTO_REAL64_REPORT_VERSION;
    r->stage=LIS_AUTO_REAL64_STAGE_PREFLIGHT;
    r->policy=r->action=-2;
    session->array_has_report=LIS_TRUE;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)source; (void)rhs; (void)solution;
    (void)length; (void)policy; (void)action;
    err=LIS_ERR_NOT_IMPLEMENTED;
#else
    err=LIS_ERR_ILL_ARG;
    if(!source || !rhs || !solution ||
       source->label!=LIS_LABEL_MATRIX || length<=0 ||
       source->n!=length || source->gn!=length ||
       source->np<length || source->pad<0)
        goto done;
    solver=session->solver;
    if(sizeof(LIS_SCALAR)!=sizeof(double) || source->nprocs!=1 ||
       source->is_scaled || solver->setup ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT)
    {
        err=LIS_ERR_NOT_IMPLEMENTED;
        goto done;
    }

    /* Duplicate() allocates np+pad default-precision slots per vector. */
    slots=(uintmax_t)source->np+(uintmax_t)source->pad;
    if(slots>(sizeof(LIS_INT)==4?(uintmax_t)INT_MAX:(uintmax_t)LLONG_MAX) ||
       slots>(SIZE_MAX/2-sizeof(struct LIS_VECTOR_STRUCT))/sizeof(LIS_SCALAR))
        goto done;
    need=2*(sizeof(struct LIS_VECTOR_STRUCT)+(size_t)slots*sizeof(LIS_SCALAR));
    r->stage=LIS_AUTO_REAL64_STAGE_PREPARE;
    if(!session->array_b || !session->array_x ||
       session->array_b->n!=length || session->array_x->n!=length ||
       session->array_b->np!=source->np || session->array_x->np!=source->np ||
       session->array_b->pad!=source->pad || session->array_x->pad!=source->pad)
    {
        if(session->array_limit &&
           (need>session->array_limit ||
            session->array_bytes>session->array_limit-need))
        {
            err=LIS_OUT_OF_MEMORY;
            goto done;
        }
        err=lis_vector_duplicate(source,&b);
        if(err) goto done;
        err=lis_vector_duplicate(source,&x);
        if(err) goto done;
        if(session->array_b || session->array_x)
        {
            err=lis_matrix_auto_session_reset(session);
            if(err) goto done;
        }
        if(session->array_b) lis_vector_destroy(session->array_b);
        if(session->array_x) lis_vector_destroy(session->array_x);
        session->array_b=b;
        session->array_x=x;
        session->array_bytes=need;
        b=x=NULL;
    }

    err=lis_vector_import_real64(session->array_b,rhs,length,1);
    if(err) goto done;
    err=lis_vector_set_all((LIS_SCALAR)0,session->array_x);
    if(err) goto done;
    r->stage=LIS_AUTO_REAL64_STAGE_SOLVE;
    r->solver_called=LIS_TRUE;
    err=lis_matrix_auto_session_solve(session,source,
        session->array_b,session->array_x,&chosen_policy,&chosen_action);
    r->api_return=err;
    if(err) goto done;
    r->policy=chosen_policy;r->action=chosen_action;
    if(!lis_solver_get_report(solver,&r->solver) &&
       !lis_solver_get_sequence_diagnostics(solver,&r->sequence))
        r->diagnostics_available=LIS_TRUE;
    err=lis_solver_get_status(solver,&status);
    if(err) goto done;
    if(status!=LIS_SUCCESS){err=status;goto done;}
    r->stage=LIS_AUTO_REAL64_STAGE_EXPORT;
    err=lis_vector_export_real64(session->array_x,solution,length,1,
        LIS_VECTOR_REAL64_REJECT_LOSS);
    if(err) goto done;
    if(policy) *policy=chosen_policy;
    if(action) *action=chosen_action;
    r->stage=LIS_AUTO_REAL64_STAGE_COMPLETE;
    r->output_committed=LIS_TRUE;
done:
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
#endif
    r->return_code=err;
    return err;
}

LIS_INT lis_matrix_auto_session_get_real64_report(
    LIS_MATRIX_AUTO_SESSION s,LIS_AUTO_REAL64_REPORT *report,size_t size)
{
    if(!s || !s->array_has_report || !report || size<LIS_AUTO_REAL64_REPORT_V1_SIZE)
        return LIS_ERR_ILL_ARG;
    if(size>sizeof(*report))size=sizeof(*report);
    memcpy(report,&s->array_report,size);
    return LIS_SUCCESS;
}

LIS_INT lis_matrix_auto_session_set_array_workspace_limit(
    LIS_MATRIX_AUTO_SESSION s,size_t bytes)
{
    if(!s)return LIS_ERR_ILL_ARG;
    if(bytes && bytes<s->array_bytes)return LIS_OUT_OF_MEMORY;
    s->array_limit=bytes;
    return LIS_SUCCESS;
}

LIS_INT lis_matrix_auto_session_get_array_workspace(
    LIS_MATRIX_AUTO_SESSION s,size_t *owned_bytes,size_t *limit_bytes)
{
    if(!s || (!owned_bytes && !limit_bytes))return LIS_ERR_ILL_ARG;
    if(owned_bytes)*owned_bytes=s->array_bytes;
    if(limit_bytes)*limit_bytes=s->array_limit;
    return LIS_SUCCESS;
}

LIS_INT lis_matrix_auto_session_begin_trial(LIS_MATRIX_AUTO_SESSION s)
{
    if(!s || s->trial_active)return LIS_ERR_ILL_ARG;
    s->trial_active=LIS_TRUE;
    return LIS_SUCCESS;
}

LIS_INT lis_matrix_auto_session_commit_trial(LIS_MATRIX_AUTO_SESSION s)
{
    if(!s || !s->trial_active)return LIS_ERR_ILL_ARG;
    s->trial_active=LIS_FALSE;
    return LIS_SUCCESS;
}

LIS_INT lis_matrix_auto_session_rollback_trial(LIS_MATRIX_AUTO_SESSION s)
{
    LIS_INT err;
    if(!s || !s->trial_active)return LIS_ERR_ILL_ARG;
    if(s->paired)
        err=lis_matrix_auto_session_reset(s);
    else
    {
        /* Retire all numerical state before any future cache refresh.
         * The materializer will verify source identity and generations
         * again, reusing valid row structure on a value-only change. */
        err=lis_solver_reset_sequence(s->solver);
        if(!err)
        {
            s->has_selection=LIS_FALSE;
            s->source=NULL;
            s->selected_csr_epoch=0;
            /* A cutback may restore borrowed values in-place. Verify the
             * complete pattern and refresh numeric CSR once, even when
             * the generation is unchanged. No sampled checksum. */
            if(s->cache)s->cache->force_refresh=LIS_TRUE;
        }
    }
    if(!err)s->trial_active=LIS_FALSE;
    return err;
}

/* Checked byte extent including leading-dimension padding. */
static LIS_INT
lis_matrix_auto_session_array_span(
    LIS_INT length,LIS_INT nrhs,size_t ld,size_t *bytes)
{
    size_t n,k,limit=SIZE_MAX/sizeof(double);
    if(length<=0 || nrhs<=0 ||
       (uintmax_t)length>(uintmax_t)limit ||
       (uintmax_t)(nrhs-1)>(uintmax_t)SIZE_MAX)
        return LIS_ERR_ILL_ARG;
    n=(size_t)length;
    k=(size_t)(nrhs-1);
    if(ld<n || (k && ld>(limit-n)/k))
        return LIS_ERR_ILL_ARG;
    *bytes=(k*ld+n)*sizeof(double);
    return LIS_SUCCESS;
}

/* A checked address range; overlap is conservative across padding. */
static int auto_array_overlap(const void *a,size_t na,const void *b,size_t nb)
{
    uintptr_t x=(uintptr_t)a,y=(uintptr_t)b;
    if(!na || !nb)return 0;
    if((uintmax_t)na>UINTPTR_MAX-x || (uintmax_t)nb>UINTPTR_MAX-y)return 1;
    return x<=y ? y-x<na : x-y<nb;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_solve_many_real64"
LIS_INT
lis_matrix_auto_session_solve_many_real64(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX source,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_INT *completed)
{
    size_t nb,nx;
    uintptr_t baddr,xaddr;
    LIS_INT i,err;

    if(!session || !source || !rhs || !solution || !completed ||
       lis_matrix_auto_session_array_span(length,nrhs,ldb,&nb) ||
       lis_matrix_auto_session_array_span(length,nrhs,ldx,&nx))
        return LIS_ERR_ILL_ARG;

    baddr=(uintptr_t)rhs;
    xaddr=(uintptr_t)solution;
    if((uintmax_t)nb>UINTPTR_MAX-baddr ||
       (uintmax_t)nx>UINTPTR_MAX-xaddr)
        return LIS_ERR_ILL_ARG;
    if(rhs==solution)
    {
        if(ldb!=ldx) return LIS_ERR_ILL_ARG;
    }
    else if(baddr<xaddr ? xaddr-baddr<nb : baddr-xaddr<nx)
        return LIS_ERR_ILL_ARG;

    if(auto_array_overlap(completed,sizeof(*completed),rhs,nb) ||
       auto_array_overlap(completed,sizeof(*completed),solution,nx))
        return LIS_ERR_ILL_ARG;
    *completed=0;
    for(i=0;i<nrhs;i++)
    {
        err=lis_matrix_auto_session_solve_real64(session,source,
            rhs+(size_t)i*ldb,solution+(size_t)i*ldx,length,NULL,NULL);
        if(err) return err;
        *completed=i+1;
    }
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_solve_with_precon_matrix"
LIS_INT
lis_matrix_auto_session_solve_with_precon_matrix(
    LIS_MATRIX_AUTO_SESSION session,
    LIS_MATRIX source,LIS_MATRIX precon_source,
    LIS_VECTOR b,LIS_VECTOR x,
    LIS_INT *policy,LIS_INT *action,
    LIS_INT *precon_policy,LIS_INT *precon_action)
{
    LIS_MATRIX selected=precon_source;
    LIS_SOLVER solver;
    uint64_t as,av,ps,pv;
    LIS_INT pp=LIS_MATRIX_POLICY_DIRECT,pa=LIS_MATRIX_POLICY_ACTION_DIRECT;
    LIS_INT err,reset_err,ap,aa,method,kind,threads=1;

    if(!session || !session->solver || !source || !precon_source || !b || !x)
        return LIS_ERR_ILL_ARG;
    if(source==precon_source)
    {
        err=lis_matrix_auto_session_solve(session,source,b,x,&ap,&aa);
        if(err) return err;
        if(policy) *policy=ap;
        if(action) *action=aa;
        if(precon_policy) *precon_policy=ap;
        if(precon_action) *precon_action=aa;
        return LIS_SUCCESS;
    }
    solver=session->solver;
    method=solver->options[LIS_OPTIONS_SOLVER];
    kind=solver->options[LIS_OPTIONS_PRECON];
#ifdef _OPENMP
    threads=solver->num_threads>0 ? solver->num_threads : omp_get_max_threads();
#endif
    if(source->nprocs!=1 || precon_source->nprocs!=1 ||
       source->n!=source->gn || precon_source->n!=precon_source->gn ||
       (method!=LIS_SOLVER_GMRES && method!=LIS_SOLVER_FGMRES) ||
       (kind!=LIS_PRECON_TYPE_JACOBI && kind!=LIS_PRECON_TYPE_ILUT &&
        kind!=LIS_PRECON_TYPE_MFAMG && kind!=LIS_PRECON_TYPE_MFAMG_ILUTP) ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       source->is_scaled || precon_source->is_scaled ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT ||
       solver->options[LIS_OPTIONS_STORAGE]!=0 ||
       solver->options[LIS_OPTIONS_ADDS] || solver->options[LIS_OPTIONS_USE_AT] ||
       solver->nullspace_dim || solver->left_nullspace_dim ||
       solver->near_nullspace_dim ||
       !lis_matrix_policy_has_matvec(source,0))
        return LIS_ERR_NOT_IMPLEMENTED;
    if(source->n<=0 || source->n!=precon_source->n ||
       source->is!=precon_source->is || source->ie!=precon_source->ie ||
       b->label!=LIS_LABEL_VECTOR || x->label!=LIS_LABEL_VECTOR ||
       b->precision!=LIS_PRECISION_DEFAULT || x->precision!=LIS_PRECISION_DEFAULT ||
       !b->value || !x->value || b->nprocs!=1 || x->nprocs!=1 ||
       b->n!=source->n || x->n!=source->n ||
       b->gn!=source->gn || x->gn!=source->gn ||
       b->is!=source->is || x->is!=source->is ||
       b->ie!=source->ie || x->ie!=source->ie)
        return LIS_ERR_ILL_ARG;
    if(kind!=LIS_PRECON_TYPE_JACOBI)
    {
#if defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
        return LIS_ERR_NOT_IMPLEMENTED;
#endif
        if(solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
           (precon_source->matrix_type==LIS_MATRIX_CSR && precon_source->is_splited))
            return LIS_ERR_NOT_IMPLEMENTED;
        if(kind==LIS_PRECON_TYPE_ILUT || kind==LIS_PRECON_TYPE_MFAMG_ILUTP)
        {
            if(solver->ilut_ras_overlap<0)
            {
                if(threads!=1 || solver->ilut_schur)
                    return LIS_ERR_NOT_IMPLEMENTED;
            }
            else if(solver->ilut_ras_overlap>2 ||
                    solver->ilut_ras_domains<2 || solver->ilut_ras_domains>16 ||
                    solver->ilut_ras_domains>precon_source->n)
                return LIS_ERR_ILL_ARG;
        }
        if(kind==LIS_PRECON_TYPE_MFAMG_ILUTP && method!=LIS_SOLVER_FGMRES)
            return LIS_ERR_NOT_IMPLEMENTED;
        if((kind==LIS_PRECON_TYPE_MFAMG || kind==LIS_PRECON_TYPE_MFAMG_ILUTP) &&
           (solver->amg_coarse_basis_dim<=0 || !solver->amg_coarse_basis))
            return LIS_ERR_ILL_ARG;
    }
    if(precon_source->matrix_type==LIS_MATRIX_USER ||
       precon_source->matrix_type==LIS_MATRIX_OPERATOR)
        pp=LIS_MATRIX_POLICY_CACHED_CSR;
    else if(precon_source->matrix_type!=LIS_MATRIX_CSR)
        return LIS_ERR_NOT_IMPLEMENTED;

    err=lis_matrix_materialize_source_stamp(source,&as,&av,0);
    if(err) return err;
    err=lis_matrix_materialize_source_stamp(precon_source,&ps,&pv,0);
    if(err) return err;

    /* The paired GMRES/FGMRES path has no persistent A-dependent Krylov
     * basis.  A values-only update does not invalidate factors of P.
     * Keep structural/P/cache changes conservative; the sequence layer
     * still checks P generations, solver configuration and recovery. */
    if(!session->paired || !session->has_selection ||
       session->source!=source || session->precon_source!=precon_source ||
       session->structure_stamp!=as ||
       session->precon_structure_stamp!=ps || session->precon_value_stamp!=pv ||
       (pp==LIS_MATRIX_POLICY_CACHED_CSR &&
        (!session->precon_cache || !session->precon_cache->valid ||
         session->precon_cache->source!=precon_source ||
         session->precon_cache->epoch!=session->precon_csr_epoch)))
    {
        err=lis_solver_reset_sequence(solver);
        if(err) goto fail;
        session->has_selection=LIS_FALSE;
    }
    session->paired=LIS_TRUE;
    if(pp==LIS_MATRIX_POLICY_CACHED_CSR)
    {
        err=lis_matrix_materialize_csr_cached(precon_source,
                 &session->precon_cache,&selected,&pa);
        if(err) goto fail;
    }
    err=lis_solve_sequence_with_precon_matrix(source,selected,b,x,solver);
    if(err) goto fail;
    session->source=source;
    session->precon_source=precon_source;
    session->structure_stamp=as;
    session->value_stamp=av;
    session->precon_structure_stamp=ps;
    session->precon_value_stamp=pv;
    session->precon_csr_epoch=pp==LIS_MATRIX_POLICY_CACHED_CSR ?
                             session->precon_cache->epoch : 0;
    session->selected_policy=LIS_MATRIX_POLICY_DIRECT;
    session->selected_csr_epoch=0;
    session->has_selection=LIS_TRUE;
    if(policy) *policy=LIS_MATRIX_POLICY_DIRECT;
    if(action) *action=LIS_MATRIX_POLICY_ACTION_DIRECT;
    if(precon_policy) *precon_policy=pp;
    if(precon_action) *precon_action=pa;
    return LIS_SUCCESS;
fail:
    reset_err=lis_solver_reset_sequence(solver);
    if(session->precon_cache) session->precon_cache->valid=LIS_FALSE;
    if(session->cache) session->cache->valid=LIS_FALSE;
    session->has_selection=LIS_FALSE;
    session->source=NULL;
    session->precon_source=NULL;
    return err ? err : reset_err;
}

#ifdef USE_MPI
static int paired_world_comm(LIS_Comm comm)
{
    int relation;
    if(comm==MPI_COMM_NULL)return 0;
    return MPI_Comm_compare(comm,MPI_COMM_WORLD,&relation)==MPI_SUCCESS &&
           (relation==MPI_IDENT || relation==MPI_CONGRUENT);
}
static int paired_collective_error(int local)
{
    int global_min=0,global_max=0;
    /* Zero must not mask a negative error such as LIS_FAILS.
     * Both reductions run on every rank; prefer a negative error if any. */
    if(MPI_Allreduce(&local,&global_min,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD)
       !=MPI_SUCCESS)return LIS_ERR_ILL_ARG;
    if(MPI_Allreduce(&local,&global_max,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD)
       !=MPI_SUCCESS)return LIS_ERR_ILL_ARG;
    return global_min<0?global_min:global_max;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_solve_distributed_csr"
LIS_INT lis_matrix_auto_session_solve_distributed_csr(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX A,LIS_MATRIX P,
    LIS_VECTOR b,LIS_VECTOR x)
{
#if !defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)session;(void)A;(void)P;(void)b;(void)x;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SOLVER s=session?session->solver:NULL;
    LIS_INT i,k,method,err;
    LIS_INT options[LIS_OPTIONS_LEN],controls[5];
    LIS_SCALAR params[LIS_PARAMS_LEN];
    uint64_t as=0,av=0,ps=0,pv=0;
    int bad=0,changed=0,any_changed=0;
    int size=0;
    double d;
    if(MPI_Comm_size(MPI_COMM_WORLD,&size)!=MPI_SUCCESS)
        return LIS_ERR_ILL_ARG;
    /* Do not dereference a locally invalid argument before the collective. */
    if(!s || !A || !P || !b || !x)bad=LIS_ERR_ILL_ARG;
    else if(A->matrix_type!=LIS_MATRIX_CSR || P->matrix_type!=LIS_MATRIX_CSR ||
            A->is_splited || P->is_splited || A->is_scaled || P->is_scaled ||
            s->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_JACOBI ||
            s->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
            s->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT ||
            s->options[LIS_OPTIONS_STORAGE]!=0 ||
            s->options[LIS_OPTIONS_ADDS] || s->options[LIS_OPTIONS_USE_AT] ||
            s->precon_half_mode!=LIS_PRECON_HALF_OFF ||
            s->nullspace_dim || s->left_nullspace_dim ||
            s->near_nullspace_dim || s->amg_coarse_basis_dim ||
            s->mfamg_contact_partition_n ||
            s->sequence_policy!=LIS_SEQUENCE_POLICY_AUTO ||
            s->sequence_precon_refresh_policy!=LIS_SEQUENCE_PRECON_REFRESH_SAFE)
        bad=LIS_ERR_NOT_IMPLEMENTED;
    else if(!paired_world_comm(A->comm) || !paired_world_comm(P->comm) ||
            !paired_world_comm(b->comm) || !paired_world_comm(x->comm) ||
            A->nprocs!=size || P->nprocs!=size || b->nprocs!=size || x->nprocs!=size ||
            A->gn<=0 || A->n<=0 || A->n!=P->n || A->gn!=P->gn ||
            A->is!=P->is || A->ie!=P->ie ||
            b->label!=LIS_LABEL_VECTOR || x->label!=LIS_LABEL_VECTOR ||
            b->precision!=LIS_PRECISION_DEFAULT || x->precision!=LIS_PRECISION_DEFAULT ||
            b->n!=A->n || x->n!=A->n || b->gn!=A->gn || x->gn!=A->gn ||
            b->is!=A->is || x->is!=A->is || b->ie!=A->ie || x->ie!=A->ie ||
            !A->ptr || !A->index || !A->value || !P->ptr || !P->index ||
            !P->value || !b->value || !x->value || b==x)
        bad=LIS_ERR_ILL_ARG;
    if(!bad)
    {
        method=s->options[LIS_OPTIONS_SOLVER];
        if(method!=LIS_SOLVER_GMRES && method!=LIS_SOLVER_FGMRES)
            bad=LIS_ERR_NOT_IMPLEMENTED;
        /* Jacobi must not create infinities on a subset of ranks. */
        for(i=0;!bad && i<P->n;i++)
        {
            d=0;
            for(k=P->ptr[i];k<P->ptr[i+1];k++)
                if(P->index[k]==i){d=(double)P->value[k];break;}
            if(!isfinite(d) || d==0 || !isfinite(1.0/d))
                bad=LIS_ERR_ILL_ARG;
        }
    }
    bad=paired_collective_error(bad);
    if(bad)return bad;

    /* Identical solver controls ensure all ranks take the same Krylov
     * path. Compare numeric params using their native MPI datatype. */
    memcpy(options,s->options,sizeof(options));
    memcpy(params,s->params,sizeof(params));
    controls[0]=s->sequence_policy;
    controls[1]=s->sequence_precon_refresh_policy;
    controls[2]=s->sequence_precon_max_age;
    controls[3]=s->num_threads;
    controls[4]=s->setup;
    if(MPI_Bcast(options,LIS_OPTIONS_LEN,LIS_MPI_INT,0,MPI_COMM_WORLD)!=MPI_SUCCESS ||
       MPI_Bcast(params,LIS_PARAMS_LEN,LIS_MPI_SCALAR,0,MPI_COMM_WORLD)!=MPI_SUCCESS ||
       MPI_Bcast(controls,5,LIS_MPI_INT,0,MPI_COMM_WORLD)!=MPI_SUCCESS)
        return LIS_ERR_ILL_ARG;
    if(memcmp(options,s->options,sizeof(options)) ||
       controls[0]!=s->sequence_policy ||
       controls[1]!=s->sequence_precon_refresh_policy ||
       controls[2]!=s->sequence_precon_max_age ||
       controls[3]!=s->num_threads || controls[4]!=s->setup || s->setup)
        bad=LIS_ERR_ILL_ARG;
    /* Compare numeric values, not the representation of signed zero.
     * Nonfinite configuration is not supported by this restricted path. */
    for(i=0;i<LIS_PARAMS_LEN;i++)
        if(!isfinite((double)params[i]) ||
           !isfinite((double)s->params[i]) || params[i]!=s->params[i])
            bad=LIS_ERR_ILL_ARG;
    err=lis_matrix_materialize_source_stamp(A,&as,&av,0);
    if(!err)err=lis_matrix_materialize_source_stamp(P,&ps,&pv,0);
    if(err)bad=(int)err;
    bad=paired_collective_error(bad);
    if(bad)return bad;

    /* A-only numeric changes retain Jacobi(P) on every rank.  If A==P,
     * the P value stamp still triggers collective invalidation. */
    changed=!session->paired || !session->has_selection ||
        session->source!=A || session->precon_source!=P ||
        session->structure_stamp!=as ||
        session->precon_structure_stamp!=ps || session->precon_value_stamp!=pv ||
        !s->sequence_precon || s->sequence_precon_matrix!=P;
    if(MPI_Allreduce(&changed,&any_changed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD)
        !=MPI_SUCCESS)return LIS_ERR_ILL_ARG;
    if(any_changed)
    {
        err=lis_matrix_auto_session_reset(session);
        bad=paired_collective_error((int)err);
        if(bad)return bad;
    }

    /* Native MPI solve: no callback or row materialization introduced.
     * Internal MPI/OOM recovery is intentionally not claimed here. */
    err=lis_solve_sequence_with_precon_matrix(A,P,b,x,s);
    bad=paired_collective_error((int)err);
    if(bad)
    {
        (void)lis_matrix_auto_session_reset(session);
        return bad;
    }
    session->paired=LIS_TRUE;
    session->source=A;
    session->precon_source=P;
    session->structure_stamp=as;session->value_stamp=av;
    session->precon_structure_stamp=ps;session->precon_value_stamp=pv;
    session->selected_policy=LIS_MATRIX_POLICY_DIRECT;
    session->selected_csr_epoch=0;session->precon_csr_epoch=0;
    session->has_selection=LIS_TRUE;
    return LIS_SUCCESS;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_reset"
LIS_INT
lis_matrix_auto_session_reset(LIS_MATRIX_AUTO_SESSION session)
{
    LIS_INT err;

    if(session==NULL || session->solver==NULL)
        return LIS_ERR_ILL_ARG;

    /* The preconditioner may reference the cached CSR: destroy it first. */
    err=lis_solver_reset_sequence(session->solver);
    if(err) return err;

    lis_matrix_csr_cache_destroy(session->cache);
    session->cache=NULL;
    lis_matrix_csr_cache_destroy(session->precon_cache);
    session->precon_cache=NULL;
    session->precon_source=NULL;
    session->precon_csr_epoch=0;
    session->paired=LIS_FALSE;
    session->source=NULL;
    session->has_selection=LIS_FALSE;
    session->selected_csr_epoch=0;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_auto_session_destroy"
void
lis_matrix_auto_session_destroy(LIS_MATRIX_AUTO_SESSION session)
{
    if(session==NULL)
        return;

    /* Always destroy solver/preconditioner state before cache-owned CSR. */
    if(session->solver)
        lis_solver_destroy(session->solver);
    if(session->array_b) lis_vector_destroy(session->array_b);
    if(session->array_x) lis_vector_destroy(session->array_x);
    lis_matrix_csr_cache_destroy(session->cache);
    lis_matrix_csr_cache_destroy(session->precon_cache);
    memset(session,0,sizeof(*session));
    lis_free(session);
}
/* Owned affine operator with the existing AUTO representation policy. */
struct LIS_MATRIX_AFFINE2_SESSION_STRUCT
{
    LIS_MATRIX_AUTO_SESSION inner;
    LIS_MATRIX op;
    LIS_MATRIX a,b;
    double alpha,beta;
};

#undef __FUNC__
#define __FUNC__ "lis_matrix_affine2_session_create"
LIS_INT lis_matrix_affine2_session_create(LIS_MATRIX_AFFINE2_SESSION *out)
{
    if(!out) return LIS_ERR_ILL_ARG;
    *out=NULL;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX_AFFINE2_SESSION s;
    LIS_INT err;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return LIS_ERR_NOT_IMPLEMENTED;
    s=lis_malloc(sizeof(*s),"affine2 session");
    if(!s)return LIS_OUT_OF_MEMORY;
    memset(s,0,sizeof(*s));
    err=lis_matrix_auto_session_create(&s->inner);
    if(err){lis_free(s);return err;}
    *out=s;
    return LIS_SUCCESS;
#endif
}

LIS_INT lis_matrix_affine2_session_get_solver(LIS_MATRIX_AFFINE2_SESSION s,
    LIS_SOLVER *solver)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_get_solver(s->inner,solver);
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_affine2_session_bind"
LIS_INT lis_matrix_affine2_session_bind(LIS_MATRIX_AFFINE2_SESSION s,
    double alpha,LIS_MATRIX A,double beta,LIS_MATRIX B)
{
    LIS_MATRIX next=NULL;
    LIS_INT err;
    LIS_UNSIGNED_INT vg;
    if(!s || !A || !B || !isfinite(alpha) || !isfinite(beta))
        return LIS_ERR_ILL_ARG;
    if(s->op && s->a==A && s->b==B)
    {
        if(alpha==s->alpha && beta==s->beta)return LIS_SUCCESS;
        err=lis_matrix_get_generation(s->op,NULL,&vg);
        if(err)return err;
        if(vg==(LIS_UNSIGNED_INT)-1)return LIS_ERR_ILL_ARG;
        err=lis_matrix_operator_set_coefficients(s->op,
            (LIS_SCALAR)alpha,(LIS_SCALAR)beta);
        if(err)return err;
    }
    else
    {
        err=lis_matrix_create_operator((LIS_SCALAR)alpha,A,
            (LIS_SCALAR)beta,B,&next);
        if(err)return err;
        err=lis_matrix_auto_session_reset(s->inner);
        if(err){lis_matrix_destroy(next);return err;}
        if(s->op)lis_matrix_destroy(s->op);
        s->op=next;
        s->a=A;s->b=B;
    }
    s->alpha=alpha;s->beta=beta;
    return LIS_SUCCESS;
}

LIS_INT lis_matrix_affine2_session_solve_real64(LIS_MATRIX_AFFINE2_SESSION s,
    const double *rhs,double *solution,LIS_INT length,LIS_INT *policy,LIS_INT *action)
{
    if(!s || !s->op)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_real64(s->inner,s->op,
        rhs,solution,length,policy,action);
}

LIS_INT lis_matrix_affine2_session_reset(LIS_MATRIX_AFFINE2_SESSION s)
{
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_matrix_auto_session_reset(s->inner);
    if(err)return err;
    if(s->op)lis_matrix_destroy(s->op);
    s->op=s->a=s->b=NULL;
    return LIS_SUCCESS;
}

void lis_matrix_affine2_session_destroy(LIS_MATRIX_AFFINE2_SESSION s)
{
    if(!s)return;
    lis_matrix_auto_session_destroy(s->inner);
    if(s->op)lis_matrix_destroy(s->op);
    lis_free(s);
}

/* Configuration vectors are independent of sequence state and survive
 * reset. Do not silently carry incompatible dimensions into a new matrix.
 * Same-size renumbering still requires explicit application invalidation. */
static LIS_INT auto_layout_compatible(LIS_SOLVER solver,LIS_INT n)
{
    if(!solver)return LIS_FALSE;
    if((solver->nullspace_dim && solver->nullspace[0]->n!=n) ||
       (solver->left_nullspace_dim && solver->left_nullspace[0]->n!=n) ||
       (solver->near_nullspace_dim && solver->near_nullspace[0]->n!=n) ||
       (solver->amg_coarse_basis_dim && solver->amg_coarse_basis[0]->n!=n) ||
       (solver->mfamg_contact_partition_n && solver->mfamg_contact_partition_n!=n))
        return LIS_FALSE;
    return LIS_TRUE;
}

/* High-level split-storage session for embedding applications. */
static int sparse_finite(const double *p,LIS_INT n)
{
    LIS_INT i;
    if(n && !p)return 0;
    for(i=0;i<n;i++)if(!isfinite(p[i]))return 0;
    return 1;
}

struct LIS_SPLIT_AUTO_SESSION_STRUCT
{
    LIS_MATRIX_AUTO_SESSION inner;
    LIS_MATRIX matrix;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology;
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view;
    LIS_INT symmetric,nnz;
};

LIS_INT lis_split_auto_session_create(LIS_SPLIT_AUTO_SESSION *out)
{
    if(!out)return LIS_ERR_ILL_ARG;
    *out=NULL;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SPLIT_AUTO_SESSION s;
    LIS_INT err;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return LIS_ERR_NOT_IMPLEMENTED;
    s=lis_malloc(sizeof(*s),"managed split AUTO session");
    if(!s)return LIS_OUT_OF_MEMORY;
    memset(s,0,sizeof(*s));
    err=lis_matrix_auto_session_create(&s->inner);
    if(err){lis_free(s);return err;}
    *out=s;
    return LIS_SUCCESS;
#endif
}

LIS_INT lis_split_auto_session_get_solver(LIS_SPLIT_AUTO_SESSION s,LIS_SOLVER *solver)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_get_solver(s->inner,solver);
}

static void split_auto_drop_matrix(LIS_SPLIT_AUTO_SESSION s)
{
    if(s->matrix)lis_matrix_destroy(s->matrix);
    lis_matrix_split_triangular_shared_view_destroy(s->view);
    lis_matrix_split_triangular_topology_destroy(s->topology);
    s->matrix=NULL;s->view=NULL;s->topology=NULL;
}

/* On success the session takes the caller's topology reference. */
static LIS_INT split_auto_bind_topology(LIS_SPLIT_AUTO_SESSION s,LIS_INT n,LIS_INT nnz,
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology,
    const double *diag,const double *lower,const double *upper)
{
    LIS_MATRIX A=NULL;
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW v=NULL;
    LIS_INT err;
    if(!auto_layout_compatible(s->inner->solver,n) || !sparse_finite(diag,n) ||
       !sparse_finite(lower,nnz) || (upper && !sparse_finite(upper,nnz)))
        return LIS_ERR_ILL_ARG;
    if(s->matrix && s->matrix->n==n)
    {
        err=lis_matrix_split_triangular_shared_view_rebind_real64(
            s->view,topology,diag,lower,upper);
        if(err)return err;
        lis_matrix_split_triangular_topology_destroy(s->topology);
    }
    else
    {
        err=lis_matrix_create_split_triangular_shared_view_real64(
            LIS_COMM_WORLD,topology,diag,lower,upper,&A,&v);
        if(err)return err;
        err=lis_matrix_auto_session_reset(s->inner);
        if(err)
        {
            lis_matrix_destroy(A);
            lis_matrix_split_triangular_shared_view_destroy(v);
            return err;
        }
        split_auto_drop_matrix(s);
        s->matrix=A;s->view=v;
    }
    s->topology=topology;
    s->nnz=nnz;
    s->symmetric=upper==NULL;
    return LIS_SUCCESS;
}

LIS_INT lis_split_auto_session_bind_i32(LIS_SPLIT_AUTO_SESSION s,
    int32_t n,int32_t nnz,const int32_t *ptr,const int32_t *index,int32_t origin,
    const double *diag,const double *lower,const double *upper)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology=NULL;
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_matrix_create_split_triangular_topology_i32(n,nnz,ptr,index,origin,&topology);
    if(err)return err;
    err=split_auto_bind_topology(s,(LIS_INT)n,(LIS_INT)nnz,topology,diag,lower,upper);
    if(err)lis_matrix_split_triangular_topology_destroy(topology);
    return err;
}

LIS_INT lis_split_auto_session_bind_i64(LIS_SPLIT_AUTO_SESSION s,
    int64_t n,int64_t nnz,const int64_t *ptr,const int64_t *index,int64_t origin,
    const double *diag,const double *lower,const double *upper)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology=NULL;
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_matrix_create_split_triangular_topology_i64(n,nnz,ptr,index,origin,&topology);
    if(err)return err;
    err=split_auto_bind_topology(s,(LIS_INT)n,(LIS_INT)nnz,topology,diag,lower,upper);
    if(err)lis_matrix_split_triangular_topology_destroy(topology);
    return err;
}

LIS_INT lis_split_auto_session_update(LIS_SPLIT_AUTO_SESSION s,
    const double *diag,const double *lower,const double *upper)
{
    LIS_INT err;
    LIS_UNSIGNED_INT vg;
    if(!s || !s->view || !sparse_finite(diag,s->matrix->n) ||
       !sparse_finite(lower,s->nnz) || (upper && !sparse_finite(upper,s->nnz)))
        return LIS_ERR_ILL_ARG;
    if(s->symmetric!=(upper==NULL))
    {
        err=lis_matrix_split_triangular_shared_view_rebind_real64(
            s->view,s->topology,diag,lower,upper);
        if(!err)s->symmetric=upper==NULL;
        return err;
    }
    err=lis_matrix_get_generation(s->matrix,NULL,&vg);
    if(err)return err;
    if(vg==(LIS_UNSIGNED_INT)-1)return LIS_ERR_ILL_ARG;
    return lis_matrix_split_triangular_shared_view_set_values_real64(
        s->view,diag,lower,upper);
}

LIS_INT lis_split_auto_session_solve(LIS_SPLIT_AUTO_SESSION s,
    const double *rhs,double *solution,LIS_INT length)
{
    if(!s || !s->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_real64(s->inner,s->matrix,rhs,solution,length,NULL,NULL);
}

LIS_INT lis_split_auto_session_solve_many(LIS_SPLIT_AUTO_SESSION s,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_INT *completed)
{
    if(!s || !s->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_many_real64(s->inner,s->matrix,
        rhs,ldb,solution,ldx,length,nrhs,completed);
}

LIS_INT lis_split_auto_session_get_report(LIS_SPLIT_AUTO_SESSION s,
    LIS_AUTO_REAL64_REPORT *report,size_t size)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_get_real64_report(s->inner,report,size);
}

LIS_INT lis_split_auto_session_set_workspace_limit(LIS_SPLIT_AUTO_SESSION s,size_t bytes)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_set_array_workspace_limit(s->inner,bytes);
}

LIS_INT lis_split_auto_session_begin_trial(LIS_SPLIT_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_begin_trial(s->inner);
}

LIS_INT lis_split_auto_session_commit_trial(LIS_SPLIT_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_commit_trial(s->inner);
}

LIS_INT lis_split_auto_session_rollback_trial(LIS_SPLIT_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_rollback_trial(s->inner);
}

LIS_INT lis_split_auto_session_reset(LIS_SPLIT_AUTO_SESSION s)
{
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_matrix_auto_session_reset(s->inner);
    if(err)return err;
    split_auto_drop_matrix(s);
    return LIS_SUCCESS;
}

void lis_split_auto_session_destroy(LIS_SPLIT_AUTO_SESSION s)
{
    if(!s)return;
    lis_matrix_auto_session_destroy(s->inner);
    split_auto_drop_matrix(s);
    lis_free(s);
}

/* General row topology for borrowed real64 sparse input. */
struct LIS_SPARSE_REAL64_VIEW_STRUCT
{
    LIS_MATRIX matrix;
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW split;
    LIS_INT n,nnz;
    LIS_INT *ptr,*col,*source;
    const double *values;
    uint32_t format;
};
typedef struct { LIS_INT row,col,source; } lis_sparse_entry;

static int64_t sparse_index(const void *p,size_t i,uint32_t width)
{
    if(width==4)
    {
        int32_t x;
        memcpy(&x,(const unsigned char *)p+i*4,4);
        return x;
    }
    else
    {
        int64_t x;
        memcpy(&x,(const unsigned char *)p+i*8,8);
        return x;
    }
}

static int sparse_entry_compare(const void *a,const void *b)
{
    const lis_sparse_entry *x=a,*y=b;
    if(x->row!=y->row)return x->row<y->row?-1:1;
    if(x->col!=y->col)return x->col<y->col?-1:1;
    return 0;
}

static LIS_INT sparse_real64_row(void *data,LIS_INT row,LIS_INT *nnz,
    LIS_INT *cols,LIS_SCALAR *vals)
{
    LIS_SPARSE_REAL64_VIEW v=data;
    LIS_INT start,count,k;
    if(!v || !nnz || row<0 || row>=v->n)return LIS_ERR_ILL_ARG;
    start=v->ptr[row];count=v->ptr[row+1]-start;
    if(!cols && !vals){*nnz=count;return LIS_SUCCESS;}
    if(!cols || !vals || *nnz<count){*nnz=count;return LIS_ERR_ILL_ARG;}
    for(k=0;k<count;k++)
    {
        cols[k]=v->col[start+k];
        vals[k]=(LIS_SCALAR)v->values[v->source?v->source[start+k]:start+k];
    }
    *nnz=count;
    return LIS_SUCCESS;
}

static LIS_INT sparse_real64_matvec(void *data,const LIS_SCALAR *x,LIS_SCALAR *y)
{
    LIS_SPARSE_REAL64_VIEW v=data;
    LIS_INT i,k;
    if(!v || !x || !y || x==y)return LIS_ERR_ILL_ARG;
#ifdef _OPENMP
#pragma omp parallel for private(k) schedule(static)
#endif
    for(i=0;i<v->n;i++)
    {
        LIS_SCALAR sum=0;
        if(v->source)
        {
            for(k=v->ptr[i];k<v->ptr[i+1];k++)
                sum+=(LIS_SCALAR)v->values[v->source[k]]*x[v->col[k]];
        }
        else
        {
            for(k=v->ptr[i];k<v->ptr[i+1];k++)
                sum+=(LIS_SCALAR)v->values[k]*x[v->col[k]];
        }
        y[i]=sum;
    }
    return LIS_SUCCESS;
}

static LIS_INT sparse_real64_matvech(void *data,const LIS_SCALAR *x,LIS_SCALAR *y)
{
    LIS_SPARSE_REAL64_VIEW v=data;
    LIS_INT i,k;
    if(!v || !x || !y || x==y)return LIS_ERR_ILL_ARG;
    /* Serial scatter: no per-thread n-vector allocation. */
    for(i=0;i<v->n;i++)y[i]=0;
    for(i=0;i<v->n;i++)
        for(k=v->ptr[i];k<v->ptr[i+1];k++)
            y[v->col[k]]+=(LIS_SCALAR)v->values[v->source?v->source[k]:k]*x[i];
    return LIS_SUCCESS;
}

static LIS_INT sparse_real64_diagonal(void *data,LIS_SCALAR *diag)
{
    LIS_SPARSE_REAL64_VIEW v=data;
    LIS_INT i,k;
    if(!v || !diag)return LIS_ERR_ILL_ARG;
    for(i=0;i<v->n;i++)
    {
        diag[i]=0;
        for(k=v->ptr[i];k<v->ptr[i+1];k++)
            if(v->col[k]==i)
            {
                diag[i]=(LIS_SCALAR)v->values[v->source?v->source[k]:k];
                break;
            }
    }
    return LIS_SUCCESS;
}


void lis_sparse_real64_view_destroy(LIS_SPARSE_REAL64_VIEW v)
{
    if(!v)return;
    if(v->matrix)lis_matrix_destroy(v->matrix);
    if(v->split)lis_matrix_split_triangular_shared_view_destroy(v->split);
    lis_free(v->ptr);lis_free(v->col);lis_free(v->source);
    lis_free(v);
}

LIS_INT lis_sparse_real64_view_create(const LIS_SPARSE_REAL64_DESC *d,
    LIS_SPARSE_REAL64_VIEW *out,LIS_MATRIX *matrix)
{
    if(!out || !matrix)return LIS_ERR_ILL_ARG;
    *out=NULL;*matrix=NULL;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)d;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SPARSE_REAL64_VIEW v=NULL;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology=NULL;
    lis_sparse_entry *e=NULL;
    LIS_INT i,k,start,end,n,nnz,err=LIS_ERR_ILL_ARG;
    int identity=1;
    int64_t a,b,lo,hi,base;
    uintmax_t maxint=sizeof(LIS_INT)==4?(uintmax_t)INT_MAX:(uintmax_t)LLONG_MAX;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return LIS_ERR_NOT_IMPLEMENTED;
    if(!d || d->struct_size<LIS_SPARSE_REAL64_DESC_V1_SIZE ||
       d->version!=LIS_SPARSE_REAL64_DESC_VERSION || d->reserved ||
       d->format<LIS_SPARSE_REAL64_CSR || d->format>LIS_SPARSE_REAL64_SPLIT ||
       (d->index_bytes!=4 && d->index_bytes!=8) || d->origin>1 ||
       d->n<=0 || d->nnz<0 || (uintmax_t)d->n>=maxint ||
       (uintmax_t)d->nnz>=maxint ||
       (uintmax_t)d->n+1>SIZE_MAX/sizeof(LIS_INT) ||
       (uintmax_t)d->n+1>SIZE_MAX/d->index_bytes ||
       (uintmax_t)d->nnz>SIZE_MAX/d->index_bytes ||
       (uintmax_t)d->nnz>SIZE_MAX/sizeof(*e) ||
       (uintmax_t)d->nnz>SIZE_MAX/sizeof(double) ||
       (uintmax_t)d->nnz>SIZE_MAX/sizeof(LIS_INT) ||
       (uintmax_t)d->n>SIZE_MAX/sizeof(double) ||
       (d->nnz && (!d->index || !d->ptr)) ||
       (d->format!=LIS_SPARSE_REAL64_COO && !d->ptr))
        return LIS_ERR_ILL_ARG;
    n=(LIS_INT)d->n;nnz=(LIS_INT)d->nnz;base=d->origin;
    if(!sparse_finite(d->values,nnz))return LIS_ERR_ILL_ARG;
    if(d->format==LIS_SPARSE_REAL64_SPLIT)
    {
        if(!sparse_finite(d->diagonal,n) ||
           (d->upper && !sparse_finite(d->upper,nnz)))
            return LIS_ERR_ILL_ARG;
        if(d->index_bytes==4 && (d->n>INT32_MAX || d->nnz>INT32_MAX))
            return LIS_ERR_ILL_ARG;
    }
    else if(d->diagonal || d->upper)return LIS_ERR_ILL_ARG;
    v=lis_calloc(sizeof(*v),"generic sparse view");
    if(!v)return LIS_OUT_OF_MEMORY;
    v->n=n;v->nnz=nnz;v->values=d->values;v->format=d->format;
    if(d->format==LIS_SPARSE_REAL64_SPLIT)
    {
        if(d->index_bytes==4)
            err=lis_matrix_create_split_triangular_topology_i32(
                (int32_t)n,(int32_t)nnz,d->ptr,d->index,(int32_t)base,&topology);
        else
            err=lis_matrix_create_split_triangular_topology_i64(
                d->n,d->nnz,d->ptr,d->index,base,&topology);
        if(err)goto done;
        err=lis_matrix_create_split_triangular_shared_view_real64(
            LIS_COMM_WORLD,topology,d->diagonal,d->values,d->upper,&v->matrix,&v->split);
        if(err)goto done;
    }
    else
    {
        if(nnz)
        {
            e=lis_malloc((size_t)nnz*sizeof(*e),"generic sparse topology sort");
            if(!e){err=LIS_OUT_OF_MEMORY;goto done;}
        }
        if(d->format==LIS_SPARSE_REAL64_COO)
        {
            for(k=0;k<nnz;k++)
            {
                a=sparse_index(d->ptr,k,d->index_bytes);
                b=sparse_index(d->index,k,d->index_bytes);
                if(a<base || b<base || a-base>=n || b-base>=n)goto invalid;
                e[k].row=(LIS_INT)(a-base);e[k].col=(LIS_INT)(b-base);e[k].source=k;
            }
        }
        else
        {
            lo=sparse_index(d->ptr,0,d->index_bytes);
            if(lo!=base || sparse_index(d->ptr,n,d->index_bytes)!=d->nnz+base)
                goto invalid;
            for(i=0;i<n;i++)
            {
                hi=sparse_index(d->ptr,(size_t)i+1,d->index_bytes);
                if(hi<lo || hi-base>nnz)goto invalid;
                start=(LIS_INT)(lo-base);end=(LIS_INT)(hi-base);
                for(k=start;k<end;k++)
                {
                    b=sparse_index(d->index,k,d->index_bytes);
                    if(b<base || b-base>=n)goto invalid;
                    e[k].row=d->format==LIS_SPARSE_REAL64_CSR?i:(LIS_INT)(b-base);
                    e[k].col=d->format==LIS_SPARSE_REAL64_CSR?(LIS_INT)(b-base):i;
                    e[k].source=k;
                }
                lo=hi;
            }
        }
        if(nnz>1)qsort(e,(size_t)nnz,sizeof(*e),sparse_entry_compare);
        for(k=1;k<nnz;k++)
            if(e[k].row==e[k-1].row && e[k].col==e[k-1].col)goto invalid;
        v->ptr=lis_calloc(((size_t)n+1)*sizeof(*v->ptr),"generic sparse row pointer");
        if(!v->ptr){err=LIS_OUT_OF_MEMORY;goto done;}
        if(nnz)
        {
            v->col=lis_malloc((size_t)nnz*sizeof(*v->col),"generic sparse column");
            v->source=lis_malloc((size_t)nnz*sizeof(*v->source),"generic sparse mapping");
            if(!v->col || !v->source){err=LIS_OUT_OF_MEMORY;goto done;}
        }
        for(k=0;k<nnz;k++)
        {
            v->ptr[e[k].row+1]++;
            v->col[k]=e[k].col;
            v->source[k]=e[k].source;
            if(e[k].source!=k)identity=0;
        }
        if(identity)
        {
            lis_free(v->source);
            v->source=NULL;
        }
        for(i=0;i<n;i++)v->ptr[i+1]+=v->ptr[i];
        err=lis_matrix_create(LIS_COMM_WORLD,&v->matrix);if(err)goto done;
        err=lis_matrix_set_size(v->matrix,0,n);if(err)goto done;
        err=lis_matrix_set_user(v->matrix,v,sparse_real64_matvec,sparse_real64_matvech);if(err)goto done;
        err=lis_matrix_set_user_row(v->matrix,sparse_real64_row);if(err)goto done;
        err=lis_matrix_set_user_row_thread_safe(v->matrix,LIS_TRUE);if(err)goto done;
        err=lis_matrix_set_user_diagonal(v->matrix,sparse_real64_diagonal);if(err)goto done;
    }
    *out=v;*matrix=v->matrix;v=NULL;err=LIS_SUCCESS;
    goto done;
invalid:
    err=LIS_ERR_ILL_ARG;
done:
    lis_free(e);
    lis_matrix_split_triangular_topology_destroy(topology);
    lis_sparse_real64_view_destroy(v);
    return err;
#endif
}

LIS_INT lis_sparse_real64_view_update(LIS_SPARSE_REAL64_VIEW v,
    const double *values,const double *diagonal,const double *upper)
{
    LIS_UNSIGNED_INT vg;
    LIS_INT err;
    if(!v || !sparse_finite(values,v->nnz))return LIS_ERR_ILL_ARG;
    err=lis_matrix_get_generation(v->matrix,NULL,&vg);if(err)return err;
    if(vg==(LIS_UNSIGNED_INT)-1)return LIS_ERR_ILL_ARG;
    if(v->split)
    {
        if(!sparse_finite(diagonal,v->n) ||
           (upper && !sparse_finite(upper,v->nnz)))return LIS_ERR_ILL_ARG;
        return lis_matrix_split_triangular_shared_view_set_values_real64(
            v->split,diagonal,values,upper);
    }
    if(diagonal || upper)return LIS_ERR_ILL_ARG;
    err=lis_matrix_mark_values_changed(v->matrix);if(err)return err;
    v->values=values;
    return LIS_SUCCESS;
}
/* Typed conservative profile selection, without guessing matrix properties. */
LIS_INT lis_matrix_auto_session_configure_class(LIS_MATRIX_AUTO_SESSION s,
    LIS_INT matrix_class,LIS_REAL tolerance,LIS_INT maxiter,LIS_INT restart)
{
    char options[256];
    const char *method,*pc;
    int n;
    if(!s || !s->solver || maxiter<=0 || restart<=0 ||
       !isfinite((double)tolerance) || tolerance<=0)
        return LIS_ERR_ILL_ARG;
    switch(matrix_class)
    {
    case LIS_AUTO_CLASS_GENERAL: method="fgmres";pc="none";break;
    case LIS_AUTO_CLASS_SPD: method="cg";pc="jacobi";break;
    case LIS_AUTO_CLASS_SYMMETRIC_INDEFINITE: method="minres";pc="none";break;
    default:return LIS_ERR_ILL_ARG;
    }
    n=snprintf(options,sizeof(options),
        "-i %s -p %s -scale none -tol %.17g -maxiter %lld -restart %lld",
        method,pc,(double)tolerance,(long long)maxiter,(long long)restart);
    if(n<0 || (size_t)n>=sizeof(options))return LIS_ERR_ILL_ARG;
    return lis_solver_set_option_replace_if_changed(options,s->solver,NULL);
}

LIS_INT lis_split_auto_session_configure_class(LIS_SPLIT_AUTO_SESSION s,
    LIS_INT matrix_class,LIS_REAL tolerance,LIS_INT maxiter,LIS_INT restart)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_configure_class(s->inner,matrix_class,
        tolerance,maxiter,restart);
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE)
#include "lis_embedding_norm_private.h"

static LIS_INT auto_certify_physical(LIS_MATRIX A,const double *rhs,
    LIS_VECTOR trial,LIS_VECTOR ax,LIS_REAL tol,LIS_REAL *relative)
{
    LIS_INT i,err;
    embedding_norm rnorm={0,0},bnorm={0,0};
    long double rn,bn,q;
    *relative=(LIS_REAL)HUGE_VAL;
    err=lis_matvec(A,trial,ax);if(err)return err;
    for(i=0;i<A->n;i++)
    {
        if(!isfinite((double)trial->value[i]) ||
           !isfinite((double)ax->value[i]) || !isfinite(rhs[i]))
            return LIS_BREAKDOWN;
        embedding_norm_add(&rnorm,(long double)rhs[i]-(long double)ax->value[i]);
        embedding_norm_add(&bnorm,(long double)rhs[i]);
    }
    rn=embedding_norm_value(&rnorm);
    bn=embedding_norm_value(&bnorm);
    if(!isfinite(rn) || !isfinite(bn))return LIS_BREAKDOWN;
    q=bn>0?rn/bn:rn;
    if(!isfinite(q) || !isfinite((double)q))return LIS_BREAKDOWN;
    *relative=(LIS_REAL)q;
    return q<=tol?LIS_SUCCESS:LIS_MAXITER;
}
#endif

LIS_INT lis_matrix_auto_session_solve_certified_real64(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX source,
    const double *rhs,double *solution,LIS_INT length,
    LIS_REAL physical_tol,LIS_INT count,const LIS_FALLBACK_STAGE *stages,
    LIS_INT fallback_budget,LIS_AUTO_CERTIFIED_REPORT *report)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)session;(void)source;(void)rhs;(void)solution;(void)length;
    (void)physical_tol;(void)count;(void)stages;(void)fallback_budget;(void)report;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_AUTO_CERTIFIED_REPORT r;
    LIS_VECTOR trial=NULL,ax=NULL;
    LIS_MATRIX csr=NULL;
    LIS_MATRIX_CSR_CACHE cache=NULL;
    LIS_SOLVER solver;
    LIS_INT err=LIS_ERR_ILL_ARG,i;
    int entered_primary=0;
    if(!report)return LIS_ERR_ILL_ARG;
    memset(&r,0,sizeof(r));
    r.struct_size=(uint32_t)sizeof(r);r.version=LIS_AUTO_CERTIFIED_REPORT_VERSION;
    r.primary_status=r.primary_certificate=r.fallback_status=LIS_ERR_ILL_ARG;
    r.fallback.accepted_stage=-1;
    r.physical_residual=(LIS_REAL)HUGE_VAL;
    if(!session || !(solver=session->solver) || !source || !rhs || !solution ||
       source->label!=LIS_LABEL_MATRIX || length<=0 || source->n!=length ||
       source->gn!=length || source->nprocs!=1 || source->is_scaled ||
       source->np<length || source->pad<0 ||
       (uintmax_t)source->np+(uintmax_t)source->pad >
           (uintmax_t)(sizeof(LIS_INT)==4?INT_MAX:LLONG_MAX) ||
       (uintmax_t)source->np+(uintmax_t)source->pad>SIZE_MAX/sizeof(LIS_SCALAR) ||
       !isfinite((double)physical_tol) || physical_tol<=0 ||
       count<0 || count>LIS_FALLBACK_MAX_STAGES ||
       (count>0 && (!stages || fallback_budget<=0)) ||
       (count==0 && fallback_budget!=0))
        goto done;
    if(sizeof(LIS_SCALAR)!=sizeof(double))
    {err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
    for(i=0;i<length;i++)if(!isfinite(rhs[i]))goto done;
    if(count)
    {
        if(sizeof(LIS_INT)!=4 || !lis_matrix_policy_has_row_access(source,0) ||
           solver->nullspace_dim || solver->left_nullspace_dim ||
           solver->near_nullspace_dim || solver->monitor || solver->convergence)
        {err=LIS_ERR_NOT_IMPLEMENTED;goto done;}
        for(i=0;i<count;i++)if(stages[i].maxiter<=0)goto done;
    }
    err=lis_vector_duplicate(source,&trial);if(err)goto done;
    err=lis_vector_duplicate(source,&ax);if(err)goto done;
    entered_primary=1;
    err=lis_matrix_auto_session_solve_real64(session,source,rhs,
        (double *)trial->value,length,NULL,NULL);
    r.primary_status=err;
    if(!err)
    {
        err=auto_certify_physical(source,rhs,trial,ax,physical_tol,&r.physical_residual);
        r.primary_certificate=err;
        if(!err){r.accepted_path=LIS_AUTO_CERTIFIED_PRIMARY;goto publish;}
    }
    if(err!=LIS_MAXITER && err!=LIS_BREAKDOWN)goto done;
    /* Retire unsuccessful primary state even if the caller disabled fallback. */
    {
        LIS_INT reset=lis_matrix_auto_session_reset(session);
        if(reset){err=reset;goto done;}
    }
    if(!count)goto done;
    err=lis_matrix_materialize_csr_cached(source,&cache,&csr,NULL);
    if(err)goto done;
    r.fallback_called=LIS_TRUE;
    err=lis_solve_fallback_real64(csr,rhs,(double *)trial->value,length,
        count,stages,fallback_budget,physical_tol,&r.fallback);
    r.fallback_status=err;
    if(err)goto done;
    err=auto_certify_physical(source,rhs,trial,ax,physical_tol,&r.physical_residual);
    if(err)goto done;
    r.accepted_path=LIS_AUTO_CERTIFIED_FALLBACK;
publish:
    err=lis_vector_export_real64(trial,solution,length,1,LIS_VECTOR_REAL64_REJECT_LOSS);
    if(err)r.accepted_path=LIS_AUTO_CERTIFIED_NONE;
done:
    /* If the independent check itself fails with an API error, retire
     * the now-untrusted sequence as well. Preserve the actual error. */
    if(err && entered_primary && session && session->has_selection)
        (void)lis_matrix_auto_session_reset(session);
    if(ax)lis_vector_destroy(ax);
    if(trial)lis_vector_destroy(trial);
    lis_matrix_csr_cache_destroy(cache);
    r.return_code=err;*report=r;
    return err;
#endif
}

LIS_INT lis_split_auto_session_solve_certified(
    LIS_SPLIT_AUTO_SESSION s,const double *rhs,double *solution,
    LIS_INT length,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *report)
{
    if(!s || !s->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_certified_real64(s->inner,s->matrix,
        rhs,solution,length,physical_tol,count,stages,fallback_budget,report);
}

/* Managed generic format embedding session. */
struct LIS_SPARSE_AUTO_SESSION_STRUCT
{
    LIS_MATRIX_AUTO_SESSION inner;
    LIS_SPARSE_REAL64_VIEW view;
    LIS_MATRIX matrix;
};

LIS_INT lis_sparse_auto_session_create(LIS_SPARSE_AUTO_SESSION *out)
{
    if(!out)return LIS_ERR_ILL_ARG;
    *out=NULL;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SPARSE_AUTO_SESSION s;
    LIS_INT err;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return LIS_ERR_NOT_IMPLEMENTED;
    s=lis_calloc(sizeof(*s),"managed sparse AUTO session");
    if(!s)return LIS_OUT_OF_MEMORY;
    err=lis_matrix_auto_session_create(&s->inner);
    if(err){lis_free(s);return err;}
    *out=s;return LIS_SUCCESS;
#endif
}

LIS_INT lis_sparse_auto_session_bind(LIS_SPARSE_AUTO_SESSION s,
    const LIS_SPARSE_REAL64_DESC *desc)
{
    LIS_SPARSE_REAL64_VIEW view=NULL;
    LIS_MATRIX matrix=NULL;
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_sparse_real64_view_create(desc,&view,&matrix);if(err)return err;
    if(!auto_layout_compatible(s->inner->solver,matrix->n))
    {lis_sparse_real64_view_destroy(view);return LIS_ERR_ILL_ARG;}
    err=lis_matrix_auto_session_reset(s->inner);
    if(err){lis_sparse_real64_view_destroy(view);return err;}
    lis_sparse_real64_view_destroy(s->view);
    s->view=view;s->matrix=matrix;
    return LIS_SUCCESS;
}

LIS_INT lis_sparse_auto_session_update(LIS_SPARSE_AUTO_SESSION s,
    const double *values,const double *diagonal,const double *upper)
{
    if(!s || !s->view)return LIS_ERR_ILL_ARG;
    return lis_sparse_real64_view_update(s->view,values,diagonal,upper);
}

LIS_INT lis_sparse_auto_session_get_matrix(LIS_SPARSE_AUTO_SESSION s,LIS_MATRIX *matrix)
{
    if(!s || !s->matrix || !matrix)return LIS_ERR_ILL_ARG;
    *matrix=s->matrix;return LIS_SUCCESS;
}

LIS_INT lis_split_auto_session_get_matrix(LIS_SPLIT_AUTO_SESSION s,LIS_MATRIX *matrix)
{
    if(!s || !s->matrix || !matrix)return LIS_ERR_ILL_ARG;
    *matrix=s->matrix;return LIS_SUCCESS;
}

LIS_INT lis_sparse_auto_session_get_solver(LIS_SPARSE_AUTO_SESSION s,LIS_SOLVER *solver)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_get_solver(s->inner,solver);
}

LIS_INT lis_sparse_auto_session_configure_class(LIS_SPARSE_AUTO_SESSION s,
    LIS_INT matrix_class,LIS_REAL tolerance,LIS_INT maxiter,LIS_INT restart)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_configure_class(s->inner,matrix_class,tolerance,maxiter,restart);
}

LIS_INT lis_sparse_auto_session_solve(LIS_SPARSE_AUTO_SESSION s,
    const double *rhs,double *solution,LIS_INT length)
{
    if(!s || !s->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_real64(s->inner,s->matrix,rhs,solution,length,NULL,NULL);
}

LIS_INT lis_sparse_auto_session_solve_many(LIS_SPARSE_AUTO_SESSION s,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_INT *completed)
{
    if(!s || !s->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_many_real64(s->inner,s->matrix,
        rhs,ldb,solution,ldx,length,nrhs,completed);
}

LIS_INT lis_sparse_auto_session_solve_certified(LIS_SPARSE_AUTO_SESSION s,
    const double *rhs,double *solution,LIS_INT length,LIS_REAL physical_tol,
    LIS_INT count,const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *report)
{
    if(!s || !s->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_certified_real64(s->inner,s->matrix,
        rhs,solution,length,physical_tol,count,stages,fallback_budget,report);
}

LIS_INT lis_sparse_auto_session_get_report(LIS_SPARSE_AUTO_SESSION s,
    LIS_AUTO_REAL64_REPORT *report,size_t size)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_get_real64_report(s->inner,report,size);
}

LIS_INT lis_sparse_auto_session_set_workspace_limit(LIS_SPARSE_AUTO_SESSION s,size_t bytes)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_set_array_workspace_limit(s->inner,bytes);
}

LIS_INT lis_sparse_auto_session_begin_trial(LIS_SPARSE_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_begin_trial(s->inner);
}

LIS_INT lis_sparse_auto_session_commit_trial(LIS_SPARSE_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_commit_trial(s->inner);
}

LIS_INT lis_sparse_auto_session_rollback_trial(LIS_SPARSE_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_rollback_trial(s->inner);
}

LIS_INT lis_sparse_auto_session_reset(LIS_SPARSE_AUTO_SESSION s)
{
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_matrix_auto_session_reset(s->inner);if(err)return err;
    lis_sparse_real64_view_destroy(s->view);
    s->view=NULL;s->matrix=NULL;
    return LIS_SUCCESS;
}

void lis_sparse_auto_session_destroy(LIS_SPARSE_AUTO_SESSION s)
{
    if(!s)return;
    lis_matrix_auto_session_destroy(s->inner);
    lis_sparse_real64_view_destroy(s->view);
    lis_free(s);
}

static LIS_INT auto_prepare_geometry(LIS_MATRIX A,LIS_SOLVER solver,
    const LIS_FEA_GEOMETRY_DESC *g,LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    int64_t *map=NULL;
    LIS_INT i,err;
    if(!A || !solver || !g || g->struct_size<LIS_FEA_GEOMETRY_DESC_V1_SIZE ||
       g->version!=LIS_FEA_GEOMETRY_DESC_VERSION || g->reserved ||
       g->equation_count!=A->n || !g->equation_node ||
       (g->index_bytes!=4 && g->index_bytes!=8) ||
       (uintmax_t)A->n>SIZE_MAX/sizeof(*map))
        return LIS_ERR_ILL_ARG;
    map=lis_malloc((size_t)A->n*sizeof(*map),"FEA geometry equation map");
    if(!map)return LIS_OUT_OF_MEMORY;
    for(i=0;i<A->n;i++)map[i]=sparse_index(g->equation_node,i,g->index_bytes);
    err=lis_solver_prepare_amg_rigid_body_basis(A,solver,g->node_count,g->xyz,
        map,g->dof_class,g->reference_xyz,g->relative_tolerance,diagnostics);
    lis_free(map);return err;
}

LIS_INT lis_sparse_auto_session_prepare_geometry(LIS_SPARSE_AUTO_SESSION s,
    const LIS_FEA_GEOMETRY_DESC *g,LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return auto_prepare_geometry(s->matrix,s->inner->solver,g,diagnostics);
}

LIS_INT lis_split_auto_session_prepare_geometry(LIS_SPLIT_AUTO_SESSION s,
    const LIS_FEA_GEOMETRY_DESC *g,LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return auto_prepare_geometry(s->matrix,s->inner->solver,g,diagnostics);
}

static LIS_INT auto_set_partition(LIS_MATRIX A,LIS_SOLVER solver,
    int64_t count,uint32_t width,const void *labels)
{
    LIS_INT *p=NULL,i,err,equal;
    int64_t x;
    if(!solver || count<0 || (count==0 && labels) ||
       (count>0 && (!A || count!=A->n || !labels ||
        (width!=4 && width!=8) || (uintmax_t)count>SIZE_MAX/sizeof(*p) ||
        (uintmax_t)count>SIZE_MAX/width)))
        return LIS_ERR_ILL_ARG;
    if(count)
    {
        p=lis_malloc((size_t)count*sizeof(*p),"FEA contact partition");
        if(!p)return LIS_OUT_OF_MEMORY;
        for(i=0;i<(LIS_INT)count;i++)
        {
            x=sparse_index(labels,i,width);
            if(sizeof(LIS_INT)==4 && (x<INT_MIN || x>INT_MAX))
            {lis_free(p);return LIS_ERR_ILL_ARG;}
            p[i]=(LIS_INT)x;
        }
    }
    err=lis_solver_compare_mfamg_contact_partition(solver,(LIS_INT)count,p,&equal);
    if(!err && !equal)err=lis_solver_set_mfamg_contact_partition(solver,(LIS_INT)count,p);
    lis_free(p);return err;
}

LIS_INT lis_sparse_auto_session_set_partition(LIS_SPARSE_AUTO_SESSION s,
    int64_t count,uint32_t width,const void *labels)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return auto_set_partition(s->matrix,s->inner->solver,count,width,labels);
}

LIS_INT lis_split_auto_session_set_partition(LIS_SPLIT_AUTO_SESSION s,
    int64_t count,uint32_t width,const void *labels)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return auto_set_partition(s->matrix,s->inner->solver,count,width,labels);
}

static LIS_INT auto_clear_layout(LIS_MATRIX_AUTO_SESSION s)
{
    LIS_INT err;
    if(!s)return LIS_ERR_ILL_ARG;
    err=lis_matrix_auto_session_reset(s);if(err)return err;
    if((err=lis_solver_clear_nullspace(s->solver)) ||
       (err=lis_solver_clear_left_nullspace(s->solver)) ||
       (err=lis_solver_clear_near_nullspace(s->solver)) ||
       (err=lis_solver_clear_amg_coarse_basis(s->solver)))return err;
    return lis_solver_set_mfamg_contact_partition(s->solver,0,NULL);
}

LIS_INT lis_sparse_auto_session_clear_layout(LIS_SPARSE_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return auto_clear_layout(s->inner);
}

LIS_INT lis_split_auto_session_clear_layout(LIS_SPLIT_AUTO_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return auto_clear_layout(s->inner);
}

LIS_INT lis_matrix_auto_session_solve_many_certified_real64(
    LIS_MATRIX_AUTO_SESSION session,LIS_MATRIX source,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *reports,LIS_INT *completed)
{
    size_t nb,nx,nr=0;
    LIS_INT i,err;
    LIS_AUTO_CERTIFIED_REPORT tmp;
    if(!session || !source || !rhs || !solution || !completed ||
       lis_matrix_auto_session_array_span(length,nrhs,ldb,&nb) ||
       lis_matrix_auto_session_array_span(length,nrhs,ldx,&nx) ||
       (reports && (uintmax_t)nrhs>SIZE_MAX/sizeof(*reports)))
        return LIS_ERR_ILL_ARG;
    if((uintmax_t)nb>UINTPTR_MAX-(uintptr_t)rhs ||
       (uintmax_t)nx>UINTPTR_MAX-(uintptr_t)solution ||
       (rhs==solution ? ldb!=ldx : auto_array_overlap(rhs,nb,solution,nx)) ||
       auto_array_overlap(completed,sizeof(*completed),rhs,nb) ||
       auto_array_overlap(completed,sizeof(*completed),solution,nx))
        return LIS_ERR_ILL_ARG;
    if(reports)
    {
        nr=(size_t)nrhs*sizeof(*reports);
        if(auto_array_overlap(reports,nr,rhs,nb) ||
           auto_array_overlap(reports,nr,solution,nx) ||
           auto_array_overlap(reports,nr,completed,sizeof(*completed)))
            return LIS_ERR_ILL_ARG;
    }
    *completed=0;
    for(i=0;i<nrhs;i++)
    {
        err=lis_matrix_auto_session_solve_certified_real64(session,source,
            rhs+(size_t)i*ldb,solution+(size_t)i*ldx,length,physical_tol,
            count,stages,fallback_budget,reports?&reports[i]:&tmp);
        if(err)return err;
        *completed=i+1;
    }
    return LIS_SUCCESS;
}

LIS_INT lis_split_auto_session_solve_many_certified(
    LIS_SPLIT_AUTO_SESSION session,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *reports,LIS_INT *completed)
{
    if(!session || !session->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_many_certified_real64(session->inner,
        session->matrix,rhs,ldb,solution,ldx,length,nrhs,physical_tol,count,
        stages,fallback_budget,reports,completed);
}

LIS_INT lis_sparse_auto_session_solve_many_certified(
    LIS_SPARSE_AUTO_SESSION session,
    const double *rhs,size_t ldb,double *solution,size_t ldx,
    LIS_INT length,LIS_INT nrhs,LIS_REAL physical_tol,LIS_INT count,
    const LIS_FALLBACK_STAGE *stages,LIS_INT fallback_budget,
    LIS_AUTO_CERTIFIED_REPORT *reports,LIS_INT *completed)
{
    if(!session || !session->matrix)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_solve_many_certified_real64(session->inner,
        session->matrix,rhs,ldb,solution,ldx,length,nrhs,physical_tol,count,
        stages,fallback_budget,reports,completed);
}


/* Managed A/P embedding builds on the existing paired AUTO path. The
 * current materialization is never passed to the solver as P: only the
 * independently owned immutable snapshot may be retained by factors. */
struct LIS_FEA_AP_SESSION_STRUCT
{
    LIS_MATRIX_AUTO_SESSION inner;
    LIS_SPARSE_REAL64_VIEW av,pv;
    LIS_MATRIX a,p,snapshot;
    LIS_MATRIX_CSR_CACHE current;
    LIS_INT max_reuses,max_iterations,age,rebuild_next;
    LIS_REAL max_drift;
    LIS_INT mfamg_max_refreshes,mfamg_refreshes;
    LIS_REAL mfamg_refresh_max_drift;
    LIS_REAL mfamg_retained_bound,mfamg_candidate_bound;
    LIS_INT mfamg_refresh_decision;
    double mfamg_refresh_seconds;
};

static void fea_ap_drop_snapshot(LIS_FEA_AP_SESSION s)
{
    if(s->snapshot)lis_matrix_destroy(s->snapshot);
    s->snapshot=NULL;s->age=0;s->rebuild_next=0;s->mfamg_refreshes=0;
    s->mfamg_retained_bound=0;
    lis_matrix_csr_cache_destroy(s->current);s->current=NULL;
}

static LIS_INT fea_ap_invalidate(LIS_FEA_AP_SESSION s)
{
    LIS_INT err;
    err=lis_matrix_auto_session_reset(s->inner);
    if(!err)fea_ap_drop_snapshot(s); /* NULL snapshot forces INITIAL. */
    else s->rebuild_next=LIS_TRUE; /* Do not reuse after failed retirement. */
    return err;
}

LIS_INT lis_fea_ap_session_create(LIS_FEA_AP_SESSION *out)
{
    if(!out)return LIS_ERR_ILL_ARG;
    *out=NULL;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_FEA_AP_SESSION s;
    LIS_INT err;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return LIS_ERR_NOT_IMPLEMENTED;
    s=lis_calloc(sizeof(*s),"managed FEA A/P session");
    if(!s)return LIS_OUT_OF_MEMORY;
    err=lis_matrix_auto_session_create(&s->inner);
    if(err){lis_free(s);return err;}
    s->mfamg_candidate_bound=(LIS_REAL)HUGE_VAL;
    *out=s;return LIS_SUCCESS;
#endif
}

/* Managed views are local, unscaled and equation-ordered. Reject a
 * mismatched distribution before changing the previously bound pair. */
static int fea_ap_layout_valid(LIS_MATRIX a)
{
    return a && a->n>0 && a->gn==a->n && a->nprocs==1 &&
        a->is==0 && a->ie==a->n && a->np>=a->n && a->pad>=0 && !a->is_scaled;
}

static int fea_ap_layout_match(LIS_MATRIX a,LIS_MATRIX p)
{
    return fea_ap_layout_valid(a) && fea_ap_layout_valid(p) &&
        a->n==p->n && a->gn==p->gn && a->np==p->np && a->pad==p->pad &&
        a->is==p->is && a->ie==p->ie;
}

LIS_INT lis_fea_ap_session_bind(LIS_FEA_AP_SESSION s,
    const LIS_SPARSE_REAL64_DESC *a,const LIS_SPARSE_REAL64_DESC *p)
{
    LIS_SPARSE_REAL64_VIEW av=NULL,pv=NULL;
    LIS_MATRIX am=NULL,pm=NULL;
    LIS_INT err;
    if(!s || !a || s->inner->trial_active)return LIS_ERR_ILL_ARG;
    err=lis_sparse_real64_view_create(a,&av,&am);if(err)goto done;
    if(p){err=lis_sparse_real64_view_create(p,&pv,&pm);if(err)goto done;}
    if(!fea_ap_layout_valid(am) || (pm && !fea_ap_layout_match(am,pm)) ||
       !auto_layout_compatible(s->inner->solver,am->n))
    {err=LIS_ERR_ILL_ARG;goto done;}
    err=fea_ap_invalidate(s);if(err)goto done;
    lis_sparse_real64_view_destroy(s->av);lis_sparse_real64_view_destroy(s->pv);
    s->av=av;s->pv=pv;s->a=am;s->p=pm;
    av=pv=NULL;
done:
    lis_sparse_real64_view_destroy(av);lis_sparse_real64_view_destroy(pv);
    return err;
}

LIS_INT lis_fea_ap_session_get_solver(LIS_FEA_AP_SESSION s,LIS_SOLVER *solver)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_get_solver(s->inner,solver);
}

LIS_INT lis_fea_ap_session_update_a(LIS_FEA_AP_SESSION s,
    const double *values,const double *diagonal,const double *upper)
{
    LIS_INT err;
    if(!s || !s->av)return LIS_ERR_ILL_ARG;
    err=lis_sparse_real64_view_update(s->av,values,diagonal,upper);
    /* A is the snapshot source only in implicit-P mode. The normal
     * generation change is sufficient; force_refresh also ensures a full
     * pattern/value pass for this managed notification. */
    if(!err && !s->pv && s->current)s->current->force_refresh=LIS_TRUE;
    return err;
}

LIS_INT lis_fea_ap_session_update_p(LIS_FEA_AP_SESSION s,
    const double *values,const double *diagonal,const double *upper)
{
    LIS_INT err;
    if(!s || !s->pv)return LIS_ERR_ILL_ARG;
    err=lis_sparse_real64_view_update(s->pv,values,diagonal,upper);
    if(!err && s->current)s->current->force_refresh=LIS_TRUE;
    return err;
}

LIS_INT lis_fea_ap_session_set_reuse_policy(LIS_FEA_AP_SESSION s,
    LIS_INT max_reuses,LIS_REAL max_drift,LIS_INT max_iterations)
{
    if(!s || max_reuses<0 || max_iterations<0 ||
       !isfinite((double)max_drift) || max_drift<0)
        return LIS_ERR_ILL_ARG;
    s->max_reuses=max_reuses;s->max_drift=max_drift;s->max_iterations=max_iterations;
    return LIS_SUCCESS;
}

LIS_INT lis_fea_ap_session_set_mfamg_refresh_policy(LIS_FEA_AP_SESSION s,
    LIS_INT max_refreshes,LIS_REAL max_drift)
{
    if(!s || max_refreshes<0 || !isfinite((double)max_drift) ||
       max_drift<0 || (max_refreshes>0 && max_drift<=0))
        return LIS_ERR_ILL_ARG;
    if(s->inner->trial_active)return LIS_ERR_ILL_ARG;
    s->mfamg_max_refreshes=max_refreshes;
    s->mfamg_refresh_max_drift=max_drift;
    return LIS_SUCCESS;
}

LIS_INT lis_fea_ap_session_get_mfamg_refresh_info(LIS_FEA_AP_SESSION s,
    LIS_INT *refreshes,double *last_seconds)
{
    if(!s || !refreshes || !last_seconds)return LIS_ERR_ILL_ARG;
    *refreshes=s->mfamg_refreshes;
    *last_seconds=s->mfamg_refresh_seconds;
    return LIS_SUCCESS;
}

LIS_INT lis_fea_ap_session_get_mfamg_refresh_diagnostics(LIS_FEA_AP_SESSION s,
    LIS_INT *decision,LIS_REAL *retained_bound,LIS_REAL *candidate_bound)
{
    if(!s || !decision || !retained_bound || !candidate_bound ||
       retained_bound==candidate_bound)return LIS_ERR_ILL_ARG;
    *decision=s->mfamg_refresh_decision;
    *retained_bound=s->mfamg_retained_bound;
    *candidate_bound=s->mfamg_candidate_bound;
    return LIS_SUCCESS;
}

LIS_INT lis_fea_ap_session_check_config(LIS_FEA_AP_SESSION s)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)s;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SOLVER solver;
    LIS_INT method,kind,threads=1;
    if(!s || !s->inner || !(solver=s->inner->solver))return LIS_ERR_ILL_ARG;
    method=solver->options[LIS_OPTIONS_SOLVER];
    kind=solver->options[LIS_OPTIONS_PRECON];
#ifdef _OPENMP
    threads=solver->num_threads>0?solver->num_threads:omp_get_max_threads();
#endif
    /* This wrapper owns the sequence lifecycle; a solver already prepared
     * through the standalone setup path cannot be safely adopted here. */
    if(sizeof(LIS_SCALAR)!=sizeof(double) || solver->setup ||
       solver->sequence_policy!=LIS_SEQUENCE_POLICY_AUTO ||
       (method!=LIS_SOLVER_GMRES && method!=LIS_SOLVER_FGMRES) ||
       (kind!=LIS_PRECON_TYPE_JACOBI && kind!=LIS_PRECON_TYPE_ILUT &&
        kind!=LIS_PRECON_TYPE_MFAMG && kind!=LIS_PRECON_TYPE_MFAMG_ILUTP) ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT ||
       solver->options[LIS_OPTIONS_STORAGE]!=0 ||
       solver->options[LIS_OPTIONS_ADDS] || solver->options[LIS_OPTIONS_USE_AT] ||
       solver->nullspace_dim || solver->left_nullspace_dim ||
       solver->near_nullspace_dim || solver->precon_half_mode!=LIS_PRECON_HALF_OFF ||
       solver->sequence_mfamg_max_age ||
       solver->sequence_precon_refresh_policy==LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP ||
       solver->monitor || solver->convergence)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(kind==LIS_PRECON_TYPE_MFAMG_ILUTP && method!=LIS_SOLVER_FGMRES)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(kind==LIS_PRECON_TYPE_ILUT || kind==LIS_PRECON_TYPE_MFAMG_ILUTP)
    {
        if(solver->ilut_ras_overlap<0)
        {
            if(threads!=1 || solver->ilut_schur)return LIS_ERR_NOT_IMPLEMENTED;
        }
        else if(solver->ilut_ras_overlap>2 || solver->ilut_ras_domains<2 ||
                solver->ilut_ras_domains>16 ||
                (s->a && solver->ilut_ras_domains>s->a->n))
            return LIS_ERR_ILL_ARG;
    }
    if((kind==LIS_PRECON_TYPE_MFAMG || kind==LIS_PRECON_TYPE_MFAMG_ILUTP) &&
       (solver->amg_coarse_basis_dim<=0 || !solver->amg_coarse_basis))
        return LIS_ERR_ILL_ARG;
    return LIS_SUCCESS;
#endif
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE)
static int fea_ap_same_pattern(LIS_MATRIX a,LIS_MATRIX p)
{
    LIS_INT i;
    if(!a || !p || a->n!=p->n || a->nnz!=p->nnz)return 0;
    for(i=0;i<a->n;i++)if(a->ptr[i]!=p->ptr[i])return 0;
    if(a->ptr[a->n]!=p->ptr[p->n])return 0;
    for(i=0;i<a->nnz;i++)if(a->index[i]!=p->index[i])return 0;
    return 1;
}

static LIS_REAL fea_ap_drift(LIS_MATRIX a,LIS_MATRIX p)
{
    LIS_INT i;
    embedding_norm delta={0,0},ref={0,0};
    long double d,r,q;
    for(i=0;i<a->nnz;i++)
    {
        if(!isfinite((double)a->value[i]) || !isfinite((double)p->value[i]))
            return (LIS_REAL)HUGE_VAL;
        embedding_norm_add(&delta,(long double)a->value[i]-(long double)p->value[i]);
        embedding_norm_add(&ref,(long double)p->value[i]);
    }
    d=embedding_norm_value(&delta);r=embedding_norm_value(&ref);
    if(!isfinite(d) || !isfinite(r))return (LIS_REAL)HUGE_VAL;
    q=r>0?d/r:(d==0?0:HUGE_VAL);
    return isfinite(q) && isfinite((double)q)?(LIS_REAL)q:(LIS_REAL)HUGE_VAL;
}

/* In exact arithmetic, if B bounds ||P-P0||/||P0||, and d is
 * ||Pnext-P||/||P||, the triangle inequality gives B+(1+B)*d.
 * Track this conservative estimate rather than another CSR snapshot.
 * Use extended intermediates and round the stored estimate upward;
 * nonrepresentable estimates fail the drift gate. This is a numerical
 * policy estimate, not a certified floating-point error bound. */
static LIS_REAL fea_ap_mfamg_accumulated_drift(LIS_REAL bound,LIS_REAL step)
{
    long double b=(long double)bound,d,q;
    if(!isfinite((double)bound) || !isfinite((double)step) ||
       bound<0 || step<0)return (LIS_REAL)HUGE_VAL;
    if(step==0)return bound;
    d=(long double)nextafter((double)step,HUGE_VAL);
    q=b+(1+b)*d;
    if(!isfinite(q) || !isfinite((double)q))return (LIS_REAL)HUGE_VAL;
    return (LIS_REAL)nextafter((double)q,HUGE_VAL);
}

/* Layer 1 of 3: decide managed drift/budget admission. The solver and
 * preconditioner helpers separately validate native state and hierarchy. */
static LIS_INT fea_ap_mfamg_refresh_decision(LIS_FEA_AP_SESSION s,
    LIS_INT reason,LIS_REAL drift)
{
    if(!reason || reason==LIS_FEA_AP_REASON_INITIAL)
        return LIS_FEA_MFAMG_REFRESH_NOT_REQUESTED;
    if(!s->max_reuses || !s->mfamg_max_refreshes)
        return LIS_FEA_MFAMG_REFRESH_DISABLED;
    if(reason==LIS_FEA_AP_REASON_PATTERN)
        return LIS_FEA_MFAMG_REFRESH_PATTERN;
    if(s->rebuild_next ||
       (reason!=LIS_FEA_AP_REASON_AGE && reason!=LIS_FEA_AP_REASON_DRIFT))
        return LIS_FEA_MFAMG_REFRESH_REBUILD_TRIGGER;
    if(s->inner->solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG ||
       s->inner->solver->options[LIS_OPTIONS_SOLVER]!=LIS_SOLVER_FGMRES)
        return LIS_FEA_MFAMG_REFRESH_SOLVER_KIND;
    if(s->mfamg_refreshes>=s->mfamg_max_refreshes)
        return LIS_FEA_MFAMG_REFRESH_COUNT_LIMIT;
    if(drift==0)return LIS_FEA_MFAMG_REFRESH_ZERO_DRIFT;
    if(!isfinite((double)drift) || drift<0 ||
       drift>s->mfamg_refresh_max_drift)
        return LIS_FEA_MFAMG_REFRESH_STEP_DRIFT;
    s->mfamg_candidate_bound=fea_ap_mfamg_accumulated_drift(
        s->mfamg_retained_bound,drift);
    if(!isfinite((double)s->mfamg_candidate_bound) ||
       s->mfamg_candidate_bound>s->mfamg_refresh_max_drift)
        return LIS_FEA_MFAMG_REFRESH_CUMULATIVE_DRIFT;
    /* Internal admission only; the native helper must confirm success. */
    return LIS_FEA_MFAMG_REFRESH_ACCEPTED;
}

/* Keep both immutable CSR snapshots alive until the hierarchy has been
 * transferred or retired. The existing native scalar updater replaces
 * coarse matrices, refreshes smoothers and refactors the dense terminal,
 * but retains the aggregate maps. An ineligible refresh uses the same
 * newly materialized CSR for a normal full rebuild. */
static LIS_INT fea_ap_replace_snapshot(LIS_FEA_AP_SESSION s,LIS_MATRIX source,
    LIS_INT try_refresh,LIS_INT *action)
{
    LIS_MATRIX next=NULL,old=s->snapshot;
    LIS_MATRIX_AUTO_SESSION inner=s->inner;
    LIS_INT err;
    uint64_t as,av,ps,pv;
    double start;
    *action=LIS_FEA_AP_REBUILD;
    err=lis_matrix_materialize_csr_owned(source,&next);
    if(err)
    {
        if(try_refresh)s->mfamg_refresh_decision=LIS_FEA_MFAMG_REFRESH_ERROR;
        return err;
    }
    if(try_refresh)s->mfamg_refresh_decision=LIS_FEA_MFAMG_REFRESH_MANAGED_STATE;
    if(try_refresh && old && inner->paired && inner->has_selection &&
       inner->source==s->a && inner->precon_source==old &&
       inner->selected_policy==LIS_MATRIX_POLICY_DIRECT)
    {
        err=lis_matrix_materialize_source_stamp(s->a,&as,&av,0);
        if(err){s->mfamg_refresh_decision=LIS_FEA_MFAMG_REFRESH_ERROR;goto fail;}
        if(as==inner->structure_stamp)
        {
            err=lis_matrix_materialize_source_stamp(next,&ps,&pv,0);
            if(err){s->mfamg_refresh_decision=LIS_FEA_MFAMG_REFRESH_ERROR;goto fail;}
            start=lis_wtime();
            err=lis_solver_sequence_refresh_mfamg_snapshot(inner->solver,
                old,next,&s->mfamg_refresh_decision);
            s->mfamg_refresh_seconds+=lis_wtime()-start;
            if(err)goto fail; /* helper retired partial state */
            if(s->mfamg_refresh_decision==LIS_FEA_MFAMG_REFRESH_ACCEPTED)
            {
                /* Native sequence metadata already points to next.
                 * Synchronize the managed paired selection, otherwise the
                 * next paired solve would discard the refreshed hierarchy. */
                inner->precon_source=next;
                inner->precon_structure_stamp=ps;
                inner->precon_value_stamp=pv;
                /* DIRECT borrows the owned CSR, not a materialized cache
                 * entry. Its cache epoch is therefore zero. */
                inner->precon_csr_epoch=0;
                s->snapshot=next;s->age=0;s->rebuild_next=0;
                s->mfamg_retained_bound=s->mfamg_candidate_bound;
                s->mfamg_refreshes++;
                lis_matrix_destroy(old);
                *action=LIS_FEA_AP_REFRESH;
                return LIS_SUCCESS;
            }
        }
    }
    err=lis_matrix_auto_session_reset(inner);
    if(err)goto fail;
    if(old)lis_matrix_destroy(old);
    s->snapshot=next;s->age=0;s->rebuild_next=0;s->mfamg_refreshes=0;
    s->mfamg_retained_bound=0;
    return LIS_SUCCESS;
fail:
    /* A failed native update has already retired its sequence precon.
     * Earlier failures cannot have transferred any references to next. */
    lis_matrix_destroy(next);
    return err;
}

static LIS_INT fea_ap_attempt(LIS_FEA_AP_SESSION s,const double *rhs,
    const double *initial,LIS_INT n,LIS_VECTOR b,LIS_VECTOR x,LIS_VECTOR ax,
    LIS_REAL tol,LIS_FEA_AP_REPORT *r)
{
    LIS_INT err,status;
    r->diagnostics_available=LIS_FALSE;
    r->certificate_checked=LIS_FALSE;
    r->certificate_status=LIS_ERR_ILL_ARG;
    r->physical_residual=(LIS_REAL)HUGE_VAL;
    memset(&r->solver,0,sizeof(r->solver));
    memset(&r->sequence,0,sizeof(r->sequence));
    err=lis_vector_import_real64(b,rhs,n,1);if(err)return err;
    err=initial?lis_vector_import_real64(x,initial,n,1):
                lis_vector_set_all((LIS_SCALAR)0,x);
    if(err)return err;
    r->attempts++;
    err=lis_matrix_auto_session_solve_with_precon_matrix(s->inner,s->a,
        s->snapshot,b,x,NULL,NULL,NULL,NULL);
    if(err)return err;
    if(!lis_solver_get_report(s->inner->solver,&r->solver) &&
       !lis_solver_get_sequence_diagnostics(s->inner->solver,&r->sequence))
        r->diagnostics_available=LIS_TRUE;
    else
    {
        memset(&r->solver,0,sizeof(r->solver));
        memset(&r->sequence,0,sizeof(r->sequence));
    }
    err=lis_solver_get_status(s->inner->solver,&status);if(err)return err;
    if(status!=LIS_SUCCESS)return status;
    r->certificate_checked=LIS_TRUE;
    r->certificate_status=auto_certify_physical(s->a,rhs,x,ax,tol,&r->physical_residual);
    return r->certificate_status;
}
#endif

LIS_INT lis_fea_ap_session_solve_certified(LIS_FEA_AP_SESSION s,
    const double *rhs,const double *initial,double *solution,LIS_INT n,
    LIS_REAL tol,LIS_FEA_AP_REPORT *report)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    (void)s;(void)rhs;(void)initial;(void)solution;(void)n;(void)tol;(void)report;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_FEA_AP_REPORT r;
    LIS_MATRIX source,current=NULL;
    LIS_VECTOR b=NULL,x=NULL,ax=NULL;
    LIS_INT err=LIS_ERR_ILL_ARG,reason=0,try_refresh=LIS_FALSE;
    size_t bytes;
    uintmax_t slots;
    int entered=0;
    if(!report || !rhs || !solution ||
       lis_matrix_auto_session_array_span(n,1,(size_t)(n>0?n:0),&bytes) ||
       auto_array_overlap(report,sizeof(*report),rhs,bytes) ||
       auto_array_overlap(report,sizeof(*report),solution,bytes) ||
       (initial && auto_array_overlap(report,sizeof(*report),initial,bytes)))
        return LIS_ERR_ILL_ARG;
    memset(&r,0,sizeof(r));r.struct_size=(uint32_t)sizeof(r);
    r.version=LIS_FEA_AP_REPORT_VERSION;r.first_status=LIS_ERR_ILL_ARG;
    r.first_certificate_status=r.certificate_status=LIS_ERR_ILL_ARG;
    r.physical_residual=r.relative_drift=(LIS_REAL)HUGE_VAL;
    if(!s || !s->a || s->a->n!=n || s->a->gn!=n ||
       !isfinite((double)tol) || tol<=0 ||
       !sparse_finite(rhs,n) || (initial && !sparse_finite(initial,n)))
        goto done;
    if(!fea_ap_layout_valid(s->a) || (s->p && !fea_ap_layout_match(s->a,s->p)))
        goto done;
    err=lis_fea_ap_session_check_config(s);if(err)goto done;
    s->mfamg_refresh_seconds=0;
    s->mfamg_refresh_decision=LIS_FEA_MFAMG_REFRESH_NOT_REQUESTED;
    s->mfamg_candidate_bound=(LIS_REAL)HUGE_VAL;
    err=LIS_ERR_ILL_ARG;
    slots=(uintmax_t)s->a->np+(uintmax_t)s->a->pad;
    if(slots>(sizeof(LIS_INT)==4?(uintmax_t)INT_MAX:(uintmax_t)LLONG_MAX) ||
       slots>SIZE_MAX/sizeof(LIS_SCALAR))goto done;
    /* Allocate work before disturbing previously certified numerical state. */
    err=lis_vector_duplicate(s->a,&b);if(err)goto done;
    err=lis_vector_duplicate(s->a,&x);if(err)goto done;
    err=lis_vector_duplicate(s->a,&ax);if(err)goto done;
    source=s->p?s->p:s->a;
    entered=1;
    err=lis_matrix_materialize_csr_cached(source,&s->current,&current,NULL);
    if(err)goto done;
    if(!s->snapshot)reason=LIS_FEA_AP_REASON_INITIAL;
    else if(!fea_ap_same_pattern(current,s->snapshot))reason=LIS_FEA_AP_REASON_PATTERN;
    else
    {
        r.relative_drift=fea_ap_drift(current,s->snapshot);
        if(!s->max_reuses)reason=LIS_FEA_AP_REASON_DISABLED;
        else if(s->rebuild_next)reason=LIS_FEA_AP_REASON_ITERATIONS;
        else if(s->age>=s->max_reuses)reason=LIS_FEA_AP_REASON_AGE;
        else if(!isfinite((double)r.relative_drift) || r.relative_drift>s->max_drift)
            reason=LIS_FEA_AP_REASON_DRIFT;
    }
    r.reason=reason;
    r.first_action=r.final_action=reason?LIS_FEA_AP_REBUILD:LIS_FEA_AP_REUSE;
    s->mfamg_refresh_decision=fea_ap_mfamg_refresh_decision(s,reason,r.relative_drift);
    try_refresh=(s->mfamg_refresh_decision==LIS_FEA_MFAMG_REFRESH_ACCEPTED);
    if(reason)
    {
        err=fea_ap_replace_snapshot(s,source,try_refresh,&r.final_action);
        r.first_action=r.final_action;
        if(err)goto done;
    }
    err=fea_ap_attempt(s,rhs,initial,n,b,x,ax,tol,&r);
    r.first_status=err;
    r.first_certificate_checked=r.certificate_checked;
    r.first_certificate_status=r.certificate_status;
    if((r.first_action==LIS_FEA_AP_REUSE || r.first_action==LIS_FEA_AP_REFRESH) &&
       (err==LIS_MAXITER || err==LIS_BREAKDOWN))
    {
        r.reason=LIS_FEA_AP_REASON_RETRY;
        err=fea_ap_replace_snapshot(s,source,LIS_FALSE,&r.final_action);
        if(err)goto done;
        /* One wrapper retry, from zero. Never publish the rejected trial. */
        err=fea_ap_attempt(s,rhs,NULL,n,b,x,ax,tol,&r);
    }
    if(err)goto done;
    err=lis_vector_export_real64(x,solution,n,1,LIS_VECTOR_REAL64_REJECT_LOSS);
    if(err)goto done;
    r.output_committed=LIS_TRUE;
    if(r.final_action==LIS_FEA_AP_REUSE)s->age++;
    s->rebuild_next=s->max_iterations>0 && (!r.diagnostics_available ||
        r.solver.iterations>s->max_iterations);
done:
    if(err && entered)(void)fea_ap_invalidate(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(ax)lis_vector_destroy(ax);
    if(s){r.snapshot_reuses=s->age;r.rebuild_next=s->rebuild_next;}
    r.return_code=err;*report=r;
    return err;
#endif
}

LIS_INT lis_fea_ap_session_prepare_geometry(LIS_FEA_AP_SESSION s,
    const LIS_FEA_GEOMETRY_DESC *g,LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    LIS_INT err;
    if(!s || !s->a || s->inner->trial_active)return LIS_ERR_ILL_ARG;
    err=fea_ap_invalidate(s);if(err)return err;
    return auto_prepare_geometry(s->a,s->inner->solver,g,diagnostics);
}

LIS_INT lis_fea_ap_session_set_partition(LIS_FEA_AP_SESSION s,
    int64_t count,uint32_t width,const void *labels)
{
    LIS_INT err;
    if(!s || !s->a || s->inner->trial_active)return LIS_ERR_ILL_ARG;
    err=auto_set_partition(s->a,s->inner->solver,count,width,labels);
    if(err)return err;
    /* Even a repeated explicit partition notification is conservative. */
    return fea_ap_invalidate(s);
}

LIS_INT lis_fea_ap_session_clear_layout(LIS_FEA_AP_SESSION s)
{
    LIS_INT err;
    if(!s || s->inner->trial_active)return LIS_ERR_ILL_ARG;
    err=fea_ap_invalidate(s);if(err)return err;
    return auto_clear_layout(s->inner);
}

LIS_INT lis_fea_ap_session_begin_trial(LIS_FEA_AP_SESSION s)
{
    if(!s || !s->a)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_begin_trial(s->inner);
}

LIS_INT lis_fea_ap_session_commit_trial(LIS_FEA_AP_SESSION s)
{
    if(!s)return LIS_ERR_ILL_ARG;
    return lis_matrix_auto_session_commit_trial(s->inner);
}

LIS_INT lis_fea_ap_session_rollback_trial(LIS_FEA_AP_SESSION s)
{
    LIS_INT err;
    if(!s || !s->inner->trial_active)return LIS_ERR_ILL_ARG;
    /* Always retire numerical state, even if no solve happened in the
     * trial. Keep the trial active if retirement fails. */
    err=fea_ap_invalidate(s);
    if(!err)s->inner->trial_active=LIS_FALSE;
    return err;
}

void lis_fea_ap_session_destroy(LIS_FEA_AP_SESSION s)
{
    if(!s)return;
    lis_matrix_auto_session_destroy(s->inner);
    fea_ap_drop_snapshot(s);
    lis_sparse_real64_view_destroy(s->av);lis_sparse_real64_view_destroy(s->pv);
    lis_free(s);
}
