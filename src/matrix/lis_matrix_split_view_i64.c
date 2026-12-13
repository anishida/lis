/* Copyright (C) 2005 The Scalable Software Infrastructure Project.
 *
 * Fixed-width external-index import and shared topology support for
 * split-triangular views.
 */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stddef.h>
#include <string.h>

#include "lislib.h"
#include "lis_matrix_split_view.h"

struct LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY_STRUCT
{
    LIS_INT refs;
    LIS_INT n;
    LIS_INT nnz;
    LIS_INT *row_ptr;
    LIS_INT *row_col;
    LIS_INT *row_src;
};

struct LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW_STRUCT
{
    LIS_MATRIX A;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology;
    LIS_INT symmetric;
    const LIS_SCALAR *diag;
    const LIS_SCALAR *lower;
    const LIS_SCALAR *upper;
    LIS_INT real64;
    const double *diag64, *lower64, *upper64;
};

static LIS_INT
lis_matrix_split_view_i64_fits_lis_int(int64_t value)
{
    if(sizeof(LIS_INT)>=sizeof(int64_t))
        return LIS_TRUE;

    return value>=(int64_t)INT_MIN && value<=(int64_t)INT_MAX;
}

static void
lis_matrix_split_topology_free(
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology)
{
    if(topology==NULL)
        return;

    lis_free(topology->row_src);
    lis_free(topology->row_col);
    lis_free(topology->row_ptr);
    memset(topology,0,sizeof(*topology));
    lis_free(topology);
}

static LIS_INT
lis_matrix_split_topology_retain(
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology)
{
    if(topology==NULL || topology->refs<=0 ||
       (uintmax_t)topology->refs >= (sizeof(LIS_INT)==4 ?
          (uintmax_t)INT_MAX : (uintmax_t)LLONG_MAX))
        return LIS_ERR_ILL_ARG;

    topology->refs++;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_create_split_triangular_topology"
LIS_INT
lis_matrix_create_split_triangular_topology(
    LIS_INT n,
    LIS_INT nnz,
    const LIS_INT ptr[],
    const LIS_INT index[],
    LIS_INT origin,
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY *topology_out)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology=NULL;
    LIS_INT *next=NULL;
    LIS_INT i,j,k,p,start,end,entries;
    uintmax_t total;

    LIS_DEBUG_FUNC_IN;

    if(topology_out==NULL || n<=0 || nnz<0 || ptr==NULL ||
       (nnz>0 && index==NULL) || (origin!=0 && origin!=1))
        return LIS_ERR_ILL_ARG;

    *topology_out=NULL;

    total=(uintmax_t)n+2u*(uintmax_t)nnz;
    if(total>(sizeof(LIS_INT)==4 ? (uintmax_t)INT_MAX :
                                   (uintmax_t)LLONG_MAX))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "split-triangular topology exceeds LIS_INT range\n");
        return LIS_ERR_ILL_ARG;
    }
    entries=(LIS_INT)total;

    topology=(LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY)lis_malloc(
        sizeof(*topology),
        "lis_matrix_create_split_triangular_topology::topology");
    if(topology==NULL)
        return LIS_ERR_OUT_OF_MEMORY;
    memset(topology,0,sizeof(*topology));

    topology->n=n;
    topology->nnz=nnz;
    topology->row_ptr=(LIS_INT *)lis_malloc(
        ((size_t)n+1u)*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_topology::row_ptr");
    topology->row_col=entries>0 ? (LIS_INT *)lis_malloc(
        (size_t)entries*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_topology::row_col") : NULL;
    topology->row_src=entries>0 ? (LIS_INT *)lis_malloc(
        (size_t)entries*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_topology::row_src") : NULL;
    next=n>0 ? (LIS_INT *)lis_malloc(
        (size_t)n*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_topology::next") : NULL;

    if(topology->row_ptr==NULL ||
       (entries>0 && (topology->row_col==NULL || topology->row_src==NULL)) ||
       (n>0 && next==NULL))
    {
        lis_free(next);
        lis_matrix_split_topology_free(topology);
        return LIS_ERR_OUT_OF_MEMORY;
    }

    if(ptr[0]!=origin || ptr[n]-origin!=nnz)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "split-triangular pointer range is inconsistent with nnz\n");
        goto invalid;
    }

    topology->row_ptr[0]=0;
    for(j=0;j<n;j++)
    {
        start=ptr[j]-origin;
        end=ptr[j+1]-origin;
        if(start<0 || end<start || end>nnz)
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "split-triangular column pointer is invalid\n");
            goto invalid;
        }

        for(k=start;k<end;k++)
        {
            i=index[k]-origin;
            if(i<=j || i>=n ||
               (k>start && index[k]<=index[k-1]))
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "split-triangular indices must be sorted strict-lower columns\n");
                goto invalid;
            }
        }

        topology->row_ptr[j+1]=1+(end-start);
    }

    for(k=0;k<nnz;k++)
    {
        i=index[k]-origin;
        if(i<0 || i>=n)
            goto invalid;
        topology->row_ptr[i+1]++;
    }

    for(j=0;j<n;j++)
    {
        topology->row_ptr[j+1]+=topology->row_ptr[j];
        next[j]=topology->row_ptr[j];
    }

    for(j=0;j<n;j++)
    {
        start=ptr[j]-origin;
        end=ptr[j+1]-origin;
        for(k=start;k<end;k++)
        {
            i=index[k]-origin;
            p=next[i]++;
            topology->row_col[p]=j;
            topology->row_src[p]=k+1;
        }
    }

    for(j=0;j<n;j++)
    {
        p=next[j]++;
        topology->row_col[p]=j;
        topology->row_src[p]=-(j+1);

        start=ptr[j]-origin;
        end=ptr[j+1]-origin;
        for(k=start;k<end;k++)
        {
            i=index[k]-origin;
            p=next[j]++;
            topology->row_col[p]=i;
            topology->row_src[p]=nnz+k+1;
        }
    }

    for(j=0;j<n;j++)
    {
        if(next[j]!=topology->row_ptr[j+1])
            goto invalid;
    }

    lis_free(next);
    topology->refs=1;
    *topology_out=topology;
    return LIS_SUCCESS;

invalid:
    lis_free(next);
    lis_matrix_split_topology_free(topology);
    return LIS_ERR_ILL_ARG;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_create_split_triangular_topology_i64"
LIS_INT
lis_matrix_create_split_triangular_topology_i64(
    int64_t n,
    int64_t nnz,
    const int64_t ptr[],
    const int64_t index[],
    int64_t origin,
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY *topology)
{
    LIS_INT *ptr_lis=NULL;
    LIS_INT *index_lis=NULL;
    LIS_INT n_lis,nnz_lis,origin_lis;
    LIS_INT err;
    int64_t i;

    if(topology==NULL)
        return LIS_ERR_ILL_ARG;

    *topology=NULL;

    if(n<=0 || nnz<0 || ptr==NULL ||
       (nnz>0 && index==NULL) || (origin!=0 && origin!=1))
        return LIS_ERR_ILL_ARG;

    if(!lis_matrix_split_view_i64_fits_lis_int(n) ||
       !lis_matrix_split_view_i64_fits_lis_int(nnz) ||
       !lis_matrix_split_view_i64_fits_lis_int(origin))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "split-triangular 64-bit dimensions exceed LIS_INT range\n");
        return LIS_ERR_ILL_ARG;
    }

    if((uint64_t)n+UINT64_C(1)>(uint64_t)(SIZE_MAX/sizeof(LIS_INT)) ||
       (uint64_t)nnz>(uint64_t)(SIZE_MAX/sizeof(LIS_INT)))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "split-triangular 64-bit index arrays exceed address range\n");
        return LIS_ERR_ILL_ARG;
    }

    n_lis=(LIS_INT)n;
    nnz_lis=(LIS_INT)nnz;
    origin_lis=(LIS_INT)origin;

    ptr_lis=(LIS_INT *)lis_malloc(
        ((size_t)n_lis+1u)*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_topology_i64::ptr");
    index_lis=nnz_lis>0 ? (LIS_INT *)lis_malloc(
        (size_t)nnz_lis*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_topology_i64::index") : NULL;

    if(ptr_lis==NULL || (nnz_lis>0 && index_lis==NULL))
    {
        lis_free(index_lis);
        lis_free(ptr_lis);
        return LIS_ERR_OUT_OF_MEMORY;
    }

    for(i=0;i<=n;i++)
    {
        if(!lis_matrix_split_view_i64_fits_lis_int(ptr[i]))
        {
            err=LIS_ERR_ILL_ARG;
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "split-triangular 64-bit pointer exceeds LIS_INT range\n");
            goto cleanup;
        }
        ptr_lis[i]=(LIS_INT)ptr[i];
    }

    for(i=0;i<nnz;i++)
    {
        if(!lis_matrix_split_view_i64_fits_lis_int(index[i]))
        {
            err=LIS_ERR_ILL_ARG;
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "split-triangular 64-bit index exceeds LIS_INT range\n");
            goto cleanup;
        }
        index_lis[i]=(LIS_INT)index[i];
    }

    err=lis_matrix_create_split_triangular_topology(
        n_lis,nnz_lis,ptr_lis,index_lis,origin_lis,topology);

cleanup:
    lis_free(index_lis);
    lis_free(ptr_lis);
    return err;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_create_split_triangular_topology_i32"
LIS_INT lis_matrix_create_split_triangular_topology_i32(
    int32_t n,int32_t nnz,const int32_t ptr[],const int32_t index[],
    int32_t origin,LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY *topology)
{
    LIS_INT *p=NULL,*j=NULL,err;
    uintmax_t entries;
    size_t i;
    int64_t last;
    if(!topology)return LIS_ERR_ILL_ARG;
    *topology=NULL;
    if(n<=0 || nnz<0 || !ptr || (nnz>0 && !index) ||
       (origin!=0 && origin!=1))
        return LIS_ERR_ILL_ARG;
    last=(int64_t)nnz+origin;
    entries=(uintmax_t)n+2*(uintmax_t)nnz;
    if(last>INT32_MAX ||
       entries>(sizeof(LIS_INT)==4?(uintmax_t)INT_MAX:(uintmax_t)LLONG_MAX) ||
       entries>SIZE_MAX/sizeof(LIS_INT) ||
       (uintmax_t)n+1>SIZE_MAX/sizeof(LIS_INT) ||
       (uintmax_t)n+1>SIZE_MAX/sizeof(int32_t) ||
       (uintmax_t)nnz>SIZE_MAX/sizeof(int32_t))
        return LIS_ERR_ILL_ARG;
    if(ptr[0]!=origin || ptr[n]!=last)return LIS_ERR_ILL_ARG;
    for(i=0;i<=(size_t)n;i++)
        if(ptr[i]<origin || ptr[i]>last || (i && ptr[i]<ptr[i-1]))
            return LIS_ERR_ILL_ARG;
    for(i=0;i<(size_t)nnz;i++)
        if(index[i]<origin || (int64_t)index[i]-origin>=n)
            return LIS_ERR_ILL_ARG;
    p=lis_malloc(((size_t)n+1)*sizeof(*p),"split i32 topology ptr");
    if(!p)return LIS_OUT_OF_MEMORY;
    if(nnz>0)
    {
        j=lis_malloc((size_t)nnz*sizeof(*j),"split i32 topology index");
        if(!j){lis_free(p);return LIS_OUT_OF_MEMORY;}
    }
    for(i=0;i<=(size_t)n;i++)p[i]=(LIS_INT)ptr[i];
    for(i=0;i<(size_t)nnz;i++)j[i]=(LIS_INT)index[i];
    err=lis_matrix_create_split_triangular_topology(
        (LIS_INT)n,(LIS_INT)nnz,p,j,(LIS_INT)origin,topology);
    lis_free(j);
    lis_free(p);
    return err;
}

void
lis_matrix_split_triangular_topology_destroy(
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology)
{
    if(topology==NULL)
        return;

    if(topology->refs<=0)
        return;

    topology->refs--;
    if(topology->refs==0)
        lis_matrix_split_topology_free(topology);
}

/*
 * Accessors share the same encoded src mapping. The checked row callback
 * validates the index before using them; matvec consumes validated topology.
 */
static inline LIS_SCALAR
lis_matrix_split_shared_native_value(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view,
    LIS_INT src,
    LIS_INT transposed)
{
    LIS_SCALAR value;
    LIS_INT k;

    if(src<0)
        value=view->diag[-(src+1)];
    else if(src<=view->topology->nnz)
    {
        k=src-1;
        value=(transposed && !view->symmetric) ?
            view->upper[k] : view->lower[k];
    }
    else
    {
        k=src-view->topology->nnz-1;
        value=(transposed || view->symmetric) ?
            view->lower[k] : view->upper[k];
    }

    return transposed ? conj(value) : value;
}

static inline LIS_SCALAR
lis_matrix_split_shared_real64_value(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view,
    LIS_INT src,
    LIS_INT transposed)
{
    LIS_INT k;
    double value;

    if(src<0)
        value=view->diag64[-(src+1)];
    else if(src<=view->topology->nnz)
    {
        k=src-1;
        value=(transposed && !view->symmetric) ?
            view->upper64[k] : view->lower64[k];
    }
    else
    {
        k=src-view->topology->nnz-1;
        value=(transposed || view->symmetric) ?
            view->lower64[k] : view->upper64[k];
    }

    /* A real64 value has no imaginary component to conjugate. */
    return (LIS_SCALAR)value;
}

static LIS_INT
lis_matrix_split_shared_value(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view,
    LIS_INT src,
    LIS_SCALAR *value)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology;

    if(view==NULL || value==NULL || view->topology==NULL)
        return LIS_ERR_ILL_ARG;

    topology=view->topology;
    if(src<0)
    {
        /* -(src+1) is safe even for the minimum signed LIS_INT. */
        if(-(src+1)>=topology->n)
            return LIS_ERR_ILL_ARG;
    }
    else if(src==0 ||
            (uintmax_t)(src-1)>=2u*(uintmax_t)topology->nnz)
        return LIS_ERR_ILL_ARG;

    if(view->real64)
    {
        if(view->diag64==NULL ||
           (topology->nnz>0 && view->lower64==NULL) ||
           (!view->symmetric && topology->nnz>0 && view->upper64==NULL))
            return LIS_ERR_ILL_ARG;
        *value=lis_matrix_split_shared_real64_value(view,src,LIS_FALSE);
    }
    else
    {
        if(view->diag==NULL ||
           (topology->nnz>0 && view->lower==NULL) ||
           (!view->symmetric && topology->nnz>0 && view->upper==NULL))
            return LIS_ERR_ILL_ARG;
        *value=lis_matrix_split_shared_native_value(view,src,LIS_FALSE);
    }

    return LIS_SUCCESS;
}

/* Select native or real64 storage outside the hot row loops. */
static LIS_INT
lis_matrix_split_shared_matvec_impl(
    void *user_data,
    const LIS_SCALAR *x,
    LIS_SCALAR *y,
    LIS_INT transposed)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology;
    LIS_INT i,p;

    view=(LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW)user_data;
    if(view==NULL || x==NULL || y==NULL || view->topology==NULL ||
       (view->real64 ? view->diag64==NULL : view->diag==NULL) ||
       (view->topology->nnz>0 &&
        (view->real64 ? view->lower64==NULL : view->lower==NULL)))
        return LIS_ERR_ILL_ARG;

    topology=view->topology;

    if(view->real64)
    {
#ifdef _OPENMP
#pragma omp parallel for private(p) schedule(static)
#endif
        for(i=0;i<topology->n;i++)
        {
            LIS_SCALAR sum=(LIS_SCALAR)0.0;
            for(p=topology->row_ptr[i];p<topology->row_ptr[i+1];p++)
            {
                LIS_INT src=topology->row_src[p];
                sum+=lis_matrix_split_shared_real64_value(
                    view,src,transposed)*x[topology->row_col[p]];
            }
            y[i]=sum;
        }
    }
    else
    {
#ifdef _OPENMP
#pragma omp parallel for private(p) schedule(static)
#endif
        for(i=0;i<topology->n;i++)
        {
            LIS_SCALAR sum=(LIS_SCALAR)0.0;
            for(p=topology->row_ptr[i];p<topology->row_ptr[i+1];p++)
            {
                LIS_INT src=topology->row_src[p];
                sum+=lis_matrix_split_shared_native_value(
                    view,src,transposed)*x[topology->row_col[p]];
            }
            y[i]=sum;
        }
    }

    return LIS_SUCCESS;
}

static LIS_INT
lis_matrix_split_shared_matvec(
    void *user_data,
    const LIS_SCALAR *x,
    LIS_SCALAR *y)
{
    return lis_matrix_split_shared_matvec_impl(
        user_data,x,y,LIS_FALSE);
}

static LIS_INT
lis_matrix_split_shared_matvech(
    void *user_data,
    const LIS_SCALAR *x,
    LIS_SCALAR *y)
{
    return lis_matrix_split_shared_matvec_impl(
        user_data,x,y,LIS_TRUE);
}

static LIS_INT
lis_matrix_split_shared_get_row(
    void *user_data,
    LIS_INT local_row,
    LIS_INT *row_nnz,
    LIS_INT *cols,
    LIS_SCALAR *vals)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology;
    LIS_INT p0,p1,count,k,capacity,err;

    view=(LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW)user_data;
    if(view==NULL || view->topology==NULL || row_nnz==NULL)
        return LIS_ERR_ILL_ARG;

    topology=view->topology;
    if(local_row<0 || local_row>=topology->n)
        return LIS_ERR_ILL_ARG;

    p0=topology->row_ptr[local_row];
    p1=topology->row_ptr[local_row+1];
    if(p0<0 || p1<p0)
        return LIS_ERR_ILL_ARG;

    count=p1-p0;
    if(cols==NULL && vals==NULL)
    {
        *row_nnz=count;
        return LIS_SUCCESS;
    }

    if(cols==NULL || vals==NULL)
        return LIS_ERR_ILL_ARG;

    capacity=*row_nnz;
    if(capacity<count)
    {
        *row_nnz=count;
        return LIS_ERR_ILL_ARG;
    }

    for(k=0;k<count;k++)
    {
        LIS_INT pos=p0+k;
        cols[k]=topology->row_col[pos];
        err=lis_matrix_split_shared_value(
            view,topology->row_src[pos],&vals[k]);
        if(err)
            return err;
    }

    *row_nnz=count;
    return LIS_SUCCESS;
}

static LIS_INT
lis_matrix_split_shared_get_diagonal(
    void *user_data,
    LIS_SCALAR *diag)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view;
    LIS_INT i;

    view=(LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW)user_data;
    if(view==NULL || view->topology==NULL ||
       diag==NULL ||
       (view->real64 ? view->diag64==NULL : view->diag==NULL))
        return LIS_ERR_ILL_ARG;

    for(i=0;i<view->topology->n;i++)
        diag[i]=view->real64 ?
            (LIS_SCALAR)view->diag64[i] : view->diag[i];

    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_create_split_triangular_shared_view"
static LIS_INT
lis_matrix_create_split_triangular_shared_view_impl(
    LIS_Comm comm,
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology,
    const void *diag,
    const void *lower_values,
    const void *upper_values,
    LIS_INT real64,
    LIS_MATRIX *A,
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW *view_out)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view=NULL;
    LIS_MATRIX M=NULL;
    LIS_INT err;

    LIS_DEBUG_FUNC_IN;

    if(A==NULL || view_out==NULL || topology==NULL ||
       topology->refs<=0 || topology->n<=0 || topology->nnz<0 ||
       topology->row_ptr==NULL || diag==NULL ||
       (topology->nnz>0 && lower_values==NULL))
        return LIS_ERR_ILL_ARG;

    *A=NULL;
    *view_out=NULL;

    view=(LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW)lis_malloc(
        sizeof(*view),
        "lis_matrix_create_split_triangular_shared_view::view");
    if(view==NULL)
        return LIS_ERR_OUT_OF_MEMORY;
    memset(view,0,sizeof(*view));

    view->topology=topology;
    view->symmetric=upper_values==NULL;
    view->real64=real64;
    if(real64)
    {
        view->diag64=(const double *)diag;
        view->lower64=(const double *)lower_values;
        view->upper64=(const double *)upper_values;
    }
    else
    {
        view->diag=(const LIS_SCALAR *)diag;
        view->lower=(const LIS_SCALAR *)lower_values;
        view->upper=(const LIS_SCALAR *)upper_values;
    }

    err=lis_matrix_create(comm,&M);
    if(err) goto fail;
    err=lis_matrix_set_size(M,0,topology->n);
    if(err) goto fail;
    if(M->nprocs!=1 || M->n!=M->gn)
    {
        err=LIS_ERR_NOT_IMPLEMENTED;
        goto fail;
    }

    err=lis_matrix_set_user(
        M,view,lis_matrix_split_shared_matvec,
        lis_matrix_split_shared_matvech);
    if(err) goto fail;
    err=lis_matrix_set_user_row(M,lis_matrix_split_shared_get_row);
    if(err) goto fail;
    err=lis_matrix_set_user_row_thread_safe(M,LIS_TRUE);
    if(err) goto fail;
    err=lis_matrix_set_user_diagonal(
        M,lis_matrix_split_shared_get_diagonal);
    if(err) goto fail;

    err=lis_matrix_split_topology_retain(topology);
    if(err) goto fail;

    view->A=M;
    *A=M;
    *view_out=view;
    return LIS_SUCCESS;

fail:
    if(M) lis_matrix_destroy(M);
    memset(view,0,sizeof(*view));
    lis_free(view);
    return err;
}

LIS_INT
lis_matrix_create_split_triangular_shared_view(
    LIS_Comm comm,
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology,
    const LIS_SCALAR diag[],
    const LIS_SCALAR lower_values[],
    const LIS_SCALAR upper_values[],
    LIS_MATRIX *A,
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW *view_out)
{
    return lis_matrix_create_split_triangular_shared_view_impl(
        comm,topology,diag,lower_values,upper_values,LIS_FALSE,A,view_out);
}

LIS_INT
lis_matrix_create_split_triangular_shared_view_real64(
    LIS_Comm comm,
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology,
    const double diag[],
    const double lower_values[],
    const double upper_values[],
    LIS_MATRIX *A,
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW *view_out)
{
    return lis_matrix_create_split_triangular_shared_view_impl(
        comm,topology,diag,lower_values,upper_values,LIS_TRUE,A,view_out);
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_split_triangular_shared_view_set_values"
static LIS_INT
lis_matrix_split_triangular_shared_view_set_values_impl(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view,
    const void *diag,
    const void *lower_values,
    const void *upper_values,
    LIS_INT real64)
{
    if(view==NULL || view->A==NULL || view->topology==NULL ||
       view->real64!=real64 || diag==NULL ||
       (view->topology->nnz>0 && lower_values==NULL))
        return LIS_ERR_ILL_ARG;

    if((upper_values==NULL)!=(view->symmetric!=0))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "shared split-triangular symmetry mode cannot change in a value update\n");
        return LIS_ERR_ILL_ARG;
    }

    if(real64)
    {
        view->diag64=(const double *)diag;
        view->lower64=(const double *)lower_values;
        view->upper64=(const double *)upper_values;
    }
    else
    {
        view->diag=(const LIS_SCALAR *)diag;
        view->lower=(const LIS_SCALAR *)lower_values;
        view->upper=(const LIS_SCALAR *)upper_values;
    }

    return lis_matrix_mark_values_changed(view->A);
}

LIS_INT
lis_matrix_split_triangular_shared_view_set_values(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view,
    const LIS_SCALAR diag[],
    const LIS_SCALAR lower_values[],
    const LIS_SCALAR upper_values[])
{
    return lis_matrix_split_triangular_shared_view_set_values_impl(
        view,diag,lower_values,upper_values,LIS_FALSE);
}

LIS_INT
lis_matrix_split_triangular_shared_view_set_values_real64(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view,
    const double diag[],
    const double lower_values[],
    const double upper_values[])
{
    return lis_matrix_split_triangular_shared_view_set_values_impl(
        view,diag,lower_values,upper_values,LIS_TRUE);
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_split_triangular_shared_view_rebind_real64"
LIS_INT
lis_matrix_split_triangular_shared_view_rebind_real64(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view,
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology,
    const double diag[],const double lower_values[],
    const double upper_values[])
{
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY old;
    LIS_INT err;
    LIS_UNSIGNED_INT sg,vg;

    if(!view || !view->A || !view->real64 || !view->topology ||
       !topology || topology->refs<=0 ||
       topology->n!=view->topology->n || !diag ||
       (topology->nnz>0 && !lower_values))
        return LIS_ERR_ILL_ARG;
    err=lis_matrix_get_generation(view->A,&sg,&vg);
    if(err) return err;
    if(sg==(LIS_UNSIGNED_INT)-1 || vg==(LIS_UNSIGNED_INT)-1)
        return LIS_ERR_ILL_ARG;

    err=lis_matrix_split_topology_retain(topology);
    if(err) return err;
    err=lis_matrix_mark_structure_changed(view->A);
    if(err)
    {
        lis_matrix_split_triangular_topology_destroy(topology);
        return err;
    }
    old=view->topology;
    view->topology=topology;
    view->symmetric=upper_values==NULL;
    view->diag64=diag;
    view->lower64=lower_values;
    view->upper64=upper_values;
    lis_matrix_split_triangular_topology_destroy(old);
    return LIS_SUCCESS;
}

void
lis_matrix_split_triangular_shared_view_destroy(
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view)
{
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology;

    if(view==NULL)
        return;

    topology=view->topology;
    memset(view,0,sizeof(*view));
    lis_free(view);
    lis_matrix_split_triangular_topology_destroy(topology);
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_create_split_triangular_view_i64"
LIS_INT
lis_matrix_create_split_triangular_view_i64(
    LIS_Comm comm,
    int64_t n,
    int64_t nnz,
    const int64_t ptr[],
    const int64_t index[],
    const LIS_SCALAR diag[],
    const LIS_SCALAR lower_values[],
    const LIS_SCALAR upper_values[],
    int64_t origin,
    LIS_MATRIX *A,
    LIS_MATRIX_SPLIT_TRIANGULAR_VIEW *view)
{
    LIS_INT *ptr_lis=NULL;
    LIS_INT *index_lis=NULL;
    LIS_INT n_lis,nnz_lis,origin_lis;
    LIS_INT err;
    int64_t i;

    if(A==NULL || view==NULL)
        return LIS_ERR_ILL_ARG;

    *A=NULL;
    *view=NULL;

    if(n<=0 || nnz<0 || ptr==NULL || diag==NULL ||
       (nnz>0 && (index==NULL || lower_values==NULL)) ||
       (origin!=0 && origin!=1))
        return LIS_ERR_ILL_ARG;

    if(!lis_matrix_split_view_i64_fits_lis_int(n) ||
       !lis_matrix_split_view_i64_fits_lis_int(nnz) ||
       !lis_matrix_split_view_i64_fits_lis_int(origin))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "split-triangular 64-bit dimensions exceed LIS_INT range\n");
        return LIS_ERR_ILL_ARG;
    }

    if((uint64_t)n+UINT64_C(1)>(uint64_t)(SIZE_MAX/sizeof(LIS_INT)) ||
       (uint64_t)nnz>(uint64_t)(SIZE_MAX/sizeof(LIS_INT)))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,
            "split-triangular 64-bit index arrays exceed address range\n");
        return LIS_ERR_ILL_ARG;
    }

    n_lis=(LIS_INT)n;
    nnz_lis=(LIS_INT)nnz;
    origin_lis=(LIS_INT)origin;

    ptr_lis=(LIS_INT *)lis_malloc(
        ((size_t)n_lis+1u)*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_view_i64::ptr");
    index_lis=nnz_lis>0 ? (LIS_INT *)lis_malloc(
        (size_t)nnz_lis*sizeof(LIS_INT),
        "lis_matrix_create_split_triangular_view_i64::index") : NULL;

    if(ptr_lis==NULL || (nnz_lis>0 && index_lis==NULL))
    {
        lis_free(index_lis);
        lis_free(ptr_lis);
        return LIS_ERR_OUT_OF_MEMORY;
    }

    for(i=0;i<=n;i++)
    {
        if(!lis_matrix_split_view_i64_fits_lis_int(ptr[i]))
        {
            err=LIS_ERR_ILL_ARG;
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "split-triangular 64-bit pointer exceeds LIS_INT range\n");
            goto cleanup;
        }
        ptr_lis[i]=(LIS_INT)ptr[i];
    }

    for(i=0;i<nnz;i++)
    {
        if(!lis_matrix_split_view_i64_fits_lis_int(index[i]))
        {
            err=LIS_ERR_ILL_ARG;
            LIS_SETERR(LIS_ERR_ILL_ARG,
                "split-triangular 64-bit index exceeds LIS_INT range\n");
            goto cleanup;
        }
        index_lis[i]=(LIS_INT)index[i];
    }

    err=lis_matrix_create_split_triangular_view(
        comm,n_lis,nnz_lis,ptr_lis,index_lis,
        diag,lower_values,upper_values,origin_lis,A,view);

cleanup:
    lis_free(index_lis);
    lis_free(ptr_lis);
    return err;
}

/* Direct split-topology -> owned CSR path. Reuse row_src rather than
 * routing each row through the generic USER materialization machinery. */
#ifndef USE_MPI
static int split_csr_overlap(const void *a,size_t na,const void *b,size_t nb)
{
    uintptr_t x=(uintptr_t)a,y=(uintptr_t)b;
    if(!a || !b || !na || !nb)return 0;
    return x<=y ? y-x<na : x-y<nb;
}
static LIS_INT split_csr_check_values(
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t,
    const double *diag,const double *lower,const double *upper)
{
    LIS_INT i;
    if(!t || t->refs<=0 || t->n<=0 || !diag ||
       (t->nnz>0 && !lower))return LIS_ERR_ILL_ARG;
    for(i=0;i<t->n;i++)if(!isfinite(diag[i]))return LIS_ERR_ILL_ARG;
    for(i=0;i<t->nnz;i++)
        if(!isfinite(lower[i]) || (upper && !isfinite(upper[i])))
            return LIS_ERR_ILL_ARG;
    return LIS_SUCCESS;
}

static void split_csr_fill_values(
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t,
    const double *diag,const double *lower,const double *upper,
    LIS_SCALAR *value)
{
    LIS_INT p,entries=t->row_ptr[t->n];
    const double *u=upper?upper:lower;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(entries>=65536)
#endif
    for(p=0;p<entries;p++)
    {
        LIS_INT src=t->row_src[p];
        value[p]=(LIS_SCALAR)(src<0?diag[-(src+1)]:
            src<=t->nnz?lower[src-1]:u[src-t->nnz-1]);
    }
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_matrix_create_split_triangular_csr_real64"
LIS_INT lis_matrix_create_split_triangular_csr_real64(
    LIS_Comm comm,LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t,
    const double diag[],const double lower[],const double upper[],
    LIS_MATRIX *A)
{
    if(!A)return LIS_ERR_ILL_ARG;
    *A=NULL;
#ifdef USE_MPI
    (void)comm;(void)t;(void)diag;(void)lower;(void)upper;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_MATRIX m=NULL;
    LIS_INT *ptr=NULL,*index=NULL,entries,err;
    LIS_SCALAR *value=NULL;
    err=split_csr_check_values(t,diag,lower,upper);
    if(err)return err;
    entries=t->row_ptr[t->n];
    if((uintmax_t)t->n+1>SIZE_MAX/sizeof(*ptr) ||
       (uintmax_t)entries>SIZE_MAX/sizeof(*index) ||
       (uintmax_t)entries>SIZE_MAX/sizeof(*value))return LIS_OUT_OF_MEMORY;
    err=lis_matrix_create(comm,&m);if(err)goto done;
    err=lis_matrix_set_size(m,0,t->n);if(err)goto done;
    ptr=lis_malloc(((size_t)t->n+1)*sizeof(*ptr),"split CSR pointers");
    if(!ptr){err=LIS_OUT_OF_MEMORY;goto done;}
    index=lis_malloc((size_t)entries*sizeof(*index),"split CSR indices");
    if(!index){err=LIS_OUT_OF_MEMORY;goto done;}
    value=lis_malloc((size_t)entries*sizeof(*value),"split CSR values");
    if(!value){err=LIS_OUT_OF_MEMORY;goto done;}
    memcpy(ptr,t->row_ptr,((size_t)t->n+1)*sizeof(*ptr));
    memcpy(index,t->row_col,(size_t)entries*sizeof(*index));
    split_csr_fill_values(t,diag,lower,upper,value);
    err=lis_matrix_set_csr(entries,ptr,index,value,m);if(err)goto done;
    ptr=NULL;index=NULL;value=NULL;
    err=lis_matrix_assemble(m);if(err)goto done;
    m->is_sorted=LIS_TRUE;
    *A=m;m=NULL;
done:
    if(m)lis_matrix_destroy(m);
    lis_free(ptr);lis_free(index);lis_free(value);
    return err;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_split_triangular_csr_set_values_real64"
LIS_INT lis_matrix_split_triangular_csr_set_values_real64(
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t,
    const double diag[],const double lower[],const double upper[],
    LIS_MATRIX A)
{
#ifdef USE_MPI
    (void)t;(void)diag;(void)lower;(void)upper;(void)A;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_INT entries,err;
    /* Validate shape without reading input arrays before alias checks. */
    if(!t || t->refs<=0 || t->n<=0 || !diag ||
       (t->nnz>0 && !lower))return LIS_ERR_ILL_ARG;
    entries=t->row_ptr[t->n];
    if((uintmax_t)t->n>SIZE_MAX/sizeof(double) ||
       (uintmax_t)t->nnz>SIZE_MAX/sizeof(double))
        return LIS_ERR_ILL_ARG;
    if(!A || !lis_matrix_is_assembled(A) || A->matrix_type!=LIS_MATRIX_CSR ||
       A->n!=t->n || A->gn!=t->n || A->nnz!=entries ||
       A->csr_external || !A->is_destroy || A->is_splited || A->is_scaled ||
       A->WD || A->use_wd || A->L || A->U || A->D || A->is_fallocated ||
       A->value_generation==(LIS_UNSIGNED_INT)-1 ||
       !A->ptr || !A->index || !A->value)
        return LIS_ERR_ILL_ARG;
    if(memcmp(A->ptr,t->row_ptr,((size_t)t->n+1)*sizeof(*A->ptr)) ||
       memcmp(A->index,t->row_col,(size_t)entries*sizeof(*A->index)))
        return LIS_ERR_ILL_ARG;
    /* Reject partial overlap before any mutation or parallel fill. */
    {
        const double *src[3]={diag,lower,upper};
        size_t sizes[3]={(size_t)t->n*sizeof(double),
                         (size_t)t->nnz*sizeof(double),(size_t)t->nnz*sizeof(double)};
        int k;
        for(k=0;k<3;k++)
            if(split_csr_overlap(src[k],sizes[k],A->value,(size_t)entries*sizeof(*A->value)) ||
               split_csr_overlap(src[k],sizes[k],A->ptr,((size_t)t->n+1)*sizeof(*A->ptr)) ||
               split_csr_overlap(src[k],sizes[k],A->index,(size_t)entries*sizeof(*A->index)))
                return LIS_ERR_ILL_ARG;
    }
    err=split_csr_check_values(t,diag,lower,upper);if(err)return err;
    err=lis_matrix_mark_values_changed(A);if(err)return err;
    split_csr_fill_values(t,diag,lower,upper,A->value);
    return LIS_SUCCESS;
#endif
}
