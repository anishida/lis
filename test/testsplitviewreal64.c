#include "lis.h"
#include "lis_matrix.h"
#include "lis_matrix_split_view.h"
#include "lis_matrix_materialize.h"
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _COMPLEX
#include <complex.h>
#endif

static int near(LIS_SCALAR x,double y)
{
#ifdef _COMPLEX
    return cabs(x-(LIS_SCALAR)y)<1.0e-11;
#else
    return fabs((double)x-y)<1.0e-11;
#endif
}

static int check_vector(LIS_VECTOR x,const double want[3])
{
    return near(x->value[0],want[0]) &&
           near(x->value[1],want[1]) &&
           near(x->value[2],want[2]);
}

#ifndef USE_MPI
/* Direct CSR uses the existing topology map without a USER row callback.
 * Check allocation identity, value generations and failure atomicity. */
static int check_direct_csr(void)
{
    const int64_t ptr[4]={1,3,4,4},idx[3]={2,3,3};
    const int64_t dptr[4]={1,1,1,1};
    const double d[3]={4,5,6},l[3]={1,2,3},u[3]={7,8,9};
    const double d2[3]={10,5,6},bad[3]={10,5,NAN};
    const double expected[3]={42,38,26},trans[3]={12,26,44};
    const double sym[3]={18,20,26},diagonal[3]={4,10,18};
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t=NULL,dt=NULL;
    LIS_MATRIX A=NULL,D=NULL,invalid=NULL;
    LIS_VECTOR x=NULL,y=NULL;
    LIS_INT *p=NULL,*j=NULL,oldcol;
    LIS_SCALAR *v=NULL,saved[9];
    LIS_UNSIGNED_INT s0,v0,s1,v1;
    int fail=1;
#define DIRECT_CHECK(e) do{if(!(e)){fprintf(stderr,"direct split CSR line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    DIRECT_CHECK(!lis_matrix_create_split_triangular_topology_i64(3,3,ptr,idx,1,&t));
    DIRECT_CHECK(!lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD,t,d,l,u,&A));
    DIRECT_CHECK(A && A->matrix_type==LIS_MATRIX_CSR && A->nnz==9 && A->is_sorted);
    p=A->ptr;j=A->index;v=A->value;
    DIRECT_CHECK(!lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&y));
    x->value[0]=1;x->value[1]=2;x->value[2]=3;
    DIRECT_CHECK(!lis_matvec(A,x,y) && check_vector(y,expected));
    DIRECT_CHECK(!lis_matvech(A,x,y) && check_vector(y,trans));
    DIRECT_CHECK(!lis_matrix_get_generation(A,&s0,&v0));
    DIRECT_CHECK(!lis_matrix_split_triangular_csr_set_values_real64(t,d2,l,NULL,A));
    DIRECT_CHECK(A->ptr==p && A->index==j && A->value==v);
    DIRECT_CHECK(!lis_matrix_get_generation(A,&s1,&v1) && s1==s0 && v1==v0+1);
    DIRECT_CHECK(!lis_matvec(A,x,y) && check_vector(y,sym));
    memcpy(saved,v,sizeof(saved));
    DIRECT_CHECK(lis_matrix_split_triangular_csr_set_values_real64(t,bad,l,u,A)==LIS_ERR_ILL_ARG);
    DIRECT_CHECK(!memcmp(saved,v,sizeof(saved)));
    oldcol=j[0];j[0]=1;
    DIRECT_CHECK(lis_matrix_split_triangular_csr_set_values_real64(t,d,l,u,A)==LIS_ERR_ILL_ARG);
    j[0]=oldcol;
    DIRECT_CHECK(!memcmp(saved,v,sizeof(saved)));
    DIRECT_CHECK(!lis_matrix_get_generation(A,&s0,&v0) && s0==s1 && v0==v1);
    A->value_generation=(LIS_UNSIGNED_INT)-1;
    DIRECT_CHECK(lis_matrix_split_triangular_csr_set_values_real64(t,d,l,u,A)==LIS_ERR_ILL_ARG);
    DIRECT_CHECK(A->value_generation==(LIS_UNSIGNED_INT)-1 && !memcmp(saved,v,sizeof(saved)));
    A->value_generation=v1;
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(sizeof(LIS_SCALAR)==sizeof(double))
    {
        DIRECT_CHECK(lis_matrix_split_triangular_csr_set_values_real64(t,(const double *)(v+1),l,u,A)==LIS_ERR_ILL_ARG);
        DIRECT_CHECK(A->value_generation==v1 && !memcmp(saved,v,sizeof(saved)));
    }
#endif
    DIRECT_CHECK(lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD,t,bad,l,u,&invalid)==LIS_ERR_ILL_ARG && !invalid);
    DIRECT_CHECK(!lis_matrix_create_split_triangular_topology_i64(3,0,dptr,NULL,1,&dt));
    DIRECT_CHECK(!lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD,dt,d,NULL,NULL,&D));
    DIRECT_CHECK(!lis_matvec(D,x,y) && check_vector(y,diagonal));
    DIRECT_CHECK(lis_matrix_split_triangular_csr_set_values_real64(dt,d,NULL,NULL,A)==LIS_ERR_ILL_ARG);
    DIRECT_CHECK(!lis_matrix_split_triangular_csr_set_values_real64(t,d,l,u,A));
    lis_matrix_split_triangular_topology_destroy(t);t=NULL;
    DIRECT_CHECK(!lis_matvec(A,x,y) && check_vector(y,expected));
    puts("DIRECT_SPLIT_CSR generation, pattern, finite values, ownership and matvec: PASS");
    fail=0;
done:
    if(invalid)lis_matrix_destroy(invalid);
    if(y)lis_vector_destroy(y);
    if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);
    if(D)lis_matrix_destroy(D);
    if(t)lis_matrix_split_triangular_topology_destroy(t);
    if(dt)lis_matrix_split_triangular_topology_destroy(dt);
    return fail;
#undef DIRECT_CHECK
}
/* 98,305 entries, above the production parallel fill threshold. */
static int check_direct_csr_large(void)
{
    const LIS_INT n=32769;
    int64_t *p=NULL,*j=NULL;
    double *d=NULL,*l=NULL,*u=NULL;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t=NULL;
    LIS_MATRIX A=NULL,B=NULL;
    LIS_INT i;
    int fail=1;
#ifdef _OPENMP
    int threads=omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    p=malloc(((size_t)n+1)*sizeof(*p));j=malloc((size_t)(n-1)*sizeof(*j));
    d=malloc((size_t)n*sizeof(*d));l=malloc((size_t)(n-1)*sizeof(*l));
    u=malloc((size_t)(n-1)*sizeof(*u));
    if(!p||!j||!d||!l||!u)goto done;
    for(i=0;i<n;i++){p[i]=i;d[i]=4+(i%7);}
    p[n]=n-1;
    for(i=0;i<n-1;i++){j[i]=i+1;l[i]=1+(i%3);u[i]=2+(i%5);}
    if(lis_matrix_create_split_triangular_topology_i64(n,n-1,p,j,0,&t) ||
       lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD,t,d,l,u,&A))goto done;
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    if(lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD,t,d,l,u,&B) ||
       A->nnz!=3*n-2 || B->nnz!=A->nnz ||
       memcmp(A->value,B->value,(size_t)A->nnz*sizeof(*A->value)))goto done;
    for(i=0;i<n;i++)d[i]+=10;
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    if(lis_matrix_split_triangular_csr_set_values_real64(t,d,l,NULL,A))goto done;
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    if(lis_matrix_split_triangular_csr_set_values_real64(t,d,l,NULL,B) ||
       memcmp(A->value,B->value,(size_t)A->nnz*sizeof(*A->value)))goto done;
    for(i=0;i<n;i++)
    {
        LIS_INT k;
        for(k=B->ptr[i];k<B->ptr[i+1];k++)
        {
            LIS_INT col=B->index[k];
            double want=col==i?d[i]:l[col<i?col:i];
            if(!near(B->value[k],want))goto done;
        }
    }
    puts("DIRECT_SPLIT_CSR_LARGE serial/parallel equivalence PASS");fail=0;
done:
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    if(A)lis_matrix_destroy(A);if(B)lis_matrix_destroy(B);
    if(t)lis_matrix_split_triangular_topology_destroy(t);
    free(p);free(j);free(d);free(l);free(u);
    return fail;
}
#endif

int main(int argc,char **argv)
{
    const int64_t ptr[4]={0,2,3,3};
    const int64_t idx[3]={1,2,2};
    double diag[3]={4,5,6};
    double lower[3]={1,2,3};
    double upper[3]={7,8,9};
    double diag2[3]={5,5,6};
    const LIS_SCALAR typed_diag[3]={
        (LIS_SCALAR)4,(LIS_SCALAR)5,(LIS_SCALAR)6};
    const LIS_SCALAR typed_lower[3]={
        (LIS_SCALAR)1,(LIS_SCALAR)2,(LIS_SCALAR)3};
    const LIS_SCALAR typed_upper[3]={
        (LIS_SCALAR)7,(LIS_SCALAR)8,(LIS_SCALAR)9};
    const double y_normal[3]={42,38,26};
    const double y_transpose[3]={12,26,44};
    const double y_symmetric[3]={12,20,26};
    const double y_changed[3]={48,38,26};
    const double y_restored[3]={43,38,26};
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY topology=NULL;
    LIS_MATRIX_SPLIT_TRIANGULAR_SHARED_VIEW view=NULL,native_view=NULL,sym_view=NULL;
    LIS_MATRIX A=NULL,native=NULL,sym=NULL,csr=NULL,old_csr=NULL;
    LIS_MATRIX_CSR_CACHE cache=NULL;
    LIS_VECTOR x=NULL,y=NULL;
    LIS_UNSIGNED_INT sg0=0,vg0=0,sg1=0,vg1=0;
    LIS_SCALAR diag_read[3],vals[3];
    LIS_INT cols[3],count,action,err;
    int failed=1;

    err=lis_initialize(&argc,&argv);
    if(err)return 1;

    err=lis_matrix_create_split_triangular_topology_i64(
        3,3,ptr,idx,0,&topology);
    if(err)goto done;

    err=lis_matrix_create_split_triangular_shared_view_real64(
        LIS_COMM_WORLD,topology,diag,lower,upper,&A,&view);
    if(err)goto done;
    err=lis_matrix_create_split_triangular_shared_view(
        LIS_COMM_WORLD,topology,typed_diag,typed_lower,typed_upper,
        &native,&native_view);
    if(err)goto done;
    err=lis_matrix_create_split_triangular_shared_view_real64(
        LIS_COMM_WORLD,topology,diag,lower,NULL,&sym,&sym_view);
    if(err)goto done;
    lis_matrix_split_triangular_topology_destroy(topology);
    topology=NULL;

    err=lis_vector_duplicate(A,&x);if(err)goto done;
    err=lis_vector_duplicate(A,&y);if(err)goto done;
    x->value[0]=(LIS_SCALAR)1;
    x->value[1]=(LIS_SCALAR)2;
    x->value[2]=(LIS_SCALAR)3;

    if(lis_matvec(A,x,y) || !check_vector(y,y_normal))
        goto done;
    if(lis_matvec(native,x,y) || !check_vector(y,y_normal))
        goto done;
    if(lis_matvech(A,x,y) || !check_vector(y,y_transpose))
        goto done;
    if(lis_matvech(native,x,y) || !check_vector(y,y_transpose))
        goto done;
    if(lis_matvec(sym,x,y) || !check_vector(y,y_symmetric))
        goto done;
    if(lis_matvech(sym,x,y) || !check_vector(y,y_symmetric))
        goto done;

    count=3;
    err=lis_matrix_get_user_row(A,0,&count,cols,vals);
    if(err || count!=3 ||
       cols[0]!=0 || cols[1]!=1 || cols[2]!=2 ||
       !near(vals[0],4) || !near(vals[1],7) || !near(vals[2],8))
        goto done;
    err=lis_matrix_get_user_row(A,1,&count,NULL,NULL);
    if(err || count!=3)goto done;
    err=A->user_get_diagonal(A->user_data,diag_read);
    if(err || !near(diag_read[0],4) || !near(diag_read[1],5) ||
       !near(diag_read[2],6))
        goto done;

#ifndef USE_MPI
    err=lis_matrix_materialize_csr_cached(A,&cache,&csr,&action);
    if(err || action!=LIS_MATRIX_MATERIALIZE_REBUILD)goto done;
    old_csr=csr;
    err=lis_matrix_materialize_csr_cached(A,&cache,&csr,&action);
    if(err || action!=LIS_MATRIX_MATERIALIZE_REUSE || old_csr!=csr)
        goto done;

#endif
    err=lis_matrix_get_generation(A,&sg0,&vg0);
    if(err)goto done;
    diag[0]=10;
    if(lis_matrix_split_triangular_shared_view_set_values_real64(
           view,diag,lower,upper))goto done;
    err=lis_matrix_get_generation(A,&sg1,&vg1);
    if(err || sg1!=sg0 || vg1<=vg0)goto done;
    if(lis_matvec(A,x,y) || !check_vector(y,y_changed))goto done;
#ifndef USE_MPI
    err=lis_matrix_materialize_csr_cached(A,&cache,&csr,&action);
    if(err || action!=LIS_MATRIX_MATERIALIZE_VALUES || csr!=old_csr)
        goto done;
    if(lis_matvec(csr,x,y) || !check_vector(y,y_changed))goto done;
#endif

    /* Rebind to a different external array without allocating scalar copies. */
    {
        if(lis_matrix_split_triangular_shared_view_set_values_real64(
               view,diag2,lower,upper))goto done;
        if(lis_matvec(A,x,y) || !check_vector(y,y_restored))goto done;
        if(lis_matrix_split_triangular_shared_view_set_values_real64(
               view,diag2,lower,NULL)==LIS_SUCCESS)goto done;
        if(lis_matrix_split_triangular_shared_view_set_values(
               view,typed_diag,typed_lower,typed_upper)==LIS_SUCCESS)
            goto done;
        if(lis_matvec(A,x,y) || !check_vector(y,y_restored))goto done;
    }

    /* Structural rebind preserves A identity and invalidates cached CSR.
     * Other views sharing the old topology remain valid. */
    {
        const int64_t p[4]={1,1,1,1};
        const int64_t psmall[3]={0,0,0};
        const double want[3]={5,10,18};
        LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY replacement=NULL,small=NULL;
        int ok=0;
        if(!lis_matrix_create_split_triangular_topology_i64(3,0,p,NULL,1,&replacement) &&
           !lis_matrix_create_split_triangular_topology_i64(2,0,psmall,NULL,0,&small) &&
           !lis_matrix_get_generation(A,&sg0,&vg0) &&
           lis_matrix_split_triangular_shared_view_rebind_real64(view,small,diag2,NULL,NULL)==LIS_ERR_ILL_ARG &&
           !lis_matrix_get_generation(A,&sg1,&vg1) && sg0==sg1 && vg0==vg1 &&
           !lis_matvec(A,x,y) && check_vector(y,y_restored) &&
           !lis_matrix_split_triangular_shared_view_rebind_real64(view,replacement,diag2,NULL,NULL) &&
           !lis_matrix_get_generation(A,&sg1,&vg1) && sg1==sg0+1 && vg1==vg0+1)
            ok=1;
        lis_matrix_split_triangular_topology_destroy(replacement);
        lis_matrix_split_triangular_topology_destroy(small);
        if(!ok || lis_matvec(A,x,y) || !check_vector(y,want))goto done;
        {
            const double sym_after[3]={18,20,26};
            if(lis_matvec(sym,x,y) || !check_vector(y,sym_after))goto done;
        }
#ifndef USE_MPI
        err=lis_matrix_materialize_csr_cached(A,&cache,&csr,&action);
        if(err || action!=LIS_MATRIX_MATERIALIZE_REBUILD ||
           lis_matvec(csr,x,y) || !check_vector(y,want))goto done;
#endif
    }

    /* The native setter must also reject mismatched scalar storage. */
    if(lis_matrix_split_triangular_shared_view_set_values_real64(
           native_view,diag,lower,upper)==LIS_SUCCESS)goto done;

#ifdef _COMPLEX
    /* Native complex values must be conjugated by matvech, not by matvec. */
    {
        LIS_SCALAR complex_diag[3]={
            (LIS_SCALAR)4+(LIS_SCALAR)I,(LIS_SCALAR)5,(LIS_SCALAR)6};
        if(lis_matrix_split_triangular_shared_view_set_values(
               native_view,complex_diag,typed_lower,typed_upper))goto done;
        if(lis_matvec(native,x,y) ||
           cabs(y->value[0]-((LIS_SCALAR)42+(LIS_SCALAR)I))>1.0e-11)
            goto done;
        if(lis_matvech(native,x,y) ||
           cabs(y->value[0]-((LIS_SCALAR)12-(LIS_SCALAR)I))>1.0e-11)
            goto done;
        if(lis_matrix_split_triangular_shared_view_set_values(
               native_view,typed_diag,typed_lower,typed_upper))goto done;
    }
#endif

#ifndef USE_MPI
    if(check_direct_csr() || check_direct_csr_large())goto done;
#endif
    failed=0;
done:
    if(failed)fprintf(stderr,"real64 shared view regression failed (err=%d)\n",(int)err);
    if(cache)lis_matrix_csr_cache_destroy(cache);
    if(y)lis_vector_destroy(y);
    if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);
    if(native)lis_matrix_destroy(native);
    if(sym)lis_matrix_destroy(sym);
    if(view)lis_matrix_split_triangular_shared_view_destroy(view);
    if(native_view)lis_matrix_split_triangular_shared_view_destroy(native_view);
    if(sym_view)lis_matrix_split_triangular_shared_view_destroy(sym_view);
    if(topology)lis_matrix_split_triangular_topology_destroy(topology);
    lis_finalize();
    printf("LIS_SPLIT_VIEW_REAL64 %s\n",failed?"FAILED":"PASSED");
    return failed;
}
