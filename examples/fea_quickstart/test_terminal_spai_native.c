/* Public stalled-hierarchy fixture: compare per-solver SPAI off/on. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG) || defined(LIS_ENABLE_OPENCL)
#error "Requires non-MPI, real FP64 int32, non-OpenCL LIS"
#endif
#define CHECK(x) do { if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);goto cleanup;} } while(0)
static int run(int n,int part,int requested,int expected,LIS_INT *iterations)
{
    int i,k=0,rc=1,active=0;
    unsigned long attempts=0,accepted=0;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,v=NULL,alias=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT *p=NULL,*j=NULL,*labels=NULL,it=0,status=-1;
    LIS_SCALAR *a=NULL;
    long double rr=0,bb=0;
    labels=malloc((size_t)n*sizeof *labels);
    CHECK(labels);
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    CHECK(!lis_matrix_set_size(A,0,n));
    CHECK(!lis_matrix_malloc_csr(n,3*n-2,&p,&j,&a));
    for(i=0;i<n;i++){
        p[i]=k;labels[i]=i/part;
        if(i){j[k]=i-1;a[k++]=-1;}
        j[k]=i;a[k++]=2.005;
        if(i+1<n){j[k]=i+1;a[k++]=-1;}
    }
    p[n]=k;
    CHECK(!lis_matrix_set_csr(k,p,j,a,A));
    p=NULL;j=NULL;a=NULL;
    CHECK(!lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b));CHECK(!lis_vector_duplicate(A,&x));
    CHECK(!lis_vector_duplicate(A,&v));CHECK(!lis_vector_duplicate(A,&alias));
    for(i=0;i<n;i++){b->value[i]=1+.125*(i%7);v->value[i]=1;}
    CHECK(!lis_solver_create(&s));
    CHECK(!lis_solver_set_option("-i fgmres -p ca-mfamg -scale none -print none -tol 1e-10 -maxiter 300 -restart 40 -mfamg_fine_agg_factor 2 -mfamg_vcycle_smooth_steps 2 -mfamg_block_size 1",s));
    CHECK(!lis_solver_set_option(requested?"-mfamg_terminal_spai 1":"-mfamg_terminal_spai 0",s));
    CHECK(!lis_solver_set_amg_coarse_basis(s,1,&v));
    CHECK(!lis_solver_set_mfamg_contact_partition(s,n,labels));
    CHECK(!lis_solver_set_matrix(A,s));CHECK(!lis_precon_create(s,&pc));
    s->precon=pc;
    CHECK(!lis_psolve(s,b,x));
    CHECK(!lis_mfamg_terminal_spai_info_for_test(pc,&active,&attempts,&accepted));
    CHECK(active==expected);
    CHECK(expected?(attempts>0&&accepted>0):(attempts==0&&accepted==0));
    CHECK(!lis_vector_copy(b,alias));CHECK(!lis_psolve(s,alias,alias));
    CHECK(!memcmp(x->value,alias->value,(size_t)n*sizeof(double)));
    /* Changing the per-solver policy on an attached hierarchy is rejected
     * before output publication. It does not silently use the old factor. */
    CHECK(!lis_solver_set_option(requested?"-mfamg_terminal_spai 0":"-mfamg_terminal_spai 1",s));
    CHECK(lis_psolve(s,b,x)==LIS_ERR_ILL_ARG);
    CHECK(!memcmp(x->value,alias->value,(size_t)n*sizeof(double)));
    CHECK(!lis_solver_set_option(requested?"-mfamg_terminal_spai 1":"-mfamg_terminal_spai 0",s));
    if(requested){
        CHECK(!lis_solver_set_option("-i cg",s));
        CHECK(lis_psolve(s,b,x)==LIS_ERR_ILL_ARG);
        CHECK(!memcmp(x->value,alias->value,(size_t)n*sizeof(double)));
        CHECK(!lis_solver_set_option("-i fgmres",s));
    }
    s->precon=NULL;CHECK(!lis_precon_destroy(pc));pc=NULL;
    if(requested){
        /* Unsupported solver is rejected at setup, not only in apply. */
        CHECK(!lis_solver_set_option("-i cg",s));
        CHECK(lis_precon_create(s,&pc)!=LIS_SUCCESS && pc==NULL);
        CHECK(!lis_solver_set_option("-i fgmres",s));
    }
    CHECK(!lis_vector_set_all(0,x));
    CHECK(!lis_precon_create(s,&pc));
    s->precon=pc;
    CHECK(!lis_solve_kernel(A,b,x,s,pc));
    CHECK(!lis_mfamg_terminal_spai_info_for_test(pc,&active,&attempts,&accepted));
    CHECK(active==expected);
    CHECK(expected?(attempts>0&&accepted>0):(attempts==0&&accepted==0));
    CHECK(!lis_solver_get_status(s,&status));CHECK(!lis_solver_get_iter(s,&it));
    for(i=0;i<n;i++){
        long double e=b->value[i];
        for(k=A->ptr[i];k<A->ptr[i+1];k++)e-=(long double)A->value[k]*x->value[A->index[k]];
        rr+=e*e;bb+=(long double)b->value[i]*b->value[i];
    }
    printf("TERMINAL_SPAI n=%d partition=%d requested=%d active=%d attempts=%lu accepted=%lu status=%d iterations=%d physical_residual=%.17Lg\n",
           n,part,requested,active,attempts,accepted,(int)status,(int)it,sqrtl(rr/bb));
    CHECK(status==LIS_SUCCESS&&isfinite(rr)&&bb>0&&sqrtl(rr/bb)<1e-8L);
    *iterations=it;rc=0;
cleanup:
    if(pc){if(s)s->precon=NULL;lis_precon_destroy(pc);}
    if(s)lis_solver_destroy(s);
    if(alias)lis_vector_destroy(alias);
    if(v)lis_vector_destroy(v);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(p)lis_free(p);
    if(j)lis_free(j);
    if(a)lis_free(a);
    free(labels);return rc;
}
int main(int argc,char **argv)
{
    LIS_INT off=0,on=0;
    LIS_SOLVER invalid=NULL;
    int rc=1;
    if(lis_initialize(&argc,&argv))return 1;
    CHECK(!lis_solver_create(&invalid));
    CHECK(invalid->mfamg_terminal_spai==0);
    CHECK(lis_solver_set_option("-mfamg_terminal_spai 2",invalid)==LIS_ERR_ILL_ARG);
    CHECK(invalid->mfamg_terminal_spai==0);
    CHECK(!run(1152,8,0,0,&off));
    CHECK(!run(1152,8,1,1,&on));
    CHECK(invalid->mfamg_terminal_spai==0);
    printf("TERMINAL_SPAI_COMPARE off=%d on=%d\n",(int)off,(int)on);
    /* This fixed manufactured fixture demonstrated 29 -> 20 in prior CI.
     * Enforce its direction of improvement, not an exact count or timing. */
    CHECK(on<off);
    /* Broaden hierarchy coverage. A 256-row chain with eight-row contact
     * partitions can coarsen to the ordinary <=64-row dense terminal.
     * Requesting SPAI must not activate it there. The larger chain stalls
     * above the dense limit and exercises a different sparse terminal size.
     * These cases certify correctness, not a required iteration speedup. */
    CHECK(!run(256,8,0,0,&off));
    CHECK(!run(256,8,1,0,&on));
    printf("TERMINAL_SPAI_HIERARCHY n=256 off=%d on=%d\n",(int)off,(int)on);
    CHECK(!run(1536,8,0,0,&off));
    CHECK(!run(1536,8,1,1,&on));
    printf("TERMINAL_SPAI_HIERARCHY n=1536 off=%d on=%d\n",(int)off,(int)on);
    rc=0;
cleanup:
    if(invalid)lis_solver_destroy(invalid);
    lis_finalize();return rc;
}
