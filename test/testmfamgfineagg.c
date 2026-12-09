/* Regression: opt-in first-level multivector aggregation.
 * Compare the default and larger fine-level targets with 2 and 3 modes.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <math.h>
#ifdef _COMPLEX
#include <complex.h>
#endif
#include <stdio.h>
#include "lislib.h"
#include "lis_solver_options.h"

#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#include "../src/matvec/lis_opencl_mfamg_view.h"
extern int lis_opencl_mfamg_export(LIS_SOLVER,lis_opencl_mfamg_view *);
#define CHECK_OPENCL_GROUPED_REJECTION(check) do { \
    lis_opencl_mfamg_view view; \
    check(!lis_opencl_mfamg_export(solver,&view)); \
} while(0)
#else
#define CHECK_OPENCL_GROUPED_REJECTION(check) do { } while(0)
#endif

#define TEST_N 240
#define TEST_LEVEL_CAP 32

extern LIS_INT lis_precon_mfamg_get_hierarchy_info(
    LIS_PRECON precon, LIS_INT max_levels, LIS_INT *nlevels,
    LIS_INT *coarse_n, LIS_INT *level_n, LIS_INT *owns_A);

extern LIS_INT lis_precon_mfamg_get_contact_partition_info(
    LIS_PRECON precon,LIS_INT *checked_levels,LIS_INT *violations);

static int check_profile(void)
{
    LIS_SOLVER solver=NULL;
    LIS_INT err,changed=0;
    int failed=1;
    const char *two=
        "-i gmres -p mfamg -scale none -print none -mfamg_fine_agg_factor 2";
    const char *three=
        "-i gmres -p mfamg -scale none -print none -mfamg_fine_agg_factor 3";

    err=lis_solver_create(&solver);
    if(err) goto done;
    if(solver->mfamg_fine_agg_factor!=0) goto done;
    err=lis_solver_set_option_replace(two,solver);
    if(err || solver->mfamg_fine_agg_factor!=2) goto done;
    err=lis_solver_set_option_replace_if_changed(two,solver,&changed);
    if(err || changed!=LIS_FALSE) goto done;
    err=lis_solver_set_option_replace_if_changed(three,solver,&changed);
    if(err || changed!=LIS_TRUE ||
       solver->mfamg_fine_agg_factor!=3) goto done;
    err=lis_solver_set_option_replace_if_changed(two,solver,&changed);
    if(err || changed!=LIS_TRUE ||
       solver->mfamg_fine_agg_factor!=2) goto done;
    if(lis_solver_set_option("-mfamg_fine_agg_factor 5",solver)==LIS_SUCCESS ||
       solver->mfamg_fine_agg_factor!=2) goto done;
    /* Alias, standalone mode and profile transitions are all transactional. */
    if(lis_solver_set_option_replace(
           "-i gmres -p ca-mfamg -scale none",solver)!=LIS_SUCCESS ||
       solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG ||
       solver->mfamg_contact_aware!=1) goto done;
    if(lis_solver_set_option_replace_if_changed(
           "-i gmres -p ca-mfamg -scale none",solver,&changed)!=LIS_SUCCESS ||
       changed!=LIS_FALSE) goto done;
    if(lis_solver_set_option_replace_if_changed(
           "-i gmres -p mfamg -scale none",solver,&changed)!=LIS_SUCCESS ||
       changed!=LIS_TRUE || solver->mfamg_contact_aware!=0) goto done;
    if(lis_solver_set_option("-mfamg_contact_aware 2",solver)==LIS_SUCCESS ||
       solver->mfamg_contact_aware!=0) goto done;
    failed=0;
done:
    if(failed) fprintf(stderr,"MFAMG FINE AGG: option-profile regression failed\n");
    if(solver) lis_solver_destroy(solver);
    return failed;
}

static int run_case(LIS_MATRIX A, LIS_VECTOR basis[3],
                    int mode_count, int factor, LIS_INT *fine_coarse)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON precon=NULL;
    LIS_VECTOR b=NULL,x=NULL,ax=NULL;
    LIS_INT level_n[TEST_LEVEL_CAP],owned[TEST_LEVEL_CAP];
    LIS_INT nlevels=0,coarse_n=0,err=0,i;
    LIS_REAL b2=0.0,r2=0.0,bi,ri,defect;
    char option[180];
    int failed=1;

    err=lis_solver_create(&solver);
    if(err) goto done;
    if(solver->mfamg_fine_agg_factor!=0) goto done;
    if(factor==0)
        snprintf(option,sizeof(option),
                 "-i gmres -p mfamg -scale none -print none");
    else
        snprintf(option,sizeof(option),
                 "-i gmres -p mfamg -scale none -print none -mfamg_fine_agg_factor %d",
                 factor);
    err=lis_solver_set_option(option,solver);
    if(err || solver->mfamg_fine_agg_factor!=factor) goto done;
    err=lis_solver_set_near_nullspace(solver,mode_count,basis);
    if(err) goto done;
    err=lis_solver_set_matrix(A,solver);
    if(err) goto done;
    err=lis_precon_create(solver,&precon);
    if(err) goto done;
    err=lis_precon_mfamg_get_hierarchy_info(
        precon,TEST_LEVEL_CAP,&nlevels,&coarse_n,level_n,owned);
    if(err || nlevels<2 || level_n[0]!=TEST_N ||
       level_n[1]<=0 || level_n[1]>=TEST_N || coarse_n<=0)
    {
        fprintf(stderr,
                "MFAMG FINE AGG: hierarchy modes=%d factor=%d levels=%d fine_coarse=%d\n",
                mode_count,factor,(int)nlevels,(int)level_n[1]);
        goto done;
    }
    *fine_coarse=level_n[1];

    err=lis_vector_duplicate(A,&b);
    if(err) goto done;
    err=lis_vector_duplicate(A,&x);
    if(err) goto done;
    err=lis_vector_duplicate(A,&ax);
    if(err) goto done;
    for(i=0;i<TEST_N;i++)
        b->value[i]=1.0+((LIS_REAL)(i%7))/7.0;

    solver->precon=precon;
    err=lis_psolve(solver,b,x);
    if(err) goto done;
    err=lis_matvec(A,x,ax);
    if(err) goto done;
    for(i=0;i<TEST_N;i++)
    {
#ifdef _COMPLEX
        bi=(LIS_REAL)cabs(b->value[i]);
        ri=(LIS_REAL)cabs(b->value[i]-ax->value[i]);
#else
        bi=(LIS_REAL)fabs(b->value[i]);
        ri=(LIS_REAL)fabs(b->value[i]-ax->value[i]);
#endif
        b2+=bi*bi;
        r2+=ri*ri;
    }
    if(!isfinite((double)b2) || !isfinite((double)r2) ||
       b2<=0.0 || r2<0.0) goto done;
    defect=sqrt(r2/b2);
    if(!isfinite((double)defect) || defect>=0.99)
    {
        fprintf(stderr,
            "MFAMG FINE AGG: no physical defect reduction modes=%d factor=%d defect=%.9e\n",
            mode_count,factor,(double)defect);
        goto done;
    }
    printf("MFAMG FINE AGG modes=%d factor=%d level1=%d levels=%d defect=%.9e PASS\n",
           mode_count,factor,(int)level_n[1],(int)nlevels,(double)defect);
    failed=0;
done:
    if(err) fprintf(stderr,"MFAMG FINE AGG: LIS error=%d modes=%d factor=%d\n",
                    (int)err,mode_count,factor);
    if(solver) solver->precon=NULL;
    if(ax) lis_vector_destroy(ax);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(precon) lis_precon_destroy(precon);
    if(solver) lis_solver_destroy(solver);
    return failed;
}

/* Contact partitions describe algebraic DOF groups, not mesh vertices.
 * Coupling across classes remains in A and the Galerkin coarse operator.
 * The internal readback verifies that no coarse basis row merges classes.
 */
static int run_contact_case(LIS_MATRIX A, LIS_VECTOR modes[], LIS_INT mode_count)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON precon=NULL;
    LIS_VECTOR b=NULL,x=NULL,ax=NULL;
    LIS_INT label[TEST_N],levels[TEST_LEVEL_CAP]={0},owns[TEST_LEVEL_CAP];
    LIS_INT nlevels=0,coarse_n=0,checked=0,violations=0;
    LIS_INT i,err=0;
    LIS_REAL b2=0.0,r2=0.0,bi,ri,defect;
    int failed=1;
    const char *stage="init";

    for(i=0;i<TEST_N;i++)
        label[i]=(i<79) ? 0 : ((i<159) ? 1 : 2);
    err=lis_solver_create(&solver);
    if(err) goto done;
    stage="options";
    err=lis_solver_set_option(
        "-i gmres -p ca-mfamg -scale none -print none",solver);
    if(err || solver->mfamg_contact_aware!=1) goto done;
    stage="near-nullspace";
    err=lis_solver_set_near_nullspace(solver,mode_count,modes);
    if(err) goto done;
    /* Incomplete metadata must be rejected before any hierarchy setup. */
    err=lis_solver_set_matrix(A,solver);
    if(err) goto done;
    stage="missing-label validation";
    if(lis_precon_create(solver,&precon)==LIS_SUCCESS) goto done;
    precon=NULL;

    stage="set contact labels";
    err=lis_solver_set_mfamg_contact_partition(solver,TEST_N,label);
    if(err) goto done;
    if(solver->mfamg_contact_partition[0]!=0) goto done;
    label[0]=8; /* caller may release/mutate source after the setter */
    if(solver->mfamg_contact_partition[0]!=0) goto done;

    stage="set contact matrix";
    err=lis_solver_set_matrix(A,solver);
    if(err) goto done;
    stage="CA preconditioner setup";
    err=lis_precon_create(solver,&precon);
    if(err)
    {
        precon=NULL; /* lis_precon_create has already destroyed it. */
        goto done;
    }
    stage="hierarchy readback";
    err=lis_precon_mfamg_get_hierarchy_info(
        precon,TEST_LEVEL_CAP,&nlevels,&coarse_n,levels,owns);
    if(err || nlevels<3 || levels[0]!=TEST_N ||
       (mode_count==1 ? levels[1]!=121 :
        (levels[1]<=0 || levels[1]>=TEST_N)) || coarse_n<=0)
    {
        fprintf(stderr,
            "CA-MFAMG: invalid first coarse level (%d) or hierarchy (%d), modes=%d\n",
            (int)levels[1],(int)nlevels,(int)mode_count);
        goto done;
    }
    stage="contact boundary checks";
    err=lis_precon_mfamg_get_contact_partition_info(
        precon,&checked,&violations);
    if(err || checked!=nlevels-1 || violations!=0)
    {
        fprintf(stderr,
            "CA-MFAMG: contact transfer mismatch (levels=%d checked=%d violations=%d)\n",
            (int)nlevels,(int)checked,(int)violations);
        goto done;
    }

    err=lis_vector_duplicate(A,&b);
    if(err) goto done;
    err=lis_vector_duplicate(A,&x);
    if(err) goto done;
    err=lis_vector_duplicate(A,&ax);
    if(err) goto done;
    for(i=0;i<TEST_N;i++)
        b->value[i]=1.0+((LIS_REAL)(i%7))/7.0;
    solver->precon=precon;
    stage="V-cycle";
    err=lis_psolve(solver,b,x);
    if(err) goto done;
    err=lis_matvec(A,x,ax);
    if(err) goto done;
    for(i=0;i<TEST_N;i++)
    {
#ifdef _COMPLEX
        bi=(LIS_REAL)cabs(b->value[i]);
        ri=(LIS_REAL)cabs(b->value[i]-ax->value[i]);
#else
        bi=(LIS_REAL)fabs(b->value[i]);
        ri=(LIS_REAL)fabs(b->value[i]-ax->value[i]);
#endif
        b2+=bi*bi;
        r2+=ri*ri;
    }
    if(!isfinite((double)b2) || !isfinite((double)r2) ||
       b2<=0.0 || r2<0.0) goto done;
    defect=sqrt(r2/b2);
    if(!isfinite((double)defect) || defect>=0.99)
    {
        fprintf(stderr,"CA-MFAMG: physical defect=%.9e\n",(double)defect);
        goto done;
    }
    printf("CA-MFAMG partitions=3 modes=%d level1=%d levels=%d defect=%.9e PASS\n",
           (int)mode_count,(int)levels[1],(int)nlevels,(double)defect);
    failed=0;
done:
    if(err && failed) fprintf(stderr,
        "CA-MFAMG error at %s: LIS code=%d modes=%d\n",
        stage,(int)err,(int)mode_count);
    if(solver) solver->precon=NULL;
    if(ax) lis_vector_destroy(ax);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(precon) lis_precon_destroy(precon);
    if(solver) lis_solver_destroy(solver);
    return failed;
}

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
extern LIS_INT lis_precon_mfamg_get_grouped_info(LIS_PRECON pc,
    LIS_INT group_count,const LIS_INT group_id[],LIS_INT *levels,LIS_INT *violations);
extern LIS_INT lis_precon_mfamg_apply_group_smoother_for_test(
    LIS_MATRIX A,LIS_INT count,const LIS_INT *ids,LIS_VECTOR b,LIS_VECTOR x,LIS_INT initial_zero);
extern LIS_INT lis_precon_mfamg_get_level_smoother_info(LIS_PRECON pc,
    LIS_INT level,LIS_INT *type,LIS_INT *size,LIS_INT *count,LIS_INT *fallback);

/* Independent exact block-Jacobi check with noncontiguous widths 1,2,3.
 * Matrix is block diagonal, so D^-1 A is the identity. */
static int run_grouped_smoother_case(void)
{
    enum { N=6 };
    const LIS_INT ids[N]={2,1,2,0,1,2};
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL;
    LIS_INT i,j;
    int fail=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define SM_CHECK(e) do{if(!(e)){fprintf(stderr,"group smoother line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    SM_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    SM_CHECK(!lis_matrix_set_size(A,0,N));
    for(i=0;i<N;i++)
        for(j=0;j<N;j++)
            if(ids[i]==ids[j])
                SM_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0+i:0.4,A));
    SM_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    SM_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
             !lis_vector_duplicate(A,&truth));
    for(i=0;i<N;i++)truth->value[i]=1.0+0.25*i;
    SM_CHECK(!lis_matvec(A,truth,b) && !lis_vector_set_all(9.0,x));
    SM_CHECK(!lis_precon_mfamg_apply_group_smoother_for_test(A,3,ids,b,x,LIS_TRUE));
    for(i=0;i<N;i++)SM_CHECK(fabs(x->value[i]-(2.0/3.0)*truth->value[i])<1e-12);
    SM_CHECK(!lis_precon_mfamg_apply_group_smoother_for_test(A,3,ids,b,x,LIS_FALSE));
    for(i=0;i<N;i++)SM_CHECK(fabs(x->value[i]-(8.0/9.0)*truth->value[i])<1e-12);
    SM_CHECK(lis_precon_mfamg_apply_group_smoother_for_test(A,4,ids,b,x,LIS_TRUE)==LIS_ERR_ILL_ARG);
    /* Force a singular two-row block with nonzero diagonals. The fallback
     * must be scalar Jacobi, not a division by a zero LU pivot. */
    for(i=0;i<N;i++)if(ids[i]==1)
        for(j=A->ptr[i];j<A->ptr[i+1];j++)A->value[j]=1.0;
    SM_CHECK(!lis_matvec(A,truth,b));
    SM_CHECK(!lis_precon_mfamg_apply_group_smoother_for_test(A,3,ids,b,x,LIS_TRUE));
    for(i=0;i<N;i++)
        SM_CHECK(fabs(x->value[i]-(2.0/3.0)*(ids[i]==1?b->value[i]:truth->value[i]))<1e-12);
    printf("VECTOR_MFAMG_BLOCK widths=1,2,3 noncontiguous two_passes PASS\n");
    fail=0;
done:
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return fail;
#undef SM_CHECK
}

static int run_grouped_case(void)
{
    enum { NODES=128, N=2*NODES };
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR basis[2]={NULL,NULL},b=NULL,x=NULL,truth=NULL,r=NULL;
    LIS_INT groups[N],levels[TEST_LEVEL_CAP],owned[TEST_LEVEL_CAP];
    LIS_INT i,j,k,nlevels,coarse_n,checked,violations,status,type,width,count,fallback;
    LIS_REAL rn,bn;
    LIS_VECTOR too_many[17];
    LIS_SCALAR saved_diag;
    LIS_INT diag_index=-1,guard_status;
    int fail=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define GROUP_CHECK(e) do{if(!(e)){fprintf(stderr,"grouped MFAMG line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    GROUP_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    GROUP_CHECK(!lis_matrix_set_size(A,0,N));
    /* Component-major numbering: the two DOFs of each node are 128
     * rows apart. Coupled SPD vector chain, not disconnected scalars. */
    for(i=0;i<N;i++)
    {
        j=i%NODES;groups[i]=j;
        GROUP_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,i<NODES?4.0:3.5,A));
        GROUP_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,(i+NODES)%N,0.35,A));
        if(j>0)GROUP_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,A));
        if(j+1<NODES)GROUP_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1.0,A));
    }
    GROUP_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    for(k=0;k<2;k++)
    {
        GROUP_CHECK(!lis_vector_duplicate(A,&basis[k]));
        for(i=0;i<N;i++)basis[k]->value[i]=i/NODES==k?1.0:0.0;
    }
    GROUP_CHECK(!lis_solver_create(&solver));
    GROUP_CHECK(!lis_solver_set_option("-i fgmres -p mfamg -scale none -tol 1e-10 -maxiter 100 -restart 30",solver));
    GROUP_CHECK(!lis_solver_set_amg_coarse_basis(solver,2,basis));
    GROUP_CHECK(!lis_solver_set_matrix(A,solver));
    groups[0]=-1;
    GROUP_CHECK(lis_precon_create_mfamg_grouped(solver,NODES,groups,2,&pc)==LIS_ERR_ILL_ARG && !pc);
    groups[0]=0;
    GROUP_CHECK(lis_precon_create_mfamg_grouped(solver,NODES,groups,1,&pc)==LIS_ERR_ILL_ARG && !pc);
    GROUP_CHECK(!lis_solver_set_option("-mfamg_contact_aware 1",solver));
    GROUP_CHECK(!lis_solver_set_matrix(A,solver));
    GROUP_CHECK(lis_precon_create_mfamg_grouped(solver,NODES,groups,2,&pc)==LIS_ERR_NOT_IMPLEMENTED && !pc);
    GROUP_CHECK(!lis_solver_set_option("-mfamg_contact_aware 0",solver));
    /* A stored CA partition is independently forbidden, even with CA off. */
    GROUP_CHECK(!lis_solver_set_mfamg_contact_partition(solver,N,groups));
    GROUP_CHECK(!solver->mfamg_contact_aware && solver->mfamg_contact_partition_n==N);
    GROUP_CHECK(!lis_solver_set_matrix(A,solver));
    GROUP_CHECK(lis_precon_create_mfamg_grouped(solver,NODES,groups,2,&pc)==LIS_ERR_NOT_IMPLEMENTED && !pc);
    GROUP_CHECK(!lis_solver_set_mfamg_contact_partition(solver,0,NULL));
    GROUP_CHECK(!lis_solver_set_amg_coarse_basis(solver,1,basis));
    GROUP_CHECK(!lis_solver_set_matrix(A,solver));
    GROUP_CHECK(lis_precon_create_mfamg_grouped(solver,NODES,groups,2,&pc)==LIS_ERR_NOT_IMPLEMENTED && !pc);
    for(k=0;k<17;k++)too_many[k]=basis[k%2];
    GROUP_CHECK(!lis_solver_set_amg_coarse_basis(solver,17,too_many));
    GROUP_CHECK(!lis_solver_set_matrix(A,solver));
    GROUP_CHECK(lis_precon_create_mfamg_grouped(solver,NODES,groups,2,&pc)==LIS_ERR_NOT_IMPLEMENTED && !pc);
    GROUP_CHECK(!lis_solver_set_amg_coarse_basis(solver,2,basis));
    GROUP_CHECK(!lis_solver_set_matrix(A,solver));
    for(k=A->ptr[0];k<A->ptr[1];k++)if(A->index[k]==0)diag_index=k;
    GROUP_CHECK(diag_index>=0);
    saved_diag=A->value[diag_index];
    A->value[diag_index]=0;
    guard_status=lis_precon_create_mfamg_grouped(solver,NODES,groups,2,&pc);
    A->value[diag_index]=saved_diag;
    GROUP_CHECK(guard_status==LIS_ERR_ILL_ARG && !pc);
    puts("VECTOR_MFAMG_GUARDS stored CA partition, basis bounds and zero diagonal PASS");
    GROUP_CHECK(!lis_precon_create_mfamg_grouped(solver,NODES,groups,2,&pc));
    GROUP_CHECK(lis_precon_psd_update_mfamg(solver,pc)==LIS_ERR_NOT_IMPLEMENTED);
    GROUP_CHECK(!lis_precon_mfamg_get_hierarchy_info(pc,TEST_LEVEL_CAP,&nlevels,&coarse_n,levels,owned));
    GROUP_CHECK(nlevels>=4 && levels[0]==N && levels[1]==N/2);
    GROUP_CHECK(!lis_precon_mfamg_get_grouped_info(pc,NODES,groups,&checked,&violations));
    GROUP_CHECK(checked==nlevels-1 && violations==0);
    for(k=1;k<nlevels;k++)GROUP_CHECK(levels[k]<levels[k-1]);
    for(k=0;k<nlevels-1;k++)
    {
        GROUP_CHECK(!lis_precon_mfamg_get_level_smoother_info(pc,k,&type,&width,&count,&fallback));
        GROUP_CHECK(type==1 && width==2 && count==levels[k]/2 && fallback==0);
    }
    GROUP_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
                !lis_vector_duplicate(A,&truth) && !lis_vector_duplicate(A,&r));
    for(i=0;i<N;i++)truth->value[i]=1.0+0.2*sin(0.13*i);
    GROUP_CHECK(!lis_matvec(A,truth,b) && !lis_vector_set_all(0,x));
    solver->precon=pc;
    CHECK_OPENCL_GROUPED_REJECTION(GROUP_CHECK);
    GROUP_CHECK(!lis_solve_kernel(A,b,x,solver,pc));
    GROUP_CHECK(!lis_solver_get_status(solver,&status) && status==LIS_SUCCESS);
    GROUP_CHECK(!lis_matvec(A,x,r) && !lis_vector_axpy(-1,b,r) &&
                !lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn) && rn/bn<=1e-10);
    printf("VECTOR_MFAMG_GROUPED levels=%d first_coarse=%d checked=%d violations=%d residual=%.9e PASS\n",
           (int)nlevels,(int)levels[1],(int)checked,(int)violations,(double)(rn/bn));
    fail=0;
done:
    if(solver){solver->precon=NULL;lis_solver_destroy(solver);}
    if(pc)lis_precon_destroy(pc);
    if(r)lis_vector_destroy(r);
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    for(k=0;k<2;k++)if(basis[k])lis_vector_destroy(basis[k]);
    if(A)lis_matrix_destroy(A);
    return fail;
#undef GROUP_CHECK
}
/* Mixed-width hierarchy, target 8, isolated zero-rank group and
 * component-major numbering. A is strictly diagonally dominant SPD. */
static int run_mixed_grouped_case(void)
{
    enum { G=128, CAP=16*G };
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR basis[2]={NULL,NULL},b=NULL,x=NULL,r=NULL,truth=NULL;
    LIS_INT ids[CAP],rows[G][16],widths[G],n=0,i,j,k,h,nlevels,terminal,checked,violations;
    LIS_INT sizes[TEST_LEVEL_CAP],owned[TEST_LEVEL_CAP],type,width,count,fallback;
    LIS_REAL rn,bn;
    int fail=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define MIX_CHECK(e) do{if(!(e)){fprintf(stderr,"mixed grouped MFAMG line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    for(j=0;j<G;j++)widths[j]=(j%4==3)?16:1+j%4;
    for(k=0;k<16;k++)for(j=0;j<G;j++)if(k<widths[j])
    {rows[j][k]=n;ids[n++]=j;}
    MIX_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,n));
    for(i=0;i<n;i++)MIX_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,5.0,A));
    for(j=1;j<G;j++)
    {
        for(k=1;k<widths[j];k++)
        {
            i=rows[j][k-1];h=rows[j][k];
            MIX_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,h,-0.5,A));
            MIX_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,h,i,-0.5,A));
        }
        if(j+1<G)
        {
            i=rows[j][0];h=rows[j+1][0];
            MIX_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,h,-1.0,A));
            MIX_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,h,i,-1.0,A));
        }
    }
    MIX_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    for(k=0;k<2;k++)MIX_CHECK(!lis_vector_duplicate(A,&basis[k]));
    for(j=0;j<G;j++)for(k=0;k<widths[j];k++)
    {
        i=rows[j][k];
        basis[0]->value[i]=j?1.0:0.0;
        basis[1]->value[i]=j>=G/2?(k%2?1.0:-1.0):0.0;
    }
    MIX_CHECK(!lis_solver_create(&solver));
    MIX_CHECK(!lis_solver_set_option("-i fgmres -p mfamg -scale none -tol 1e-10 -maxiter 100 -restart 30",solver));
    MIX_CHECK(!lis_solver_set_amg_coarse_basis(solver,2,basis) && !lis_solver_set_matrix(A,solver));
    MIX_CHECK(!lis_precon_create_mfamg_grouped(solver,G,ids,8,&pc));
    MIX_CHECK(!lis_precon_mfamg_get_hierarchy_info(pc,TEST_LEVEL_CAP,&nlevels,&terminal,sizes,owned));
    MIX_CHECK(nlevels>=3 && sizes[0]==n);
    MIX_CHECK(!lis_precon_mfamg_get_grouped_info(pc,G,ids,&checked,&violations));
    MIX_CHECK(checked==nlevels-1 && violations==0);
    MIX_CHECK(!lis_precon_mfamg_get_level_smoother_info(pc,0,&type,&width,&count,&fallback));
    MIX_CHECK(type==1 && width==16 && count==G && fallback==0);
    for(k=1;k<nlevels;k++)MIX_CHECK(sizes[k]<sizes[k-1]);
    MIX_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
              !lis_vector_duplicate(A,&truth) && !lis_vector_duplicate(A,&r));
    for(i=0;i<n;i++)truth->value[i]=1.0+0.1*sin(0.13*i);
    MIX_CHECK(!lis_matvec(A,truth,b) && !lis_vector_set_all(0,x));
    solver->precon=pc;
    CHECK_OPENCL_GROUPED_REJECTION(MIX_CHECK);
    MIX_CHECK(!lis_solve_kernel(A,b,x,solver,pc));
    MIX_CHECK(!lis_matvec(A,x,r) && !lis_vector_axpy(-1,b,r) &&
              !lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn) && rn/bn<=1e-10);
    printf("VECTOR_MFAMG_MIXED target=8 widths=1,2,3,16 levels=%d residual=%.9e PASS\n",
           (int)nlevels,(double)(rn/bn));
    fail=0;
done:
    if(solver){solver->precon=NULL;lis_solver_destroy(solver);}
    if(pc)lis_precon_destroy(pc);
    if(r)lis_vector_destroy(r);if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);if(b)lis_vector_destroy(b);
    for(k=0;k<2;k++)if(basis[k])lis_vector_destroy(basis[k]);
    if(A)lis_matrix_destroy(A);
    return fail;
#undef MIX_CHECK
}
#else
static int run_mixed_grouped_case(void){return 0;}
static int run_grouped_case(void){return 0;}
static int run_grouped_smoother_case(void){return 0;}
#endif

static int run_test(void)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR basis[3]={NULL,NULL,NULL};
    LIS_INT i,err=0;
    int mode_count,failed=1;
    LIS_INT coarse_default,coarse_two,coarse_three;

    if(check_profile()!=0) return 1;
    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto done;
    err=lis_matrix_set_size(A,0,TEST_N);
    if(err) goto done;
    for(i=0;i<TEST_N;i++)
    {
        err=lis_matrix_set_value(LIS_INS_VALUE,i,i,4.0,A);
        if(err) goto done;
        if(i>0)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,A);
            if(err) goto done;
        }
        if(i+1<TEST_N)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1.0,A);
            if(err) goto done;
        }
    }
    err=lis_matrix_assemble(A);
    if(err) goto done;
    for(i=0;i<3;i++)
    {
        err=lis_vector_duplicate(A,&basis[i]);
        if(err) goto done;
    }
    /*
     * Each block of eight unknowns has a constant, locally rank-one
     * near-nullspace. Across blocks, the two- and three-mode families
     * are globally independent. This permits an actual default
     * hierarchy, making its dimension comparable to opt-in targets.
     */
    for(i=0;i<TEST_N;i++)
    {
        LIS_REAL coordinate=((LIS_REAL)(i/8))/30.0;
        basis[0]->value[i]=1.0;
        basis[1]->value[i]=coordinate;
        basis[2]->value[i]=coordinate*coordinate;
    }
    for(mode_count=2;mode_count<=3;mode_count++)
    {
        if(run_case(A,basis,mode_count,0,&coarse_default)!=0 ||
           run_case(A,basis,mode_count,2,&coarse_two)!=0 ||
           run_case(A,basis,mode_count,3,&coarse_three)!=0) goto done;
        if(!(coarse_three<=coarse_two &&
             coarse_two<coarse_default &&
             coarse_two<=TEST_N/2))
        {
            fprintf(stderr,
                    "MFAMG FINE AGG: no coarsening gain modes=%d default=%d factor2=%d factor3=%d\n",
                    mode_count,(int)coarse_default,
                    (int)coarse_two,(int)coarse_three);
            goto done;
        }
    }
    if(run_contact_case(A,basis,1)!=0 ||
       run_contact_case(A,basis,2)!=0) goto done;
    failed=0;
done:
    if(err) fprintf(stderr,"MFAMG FINE AGG setup LIS error=%d\n",(int)err);
    for(i=0;i<3;i++) if(basis[i]) lis_vector_destroy(basis[i]);
    if(A) lis_matrix_destroy(A);
    return failed;
}

int main(int argc,char **argv)
{
    int failed;
    if(lis_initialize(&argc,&argv)!=LIS_SUCCESS) return 1;
#ifdef USE_MPI
    {
        int nprocs=1;
        MPI_Comm_size(LIS_COMM_WORLD,&nprocs);
        if(nprocs!=1)
        {
            lis_finalize();
            return 0; /* One-rank numerical hierarchy comparison. */
        }
    }
#endif
    failed=run_test();
    failed|=run_grouped_case();
    failed|=run_grouped_smoother_case();
    failed|=run_mixed_grouped_case();
    lis_finalize();
    return failed;
}
