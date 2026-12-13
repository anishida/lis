#include "lis.h"
#include "lis_solver.h"
#include "lis_matrix_materialize.h"
#include "lis_solver_options.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#ifdef _COMPLEX
#include <complex.h>
#endif

typedef struct {
    LIS_REAL scale;
    LIS_INT dense;
    LIS_INT failed_row;
    LIS_SOLVER observed_solver;
    LIS_INT assert_reset_before_row;
    LIS_INT assert_retained_before_row;
    /* Induce failure only after a CSR row has actually been overwritten,
     * not in either of the two pre-refresh pattern-validation passes. */
    LIS_MATRIX watched_csr;
    LIS_SCALAR watched_before;
    LIS_INT fail_after_partial_refresh;
    LIS_INT partial_failure_observed;
} TEST_CONTEXT;

static LIS_INT
test_row(void *data,LIS_INT row,LIS_INT *nnz,LIS_INT *cols,LIS_SCALAR *vals)
{
    const double base[9]={4,-1,0.25,-1,4,-1,0.25,-1,3};
    TEST_CONTEXT *ctx=(TEST_CONTEXT *)data;
    LIS_INT col,n=0,capacity;

    if(ctx==NULL || nnz==NULL || row<0 || row>=3)
        return LIS_ERR_ILL_ARG;
    if(ctx->assert_reset_before_row)
    {
        if(ctx->observed_solver==NULL ||
           ctx->observed_solver->sequence_precon!=NULL)
        {
            fprintf(stderr,"row callback saw stale preconditioner before CSR refresh\n");
            return LIS_ERR_ILL_ARG;
        }
        ctx->assert_reset_before_row=LIS_FALSE;
    }
    if(ctx->assert_retained_before_row)
    {
        if(ctx->observed_solver==NULL ||
           ctx->observed_solver->sequence_precon==NULL)
        {
            fprintf(stderr,"A-only update discarded frozen P before matvec\n");
            return LIS_ERR_ILL_ARG;
        }
        ctx->assert_retained_before_row=LIS_FALSE;
    }
    if(ctx->failed_row==row)
        return LIS_ERR_ILL_ARG;
    if(ctx->fail_after_partial_refresh && row==1 &&
       ctx->watched_csr!=NULL &&
       memcmp(&ctx->watched_csr->value[0],&ctx->watched_before,
              sizeof(LIS_SCALAR))!=0)
    {
        ctx->partial_failure_observed=LIS_TRUE;
        return LIS_ERR_ILL_ARG;
    }
    if((cols==NULL)!=(vals==NULL))
        return LIS_ERR_ILL_ARG;

    capacity=*nnz;
    for(col=0;col<3;col++)
    {
        if(!ctx->dense &&
           ((row==0 && col==2) || (row==2 && col==0)))
            continue;
        if(base[row*3+col]==0.0)
            continue;
        if(cols!=NULL)
        {
            if(n>=capacity)
                return LIS_ERR_ILL_ARG;
            cols[n]=col;
            vals[n]=(LIS_SCALAR)(base[row*3+col]*ctx->scale);
        }
        n++;
    }
    *nnz=n;
    return LIS_SUCCESS;
}

static LIS_INT
test_matvec(void *data,const LIS_SCALAR *x,LIS_SCALAR *y)
{
    LIS_INT i,j,n,idx[3],err;
    LIS_SCALAR values[3];

    if(data==NULL || x==NULL || y==NULL)
        return LIS_ERR_ILL_ARG;
    for(i=0;i<3;i++)
    {
        n=3;
        err=test_row(data,i,&n,idx,values);
        if(err) return err;
        y[i]=0;
        for(j=0;j<n;j++)
            y[i]+=values[j]*x[idx[j]];
    }
    return LIS_SUCCESS;
}

static LIS_INT
test_make_user(TEST_CONTEXT *ctx,LIS_MATRIX *A)
{
    LIS_INT err;
    *A=NULL;
    err=lis_matrix_create(LIS_COMM_WORLD,A);
    if(err) return err;
    err=lis_matrix_set_size(*A,0,3);
    if(err) return err;
    err=lis_matrix_set_user(*A,ctx,test_matvec,test_matvec);
    if(err) return err;
    err=lis_matrix_set_user_row(*A,test_row);
    if(err) return err;
    return lis_matrix_set_user_row_thread_safe(*A,LIS_TRUE);
}

static int
test_solution(LIS_VECTOR x,const LIS_SCALAR expected[3])
{
    LIS_INT i;
    for(i=0;i<3;i++)
    {
#ifdef _COMPLEX
        if(cabs(x->value[i]-expected[i])>1.0e-7)
#else
        if(fabs((double)(x->value[i]-expected[i]))>1.0e-7)
#endif
            return 1;
    }
    return 0;
}

static int
test_solve(LIS_MATRIX_AUTO_SESSION session,LIS_SOLVER solver,
           LIS_MATRIX source,LIS_VECTOR b,LIS_VECTOR x,
           const LIS_SCALAR truth[3],LIS_INT expected_policy,
           LIS_INT expected_action,const char *label)
{
    LIS_INT err,status,i,policy=99,action=99;

    for(i=0;i<3;i++)
        x->value[i]=(LIS_SCALAR)0;
    err=lis_matrix_auto_session_solve(
        session,source,b,x,&policy,&action);
    if(err || policy!=expected_policy || action!=expected_action)
    {
        fprintf(stderr,"%s: error=%lld policy=%lld action=%lld\n",
            label,(long long)err,(long long)policy,(long long)action);
        return 1;
    }
    err=lis_solver_get_status(solver,&status);
    if(err || status!=LIS_SUCCESS || test_solution(x,truth))
    {
        fprintf(stderr,"%s: inaccurate solve/status=%lld error=%lld\n",
            label,(long long)status,(long long)err);
        return 1;
    }
    printf("AUTO_SESSION %s PASS\n",label);
    return 0;
}

/* Native paired CSR: final recovery must use the same physical-residual
 * acceptance rule as attempt zero, without overriding convergence hooks. */
static LIS_INT recovery_matrix(LIS_MATRIX *out,LIS_SCALAR d1,LIS_SCALAR d2)
{
    LIS_INT err;
    if((err=lis_matrix_create(LIS_COMM_WORLD,out)) ||
       (err=lis_matrix_set_size(*out,0,2)) ||
       (err=lis_matrix_set_value(LIS_INS_VALUE,0,0,d1,*out)) ||
       (err=lis_matrix_set_value(LIS_INS_VALUE,1,1,d2,*out)) ||
       (err=lis_matrix_set_type(*out,LIS_MATRIX_CSR)))return err;
    return lis_matrix_assemble(*out);
}

static LIS_INT reject_convergence(LIS_SOLVER solver,LIS_INT iter,
    LIS_REAL residual,LIS_REAL tolerance,LIS_INT kind,void *data)
{
    (void)solver;(void)iter;(void)residual;(void)tolerance;(void)kind;(void)data;
    return LIS_FALSE;
}

static int check_final_recovery_status(void)
{
    LIS_MATRIX A=NULL,P=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL;
    LIS_MATRIX_AUTO_SESSION session=NULL;
    LIS_SOLVER solver=NULL;
    LIS_SEQUENCE_DIAGNOSTICS diag;
    LIS_REAL nr,nb;
    LIS_INT status,expected;
    int failed=1,reject;
    char options[]="-i fgmres -p jacobi -restart 2 -maxiter 1 -tol 0.2 -scale none -print none";
    if(recovery_matrix(&A,1,2) || recovery_matrix(&P,1,1) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_vector_duplicate(A,&r) || lis_matrix_auto_session_create(&session) ||
       lis_matrix_auto_session_get_solver(session,&solver) ||
       lis_solver_set_option(options,solver) || lis_vector_set_all(1,b))goto done;
    /* Seed the persistent P with an exact solution. */
    x->value[0]=1;x->value[1]=0.5;
    if(lis_matrix_auto_session_solve_with_precon_matrix(session,A,P,b,x,NULL,NULL,NULL,NULL) ||
       lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
       !solver->sequence_precon)goto done;
    for(reject=0;reject<2;reject++)
    {
        expected=reject?LIS_MAXITER:LIS_SUCCESS;
        if(lis_solver_set_convergence(solver,reject?reject_convergence:NULL,NULL) ||
           lis_vector_set_all(0,x) ||
           lis_matrix_auto_session_solve_with_precon_matrix(session,A,P,b,x,NULL,NULL,NULL,NULL) ||
           lis_solver_get_status(solver,&status) ||
           lis_solver_get_sequence_diagnostics(solver,&diag) ||
           lis_matvec(A,x,r) || lis_vector_axpy(-1,b,r) ||
           lis_vector_nrm2(r,&nr) || lis_vector_nrm2(b,&nb))goto done;
        /* Each one-step FGMRES attempt reduces its starting residual
         * by sqrt(0.1); together they meet the physical RHS tolerance. */
        if(status!=expected || diag.final_retcode!=expected ||
           diag.first_retcode!=LIS_MAXITER || diag.attempts!=2 ||
           diag.precon_rebuilds!=1 || !(nb>0) ||
           !(fabs((double)(nr/nb)-0.1)<1e-10))
        {
            fprintf(stderr,"paired final recovery: reject=%d status=%d residual=%g\n",
                    reject,(int)status,(double)(nr/nb));
            goto done;
        }
    }
    failed=0;
done:
    if(session)lis_matrix_auto_session_destroy(session);
    if(r)lis_vector_destroy(r);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(P)lis_matrix_destroy(P);
    if(A)lis_matrix_destroy(A);
    printf("PAIRED_AUTO_FINAL_RECOVERY_STATUS %s\n",failed?"FAIL":"PASS");
    return failed;
}

/* Application arrays: aliasing, repeated solves, invalid data and resize. */
static int check_real64_arrays(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_MATRIX A=NULL,B=NULL;
    LIS_MATRIX_AUTO_SESSION session=NULL;
    LIS_SOLVER solver=NULL;
    double rhs[3]={2,6,12}, x[3]={-7,-7,-7}, bad[3]={2,NAN,12};
    double inplace[3]={4,9,16}, small[2]={6,8};
    double saved[3], saved_rhs[3];
    LIS_INT p=123,a=456,i,rc;
    LIS_AUTO_REAL64_REPORT report;
    size_t owned,limit;
    int failed=1;
    char opts[]="-i gmres -p jacobi -restart 5 -maxiter 30 -tol 1e-11 -scale none";
    char limited[]="-i gmres -p none -restart 2 -maxiter 1 -tol 1e-14 -scale none";
#define ARRAY_CHECK(e) do { if(!(e)) { fprintf(stderr,"real64 arrays line %d: %s\n",__LINE__,#e); goto done; } } while(0)
    if(sizeof(LIS_SCALAR)!=sizeof(double)) return 0;
    ARRAY_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    ARRAY_CHECK(!lis_matrix_set_size(A,0,3));
    for(i=0;i<3;i++)
        ARRAY_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)(i+2),A));
    ARRAY_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR));
    ARRAY_CHECK(!lis_matrix_assemble(A));
    ARRAY_CHECK(!recovery_matrix(&B,2,4));
    ARRAY_CHECK(!lis_matrix_auto_session_create(&session));
    ARRAY_CHECK(!lis_matrix_auto_session_get_solver(session,&solver));
    ARRAY_CHECK(!lis_solver_set_option_replace(opts,solver));

    ARRAY_CHECK(lis_matrix_auto_session_get_real64_report(session,&report,sizeof(report))==LIS_ERR_ILL_ARG);
    ARRAY_CHECK(!lis_matrix_auto_session_set_array_workspace_limit(session,1));
    ARRAY_CHECK(lis_matrix_auto_session_solve_real64(session,A,rhs,x,3,&p,&a)==LIS_OUT_OF_MEMORY);
    ARRAY_CHECK(x[0]==-7 && x[1]==-7 && x[2]==-7 && p==123 && a==456);
    ARRAY_CHECK(!lis_matrix_auto_session_get_real64_report(session,&report,sizeof(report)));
    ARRAY_CHECK(report.stage==LIS_AUTO_REAL64_STAGE_PREPARE &&
        report.return_code==LIS_OUT_OF_MEMORY && !report.solver_called && !report.output_committed);
    ARRAY_CHECK(!lis_matrix_auto_session_get_array_workspace(session,&owned,&limit) && owned==0 && limit==1);
    ARRAY_CHECK(!lis_matrix_auto_session_set_array_workspace_limit(session,0));
    ARRAY_CHECK(!lis_matrix_auto_session_begin_trial(session));
    ARRAY_CHECK(lis_matrix_auto_session_begin_trial(session)==LIS_ERR_ILL_ARG);
    memcpy(saved_rhs,rhs,sizeof(rhs));
    ARRAY_CHECK(!lis_matrix_auto_session_solve_real64(session,A,rhs,x,3,&p,&a));
    ARRAY_CHECK(!lis_matrix_auto_session_get_real64_report(session,&report,sizeof(report)));
    ARRAY_CHECK(report.version==LIS_AUTO_REAL64_REPORT_VERSION &&
        report.stage==LIS_AUTO_REAL64_STAGE_COMPLETE && report.output_committed &&
        report.diagnostics_available && report.solver.status==LIS_SUCCESS);
    ARRAY_CHECK(!lis_matrix_auto_session_get_array_workspace(session,&owned,&limit) && owned>1 && limit==0);
    ARRAY_CHECK(lis_matrix_auto_session_set_array_workspace_limit(session,1)==LIS_OUT_OF_MEMORY);
    ARRAY_CHECK(!lis_matrix_auto_session_commit_trial(session));
    ARRAY_CHECK(!lis_matrix_auto_session_begin_trial(session));
    ARRAY_CHECK(!lis_matrix_auto_session_rollback_trial(session));
    ARRAY_CHECK(lis_matrix_auto_session_rollback_trial(session)==LIS_ERR_ILL_ARG);
    ARRAY_CHECK(!memcmp(rhs,saved_rhs,sizeof(rhs)));
    ARRAY_CHECK(p==LIS_MATRIX_POLICY_DIRECT && a==LIS_MATRIX_POLICY_ACTION_DIRECT);
    for(i=0;i<3;i++) ARRAY_CHECK(fabs(x[i]-(double)(i+1))<1e-8);
    ARRAY_CHECK(!lis_matrix_auto_session_solve_real64(session,A,inplace,inplace,3,NULL,NULL));
    for(i=0;i<3;i++) ARRAY_CHECK(fabs(inplace[i]-(double)(i+2))<1e-8);

    memcpy(saved,x,sizeof(x));p=123;a=456;
    ARRAY_CHECK(lis_matrix_auto_session_solve_real64(session,A,bad,x,3,&p,&a)==LIS_ERR_ILL_ARG);
    ARRAY_CHECK(!memcmp(x,saved,sizeof(x)) && p==123 && a==456);
    ARRAY_CHECK(lis_matrix_auto_session_solve_real64(session,A,rhs,x,2,&p,&a)==LIS_ERR_ILL_ARG);
    ARRAY_CHECK(!memcmp(x,saved,sizeof(x)) && p==123 && a==456);

    ARRAY_CHECK(!lis_solver_set_option_replace(limited,solver));
    rc=lis_matrix_auto_session_solve_real64(session,A,rhs,x,3,&p,&a);
    ARRAY_CHECK(rc!=LIS_SUCCESS);
    ARRAY_CHECK(!lis_matrix_auto_session_get_real64_report(session,&report,sizeof(report)));
    ARRAY_CHECK(report.return_code==rc && report.solver_called && !report.output_committed);
    ARRAY_CHECK(!memcmp(x,saved,sizeof(x)) && p==123 && a==456);
    memcpy(saved,inplace,sizeof(inplace));
    rc=lis_matrix_auto_session_solve_real64(session,A,inplace,inplace,3,&p,&a);
    ARRAY_CHECK(rc!=LIS_SUCCESS && !memcmp(inplace,saved,sizeof(inplace)));

    ARRAY_CHECK(!lis_solver_set_option_replace(opts,solver));
    ARRAY_CHECK(!lis_matrix_auto_session_solve_real64(session,B,small,small,2,NULL,NULL));
    ARRAY_CHECK(fabs(small[0]-3)<1e-8 && fabs(small[1]-2)<1e-8);
    ARRAY_CHECK(!lis_matrix_auto_session_reset(session));
    ARRAY_CHECK(!lis_matrix_auto_session_solve_real64(session,A,rhs,x,3,NULL,NULL));
    for(i=0;i<3;i++) ARRAY_CHECK(fabs(x[i]-(double)(i+1))<1e-8);
    {
        double batch[8]={2,6,12,99,4,9,16,98};
        double result[10]={-1,-1,-1,90,91,-1,-1,-1,92,93};
        double failure[8]={2,6,12,99,4,NAN,16,98};
        double before[8];
        LIS_INT completed=88;
        ARRAY_CHECK(!lis_matrix_auto_session_solve_many_real64(
            session,A,batch,4,result,5,3,2,&completed));
        ARRAY_CHECK(completed==2 && result[3]==90 && result[4]==91 &&
            result[8]==92 && result[9]==93);
        for(i=0;i<3;i++)
            ARRAY_CHECK(fabs(result[i]-(double)(i+1))<1e-8 &&
                        fabs(result[5+i]-(double)(i+2))<1e-8);
        ARRAY_CHECK(!lis_matrix_auto_session_solve_many_real64(
            session,A,batch,4,batch,4,3,2,&completed));
        ARRAY_CHECK(completed==2 && batch[3]==99 && batch[7]==98);
        memcpy(before,failure,sizeof(before));
        ARRAY_CHECK(lis_matrix_auto_session_solve_many_real64(
            session,A,failure,4,failure,4,3,2,&completed)==LIS_ERR_ILL_ARG);
        ARRAY_CHECK(completed==1 && !memcmp(failure+4,before+4,4*sizeof(double)));
        for(i=0;i<3;i++) ARRAY_CHECK(fabs(failure[i]-(double)(i+1))<1e-8);
        completed=88;
        ARRAY_CHECK(lis_matrix_auto_session_solve_many_real64(
            session,A,batch,4,batch+1,4,3,2,&completed)==LIS_ERR_ILL_ARG &&
            completed==88);
        ARRAY_CHECK(lis_matrix_auto_session_solve_many_real64(
            session,A,batch,SIZE_MAX,result,5,3,2,&completed)==LIS_ERR_ILL_ARG &&
            completed==88);
    }
    failed=0;
done:
    lis_matrix_auto_session_destroy(session);
    if(B) lis_matrix_destroy(B);
    if(A) lis_matrix_destroy(A);
    printf("AUTO_SESSION_REAL64_ARRAYS %s\n",failed?"FAIL":"PASS");
    return failed;
#undef ARRAY_CHECK
#endif
}

static int check_affine2_arrays(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_MATRIX A=NULL,B=NULL;
    LIS_MATRIX_AFFINE2_SESSION session=NULL;
    LIS_SOLVER solver=NULL;
    double rhs[2]={3,12},next[2]={8,24};
    LIS_INT err;
    int failed=1;
    char options[]="-i gmres -p jacobi -scale none -tol 1e-11 -maxiter 30";
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(recovery_matrix(&A,2,4) || recovery_matrix(&B,1,2) ||
       lis_matrix_affine2_session_create(&session) ||
       lis_matrix_affine2_session_get_solver(session,&solver) ||
       lis_solver_set_option_replace(options,solver) ||
       lis_matrix_affine2_session_bind(session,1,A,1,B) ||
       lis_matrix_affine2_session_solve_real64(session,rhs,rhs,2,NULL,NULL) ||
       fabs(rhs[0]-1)>1e-8 || fabs(rhs[1]-2)>1e-8)goto done;
    if(lis_matrix_affine2_session_bind(session,1,A,2,B) ||
       lis_matrix_affine2_session_bind(session,1,A,2,B) ||
       lis_matrix_affine2_session_bind(session,NAN,A,2,B)!=LIS_ERR_ILL_ARG ||
       lis_matrix_affine2_session_solve_real64(session,next,next,2,NULL,NULL) ||
       fabs(next[0]-2)>1e-8 || fabs(next[1]-3)>1e-8)goto done;
    if(lis_matrix_affine2_session_reset(session))goto done;
    err=lis_matrix_affine2_session_solve_real64(session,rhs,rhs,2,NULL,NULL);
    if(err!=LIS_ERR_ILL_ARG)goto done;
    if(lis_matrix_affine2_session_bind(session,1,B,1,A))goto done;
    rhs[0]=6;rhs[1]=18;
    if(lis_matrix_affine2_session_solve_real64(session,rhs,rhs,2,NULL,NULL) ||
       fabs(rhs[0]-2)>1e-8 || fabs(rhs[1]-3)>1e-8)goto done;
    failed=0;
done:
    lis_matrix_affine2_session_destroy(session);
    if(A)lis_matrix_destroy(A);
    if(B)lis_matrix_destroy(B);
    printf("AFFINE2_ARRAY_SESSION %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

static int check_managed_split_arrays(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_SPLIT_AUTO_SESSION s=NULL;
    LIS_SOLVER solver=NULL;
    LIS_AUTO_REAL64_REPORT report;
    const int32_t p[3]={1,2,2},j[1]={2};
    const int64_t p3[4]={0,0,0,0},p2[3]={0,0,0};
    const double d[2]={4,5},d2[2]={5,6},v[1]={-1};
    const double d3[3]={2,3,4},bad_diag[2]={NAN,5};
    double b[2]={2,9},b2[2]={3,11},b3[3]={2,6,12},bdiag[2]={5,12};
    char opts[]="-i gmres -p jacobi -scale none -tol 1e-11 -maxiter 30";
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(lis_split_auto_session_create(&s) ||
       lis_split_auto_session_get_solver(s,&solver) ||
       lis_solver_set_option_replace(opts,solver) ||
       lis_split_auto_session_bind_i32(s,2,1,p,j,1,d,v,NULL) ||
       lis_split_auto_session_solve(s,b,b,2) ||
       fabs(b[0]-1)>1e-8 || fabs(b[1]-2)>1e-8)goto done;
    if(lis_split_auto_session_update(s,bad_diag,v,NULL)!=LIS_ERR_ILL_ARG)goto done;
    if(lis_split_auto_session_begin_trial(s) ||
       lis_split_auto_session_update(s,d2,v,NULL) ||
       lis_split_auto_session_solve(s,b2,b2,2) ||
       fabs(b2[0]-1)>1e-8 || fabs(b2[1]-2)>1e-8 ||
       lis_split_auto_session_get_report(s,&report,sizeof(report)) ||
       !report.output_committed ||
       lis_split_auto_session_rollback_trial(s))goto done;
    /* Same-size pattern change followed by a dimension change. */
    if(lis_split_auto_session_bind_i64(s,2,0,p2,NULL,0,d2,NULL,NULL) ||
       lis_split_auto_session_solve(s,bdiag,bdiag,2) ||
       fabs(bdiag[0]-1)>1e-8 || fabs(bdiag[1]-2)>1e-8)goto done;
    if(lis_split_auto_session_bind_i64(s,3,0,p3,NULL,0,d3,NULL,NULL) ||
       lis_split_auto_session_solve(s,b3,b3,3) ||
       fabs(b3[0]-1)>1e-8 || fabs(b3[1]-2)>1e-8 || fabs(b3[2]-3)>1e-8)goto done;
    if(lis_split_auto_session_reset(s) ||
       lis_split_auto_session_solve(s,b3,b3,3)!=LIS_ERR_ILL_ARG)goto done;
    failed=0;
done:
    lis_split_auto_session_destroy(s);
    printf("MANAGED_SPLIT_AUTO_SESSION %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

static int check_generic_sparse_view(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_SPARSE_REAL64_VIEW v=NULL;
    LIS_MATRIX A=NULL;
    LIS_VECTOR x=NULL,y=NULL;
    LIS_MATRIX_AUTO_SESSION session=NULL;
    LIS_SOLVER solver=NULL;
    LIS_SPARSE_REAL64_DESC d={0};
    const int32_t cp[4]={1,3,5,6},ci[5]={2,1,3,2,3};
    const int64_t rp[4]={0,1,3,5},ri[5]={0,0,1,1,2};
    const int32_t cr[5]={3,1,2,3,2},cc[5]={3,1,1,2,2};
    const int32_t dup[5]={3,1,1,2,1};
    const double cv[5]={2,4,3,5,6},rv[5]={4,2,5,3,6},co[5]={6,4,2,3,5};
    const double rv2[5]={8,4,10,6,12};
    const double bad[5]={4,2,NAN,3,6};
    double b[3]={4,12,24};
    LIS_INT i,err;
    LIS_UNSIGNED_INT before,after;
    char opts[]="-i gmres -p jacobi -scale none -tol 1e-11 -maxiter 30";
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    d.struct_size=sizeof(d);d.version=LIS_SPARSE_REAL64_DESC_VERSION;
    d.n=3;d.nnz=5;
    for(i=0;i<3;i++)
    {
        if(i==0){d.format=LIS_SPARSE_REAL64_CSR;d.index_bytes=8;d.origin=0;d.ptr=rp;d.index=ri;d.values=rv;}
        if(i==1){d.format=LIS_SPARSE_REAL64_CSC;d.index_bytes=4;d.origin=1;d.ptr=cp;d.index=ci;d.values=cv;}
        if(i==2){d.format=LIS_SPARSE_REAL64_COO;d.index_bytes=4;d.origin=1;d.ptr=cr;d.index=cc;d.values=co;}
        if(lis_sparse_real64_view_create(&d,&v,&A) ||
           lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&y))goto done;
        x->value[0]=1;x->value[1]=2;x->value[2]=3;
        if(lis_matvec(A,x,y) || fabs(y->value[0]-4)>1e-12 ||
           fabs(y->value[1]-12)>1e-12 || fabs(y->value[2]-24)>1e-12 ||
           lis_matvech(A,x,y) || fabs(y->value[0]-8)>1e-12 ||
           fabs(y->value[1]-19)>1e-12 || fabs(y->value[2]-18)>1e-12)goto done;
        lis_vector_destroy(x);x=NULL;lis_vector_destroy(y);y=NULL;
        if(i==0)
        {
            if(lis_matrix_auto_session_create(&session) ||
               lis_matrix_auto_session_get_solver(session,&solver) ||
               lis_solver_set_option_replace(opts,solver) ||
               lis_matrix_auto_session_solve_real64(session,A,b,b,3,NULL,NULL) ||
               fabs(b[0]-1)>1e-8 || fabs(b[1]-2)>1e-8 || fabs(b[2]-3)>1e-8 ||
               lis_matrix_get_generation(A,NULL,&before) ||
               lis_sparse_real64_view_update(v,bad,NULL,NULL)!=LIS_ERR_ILL_ARG ||
               lis_matrix_get_generation(A,NULL,&after) || after!=before ||
               lis_sparse_real64_view_update(v,rv2,NULL,NULL))goto done;
            b[0]=8;b[1]=24;b[2]=48;
            if(lis_matrix_auto_session_solve_real64(session,A,b,b,3,NULL,NULL) ||
               fabs(b[0]-1)>1e-8 || fabs(b[1]-2)>1e-8 || fabs(b[2]-3)>1e-8)goto done;
            lis_matrix_auto_session_destroy(session);session=NULL;
        }
        lis_sparse_real64_view_destroy(v);v=NULL;A=NULL;
    }
    d.index=dup;
    err=lis_sparse_real64_view_create(&d,&v,&A);
    if(err!=LIS_ERR_ILL_ARG || v || A)goto done;
    failed=0;
done:
    if(session)lis_matrix_auto_session_destroy(session);
    if(x)lis_vector_destroy(x);if(y)lis_vector_destroy(y);
    lis_sparse_real64_view_destroy(v);
    printf("GENERIC_SPARSE_REAL64_VIEW %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

static int check_certified_auto(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_MATRIX A=NULL;
    LIS_MATRIX_AUTO_SESSION s=NULL;
    LIS_AUTO_CERTIFIED_REPORT report;
    LIS_FALLBACK_STAGE stage={"-i fgmres -p jacobi -scale none -tol 1e-12",20};
    double b[2]={2,8},x[2]={99,99},bad[2]={2,NAN};
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(recovery_matrix(&A,2,4) || lis_matrix_auto_session_create(&s) ||
       lis_matrix_auto_session_configure_class(s,LIS_AUTO_CLASS_GENERAL,1e-12,1,2))
        goto done;
    if(lis_matrix_auto_session_solve_certified_real64(s,A,b,x,2,1e-10,
          0,NULL,0,&report)==LIS_SUCCESS || x[0]!=99 || x[1]!=99 ||
       report.accepted_path!=LIS_AUTO_CERTIFIED_NONE)goto done;
    if(sizeof(LIS_INT)==4)
    {
        if(lis_matrix_auto_session_solve_certified_real64(s,A,b,x,2,1e-10,
               1,&stage,20,&report) ||
           report.accepted_path!=LIS_AUTO_CERTIFIED_FALLBACK ||
           !report.fallback_called || report.physical_residual>1e-10 ||
           fabs(x[0]-1)>1e-8 || fabs(x[1]-2)>1e-8)goto done;
    }
    if(lis_matrix_auto_session_configure_class(s,LIS_AUTO_CLASS_SPD,1e-12,20,2) ||
       lis_matrix_auto_session_solve_certified_real64(s,A,b,b,2,1e-10,0,NULL,0,&report) ||
       report.accepted_path!=LIS_AUTO_CERTIFIED_PRIMARY ||
       fabs(b[0]-1)>1e-8 || fabs(b[1]-2)>1e-8)goto done;
    x[0]=x[1]=99;
    if(lis_matrix_auto_session_solve_certified_real64(s,A,bad,x,2,1e-10,0,NULL,0,&report)!=LIS_ERR_ILL_ARG ||
       x[0]!=99 || x[1]!=99)goto done;
    failed=0;
done:
    lis_matrix_auto_session_destroy(s);
    if(A)lis_matrix_destroy(A);
    printf("CERTIFIED_AUTO_RECOVERY %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

static int check_managed_generic_metadata(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_SPARSE_AUTO_SESSION s=NULL;
    LIS_SPARSE_REAL64_DESC d={0};
    LIS_FEA_GEOMETRY_DESC g={0};
    LIS_AUTO_CERTIFIED_REPORT report;
    LIS_AMG_BASIS_DIAGNOSTICS basis;
    LIS_MATRIX A=NULL,old=NULL;
    LIS_SOLVER solver=NULL;
    const int32_t p[4]={0,1,2,3},idx[3]={0,1,2},map[3]={0,0,0},axes[3]={0,1,2};
    const int32_t smallp[3]={0,1,2},smallidx[2]={0,1};
    const int64_t part[3]={4,4,8};
    const double v[3]={2,3,4},v2[3]={4,6,8},xyz[3]={0,0,0};
    double b[3]={2,6,12};
    LIS_INT dim;
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    d.struct_size=sizeof(d);d.version=LIS_SPARSE_REAL64_DESC_VERSION;
    d.format=LIS_SPARSE_REAL64_CSR;d.index_bytes=4;d.n=d.nnz=3;
    d.ptr=p;d.index=idx;d.values=v;
    if(lis_sparse_auto_session_create(&s) ||
       lis_sparse_auto_session_bind(s,&d) ||
       lis_sparse_auto_session_get_matrix(s,&old) ||
       lis_sparse_auto_session_get_solver(s,&solver) ||
       lis_sparse_auto_session_configure_class(s,LIS_AUTO_CLASS_SPD,1e-12,30,3) ||
       lis_sparse_auto_session_solve_certified(s,b,b,3,1e-10,0,NULL,0,&report) ||
       fabs(b[0]-1)>1e-8 || fabs(b[1]-2)>1e-8 || fabs(b[2]-3)>1e-8)
        goto done;
    g.struct_size=sizeof(g);g.version=LIS_FEA_GEOMETRY_DESC_VERSION;
    g.index_bytes=4;g.equation_count=3;g.node_count=1;g.equation_node=map;
    g.dof_class=axes;g.xyz=xyz;g.relative_tolerance=1e-12;
    if(lis_sparse_auto_session_prepare_geometry(s,&g,&basis) ||
       basis.accepted_count!=3 ||
       lis_sparse_auto_session_set_partition(s,3,8,part) ||
       lis_sparse_auto_session_set_partition(s,3,8,part) ||
       lis_solver_get_amg_coarse_basis_dim(solver,&dim) || dim!=3)goto done;
    d.n=d.nnz=2;d.ptr=smallp;d.index=smallidx;
    if(lis_sparse_auto_session_bind(s,&d)!=LIS_ERR_ILL_ARG ||
       lis_sparse_auto_session_get_matrix(s,&A) || A!=old)goto done;
    if(lis_sparse_auto_session_update(s,v2,NULL,NULL) ||
       lis_sparse_auto_session_clear_layout(s) ||
       lis_solver_get_amg_coarse_basis_dim(solver,&dim) || dim!=0 ||
       lis_sparse_auto_session_bind(s,&d))goto done;
    b[0]=2;b[1]=6;
    if(lis_sparse_auto_session_solve(s,b,b,2) ||
       fabs(b[0]-1)>1e-8 || fabs(b[1]-2)>1e-8)goto done;
    failed=0;
done:
    lis_sparse_auto_session_destroy(s);
    printf("MANAGED_GENERIC_METADATA %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

/* Exercise the public wrappers rather than just their AUTO internals. */
static int check_managed_public_lifecycle(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_SPLIT_AUTO_SESSION split=NULL;
    LIS_SPARSE_AUTO_SESSION sparse=NULL;
    LIS_MATRIX A=NULL,old=NULL;
    LIS_SOLVER solver=NULL;
    LIS_FEA_GEOMETRY_DESC g={0};
    LIS_SPARSE_REAL64_DESC d={0};
    LIS_AMG_BASIS_DIAGNOSTICS basis;
    LIS_AUTO_REAL64_REPORT report;
    const int32_t p[4]={0,0,0,0},smallp[3]={0,0,0};
    const int64_t nodes[3]={0,0,0};
    const int32_t axes[3]={LIS_AMG_DOF_TX,LIS_AMG_DOF_TY,LIS_AMG_DOF_TZ};
    const int32_t labels[3]={1,1,2};
    const int32_t rp[4]={0,1,2,3},idx[3]={0,1,2};
    const double diag[3]={2,3,4},updated[3]={4,6,8},xyz[3]={0,0,0};
    double b[8]={2,6,12,99,4,9,16,99};
    const double rhs[8]={2,6,12,99,4,NAN,16,99};
    double out[8]={-1,-1,-1,99,-1,-1,-1,99};
    LIS_INT completed,dim;
    LIS_AUTO_CERTIFIED_REPORT certificates[2];
    int failed=1;
#define PUBLIC_CHECK(e) do { if(!(e)) { \
    fprintf(stderr,"managed public lifecycle line %d: %s\n",__LINE__,#e); \
    goto done; } } while(0)
    if(sizeof(LIS_SCALAR)!=sizeof(double))
        return 0;
    PUBLIC_CHECK(!lis_split_auto_session_create(&split));
    PUBLIC_CHECK(!lis_split_auto_session_configure_class(split,LIS_AUTO_CLASS_SPD,1e-12,30,3));
    PUBLIC_CHECK(!lis_split_auto_session_bind_i32(split,3,0,p,NULL,0,diag,NULL,NULL));
    PUBLIC_CHECK(!lis_split_auto_session_get_matrix(split,&old));
    PUBLIC_CHECK(!lis_split_auto_session_get_solver(split,&solver));
    g.struct_size=sizeof(g);
    g.version=LIS_FEA_GEOMETRY_DESC_VERSION;
    g.index_bytes=8;
    g.equation_count=3;
    g.node_count=1;
    g.equation_node=nodes;
    g.dof_class=axes;
    g.xyz=xyz;
    g.relative_tolerance=1e-12;
    PUBLIC_CHECK(!lis_split_auto_session_prepare_geometry(split,&g,&basis));
    PUBLIC_CHECK(basis.accepted_count==3);
    PUBLIC_CHECK(!lis_split_auto_session_set_partition(split,3,4,labels));
    PUBLIC_CHECK(!lis_split_auto_session_set_partition(split,3,4,labels));
    PUBLIC_CHECK(solver->mfamg_contact_partition_n==3);
    PUBLIC_CHECK(lis_split_auto_session_bind_i32(split,2,0,smallp,NULL,0,diag,NULL,NULL)==LIS_ERR_ILL_ARG);
    PUBLIC_CHECK(!lis_split_auto_session_get_matrix(split,&A) && A==old);
    PUBLIC_CHECK(!lis_split_auto_session_solve_many(split,b,4,b,4,3,2,&completed));
    PUBLIC_CHECK(completed==2 && fabs(b[0]-1)<1e-8 && fabs(b[1]-2)<1e-8 &&
        fabs(b[2]-3)<1e-8 && fabs(b[4]-2)<1e-8 && fabs(b[5]-3)<1e-8 &&
        fabs(b[6]-4)<1e-8 && b[3]==99 && b[7]==99);
    b[0]=2;b[1]=6;b[2]=12;b[4]=4;b[5]=9;b[6]=16;
    PUBLIC_CHECK(!lis_split_auto_session_solve_many_certified(split,b,4,b,4,
        3,2,1e-10,0,NULL,0,certificates,&completed));
    PUBLIC_CHECK(completed==2 && certificates[0].accepted_path==LIS_AUTO_CERTIFIED_PRIMARY &&
        certificates[1].accepted_path==LIS_AUTO_CERTIFIED_PRIMARY &&
        fabs(b[0]-1)<1e-8 && fabs(b[6]-4)<1e-8 && b[3]==99 && b[7]==99);
    PUBLIC_CHECK(!lis_split_auto_session_clear_layout(split));
    PUBLIC_CHECK(!lis_solver_get_amg_coarse_basis_dim(solver,&dim) && dim==0);
    PUBLIC_CHECK(solver->mfamg_contact_partition_n==0);
    PUBLIC_CHECK(!lis_split_auto_session_bind_i32(split,2,0,smallp,NULL,0,diag,NULL,NULL));

    PUBLIC_CHECK(!lis_sparse_auto_session_create(&sparse));
    PUBLIC_CHECK(!lis_sparse_auto_session_configure_class(sparse,LIS_AUTO_CLASS_SPD,1e-12,30,3));
    d.struct_size=sizeof(d);
    d.version=LIS_SPARSE_REAL64_DESC_VERSION;
    d.format=LIS_SPARSE_REAL64_CSR;
    d.index_bytes=4;
    d.n=d.nnz=3;
    d.ptr=rp;
    d.index=idx;
    d.values=diag;
    PUBLIC_CHECK(!lis_sparse_auto_session_bind(sparse,&d));
    PUBLIC_CHECK(!lis_sparse_auto_session_get_solver(sparse,&solver));
    PUBLIC_CHECK(!lis_sparse_auto_session_set_workspace_limit(sparse,1));
    completed=-1;
    PUBLIC_CHECK(lis_sparse_auto_session_solve_many(sparse,rhs,4,out,4,3,2,&completed)==LIS_OUT_OF_MEMORY);
    PUBLIC_CHECK(completed==0 && out[0]==-1 && out[4]==-1);
    PUBLIC_CHECK(!lis_sparse_auto_session_get_report(sparse,&report,sizeof(report)));
    PUBLIC_CHECK(report.return_code==LIS_OUT_OF_MEMORY && !report.output_committed);
    PUBLIC_CHECK(!lis_sparse_auto_session_set_workspace_limit(sparse,0));
    PUBLIC_CHECK(!lis_sparse_auto_session_begin_trial(sparse));
    PUBLIC_CHECK(lis_sparse_auto_session_begin_trial(sparse)==LIS_ERR_ILL_ARG);
    PUBLIC_CHECK(lis_sparse_auto_session_solve_many(sparse,rhs,4,out,4,3,2,&completed)==LIS_ERR_ILL_ARG);
    PUBLIC_CHECK(completed==1 && fabs(out[0]-1)<1e-8 && fabs(out[1]-2)<1e-8 &&
        fabs(out[2]-3)<1e-8 && out[3]==99 && out[4]==-1 && out[5]==-1 &&
        out[6]==-1 && out[7]==99);
    out[0]=out[1]=out[2]=-1;
    PUBLIC_CHECK(lis_sparse_auto_session_solve_many_certified(sparse,rhs,4,out,4,
        3,2,1e-10,0,NULL,0,certificates,&completed)==LIS_ERR_ILL_ARG);
    PUBLIC_CHECK(completed==1 && certificates[0].accepted_path==LIS_AUTO_CERTIFIED_PRIMARY &&
        certificates[1].accepted_path==LIS_AUTO_CERTIFIED_NONE &&
        fabs(out[0]-1)<1e-8 && out[4]==-1 && out[7]==99);
    PUBLIC_CHECK(!lis_sparse_auto_session_update(sparse,updated,NULL,NULL));
    PUBLIC_CHECK(!lis_sparse_auto_session_rollback_trial(sparse));
    PUBLIC_CHECK(lis_sparse_auto_session_rollback_trial(sparse)==LIS_ERR_ILL_ARG);
    /* Rollback retires solver state but does not restore application values. */
    PUBLIC_CHECK(!lis_sparse_auto_session_begin_trial(sparse));
    b[0]=4;b[1]=12;b[2]=24;
    PUBLIC_CHECK(!lis_sparse_auto_session_solve(sparse,b,b,3));
    PUBLIC_CHECK(fabs(b[0]-1)<1e-8 && fabs(b[1]-2)<1e-8 && fabs(b[2]-3)<1e-8);
    PUBLIC_CHECK(!lis_sparse_auto_session_commit_trial(sparse));
    PUBLIC_CHECK(lis_sparse_auto_session_commit_trial(sparse)==LIS_ERR_ILL_ARG);
    PUBLIC_CHECK(!lis_sparse_auto_session_reset(sparse));
    PUBLIC_CHECK(lis_sparse_auto_session_solve(sparse,b,b,3)==LIS_ERR_ILL_ARG);
    failed=0;
done:
    lis_sparse_auto_session_destroy(sparse);
    lis_split_auto_session_destroy(split);
    printf("MANAGED_PUBLIC_LIFECYCLE %s\n",failed?"FAIL":"PASS");
    return failed;
#undef PUBLIC_CHECK
#endif
}


static int check_fea_ap_session(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    LIS_FEA_AP_SESSION s=NULL;
    return lis_fea_ap_session_create(&s)!=LIS_ERR_NOT_IMPLEMENTED || s!=NULL;
#else
    LIS_FEA_AP_SESSION s=NULL;
    LIS_SOLVER solver=NULL;
    LIS_SPARSE_REAL64_DESC a={0},p={0},bad={0};
    LIS_FEA_AP_REPORT r;
    const int32_t ptr[4]={0,1,2,3},idx[3]={0,1,2};
    const int64_t ptr64[4]={1,2,3,4},idx64[3]={1,2,3};
    const int32_t labels[3]={1,1,2};
    const double v[3]={1,1,1},near[3]={1.02,1.04,1.06},far[3]={2,3,4};
    const double truth[3]={1,2,3},bad_rhs[3]={1,NAN,3};
    double rhs[3],out[3];
    size_t reserved,peak,limit,rejections;
    int restore_limit=0,failed=1;
    char opts[]="-i fgmres -p jacobi -scale none -restart 3 -maxiter 30 -tol 1e-12";
#define AP_CHECK(e) do { if(!(e)) { \
    fprintf(stderr,"FEA A/P line %d: %s\n",__LINE__,#e);goto done; \
    } } while(0)
#define AP_RHS(values) do { for(int i=0;i<3;i++){rhs[i]=(values)[i]*truth[i];out[i]=99;} } while(0)
#define AP_SOLUTION() (r.output_committed && r.physical_residual<=1e-10 && \
    fabs(out[0]-1)<1e-8 && fabs(out[1]-2)<1e-8 && fabs(out[2]-3)<1e-8)
    if(sizeof(LIS_SCALAR)!=sizeof(double))
        return lis_fea_ap_session_create(&s)!=LIS_ERR_NOT_IMPLEMENTED || s!=NULL;
    a.struct_size=sizeof(a);a.version=LIS_SPARSE_REAL64_DESC_VERSION;
    a.format=LIS_SPARSE_REAL64_CSR;a.index_bytes=4;a.origin=0;
    a.n=3;a.nnz=3;a.ptr=ptr;a.index=idx;a.values=v;
    p=a;p.index_bytes=8;p.origin=1;p.ptr=ptr64;p.index=idx64;
    AP_CHECK(!lis_fea_ap_session_create(&s));
    AP_CHECK(!lis_fea_ap_session_get_solver(s,&solver));
    {
        char unsupported[]="-i cg -p jacobi -scale none";
        AP_CHECK(!lis_solver_set_option_replace(unsupported,solver));
        AP_CHECK(lis_fea_ap_session_check_config(s)==LIS_ERR_NOT_IMPLEMENTED);
    }
    AP_CHECK(!lis_solver_set_option_replace(opts,solver));
    AP_CHECK(!lis_fea_ap_session_check_config(s));
    AP_CHECK(!lis_fea_ap_session_bind(s,&a,NULL));
    {
        char scaled[]="-i fgmres -p jacobi -scale jacobi";
        AP_RHS(v);
        AP_CHECK(!lis_solver_set_option_replace(scaled,solver));
        AP_CHECK(lis_fea_ap_session_check_config(s)==LIS_ERR_NOT_IMPLEMENTED);
        AP_CHECK(lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r)==LIS_ERR_NOT_IMPLEMENTED);
        AP_CHECK(!r.output_committed && !r.attempts && !r.diagnostics_available &&
            !r.certificate_checked && out[0]==99 && out[1]==99 && out[2]==99);
        AP_CHECK(!lis_solver_set_option_replace(opts,solver));
        AP_CHECK(!lis_fea_ap_session_check_config(s));
    }
    AP_CHECK(lis_fea_ap_session_update_p(s,v,NULL,NULL)==LIS_ERR_ILL_ARG);
    AP_CHECK(lis_fea_ap_session_set_reuse_policy(s,1,NAN,0)==LIS_ERR_ILL_ARG);
    AP_RHS(v);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REBUILD &&
        r.reason==LIS_FEA_AP_REASON_INITIAL && r.attempts==1);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_DISABLED);
    AP_CHECK(!lis_fea_ap_session_set_reuse_policy(s,1,0.10,0));
    AP_CHECK(!lis_fea_ap_session_update_a(s,near,NULL,NULL));
    AP_RHS(near);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REUSE &&
        r.snapshot_reuses==1 && r.relative_drift>0 && r.relative_drift<0.10 &&
        r.diagnostics_available && r.sequence.precon_rebuilds==0);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,truth,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_AGE &&
        r.final_action==LIS_FEA_AP_REBUILD && r.sequence.initial_warm_start_kept);
    AP_CHECK(!lis_fea_ap_session_update_a(s,far,NULL,NULL));
    AP_RHS(far);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_DRIFT);
    AP_CHECK(!lis_fea_ap_session_begin_trial(s));
    AP_CHECK(lis_fea_ap_session_begin_trial(s)==LIS_ERR_ILL_ARG);
    AP_CHECK(lis_fea_ap_session_bind(s,&a,NULL)==LIS_ERR_ILL_ARG);
    AP_CHECK(!lis_fea_ap_session_update_a(s,near,NULL,NULL));
    AP_RHS(near);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(!lis_fea_ap_session_rollback_trial(s));
    AP_CHECK(!lis_fea_ap_session_update_a(s,far,NULL,NULL));
    AP_RHS(far);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_INITIAL);
    AP_CHECK(lis_fea_ap_session_commit_trial(s)==LIS_ERR_ILL_ARG);
    AP_CHECK(!lis_fea_ap_session_set_partition(s,3,4,labels));
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_INITIAL);
    AP_CHECK(!lis_fea_ap_session_clear_layout(s));

    /* Explicit P is independent of A. Invalid replacement preserves the pair. */
    AP_CHECK(!lis_fea_ap_session_bind(s,&a,&p));
    AP_CHECK(!lis_fea_ap_session_set_reuse_policy(s,8,0.1,0));
    bad=p;bad.n=2;
    AP_CHECK(lis_fea_ap_session_bind(s,&a,&bad)!=LIS_SUCCESS);
    AP_RHS(v);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION());
    AP_CHECK(!lis_fea_ap_session_update_a(s,far,NULL,NULL));
    AP_RHS(far);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REUSE && r.relative_drift==0);
    AP_CHECK(!lis_fea_ap_session_update_p(s,far,NULL,NULL));
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_DRIFT);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,rhs,3,1e-10,&r));
    AP_CHECK(fabs(rhs[0]-1)<1e-8 && fabs(rhs[1]-2)<1e-8 && fabs(rhs[2]-3)<1e-8);
    AP_CHECK(!lis_fea_ap_session_begin_trial(s));
    AP_RHS(far);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REUSE);
    {
        LIS_INT age=r.snapshot_reuses;
        AP_CHECK(!lis_fea_ap_session_commit_trial(s));
        AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
        AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REUSE &&
            r.snapshot_reuses==age+1);
    }
    AP_RHS(far);
    AP_CHECK(lis_fea_ap_session_solve_certified(s,bad_rhs,NULL,out,3,1e-10,&r)==LIS_ERR_ILL_ARG);
    AP_CHECK(!r.output_committed && out[0]==99 && out[1]==99 && out[2]==99);
    AP_CHECK(lis_fea_ap_session_update_a(s,bad_rhs,NULL,NULL)==LIS_ERR_ILL_ARG);
    AP_CHECK(!lis_memory_get_payload_stats(&reserved,&peak,&limit,&rejections));
    AP_CHECK(reserved>0 && !lis_memory_set_payload_limit(reserved));restore_limit=1;
    AP_CHECK(lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r)==LIS_OUT_OF_MEMORY);
    AP_CHECK(!r.output_committed && out[0]==99 && out[1]==99 && out[2]==99);
    AP_CHECK(!lis_memory_set_payload_limit(limit));restore_limit=0;
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION());

    /* A loose native tolerance accepts the first stale-P solve, but the
     * independent tighter physical certificate rejects it. A fresh exact
     * diagonal P converges in one step from zero. Distinguish this case
     * from native MAXITER using the first-attempt certificate fields. */
    AP_CHECK(!lis_fea_ap_session_bind(s,&a,NULL));
    AP_CHECK(!lis_fea_ap_session_set_reuse_policy(s,8,0.2,0));
    AP_RHS(v);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(!lis_solver_set_tolerance(solver,0.1));
    AP_CHECK(!lis_solver_set_maxiter(solver,1));
    AP_CHECK(!lis_fea_ap_session_update_a(s,near,NULL,NULL));
    AP_RHS(near);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.attempts==2 && r.reason==LIS_FEA_AP_REASON_RETRY &&
        r.first_certificate_checked && r.first_certificate_status==LIS_MAXITER &&
        r.certificate_checked && r.certificate_status==LIS_SUCCESS);
    AP_CHECK(!lis_solver_set_tolerance(solver,1e-12));
    AP_CHECK(!lis_solver_set_maxiter(solver,30));

    /* Deliberately stale diagonal P cannot solve the three distinct
     * eigenvalues in one iteration. Rebuilding implicit P makes Jacobi
     * exact. With explicit unchanged P the same retry must fail safely. */
    AP_CHECK(!lis_fea_ap_session_bind(s,&a,NULL));
    AP_CHECK(!lis_fea_ap_session_set_reuse_policy(s,8,10,0));
    AP_RHS(v);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(!lis_solver_set_maxiter(solver,1));
    AP_CHECK(!lis_fea_ap_session_update_a(s,far,NULL,NULL));
    AP_RHS(far);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.first_action==LIS_FEA_AP_REUSE &&
        r.final_action==LIS_FEA_AP_REBUILD && r.reason==LIS_FEA_AP_REASON_RETRY &&
        r.attempts==2 && r.first_status!=LIS_SUCCESS);
    AP_CHECK(!lis_fea_ap_session_bind(s,&a,&p));
    AP_RHS(v);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(!lis_fea_ap_session_update_a(s,far,NULL,NULL));
    AP_RHS(far);
    AP_CHECK(lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r)!=LIS_SUCCESS);
    AP_CHECK(!r.output_committed && r.attempts==2 &&
        out[0]==99 && out[1]==99 && out[2]==99);
    AP_CHECK(!lis_solver_set_maxiter(solver,30));
    AP_CHECK(!lis_fea_ap_session_set_reuse_policy(s,8,10,1));
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.rebuild_next);
    AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
    AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_ITERATIONS);
    /* Native ILUT factor retention on a nontrivial sparse operator. */
    {
        static const int32_t rows[4]={0,2,5,7},cols[7]={0,1,0,1,2,1,2};
        static const double val[7]={4,-1,-1,5,-1,-1,6};
        static const double val2[7]={4.01,-1,-1,5.02,-1,-1,6.03};
        char ilut[]="-i fgmres -p ilut -scale none -restart 3 -maxiter 30 -tol 1e-12";
        a.ptr=rows;a.index=cols;a.nnz=7;a.values=val;
        AP_CHECK(!lis_solver_set_option_replace(ilut,solver));
        AP_CHECK(!lis_solver_set_num_threads(solver,1));
        AP_CHECK(!lis_fea_ap_session_bind(s,&a,NULL));
        AP_CHECK(!lis_fea_ap_session_set_reuse_policy(s,2,0.1,0));
        rhs[0]=2;rhs[1]=6;rhs[2]=16;
        AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
        AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REBUILD);
        AP_CHECK(!lis_fea_ap_session_update_a(s,val2,NULL,NULL));
        rhs[0]=2.01;rhs[1]=6.04;rhs[2]=16.09;
        AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
        AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REUSE &&
            r.diagnostics_available && r.sequence.precon_rebuilds==0);
    }
    /* Unsorted COO, explicit zero, repeated values at the same address.
     * Both owned and cached materializers must see the identical pattern.
     * A topology replacement is a conservative INITIAL, not silent reuse. */
    {
        static const int64_t rows[4]={3,1,2,1},cols[4]={3,2,2,1};
        static double values[4]={4,0,3,2};
        LIS_SPARSE_REAL64_DESC coo=a;
        coo.format=LIS_SPARSE_REAL64_COO;coo.index_bytes=8;coo.origin=1;
        coo.nnz=4;coo.ptr=rows;coo.index=cols;coo.values=values;
        AP_CHECK(!lis_solver_set_option_replace(opts,solver));
        AP_CHECK(!lis_fea_ap_session_bind(s,&coo,NULL));
        AP_CHECK(!lis_fea_ap_session_set_reuse_policy(s,4,0.2,0));
        rhs[0]=2;rhs[1]=6;rhs[2]=12;
        AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
        AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_INITIAL);
        values[1]=0.1;rhs[0]=2.2;
        AP_CHECK(!lis_fea_ap_session_update_a(s,values,NULL,NULL));
        AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
        AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REUSE &&
            r.relative_drift>0 && r.relative_drift<0.2);
        values[1]=0;rhs[0]=2;
        AP_CHECK(!lis_fea_ap_session_update_a(s,values,NULL,NULL));
        AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
        AP_CHECK(AP_SOLUTION() && r.final_action==LIS_FEA_AP_REUSE && r.relative_drift==0);
        a.ptr=ptr;a.index=idx;a.nnz=3;a.values=v;
        AP_CHECK(!lis_fea_ap_session_bind(s,&a,NULL));
        AP_RHS(v);
        AP_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,3,1e-10,&r));
        AP_CHECK(AP_SOLUTION() && r.reason==LIS_FEA_AP_REASON_INITIAL);
        AP_CHECK(!lis_fea_ap_session_begin_trial(s));
        /* Destroy must be legal even with an active trial. */
    }
    failed=0;
done:
    if(restore_limit)(void)lis_memory_set_payload_limit(limit);
    lis_fea_ap_session_destroy(s);
    printf("MANAGED_FEA_AP_SESSION %s\n",failed?"FAIL":"PASS");
    return failed;
#undef AP_CHECK
#undef AP_RHS
#undef AP_SOLUTION
#endif
}


static int check_fea_ap_mfamg_refresh(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0; /* ABI and managed-session unsupported path tested separately. */
#else
    enum { N=24, NNZ=3*N-2 };
    LIS_FEA_AP_SESSION s=NULL;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR z=NULL;
    LIS_SPARSE_REAL64_DESC a={0},p={0};
    LIS_FEA_AP_REPORT r;
    struct LIS_MFAMG_STRUCT *kept=NULL;
    LIS_PRECON kept_precon=NULL;
    int32_t ptr[N+1],col[NNZ];
    double base[NNZ],av[NNZ],pv[NNZ],rhs[N],out[N],truth[N],seconds;
    LIS_REAL bound,candidate;
    LIS_INT i,k,nnz=0,count,decision;
    int failed=1;
    char opts[]="-i fgmres -p mfamg -scale none -restart 24 -maxiter 150 -tol 1e-12 -mfamg_block_size 1";
#define MF_CHECK(e) do { if(!(e)) { \
    fprintf(stderr,"FEA MFAMG refresh line %d: %s\n",__LINE__,#e);goto done; \
    } } while(0)
#define MF_SCALE(values,scale) do { for(k=0;k<NNZ;k++)(values)[k]=base[k]*(scale); } while(0)
#define MF_RHS(values) do { for(i=0;i<N;i++){ \
    rhs[i]=0;out[i]=99;for(k=ptr[i];k<ptr[i+1];k++)rhs[i]+=(values)[k]*truth[col[k]]; \
    } } while(0)
#define MF_SOLVE(action,nrefresh) do { \
    MF_CHECK(!lis_fea_ap_session_solve_certified(s,rhs,NULL,out,N,1e-9,&r)); \
    MF_CHECK(r.output_committed && r.certificate_checked && r.certificate_status==LIS_SUCCESS && \
             r.physical_residual<=1e-9 && r.first_action==(action) && r.final_action==(action) && \
             r.attempts==1 && r.diagnostics_available && r.sequence.precon_rebuilds==0); \
    for(i=0;i<N;i++)MF_CHECK(fabs(out[i]-truth[i])<1e-7); \
    MF_CHECK(!lis_fea_ap_session_get_mfamg_refresh_info(s,&count,&seconds) && \
             count==(nrefresh) && isfinite(seconds) && seconds>=0); \
    } while(0)
#define MF_DECISION(expected) do { \
    MF_CHECK(!lis_fea_ap_session_get_mfamg_refresh_diagnostics(s,&decision,&bound,&candidate)); \
    MF_CHECK(decision==(expected)); \
    } while(0)
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    for(i=0;i<N;i++)
    {
        truth[i]=1+(i%5);
        ptr[i]=(int32_t)nnz;
        if(i>0){col[nnz]=(int32_t)(i-1);base[nnz++]=-1;}
        col[nnz]=(int32_t)i;base[nnz++]=2.5;
        if(i+1<N){col[nnz]=(int32_t)(i+1);base[nnz++]=-1;}
    }
    ptr[N]=(int32_t)nnz;
    MF_CHECK(nnz==NNZ);
    MF_SCALE(av,1.0);MF_SCALE(pv,1.0);
    a.struct_size=sizeof(a);a.version=LIS_SPARSE_REAL64_DESC_VERSION;
    a.format=LIS_SPARSE_REAL64_CSR;a.index_bytes=4;a.n=N;a.nnz=NNZ;
    a.ptr=ptr;a.index=col;a.values=av;
    p=a;p.values=pv;
    MF_CHECK(!lis_fea_ap_session_create(&s));
    MF_CHECK(!lis_fea_ap_session_get_solver(s,&solver));
    MF_CHECK(!lis_solver_set_option_replace(opts,solver));
    MF_CHECK(!lis_solver_set_num_threads(solver,1));
    MF_CHECK(!lis_vector_create(LIS_COMM_WORLD,&z));
    MF_CHECK(!lis_vector_set_size(z,0,N));
    MF_CHECK(!lis_vector_set_all((LIS_SCALAR)1,z));
    MF_CHECK(!lis_solver_set_amg_coarse_basis(solver,1,&z));
    MF_CHECK(!lis_fea_ap_session_check_config(s));
    MF_CHECK(!lis_fea_ap_session_bind(s,&a,NULL));
    MF_CHECK(!lis_fea_ap_session_set_reuse_policy(s,1,0.02,0));
    MF_CHECK(lis_fea_ap_session_set_mfamg_refresh_policy(s,-1,0.2)==LIS_ERR_ILL_ARG);
    MF_CHECK(lis_fea_ap_session_set_mfamg_refresh_policy(s,1,NAN)==LIS_ERR_ILL_ARG);
    MF_CHECK(!lis_fea_ap_session_set_mfamg_refresh_policy(s,2,0.2));

    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_NOT_REQUESTED);MF_CHECK(bound==0);
    MF_CHECK(solver->sequence_precon && solver->sequence_precon->mfamg);
    kept_precon=solver->sequence_precon;kept=kept_precon->mfamg;
    MF_SCALE(av,1.01);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REUSE,0);
    MF_CHECK(solver->sequence_precon==kept_precon);
    /* Age triggers refresh even below the ordinary drift threshold. */
    MF_SCALE(av,1.015);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REFRESH,1);
    MF_CHECK(r.reason==LIS_FEA_AP_REASON_AGE && solver->sequence_precon==kept_precon &&
        solver->sequence_precon->mfamg==kept);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_ACCEPTED);
    MF_CHECK(bound>=0.0149 && bound<0.0151 && bound==candidate);
    /* Moderate drift triggers real numerical refresh, not reaggregation. */
    MF_SCALE(av,1.1);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REFRESH,2);
    MF_CHECK(r.reason==LIS_FEA_AP_REASON_DRIFT && solver->sequence_precon==kept_precon &&
        solver->sequence_precon->mfamg==kept);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_ACCEPTED);
    MF_CHECK(bound>=0.0999 && bound<0.1001);
    MF_SCALE(av,1.2);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REBUILD,0); /* refresh count exhausted */
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_COUNT_LIMIT);MF_CHECK(bound==0);
    MF_SCALE(av,2.0);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REBUILD,0); /* drift too large */
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_STEP_DRIFT);MF_CHECK(bound==0);

    /* Each step is admissible alone; the accumulated estimate relative
     * to the last full rebuild exceeds the budget at the second step. */
    MF_SCALE(av,1.0);
    MF_CHECK(!lis_fea_ap_session_bind(s,&a,NULL));
    MF_CHECK(!lis_fea_ap_session_set_mfamg_refresh_policy(s,8,0.15));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    MF_SCALE(av,1.08);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REFRESH,1);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_ACCEPTED);
    MF_CHECK(bound>0.0799 && bound<0.0801);
    MF_SCALE(av,1.16);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_CUMULATIVE_DRIFT);
    MF_CHECK(r.relative_drift<0.15 && candidate>0.15 && candidate<0.1601 && bound==0);
    /* Unchanged snapshot: ordinary reuse, then age-driven full rebuild. */
    MF_SOLVE(LIS_FEA_AP_REUSE,0);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_NOT_REQUESTED);
    MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_ZERO_DRIFT);
    MF_CHECK(bound==0);
    MF_CHECK(!lis_fea_ap_session_set_mfamg_refresh_policy(s,2,0.2));

    /* Explicit P controls drift independently of physical A. */
    MF_SCALE(av,1.0);MF_SCALE(pv,1.0);
    MF_CHECK(!lis_fea_ap_session_bind(s,&a,&p));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    MF_SCALE(av,1.1);MF_CHECK(!lis_fea_ap_session_update_a(s,av,NULL,NULL));
    MF_RHS(av);MF_SOLVE(LIS_FEA_AP_REUSE,0);MF_CHECK(r.relative_drift==0);
    MF_SCALE(pv,1.1);MF_CHECK(!lis_fea_ap_session_update_p(s,pv,NULL,NULL));
    MF_SOLVE(LIS_FEA_AP_REFRESH,1);

    /* Fail inside numeric refresh after level 0 adopts the new CSR:
     * all-zero explicit P retains its exact pattern but has invalid
     * smoother/coarse numerics. Physical A and output remain valid. */
    MF_CHECK(!lis_fea_ap_session_set_mfamg_refresh_policy(s,2,2.0));
    MF_SCALE(pv,0);MF_CHECK(!lis_fea_ap_session_update_p(s,pv,NULL,NULL));
    MF_RHS(av);
    MF_CHECK(lis_fea_ap_session_solve_certified(s,rhs,NULL,out,N,1e-9,&r)!=LIS_SUCCESS);
    MF_CHECK(!r.output_committed && r.attempts==0 && !solver->sequence_precon);
    for(i=0;i<N;i++)MF_CHECK(out[i]==99);
    MF_CHECK(!lis_fea_ap_session_get_mfamg_refresh_info(s,&count,&seconds) && count==0);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_ERROR);MF_CHECK(bound==0);
    MF_SCALE(pv,1.1);MF_CHECK(!lis_fea_ap_session_update_p(s,pv,NULL,NULL));
    MF_SOLVE(LIS_FEA_AP_REBUILD,0);MF_CHECK(r.reason==LIS_FEA_AP_REASON_INITIAL);

    /* Rollback retires a refreshed hierarchy; policy cannot change in trial. */
    MF_CHECK(!lis_fea_ap_session_begin_trial(s));
    MF_CHECK(lis_fea_ap_session_set_mfamg_refresh_policy(s,0,0)==LIS_ERR_ILL_ARG);
    MF_SCALE(pv,1.2);MF_CHECK(!lis_fea_ap_session_update_p(s,pv,NULL,NULL));
    MF_SOLVE(LIS_FEA_AP_REFRESH,1);
    MF_CHECK(!lis_fea_ap_session_rollback_trial(s));
    MF_SCALE(pv,1.1);MF_CHECK(!lis_fea_ap_session_update_p(s,pv,NULL,NULL));
    MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    /* Different native configuration disallows transfer even if the
     * same pattern and drift would otherwise admit it. */
    MF_CHECK(!lis_solver_set_maxiter(solver,160));
    MF_SCALE(pv,1.2);MF_CHECK(!lis_fea_ap_session_update_p(s,pv,NULL,NULL));
    MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_CONFIGURATION);MF_CHECK(bound==0);
    /* Disabled refresh preserves the parent PR's rebuild policy. */
    MF_CHECK(!lis_fea_ap_session_set_mfamg_refresh_policy(s,0,0));
    MF_SCALE(pv,1.3);MF_CHECK(!lis_fea_ap_session_update_p(s,pv,NULL,NULL));
    MF_SOLVE(LIS_FEA_AP_REBUILD,0);
    MF_DECISION(LIS_FEA_MFAMG_REFRESH_DISABLED);
    failed=0;
done:
    lis_fea_ap_session_destroy(s);
    if(z)lis_vector_destroy(z);
    printf("MANAGED_FEA_MFAMG_REFRESH %s\n",failed?"FAIL":"PASS");
    return failed;
#undef MF_CHECK
#undef MF_SCALE
#undef MF_RHS
#undef MF_SOLVE
#undef MF_DECISION
#endif
}

int main(int argc,char **argv)
{
    TEST_CONTEXT ctx={1.0,0,-1,NULL,0},ctx2={2.0,0,-1,NULL,0};
    const LIS_SCALAR truth[3]={
        (LIS_SCALAR)1,(LIS_SCALAR)-2,(LIS_SCALAR)3};
    LIS_MATRIX A=NULL,B=NULL;
    LIS_MATRIX_AUTO_SESSION session=NULL,jacobi_session=NULL;
    LIS_SOLVER solver=NULL,jacobi_solver=NULL;
    LIS_VECTOR x=NULL,b=NULL;
    LIS_PRECON saved_precon=NULL,saved_jacobi=NULL;
    LIS_INT err,policy,action,sequence_policy;
    LIS_SCALAR old_jacobi_diagonal;
    int failed=1;

    err=lis_initialize(&argc,&argv);
    if(err) return 1;
    if(check_final_recovery_status() || check_real64_arrays() || check_affine2_arrays() || check_managed_split_arrays() || check_generic_sparse_view() || check_certified_auto() || check_managed_generic_metadata() || check_managed_public_lifecycle() || check_fea_ap_session() || check_fea_ap_mfamg_refresh())goto done;

    err=test_make_user(&ctx,&A);if(err)goto done;
    err=test_make_user(&ctx2,&B);if(err)goto done;
    err=lis_vector_duplicate(A,&x);if(err)goto done;
    err=lis_vector_duplicate(A,&b);if(err)goto done;
    err=lis_matrix_auto_session_create(&session);if(err)goto done;
    err=lis_matrix_auto_session_get_solver(session,&solver);if(err)goto done;
    ctx.observed_solver=solver;
    ctx2.observed_solver=solver;
    err=lis_solver_get_sequence_policy(solver,&sequence_policy);
    if(err || sequence_policy!=LIS_SEQUENCE_POLICY_AUTO)goto done;

    {
        char options[]="-i gmres -p ilut -restart 10 -tol 1e-11 -maxiter 80 -scale none";
        err=lis_solver_set_option(options,solver);if(err)goto done;
    }
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_DIRECT,LIS_MATRIX_POLICY_ACTION_DIRECT,
          "direct-ilut"))goto done;

    /* Changing values in DIRECT mode invalidates the previous sequence. */
    ctx.scale=(LIS_REAL)1.25;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    ctx.assert_reset_before_row=LIS_TRUE;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_DIRECT,LIS_MATRIX_POLICY_ACTION_DIRECT,
          "direct-value-update-reset"))goto done;
    if(ctx.assert_reset_before_row)goto done;

    {
        char options[]="-i gmres -p ssor -restart 10 -tol 1e-11 -maxiter 80 -scale none";
        err=lis_solver_set_option_replace(options,solver);if(err)goto done;
    }
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "csr-build"))goto done;

    saved_precon=solver->sequence_precon;
    if(saved_precon==NULL)goto done;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REUSE,
          "csr-reuse"))goto done;
    if(solver->sequence_precon!=saved_precon)
    {
        fprintf(stderr,"unchanged CSR lost persistent preconditioner\n");
        goto done;
    }

    /*
     * A change to solver options alone must switch CACHED_CSR -> DIRECT
     * before the persistent state is reused; no source generation changes.
     * The old cache stays allocated and may be REUSEd when switching back.
     */
    {
        char direct_options[]="-p ilut";
        /* Incremental option change deliberately does NOT explicitly reset. */
        err=lis_solver_set_option(direct_options,solver);if(err)goto done;
    }
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_DIRECT,LIS_MATRIX_POLICY_ACTION_DIRECT,
          "options-csr-to-direct"))goto done;
    {
        char csr_options[]="-p ssor";
        err=lis_solver_set_option(csr_options,solver);if(err)goto done;
    }
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REUSE,
          "options-direct-to-csr"))goto done;

    /* Trial rollback retires numerical state and forces one checked
     * refresh even if the application restores borrowed values without
     * publishing the generation. The valid CSR topology remains reusable. */
    err=lis_matrix_auto_session_begin_trial(session);if(err)goto done;
    err=lis_matrix_auto_session_rollback_trial(session);if(err)goto done;
    if(solver->sequence_precon!=NULL || solver->recycle_dim!=0 ||
       solver->recycle_valid)goto done;
    ctx.scale=(LIS_REAL)1.25;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_VALUES,
          "rollback-csr-refresh-unpublished"))goto done;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REUSE,
          "rollback-csr-reuse"))goto done;
    err=lis_matrix_auto_session_begin_trial(session);if(err)goto done;
    err=lis_matrix_auto_session_rollback_trial(session);if(err)goto done;
    /* Failure leaves policy/action unchanged, even with invalid inputs. */
    policy=1234;action=5678;
    err=lis_matrix_auto_session_solve(session,NULL,b,x,&policy,&action);
    if(err==LIS_SUCCESS || policy!=1234 || action!=5678)
    {
        fprintf(stderr,"AUTO_SESSION modified outputs on invalid arguments\n");
        goto done;
    }

    ctx.scale=(LIS_REAL)1.5;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    ctx.assert_reset_before_row=LIS_TRUE;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_VALUES,
          "csr-refresh"))goto done;
    if(ctx.assert_reset_before_row)goto done;

    ctx.dense=1;
    err=lis_matrix_mark_structure_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    ctx.assert_reset_before_row=LIS_TRUE;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "csr-structural-rebuild"))goto done;
    if(ctx.assert_reset_before_row)goto done;

    /* Switching sources must release old sequence references before
       replacing the cache-owned CSR. */
    err=test_matvec(&ctx2,truth,b->value);if(err)goto done;
    ctx2.assert_reset_before_row=LIS_TRUE;
    if(test_solve(session,solver,B,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "csr-source-switch"))goto done;
    if(ctx2.assert_reset_before_row)goto done;

    err=lis_matrix_auto_session_reset(session);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "explicit-reset"))goto done;

    /* On a failed refresh, subsequent materialization must rebuild and
       must not reuse the partially changed cache or stale preconditioner. */
    ctx.scale=(LIS_REAL)2.0;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    ctx.failed_row=1;
    policy=4321;action=8765;
    err=lis_matrix_auto_session_solve(
        session,A,b,x,&policy,&action);
    if(err==LIS_SUCCESS || policy!=4321 || action!=8765)
    {
        fprintf(stderr,"failed callback or incorrect error outputs\n");
        goto done;
    }
    ctx.failed_row=-1;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "failure-recovery"))goto done;

    /*
     * Repeated structure rebuilds exercise cache identity changes.
     * No pointer equality, including malloc address reuse, may cause REUSE.
     */
    {
        LIS_INT k;
        for(k=0;k<12;k++)
        {
            ctx.dense=k%2;
            err=lis_matrix_mark_structure_changed(A);if(err)goto done;
            err=test_matvec(&ctx,truth,b->value);if(err)goto done;
            if(test_solve(session,solver,A,b,x,truth,
                  LIS_MATRIX_POLICY_CACHED_CSR,
                  LIS_MATRIX_MATERIALIZE_REBUILD,
                  "csr-epoch-rebuild"))goto done;
        }
    }

    {
        char options[]="-i gmres -p ilut -restart 10 -tol 1e-11 -maxiter 80 -scale none";
        err=lis_solver_set_option_replace(options,solver);if(err)goto done;
    }
    if(test_solve(session,solver,A,b,x,truth,
          LIS_MATRIX_POLICY_DIRECT,LIS_MATRIX_POLICY_ACTION_DIRECT,
          "csr-to-direct"))goto done;

    /*
     * Opt-in value-only Jacobi refresh for cached CSR. A USER matrix with a
     * row callback but no diagonal callback selects cached CSR for Jacobi.
     * The preconditioner owns its diagonal; refresh must keep that object,
     * recompute its reciprocal values, and return a correct solution.
     */
    err=lis_matrix_auto_session_create(&jacobi_session);if(err)goto done;
    err=lis_matrix_auto_session_get_solver(jacobi_session,&jacobi_solver);
    if(err)goto done;
    {
        char options[]="-i gmres -p jacobi -restart 10 -tol 1e-11 -maxiter 80 -scale none";
        err=lis_solver_set_option(options,jacobi_solver);if(err)goto done;
    }
    err=lis_solver_set_sequence_precon_refresh_policy(
        jacobi_solver,LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC);
    if(err)goto done;

    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    if(test_solve(jacobi_session,jacobi_solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "jacobi-csr-build"))goto done;
    saved_jacobi=jacobi_solver->sequence_precon;
    if(saved_jacobi==NULL || saved_jacobi->D==NULL)goto done;
    old_jacobi_diagonal=saved_jacobi->D->value[0];

    ctx.scale+=(LIS_REAL)0.25;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    if(test_solve(jacobi_session,jacobi_solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_VALUES,
          "jacobi-csr-value-refresh"))goto done;
    if(jacobi_solver->sequence_precon!=saved_jacobi ||
       fabs(saved_jacobi->D->value[0]-old_jacobi_diagonal)<1.0e-12)
    {
        fprintf(stderr,"Jacobi CSR value refresh failed to reuse/update factors\n");
        goto done;
    }

    if(test_solve(jacobi_session,jacobi_solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REUSE,
          "jacobi-csr-unchanged-reuse"))goto done;

    /* A structural change must reset the old Jacobi before row access. */
    ctx.observed_solver=jacobi_solver;
    ctx.dense=!ctx.dense;
    err=lis_matrix_mark_structure_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    ctx.assert_reset_before_row=LIS_TRUE;
    if(test_solve(jacobi_session,jacobi_solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "jacobi-csr-structural-reset"))goto done;
    if(ctx.assert_reset_before_row)goto done;

    /* Even if the application incorrectly marks a structural modification
     * as values-only, the actual pattern check must detect it, reset the
     * persistent Jacobi and rebuild the cache before solving. */
    ctx.dense=!ctx.dense;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    if(test_solve(jacobi_session,jacobi_solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "jacobi-csr-underreported-structure"))goto done;

    /* A failed row callback must drop retained state and invalidate cache. */
    ctx.scale+=(LIS_REAL)0.5;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    ctx.failed_row=1;
    policy=4321;action=8765;
    err=lis_matrix_auto_session_solve(
        jacobi_session,A,b,x,&policy,&action);
    if(err==LIS_SUCCESS || policy!=4321 || action!=8765 ||
       jacobi_solver->sequence_precon!=NULL)
    {
        fprintf(stderr,"Jacobi failed refresh retained unsafe state\n");
        goto done;
    }
    ctx.failed_row=-1;
    if(test_solve(jacobi_session,jacobi_solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "jacobi-csr-failure-recovery"))goto done;

    /* Verify error handling after a *partial* CSR value write.  Row 0
     * changes in the value pass, then row 1 fails. The sole pattern check
     * must finish before this callback failure is injected. */
    ctx.scale+=(LIS_REAL)0.25;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    err=test_matvec(&ctx,truth,b->value);if(err)goto done;
    /* Inspect the cached CSR via the solver's published matrix pointer;
     * LIS_MATRIX_AUTO_SESSION is intentionally opaque to applications. */
    if(jacobi_solver->sequence_precon_matrix==NULL)goto done;
    ctx.watched_csr=jacobi_solver->sequence_precon_matrix;
    ctx.watched_before=ctx.watched_csr->value[0];
    ctx.partial_failure_observed=LIS_FALSE;
    ctx.fail_after_partial_refresh=LIS_TRUE;
    policy=4321;action=8765;
    err=lis_matrix_auto_session_solve(
        jacobi_session,A,b,x,&policy,&action);
    ctx.fail_after_partial_refresh=LIS_FALSE;
    if(err==LIS_SUCCESS || !ctx.partial_failure_observed ||
       policy!=4321 || action!=8765 ||
       jacobi_solver->sequence_precon!=NULL)
    {
        fprintf(stderr,"Jacobi partially updated CSR was not invalidated\\n");
        goto done;
    }
    ctx.watched_csr=NULL;
    if(test_solve(jacobi_session,jacobi_solver,A,b,x,truth,
          LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
          "jacobi-csr-partial-failure-recovery"))goto done;

    /* Independent P cache: reuse, reset-before-refresh, error recovery,
     * and a transition back to the original one-matrix interface. */
    {
        LIS_INT pp,pa,status;
        LIS_PRECON kept;
        char options[]="-i gmres -p jacobi -restart 10 -tol 1e-11 -maxiter 80 -scale none";
        err=lis_solver_set_option_replace(options,solver);if(err)goto done;
        ctx.observed_solver=solver;
        ctx2.failed_row=-1;
        ctx2.assert_reset_before_row=LIS_FALSE;
        err=test_matvec(&ctx,truth,b->value);if(err)goto done;
        err=lis_vector_set_all(0,x);if(err)goto done;
        err=lis_matrix_auto_session_solve_with_precon_matrix(
            session,A,B,b,x,&policy,&action,&pp,&pa);
        if(err || policy!=LIS_MATRIX_POLICY_DIRECT ||
           pp!=LIS_MATRIX_POLICY_CACHED_CSR || pa!=LIS_MATRIX_MATERIALIZE_REBUILD ||
           lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
           test_solution(x,truth))goto done;
        kept=solver->sequence_precon;
        if(!kept)goto done;
        err=lis_matrix_auto_session_solve_with_precon_matrix(
            session,A,B,b,x,NULL,NULL,NULL,&pa);
        if(err || pa!=LIS_MATRIX_MATERIALIZE_REUSE ||
           solver->sequence_precon!=kept || test_solution(x,truth))goto done;
        /* A changes while its independent, cached P stays frozen.  Force
         * a fresh solve; the first physical matvec must see the old P. */
        ctx.scale+=(LIS_REAL)0.25;
        err=lis_matrix_mark_values_changed(A);if(err)goto done;
        err=test_matvec(&ctx,truth,b->value);if(err)goto done;
        if(lis_vector_set_all((LIS_SCALAR)0,x))goto done;
        ctx.assert_retained_before_row=LIS_TRUE;
        err=lis_matrix_auto_session_solve_with_precon_matrix(
            session,A,B,b,x,NULL,NULL,NULL,&pa);
        if(err || ctx.assert_retained_before_row ||
           pa!=LIS_MATRIX_MATERIALIZE_REUSE || solver->sequence_precon!=kept ||
           lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
           test_solution(x,truth))goto done;
        printf("PAIRED_AUTO_JACOBI_A_VALUES_REUSE PASS\n");
        /* A structure changes still retire P before the first matvec. */
        ctx.dense=!ctx.dense;
        err=lis_matrix_mark_structure_changed(A);if(err)goto done;
        err=test_matvec(&ctx,truth,b->value);if(err)goto done;
        if(lis_vector_set_all((LIS_SCALAR)0,x))goto done;
        ctx.assert_reset_before_row=LIS_TRUE;
        err=lis_matrix_auto_session_solve_with_precon_matrix(
            session,A,B,b,x,NULL,NULL,NULL,&pa);
        if(err || ctx.assert_reset_before_row ||
           pa!=LIS_MATRIX_MATERIALIZE_REUSE ||
           lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
           test_solution(x,truth))goto done;
        printf("PAIRED_AUTO_A_STRUCTURE_RESET PASS\n");
        ctx2.scale+=(LIS_REAL)0.25;
        err=lis_matrix_mark_values_changed(B);if(err)goto done;
        ctx2.assert_reset_before_row=LIS_TRUE;
        err=lis_matrix_auto_session_solve_with_precon_matrix(
            session,A,B,b,x,NULL,NULL,NULL,&pa);
        if(err || ctx2.assert_reset_before_row ||
           pa!=LIS_MATRIX_MATERIALIZE_VALUES || test_solution(x,truth))goto done;
        ctx2.scale+=(LIS_REAL)0.25;
        err=lis_matrix_mark_values_changed(B);if(err)goto done;
        ctx2.failed_row=1;
        pp=99;pa=99;
        err=lis_matrix_auto_session_solve_with_precon_matrix(
            session,A,B,b,x,NULL,NULL,&pp,&pa);
        if(!err || pp!=99 || pa!=99 || solver->sequence_precon)goto done;
        ctx2.failed_row=-1;
        err=lis_matrix_auto_session_solve_with_precon_matrix(
            session,A,B,b,x,NULL,NULL,NULL,&pa);
        if(err || pa!=LIS_MATRIX_MATERIALIZE_REBUILD ||
           test_solution(x,truth))goto done;
        if(test_solve(session,solver,A,b,x,truth,
            LIS_MATRIX_POLICY_CACHED_CSR,LIS_MATRIX_MATERIALIZE_REBUILD,
            "paired-to-single"))goto done;
#if !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE)
        /* All factorizations consume the independently cached P.
         * Force a fresh physical solve, not an already exact warm start. */
        for(LIS_INT profile=0;profile<4;profile++)
        {
            char plain[]="-i fgmres -p ilut -scale none -restart 10 -maxiter 80 -tol 1e-11";
            char pivot[]="-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -scale none -restart 10 -maxiter 80 -tol 1e-11";
            char ras[]="-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_ras_overlap 1 -ilut_ras_domains 2 -scale none -restart 10 -maxiter 80 -tol 1e-11";
            char schur[]="-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_ras_overlap 1 -ilut_ras_domains 2 -ilut_schur 1 -scale none -restart 10 -maxiter 80 -tol 1e-11";
            char *profiles[]={plain,pivot,ras,schur};
            const char *names[]={"ILUT","ILUTP","RAS_ILUTP","RAS_SCHUR"};
            err=lis_solver_set_option_replace(profiles[profile],solver);
            if(err || lis_solver_set_num_threads(solver,1) ||
               lis_vector_set_all((LIS_SCALAR)0,x))goto done;
            err=lis_matrix_auto_session_solve_with_precon_matrix(
                session,A,B,b,x,&policy,&action,&pp,&pa);
            if(err || policy!=LIS_MATRIX_POLICY_DIRECT ||
               pp!=LIS_MATRIX_POLICY_CACHED_CSR ||
               !solver->sequence_precon ||
               solver->sequence_precon_matrix==A ||
               solver->sequence_precon_matrix==B ||
               lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
               test_solution(x,truth))goto done;
            kept=solver->sequence_precon;
            if(lis_vector_set_all((LIS_SCALAR)0,x))goto done;
            err=lis_matrix_auto_session_solve_with_precon_matrix(
                session,A,B,b,x,NULL,NULL,NULL,&pa);
            if(err || pa!=LIS_MATRIX_MATERIALIZE_REUSE ||
               solver->sequence_precon!=kept || test_solution(x,truth))
                goto done;
            ctx.scale+=(LIS_REAL)0.125;
            err=lis_matrix_mark_values_changed(A);if(err)goto done;
            err=test_matvec(&ctx,truth,b->value);if(err)goto done;
            if(lis_vector_set_all((LIS_SCALAR)0,x))goto done;
            ctx.assert_retained_before_row=LIS_TRUE;
            err=lis_matrix_auto_session_solve_with_precon_matrix(
                session,A,B,b,x,NULL,NULL,NULL,&pa);
            if(err || ctx.assert_retained_before_row ||
               pa!=LIS_MATRIX_MATERIALIZE_REUSE || solver->sequence_precon!=kept ||
               lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
               test_solution(x,truth))goto done;
            printf("PAIRED_AUTO_%s_A_VALUES_REUSE PASS\n",names[profile]);
            if(profile>=2)
            {
                ctx2.scale+=(LIS_REAL)0.25;
                err=lis_matrix_mark_values_changed(B);if(err)goto done;
                ctx2.assert_reset_before_row=LIS_TRUE;
                if(lis_vector_set_all((LIS_SCALAR)0,x))goto done;
                err=lis_matrix_auto_session_solve_with_precon_matrix(
                    session,A,B,b,x,NULL,NULL,NULL,&pa);
                if(err || ctx2.assert_reset_before_row ||
                   pa!=LIS_MATRIX_MATERIALIZE_VALUES ||
                   lis_solver_get_status(solver,&status) ||
                   status!=LIS_SUCCESS || test_solution(x,truth))goto done;
            }
            printf("PAIRED_AUTO_%s PASS\n",names[profile]);
        }
#endif
    }
    failed=0;
done:
    printf("AUTO_SESSION_REGRESSION=%s\n",failed?"FAIL":"PASS");
    lis_matrix_auto_session_destroy(jacobi_session);
    lis_matrix_auto_session_destroy(session);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(B)lis_matrix_destroy(B);
    if(A)lis_matrix_destroy(A);
    lis_finalize();
    return failed;
}
