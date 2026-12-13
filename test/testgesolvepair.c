/* Generic pair-session regression: matrix lifetime, copied results,
 * value/structure update, callback failure, and repeat solve.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "lis.h"
#include "lis_matrix_materialize.h"
#ifdef LIS_TEST_OOM
#include "lislib.h"
#endif

typedef struct {
    LIS_INT n,fail_row,dense,reads;
    LIS_REAL scale;
} ROW_CONTEXT;

static LIS_INT get_row(void *p,LIS_INT row,LIS_INT *nnz,
    LIS_INT *cols,LIS_SCALAR *vals)
{
    ROW_CONTEXT *c=(ROW_CONTEXT *)p;
    LIS_INT required,k=0,cap;
    if(!c || !nnz || row<0 || row>=c->n) return LIS_ERR_ILL_ARG;
    c->reads++;
    if(c->fail_row==row) return LIS_ERR_ILL_ARG;
    required=1+(c->dense && row>0 ? 1:0);
    cap=*nnz;
    if(!cols && !vals){*nnz=required;return LIS_SUCCESS;}
    if(!cols || !vals || cap<required)return LIS_ERR_ILL_ARG;
    if(c->dense && row>0){cols[k]=row-1;vals[k++]=(LIS_SCALAR)0.0;}
    cols[k]=row;
    vals[k++]=(LIS_SCALAR)(c->scale*(row+2));
    *nnz=k;
    return LIS_SUCCESS;
}

static LIS_INT matvec(void *p,const LIS_SCALAR *x,LIS_SCALAR *y)
{
    ROW_CONTEXT *c=(ROW_CONTEXT *)p;
    LIS_INT i;
    if(!c || !x || !y)return LIS_ERR_ILL_ARG;
    for(i=0;i<c->n;i++)
        y[i]=(LIS_SCALAR)(c->scale*(i+2))*x[i];
    return LIS_SUCCESS;
}

static LIS_INT make_user(ROW_CONTEXT *c,LIS_MATRIX *A)
{
    LIS_INT err;
    *A=NULL;
    err=lis_matrix_create(LIS_COMM_WORLD,A);if(err)return err;
    err=lis_matrix_set_size(*A,0,c->n);if(err)return err;
    err=lis_matrix_set_user(*A,c,matvec,matvec);if(err)return err;
    return lis_matrix_set_user_row(*A,get_row);
}

static LIS_INT make_identity(LIS_INT n,LIS_MATRIX *B)
{
    LIS_INT i,err;
    *B=NULL;
    err=lis_matrix_create(LIS_COMM_WORLD,B);if(err)return err;
    err=lis_matrix_set_size(*B,0,n);if(err)return err;
    for(i=0;i<n;i++)
    {
        err=lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)1.0,*B);
        if(err)return err;
    }
    err=lis_matrix_set_type(*B,LIS_MATRIX_CSR);if(err)return err;
    return lis_matrix_assemble(*B);
}

static int check_typed_krylov_buckling(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_MATRIX K=NULL,G=NULL;
    LIS_GESOLVE_MATRIX_SESSION s=NULL;
    LIS_ESOLVER e=NULL;
    LIS_GESOLVE_KRYLOV_CONFIG c={0};
    double seed[6]={1,2,1,2,1,2},values[2]={-99,-99},resid[2];
    double vectors[14],saved[14];
    LIS_INT i,available,nev;
    double metric_dot,metric_norm[2];
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&K) || lis_matrix_create(LIS_COMM_WORLD,&G) ||
       lis_matrix_set_size(K,0,6) || lis_matrix_set_size(G,0,6))goto done;
    for(i=0;i<6;i++)
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)(i+2),K) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)(i%2?-1:1),G))goto done;
    if(lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_assemble(K) ||
       lis_matrix_set_type(G,LIS_MATRIX_CSR) || lis_matrix_assemble(G) ||
       lis_gesolve_matrix_session_create(&s))goto done;
    c.struct_size=sizeof(c);c.version=LIS_GESOLVE_KRYLOV_CONFIG_VERSION;
    c.transform=LIS_EIGEN_TRANSFORM_BUCKLING;c.nev=2;c.ncv=6;c.maxiter=500;
    c.shift=1.5;c.tolerance=1e-8;c.inner_tolerance=1e-10;c.hard_locking=1;
    c.which="LM";c.linear_options="-i cg -p none -tol 1e-13 -maxiter 100 -scale none";
    if(lis_gesolve_matrix_session_configure_krylov(s,&c) ||
       lis_gesolve_matrix_session_solve_real64(s,K,G,seed,6,NULL,NULL) ||
       lis_gesolve_matrix_session_get_esolver(s,&e) ||
       e->krylov_ncv!=6 || e->krylov_hard_locking!=1 ||
       e->krylov_inner_tol!=c.inner_tolerance || strcmp(e->krylov_which,"LM") ||
       e->transform!=LIS_EIGEN_TRANSFORM_BUCKLING ||
       lis_gesolve_matrix_session_get_nev(s,&nev) || nev!=2)goto done;
    for(i=0;i<14;i++)vectors[i]=99;
    if(lis_gesolve_matrix_session_export_certified_real64(s,K,G,2,6,7,
          LIS_GESOLVE_EXPORT_POSITIVE|LIS_GESOLVE_EXPORT_ASCENDING,1e-6,0,
          values,vectors,resid,&available) ||
       available!=2 || fabs(values[0]-2)>1e-5 || fabs(values[1]-4)>1e-5 ||
       resid[0]>1e-6 || resid[1]>1e-6 || vectors[6]!=99 || vectors[13]!=99)
        goto done;
    if(lis_gesolve_matrix_session_export_metric_real64(s,K,G,2,6,7,
          LIS_GESOLVE_EXPORT_POSITIVE|LIS_GESOLVE_EXPORT_ASCENDING,1e-6,0,
          LIS_GESOLVE_METRIC_A,1e-6,1,values,vectors,resid,&available))
        goto done;
    metric_dot=metric_norm[0]=metric_norm[1]=0;
    for(i=0;i<6;i++)
    {
        metric_dot+=(i+2)*vectors[i]*vectors[7+i];
        metric_norm[0]+=(i+2)*vectors[i]*vectors[i];
        metric_norm[1]+=(i+2)*vectors[7+i]*vectors[7+i];
    }
    if(fabs(metric_dot)>1e-6 || fabs(metric_norm[0]-1)>1e-6 ||
       fabs(metric_norm[1]-1)>1e-6 || vectors[6]!=99 || vectors[13]!=99)
        goto done;
    memcpy(saved,vectors,sizeof(saved));
    /* Force duplicate committed modes. Both individual residuals pass
     * but the metric check must reject without publishing any output. */
    {
        LIS_SCALAR saved_lambda=e->evalue[1];
        LIS_SCALAR saved_vector[6];
        memcpy(saved_vector,e->evector[1]->value,sizeof(saved_vector));
        e->evalue[1]=e->evalue[0];
        memcpy(e->evector[1]->value,e->evector[0]->value,sizeof(saved_vector));
        i=lis_gesolve_matrix_session_export_metric_real64(s,K,G,2,6,7,
            LIS_GESOLVE_EXPORT_POSITIVE,1e-6,0,LIS_GESOLVE_METRIC_A,1e-6,1,
            values,vectors,resid,&available);
        e->evalue[1]=saved_lambda;
        memcpy(e->evector[1]->value,saved_vector,sizeof(saved_vector));
        if(i!=LIS_BREAKDOWN || available!=1 || memcmp(saved,vectors,sizeof(saved)))goto done;
    }
#ifdef LIS_TEST_OOM
    /* Every export allocation (selection array and two work vectors).
     * The committed modes and all output arrays must survive failure. */
    {
        size_t fail_at,calls,live=lis_test_oom_live();
        double saved_values[2],saved_residuals[2];
        LIS_INT err;
        memcpy(saved_values,values,sizeof(saved_values));
        memcpy(saved_residuals,resid,sizeof(saved_residuals));
        for(fail_at=1;fail_at<=64;fail_at++)
        {
            lis_test_oom_begin(fail_at);
            err=lis_gesolve_matrix_session_export_metric_real64(s,K,G,2,6,7,
                LIS_GESOLVE_EXPORT_POSITIVE|LIS_GESOLVE_EXPORT_ASCENDING,
                1e-6,0,LIS_GESOLVE_METRIC_A,1e-6,1,
                values,vectors,resid,&available);
            calls=lis_test_oom_calls();
            lis_test_oom_end();
            if(lis_test_oom_live()!=live ||
               lis_gesolve_matrix_session_get_nev(s,&nev) || nev!=2)
                goto done;
            if(err && (memcmp(saved,vectors,sizeof(saved)) ||
                       memcmp(saved_values,values,sizeof(saved_values)) ||
                       memcmp(saved_residuals,resid,sizeof(saved_residuals))))
                goto done;
            if(calls<fail_at)
            {
                if(err)goto done;
                break;
            }
        }
        if(fail_at>64)goto done;
    }
#endif
    /* Mutate the explicitly supplied physical operator: stored results
     * must not pass re-certification of the changed pencil. */
    for(i=0;i<6;i++)K->value[i]*=2;
    if(lis_matrix_mark_values_changed(K) ||
       lis_gesolve_matrix_session_export_certified_real64(s,K,G,2,6,7,
          LIS_GESOLVE_EXPORT_POSITIVE,1e-6,0,values,vectors,resid,&available)!=LIS_BREAKDOWN ||
       available!=0 || memcmp(saved,vectors,sizeof(saved)))goto done;
    c.shift=0;
    if(lis_gesolve_matrix_session_configure_krylov(s,&c)!=LIS_ERR_ILL_ARG ||
       lis_gesolve_matrix_session_get_nev(s,&nev) || nev!=2)goto done;
    failed=0;
done:
    lis_gesolve_matrix_session_destroy(s);
    if(G)lis_matrix_destroy(G);
    if(K)lis_matrix_destroy(K);
    printf("TYPED_KRYLOV_BUCKLING %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

/* Explicit array seed overrides the default all-ones initialization
 * for exactly one solve, including failures that replace the esolver. */
static int check_real64_seed_override(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    ROW_CONTEXT ctx={4,-1,0,0};
    LIS_MATRIX A=NULL,B=NULL;
    LIS_GESOLVE_MATRIX_SESSION s=NULL;
    LIS_ESOLVER e=NULL;
    LIS_GESOLVE_SESSION_REPORT report;
    const double seed[4]={0,0,0,1};
    const double zero[4]={0,0,0,0};
    const double bad[4]={0,NAN,0,1};
    double lambda,phi[4];
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))
        return 0;
    ctx.scale=1;
    if(make_user(&ctx,&A) || make_identity(4,&B) ||
       lis_gesolve_matrix_session_create(&s) ||
       lis_gesolve_matrix_session_get_esolver(s,&e) ||
       lis_esolver_set_option("-e gpi -emaxiter 300 -etol 1e-10 -eprint none",e) ||
       !e->options[LIS_EOPTIONS_INITGUESS_ONES])
        goto done;
    if(lis_gesolve_matrix_session_solve_real64(s,A,B,seed,4,NULL,NULL) ||
       lis_gesolve_matrix_session_get_report(s,&report) ||
       !report.iterations_available || report.iterations!=1 ||
       lis_gesolve_matrix_session_get_eigenpair_real64(s,0,&lambda,phi,4) ||
       fabs(lambda-5)>1e-8 ||
       fabs(phi[0])+fabs(phi[1])+fabs(phi[2])>1e-8 ||
       fabs(phi[3])<1e-8 ||
       lis_gesolve_matrix_session_get_esolver(s,&e) ||
       !e->options[LIS_EOPTIONS_INITGUESS_ONES])
        goto done;
    /* Import failure must not change the last successful report. */
    if(lis_gesolve_matrix_session_solve_real64(s,A,B,bad,4,NULL,NULL)!=LIS_ERR_ILL_ARG ||
       lis_gesolve_matrix_session_get_report(s,&report) ||
       !report.results_committed || report.iterations!=1)
        goto done;
    /* A zero start fails numerically; retirement must restore the option. */
    if(lis_gesolve_matrix_session_solve_real64(s,A,B,zero,4,NULL,NULL)==LIS_SUCCESS ||
       lis_gesolve_matrix_session_get_esolver(s,&e) ||
       !e->options[LIS_EOPTIONS_INITGUESS_ONES])
        goto done;
    if(lis_gesolve_matrix_session_solve_real64(s,A,B,NULL,4,NULL,NULL) ||
       lis_gesolve_matrix_session_get_report(s,&report) ||
       !report.iterations_available || report.iterations<=1 ||
       lis_gesolve_matrix_session_get_esolver(s,&e) ||
       !e->options[LIS_EOPTIONS_INITGUESS_ONES])
        goto done;
    /* Explicit false remains false, too. */
    e->options[LIS_EOPTIONS_INITGUESS_ONES]=LIS_FALSE;
    if(lis_gesolve_matrix_session_solve_real64(s,A,B,seed,4,NULL,NULL) ||
       lis_gesolve_matrix_session_get_report(s,&report) || report.iterations!=1 ||
       lis_gesolve_matrix_session_get_esolver(s,&e) ||
       e->options[LIS_EOPTIONS_INITGUESS_ONES])
        goto done;
    failed=0;
done:
    lis_gesolve_matrix_session_destroy(s);
    if(B) lis_matrix_destroy(B);
    if(A) lis_matrix_destroy(A);
    printf("EXPLICIT_REAL64_SEED %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

static int check_metric_frequency(void)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
    return 0;
#else
    LIS_MATRIX K=NULL,M=NULL;
    LIS_GESOLVE_MATRIX_SESSION s=NULL;
    LIS_GESOLVE_KRYLOV_CONFIG c={0};
    const double diagonal[6]={3,3,5,6,7,8};
    const double mass[6]={2,2,1,1,1,1};
    const double seed[6]={1,2,3,4,5,6};
    double lambda[2],phi[12],resid[2],dot=0,norm[2]={0,0};
    LIS_INT i,available;
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))
        return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&K) ||
       lis_matrix_create(LIS_COMM_WORLD,&M) ||
       lis_matrix_set_size(K,0,6) || lis_matrix_set_size(M,0,6))
        goto done;
    for(i=0;i<6;i++)
    {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)diagonal[i],K) ||
           lis_matrix_set_value(LIS_INS_VALUE,i,i,(LIS_SCALAR)mass[i],M))
            goto done;
    }
    if(lis_matrix_set_value(LIS_INS_VALUE,0,1,(LIS_SCALAR)-1,K) ||
       lis_matrix_set_value(LIS_INS_VALUE,1,0,(LIS_SCALAR)-1,K) ||
       lis_matrix_set_type(K,LIS_MATRIX_CSR) || lis_matrix_assemble(K) ||
       lis_matrix_set_type(M,LIS_MATRIX_CSR) || lis_matrix_assemble(M) ||
       lis_gesolve_matrix_session_create(&s))
        goto done;
    c.struct_size=sizeof(c);
    c.version=LIS_GESOLVE_KRYLOV_CONFIG_VERSION;
    c.transform=LIS_EIGEN_TRANSFORM_SHIFT_INVERT;
    c.nev=2;c.ncv=4;c.maxiter=700;
    c.shift=0;c.tolerance=1e-8;c.inner_tolerance=1e-10;
    c.hard_locking=1;c.which="LM";
    c.linear_options="-i cg -p none -tol 1e-13 -maxiter 100 -scale none";
    if(lis_gesolve_matrix_session_configure_krylov(s,&c) ||
       lis_gesolve_matrix_session_solve_real64(s,K,M,seed,6,NULL,NULL) ||
       lis_gesolve_matrix_session_export_metric_real64(s,K,M,2,6,6,
           LIS_GESOLVE_EXPORT_ASCENDING,1e-6,0,LIS_GESOLVE_METRIC_B,
           1e-6,1,lambda,phi,resid,&available))
        goto done;
    for(i=0;i<6;i++)
    {
        dot+=mass[i]*phi[i]*phi[6+i];
        norm[0]+=mass[i]*phi[i]*phi[i];
        norm[1]+=mass[i]*phi[6+i]*phi[6+i];
    }
    if(available!=2 || fabs(lambda[0]-1)>1e-5 || fabs(lambda[1]-2)>1e-5 ||
       fabs(dot)>1e-6 || fabs(norm[0]-1)>1e-6 || fabs(norm[1]-1)>1e-6)
        goto done;
    failed=0;
done:
    lis_gesolve_matrix_session_destroy(s);
    if(M)lis_matrix_destroy(M);
    if(K)lis_matrix_destroy(K);
    printf("METRIC_FREQUENCY %s\n",failed?"FAIL":"PASS");
    return failed;
#endif
}

int main(int argc,char **argv)
{
    ROW_CONTEXT ctx={6,-1,0,0},bctx={6,-1,0,0};
    LIS_MATRIX A=NULL,B=NULL,C=NULL;
    LIS_VECTOR x=NULL,out=NULL,kept=NULL;
    LIS_GESOLVE_MATRIX_SESSION session=NULL;
    LIS_ESOLVER e=NULL;
    LIS_GESOLVE_SESSION_REPORT report;
    LIS_SCALAR lambda,oldvalue;
    LIS_INT err,pa=-123,pb=-456,nev=0;
    int failed=1;
    ctx.scale=(LIS_REAL)1;
    bctx.scale=(LIS_REAL)0.5;
    if(lis_initialize(&argc,&argv))return 1;
    if(check_real64_seed_override()){lis_finalize();return 1;}
    if(check_typed_krylov_buckling() || check_metric_frequency())
    {
        lis_finalize();
        return 1;
    }
    err=make_user(&ctx,&A);if(err)goto done;
    err=make_identity(ctx.n,&B);if(err)goto done;
    err=lis_vector_duplicate(B,&x);if(err)goto done;
    err=lis_vector_duplicate(B,&out);if(err)goto done;
    err=lis_vector_duplicate(B,&kept);if(err)goto done;
    err=lis_gesolve_matrix_session_create(&session);if(err)goto done;
    if(lis_gesolve_matrix_session_get_report(session,&report)==LIS_SUCCESS)goto done;
    err=lis_gesolve_matrix_session_get_esolver(session,&e);if(err)goto done;
    err=lis_esolver_set_option(
        "-e gii -emaxiter 300 -etol 1e-8 -eprint none",e);
    if(err)goto done;
    err=lis_vector_set_all((LIS_SCALAR)1,x);if(err)goto done;
    err=lis_gesolve_matrix_session_solve(session,A,B,x,&pa,&pb);
    if(err || pa!=LIS_MATRIX_POLICY_CACHED_CSR ||
       pb!=LIS_MATRIX_POLICY_DIRECT)goto done;
    err=lis_gesolve_matrix_session_get_nev(session,&nev);
    if(err || nev!=1)goto done;
    err=lis_gesolve_matrix_session_get_eigenpair(
        session,0,&lambda,kept);
    if(err)goto done;
    if(lis_gesolve_matrix_session_get_report(session,&report) ||
       report.version!=LIS_GESOLVE_SESSION_REPORT_VERSION ||
       report.struct_size!=sizeof(report) ||
       report.stage!=LIS_GESOLVE_STAGE_COMPLETE ||
       report.return_code!=LIS_SUCCESS || !report.solver_called ||
       !report.results_committed || report.computed_nev!=1)
        goto done;
    if(lis_gesolve_matrix_session_get_report_ex(session,&report,
          LIS_GESOLVE_SESSION_REPORT_V1_SIZE-1)!=LIS_ERR_ILL_ARG)
        goto done;
    if(lis_gesolve_matrix_session_solve(session,NULL,B,x,NULL,NULL)!=LIS_ERR_ILL_ARG ||
       lis_gesolve_matrix_session_get_report(session,&report) ||
       report.stage!=LIS_GESOLVE_STAGE_VALIDATE || report.solver_called ||
       report.iterations_available || report.results_committed ||
       lis_gesolve_matrix_session_get_nev(session,&nev) || nev!=1)
        goto done;
    memcpy(&oldvalue,&lambda,sizeof(lambda));
    err=lis_gesolve_matrix_session_get_eigenpair(
        session,-1,&lambda,out);
    if(err==LIS_SUCCESS)goto done;

    /* Structural and value changes must not expose dangling CSR pointers. */
    ctx.scale=(LIS_REAL)2;
    ctx.dense=1;
    err=lis_matrix_mark_values_changed(A);if(err)goto done;
    err=lis_vector_set_all((LIS_SCALAR)1,x);if(err)goto done;
    err=lis_gesolve_matrix_session_solve(session,A,B,x,&pa,&pb);
    if(err || pa!=LIS_MATRIX_POLICY_CACHED_CSR)goto done;
    err=lis_gesolve_matrix_session_get_nev(session,&nev);
    if(err || nev!=1)goto done;

    /* B-side USER callback failure must invalidate BOTH caches/results
     * after successfully preparing the A-side cache. */
    err=make_user(&bctx,&C);if(err)goto done;
    err=lis_vector_set_all((LIS_SCALAR)1,x);if(err)goto done;
    err=lis_gesolve_matrix_session_solve(session,A,C,x,&pa,&pb);
    if(err || pa!=LIS_MATRIX_POLICY_CACHED_CSR ||
       pb!=LIS_MATRIX_POLICY_CACHED_CSR)goto done;
    bctx.fail_row=1;
    err=lis_matrix_mark_values_changed(C);if(err)goto done;
    pa=101;pb=202;
    err=lis_gesolve_matrix_session_solve(session,A,C,x,&pa,&pb);
    if(err==LIS_SUCCESS || pa!=101 || pb!=202)goto done;
    if(lis_gesolve_matrix_session_get_report(session,&report) ||
       report.stage!=LIS_GESOLVE_STAGE_PREPARE_B ||
       report.return_code!=err || report.solver_called ||
       report.results_committed || report.computed_nev!=0)
        goto done;
    if(lis_gesolve_matrix_session_get_nev(session,&nev)==LIS_SUCCESS)
        goto done;
    bctx.fail_row=-1;
    err=lis_vector_set_all((LIS_SCALAR)1,x);if(err)goto done;
    err=lis_gesolve_matrix_session_solve(session,A,C,x,&pa,&pb);
    if(err)goto done;

    /* Failure inside the actual eigensolver must survive its retirement. */
    err=lis_gesolve_matrix_session_get_esolver(session,&e);
    if(err)goto done;
    e->options[LIS_EOPTIONS_ESOLVER]=0;
    err=lis_gesolve_matrix_session_solve(session,A,B,x,NULL,NULL);
    if(err==LIS_SUCCESS ||
       lis_gesolve_matrix_session_get_report(session,&report) ||
       report.stage!=LIS_GESOLVE_STAGE_SOLVE ||
       !report.solver_called || report.return_code!=err ||
       report.solver_api_return!=err || report.iterations_available ||
       report.results_committed)
        goto done;

    /* Subspace mode: publish a genuinely indexed collection rather than
     * treating every generalized eigensolver as single-pair only. */
    err=lis_gesolve_matrix_session_get_esolver(session,&e);
    if(err)goto done;
    err=lis_esolver_set_option(
        "-e gsi -ss 3 -nev 2 -emaxiter 400 -etol 1e-7 -eprint none",e);
    if(err)goto done;
    err=lis_vector_set_all((LIS_SCALAR)1,x);if(err)goto done;
    err=lis_gesolve_matrix_session_solve(session,A,B,x,&pa,&pb);
    if(err)goto done;
    err=lis_gesolve_matrix_session_get_nev(session,&nev);
    if(err || nev<2)goto done;
    err=lis_gesolve_matrix_session_get_eigenpair(
        session,1,&lambda,out);
    if(err)goto done;

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE)
    if(sizeof(LIS_SCALAR)==sizeof(double))
    {
        double seed[6]={1,1,1,1,1,1}, values[6], bad[6]={1,1,NAN,1,1,1};
        double eigenvalue=-99, saved[6];
        LIS_INT i;
        /* Test indexed export from existing subspace results. */
        if(lis_gesolve_matrix_session_get_eigenpair_real64(
            session,1,&eigenvalue,values,6) ||
           fabs(eigenvalue-(double)lambda)>1e-12)goto done;
        for(i=0;i<6;i++)if(fabs(values[i]-(double)out->value[i])>1e-12)goto done;
        memcpy(saved,values,sizeof(saved));eigenvalue=-99;
        if(lis_gesolve_matrix_session_get_eigenpair_real64(
             session,-1,&eigenvalue,values,6)!=LIS_ERR_ILL_ARG ||
           eigenvalue!=-99 || memcmp(saved,values,sizeof(saved)))goto done;
        if(lis_gesolve_matrix_session_solve_real64(
             session,A,B,bad,6,NULL,NULL)!=LIS_ERR_ILL_ARG ||
           lis_gesolve_matrix_session_get_nev(session,&nev) || nev<2)goto done;
        if(lis_gesolve_matrix_session_solve_real64(
             session,A,B,seed,6,NULL,NULL) ||
           lis_gesolve_matrix_session_get_eigenpair_real64(
             session,0,&eigenvalue,values,6))goto done;
        for(i=0;i<6;i++)if(seed[i]!=1)goto done;
        /* Repeated array solve retires the previous owned seed. */
        if(lis_gesolve_matrix_session_solve_real64(
             session,A,B,NULL,6,NULL,NULL) ||
           lis_gesolve_matrix_session_get_eigenpair_real64(
             session,0,&eigenvalue,values,6))goto done;
    }
#endif
    err=lis_gesolve_matrix_session_reset(session);if(err)goto done;
    if(lis_gesolve_matrix_session_get_report(session,&report)==LIS_SUCCESS)goto done;
    if(lis_gesolve_matrix_session_get_nev(session,&nev)==LIS_SUCCESS)
        goto done;
    /* Caller-owned eigenvector remains valid after reset. */
    if(kept->value==NULL || kept->n!=ctx.n)goto done;
    failed=0;
done:
    printf("GENERIC_PAIR_SESSION=%s\n",failed?"FAIL":"PASS");
    if(session)lis_gesolve_matrix_session_destroy(session);
    if(kept)lis_vector_destroy(kept);
    if(out)lis_vector_destroy(out);
    if(x)lis_vector_destroy(x);
    if(C)lis_matrix_destroy(C);
    if(B)lis_matrix_destroy(B);
    if(A)lis_matrix_destroy(A);
    lis_finalize();
    return failed;
}
