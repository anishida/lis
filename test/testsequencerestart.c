/* lis_solve_sequence(): -sequence_residual_restarts and -sequence_backward_error. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "lis.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
int main(void) { puts("SKIP: needs a serial real FP64 build");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)

/* The solver gave up: iteration limit or stagnation. */
#define GAVE_UP(q) ((q).s->retcode==LIS_MAXITER || (q).s->retcode==LIS_BREAKDOWN)

/* Bending of a clamped beam: the sum of (x[i-2]-2*x[i-1]+x[i])^2. The condition
 * number grows with n^4. */
static LIS_MATRIX beam(int n)
{
    static const double w[3]={1,-2,1};
    LIS_MATRIX A=NULL;
    int i,k,l;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n))goto fail;
    for(i=0;i<n;i++)for(k=0;k<3;k++)for(l=0;l<3;l++)
        if(i+k>=2 && i+l>=2 && lis_matrix_set_value(LIS_ADD_VALUE,i+k-2,i+l-2,w[k]*w[l],A))goto fail;
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A))goto fail;
    return A;
fail:
    if(A)lis_matrix_destroy(A);
    return NULL;
}

typedef struct { LIS_MATRIX A;LIS_VECTOR b,x,r;LIS_SOLVER s;LIS_SEQUENCE_DIAGNOSTICS d; } problem;
static void problem_free(problem *q)
{
    if(q->s)lis_solver_destroy(q->s);
    if(q->b)lis_vector_destroy(q->b);
    if(q->x)lis_vector_destroy(q->x);
    if(q->r)lis_vector_destroy(q->r);
    if(q->A)lis_matrix_destroy(q->A);
}
static int problem_create(problem *q,int n)
{
    memset(q,0,sizeof(*q));
    return (q->A=beam(n)) && !lis_vector_duplicate(q->A,&q->b) && !lis_vector_duplicate(q->A,&q->x) &&
        !lis_vector_duplicate(q->A,&q->r);
}
/* New solver, x=start. The diagnostics must describe the x that is returned. */
static int solve(problem *q,double start,const char *common,const char *extra)
{
    LIS_REAL rn,bn;
    char text[256];
    if(q->s)lis_solver_destroy(q->s);
    q->s=NULL;
    snprintf(text,sizeof(text),"%s %s",common,extra);
    return !lis_solver_create(&q->s) && !lis_solver_set_option(text,q->s) &&
        !lis_vector_set_all(start,q->x) && !lis_solve_sequence(q->A,q->b,q->x,q->s) &&
        !lis_solver_get_sequence_diagnostics(q->s,&q->d) && q->d.true_residual_valid &&
        q->d.final_retcode==q->s->retcode &&
        !lis_matvec(q->A,q->x,q->r) && !lis_vector_xpay(q->b,-1.0,q->r) &&
        !lis_vector_nrm2(q->r,&rn) && !lis_vector_nrm2(q->b,&bn) &&
        fabs(rn/bn-q->d.true_relative_residual)<=1e-3*rn/bn;
}
static double backward_error(problem *q)
{
    LIS_REAL rn,xn,bn,an;
    if(lis_vector_nrmi(q->r,&rn) || lis_vector_nrmi(q->x,&xn) || lis_vector_nrmi(q->b,&bn) ||
       lis_matrix_get_inf_norm(q->A,&an))return -1;
    return rn/(an*xn+bn);
}

/* A translation strains only the clamp, so 1e-13 can be reached, but after
 * thousands of iterations the recursive residual is too optimistic. */
static int check_restart(void)
{
    static const char *pc[]={"jacobi","ssor"};
    problem q;
    char text[160];
    int i,k,ok=0;
    CHECK(problem_create(&q,500));
    CHECK(!lis_vector_set_all(1.0,q.x) && !lis_matvec(q.A,q.x,q.b));
    for(i=0;i<2;i++)
    {
        double tol=1e-13,plain=0;
        LIS_INT iter=0;
        for(k=0;k<4;k++,tol/=2)
        {
            snprintf(text,sizeof(text),"-i cg -p %s -tol %.3e -conv_cond nrm2_b -maxiter 90000",pc[i],tol);
            CHECK(solve(&q,0,text,""));
            if(q.s->retcode)break;
        }
        CHECK(GAVE_UP(q) && q.d.true_relative_residual>tol);
        CHECK(q.d.attempts==1 && q.d.retries==0);
        plain=q.d.true_relative_residual;
        iter=q.s->iter;
        CHECK(solve(&q,0,text,"-sequence_residual_restarts 5"));
        printf("%s: %.2e after %d, with restarts %.2e after %d iterations\n",pc[i],plain,(int)iter,
            (double)q.d.true_relative_residual,(int)q.s->iter);
        CHECK(!q.s->retcode && q.d.true_relative_residual<=tol);
        CHECK(q.d.first_retcode && q.d.attempts>1 && q.d.retries==q.d.attempts-1);
        CHECK(!q.d.precon_rebuilds && q.s->iter>iter && q.s->iter<iter+iter/2);
        /* One solver, maxiter for all passes. */
        snprintf(text,sizeof(text),"-i cg -p %s -tol %.3e -conv_cond nrm2_b -maxiter %d",pc[i],tol,(int)iter);
        CHECK(solve(&q,0,text,"-sequence_residual_restarts 5"));
        CHECK(q.d.attempts==1 && GAVE_UP(q));
    }
    /* No restart if the first pass did not gain two digits. */
    CHECK(solve(&q,0,"-i cg -p jacobi -tol 1e-13 -conv_cond nrm2_b -maxiter 5","-sequence_residual_restarts 5"));
    CHECK(q.d.attempts==1 && GAVE_UP(q));
    /* A converged solve is the same with the options. */
    CHECK(solve(&q,0,"-i cg -p ssor -tol 1e-8 -conv_cond nrm2_b -maxiter 90000",""));
    {
        LIS_INT iter=q.s->iter;
        LIS_REAL res=q.d.true_residual;
        CHECK(!q.s->retcode);
        CHECK(solve(&q,0,"-i cg -p ssor -tol 1e-8 -conv_cond nrm2_b -maxiter 90000",
            "-sequence_residual_restarts 5 -sequence_backward_error 1e-15"));
        CHECK(!q.s->retcode && q.s->iter==iter && q.d.attempts==1);
        CHECK(q.d.true_residual==res);
    }
    ok=1;
done:
    problem_free(&q);
    return ok;
}

/* A tip load bends the beam: ||A||*||x|| is 1e6 times ||b||, and no x in double
 * precision gives a relative residual of 1e-12. */
static int check_backward_error(void)
{
    static const char *conv[]={"nrm2_b","nrm2_r"};
    problem q;
    char text[160];
    int i,ok=0;
    CHECK(problem_create(&q,60));
    CHECK(!lis_vector_set_value(LIS_INS_VALUE,59,1.0,q.b));
    for(i=0;i<2;i++)
    {
        double eta,rel;
        snprintf(text,sizeof(text),"-i cg -p jacobi -tol 1e-12 -maxiter 5000 -conv_cond %s",conv[i]);
        CHECK(solve(&q,0,text,""));
        CHECK(GAVE_UP(q));
        rel=q.d.true_relative_residual;
        eta=backward_error(&q);
        printf("%s: relative residual %.2e, backward error %.2e\n",conv[i],rel,eta);
        CHECK(eta>0 && eta<1e-14 && rel>1e-12);
        /* The residual that is reported stays the relative one. */
        CHECK(solve(&q,0,text,"-sequence_backward_error 1e-14"));
        CHECK(!q.s->retcode && q.d.attempts==1 && q.s->resid>1e-12);
        CHECK(solve(&q,0,text,"-sequence_backward_error 1e-25"));
        CHECK(GAVE_UP(q));
        /* Restarts stop at the limit of the precision and never return a worse x. */
        CHECK(solve(&q,0,text,"-sequence_residual_restarts 50"));
        CHECK(GAVE_UP(q) && q.d.attempts<10 && q.d.true_relative_residual<=10*rel);
        CHECK(solve(&q,0,text,"-sequence_residual_restarts 50 -sequence_backward_error 1e-14"));
        CHECK(!q.s->retcode && q.d.attempts==1);
    }
    /* An unfinished solve is not accepted. */
    CHECK(solve(&q,0,"-i cg -p jacobi -tol 1e-12 -maxiter 20","-sequence_backward_error 1e-14"));
    CHECK(GAVE_UP(q));
    ok=1;
done:
    problem_free(&q);
    return ok;
}

/* A good initial guess: nrm2_r asks for tol times its residual, which is out of
 * reach here, nrm2_b for tol times ||b||. */
static int check_warm_start(void)
{
    problem q;
    int ok=0;
    CHECK(problem_create(&q,200));
    CHECK(!lis_vector_set_all(1.0,q.x) && !lis_matvec(q.A,q.x,q.b));
    CHECK(solve(&q,1+1e-9,"-i cg -p jacobi -tol 1e-10 -maxiter 20000 -initx_zeros false","-conv_cond nrm2_b"));
    CHECK(!q.s->retcode && q.d.initial_warm_start_kept);
    CHECK(solve(&q,1+1e-9,"-i cg -p jacobi -tol 1e-10 -maxiter 20000 -initx_zeros false","-conv_cond nrm2_r"));
    CHECK(GAVE_UP(q) && q.d.true_relative_residual<1e-10);
    CHECK(solve(&q,1+1e-9,"-i cg -p jacobi -tol 1e-10 -maxiter 20000 -initx_zeros false -conv_cond nrm2_r",
        "-sequence_backward_error 1e-14"));
    CHECK(!q.s->retcode);
    ok=1;
done:
    problem_free(&q);
    return ok;
}

static int diagonal_create(problem *q,int n,const double *diag)
{
    int i;
    if(lis_matrix_create(LIS_COMM_WORLD,&q->A) || lis_matrix_set_size(q->A,0,n))return 0;
    for(i=0;i<n;i++)
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,diag[i],q->A))return 0;
    return !lis_matrix_set_type(q->A,LIS_MATRIX_CSR) && !lis_matrix_assemble(q->A) &&
        !lis_vector_duplicate(q->A,&q->b) && !lis_vector_duplicate(q->A,&q->x) &&
        !lis_vector_duplicate(q->A,&q->r);
}

/* Neither adjacent double for 3/47 gives an exact product with 47. */
static int check_rollback(void)
{
    problem q={0};
    const char *opts="-i cg -p none -maxiter 20 -conv_cond nrm2_b -tol 1e-20";
    const double diag[]={47};
    LIS_REAL x,res;
    LIS_INT status;
    int ok=0;
    CHECK(diagonal_create(&q,1,diag) && !lis_vector_set_all(3,q.b));
    CHECK(solve(&q,0,opts,"") && GAVE_UP(q));
    x=q.x->value[0];
    res=q.s->resid;
    status=q.s->retcode;
    CHECK(solve(&q,0,opts,"-sequence_residual_restarts 1"));
    CHECK(q.d.attempts==2 && q.d.retries==1);
    CHECK(q.x->value[0]==x && q.s->resid==res && q.d.final_retcode==status);
    CHECK(!q.d.last_warm_start_kept && q.s->sequence_initial_residual==3);
    ok=1;
done:
    problem_free(&q);
    return ok;
}

/* One CG step gives ||x|| ~= 6.7e109 and ||r|| ~= 3.3e99.
 * The unused first diagonal makes ||A||*||x|| overflow, but eta ~= 5e-216. */
static int check_large_norms(void)
{
    problem q={0};
    const char *opts="-i cg -p none -maxiter 1 -conv_cond nrm2_b -tol 1e-12";
    int ok=0;
    const double diag[]={1e205,1e-10,2e-10};
    CHECK(diagonal_create(&q,3,diag));
    CHECK(!lis_vector_set_all(1e100,q.b) && !lis_vector_set_value(LIS_INS_VALUE,0,0,q.b));
    CHECK(solve(&q,0,opts,"-sequence_backward_error 1e-217"));
    CHECK(GAVE_UP(q) && q.d.true_relative_residual>0.3);
    CHECK(solve(&q,0,opts,"-sequence_backward_error 1e-215"));
    CHECK(q.s->retcode==LIS_SUCCESS && q.d.true_relative_residual>0.3);
    ok=1;
done:
    problem_free(&q);
    return ok;
}

static int check_options(void)
{
    LIS_SOLVER s=NULL;
    int ok=0;
    CHECK(!lis_solver_create(&s));
    CHECK(s->sequence_residual_restarts==0 && s->sequence_backward_error==0);
    CHECK(!lis_solver_set_option("-sequence_residual_restarts 3 -sequence_backward_error 1e-14",s));
    CHECK(s->sequence_residual_restarts==3 && s->sequence_backward_error==1e-14);
    CHECK(lis_solver_set_option("-sequence_residual_restarts -1",s));
    CHECK(lis_solver_set_option("-sequence_residual_restarts x",s));
    CHECK(lis_solver_set_option("-sequence_backward_error -1",s));
    CHECK(lis_solver_set_option("-sequence_backward_error 1",s));
    CHECK(lis_solver_set_option("-sequence_backward_error nan",s));
    CHECK(s->sequence_residual_restarts==3 && s->sequence_backward_error==1e-14);
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    return ok;
}

int main(int argc,char **argv)
{
    int ok;
    if(lis_initialize(&argc,&argv))return 1;
#ifdef _OPENMP
    omp_set_num_threads(1); /* small matrices, many iterations */
#endif
    ok=check_options();
    ok=check_rollback() && ok;
    ok=check_large_norms() && ok;
    ok=check_restart() && ok;
    ok=check_backward_error() && ok;
    ok=check_warm_start() && ok;
    lis_finalize();
    puts(ok?"PASS":"FAIL");
    return !ok;
}
#endif
