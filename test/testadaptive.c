#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "lis_adaptive.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG) || defined(_QUAD_PRECISION)
int main(void){return 77;}
#else
#define CHECK(e) do{if(!(e)){fprintf(stderr,"failed at %d: %s\n",__LINE__,#e);goto done;}}while(0)

static int run(int flags,int bench)
{
    const int N=bench?20011:601;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    lis_adaptive_session *s=NULL;
    lis_adaptive_report r;
    int i,k,step,rc,ok=0;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    CHECK(!lis_matrix_set_size(A,0,N));
    for(i=0;i<N;i++){
        int row=i*137%N;
        CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row,2.2,A));
        if(i)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,(i-1)*137%N,-1,A));
        if(i+1<N)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,(i+1)*137%N,-1,A));
    }
    CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&exact));
    CHECK(lis_adaptive_create(LIS_ADAPT_OFFLOAD,&s)==LIS_ERR_ILL_ARG);
    CHECK(lis_adaptive_create(4096,&s)==LIS_ERR_ILL_ARG);
    CHECK(!lis_adaptive_create(flags,&s));
    for(step=0;step<(bench?6:4);step++){
        double start,ms;
        if(step==2){
            for(k=A->ptr[0];k<A->ptr[1];k++)if(A->index[k]==0)A->value[k]+=.1;
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        for(i=0;i<N;i++)exact->value[i]=sin(i*.7+step)+1;
        CHECK(!lis_matvec(A,exact,b));
        lis_vector_set_all(0,x);
        start=lis_wtime();
        rc=lis_adaptive_solve(s,A,b,x,1e-9,300,&r);
        ms=1000*(lis_wtime()-start);
        if(bench){
            printf("%d %d %d %d %d %.4g %.4f\n",flags,step,r.solver,r.iterations,
                   r.eliminated,r.relative_residual,ms);
            CHECK(!rc && r.relative_residual<=1e-9);
            continue;
        }
        printf("flags %d step %d solver %d iterations %d attempts %d eliminated %d residual %.3g device rows %d\n",
            flags,step,r.solver,r.iterations,r.attempts,r.eliminated,r.relative_residual,r.device_rows);
        CHECK(!rc && r.relative_residual<=1e-9 && r.reordered);
        CHECK(r.history_used==(step>0));
        CHECK(r.first_touch_threads>=1);
        CHECK((step && r.mixed_skipped) ||
              (r.mixed_accepted && r.mixed_residual<r.initial_residual));
        if(flags&LIS_ADAPT_CONDENSE)CHECK(r.eliminated==2 && r.condensation_reused==(step>0));
        if(flags&LIS_ADAPT_SPD)CHECK(r.solver==LIS_SOLVER_CG);
        else CHECK(r.solver==LIS_SOLVER_FGMRES && r.precon==LIS_PRECON_TYPE_ILUT);
        for(i=0;i<N;i++)CHECK(fabs(x->value[i]-exact->value[i])<1e-6);
    }
    if(bench){ok=1;goto done;}
    lis_vector_set_all(4,x);
    rc=lis_adaptive_solve(s,A,b,x,1e-18,1,&r); /* out of reach, even for an exact ILUT */
    CHECK((rc==LIS_MAXITER || rc==LIS_BREAKDOWN) && r.attempts>=2);
    for(i=0;i<N;i++)CHECK(x->value[i]==4);
    CHECK(lis_adaptive_solve(s,A,b,x,NAN,100,&r)==LIS_ERR_ILL_ARG);
    ok=1;
done:
    lis_adaptive_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(exact)lis_vector_destroy(exact);
    if(A)lis_matrix_destroy(A);
    return ok;
}

/* A singular endpoint prevents elimination. Changing only its diagonal
 * enables condensation, then another change disables it again. */
static int changing_block(void)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    lis_adaptive_session *s=NULL;
    lis_adaptive_report r;
    int i,k,step,ok=0;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    CHECK(!lis_matrix_set_size(A,0,4));
    for(i=0;i<4;i++){
        CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,3,A));
        if(i)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1,A));
        if(i<3)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1,A));
    }
    CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    CHECK(!lis_adaptive_create(LIS_ADAPT_CONDENSE|LIS_ADAPT_MIXED|LIS_ADAPT_HISTORY,&s));
    for(step=0;step<3;step++){
        for(k=0;k<A->ptr[1];k++)if(!A->index[k])A->value[k]=step==1?3:0;
        CHECK(!lis_matrix_mark_values_changed(A));
        lis_vector_set_all(1,b);lis_vector_set_all(0,x);
        CHECK(!lis_adaptive_solve(s,A,b,x,1e-10,30,&r));
        CHECK(r.eliminated==(step==1?2:0) && !r.history_used);
        CHECK(r.relative_residual<=1e-10);
        if(step!=1)CHECK(!r.mixed_accepted);
    }
    ok=1;
done:
    lis_adaptive_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);
    return ok;
}

/* Three coupled fields on a grid in scrambled order, optionally unsymmetric
 * and with one internal unknown per node. MFAMG must survive the permutation
 * and the condensation, follow new values, and use good initial guesses. */
static int grid(int spd,int internal,int extra)
{
    enum { M=9 };
    const int bs=3+internal,nn=M*M*M,N=bs*nn;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL,z[3]={NULL};
    lis_adaptive_session *s=NULL;
    lis_adaptive_report r;
    lis_adaptive_tuning_report tuning;
    LIS_INT *node=malloc((size_t)N*sizeof(*node));
    int i,j,k,c,d,q,step,cold=0,ok=0;
    CHECK(node!=NULL);
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,N));
#define AT(n,c) ((bs*(n)+(c))*7%N)
    for(k=0;k<M;k++)for(j=0;j<M;j++)for(i=0;i<M;i++)for(c=0;c<bs;c++){
        int me=(k*M+j)*M+i,row=AT(me,c);
        int nb[6]={i?me-1:-1,i<M-1?me+1:-1,j?me-M:-1,j<M-1?me+M:-1,k?me-M*M:-1,k<M-1?me+M*M:-1};
        double diag=.01;
        node[row]=me;
        if(c<3)for(d=0;d<6;d++)if(nb[d]>=0){
            double v=spd?1.:d%2?.9:1.1;
            CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,AT(nb[d],c),-v,A));diag+=1;
        }
        if(internal){   /* tied to the three fields, which are coupled too: no fill */
            if(c<3){
                CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,AT(me,3),-1.,A));diag+=1;
                for(d=0;d<3;d++)if(d!=c)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,AT(me,d),-.01,A));
            }
            else {for(d=0;d<3;d++)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,AT(me,d),-1.,A));diag=3;}
        }
        CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row,diag,A));
    }
    CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&exact));
    for(q=0;q<3;q++){
        CHECK(!lis_vector_duplicate(A,&z[q]) && !lis_vector_set_all(0,z[q]));
        for(i=0;i<nn;i++)z[q]->value[AT(i,q)]=1;
        if(internal)for(i=0;i<nn;i++)z[q]->value[AT(i,3)]=1./3;
    }
#undef AT
    CHECK(!lis_adaptive_create(LIS_ADAPT_ORDER|LIS_ADAPT_HISTORY|(spd?LIS_ADAPT_SPD:0)|
                               (internal?LIS_ADAPT_CONDENSE:0)|extra,&s));
    CHECK(lis_adaptive_set_mfamg(s,17,z,3,node)==LIS_ERR_ILL_ARG);
    CHECK(!lis_adaptive_set_mfamg(s,3,z,3,node));
    for(step=0;step<4;step++){
        if(step==1){
            if(extra&LIS_ADAPT_MFAMG_LOCAL){
                /* Local diagonal change, preserves SPD and the CSR pattern. */
                for(i=A->ptr[0];i<A->ptr[1];i++)if(A->index[i]==0)A->value[i]+=.01;
            }else for(i=0;i<A->nnz;i++)A->value[i]*=1.5;
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        for(i=0;i<N;i++)exact->value[i]=sin(i*.7+(step<2?step:1))+1;
        CHECK(!lis_matvec(A,exact,b));
        if(step<2)lis_vector_set_all(0,x);
        if(step==2)for(i=0;i<N;i++)x->value[i]=exact->value[i]+1e-4*cos(3.*i);
        CHECK(!lis_adaptive_solve(s,A,b,x,1e-8,200,&r) && r.relative_residual<=1e-8);
        CHECK(!lis_adaptive_get_tuning(s,&tuning));
        if((extra&LIS_ADAPT_MFAMG_FEEDBACK) && step<2){
            CHECK(tuning.mfamg_attempts==1 && tuning.mfamg_age==step);
            printf("adaptive feedback spd %d internal %d step %d age %d\n",
                spd,internal,step,(int)tuning.mfamg_age);
        }
        printf("grid spd %d internal %d step %d solver %d precon %d iterations %d eliminated %d\n",
               spd,internal,step,(int)r.solver,(int)r.precon,(int)r.iterations,(int)r.eliminated);
        if(step==3){
            CHECK(!r.solver && !r.attempts);
            if(extra&LIS_ADAPT_EARLY_EXIT)
                CHECK(!r.eliminated && !r.reordered && !r.history_used);
            else CHECK(r.eliminated==(internal?nn:0));
            break;  /* x is already good enough */
        }
        if(step==2 && (extra&LIS_ADAPT_PREDICT) && !r.attempts){
            CHECK(tuning.prediction_used && r.relative_residual<=1e-8);continue;
        }
        CHECK(r.eliminated==(internal?nn:0));
        CHECK(r.precon==LIS_PRECON_TYPE_MFAMG && r.attempts==1 && r.iterations<12);
        if(step==1)cold=r.iterations;
        if(step==2)CHECK(4*r.iterations<=3*cold && r.relative_residual>1e-10);
    }
    CHECK(!lis_adaptive_set_mfamg(s,0,NULL,0,NULL));
    lis_vector_set_all(0,x);
    CHECK(!lis_adaptive_solve(s,A,b,x,1e-8,400,&r) && r.precon!=LIS_PRECON_TYPE_MFAMG);
    /* All fallbacks together cost no more than the first attempt may. */
    lis_vector_set_all(0,x);
    CHECK(lis_adaptive_solve(s,A,b,x,1e-18,2,&r) && r.attempts>=2 && r.iterations<=4+r.attempts);
    ok=1;
done:
    lis_adaptive_destroy(s);
    for(q=0;q<3;q++)if(z[q])lis_vector_destroy(z[q]);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(exact)lis_vector_destroy(exact);
    if(A)lis_matrix_destroy(A);
    free(node);
    return ok;
}

/* An already certified full-system guess must return before even a first
 * condensation, permutation or mixed correction. An insufficient nonzero
 * guess must still solve normally; zero RHS uses the absolute residual. */
static int early_guess(void)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    lis_adaptive_session *s=NULL;
    lis_adaptive_report r;
    int i,ok=0;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,4));
    for(i=0;i<4;i++){
        CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,3,A));
        if(i)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1,A));
        if(i<3)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1,A));
    }
    CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
          !lis_vector_duplicate(A,&exact));
    CHECK(!lis_adaptive_create(LIS_ADAPT_SPD|LIS_ADAPT_CONDENSE|LIS_ADAPT_ORDER|
          LIS_ADAPT_MIXED|LIS_ADAPT_HISTORY|LIS_ADAPT_EARLY_EXIT,&s));
    for(i=0;i<4;i++)exact->value[i]=i+1.;
    CHECK(!lis_matvec(A,exact,b) && !lis_vector_copy(exact,x));
    CHECK(!lis_adaptive_solve(s,A,b,x,1e-10,30,&r));
    CHECK(!r.attempts && !r.solver && !r.eliminated && !r.reordered &&
          !r.mixed_accepted && !r.history_used && r.relative_residual==0.);
    for(i=0;i<4;i++)CHECK(x->value[i]==exact->value[i]);
    /* Nonzero RHS and a guess that is far from the solution. */
    CHECK(!lis_vector_scale(.5,x));
    CHECK(!lis_adaptive_solve(s,A,b,x,1e-10,30,&r) && r.attempts &&
          r.relative_residual<=1e-10);
    /* Both zero: no setup and no attempt; then absolute residual with
     * an acceptable nonzero guess, which must be left unchanged. */
    CHECK(!lis_vector_set_all(0.,b) && !lis_vector_set_all(0.,x));
    CHECK(!lis_adaptive_solve(s,A,b,x,1e-10,30,&r) && !r.attempts &&
          r.relative_residual==0.);
    CHECK(!lis_vector_set_all(1e-13,x));
    CHECK(!lis_adaptive_solve(s,A,b,x,1e-10,30,&r) && !r.attempts &&
          r.relative_residual>0. && r.relative_residual<=1e-10);
    for(i=0;i<4;i++)CHECK(x->value[i]==1e-13);
    ok=1;
done:
    lis_adaptive_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(exact)lis_vector_destroy(exact);
    if(A)lis_matrix_destroy(A);
    return ok;
}

/* Full-system predictor: only certified solutions enter history. Test the
 * last vector and exact linear extrapolation, rejection, changed pattern,
 * and failure atomicity with condensation/permutation enabled. */
static int prediction(void)
{
    enum { N=101 };
    LIS_MATRIX A=NULL,B=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    lis_adaptive_session *s=NULL;
    lis_adaptive_report r;
    lis_adaptive_tuning_report t;
    int i,step,ok=0;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,N));
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&B) && !lis_matrix_set_size(B,0,N));
    for(i=0;i<N;i++){
        CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,3,A));
        CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,2,B));
        if(i)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1,A));
        if(i<N-1)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1,A));
    }
    CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    CHECK(!lis_matrix_set_type(B,LIS_MATRIX_CSR) && !lis_matrix_assemble(B));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&exact));
    CHECK(!lis_adaptive_create(LIS_ADAPT_SPD|LIS_ADAPT_CONDENSE|LIS_ADAPT_ORDER|
        LIS_ADAPT_EARLY_EXIT|LIS_ADAPT_PREDICT,&s));
    for(step=0;step<4;step++){
        for(i=0;i<N;i++)exact->value[i]=(i%7+1)*(step+1.);
        CHECK(!lis_matvec(A,exact,b));
        if(step<2)CHECK(!lis_vector_copy(exact,x));
        else CHECK(!lis_vector_set_all(0.,x));
        CHECK(!lis_adaptive_solve(s,A,b,x,1e-10,200,&r));
        CHECK(!lis_adaptive_get_tuning(s,&t) && r.relative_residual<=1e-10);
        if(step<2)CHECK(!t.prediction_trials && !t.prediction_used);
        else CHECK(t.prediction_trials==2 && t.prediction_used==2 && !r.attempts && !r.eliminated);
        for(i=0;i<N;i++)CHECK(fabs(x->value[i]-exact->value[i])<1e-8);
    }
    /* A sign reversal makes both saved guesses worse than zero. */
    CHECK(!lis_vector_scale(-1.,exact) && !lis_matvec(A,exact,b));
    CHECK(!lis_vector_set_all(0.,x) && !lis_adaptive_solve(s,A,b,x,1e-10,200,&r));
    CHECK(!lis_adaptive_get_tuning(s,&t) && t.prediction_trials==2 && !t.prediction_used && r.attempts);
    /* Same dimension but a changed sparsity pattern drops full history. */
    CHECK(!lis_matvec(B,exact,b) && !lis_vector_set_all(0.,x));
    CHECK(!lis_adaptive_solve(s,B,b,x,1e-10,200,&r));
    CHECK(!lis_adaptive_get_tuning(s,&t) && !t.prediction_trials && !t.prediction_used);
    /* Repeat the original structure: no saved history from B. */
    CHECK(!lis_matvec(A,exact,b) && !lis_vector_set_all(0.,x));
    CHECK(!lis_adaptive_solve(s,A,b,x,1e-10,200,&r));
    CHECK(!lis_adaptive_get_tuning(s,&t) && !t.prediction_trials);
    /* An accepted but inadequate prediction does not overwrite the caller
     * on exhaustion. The requested perturbation is not exactly linear. */
    for(i=0;i<N;i++)exact->value[i]+=0.01*sin(i*.7);
    CHECK(!lis_matvec(A,exact,b) && !lis_vector_set_all(4.,x));
    CHECK(lis_adaptive_solve(s,A,b,x,1e-18,1,&r)!=LIS_SUCCESS && r.iterations<=2);
    CHECK(!lis_adaptive_get_tuning(s,&t) && t.prediction_used==1);
    for(i=0;i<N;i++)CHECK(x->value[i]==4.);
    CHECK(!lis_vector_set_all(0.,x) && !lis_adaptive_solve(s,A,b,x,1e-10,200,&r));
    CHECK(!lis_adaptive_get_tuning(s,&t) && !t.prediction_trials);
    ok=1;
done:
    lis_adaptive_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(exact)lis_vector_destroy(exact);
    if(A)lis_matrix_destroy(A);
    if(B)lis_matrix_destroy(B);
    return ok;
}

/* Limited-fill profile must relax after repeated easy certified solves,
 * escalate on numerical failure, preserve x and restore the thread scope. */
static int ilutp_tuning(void)
{
    enum { N=101 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    lis_adaptive_session *s=NULL;
    lis_adaptive_report r;
    lis_adaptive_tuning_report t;
    int i,k,step,ok=0;
#ifdef _OPENMP
    int threads=omp_get_max_threads();
#endif
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,N));
    for(i=0;i<N;i++){
        CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i,3.,A));
        if(i)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.2,A));
        if(i<N-1)CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-.8,A));
    }
    CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&exact));
    CHECK(!lis_adaptive_create(LIS_ADAPT_ILUTP|LIS_ADAPT_HISTORY,&s));
    for(step=0;step<4;step++){
        for(k=0;k<A->nnz;k++)A->value[k]*=1.01;
        CHECK(!lis_matrix_mark_values_changed(A));
        for(i=0;i<N;i++)exact->value[i]=sin(i*.7+step)+1.;
        CHECK(!lis_matvec(A,exact,b) && !lis_vector_set_all(0.,x));
        CHECK(!lis_adaptive_solve(s,A,b,x,1e-9,100,&r));
        CHECK(!lis_adaptive_get_tuning(s,&t));
        printf("ILUTP step %d profile %d next %d iterations %d residual %.3g\n",
            step,(int)t.ilutp_profile,(int)t.ilutp_next,(int)r.iterations,r.relative_residual);
        CHECK(r.solver==LIS_SOLVER_FGMRES && r.precon==LIS_PRECON_TYPE_ILUT &&
            t.ilutp_attempts==1 && t.ilutp_profile==(step<3?1:0) &&
            t.ilutp_next==(step<2?1:0) && r.relative_residual<=1e-9);
        for(i=0;i<N;i++)CHECK(fabs(x->value[i]-exact->value[i])<1e-7);
#ifdef _OPENMP
        CHECK(omp_get_max_threads()==threads);
#endif
    }
    for(i=0;i<N;i++)exact->value[i]=cos(i*.31)+.03;
    CHECK(!lis_matvec(A,exact,b) && !lis_vector_set_all(4.,x));
    CHECK(lis_adaptive_solve(s,A,b,x,1e-18,1,&r)!=LIS_SUCCESS);
    CHECK(!lis_adaptive_get_tuning(s,&t) && t.ilutp_attempts>=2 &&
        t.ilutp_profile>=1 && t.ilutp_next>=1 && r.iterations<=2);
    for(i=0;i<N;i++)CHECK(x->value[i]==4.);
#ifdef _OPENMP
    CHECK(omp_get_max_threads()==threads);
#endif
    CHECK(!lis_vector_set_all(0.,x) && !lis_adaptive_solve(s,A,b,x,1e-9,100,&r));
    CHECK(!lis_adaptive_get_tuning(s,&t) && t.ilutp_profile==1);
    ok=1;
done:
    lis_adaptive_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(exact)lis_vector_destroy(exact);
    if(A)lis_matrix_destroy(A);
    return ok;
}

int main(int argc,char **argv)
{
    int flags=LIS_ADAPT_ORDER|LIS_ADAPT_HISTORY|LIS_ADAPT_FIRST_TOUCH|
              LIS_ADAPT_MIXED|LIS_ADAPT_OFFLOAD,ok;
    lis_initialize(&argc,&argv);
    if(getenv("LIS_BENCH_ADAPTIVE")){
        int rep,all=flags|LIS_ADAPT_SPD|LIS_ADAPT_CONDENSE;
        puts("flags step solver iterations eliminated relative_residual ms");
        ok=1;
        for(rep=0;rep<5;rep++){
            ok&=run(rep%2?all:LIS_ADAPT_SPD,1);
            ok&=run(LIS_ADAPT_SPD|LIS_ADAPT_ORDER|LIS_ADAPT_FIRST_TOUCH|LIS_ADAPT_HISTORY,1);
            ok&=run(rep%2?LIS_ADAPT_SPD:all,1);
        }
    }else{
        ok=run(flags|LIS_ADAPT_SPD|LIS_ADAPT_CONDENSE,0);
        ok&=run(flags,0);
        ok&=changing_block();
        ok&=grid(1,0,0);
        ok&=grid(0,0,0);
        ok&=grid(1,1,0);
        ok&=grid(0,1,0);
        ok&=grid(1,0,LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=grid(1,1,LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=grid(0,0,LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=grid(0,1,LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=early_guess();
        ok&=grid(1,0,LIS_ADAPT_MFAMG_FEEDBACK|LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=grid(0,0,LIS_ADAPT_MFAMG_FEEDBACK|LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=grid(1,1,LIS_ADAPT_MFAMG_FEEDBACK|LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=grid(0,1,LIS_ADAPT_MFAMG_FEEDBACK|LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT);
        ok&=grid(0,1,LIS_ADAPT_MFAMG_FEEDBACK|LIS_ADAPT_MFAMG_LOCAL|LIS_ADAPT_EARLY_EXIT|
                     LIS_ADAPT_PREDICT|LIS_ADAPT_ILUTP);
        ok&=prediction();
        ok&=ilutp_tuning();
    }
    lis_finalize();
    return !ok;
}
#endif
