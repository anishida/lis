#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "lis_adaptive.h"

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
        else CHECK(r.solver==(step?LIS_SOLVER_GCRODR:LIS_SOLVER_FGMRES));
        for(i=0;i<N;i++)CHECK(fabs(x->value[i]-exact->value[i])<1e-6);
    }
    if(bench){ok=1;goto done;}
    lis_vector_set_all(4,x);
    rc=lis_adaptive_solve(s,A,b,x,1e-12,1,&r);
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
    }
    lis_finalize();
    return !ok;
}
#endif
