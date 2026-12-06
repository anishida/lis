/* Independent SGS/dense Schur reference; real-double serial only. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include <math.h>
#include <stdio.h>
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define N 5
#define NP 3
#define CHECK(c) do { if(!(c)){fprintf(stderr,"KKT dense line %d: %s\n",__LINE__,#c);goto done;} } while(0)
#define OK(c) CHECK((c)==LIS_SUCCESS)
static int run(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL,truth=NULL;
    LIS_INT i,j,k,adj,mode,status,it[3];
    LIS_REAL bn,rn;
    double d[NP]={4,5,6};
    double l[NP][NP]={{4,0,0},{-1,5,0},{0.5,-1.5,6}};
    double a[N][N]={{4,-1,0.5,1,1},
                    {-1,5,-1.5,2,-1},
                    {0.5,-1.5,6,0,2},
                    {1,2,0,-0.5,-0.1},
                    {1,-1,2,-0.1,-0.4}};
    double p[N][N],v,old[N];
    int fail=1;
    if(sizeof(LIS_SCALAR)!=8)return 1;
    /* H=(D+L)D^-1(D+L)^T. Remaining blocks equal original A. */
    for(i=0;i<N;i++)for(j=0;j<N;j++){
        p[i][j]=a[i][j];
        if(i<NP && j<NP){
            p[i][j]=0;
            for(k=0;k<NP;k++)p[i][j]+=l[i][k]*l[j][k]/d[k];
        }
    }
    OK(lis_matrix_create(LIS_COMM_WORLD,&A));OK(lis_matrix_set_size(A,0,N));
    for(i=0;i<N;i++)for(j=0;j<N;j++)
        if(a[i][j]!=0)OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A));
    OK(lis_matrix_set_type(A,LIS_MATRIX_CSR));OK(lis_matrix_assemble(A));
    OK(lis_vector_duplicate(A,&b));OK(lis_vector_duplicate(A,&x));
    OK(lis_vector_duplicate(A,&r));OK(lis_vector_duplicate(A,&truth));
    OK(lis_solver_create(&solver));
    OK(lis_solver_set_option("-i fgmres -p kkt -kkt_primal 3 -kkt_triangular 2 -scale none -tol 1e-12 -maxiter 80 -restart 10",solver));
    OK(lis_solver_set_matrix(A,solver));
    OK(lis_precon_create(solver,&pc));solver->precon=pc;
    for(i=0;i<N;i++)b->value[i]=i+0.25;
    for(adj=0;adj<2;adj++){
        if(adj)OK(lis_psolveh_dispatch(solver,b,x));
        else OK(lis_psolve_dispatch(solver,b,x));
        OK(lis_vector_copy(b,r));
        if(adj)OK(lis_psolveh_dispatch(solver,r,r));
        else OK(lis_psolve_dispatch(solver,r,r));
        for(i=0;i<N;i++){
            v=0;
            for(j=0;j<N;j++)v+=(adj?p[j][i]:p[i][j])*x->value[j];
            CHECK(isfinite(v) && fabs(v-b->value[i])<1e-11);
            CHECK(fabs(r->value[i]-x->value[i])<1e-13);
            if(!adj)old[i]=x->value[i];
            else CHECK(fabs(old[i]-x->value[i])<1e-13);
        }
    }
    /* Snapshot owns lower K, G and C. Change one lower coefficient. */
    for(k=A->ptr[1];k<A->ptr[2];k++)if(A->index[k]==0)break;
    CHECK(k<A->ptr[2]);A->value[k]-=0.3;
    OK(lis_matrix_mark_values_changed(A));OK(lis_psolve_dispatch(solver,b,x));
    for(i=0;i<N;i++)CHECK(fabs(old[i]-x->value[i])<1e-13);
    A->value[k]+=0.3;OK(lis_matrix_mark_values_changed(A));
    solver->precon=NULL;lis_precon_destroy(pc);pc=NULL;
    for(i=0;i<N;i++)truth->value[i]=i+1;
    OK(lis_matvec(A,truth,b));OK(lis_vector_nrm2(b,&bn));
    OK(lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_AUTO));
    for(mode=0;mode<3;mode++){
        OK(lis_solver_set_option(mode==2?"-kkt_triangular 2":mode==1?"-kkt_triangular 1":"-kkt_triangular 0",solver));
        OK(lis_vector_set_all(0,x));
        OK(lis_solve_sequence(A,b,x,solver));OK(lis_solver_get_status(solver,&status));
        CHECK(status==LIS_SUCCESS);OK(lis_solver_get_iter(solver,&it[mode]));
        OK(lis_matvec(A,x,r));OK(lis_vector_axpy(-1,b,r));OK(lis_vector_nrm2(r,&rn));
        CHECK(isfinite((double)rn) && rn/bn<1e-11);
    }
    printf("KKT coupled fixture iterations: diagonal=%lld lower=%lld SGS/dense=%lld\n",
           (long long)it[0],(long long)it[1],(long long)it[2]);
    fail=0;
done:
    if(pc){if(solver)solver->precon=NULL;lis_precon_destroy(pc);}
    if(solver)lis_solver_destroy(solver);
    if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);if(truth)lis_vector_destroy(truth);
    if(A)lis_matrix_destroy(A);
    return fail;
}
/* Congruence by strongly unequal multiplier scales. The original
 * global pivot threshold rejects this well-conditioned normalized S. */
static int scaled_constraints(void)
{
    LIS_MATRIX a=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL;
    double v[4][4]={{2,0,1e-6,1e6},{0,3,2e-6,-1e6},
                    {1e-6,2e-6,-1e-12,0},{1e6,-1e6,0,-1e12}};
    double truth[4]={1.0,-0.5,2e6,-3e-6};
    LIS_INT i,j;double expected;
    int fail=1;
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,4));
    for(i=0;i<4;i++)for(j=0;j<4;j++)if(v[i][j]!=0)
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,v[i][j],a));
    OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p kkt -kkt_primal 2 -kkt_triangular 2 -scale none",s));
    OK(lis_solver_set_matrix(a,s));OK(lis_precon_create(s,&pc));s->precon=pc;
    OK(lis_vector_duplicate(a,&b));OK(lis_vector_duplicate(a,&x));OK(lis_vector_duplicate(a,&r));
    for(i=0;i<4;i++){
        expected=0;
        for(j=0;j<4;j++)expected+=v[i][j]*truth[j];
        b->value[i]=expected;
    }
    OK(lis_psolve_dispatch(s,b,x));OK(lis_matvec(a,x,r));
    for(i=0;i<4;i++){
        CHECK(isfinite((double)x->value[i]) && fabs(x->value[i]/truth[i]-1)<1e-12);
        CHECK(fabs(r->value[i]-b->value[i])<=1e-12*fmax(fabs(b->value[i]),i==2?1e-6:i==3?1e6:1.0));
    }
    puts("KKT scaled constraints: PASS");
    fail=0;
done:
    if(pc){s->precon=NULL;lis_precon_destroy(pc);}
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);
    if(a)lis_matrix_destroy(a);
    return fail;
}
/* Mode 2 checks K, C and both copies of G before factorization. */
static int reject_asymmetry(void)
{
    LIS_MATRIX a=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_INT i,j,k,trial,rc;
    double v[4][4]={{4,-1,1,0},{-1,5,0,1},{1,0,-1,-0.2},{0,1,-0.2,-1}};
    const LIS_INT rows[3]={0,0,2},cols[3]={1,2,3};
    int fail=1;
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,4));
    for(i=0;i<4;i++)for(j=0;j<4;j++)if(v[i][j]!=0)
        OK(lis_matrix_set_value(LIS_INS_VALUE,i,j,v[i][j],a));
    OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p kkt -kkt_primal 2 -kkt_triangular 2 -scale none",s));
    OK(lis_solver_set_matrix(a,s));
    for(trial=0;trial<3;trial++){
        i=rows[trial];
        for(k=a->ptr[i];k<a->ptr[i+1];k++)if(a->index[k]==cols[trial])break;
        CHECK(k<a->ptr[i+1]);a->value[k]+=0.125;
        OK(lis_matrix_mark_values_changed(a));
        rc=lis_precon_create(s,&pc);
        if(rc)pc=NULL;
        CHECK(rc==LIS_ERR_ILL_ARG);
        a->value[k]-=0.125;
        OK(lis_matrix_mark_values_changed(a));
    }
    OK(lis_precon_create(s,&pc));
    puts("KKT asymmetric blocks rejected: PASS");
    fail=0;
done:
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(a)lis_matrix_destroy(a);
    return fail;
}
/* Duplicate constraint rows, zero C -> rank-deficient Schur. */
static int reject_singular(void)
{
    LIS_MATRIX a=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_INT rc;int fail=1;
    OK(lis_matrix_create(LIS_COMM_WORLD,&a));OK(lis_matrix_set_size(a,0,3));
    OK(lis_matrix_set_value(LIS_INS_VALUE,0,0,2,a));
    OK(lis_matrix_set_value(LIS_INS_VALUE,0,1,1,a));
    OK(lis_matrix_set_value(LIS_INS_VALUE,0,2,1,a));
    OK(lis_matrix_set_value(LIS_INS_VALUE,1,0,1,a));
    OK(lis_matrix_set_value(LIS_INS_VALUE,2,0,1,a));
    OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));OK(lis_matrix_assemble(a));
    OK(lis_solver_create(&s));
    OK(lis_solver_set_option("-i fgmres -p kkt -kkt_primal 1 -kkt_triangular 2 -scale none",s));
    OK(lis_solver_set_matrix(a,s));
    rc=lis_precon_create(s,&pc);
    if(rc)pc=NULL; /* create owns cleanup on error */
    CHECK(rc==LIS_BREAKDOWN);
    fail=0;
done:
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(a)lis_matrix_destroy(a);
    return fail;
}
int main(int argc,char **argv){
    int fail;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 77;
    if(lis_initialize(&argc,&argv))return 1;
    fail=run()|reject_singular()|scaled_constraints()|reject_asymmetry();
    if(lis_finalize())return 1;
    return fail;
}
#else
int main(void){return 77;}
#endif
