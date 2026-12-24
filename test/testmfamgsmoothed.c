/* Smoothed-aggregation MFAMG: convergence, symmetry of the cycle, dependent
 * modes, isolated rows, numeric change and refusals. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lislib.h"

#if defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(void) { puts("SKIP: real FP64 with 32-bit indices only");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)

/* Three unknowns per node of an m^3 grid, nearest neighbours, weak coupling
 * inside a node. With isolated set, the first node is decoupled. */
static LIS_MATRIX grid(int m,int isolated,double indefinite)
{
    LIS_MATRIX A;
    int n=3*m*m*m,i,j,k,c,d;
    lis_matrix_create(LIS_COMM_WORLD,&A);lis_matrix_set_size(A,0,n);
    for(k=0;k<m;++k) for(j=0;j<m;++j) for(i=0;i<m;++i) for(c=0;c<3;++c) {
        int node=(k*m+j)*m+i,row=3*node+c;
        int nb[6]={i>0?node-1:-1,i<m-1?node+1:-1,j>0?node-m:-1,j<m-1?node+m:-1,
                   k>0?node-m*m:-1,k<m-1?node+m*m:-1};
        double diag=.01;
        for(d=0;d<6;++d) if(nb[d]>=0) {
            if(!(isolated && (!node || !nb[d]))) lis_matrix_set_value(LIS_INS_VALUE,row,3*nb[d]+c,-1.0,A);
            diag+=1;
        }
        for(d=0;d<3;++d) if(d!=c && !(isolated && !node)) lis_matrix_set_value(LIS_INS_VALUE,row,3*node+d,.002,A);
        lis_matrix_set_value(LIS_INS_VALUE,row,row,diag-indefinite,A);
    }
    lis_matrix_set_type(A,LIS_MATRIX_CSR);lis_matrix_assemble(A);
    return A;
}

static int run(int m,int modes,int isolated,int degree,int block,int limit)
{
    LIS_MATRIX A=grid(m,isolated,0);
    LIS_VECTOR b=NULL,x=NULL,u=NULL,v=NULL,z[4]={NULL};
    LIS_SOLVER s=NULL;
    LIS_INT iter,status;
    LIS_REAL mu,mv,nu;
    char options[200];
    int i,q,step,ok=0,n=A->n;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
    CHECK(!lis_vector_duplicate(A,&u) && !lis_vector_duplicate(A,&v));
    for(q=0;q<modes;++q) {
        CHECK(!lis_vector_duplicate(A,&z[q]));
        /* mode 3 repeats mode 0 on most of the grid, so it is dependent in
         * nearly every aggregate */
        for(i=0;i<n;++i) z[q]->value[i]=q==3?(i%3==0)*(i<n/8?2.:1.):modes==1?1.:(i%3==q);
    }
    CHECK(!lis_solver_create(&s));
    snprintf(options,sizeof(options),"-i cg -p mfamg -mfamg_block_size %d -mfamg_smoothed_aggregation %d "
             "-tol 1e-10 -maxiter 300",block,degree);
    CHECK(!lis_solver_set_option(options,s));
    CHECK(!lis_solver_set_near_nullspace(s,modes,z));
    for(step=0;step<2;++step) {
        double r=0,bn=0;
        if(step) { /* new values, same structure */
            for(i=0;i<A->nnz;++i) A->value[i]*=3.;
            for(i=0;i<n;++i) for(q=A->ptr[i];q<A->ptr[i+1];++q) if(A->index[q]==i) A->value[q]+=.5;
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        for(i=0;i<n;++i) b->value[i]=1.+(i*7)%5;
        lis_vector_set_all(0.,x);
        CHECK(!lis_solve(A,b,x,s));
        lis_solver_get_iter(s,&iter);lis_solver_get_status(s,&status);
        CHECK(status==0 && iter<=limit);
        for(i=0;i<n;++i) {
            double t=b->value[i];
            for(q=A->ptr[i];q<A->ptr[i+1];++q) t-=A->value[q]*x->value[A->index[q]];
            r=hypot(r,t);bn=hypot(bn,b->value[i]);
        }
        CHECK(r<=1e-9*bn);
    }
    printf("grid %d modes=%d isolated=%d degree=%d block=%d: %d iterations\n",m,modes,isolated,degree,block,(int)iter);
    /* symmetric and positive: (M u,v) = (u,M v), (M u,u) > 0; in place too */
    {
        LIS_PRECON pc=NULL;
        LIS_VECTOR Mu=NULL,Mv=NULL;
        CHECK(!lis_precon_create(s,&pc));
        s->precon=pc;
        CHECK(!lis_vector_duplicate(A,&Mu) && !lis_vector_duplicate(A,&Mv));
        for(i=0;i<n;++i) { u->value[i]=(i*31)%17-8;v->value[i]=(i*13)%11-5; }
        CHECK(!lis_psolve(s,u,Mu) && !lis_psolve(s,v,Mv));
        lis_vector_nrm2(Mu,&nu);
        for(mu=mv=0,i=0;i<n;++i) { mu+=Mu->value[i]*v->value[i];mv+=u->value[i]*Mv->value[i]; }
        CHECK(fabs(mu-mv)<=1e-9*nu*n);
        for(mu=0,i=0;i<n;++i) mu+=Mu->value[i]*u->value[i];
        CHECK(mu>0);
        CHECK(!lis_psolve(s,u,u));
        for(i=0;i<n;++i) CHECK(fabs(u->value[i]-Mu->value[i])<=1e-12*nu);
        s->precon=NULL;
        lis_precon_destroy(pc);lis_vector_destroy(Mu);lis_vector_destroy(Mv);
    }
    ok=1;
done:
    for(q=0;q<4;++q) if(z[q]) lis_vector_destroy(z[q]);
    if(s) lis_solver_destroy(s);
    lis_vector_destroy(b);lis_vector_destroy(x);lis_vector_destroy(u);lis_vector_destroy(v);
    lis_matrix_destroy(A);
    return ok;
}

static int refusals(void)
{
    LIS_MATRIX A=grid(9,0,20.); /* negative definite */
    LIS_VECTOR b=NULL,x=NULL,z[1]={NULL};
    LIS_SOLVER s=NULL;
    int ok=0;
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&z[0]));
    lis_vector_set_all(1.,b);lis_vector_set_all(1.,z[0]);lis_vector_set_all(0.,x);
    CHECK(!lis_solver_create(&s));
    CHECK(lis_solver_set_option("-mfamg_smoothed_aggregation 5",s));
    CHECK(lis_solver_set_option("-mfamg_smoothed_aggregation x",s));
    CHECK(!lis_solver_set_option("-i cg -p mfamg -mfamg_smoothed_aggregation 2",s));
    CHECK(!lis_solver_set_near_nullspace(s,1,z));
    CHECK(lis_solve(A,b,x,s)==LIS_BREAKDOWN);
    ok=1;
done:
    if(s) lis_solver_destroy(s);
    lis_vector_destroy(b);lis_vector_destroy(x);lis_vector_destroy(z[0]);
    lis_matrix_destroy(A);
    return ok;
}

int main(int argc,char **argv)
{
    int ok=1,d;
    lis_initialize(&argc,&argv);
    for(d=1;d<=4;++d) ok&=run(12,3,0,d,3,d==1?30:22);
    ok&=run(12,1,0,2,1,40);   /* scalar blocks, one mode */
    ok&=run(12,4,0,2,3,40);   /* dependent mode */
    ok&=run(12,3,1,2,3,40);   /* isolated node */
    ok&=run(4,3,0,2,3,40);    /* one dense level */
    ok&=run(12,3,0,2,2,60);   /* blocks that ignore the nodes */
    ok&=run(11,3,0,2,2,60);   /* block size does not divide n */
    ok&=refusals();
    puts(ok?"PASS: smoothed-aggregation MFAMG":"FAIL: smoothed-aggregation MFAMG");
    lis_finalize();
    return !ok;
}
#endif
