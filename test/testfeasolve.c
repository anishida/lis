/* lis_fea_session_solve(): which step solves what, and what it leaves alone. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_bounded_ilutp.h"
#include "lis_fea_solve.h"
#include "lis_nullspace_candidates.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(int argc,char *argv[])
{
    LIS_FEA_SESSION s;
    LIS_INT err;
    if(lis_initialize(&argc,&argv))return 1;
    err=lis_fea_session_create(&s);
    lis_finalize();
    if(err!=LIS_ERR_NOT_IMPLEMENTED || s)return 1;
    puts("SKIP: needs a serial real FP64 build with 32-bit indices");
    return 77;
}
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)
enum { M=9,NODES=(M+1)*M*M };

typedef struct { LIS_MATRIX A;LIS_VECTOR b,x,r;LIS_INT n;double xyz[3*NODES];int64_t *node;int32_t *dof; } model;
static void destroy(model *m)
{
    if(m->b)lis_vector_destroy(m->b);
    if(m->x)lis_vector_destroy(m->x);
    if(m->r)lis_vector_destroy(m->r);
    if(m->A)lis_matrix_destroy(m->A);
    free(m->node);free(m->dof);
}

/* Lattice of bars, fixed at the first layer. bubbles: five internal unknowns per cell, coupled
 * to its corners. skew: unsymmetric part. shift: on the diagonal; negative: indefinite. */
static int create(model *m,int bubbles,double skew,double shift,double soft)
{
    LIS_INT base=3*(NODES-M*M),i,j,k,a,b,c,e,p,q;
    memset(m,0,sizeof(*m));
    m->n=base+(bubbles?5*M*(M-1)*(M-1):0);
    m->node=malloc((size_t)m->n*sizeof(*m->node));m->dof=malloc((size_t)m->n*sizeof(*m->dof));
    if(!m->node || !m->dof || lis_matrix_create(LIS_COMM_WORLD,&m->A) || lis_matrix_set_size(m->A,0,m->n))return 0;
    for(i=0;i<=M;i++)for(j=0;j<M;j++)for(k=0;k<M;k++) {
        a=(i*M+j)*M+k;
        m->xyz[3*a]=i;m->xyz[3*a+1]=j;m->xyz[3*a+2]=k;
    }
    for(i=0;i<m->n;i++){m->node[i]=i<base?i/3+M*M:0;m->dof[i]=i<base?i%3:LIS_AMG_DOF_EXCLUDED;}
#define ADD(r,s,v) do { if((r)>=0 && (s)>=0 && lis_matrix_set_value(LIS_ADD_VALUE,r,s,(v)*(1+((r)>(s))*skew),m->A))return 0; } while(0)
    for(i=0;i<=M;i++)for(j=0;j<M;j++)for(k=0;k<M;k++)for(c=1;c<27;c++) {
        const int d[3]={c/9%3-1,c/3%3-1,c%3-1};
        const int length=d[0]*d[0]+d[1]*d[1]+d[2]*d[2];
        const LIS_INT ii=i+d[0],jj=j+d[1],kk=k+d[2];
        if(!length || ii<0 || ii>M || jj<0 || jj>=M || kk<0 || kk>=M)continue;
        a=3*((i*M+j)*M+k-M*M);b=3*((ii*M+jj)*M+kk-M*M);
        if(b<=a)continue;
        for(p=0;p<3;p++)for(q=0;q<3;q++) {
            const double v=(i<M/2?1:soft)*d[p]*d[q]/length;
            ADD(a+p,b+q,-v);ADD(b+p,a+q,-v);ADD(a+p,a+q,v);ADD(b+p,b+q,v);
        }
    }
    for(i=0;i<base;i++)ADD(i,i,shift+1e-3);
    e=base;
    if(bubbles)for(i=0;i<M;i++)for(j=0;j<M-1;j++)for(k=0;k<M-1;k++,e+=5)for(p=0;p<5;p++) {
        for(q=0;q<5;q++)ADD(e+p,e+q,p==q?12.:1.);
        for(c=0;c<8;c++)for(q=0;q<3;q++) {
            a=3*(((i+c/4)*M+j+c/2%2)*M+k+c%2-M*M)+q;
            ADD(e+p,a,.05*(1+(p+c+q)%3));ADD(a,e+p,.05*(1+(p+c+q)%3));
            if(!p)for(b=0;b<8;b++) {     /* keeps the rest definite and the pattern full */
                LIS_INT g=3*(((i+b/4)*M+j+b/2%2)*M+k+b%2-M*M),h;
                for(h=0;h<3;h++)ADD(a,g+h,g+h==a?.4:1e-30);
            }
        }
    }
    if(lis_matrix_set_type(m->A,LIS_MATRIX_CSR) || lis_matrix_assemble(m->A) || lis_vector_duplicate(m->A,&m->b) ||
       lis_vector_duplicate(m->A,&m->x) || lis_vector_duplicate(m->A,&m->r))return 0;
    for(i=0;i<m->n;i++){m->b->value[i]=(i*31)%19-7;m->x->value[i]=7;}
    return 1;
}
static double residual(model *m)
{
    LIS_REAL r,b;
    if(lis_matvec(m->A,m->x,m->r) || lis_vector_xpay(m->b,-1,m->r) || lis_vector_nrm2(m->r,&r) || lis_vector_nrm2(m->b,&b))return 1;
    return r/b;
}
static void show(const char *name,const LIS_FEA_SOLVE_REPORT *r)
{
    int i;
    printf("%s: step %d, %d iterations, residual %.1e, attempts",name,(int)r->step,(int)r->iterations,(double)r->relative_residual);
    for(i=0;i<r->attempt_count;i++)printf(" %d(error %d, status %d%s)",(int)r->attempt[i].step,(int)r->attempt[i].error,
        (int)r->attempt[i].status,r->attempt[i].reused?", reused":"");
    puts("");
}
#define SOLVED(m,c,r,want) (!lis_fea_session_solve(s,(m).A,(m).b,(m).x,&(c),&(r)) && (r).step==(want) && !(r).status && \
    residual(&(m))<=1.01*(c).tolerance && (r).relative_residual<=(c).tolerance)

static int check_spd(void)
{
    LIS_FEA_SESSION s=NULL;
    LIS_FEA_SOLVE_CONTROL c;
    LIS_FEA_SOLVE_REPORT r;
    model m,next;
    int ok=0;
    memset(&next,0,sizeof(next));
    CHECK(create(&m,0,0,0,1) && !lis_fea_session_create(&s) && !lis_fea_solve_defaults(1,&c));
    c.tolerance=1e-9;
    /* without geometry only Jacobi is left */
    CHECK(SOLVED(m,c,r,LIS_FEA_STEP_CG) && r.attempt_count==1);show("no geometry",&r);
    CHECK(!lis_fea_session_set_geometry(s,m.n,NODES,m.xyz,m.node,m.dof));
    CHECK(SOLVED(m,c,r,LIS_FEA_STEP_MFAMG) && r.attempt_count==1 && !r.eliminated && !r.attempt[0].reused);show("plain",&r);
    /* other values in the same matrix, and in another one with the same pattern */
    CHECK(SOLVED(m,c,r,LIS_FEA_STEP_MFAMG) && r.attempt[0].reused);
    m.xyz[0]+=.001;
    CHECK(!lis_fea_session_set_geometry(s,m.n,NODES,m.xyz,m.node,m.dof));
    CHECK(SOLVED(m,c,r,LIS_FEA_STEP_MFAMG) && !r.attempt[0].reused);
    CHECK(create(&next,0,0,0,.2));
    CHECK(SOLVED(next,c,r,LIS_FEA_STEP_MFAMG) && r.attempt[0].reused);show("new values",&r);
    /* give up MFAMG at once: first the reused hierarchy, then a new one, then CG */
    lis_fea_session_reset(s);
    c.maxiter[LIS_FEA_STEP_MFAMG]=1;
    CHECK(SOLVED(next,c,r,LIS_FEA_STEP_CG) && r.attempt_count==2);show("MFAMG limited",&r);
    c.accept_tolerance=.5;
    CHECK(!lis_fea_session_solve(s,next.A,next.b,next.x,&c,&r) && !r.status && r.step==LIS_FEA_STEP_MFAMG &&
          r.relative_residual>c.tolerance);show("accepted at the limit",&r);
    c.accept_tolerance=0;
    CHECK(SOLVED(next,c,r,LIS_FEA_STEP_CG) && r.attempt_count==3 && r.attempt[0].reused && !r.attempt[1].reused);show("rebuilt once",&r);
    /* nothing works: x is kept */
    c.maxiter[LIS_FEA_STEP_CG]=2;
    CHECK(!lis_vector_set_all(7,next.x));
    CHECK(!lis_fea_session_solve(s,next.A,next.b,next.x,&c,&r) && r.status && r.step==LIS_FEA_STEP_NONE && next.x->value[5]==7);
    ok=1;
done:
    lis_fea_session_destroy(s);
    destroy(&m);destroy(&next);
    return ok;
}

static int check_condensed(double skew)
{
    LIS_FEA_SESSION s=NULL;
    LIS_FEA_SOLVE_CONTROL c;
    LIS_FEA_SOLVE_REPORT r;
    model m,next;
    int ok=0;
    memset(&next,0,sizeof(next));
    CHECK(create(&m,1,skew,0,1) && create(&next,1,skew,0,.3) && !lis_fea_session_create(&s) && !lis_fea_solve_defaults(skew==0,&c));
    c.tolerance=1e-9;
    CHECK(!lis_fea_session_set_geometry(s,m.n,NODES,m.xyz,m.node,m.dof));
    CHECK(SOLVED(m,c,r,LIS_FEA_STEP_CONDENSED_MFAMG) && r.eliminated>=5*M*(M-1)*(M-1) && r.reduced==m.n-r.eliminated && r.node_size==3);
    show("condensed",&r);
    CHECK(SOLVED(next,c,r,LIS_FEA_STEP_CONDENSED_MFAMG) && r.attempt[0].reused);
    next.xyz[0]+=.001;
    CHECK(!lis_fea_session_set_geometry(s,next.n,NODES,next.xyz,next.node,next.dof));
    CHECK(SOLVED(next,c,r,LIS_FEA_STEP_CONDENSED_MFAMG) && !r.attempt[0].reused);
    if(skew==0) {
        /* without the last solution, which would be the first guess */
        lis_fea_session_destroy(s);
        CHECK(!lis_fea_session_create(&s) && !lis_fea_session_set_geometry(s,m.n,NODES,m.xyz,m.node,m.dof));
        c.maxiter[LIS_FEA_STEP_CONDENSED_MFAMG]=1;
        CHECK(SOLVED(next,c,r,LIS_FEA_STEP_CONDENSED_CG) && r.attempt_count==2);show("condensed CG",&r);
        /* the session is set up for MFAMG again */
        c.maxiter[LIS_FEA_STEP_CONDENSED_MFAMG]=1000;
        CHECK(SOLVED(next,c,r,LIS_FEA_STEP_CONDENSED_MFAMG) && r.attempt_count==1);
        lis_fea_session_destroy(s);
        CHECK(!lis_fea_session_create(&s) && !lis_fea_session_set_geometry(s,m.n,NODES,m.xyz,m.node,m.dof));
        c.maxiter[LIS_FEA_STEP_CONDENSED_MFAMG]=1;c.maxiter[LIS_FEA_STEP_CONDENSED_CG]=1;
        CHECK(SOLVED(next,c,r,LIS_FEA_STEP_CG) && r.attempt_count==3);show("condensation fails",&r);
    }
    ok=1;
done:
    lis_fea_session_destroy(s);
    destroy(&m);destroy(&next);
    return ok;
}

static int check_unsymmetric(void)
{
    LIS_FEA_SESSION s=NULL;
    LIS_FEA_SOLVE_CONTROL c;
    LIS_FEA_SOLVE_REPORT r;
    LIS_VECTOR alias=NULL;
    LIS_SCALAR *shared=NULL;
    model m;
    int ok=0;
    CHECK(create(&m,0,.05,0,1) && !lis_fea_session_create(&s) && !lis_fea_solve_defaults(0,&c));
    CHECK(!lis_fea_session_set_geometry(s,m.n,NODES,m.xyz,m.node,m.dof));
    CHECK(SOLVED(m,c,r,LIS_FEA_STEP_MFAMG));show("unsymmetric",&r);
    c.maxiter[LIS_FEA_STEP_MFAMG]=1;
    if(lis_bounded_ilutp_supported()) {
        CHECK(SOLVED(m,c,r,LIS_FEA_STEP_ILUTP));show("ILUTP",&r);
        /* A relaxed ILUTP success must return the actual last iterate. */
        c.maxiter[LIS_FEA_STEP_MFAMG]=0;
        c.maxiter[LIS_FEA_STEP_ILUTP]=1;
        CHECK(!lis_vector_set_all(7,m.x));
        CHECK(!lis_fea_session_solve(s,m.A,m.b,m.x,&c,&r) && r.status==LIS_MAXITER);
        CHECK(m.x->value[0]==7 && m.x->value[m.n-1]==7);
        c.accept_tolerance=.9;
        CHECK(!lis_fea_session_solve(s,m.A,m.b,m.x,&c,&r));
        CHECK(r.step==LIS_FEA_STEP_ILUTP && !r.status && r.relative_residual>c.tolerance);
        CHECK(residual(&m)<=c.accept_tolerance && fabs(residual(&m)-r.relative_residual)<1e-10);
        c.accept_tolerance=0;c.max_entries=10;
        CHECK(lis_fea_session_solve(s,m.A,m.b,m.x,&c,&r)==LIS_ERR_ILUTP_BUDGET && r.status && r.attempt[0].error==LIS_ERR_ILUTP_BUDGET);
    }
    /* arguments */
    c.struct_size--;
    CHECK(lis_fea_session_solve(s,m.A,m.b,m.x,&c,&r)==LIS_ERR_ILL_ARG);
    c.struct_size++;c.maxiter[0]=-1;
    CHECK(lis_fea_session_solve(s,m.A,m.b,m.x,&c,&r)==LIS_ERR_ILL_ARG);
    memset(c.maxiter,0,sizeof(c.maxiter));
    CHECK(lis_fea_session_solve(s,m.A,m.b,m.x,&c,&r)==LIS_ERR_NOT_IMPLEMENTED && !r.attempt_count);
    CHECK(lis_fea_session_solve(s,m.A,m.b,m.b,&c,&r)==LIS_ERR_ILL_ARG);
    /* other vector handles on a part of the right-hand side, and on the matrix */
    shared=malloc(((size_t)m.n+1)*sizeof(*shared));
    CHECK(shared && !lis_vector_duplicate(m.A,&alias));
    memcpy(shared,m.b->value,(size_t)m.n*sizeof(*shared));
    CHECK(!lis_vector_set_external(m.b,shared) && !lis_vector_set_external(alias,shared+1));
    CHECK(lis_fea_session_solve(s,m.A,m.b,alias,&c,&r)==LIS_ERR_ILL_ARG);
    CHECK(!lis_vector_set_external(alias,m.A->value));
    CHECK(lis_fea_session_solve(s,m.A,m.b,alias,&c,&r)==LIS_ERR_ILL_ARG);
    m.dof[0]=LIS_AMG_DOF_RX;
    CHECK(lis_fea_session_set_geometry(s,m.n,NODES,m.xyz,m.node,m.dof)==LIS_ERR_ILL_ARG);
    ok=1;
done:
    lis_fea_session_destroy(s);
    if(alias)lis_vector_destroy(alias);
    destroy(&m);
    free(shared);
    return ok;
}

int main(int argc,char **argv)
{
    int ok;
    if(lis_initialize(&argc,&argv))return 1;
#ifdef _OPENMP
    if(omp_get_max_threads()>4)omp_set_num_threads(4);
#endif
    ok=check_spd();
    ok=check_condensed(0) && ok;
    ok=check_condensed(.03) && ok;
    ok=check_unsymmetric() && ok;
    lis_finalize();
    puts(ok?"PASS":"FAIL");
    return !ok;
}
#endif
