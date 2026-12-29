/* KKT preconditioner with smoothed aggregation, -kkt_triangular 3. Two grids
 * with three fields per node. The lower one is held at one side, the upper one
 * only by Lagrange multipliers that tie its bottom to the lower grid. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_precon.h"

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(void) { puts("SKIP: needs a serial real FP64 build with 32-bit indices");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)
#define PUT(i,j,v) do { if(lis_matrix_set_value(LIS_ADD_VALUE,i,j,v,A)) goto fail; } while(0)

/* scale: units of the constraints. noise: error of one coefficient. */
static LIS_MATRIX tied(int M,double stiff,double scale,double noise,int *primal)
{
    const int H=M/2+1,L=M-2,lower=M*M*H,nodes=lower+L*L*H,np=3*nodes,n=np+3*L*L;
    LIS_MATRIX A=NULL;
    int g,i,j,k,d,e,s;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,n)) goto fail;
    for(g=0;g<2;g++) {
        const int W=g?L:M,o=g?lower:0,step[3]={W*H,H,1};
        for(i=0;i<W;i++) for(j=0;j<W;j++) for(k=0;k<H;k++) for(s=0;s<3;s++) {
            int a=o+(i*W+j)*H+k,b=a+step[s];
            if((s==0?i:s==1?j:k)==(s==2?H:W)-1) continue;
            for(d=0;d<3;d++) {
                double v=(g?stiff:1.)*(1+.2*((d+s)%3));
                PUT(3*a+d,3*a+d,v);PUT(3*b+d,3*b+d,v);PUT(3*a+d,3*b+d,-v);PUT(3*b+d,3*a+d,-v);
            }
        }
    }
    for(j=0;j<M;j++) for(k=0;k<H;k++) for(d=0;d<3;d++) PUT(3*(j*H+k)+d,3*(j*H+k)+d,2.);
    if(noise!=0) PUT(0,1,noise);
    for(i=0;i<L;i++) for(j=0;j<L;j++) for(d=0;d<3;d++) {
        const double f[4]={.7*.6,.7*.4,.3*.6,.3*.4};
        const int row=np+3*(i*L+j)+d,top=3*(lower+(i*L+j)*H)+d;
        PUT(row,top,scale);PUT(top,row,scale);
        for(e=0;e<4;e++) {
            int c=3*(((i+e/2)*M+j+e%2)*H+H-1)+d;
            PUT(row,c,-scale*f[e]);PUT(c,row,-scale*f[e]);
        }
        PUT(row,row,0.);
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A)) goto fail;
    *primal=np;
    return A;
fail:
    if(A)lis_matrix_destroy(A);
    return NULL;
}

static int modes(LIS_MATRIX A,int np,LIS_VECTOR *z)
{
    int d,i;
    for(d=0;d<3;d++) {
        if(lis_vector_duplicate(A,&z[d])) return 0;
        for(i=0;i<A->n;i++) z[d]->value[i]=i<np && i%3==d;
    }
    return 1;
}

static LIS_SOLVER solver_new(int np,LIS_VECTOR *z,const char *more)
{
    LIS_SOLVER s=NULL;
    char text[200];
    if(lis_solver_create(&s)) return NULL;
    sprintf(text,"-i fgmres -restart 60 -p kkt -kkt_triangular 3 -kkt_primal %d "
        "-mfamg_block_size 3 -scale none -tol 1e-8 -maxiter 60",np);
    if(lis_solver_set_option(text,s) || (more && lis_solver_set_option((char *)more,s)) ||
       (z && lis_solver_set_near_nullspace(s,3,z))) { lis_solver_destroy(s);return NULL; }
    return s;
}

static int solve(int M,double stiff,double scale,double noise,int *iter)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_VECTOR z[3]={NULL,NULL,NULL},b=NULL,x=NULL,r=NULL;
    LIS_REAL rn,bn;
    int np=0,i,step,ok=0;
    CHECK((A=tied(M,stiff,scale,noise,&np))!=NULL && modes(A,np,z));
    CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&r));
    for(i=0;i<A->n;i++) b->value[i]=i<np?1+.1*(i%7):0;
    CHECK((s=solver_new(np,z,NULL))!=NULL);
    for(step=0;step<2;step++) {
        LIS_INT status;
        if(step) {  /* new values: the hierarchy has to follow */
            for(i=0;i<np;i++) {
                int k;
                for(k=A->ptr[i];k<A->ptr[i+1];k++) if(A->index[k]<np) A->value[k]*=50;
            }
            CHECK(!lis_matrix_mark_values_changed(A));
        }
        CHECK(!lis_vector_set_all(0,x) && !lis_solve_sequence(A,b,x,s));
        CHECK(!lis_solver_get_status(s,&status) && status==0);
        CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.,r));
        CHECK(!lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn) && rn<=1.01e-8*bn);
        printf("n %d constraints %d stiffness %g scale %g step %d: iterations %d residual %.1e\n",
            np,(int)A->n-np,stiff,scale,step,(int)s->iter,(double)(rn/bn));
        CHECK(!step || abs((int)s->iter-*iter)<=5);
        *iter=s->iter;
    }
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    for(i=0;i<3;i++) if(z[i])lis_vector_destroy(z[i]);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);
    if(A)lis_matrix_destroy(A);
    return ok;
}

/* The operator is linear and symmetric, works in place and does not read A. */
static int operator_properties(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR z[3]={NULL,NULL,NULL},v[4]={NULL,NULL,NULL,NULL};
    LIS_SCALAR p,q;
    LIS_REAL nx,ny;
    int np=0,i,ok=0;
    CHECK((A=tied(8,3,1,0,&np))!=NULL && modes(A,np,z));
    CHECK((s=solver_new(np,z,"-mfamg_sa_fp32 0"))!=NULL);
    CHECK(!lis_solver_set_matrix(A,s) && !lis_precon_create(s,&pc));
    s->precon=pc;
    for(i=0;i<4;i++) CHECK(!lis_vector_duplicate(A,&v[i]));
    for(i=0;i<A->n;i++) { v[0]->value[i]=sin(i+1.);v[1]->value[i]=cos(3.*i); }
    for(i=0;i<A->nnz;i++) A->value[i]*=7;
    CHECK(!lis_psolve(s,v[0],v[2]) && !lis_psolve(s,v[1],v[3]));
    CHECK(!lis_vector_dot(v[1],v[2],&p) && !lis_vector_dot(v[0],v[3],&q));
    CHECK(!lis_vector_nrm2(v[1],&nx) && !lis_vector_nrm2(v[2],&ny));
    CHECK(fabs(p-q)<=1e-11*nx*ny);
    CHECK(!lis_psolveh(s,v[1],v[1]));
    for(i=0;i<A->n;i++) CHECK(v[1]->value[i]==v[3]->value[i]);
    ok=1;
done:
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    for(i=0;i<4;i++) if(v[i])lis_vector_destroy(v[i]);
    for(i=0;i<3;i++) if(z[i])lis_vector_destroy(z[i]);
    if(A)lis_matrix_destroy(A);
    return ok;
}

static int refusals(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_VECTOR z[3]={NULL,NULL,NULL},b=NULL,x=NULL;
    int np=0,i,k,ok=0;
    for(k=0;k<2;k++) {
        /* 0: no near-nullspace modes, 1: unsymmetric */
        CHECK((A=tied(6,1,1,k?1e-6:0,&np))!=NULL && modes(A,np,z));
        CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) && !lis_vector_set_all(1,b));
        CHECK((s=solver_new(np,k?z:NULL,NULL))!=NULL);
        CHECK(lis_solve(A,b,x,s)==LIS_ERR_ILL_ARG);
        lis_solver_destroy(s);s=NULL;
        lis_vector_destroy(b);lis_vector_destroy(x);b=x=NULL;
        for(i=0;i<3;i++) { lis_vector_destroy(z[i]);z[i]=NULL; }
        lis_matrix_destroy(A);A=NULL;
    }
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    for(i=0;i<3;i++) if(z[i])lis_vector_destroy(z[i]);
    if(A)lis_matrix_destroy(A);
    return ok;
}

int main(int argc,char **argv)
{
    int coarse_grid=0,fine=0,unit=0,stiff=0,ok;
    if(lis_initialize(&argc,&argv)) return 1;
    ok=solve(10,1,1,0,&coarse_grid) & solve(20,1,1,0,&fine);
    ok&=solve(20,1,1e6,1e-17,&unit) & solve(12,100,1e-4,0,&stiff);
    /* The residual of scaled constraints is measured in other units, so the
     * count may differ, but it must not grow with the size or the scale. */
    if(fine>coarse_grid+5 || unit>2*fine || fine>40) { fprintf(stderr,"FAIL: too many iterations\n");ok=0; }
    ok&=operator_properties() & refusals();
    lis_finalize();
    return !ok;
}
#endif
