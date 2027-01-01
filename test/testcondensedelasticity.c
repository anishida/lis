/* Elastic session with static condensation, and buckling with it. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_condense_lis.h"
#include "lis_nullspace_candidates.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(void) { puts("SKIP: needs a serial real FP64 build with 32-bit indices");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)

/* Box of nx*ny*nz bricks with nine incompatible modes each, fixed at x=0. */
typedef struct {
    LIS_MATRIX K,G;
    LIS_VECTOR b,x,r;
    LIS_INT n,nodes,elements;
    double *xyz;
    int64_t *node;
    int32_t *dof;
} model;

static void model_free(model *m)
{
    if(m->K)lis_matrix_destroy(m->K);
    if(m->G)lis_matrix_destroy(m->G);
    if(m->b)lis_vector_destroy(m->b);
    if(m->x)lis_vector_destroy(m->x);
    if(m->r)lis_vector_destroy(m->r);
    free(m->xyz);free(m->node);free(m->dof);
    memset(m,0,sizeof(*m));
}

/* Stiffness and geometric stiffness for the stress sxx=-1; 11 shape functions. */
static void element(const double h[3],double k[33][33],double g[33][33])
{
    const double E=1,nu=.3,la=E*nu/(1+nu)/(1-2*nu),mu=E/2/(1+nu),p=1/sqrt(3.);
    int q,a,b,i,j;
    memset(k,0,33*33*sizeof(double));memset(g,0,33*33*sizeof(double));
    for(q=0;q<8;q++) {
        const double s[3]={q&1?p:-p,q&2?p:-p,q&4?p:-p},w=h[0]*h[1]*h[2]/8;
        double d[11][3];
        memset(d,0,sizeof(d));
        for(a=0;a<8;a++) {
            const double c[3]={a&1?1.:-1.,a&2?1.:-1.,a&4?1.:-1.};
            for(i=0;i<3;i++)d[a][i]=c[i]/8*(1+c[(i+1)%3]*s[(i+1)%3])*(1+c[(i+2)%3]*s[(i+2)%3])*2/h[i];
        }
        for(a=0;a<3;a++)d[8+a][a]=-2*s[a]*2/h[a];
        for(a=0;a<11;a++)for(b=0;b<11;b++) {
            const double dot=d[a][0]*d[b][0]+d[a][1]*d[b][1]+d[a][2]*d[b][2];
            for(i=0;i<3;i++) {
                for(j=0;j<3;j++)k[3*a+i][3*b+j]+=w*(la*d[a][i]*d[b][j]+mu*d[a][j]*d[b][i]+(i==j)*mu*dot);
                g[3*a+i][3*b+i]-=w*d[a][0]*d[b][0];
            }
        }
    }
}

/* shuffle: numbers the two faces of a wall in changing order.
 * soft: stiffness of the far half. skew: unsymmetric part. */
static int model_create(model *m,int nx,int ny,int nz,const double size[3],int shuffle,double soft,double skew)
{
    const double h[3]={size[0]/nx,size[1]/ny,size[2]/nz};
    double k[33][33],g[33][33];
    const int plane=(nx+1)*(ny+1);
    LIS_INT *eq;
    int e,i,j,l,a,b,ok=0;
    memset(m,0,sizeof(*m));
    m->nodes=plane*(nz+1);m->elements=nx*ny*nz;
    eq=malloc((3*(size_t)m->nodes)*sizeof(*eq));
    m->xyz=malloc(3*(size_t)m->nodes*sizeof(double));
    CHECK(eq && m->xyz);
#define NODE(i,j,l) (shuffle && ((i)*7+(j)*3)%5<2 ? (nz-(l))*plane+(j)*(nx+1)+(i) : (l)*plane+(j)*(nx+1)+(i))
    for(l=0;l<=nz;l++)for(j=0;j<=ny;j++)for(i=0;i<=nx;i++) {
        const int at=NODE(i,j,l);
        m->xyz[3*at]=i*h[0];m->xyz[3*at+1]=j*h[1];m->xyz[3*at+2]=l*h[2];
    }
    for(a=0;a<m->nodes;a++)for(i=0;i<3;i++)eq[3*a+i]=m->xyz[3*a]==0?-1:m->n++;
    e=m->n;m->n+=9*m->elements;
    m->node=malloc((size_t)m->n*sizeof(*m->node));m->dof=malloc((size_t)m->n*sizeof(*m->dof));
    CHECK(m->node && m->dof);
    for(i=0;i<m->n;i++){m->node[i]=-1;m->dof[i]=LIS_AMG_DOF_EXCLUDED;}
    for(a=0;a<m->nodes;a++)for(i=0;i<3;i++)if(eq[3*a+i]>=0){m->node[eq[3*a+i]]=a;m->dof[eq[3*a+i]]=i;}
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&m->K) && !lis_matrix_set_size(m->K,0,m->n));
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&m->G) && !lis_matrix_set_size(m->G,0,m->n));
    element(h,k,g);
    for(l=0;l<nz;l++)for(j=0;j<ny;j++)for(i=0;i<nx;i++) {
        const double f=2*i<nx?1:soft;
        LIS_INT at[33];
        for(a=0;a<8;a++)for(b=0;b<3;b++)at[3*a+b]=eq[3*NODE(i+(a&1),j+(a>>1&1),l+(a>>2))+b];
        for(a=0;a<9;a++)at[24+a]=e++;
        for(a=0;a<33;a++)for(b=0;b<33;b++)if(at[a]>=0 && at[b]>=0)
            CHECK(!lis_matrix_set_value(LIS_ADD_VALUE,at[a],at[b],f*k[a][b]*(1+(a>b)*skew),m->K) &&
                  !lis_matrix_set_value(LIS_ADD_VALUE,at[a],at[b],g[a][b],m->G));
    }
    CHECK(!lis_matrix_set_type(m->K,LIS_MATRIX_CSR) && !lis_matrix_assemble(m->K));
    CHECK(!lis_matrix_set_type(m->G,LIS_MATRIX_CSR) && !lis_matrix_assemble(m->G));
    CHECK(!lis_vector_duplicate(m->K,&m->b) && !lis_vector_duplicate(m->K,&m->x) && !lis_vector_duplicate(m->K,&m->r));
    for(i=0;i<m->n;i++)m->b->value[i]=m->dof[i]==2?1e-3:0;
    ok=1;
done:
    free(eq);
    return ok;
}
static double residual(model *m)
{
    LIS_REAL r,b;
    if(lis_matvec(m->K,m->x,m->r) || lis_vector_xpay(m->b,-1,m->r) || lis_vector_nrm2(m->r,&r) || lis_vector_nrm2(m->b,&b))return 1;
    return r/b;
}
static lis_sc_status create(model *m,const char *options,lis_sc_solver_session **s,lis_sc_elastic_info *info)
{
    return lis_sc_solver_session_create_elastic(m->K,m->nodes,m->xyz,m->node,m->dof,options,s,info);
}

static int check_solve(const char *name,const int e[3],const double size[3],int shuffle,double skew,
                       int node_size,int modes,int most,int *iterations)
{
    model m,next;
    lis_sc_solver_session *s=NULL;
    lis_sc_elastic_info info;
    lis_sc_solver_report report;
    const char *options=skew!=0?"-i fgmres -restart 60 -tol 1e-10":node_size==6?"-tol 1e-7":"-tol 1e-10";
    const double tol=node_size==6?1e-6:1e-9;
    int ok=0;
    memset(&next,0,sizeof(next));
    CHECK(model_create(&m,e[0],e[1],e[2],size,shuffle,1,skew));
    CHECK(create(&m,options,&s,&info)==LIS_SC_OK && s);
    CHECK(lis_sc_solver_session_solve(s,m.b,m.x,tol)==LIS_SC_OK);
    CHECK(lis_sc_solver_session_get_report(s,&report)==LIS_SC_OK);
    printf("%s: n=%d eliminated=%d node_size=%d modes=%d iterations=%d\n",name,(int)m.n,(int)info.eliminated,
        (int)info.node_size,(int)info.modes,(int)report.iterations);
    CHECK(info.eliminated>=9*m.elements && info.reduced==m.n-info.eliminated);
    CHECK(info.node_size==node_size && info.modes>=modes && report.iterations<=most && residual(&m)<=tol);
    *iterations=report.iterations;
    /* new values */
    CHECK(model_create(&next,e[0],e[1],e[2],size,shuffle,.3,skew));
    CHECK(lis_sc_solver_session_refresh(s,next.K)==LIS_SC_OK);
    CHECK(lis_sc_solver_session_solve(s,next.b,next.x,tol)==LIS_SC_OK && residual(&next)<=tol);
    /* another pattern */
    model_free(&next);
    CHECK(model_create(&next,e[0]-1,e[1],e[2],size,shuffle,1,skew));
    CHECK(lis_sc_solver_session_refresh(s,next.K)!=LIS_SC_OK);
    CHECK(lis_sc_solver_session_solve(s,m.b,m.x,1)==LIS_SC_OK);
    ok=1;
done:
    lis_sc_solver_session_destroy(s);
    model_free(&m);model_free(&next);
    return ok;
}

static int check_buckling(void)
{
    enum { MODES=3 };
    const double size[3]={10,4,.05};
    model m;
    lis_sc_solver_session *s=NULL;
    LIS_SOLVER plain=NULL;
    LIS_AMG_BASIS_DIAGNOSTICS diag={0};
    LIS_VECTOR x[MODES]={NULL},y[MODES]={NULL},u=NULL;
    LIS_SCALAR f[MODES],g[MODES];
    LIS_REAL r[MODES],a,c;
    LIS_INT iter,other,status;
    int i,ok=0;
    CHECK(model_create(&m,24,12,1,size,1,1,0) && !lis_vector_duplicate(m.K,&u));
    for(i=0;i<MODES;i++)CHECK(!lis_vector_duplicate(m.K,&x[i]) && !lis_vector_duplicate(m.K,&y[i]));
    CHECK(create(&m,NULL,&s,NULL)==LIS_SC_OK && s);
#ifdef LIS_TEST_OOM
    /* Both the forward and backward elimination need scratch space. */
    for(i=0;i<4;i++){
        LIS_INT err;
        lis_sc_test_fail_after(i);
        err=lis_gesolve_buckling_condensed(m.K,m.G,MODES,x,s,200,1e-5,f,r,&iter);
        lis_sc_test_fail_after(-1);
        CHECK(err==LIS_OUT_OF_MEMORY);
        CHECK(!lis_solver_get_status(lis_sc_solver_session_get_solver(s),&status) && status==err);
    }
#endif
    CHECK(!lis_gesolve_buckling_condensed(m.K,m.G,MODES,x,s,200,1e-5,f,r,&iter));
    CHECK(!lis_solver_get_status(lis_sc_solver_session_get_solver(s),&status) && status==LIS_SUCCESS);
    /* the same problem without elimination */
    CHECK(!lis_solver_create(&plain) &&
        !lis_solver_set_option("-i cg -p mfamg -mfamg_smoothed_aggregation 2 -mfamg_block_size 3",plain));
    for(i=0;i<m.n;i++)if(m.node[i]<0)m.node[i]=0;
    CHECK(!lis_solver_prepare_amg_rigid_body_basis(m.K,plain,m.nodes,m.xyz,m.node,m.dof,NULL,1e-10,&diag));
    CHECK(!lis_gesolve_buckling(m.K,m.G,MODES,y,plain,2000,1e-5,g,r,&other) && !plain->retcode);
    printf("buckling: %d iterations, without elimination %d, factors",(int)iter,(int)other);
    for(i=0;i<MODES;i++) {
        printf(" %.9g %.9g",(double)f[i],(double)g[i]);
        CHECK(f[i]>0 && fabs(f[i]-g[i])<=1e-5*f[i]);
        CHECK(!lis_matvec(m.K,x[i],u) && !lis_matvec(m.G,x[i],m.r) && !lis_vector_nrm2(u,&a) &&
              !lis_vector_axpy(f[i],m.r,u) && !lis_vector_nrm2(u,&c) && c<=1e-2*a);
    }
    puts("");
    CHECK(iter<other);
    /* converged modes are good start vectors; another matrix size is refused */
    CHECK(!lis_gesolve_buckling_condensed(m.K,m.G,MODES,x,s,200,1e-4,f,r,&other) && other<=3);
    CHECK(lis_gesolve_buckling_condensed(m.K,m.G,MODES,x,NULL,200,1e-4,f,r,&other)==LIS_ERR_ILL_ARG);
    CHECK(lis_gesolve_buckling_condensed(lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(s)),
        m.G,MODES,x,s,200,1e-4,f,r,&other)==LIS_ERR_ILL_ARG);
    ok=1;
done:
    for(i=0;i<MODES;i++){if(x[i])lis_vector_destroy(x[i]);if(y[i])lis_vector_destroy(y[i]);}
    if(u)lis_vector_destroy(u);
    if(plain)lis_solver_destroy(plain);
    lis_sc_solver_session_destroy(s);
    model_free(&m);
    return ok;
}

static int check_arguments(void)
{
    const double size[3]={3,3,3};
    model m;
    lis_sc_solver_session *s=NULL,*t=NULL;
    lis_sc_elastic_info info;
    LIS_MATRIX S;
    int64_t *node=NULL;
    int32_t *dof=NULL,keep;
    LIS_INT i;
    int ok=0;
    CHECK(model_create(&m,4,4,4,size,0,1,0));
    CHECK(create(&m,"-mfamg_smoothed_aggregation 9",&s,&info)!=LIS_SC_OK && !s);
    CHECK(create(&m,NULL,NULL,&info)==LIS_SC_BAD_ARGUMENT);
    keep=m.dof[0];m.dof[0]=LIS_AMG_DOF_RX;
    CHECK(create(&m,NULL,&s,&info)==LIS_SC_BAD_ARGUMENT && !s);
    m.dof[0]=keep;
    CHECK(create(&m,NULL,&s,&info)==LIS_SC_OK && s);
    /* nothing internal is left */
    S=lis_sc_lis_matrix(lis_sc_solver_session_get_condensation(s));
    node=calloc((size_t)S->n,sizeof(*node));dof=calloc((size_t)S->n,sizeof(*dof));
    CHECK(node && dof);
    for(i=0;i<S->n;i++)dof[i]=i%3;
    CHECK(lis_sc_solver_session_create_elastic(S,m.nodes,m.xyz,node,dof,NULL,&t,&info)==LIS_SC_OK);
    CHECK(!t && !info.eliminated && info.reduced==S->n);
    CHECK(lis_sc_solver_session_refresh(NULL,m.K)==LIS_SC_BAD_ARGUMENT);
    ok=1;
done:
    free(node);free(dof);
    lis_sc_solver_session_destroy(s);lis_sc_solver_session_destroy(t);
    model_free(&m);
    return ok;
}

int main(int argc,char **argv)
{
    const int plate[3]={24,12,1},block[3]={8,6,6};
    const double thin[3]={10,5,.2},thick[3]={8,6,6};
    int a=0,b=0,c=0,ok;
    if(lis_initialize(&argc,&argv))return 1;
#ifdef _OPENMP
    if(omp_get_max_threads()>4)omp_set_num_threads(4);
#endif
    ok=check_solve("plate",plate,thin,0,0,6,9,60,&a);
    /* The side of a wall must not depend on the numbering. */
    ok=check_solve("plate, mixed numbering",plate,thin,1,0,6,9,60,&b) && ok;
    if(ok && b>a+2){fprintf(stderr,"FAIL: numbering\n");ok=0;}
    ok=check_solve("block",block,thick,0,0,3,6,40,&c) && ok;
    ok=check_solve("block, unsymmetric",block,thick,0,.02,3,6,40,&c) && ok;
    ok=check_buckling() && ok;
    ok=check_arguments() && ok;
    lis_finalize();
    puts(ok?"PASS":"FAIL");
    return !ok;
}
#endif
