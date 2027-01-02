/* lis_rigid_body_modes() and lis_solver_bind_rigid_body_nullspace() on trusses. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_nullspace_candidates.h"

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
int main(void) { puts("SKIP: needs a serial real FP64 build");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)
enum { M=4,NODES=M*M*M,N=6*NODES };   /* two cubes of nodes */

typedef struct { LIS_MATRIX A;double xyz[3*2*NODES];int64_t node[N];int32_t dof[N];LIS_INT part[N]; } model;

static int bar(model *m,int a,int b,double k)
{
    double d[3],l=0;
    int i,j;
    for(i=0;i<3;i++){d[i]=m->xyz[3*b+i]-m->xyz[3*a+i];l+=d[i]*d[i];}
    for(i=0;i<3;i++)for(j=0;j<3;j++) {
        const double v=k*d[i]*d[j]/l;
        if(lis_matrix_set_value(LIS_ADD_VALUE,3*a+i,3*a+j,v,m->A) || lis_matrix_set_value(LIS_ADD_VALUE,3*b+i,3*b+j,v,m->A) ||
           lis_matrix_set_value(LIS_ADD_VALUE,3*a+i,3*b+j,-v,m->A) || lis_matrix_set_value(LIS_ADD_VALUE,3*b+i,3*a+j,-v,m->A))return 0;
    }
    return 1;
}
/* link: springs between the cubes. fixed: supports of the first and the second. */
static int create(model *m,double link,int fixed0,int fixed1)
{
    int c,i,j,k,a,b;
    m->A=NULL;
    for(c=0;c<2;c++)for(i=0;i<M;i++)for(j=0;j<M;j++)for(k=0;k<M;k++) {
        a=c*NODES+(i*M+j)*M+k;
        m->xyz[3*a]=i+1000+c*(M+.5);m->xyz[3*a+1]=j+.1*i;m->xyz[3*a+2]=k-.05*j;
    }
    for(i=0;i<N;i++){m->node[i]=i/3;m->dof[i]=i%3;m->part[i]=i<N/2?7:-3+5;}
    if(lis_matrix_create(LIS_COMM_WORLD,&m->A) || lis_matrix_set_size(m->A,0,N))return 0;
    for(c=0;c<2;c++)for(a=0;a<NODES;a++)for(b=a+1;b<NODES;b++) {
        const int dx=abs(a/(M*M)-b/(M*M)),dy=abs(a/M%M-b/M%M),dz=abs(a%M-b%M);
        if(dx<2 && dy<2 && dz<2 && !bar(m,c*NODES+a,c*NODES+b,1))return 0;
    }
    for(c=0;c<2;c++)if(c?fixed1:fixed0)for(i=0;i<9;i++)
        if(lis_matrix_set_value(LIS_ADD_VALUE,c*N/2+i,c*N/2+i,1.,m->A) || lis_matrix_set_value(LIS_ADD_VALUE,c*N/2+3*M*M*(M-1)+i,c*N/2+3*M*M*(M-1)+i,1.,m->A))return 0;
    if(link>0)for(j=0;j<M;j++)for(k=0;k<M;k++)
        for(i=0;i<3;i++)if(!bar(m,(M-1)*M*M+j*M+k,NODES+((j+i/2)%M)*M+(k+i)%M,link))return 0;
    return !lis_matrix_set_type(m->A,LIS_MATRIX_CSR) && !lis_matrix_assemble(m->A);
}

static int check_modes(void)
{
    model m;
    LIS_VECTOR v[12]={NULL},u=NULL;
    LIS_INT group[12],count=0,i,j,single[N];
    LIS_SCALAR dot;
    LIS_REAL norm;
    int ok=0;
    CHECK(create(&m,0,0,0) && !lis_vector_duplicate(m.A,&u));
    CHECK(!lis_rigid_body_modes(m.A,2*NODES,m.xyz,m.node,m.dof,m.part,12,v,group,&count) && count==12);
    for(i=0;i<12;i++) {
        CHECK(group[i]==i/6);
        for(j=0;j<12;j++)CHECK(!lis_vector_dot(v[i],v[j],&dot) && fabs(dot-(i==j))<=1e-12);
        for(j=0;j<N;j++)CHECK((j<N/2)==(i<6) || v[i]->value[j]==0);
        CHECK(!lis_matvec(m.A,v[i],u) && !lis_vector_nrm2(u,&norm) && norm<=1e-12);
    }
    for(i=0;i<12;i++){lis_vector_destroy(v[i]);v[i]=NULL;}
    CHECK(!lis_rigid_body_modes(m.A,2*NODES,m.xyz,m.node,m.dof,NULL,12,v,NULL,&count) && count==6);
    for(i=0;i<6;i++){lis_vector_destroy(v[i]);v[i]=NULL;}
    /* one node has no rotation; equations without a part have no mode */
    for(i=0;i<N;i++)single[i]=i<3?0:-1;
    /* Unassigned and excluded equations have no geometry. */
    m.node[3]=-1;m.node[4]=INT64_MAX;m.dof[4]=LIS_AMG_DOF_EXCLUDED;
    CHECK(!lis_rigid_body_modes(m.A,2*NODES,m.xyz,m.node,m.dof,single,3,v,group,&count) && count==3);
    for(i=0;i<3;i++){lis_vector_destroy(v[i]);v[i]=NULL;}
    m.node[3]=m.node[4]=1;m.dof[4]=1;
    CHECK(lis_rigid_body_modes(m.A,INT64_MAX,m.xyz,m.node,m.dof,m.part,12,v,group,&count)==LIS_ERR_ILL_ARG);
    CHECK(lis_rigid_body_modes(m.A,2*NODES,m.xyz,m.node,m.dof,m.part,11,v,group,&count) && !count && !v[0]);
    CHECK(lis_rigid_body_modes(m.A,NODES,m.xyz,m.node,m.dof,m.part,12,v,group,&count)==LIS_ERR_ILL_ARG);
    for(i=0;i<N;i++)single[i]=i/3;
    CHECK(lis_rigid_body_modes(m.A,2*NODES,m.xyz,m.node,m.dof,single,12,v,group,&count) && !count);
    ok=1;
done:
    for(i=0;i<12;i++)if(v[i])lis_vector_destroy(v[i]);
    if(u)lis_vector_destroy(u);
    if(m.A)lis_matrix_destroy(m.A);
    return ok;
}

static int check_bind(const char *name,double link,int fixed0,int fixed1,int parts,int given,int exact,int near)
{
    model m;
    LIS_SOLVER s=NULL;
    LIS_RIGID_BODY_DIAGNOSTICS d;
    LIS_INT dim=-1,policy;
    int ok=0;
    CHECK(create(&m,link,fixed0,fixed1) && !lis_solver_create(&s));
    CHECK(!lis_solver_bind_rigid_body_nullspace(m.A,s,2*NODES,m.xyz,m.node,m.dof,given?m.part:NULL,1e-11,1e-5,1e-12,
        LIS_NULLSPACE_CANDIDATE_BIND_LEFT|LIS_NULLSPACE_CANDIDATE_BIND_NEAR,&d));
    printf("%s: parts=%d candidates=%d exact=%d near=%d left=%d\n",name,(int)d.part_count,(int)d.candidate_count,
        (int)d.classifier.exact_count,(int)d.classifier.near_count,(int)d.classifier.left_exact_count);
    CHECK(d.part_count==parts && d.candidate_count==6*parts && d.operator_norm>0);
    CHECK(d.classifier.exact_count==exact && d.classifier.near_count==near && d.classifier.left_exact_count==exact);
    CHECK(!lis_solver_get_nullspace_dim(s,&dim) && dim==exact && s->near_nullspace_dim==near);
    CHECK(!lis_solver_get_rhs_compatibility_policy(s,&policy) &&
          policy==(exact?LIS_RHS_POLICY_PROJECT:LIS_RHS_POLICY_ASSUME_COMPATIBLE));
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    if(m.A)lis_matrix_destroy(m.A);
    return ok;
}

/* A floating body with a load that is not balanced. */
static int check_solve(void)
{
    model m;
    LIS_SOLVER s=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL,modes[12]={NULL};
    LIS_INT i,count=0,status;
    LIS_SCALAR dot;
    LIS_REAL rn,bn;
    int ok=0;
    CHECK(create(&m,0,1,0) && !lis_solver_create(&s) && !lis_vector_duplicate(m.A,&b) &&
          !lis_vector_duplicate(m.A,&x) && !lis_vector_duplicate(m.A,&r));
    for(i=0;i<N;i++)b->value[i]=(i*29)%17-5;
    CHECK(!lis_solver_set_option("-i fgmres -p jacobi -restart 80 -tol 1e-10",s));
    CHECK(!lis_solver_bind_rigid_body_nullspace(m.A,s,2*NODES,m.xyz,m.node,m.dof,NULL,1e-11,1e-5,1e-12,
        LIS_NULLSPACE_CANDIDATE_BIND_LEFT,NULL));
    CHECK(!lis_solve(m.A,b,x,s) && !lis_solver_get_status(s,&status) && !status);
    /* the residual is the unbalanced part of the load: a combination of the free modes */
    CHECK(!lis_rigid_body_modes(m.A,2*NODES,m.xyz,m.node,m.dof,m.part,12,modes,NULL,&count));
    CHECK(!lis_matvec(m.A,x,r) && !lis_vector_xpay(b,-1,r) && !lis_vector_nrm2(b,&bn) && !lis_vector_nrm2(r,&rn) && rn>1e-3*bn);
    for(i=6;i<12;i++)CHECK(!lis_vector_dot(modes[i],r,&dot) && !lis_vector_axpy(-dot,modes[i],r));
    CHECK(!lis_vector_nrm2(r,&rn) && rn<=1e-8*bn);
    ok=1;
done:
    for(i=0;i<12;i++)if(modes[i])lis_vector_destroy(modes[i]);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(r)lis_vector_destroy(r);
    if(s)lis_solver_destroy(s);
    if(m.A)lis_matrix_destroy(m.A);
    return ok;
}

int main(int argc,char **argv)
{
    int ok;
    if(lis_initialize(&argc,&argv))return 1;
    ok=check_modes();
    ok=check_bind("free, separate",0,0,0,2,0,12,0) && ok;
    ok=check_bind("one supported",0,1,0,2,0,6,0) && ok;
    ok=check_bind("both supported",0,1,1,2,0,0,0) && ok;
    ok=check_bind("joined, free",1,0,0,1,0,6,0) && ok;
    /* soft springs join the graph; labels keep the parts apart */
    ok=check_bind("soft springs, free",1e-7,0,0,2,1,6,6) && ok;
    ok=check_bind("soft springs, one supported",1e-7,1,0,2,1,0,6) && ok;
    ok=check_solve() && ok;
    lis_finalize();
    puts(ok?"PASS":"FAIL");
    return !ok;
}
#endif
