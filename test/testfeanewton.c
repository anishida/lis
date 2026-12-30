/* Newton loop with the FEA profile AUTO_V4 and Eisenstat-Walker forcing.
 * Example and test: a bar of eight-node bricks, clamped at one end and loaded
 * at the other, with a shear modulus that falls with the strain,
 * mu(q)=1/(1+q)^(2/5), q=c*dev(e):dev(e). Small strains, symmetric tangent.
 *
 *   testfeanewton [nx ny nz increments load fixed_tol newton_tol]
 *
 * Compares a fixed linear tolerance with the forcing term. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_nullspace_candidates.h"
#include "lis_solver_options.h"

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
int main(void) { puts("SKIP: AUTO_V4 needs a serial real FP64 build with 32-bit indices");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)

typedef struct {
    int nx,ny,nz,n;
    int *slot;          /* 27 neighbour slots of each node, -1 if absent */
    LIS_MATRIX K;
    double grad[8][8][3],weight;    /* [Gauss point][node][direction] */
} MODEL;

typedef struct { int newton,linear,cuts;double linear_time,time; } STAT;

static int node_id(const MODEL *m,int i,int j,int k) { return (i*(m->ny+1)+j)*(m->nz+1)+k; }

static int model_create(MODEL *m,int nx,int ny,int nz)
{
    LIS_INT *ptr=NULL,*index=NULL;
    LIS_SCALAR *value=NULL;
    int nodes=(nx+1)*(ny+1)*(nz+1),i,j,k,s,p,q,a,g,nnz=0,ok=0;
    const double gp=1/sqrt(3.);
    memset(m,0,sizeof(*m));
    m->nx=nx;m->ny=ny;m->nz=nz;m->n=3*nodes;m->weight=.125;
    for(g=0;g<8;g++) for(a=0;a<8;a++) for(p=0;p<3;p++) {
        double v=.25;
        for(q=0;q<3;q++) {
            double sign=(a>>(2-q))&1?1:-1,x=(g>>(2-q))&1?gp:-gp;
            v*=q==p?sign:1+sign*x;
        }
        m->grad[g][a][p]=v;     /* unit cubes: d(xi)/dx = 2 */
    }
    m->slot=(int *)malloc(27*(size_t)nodes*sizeof(int));
    ptr=(LIS_INT *)lis_malloc((m->n+1)*sizeof(LIS_INT),"testfeanewton::ptr");
    index=(LIS_INT *)lis_malloc(81*(size_t)m->n*sizeof(LIS_INT),"testfeanewton::index");
    value=(LIS_SCALAR *)lis_malloc(81*(size_t)m->n*sizeof(LIS_SCALAR),"testfeanewton::value");
    CHECK(m->slot && ptr && index && value);
    for(i=0;i<=nx;i++) for(j=0;j<=ny;j++) for(k=0;k<=nz;k++) {
        int row=node_id(m,i,j,k),near[27],count=0;
        for(s=0;s<27;s++) {
            int u=i+s/9-1,v=j+s/3%3-1,w=k+s%3-1;
            m->slot[27*row+s]=-1;
            if(u<0 || v<0 || w<0 || u>nx || v>ny || w>nz) continue;
            m->slot[27*row+s]=count;
            near[count++]=node_id(m,u,v,w);
        }
        for(p=0;p<3;p++) {
            ptr[3*row+p]=nnz;
            for(s=0;s<count;s++) for(q=0;q<3;q++) { index[nnz]=3*near[s]+q;value[nnz++]=0; }
        }
    }
    ptr[m->n]=nnz;
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&m->K) && !lis_matrix_set_size(m->K,0,m->n));
    CHECK(!lis_matrix_set_csr(nnz,ptr,index,value,m->K));
    ptr=index=NULL;value=NULL;
    CHECK(!lis_matrix_assemble(m->K));
    ok=1;
done:
    if(ptr)lis_free(ptr);
    if(index)lis_free(index);
    if(value)lis_free(value);
    return ok;
}

static void model_destroy(MODEL *m)
{
    if(m->K)lis_matrix_destroy(m->K);
    free(m->slot);
}

/* force = internal force of u. With tangent set, K = its derivative. The
 * clamped equations are those of the nodes with i=0. */
static void assemble(MODEL *m,const double *u,double *force,int tangent)
{
    const double bulk=5./3,c=2.5e3,power=.4;
    LIS_MATRIX K=m->K;
    int i,j,k,a,b,g,p,q,r,face=(m->ny+1)*(m->nz+1);
    memset(force,0,m->n*sizeof(double));
    if(tangent)memset(K->value,0,K->nnz*sizeof(double));
    for(i=0;i<m->nx;i++) for(j=0;j<m->ny;j++) for(k=0;k<m->nz;k++) {
        int id[8];
        double ke[24][24];
        for(a=0;a<8;a++) id[a]=node_id(m,i+(a>>2),j+(a>>1&1),k+(a&1));
        memset(ke,0,sizeof(ke));
        for(g=0;g<8;g++) {
            double (*d)[3]=m->grad[g],h[3][3]={{0}},dev[3][3],trace,x=0,mu,slope,flux[8][3];
            for(a=0;a<8;a++) for(p=0;p<3;p++) for(q=0;q<3;q++) h[p][q]+=u[3*id[a]+p]*d[a][q];
            trace=h[0][0]+h[1][1]+h[2][2];
            for(p=0;p<3;p++) for(q=0;q<3;q++) {
                dev[p][q]=.5*(h[p][q]+h[q][p])-(p==q?trace/3:0);
                x+=c*dev[p][q]*dev[p][q];
            }
            mu=pow(1+x,-power);
            slope=-4*power*c*mu/(1+x);      /* 4 d(mu)/d(dev:dev) */
            for(a=0;a<8;a++) for(p=0;p<3;p++) {
                flux[a][p]=0;
                for(q=0;q<3;q++) flux[a][p]+=dev[p][q]*d[a][q];
                force[3*id[a]+p]+=m->weight*(bulk*trace*d[a][p]+2*mu*flux[a][p]);
            }
            if(!tangent) continue;
            for(a=0;a<8;a++) for(b=0;b<8;b++) {
                double dot=d[a][0]*d[b][0]+d[a][1]*d[b][1]+d[a][2]*d[b][2];
                for(p=0;p<3;p++) for(q=0;q<3;q++)
                    ke[3*a+p][3*b+q]+=m->weight*((bulk-2*mu/3)*d[a][p]*d[b][q]+
                        mu*(d[a][q]*d[b][p]+(p==q?dot:0))+slope*flux[a][p]*flux[b][q]);
            }
        }
        if(tangent) for(a=0;a<8;a++) for(b=0;b<8;b++) {
            int s=9*((b>>2)-(a>>2)+1)+3*((b>>1&1)-(a>>1&1)+1)+(b&1)-(a&1)+1;
            int at=3*m->slot[27*id[a]+s];
            for(p=0;p<3;p++) for(q=0;q<3;q++) K->value[K->ptr[3*id[a]+p]+at+q]+=ke[3*a+p][3*b+q];
        }
    }
    for(i=0;i<3*face;i++) force[i]=0;
    if(tangent) for(i=0;i<6*face;i++) for(r=K->ptr[i];r<K->ptr[i+1];r++)
        if(i<3*face || K->index[r]<3*face) K->value[r]=i==K->index[r];
}

static double residual(MODEL *m,const double *u,const double *load,double factor,double *f,int tangent)
{
    double s=0;
    int i;
    assemble(m,u,f,tangent);
    for(i=0;i<m->n;i++) { f[i]=factor*load[i]-f[i];s+=f[i]*f[i]; }
    return sqrt(s);
}

/* forcing=0: linear tolerance fixed. forcing=1: Eisenstat-Walker. */
static int newton(MODEL *m,const double *load,int increments,int forcing,double fixed,
                  double newton_tol,double *u,STAT *stat)
{
    LIS_SOLVER s=NULL;
    LIS_VECTOR rhs=NULL,du=NULL;
    LIS_FEA_PROFILE_INPUT in;
    LIS_FEA_PROFILE_DECISION profile;
    LIS_AMG_BASIS_DIAGNOSTICS basis;
    double *xyz=(double *)malloc(m->n*sizeof(double)),*trial=(double *)malloc(m->n*sizeof(double));
    int64_t *node=(int64_t *)malloc(m->n*sizeof(int64_t));
    int32_t *dof=(int32_t *)malloc(m->n*sizeof(int32_t));
    double center[3],total=0,start=lis_wtime();
    char text[64];
    int i,inc,it,cut,ok=0;
    memset(stat,0,sizeof(*stat));
    CHECK(xyz && trial && node && dof);
    CHECK(!lis_solver_create(&s) && !lis_vector_duplicate(m->K,&rhs) && !lis_vector_duplicate(m->K,&du));

    /* Once: rigid body modes, profile, options. */
    for(i=0;i<m->n/3;i++) {
        int p;
        xyz[3*i]=i/((m->ny+1)*(m->nz+1));
        xyz[3*i+1]=i/(m->nz+1)%(m->ny+1);
        xyz[3*i+2]=i%(m->nz+1);
        for(p=0;p<3;p++) { node[3*i+p]=i;dof[3*i+p]=xyz[3*i]>0?p:LIS_AMG_DOF_EXCLUDED; }
    }
    center[0]=.5*m->nx;center[1]=.5*m->ny;center[2]=.5*m->nz;
    memset(u,0,m->n*sizeof(double));
    residual(m,u,load,0,rhs->value,1);
    CHECK(!lis_matrix_mark_values_changed(m->K));
    CHECK(!lis_solver_prepare_amg_rigid_body_basis(m->K,s,m->n/3,xyz,node,dof,center,1e-9,&basis));
    memset(&in,0,sizeof(in));
    in.struct_size=sizeof(in);
    in.requested=LIS_FEA_PROFILE_AUTO_V4;
    in.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
    in.contact=LIS_FEA_CONTACT_NONE;
    in.n=m->n;
    in.basis_count=basis.accepted_count;
    in.symmetric_psd=1;
    in.cpu_serial_fp64_csr=1;
    CHECK(!lis_fea_select_profile(&in,&profile) && profile.profile==LIS_FEA_PROFILE_MFAMG_SA);
    CHECK(!lis_solver_set_option_replace(profile.options,s));
    sprintf(text,"-maxiter 1000 -tol %.3e",fixed);
    CHECK(!lis_solver_set_option(text,s));

    for(i=0;i<m->n;i++) total+=load[i]*load[i];
    total=sqrt(total);
    for(inc=1;inc<=increments;inc++) {
        double factor=(double)inc/increments,target=newton_tol*factor*total;
        double previous_norm=0,previous_eta=0,norm,eta=fixed;   /* reset per increment */
        norm=residual(m,u,load,factor,rhs->value,1);
        for(it=0;norm>target;it++) {
            LIS_INT iter,status;
            double step=1,next=0,t;
            CHECK(it<40);
            CHECK(!lis_matrix_mark_values_changed(m->K));
            if(forcing) {
                /* No more accuracy than the Newton test needs. */
                double lower=fmax(1e-8,fmin(.1,.5*target/norm));
                CHECK(!lis_solver_set_eisenstat_walker(s,norm,previous_norm,previous_eta,lower,.1,&eta));
            }
            CHECK(!lis_vector_set_all(0,du));
            t=lis_wtime();
            CHECK(!lis_solve_sequence(m->K,rhs,du,s));
            stat->linear_time+=lis_wtime()-t;
            CHECK(!lis_solver_get_status(s,&status) && !status && !lis_solver_get_iter(s,&iter));
            stat->linear+=iter;stat->newton++;
            /* Halve the step until the residual falls. */
            for(cut=0;cut<12;cut++,step*=.5) {
                for(i=0;i<m->n;i++) trial[i]=u[i]+step*du->value[i];
                next=residual(m,trial,load,factor,rhs->value,0);
                if(next<(1-1e-4*step)*norm) break;
            }
            CHECK(cut<12);
            stat->cuts+=cut;
            memcpy(u,trial,m->n*sizeof(double));
            previous_norm=norm;previous_eta=eta;    /* step accepted */
            norm=next;
            if(norm>target) residual(m,u,load,factor,rhs->value,1);
        }
    }
    stat->time=lis_wtime()-start;
    ok=1;
done:
    if(s)lis_solver_destroy(s);
    if(rhs)lis_vector_destroy(rhs);
    if(du)lis_vector_destroy(du);
    free(xyz);free(trial);free(node);free(dof);
    return ok;
}

int main(int argc,char **argv)
{
    MODEL m;
    STAT s[2];
    double *load=NULL,*u[2]={NULL,NULL},diff=0,size=0;
    double level=5e-3,fixed=1e-6,newton_tol=1e-6;
    int nx=10,ny=4,nz=4,increments=3,i,j,k,ok=0;
    memset(&m,0,sizeof(m));
    if(lis_initialize(&argc,&argv))return 1;
    if(argc>3) { nx=atoi(argv[1]);ny=atoi(argv[2]);nz=atoi(argv[3]); }
    if(argc>4)increments=atoi(argv[4]);
    if(argc>5)level=atof(argv[5]);
    if(argc>6)fixed=atof(argv[6]);
    if(argc>7)newton_tol=atof(argv[7]);
    CHECK(nx>0 && ny>0 && nz>0 && increments>0 && model_create(&m,nx,ny,nz));
    load=(double *)calloc(m.n,sizeof(double));
    CHECK(load);
    /* Transverse traction on the free end. */
    for(j=0;j<ny;j++) for(k=0;k<nz;k++) for(i=0;i<4;i++) load[3*node_id(&m,nx,j+i/2,k+i%2)+2]+=.25*level;
    for(i=0;i<2;i++) {
        u[i]=(double *)malloc(m.n*sizeof(double));
        CHECK(u[i] && newton(&m,load,increments,i,fixed,newton_tol,u[i],&s[i]));
        printf("%-16s newton %3d  linear %5d  cuts %d  linear %.3f s  total %.3f s\n",
               i?"Eisenstat-Walker":"fixed tolerance",s[i].newton,s[i].linear,s[i].cuts,s[i].linear_time,s[i].time);
    }
    for(i=0;i<m.n;i++) { diff+=(u[0][i]-u[1][i])*(u[0][i]-u[1][i]);size+=u[0][i]*u[0][i]; }
    printf("n %d  difference of the solutions %.1e  largest strain scale %.1e\n",m.n,sqrt(diff/size),sqrt(size/m.n)/nx);
    CHECK(diff<=1e-8*size);
    if(argc<2) CHECK(s[1].linear<s[0].linear && s[1].newton<=s[0].newton+increments*2);
    ok=1;
done:
    free(load);free(u[0]);free(u[1]);
    model_destroy(&m);
    lis_finalize();
    return !ok;
}
#endif
