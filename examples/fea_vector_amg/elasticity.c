/* Structured Q1 linear elasticity benchmark, non-MPI real64/int32.
 * Unit cells, isotropic lambda=mu=1, homogeneous Dirichlet face x=0.
 * Component-major numbering deliberately makes nodal DOFs noncontiguous. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "lis_precon.h"
#include <math.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>

extern LIS_INT lis_precon_mfamg_get_hierarchy_info(LIS_PRECON,LIS_INT,LIS_INT *,
    LIS_INT *,LIS_INT *,LIS_INT *);
extern LIS_INT lis_precon_mfamg_get_operator_complexity_for_test(LIS_PRECON,double *);
extern LIS_INT lis_precon_create_mfamg_grouped_scalar_for_test(LIS_SOLVER,LIS_INT,const LIS_INT *,LIS_INT,LIS_PRECON *);

static void coords(int i,int side,int dim,int p[3])
{
    p[0]=i%side; i/=side; p[1]=i%side;
    p[2]=dim==3?i/side:0;
}
static int node(const int p[3],int side)
{
    return p[0]+side*(p[1]+side*p[2]);
}
static int valid(const int p[3],int side,int dim)
{
    return p[0]>=0 && p[0]<side && p[1]>=0 && p[1]<side &&
           (dim==2 ? p[2]==0 : p[2]>=0 && p[2]<side);
}
static void local_stiffness(int dim,double K[24][24])
{
    int corners=1<<dim,q,i,j,a,b,d,e;
    double x[3],grad[8][3],dot,g,w=1.0/corners;
    memset(K,0,24*24*sizeof(double));
    for(q=0;q<corners;q++){
        for(d=0;d<dim;d++)x[d]=0.5+((q>>d)&1?1:-1)*0.5/sqrt(3.0);
        for(i=0;i<corners;i++)
            for(d=0;d<dim;d++){
                g=(i>>d)&1?1.0:-1.0;
                for(e=0;e<dim;e++)if(e!=d)g*=((i>>e)&1)?x[e]:1-x[e];
                grad[i][d]=g;
            }
        for(i=0;i<corners;i++)for(j=0;j<corners;j++){
            dot=0;
            for(d=0;d<dim;d++)dot+=grad[i][d]*grad[j][d];
            for(a=0;a<dim;a++)for(b=0;b<dim;b++)
                K[i*dim+a][j*dim+b]+=w*(grad[i][a]*grad[j][b]
                      +(a==b?dot:0.0)+grad[i][b]*grad[j][a]);
        }
    }
}

/* Count only actual in-domain stencil positions. Keep structural zero
 * entries to avoid numerical sparsification and retain sorted full CSR. */
static LIS_INT build(int dim,int side,int nodes,LIS_MATRIX *out)
{
    LIS_MATRIX A=NULL;
    LIS_INT *ptr=NULL,*idx=NULL,rc=LIS_ERR_ILL_ARG,k=0;
    LIS_SCALAR *val=NULL;
    int n=dim*nodes,p[3],t[3],origin[3],a,b,c,d,e,i,j,dx,dy,dz,zlo,zhi,slot;
    int corners=1<<dim;
    int64_t total=0;
    double K[24][24],v[3][27];
    *out=NULL;
    zlo=dim==3?-1:0;zhi=dim==3?1:0;
    for(i=0;i<nodes;i++){
        coords(i,side,dim,p);
        if(p[0]==0){total+=dim;continue;}
        for(dz=zlo;dz<=zhi;dz++)for(dy=-1;dy<=1;dy++)for(dx=-1;dx<=1;dx++){
            t[0]=p[0]+dx;t[1]=p[1]+dy;t[2]=p[2]+dz;
            if(valid(t,side,dim)&&t[0]>0)total+=(int64_t)dim*dim;
        }
    }
    if(total<=0||total>=INT_MAX)return LIS_OUT_OF_MEMORY;
    if((rc=lis_matrix_create(LIS_COMM_WORLD,&A)) ||
       (rc=lis_matrix_set_size(A,0,n)) ||
       (rc=lis_matrix_malloc_csr(n,(LIS_INT)total,&ptr,&idx,&val)))goto done;
    local_stiffness(dim,K);
    for(c=0;c<dim;c++)for(i=0;i<nodes;i++){
        j=c*nodes+i;ptr[j]=k;coords(i,side,dim,p);
        if(p[0]==0){idx[k]=j;val[k++]=1.0;continue;}
        memset(v,0,sizeof(v));
        /* Each valid incident element contributes one row of its exact
         * 2^dim-point Gauss-integrated local elasticity stiffness. */
        for(a=0;a<corners;a++){
            for(e=0;e<3;e++)origin[e]=p[e]-((a>>e)&1);
            if(!valid(origin,side-1,dim))continue;
            for(b=0;b<corners;b++){
                dx=((b>>0)&1)-((a>>0)&1);
                dy=((b>>1)&1)-((a>>1)&1);
                dz=((b>>2)&1)-((a>>2)&1);
                slot=dx+1+3*(dy+1)+9*(dz+1);
                for(d=0;d<dim;d++)v[d][slot]+=K[a*dim+c][b*dim+d];
            }
        }
        for(d=0;d<dim;d++)for(dz=zlo;dz<=zhi;dz++)for(dy=-1;dy<=1;dy++)for(dx=-1;dx<=1;dx++){
            t[0]=p[0]+dx;t[1]=p[1]+dy;t[2]=p[2]+dz;
            if(!valid(t,side,dim)||t[0]==0)continue;
            if(k>=total){rc=LIS_ERR_ILL_ARG;goto done;}
            idx[k]=d*nodes+node(t,side);
            val[k++]=v[d][dx+1+3*(dy+1)+9*(dz+1)];
        }
    }
    ptr[n]=k;
    if(k!=total){rc=LIS_ERR_ILL_ARG;goto done;}
    rc=lis_matrix_set_csr(k,ptr,idx,val,A);if(rc)goto done;
    ptr=NULL;idx=NULL;val=NULL;
    rc=lis_matrix_assemble(A);if(rc)goto done;
    A->is_sorted=LIS_TRUE;*out=A;A=NULL;
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(val)lis_free(val);
    if(A)lis_matrix_destroy(A);
    return rc;
}

static int positive(const char *s,int *out)
{
    char *end;long v=strtol(s,&end,10);
    if(end==s||*end||v<2||v>1024)return 0;
    *out=(int)v;return 1;
}
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL,res=NULL,modes[6]={NULL};
    LIS_INT *ids=NULL,rc=LIS_ERR_ILL_ARG,status=-1,it=-1,levels=0,terminal=0;
    LIS_INT sizes[32],owned[32];
    LIS_REAL bn=0,rn=0,tn=0,en=0;
    int dim,side,nodes,n,i,c,j,p[3],nm=0,grouped,multivector,ac=1,exitcode=1;
    int64_t nn;
    double start,assembly=NAN,setup=NAN,solve=NAN,rel=NAN,error=NAN,grid=NAN,op=NAN,xyz[3];
    struct rusage usage;
    const char *profile,*options,*stage="input";
    char *av[]={argv[0],NULL},**args=av;
    if(argc!=4||!positive(argv[1],&dim)||dim>3||!positive(argv[2],&side)){
        fprintf(stderr,"usage: %s 2|3 nodes_per_axis jacobi|ilutp|mfamg|grouped-scalar|grouped\n",argv[0]);return 2;
    }
    profile=argv[3];grouped=!strcmp(profile,"grouped")||!strcmp(profile,"grouped-scalar");
    multivector=grouped||!strcmp(profile,"mfamg");
    if(grouped)options="-i fgmres -p mfamg -scale none -print none -restart 30 -maxiter 1000 -tol 1e-10";
    else if(!strcmp(profile,"mfamg"))options="-i fgmres -p mfamg -mfamg_fine_agg_factor 3 -scale none -print none -restart 30 -maxiter 1000 -tol 1e-10";
    else if(!strcmp(profile,"jacobi"))options="-i fgmres -p jacobi -scale none -print none -restart 30 -maxiter 1000 -tol 1e-10";
    else if(!strcmp(profile,"ilutp"))options="-i fgmres -p ilut -ilutp 1 -ilut_drop 0.001 -ilut_rate 4 -scale none -print none -restart 30 -maxiter 1000 -tol 1e-10";
    else return 2;
    nn=(int64_t)side*side*(dim==3?side:1);
    if(nn*dim>1100000||sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 2;
    nodes=(int)nn;n=dim*nodes;
    if(lis_initialize(&ac,&args))return 2;
#define TRY(e) do{rc=(e);if(rc){fprintf(stderr,"benchmark %s: %s returned %d\n",stage,#e,(int)rc);goto done;}}while(0)
    stage="assembly";start=lis_wtime();
    TRY(build(dim,side,nodes,&A));
    assembly=lis_wtime()-start;
    TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));
    TRY(lis_vector_duplicate(A,&truth));TRY(lis_vector_duplicate(A,&res));
    for(i=0;i<n;i++){
        coords(i%nodes,side,dim,p);
        truth->value[i]=p[0]==0?0.0:(1.0+0.1*(i/nodes))*sin(0.13*p[0]+0.07*p[1]+0.03*p[2]);
    }
    TRY(lis_matvec(A,truth,b));TRY(lis_vector_set_all(0,x));
    stage="solver";
    TRY(lis_solver_create(&solver));TRY(lis_solver_set_option((char *)options,solver));
    if(multivector){
        nm=dim==2?3:6;
        for(j=0;j<nm;j++)TRY(lis_vector_duplicate(A,&modes[j]));
        if(grouped){ids=malloc((size_t)n*sizeof(*ids));if(!ids){rc=LIS_OUT_OF_MEMORY;goto done;}}
        for(i=0;i<n;i++){
            coords(i%nodes,side,dim,p);c=i/nodes;
            if(ids)ids[i]=i%nodes;
            for(j=0;j<3;j++)xyz[j]=(double)p[j]/(side-1)-0.5;
            for(j=0;j<nm;j++)modes[j]->value[i]=0;
            if(p[0]==0)continue;
            modes[c]->value[i]=1;
            if(dim==2)modes[2]->value[i]=c==0?-xyz[1]:xyz[0];
            else{
                modes[3]->value[i]=c==0?0:c==1?-xyz[2]:xyz[1];
                modes[4]->value[i]=c==0?xyz[2]:c==1?0:-xyz[0];
                modes[5]->value[i]=c==0?-xyz[1]:c==1?xyz[0]:0;
            }
        }
        TRY(lis_solver_set_amg_coarse_basis(solver,nm,modes));
    }
    /* Installing interpolation modes resets transient solver references. */
    TRY(lis_solver_set_matrix(A,solver));
    stage="setup";start=lis_wtime();
    if(!strcmp(profile,"grouped-scalar"))TRY(lis_precon_create_mfamg_grouped_scalar_for_test(solver,nodes,ids,4,&pc));
    else if(grouped)TRY(lis_precon_create_mfamg_grouped(solver,nodes,ids,4,&pc));
    else TRY(lis_precon_create(solver,&pc));
    setup=lis_wtime()-start;
    solver->precon=pc;
    if(multivector){
        TRY(lis_precon_mfamg_get_hierarchy_info(pc,32,&levels,&terminal,sizes,owned));
        grid=0;for(j=0;j<levels;j++)grid+=(double)sizes[j]/n;
        TRY(lis_precon_mfamg_get_operator_complexity_for_test(pc,&op));
    }
    stage="solve";start=lis_wtime();
    rc=lis_solve_kernel(A,b,x,solver,pc);solve=lis_wtime()-start;
    if(rc)goto done;
    TRY(lis_solver_get_status(solver,&status));TRY(lis_solver_get_iter(solver,&it));
    stage="certificate";
    TRY(lis_matvec(A,x,res));TRY(lis_vector_axpy(-1,b,res));
    TRY(lis_vector_nrm2(res,&rn));TRY(lis_vector_nrm2(b,&bn));
    TRY(lis_vector_copy(x,res));TRY(lis_vector_axpy(-1,truth,res));
    TRY(lis_vector_nrm2(res,&en));TRY(lis_vector_nrm2(truth,&tn));
    rel=bn>0?rn/bn:rn;error=tn>0?en/tn:en;
    if(status==LIS_SUCCESS && isfinite(rel) && rel<=1e-8 && isfinite(error) && error<=1e-4){
        exitcode=0;stage="certified";
    }else rc=LIS_MAXITER;
done:
    memset(&usage,0,sizeof(usage));getrusage(RUSAGE_SELF,&usage);
    printf("VECTOR_FEA_BENCH,%s,%d,%d,%d,%d,%d,%d,%d,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%ld,%s,%d\n",
        profile,dim,side,n,A?(int)A->nnz:0,(int)levels,(int)terminal,(int)it,(int)status,
        assembly,setup,solve,rel,error,grid,op,usage.ru_maxrss,stage,(int)rc);
    if(solver){solver->precon=NULL;lis_solver_destroy(solver);}
    if(pc)lis_precon_destroy(pc);
    for(j=0;j<nm;j++)if(modes[j])lis_vector_destroy(modes[j]);
    free(ids);
    if(res)lis_vector_destroy(res);
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    lis_finalize();
    return exitcode;
#undef TRY
}
