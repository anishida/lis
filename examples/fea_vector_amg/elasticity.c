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

#include "fea_q1.h"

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
    TRY(fea_q1_build(dim,side,nodes,&A));
    assembly=lis_wtime()-start;
    TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));
    TRY(lis_vector_duplicate(A,&truth));TRY(lis_vector_duplicate(A,&res));
    for(i=0;i<n;i++){
        fea_q1_coords(i%nodes,side,dim,p);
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
            fea_q1_coords(i%nodes,side,dim,p);c=i/nodes;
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
