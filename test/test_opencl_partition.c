/* Strict isolated device action of actual native zero-overlap factors.
 * Three copies of the existing testilutp nonsingular pivot witness.
 * Interdomain couplings are intentionally omitted by the local factors.
 * No lis_solve dispatch, no CPU fallback, no Krylov certificate claim.
 */
#define _POSIX_C_SOURCE 200809L
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "../src/matvec/lis_opencl_partition.h"

enum { N=12, DOMAINS=3, RHS=4 };
static const double a[4][4]={{0,4,1,0},{3,0,-1,0},{0,2,0,5},{1,0,2,1}};

static int run(int scaled,int mode,int fp32,int host_only)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,ref=NULL;
    LIS_ILUT_RAS_EXPORT p={0};
    lis_opencl_state s={0};
    cl_mem in=NULL,out=NULL;
    cl_int err;
    double rhs[N],want[RHS][N],host[N],got[N],check[N],worst=0.;
    double tolerance=fp32?2e-6:1e-10;
    int i,j,k,rc=1,nonidentity=0;
    char opts[512];
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto done;
    for(i=0;i<N;i++)for(j=0;j<N;j++) {
        double v=i/4==j/4?a[i%4][j%4]:((abs(i-j)==1)?0.125:0.);
        if(scaled) v*=(1.+.2*(i%4))*(1.+.3*(j%4));
        if(v && lis_matrix_set_value(LIS_INS_VALUE,i,j,v,A)) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&ref) ||
       lis_solver_create(&solver)) goto done;
    snprintf(opts,sizeof(opts),"-i fgmres -p ilut -ilutp 1 -ilutp_threshold 1 "
        "-ilut_rcm %d -ilut_row_scale %d -ilut_equil %d "
        "-ilut_drop 0 -ilut_rate 100 -ilu_pivot_tol 0 -scale none "
        "-ilut_ras_overlap 0 -ilut_ras_domains 3 -ilut_schur 0 -print none",
        scaled,scaled,scaled);
    if(lis_solver_set_option(opts,solver) || lis_solver_set_matrix(A,solver)) goto done;
    if(lis_precon_create(solver,&pc)) {pc=NULL;goto done;}
    solver->precon=pc;
    if(!lis_ilut_ras_export(solver,&p) || p.n!=N || p.domains!=DOMAINS) goto done;
    for(i=0;i<N;i++) {
        if(p.colperm[i]!=i) nonidentity++;
        if(p.perm[i]/4!=i/4 || p.colperm[i]/4!=i/4) goto done;
        for(k=0;k<2;k++) for(j=p.ptr[k][i];j<p.ptr[k][i+1];j++)
            if(p.index[k][j]/4!=i/4) goto done;
    }
    if(!scaled && (p.swaps<=0 || nonidentity<=0)) goto done;
    /* Capture independent native CPU actions before releasing the factor. */
    for(k=0;k<RHS;k++) {
        for(i=0;i<N;i++) b->value[i]=k==RHS-1?(i<4?sin(.4*(i+1)):0.):
            sin(.31*(i+1)*(k+1))+.15*k;
        if(lis_psolve(solver,b,ref) || !lis_ilut_ras_export_apply(&p,b->value,host)) goto done;
        for(i=0;i<N;i++) {
            want[k][i]=ref->value[i];
            if(!isfinite(host[i]) || fabs(host[i]-want[k][i])>1e-12*(1+fabs(want[k][i]))) goto done;
            /* No dropping: verify the independent principal block action. */
            {
                double ax=0.;
                for(j=4*(i/4);j<4*(i/4)+4;j++) {
                    double v=a[i%4][j%4];
                    if(scaled) v*=(1.+.2*(i%4))*(1.+.3*(j%4));
                    ax+=v*ref->value[j];
                }
                if(!isfinite(ax) || fabs(ax-b->value[i])>1e-11*(1+fabs(b->value[i]))) goto done;
            }
        }
    }
    /* Snapshot must survive the source preconditioner/solver destruction. */
    lis_precon_destroy(pc);pc=NULL;solver->precon=NULL;
    lis_solver_destroy(solver);solver=NULL;
    if(host_only) {
        /* Exercise the owned export after its original factor is gone. */
        for(k=0;k<RHS;k++) {
            for(i=0;i<N;i++) rhs[i]=k==RHS-1?(i<4?sin(.4*(i+1)):0.):
                sin(.31*(i+1)*(k+1))+.15*k;
            if(!lis_ilut_ras_export_apply(&p,rhs,got)) goto done;
            for(i=0;i<N;i++)
                if(!isfinite(got[i]) || fabs(got[i]-want[k][i])>1e-12*(1+fabs(want[k][i]))) goto done;
        }
        printf("PARTITION_HOST scaled=%d rhs=%d PASS\n",scaled,RHS);
        rc=0;goto done;
    }
    s.cache_allowed=0;
    if(!lis_opencl_partition_setup(&s,&p) || !s.ilu.ready ||
       s.ilu.isai_enabled!=mode || (mode && s.ilu.isai_storage!=fp32)) goto done;
    /* Device owns every uploaded buffer: no subsequent host factor use. */
    {
        int swaps=p.swaps;
        lis_ilut_ras_export_destroy(&p);
        in=s.cl.clCreateBuffer(s.context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
        if(err!=CL_SUCCESS || !in) goto done;
        out=s.cl.clCreateBuffer(s.context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
        if(err!=CL_SUCCESS || !out) goto done;
        for(k=0;k<RHS;k++) {
            for(i=0;i<N;i++) rhs[i]=k==RHS-1?(i<4?sin(.4*(i+1)):0.):
                sin(.31*(i+1)*(k+1))+.15*k;
            if(s.cl.clEnqueueWriteBuffer(s.queue,in,CL_TRUE,0,sizeof(rhs),rhs,0,NULL,NULL)!=CL_SUCCESS ||
               !lis_opencl_ilu_apply(&s,N,in,out) ||
               s.cl.clEnqueueReadBuffer(s.queue,out,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
               s.cl.clEnqueueReadBuffer(s.queue,in,CL_TRUE,0,sizeof(check),check,0,NULL,NULL)!=CL_SUCCESS) goto done;
            if(memcmp(check,rhs,sizeof(rhs))) goto done;
            for(i=0;i<N;i++) {
                double e=fabs(got[i]-want[k][i])/(1+fabs(want[k][i]));
                if(!isfinite(got[i]) || e>tolerance || (k==RHS-1 && i>=4 && got[i]!=0.)) goto done;
                if(e>worst) worst=e;
            }
        }
        if(mode ? (s.ilu.isai_applies!=RHS || s.ilu.isai_launches!=2*RHS || s.ilu.direct_applies) :
                  (s.ilu.direct_applies!=RHS || !s.ilu.direct_level_launches || s.ilu.isai_applies)) goto done;
        printf("PARTITION_DEVICE scaled=%d mode=%s swaps=%d nonidentity=%d rhs=%d max_error=%.17g direct=%zu levels=%zu isai=%zu spmv=%zu PASS\n",
            scaled,mode?(fp32?"ls-fp32":"ls-fp64"):"direct",swaps,nonidentity,RHS,worst,
            s.ilu.direct_applies,s.ilu.direct_level_launches,s.ilu.isai_applies,s.ilu.isai_launches);
    }
    rc=0;
done:
    if(s.queue) s.cl.clFinish(s.queue);
    if(in) s.cl.clReleaseMemObject(in);
    if(out) s.cl.clReleaseMemObject(out);
    lis_opencl_state_destroy(&s);
    lis_ilut_ras_export_destroy(&p);
    if(pc) {lis_precon_destroy(pc);solver->precon=NULL;}
    if(solver) lis_solver_destroy(solver);
    if(b) lis_vector_destroy(b);
    if(ref) lis_vector_destroy(ref);
    if(A) lis_matrix_destroy(A);
    if(rc) fprintf(stderr,"PARTITION_DEVICE FAILED scaled=%d mode=%d fp32=%d\n",scaled,mode,fp32);
    return rc;
}
int main(int argc,char **argv)
{
    int mode,fp32,rc,host_only=argc==2 && !strcmp(argv[1],"--host-only");
    if(argc!=1 && !host_only)return 2;
    const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
    const char *storage=getenv("LIS_OPENCL_ILU_NATIVE_ISAI_STORAGE");
    mode=isai && !strcmp(isai,"1"); fp32=mode && storage && !strcmp(storage,"fp32");
    if(lis_initialize(&argc,&argv)) return 1;
    rc=run(0,mode,fp32,host_only) | run(1,mode,fp32,host_only);
    lis_finalize();return rc;
}
