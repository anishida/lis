/* Standalone installed-LIS consumer: split and managed A/P smoke tests. */
#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include "lis.h"
#include "lis_matrix_materialize.h"


/* Compile and link the public A/P API against the installed library,
 * without private headers or solver-structure access. */
static int check_ap_session(void)
{
    LIS_FEA_AP_SESSION s=NULL;
    LIS_SOLVER solver=NULL;
    LIS_SPARSE_REAL64_DESC a={0},p={0};
    LIS_FEA_AP_REPORT report;
    const int32_t ptr[3]={0,1,2},idx[2]={0,1};
    const int64_t pptr[3]={1,2,3},pidx[2]={1,2};
    const double av[2]={2,3},av2[2]={4,6},pv[2]={2,3};
    const double rhs[2]={2,6},rhs2[2]={4,12};
    double x[2]={0,0};
    char options[]="-i fgmres -p jacobi -scale none -restart 2 -maxiter 30 -tol 1e-12";
    LIS_INT rc;
    int fail=1;
    a.struct_size=sizeof(a);a.version=LIS_SPARSE_REAL64_DESC_VERSION;
    a.format=LIS_SPARSE_REAL64_CSR;a.index_bytes=4;a.n=2;a.nnz=2;
    a.ptr=ptr;a.index=idx;a.values=av;
    p=a;p.index_bytes=8;p.origin=1;p.ptr=pptr;p.index=pidx;p.values=pv;
    if((rc=lis_fea_ap_session_create(&s)) ||
       (rc=lis_fea_ap_session_get_solver(s,&solver)) ||
       (rc=lis_solver_set_option_replace(options,solver)) ||
       (rc=lis_fea_ap_session_check_config(s)) ||
       (rc=lis_fea_ap_session_bind(s,&a,&p)) ||
       (rc=lis_fea_ap_session_set_reuse_policy(s,2,0.05,0)) ||
       (rc=lis_fea_ap_session_begin_trial(s)) ||
       (rc=lis_fea_ap_session_solve_certified(s,rhs,NULL,x,2,1e-10,&report)))
        goto done;
    if(!report.output_committed || report.final_action!=LIS_FEA_AP_REBUILD ||
       fabs(x[0]-1)>1e-8 || fabs(x[1]-2)>1e-8)
    {
        fprintf(stderr,"installed A/P: initial rebuild/solution check failed\n");
        rc=LIS_ERR_ILL_ARG;goto done;
    }
    if((rc=lis_fea_ap_session_update_a(s,av2,NULL,NULL)) ||
       (rc=lis_fea_ap_session_solve_certified(s,rhs2,NULL,x,2,1e-10,&report)))
        goto done;
    if(!report.output_committed || report.final_action!=LIS_FEA_AP_REUSE ||
       report.relative_drift!=0 || report.physical_residual>1e-10 ||
       fabs(x[0]-1)>1e-8 || fabs(x[1]-2)>1e-8)
    {
        fprintf(stderr,"installed A/P: unchanged-P reuse/certificate check failed\n");
        rc=LIS_ERR_ILL_ARG;goto done;
    }
    if((rc=lis_fea_ap_session_commit_trial(s)))goto done;
    printf("installed A/P reuse, physical residual %.3g\n",(double)report.physical_residual);
    fail=0;
done:
    if(fail)fprintf(stderr,"installed A/P regression failed rc=%lld\n",(long long)rc);
    lis_fea_ap_session_destroy(s);
    return fail;
}

int main(int argc,char **argv)
{
    LIS_ABI_INFO linked,client;
    uint64_t features=0;
    LIS_SPLIT_AUTO_SESSION session=NULL;
    LIS_AUTO_CERTIFIED_REPORT report;
    const int32_t jq[3]={1,2,2},irow[1]={2};
    const double ad[2]={4,5},ad2[2]={5,6},au[1]={-1};
    double b[2]={2,9},b2[2]={3,11};
    LIS_INT rc;
    int fail=1;
    lis_abi_get_client_info(&client);
    if(lis_abi_get_info(&linked,sizeof(linked)) ||
       !lis_abi_is_layout_compatible(&linked,sizeof(linked),&client,sizeof(client),
          LIS_ABI_LAYOUT_FLAGS|LIS_ABI_FLAG_OPENMP) ||
       lis_abi_get_feature_mask(&features) ||
       !(features & LIS_ABI_FEATURE_MANAGED_REAL64) ||
       !(features & LIS_ABI_FEATURE_MANAGED_FEA_AP))
    {
        fprintf(stderr,"incompatible LIS build or unavailable managed real64 API\n");
        return 1;
    }
    rc=lis_initialize(&argc,&argv);if(rc)return 1;
    if((rc=lis_split_auto_session_create(&session)) ||
       (rc=lis_split_auto_session_configure_class(session,LIS_AUTO_CLASS_SPD,1e-12,100,10)) ||
       (rc=lis_split_auto_session_bind_i32(session,2,1,jq,irow,1,ad,au,NULL)) ||
       (rc=lis_split_auto_session_solve_certified(session,b,b,2,1e-10,0,NULL,0,&report)) ||
       (rc=lis_split_auto_session_update(session,ad2,au,NULL)) ||
       (rc=lis_split_auto_session_solve_certified(session,b2,b2,2,1e-10,0,NULL,0,&report)))
        goto done;
    if(fabs(b[0]-1)>1e-8 || fabs(b[1]-2)>1e-8 ||
       fabs(b2[0]-1)>1e-8 || fabs(b2[1]-2)>1e-8)
    {
        fprintf(stderr,"installed split: solution check failed\n");
        rc=LIS_ERR_ILL_ARG;goto done;
    }
    printf("solution %.12g %.12g, physical residual %.3g\n",b2[0],b2[1],
           (double)report.physical_residual);
    if(check_ap_session()){rc=LIS_ERR_ILL_ARG;goto done;}
    fail=0;
done:
    if(fail)fprintf(stderr,"embedding regression failed rc=%lld\n",(long long)rc);
    lis_split_auto_session_destroy(session);
    if(lis_finalize())fail=1;
    return fail;
}
