/* Standalone installed-LIS consumer: two split-storage solves. */
#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include "lis.h"
#include "lis_matrix_materialize.h"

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
       !(features & LIS_ABI_FEATURE_MANAGED_REAL64))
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
       fabs(b2[0]-1)>1e-8 || fabs(b2[1]-2)>1e-8)goto done;
    printf("solution %.12g %.12g, physical residual %.3g\n",b2[0],b2[1],
           (double)report.physical_residual);
    fail=0;
done:
    if(fail)fprintf(stderr,"embedding regression failed rc=%lld\n",(long long)rc);
    lis_split_auto_session_destroy(session);
    if(lis_finalize())fail=1;
    return fail;
}
