/* Standalone smoke test: no LIS objects or OpenCL import library. */
#define CL_TARGET_OPENCL_VERSION 310
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <float.h>
#include <errno.h>
#include "../src/matvec/lis_opencl_loader.h"
#include "../src/matvec/lis_opencl_device.h"

#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e); return 1; } } while(0)

static int cleared(const lis_cl_api *api)
{
    unsigned char zero[sizeof(*api)]={0};
    return memcmp(api,zero,sizeof(*api))==0;
}

int main(int argc,char **argv)
{
    lis_cl_api a={0},b={0};
    lis_opencl_device selected;
    cl_bool little;
    size_t bytes=0;
    int require_device=argc==2 && !strcmp(argv[1],"--require-device");
    int require_absent=argc==2 && !strcmp(argv[1],"--require-unavailable");
    CHECK(argc==1 || require_device || require_absent);
    CHECK(lis_opencl_host_layout(&little));
    CHECK(lis_opencl_size_mul(4,sizeof(int),&bytes) && bytes==4*sizeof(int));
    CHECK(!lis_opencl_size_mul(SIZE_MAX,2,&bytes));
    CHECK(lis_opencl_language_bit(3,1)==LIS_CL_C31);
    CHECK(lis_opencl_choose_language(LIS_CL_C12|LIS_CL_C30,120)==300);
    CHECK(lis_opencl_choose_language(LIS_CL_C12,200)==0);
    CHECK(!strcmp(lis_opencl_build_option(120),"-cl-std=CL1.2"));
    CHECK(lis_opencl_device_better(300,300,1,120,120,32));
    CHECK(!lis_opencl_generic_allowed(0,"1"));
    CHECK(!lis_opencl_generic_allowed(1,NULL));
    CHECK(!lis_opencl_generic_allowed(1,"0"));
    CHECK(lis_opencl_generic_allowed(1,"1"));
    if(!lis_cl_load(&a)) {
        CHECK(cleared(&a));
        lis_cl_unload(&a);
        CHECK(cleared(&a));
        CHECK(!require_device);
        puts("PASS: missing/incomplete runtime rejected, no dispatch retained");
        return 0;
    }
    CHECK(!require_absent);
    CHECK(a.handle && a.clGetPlatformIDs && a.clGetDeviceInfo && a.clEnqueueNDRangeKernel);
    CHECK(lis_cl_load(&a));
    CHECK(lis_cl_load(&b));
    lis_cl_unload(&a);
    CHECK(cleared(&a));
    CHECK(b.handle && b.clGetPlatformIDs);
    selected=lis_opencl_select_gpu(&b);
    CHECK(!require_device || selected.device);
    if(selected.device) {
        CHECK(selected.api_version>=120 && selected.c_version>=120);
        CHECK(lis_opencl_build_option(selected.c_version)!=NULL);
        printf("PASS: compatible device API=%d compiler=%d\n",
               selected.api_version,selected.c_version);
    } else puts("PASS: no compatible device; discovery returns empty selection");
    CHECK(!lis_opencl_select_gpu_ordinal(&b,LONG_MAX).device);
    lis_cl_unload(&b);
    CHECK(cleared(&b));
    CHECK(lis_cl_load(&a));
    lis_cl_unload(&a);
    CHECK(cleared(&a));
    puts("PASS: independent loader handles, repeatable load/unload");
    return 0;
}
