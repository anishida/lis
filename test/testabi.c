#include "lis_abi.h"
#if defined(HAVE_CONFIG_H) && (defined(__GNUC__) || defined(__clang__) || defined(_MSC_VER))
#define LIS_ABI_TEST_PACKAGE 1
#undef PACKAGE_NAME
#undef PACKAGE_VERSION
#define PACKAGE_NAME "abi-client"
#define PACKAGE_VERSION "client-version"
#define LIS_USE_INSTALLED_CONFIG
#endif
#include "lis.h"
#include <stdio.h>
#include <string.h>

static int check_payload_budget(void)
{
    size_t base,used,peak,limit,rejected;
    unsigned char *p=NULL,*q=NULL;
    int fail=1;
    if(lis_memory_get_payload_stats(&base,NULL,NULL,NULL) ||
       base>SIZE_MAX-64 || lis_memory_set_payload_limit(base+64))goto done;
    p=lis_malloc(32,"payload budget test");
    if(!p)goto done;
    p[0]=42;
    q=lis_calloc(16,"payload budget test");
    if(!q || q[0]!=0)goto done;
    if(lis_malloc(17,"budget rejection"))goto done;
    if(lis_realloc(p,17)!=NULL || p[0]!=42)goto done;
    if(lis_memory_get_payload_stats(&used,&peak,&limit,&rejected) ||
       used!=base+48 || peak!=base+48 || limit!=base+64 || rejected!=2)goto done;
    if(lis_memory_set_payload_limit(base+47)!=LIS_OUT_OF_MEMORY)goto done;
    lis_free(q);q=NULL;
    q=lis_realloc(p,32);
    if(!q)goto done;
    p=q;q=NULL;
    if(p[0]!=42 || lis_memory_get_payload_stats(&used,&peak,NULL,NULL) ||
       used!=base+32 || peak!=base+64)goto done;
    fail=0;
done:
    lis_free(q);
    lis_free(p);
    if(lis_memory_get_payload_stats(&used,NULL,NULL,NULL) || used!=base)fail=1;
    if(lis_memory_set_payload_limit(0))fail=1;
    return fail;
}

int main(void)
{
    LIS_ABI_INFO info,old,client;
    union { LIS_ABI_INFO aligned; unsigned char bytes[sizeof(LIS_ABI_INFO)+8]; } extended;
    LIS_ABI_INFO short_result;
    int fail=0;
    uint64_t features=0,expected=LIS_ABI_FEATURE_REAL64_TRANSFER |
        LIS_ABI_FEATURE_SPLIT_TOPOLOGY_I32 | LIS_ABI_FEATURE_SPLIT_TOPOLOGY_I64 |
        LIS_ABI_FEATURE_TRACKED_PAYLOAD;
#ifdef LIS_ABI_TEST_PACKAGE
    if(strcmp(PACKAGE_NAME,"abi-client") ||
       strcmp(PACKAGE_VERSION,"client-version")) fail=1;
#endif
    memset(&info,0x5a,sizeof(info));
    old=info;
    if(lis_abi_get_info(NULL,sizeof(info))==0 ||
       lis_abi_get_info(&info,LIS_ABI_INFO_V1_SIZE-1)==LIS_ABI_SUCCESS ||
       memcmp(&old,&info,sizeof(info))!=0)
        fail=1;
    if(lis_abi_get_info(&info,sizeof(info))!=0 ||
       info.version!=LIS_ABI_INFO_VERSION ||
       info.struct_size!=sizeof(info) ||
       info.lis_int_bytes!=sizeof(LIS_INT) ||
       info.lis_scalar_bytes!=sizeof(LIS_SCALAR) ||
       info.lis_real_bytes!=sizeof(LIS_REAL) ||
       info.reserved!=0 ||
       info.pointer_bytes!=sizeof(void *) ||
       (info.endianness!=LIS_ABI_ENDIAN_LITTLE &&
        info.endianness!=LIS_ABI_ENDIAN_BIG))
        fail=1;
#ifdef _COMPLEX
    if(info.scalar_kind!=LIS_ABI_SCALAR_COMPLEX) fail=1;
#else
    if(info.scalar_kind!=LIS_ABI_SCALAR_REAL) fail=1;
#endif
#ifdef USE_MPI
    if(!(info.flags & LIS_ABI_FLAG_MPI)) fail=1;
#else
    if(info.flags & LIS_ABI_FLAG_MPI) fail=1;
#endif
#ifdef _OPENMP
    if(!(info.flags & LIS_ABI_FLAG_OPENMP)) fail=1;
#else
    if(info.flags & LIS_ABI_FLAG_OPENMP) fail=1;
#endif
#ifdef USE_QUAD_PRECISION
    if(!(info.flags & LIS_ABI_FLAG_QUAD_SOLVER)) fail=1;
#else
    if(info.flags & LIS_ABI_FLAG_QUAD_SOLVER) fail=1;
#endif
#ifdef _LONG__DOUBLE
    if(!(info.flags & LIS_ABI_FLAG_LONG_DOUBLE)) fail=1;
#else
    if(info.flags & LIS_ABI_FLAG_LONG_DOUBLE) fail=1;
#endif
#if defined(_COMPLEX) && defined(_LONG__DOUBLE) && defined(HAVE_QUADMATH_H)
    if(!(info.flags & LIS_ABI_FLAG_FLOAT128)) fail=1;
#else
    if(info.flags & LIS_ABI_FLAG_FLOAT128) fail=1;
#endif
    /* A future-library-style v2 result must fit an old v1 buffer. */
    memset(&short_result,0x5a,sizeof(short_result));
    if(lis_abi_get_info(&short_result,LIS_ABI_INFO_V1_SIZE)!=LIS_ABI_SUCCESS ||
       short_result.version!=LIS_ABI_INFO_VERSION ||
       short_result.struct_size!=sizeof(LIS_ABI_INFO) ||
       short_result.lis_int_bytes!=sizeof(LIS_INT) ||
       short_result.pointer_bytes!=UINT32_C(0x5a5a5a5a) ||
       short_result.endianness!=UINT32_C(0x5a5a5a5a))
        fail=1;
    /* A longer client buffer must have its unknown tail untouched. */
    memset(extended.bytes,0x5a,sizeof(extended.bytes));
    if(lis_abi_get_info(&extended.aligned,sizeof(extended.bytes))!=LIS_ABI_SUCCESS ||
       extended.bytes[sizeof(LIS_ABI_INFO)]!=0x5a ||
       extended.bytes[sizeof(extended.bytes)-1]!=0x5a)
        fail=1;
    if(!lis_abi_is_compatible(&info,
        (uint32_t)sizeof(LIS_INT),(uint32_t)sizeof(LIS_SCALAR),
        (uint32_t)sizeof(LIS_REAL),info.scalar_kind) ||
       lis_abi_is_compatible(&info,
        (uint32_t)sizeof(LIS_INT)+1,(uint32_t)sizeof(LIS_SCALAR),
        (uint32_t)sizeof(LIS_REAL),info.scalar_kind) ||
       lis_abi_is_compatible(NULL,1,1,1,LIS_ABI_SCALAR_REAL))
        fail=1;
    lis_abi_get_client_info(&client);
    if(!lis_abi_is_layout_compatible(&info,sizeof(info),&client,sizeof(client),
          LIS_ABI_LAYOUT_FLAGS|LIS_ABI_FLAG_OPENMP) ||
       lis_abi_is_layout_compatible(&info,LIS_ABI_INFO_V2_SIZE,
          &client,sizeof(client),LIS_ABI_LAYOUT_FLAGS))
        fail=1;
    client.solver_struct_bytes++;
    if(lis_abi_is_layout_compatible(&info,sizeof(info),&client,sizeof(client),
          LIS_ABI_LAYOUT_FLAGS)) fail=1;
    lis_abi_get_client_info(&client);
    client.flags^=LIS_ABI_FLAG_MPI;
    if(lis_abi_is_layout_compatible(&info,sizeof(info),&client,sizeof(client),
          LIS_ABI_LAYOUT_FLAGS)) fail=1;
    memset(&short_result,0x5a,sizeof(short_result));
    if(lis_abi_get_info(&short_result,LIS_ABI_INFO_V2_SIZE)!=LIS_ABI_SUCCESS ||
       short_result.pointer_bytes!=sizeof(void *) ||
       short_result.comm_bytes!=UINT32_C(0x5a5a5a5a))
        fail=1;
#ifndef USE_MPI
    expected|=LIS_ABI_FEATURE_SPLIT_CSR_REAL64;
#if !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(sizeof(LIS_INT)==4 && sizeof(LIS_SCALAR)==8)
        expected|=LIS_ABI_FEATURE_NATIVE_AFFINE_CSR |
                  LIS_ABI_FEATURE_NATIVE_RUIZ_CSR |
                  LIS_ABI_FEATURE_NATIVE_FALLBACK_CSR |
                  LIS_ABI_FEATURE_STRUCTURAL_REUSE;
#endif
#endif
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && !defined(_LONG__DOUBLE)
    if(sizeof(LIS_SCALAR)==sizeof(double))
        expected|=LIS_ABI_FEATURE_MANAGED_REAL64 | LIS_ABI_FEATURE_CERTIFIED_SPECTRAL |
                  LIS_ABI_FEATURE_CERTIFIED_MANY | LIS_ABI_FEATURE_METRIC_EXPORT |
                  LIS_ABI_FEATURE_MANAGED_FEA_AP | LIS_ABI_FEATURE_FEA_MFAMG_REFRESH;
#endif
    if(lis_abi_get_feature_mask(NULL)!=LIS_ABI_ERR_ARGUMENT ||
       lis_abi_get_feature_mask(&features)!=LIS_ABI_SUCCESS ||
       (features & expected)!=expected ||
       (features & UINT64_C(0x7fff))!=expected)
        fail=1;
    if(check_payload_budget())fail=1;
    printf("LIS_ABI_INFO=%s\n",fail?"FAIL":"PASS");
    return fail;
}
