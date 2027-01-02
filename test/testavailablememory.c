/* lis_get_available_memory() */
#include <stdio.h>
#include "lis.h"
#include "lis_available_memory.h"
int main(int argc,char **argv)
{
    uint64_t bytes=12345;
    int ok;
    if(lis_initialize(&argc,&argv))return 1;
    ok=lis_get_available_memory(NULL)==LIS_ERR_ILL_ARG && lis_get_available_memory(&bytes)==LIS_SUCCESS;
    printf("%llu bytes\n",(unsigned long long)bytes);
#if defined(__linux__) || defined(_WIN32)
    ok=ok && bytes>0 && bytes<(uint64_t)1<<50;
#else
    ok=ok && bytes==0;
#endif
    lis_finalize();
    puts(ok?"PASS":"FAIL");
    return !ok;
}
