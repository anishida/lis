/* Compare the same source linked to baseline and candidate LIS.
 * No new memory-budget API is required, so the baseline builds unchanged.
 * Run each worker count in a fresh process with OMP_NUM_THREADS set. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <errno.h>
#include <limits.h>
#include "lis.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static int run_batch(long iterations, double *elapsed, int *workers)
{
    long failures=0;
    double start=lis_wtime();
#ifdef _OPENMP
#pragma omp parallel reduction(+:failures)
#endif
    {
        long i;
#ifdef _OPENMP
#pragma omp single
        *workers=omp_get_num_threads();
#else
        *workers=1;
#endif
        for(i=0;i<iterations;i++)
        {
            size_t bytes=64u+(size_t)(i%16)*64u;
            unsigned char *p;
            if(i%2)
                p=lis_malloc(bytes,"allocator benchmark");
            else
                p=lis_calloc(bytes,"allocator benchmark");
            if(!p)
            {
                failures++;
                continue;
            }
            p[0]=(unsigned char)i;
            p[bytes-1]=(unsigned char)(i>>8);
            lis_free(p);
        }
    }
    *elapsed=lis_wtime()-start;
    return failures!=0;
}

static int compare_double(const void *a,const void *b)
{
    double x=*(const double *)a,y=*(const double *)b;
    return (x>y)-(x<y);
}

int main(int argc,char **argv)
{
    long iterations=100000;
    int workers=1,trial,failed=0;
    double times[7],warmup;
    char *end=NULL;
    if(argc>2)
        return 2;
    if(argc==2)
    {
        errno=0;
        iterations=strtol(argv[1],&end,10);
        if(errno || !end || *end || iterations<1000 || iterations>10000000)
            return 2;
        argc=1; /* Do not interpret benchmark count as a LIS option. */
    }
    if(lis_initialize(&argc,&argv))
        return 1;
    if(run_batch(iterations/10,&warmup,&workers))
        failed=1;
    for(trial=0;trial<7 && !failed;trial++)
    {
        if(run_batch(iterations,&times[trial],&workers) || times[trial]<=0)
            failed=1;
        else
            printf("trial=%d workers=%d seconds=%.9g pairs_per_s=%.9g\n",
                   trial+1,workers,times[trial],(double)iterations*workers/times[trial]);
    }
    if(!failed)
    {
        qsort(times,7,sizeof(times[0]),compare_double);
        printf("median workers=%d seconds=%.9g pairs_per_s=%.9g min=%.9g max=%.9g\n",
               workers,times[3],(double)iterations*workers/times[3],times[0],times[6]);
    }
    if(lis_finalize())
        failed=1;
    return failed;
}
