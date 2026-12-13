/* Internal bridge, not an installed API. Include after lislib.h. */
#ifndef LIS_OPENCL_FP32_BRIDGE_H
#define LIS_OPENCL_FP32_BRIDGE_H
static inline int lis_opencl_requested_precision(const char *v)
{
    if(!v || !strcmp(v,"fp64"))return 0;
    if(!strcmp(v,"fp32"))return 1;
    if(!strcmp(v,"mixed"))return 2;
    if(!strcmp(v,"auto"))return 3;
    return -1;
}
void lis_opencl_fp32_finalize_cache(void);
#ifdef USE_MPI
int lis_opencl_fp32_mpi_recycle_dispatch(LIS_SOLVER solver,int mode,int fixed,const double *diagonal,
    int budget,int target,int old,const double *const *seed,const double *const *seedw,
    double **w,double **z,double **c,int *count,int *updates,int *rejects,int *iterations,double *residual);
int lis_opencl_fp32_mpi_dispatch(LIS_SOLVER solver,int method,int mode,const double *diagonal,
    int budget,int *iterations,double *residual);
#else
int lis_opencl_fp32_serial_recycle_dispatch(LIS_SOLVER solver,int mode,int fixed,const double *diagonal,
    int budget,int target,int old,const double *const *seed,const double *const *seedw,
    double **w,double **z,double **c,int *count,int *updates,int *rejects,int *iterations,double *residual);
int lis_opencl_fp32_serial_dispatch(LIS_SOLVER solver,int method,int mode,const double *diagonal,
    int budget,int *iterations,double *residual);
#endif
#endif
