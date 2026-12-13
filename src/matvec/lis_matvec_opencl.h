/* Experimental OpenCL 3.1 CSR SpMV backend (specification revision 3.1.2).
 * A solve-scoped state reuses device resources; host CSR bytes remain authoritative.
 * Return 1 only after a complete result has been copied to y; otherwise 0.
 */
#ifndef LIS_MATVEC_OPENCL_H
#define LIS_MATVEC_OPENCL_H

#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 310
#endif
/* Legacy queue creation is used only for a 1.2 runtime. */
#ifndef CL_USE_DEPRECATED_OPENCL_1_2_APIS
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#endif
#include <CL/cl.h>
#if !defined(CL_VERSION_3_1) || CL_TARGET_OPENCL_VERSION < 310
#error "LIS requires Khronos OpenCL 3.1 headers"
#endif
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <limits.h>
#include <float.h>
#include <errno.h>
#include <stdint.h>
#include <time.h>
#if !defined(USE_MPI) && defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
#define LIS_CL_CONTEXT_CACHE 1
#endif
#include "lis_opencl_loader.h"
#include "lis_opencl_mfamg_view.h"

/* A trial is speculative: bound additional Krylov iterations, without
 * modifying the native solver's maxiter or its original initial guess.
 * NULL uses a conservative default; "0" explicitly permits the full
 * native budget. Invalid settings disable the trial (fail closed). */
static inline int lis_opencl_trial_budget(int native_max,const char *policy)
{
    int cap=256;
    const unsigned char *p;
    if(native_max<=0 || native_max==INT_MAX) return 0;
    if(policy) {
        cap=0;
        p=(const unsigned char *)policy;
        if(!*p) return 0;
        for(;*p;++p) {
            int digit;
            if(*p<'0' || *p>'9') return 0;
            digit=*p-'0';
            if(cap>(INT_MAX-digit)/10) return 0;
            cap=10*cap+digit;
        }
    }
    return cap && cap<native_max?cap:native_max;
}

#include "lis_opencl_kernels.h"
#include "lis_opencl_device.h"
#include "lis_opencl_sell.h"
#include "lis_opencl_state.h"
#include "lis_opencl_context.h"
#include "lis_opencl_spmv.h"
#include "lis_opencl_vector.h"
#include "lis_opencl_krylov_ops.h"
#include "lis_opencl_ilu.h"
#include "lis_opencl_mfamg.h"

#include "lis_opencl_cg_bicgstab.h"
#include "lis_opencl_gmres.h"
#endif
